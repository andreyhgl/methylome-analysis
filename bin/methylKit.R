#!/usr/bin/env Rscript

#==============================================================================
# Differential methylation analysis w/ methylKit
# methylKit compares two groups, hence, the script will take in arguments
# for which treatments to test. A wrapper script will merge the different
# doses
#
# Quality control, generate PCA, correlation and density plots
#
# calculateDiffMeth() is computationally heavy, allocate:
# > 520GB memory
# > 10 cpu
#
# Container: 
# > docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121
#
# Tutorials:
# > https://bioc.r-universe.dev/methylKit/doc/methylKit.html
# > https://nbis-workshop-epigenomics.readthedocs.io/en/latest/content/tutorials/methylationSeq/Seq_Tutorial.html
#==============================================================================


# Allows up to 6 arguments, resorts to defaults otherwise
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) cat(" > No arguments supplied, using defaults...\n")

if (length(args) >= 1) {
  treatment <- as.numeric(strsplit(args[1], ",")[[1]])
} else {
  treatment <- 10
}

cores <- if (length(args) >= 2) as.numeric(args[2]) else 10
destrand <- if (length(args) >= 3) as.logical(args[3]) else FALSE
min_per_group <- if (length(args) >= 4) as.integer(args[4]) else 4L
statistical_test <- if (length(args) >= 5) as.character(args[5]) else "Chisq"
meth.diff_threshold <- if (length(args) >= 6) as.numeric(args[6]) else 15

cat(sprintf(
  " > Treatment\t\t: %s\n > num. cores\t\t: %d\n > Destrand?\t\t: %s\n > Min / Group\t\t: %s\n > Statistical test\t: %s\n > meth diff. \t\t: %s\n\n",
  paste(treatment, collapse = " & "),
  cores,
  destrand,
  min_per_group,
  statistical_test,
  meth.diff_threshold
))


#------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(methylKit)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(pheatmap)
  library(gtools)
})

meta <- read.csv("metadata.csv")
meta <- meta[meta$treatment %in% c(0, treatment), ]


#---- Import coverage files ---------------------------------------------------

files <- list.files(
  path = ".",
  pattern = "*.cov.gz",
  full.names = TRUE
)

# use realpath
files <- normalizePath(files)

names(files) <- sub(".*YD-4288-(\\d+)_.*", "\\1", files)
files <- files[mixedorder(names(files))]

rows <- match(meta$id, names(files))
meta$coverage_file <- files[rows]

# methRead requires lists as input for files
if (destrand) {
  cat(" > Using destranding reads")
  meta$destranded_file <- files[rows]

  files <- split(
    meta$destranded_file,
    seq_along(meta$destranded_file)
  )
} else {
  files <- split(
    meta$coverage_file,
    seq_along(meta$coverage_file)
  )
}

sample_id <- split(
  as.character(meta$id),
  seq_len(nrow(meta))
)

cat(sprintf(" > Importing %s coverage files\n", length(files)))

obj <- methRead(
  location = files,
  sample.id = sample_id,
  treatment = meta$treatment,
  header = FALSE,
  assembly = "GRCm39",
  pipeline = "bismarkCoverage"
)

count <- data.frame(
  id = sapply(obj, function(x) x@sample.id),
  import = sapply(obj, nrow)
)


#---- Filtering step ----------------------------------------------------------

cat(" > Filtering...\n")

# Filter out any non CpG-sites
#cg_pos <- rtracklayer::import("data/CpG_positions_mm39.bed.gz")

# Include both cytosines from CG-motifs from both the strands
#cpg_ref <- c(
#  paste0(seqnames(cg_pos), ":", start(cg_pos)),
#  paste0(seqnames(cg_pos), ":", end(cg_pos))
#)

#cat(" ~~~ Filtering samples ~~~\n")
#for (i in seq_along(obj)) {
#  cat(sprintf(" %s ", obj[[i]]@sample.id))
#  cpg_id <- paste0(obj[[i]]$chr, ":", obj[[i]]$start)
#  obj[[i]] <- obj[[i]][cpg_id %in% cpg_ref, ]
#}
#cat("\n")
#count$cpg_filter <- count$import - sapply(obj, nrow)

# Filter reads
obj <- filterByCoverage(
  obj,
  lo.count = 10,     # rm reads < 10
  hi.perc = 99.99    # rm the top 99th percentile (PCR duplicates)
)

count$post_cov_filter <- count$import - sapply(obj, nrow)

#lapply(obj, function(x) summary(getData(x)$coverage))

#sanity check
data.frame(
  sample = sapply(obj, function(x) x@sample.id),
  median_cov = sapply(obj, function(x) median(getData(x)$coverage)),
  max_cov = sapply(obj, function(x) max(getData(x)$coverage)),
  treatment = obj@treatment
)


# Normalisation, scaling factor between samples based on differences
# between median of coverage distribution
cat(" > Normalizing...\n")
obj <- normalizeCoverage(
  obj,
  method = "median"
)


#---- Merge all samples into one object ---------------------------------------

# testing
#for (i in 1:6) {
#  m <- unite(obj, min.per.group = i, mc.cores = cores)
#  cat(" > min.per.group =", i, "=>", scales::comma(nrow(m)), "CpG sites\n")
#}

cat(" > min.per.group =", min_per_group, "\n")
meth <- unite(obj, min.per.group = min_per_group, mc.cores = cores)

#saveRDS(meth, file = paste0("meth_DBP", treatment, ".Rds"))

cat(" > CpG-sites after uniting:", scales::comma(nrow(meth)), "\n")
# remove CpG-sites with low variation, std < 2
cat(" > Removing CpG-sites with low variation, std < 2\n")
mat <- percMethylation(meth)
std <- matrixStats::rowSds(mat, na.rm = TRUE)

#for (cutoff in c(1, 2, 3, 5)) {
#  n <- sum(std >= cutoff)
#  cat(sprintf(
#    " > SD >= %d → %s sites (%.1f%%)\n",
#    cutoff, scales::comma(n), 100 * n / length(std)
#  ))
#}

keep <- std >= 2
cat(sprintf(
  " > Keeping %s of %s sites (%.1f%%)\n > Removing %s\n",
  scales::comma(sum(keep)),
  scales::comma(length(keep)),
  100 * sum(keep) / length(keep),
  scales::comma(sum(!keep))
))

meth <- meth[keep, ]

#count$post_low_var <- count$import - sapply(obj, n)

#==== Quality control =========================================================

# PCA: samples should cluster by treatment group, not by batch. If such, apply
# batch correction

# Correlation heatmap: within-group correlations should be higher than 
# between-group. An outlier sample with low correlation to everything might
# need removal

# Density plot: all samples should have similar bimodal distributions
# (peaks near 0% and 100%). A sample with a very different shape suggests a
# technical problem


#---- PCA ---------------------------------------------------------------------

mat <- percMethylation(meth)

# Remove sites containing NAs, prcomp cannot handle NAs
mat_clean <- mat[complete.cases(mat), ]

# PCA on transposed matrix (samples as rows)
pca <- prcomp(t(mat_clean), center = TRUE, scale. = TRUE)

# Variance explained
var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

# Build plot data
data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  sample = colnames(mat),
  treatment = as.factor(meth@treatment),
  batch = as.factor(meta$batch[match(colnames(mat), meta$id)])
)

pca_plot_treatment <- ggplot(data, aes(x = PC1, y = PC2, fill = treatment, label = sample)) +
  geom_label_repel(box.padding = 1) +
  geom_point(shape = 21, size = 4) +
  labs(
    title = "DBP treatment effect",
    x = sprintf("PC1 (%.1f%%)", var_pct[1]),
    y = sprintf("PC2 (%.1f%%)", var_pct[2])
  ) +
  theme_bw(18)

pca_plot_batch <- ggplot(data, aes(x = PC1, y = PC2, fill = batch, label = sample)) +
geom_label_repel(box.padding = 1) +
  geom_point(shape = 21, size = 4) +
  labs(
    title = "Batch effect",
    x = sprintf("PC1 (%.1f%%)", var_pct[1]),
    y = sprintf("PC2 (%.1f%%)", var_pct[2])
  ) +
  theme_bw(18)

pca_plot <- pca_plot_treatment / pca_plot_batch +
  plot_layout(axes = "collect") +
  plot_annotation(
    title = "PCA",
    theme = theme(plot.title = element_text(size = 30, hjust = 0.5))
  )


#---- Correlation plot --------------------------------------------------------
cor_mat <- cor(mat_clean, use = "pairwise.complete.obs")

annotation_col <- data.frame(
  treatment = as.factor(meth@treatment),
  row.names = colnames(mat_clean)
)

annotation_row <- data.frame(
  batch = as.factor(meta$batch[match(colnames(mat_clean), meta$id)]),
  row.names = colnames(mat_clean)
)

correlation_plot <- pheatmap(
  cor_mat,
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  main = "Sample correlation",
  fontsize = 16,
  display_numbers = TRUE,
  number_format = "%.2f",

  # create a glob
  silent = TRUE
)


#---- Density plot ------------------------------------------------------------
mat_long <- data.table(
  methylation = as.vector(mat_clean),
  sample = rep(colnames(mat_clean), each = nrow(mat_clean))
)

meta$id <- as.character(meta$id)
mat_long <- merge(
  mat_long,
  meta[, c("id", "treatment")],
  by.x = "sample",
  by.y = "id"
)

# Subsample to 1M points
mat_long_sub <- mat_long[sample(.N, 1e6)]

treatments <- sort(unique(mat_long_sub$treatment))
plots <- lapply(treatments, function(trt) {
  ggplot(mat_long_sub[treatment == trt], aes(x = methylation, colour = sample)) +
    geom_density(lwd = 0.5, key_glyph = "path") +
    labs(
      title = paste0("Treatment: DBP", trt),
      x = "Methylation (%)",
      y = "Density"
    ) +
    theme_bw(16) +
    guides(colour = guide_legend(override.aes = list(linewidth = 3))) +
    theme(legend.position = "bottom")
})

density_plot <- wrap_plots(plots, ncol = 1) +
  plot_layout(axis = "collect") +
  plot_annotation(
    title = "Density plot",
    theme = theme(plot.title = element_text(size = 30, hjust = 0.5))
  )


#---- Save QC plots ----------------------------------------------------------

filename <- paste0("QC_plots_DBP", treatment, ".pdf")

pdf(filename, width = 10, height = 8)
print(pca_plot)
print(density_plot)
grid::grid.newpage()
grid::grid.draw(correlation_plot$gtable)
dev.off()


#---- Calculate diff meth -----------------------------------------------------

# Include batch effect
covariates <- data.frame(batch = factor(meta$batch))

diffmeth <- calculateDiffMeth(
  meth,
  covariates = covariates,
  overdispersion = "MN",
  test = statistical_test,
  mc.cores = cores
)

# testing
#filename <- paste0("diffmeth_DBP", treatment, ".Rds")
#saveRDS(diffmeth, file = filename)


#---- Build meth table --------------------------------------------------------

# convert to dataframe
data <- getData(diffmeth)
data$type <- ifelse(data$meth.diff > 0, "hyper", "hypo")
data$chr <- paste0("chr", data$chr)
data$dmr_id <- paste0(data$chr, ":", data$start)
data$context <- "CpG"
data$treatment <- paste0("DBP", treatment)

# subset, include only significant DMRs
out <- data[data$qvalue < 0.05 & abs(data$meth.diff) > meth.diff_threshold, ]

filename <- paste0("diffmeth_DBP", treatment, ".csv.gz")
fwrite(out, filename)


#---- log file ----------------------------------------------------------------

filename <- paste0("diffmeth_stats_DBP", treatment, ".log")

sink(filename)

cat("==========================================\n")
cat(" Differential Methylation Summary\n")
cat("==========================================\n")
cat(" > Destrand        :", as.character(destrand), "\n")
cat(" > Treatment       :", treatment, "\n")
cat(" > Threshold       : abs(meth.diff) >", meth.diff_threshold, "\n")
cat(" > Total CpG sites :", scales::comma(nrow(data)), "\n")
cat("------------------------------------------\n")
cat("                         q<0.05     q<0.01\n")
cat(" All               :",
    sprintf("%10d %10d",
            sum(data$qvalue <= 0.05),
            sum(data$qvalue <= 0.01)), "\n")
cat(" |meth.diff| > 5%  :", 
    sprintf("%10d %10d", 
            sum(data$qvalue <= 0.05 & abs(data$meth.diff) > 5),
            sum(data$qvalue <= 0.01 & abs(data$meth.diff) > 5)), "\n")
cat(" |meth.diff| > 15% :",
    sprintf("%10d %10d", 
            sum(data$qvalue <= 0.05 & abs(data$meth.diff) > 15),
            sum(data$qvalue <= 0.01 & abs(data$meth.diff) > 15)), "\n")
cat("==========================================\n")

sink()