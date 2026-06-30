#!/usr/bin/env Rscript

#------------------------------------------------------------------------------
# Generate a mutagenesis analysis report from a SnpEff-annotated multi-sample
# VCF file produced by BS-SNPer.
#
# > Usage:
#   Rscript mutagenesis_report.R \
#     --vcf merged.ann.vcf.gz \
#     --metadata metadata.csv
#
# > Metadata CSV should have columns: sample, group
#   sample,group
#   YD-4288-1,0
#   YD-4288-2,10
#   YD-4288-3,100
#
# > Container:
#   docker://ghcr.io/karlssonlaboratory/variant_call:c12365a
#------------------------------------------------------------------------------


suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)

  # https://github.com/knausb/vcfR
  library(vcfR)
})


#---- Parse arguments ---------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Defaults
vcf_file  <- "merged.ann.vcf.gz"
metadata_file <- "metadata.csv"

for (i in seq_along(args)) {
  if (args[i] == "--vcf")      vcf_file  <- args[i + 1]
  if (args[i] == "--metadata") metadata_file <- args[i + 1]
}


#---- Import dataset ----------------------------------------------------------
cat(" > Reading metadata...\n")

meta <- read.csv(metadata_file)
meta$NGI_ID <- paste0("YD-4288-", meta$id)


#==== QUICK FIX ====
meta$ref_id <- meta$group
meta$group <- meta$treatment
#===================


cat(" > Reading VCF...\n")

vcf <- read.vcfR(vcf_file, verbose = FALSE)

cat(" > Variants loaded :", scales::comma(nrow(vcf@fix)), "\n")
cat(" > Samples in VCF  :", ncol(vcf@gt) - 1, "\n\n")


#---- Extract genotypes -------------------------------------------------------
gt_matrix <- extract.gt(vcf, element = "GT")

# Build variant table
fix_dt <- as.data.table(vcf@fix[, c("CHROM", "POS", "REF", "ALT", "QUAL")])
fix_dt[, POS := as.integer(POS)]
fix_dt[, QUAL := as.numeric(QUAL)]

# Extract SnpEff ANN field
info <- vcf@fix[, "INFO"]
extract_ann_field <- function(info_str, field_idx) {
  ann <- sub(".*ANN=([^;]+).*", "\\1", info_str)
  if (ann == info_str) NA_character_  # no ANN field
  first_ann <- strsplit(ann, ",")[[1]][1]
  fields <- strsplit(first_ann, "\\|")[[1]]
  if (length(fields) >= field_idx) fields[field_idx] else NA_character_
}

cat(" > Extracting SnpEff annotations...\n")
fix_dt[, effect   := sapply(info, extract_ann_field, field_idx = 2)]
fix_dt[, impact   := sapply(info, extract_ann_field, field_idx = 3)]

# gene name
fix_dt[, gene     := sapply(info, extract_ann_field, field_idx = 4)]
fix_dt[, feature  := sapply(info, extract_ann_field, field_idx = 7)]
fix_dt[, hgvs_c   := sapply(info, extract_ann_field, field_idx = 10)]
fix_dt[, hgvs_p   := sapply(info, extract_ann_field, field_idx = 11)]


#---- Classify variants as shared or private ----------------------------------
# Private variant — present in only 1 sample.
# These could be somatic mutations induced by the exposure.
# They could also be rare germline variants or sequencing errors, but if
# exposed samples have significantly more of them than controls, that's
# evidence of mutagenesis.
# Shared variant — present in 2 or more samples.
# These are almost certainly germline — inherited DNA variants that the animals
# already had before any treatment. They're not caused by the exposure.

cat(" > Classifying shared vs private variants...\n")

has_variant <- function(gt) {
  !is.na(gt) & gt != "0/0" & gt != "./." & gt != "."
}

carrier_count <- apply(gt_matrix, 1, function(row) sum(has_variant(row)))
fix_dt[, n_carriers := carrier_count]
fix_dt[, variant_class := ifelse(n_carriers == 1, "private", "shared")]

# Identify carrier sample for private variants
identify_carrier <- function(row_idx) {
  row <- gt_matrix[row_idx, ]
  carriers <- names(row)[has_variant(row)]
  if (length(carriers) == 1) carriers else NA_character_
}

fix_dt[, carrier := sapply(seq_len(nrow(gt_matrix)), identify_carrier)]

# Merge group info
fix_dt <- merge(fix_dt, meta, by.x = "carrier", by.y = "NGI_ID", all.x = TRUE)

cat(sprintf(
  " + Total variants   : %s\n",
  scales::comma(nrow(fix_dt))
))
cat(sprintf(
  " + Shared variants  : %s\n",
  scales::comma(sum(fix_dt$variant_class == "shared"))
))
cat(sprintf(
  " + Private variants : %s\n",
  scales::comma(sum(fix_dt$variant_class == "private"))
))


#---- Mutation type classification (complement-collapsed) ---------------------
complement <- c(A = "T", T = "A", C = "G", G = "C")
classify_mutation <- function(ref, alt) {
  alt <- sub(",.*", "", alt)  # take first ALT if multi-allelic
  if (ref %in% c("A", "G")) {
    ref <- complement[ref]
    alt <- complement[alt]
  }
  paste0(ref, ">", alt)
}
fix_dt[, mutation_type := mapply(classify_mutation, REF, ALT)]


#---- TABLE 1: Variant overview -----------------------------------------------
cat("Generating Table 1: Variant overview...\n")

overview <- fix_dt[, .(
  total_variants   = .N,
  shared_variants  = sum(variant_class == "shared"),
  private_variants = sum(variant_class == "private")
)]

# Per-group private variant summary
group_summary <- fix_dt[variant_class == "private" & !is.na(group), .(
  n_private  = .N,
  n_samples  = uniqueN(carrier),
  mean_per_sample = round(.N / uniqueN(carrier), 1)
), by = group]

fwrite(overview, file = "table1_variant_overview.tsv")
fwrite(group_summary, file = "table1_group_summary.tsv")


#---- FIGURE 1: Mutation burden per group -------------------------------------
# Use Kruskal-Wallis test, works for non-parametric data, Uses ranks from
# smallest to highest.
# Non-parametric: do not require normal distribution (one way-ANOVA works for
# parametric data).

cat("Generating Figure 1: Mutation burden...\n")

# Count private variants per sample
burden <- fix_dt[variant_class == "private" & !is.na(carrier), .N, by = carrier]
setnames(burden, c("sample", "n_private"))

# Add samples with zero private variants
all_samples <- data.table(sample = meta$NGI_ID)
burden <- merge(all_samples, burden, by = "sample", all.x = TRUE)
burden[is.na(n_private), n_private := 0]


#==== QUICK FIX ====
meta$sample <- meta$NGI_ID
burden <- merge(burden, meta, by = "sample", all.x = TRUE)
#===================


# Order groups logically
if (all(c("0", "10", "100") %in% burden$group)) {
  burden[, group := factor(group, levels = c("0", "10", "100"))]
}

# Statistical test
kw <- kruskal.test(n_private ~ group, data = burden)
kw_label <- sprintf("Kruskal-Wallis p = %.4f", kw$p.value)

pdf("fig1_mutation_burden.pdf", width = 6, height = 5)
ggplot(burden, aes(x = group, y = n_private, fill = group)) +
  stat_boxplot(geom = "errorbar", width = 0.2) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(shape = 21, size = 2, width = 0.1, height = 0, alpha = 0.8) +
  labs(
    title = "Private variant burden per group",
    subtitle = kw_label,
    x = "Group",
    y = "Number of private variants"
  ) +
  theme_linedraw(base_size = 13) +
  theme(legend.position = "none")
dev.off()

# Save burden data
fwrite(burden, file = "private_variant_counts.tsv")


#---- FIGURE 2: Mutational spectrum by group ----------------------------------
cat("Generating Figure 2: Mutational spectrum...\n")

mut_order  <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
mut_colors <- c(
  "C>A" = "#1EBFF0",
  "C>G" = "#000000",
  "C>T" = "#E62725",
  "T>A" = "#CBCACB",
  "T>C" = "#A1CF64",
  "T>G" = "#EDC8C5"
)

private_dt <- fix_dt[variant_class == "private" & !is.na(group)]

spectrum <- private_dt[, .N, by = .(group, mutation_type)]
spectrum[, proportion := N / sum(N), by = group]
spectrum[, mutation_type := factor(mutation_type, levels = mut_order)]

if (all(c("0", "10", "100") %in% spectrum$group)) {
  spectrum[, group := factor(group, levels = c("0", "10", "100"))]
}

pdf("fig2_mutation_spectrum.pdf", width = 9, height = 5)
ggplot(spectrum, aes(x = mutation_type, y = proportion, fill = mutation_type)) +
  geom_col() +
  facet_wrap(~group) +
  scale_fill_manual(values = mut_colors) +
  labs(
    title = "Mutational spectrum of private variants",
    subtitle = "Note: C>T may be undercalled due to bisulfite/enzymatic conversion",
    x = "Mutation type",
    y = "Proportion"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
dev.off()

# Save spectrum data
fwrite(spectrum, file = "mutation_spectrum.tsv")


#---- FIGURE 3: Functional impact distribution --------------------------------
cat("Generating Figure 3: Functional impact...\n")

impact_order  <- c("HIGH", "MODERATE", "LOW", "MODIFIER")
impact_colors <- c(
  HIGH = "#D32F2F",
  MODERATE = "#FF9800",
  LOW = "#4CAF50",
  MODIFIER = "#90A4AE"
)

# All variants: impact distribution
impact_all <- fix_dt[!is.na(impact), .N, by = .(variant_class, impact)]
impact_all[, impact := factor(impact, levels = impact_order)]

pdf("fig3a_impact_all_variants.pdf", width = 7, height = 5)
ggplot(impact_all, aes(x = impact, y = N, fill = impact)) +
  geom_col() +
  facet_wrap(~variant_class, scales = "free_y") +
  scale_fill_manual(values = impact_colors) +
  labs(
    title = "SnpEff functional impact: shared vs private variants",
    x = "Impact",
    y = "Count"
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none")
dev.off()

# Private variants: impact by group
impact_group <- private_dt[!is.na(impact), .N, by = .(group, impact)]
impact_group[, proportion := N / sum(N), by = group]
impact_group[, impact := factor(impact, levels = impact_order)]

if (all(c("0", "10", "100") %in% impact_group$group)) {
  impact_group[, group := factor(group, levels = c("0", "10", "100"))]
}

pdf("fig3b_impact_by_group.pdf", width = 8, height = 5)
ggplot(impact_group, aes(x = impact, y = proportion, fill = impact)) +
  geom_col() +
  facet_wrap(~group) +
  scale_fill_manual(values = impact_colors) +
  labs(
    title = "Functional impact of private variants by group",
    x = "Impact",
    y = "Proportion"
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none")
dev.off()

fwrite(impact_group, file = "impact_by_group.tsv")


#---- TABLE 2: HIGH impact variants -------------------------------------------
cat("Generating Table 2: HIGH impact variants...\n")

high_impact <- fix_dt[impact == "HIGH", .(
  CHROM, POS, REF, ALT, gene, effect, hgvs_p,
  variant_class, carrier, group, QUAL
)]

fwrite(high_impact, file = "table2_high_impact_variants.tsv")
cat("HIGH impact variants found:", nrow(high_impact), "\n")


#---- FIGURE 4: Genomic distribution of private variants ----------------------
cat("Generating Figure 4: Genomic distribution...\n")

chrom_counts <- private_dt[, .N, by = .(CHROM, group)]

# Sensible chromosome order
chrom_levels <- c(as.character(1:19), "X", "Y", "MT")
chrom_counts[, CHROM := factor(CHROM, levels = chrom_levels)]
chrom_counts <- chrom_counts[!is.na(CHROM)]

if (all(c("0", "10", "100") %in% chrom_counts$group)) {
  chrom_counts[, group := factor(group, levels = c("0", "10", "100"))]
}

pdf("fig4_chromosome_distribution.pdf", width = 12, height = 5)
ggplot(chrom_counts, aes(x = CHROM, y = N, fill = group)) +
  geom_col(position = "dodge") +
  labs(
    title = "Chromosomal distribution of private variants",
    x = "Chromosome",
    y = "Count",
    fill = "Group"
  ) +
  theme_bw(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

#---- FIGURE 5: Top affected genes --------------------------------------------
cat("Generating Figure 5: Top affected genes...\n")

gene_counts <- private_dt[
  !is.na(gene) & gene != "" & impact %in% c("HIGH", "MODERATE"),
  .N,
  by = .(gene, group)
]

top_genes <- gene_counts[, .(total = sum(N)), by = gene][order(-total)][1:min(20, .N)]
gene_counts_top <- gene_counts[gene %in% top_genes$gene]
gene_counts_top[, gene := factor(gene, levels = rev(top_genes$gene))]

if (all(c("0", "10", "100") %in% gene_counts_top$group)) {
  gene_counts_top[, group := factor(group, levels = c("0", "10", "100"))]
}

pdf("fig5_top_affected_genes.pdf", width = 8, height = 7)
ggplot(gene_counts_top, aes(x = N, y = gene, fill = group)) +
  geom_col(position = "dodge") +
  labs(
    title = "Top genes with HIGH/MODERATE impact private variants",
    x = "Number of variants",
    y = "Gene",
    fill = "Group"
  ) +
  theme_bw(base_size = 13)
dev.off()


#---- Statistical summary -----------------------------------------------------
cat("\nGenerating statistical summary...\n")

results <- list()

# Kruskal-Wallis
results$kruskal_wallis_p <- kw$p.value

# Pairwise Wilcoxon tests
groups <- levels(burden$group)
if (is.null(groups)) groups <- unique(burden$group)

for (i in seq_along(groups)) {
  for (j in seq_along(groups)) {
    if (j > i) {
      g1 <- burden[group == groups[i], n_private]
      g2 <- burden[group == groups[j], n_private]
      if (length(g1) >= 2 && length(g2) >= 2) {
        wt <- wilcox.test(g1, g2, exact = FALSE)
        label <- paste0("wilcox_", groups[i], "_vs_", groups[j])
        results[[label]] <- wt$p.value
      }
    }
  }
}

# Dose-response: Jonckheere-Terpstra trend test (if available)
tryCatch({
  library(clinfun)
  if (is.factor(burden$group)) {
    jt <- jonckheere.test(burden$n_private, as.numeric(burden$group), alternative = "increasing")
    results$jonckheere_trend_p <- jt$p.value
    cat("Jonckheere trend test p-value:", jt$p.value, "\n")
  }
}, error = function(e) {
  cat("Note: clinfun package not available, skipping Jonckheere trend test\n")
  cat("Install with: install.packages('clinfun')\n")
})

res_dt <- data.table(
  test = names(results),
  p_value = unlist(results)
)
fwrite(res_dt, file = "statistical_tests.tsv")


#---- SNP blacklist for methylation filtering (Path 1) ------------------------
cat("Generating SNP blacklist BED...\n")

blacklist <- fix_dt[, .(
  CHROM,
  start = POS - 1,
  end = POS,
  variant = paste0(REF, ">", ALT)
)]
fwrite(blacklist, file = "snp_blacklist.bed", sep = "\t", col.names = FALSE)


#---- Done --------------------------------------------------------------------
cat("\n========================================\n")
cat("Mutagenesis report complete!\n")
cat("========================================\n")
cat("Tables:\n")
cat("  table1_variant_overview.tsv\n")
cat("  table1_group_summary.tsv\n")
cat("  table2_high_impact_variants.tsv\n")
cat("  statistical_tests.tsv\n")
cat("  private_variant_counts.tsv\n")
cat("  snp_blacklist.bed\n")
cat("\nFigures:\n")
cat("  fig1_mutation_burden.pdf\n")
cat("  fig2_mutation_spectrum.pdf\n")
cat("  fig3a_impact_all_variants.pdf\n")
cat("  fig3b_impact_by_group.pdf\n")
cat("  fig4_chromosome_distribution.pdf\n")
cat("  fig5_top_affected_genes.pdf\n")