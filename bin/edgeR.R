#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# tutorial:
# https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf
# page 109
# https://github.com/shaghayeghsoudi/epigenomics/blob/main/DNAmethylation/edgeR/diff_methylation_paired_edgeR.r
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #


cat(paste(
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n",
  "Calculating differentially methylated regions w/ edgeR",
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
))

suppressPackageStartupMessages({
  library(edgeR)
  library(gtools)
  library(scales)
  library(rtracklayer)
  library(matrixStats)
})

sample_info <- read.csv("analysis/data/sample_info.csv")

# ~~ Import coverage data ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

# Create DEGList object
y <- readBismark2DGE(
  sample_info$coverage_file,
  sample.names = sample_info$id
)

count <- data.frame(
  import = nrow(y)
)

# ~~ Filtering and trimming ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

#
# Remove unassembled scaffolds, keep annotated chromosomes
#

chrom <- unique(y$genes$Chr)
chrom <- chrom[-grep("\\.", chrom)]
#chrom <- mixedsort(as.character(chrom))

keep <- y$genes$Chr %in% chrom
y <- y[keep, , keep.lib.sizes = FALSE]

count$post_chrom <- count$import - nrow(y)

cat(sprintf(
  " > Imported: %s CpG sites × %d samples\n",
  scales::comma(nrow(y)),
  nrow(sample_info)
))

#
# Filter out any non CpG-sites
#

cg_pos <- import("data/CpG_positions_mm39.bed.gz")

# Include both cytosines from CG-motifs from both the strands
cpg_ref <- c(
  paste0(seqnames(cg_pos), ":", start(cg_pos)),
  paste0(seqnames(cg_pos), ":", end(cg_pos))
)

loci_id <- paste0(y$genes$Chr, ":", y$genes$Locus)
keep <- loci_id %in% cpg_ref
y <- y[keep, , keep.lib.sizes = FALSE]

count$post_filter <- count$import  - nrow(y)

cat(sprintf(
  " > Post CpG-site filtering: %s CpG-sites (%s removed)\n",
  comma(nrow(y)),
  comma(sum(!keep))
))

#
# Remove samples w/ less coverage than min_cov (10 ???)
#

# Total coverage = Me + Un per sample per locus
Me <- y$counts[, grepl("-Me$", colnames(y$counts))]
Un <- y$counts[, grepl("-Un$", colnames(y$counts))]
coverage <- Me + Un

# Require minimum coverage in each sample
min_cov <- 10L
has_coverage <- rowAlls(coverage >= min_cov)

# Or more lenient: require min coverage in at least N samples per group
#has_coverage <- apply(coverage, 1, function(x) {
#   all(tapply(x, sample_info$treatment, function(g) sum(g >= min_cov)) >= 1L)
#})

has_both <- rowSums(Me) > 0 & rowSums(Un) > 0

y <- y[has_coverage & has_both, , keep.lib.sizes = FALSE]

count$post_low_cov <- count$import - nrow(y)

cat(sprintf(
	" > Post coverage (> %d reads) filtering: %s CpG-sites (%s removed)\n",
	min_cov,
	comma(nrow(y)),
	comma(sum(!has_coverage + !has_both))
))


# ~~ Library size ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

# From the edgeR tutorial: https://bioconductor.org/packages//release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf, page 110
# "A key difference between BS-seq and other sequencing data is that the pair of libraries holding the methylated and unmethylated reads for a particular sample are treated as a unit. To ensure that the methylated and unmethylated reads for the same sample are treated on the same scale, we need to set the library sizes to be equal for each pair of libraries. We set the library sizes for each sample to be the average of the total read counts for the methylated and unmethylated libraries"

lib_size <- 0.5 * y$samples$lib.size[grepl("-Me$", rownames(y$samples))] +
						0.5 * y$samples$lib.size[grepl("-Un$", rownames(y$samples))]
y$samples$lib.size <- rep(lib_size, each = 2)

cat(" > Library sizes equalized within Me/Un pairs.\n")
cat(sprintf(
  " > Lib.size range: %s – %s\n",
  comma(min(lib_size)),
  comma(max(lib_size))
))

# ~~ Model fitting ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

#
# Design setup
#

# Set as factors
sample_info$treatment <- as.factor(sample_info$treatment)
sample_info$batch <- as.factor(sample_info$batch)

design <- model.matrix(~ 0 + treatment, data = sample_info)
#design <- model.matrix(~ 0 + treatment + batch, data = sample_info)
design <- modelMatrixMeth(design)

# "Then we proceed to testing for differentially methylated CpG sites between different groups. We fit quasi NB GLM for all the CpG loci using the glmQLFit function."
fit <- glmQLFit(y, design)

cat(sprintf("Common dispersion: %.4f\n", fit$dispersion[1]))
cat(sprintf("BCV (sqrt common): %.3f\n", sqrt(fit$dispersion[1])))


# ~~ Transcript info ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

#
# Add transcript info
#

# TSS <- nearestTSS(y$genes$Chr, y$genes$Locus, species = "Mm")
# 
# y$genes$EntrezID <- TSS$gene_id
# y$genes$Symbol <- TSS$symbol
# y$genes$Strand <- TSS$strand
# y$genes$Distance <- TSS$distance
# y$genes$Width <- TSS$width
# head(y$genes)

#library(GenomicFeatures)
#
#txdb <- makeTxDbFromUCSC(genome = "mm39", tablename = "ncbiRefSeq")
#
## Get transcript-level TSS (start of each transcript, strand-aware)
#tx <- transcripts(txdb, columns = c("tx_name", "gene_id"))
#
## Get gene symbols via org.Mm.eg.db
#library(org.Mm.eg.db)
#gene_ids <- unlist(tx$gene_id)
#sym_map  <- select(org.Mm.eg.db, keys = gene_ids,
#                   columns = "SYMBOL", keytype = "ENTREZID")
#
## Build a GRanges of your CpG sites from the DGEList
#cpg_gr <- GRanges(seqnames = y$genes$Chr,
#                  ranges = IRanges(start = y$genes$Locus, width = 1))
#
## Find nearest transcript TSS for each CpG
#tss_gr <- resize(tx, width = 1, fix = "start")  # collapse to TSS position
#hits   <- nearest(cpg_gr, tss_gr)
#
## Attach to DGEList
#y$genes$nearest_gene <- sym_map$SYMBOL[match(gene_ids[hits], sym_map$ENTREZID)]
#y$genes$distance_tss <- distance(cpg_gr, tss_gr[hits])


# ~~ Differential methylation calculation ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

contr <- list()
contr$DBP10 <- makeContrasts(DBP10 = treatment10 - treatment0, levels = design)
contr$DBP100 <- makeContrasts(DBP100 = treatment100 - treatment0, levels = design)

lapply(contr, function(x) {
  qlf <- glmQLFTest(fit, contrast = x)
  print(summary(decideTests(qlf)))
})

# --

#contr <- makeContrasts(
#  DBP10 = treatment10 - treatment0,
#  DBP100 = treatment100 - treatment0,
#  levels = design
#)

#apply(contr, 2, function(x) {
#  qlf <- glmQLFTest(fit, contrast = x)
#  print(summary(decideTests(qlf)))
#})



#qlf <- glmQLFTest(fit, contrast = contr)


#foo <- function(fit) {
#  dat <- topTags(qlf, n = Inf, adjust.method = "BH")$table
#  dat$dmr_id <- rownames(dat)
#  dat$sign <- FALSE
#  dat$sign[dat$FDR <= 0.05 & abs(dat$logFC) > 0] <- TRUE
#  dat$type <- ifelse(dat$logFC > 0, "Up", "Down")
#  dat$coef <- coef
#}




# ~~ Functions ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

diff_meth_analysis <- function(gen){
	metadata <- meta[meta$gen %in% gen, ]
	metadata$treatment <- factor(metadata$treatment)

	files <- coverage_files[names(coverage_files) %in% metadata$id]

	# import all coverage files and create DEGList object
	y <- readBismark2DGE(files, sample.names = names(files))
	
	# keep only annotated chromosomes and sort
	chrom <- unique(y$genes$Chr)
	chrom <- chrom[-grep("\\.", chrom)]
	chrom <- mixedsort(as.character(chrom))
	y <- y[y$genes$Chr %in% chrom, ]
	y$genes$Chr <- factor(y$genes$Chr, levels = chrom)
	o <- order(y$genes$Chr, y$genes$Locus)
	y <- y[o, ]

	cat(paste(
		"\n~~ processing files ~~~~~~~~~~~~~~~~~~~~~~~~~\n",
		"Generation:\t", gen, "\n",
		"Num. samples:\t", length(files), "\n",
		"Num. CpG loci:\t", comma(nrow(y)),
		"\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
	))

	# ~~ filtering ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

	# calc methylated and un-methylated counts per CpG locus
	meth <- gl(2, 1, ncol(y), labels = c("Me", "Un"))
	Me <- y$counts[, meth == "Me"]
	Un <- y$counts[, meth == "Un"]
	coverage <- Me + Un

	# keep CpG locus w/ counts in all samples
	#keep1 <- rowSums(coverage > 0) == ncol(coverage)

	lowcount <- 10

	cat("\n Filtering samples with <", lowcount, "reads\n")

	# keep CpG locus w/ atleast "=lowcount" counts 
	# in half of samples per the group (0, 10, 100)
	groups <- c(0, 10, 100)
	keep2 <- sapply(groups, \(group){
		group <- metadata$treatment %in% group
		rowSums(coverage[, group] >= lowcount) >= ceiling(sum(group) / 2)
	})
	keep2 <- rowSums(keep2) == ncol(keep2)

	# HasBoth
	keep3 <- rowSums(Me) > 0 & rowSums(Un) > 0

	#keep <- keep1 & keep2 &	keep3
	keep <- keep2 &	keep3

	y <- y[keep, , keep.lib.sizes = FALSE]

	cat(paste(
		"\n",
		"# CpG post filtering:", round(sum(keep) / nrow(coverage) * 100, 2), "%",
		"(", comma(sum(keep)), "/", comma(nrow(coverage)), ")",
		"\n"
	))

}