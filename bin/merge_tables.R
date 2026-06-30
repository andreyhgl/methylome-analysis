#!/usr/bin/env Rscript

#==============================================================================
# Merge the different treatments of differential methylation tables
# Add ensembl data to each DMR, each DMR get ±1000bp on each side
#
# Container:
# > docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121
#==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(gtools)
  library(GenomicRanges)
})


#--- Import datasets ----------------------------------------------------------
DBP10 <- fread("diffmeth_DBP10.csv.gz")
DBP100 <- fread("diffmeth_DBP100.csv.gz")
ens <- fread("ensembl_table.csv.gz")


#---- Merge into one dataframe ------------------------------------------------

merged <- merge(
  DBP10[, !"treatment"],
  DBP100[, !"treatment"],
  all = TRUE,
  by = c("dmr_id", "chr", "start", "end", "strand"),
  suffixes = c(".DBP10", ".DBP100")
)

chrom <- unique(ens$chr)

merged <- merged[chr %in% chrom, ]
merged <- merged[gtools::mixedsort(dmr_id), ]


#---- Add ensembl data --------------------------------------------------------

# Convert all DMRs to GRanges
gr_dmr <- GRanges(
  seqnames = merged$chr,
  ranges = IRanges(start = merged$start, end = merged$end)
)

# Extend ±1000bp
gr_dmr_ext <- gr_dmr + 1000

# Convert ensembl genes to GRanges
gr_ens <- GRanges(
  seqnames = ens$chr,
  ranges = IRanges(start = ens$start, end = ens$end),
  strand = ens$strand,
  gene_name = ens$gene_name
)

# Find all overlaps in one call
hits <- findOverlaps(gr_dmr_ext, gr_ens)

# Get ensembl row indices per DMR
dmr_ens_rows <- split(
  subjectHits(hits),
  queryHits(hits)
)

# Add ensembl info
idx <- as.integer(names(dmr_ens_rows))

# Now you can extract any columns from ens
merged$gene_id <- NA_character_
merged$gene_name <- NA_character_
merged$gene_type <- NA_character_
merged$gene_type2 <- NA_character_
merged$gene_info <- NA_character_

merged$gene_id[idx] <- sapply(dmr_ens_rows, function(r) {
  paste(ens$gene_id[r], collapse = ";")
})
merged$gene_name[idx] <- sapply(dmr_ens_rows, function(r) {
  paste(ens$gene_name[r], collapse = ";")
})
merged$gene_type[idx] <- sapply(dmr_ens_rows, function(r) {
  paste(ens$gene_type[r], collapse = ";")
})
merged$gene_type2[idx] <- sapply(dmr_ens_rows, function(r) {
  paste(ens$gene_type2[r], collapse = ";")
})
merged$gene_info[idx] <- sapply(dmr_ens_rows, function(r) {
  paste(ens$gene_info[r], collapse = ";")
})

# Re-order columns
setcolorder(merged, c(
  "gene_name",
  "chr",
  "start",
  "end",
  "strand",
  "dmr_id",
  "pvalue.DBP10", "pvalue.DBP100",
  "qvalue.DBP10", "qvalue.DBP100",
  "meth.diff.DBP10", "meth.diff.DBP100",
  "gene_type", "gene_type2", "gene_info", "gene_id",
  "type.DBP10", "type.DBP100"
))

filename <- "diffmeth_table.csv.gz"
fwrite(merged, file = filename)

#---- Done --------------------------------------------------------------------

sink("diffmeth_stats_table.log")

cat("==============================================\n")
cat(" > ", filename, "\n")
cat("==============================================\n")

cat(" > Only considoring DMRs w/ absolute meth diff > 15\n")
cat(sprintf("  %-30s %5s\n", "Total CpG sites:", scales::comma(nrow(merged))))
cat(sprintf("  %-30s %5s\n", "Significant DBP10 (q<0.05):", scales::comma(sum(merged$qvalue.DBP10 < 0.05, na.rm = TRUE))))
cat(sprintf("  %-30s %5s\n", "Significant DBP100 (q<0.05):", scales::comma(sum(merged$qvalue.DBP100 < 0.05, na.rm = TRUE))))

cat("----------------------------------------------\n")
cat("  Gene annotation:\n")
cat(sprintf("    %-35s %5s\n", "CpGs with gene overlap:", scales::comma(sum(!is.na(merged$gene_id)))))
cat(sprintf("    %-35s %5s\n", "CpGs without gene:", scales::comma(sum(is.na(merged$gene_id)))))
cat(sprintf("    %-35s %5s\n", "Unique genes:", scales::comma(length(unique(unlist(strsplit(na.omit(merged$gene_id), ";")))))))

cat("----------------------------------------------\n")
cat("  Gene types:\n")
biotypes <- unlist(strsplit(na.omit(merged$gene_type), ";"))
biotype_counts <- sort(table(biotypes), decreasing = TRUE)
for (bt in names(biotype_counts)) {
    cat(sprintf("    %-35s %5s\n", bt, scales::comma(biotype_counts[bt])))
}

cat("==============================================\n")

sink()