#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Generate gene annotation table to be used for edgeR
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

suppressPackageStartupMessages({
  library(GenomicFeatures)
  #library(rtracklayer)
})

txdb <- makeTxDbFromEnsembl(organism = "Mus musculus", release = 115)

# Keep annotated chromosomes
chromosomes <- grep(
  "^[^.]*$",
  seqlevels(txdb),
  value = TRUE
)
seqlevels(txdb, pruning.mode = "coarse") <- chromosomes





# _ _ _ _ _ _ _


# Download RefSeq gene and CpG island annotations from UCSC for mm39.
#
# Outputs BED files for use in the methylation pipeline:
#   - mm39_refseq_genes.bed        : full gene bodies
#   - mm39_refseq_promoters.bed    : promoter regions (TSS ± window)
#   - mm39_refseq_exons.bed        : exonic regions
#   - mm39_refseq_introns.bed      : intronic regions
#   - mm39_cpg_islands.bed         : CpG islands
#   - mm39_cpg_shores.bed          : CpG shores (2kb flanking islands)
#   - mm39_cpg_shelves.bed         : CpG shelves (2kb flanking shores)
#
# Requirements:
#   BiocManager::install(c("GenomicFeatures", "rtracklayer", "GenomicRanges"))
#
# Usage:
#   Rscript download_annotations.R [output_dir] [promoter_upstream] [promoter_downstream]
#
# Defaults:
#   output_dir           = "."
#   promoter_upstream    = 2000 (bp upstream of TSS)
#   promoter_downstream  = 500  (bp downstream of TSS)

library(GenomicFeatures)
library(rtracklayer)
library(GenomicRanges)

args <- commandArgs(trailingOnly = TRUE)

output_dir    <- if (length(args) >= 1) args[1] else "."
promo_up      <- if (length(args) >= 2) as.integer(args[2]) else 2000L
promo_down    <- if (length(args) >= 3) as.integer(args[3]) else 500L

genome_build  <- "mm39"
shore_width   <- 2000L
shelf_width   <- 2000L

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("═══ Download UCSC Annotations for", genome_build, "═══\n\n")

# ── Helper: GRanges → BED data.frame ────────────────────────────────────────

gr_to_bed <- function(gr, name_col = NULL) {
    df <- data.frame(
        chr   = as.character(seqnames(gr)),
        start = start(gr) - 1L,    # BED is 0-based
        end   = end(gr),
        stringsAsFactors = FALSE
    )
    if (!is.null(name_col) && name_col %in% colnames(mcols(gr))) {
        df$name <- mcols(gr)[[name_col]]
    } else if (!is.null(names(gr))) {
        df$name <- names(gr)
    } else {
        df$name <- paste0("region_", seq_len(nrow(df)))
    }
    if ("strand" %in% colnames(mcols(gr)) || length(strand(gr)) > 0) {
        s <- as.character(strand(gr))
        df$score  <- 0L
        df$strand <- ifelse(s %in% c("+", "-"), s, ".")
    }
    df
}

write_bed <- function(gr, filepath, name_col = NULL, sort = TRUE) {
    df <- gr_to_bed(gr, name_col)
    if (sort) df <- df[order(df$chr, df$start), ]
    write.table(df, file = filepath, sep = "\t",
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    cat(sprintf("  Written: %s (%s regions)\n", filepath,
                format(nrow(df), big.mark = ",")))
}

# ═══════════════════════════════════════════════════════════════════════════════
# PART 1: RefSeq Gene Annotations
# ═══════════════════════════════════════════════════════════════════════════════

cat("Downloading RefSeq gene models from UCSC (this may take a few minutes)...\n")

txdb <- makeTxDbFromUCSC(
    genome  = genome_build,
    tablename = "ncbiRefSeq"
)

cat("TxDb created.\n\n")

# ── Gene bodies ──────────────────────────────────────────────────────────────

cat("Extracting gene features...\n")

genes_gr <- genes(txdb)
cat(sprintf("  Genes: %s\n", format(length(genes_gr), big.mark = ",")))

write_bed(
    genes_gr,
    file.path(output_dir, paste0(genome_build, "_refseq_genes.bed")),
    name_col = "gene_id"
)

# ── Promoters ────────────────────────────────────────────────────────────────

cat(sprintf("  Promoters: TSS -%d to +%d bp\n", promo_up, promo_down))

promoters_gr <- promoters(txdb, upstream = promo_up, downstream = promo_down)

# Collapse overlapping promoters from different transcripts of the same gene
promoters_gr <- reduce(promoters_gr)

cat(sprintf("  Promoter regions (merged): %s\n",
    format(length(promoters_gr), big.mark = ",")))

write_bed(
    promoters_gr,
    file.path(output_dir, paste0(genome_build, "_refseq_promoters.bed"))
)

# ── Exons ────────────────────────────────────────────────────────────────────

exons_gr <- exons(txdb)
exons_gr <- reduce(exons_gr)  # merge overlapping exons

cat(sprintf("  Exons (merged): %s\n", format(length(exons_gr), big.mark = ",")))

write_bed(
    exons_gr,
    file.path(output_dir, paste0(genome_build, "_refseq_exons.bed"))
)

# ── Introns ──────────────────────────────────────────────────────────────────
# Introns = gene bodies minus exons

introns_gr <- setdiff(genes_gr, exons_gr)

cat(sprintf("  Introns (gene body - exons): %s\n",
    format(length(introns_gr), big.mark = ",")))

write_bed(
    introns_gr,
    file.path(output_dir, paste0(genome_build, "_refseq_introns.bed"))
)

# ═══════════════════════════════════════════════════════════════════════════════
# PART 2: CpG Islands, Shores, and Shelves
# ═══════════════════════════════════════════════════════════════════════════════

cat("\nDownloading CpG island track from UCSC...\n")

session <- browserSession()
genome(session) <- genome_build

cpg_table <- getTable(ucscTableQuery(session, track = "cpgIslandExt", table = "cpgIslandExt"))

cat(sprintf("  CpG islands downloaded: %s\n",
    format(nrow(cpg_table), big.mark = ",")))

# Convert to GRanges
cpg_islands <- GRanges(
    seqnames = cpg_table$chrom,
    ranges   = IRanges(start = cpg_table$chromStart + 1L, end = cpg_table$chromEnd),
    name     = cpg_table$name
)

# ── CpG Islands ──────────────────────────────────────────────────────────────

write_bed(
    cpg_islands,
    file.path(output_dir, paste0(genome_build, "_cpg_islands.bed")),
    name_col = "name"
)

# ── CpG Shores (2kb flanking islands) ────────────────────────────────────────
# Shores = regions within 2kb of an island but not overlapping an island

# Get chromosome sizes to prevent flanking past chromosome boundaries
chrom_info <- getTable(ucscTableQuery(session, track = "chromInfo", table = "chromInfo"))
seqlengths_vec <- setNames(chrom_info$size, chrom_info$chrom)

# Only keep chromosomes present in our island set
common_chroms <- intersect(as.character(seqnames(cpg_islands)), names(seqlengths_vec))
seqlengths(cpg_islands) <- seqlengths_vec[seqlevels(cpg_islands)]

cpg_flanks <- trim(resize(cpg_islands, width = width(cpg_islands) + 2 * shore_width,
                          fix = "center"))
cpg_shores <- setdiff(cpg_flanks, cpg_islands)

cat(sprintf("  CpG shores (%d bp flanking): %s regions\n",
    shore_width, format(length(cpg_shores), big.mark = ",")))

write_bed(
    cpg_shores,
    file.path(output_dir, paste0(genome_build, "_cpg_shores.bed"))
)

# ── CpG Shelves (next 2kb beyond shores) ────────────────────────────────────
# Shelves = regions within 2-4kb of an island

cpg_outer <- trim(resize(cpg_islands, width = width(cpg_islands) + 2 * (shore_width + shelf_width),
                         fix = "center"))
cpg_shelves <- setdiff(cpg_outer, cpg_flanks)

cat(sprintf("  CpG shelves (%d bp beyond shores): %s regions\n",
    shelf_width, format(length(cpg_shelves), big.mark = ",")))

write_bed(
    cpg_shelves,
    file.path(output_dir, paste0(genome_build, "_cpg_shelves.bed"))
)

# ═══════════════════════════════════════════════════════════════════════════════
# Summary
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n── Summary ──\n")
cat(sprintf("  Genome:     %s\n", genome_build))
cat(sprintf("  Output dir: %s\n", output_dir))
cat("\n  Files created:\n")

bed_files <- list.files(output_dir, pattern = paste0("^", genome_build, ".*\\.bed$"))
for (f in sort(bed_files)) {
    n_lines <- length(readLines(file.path(output_dir, f)))
    cat(sprintf("    %-35s %s regions\n", f, format(n_lines, big.mark = ",")))
}

cat("\nDone.\n")