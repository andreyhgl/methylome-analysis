#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# The CG motif position is saved into "CpG_positions_mm39.bed.gz"
# Note that on the reverse strand the CG motif is inverted,
# hence the position + 1bp (range 2bp) are viable positions.
#
# BED-format is 0-based and half-open: start = inclusive, end = exclusive
# - - - - - - - - - - - - - -
# > Sequence:  A  T  C  G  G
# > 1-based:   1  2  3  4  5
# > 0-based:   0  1  2  3  4
# - - - - - - - - - - - - - -
# Base at position 5:
# > # 1-based (GRanges)
# > start = 5, end = 5
# > 0-based half-open (BED)
# > start = 4, end = 5
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

suppressPackageStartupMessages({
  library(BSgenome.Mmusculus.UCSC.mm39)
  library(GenomicRanges)
  #library(readr)
})

motif <- "CG"
genome <- BSgenome.Mmusculus.UCSC.mm39

# Extract the motifs
cat(" > Extracting ", motif, "-motifs", "\n", sep ="")
cg_pos <- vmatchPattern("CG", genome)

# Keep only annotated chromosomes
chromosomes <- grep(
  "chr(M|MT|X|Y|\\d|1\\d|2\\d)$",
  seqnames(genome),
  value = TRUE
)
seqlevels(cg_pos, pruning.mode = "coarse") <- chromosomes

# change name of mitochodrial chromosome
seqlevels(cg_pos) <- gsub("chr", "", seqlevels(cg_pos))
seqlevels(cg_pos)[seqlevels(cg_pos) == "M"] <- "MT"

# Save as BED-format w/o strand info
if (!dir.exists("data")) dir.create("data")

filename <- "CpG_positions_mm39.bed.gz"
rtracklayer::export(cg_pos, file.path("data", filename), format = "bed", ignore.strand = TRUE)

#import with:
#cg_pos <- rtracklayer::import("CpG_positions_mm39.bed.gz") 

cat(paste(
  "\n ~~ cg_pos.R complete! ~~~~~~~~~~~~~~~~~~~~\n",
  " > Output\t:", filename, "\n",
  " > # CpG-sites\t:", scales::comma(length(cg_pos)),
  "\n ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n"
))