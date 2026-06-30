#!/usr/bin/env Rscript

#------------------------------------------------------------------------------
# Differential methylation analysis w/ methylKit
# Make complementary file for plotting percentage methylation levels
#
# Include only CpG-sites which are present in the diffmeth table, reduces
# computation by a lot
#
# > percentage methylation level
# > Beta-value: ranging from 0 to 1, used to measure the percentage of
# methylation.
# > M-value: log2 ratio of the intensity of methylated vs un-methylated
# REF: https://doi.org/10.1186/1471-2105-11-587
#
# container: ghcr.io/karlssonlaboratory/methylkit-env:4da78ad
# Computation heavy
# > 160GB memory
# > 10 cpu
#------------------------------------------------------------------------------

# Expect two arguments, resort to defaults otherwise
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) cat(" > No arguments supplied, using defaults...\n")

if (length(args) >= 1) {
  treatment <- as.numeric(strsplit(args[1], ",")[[1]])
} else {
  treatment <- 10
}

cores <- if (length(args) >= 2) as.numeric(args[2]) else 10
destrand <- if (length(args) >= 3) as.logical(args[3]) else FALSE

cat(sprintf(
  " > Treatment\t: %s\n > # Cores\t: %d\n > Destrand\t: %s\n",
  paste(treatment, collapse = " & "),
  cores,
  destrand
))


#------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(methylKit)
  library(data.table)
  library(gtools)
})

meta <- read.csv("metadata.csv")
meta <- meta[meta$treatment %in% c(0, treatment), ]

# Get DMR list
meth <- read.csv("diffmeth_table.csv.gz")
dmr_list <- unique(meth$dmr_id)


#---- Import coverage files ---------------------------------------------------

files <- list.files(
  path = ".",
  pattern = "*.cov.gz",
  full.names = TRUE
)

# use realpath
files <- normalizePath(files)

names(files) <- sub(".*YD-4288-(\\d+)_.*", "\\1", files)
files <- files[gtools::mixedorder(names(files))]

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

# Set treatment to not differentiate between groups. Causes problem during
# unite(), since DBP10 and DBP100 are tested separately there are CpG-sites
# which are only present in either of the doses. The unite() function requires
# atleast 1 observation per group.
obj@treatment <- rep(0, nrow(meta))

#---- Filtering & normalization -----------------------------------------------

# Filter reads
cat(" > Filtering...\n")
obj <- filterByCoverage(
  obj,
  lo.count = 10     # rm reads < 10
)

#==== not needed ==============================================================
# Normalisation, scaling factor between samples based on differences
# between median of coverage distribution
#cat(" > Normalizing...\n")
#obj <- normalizeCoverage(
#  obj,
#  method = "median"
#)
#==============================================================================

#---- Merge all samples into 1 object -----------------------------------------

cat(" > Merging coverage files...\n")
meth <- unite(obj, min.per.group = 1L, mc.cores = cores)

cat(" > Number CpG-sites after uniting:", scales::comma(nrow(meth)), "\n")

percMat <- percMethylation(meth)

dmr_id <- paste0("chr", getData(meth)$chr, ":", getData(meth)$start)
rownames(percMat) <- dmr_id

# Subset
percMat <- percMat[dmr_list, ]

cat(" > Saving matrix w/ methylation matrix\n")

filename <- "methylation_matrix.Rds"
saveRDS(percMat, file = filename)


#---- Done --------------------------------------------------------------------
filename <- paste0(
  "diffmeth_stats_DBP",
  paste(treatment, collapse = "."),
  ".log"
)

sink(filename)

cat("==========================================\n")
cat(" methylation_matrix.Rds\n")
cat("==========================================\n")
cat(" > Destrand        :", as.character(destrand), "\n")
cat(" > Treatment       :", paste(treatment, collapse = " & "), "\n")
cat(" > Total CpG sites :", scales::comma(nrow(percMat)), "\n")
cat("==========================================\n")

sink()