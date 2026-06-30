#!/usr/bin/env Rscript

#------------------------------------------------------------------------------
# Calculate sequencing depth:
# - genome-wide
# - CpG-site
#
# Requires coverage files (*.cov.gz) in root
#
# Container: ghcr.io/karlssonlaboratory/variant_call:530cf28
#
# Usage:
# Rscript seq_depth.R --cov_files results/bismark/methylation_calls/methylation_coverage/
#------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

# default arguments, assumes coverage files path is supplied
cov_files <- "."

for (i in seq_along(args)) {
  if (args[i] == "--cov_files") vcf_file  <- args[i + 1]
}


#---- code --------------------------------------------------------------------
files <- list.files(
  path = cov_files,
  pattern = "*.cov.gz",
  full.names = TRUE,
  recursive = TRUE
)

import_files <- function(file) {
  cat(sprintf(" $ %s\n", basename(file)))

  cov <- fread(
    file,
    col.names = c("chr", "start", "end", "meth_pct", "count_Me", "count_Un")
  )
  cov[, depth := count_Me + count_Un]

  # calculate the stats
  cov[, .(
    sample = sub("(YD-\\d+-\\d+).*", "\\1", basename(file)),
    median_depth = median(depth),
    mean_meth_pct = mean(meth_pct)
  )]
}

cat(" > Importing files ...\n")
res <- lapply(files, import_files)
res <- do.call(rbind, res)

stats <- res[, .(
  mean_depth = mean(median_depth),
  sd_depth = sd(median_depth),
  mean_meth_pct = mean(mean_meth_pct),
  sd_meth_pct = sd(mean_meth_pct)
)]

filename <- "sequencing_depth_CpG-sites.csv"

fwrite(stats, file = filename)


#---- Done --------------------------------------------------------------------

cat("\n~~~~~~~~~~~~~~~~~~~~\n")
cat(sprintf(
  " > File (%s) generated\n",
  filename
))
cat("~~~~~~~~~~~~~~~~~~~~\n")