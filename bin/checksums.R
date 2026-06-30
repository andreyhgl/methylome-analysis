#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Checksum of sequencing files
#
# expects sequencing files inside seqdata/
# expects md5 located somewhere inside seqdata/ also
# require R version 4.0.0 or higher
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

arg <- commandArgs(trailingOnly = TRUE)
subfolder <- if (length(arg) > 0) arg[1] else ""
folder <- file.path("seqdata", subfolder)

cat("\n > Checksum running for:", folder, "\n\n")

library(tools)

# find all files to checksum
files <- list.files(
  folder,
  pattern = "*fastq.gz",
  recursive = TRUE,
  full.names = TRUE
)

# use realpath
files <- normalizePath(files)

# import checksums from uploads
checksums <- list.files(
  folder,
  pattern = ".md5",
  recursive = TRUE,
  full.names = TRUE
)
checksums <- lapply(checksums, read.table)
checksums <- Reduce(function(x, y) rbind(x, y), checksums)
colnames(checksums) <- c("hash", "path")
checksums <- checksums[grepl("*fastq.gz", checksums$path), ]
checksums$check <- FALSE

# Checksum files and compare to upload
for (file in files){
  md5 <- md5sum(file)

  rows <- basename(checksums$path) %in% basename(file)

  sumcheck <- md5 == checksums$hash[rows]

  checksums$check[rows] <- sumcheck

  # \u2713 = checkmark
  cat(paste(
    "\r >",
    sprintf("[%s]", ifelse(sumcheck, "\u2713", " ")),
    format(Sys.time(), "%H:%M:%S"),
    " | ", basename(file), "\n"
  ))

  # Add progress bar:
  # https://www.rdocumentation.org/packages/utils/versions/3.6.2/topics/txtProgressBar
  # Add elipsed time per md5 check to output
}

filename <- paste0(
  folder,
  Sys.Date(),
  "_checksums_",
  ifelse(all(checksums$check), "ALL_OK", "receipt"),
  ".txt"
)

# Save checksum receipt
write.table(
  checksums,
  file = filename,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat(paste(
  "\n ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n",
  " > checksums.R complete!\n",
  ifelse(all(checksums$check), " All samples checked out", paste(" Some files corrupt, inspect", filename)),
  "\n\n ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n"
))