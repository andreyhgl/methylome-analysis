#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# make samplesheet for nf-core pipeline
#
# YD-4288-<number> holds the sample id, group by these as each sample is
# sequened several times and arrived in different folders
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

suppressPackageStartupMessages({
  library(gtools)
})

files <- list.files(
  path = "seqdata",
  pattern = "R1|R2",
  recursive = TRUE,
  full.names = TRUE
)

# use realpath
files <- normalizePath(files)

dat <- data.frame(
  id = sub(".*Sample_(YD-4288-\\d+).*", "\\1", files),
  file = basename(files),
  path = files
)

seq_id <- unique(dat$id)

samplesheet <- lapply(seq_id, function(id) {
  fastq <- dat[dat$id %in% id, ]

  data.frame(
    sample = id,
    fastq_1 = grep("R1", fastq$path, value = TRUE),
    fastq_2 = grep("R2", fastq$path, value = TRUE)
  )
})
samplesheet <- Reduce(function(x, y) rbind(x, y), samplesheet)
samplesheet <- samplesheet[mixedorder(samplesheet$sample, decreasing = TRUE), ]

filename <- "samplesheet.csv"

write.csv(
  samplesheet,
  file = filename,
  row.names = FALSE,
  quote = FALSE
)

cat(paste(
  "\n~~ samplesheet.R complete! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n",
  filename, "generated",
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n"
))