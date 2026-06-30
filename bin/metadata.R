#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Generate metadata file w/ columns:
# id, treatment, batch, coverage_file
#
# The script takes in two arguments:
# project_metadata.csv, bad_samples.txt
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

# ~~ Arguements ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

#testing:
#project_metadata_file="misc/project_metadata.csv";bad_samples_file="misc/bad_samples.txt"

# Expect two arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Script needs two arguments! Usage: metadata.R <project_metadata.csv> <bad_samples.txt>")
}

project_metadata_file <- args[1]
bad_samples_file <- args[2]

cat(paste(
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n",
  " > Project metadata\t :", project_metadata_file, "\n",
  " > Bad samples\t\t :", bad_samples_file,
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
))

# ~~ Import project metadata ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

meta <- read.csv(project_metadata_file)

if (file.exists(bad_samples_file)){
  bad_samples <- readLines(bad_samples_file, warn = FALSE)
  meta <- meta[!meta$id %in% bad_samples, ]

  cat(sprintf(
    " > %d samples removed\n",
    length(bad_samples)
  ))
}


# ~~ Locate coverage files ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

files <- list.files(
  path = ".",
  pattern = "*.cov.gz",
  full.names = TRUE,
  recursive = TRUE
)

files <- normalizePath(files)

# Extract sample id
samples <- data.frame(
  id = sub(".*YD-4288-(\\d+).*", "\\1", files),
  coverage_file = files
)

# Set treatment and batch
rows <- match(meta$id, samples$id)
meta$coverage_file <- samples$coverage_file[rows]

# Only keep samples w/ a coverage
meta <- meta[!is.na(meta$coverage_file), ]


# ~~ Save metadata ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

filename <- "metadata.csv"

write.csv(
  meta,
  file = filename,
  row.names = FALSE,
  quote = FALSE
)

cat(sprintf(
  " > File (%s) with %s samples generated\n",
  filename,
  scales::comma(nrow(meta))
))