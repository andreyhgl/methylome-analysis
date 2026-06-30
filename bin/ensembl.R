#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  #TESTING, species="mouse";mart_version="115"
  stop("Usage: Rscript ensembl.R <species> <mart_version>", call. = FALSE)
}

species <- args[1]
mart_version <- args[2]

cat(paste(
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n",
  "Download the gene info from the ensembl database\n\n",
  " > only keep the annotated chromosomes\n",
  " > Species:\t\t", species, "\n",
  " > Biomart version:\t", mart_version,
  "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
))

suppressPackageStartupMessages({
  library(biomaRt)
  library(gtools)
  library(data.table)
  library(scales)
})


#oras://community.wave.seqera.io/library/r-biomartr_r-gtools_r-readr_r-scales:9732925029eac35c

if (species == "mouse") organism_dataset <- "mmusculus_gene_ensembl"
if (species == "human") organism_dataset <- "hsapiens_gene_ensembl"

get_ensembl <- function(organism_dataset, mart_version){
  # listEnsembl() # list available datasets
  # ver <- listEnsembl()
  # ver <- unlist(strsplit(ver$version[1], " "))[3]
  # mart <- useEnsembl(biomart="genes") # download all gene lists
  # searchDatasets(mart=mart, pattern="mus") # identify house mouse dataset
  # mart <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl")
  # listAttributes(mart) # list of available attributes

  # get mart
  mart <- useEnsembl(
    biomart = "genes",
    dataset = organism_dataset,
    version = mart_version,
    verbose = TRUE
  ) 

  # columns to import
  cols <- c(
    "external_gene_name",
    "chromosome_name",
    "start_position",
    "end_position",
    "strand",
    "description",
    "gene_biotype",
    "ensembl_gene_id",
    "entrezgene_id"
  )

  # import & sort columns
  ens <- getBM(
    mart = mart, 
    attributes = cols,
    verbose = TRUE
  )
  ens <- ens[, cols]

  cat("\n > Building ensembl table...\n")

  # Custom naming, do not use
  colnames(ens) <- c(
    "gene_name",
    "chr",
    "start",
    "end",
    "strand",
    "gene_info",
    "gene_type",
    "gene_id",
    "entrez_id"
  )

  # Only one entrez ID per ensembl ID, use the first
  ens <- ens[!duplicated(ens$gene_id), ]

  ens$chr <- paste0("chr", ens$chr)
  ens$strand <- ifelse(ens$strand > 0, "+", "-")
  ens$size <- ens$end - ens$start
  
  # only save annotated chromosomes
  chrom <- grep("[.]", unique(ens$chr), value = TRUE)
  ens <- subset(ens, !chr %in% chrom)
  
  # sort chromosomes
  ens <- ens[mixedorder(paste0(ens$chr, "_", ens$start)), ]

  # remove un-needed info in gene_info column
  ens$gene_info <- sapply(ens$gene_info, function(x){gsub(" \\[.*\\]", "", x)})

  # reduce gene types ~~~~~~~~~~~~
  
  # collapse pseudogenes
  ens$gene_type2 <- ens$gene_type
  rows <- grep("pseudo", ens$gene_type2)
  ens$gene_type2[rows] <- "pseudogene"
  rows <- ens$gene_type %in% c(
    "snoRNA", "misc_RNA", "sRNA", "scaRNA", "snoRNA",
    "snRNA", "scRNA")
  ens$gene_type2[rows] <- "ncRNA"

  # 400+ IG / TR genes hid in protein coding
  #rows <- grep("_gene", ens$gene_type2)
  #ens$gene_type2[rows] <- "protein_coding"

  rows <- grep("_gene", ens$gene_type2)
  ens$gene_type2[rows] <- "protein_coding"

  ens <- ens[, c(
    "gene_name",
    "chr",
    "start",
    "end", 
    "strand",
    "size",
    "gene_id",
    "gene_info", 
    "gene_type",
    "gene_type2"
  )]
  
  return(ens)
}

ens <- get_ensembl(organism_dataset, mart_version)

filename <- "ensembl_table.csv.gz"

fwrite(ens, file = filename)

cat(paste(
  "\n~~ ensembl_dataset.R complete ~~~~~~~~~~~~~~~~~~\n\n",
  "Output:\t", filename, "\n",
  "# genes:\t", comma(nrow(ens)),
  "\n\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n\n"
))