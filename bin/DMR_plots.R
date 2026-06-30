#!/usr/bin/env Rscript

#------------------------------------------------------------------------------
# Plots of beta values for each DMR
#------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

# default
ncores <- 1

for (i in seq_along(args)) {
  if (args[i] == "--cores") ncores <- args[i + 1]
}

cat("\n > number of cores", ncores, "\n")

suppressPackageStartupMessages({
  library(RColorBrewer)
  library(ggplot2)
  library(data.table)

  if (ncores > 1) library(parallel)
})


#---- Import datasets ---------------------------------------------------------

cat(" > Loading files...\n")

methMat <- readRDS("methylation_matrix.Rds")
meta <- read.csv("metadata.csv")
meth <- fread("diffmeth_table.csv.gz")


#---- Functions ---------------------------------------------------------------

colors <- brewer.pal(3, "Set2")
names(colors) <- c("0", "10", "100")

foo <- function(dmr_id){
  data <- data.frame(
    id = names(methMat[dmr_id, ]),
    betavalues = methMat[dmr_id, ]
  )

  data$treatment <- factor(meta$treatment[match(meta$id, data$id)])

  title <- dmr_id
  rows <- meth$dmr_id %in% dmr_id
  info <- meth[rows, ]
  caption <- paste("Genename:", info$gene_name, "\nGeneinfo:", info$gene_info)

  ggplot(data, aes(treatment, betavalues, fill = treatment)) +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(outlier.shape = NA, width = 0.6) +
    geom_jitter(shape = 21, size = 2, width = 0.1, height = 0) +
    scale_fill_manual(values = colors, name = "DBP") +
    theme_bw(18) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5)) +
    labs(
      x = "DBP dose [mg/kg]",
      y = "% methylation",
      title = title,
      caption = caption
    )
}

save_plot <- function(DMR, width = 6, height = 8) {
  n <- grep(DMR, DMRs)

  cat(" > Processing:", n, "\t", DMR, "\n")

  p <- foo(DMR)

  filename <- paste0(n, ".pdf")

  ggsave(
    filename,
    plot = p,
    width = width,
    height = height
  )

  return(filename)
}


#---- Code --------------------------------------------------------------------

DMRs <- unique(meth$dmr_id)
cat(" > number of unique DMRs:", scales::comma(length(DMRs)), "\n")

#w <- 8
#h <- 6

# Parallel execution using mclapply (Linux/macOS only)
mclapply_output <- mclapply(
  DMRs,
  save_plot,
  mc.cores = ncores
)

# testing:
#writeLines(mclapply_output, "mclapply_output.txt")
print(mclapply_output)


#---- Done --------------------------------------------------------------------

cat(glue::glue("
 ~~ DMR_plots.R complete ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  > Number plots rendered   : {length(mclapply_output)}
 ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"))