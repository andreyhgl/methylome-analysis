/*
 * Render plots of the significant DMRs
 * y-axis: percentage methylation
 * x-axis: treatment
 * Plots are rendered in parallel
 */

process METHYLKIT_DMRPLOTS {
  tag "Rendering plots"
  label 'process_heavy'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' :
    'ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' }"

  input:
  path metadata
  path methylation_matrix
  path diffmeth_table

  output:
  path "DMR_plots.pdf"

  script:
  def list_of_genes   = "list_of_genes.txt"
  def batchSize       = 1000
  
  """
  # 1. generate all plots individually
  # 2. merge all plots into one
  DMR_plots.R --cores ${task.cpus}

  # sort -V = sort numerically
  ls *.pdf | sort -V > ${list_of_genes}

  mkdir batches

  # Split into batches of 1000 filenames per file
  split -l ${batchSize} "${list_of_genes}" "batches/batch_"

  # Merge each batch into a temp PDF
  batch_pdfs=()
  for f in batches/batch_*; do
    batch_name=\$(basename "\$f")
    out_pdf="\${f}.pdf"

    echo "Merging batch \$batch_name -> \$out_pdf"
  
    qpdf --empty --pages \$(cat "\$f") -- \$out_pdf
      
    batch_pdfs+=("\$out_pdf")
  done

  # Merge all batches into final PDF
  qpdf --empty --pages \${batch_pdfs[@]} -- DMR_plots.pdf
  """
}