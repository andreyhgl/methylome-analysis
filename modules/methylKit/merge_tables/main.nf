/*
 * Merge the individual diffmeth tables for each treatment into 
 * one table. Also, add ensembl gene info for overlapping DMRs
 */

process METHYLKIT_MERGETABLES {
  tag "Merge diff meth tables"
  label 'process_heavy'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' :
    'ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' }"

  input:
  path ensembl
  path diffmeth_tables

  output:
  path "diffmeth_table.csv.gz", emit: merged_table
  path "*.log"

  """
  merge_tables.R
  """
}