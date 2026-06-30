/*
 *
 *
 */

process METHYLKIT_DIFFMETH {
  tag "Treatment: DBP${treatment} | Test: ${statistical_test}"
  label 'process_high_memory'

  conda "${moduleDir}/environment"
  container "${ workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' :
    'ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' }"

  input:
  each treatment
  val destrand
  val min_per_group
  val statistical_test
  path metadata
  path coverage_files
  
  output:
  path "diffmeth_DBP${treatment}.csv.gz", emit: diffmeth_table
  //path "diffmeth_DBP${treatment}.Rds"
  path "*.pdf"
  path "*.log"

  """
  methylKit.R \
    ${treatment} \
    ${task.cpus} \
    ${destrand} \
    ${min_per_group} \
    ${statistical_test}
  """
}