/*
 *
 *
 */

process METHYLKIT_METHMATRIX {
  tag "Treatment: DBP${treatment}"
  label 'process_heavy'

  conda "${moduleDir}/environment"
  container "${ workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' :
    'ghcr.io/karlssonlaboratory/methylkit-env:6b7f121' }"

  input:
  val treatment
  val destrand
  path metadata
  path coverage_files
  path methtable

  output:
  path "methylation_matrix.Rds", emit: methylation_matrix
  path "*.log"

  """
  methylation_matrix.R \
    ${treatment} \
    ${task.cpus} \
    ${destrand}
  """
}