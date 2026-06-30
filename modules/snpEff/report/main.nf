/*
 * Generate:
 * - mutation burden report (image)
 * - mutational spectrum by group (image)
 * - tables (csv)
 */

process MUTAGENESIS_REPORT {
  tag "vcfR report"
  label 'process_medium'

  //conda "${moduleDir}/environment.yml"
  container "${workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/variant_call:c12365a' :
    'ghcr.io/karlssonlaboratory/variant_call:c12365a'}"

  input:
  path(annotated_vcf)
  path(metadata)

  output:
  path("*"), emit: report

  script:
  """
  mutagenesis_report.R \
    --vcf ${annotated_vcf} \
    --metadata ${metadata}
  """
}