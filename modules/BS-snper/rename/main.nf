/*
 * Renames the sample ID in a BS-SNPer VCF header from the full BAM path
 * to a clean sample name derived from the filename.
 */
process RENAME_VCF_HEADER {
  tag "${sample_id}"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'https://depot.galaxyproject.org/singularity/bcftools:1.21--h3a4d415_1' :
    'quay.io/biocontainers/bcftools:1.21--h3a4d415_1' }"

  input:
  tuple val(sample_id), path(vcf)

  output:
  tuple val(sample_id), path("${sample_id}.vcf"), emit: vcf

  script:
  """
  echo "${sample_id}" > sample_name.txt
  bcftools reheader -s sample_name.txt ${vcf} > ${sample_id}.vcf
  """
}