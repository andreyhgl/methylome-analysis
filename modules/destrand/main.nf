/*
 * For the Bismark coverage files, merge cytosines on the opposite strand 
 * (adjacent positions) for each CpG-site
 */

process DESTRAND {
  tag "${sample_id}"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'https://depot.galaxyproject.org/singularity/bcftools:1.21--h3a4d415_1' :
    'quay.io/biocontainers/bcftools:1.21--h3a4d415_1' }"

  input:
  tuple val(sample_id), path(coverage_file)
  
  output:
  tuple val(sample_id), path("destranded_${sample_id}.cov.gz"), emit: destranded

  """
  destrand.sh \
    ${coverage_file} \
    destranded_${sample_id}.cov.gz
  """
}