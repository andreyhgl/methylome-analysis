process MERGE_VCF {
  tag "Merging"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'https://depot.galaxyproject.org/singularity/bcftools:1.21--h3a4d415_1' :
    'quay.io/biocontainers/bcftools:1.21--h3a4d415_1' }"

  input:
  path(vcf_files)

  output:
  path("merged.vcf.gz"), emit: merged_vcf

  script:
  """
  # Compress and index each VCF
  for vcf in ${vcf_files}; do
    bgzip -c \${vcf} > \${vcf}.gz
    tabix -p vcf \${vcf}.gz
  done

  # Merge all VCFs
  bcftools merge *.vcf.gz -Oz -o merged.vcf.gz
  tabix -p vcf merged.vcf.gz
  """
}