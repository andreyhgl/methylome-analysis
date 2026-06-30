/*
 * Run SnpEff annotation on the input VCF.
 * Produces an annotated VCF, an HTML summary report,
 * and a genes.txt table.
 */
process SNPEFF_ANNOTATE {
  tag "Annotating VCF"
  label 'process_medium'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ? 
    'docker://ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9' :
    'ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9'}"

  input:
  val(ensembl_genome)
  val(ensembl_version)
  val(snpEff_args)
  path(merged_vcf)
  path(snpEff_dir)

  output:
  path("*.ann.vcf.gz"), emit: annotated_vcf
  path("snpEff_summary.html"), emit: summary_html
  path("snpEff_summary.genes.txt"), emit: genes_txt
  path("snpEff"), emit: snpEff_dir

  script:
  def prefix = merged_vcf.baseName.replaceAll(/\.vcf$|\.vcf\.gz$/, '')
  """
  java -jar ${snpEff_dir}/snpEff.jar ann \\
      -v \\
      -stats snpEff_summary.html \\
      ${snpEff_args} \\
      ${ensembl_genome}.${ensembl_version} \\
      ${merged_vcf} \\
  | bgzip -c > ${prefix}.ann.vcf.gz

  tabix -p vcf ${prefix}.ann.vcf.gz
  """
}