/*
 * Download the genome annotation database using snpEff.jar.
 * Stored inside the snpEff/ directory.
 */
process SNPEFF_DOWNLOAD_DB {
  tag "Downloading ${ensembl_genome}.${ensembl_version} DB"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ? 
    'docker://ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9' :
    'ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9'}"

  input:
  val(ensembl_genome)
  val(ensembl_version)
  path(snpEff)

  output:
  path "${snpEff}", emit: snpEff_dir

  script:
  """
  java -jar ${snpEff}/snpEff.jar download \
      -v ${ensembl_genome}.${ensembl_version}
  """
}