/*
 * Download and unzip the SnpEff/SnpSift core distribution.
 * Produces the snpEff/ directory containing both .jar files.
 */
process SNPEFF_DOWNLOAD_JAR {
  tag "Downloading snpEff jar"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9' :
    'ghcr.io/karlssonlaboratory/bioinfo-java:a5ef7d9'}"

  output:
  path("snpEff"), emit: snpEff_dir

  """
  wget -O snpEff_latest_core.zip 'https://snpeff-public.s3.amazonaws.com/versions/snpEff_latest_core.zip'

  # -o = overwrite
  unzip -o -q snpEff_latest_core.zip

  rm snpEff_latest_core.zip
  """
}