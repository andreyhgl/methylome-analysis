// Produce metadata with sample IDs and treatments; DBP and/or Diet
// misc/sample_metadata.csv, holds metadata
// misc/bad_samples.txt, manually curated list of sample IDs to 
// remove from analysis, separated by newline
process METADATA {
  tag "Generating metadata"
  //label

  conda "${moduleDir}/environment.yml"
  container 'library://andreyhgl/singularity-r/methylome:1.1'

  time 1.h
  cpus 1

  input:
  path coverage_files
  path project_metadata
  path bad_samples

  output:
  path 'metadata.csv', emit: metadata
  path 'sequencing_depth_CpG-sites.csv', emit: sequencing_depth

  script:
  """
  metadata.R ${project_metadata} ${bad_samples}
  sequencing_depth.R
  """
}