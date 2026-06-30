// Variant calling
// Identify single nucleotide variants (SNVs) in aligned and sorted bam-files

// STEP 0: Prepare reference genome index (.fai)
process INDEX_REFERENCE_GENOME {
  tag "index ref. genome"
  label 'process_single'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
      'https://depot.galaxyproject.org/singularity/samtools:1.22--h96c455f_0' :
      'biocontainers/samtools:1.22--h96c455f_0' }"

  input:
  path(fasta)

  output:
  tuple path("*.fa"), path("*.fai"), emit: ref_bundle

  script:
  def unzipped = fasta.name.replaceAll(/\.gz$/, '')
  """
  gunzip -c ${fasta} > ${unzipped}
  samtools faidx ${unzipped}
  """
}