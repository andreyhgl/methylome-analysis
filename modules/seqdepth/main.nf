/*
 * Calculate genome-wide empirical sequencing depth
 *
 * Expects one deduplicated bam file
 * 'seqdepth -a' option counts every position, even a zero. 
 * Sums up third column
 *
 * Saves tsv w/
 * total bases, number of postions, mean depth
 *
 * ref: Sims et al., 2014, Sequencing depth and coverage: key considerations in
 * genomic analyses
 * doi: https://doi.org/10.1038/nrg3642
 */
process SEQDEPTH {
  tag "Calc. seq-depth for ${sample_id}"
  label 'process_medium'

  conda "${moduleDir}/environment.yml"
  container "${ workflow.containerEngine == 'singularity' ?
    'https://depot.galaxyproject.org/singularity/samtools:1.22.1--h96c455f_0' :
    'quay.io/biocontainers/samtools:1.22.1--h96c455f_0' }"

  input:
  tuple val(sample_id), path(bam)

  output:
  tuple val(sample_id), path ("${sample_id}.seqdepth.tsv"), emit: genomewide_seqdepth

  script:
  // samtools can use multiple cores, --threads -@ takes argument for 
  // _additional_ cores, hence, always remove 1 core
  def cores = task.cpus - 1
  """
  samtools depth --threads ${cores} -a ${bam} | awk '
    
    BEGIN {
      print "sample_id\\ttotal_bases\\tpositions\\tmean_depth" > "${sample_id}.seqdepth.tsv"
      sum = 0.0
      n = 0.0
    }
    
    {sum += \$3; n++}
    
    END {
      print "Total bases\\t:", sum
      print "Positions\\t:", n
      print "Mean depth\\t:", sum/n
      printf "%s\\t%.0f\\t%.0f\\t%.2f\\n", "${sample_id}", sum, n, sum/n >> "${sample_id}.seqdepth.tsv"
    }

  '
  """
}