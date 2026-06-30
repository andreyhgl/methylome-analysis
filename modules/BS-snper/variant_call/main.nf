// Variant calling
// Produces variant calling format file

process BSSNPER_VARIANT_CALL {
  tag "${sample_id}"
  label 'process_medium'

  conda "${moduleDir}/environment.yml"
  
  container "${workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/perl-git-c-toolkit:7fe652d' :
    'ghcr.io/karlssonlaboratory/perl-git-c-toolkit:7fe652d'}"

  input:
  tuple val(sample_id), path(bam)
  path(fasta)
  path(bssnper_dir)

  output:
  tuple val(sample_id), path("${sample_id}.snp.candidates.txt"), emit: snp_candidates
  tuple val(sample_id), path("${sample_id}.CpG.meth.txt"), emit: meth_cpg
  tuple val(sample_id), path("${sample_id}.CHG.meth.txt"), emit: meth_chg
  tuple val(sample_id), path("${sample_id}.CHH.meth.txt"), emit: meth_chh
  tuple val(sample_id), path("${sample_id}.snp.vcf"), emit: snp_vcf
  path("${sample_id}.err.log"), emit: log

  script:
  def abs_bam         = bam.toRealPath()
  def abs_fasta       = fasta.toRealPath()
  def abs_bssnper_dir = bssnper_dir.toRealPath()
  """
  perl ${abs_bssnper_dir}/BS-Snper.pl \\
    ${abs_bam} \\
    --fa ${abs_fasta} \\
    --output ${sample_id}.snp.candidates.txt \\
    --methcg ${sample_id}.CpG.meth.txt \\
    --methchg ${sample_id}.CHG.meth.txt \\
    --methchh ${sample_id}.CHH.meth.txt \\
    > ${sample_id}.snp.vcf \\
    2> ${sample_id}.err.log
  """
}