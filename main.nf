#!/usr/bin/env Nextflow

// ~~ Import processes ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ *

include { ENSEMBL               } from './modules/ensembl/main'
include { METADATA              } from './modules/metadata/main'
include { SEQDEPTH              } from './modules/seqdepth/main'
include { DESTRAND              } from './modules/destrand/main'

include { BSSNPER_INSTALL       } from './modules/BS-snper/installer/main'
include { BSSNPER_VARIANT_CALL  } from './modules/BS-snper/variant_call/main'
include { RENAME_VCF_HEADER     } from './modules/BS-snper/rename/main'
include { MERGE_VCF             } from './modules/merge_vcf/main'

include { SNPEFF_DOWNLOAD_JAR   } from './modules/snpEff/download/main'
include { SNPEFF_DOWNLOAD_DB    } from './modules/snpEff/database/main'
include { SNPEFF_ANNOTATE       } from './modules/snpEff/annotate/main'
include { MUTAGENESIS_REPORT    } from './modules/snpEff/report/main'

include { METHYLKIT_DIFFMETH    } from './modules/methylKit/diffmeth/main'
include { METHYLKIT_METHMATRIX  } from './modules/methylKit/meth_matrix/main'
include { METHYLKIT_MERGETABLES } from './modules/methylKit/merge_tables/main'
include { METHYLKIT_DMRPLOTS    } from './modules/methylKit/dmr_plots/main'

include { PATHWAY_ENRICHMENT    } from './modules/pathway_enrichment/main'
/*
include { QUARTO_NOTEBOOK     } from './modules/Quarto/notebook/main'
include { QUARTO_REPORT       } from './modules/Quarto/report/main'
*/

log.info \
  """
  ~~ Parameters ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   > Outdir                     : ${params.outdir}
   > BAM files dir              : ${params.bam_files}
   > Fasta file                 : ${params.fasta}
   > Destrand cov files         ; ${params.destrand}
  
  ~~ Ensembl arguments ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   > Genome                     : ${params.ensembl_genome}
   > Version                    : ${params.ensembl_version}
   > Species                    : ${params.species}
  
  ~~ Experimental arguments ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   > Treatment                  : ${params.treatment}
   > Batch                      : ${params.diet}
   > methylKit min.per.group    : ${params.min_per_group}
   > methylKit test             : ${params.statistical_test}
   > ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ <
   > Coverage files path        : ${params.coverage_files}
   > Project metadata           : ${params.project_metadata}
   > Samples to remove          : ${params.bad_samples}
   > Extra genes files?         : ${params.extra_genes_file}
  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  """
  .stripIndent(true)

// ~~ Workflow ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ *

workflow {

  /*
    Work-around for passing an 'empty' argument to a process
    input: path() cannot handle null, false or '', but and empty list is OK, []
  */

  project_metadata = params.project_metadata ? file ( params.project_metadata, checkIfExists: true) : []

  bad_samples = params.bad_samples ? file ( params.bad_samples, checkIfExists: true ) : []
  /*

  extra_genes = params.extra_genes_file ? file( params.extra_genes_file, checkIfExists: true ) : []

  */


  /*
   * COVERAGE FILES
   *
   * Metadata needs regular coverage files
   * Subsequent analysis need either destranded or regular coverage files
   * By default coverage files are not destranded, set --destrand
   */

  ch_coverage_files = Channel
    .fromPath( "${params.coverage_files}/*.cov.gz" )
    .collect()

  METADATA (
    ch_coverage_files,
    project_metadata,
    bad_samples
  )

  ch_metadata               = METADATA.out.metadata

  // expected structure
  // [25, YD-4288-25_1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz]
  ch_coverage_files_tuple = Channel
    .fromPath( "${params.coverage_files}/*.cov.gz" )
    .map { file ->
      def sample_id = file.name.split('_')[0].split('-').last()
      [sample_id, file]
    }

  if (params.destrand) {
    DESTRAND(ch_coverage_files_tuple)
    ch_cov = DESTRAND.out.destranded
  } else {
    ch_cov = ch_coverage_files_tuple
  }

  ch_coverage_files_analysis = ch_cov
    .map { sample_id, file -> file }
    .collect()





  // emits: [10, 100]
  ch_treatments = Channel.fromList(
    params.treatment.split(',').collect { it.trim() as Integer }
  )


  ENSEMBL (
    params.species,
    params.ensembl_version
  )

  ch_ensembl_table          = ENSEMBL.out.ensembl_table


  ch_bam = channel
    .fromPath ( "${params.bam_files}/*.bam" )
    .map { bam -> tuple( bam.simpleName, bam ) }
  //  .view { "DEBUG: $it" }

  SEQDEPTH {
    ch_bam
  }

  SEQDEPTH.out.genomewide_seqdepth
    .map { sample_id, file -> file }
    .collectFile(
      name: 'sequencing_depth_genome-wide.tsv',
      keepHeader: true,
      storeDir: "${params.outdir}/logs"
    )



  /*
   * Variant calling
   * 1. Install BS-Snper software
   * 2. BS-Snper calls variants from EM-seq data from each aligned, sorted and
   * deduplicated bam-file. Produces VCF files
   * 3. Rename the VCF header, since BS-Snper need realpath, the sample names
   * are long path names
   * 4. bcftools merges the produced VCF files => merged.vcf.gz
   */

  BSSNPER_INSTALL()

  ch_BSSNPER_path           = BSSNPER_INSTALL.out.bssnper_dir

  BSSNPER_VARIANT_CALL(
    ch_bam,
    params.fasta,
    ch_BSSNPER_path
  )

  RENAME_VCF_HEADER(BSSNPER_VARIANT_CALL.out.snp_vcf)

  ch_VCFFILES = RENAME_VCF_HEADER.out.vcf
    .map { sample_id, vcf -> vcf }
    .collect()

  MERGE_VCF(ch_VCFFILES)

  ch_MERGED_VCF = MERGE_VCF.out.merged_vcf

  /*
   * Variant annotation
   * 1. Install SnpEff software
   * 2. Download database from ensembl
   * 3. Run annotate, adds ANN column to the VCF header
   */

  SNPEFF_DOWNLOAD_JAR ()

  SNPEFF_DOWNLOAD_DB (
    params.ensembl_genome,
    params.ensembl_version,
    SNPEFF_DOWNLOAD_JAR.out.snpEff_dir
  )

  SNPEFF_ANNOTATE (
    params.ensembl_genome,
    params.ensembl_version,
    params.snpEff_args,
    ch_MERGED_VCF,
    SNPEFF_DOWNLOAD_DB.out.snpEff_dir
  )

  MUTAGENESIS_REPORT (
    SNPEFF_ANNOTATE.out.annotated_vcf,
    ch_metadata
  )


  /*
   * Differential methylation w/ methylKit
   */

  METHYLKIT_DIFFMETH (
    ch_treatments,
    params.destrand,
    params.min_per_group,
    params.statistical_test,
    ch_metadata,
    ch_coverage_files_analysis
  )

  ch_methylkit_diffmeth = METHYLKIT_DIFFMETH.out.diffmeth_table.collect()

  METHYLKIT_MERGETABLES (
    ch_ensembl_table,
    ch_methylkit_diffmeth
  )

  ch_methtable              = METHYLKIT_MERGETABLES.out.merged_table

  METHYLKIT_METHMATRIX (
    params.treatment,
    params.destrand,
    ch_metadata,
    ch_coverage_files_analysis,
    ch_methtable
  )


  METHYLKIT_DMRPLOTS (
    ch_metadata,
    METHYLKIT_METHMATRIX.out.methylation_matrix,
    ch_methtable
  )

  PATHWAY_ENRICHMENT (
    params.species,
    ch_ensembl_table,
    ch_methtable
  )

  ch_pathway_enrichment     = PATHWAY_ENRICHMENT.out.pathway_enrichment_table

/*
  QUARTO_NOTEBOOK (
    params.quarto_results_file,
    params.quarto_meta,
    params.quarto_css,
    ch_ensembl_table,
    ch_DDS,
    ch_genexp_table,
    ch_pathway_enrichment
  )

  QUARTO_REPORT (
    params.quarto_report_file,
    params.quarto_assets,
    ch_ensembl_table,
    ch_DDS,
    ch_genexp_table,
    ch_pathway_enrichment
  )

  ch_count.splitText().view( num -> " \n> Number of unique genes: $num\n")
*/
}

workflow.onComplete {
  if (workflow.success) {

    def summary = """
    ==============================================
     Pipeline Complete
    ==============================================
     Completed at             : ${workflow.complete}
     Duration                 : ${workflow.duration}
     Success                  : ${workflow.success}
     Exit status              : ${workflow.exitStatus}
     Work dir                 : ${workflow.workDir}
     Run name                 : ${workflow.runName}
     Outdir                   : ${params.outdir}
    ----------------------------------------------
     Parameters
    ----------------------------------------------
     FASTA                    : ${params.fasta}
     Coverage files           : ${params.coverage_files}
     Project metadata         : ${params.project_metadata}
     Destrand                 : ${params.destrand}
     methylKit min.per.group  : ${params.min_per_group}
     methylKit test           : ${params.statistical_test}
     Treatment                : ${params.treatment}
     Batch                    : ${params.batch}
     Ensembl Genome           : ${params.ensembl_genome}
     Ensembl Version          : ${params.ensembl_version}
     Species                  : ${params.species}
    ----------------------------------------------
     Results
    ----------------------------------------------
    """.stripIndent()

    // Read each log file and append
    def log_files = [
      "logs/diffmeth_stats_table.log",
      "logs/sequencing_depth_genome-wide.tsv"
    ]

    log_files.each { rel_path ->
      def f = new File("${params.outdir}/${rel_path}")
      if (f.exists()) {
        summary += " [${f.name}]\n"
        summary += f.text + "\n"
      } else {
        summary += " [${rel_path}] not found\n\n"
      }
    }

    summary += "==============================================\n"
    summary += " End of Report\n"
    summary += "==============================================\n"

    def timestamp = workflow.complete.format("yyyy-MM-dd_HH-mm-ss")
    def log_file = new File("${params.outdir}/logs/pipeline_summary_${timestamp}.log")
    log_file.text = summary
    log.info summary

    } else {
      log.error "Pipeline failed, exit: ${workflow.exitStatus}"
    }
}