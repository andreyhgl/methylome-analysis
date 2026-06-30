[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.2-1073c8?style=flat&logo=nextflow)](https://www.nextflow.io/)
[![R](https://img.shields.io/badge/-script-276DC3.svg?style=flat&logo=R)](https://cran.r-project.org)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Build with Quarto](https://img.shields.io/badge/Built_with-Quarto-69b1e9)](https://github.com/quarto-dev/quarto-cli/releases/latest)

# README

This repository holds a nextflow pipeline for analysing **DNA methylation** studies. The pipeline allows for experimental design with multiple doses (0, 10, 100, 1000, etc). The pipeline expect coverage files (`sample.cov.gz`) as input generated with Bismark and outputs tables of (1) **differentially methylated regions**, (2) **differentially methylated genes** and (3) **gene ontology** analysis results which are combined to a report generated with Quarto. The pipeline also outputs the tables as `excel` files to be included as supplementary tables in a scientic report.

> [!IMPORTANT]
> This pipeline is optimised for SLURM on a high-performance computing (HPC) cluster ([UPPMAX](https://docs.uppmax.uu.se/cluster_guides/pelle/)).

<details><summary>Coverage files</summary>

  To generate methylation coverage files from sequencing files refer to [nf-core/methylseq pipeline](https://nf-co.re/methylseq/latest/)
  </details>

<details><summary>Differential methylation</summary>

  Differentially methylated regions are identified with the R-package [`methylKit`](https://bioconductor.org/packages/release/bioc/html/methylKit.html), using logistic regression test and with overdispertion correction and calulating the generic mean methylation between groups. `FDR < 0.05` was used for multiple testing correction (Benjamini-Hochberg qvalue).
  </details> 

<details><summary>Gene ontology analysis</summary>

  To investigate if any biological functions, processes or pathways are enriched (over-represented) the _Over Representation Analysis (ORA)_ [Boyle et al., 2004](https://doi.org/10.1093/bioinformatics/bth456) method is used. ORA uses hypergeometric distribution and compares the differentially methylated genes with all genes in the dataset. The _p_-values are adjusted to _q_-values for multiple corretion (significance threshold `qvalue < 0.2`).

  Enrichment is analysed in three databases; (1) Gene Ontology (**GO**), (2) Kyoto Encyclopedia of Genes and Genomes (**KEGG**), and **Reactome** pathways. GO and KEGG enrichment are tested with the R-package [`clusterProfiler`](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html), [Yu et al., 2012](https://doi.org/10.1089/omi.2011.0118), [Wu et al., 2021](https://doi.org/10.1016/j.xinn.2021.100141). The reactome pathways are tested with the R-package [`ReactomePA`](https://bioconductor.org/packages/release/bioc/html/ReactomePA.html), [Yu et al., 2016](https://doi.org/10.1039/C5MB00663E). 
  </details>

## The pipeline

The nextflow pipeline produce the following:

+ PCA plots (for sanity check of experiment)
+ % methylation matrix (for plotting)
+ methylKit-objects
+ Differentially methylated regions table
+ Differentially methylated genes table
+ Gene ontology analysis
+ Supplementary files (plots, excel-tables)
+ Concatinated tables (for easy import for results report)

## Preparation

### Metadata

Setup the `metadata.csv` with each row representing a sample in the column order: sample id and treatment/dose:

```
id,dose
sample1,0
sample2,0
sample3,10
sample4,100
sample5,10
sample6,100

etc....
```

### Gene annotations

The pipeline expects two gene annotations files (1) CpG-islands positions (`data/cpgislands_GRCm39.bed`) and (2) curated reference sequencing database (`data/refseq_UCSC_GRCm39.bed`).

>These files are included in the repo

## Parameters

The pipeline accepts the following parameters:

Experimental design:

+ doses (0, 10, 100, 1000, etc)
+ genomic features (CpG-sites, Promoters, CpG-islands)

`methylKit` options (defaults in parenthesis):

+ differential methylation test (`Chisq`)
+ overdispersion (`MN`, overdispersion accounted)
+ effect (`mean`)
+ multiple testing correction (`BH`, Benjamini-Hochberg, FDR)

## Reproducibility

To start the pipeline, wrap the code below into a shell script. Make sure to change the paths to the correct files/folders.

```sh
NXF_HOME=".nextflow/"

PROJECT='slurm-projID'
COVERAGE_FILES='path/to/coverage_files'
SAMPLE_INFO_FILE='path/to/sample_info'
SPECIES='mouse/human'

nextflow pull andreyhgl/methylome-analysis
nextflow run andreyhgl/methylome-analysis -r main \
  -profile uppmax \
  --project "$PROJECT" \
  --coverage_files "$COVERAGE_FILES" \
  --metadata "$SAMPLE_INFO_FILE" \
  --cpgislands_GRCm39 'data/cpgislands_GRCm39.bed' \
  --refseq_UCSC_GRCm39 'data/refseq_UCSC_GRCm39.bed' \
  --treatment "10,100" \
  --genomic_feature "cpg,promoter,islands"
```

<details><summary>Containers</summary><br>
  For reproducibility this pipeline uses two singularity containers, which can be downloaded from the [Cloud Library](https://cloud.sylabs.io/library). The `methylome` holds most of the R-packages used in the analysis, while `gene-ontology` holds gene ontology related R-packages

  ```sh
  # apptainer/singulartiy also works

  IMAGE1='library://andreyhgl/singularity-r/rnaseq'
  IMAGE2='library://andreyhgl/singularity-r/gene-ontology'

  apptainer pull "$IMAGE1"
  apptainer pull "$IMAGE2"
  ```

  To run scripts manually with the containers use the `exec` flag or run the script interactively with `shell`.

  ```sh
  # execute script
  apptainer exec "$IMAGE" <scriptfile>

  # run script interactively
  apptainer shell "$IMAGE"
  $ Rscript <scriptfile>
  ```
  </details>

### Variant calling

> [!NOTE]
> Scientific question: Does the exposure cause **_de novo_ germline mutations**?

Since EM-sequencing is essentally whole-genome sequencing it is possible to use the aligned reads to look for single variant nucleotides (SVNs). However, due to the nature of `C` -> `T` conversion not all SVNs can be studied.

+ [Germline variant calling with EM-seq data](https://www.neb.com/en/-/media/posters/document/germline-variant-calling-with-em-seq-data.pdf)
+ [nf-core/methylseq issue for SNP calling](https://github.com/nf-core/methylseq/issues/65)

```sh
modules/
|-- BS-snper
|-- merge_vcf
`-- snpEff
```

#### Private burden mutation

#### SNP blacklist

### Destranding

Sequecing reads contain information about cytosine methylation on both strand, which leads to two positions for the "same" CpG-site.

```
Forward: ...5'-C-G-3'...    position X   (C on forward)
Reverse: ...3'-G-C-5'...    position X+1 (C on reverse)
```

To gain more information about the methylation level at specific CpG-positions, **adjacent CpG-positions are merged** (forward + reverse strand) preserving the forward strand position.

<details><summary>Destranding</summary><br>
  Before:
  
  ```sh
  $ zcat deduplicated.bismark.cov.gz | head -n 4
  #  chr   start     end strand coverage numCs numTs
  #1   1 3050095 3050095      *       32    23     9
  #2   1 3050096 3050096      *       19    15     4
  #3   1 3050195 3050195      *       31    20    11
  #4   1 3050196 3050196      *       38    24    14
  ```
  
  After:
  
  ```sh
  $ zcat deduplicated.bismark.destranded.cov.gz | head -n 2
  #  chr   start     end strand coverage numCs numTs
  #1   1 3050095 3050095      *       51    38    13
  #3   1 3050195 3050195      *       69    44    25
  ```
  </details>