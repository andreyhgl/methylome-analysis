#!/bin/bash -l
#===============================================================================
# run_bssnper.sh
#
# Submits a SLURM job for each BAM file to run BS-SNPer variant calling.
#
# Usage:
#   bash run_bssnper.sh /path/to/bam_dir /path/to/genome.fa /path/to/BS-Snper
#
# bam-files and genome file should come from the output of nfcore/methylseq
#
# Example:
#   bash run_bssnper.sh /home/andrey/proj/DBP/tissue/sperm/EMseq/results/bismark/deduplicated/ /home/andrey/proj/DBP/tissue/sperm/EMseq/results/bismark/reference_genome/BismarkIndex/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa /home/andrey/private/BS-snper/BS-Snper
#===============================================================================

set -euo pipefail

# ---- Arguments ----
BAM_DIR="${1:?Usage: bash run_bssnper.sh <bam_dir> <reference_fasta> <bssnper_dir>}"
REF="${2:?Please provide the reference genome FASTA}"
BSSNPER_DIR="${3:?Please provide the path to BS-Snper directory}"

# ---- Output directory ----
OUTDIR="variant_calling/"
mkdir -p "${OUTDIR}"

# ---- BS-SNPer parameters ----
MIN_HET_FREQ=0.1
MIN_HOM_FREQ=0.85
MIN_QUAL=15
MIN_COVER=10
MAX_COVER=1000
MIN_READ2=2
ERROR_RATE=0.02
MAP_QUAL=20

# ---- SLURM settings ----
ACCOUNT=$ACCOUNT
PARTITION=$CLUSTER
MEMORY="80G"
TIME="4:00:00"

# ---- Validate inputs ----
if [[ ! -d "${BAM_DIR}" ]]; then
  echo "ERROR: BAM directory not found: ${BAM_DIR}"
  exit 1
fi

if [[ ! -f "${REF}" ]]; then
  echo "ERROR: Reference FASTA not found: ${REF}"
  exit 1
fi

if [[ ! -f "${BSSNPER_DIR}/BS-Snper.pl" ]]; then
  echo "ERROR: BS-Snper.pl not found in: ${BSSNPER_DIR}"
  exit 1
fi

if [[ ! -f "${BSSNPER_DIR}/rrbsSnp" ]]; then
  echo "ERROR: rrbsSnp binary not found in: ${BSSNPER_DIR}"
  echo "       Have you compiled BS-SNPer? Run 'make' inside ${BSSNPER_DIR}"
  exit 1
fi

# ---- Get absolute paths ----
BAM_DIR=$(realpath "${BAM_DIR}")
REF=$(realpath "${REF}")
BSSNPER_DIR=$(realpath "${BSSNPER_DIR}")
OUTDIR=$(realpath "${OUTDIR}")

# ---- Count BAM files ----
BAM_FILES=("${BAM_DIR}"/*.bam)
if [[ ${#BAM_FILES[@]} -eq 0 ]]; then
  echo "ERROR: No .bam files found in ${BAM_DIR}"
  exit 1
fi

echo "======================================"
echo " BS-SNPer SLURM Launcher"
echo "======================================"
echo " > BAM directory : ${BAM_DIR}"
echo " > Reference     : ${REF}"
echo " > BS-Snper      : ${BSSNPER_DIR}"
echo " > Output        : ${OUTDIR}"
echo " > BAM files     : ${#BAM_FILES[@]}"
echo " > Slurm acc.    : ${ACCOUNT}"
echo "======================================"
echo ""

# ---- Submit a job for each BAM ----
for BAM in "${BAM_FILES[@]}"; do

  ID="$(basename "${BAM%%.*}")"
  SAMPLE_OUT="${OUTDIR}/${ID}"
  mkdir -p "${SAMPLE_OUT}"

  JOB_SCRIPT="${SAMPLE_OUT}/${ID}.slurm"

  cat > "${JOB_SCRIPT}" << SLURM
#!/bin/bash -l
#SBATCH --job-name=bssnper_${ID}
#SBATCH --account=${ACCOUNT}
#SBATCH --partition=${PARTITION}
#SBATCH --mem=${MEMORY}
#SBATCH --time=${TIME}
#SBATCH --output=${SAMPLE_OUT}/${ID}.slurm.out
#SBATCH --error=${SAMPLE_OUT}/${ID}.slurm.err
#SBATCH --mail-type=ALL

echo "========================================="
echo " BS-SNPer: ${ID}"
echo " Started: \$(date)"
echo "========================================="

# Run BS-SNPer from inside its own directory
#cd ${BSSNPER_DIR}

perl ${BSSNPER_DIR}/BS-Snper.pl \\
  ${BAM} \\
  --fa ${REF} \\
  --output ${SAMPLE_OUT}/${ID}.snp.candidates.txt \\
  --methcg ${SAMPLE_OUT}/${ID}.CpG.meth.txt \\
  --methchg ${SAMPLE_OUT}/${ID}.CHG.meth.txt \\
  --methchh ${SAMPLE_OUT}/${ID}.CHH.meth.txt \\
  --minhetfreq ${MIN_HET_FREQ} \\
  --minhomfreq ${MIN_HOM_FREQ} \\
  --minquali ${MIN_QUAL} \\
  --mincover ${MIN_COVER} \\
  --maxcover ${MAX_COVER} \\
  --minread2 ${MIN_READ2} \\
  --errorate ${ERROR_RATE} \\
  --mapvalue ${MAP_QUAL} \\
  >${SAMPLE_OUT}/${ID}.snp.vcf \\
  2>${SAMPLE_OUT}/${ID}.err.log

# Count results
SNP_COUNT=\$(grep -cv "^#" ${SAMPLE_OUT}/${ID}.snp.vcf 2>/dev/null || echo "0")

echo ""
echo "========================================="
echo " Finished: \$(date)"
echo " SNPs found: \${SNP_COUNT}"
echo "========================================="
SLURM

  # Submit the job
  JOB_ID=$(sbatch "${JOB_SCRIPT}" | awk '{print $4}')
  echo "Submitted ${ID} -> Job ID: ${JOB_ID}"

done

echo ""
echo "All ${#BAM_FILES[@]} jobs submitted."
echo "Monitor with: squeue -u $(whoami)"
echo "Results will be in: ${OUTDIR}/"
