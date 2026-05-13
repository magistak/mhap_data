#!/usr/bin/env bash
set -euo pipefail

SAMPLE="SRR9190430"
IN_DIR="sra"
OUT_DIR="sra/bismark_out_${SAMPLE}"
TRIM_DIR="${OUT_DIR}/trim_galore"
ALIGN_DIR="${OUT_DIR}/align"

GENOME_FOLDER="genome/hg19/"
THREADS=8

R1="/mnt/idms/home/s_kabir/methylation_data/SRR9190430_Methyl-seq_of_Homo_sapiens_HealthyControl_087_1.fastq"
R2="/mnt/idms/home/s_kabir/methylation_data/SRR9190430_Methyl-seq_of_Homo_sapiens_HealthyControl_087_2.fastq"

mkdir -p "${TRIM_DIR}" "${ALIGN_DIR}"

# sanity checks
command -v trim_galore >/dev/null 2>&1 || { echo "ERROR: trim_galore not in PATH (activate conda env)"; exit 1; }
command -v bismark >/dev/null 2>&1 || { echo "ERROR: bismark not in PATH (activate conda env)"; exit 1; }
command -v bowtie2 >/dev/null 2>&1 || { echo "ERROR: bowtie2 not in PATH (activate conda env)"; exit 1; }
[[ -f "${R1}" ]] || { echo "ERROR: missing ${R1}"; exit 1; }
[[ -f "${R2}" ]] || { echo "ERROR: missing ${R2}"; exit 1; }
[[ -d "${GENOME_FOLDER}" ]] || { echo "ERROR: missing GENOME_FOLDER=${GENOME_FOLDER}"; exit 1; }

# Check if trimmed files already exist
T1=""
T2=""

if [[ -f "${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_1_val_1.fq" ]]; then
  T1="${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_1_val_1.fq"
  T2="${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_2_val_2.fq"
elif [[ -f "${TRIM_DIR}/${SAMPLE}_1_val_1.fq" ]]; then
  T1="${TRIM_DIR}/${SAMPLE}_1_val_1.fq"
  T2="${TRIM_DIR}/${SAMPLE}_2_val_2.fq"
elif [[ -f "${TRIM_DIR}/${SAMPLE}_1_val_1.fq.gz" ]]; then
  T1="${TRIM_DIR}/${SAMPLE}_1_val_1.fq.gz"
  T2="${TRIM_DIR}/${SAMPLE}_2_val_2.fq.gz"
else
  T1="$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq* 2>/dev/null | head -n 1)"
  T2="$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq* 2>/dev/null | head -n 1)"
fi

# Only run Trim Galore if trimmed files don't exist
if [[ -n "${T1}" ]] && [[ -f "${T1}" ]] && [[ -n "${T2}" ]] && [[ -f "${T2}" ]]; then
  echo "Found existing trimmed files, skipping Trim Galore:"
  echo "  ${T1}"
  echo "  ${T2}"
else
  echo "Running Trim Galore..."
  # 1) Trim Galore (RRBS paired-end)
  trim_galore \
    --paired \
    --rrbs \
    --cores "${THREADS}" \
    -o "${TRIM_DIR}" \
    "${R1}" "${R2}"
  
  # Re-check for trimmed files after running trim_galore
  T1=""
  T2=""
  
  if [[ -f "${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_1_val_1.fq" ]]; then
    T1="${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_1_val_1.fq"
    T2="${TRIM_DIR}/${SAMPLE}_Methyl-seq_of_Homo_sapiens_HealthyControl_087_2_val_2.fq"
  elif [[ -f "${TRIM_DIR}/${SAMPLE}_1_val_1.fq" ]]; then
    T1="${TRIM_DIR}/${SAMPLE}_1_val_1.fq"
    T2="${TRIM_DIR}/${SAMPLE}_2_val_2.fq"
  elif [[ -f "${TRIM_DIR}/${SAMPLE}_1_val_1.fq.gz" ]]; then
    T1="${TRIM_DIR}/${SAMPLE}_1_val_1.fq.gz"
    T2="${TRIM_DIR}/${SAMPLE}_2_val_2.fq.gz"
  else
    T1="$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq* 2>/dev/null | head -n 1)"
    T2="$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq* 2>/dev/null | head -n 1)"
  fi
fi

[[ -f "${T1}" ]] || { echo "ERROR: can't find trimmed R1 in ${TRIM_DIR}"; exit 1; }
[[ -f "${T2}" ]] || { echo "ERROR: can't find trimmed R2 in ${TRIM_DIR}"; exit 1; }

echo "Using trimmed reads:"
echo "  ${T1}"
echo "  ${T2}"


# 2) Align trimmed RRBS paired-end reads -> BAM
bismark \
  --bowtie2 \
  --multicore "${THREADS}" \
  --genome "${GENOME_FOLDER}" \
  -1 "${T1}" \
  -2 "${T2}" \
  -o "${ALIGN_DIR}"

# Find the BAM file that was just created (Bismark names it based on the input file)
BISMARK_BAM=$(ls -1 "${ALIGN_DIR}"/*_bismark_bt2_pe.bam 2>/dev/null | head -n 1)

[[ -f "${BISMARK_BAM}" ]] || { echo "ERROR: can't find Bismark output BAM in ${ALIGN_DIR}"; exit 1; }

echo "Found Bismark BAM: ${BISMARK_BAM}"

samtools sort -@ "${THREADS}" \
  -o "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam" \
  "${BISMARK_BAM}"

samtools index "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam"


echo "Done. BAM(s):"
ls -lh "${ALIGN_DIR}"/*_bismark_bt2_pe.bam
