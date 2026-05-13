#!/usr/bin/env bash
set -euo pipefail

IN_DIR="/mnt/idms/home/s_kabir/methylation_data"
BASE_OUT_DIR="sra"

GENOME_FOLDER="genome/hg19/"
THREADS=8

# sanity checks
command -v trim_galore >/dev/null 2>&1 || { echo "ERROR: trim_galore not in PATH (activate conda env)"; exit 1; }
command -v bismark >/dev/null 2>&1 || { echo "ERROR: bismark not in PATH (activate conda env)"; exit 1; }
command -v bowtie2 >/dev/null 2>&1 || { echo "ERROR: bowtie2 not in PATH (activate conda env)"; exit 1; }
[[ -d "${GENOME_FOLDER}" ]] || { echo "ERROR: missing GENOME_FOLDER=${GENOME_FOLDER}"; exit 1; }

# Get all unique sample IDs (SRR*) from the directory
SAMPLES=$(ls -1 "${IN_DIR}"/SRR*_1.fastq | sed 's/.*\(SRR[0-9]*\)_.*/\1/' | sort -u)

for SAMPLE in ${SAMPLES}; do
  echo "=========================================="
  echo "Processing sample: ${SAMPLE}"
  echo "=========================================="
  
  # Set up directories for this sample
  OUT_DIR="${BASE_OUT_DIR}/bismark_out_${SAMPLE}"
  TRIM_DIR="${OUT_DIR}/trim_galore"
  ALIGN_DIR="${OUT_DIR}/align"
  
  # Check if already processed (final sorted BAM exists and is indexed)
  if [[ -f "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam" ]] && \
     [[ -f "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam.bai" ]]; then
    echo "SKIPPING: ${SAMPLE} already processed (found sorted BAM and index)"
    echo ""
    continue
  fi
  
  # Find the R1 and R2 files for this sample
  R1=$(ls -1 "${IN_DIR}/${SAMPLE}"*_1.fastq)
  R2=$(ls -1 "${IN_DIR}/${SAMPLE}"*_2.fastq)
  
  [[ -f "${R1}" ]] || { echo "ERROR: missing ${R1}"; continue; }
  [[ -f "${R2}" ]] || { echo "ERROR: missing ${R2}"; continue; }
  
  echo "Input files:"
  echo "  R1: ${R1}"
  echo "  R2: ${R2}"
  
  mkdir -p "${TRIM_DIR}" "${ALIGN_DIR}"
  
  # Check if trimmed files already exist
  T1=$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq 2>/dev/null | head -n 1)
  T2=$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq 2>/dev/null | head -n 1)
  
  # If not found, try with .gz extension (in case input was gzipped)
  if [[ -z "${T1}" ]]; then
    T1=$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq.gz 2>/dev/null | head -n 1)
  fi
  if [[ -z "${T2}" ]]; then
    T2=$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq.gz 2>/dev/null | head -n 1)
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
    T1=$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq 2>/dev/null | head -n 1)
    T2=$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq 2>/dev/null | head -n 1)
    
    # If not found, try with .gz extension (in case input was gzipped)
    if [[ -z "${T1}" ]]; then
      T1=$(ls -1 "${TRIM_DIR}"/*_1_val_1.fq.gz 2>/dev/null | head -n 1)
    fi
    if [[ -z "${T2}" ]]; then
      T2=$(ls -1 "${TRIM_DIR}"/*_2_val_2.fq.gz 2>/dev/null | head -n 1)
    fi
    
    # Last resort: try any trimmed pattern
    if [[ -z "${T1}" ]]; then
      T1=$(ls -1 "${TRIM_DIR}"/*_1*trimmed*.fq* 2>/dev/null | head -n 1)
    fi
    if [[ -z "${T2}" ]]; then
      T2=$(ls -1 "${TRIM_DIR}"/*_2*trimmed*.fq* 2>/dev/null | head -n 1)
    fi
  fi
  
  [[ -f "${T1}" ]] || { echo "ERROR: can't find trimmed R1 in ${TRIM_DIR}"; continue; }
  [[ -f "${T2}" ]] || { echo "ERROR: can't find trimmed R2 in ${TRIM_DIR}"; continue; }
  
  echo "Using trimmed reads:"
  echo "  ${T1}"
  echo "  ${T2}"
  
  
  # 2) Align trimmed RRBS paired-end reads -> BAM
  echo "Running Bismark alignment..."
  bismark \
    --bowtie2 \
    --multicore "${THREADS}" \
    --genome "${GENOME_FOLDER}" \
    -1 "${T1}" \
    -2 "${T2}" \
    -o "${ALIGN_DIR}"
  
  # Find the BAM file that was just created (Bismark names it based on the input file)
  BISMARK_BAM=$(ls -1 "${ALIGN_DIR}"/*_bismark_bt2_pe.bam 2>/dev/null | head -n 1)
  
  [[ -f "${BISMARK_BAM}" ]] || { echo "ERROR: can't find Bismark output BAM in ${ALIGN_DIR}"; continue; }
  
  echo "Found Bismark BAM: ${BISMARK_BAM}"
  
  echo "Sorting BAM..."
  samtools sort -@ "${THREADS}" \
    -o "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam" \
    "${BISMARK_BAM}"
  
  echo "Indexing BAM..."
  samtools index "${ALIGN_DIR}/${SAMPLE}_bismark_bt2_pe.sorted.bam"
  
  
  echo "Done with ${SAMPLE}. BAM(s):"
  ls -lh "${ALIGN_DIR}"/*_bismark_bt2_pe.bam
  echo ""
done

echo "=========================================="
echo "All samples processed!"
echo "=========================================="
