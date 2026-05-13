#!/usr/bin/env bash
set -euo pipefail

JOBS=5
THREADS=4
TMPDIR="${TMPDIR:-/tmp}"
OUTDIR="${OUTDIR:-.}"

die(){ echo "ERROR: $*" >&2; exit 1; }

have(){ command -v "$1" >/dev/null 2>&1; }

check_disk_usage(){
  local dir="$1"
  local max_gb=250
  local size_bytes=$(du -sb "$dir" 2>/dev/null | awk '{print $1}' || echo 0)
  local size_gb=$(( size_bytes / 1024 / 1024 / 1024 ))
  
  if (( size_gb > max_gb )); then
    die "Disk usage exceeded ${max_gb}GB (${size_gb}GB used in $dir)"
  fi
  
  echo "==> Disk usage: ${size_gb}GB (max: ${max_gb}GB)" >&2
}

compress_pair(){
  local acc="$1"
  if have pigz; then
    pigz -p "$THREADS" -f "${acc}_1.fastq" "${acc}_2.fastq"
  else
    gzip -f "${acc}_1.fastq" "${acc}_2.fastq"
  fi
}

process_one(){
  local acc="$1"
  [[ -n "$acc" ]] || exit 0
  echo "==> [$acc] start processing" >&2
  check_disk_usage "$OUTDIR"

  # Skip if already done
  if [[ -s "${OUTDIR}/${acc}_1.fastq.gz" && -s "${OUTDIR}/${acc}_2.fastq.gz" ]]; then
    echo "==> [$acc] already have gz fastqs, skipping" >&2
    exit 0
  fi

  echo "==> [$acc] downloading SRA file" >&2
  # 1) Download SRA into ./ACC/ACC.sra
  prefetch "$acc" -O "$OUTDIR" >/dev/null

  [[ -s "${OUTDIR}/${acc}/${acc}.sra" ]] || die "[$acc] missing SRA after prefetch"
  echo "==> [$acc] SRA download complete" >&2

  echo "==> [$acc] converting SRA to FASTQ (paired-end)" >&2
  # 2) Convert to FASTQ in OUTDIR (paired)
  # Use SRA file path explicitly (more reliable on HPC)
  fasterq-dump --split-files "${OUTDIR}/${acc}/${acc}.sra" -e "$THREADS" -t "$TMPDIR" -O "$OUTDIR" >/dev/null

  [[ -s "${OUTDIR}/${acc}_1.fastq" && -s "${OUTDIR}/${acc}_2.fastq" ]] || die "[$acc] FASTQ not created"
  echo "==> [$acc] FASTQ conversion complete" >&2

  echo "==> [$acc] compressing FASTQ files" >&2
  # 3) Compress (keeps only .gz after we delete .fastq)
  compress_pair "$OUTDIR/$acc"

  [[ -s "${OUTDIR}/${acc}_1.fastq.gz" && -s "${OUTDIR}/${acc}_2.fastq.gz" ]] || die "[$acc] gzip failed"
  echo "==> [$acc] compression complete" >&2
  check_disk_usage "$OUTDIR"

  echo "==> [$acc] cleaning up temporary files" >&2
  # 4) Cleanup for this accession
  rm -f "${OUTDIR}/${acc}_1.fastq" "${OUTDIR}/${acc}_2.fastq" 2>/dev/null || true
  rm -rf "${OUTDIR:?}/${acc}" 2>/dev/null || true

  echo "==> [$acc] processing complete" >&2
}

export -f process_one die have compress_pair check_disk_usage
export THREADS TMPDIR OUTDIR

main(){
  local listfile="${1:-}"

  have prefetch || die "prefetch not found (SRA Toolkit not in PATH)"
  have fasterq-dump || die "fasterq-dump not found (SRA Toolkit not in PATH)"
  have xargs || die "xargs not found"

  if [[ -n "$listfile" ]]; then
    [[ -f "$listfile" ]] || die "list file not found: $listfile"
    echo "==> Starting batch processing from file: $listfile (max $JOBS parallel jobs)" >&2
    # strip blanks/comments, run 5 in parallel
    grep -vE '^\s*($|#)' "$listfile" | tr -d '\r' | xargs -I{} -P "$JOBS" bash -lc 'process_one "$@"' _ {}
  else
    echo "==> Starting batch processing from stdin (max $JOBS parallel jobs)" >&2
    # read from stdin
    grep -vE '^\s*($|#)' | tr -d '\r' | xargs -I{} -P "$JOBS" bash -lc 'process_one "$@"' _ {}
  fi
  echo "==> Batch processing complete" >&2
}

main "$@"
