#!/usr/bin/env bash
set -u -o pipefail

IN="blood_mhaps.txt"
OUT="srr_list.txt"
LOG="make_srr_list.log"

: > "$OUT"
: > "$LOG"

# Extract SRX from paths, de-dupe
mapfile -t SRXS < <(
  sed 's#.*/##; s/\.mhap\.gz$//' "$IN" \
  | tr -d '\r' \
  | grep -E '^SRX[0-9]+' \
  | sort -u
)

echo "Found ${#SRXS[@]} unique SRX accessions" | tee -a "$LOG" >&2

for srx in "${SRXS[@]}"; do
  echo "Resolving $srx" | tee -a "$LOG" >&2

  # Try query; on failure, log and continue
  if esearch -db sra -query "$srx" 2>>"$LOG" \
    | efetch -format runinfo 2>>"$LOG" \
    | awk -F',' 'NR>1 && $1 ~ /^SRR/ {print $1}' >> "$OUT"
  then
    :
  else
    echo "WARN: failed to resolve $srx (continuing)" | tee -a "$LOG" >&2
  fi

  # avoid hammering NCBI
  sleep 0.34
done

sort -u "$OUT" -o "$OUT"

echo "Wrote $(wc -l < "$OUT") unique SRR accessions to $OUT" | tee -a "$LOG" >&2
echo "Log: $LOG" >&2
