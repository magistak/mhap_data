#!/bin/bash
set -euo pipefail

INPUT="meta_tbl_clean.csv"
OUTPUT="sra_results.csv"
TMPDIR="./sra_tmp"
BATCH_SIZE=100      # number of SRA IDs per batch
mkdir -p "$TMPDIR"

export PATH=$PATH:/home/magyary/edirect

echo "Temporary folder for batch CSVs: $TMPDIR"
echo "Output file: $OUTPUT"
echo "Batch size: $BATCH_SIZE"

# Extract all non-empty SRA IDs into an array
mapfile -t sras < <(awk -F',' '
NR==1 {for(i=1;i<=NF;i++) if($i=="SRA") col=i; next}
$col != "" {print $col}
' "$INPUT")

total=${#sras[@]}
echo "Total SRA IDs to process: $total"

batch_num=0
for ((i=0; i<total; i+=BATCH_SIZE)); do
    batch=("${sras[@]:i:BATCH_SIZE}")
    batch_ids=$(IFS=, ; echo "${batch[*]}")
    echo "Processing batch $batch_num: ${#batch[@]} IDs"
    
    outfile="$TMPDIR/batch_${batch_num}.csv"
    echo "Running: /home/magyary/edirect/efetch -db sra -format runinfo -id $batch_ids > $outfile"
    
    if /home/magyary/edirect/efetch -db sra -format runinfo -id "$batch_ids" > "$outfile"; then
        echo "Saved batch $batch_num to $outfile"
    else
        echo "Warning: batch $batch_num failed" >&2
    fi
    
    batch_num=$((batch_num+1))
    sleep 2  # polite delay between batches
done

# Merge all CSVs using csvstack
echo "Merging all batch CSVs..."
csvstack "$TMPDIR"/*.csv > "$OUTPUT"

echo "Done. Results saved to $OUTPUT"
echo "Check $TMPDIR for individual batch files."
