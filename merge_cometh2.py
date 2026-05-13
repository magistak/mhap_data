#!/usr/bin/env python
# coding: utf-8

"""
merge_cometh2.py: Phase 2 - The Weighted Scoring Engine.

Reads raw data from cometh/raw_parquet2/, calculates weighted comethylation scores
by weighting samples by total_reads, and aggregates the final matrix.

No thresholds used; score is 2*(sum(cometh_reads)/sum(total_reads)) - 1 (range -1 to 1).

Usage: python merge_cometh2.py [--max_files N]
"""

import os
import glob
import pandas as pd
import numpy as np
import argparse
from tqdm import tqdm

PARQUET_DIR = "cometh/raw_parquet2/"
FINAL_DIR = "cometh/"

# --- BIOLOGICAL PARAMETERS ---
# No thresholds used; weighted scoring by total_reads
MIN_TOTAL_READS = 10  # Minimum total reads to include pair (set to 0 to include all)


def merge_and_score(max_files=None):
    print("Scanning Parquet Archive...")
    files = sorted(glob.glob(os.path.join(PARQUET_DIR, "*.parquet")))

    if not files:
        print("No parquet files found.")
        return

    # Limit to max_files if specified
    if max_files:
        files = files[:max_files]
        print(f"Limited to first {max_files} files.")

    print(f"Processing {len(files)} files...")

    # We will aggregate weighted scores into this dictionary
    # Key: (chr, pos1, pos2), Value: [sum_cometh_reads, sum_total_reads]
    master_agg = {}

    print("Calculating Weighted Scores from Raw Data...")
    for pq_file in tqdm(files, desc="Processing Batches"):
        # Read Parquet Batch
        df = pd.read_parquet(
            pq_file, columns=["chr", "pos1", "pos2", "total_reads", "cometh_reads"]
        )

        # Update Aggregator with weighted contributions
        for row in df.itertuples(index=False):
            pair_key = (row.chr, row.pos1, row.pos2)

            if pair_key not in master_agg:
                master_agg[pair_key] = [0, 0]  # sum_cometh, sum_total

            master_agg[pair_key][0] += row.cometh_reads  # weighted by total_reads implicitly via sum
            master_agg[pair_key][1] += row.total_reads

    # --- Final Output Generation ---
    print("Finalizing Matrix...")
    data = []
    for key, sums in master_agg.items():
        chrom, p1, p2 = key
        sum_cometh, sum_total = sums
        if sum_total >= MIN_TOTAL_READS:
            # Score from -1 to 1: transform from [0,1] to [-1,1]
            # cometh_score = 2 * (sum_cometh / sum_total) - 1
            cometh_score = (2 * sum_cometh / sum_total - 1) if sum_total > 0 else 0
            data.append((chrom, p1, p2, sum_cometh, sum_total, cometh_score))

    out_df = pd.DataFrame(data, columns=["chr", "pos1", "pos2", "sum_cometh", "sum_total", "cometh_score"])

    # Formatting
    # We keep 'distance' as it's a cheap integer and useful for filtering,
    # but we DROP 'cpg1'/'cpg2' string columns to save space.
    out_df["distance"] = out_df["pos2"] - out_df["pos1"]

    # Sort
    out_df = out_df.sort_values("cometh_score", ascending=False)

    # Optimize types for storage
    out_df["chr"] = out_df["chr"].astype("category")
    out_df["pos1"] = out_df["pos1"].astype(np.int32)
    out_df["pos2"] = out_df["pos2"].astype(np.int32)
    out_df["sum_cometh"] = out_df["sum_cometh"].astype(np.int32)
    out_df["sum_total"] = out_df["sum_total"].astype(np.int32)
    out_df["distance"] = out_df["distance"].astype(np.int32)
    out_df["cometh_score"] = out_df["cometh_score"].astype(np.float32)

    # Save to Parquet
    out_path = os.path.join(FINAL_DIR, "master_cometh_scores2.parquet")
    out_df.to_parquet(out_path, compression="zstd", index=False)

    # Save to JSON
    #json_path = os.path.join(FINAL_DIR, "master_cometh_scores.json")
    #out_df.to_json(json_path, orient="records", indent=2)

    print(f"Done. Scores saved to {out_path}")
    print(f"Total Pairs Scored: {len(out_df)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge comethylation scores from Parquet files.")
    parser.add_argument("--max_files", type=int, help="Maximum number of Parquet files to process (first N).")
    args = parser.parse_args()

    merge_and_score(max_files=args.max_files)
