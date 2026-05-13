#!/usr/bin/env python
# coding: utf-8

"""
merge_cometh.py: Phase 2 - The Scoring Engine.

Reads raw data from cometh/raw_parquet/, calculates population scores,
and aggregates the final matrix.

** FLEXIBILITY **
To change the population score definition, edit the 'calc_scores' function below.
No need to re-process raw files.

** OUTPUT **
Saves to 'master_cometh_scores.parquet' (Parquet format, no redundant string cols).
"""

import os
import glob
import pandas as pd
import numpy as np
from tqdm import tqdm

PARQUET_DIR = "cometh/raw_parquet/"
FINAL_DIR = "cometh/"

# --- BIOLOGICAL PARAMETERS ---
THRESHOLD_SAME = 0.8
THRESHOLD_DIFF = 0.2
MIN_PAIRS_FOR_SCORE = 5  # 'n' must be at least this to be included in final file


def merge_and_score():
    print("Scanning Parquet Archive...")
    files = sorted(glob.glob(os.path.join(PARQUET_DIR, "*.parquet")))

    if not files:
        print("No parquet files found.")
        return

    # We will aggregate scores into this dictionary
    # Key: (chr, pos1, pos2), Value: [S, D, n]
    # Using a dict is memory efficient for sparse genomic data
    master_agg = {}

    print("Calculating Scores from Raw Data...")
    for pq_file in tqdm(files, desc="Processing Batches"):
        # Read Parquet Batch
        # We only need relevant columns for scoring
        df = pd.read_parquet(
            pq_file, columns=["chr", "pos1", "pos2", "total_reads", "cometh_reads"]
        )

        # 1. Calculate Fraction on the fly
        # Avoid division by zero (though total_reads should be >0 from cometh.py)
        fractions = df["cometh_reads"] / df["total_reads"]

        # 2. Determine Votes (Vectorized)
        # +1 Vote (Same)
        mask_S = fractions > THRESHOLD_SAME
        # -1 Vote (Different)
        mask_D = fractions < THRESHOLD_DIFF
        # Valid Vote (Either)
        mask_valid = mask_S | mask_D

        # Filter to useful rows
        valid_df = df[mask_valid]

        if valid_df.empty:
            continue

        # 3. Update Aggregator
        # We iterate over the valid rows to sum up S/D/n
        # Getting numpy arrays for speed
        chrs = valid_df["chr"].astype(str).values  # ensure string for key
        p1s = valid_df["pos1"].values
        p2s = valid_df["pos2"].values
        is_same = mask_S[mask_valid].values

        for c, p1, p2, s_vote in zip(chrs, p1s, p2s, is_same):
            pair_key = (c, p1, p2)

            if pair_key not in master_agg:
                master_agg[pair_key] = [0, 0, 0]  # S, D, n

            master_agg[pair_key][2] += 1  # n increment
            if s_vote:
                master_agg[pair_key][0] += 1  # S increment
            else:
                master_agg[pair_key][1] += 1  # D increment

    # --- Final Output Generation ---
    print("Finalizing Matrix...")
    data = []
    for key, counts in master_agg.items():
        chrom, p1, p2 = key
        S, D, n = counts
        if n >= MIN_PAIRS_FOR_SCORE:
            data.append((chrom, p1, p2, S, D, n))

    out_df = pd.DataFrame(data, columns=["chr", "pos1", "pos2", "S", "D", "n"])

    # Calculate Score
    # out_df["cometh_score"] = (out_df["S"] - out_df["D"]) / (out_df["n"] + 2)
    # use not corrected score
    out_df["cometh_score"] = (out_df["S"] - out_df["D"]) / (out_df["n"])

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
    out_df["S"] = out_df["S"].astype(np.int32)
    out_df["D"] = out_df["D"].astype(np.int32)
    out_df["n"] = out_df["n"].astype(np.int32)
    out_df["distance"] = out_df["distance"].astype(np.int32)
    out_df["cometh_score"] = out_df["cometh_score"].astype(np.float32)

    # Save to Parquet
    out_path = os.path.join(FINAL_DIR, "master_cometh_scores.parquet")
    out_df.to_parquet(out_path, compression="zstd", index=False)

    # Save to JSON
    json_path = os.path.join(FINAL_DIR, "master_cometh_scores.json")
    out_df.to_json(json_path, orient="records", indent=2)

    print(f"Done. Scores saved to {out_path} and {json_path}")
    print(f"Total Pairs Scored: {len(out_df)}")


if __name__ == "__main__":
    merge_and_score()
