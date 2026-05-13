#!/usr/bin/env python
# coding: utf-8

"""
cometh.py: A Python Module for MHAP Comethylation Analysis.

** Version 6: Optimized load_reference to stream-filter the genome. **
"""

import pandas as pd
import numpy as np
import subprocess
import sys
from tqdm import tqdm


def load_reference(cpg_file_path, chrom=None, max_pos=None):
    """
    Loads CpG reference.

    ** OPTIMIZATION **: If 'chrom' is provided, it uses a subprocess pipe
    (zcat | awk) to filter the file BEFORE loading it into Pandas.
    This drastically reduces RAM usage and startup time.
    """
    print(f"Loading reference from {cpg_file_path}...")

    input_source = cpg_file_path
    proc = None

    # If filtering is requested, set up the stream
    if chrom:
        print(f"--- STREAM FILTER: Loading only {chrom}", end="")
        if max_pos:
            print(f" (<= {max_pos} bp)", end="")
        print(" ---")

        # Build AWK command
        # Col 1 = Chr, Col 2 = Pos
        awk_cond = f'$1 == "{chrom}"'
        if max_pos:
            awk_cond += f" && $2 <= {max_pos}"

        cmd = f"zcat {cpg_file_path} | awk '{awk_cond}'"

        proc = subprocess.Popen(
            cmd,
            shell=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1024 * 1024,
        )
        input_source = proc.stdout

    try:
        cpg_ref = pd.read_csv(
            input_source,
            sep="\t",
            header=None,
            names=["chr", "pos"],
            usecols=[0, 1],
            dtype={"chr": str, "pos": int},
        )
    finally:
        if proc:
            if proc.stdout:
                proc.stdout.close()
            if proc.stderr:
                proc.stderr.close()
            proc.wait()

    if cpg_ref.empty:
        raise ValueError(
            f"Reference file yielded no data for {chrom} (max_pos={max_pos}). Check chromosome name format."
        )

    print("Creating chromosome-to-position map...")
    cpg_map = {k: v["pos"].values for k, v in cpg_ref.groupby("chr")}
    print(f"Reference loaded for {len(cpg_map)} chromosomes.")
    return cpg_map


def process_chunk(chunk_df, cpg_map_dict):
    """
    Processes a single chunk of an MHAP dataframe.
    """
    long_data = []

    valid_chrs = set(cpg_map_dict.keys())
    chunk_df = chunk_df[chunk_df["chr"].isin(valid_chrs)]

    if chunk_df.empty:
        return None

    chunk_df = chunk_df.copy()
    chunk_df["read_id"] = np.arange(len(chunk_df))

    for row in chunk_df.itertuples():
        if row.chr not in cpg_map_dict:
            continue

        ref_positions = cpg_map_dict[row.chr]

        start_idx = np.searchsorted(ref_positions, row.start)
        end_idx = np.searchsorted(ref_positions, row.end, side="right")
        read_cpgs = ref_positions[start_idx:end_idx]

        if len(read_cpgs) != len(row.mstr):
            continue

        meth_raw = np.frombuffer(row.mstr.encode("utf-8"), dtype=np.uint8)
        meth_states = meth_raw - 48

        valid_mask = (meth_states == 0) | (meth_states == 1)

        final_positions = read_cpgs[valid_mask]
        final_states = meth_states[valid_mask]

        for pos, state in zip(final_positions, final_states):
            long_data.append((row.read_id, row.chr, pos, state, row.nc))

    if not long_data:
        return None

    df_long = pd.DataFrame(long_data, columns=["read_id", "chr", "pos", "state", "nc"])
    df_long["state"] = df_long["state"].astype(np.int8)
    df_long["nc"] = df_long["nc"].astype(np.int32)

    merged = pd.merge(df_long, df_long, on="read_id", suffixes=("_1", "_2"))
    merged = merged[merged["pos_1"] < merged["pos_2"]]

    merged["is_cometh"] = merged["state_1"] == merged["state_2"]
    merged["weighted_cometh"] = np.where(merged["is_cometh"], merged["nc_1"], 0)

    grouped = merged.groupby(["chr_1", "pos_1", "pos_2"]).agg(
        total_reads=("nc_1", "sum"), cometh_reads=("weighted_cometh", "sum")
    )

    return grouped


def run_analysis(mhap_file_path, cpg_map, chunk_size=100000, file_label=None):
    """
    Orchestrates the analysis. Returns a DataFrame optimized for storage.
    """
    accumulated_results = []

    reader = pd.read_csv(
        mhap_file_path,
        sep="\t",
        header=None,
        names=["chr", "start", "end", "mstr", "nc", "strand"],
        dtype={
            "chr": str,
            "start": int,
            "end": int,
            "mstr": str,
            "nc": int,
            "strand": str,
        },
        chunksize=chunk_size,
    )

    desc_text = file_label if file_label else str(mhap_file_path)

    for chunk in tqdm(reader, desc=f"Processing {desc_text}"):
        res = process_chunk(chunk, cpg_map)
        if res is not None:
            accumulated_results.append(res)

    if not accumulated_results:
        return None

    full_concat = pd.concat(accumulated_results)
    final_df = full_concat.groupby(level=[0, 1, 2]).sum().reset_index()

    if final_df.empty:
        return None

    final_df.columns = ["chr", "pos1", "pos2", "total_reads", "cometh_reads"]

    final_df["pos1"] = final_df["pos1"].astype(np.int32)
    final_df["pos2"] = final_df["pos2"].astype(np.int32)
    final_df["total_reads"] = final_df["total_reads"].astype(np.int32)
    final_df["cometh_reads"] = final_df["cometh_reads"].astype(np.int32)

    return final_df
