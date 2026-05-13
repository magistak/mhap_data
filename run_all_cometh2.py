#!/usr/bin/env python
# coding: utf-8

"""
run_all_cometh.py: Phase 1 - The Parquet Mapper.

Processes MHAP files in parallel and saves raw data to Parquet.

** UPDATED **: Efficient Reference Loading.
Passes --chrom and --max_pos filters directly to the reference loader
to avoid parsing the full genome into RAM.

Output: cometh/raw_parquet/batch_{id}.parquet

Usage:
    python run_all_cometh.py --chrom chr1 --max_pos 10000000 --limit 50
"""

import os

# --- CRITICAL RESOURCE CAPPING ---
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import sys
import glob
import time
import argparse
import multiprocessing
import math
import subprocess
import pandas as pd
from tqdm import tqdm
import cometh2 as cometh

# --- Configuration ---
MAX_PROCESSES = 10
RAW_DIR = "raw/"
OUTPUT_DIR = "cometh/raw_parquet2/"
CPG_REF_FILE = "idx/hg19_CpG.gz"
CHUNK_SIZE = 100000
MAX_FILES_PER_WORKER = 25 # updated from 10 to 25

# Global variables for worker processes
worker_cpg_map = None
worker_chrom = None
worker_max_pos = None


def worker_init(shared_cpg_map, filter_chrom, filter_max_pos):
    """
    Initialize global variables in the worker process.
    """
    global worker_cpg_map
    global worker_chrom
    global worker_max_pos
    worker_cpg_map = shared_cpg_map
    worker_chrom = filter_chrom
    worker_max_pos = filter_max_pos


def process_batch(file_list, batch_id):
    try:
        batch_dfs = []
        processed_count = 0

        for mhap_file in file_list:
            basename = os.path.basename(mhap_file)
            sample_id = basename.replace(".mhap.gz", "")

            start_time = time.time()

            # Prepare Input Source
            input_source = mhap_file
            proc = None

            # --- OPTIMIZATION: Stream Filtering for MHAP Files ---
            if worker_chrom:
                # Build AWK command
                awk_cond = f'$1 == "{worker_chrom}"'

                # Add position filter if requested
                if worker_max_pos:
                    awk_cond += f" && $2 <= {worker_max_pos}"

                cmd = f"zcat {mhap_file} | awk '{awk_cond}'"

                # Start the subprocess pipe
                proc = subprocess.Popen(
                    cmd,
                    shell=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    bufsize=1024 * 1024,  # 1MB buffer
                )
                input_source = proc.stdout

            try:
                # Run Analysis
                # Pass file_label for pretty logs
                df = cometh.run_analysis(
                    input_source,
                    worker_cpg_map,
                    chunk_size=CHUNK_SIZE,
                    file_label=basename,
                )

                elapsed = time.time() - start_time
                print(f"Processed {basename} in {elapsed:.2f}s")

                if df is not None and not df.empty:
                    df["sample"] = sample_id
                    batch_dfs.append(df)
                    processed_count += 1

            finally:
                # CLEANUP: Close pipes and wait for subprocess
                if proc:
                    if proc.stdout:
                        proc.stdout.close()
                    if proc.stderr:
                        proc.stderr.close()
                    proc.wait()

        if not batch_dfs:
            return f"EmptyBatch-{batch_id}"

        batch_start = time.time()

        # Concatenate Batch
        full_batch_df = pd.concat(batch_dfs, ignore_index=True)

        # Optimize types
        full_batch_df["chr"] = full_batch_df["chr"].astype("category")
        full_batch_df["sample"] = full_batch_df["sample"].astype("category")

        out_path = os.path.join(OUTPUT_DIR, f"batch_{batch_id}.parquet")
        full_batch_df.to_parquet(out_path, compression="zstd", index=False)

        batch_elapsed = time.time() - batch_start
        print(f"Batch {batch_id} saved in {batch_elapsed:.2f}s")

        return f"Success-{batch_id}: {processed_count} files -> {out_path}"

    except Exception as e:
        return f"Error-{batch_id}: {str(e)}"


def main():
    parser = argparse.ArgumentParser(description="Run Comethylation Mapper")
    parser.add_argument("--limit", type=int, help="Limit to first N files")
    parser.add_argument(
        "--chrom", type=str, help="Limit to specific chromosome (e.g. chr1)"
    )
    parser.add_argument(
        "--max_pos", type=int, help="Limit to positions <= N (requires --chrom)"
    )
    args = parser.parse_args()

    # Input Validation
    if args.max_pos and not args.chrom:
        sys.exit("Error: --max_pos requires --chrom to be set.")

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("Loading Reference Genome...")
    # Pass filters directly to the loader to avoid loading full genome
    cpg_map = cometh.load_reference(
        CPG_REF_FILE, chrom=args.chrom, max_pos=args.max_pos
    )

    all_files = sorted(glob.glob(os.path.join(RAW_DIR, "*.mhap.gz")))
    if not all_files:
        sys.exit("No files found.")

    if args.limit:
        print(f"--- TEST MODE: Processing only first {args.limit} files ---")
        all_files = all_files[: args.limit]

    # --- DYNAMIC BATCH SIZING ---
    total_files = len(all_files)
    ideal_batch_size = math.ceil(total_files / MAX_PROCESSES)
    actual_batch_size = min(MAX_FILES_PER_WORKER, ideal_batch_size)
    actual_batch_size = max(1, actual_batch_size)

    batches = []
    for i in range(0, total_files, actual_batch_size):
        batch_files = all_files[i : i + actual_batch_size]
        batches.append((batch_files, i))

    print(
        f"Processing {total_files} files in {len(batches)} batches (Batch Size: {actual_batch_size})..."
    )

    # Pass the filters to the workers via initargs
    pool_args = (cpg_map, args.chrom, args.max_pos)

    with multiprocessing.Pool(
        MAX_PROCESSES, initializer=worker_init, initargs=pool_args, maxtasksperchild=1
    ) as pool:
        jobs = [pool.apply_async(process_batch, args=(b[0], b[1])) for b in batches]

        results = []
        for job in tqdm(jobs):
            results.append(job.get())

    print("\n--- Mapper Complete ---")
    print(f"Successes: {sum(1 for r in results if r.startswith('Success'))}")
    print(f"Empty:     {sum(1 for r in results if r.startswith('EmptyBatch'))}")
    print(f"Errors:    {sum(1 for r in results if r.startswith('Error'))}")


if __name__ == "__main__":
    main()
