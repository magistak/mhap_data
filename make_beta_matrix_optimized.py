#!/usr/bin/env python3
"""
Optimized beta matrix generation using parallel processing and efficient data structures.
"""

import argparse
import gzip
import multiprocessing as mp
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import polars as pl


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", required=True, help="File with TSV.gz paths")
    parser.add_argument("--out-prefix", default="beta_matrix/beta_opt", help="Output prefix")
    parser.add_argument("--min-cov", type=int, default=5, help="Minimum coverage")
    parser.add_argument("--n-jobs", type=int, default=mp.cpu_count(), help="Parallel jobs")
    parser.add_argument("--chunk-size", type=int, default=50, help="Files per chunk")
    return parser.parse_args()


def process_file_chunk(args: Tuple[List[Path], int]) -> Tuple[Set[Tuple[str, int]], Dict[str, Dict[Tuple[str, int], float]]]:
    """Process a chunk of files in parallel. Returns (cpg_set, sample_data)."""
    files, min_cov = args
    cpg_set = set()
    sample_data = {}
    
    for file_path in files:
        try:
            # Use Polars for faster TSV parsing
            df = pl.read_csv(
                file_path,
                separator="\t",
                dtypes={"chrom": pl.Utf8, "pos": pl.UInt32, "cov": pl.UInt16, "beta": pl.Float32}
            )
            
            # Filter by coverage in one operation
            filtered = df.filter(pl.col("cov") >= min_cov)
            
            if filtered.height == 0:
                continue
                
            sample_id = file_path.stem.replace(".tsv", "")
            sample_betas = {}
            
            # Vectorized operations
            for row in filtered.iter_rows():
                chrom, pos, cov, meth, beta = row
                cpg_key = (chrom, pos)
                cpg_set.add(cpg_key)
                sample_betas[cpg_key] = beta
                
            sample_data[sample_id] = sample_betas
            
        except Exception as e:
            print(f"Error processing {file_path}: {e}", file=sys.stderr)
            
    return cpg_set, sample_data


def natural_sort_key(chrom: str) -> Tuple[int, int]:
    """Natural sorting for chromosomes."""
    chrom = chrom.lower().replace("chr", "")
    if chrom.isdigit():
        return (0, int(chrom))
    elif chrom == "x":
        return (1, 23)
    elif chrom == "y":
        return (1, 24)
    elif chrom in ("m", "mt"):
        return (1, 25)
    else:
        return (2, hash(chrom))


def main():
    args = parse_args()
    
    # Read file list
    with open(args.list) as f:
        file_paths = [Path(line.strip()) for line in f if line.strip()]
    
    print(f"Processing {len(file_paths)} files with {args.n_jobs} workers", file=sys.stderr)
    
    # Split files into chunks for parallel processing
    chunks = [file_paths[i:i + args.chunk_size] for i in range(0, len(file_paths), args.chunk_size)]
    chunk_args = [(chunk, args.min_cov) for chunk in chunks]
    
    # Process chunks in parallel
    all_cpgs = set()
    all_sample_data = {}
    
    with mp.Pool(args.n_jobs) as pool:
        results = pool.map(process_file_chunk, chunk_args)
        
        for cpg_set, sample_data in results:
            all_cpgs.update(cpg_set)
            all_sample_data.update(sample_data)
    
    print(f"Found {len(all_cpgs)} unique CpGs across {len(all_sample_data)} samples", file=sys.stderr)
    
    # Sort CpGs efficiently
    cpg_list = sorted(all_cpgs, key=lambda x: (natural_sort_key(x[0]), x[1]))
    cpg_to_idx = {cpg: i for i, cpg in enumerate(cpg_list)}
    
    # Create output directory
    out_path = Path(args.out_prefix)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    
    # Write CpGs metadata
    cpg_path = out_path.with_suffix(".cpgs.tsv.gz")
    with gzip.open(cpg_path, "wt") as f:
        f.write("cpg_id\tchrom\tpos\n")
        for i, (chrom, pos) in enumerate(cpg_list):
            f.write(f"{i}\t{chrom}\t{pos}\n")
    
    # Write samples metadata
    samples_path = out_path.with_suffix(".samples.tsv")
    with open(samples_path, "w") as f:
        f.write("sample_id\tfile\n")
        for sample_id in all_sample_data:
            f.write(f"{sample_id}\t{sample_id}.tsv.gz\n")
    
    # Write matrix using numpy for efficiency
    matrix_path = out_path.with_suffix(".matrix.tsv.gz")
    with gzip.open(matrix_path, "wt") as f:
        # Header
        f.write("sample\t" + "\t".join(str(i) for i in range(len(cpg_list))) + "\n")
        
        for sample_id, betas in all_sample_data.items():
            row = np.full(len(cpg_list), np.nan, dtype=np.float32)
            
            for cpg, beta in betas.items():
                if cpg in cpg_to_idx:
                    row[cpg_to_idx[cpg]] = beta
            
            # Format row efficiently
            row_str = [f"{x:.6f}" if not np.isnan(x) else "NA" for x in row]
            f.write(f"{sample_id}\t" + "\t".join(row_str) + "\n")
    
    print("Optimization complete!", file=sys.stderr)


if __name__ == "__main__":
    main()