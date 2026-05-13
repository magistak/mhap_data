#!/usr/bin/env python3
"""
Alternative approach using PyArrow/Parquet for columnar storage and faster I/O.
"""

import argparse
import multiprocessing as mp
import sys
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", required=True, help="File with TSV.gz paths")
    parser.add_argument("--out-prefix", default="beta_matrix/beta_arrow", help="Output prefix")
    parser.add_argument("--min-cov", type=int, default=5, help="Minimum coverage")
    parser.add_argument("--n-jobs", type=int, default=mp.cpu_count()//2, help="Parallel jobs")
    return parser.parse_args()


def process_sample_to_parquet(args):
    """Convert individual TSV.gz to Parquet for faster subsequent access."""
    file_path, min_cov, out_dir = args
    
    try:
        # Read with pandas (still fastest for gzipped TSV)
        df = pd.read_csv(
            file_path, 
            sep="\t",
            dtype={"chrom": "category", "pos": "uint32", "cov": "uint16", "beta": "float32"}
        )
        
        # Filter by coverage
        df = df[df["cov"] >= min_cov]
        
        if df.empty:
            return None
            
        # Add sample_id column
        sample_id = file_path.stem.replace(".tsv", "")
        df["sample_id"] = sample_id
        
        # Write to Parquet (much faster subsequent reads)
        out_path = out_dir / f"{sample_id}.parquet"
        df.to_parquet(out_path, compression="snappy", index=False)
        
        return len(df)
        
    except Exception as e:
        print(f"Error processing {file_path}: {e}", file=sys.stderr)
        return None


def build_matrix_from_parquet(parquet_dir: Path, out_prefix: Path):
    """Build matrix from Parquet files using PyArrow for speed."""
    
    parquet_files = list(parquet_dir.glob("*.parquet"))
    print(f"Building matrix from {len(parquet_files)} Parquet files", file=sys.stderr)
    
    # Read all parquet files and combine
    tables = []
    for pf in parquet_files:
        table = pq.read_table(pf)
        tables.append(table)
    
    # Concatenate all tables
    combined = pa.concat_tables(tables)
    df = combined.to_pandas()
    
    # Get unique CpGs and sort
    cpg_info = df[["chrom", "pos"]].drop_duplicates().sort_values(["chrom", "pos"])
    cpg_info["cpg_id"] = range(len(cpg_info))
    
    # Pivot to create matrix (this is the expensive operation)
    print("Creating pivot table (this may take time)...", file=sys.stderr)
    matrix = df.pivot_table(
        index="sample_id", 
        columns=["chrom", "pos"], 
        values="beta",
        aggfunc="first"  # In case of duplicates
    )
    
    # Write outputs
    cpg_path = out_prefix.with_suffix(".cpgs.parquet")
    cpg_info.to_parquet(cpg_path, index=False)
    
    samples_path = out_prefix.with_suffix(".samples.parquet") 
    sample_info = pd.DataFrame({"sample_id": matrix.index})
    sample_info.to_parquet(samples_path, index=False)
    
    matrix_path = out_prefix.with_suffix(".matrix.parquet")
    matrix.to_parquet(matrix_path, compression="snappy")
    
    print(f"Matrix shape: {matrix.shape}", file=sys.stderr)
    print(f"Outputs written to {out_prefix}.*", file=sys.stderr)


def main():
    args = parse_args()
    
    # Read file list
    with open(args.list) as f:
        file_paths = [Path(line.strip()) for line in f if line.strip()]
    
    # Create temp directory for Parquet files
    temp_dir = Path(args.out_prefix).parent / "temp_parquet"
    temp_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"Converting {len(file_paths)} files to Parquet using {args.n_jobs} workers", file=sys.stderr)
    
    # Convert to Parquet in parallel
    with mp.Pool(args.n_jobs) as pool:
        convert_args = [(fp, args.min_cov, temp_dir) for fp in file_paths]
        results = pool.map(process_sample_to_parquet, convert_args)
    
    successful = [r for r in results if r is not None]
    print(f"Successfully converted {len(successful)} files", file=sys.stderr)
    
    # Build final matrix
    out_path = Path(args.out_prefix)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    build_matrix_from_parquet(temp_dir, out_path)
    
    # Cleanup temp files
    import shutil
    shutil.rmtree(temp_dir)


if __name__ == "__main__":
    main()