#!/usr/bin/env python3
"""
Build a beta value matrix from processed per-CpG TSV.gz files.

Inputs
  - --list: Text file with one path per line to processed TSV.gz files
            (header: chrom pos cov meth beta), relative or absolute.
  - --min-cov: Minimum coverage per sample to include a CpG (default 5).

Outputs (using --out-prefix, default beta_matrix/beta)
    - <prefix>.cpgs.tsv.gz      columns: cpg_id,chrom,pos  (cpg_id is 0..N-1)
  - <prefix>.samples.tsv      columns: sample_id,file
    - <prefix>.matrix.tsv.gz    table: rows=samples, cols=cpg_id (0..N-1), values=beta, NA for missing

Notes
  - Rows are samples (as requested). Columns are the union of CpGs
    observed at coverage >= min-cov in any sample.
  - Matrix can be very wide; output is gzip-compressed TSV.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import gzip
import io
from typing import Dict, List, Tuple, Iterable, Optional

import pandas as pd


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", required=True, help="File containing paths to processed TSV.gz files (one per line)")
    ap.add_argument("--out-prefix", default="beta_matrix/beta", help="Output prefix (directory will be created if missing)")
    ap.add_argument("--min-cov", type=int, default=5, help="Minimum coverage per-sample to include a CpG")
    ap.add_argument("--limit", type=int, default=0, help="For debugging: limit number of files processed (0=all)")
    ap.add_argument("--chunksize", type=int, default=500_000, help="Rows per chunk when streaming large TSVs")
    ap.add_argument("--compress-level", type=int, default=6, help="Gzip compression level for outputs (1=faster, 9=smaller)")
    return ap.parse_args()


def natural_chrom_key(ch: str) -> Tuple[int, str]:
    """Sort key to order chr1..chr22, chrX, chrY, chrM/MT, then others lexicographically."""
    s = ch.lower().removeprefix("chr")
    if s.isdigit():
        return (0, f"{int(s):04d}")
    order = {"x": 23, "y": 24, "m": 25, "mt": 25}
    if s in order:
        return (1, f"{order[s]:04d}")
    return (2, ch)


def read_list(list_path: Path) -> List[Path]:
    files: List[Path] = []
    with open(list_path, "r") as f:
        for line in f:
            p = line.strip()
            if not p or p.startswith("#"):
                continue
            files.append(Path(p))
    return files


def to_sample_id(p: Path) -> str:
    name = p.name
    for suf in (".tsv.gz", ".tsv", ".gz"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def main() -> int:
    args = parse_args()
    base = Path.cwd()
    list_path = Path(args._get_kwargs()[0][1]) if hasattr(args, "_get_kwargs") else Path(args.list)  # type: ignore
    list_path = Path(args.list)
    out_prefix = Path(args.out_prefix)
    ensure_parent(out_prefix)

    files_in = read_list(list_path)
    if args.limit and args.limit > 0:
        files_in = files_in[: args.limit]
    if not files_in:
        print("No input files found in list", file=sys.stderr)
        return 2

    # Resolve files relative to the list file directory or CWD
    list_dir = list_path.parent
    resolved: List[Path] = []
    for p in files_in:
        rp = (list_dir / p).resolve() if not p.is_absolute() else p
        resolved.append(rp)

    # Pass 1: build union of CpGs (cov >= min_cov in any sample), using chunked streaming for scalability
    print(f"Pass 1/2: scanning {len(resolved)} files to build CpG union (min_cov={args.min_cov})", file=sys.stderr)
    cpg_set: set[Tuple[str, int]] = set()
    sample_rows: List[Tuple[str, str]] = []  # (sample_id, file)
    for i, f in enumerate(resolved, 1):
        if not f.exists():
            print(f"WARNING: missing file {f}", file=sys.stderr)
            continue
        sample_id = to_sample_id(f)
        sample_rows.append((sample_id, str(f)))
        # read minimal cols in chunks
        reader = pd.read_csv(
            f,
            sep="\t",
            compression="gzip" if f.suffix == ".gz" or f.suffixes[-1:] == [".gz"] else None,
            usecols=["chrom", "pos", "cov"],
            dtype={"chrom": "string", "pos": "int32", "cov": "int32"},
            chunksize=args.chunksize,
        )
        for chunk in reader:
            flt = chunk[chunk["cov"] >= args.min_cov]
            if not flt.empty:
                # Update set with tuples of (chrom, pos)
                cpg_set.update(zip(flt["chrom"].astype(str), flt["pos"].astype(int)))
        if i % 10 == 0 or i == len(resolved):
            print(f"  scanned {i}/{len(resolved)} files; unique CpGs so far: {len(cpg_set):,}", file=sys.stderr)

    if not cpg_set:
        print("No CpGs passed the coverage filter across all samples.", file=sys.stderr)
        return 3

    # Sort CpGs: by chrom (natural), then pos
    print("Sorting CpGs...", file=sys.stderr)
    # group by chrom for faster sort
    chrom_groups: Dict[str, List[int]] = {}
    for ch, pos in cpg_set:
        chrom_groups.setdefault(ch, []).append(pos)
    sorted_chroms = sorted(chrom_groups.keys(), key=natural_chrom_key)
    ordered: List[Tuple[str, int]] = []
    for ch in sorted_chroms:
        positions = sorted(chrom_groups[ch])
        ordered.extend((ch, p) for p in positions)

    # Build numeric CpG IDs (0..N-1) and index
    num_cpgs = len(ordered)
    cpg_index: Dict[Tuple[str, int], int] = {k: i for i, k in enumerate(ordered)}

    # Write CpG metadata file
    cpg_path = out_prefix.with_suffix("")
    cpg_path = cpg_path.parent / f"{cpg_path.name}.cpgs.tsv.gz"
    ensure_parent(cpg_path)
    print(f"Writing CpG metadata to {cpg_path} ({num_cpgs:,} CpGs)", file=sys.stderr)
    with gzip.open(cpg_path, "wt", compresslevel=args.compress_level) as gz:
        gz.write("cpg_id\tchrom\tpos\n")
        for idx, (ch, pos) in enumerate(ordered):
            gz.write(f"{idx}\t{ch}\t{pos}\n")

    # Write samples file
    samples_path = out_prefix.with_suffix("")
    samples_path = samples_path.parent / f"{samples_path.name}.samples.tsv"
    print(f"Writing samples to {samples_path} ({len(sample_rows)} samples)", file=sys.stderr)
    ensure_parent(samples_path)
    with open(samples_path, "w") as f:
        f.write("sample_id\tfile\n")
        for sid, fp in sample_rows:
            f.write(f"{sid}\t{fp}\n")

    # Pass 2: build and write matrix, row-by-row, gzipped
    matrix_path = out_prefix.with_suffix("")
    matrix_path = matrix_path.parent / f"{matrix_path.name}.matrix.tsv.gz"
    print(f"Pass 2/2: writing beta matrix to {matrix_path}", file=sys.stderr)
    ensure_parent(matrix_path)
    with gzip.open(matrix_path, "wt", compresslevel=args.compress_level) as gz:
        # header
        gz.write("sample\t" + "\t".join(str(i) for i in range(num_cpgs)) + "\n")
        for i, (sid, fp) in enumerate(sample_rows, 1):
            path = Path(fp)
            # build row buffer with NA
            row = ["NA"] * num_cpgs
            reader2 = pd.read_csv(
                path,
                sep="\t",
                compression="gzip" if path.suffix == ".gz" or path.suffixes[-1:] == [".gz"] else None,
                usecols=["chrom", "pos", "cov", "beta"],
                dtype={"chrom": "string", "pos": "int32", "cov": "int32", "beta": "float32"},
                chunksize=args.chunksize,
            )
            any_data = False
            for chunk in reader2:
                flt = chunk[chunk["cov"] >= args.min_cov]
                if flt.empty:
                    continue
                any_data = True
                for ch, pos, b in zip(flt["chrom"].astype(str), flt["pos"].astype(int), flt["beta" ].astype(float)):
                    col = cpg_index.get((ch, int(pos)))
                    if col is None:
                        continue
                    # clamp to [0,1]
                    if b < 0:
                        b = 0.0
                    elif b > 1:
                        b = 1.0
                    row[col] = f"{b:.6f}"
            # write row (all NA if no data)
            gz.write(sid + "\t" + "\t".join(row) + "\n")
            if i % 10 == 0 or i == len(sample_rows):
                print(f"  wrote {i}/{len(sample_rows)} rows", file=sys.stderr)

    print("Done.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print("Interrupted", file=sys.stderr)
        raise SystemExit(130)
