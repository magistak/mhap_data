#!/usr/bin/env python3
"""Build a methylation beta matrix from per-CpG TSV files."""

from __future__ import annotations

import argparse
import gzip
import io
import sys
from array import array
from bisect import bisect_left
from pathlib import Path
from typing import Dict, Iterator, List, Tuple


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--list",
        required=True,
        help="File containing one path per line to processed TSV or TSV.GZ files",
    )
    parser.add_argument(
        "--out-prefix",
        default="beta_matrix/beta",
        help="Output prefix (directories created as needed)",
    )
    parser.add_argument(
        "--min-cov",
        type=int,
        default=5,
        help="Minimum coverage to include a CpG in the matrix",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=0,
        help="Limit number of files processed (0 disables)",
    )
    parser.add_argument(
        "--compress-level",
        type=int,
        default=6,
        help="Gzip compression level for outputs",
    )
    return parser.parse_args()


def natural_chrom_key(chrom: str) -> Tuple[int, str]:
    """Return ordering key to sort chromosome labels naturally."""

    label = chrom.lower().removeprefix("chr")
    if label.isdigit():
        return (0, f"{int(label):04d}")
    special = {"x": "23", "y": "24", "m": "25", "mt": "25"}
    if label in special:
        return (1, special[label])
    return (2, chrom)


def read_list(path: Path) -> List[Path]:
    files: List[Path] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            files.append(Path(stripped))
    return files


def to_sample_id(path: Path) -> str:
    name = path.name
    for suffix in (".tsv.gz", ".tsv", ".gz"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def open_table(path: Path) -> io.TextIOBase:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def read_header(handle: io.TextIOBase) -> Tuple[List[str], Dict[str, int]]:
    for raw in handle:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        columns = line.split("\t")
        lookup = {name: idx for idx, name in enumerate(columns)}
        return columns, lookup
    raise ValueError("Missing header line")


def iter_filtered_positions(
    min_cov: int,
    cov_index: int,
    chrom_index: int,
    pos_index: int,
    handle: io.TextIOBase,
) -> Iterator[Tuple[str, int]]:
    for raw in handle:
        if not raw:
            continue
        parts = raw.rstrip("\n").split("\t")
        if len(parts) <= cov_index or len(parts) <= pos_index or len(parts) <= chrom_index:
            continue
        cov_str = parts[cov_index]
        if not cov_str:
            continue
        try:
            cov = int(cov_str)
        except ValueError:
            continue
        if cov < min_cov:
            continue
        chrom = parts[chrom_index]
        try:
            pos = int(parts[pos_index])
        except ValueError:
            continue
        yield chrom, pos


def iter_filtered_betas(
    min_cov: int,
    cov_index: int,
    beta_index: int,
    chrom_index: int,
    pos_index: int,
    handle: io.TextIOBase,
) -> Iterator[Tuple[str, int, float]]:
    for raw in handle:
        if not raw:
            continue
        parts = raw.rstrip("\n").split("\t")
        if (
            len(parts) <= cov_index
            or len(parts) <= beta_index
            or len(parts) <= pos_index
            or len(parts) <= chrom_index
        ):
            continue
        cov_str = parts[cov_index]
        if not cov_str:
            continue
        try:
            cov = int(cov_str)
        except ValueError:
            continue
        if cov < min_cov:
            continue
        beta_str = parts[beta_index]
        if not beta_str or beta_str.upper() == "NA":
            continue
        try:
            beta = float(beta_str)
        except ValueError:
            continue
        chrom = parts[chrom_index]
        try:
            pos = int(parts[pos_index])
        except ValueError:
            continue
        if beta < 0.0:
            beta = 0.0
        elif beta > 1.0:
            beta = 1.0
        yield chrom, pos, beta


def write_na_blocks(handle: io.TextIOBase, count: int) -> None:
    if count <= 0:
        return
    block = "\tNA" * 1024
    while count >= 1024:
        handle.write(block)
        count -= 1024
    if count:
        handle.write("\tNA" * count)


def build_beta_matrix(args: argparse.Namespace) -> int:
    list_path = Path(args.list)
    files = read_list(list_path)
    if args.limit:
        files = files[: args.limit]
    if not files:
        print("No input files to process", file=sys.stderr)
        return 2

    list_dir = list_path.parent
    resolved: List[Path] = []
    samples: List[Tuple[str, Path]] = []
    for raw in files:
        path = (list_dir / raw).resolve() if not raw.is_absolute() else raw
        if not path.exists():
            print(f"WARNING: missing file {path}", file=sys.stderr)
            continue
        resolved.append(path)
        samples.append((to_sample_id(path), path))

    if not resolved:
        print("All input files were missing", file=sys.stderr)
        return 2

    coverage = max(args.min_cov, 0)
    positions_by_chrom: Dict[str, set[int]] = {}

    print(
        f"Pass 1/2: scanning {len(resolved)} files to collect CpGs (min_cov={coverage})",
        file=sys.stderr,
    )
    for index, path in enumerate(resolved, start=1):
        try:
            with open_table(path) as handle:
                _, columns = read_header(handle)
                try:
                    cov_idx = columns["cov"]
                    pos_idx = columns["pos"]
                    chrom_idx = columns["chrom"]
                except KeyError as exc:
                    raise ValueError(f"{path}: missing required column {exc}") from exc
                for chrom, pos in iter_filtered_positions(
                    coverage,
                    cov_idx,
                    chrom_idx,
                    pos_idx,
                    handle,
                ):
                    positions_by_chrom.setdefault(chrom, set()).add(pos)
        except Exception as error:  # pragma: no cover - reporting path specific failures
            print(f"ERROR reading {path}: {error}", file=sys.stderr)
            raise
        if index % 10 == 0 or index == len(resolved):
            unique_count = sum(len(s) for s in positions_by_chrom.values())
            print(
                f"  scanned {index}/{len(resolved)} files; unique CpGs so far: {unique_count:,}",
                file=sys.stderr,
            )

    if not positions_by_chrom:
        print("No CpGs passed coverage threshold", file=sys.stderr)
        return 3

    print("Sorting CpGs", file=sys.stderr)
    chrom_offsets: Dict[str, int] = {}
    pos_arrays: Dict[str, array] = {}
    ordered_chroms = sorted(positions_by_chrom.keys(), key=natural_chrom_key)
    total_cpgs = 0
    for chrom in ordered_chroms:
        sorted_pos = sorted(positions_by_chrom[chrom])
        arr = array("Q", sorted_pos)
        pos_arrays[chrom] = arr
        chrom_offsets[chrom] = total_cpgs
        total_cpgs += len(arr)

    positions_by_chrom.clear()

    if total_cpgs == 0:
        print("No CpGs after sorting", file=sys.stderr)
        return 3

    prefix = Path(args.out_prefix)
    ensure_parent(prefix)

    cpg_path = prefix.with_suffix("")
    cpg_path = cpg_path.parent / f"{cpg_path.name}.cpgs.tsv.gz"
    print(f"Writing CpG metadata to {cpg_path} ({total_cpgs:,} CpGs)", file=sys.stderr)
    ensure_parent(cpg_path)
    with gzip.open(cpg_path, "wt", encoding="utf-8", compresslevel=args.compress_level) as gz:
        gz.write("cpg_id\tchrom\tpos\n")
        identifier = 0
        for chrom in ordered_chroms:
            for pos in pos_arrays[chrom]:
                gz.write(f"{identifier}\t{chrom}\t{pos}\n")
                identifier += 1

    samples_path = prefix.with_suffix("")
    samples_path = samples_path.parent / f"{samples_path.name}.samples.tsv"
    print(f"Writing samples to {samples_path} ({len(samples)} samples)", file=sys.stderr)
    ensure_parent(samples_path)
    with samples_path.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tfile\n")
        for sample_id, path in samples:
            handle.write(f"{sample_id}\t{path}\n")

    matrix_path = prefix.with_suffix("")
    matrix_path = matrix_path.parent / f"{matrix_path.name}.matrix.tsv.gz"
    print(f"Pass 2/2: writing beta matrix to {matrix_path}", file=sys.stderr)
    ensure_parent(matrix_path)
    with gzip.open(
        matrix_path, "wt", encoding="utf-8", compresslevel=args.compress_level
    ) as gz:
        gz.write("sample")
        for column in range(total_cpgs):
            gz.write(f"\t{column}")
        gz.write("\n")
        for idx, (sample_id, path) in enumerate(samples, start=1):
            row_values: Dict[int, float] = {}
            with open_table(path) as handle:
                _, columns = read_header(handle)
                try:
                    cov_idx = columns["cov"]
                    beta_idx = columns["beta"]
                    pos_idx = columns["pos"]
                    chrom_idx = columns["chrom"]
                except KeyError as exc:
                    raise ValueError(f"{path}: missing required column {exc}") from exc
                for chrom, pos, beta in iter_filtered_betas(
                    coverage, cov_idx, beta_idx, chrom_idx, pos_idx, handle
                ):
                    if chrom not in pos_arrays:
                        continue
                    positions = pos_arrays[chrom]
                    offset = chrom_offsets[chrom]
                    pos_index = bisect_left(positions, pos)
                    if pos_index >= len(positions) or positions[pos_index] != pos:
                        continue
                    row_values[offset + pos_index] = beta

            gz.write(sample_id)
            written = 0
            for column in sorted(row_values):
                write_na_blocks(gz, column - written)
                gz.write(f"\t{row_values[column]:.6f}")
                written = column + 1
            if written < total_cpgs:
                write_na_blocks(gz, total_cpgs - written)
            gz.write("\n")
            if idx % 10 == 0 or idx == len(samples):
                print(f"  wrote {idx}/{len(samples)} rows", file=sys.stderr)

    print("Done", file=sys.stderr)
    return 0


def main() -> int:
    args = parse_args()
    return build_beta_matrix(args)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print("Interrupted", file=sys.stderr)
        raise SystemExit(130)
