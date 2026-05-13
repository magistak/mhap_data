#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""mhap2cpg: Ultra-fast per‑CpG coverage and methylation (β) from mHap + CpG.gz

High-performance implementation optimized for speed & memory efficiency.

Key features:
    * Direct CpG-coordinate mapping (haplotype chars map ONLY to CpG sites).
        * Chromosome-parallel OR file-parallel processing modes (auto-selected).
    * On‑demand or full preload CpG index (``--cpg-preload lazy|all``).
    * Buffered Parquet output only (BedGraph removed for performance & simplicity).
    * Graceful hap/CpG length mismatch truncation with aggregated warnings.

Example:
    python mhap2cpg.py \
            --mhap sample1.mhap.gz --mhap sample2.mhap.gz \
            --cpg idx/hg19_CpG.gz \
            --out-prefix sample \
            --threads 8 \
            --cpg-preload all

Inputs:
    * One or more bgzip + tabix indexed *.mhap.gz files (+ *.tbi).
    * A bgzip + tabix indexed CpG.gz with CpG coordinates (1‑based positions).

Output (strand merged):
    * <prefix>.per_cpg.parquet  columns: chrom, pos, cov, meth, beta

Notes:
    * β = meth / cov (float32); cov==0 rows omitted.
      * Parallel strategies are auto-selected:
          chrom  -> Each chromosome processed in its own task (few files, many chroms)
          file   -> Each input file processed in its own task with per‑chromosome reduction (many files)
        Heuristic chooses based on counts of files, chromosomes, and threads.

Dependencies: pysam numpy pyarrow typer tqdm (pandas optional downstream)
"""
from __future__ import annotations
import os, sys, math, gzip
from pathlib import Path
from typing import Iterable, List, Tuple, Dict, Optional
import logging
from collections import defaultdict
import subprocess

import numpy as np
try:
    import pandas as pd
except Exception:  # pragma: no cover
    pd = None  # type: ignore
import pysam
import typer
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed
from threading import Lock

app = typer.Typer(add_completion=False, no_args_is_help=True)

# ----------------------------- Logging -------------------------------------
LOGGER = logging.getLogger("mhap2cpg")
_handler = logging.StreamHandler()
_handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
LOGGER.addHandler(_handler)
LOGGER.setLevel(logging.INFO)

# ----------------------------- Utilities -----------------------------------

def ensure_tabix(fname: Path) -> None:
    if not fname.exists():
        raise FileNotFoundError(f"Missing file: {fname}")
    if not fname.suffixes[-1:] == [".gz"]:
        raise ValueError(f"{fname} must be bgzip-compressed (.gz)")
    idx = Path(str(fname) + ".tbi")
    if not idx.exists():
        raise FileNotFoundError(f"Missing Tabix index: {idx}")


def parse_int(s: str) -> Optional[int]:
    try:
        return int(s)
    except Exception:
        return None


# ----------------------------- CpG index -----------------------------------

class FastCpGIndex:
    """Memory-efficient CpG index with optional full preload.

    Supports two modes:
      - lazy (default): load chromosomes on first access
      - all: preload all chromosomes upfront (faster for many lookups)
    """

    def __init__(self, cpg_gz: Path, mode: str = "lazy"):
        self.cpg_gz = cpg_gz
        self.mode = mode
        self.chrom_positions: Dict[str, Dict[int, int]] = {}
        self.chrom_arrays: Dict[str, np.ndarray] = {}
        ensure_tabix(cpg_gz)
        if mode == "all":
            tbx = pysam.TabixFile(str(cpg_gz))
            try:
                for chrom in tbx.contigs:
                    self._load_chromosome_internal(chrom, tbx)
            finally:
                tbx.close()

    def _load_chromosome_internal(self, chrom: str, tbx: pysam.TabixFile) -> None:
        if chrom in self.chrom_positions:
            return
        positions = []
        pos_to_idx = {}
        for line in tbx.fetch(chrom):
            if not line or line[0] in ("#", "t"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            pos = parse_int(parts[1])
            if pos is None:
                continue
            idx = len(positions)
            positions.append(pos)
            pos_to_idx[pos] = idx
        if positions:
            self.chrom_arrays[chrom] = np.array(positions, dtype=np.int32)
            self.chrom_positions[chrom] = pos_to_idx

    def load_chromosome(self, chrom: str) -> None:
        if chrom in self.chrom_positions:
            return
        tbx = pysam.TabixFile(str(self.cpg_gz))
        try:
            if chrom in tbx.contigs:
                self._load_chromosome_internal(chrom, tbx)
        finally:
            tbx.close()
    
    def get_position_range(self, chrom: str, start: int, end: int) -> Tuple[int, int, np.ndarray]:
        """Get index range and positions for start-end interval."""
        if chrom not in self.chrom_positions:
            return -1, -1, np.array([])
        
        pos_dict = self.chrom_positions[chrom]
        pos_array = self.chrom_arrays[chrom]
        
        # Find the range of positions within [start, end)
        valid_positions = []
        valid_indices = []
        
        for i, pos in enumerate(pos_array):
            if start <= pos < end:
                valid_positions.append(pos)
                valid_indices.append(i)
            elif pos >= end:
                break
        
        if not valid_indices:
            return -1, -1, np.array([])
        
        return valid_indices[0], valid_indices[-1] + 1, np.array(valid_indices, dtype=np.int32)


# ----------------------------- Fast CpG Index -----------------------------

class CpGAccumulator:
    """Memory-efficient accumulator for CpG methylation data."""
    
    def __init__(self, int64: bool = False):
        self.dtype = np.int64 if int64 else np.int32
        # Use dict for O(1) lookups: pos -> [cov, meth]
        self.accumulator: Dict[int, np.ndarray] = {}
    
    def add_coverage(self, pos: int, count: int, is_methylated: bool) -> None:
        """Add coverage at a specific position."""
        if pos not in self.accumulator:
            self.accumulator[pos] = np.array([0, 0], dtype=self.dtype)
        
        self.accumulator[pos][0] += count  # coverage
        if is_methylated:
            self.accumulator[pos][1] += count  # methylated
    
    def get_results(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Get sorted positions, coverage, and methylation arrays."""
        if not self.accumulator:
            return np.array([]), np.array([]), np.array([])
        
        positions = sorted(self.accumulator.keys())
        pos_array = np.array(positions, dtype=np.int32)
        cov_array = np.array([self.accumulator[p][0] for p in positions], dtype=self.dtype)
        meth_array = np.array([self.accumulator[p][1] for p in positions], dtype=self.dtype)
        
        return pos_array, cov_array, meth_array


def decode_hap_to_bits(s: str, dtype=np.int8) -> np.ndarray:
    """Convert haplotype string to binary methylation calls.

    Parameters
    ----------
    s : str
        Haplotype string containing '0'/'1' characters.
    dtype : numpy dtype
        Integer dtype for result (default int8 to minimize casting overhead).
    """
    if not s:
        return np.empty(0, dtype=dtype)
    a = np.frombuffer(s.encode('ascii'), dtype=np.uint8)
    return (a == 49).astype(dtype, copy=False)  # 49 == ord('1')


def process_mhap_batch(lines: List[str], accumulator: CpGAccumulator) -> int:
    """Process multiple mHap lines efficiently in batch."""
    processed = 0
    
    for line in lines:
        if not line:
            continue
            
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            LOGGER.warning("Malformed mHap row (<6 fields)")
            continue
            
        # Parse fields
        start = parse_int(parts[1])
        end = parse_int(parts[2])
        hap = parts[3]
        count = parse_int(parts[4])
        
        if start is None or end is None or count is None or count <= 0:
            LOGGER.warning("Invalid coordinates or count")
            continue
        
        # Process each position in the haplotype
        if len(hap) != (end - start + 1):
            LOGGER.warning(
                f"Span base count {end - start + 1} != hap length {len(hap)} (expected: hap encodes CpGs only). Truncating to min length for legacy batch path"
            )
            actual_len = min(len(hap), end - start + 1)
            end = start + actual_len - 1
            hap = hap[:actual_len]
        
        # Add to accumulator
        for i, pos in enumerate(range(start, end + 1)):
            if i < len(hap):
                is_meth = hap[i] == '1'
                accumulator.add_coverage(pos, count, is_meth)
        
        processed += 1
    
    return processed


_MISMATCH_COUNT = 0
_MISMATCH_SAMPLES: List[str] = []
_MISMATCH_LOCK = Lock()

def apply_mhap_row(line: str, pos_arr: np.ndarray, cov: np.ndarray, meth: np.ndarray) -> Tuple[bool, Optional[str]]:
    """Parse and apply one mHap row to accumulators.
    Returns (applied_ok, err_msg_if_any)
    """
    if not line:
        return False, None
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 6:
        return False, "Malformed mHap row (<6 fields)"
    # fields: chrom, start, end, hap, count, strand
    start = parse_int(parts[1]); end = parse_int(parts[2]); hap = parts[3]; count = parse_int(parts[4])
    if start is None or end is None or count is None:
        return False, "Non-integer coordinate or count"
    if count <= 0:
        return False, None

    lo = int(np.searchsorted(pos_arr, start, side='left'))
    hi = int(np.searchsorted(pos_arr, end, side='right'))
    seg_len = hi - lo
    if seg_len <= 0:
        return False, "start/end not found in CpG list"
    if seg_len != len(hap):
        global _MISMATCH_COUNT, _MISMATCH_SAMPLES
        with _MISMATCH_LOCK:
            _MISMATCH_COUNT += 1
            if len(_MISMATCH_SAMPLES) < 5:
                _MISMATCH_SAMPLES.append(
                    f"interval=[{start},{end}] cpgs={seg_len} hap_len={len(hap)}"
                )
        m = min(seg_len, len(hap))
        hi = lo + m
        hap = hap[:m]
        seg_len = m

    bits = decode_hap_to_bits(hap, dtype=meth.dtype)
    cov_slice = cov[lo:hi]
    meth_slice = meth[lo:hi]
    cov_slice += count
    # Safe accumulation: cast bits to accumulator dtype before multiply
    bits_i = bits.astype(meth_slice.dtype, copy=False)
    np.add(meth_slice, bits_i * count, out=meth_slice, casting='unsafe')
    return True, None


def process_chromosome(
    chrom: str,
    mhaps: List[Path],
    pos_arr: np.ndarray,
    int64: bool,
) -> Tuple[str, np.ndarray, np.ndarray, np.ndarray]:
    """Process a chromosome mapping haplotype bits onto TRUE CpG positions.

    This replaces the previous base-by-base expansion which incorrectly
    assumed haplotype length == genomic span. The correct interpretation is
    that haplotype characters correspond ONLY to CpG sites within the
    [start, end] interval (inclusive). We therefore:
      1. Pre-load CpG positions (pos_arr) for the chromosome.
      2. For each mHap row, locate CpGs in [start, end] via searchsorted.
      3. Trim / skip rows with mismatched hap length depending on --strict.
    """
    if pos_arr is None or len(pos_arr) == 0:
        return chrom, np.array([]), np.array([]), np.array([])

    cov = np.zeros(len(pos_arr), dtype=np.int64 if int64 else np.int32)
    meth = np.zeros(len(pos_arr), dtype=np.int64 if int64 else np.int32)

    for mhap in mhaps:
        ensure_tabix(mhap)
        tbx = pysam.TabixFile(str(mhap))
        try:
            if chrom not in tbx.contigs:
                continue
            for line in tbx.fetch(chrom):
                ok, err = apply_mhap_row(line, pos_arr, cov, meth)
                if (not ok) and err:
                    LOGGER.debug(f"{chrom}: {err}")
        finally:
            tbx.close()

    return chrom, pos_arr, cov, meth


def process_file_worker(
    mhap_file: Path,
    chroms: List[str],
    cpg_arrays: Dict[str, np.ndarray],
    aggregators: Dict[str, Tuple[np.ndarray, np.ndarray]],
    chrom_locks: Dict[str, Lock],
    int64: bool,
) -> None:
    """File-level worker: process one mHap file across all chromosomes.

    Builds local cov/meth arrays per chromosome then reduces into shared
    aggregators protected by per-chromosome locks.
    """
    ensure_tabix(mhap_file)
    tbx = pysam.TabixFile(str(mhap_file))
    try:
        file_contigs = set(tbx.contigs)
        for chrom in chroms:
            if chrom not in file_contigs:
                continue
            pos_arr = cpg_arrays[chrom]
            if pos_arr.size == 0:
                continue
            local_cov = np.zeros(pos_arr.size, dtype=np.int64 if int64 else np.int32)
            local_meth = np.zeros(pos_arr.size, dtype=np.int64 if int64 else np.int32)
            for line in tbx.fetch(chrom):
                ok, err = apply_mhap_row(line, pos_arr, local_cov, local_meth)
                if (not ok) and err:
                    LOGGER.debug(f"{chrom}: {err}")
            with chrom_locks[chrom]:
                agg_cov, agg_meth = aggregators[chrom]
                agg_cov += local_cov
                agg_meth += local_meth
    finally:
        tbx.close()


# ----------------------------- Writers -------------------------------------



# Optimized Parquet writer --------------------------------------
try:
    import pyarrow as pa
    import pyarrow.parquet as pq
except Exception:
    pa = None  # type: ignore
    pq = None  # type: ignore

class ParquetAppender:
    def __init__(self, path: Path):
        if pa is None or pq is None:
            raise RuntimeError("pyarrow required for parquet output")
        self.path = path
        self.writer = None
        self.schema = None

    def append(self, chrom: str, pos: np.ndarray, cov: np.ndarray, meth: np.ndarray):
        beta = (meth / cov).astype(np.float32)
        tbl = pa.table({
            'chrom': pa.array([chrom] * len(pos)),
            'pos': pa.array(pos.astype(np.int32, copy=False)),
            'cov': pa.array(cov),
            'meth': pa.array(meth),
            'beta': pa.array(beta),
        })
        if self.writer is None:
            self.schema = tbl.schema
            self.writer = pq.ParquetWriter(self.path, self.schema, compression='zstd')
        self.writer.write_table(tbl)

    def close(self):
        if self.writer is not None:
            self.writer.close()
            self.writer = None


# ----------------------------- CLI -----------------------------------------
@app.command()
def run(
    mhap: List[Path] = typer.Option(..., "--mhap", help="bgzip+tabix mHap file(s)", show_default=False),
    cpg: Path = typer.Option(..., "--cpg", help="bgzip+tabix CpG.gz"),
    out_prefix: Path = typer.Option(Path("out"), "--out-prefix", help="Prefix for outputs (path prefix)"),
    threads: int = typer.Option(1, "--threads", help="Max worker threads; strategy auto-selected"),
    min_cov: int = typer.Option(1, "--min-cov", help="Minimum coverage to report a CpG"),
    int64: bool = typer.Option(False, "--int64", help="Use int64 accumulators (very deep coverage)"),
    cpg_preload: str = typer.Option("lazy", "--cpg-preload", help="CpG load strategy: lazy or all", case_sensitive=False),
    log_level: str = typer.Option("INFO", "--log-level", help="DEBUG, INFO, WARNING, ERROR"),
):
    """Compute strand-merged per‑CpG coverage and β from mHap files.

    Fast, memory-lean, with optional multi-threaded chromosome processing.
    """
    LOGGER.setLevel(getattr(logging, log_level.upper(), logging.INFO))
    LOGGER.info("Strict mode removed: hap/CpG mismatches are truncated with warning.")

    # Only Parquet output now
    out_kinds = {"parquet"}

    for m in mhap:
        ensure_tabix(m)
    ensure_tabix(cpg)

    # Get list of chromosomes from first mHap file
    tbx = pysam.TabixFile(str(mhap[0]))
    chroms = list(tbx.contigs)
    tbx.close()
    
    do_parq = True
    
    # Prepare writers
    pq_app = None
    if do_parq:
        out_path = out_prefix.with_suffix("")
        out_path = out_path.parent / f"{out_path.name}.per_cpg.parquet"
        pq_app = ParquetAppender(out_path)
    
    # BedGraph output removed
    
    # ---------------- Pre-load CpG positions ----------------
    # Use existing FastCpGIndex helper for on-demand tabix reads
    cpg_preload = cpg_preload.lower()
    if cpg_preload not in {"lazy", "all"}:
        raise typer.BadParameter("--cpg-preload must be 'lazy' or 'all'")
    cpg_index = FastCpGIndex(cpg, mode=cpg_preload)
    if cpg_preload == 'all':
        LOGGER.info("CpG positions preloaded for all chromosomes")

    # Report chromosomes with zero CpGs (will be skipped)
    empty_cpg = [c for c in chroms if c not in cpg_index.chrom_arrays]
    if empty_cpg:
        LOGGER.info(f"Chromosomes without CpGs (skipped): {len(empty_cpg)}")

    try:
        chroms_with_cpg: List[str] = []
        for c in chroms:
            if c not in cpg_index.chrom_arrays and cpg_preload == 'lazy':
                cpg_index.load_chromosome(c)
            if c in cpg_index.chrom_arrays:
                chroms_with_cpg.append(c)
        # Decide strategy automatically
        F = len(mhap)
        C = len(chroms_with_cpg)
        if threads <= 1:
            chosen = 'sequential'
        elif F == 1 and C > 1:
            chosen = 'chrom'
        elif C == 1 and F > 1:
            chosen = 'file'
        elif F >= threads and F >= C:
            chosen = 'file'
        else:
            chosen = 'chrom'
        LOGGER.info(f"Auto parallel strategy: {chosen} (files={F}, chroms={C}, threads={threads})")

        if chosen == 'sequential':
            # Single thread path: aggregate directly
            aggregators: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
            for chrom in chroms_with_cpg:
                arr = cpg_index.chrom_arrays[chrom]
                aggregators[chrom] = (
                    np.zeros(arr.size, dtype=np.int64 if int64 else np.int32),
                    np.zeros(arr.size, dtype=np.int64 if int64 else np.int32),
                )
            for mfile in mhap:
                process_file_worker(
                    mfile,
                    chroms_with_cpg,
                    cpg_index.chrom_arrays,
                    aggregators,
                    {ch: Lock() for ch in chroms_with_cpg},
                    int64,
                )
            # Emit
            for chrom in chroms_with_cpg:
                arr = cpg_index.chrom_arrays[chrom]
                cov, meth = aggregators[chrom]
                mask = cov >= min_cov
                if not np.any(mask):
                    continue
                if pq_app:
                    pq_app.append(chrom, arr[mask], cov[mask], meth[mask])
        elif chosen == 'chrom':
            with ThreadPoolExecutor(max_workers=threads) as ex:
                futs = {
                    ex.submit(
                        process_chromosome,
                        chrom,
                        mhap,
                        cpg_index.chrom_arrays[chrom],
                        int64,
                    ): chrom for chrom in chroms_with_cpg
                }
                for fut in tqdm(as_completed(futs), total=len(futs), desc="Chromosomes", unit="chr"):
                    chrom, pos_arr, cov, meth = fut.result()
                    if len(pos_arr) == 0:
                        continue
                    mask = cov >= min_cov
                    if not np.any(mask):
                        continue
                    if pq_app:
                        pq_app.append(chrom, pos_arr[mask], cov[mask], meth[mask])
        else:  # file parallelism
            aggregators: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
            chrom_locks: Dict[str, Lock] = {}
            for chrom in chroms_with_cpg:
                arr = cpg_index.chrom_arrays[chrom]
                aggregators[chrom] = (
                    np.zeros(arr.size, dtype=np.int64 if int64 else np.int32),
                    np.zeros(arr.size, dtype=np.int64 if int64 else np.int32),
                )
                chrom_locks[chrom] = Lock()
            with ThreadPoolExecutor(max_workers=min(threads, max(1, len(mhap)))) as ex:
                futs = [
                    ex.submit(
                        process_file_worker,
                        mfile,
                        chroms_with_cpg,
                        cpg_index.chrom_arrays,
                        aggregators,
                        chrom_locks,
                        int64,
                    ) for mfile in mhap
                ]
                for _ in tqdm(as_completed(futs), total=len(futs), desc="Files", unit="file"):
                    pass
            # Emit aggregated results
            for chrom in chroms_with_cpg:
                arr = cpg_index.chrom_arrays[chrom]
                cov, meth = aggregators[chrom]
                mask = cov >= min_cov
                if not np.any(mask):
                    continue
                if pq_app:
                    pq_app.append(chrom, arr[mask], cov[mask], meth[mask])
    finally:
        if pq_app:
            pq_app.close()
    
    if do_parq:
        LOGGER.info(f"Parquet written: {out_path}")
    global _MISMATCH_COUNT, _MISMATCH_SAMPLES
    if _MISMATCH_COUNT > 0:
        LOGGER.warning(
            f"Haplotype/CpG count mismatches encountered: {_MISMATCH_COUNT}. Samples: {_MISMATCH_SAMPLES}"
        )


if __name__ == "__main__":
    try:
        app()
    except KeyboardInterrupt:
        LOGGER.error("Interrupted")
        sys.exit(130)
