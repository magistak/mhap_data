#!/bin/bash
# Install optimized dependencies
pip install pyarrow polars fastparquet

# Test with small subset first
python make_beta_matrix_arrow.py --list mhap_small100.txt --out-prefix beta_matrix/test_arrow --n-jobs 4