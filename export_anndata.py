#!/usr/bin/env python3
"""
export_anndata.py
-----------------
Export an AnnData (.h5ad) object to files readable by R/Seurat:
  - matrix_counts.mtx  : raw counts (genes x cells, Matrix Market)
  - matrix_data.mtx    : normalized data (genes x cells, Matrix Market)
  - features.tsv.gz    : gene IDs and symbols (10x format)
  - barcodes.tsv.gz    : cell barcodes (10x format)
  - obs_metadata.csv   : cell-level metadata

Usage:
  python export_anndata.py --input path/to/file.h5ad --output-dir export_for_R

Then load into R with import_to_seurat.R.
"""

import argparse
import csv
import gzip
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


# -----------------------------------------------------------------------
# CUSTOMIZE: which obs (cell metadata) columns to include in the export.
#
# To see what is available in your object, run:
#   python -c "import anndata as ad; a = ad.read_h5ad('file.h5ad'); print(list(a.obs.columns))"
#
# For HNOCA, useful columns are: ["annot_level_1", "cell_type", "batch", "publication"]
# -----------------------------------------------------------------------
OBS_COLUMNS = ["cell_type", "batch"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Export AnnData to Matrix Market + CSV files for Seurat import."
    )
    parser.add_argument("--input", required=True, help="Path to the .h5ad file")
    parser.add_argument(
        "--output-dir",
        default="export_for_R",
        help="Directory to write output files into (default: export_for_R)",
    )
    return parser.parse_args()


def get_counts(adata):
    """
    Return the raw count matrix, trying in this order:
      1. adata.raw.X  (preferred — stores unmodified counts before normalization)
      2. adata.layers["counts"]
      3. adata.X  (fallback — may already be normalized)
    """
    if adata.raw is not None:
        print("  Using adata.raw.X for counts.")
        return adata.raw.X
    if "counts" in adata.layers:
        print("  Using adata.layers['counts'] for counts.")
        return adata.layers["counts"]
    print("  WARNING: no raw or counts layer found. Using adata.X for counts.")
    print("  This may already be normalized data, not raw counts.")
    return adata.X


def ensure_csr(matrix):
    if not sparse.issparse(matrix):
        return sparse.csr_matrix(matrix)
    return matrix.tocsr()


def get_gene_symbols(adata):
    """Return display gene symbols from var, falling back to var_names (Ensembl IDs)."""
    if "feature_name" in adata.var.columns:
        return adata.var["feature_name"].astype(str).values
    return adata.var_names.astype(str).values


def main():
    args = parse_args()

    h5ad_path = Path(args.input)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading {h5ad_path.name} ...")
    adata = ad.read_h5ad(str(h5ad_path))
    print(f"  {adata.n_obs} cells x {adata.n_vars} genes")

    # --- counts and normalized matrices (genes x cells for Matrix Market) ---
    print("\nExporting matrices ...")
    counts = ensure_csr(get_counts(adata)).T.tocsr()
    norm = ensure_csr(adata.X).T.tocsr()

    mmwrite(str(out_dir / "matrix_counts.mtx"), counts)
    print(f"  Wrote matrix_counts.mtx")
    mmwrite(str(out_dir / "matrix_data.mtx"), norm)
    print(f"  Wrote matrix_data.mtx")

    # --- features (genes) ---
    print("\nExporting gene and barcode lists ...")
    gene_symbols = get_gene_symbols(adata)
    feat_path = out_dir / "features.tsv.gz"
    with gzip.open(feat_path, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for feat_id, symbol in zip(adata.var_names, gene_symbols):
            w.writerow([feat_id, symbol, "Gene Expression"])
    print(f"  Wrote features.tsv.gz  ({len(gene_symbols)} genes)")

    # --- barcodes (cells) ---
    barc_path = out_dir / "barcodes.tsv.gz"
    with gzip.open(barc_path, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for b in adata.obs_names.astype(str):
            w.writerow([b])
    print(f"  Wrote barcodes.tsv.gz  ({adata.n_obs} cells)")

    # --- cell metadata ---
    print("\nExporting cell metadata ...")
    available = [c for c in OBS_COLUMNS if c in adata.obs.columns]
    missing = [c for c in OBS_COLUMNS if c not in adata.obs.columns]

    if missing:
        print(f"  WARNING: columns not found in obs (skipped): {missing}")
        print(f"  Available columns are: {list(adata.obs.columns)}")

    meta = adata.obs[available].copy() if available else pd.DataFrame(index=adata.obs_names)
    for col in meta.columns:
        meta[col] = meta[col].astype(str)
    meta.index.name = "barcode"
    meta.to_csv(out_dir / "obs_metadata.csv")
    print(f"  Wrote obs_metadata.csv  (columns: {available if available else 'none'})")

    print(f"\nDone. Output is in: {out_dir.resolve()}")


if __name__ == "__main__":
    main()
