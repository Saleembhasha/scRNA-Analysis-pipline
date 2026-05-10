#!/usr/bin/env python3
import os
import sys
import json
from CellTypist_Core_functions import *

def main():
    if len(sys.argv) < 3:
        print("Usage: python 05_celltypist.py <h5ad_file> <params.json>")
        sys.exit(1)

    adata_file = sys.argv[1]
    params_file = sys.argv[2]

    # Load config
    with open(params_file) as f:
        cfg = json.load(f)

    # ✅ Correct keys
    seed = cfg.get("seed", 15122025)

    model_pkl = cfg["annotation"]["Celltypist"]["model"]
    min_prop_cells = cfg["annotation"]["Celltypist"].get("min_prop_cells", 30)
    over_cluster_key = cfg["annotation"]["Celltypist"].get("over_clustering_key", "seurat_clusters")
    celltype_col = cfg["annotation"]["Celltypist"].get("celltype_out_col", "CellTypist")

    print("Running CellTypist annotation...")
    print(f"Input file: {adata_file}")
    print(f"Model: {model_pkl}")

    # ✅ Debug: check file exists
    if not os.path.exists(adata_file):
        print(f"❌ ERROR: Input file not found: {adata_file}")
        sys.exit(1)

    try:
        run_celltypist_pipeline(
            AnoDir="CellTypist",
            dataDir=".",   # ✅ FIXED
            dataID="CellTypist_annotation",
            adata_file=adata_file,
            model_pkl=model_pkl,
            seed=seed,
            min_prop_cells=min_prop_cells,
            over_clustering_key=over_cluster_key,
            celltype_out_col=celltype_col,
        )
    except Exception as e:
        print(f"❌ CellTypist pipeline failed: {e}")
        sys.exit(1)

    # ✅ HARD CHECK (CRITICAL for Nextflow)
    if not os.path.exists("CellTypist_Annotated.h5ad"):
        print("❌ ERROR: Output file not created!")
        sys.exit(1)

    print("✅ CellTypist completed successfully")

if __name__ == "__main__":
    main()