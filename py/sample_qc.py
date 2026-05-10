#!/usr/bin/env python3

import scanpy as sc
import numpy as np
import os


def filter_single_sample(
    adata,
    sample_name,
    min_genes=200,
    max_genes=6000,
    min_counts=500,
    max_counts=50000,
    max_mt=15
):

    print(f"\nProcessing QC: {sample_name}")

    # Mito genes
    adata.var["mt"] = (
        adata.var_names.str.upper().str.startswith("MT-")
    )

    # QC metrics
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        inplace=True
    )

    print(f"Before QC: {adata.shape}")

    # Filtering
    adata = adata[
        (adata.obs.n_genes_by_counts >= min_genes) &
        (adata.obs.n_genes_by_counts <= max_genes) &
        (adata.obs.total_counts >= min_counts) &
        (adata.obs.total_counts <= max_counts) &
        (adata.obs.pct_counts_mt <= max_mt),
        :
    ].copy()

    print(f"After QC: {adata.shape}")

    return adata


def dynamic_qc_thresholds(adata):

    median_genes = np.median(
        adata.obs.n_genes_by_counts
    )

    max_genes = median_genes * 3

    return int(max_genes)


def process_sample_file(
    input_file,
    output_dir
):

    sample_name = os.path.basename(
        input_file
    ).replace(".h5ad", "")

    print(f"\nLoading: {sample_name}")

    adata = sc.read_h5ad(input_file)

    # Optional dynamic thresholds
    dynamic_max_genes = dynamic_qc_thresholds(
        adata
    )

    adata = filter_single_sample(
        adata,
        sample_name=sample_name,
        max_genes=dynamic_max_genes
    )

    # Save
    os.makedirs(output_dir, exist_ok=True)

    output_file = os.path.join(
        output_dir,
        f"{sample_name}_filtered.h5ad"
    )

    adata.write(output_file)

    print(f"Saved: {output_file}")


if __name__ == "__main__":

    import argparse

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True
    )

    parser.add_argument(
        "--output_dir",
        required=True
    )

    args = parser.parse_args()

    process_sample_file(
        args.input,
        args.output_dir
    )