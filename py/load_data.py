#!/usr/bin/env python3

import os
import scanpy as sc
import pandas as pd
import anndata as ad


SUPPORTED_EXTENSIONS = [
    ".h5",
    ".h5ad",
    ".csv",
    ".tsv",
    ".txt"
]


def detect_input_type(path):

    # 10X MTX directory
    if os.path.isdir(path):

        files = os.listdir(path)

        if (
            "matrix.mtx.gz" in files or "matrix.mtx" in files
        ) and (
            "features.tsv.gz" in files or "genes.tsv" in files
        ):
            return "10x_mtx"

    # File-based formats
    if os.path.isfile(path):

        if path.endswith(".h5"):
            return "10x_h5"

        elif path.endswith(".h5ad"):
            return "h5ad"

        elif path.endswith(".csv"):
            return "csv"

        elif path.endswith(".tsv") or path.endswith(".txt"):
            return "tsv"

    return None


def read_sample(sample_name, sample_path):

    input_type = detect_input_type(sample_path)

    print(f"Reading {sample_name} | Type: {input_type}")

    if input_type == "10x_mtx":

        adata = sc.read_10x_mtx(
            sample_path,
            var_names="gene_symbols",
            cache=True
        )

    elif input_type == "10x_h5":

        adata = sc.read_10x_h5(sample_path)

    elif input_type == "h5ad":

        adata = sc.read_h5ad(sample_path)

    elif input_type == "csv":

        df = pd.read_csv(
            sample_path,
            index_col=0
        )

        adata = ad.AnnData(df.T)

    elif input_type == "tsv":

        df = pd.read_csv(
            sample_path,
            sep="\t",
            index_col=0
        )

        adata = ad.AnnData(df.T)

    else:
        raise ValueError(
            f"Unsupported format: {sample_path}"
        )

    # Add metadata
    adata.obs["sample"] = sample_name

    return adata


def load_all_samples(input_dir):

    sample_dict = {}

    for item in os.listdir(input_dir):

        item_path = os.path.join(input_dir, item)

        sample_name = os.path.splitext(item)[0]

        try:

            input_type = detect_input_type(item_path)

            if input_type is not None:

                adata = read_sample(
                    sample_name,
                    item_path
                )

                sample_dict[sample_name] = adata

                print(
                    f"Loaded: {sample_name} "
                    f"| Cells={adata.n_obs} "
                    f"| Genes={adata.n_vars}"
                )

        except Exception as e:

            print(f"Skipping {item}: {e}")

    return sample_dict


if __name__ == "__main__":

    import argparse

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input_dir",
        required=True
    )

    args = parser.parse_args()

    samples = load_all_samples(args.input_dir)

    print("\nSamples Loaded:")
    print(list(samples.keys()))