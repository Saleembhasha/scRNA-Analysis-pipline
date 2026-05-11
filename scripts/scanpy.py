#!/usr/bin/env python3
import scanpy as sc
import pandas as pd
import numpy as np
import os
from load_data import *
from sample_qc import *
import argparse

parser = argparse.ArgumentParser()
parser.add_argument( "--input_dir", required=True)
args = parser.parse_args()

os.makedirs(output_dir, exist_ok=True)

# load scRNA-seq data

samples = load_all_samples(args.input_dir)
print("\nSamples Loaded:")
print(list(samples.keys()))
write_h5ad(samples, "Unfiltered_samples.h5ad")

# before QC plot QC metrics
merged_adata = sc.concat(list(samples.values()), label="sample", keys=list(samples.keys()))
sc.pl.violin(merged_adata, ["n_genes", "n_counts", "percent_mito"], groupby="sample", save="_qc_metrics.png")

for sample_name, adata in samples.items():

    plot_qc_metrics(adata, sample_name, output_dir) 

# perform QC and filtering
