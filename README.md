# 🧬 scRNA-seq Nextflow Pipeline

A scalable, modular, and reproducible pipeline for **single-cell RNA sequencing (scRNA-seq)** analysis built using Nextflow.

---

## 📌 Overview

This pipeline performs end-to-end scRNA-seq analysis:

* Quality Control (QC)
* Normalization
* Dimensionality Reduction
* Batch Integration
* Clustering
* Cell Type Annotation (CellTypist or Conanical marker)
* Differential Gene Expression (DEG)
* Functional Annotation

Supports **Seurat (R)** and **Scanpy (Python)** workflows will add in future.

---

## ✨ Features

* Reproducible workflow using Nextflow DSL2
* Modular pipeline structure
* HPC and cloud compatible
* Supports large-scale datasets
* Automatic format conversion (.h5ad ↔ .rds/.qs)
* Publication-ready outputs

---

## 📂 Repository Structure

```
scRNA-Nextflow-Pipeline/
├── main.nf
├── nextflow.config
├── modules/
│   ├── qc.nf
│   ├── normalization.nf
│   ├── integration.nf
│   ├── clustering.nf
│   ├── annotation.nf
│   └── deg.nf
├── scripts/
│   ├── seurat_processing.R
│   ├── scanpy_processing.py
├── configs/
├── assets/
├── results/
└── work/
```

---

## ⚙️ Installation

### 1. Install Nextflow

```
curl -s https://get.nextflow.io | bash
```

### 2. Install Dependencies

* Docker (recommended) or Singularity
* R 
* Python 

#### 1. Create environment
mamba env create -f environment.yml
conda activate scrna-nextflow-env

#### 2. Restore R environment
R -e "renv::restore()"
---

## ▶️ Usage

```
nextflow run main.nf \
  -c nextflow.config \
  --input data/ \
  --outdir results/ \
  -resume
```

---

## ⚙️ Parameters

| Parameter | Description          |
| --------- | -------------------- |
| --input   | Input data directory |
| --outdir  | Output directory     |
| --species | Human or Mouse       |
| --method  | Integration method   |
| --threads | Number of CPUs       |

---

## 📊 Output

```
results/
|── QC/
├── Seurat/
│   ├── PCA/
│   ├── UMAP/
|── Harmony/
|── fstMNN/
├── CellTypist/
|── Custom_Annotation/
├── DEG/
|── fGSEA/
├── Objects/
│   └── integrated.qs
```

---

## 🔬 Supported Methods

### Integration

* Seurat v5
* Harmony
* fastMNN
* Scanorama

### Clustering

* Louvain
* Leiden

### Annotation

* CellTypist
* Marker-based annotation

---

## 📈 Performance

* Scales to millions of cells
* Parallel execution using Nextflow
* Optimized for HPC environments

---

## 🤝 Contributing

1. Fork the repository
2. Create a new branch
3. Submit a pull request

---

## 📜 License

MIT License

---

## 👤 Author

**Asanigari Saleembhasha**
Computational Biology

---

## 📬 Contact

[saleemrji@gmail.com]

---

## ⭐ Acknowledgements

* Seurat
* Scanpy
* Nextflow
