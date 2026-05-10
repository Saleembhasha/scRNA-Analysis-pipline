!/usr/bin/env python3
 import os
 import random
 import warnings
 import numpy as np
 import pandas as pd
 import scanpy as sc
 import matplotlib.pyplot as plt
 import seaborn as sns
 import shutil
 import celltypist
 
 
 # -----------------------------
 # Utils
 # -----------------------------
 def set_random_seed(seed: int = 123):
    np.random.seed(seed)
    random.seed(seed)
 
 
 def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)
 
 
 def get_obs_col(adata, candidates, required=True):
    """Return first matching obs column name from candidates."""
    for c in candidates:
        if c in adata.obs.columns:
            return c
    if required:
        raise KeyError(f"None of these columns found in adata.obs: {candidates}")
    return None
 
 
 def set_umap_from_obsm(adata, umap_key: str):
    """Copy an existing embedding into adata.obsm['X_umap'] safely."""
    if umap_key not in adata.obsm:
        raise KeyError(f"{umap_key} not found in adata.obsm. Available: {list(adata.obsm.keys())}")
    X = adata.obsm[umap_key]
    if hasattr(X, "to_numpy"):  # pandas df -> numpy
        X = X.to_numpy()
    adata.obsm["X_umap"] = np.asarray(X)
 
 
 def plot_umap_save(
    adata,
    color,
    title,
    out_png,
    size=10,
    legend_loc="right margin",
    legend_fontsize=12,
    on_data=False,
):
    ensure_dir(os.path.dirname(out_png))

    sc.settings.set_figure_params(figsize=(8, 6), dpi=300)
    leg_loc = "on data" if on_data else legend_loc

    # IMPORTANT: show=False to ensure a Figure is returned + can be saved
    fig = sc.pl.umap(
        adata,
        color=color,
        size=size,
        legend_loc=leg_loc,
        legend_fontsize=legend_fontsize,
        title=title,
        show=False,
        return_fig=True,
    )

    # Fallback for older scanpy (rare): if fig is None, use current figure
    # if fig is None:
    #     fig = plt.gcf()

    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
 
 
 def make_alluvial_table(adata, celltype_col: str, cluster_col: str, method_name: str):
    df = (
        adata.obs[[celltype_col, cluster_col]]
        .groupby([celltype_col, cluster_col])
        .size()
        .reset_index(name="n_cells")
        # .rename(columns={celltype_col: "major_cell_type_2", cluster_col: "method_cluster"})
    )
    df["method"] = method_name
    return df
 
 
 def stacked_bar_from_alluvial(alluvial_csv: str, celltype_col: str, cluster_col: str, out_png: str, title: str):
    # Check if file is empty before reading
    if not os.path.exists(alluvial_csv) or os.path.getsize(alluvial_csv) == 0:
        print(f"!!! Skipping {alluvial_csv}: File is empty or does not exist.")
        return

    df = pd.read_csv(alluvial_csv)
    df1 = df.groupby([celltype_col, cluster_col])["n_cells"].sum().reset_index()
    df_pvt = df1.pivot(index=cluster_col, columns=celltype_col, values="n_cells").fillna(0)

    ensure_dir(os.path.dirname(out_png))
    ax = df_pvt.plot(kind="bar", stacked=True, figsize=(12, 8))
    ax.set_xlabel("Cluster Number")
    ax.set_ylabel("Cell Count")
    ax.set_title(title)
    ax.grid(False)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()
 
 
 def celltype_fraction_plots(adata, cond_col: str, cell_col: str, out_csv, out_png, title: str):
    # Fix 1: Handle directory creation properly
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    os.makedirs(os.path.dirname(out_png), exist_ok=True)

    # Fix 2: Ensure data is treated as strings to avoid categorical errors
    obs_df = adata.obs[[cond_col, cell_col]].copy()
    obs_df[cond_col] = obs_df[cond_col].astype(str)
    obs_df[cell_col] = obs_df[cell_col].astype(str)

    # 1. Calculate counts and fractions
    counts = pd.crosstab(obs_df[cond_col], obs_df[cell_col])
    fractions = counts.div(counts.sum(axis=1), axis=0)

    # Save CSV
    fractions.to_csv(out_csv)

    # 2. Plotting (using the 'Agg' friendly approach)
    # Increase width if there are many samples (especially for orig.ident)
    fig_width = max(10, len(fractions) * 0.8)
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    # Use adata colors if available
    color_key = f"{cell_col}_colors"
    plot_colors = adata.uns.get(color_key, None)

    fractions.plot(kind="bar", stacked=True, ax=ax, color=plot_colors)

    ax.set_ylabel("Cell-type fraction")
    ax.set_xlabel("")
    ax.set_title(title)

    # Clean up the legend and layout
    plt.xticks(rotation=45, ha="right")
    ax.legend(title="Cell type", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)

    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)  # Important to free up memory
    print(f"✅ Saved: {out_png}")
 
 def safe_write_h5ad(adata, out_path):
    temp_path = out_path + ".tmp"
    try:
        # Write to a temporary file first
        adata.write_h5ad(temp_path)
        # If successful, move it to the final destination
        shutil.move(temp_path, out_path)
    except Exception as e:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        print(f"Failed to write h5ad: {e}")
 
 # -----------------------------
 # Main pipeline
 # -----------------------------
 def run_celltypist_pipeline(
    AnoDir: str,
    dataDir: str,
    dataID: str,
    adata_file: str,
    model_pkl: str,
    seed: int = 15122025,
    min_prop_cells: int = 30,
    over_clustering_key: str = "seurat_clusters",
    celltype_out_col: str = "CellTypist",
):
    set_random_seed(seed)

    # Output roots
    out_ct_root = "CellTypist"
    out_fastmnn = os.path.join(out_ct_root, "fastMNN")
    out_harmony = os.path.join(out_ct_root, "Harmony")
    out_seurat = os.path.join(out_ct_root, "Seurat")

    ensure_dir(out_fastmnn)
    ensure_dir(out_harmony)
    ensure_dir(out_seurat)

    # Load
    adata_path = os.path.join(dataDir, adata_file) if not os.path.isabs(adata_file) else adata_file
    adata = sc.read_h5ad(adata_path)
    adata

    # Robust column detection for condition/sample columns
    cond_col = get_obs_col(adata, ["Sample_Condition"], required=True)
    sample_col = get_obs_col(adata, ["orig.ident"], required=True)
 
    # Normalize + log1p (as in your notebook)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # CellTypist annotate
    if over_clustering_key not in adata.obs.columns:
        warnings.warn(
            f"over_clustering='{over_clustering_key}' not found in adata.obs. "
            f"Running without over_clustering/majority voting clusters."
        )
        over_clustering_key = None

    pred = celltypist.annotate(
        adata,
        model=model_pkl,
        majority_voting=True,
        over_clustering=over_clustering_key,
        min_prop=min_prop_cells / adata.n_obs,
    )

    adata = pred.to_adata()
    adata.obs.columns

    # Choose which label to use for your main cell type column
    # (majority_voting is usually better if you enabled it)
    if "majority_voting" in adata.obs.columns:
        adata.obs[celltype_out_col] = adata.obs["majority_voting"].astype(str)
    elif "predicted_labels" in adata.obs.columns:
        adata.obs[celltype_out_col] = adata.obs["predicted_labels"].astype(str)
    else:
        raise KeyError("Neither 'majority_voting' nor 'predicted_labels' found after CellTypist.")

    # saving annotation data
    adata.obs["cell_id"] = adata.obs.index
    df = adata.obs[["cell_id", celltype_out_col]]
    df.to_csv("cellTypist_annotations.csv", index=False)
 
    # ------------------------------------
    # Plotting: fastMNN UMAP (if exists)
    # ------------------------------------
    if "X_umap_mnn" in adata.obsm:
        set_umap_from_obsm(adata, "X_umap_mnn")

        plot_umap_save(
            adata,
            color="fastMNN_clusters",
            title="Sample-wise UMAP (fastMNN)",
            out_png=os.path.join(out_fastmnn, f"{dataID}_UMAP_sample_wise_fastMNN.png"),
        )
        plot_umap_save(
            adata,
            color=celltype_out_col,
            title="Major Cell Types (fastMNN)",
            out_png=os.path.join(out_fastmnn, f"{dataID}_UMAP_major_cell_types_fastMNN.png"),
        )
        plot_umap_save(
            adata,
            color=sample_col,
            title="Sample-wise UMAP (fastMNN)",
            out_png=os.path.join(out_fastmnn, f"{dataID}_UMAP_sample_wise_fastMNN.png"),
        )
        plot_umap_save(
            adata,
            color=cond_col,
            title="Condition-wise UMAP (fastMNN)",
            out_png=os.path.join(out_fastmnn, f"{dataID}_UMAP_sample_condition_fastMNN.png"),
        )

        # per-condition plots
        for cond in adata.obs[cond_col].unique().tolist():
            subset = adata[adata.obs[cond_col] == cond].copy()
            plot_umap_save(
                subset,
                color=celltype_out_col,
                title=f"fastMNN-UMAP - {cond}",
                out_png=os.path.join(out_fastmnn, f"{dataID}_{cond}_level1_FastMNN.png"),
                on_data=True,
                legend_fontsize=10,
            )
    else:
        warnings.warn("X_umap_mnn not found: skipping fastMNN UMAP plots.")
 
    # ------------------------------------
    # Plotting: Harmony UMAP (if exists)
    # ------------------------------------
    if "X_umap_harmony" in adata.obsm:
        set_umap_from_obsm(adata, "X_umap_harmony")

        # cluster key (you used harmony_nn_res.0.5)
        harmony_cluster = get_obs_col(adata, ["harmony_nn_res.0.5", "Harmony_cluster"], required=False)

        if harmony_cluster:
            plot_umap_save(
                adata,
                color=harmony_cluster,
                title="Clusters (Harmony)",
                out_png=os.path.join(out_harmony, f"{dataID}_UMAP_Clusters_Harmony.png"),
            )

            plot_umap_save(
                adata,
                color=celltype_out_col,
                title="Major Cell Types (Harmony)",
                out_png=os.path.join(out_harmony, f"{dataID}_UMAP_major_cell_types_Harmony.png"),
            )
            plot_umap_save(
                adata,
                color=sample_col,
                title="Sample-wise UMAP (Harmony)",
                out_png=os.path.join(out_harmony, f"{dataID}_UMAP_sample_wise_Harmony.png"),
            )
            plot_umap_save(
                adata,
                color=cond_col,
                title="Condition-wise UMAP (Harmony)",
                out_png=os.path.join(out_harmony, f"{dataID}_UMAP_sample_condition_Harmony.png"),
            )

            for cond in adata.obs[cond_col].unique().tolist():
                subset = adata[adata.obs[cond_col] == cond].copy()
                plot_umap_save(
                    subset,
                    color=celltype_out_col,
                    title=f"Harmony-UMAP - {cond}",
                    out_png=os.path.join(out_harmony, f"{dataID}_{cond}_level1_UMAP_Harmony.png"),
                    on_data=True,
                    legend_fontsize=10,
                )
    else:
        warnings.warn("X_umap_harmony not found: skipping Harmony UMAP plots.")
 
    # ------------------------------------
    # Plotting: Seurat/raw UMAP (X_umap)
    # ------------------------------------
    if "X_umap" in adata.obsm and adata.obsm["X_umap"] is not None:
        adata.obsm["X_umap"] = adata.obsm["X_umap"]

        plot_umap_save(
            adata,
            color="seurat_clusters",
            title="Major Cell Types (Raw PCA/Seurat UMAP)",
            out_png=os.path.join(out_seurat, f"{dataID}_UMAP_sample_Seurat_clusters_Seurat.png"),
            on_data=True,
        )
        plot_umap_save(
            adata,
            color=celltype_out_col,
            title="Major Cell Types (Raw PCA/Seurat UMAP)",
            out_png=os.path.join(out_seurat, f"{dataID}_UMAP_sample_majorCelltypes_Seurat.png"),
            on_data=True,
        )
        plot_umap_save(
            adata,
            color=sample_col,
            title="Sample-wise UMAP (Raw PCA/Seurat UMAP)",
            out_png=os.path.join(out_seurat, f"{dataID}_UMAP_sample_Cluster_Seurat.png"),
            on_data=True,
        )
        plot_umap_save(
            adata,
            color=cond_col,
            title="Condition-wise UMAP (Raw PCA/Seurat UMAP)",
            out_png=os.path.join(out_seurat, f"{dataID}_UMAP_sample_condition_Seurat.png"),
            on_data=True,
        )
    else:
        warnings.warn("X_umap not found: skipping Seurat/raw UMAP plots.")
 
    # ------------------------------------
    # Exports: annotation CSVs
    # ------------------------------------
    # Choose cluster columns if available
    seurat_cluster = get_obs_col(adata, ["seurat_clusters"], required=False)
    fastmnn_cluster = get_obs_col(adata, ["fastMNN_clusters"], required=False)
    harmony_cluster = get_obs_col(adata, ["Harmony_clusters"], required=False)

    # unified "Cluster" column: prefer harmony cluster if exists
    cluster_for_clustercol = harmony_cluster or fastmnn_cluster or seurat_cluster
    if cluster_for_clustercol:
        adata.obs["Cluster"] = adata.obs[cluster_for_clustercol].astype(str)
    else:
        adata.obs["Cluster"] = "NA"

    adata.obs["pca_annotation"] = adata.obs[celltype_out_col]
    adata.obs["harmony_annotation"] = adata.obs[celltype_out_col]
    adata.obs["fastmnn_annotation"] = adata.obs[celltype_out_col]

    # Save minimal annotation tables (safe columns only if exist)
    def safe_cols(cols):
        return [c for c in cols if c in adata.obs.columns]

    pca_df = adata.obs[safe_cols([sample_col, cond_col, "Cluster", celltype_out_col, "seurat_clusters", "pca_annotation"])].copy()
    pca_df.index.name = "cell_id"
    pca_df.to_csv(os.path.join(out_seurat, "annotation_Seurat.csv"))
    harm_df = adata.obs[safe_cols([sample_col, cond_col, "Cluster", celltype_out_col, harmony_cluster, "harmony_annotation"])].copy()
    harm_df.index.name = "cell_id"
    harm_df.to_csv(os.path.join(out_harmony, "annotation_Harmony.csv"))

    fast_df = adata.obs[safe_cols([sample_col, cond_col, "Cluster", celltype_out_col, fastmnn_cluster, "fastmnn_annotation"])].copy()
    fast_df.index.name = "cell_id"

    fast_df.to_csv(os.path.join(out_fastmnn, "annotation_fastMNN.csv"))
 
    # ------------------------------------
    # Alluvial + stacked plots
    # ------------------------------------
    stack_dir = os.path.join(out_ct_root, "Stack_Plot")
    ensure_dir(stack_dir)
    alluvial_dir = os.path.join(out_ct_root, "Alluvial")
    ensure_dir(alluvial_dir)

    cell_col = celltype_out_col

    alluvial_frames = []
    if seurat_cluster:
        df = make_alluvial_table(adata, cell_col, seurat_cluster, "PCA/Seurat")
        df.to_csv(os.path.join(alluvial_dir, "alluvial_Seurat.csv"), index=False)
        stacked_bar_from_alluvial(
            alluvial_csv=os.path.join(alluvial_dir, "alluvial_Seurat.csv"),
            celltype_col=cell_col,
            cluster_col=seurat_cluster,
            out_png=os.path.join(stack_dir, "stack_plot_Seurat.png"),
            title="Stacked Bar Plot (Seurat)"
        )
        alluvial_frames.append(df)
 stacked_bar_from_alluvial(
 alluvial_csv = os.path.join(alluvial_dir, "alluvial_Seurat.csv"),
 celltype_col = cell_col, 
        stacked_bar_from_alluvial(
            alluvial_csv=os.path.join(alluvial_dir, "alluvial_Seurat.csv"),
            celltype_col=cell_col,
            cluster_col=seurat_cluster,
            out_png=os.path.join(stack_dir, "stack_plot_Seurat.png"),
            title="Stacked Bar Plot (Seurat)"
        )
        alluvial_frames.append(df)

    if harmony_cluster:
        df = make_alluvial_table(adata, cell_col, harmony_cluster, "Harmony")
        df.to_csv(os.path.join(alluvial_dir, "alluvial_Harmony.csv"), index=False)
        stacked_bar_from_alluvial(
            alluvial_csv=os.path.join(alluvial_dir, "alluvial_Harmony.csv"),
            celltype_col=cell_col,
            cluster_col=harmony_cluster,
            out_png=os.path.join(stack_dir, "stack_plot_Harmony.png"),
            title="Stacked Bar Plot (Harmony)"
        )
        alluvial_frames.append(df)

    if fastmnn_cluster:
        df = make_alluvial_table(adata, cell_col, fastmnn_cluster, "fastMNN")
        df.to_csv(os.path.join(alluvial_dir, "alluvial_fastMNN.csv"), index=False)
        stacked_bar_from_alluvial(
            alluvial_csv=os.path.join(alluvial_dir, "alluvial_fastMNN.csv"),
            celltype_col=cell_col,
            cluster_col=fastmnn_cluster,
            out_png=os.path.join(stack_dir, "stack_plot_fastMNN.png"),
            title="Stacked Bar Plot (fastMNN)"
        )
        alluvial_frames.append(df)

    if alluvial_frames:
        alluvial_all = pd.concat(alluvial_frames, ignore_index=True)
        alluvial_all.to_csv(os.path.join(alluvial_dir, "alluvial_all_methods.csv"), index=False)

    # ------------------------------------
    # Cell-type fraction plots
    # ------------------------------------
 
    celltype_fraction_plots(
        adata,
        cond_col=cond_col,
        cell_col=cell_col,
        out_csv=os.path.join(stack_dir, "Condition_celltype_proportions.csv"),
        out_png=os.path.join(stack_dir, "Sample_Condition_celltype_proportions.png"),
        title="Cell Type Proportion per Condition",
    )

    celltype_fraction_plots(
        adata,
        cond_col=sample_col,
        cell_col=cell_col,
        out_csv=os.path.join(stack_dir, "Sample_celltype_proportions.csv"),
        out_png=os.path.join(stack_dir, "Sample_level_celltype_proportions.png"),
        title="Cell Type Proportion per Sample",
    )
    # (Optional) Save annotated h5ad
    # out_h5ad = os.path.join(dataDir, "celltypist_annotated.h5ad")
    # adata.write("CellTypist_Annotated.h5ad")
    safe_write_h5ad(adata, "CellTypist_Annotated.h5ad")
    # schard.write_seurat(adata, f"{dataID}_celltypist_annotated.rds")
    print("[DONE] Saved annotated AnnData!")