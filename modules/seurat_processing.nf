process SEURAT_STANDARD {

    tag "SeuratProcessing"

    publishDir "${params.outdir}/Seurat", mode: 'copy', saveAs: { file ->

        def fname = file instanceof Path 
            ? file.getFileName().toString()
            : file.toString().tokenize('/').last()

        def path = file.toString()

        // ---- PCA plots ----
        if (path.contains('Seurat/pca/')) {
            return "pca/${fname}"
        }

        // ---- UMAP plots ----
        if (path.contains('Seurat/umap/')) {
            return "umap/${fname}"
        }
        // ---- objects ----
        if (fname.toLowerCase().endsWith('.qs')) {
            return "Objects/${fname}"
        }

        // ---- fallback (ignore or keep root) ----
        return null
    }

    input:
    path qc_obj

    output:
    path "StandardSeurat_afterQC.qs", emit: seurat_obj
    path "Seurat/**/*.png", emit: seurat_plots

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/03_seurat_process.R \
        ${qc_obj} \
        params.json
    """
}