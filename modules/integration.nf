process INTEGRATION_CLUSTER {

    tag "Integration"

    publishDir "${params.outdir}", mode: 'copy', saveAs: { file ->

        def name = file instanceof java.nio.file.Path 
                ? file.getFileName().toString()
                : file.toString().tokenize('/').last()
        
        def path = file.toString()

        // Harmony PCA
        if (path.contains("Harmony/harmony/"))
            return "Harmony/harmony/${name}"

        // Harmony UMAP
        if (path.contains("Harmony/umap_harmony/"))
            return "Harmony/umap_harmony/${name}"

        // fastMNN PCA
        if (path.contains("fastMNN/mnn/"))
            return "fastMNN/mnn/${name}"

        // fastMNN UMAP
        if (path.contains("fastMNN/umap_mnn/"))
            return "fastMNN/umap_mnn/${name}"

        // Objects → central folder
        if (name.toLowerCase().endsWith(".qs") || name.toLowerCase().endsWith(".h5ad"))
            return "Objects/${name}"

        return null 
    }

    input:
    path seurat_obj

    output:
    path "Harmony/**/*.png", emit: harmony_plots
    path "fastMNN/**/*.png", emit: fastmnn_plots
    path "*.qs", emit: integrated_qs
    path "*.h5ad", emit: integrated_h5ad

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/04_batch_correction.R \
        ${seurat_obj} \
        params.json
    """
}