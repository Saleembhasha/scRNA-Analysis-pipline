process CELLTYPIST {

    tag "CellTypist"

    // 1️⃣ Plots + CSVs → CellTypist folder
    publishDir "${params.outdir}/CellTypist", mode: 'copy', saveAs: { file ->
        def name = file instanceof java.nio.file.Path 
                ? file.getFileName().toString()
                : file.toString().tokenize('/').last()
        
        def path = file.toString()

        // CellTypist annotation files
        if (path.contains("CellTypist/Seurat/"))
            return "Seurat/${name}"
        if (path.contains("CellTypist/Harmony/"))
            return "Harmony/${name}"
        if (path.contains("CellTypist/fastMNN/"))
            return "fastMNN/${name}"
        if (path.contains("CellTypist/stack_plots/"))
            return "Stack_Plots/${name}"
        if (path.contains("CellTypist/Alluvial/"))
            return "Alluvial/${name}"
        return null
    }

    // 2️⃣ h5ad → Objects folder
    publishDir "${params.outdir}/Objects", mode: 'copy', pattern: "*.h5ad"

    input:
    path integrated_h5ad

    output:
    path "CellTypist_Annotated.h5ad", emit: annotated_h5ad
    path "CellTypist/**/*.png", emit: plot_files
    path "CellTypist/**/*.csv", emit: csv_files
    //path "CellTypist/*.csv", emit: annotation_csv

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}
    export PYTHONPATH=${projectDir}/py

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    python3 ${projectDir}/scripts/05_CellTypist.py \
        ${integrated_h5ad} \
        params.json
    """
}

process CUSTOM_ANNOT {

    tag "CustomAnno"

    // 1️⃣ Plots + CSVs → Custom_Annotation folder
    publishDir "${params.outdir}/Custom_Annotation", mode: 'copy', saveAs :{ file ->
        def name = file instanceof java.nio.file.Path 
                ? file.getFileName().toString()
                : file.toString().tokenize('/').last()
        
        def path = file.toString()
        // Custom annotation files
        if (path.contains("Custom_Annotation/pca/"))
            return "pca/${name}"
        if (path.contains("Custom_Annotation/umap/"))
            return "umap/${name}"
        if (path.contains("Custom_Annotation/umap_harmony/"))
            return "umap_harmony/${name}"
        if (path.contains("Custom_Annotation/umap_mnn/"))
            return "umap_mnn/${name}"
        if (path.contains("Custom_Annotation/stack_plots/"))
            return "stack_plots/${name}"
        return null
    }

    // 2️⃣ qs → Objects folder
    publishDir "${params.outdir}/Objects", mode: 'copy', pattern: "*.qs"

    input:
    path integrated_obj

    output:
    path "Custom_Annotation_seuObj.qs", emit: annotated_qs
    path "Custom_Annotation/**/*.png", emit: plots
    path "Custom_Annotation/*.csv", emit: annotation_csv

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/06_custome_annotation.R \
        ${integrated_obj} \
        params.json
    """
}
