process CELLTYPIST {

    tag "CellTypist"

    // 1️⃣ Plots + CSVs → CellTypist folder
    publishDir "${params.outdir}/CellTypist", mode: 'copy', saveAs: { file ->

        def name = file.getName()
        def path = file.toString()

        if (path.contains("CellTypist/Seurat/"))
            return "Seurat/${name}"

        if (path.contains("CellTypist/Harmony/"))
            return "Harmony/${name}"

        if (path.contains("CellTypist/fastMNN/"))
            return "fastMNN/${name}"

        if (path.contains("CellTypist/Stack_Plot/"))
            return "Stack_Plot/${name}"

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