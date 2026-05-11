process  DEG_CELLTYPIST {

    tag "DEG_CellTypist"

    publishDir "${params.outdir}/DEGs", mode: 'copy'

    input:
    path input_obj

    output:
    path "CellTypist/*.csv", emit: deg_files
    path "CellTypist/*.rds", emit: rds_files


    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/07_deg_Analysis.R \
        ${input_obj} \
        CellTypist \
        params.json
    """
}

process DEG_CUSTOM {

    tag "DEG_Custom"

    publishDir "${params.outdir}/DEGs", mode: 'copy'

    input:
    path input_obj

    output:
    path "Custom_Annotation/*.csv", emit: deg_files
    path "Custom_Annotation/*.rds", emit: rds_files

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/07_deg_Analysis.R \
        ${input_obj} \
        Custom_Annotation \
        params.json
    """
}

process FGSEA_CELLTYPIST {

    tag "FGSEA_CellTypist"

    publishDir "${params.outdir}/fGSEA", mode: 'copy'

    input:
    path deg_files

    output:
    path "CellTypist/*.png", emit: fgsea_results
    path "CellTypist/*.csv", emit: fgsea_csvs

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/08_fgsea_Analysis.R \
        "${deg_files}" \
        CellTypist \
        params.json
    """
}

process FGSEA_CUSTOM {

    tag "FGSEA_Custom"

    publishDir "${params.outdir}/fGSEA", mode: 'copy'

    input:
    path deg_files

    output:
    path "Custom_Annotation/*.png", emit: fgsea_results
    path "Custom_Annotation/*.csv", emit: fgsea_csvs

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}
    
    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/08_fgsea_Analysis.R \
        "${deg_files}" \
        Custom_Annotation \
        params.json
    """
}