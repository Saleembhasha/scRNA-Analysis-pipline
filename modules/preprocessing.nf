process LOAD_DATA {

    tag "${data_dir.getSimpleName()}"

    publishDir "${params.outdir}/Objects", mode: 'copy'

    input:
    path data_dir

    output:
    path "SeuObj_list_raw.qs", emit: raw_qs

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}

    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/01_load_data.R \
        ${data_dir} \
        params.json
    """
}

process QC_FILTER {

    tag "QC"

    publishDir "${params.outdir}/Objects", mode: 'copy', pattern: "*.qs"

    publishDir "${params.outdir}/QC", mode: 'copy', saveAs: { file ->

        def fname = file instanceof java.nio.file.Path 
                    ? file.getFileName().toString()
                    : file.toString().tokenize('/').last()

        if (fname.endsWith('.png')) return fname
        if (fname.endsWith('.csv')) return fname

        return null
    }

    

    input:
    path seu_obj_list


    output:
    path "SeuObj_merged_filtered.qs", emit: qc_obj
    path "*.png", emit: qc_plots
    path "*.csv", emit: qc_metrics
    

    script:
    """
    export NXF_PROJECT_DIR=${projectDir}
    
    echo '${groovy.json.JsonOutput.toJson(params)}' > params.json

    Rscript ${projectDir}/scripts/02_qc_filter.R \
        ${seu_obj_list} \
        params.json
    """
}