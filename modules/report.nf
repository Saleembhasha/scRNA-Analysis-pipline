process REPORT {

    publishDir "${params.outdir}/08_Reports", mode: 'copy'

    input:
    path qc_plots
    path deg_files
    path fgsea_files

    output:
    path "summary.html"

    script:
    """
    Rscript ${projectDir}/scripts/10_report.R \
        ${qc_plots} \
        ${deg_files} \
        ${fgsea_files}
    """
}