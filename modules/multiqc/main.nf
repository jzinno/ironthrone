process MultiQC {
    label 'small'
    publishDir "${params.out}/multiqc", mode: 'symlink'
    input:
        path(files)
    output:
        path("${params.sample}.multiqc.html"), emit: html
    script:
    """
    uv run --with multiqc multiqc \
        --config ${moduleDir}/multiqc.yaml \
        --file-list ${files} \
        --filename ${params.sample}.multiqc.html
    """
    stub:
    """
    cat ${files}
    touch ${params.sample}.multiqc.html
    """
}
