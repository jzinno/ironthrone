process MultiQC {
    label 'small'
    publishDir "${params.out}/multiqc", mode: 'symlink'
    input:
        path(files)
    output:
        path("ironthrone.multiqc.html"), emit: html
    script:
    """
    uv run --with multiqc multiqc \
        --config ${moduleDir}/multiqc.yaml \
        --file-list ${files} \
        --filename ironthrone.multiqc.html
    """
    stub:
    """
    cat ${files}
    touch ironthrone.multiqc.html
    """
}
