process IronThrone {
    label 'small'
    publishDir "${params.out}/ironthrone", mode: 'symlink'
    input:
        tuple path(r1), path(r2)
    output:
        path("${r1.simpleName}.parsed.tsv"), emit: parsed
        path("${r1.simpleName}.collapsed.tsv"), emit: collapsed
    script:
    """
    ironthrone run \
        --r1 ${r1} \
        --r2 ${r2} \
        --whitelist ${params.barcodes} \
        --primer ${params.primer} \
        --constant ${params.constant_len} \
        --output-prefix ${r1.simpleName} \
        --umi-max-distance ${params.umi_max_distance} \
        --report-unmatched \
        --report-collapse
    """
    stub:
    """
    touch ${r1.simpleName}.parsed.tsv
    touch ${r1.simpleName}.collapsed.tsv
    """
}
