process IronThrone {
    label 'small'
    publishDir "${params.out}/${meta.id}/ironthrone", mode: 'symlink'
    input:
        tuple val(meta), path(r1), path(r2), path(barcodes)
    output:
        tuple val(meta), path("${r1.simpleName}.parsed.tsv"), emit: parsed
        tuple val(meta), path("${r1.simpleName}.collapsed.tsv"), emit: collapsed
        tuple val(meta), path("${r1.simpleName}.r1_umi_counts.tsv"), emit: r1_umi_counts
    script:
    """
    ironthrone run \
        --r1 ${r1} \
        --r2 ${r2} \
        --whitelist ${barcodes} \
        --primer ${params.primer} \
        --primer-distance-mode ${params.primer_distance_mode} \
        --primer-max-distance ${params.primer_max_distance} \
        --constant ${params.constant_len} \
        --barcode-max-distance ${params.barcode_max_distance} \
        --output-prefix ${r1.simpleName} \
        --emit-r1-umi-counts \
        --umi-max-distance ${params.umi_max_distance} \
        --report-unmatched \
        --report-collapse
    """
    stub:
    """
    touch ${r1.simpleName}.parsed.tsv
    touch ${r1.simpleName}.collapsed.tsv
    touch ${r1.simpleName}.r1_umi_counts.tsv
    """
}
