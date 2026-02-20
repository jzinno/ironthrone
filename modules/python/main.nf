process Genotype {
    label 'small'
    publishDir "${params.out}/genotypes", mode: 'symlink'
    input:
        path(collapsed)
    output:
        path("${collapsed.simpleName}.genotype.umi_calls.tsv"), emit: umi_calls
        path("${collapsed.simpleName}.genotype.cell_calls.tsv"), emit: cell_calls
        path("${collapsed.simpleName}.genotype.summary.tsv"), emit: summary
    script:
    """
    uv run ${moduleDir}/genotype.py \
        --input ${collapsed} \
        --output-prefix ${collapsed.simpleName}
    """
    stub:
    """
    touch ${collapsed.simpleName}.genotype.umi_calls.tsv
    touch ${collapsed.simpleName}.genotype.cell_calls.tsv
    touch ${collapsed.simpleName}.genotype.summary.tsv
    """
}

process IronQC {
    label 'small'
    publishDir "${params.out}/qc", mode: 'symlink'
    input:
        path(r1_umi_counts)
        path(collapsed)
        path(fastp_json)
    output:
        path("${r1_umi_counts.simpleName}.qc.ironqc.png"), emit: ironqc_plot
        path("${r1_umi_counts.simpleName}.qc.ironqc.tsv"), emit: ironqc_table
        path("${r1_umi_counts.simpleName}.qc.ironqc.summary.tsv"), emit: ironqc_summary
        path("${r1_umi_counts.simpleName}.qc.ironqc.html"), emit: ironqc_dashboard
    script:
    """
    uv run ${moduleDir}/ironqc.py \
        --umi-counts ${r1_umi_counts} \
        --collapsed ${collapsed} \
        --fastp-json ${fastp_json} \
        --output-prefix ${r1_umi_counts.simpleName}
    """
    stub:
    """
    touch ${r1_umi_counts.simpleName}.qc.ironqc.png
    touch ${r1_umi_counts.simpleName}.qc.ironqc.tsv
    touch ${r1_umi_counts.simpleName}.qc.ironqc.summary.tsv
    touch ${r1_umi_counts.simpleName}.qc.ironqc.html
    """
}
