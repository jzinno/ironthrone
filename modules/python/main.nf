process Genotype {
    label 'small'
    publishDir "${params.out}/${meta.id}/genotypes", mode: 'symlink'
    input:
        tuple val(meta), path(collapsed)
    output:
        tuple val(meta), path("${collapsed.simpleName}.genotype.umi_calls.tsv"), emit: umi_calls
        tuple val(meta), path("${collapsed.simpleName}.genotype.cell_calls.tsv"), emit: cell_calls
        tuple val(meta), path("${collapsed.simpleName}.genotype.summary.tsv"), emit: summary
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
    publishDir "${params.out}/${meta.id}/qc", mode: 'symlink'
    input:
        tuple val(meta), path(r1_umi_counts), path(collapsed), path(fastp_json)
    output:
        tuple val(meta), path("${r1_umi_counts.simpleName}.qc.ironqc.png"), emit: ironqc_plot
        tuple val(meta), path("${r1_umi_counts.simpleName}.qc.ironqc.tsv"), emit: ironqc_table
        tuple val(meta), path("${r1_umi_counts.simpleName}.qc.ironqc.summary.tsv"), emit: ironqc_summary
        tuple val(meta), path("${r1_umi_counts.simpleName}.qc.ironqc.html"), emit: ironqc_dashboard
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
