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
