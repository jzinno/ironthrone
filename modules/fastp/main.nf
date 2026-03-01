process FastP {
    label 'trim'
    publishDir "${params.out}/${meta.id}/fastp", mode: 'symlink'
    input:
        tuple val(meta), path(fastq_r1), path(fastq_r2)
    output:
        tuple val(meta), path("*.R1.fastp.fastq.gz"), path("*.R2.fastp.fastq.gz"), emit: trimmed
        tuple val(meta), path("*.json"), emit: json
        path("*.fastp.html")
        path("*.fastp.failed.fastq.gz")
    script:
    """
    prefix=\$(echo "${fastq_r1.simpleName}" | sed 's/[._]R1\$//')

    fastp \
        -i ${fastq_r1} \
        -I ${fastq_r2} \
        -o \${prefix}.R1.fastp.fastq.gz \
        -O \${prefix}.R2.fastp.fastq.gz \
        --overrepresentation_analysis \
        --trim_poly_x \
        --average_qual 20 \
        --json \${prefix}.json \
        --html \${prefix}.fastp.html \
        --failed_out \${prefix}.fastp.failed.fastq.gz \
        --thread ${task.cpus}

    """
    stub:
    """
    prefix=\$(echo "${fastq_r1.simpleName}" | sed 's/[._]R1\$//')
    touch \${prefix}.R1.fastp.fastq.gz
    touch \${prefix}.R2.fastp.fastq.gz
    touch \${prefix}.json
    touch \${prefix}.fastp.html
    touch \${prefix}.fastp.failed.fastq.gz
    """
}
