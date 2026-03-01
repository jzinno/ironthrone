include { FastP } from '../modules/fastp/main.nf'
include { IronThrone } from '../modules/ironthrone/main.nf'
include { Genotype; IronQC } from '../modules/python/main.nf'
include { MultiQC } from '../modules/multiqc/main.nf'

workflow {

    // ── Build input channel ─────────────────────────────────────
    if (params.sample_sheet) {
        ch_input = Channel
            .fromPath(params.sample_sheet)
            .splitCsv(header: true)
            .map { row ->
                def meta = [id: row.sample, barcodes: row.barcodes]
                tuple(meta, file(row.r1), file(row.r2))
            }
    } else {
        ch_input = Channel.of(
            tuple(
                [id: params.sample, barcodes: params.barcodes],
                file(params.input_r1),
                file(params.input_r2)
            )
        )
    }

    // ── Per-sample processing (parallel across samples) ─────────
    FastP(ch_input)

    ch_ironthrone = FastP.out.trimmed
        .map { meta, r1, r2 -> tuple(meta, r1, r2, file(meta.barcodes)) }

    IronThrone(ch_ironthrone)

    Genotype(IronThrone.out.collapsed)

    ch_ironqc = IronThrone.out.r1_umi_counts
        .join(IronThrone.out.collapsed, by: 0)
        .join(FastP.out.json, by: 0)

    IronQC(ch_ironqc)

    // ── Cross-sample aggregation ────────────────────────────────
    FastP.out.json
        .map { meta, json -> json.toString() }
        .collectFile(name: 'multiqc_input_files.txt', newLine: true)
        .set { multiqc_files }

    MultiQC(multiqc_files)
}
