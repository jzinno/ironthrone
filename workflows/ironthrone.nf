include { FastP } from '../modules/fastp/main.nf'
include { IronThrone } from '../modules/ironthrone/main.nf'
include { Genotype } from '../modules/python/main.nf'
include { MultiQC } from '../modules/multiqc/main.nf'

workflow {
    FastP(params.input_r1, params.input_r2)
    IronThrone(FastP.out.trimmed)
    Genotype(IronThrone.out.collapsed)
    FastP.out.json
        .mix(
            ...any others to be added...
        ).map { file -> file.toString() }
    .collectFile(name: 'multiqc_input_files.txt', newLine: true)
    .set { multiqc_files }
    MultiQC(multiqc_files)
}
