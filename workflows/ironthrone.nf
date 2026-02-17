include { FastP } from '../modules/fastp/main.nf'
include { Ironthrone } from '../modules/ironthrone/main.nf'
include { MultiQC } from '../modules/multiqc/main.nf'

workflow {
    FastP(params.input_r1, params.input_r2)
    Ironthrone(FastP.out.trimmed)
    FastP.out.json
        .mix(
            ...any others to be added...
        ).map { file -> file.toString() }
    .collectFile(name: 'multiqc_input_files.txt', newLine: true)
    .set { multiqc_files }
    MultiQC(multiqc_files)
}
