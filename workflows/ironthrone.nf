include { FastP } from '../modules/fastp/main.nf'
include { IronThrone } from '../modules/ironthrone/main.nf'
include { Genotype; IronQC } from '../modules/python/main.nf'
include { MultiQC } from '../modules/multiqc/main.nf'

workflow {
    FastP(params.input_r1, params.input_r2)
    IronThrone(FastP.out.trimmed)
    Genotype(IronThrone.out.collapsed)
    IronQC(IronThrone.out.r1_umi_counts, IronThrone.out.collapsed, FastP.out.json)
    FastP.out.json
    .map { it.toString() }
    .collectFile(name: 'multiqc_input_files.txt', newLine: true)
    .set { multiqc_files }
    MultiQC(multiqc_files)
}
