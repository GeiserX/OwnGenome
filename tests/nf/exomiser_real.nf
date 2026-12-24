/*
    The three EXOMISER processes on their own, with their real scripts (no -stub),
    for tests/test_exomiser_family_nf.sh: the family run and the run on one
    person's VCF. The test gives og and a stand-in for exomiser on PATH. The
    channels are the ones main.nf builds (EXOMISER_PREPARE, then EXOMISER with the
    analysis, then EXOMISER_REPORT with the variants, the terms and the PED).
*/
nextflow.enable.dsl = 2

include { EXOMISER_PREPARE; EXOMISER; EXOMISER_REPORT } from '../../modules/local/exomiser/main'

workflow {
    def meta = [id: params.t_sample]
    def family = params.t_pedigree as boolean
    def input = Channel.of([
        meta,
        file(params.t_vcf, checkIfExists: true),
        family ? file(params.t_vcf_index, checkIfExists: true) : [],
        family ? file(params.t_pedigree, checkIfExists: true) : []
    ])
    def data = Channel.value(file(params.t_data, checkIfExists: true))
    EXOMISER_PREPARE(input, Channel.value('HP:0001156'), Channel.value(params.t_affected ?: ''), Channel.value(params.t_unaffected ?: ''), data)
    EXOMISER(
        input.map { m, vcf, tbi, _ped -> [m, vcf, tbi] }
            .join(EXOMISER_PREPARE.out.analysis)
            .join(EXOMISER_PREPARE.out.ped, remainder: true)
            .map { m, vcf, tbi, analysis, ped -> [m, vcf, tbi, analysis, ped ?: []] },
        data
    )
    EXOMISER_REPORT(
        EXOMISER.out.variants.join(EXOMISER_PREPARE.out.terms)
            .join(EXOMISER_PREPARE.out.ped, remainder: true)
            .filter { row -> row[1] != null }   // a PED alone: EXOMISER failed and was ignored
            .map { m, variants, json, terms, ped -> [m, variants, json, terms, ped ?: []] }
    )
}
