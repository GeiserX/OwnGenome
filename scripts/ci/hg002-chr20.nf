// Benchmark the shipped caller from a prealigned BAM. A chr20 BAM has no
// sex-chromosome reads for INDEXCOV, so pass the public sample's known sex.
include { DEEPVARIANT } from '../../modules/local/deepvariant/main'

workflow {
    // A single pinned public fixture, independent of samplesheet intake.
    def bam = file(params.benchmark_bam, checkIfExists: true)
    samples = channel.of(tuple([id: 'HG002', sex: 'male'], 1, bam, file("${bam}.bai", checkIfExists: true)))
    reference = file(params.reference, checkIfExists: true)
    index = file("${reference}.fai", checkIfExists: true)
    par = file("${projectDir}/../../assets/par_grch38.bed", checkIfExists: true)
    validator = file("${projectDir}/../lib/input-validation.sh", checkIfExists: true)
    writer = file("${projectDir}/../../bin/og-intake-receipt", checkIfExists: true)
    DEEPVARIANT(samples, reference, index, par, [], validator, writer)
}
