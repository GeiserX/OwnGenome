/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    UPSTREAM — From reads to a checked BAM, a VCF and a gVCF
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FASTQ rows:   FASTP (unless --skip_trim) -> ALIGN_MINIMAP2 (minimap2 piped
                  into samtools fixmate, sort and markdup in one task)
    BAM rows without a VCF join them for calling.

    Every BAM, also the one of a VCF+BAM row, then goes through INDEXCOV,
    and nothing downstream sees a BAM before its sex check passed: a sample
    whose chrX and chrY copy numbers do not fit the declared sex stops the
    run here (--sex_check warn logs it and goes on), before DeepVariant or
    ExpansionHunter use the declared sex. A BAM that is not a whole genome (a
    slice) goes on with a warning that its sex is not checked. An exome (--model_type WES) skips
    INDEXCOV: indexcov reads depth along the whole genome from the BAM index,
    and an exome has none outside its capture. Its sex check is somalier's,
    from the reads (sample_qc, which main.nf requires with WES), in
    BAM_ANALYSIS: as with steps 03 and 33, DeepVariant does not wait for it.

    DEEPVARIANT calls the FASTQ and BAM-only rows; a VCF+BAM row keeps its VCF.
    With --model_type WES it runs the exome model on the regions of
    --capture_bed.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTP          } from '../modules/local/fastp/main'
include { MINIMAP2_INDEX } from '../modules/local/align_minimap2/main'
include { ALIGN_MINIMAP2 } from '../modules/local/align_minimap2/main'
include { INDEXCOV       } from '../modules/local/indexcov/main'
include { DEEPVARIANT    } from '../modules/local/deepvariant/main'

workflow UPSTREAM {

    take:
    ch_fastq          // channel: [meta, fastq_1, fastq_2]  rows to align and call
    ch_bam_call       // channel: [meta, bam, bai]          direct BAM rows without a VCF: call them
    ch_bam_recovered  // channel: [meta, bam, bai]          recovered BAM rows without a VCF: call them
    ch_bam_given      // channel: [meta, bam, bai]          the BAM of a VCF+BAM row
    ch_recovery_counts // one aggregate per verified recovery
    ch_reference      // channel: val(path) — reference FASTA
    ch_reference_fai  // channel: val(path) — reference .fai
    ch_par_bed        // channel: val(path) — assets/par_grch38.bed

    main:
    ch_versions = Channel.empty()

    //
    // Read QC and trimming
    //
    ch_reads = ch_fastq
    if (!params.skip_trim) {
        FASTP(ch_fastq)
        ch_reads    = FASTP.out.reads
        ch_versions = ch_versions.mix(FASTP.out.versions)
    }

    //
    // The minimap2 sr index: --minimap2_index, or <reference base>.sr.mmi
    // beside the FASTA (the name step 02 gives it), or else built once in
    // this run, and only when a FASTQ row needs it.
    //
    def ref_base = params.reference.replaceAll(/\.gz$/, '').replaceAll(/\.[^.\/]+$/, '')
    def mmi = params.minimap2_index ? file(params.minimap2_index, checkIfExists: true) : file("${ref_base}.sr.mmi")
    ch_index = Channel.value(mmi)
    if (!mmi.exists()) {
        MINIMAP2_INDEX(ch_fastq.first().combine(ch_reference).map { row -> row[-1] })
        ch_index    = MINIMAP2_INDEX.out.index.first()
        ch_versions = ch_versions.mix(MINIMAP2_INDEX.out.versions)
    }

    //
    // Alignment and duplicate marking, one task
    //
    ALIGN_MINIMAP2(ch_reads, ch_index)
    ch_versions = ch_versions.mix(ALIGN_MINIMAP2.out.versions)

    ch_direct_to_call = ALIGN_MINIMAP2.out.bam.mix(ch_bam_call)
    ch_all_bam = ch_direct_to_call.mix(ch_bam_recovered, ch_bam_given)

    //
    // Sex check: every BAM of a whole genome waits for it
    //
    ch_bam      = ch_all_bam      // an exome skips indexcov
    ch_indexcov = Channel.empty()
    ch_indexcov_ped = Channel.empty()
    if (params.model_type != 'WES') {
        INDEXCOV(ch_all_bam)
        ch_indexcov = INDEXCOV.out.indexcov
        ch_indexcov_ped = INDEXCOV.out.ped
        ch_versions = ch_versions.mix(INDEXCOV.out.versions)

        ch_sex_checked = INDEXCOV.out.sex.map { meta, tsv ->
            def fields   = tsv.text.readLines()[1].split('\t')
            def inferred = fields[0]
            def cn       = "CNchrX=${fields[1]}, CNchrY=${fields[2]}"
            if (meta.sex && fields[3] == 'no') {
                log.warn "Sample '${meta.id}': the declared sex ${meta.sex} is not checked: indexcov infers ${inferred} (${cn}): ${fields[4]}."
            } else if (meta.sex && inferred != meta.sex) {
                def msg = "Sample '${meta.id}': the samplesheet says sex ${meta.sex}, but indexcov infers ${inferred} " +
                          "from the BAM index (${cn}): ${fields[4]}. Either the sample is not the one you think, the declared sex " +
                          "is wrong, or the chromosomes really differ from the declared sex: a sex-chromosome " +
                          "aneuploidy, or a 46,XY or 46,XX difference of sex development. If the sample and the " +
                          "samplesheet are right, discuss it with a clinician; a karyotype confirms it. DeepVariant's " +
                          "chrX/chrY ploidy, ExpansionHunter and Delly take the declared sex."
                if (params.sex_check == 'warn') {
                    log.warn "${msg} --sex_check warn is set: going on with ${meta.sex}."
                } else {
                    error "${msg} If the sex column is wrong, correct it; if not, rerun with --sex_check warn to go on with the declared sex."
                }
            } else {
                log.info "Sample '${meta.id}': indexcov infers ${inferred} (${cn}: ${fields[4]}); declared ${meta.sex ?: 'nothing'}."
            }
            [meta.id, inferred]
        }

        ch_bam = ch_all_bam
            .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
            .join(ch_sex_checked)
            .map { _id, meta, bam, bai, _inferred -> [meta, bam, bai] }
    }

    //
    // Small variant calling, on the checked BAMs of the rows that need it;
    // an exome on its capture regions ([] for a whole genome)
    //
    ch_direct_call = ch_bam
        .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
        .join(ch_direct_to_call.map { meta, _bam, _bai -> [meta.id, true] })
        .map { _id, meta, bam, bai, _call -> [meta, bam, bai] }
    ch_recovered_call = ch_bam
        .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
        .join(ch_bam_recovered.map { meta, _bam, _bai -> [meta.id, true] })
        .map { _id, meta, bam, bai, _call -> [meta + [realigned: true], bam, bai] }
    ch_call = ch_direct_call.mix(ch_recovered_call)
    ch_capture_bed = Channel.value(params.capture_bed ? file(params.capture_bed, checkIfExists: true) : [])

    ch_input_validator = Channel.value(file("${projectDir}/scripts/lib/input-validation.sh", checkIfExists: true))
    DEEPVARIANT(ch_call, ch_reference, ch_reference_fai, ch_par_bed, ch_capture_bed, ch_input_validator)
    ch_versions = ch_versions.mix(DEEPVARIANT.out.versions)

    ch_vcf  = DEEPVARIANT.out.vcf.map  { meta, vcf, tbi -> [meta.containsKey('realigned') ? meta.findAll { k, v -> k != 'realigned' } : meta, vcf, tbi] }
    ch_gvcf = DEEPVARIANT.out.gvcf.map { meta, gvcf, tbi -> [meta.containsKey('realigned') ? meta.findAll { k, v -> k != 'realigned' } : meta, gvcf, tbi] }

    emit:
    bam        = ch_bam                  // [meta, bam, bai]: every BAM, after the sex check (an exome's: none here)
    indexcov   = ch_indexcov             // [meta, indexcov/]: goleft's folder, for the report's sex check (none for an exome)
    indexcov_ped = ch_indexcov_ped       // [meta, <id>_indexcov.ped]: goleft's .ped, for the couple screen's sex check (none for an exome)
    read_count = ALIGN_MINIMAP2.out.read_count.mix(ch_recovery_counts) // [meta, sample count table]
    vcf        = ch_vcf                  // [meta, vcf, tbi]
    gvcf       = ch_gvcf                 // [meta, g.vcf.gz, tbi]
    versions   = ch_versions
}
