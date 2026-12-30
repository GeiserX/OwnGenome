/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ANNOTATION — Variant annotation, enrichment, prioritization, and clinical filtering
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Sequential pipeline:
      VEP_NORM → VEP → VCFANNO → VCFANNO_INDEX → SLIVAR_PRIORITIZE → SLIVAR → COMPHET_PHASE  (sequential dependency)
                                    → CODON_PHASE      (branches from VCFANNO output)
                                    → CLINICAL_FILTER  (branches from VCFANNO output)

    Each module is gated on params.tools containing the tool name.
    Modules that are skipped pass their input through to dependents.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { VEP_NORM        } from '../modules/local/vep/main'
include { VEP_CLINVAR_NORM } from '../modules/local/vep/main'
include { VEP             } from '../modules/local/vep/main'
include { VCFANNO         } from '../modules/local/vcfanno/main'
include { VCFANNO_INDEX   } from '../modules/local/vcfanno/main'
include { SLIVAR_PRIORITIZE } from '../modules/local/slivar/main'
include { SLIVAR          } from '../modules/local/slivar/main'
include { COMPHET_PHASE   } from '../modules/local/slivar/main'
include { CODON_PHASE     } from '../modules/local/slivar/main'
include { CLINICAL_FILTER } from '../modules/local/clinical_filter/main'
include { selected_tools } from './exome'

// Join each sample's annotated VCF with its BAM (or [] when absent) for
// CODON_PHASE, emitting a workflow-level warning whenever a sample has no BAM
// so it is visible on fresh and resumed runs without falsely claiming
// replacement if the task fails.
def codon_phase_inputs(ch_current_vcf, ch_bam) {
    return ch_current_vcf
        .map { meta, vcf, _idx -> [meta.id, meta, vcf] }
        .join(ch_bam.map { meta, bam, bai -> [meta.id, [bam, bai]] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { row ->
            def meta = row[1]
            def bam = row[3] ? row[3][0] : []
            def bai = row[3] ? row[3][1] : []
            if (!bam) {
                log.warn "Sample '${meta.id}': no BAM was given, so ${meta.id}_same_codon.tsv will contain no read counts and will replace any earlier codon table when published."
            }
            tuple(meta, row[2], bam, bai)
        }
}

workflow ANNOTATION {

    take:
    ch_vcf                // channel: [meta, vcf, vcf_index]
    ch_reference          // channel: path — reference FASTA
    ch_reference_fai      // channel: path — reference FASTA index
    ch_vep_cache          // channel: path — VEP cache directory or []
    ch_cadd_snv           // channel: path — CADD SNV file or []
    ch_cadd_snv_index     // channel: path — CADD SNV index or []
    ch_cadd_indel         // channel: path — CADD indel file or []
    ch_cadd_indel_index   // channel: path — CADD indel index or []
    ch_spliceai_snv       // channel: path — SpliceAI SNV VCF or []
    ch_spliceai_snv_index // channel: path — SpliceAI SNV index or []
    ch_spliceai_indel     // channel: path — SpliceAI indel VCF or []
    ch_spliceai_indel_index // channel: path — SpliceAI indel index or []
    ch_revel              // channel: path — REVEL file or []
    ch_revel_index        // channel: path — REVEL index or []
    ch_alphamissense      // channel: path — AlphaMissense file or []
    ch_alphamissense_index // channel: path — AlphaMissense index or []
    ch_gnomad_constraint  // channel: path — gnomAD constraint TSV or []
    ch_clinvar            // channel: path — the ClinVar VCF the screen reads (--clinvar) or []
    ch_clinvar_index      // channel: path — its index or []
    ch_bam                // channel: [meta, bam, bai] — every sample with a BAM

    main:
    ch_versions = Channel.empty()
    // --tools less what an exome leaves out (workflows/exome.nf)
    def tools = selected_tools()

    // Track the VCF channel as it flows through the pipeline.
    // Each step either transforms it or passes it through.
    ch_current_vcf = ch_vcf

    //
    // STEP 1: VEP — Ensembl Variant Effect Predictor
    // Adds consequence, SIFT, PolyPhen, gnomAD AF, ClinVar, regulatory annotations;
    // with --clinvar also that file's CLNSIG as ClinVar_CLNSIG (VEP --custom),
    // which CLINICAL_FILTER's ClinVar tier reads before the cache's CLIN_SIG.
    // VEP_NORM first splits and left-aligns the PASS records, as step 13
    // does, so an indel finds its gnomAD and ClinVar record. VEP_CLINVAR_NORM
    // does the same to the --clinvar file once, since --custom type=exact
    // matches an allele only as both files write it.
    //
    ch_vep_vcf       = Channel.empty()
    ch_vep_vcf_index = Channel.empty()
    if (tools.contains('vep')) {
        VEP_NORM(ch_current_vcf, ch_reference, ch_reference_fai)
        ch_versions = ch_versions.mix(VEP_NORM.out.versions)
        ch_vep_clinvar       = ch_clinvar
        ch_vep_clinvar_index = ch_clinvar_index
        // Its inputs are value channels, so its outputs are too: every
        // sample's VEP task reads the one normalised copy.
        if (params.clinvar) {
            VEP_CLINVAR_NORM(ch_clinvar, ch_clinvar_index, ch_reference, ch_reference_fai)
            ch_versions          = ch_versions.mix(VEP_CLINVAR_NORM.out.versions)
            ch_vep_clinvar       = VEP_CLINVAR_NORM.out.vcf
            ch_vep_clinvar_index = VEP_CLINVAR_NORM.out.index
        }
        VEP(
            VEP_NORM.out.vcf,
            ch_reference,
            ch_reference_fai,
            ch_vep_cache,
            ch_vep_clinvar,
            ch_vep_clinvar_index
        )
        ch_versions = ch_versions.mix(VEP.out.versions)
        ch_vep_vcf  = VEP.out.vcf
        ch_vep_vcf_index = VEP.out.vcf_index

        // Combine VCF + index for downstream
        ch_current_vcf = VEP.out.vcf
            .join(VEP.out.vcf_index)
            .map { meta, vcf, idx -> [meta, vcf, idx] }
    }

    //
    // STEP 2: VCFANNO — Enrich with CADD, SpliceAI, REVEL, AlphaMissense
    // Requires VEP output (or raw VCF if VEP is skipped). Runs only when at
    // least one score file is given: without one it would publish an
    // unannotated copy of the input under vep/.
    //
    ch_enriched_vcf = Channel.empty()
    if (tools.contains('vcfanno')) {
        def score_params = ['cadd_snv', 'cadd_indel', 'spliceai_snv', 'spliceai_indel', 'revel', 'alphamissense']
        if (!score_params.any { params[it] }) {
            log.warn "vcfanno skipped: no score file is set (--${score_params.join(', --')})."
        } else {
            VCFANNO(
                ch_current_vcf,
                ch_cadd_snv,
                ch_cadd_snv_index,
                ch_cadd_indel,
                ch_cadd_indel_index,
                ch_spliceai_snv,
                ch_spliceai_snv_index,
                ch_spliceai_indel,
                ch_spliceai_indel_index,
                ch_revel,
                ch_revel_index,
                ch_alphamissense,
                ch_alphamissense_index
            )
            VCFANNO_INDEX(VCFANNO.out.vcf)
            ch_versions     = ch_versions.mix(VCFANNO.out.versions, VCFANNO_INDEX.out.versions)
            ch_enriched_vcf = VCFANNO_INDEX.out.vcf

            // Update current VCF for downstream
            ch_current_vcf = VCFANNO_INDEX.out.vcf
                .join(VCFANNO_INDEX.out.vcf_index)
                .map { meta, vcf, idx -> [meta, vcf, idx] }
        }
    }

    //
    // STEP 3a: SLIVAR_PRIORITIZE (bcftools image) then SLIVAR compound-hets
    // (slivar image). Sequential from VCFANNO (or VEP, or raw VCF)
    //
    ch_slivar_vcf    = Channel.empty()
    ch_slivar_summary = Channel.empty()
    ch_comphet_pairs = Channel.empty()   // [meta, <id>_compound_het_pairs.tsv]
    ch_same_codon = Channel.empty()      // [meta, <id>_same_codon.tsv]
    if (tools.contains('slivar')) {
        if (!tools.contains('vep')) {
            error "slivar requires VEP-annotated input (IMPACT/CSQ fields). Add 'vep' to --tools or remove 'slivar'."
        }
        SLIVAR_PRIORITIZE(
            ch_current_vcf,
            ch_gnomad_constraint
        )
        SLIVAR(SLIVAR_PRIORITIZE.out.vcf.join(SLIVAR_PRIORITIZE.out.ped))
        // The phase of each compound-het pair from the sample's BAM, as
        // scripts/31 does, or [] for a sample without one (every pair unknown).
        COMPHET_PHASE(
            SLIVAR.out.compound_het_vcf
                .map { meta, vcf -> [meta.id, meta, vcf] }
                .join(ch_bam.map { meta, bam, bai -> [meta.id, [bam, bai]] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { row -> tuple(row[1], row[2], row[3] ? row[3][0] : [], row[3] ? row[3][1] : []) }
        )
        // The SNVs that share a codon, read together: from the whole annotated
        // VCF, not the tiers, with the same BAM or [].
        CODON_PHASE(codon_phase_inputs(ch_current_vcf, ch_bam))
        ch_versions  = ch_versions.mix(SLIVAR_PRIORITIZE.out.versions, SLIVAR.out.versions, COMPHET_PHASE.out.versions,
                                       CODON_PHASE.out.versions)
        ch_slivar_vcf    = SLIVAR_PRIORITIZE.out.vcf
        ch_slivar_summary = SLIVAR_PRIORITIZE.out.summary_tsv
        ch_comphet_pairs = COMPHET_PHASE.out.pairs
        ch_same_codon = CODON_PHASE.out.codons
    }

    //
    // STEP 3b: CLINICAL_FILTER — Extract clinically relevant variants
    // Branches from VCFANNO output (parallel with SLIVAR)
    //
    ch_clinical_vcf     = Channel.empty()
    ch_clinical_summary = Channel.empty()
    if (tools.contains('clinical_filter')) {
        if (!tools.contains('vep')) {
            error "clinical_filter requires VEP-annotated input (IMPACT field). Add 'vep' to --tools or remove 'clinical_filter'."
        }
        CLINICAL_FILTER(
            ch_current_vcf
        )
        ch_versions     = ch_versions.mix(CLINICAL_FILTER.out.versions)
        ch_clinical_vcf = CLINICAL_FILTER.out.vcf
        ch_clinical_summary = CLINICAL_FILTER.out.summary_tsv
    }

    emit:
    vep_vcf       = ch_vep_vcf          // channel: [meta, vcf]
    vep_vcf_index = ch_vep_vcf_index    // channel: [meta, tbi]
    enriched_vcf  = ch_enriched_vcf     // channel: [meta, vcf]
    slivar_vcf    = ch_slivar_vcf       // channel: [meta, vcf]
    slivar_summary = ch_slivar_summary  // channel: [meta, <id>_slivar_summary.tsv]
    comphet_pairs = ch_comphet_pairs    // channel: [meta, <id>_compound_het_pairs.tsv]
    same_codon    = ch_same_codon       // channel: [meta, <id>_same_codon.tsv]
    clinical_vcf  = ch_clinical_vcf     // channel: [meta, vcf]
    clinical_summary = ch_clinical_summary // channel: [meta, <id>_clinical_summary.tsv]
    versions      = ch_versions         // channel: versions.yml
}
