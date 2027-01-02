/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PGX — Pharmacogenomics & ClinVar Screening Workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The VCF feeds PharmCAT and the ClinVar screen in parallel (the gVCF
    too, for the always-report list's reference calls); the ClinVar hits and
    the BAM feed the cDNA read check and the genome-wide cDNA scan. The BAM also feeds
    the CYP2D6 callers (pypgx, and Cyrius when opted in), each after the
    CYP2D6 depth check. PGX_CONSENSUS turns their calls and T1K's HLA types
    into PharmCAT's outside calls: HLA-A and HLA-B from T1K (with --hla_qc
    only when OptiType agrees at two fields), CYP2D6 only when
    pypgx and Cyrius agree and the depth check passed. PharmCAT waits for
    them, and the CPIC lookup lists what was passed and what was held back.
    PharmCAT also waits for MITO_VARIANTS' chrM calls, its MT-RNR1 call.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PHARMCAT_PREPROCESS } from '../modules/local/pharmcat/main'
include { PHARMCAT            } from '../modules/local/pharmcat/main'
include { CLINVAR_NORM        } from '../modules/local/clinvar_norm/main'
include { CLINVAR_SCREEN      } from '../modules/local/clinvar_screen/main'
include { CLINVAR_CDNA_CHECK  } from '../modules/local/clinvar_screen/main'
include { CYP2D6_DEPTH        } from '../modules/local/pgx_consensus/main'
include { PGX_CONSENSUS       } from '../modules/local/pgx_consensus/main'
include { PYPGX               } from '../modules/local/pypgx/main'
include { CYRIUS              } from '../modules/local/cyrius/main'
include { CPIC_LOOKUP          } from '../modules/local/cpic_lookup/main'
include { selected_tools } from './exome'

// content_id FILE: [the SHA-256 of FILE's bytes, FILE], from og cache digest
// on the host. A task that takes the digest beside the file runs again when
// the file's content changes, even at the same path, size and time, which
// Nextflow's own key does not see (docs/design/cache-keys.md). og's memo makes
// a second launch one stat per file. A remote file (https, s3 and so on) gives
// 'remote' for its digest: og reads local files only, and Nextflow keys it on its
// address, size and time. A stub run reads no file, so it goes on with 'stub' for
// the digest where og is not built (bin/og then exits 127).
def content_id(f) {
    if (f.toUriString() ==~ /^(?!file:)[A-Za-z][A-Za-z0-9+.-]*:\/\/.*/) { return tuple('remote', f) }
    def og = System.getenv('OG') ?: "${projectDir}/bin/og"
    def proc = [og.toString(), 'cache', 'digest', f.toString()].execute()
    def out = new StringBuilder()
    def err = new StringBuilder()
    proc.waitForProcessOutput(out, err)
    if (workflow.stubRun && proc.exitValue() == 127) { return tuple('stub', f) }
    def digest = out.toString().tokenize('\t')[0]
    if (proc.exitValue() != 0 || !digest) {
        error("og cache digest ${f} failed (exit ${proc.exitValue()}): ${err.toString().trim()}")
    }
    return tuple(digest, f)
}

workflow PGX {

    take:
    ch_pgx_vcf        // channel: [meta, vcf, vcf_index] for PharmCAT and PyPGx
    ch_clinvar_vcf    // channel: [meta, vcf, vcf_index] including array review inputs
    ch_reference      // channel: val(path) — reference FASTA
    ch_reference_fai  // channel: val(path) — reference FASTA index
    ch_clinvar        // channel: val(path) — ClinVar VCF or []
    ch_clinvar_index  // channel: val(path) — ClinVar VCF index or []
    ch_clinvar_conflicting // channel: val([vcf, tbi]) — the conflicting subset (--clinvar_conflicting), or [[], []]
    ch_bam            // channel: [meta, bam, bai]
    ch_pypgx_bundle   // channel: val(path) — pypgx-bundle directory
    ch_gvcf           // channel: [meta, gvcf, gvcf_index] — DEEPVARIANT's, or the samplesheet's gvcf column
    ch_hla_alleles    // channel: [meta, <id>_hla_genotype.tsv] — HLA_TYPING's
    ch_cyrius_install // channel: val(path) — setup.sh --cyrius install directory or []
    ch_gencode_exons  // channel: val(path) — GENCODE exons BED (--gencode_exons), or []
    ch_mito_vcf       // channel: [meta, chrM VCF] — MITO_VARIANTS' Mutect2 calls, for the samples it ran for
    ch_hla_optitype   // channel: [meta, <id>_optitype_result.tsv] — HLA_QC's (--hla_qc), the second HLA caller
    ch_medications    // channel: val(path) — the opt-in medication list (--medications), or []
    ch_inhibitors     // channel: val(path) — assets/pgx_inhibitors.tsv
    ch_contraindications // channel: val(path) — assets/pgx_contraindications.tsv
    ch_genes_gtf      // channel: val(path) — GENCODE's gene lines (--hla_genes), or []: the ClinVar neighbour gene check

    main:
    ch_versions    = Channel.empty()
    ch_clinvar_dir = Channel.empty()
    ch_clinvar_pass = Channel.empty()
    ch_clinvar_pass_index = Channel.empty()
    ch_clinvar_cdna = Channel.empty()
    ch_clinvar_scan = Channel.empty()
    ch_clinvar_deep = Channel.empty()
    ch_clinvar_conf = Channel.empty()
    // --tools less what an exome leaves out (Cyrius: workflows/exome.nf)
    def tools = selected_tools()

    //
    // BRANCH 1: ClinVar pathogenic screen
    // Requires both --clinvar database AND 'clinvar' in --tools
    //
    if (tools.contains('clinvar') && params.clinvar) {
        // ClinVar normalised once for every sample, from this run's files.
        CLINVAR_NORM(
            ch_clinvar.map { f -> content_id(f) },
            ch_clinvar_index.map { f -> content_id(f) },
            ch_reference.map { f -> content_id(f) },
            ch_reference_fai.map { f -> content_id(f) },
            ch_clinvar_conflicting.map { f, i -> f ? [content_id(f)[0], f, content_id(i)[0], i] : ['', [], '', []] }
        )
        ch_versions = ch_versions.mix(CLINVAR_NORM.out.versions)
        // Each sample's VCF with its gVCF, or [] without one: the always-report
        // list reads a reference block's GQ from it.
        CLINVAR_SCREEN(
            ch_clinvar_vcf
                .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
                .join(ch_gvcf.map { meta, gvcf, gidx -> [meta.id, [gvcf, gidx]] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { row -> tuple(row[1], row[2], row[3], row[4] ? row[4][0] : [], row[4] ? row[4][1] : []) },
            ch_clinvar,
            ch_clinvar_index,
            CLINVAR_NORM.out.norm,
            ch_clinvar_conflicting,
            ch_reference,
            ch_reference_fai,
            Channel.value(file("${projectDir}/assets/deep_intronic_sites.tsv", checkIfExists: true)),
            ch_genes_gtf.map { f -> f ? content_id(f) : ['', []] }
        )
        ch_clinvar_dir = CLINVAR_SCREEN.out.isec_dir
        ch_clinvar_pass = CLINVAR_SCREEN.out.pass_vcf
        ch_clinvar_pass_index = CLINVAR_SCREEN.out.pass_vcf_index
        ch_clinvar_deep = CLINVAR_SCREEN.out.deep_intronic
        ch_clinvar_conf = CLINVAR_SCREEN.out.conflicting
        ch_versions    = ch_versions.mix(CLINVAR_SCREEN.out.versions)

        // Step 06's cDNA read check: each sample's hits with its BAM, or []
        // for a sample without one, so its table says "not checked" and why.
        CLINVAR_CDNA_CHECK(
            CLINVAR_SCREEN.out.hits_tsv
                .map { meta, tsv -> [meta.id, meta, tsv] }
                .join(ch_bam.map { meta, bam, bai -> [meta.id, [bam, bai]] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { row -> tuple(row[1], row[2], row[3] ? row[3][0] : [], row[3] ? row[3][1] : []) },
            ch_gencode_exons,
            Channel.value(file("${projectDir}/assets/construct_variants.tsv", checkIfExists: true)),
            'clinvar'
        )
        ch_clinvar_cdna = CLINVAR_CDNA_CHECK.out.cdna_check
        ch_clinvar_scan = CLINVAR_CDNA_CHECK.out.cdna_scan
        ch_versions     = ch_versions.mix(CLINVAR_CDNA_CHECK.out.versions)
    }

    //
    // BRANCH 2: CYP2D6 from the BAM, after the depth check
    // pypgx: BAM-based CYP2D6/CYP2A6/GSTM1/GSTT1 + VCF-based for ~19 genes.
    // Cyrius (opt-in): the second CYP2D6 caller.
    //
    ch_depth = Channel.empty()
    if (tools.contains('pypgx') || tools.contains('cyrius')) {
        CYP2D6_DEPTH(ch_bam)
        ch_depth    = CYP2D6_DEPTH.out.regions.map { meta, q0, q1 -> [meta.id, q0, q1] }
        ch_versions = ch_versions.mix(CYP2D6_DEPTH.out.versions)
    }

    ch_pypgx_results  = Channel.empty()
    ch_pypgx_summary  = Channel.empty()
    ch_depth_check    = Channel.empty()
    ch_gene_depth_check = Channel.empty()
    if (tools.contains('pypgx')) {
        // Join BAM, VCF and the depth by sample ID so pypgx gets all per sample
        ch_bam_vcf = ch_bam
            .map { meta, bam, bai -> [meta.id, meta, bam, bai] }
            .join(ch_pgx_vcf.map { meta, vcf, idx -> [meta.id, vcf, idx] })
            .join(ch_depth)
            .map { id, meta, bam, bai, vcf, idx, q0, q1 -> tuple(meta, bam, bai, vcf, idx, q0, q1) }

        PYPGX(
            ch_bam_vcf,
            ch_reference,
            ch_reference_fai,
            ch_pypgx_bundle
        )
        ch_pypgx_results = PYPGX.out.results
        ch_pypgx_summary = PYPGX.out.summary
        ch_depth_check   = PYPGX.out.depth_check
        ch_gene_depth_check = PYPGX.out.gene_depth_check
        ch_versions      = ch_versions.mix(PYPGX.out.versions)
    }

    ch_cyrius_results = Channel.empty()
    if (tools.contains('cyrius')) {
        CYRIUS(
            ch_bam.map { meta, bam, bai -> [meta.id, meta, bam, bai] }
                .join(ch_depth)
                .map { id, meta, bam, bai, q0, q1 -> tuple(meta, bam, bai, q0, q1) },
            // A folder that is not there, or has no stamp, is not staged: the
            // task then writes a no-call. The stamp's text is an input of its
            // own, so -resume runs the task again after an install.
            ch_cyrius_install.map { dir ->
                def stamp = dir ? dir.resolve('INSTALLED') : null
                stamp?.isFile() ? tuple(stamp.text.trim(), dir) : tuple('', [])
            },
            Channel.value(file("${projectDir}/scripts/cyrius-constraints.txt", checkIfExists: true)),
            Channel.value(file("${projectDir}/scripts/lib/cyrius.sh", checkIfExists: true))
        )
        ch_cyrius_results = CYRIUS.out.cyp2d6_results.map { meta, tsv ->
            def filters = tsv.readLines().drop(1).collect { line ->
                def cols = line.split('\t', -1)
                cols.size() > 2 ? cols[2].trim() : ''
            }
            if (filters.contains('not_run_long_reads')) {
                log.warn 'Cyrius did not run (not_run_long_reads). Unsupported platform (long reads).'
            } else if (filters.contains('not_installed')) {
                log.warn 'Cyrius did not run (not_installed). Run scripts/setup.sh --cyrius for this version.'
            }
            tuple(meta, tsv)
        }
        ch_versions       = ch_versions.mix(CYRIUS.out.versions)
        // Prefer PyPGx when it produced a check for this sample.
        ch_depth_check = ch_depth_check
            .map { meta, check -> [meta.id, tuple(meta, check)] }
            .join(CYRIUS.out.depth_check.map { meta, check -> [meta.id, tuple(meta, check)] }, remainder: true)
            .map { id, pypgx_depth, cyrius_depth -> pypgx_depth ?: cyrius_depth }
    }

    //
    // BRANCH 3: the outside calls PharmCAT reads (HLA from T1K, an agreed
    // CYP2D6), for each sample with a BAM. remainder: a step that did not run
    // for the sample, or whose task failed, gives [] and the table says so.
    //
    ch_outside_calls = Channel.empty()
    ch_consensus     = Channel.empty()
    if (tools.contains('pharmcat') &&
        (tools.contains('hla_typing') || tools.contains('pypgx') || tools.contains('cyrius'))) {
        ch_consensus_in = ch_bam
            .map { meta, bam, bai -> [meta.id, meta] }
            .join(ch_hla_alleles.map    { meta, f -> [meta.id, f] }, remainder: true)
            .join(ch_pypgx_summary.map  { meta, f -> [meta.id, f] }, remainder: true)
            .join(ch_cyrius_results.map { meta, f -> [meta.id, f] }, remainder: true)
            .join(ch_depth_check.map    { meta, f -> [meta.id, f] }, remainder: true)
            .join(ch_hla_optitype.map   { meta, f -> [meta.id, f] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { row -> [row[1], row[2] ?: [], row[3] ?: [], row[4] ?: [], row[5] ?: [], row[6] ?: []] }
        PGX_CONSENSUS(ch_consensus_in)
        ch_outside_calls = PGX_CONSENSUS.out.calls
        ch_consensus     = PGX_CONSENSUS.out.consensus
        ch_versions      = ch_versions.mix(PGX_CONSENSUS.out.versions)
    }

    //
    // BRANCH 4: PharmCAT pharmacogenomics
    //
    ch_pharmcat_html = Channel.empty()
    ch_pharmcat_json = Channel.empty()
    ch_pharmcat_pair = Channel.empty()
    ch_pharmcat_source = Channel.empty()
    if (tools.contains('pharmcat')) {
        // A sample with a gVCF has its reference blocks expanded over
        // PharmCAT's regions, so a PGx position where it matches the
        // reference is a 0/0 call instead of missing; [] for the others.
        ch_pharmcat_input = ch_pgx_vcf
            .map { meta, vcf, idx -> [meta.id, meta, vcf, idx] }
            .join(ch_gvcf.map { meta, gvcf, gidx -> [meta.id, gvcf, gidx] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { row -> [row[1], row[2], row[3], row[4] ?: [], row[5] ?: []] }
        // What PharmCAT's calls come from: the gVCF in place of the VCF for a
        // sample that has one. The two headers can differ.
        ch_pharmcat_source = ch_pharmcat_input.map { meta, vcf, idx, gvcf, gidx -> [meta.id, gvcf ?: vcf] }
        PHARMCAT_PREPROCESS(ch_pharmcat_input, ch_reference, ch_reference_fai)
        // PharmCAT waits for the sample's outside calls and its chrM calls
        // (MT-RNR1), with the BAM whose depth shows MT-RNR1 was covered;
        // [] without them (no BAM without the chrM calls). The file PharmCAT's
        // calls come from comes too: its header says whether they are from an
        // array.
        PHARMCAT(
            PHARMCAT_PREPROCESS.out.preprocessed_vcf
                .map { meta, vcf -> [meta.id, meta, vcf] }
                .join(ch_outside_calls.map { meta, f -> [meta.id, f] }, remainder: true)
                .join(ch_mito_vcf.map { meta, f -> [meta.id, f] }, remainder: true)
                .join(ch_bam.map { meta, bam, bai -> [meta.id, [bam, bai]] }, remainder: true)
                .join(ch_pharmcat_source)
                .filter { row -> row[1] != null }
                .map { row ->
                    // the BAM is staged only with a chrM call set, the one case that reads it
                    def bam = (row[4] && row[5]) ? row[5] : [[], []]
                    // row[6]: the gVCF or VCF whose header marks array input
                    [row[1], row[2], row[3] ?: [], row[4] ?: [], bam[0], bam[1], row[6]]
                }
        )
        ch_pharmcat_html = PHARMCAT.out.html_report
        ch_pharmcat_json = PHARMCAT.out.json_report
        ch_pharmcat_pair = PHARMCAT.out.pair_proof
        ch_versions = ch_versions.mix(PHARMCAT_PREPROCESS.out.versions, PHARMCAT.out.versions)
    }

    //
    // BRANCH 5: CPIC drug-gene recommendation lookup
    // Reads PharmCAT JSON output for actionable prescribing guidance. With
    // pypgx, its summary joins by sample, so the report can say when pypgx
    // called a gene PharmCAT could not; with PGX_CONSENSUS, its table says
    // which calls came from other tools and which were held back. With the
    // ClinVar screen, its hits VCF says whether a disease gene of
    // assets/pgx_contraindications.tsv carries a pathogenic variant. An
    // exome does not run PYPGX and passes the VCF instead: the CYP2C19 marker
    // pypgx holds a result with needs no copy number. It does so whatever
    // --tools says, since run-all.sh leaves pypgx out of an exome's --tools.
    //
    ch_cpic_recommendations = Channel.empty()
    ch_cpic_phenotypes      = Channel.empty()
    ch_cpic_proof           = Channel.empty()
    ch_cpic_comparison      = Channel.empty()
    if (tools.contains('cpic') && tools.contains('pharmcat')) {
        ch_marker_vcf = params.model_type == 'WES' ? ch_pgx_vcf : Channel.empty()
        // remainder: a sample whose PYPGX or PGX_CONSENSUS task failed still
        // gets its CPIC report
        ch_cpic_input = ch_pharmcat_json
            .map { meta, json -> [meta.id, meta, json] }
            .join(ch_pypgx_summary.map { meta, tsv -> [meta.id, tsv] }, remainder: true)
            .join(ch_consensus.map { meta, tsv -> [meta.id, tsv] }, remainder: true)
            .join(ch_clinvar_dir.map { meta, dir -> [meta.id, dir] }, remainder: true)
            .join(ch_marker_vcf.map { meta, vcf, idx -> [meta.id, [vcf, idx]] }, remainder: true)
            .join(ch_pharmcat_source, remainder: true)
            .filter { row -> row[1] != null && row[2] != null }
            .map { row -> tuple(row[1], row[2], row[3] ?: [], row[4] ?: [], row[5] ?: [], row[6] ?: [[], []], row[7] ?: []) }
            // The medication list is one person's (main.nf requires
            // --medications_sample with more than one sample): only that
            // sample's task stages it, every other sample gets []
            .combine(ch_medications.map { meds -> [meds] })
            .map { meta, json, pypgx, cons, hits, marker, source, meds ->
                def mine = meds && (!params.medications_sample || meta.id == params.medications_sample)
                tuple(meta, json, pypgx, cons, hits, mine ? meds : [], marker[0], marker[1], source)
            }
        CPIC_LOOKUP(ch_cpic_input, ch_inhibitors, ch_contraindications)
        ch_cpic_recommendations = CPIC_LOOKUP.out.recommendations
        ch_cpic_phenotypes      = CPIC_LOOKUP.out.phenotypes
        ch_cpic_proof           = CPIC_LOOKUP.out.proof
        // Only with a readable pypgx summary (the output is optional)
        ch_cpic_comparison      = CPIC_LOOKUP.out.comparison
        ch_versions             = ch_versions.mix(CPIC_LOOKUP.out.versions)
    }

    emit:
    clinvar_dir          = ch_clinvar_dir
    clinvar_pass         = ch_clinvar_pass
    clinvar_pass_index   = ch_clinvar_pass_index
    clinvar_cdna         = ch_clinvar_cdna        // [meta, <id>_clinvar_cdna_check.tsv]
    clinvar_cdna_scan    = ch_clinvar_scan        // [meta, <id>_clinvar_cdna_scan.tsv]
    clinvar_deep_intronic = ch_clinvar_deep       // [meta, <id>_clinvar_deep_intronic.tsv]
    clinvar_conflicting  = ch_clinvar_conf        // [meta, <id>_clinvar_conflicting.tsv]
    pharmcat_html        = ch_pharmcat_html
    pharmcat_json        = ch_pharmcat_json
    pharmcat_pair        = ch_pharmcat_pair
    pypgx_results        = ch_pypgx_results
    pypgx_summary        = ch_pypgx_summary
    cyrius_results       = ch_cyrius_results
    pgx_consensus        = ch_consensus
    cpic_recommendations = ch_cpic_recommendations
    cpic_phenotypes      = ch_cpic_phenotypes
    cpic_proof           = ch_cpic_proof
    cpic_comparison      = ch_cpic_comparison     // [meta, <id>_pharmcat_comparison.tsv]
    depth_check          = ch_depth_check         // [meta, <id>_cyp2d6_depth_check.tsv] (pypgx's, else Cyrius's)
    gene_depth_check     = ch_gene_depth_check    // [meta, <id>_pypgx_depth_check.tsv] (the other bam genes; pypgx only)
    versions             = ch_versions
}
