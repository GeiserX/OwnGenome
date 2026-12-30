/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FAMILY — Related samples together (opt-in: --pedigree)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    main.nf runs this workflow only when --pedigree names two or more
    samples of the samplesheet; a run without it is untouched. Every member
    needs a gVCF: the one DEEPVARIANT writes, or the samplesheet's gvcf
    column.

      FAMILY_PREPARE  check the pedigree and each gVCF's sample name, pick
                      the family of a families file, write family_plan.tsv
      GLNEXUS         joint call of the gVCFs with the selected DeepVariant preset
      GLNEXUS_VCF     the joint VCF, family.vcf.gz
      FAMILY_RELATE   somalier extract on each gVCF, relate over the family
      FAMILY_CHECK    declared against measured relatedness, and the sex the
                      reads show against the pedigree's; publishes both
                      tables, also when a pair or a member disagrees
      FAMILY_CHECK_VERDICT  the same check again: stops the run on a pair or
                      a member that disagrees (a sample swap)
      WHATSHAP_PED    phase the children of complete trios by inheritance
      FAMILY_REPORT   allele origin per child, de novo candidates (both
                      parents sequenced), compound heterozygotes, the
                      chromosome map of each child, the report
      FAMILY_IBD_*    the DNA each pair shares by descent (Beagle against
                      step 26b's panel, then hap-ibd): only with
                      --ancestry_fine_panel
      COUPLE_CARRIER  the carrier screen of two partners (step 39): only
                      when the pedigree marks two members as partners and
                      main.nf hands their ClinVar hits over

    Everything is published under <outdir>/<family>/ (--family_name, default
    family/), and each partner's copy of the couple table under
    <outdir>/<id>/couple/. With a families file (a leading family column)
    FAMILY_PREPARE writes the family's own rows as pedigree.tsv, which the
    steps after it read, and family_plan.tsv says which analyses run. docs/multi-sample.md
    describes the pedigree, the outputs and the limits; docs/39-couple.md the
    couple screen.

    Equivalent to: scripts/38-family.sh and scripts/39-couple.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FAMILY_PREPARE; GLNEXUS; GLNEXUS_VCF } from '../modules/local/glnexus/main'
include { FAMILY_SOMALIER_GVCF; FAMILY_RELATE; FAMILY_CHECK } from '../modules/local/somalier/main'
include { FAMILY_CHECK as FAMILY_CHECK_VERDICT } from '../modules/local/somalier/main'
include { WHATSHAP_PED; FAMILY_REPORT         } from '../modules/local/whatshap_ped/main'
include { COUPLE_CARRIER; couple_warnings     } from '../modules/local/couple/main'
include { FAMILY_IBD_SITES; FAMILY_IBD_PHASE; FAMILY_IBD_SEGMENTS; FAMILY_IBD_REPORT } from '../modules/local/ibd/main'

workflow FAMILY {

    take:
    ch_gvcf           // channel: [meta, g.vcf.gz, index] of each member
    ch_candidates     // channel: [meta, clinical.vcf.gz] of the members clinical_filter ran for
    ch_pedigree       // channel: val(path) — the --pedigree file (a pedigree, or a families file)
    ch_clinvar_ids    // channel: val(list) — the partners whose ClinVar hits this run hands over, for family_plan.tsv
    ch_sites          // channel: val(path) — somalier's sites VCF
    ch_reference      // channel: val(path) — reference FASTA
    ch_reference_fai  // channel: val(path) — reference .fai
    ch_par_bed        // channel: val(path) — assets/par_grch38.bed
    ch_couple_outputs // channel: path — the partners' ClinVar hits, Delly VCF, ExpansionHunter VCF and catalog, SMN1
                      //   table and marker, step 35's interval table, CNVpytor VCF, step 33's sample QC table and step 16's indexcov .ped, named <id>_*; empty when the
                      //   pedigree marks no partners
    ch_carrier_genes  // channel: val(path) — assets/carrier_genes.tsv
    ch_exons          // channel: val(path) — GENCODE exons BED (--gencode_exons), or []
    ch_ibd_panel      // channel: val(path) — step 26b's panel folder (--ancestry_fine_panel); empty without it,
                      //   and then no shared-segment task runs
    ch_glnexus_preset // channel: val(string) — the preset for the family joint call

    main:
    // One list of the members, sorted by id, so every task sees them in
    // the same order and a rerun hits the cache
    ch_members = ch_gvcf.toSortedList { a, b -> a[0].id <=> b[0].id }
    ch_ids     = ch_members.map { rows -> rows.collect { r -> r[0].id } }
    ch_sexes   = ch_members.map { rows -> rows.collect { r -> r[0].sex ?: '' } }
    ch_files   = ch_members.map { rows -> rows.collect { r -> r[1] } }
    ch_indexes = ch_members.map { rows -> rows.collect { r -> r[2] } }

    // What an earlier run published is set aside before any task starts, so a
    // run that ends early leaves none of it as its own: a refused check stops
    // the run before GLNEXUS_VCF writes this run's family.vcf.gz. Every task
    // publishes this run's files again, cached or not. The couple screen stays:
    // it reads each partner's own calls.
    def folder   = file("${params.outdir}/${params.family_name ?: 'family'}")
    def results  = ~/(relationships|sex_check|de_novo|compound_het|trio_sites|ibd_pairs)\.tsv|(family|ibd)_report\.md|family\.(phased\.)?vcf\.gz(\.tbi)?|.+_inheritance\.tsv\.gz|.+_segments\.(tsv|svg)|.+_dnapainter\.csv/
    def earlier  = folder.exists() && !workflow.preview ? folder.listFiles().findAll { f -> f.name ==~ results } : []
    def previous = folder.resolve('previous')
    if (earlier) {
        // A new folder for each run, <UTC time> as in scripts/lib/common.sh: moveTo replaces a file of the same
        // name, and what is in previous/ can be a file the user edited or put there. mkdir makes no folder twice.
        previous.mkdirs()
        def stamp = java.time.Instant.now().toString().replaceAll(/[-:]|\.\d+/, '')
        def aside = (1..99).collect { n -> previous.resolve(n == 1 ? stamp : "${stamp}-${n}".toString()) }.find { d -> d.mkdir() }
        if (!aside) {
            error "Cannot make a folder in ${previous} for the results of an earlier run"
        }
        earlier.each { f -> f.moveTo(aside.resolve(f.name)) }
    }

    FAMILY_PREPARE(ch_pedigree, ch_ids, ch_sexes, ch_files, ch_clinvar_ids)
    // The family's own rows (one family of a families file), for the steps after
    ch_family_ped = FAMILY_PREPARE.out.pedigree
    // What only waits gets a value, not the file: members.tsv and the check's
    // tables name the run, and a new id would run the joint call again
    ch_prepared = FAMILY_PREPARE.out.members.map { true }
    GLNEXUS(ch_ids, ch_files, ch_prepared, ch_glnexus_preset)
    GLNEXUS_VCF(GLNEXUS.out.bcf)
    // somalier reads each member's gVCF without the records that would give
    // it reads of another ALT, in the same sorted order as ch_ids
    FAMILY_SOMALIER_GVCF(
        ch_gvcf,
        ch_sites,
        Channel.value(file("${projectDir}/scripts/lib/somalier-gvcf-sites.awk", checkIfExists: true))
    )
    ch_site_members = FAMILY_SOMALIER_GVCF.out.gvcf.toSortedList { a, b -> a[0].id <=> b[0].id }
    FAMILY_RELATE(
        ch_site_members.map { rows -> rows.collect { r -> r[0].id } },
        ch_site_members.map { rows -> rows.collect { r -> r[1] } },
        ch_site_members.map { rows -> rows.collect { r -> r[2] } },
        ch_sites, ch_reference, ch_reference_fai, FAMILY_PREPARE.out.ped
    )
    FAMILY_CHECK(FAMILY_PREPARE.out.members, FAMILY_RELATE.out.pairs, FAMILY_RELATE.out.samples, false)
    // It starts after FAMILY_CHECK has passed, so the tables of this run are
    // published before it can stop the run. All that follows reads its table.
    ch_verdict_members = FAMILY_PREPARE.out.members.combine(FAMILY_CHECK.out.relationships).map { members, _rel -> members }.first()
    FAMILY_CHECK_VERDICT(ch_verdict_members, FAMILY_RELATE.out.pairs, FAMILY_RELATE.out.samples, true)
    ch_checked = FAMILY_CHECK_VERDICT.out.relationships.map { true }
    WHATSHAP_PED(GLNEXUS_VCF.out.vcf, FAMILY_PREPARE.out.trios, ch_checked)

    ch_cands   = ch_candidates.toSortedList { a, b -> a[0].id <=> b[0].id }
    ch_phased  = WHATSHAP_PED.out.vcf.map { vcf, tbi -> vcf }.ifEmpty([])
    FAMILY_REPORT(
        FAMILY_PREPARE.out.members,
        FAMILY_CHECK_VERDICT.out.relationships,
        GLNEXUS_VCF.out.vcf,
        ch_phased,
        ch_cands.map { rows -> rows.collect { r -> r[0].id } },
        ch_cands.map { rows -> rows.collect { r -> r[1] } },
        ch_par_bed
    )

    // The shared segments: the joint call phased against the panel, then
    // hap-ibd, after the relationship check has passed.
    FAMILY_IBD_SITES(GLNEXUS_VCF.out.vcf, ch_ibd_panel, ch_checked)
    FAMILY_IBD_PHASE(FAMILY_IBD_SITES.out.sites, ch_ibd_panel)
    FAMILY_IBD_SEGMENTS(FAMILY_IBD_PHASE.out.phased, FAMILY_IBD_SITES.out.sites, ch_ibd_panel)
    FAMILY_IBD_REPORT(ch_family_ped, FAMILY_PREPARE.out.members, FAMILY_IBD_SITES.out.sites, FAMILY_IBD_PHASE.out.phased,
                      FAMILY_IBD_SEGMENTS.out.segments, ch_ibd_panel)

    // The couple screen reads each partner's own step outputs, not the joint
    // call: one task for every couple of the pedigree, once those are all
    // there. No output (no partners) means no task. It waits for the
    // relationship check too: after a refusal the samples may be swapped.
    // Common deletions: AnnotSV's benign loss set (with gnomAD-SV's common
    // deletions, setup.sh --annotsv-data), when --annotsv_annotations holds it.
    def benign = params.annotsv_annotations ?
        file("${params.annotsv_annotations}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed") : null
    COUPLE_CARRIER(
        ch_family_ped.combine(ch_checked).map { ped, _checked -> ped },
        ch_ids, ch_sexes, ch_couple_outputs.collect(sort: true),
        FAMILY_CHECK_VERDICT.out.relationships.combine(FAMILY_CHECK_VERDICT.out.sex_check), FAMILY_PREPARE.out.members,
        ch_carrier_genes, ch_exons, Channel.value(benign && benign.exists() ? benign : []), ch_par_bed
    )
    // The task's own output stays in its task log: the run log gets each
    // couple's unresolved genes and partner gaps, as counts (no sample ID).
    COUPLE_CARRIER.out.table.flatten().subscribe { t -> couple_warnings(t).each { w -> log.warn w } }

    ch_versions = Channel.empty().mix(
        FAMILY_PREPARE.out.versions, GLNEXUS.out.versions, GLNEXUS_VCF.out.versions,
        FAMILY_SOMALIER_GVCF.out.versions, FAMILY_RELATE.out.versions, FAMILY_CHECK.out.versions,
        FAMILY_CHECK_VERDICT.out.versions, WHATSHAP_PED.out.versions,
        FAMILY_REPORT.out.versions, COUPLE_CARRIER.out.versions,
        FAMILY_IBD_SITES.out.versions, FAMILY_IBD_PHASE.out.versions, FAMILY_IBD_SEGMENTS.out.versions,
        FAMILY_IBD_REPORT.out.versions
    )

    emit:
    vcf           = GLNEXUS_VCF.out.vcf              // [family.vcf.gz, tbi]
    pedigree      = FAMILY_PREPARE.out.pedigree      // pedigree.tsv: the family's own rows
    relationships = FAMILY_CHECK_VERDICT.out.relationships // relationships.tsv
    report        = FAMILY_REPORT.out.report         // family_report.md
    couple_tables = COUPLE_CARRIER.out.partner_tables  // <id>_couple_carrier.tsv of each partner (a list per task)
    versions      = ch_versions
}
