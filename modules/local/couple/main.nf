/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COUPLE_CARRIER — Carrier screen of two partners
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    For every two samples the pedigree marks as partners, og couple screen
    (the rule scripts/39-couple.sh runs too) collects each partner's
    findings in the genes of assets/carrier_genes.tsv: ClinVar pathogenic and
    likely pathogenic hits (CLINVAR_SCREEN), with the cDNA read check of
    those hits (CLINVAR_CDNA_CHECK: a flagged hit is kept, marked, and not
    modelled; without the table, or without a clear row in it, a hit keeps
    only a conditional chance that says it was not checked), Delly deletions over an exon
    of 50 bp or more (with --gencode_exons; one matching a common deletion of
    AnnotSV's benign loss set is set aside, the set read from
    --annotsv_annotations when it is there), SMN1 copy number (PARASCOPY),
    the FMR1 and FXN repeats (EXPANSION_HUNTER), and the carrier deletion
    alleles and a male partner's AZF regions from PARASCOPY's interval table,
    with CNVpytor's calls (CNVPYTOR_VCF) as their cross-check, and CYP21A2
    from depth and its pseudogene sites (PARASCOPY's <id>_cyp21a2_psv.tsv,
    short reads), and beside a two-copy SMN1 result the g.27134T>G marker
    (PARASCOPY's <id>_smn1_marker.tsv). Each partner's pedigree sex is checked
    against the sex the reads show (SAMPLE_QC's <id>_sample_qc.tsv, else
    INDEXCOV's <id>_indexcov.ped, as step 39): a partner
    whose DNA shows another sex, or no 46,XX or 46,XY, gets no X-linked
    transmission line. Partners the pedigree declares related, or whom
    somalier measures third degree or closer (FAMILY_CHECK's
    relationships.tsv, with the members.tsv of the same run), get a note: a
    shared ancestor raises the chance of a recessive condition this screen
    may not see. It writes couple_<a>_<b>.tsv and .md, published
    under the family's folder, <outdir>/<family>/ (--family_name, default family/), and one copy of the table per partner,
    <id>_couple_carrier.tsv, published under <outdir>/<id>/couple/ for that
    partner's report.

    The step outputs come as one list; each file is matched to its sample by
    its name (<id>_clinvar_hits.vcf, <id>_clinvar_cdna_check.tsv, <id>_sv.vcf.gz, <id>_eh.vcf,
    <id>_smn_copy_number.tsv, <id>_cn_intervals.tsv, <id>_cnvs.vcf.gz,
    <id>_cyp21a2_psv.tsv, <id>_smn1_marker.tsv, <id>_sample_qc.tsv,
    <id>_indexcov.ped). <id>_eh_catalog.json is no argument: og couple
    screen reads it beside <id>_eh.vcf.

    Equivalent to: scripts/39-couple.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
 * What the run log says of a couple table (couple_<a>_<b>.tsv): how many
 * genes have a partner not fully assessed and how many have unresolved
 * findings only, as counts, never a sample ID or a file name. No line when
 * there are none.
 */
def couple_warnings(table) {
    def lines = table.text.readLines()
    def head = lines ? (lines[0].split('\t', -1) as List) : []
    def result = head.indexOf('result')
    def risk = head.indexOf('offspring_risk')
    if (result < 0 || risk < 0) { return [] }
    def rows = lines.drop(1).findAll { l -> l }.collect { l -> l.split('\t', -1) }
    def gaps = rows.count { r -> risk < r.size() && r[risk].endsWith('; the other partner not fully assessed') }
    def unresolved = rows.count { r -> result < r.size() && r[result] == 'unresolved' }
    def parts = []
    if (gaps) { parts << "${couple_genes(gaps)} where the other partner was not fully assessed" }
    if (unresolved) { parts << "${couple_genes(unresolved)} with unresolved findings, not counted as a change" }
    return parts ? ["Couple carrier screen: ${parts.join(' and ')}; the couple report in the family folder lists them."] : []
}

/* "1 gene", "2 genes". */
def couple_genes(n) {
    return "${n} gene${n == 1 ? '' : 's'}"
}

process COUPLE_CARRIER {
    label 'process_single'

    publishDir "${params.outdir}", mode: params.publish_dir_mode, overwrite: true, saveAs: { fn ->
        fn == 'versions.yml' ? null :
        fn.endsWith('_couple_carrier.tsv') ? "${fn.substring(0, fn.length() - 19)}/couple/${fn}" : "${params.family_name ?: 'family'}/${fn}"
    }

    input:
    path(pedigree, stageAs: 'pedigree.tsv')  // the family's own rows (FAMILY_PREPARE's pedigree.tsv)
    val(ids)             // the family members' samplesheet ids, sorted
    val(sexes)           // each id's samplesheet sex ('' when the row gives none), in the same order
    path(outputs, stageAs: 'in/*')
    path(relationships)  // FAMILY_CHECK's relationships.tsv, or []
    path(members)        // the members.tsv of the same run (FAMILY_PREPARE), or []
    path(genes, stageAs: 'carrier_genes.tsv')
    path(exons)          // GENCODE exons BED, or [] without --gencode_exons
    path(benign_sv)      // AnnotSV's benign_Loss_SV_GRCh38.sorted.bed, or [] without --annotsv_annotations
    path(par_bed)

    output:
    path "couple_*.tsv",          emit: table
    path "couple_*.md",           emit: report
    path "*_couple_carrier.tsv",  emit: partner_tables
    path "versions.yml",          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def files = outputs instanceof List ? outputs : [outputs]
    def kinds = [clinvar: '_clinvar_hits.vcf', cdna: '_clinvar_cdna_check.tsv', delly: '_sv.vcf.gz', eh: '_eh.vcf', smn: '_smn_copy_number.tsv',
                 'cn-intervals': '_cn_intervals.tsv', cnvpytor: '_cnvs.vcf.gz', cyp21a2: '_cyp21a2_psv.tsv',
                 'smn1-marker': '_smn1_marker.tsv', 'sample-qc': '_sample_qc.tsv',
                 'sex-check': '_indexcov.ped']
    def args = files.collect { f ->
        // A staged input's name is its stage path (in/<file>): keep the file name only
        def n = f.name.tokenize('/')[-1]
        def k = kinds.find { kind, suffix -> n.endsWith(suffix) && ids.contains(n.substring(0, n.length() - suffix.length())) }
        k ? "--${k.key} ${n.substring(0, n.length() - k.value.length())}=in/${n}" : ''
    }.findAll { a -> a }.sort().join(' ')
    def sx = [ids, sexes].transpose().findAll { p -> p[1] }.collect { p -> "--declared-sex ${p[0]}=${p[1]}" }.join(' ')
    def ex = exons ? "--exons ${exons}" : ''
    def bn = benign_sv ? "--benign-sv ${benign_sv}" : ''
    // The two files are of one run: without either, the report says not measured
    def rel = relationships && members ? "--relationships ${relationships} --members ${members}" : ''
    """
    og couple screen --pedigree pedigree.tsv --genes carrier_genes.tsv --par-bed ${par_bed} \\
        ${args} ${ex} ${bn} ${sx} ${rel} --out-dir .

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    def pair = ids.take(2)
    """
    touch couple_${pair.join('_')}.tsv couple_${pair.join('_')}.md
    ${pair.collect { i -> "touch ${i}_couple_carrier.tsv" }.join('\n    ')}
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "stub" > versions.yml
    """
}
