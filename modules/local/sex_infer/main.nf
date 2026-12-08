/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SEX_INFER — The sex of a VCF-only row, from its own calls
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    A row that starts from a VCF alone has no BAM for INDEXCOV or somalier,
    and its sex is optional. og qc infer-sex (rust/, bin/og on the task PATH)
    applies somalier's chrX rule, the one step 33 applies, to the VCF's calls
    on chrX's single-copy part, and checks it against the calls on chrY's
    single-copy part. main.nf then gives the row the declared sex, else the
    inferred one, else none ("sex unknown: not given and not inferable from
    the data"); a declared sex the genome contradicts is kept, with a
    warning. <id>_sex.tsv, in the sample's qc folder, holds the evidence the
    reports show.

    Equivalent to: og qc infer-sex (run-all.sh starts main.nf, which runs it)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SEX_INFER {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_dir_mode,
        saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${meta.id}_sex.tsv"), emit: table
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    og qc infer-sex --vcf ${vcf} --declared-sex "${meta.sex ?: ''}" --out ${meta.id}_sex.tsv

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    // The stub reads nothing: the declared sex, else unknown.
    def sex = meta.sex ?: ''
    def from = sex ? 'declared' : 'unknown'
    def note = sex ? "${sex} as declared; stub run" : 'sex unknown: not given and not inferable from the data (stub run)'
    """
    printf 'key\\tvalue\\ndeclared_sex\\t%s\\ninferred_sex\\tunknown\\nsex\\t%s\\nsex_from\\t%s\\nsex_check\\tnot_checked\\nsex_note\\t%s\\n' \\
        '${sex}' '${sex}' '${from}' '${note}' > ${meta.id}_sex.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

// The row's meta after SEX_INFER: its sex is the table's `sex` (the
// declared one, else the inferred one, else none), and declared_sex the sex
// the samplesheet gave (empty for none), so HTML_REPORT never shows an
// inferred sex as declared. Logs what the table says.
def sex_from_table(meta, table) {
    def rows = [:]
    table.readLines().drop(1).each { line ->
        def kv = line.split('\t', 2)
        rows[kv[0]] = kv.size() > 1 ? kv[1] : ''
    }
    def sex = rows.sex in ['male', 'female'] ? rows.sex : null
    def note = rows.sex_note ?: ''
    if (rows.sex_check == 'mismatch') {
        log.warn "Sample '${meta.id}': ${note}."
    } else if (rows.sex_from == 'unknown') {
        log.warn "Sample '${meta.id}': ${note}."
    } else {
        log.info "Sample '${meta.id}': sex ${note}."
    }
    [id: meta.id, sex: sex, declared_sex: rows.declared_sex ?: '']
}
