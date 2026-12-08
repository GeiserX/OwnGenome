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

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SEX_FROM_COVERAGE — The sex of a row DeepVariant calls, when none is given
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    A FASTQ or BAM row with no sex: og qc infer-sex calls the sex from the
    chrX and chrY copy numbers goleft indexcov reads from the BAM index
    (INDEXCOV, step 16), before DeepVariant sees the BAM. Male is chrX 1 and
    chrY 1, female chrX 2 and chrY 0, each within 0.3; anything else (45,X,
    47,XXY, a mosaic, a missing number) is unknown, and so is a BAM that is
    not a whole genome (too few autosome bins with reads: a slice; or
    coverage not even across them: a panel, an exome run as WGS). goleft's own
    sex column is not used: it rounds CNchrX and ignores chrY. workflows/upstream.nf then
    gives the row that sex, or none ("sex unknown: not given and not
    inferable from the data": DeepVariant calls chrX and chrY diploid, and
    the steps that need the sex are skipped). An exome has no indexcov: its
    table says why the sex stays unknown. <id>_sex.tsv, in the sample's qc
    folder, holds the evidence the reports show.

    Equivalent to: og qc infer-sex --indexcov (run-all.sh starts main.nf)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SEX_FROM_COVERAGE {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_dir_mode,
        saveAs: { f -> f == 'versions.yml' ? null : f }

    input:
    tuple val(meta), path(ped)   // goleft indexcov's indexcov-indexcov.ped, or [] for an exome

    output:
    tuple val(meta), path("${meta.id}_sex.tsv"), emit: table
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def from = ped ? "--indexcov ${ped}" :
        "--unknown-because 'an exome: indexcov does not read one, and DeepVariant does not wait for somalier'"
    """
    og qc infer-sex ${from} --declared-sex "${meta.sex ?: ''}" --out ${meta.id}_sex.tsv

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    // The stub reads INDEXCOV's stub .ped: chrX 1 and chrY 1 is male, chrX 2
    // and chrY 0 female, anything else unknown (none for an exome).
    def evidence = ped ? 'bam_index' : 'none'
    """
    s=unknown
    if [ -n "${ped}" ]; then
        s=\$(awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i; next }
            { x = \$c["CNchrX"]; y = \$c["CNchrY"] }
            END { print (x == "1.00" && y == "1.00") ? "male" : (x == "2.00" && y == "0.00") ? "female" : "unknown" }' ${ped})
    fi
    case "\$s" in male|female) used=\$s from=inferred note="\$s, inferred from the genome because none was given (stub run)" ;;
        *) s=unknown used= from=unknown note='sex unknown: not given and not inferable from the data (stub run)' ;; esac
    printf 'key\\tvalue\\ndeclared_sex\\t\\ninferred_sex\\t%s\\nsex\\t%s\\nsex_from\\t%s\\nsex_check\\tnot_checked\\nsex_evidence\\t%s\\nsex_note\\t%s\\n' \\
        "\$s" "\$used" "\$from" '${evidence}' "\$note" > ${meta.id}_sex.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

// The row's meta after SEX_INFER or SEX_FROM_COVERAGE: its sex is the table's `sex` (the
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

// A row with no sex given whose sex is not settled yet: a FASTQ or BAM row
// DeepVariant calls. A VCF row with no sex given has had it settled from its
// VCF by SEX_INFER, which gives its meta a declared_sex key.
def unsexed(meta) {
    !meta.sex && !meta.containsKey('declared_sex')
}

// How a log line names the sex a row carries: "declared male", "male,
// inferred (none declared)" or "none".
def sex_said(meta) {
    if (meta.containsKey('declared_sex') && !meta.declared_sex) {
        return meta.sex ? "${meta.sex}, inferred (none declared)" : 'none'
    }
    meta.sex ? "declared ${meta.sex}" : 'none'
}
