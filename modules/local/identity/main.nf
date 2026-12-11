/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IDENTITY_ROSTER, IDENTITY_BIND — Is each input the person of its row?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    docs/design/sample-identity.md. IDENTITY_ROSTER writes the run's declared
    samples, one per line. IDENTITY_BIND binds a row's primary inputs to its
    sample with og identity (scripts/lib/identity.sh, identity_row):

    - the label rules, on each header: a BAM whose read groups name two
      samples, a VCF with no or several sample columns, and a label that is
      another row's declared name stop the run;
    - the genotype rule, with somalier: the row's first input sets the
      sample's anchor; every later input (the VCF of a BAM+VCF row, a new
      file in a later run) must be the same person, and a label another
      sample holds is settled by the genotypes. somalier relate never runs
      with --unknown, so a VCF that lists only its variant calls is
      compared at the sites both inputs called; one under 1,000 such sites
      is kept as not checked with a WARNING. A chip VCF cannot be compared.
      --model_type WES changes nothing here: coverage comes from the bytes.
      Too few shared sites between a gVCF, BAM or CRAM and the anchor, or a
      pair that cannot be compared, stops the run unless
      --allow_unverified_identity is set.

    The record (labels, header digests and the anchor's somalier sketch, no
    genotype) goes to <outdir>/.owngenome-identity/<id>/, copied, never
    linked, in a folder only the owner can read. <id>.identity.tsv, the
    status the report shows, goes to the sample's qc folder: it names no
    label and no genotype.

    Equivalent to: scripts/lib/identity.sh in the step scripts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process IDENTITY_ROSTER {
    label 'process_single'

    input:
    val(ids)

    output:
    path "roster.txt",   emit: roster
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def names = (ids instanceof List ? ids : [ids]).collect { "'${it}'" }.join(' ')
    """
    printf '%s\\n' ${names} > roster.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    : > roster.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process IDENTITY_BIND {
    tag "$meta.id"
    label 'process_low'

    // Copied: a link into the work folder would leave the record there.
    publishDir "${params.outdir}/.owngenome-identity", mode: 'copy',
        saveAs: { f -> f in ["rec/${meta.id}".toString(), meta.id] ? meta.id : null }
    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_dir_mode,
        pattern: "*.identity.tsv"

    input:
    // roles: bam, cram, vcf or gvcf, one per input, the anchor first
    tuple val(meta), val(roles), path(inputs, stageAs: 'in?/*'), path(indexes, stageAs: 'ix?/*')
    path(roster)
    path(prior, stageAs: 'prior')   // the run's .owngenome-identity folder, or an empty one
    path(sites)                     // somalier's sites, or [] for label rules only
    path(reference)
    path(reference_fai)
    path(identity_lib)

    output:
    tuple val(meta), path("${meta.id}.identity.tsv"), emit: binding
    path "rec/${meta.id}",                            emit: record
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def il = inputs instanceof List ? inputs : [inputs]
    def xl = indexes instanceof List ? indexes : [indexes]
    // Each input as three words, role, file and index: the file and the
    // index by the folder each is staged in (in1/*, ix1/*), so no file name
    // is written into the script or parsed.
    def staged = { p -> "${p}".tokenize('/')[0] + '/*' }
    def specs = [roles, il, xl].transpose().collect { r, f, x -> "${r} ${staged(f)} ${staged(x)}" }.join(' ')
    def allow = params.allow_unverified_identity?.toString() == 'true' ? 'accept' : ''
    def sites_path = sites ? "${sites}" : ''
    def assay = params.model_type == 'WES' ? 'exome' : 'wgs'
    """
    . ./${identity_lib}
    IDENTITY_SITES='${sites_path}' IDENTITY_REF='${reference}' IDENTITY_RUN='${workflow.runName}' \\
        IDENTITY_ASSAY='${assay}' OG_IDENTITY_UNVERIFIED='${allow}' \\
        identity_row '${meta.id}' genome work '${roster}' prior '${meta.id}.identity.tsv' ${specs}
    mkdir -m 700 rec
    cp -R 'genome/.owngenome-identity/${meta.id}' 'rec/${meta.id}'
    chmod 700 'rec/${meta.id}'

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    somalier: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    mkdir -p 'rec/${meta.id}'
    printf 'key\\tvalue\\nsample\\t%s\\nidentity\\tnot_checked\\ninputs\\t0\\nnote\\tNOT CHECKED: a stub run\\n' '${meta.id}' > '${meta.id}.identity.tsv'
    printf '"%s":\\n    somalier: %s\\n    owngenome: stub\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" > versions.yml
    """
}
