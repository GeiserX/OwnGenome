import java.nio.file.Files
import java.nio.file.StandardCopyOption
import java.nio.file.attribute.PosixFilePermissions

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IDENTITY_ROSTER, IDENTITY_BIND, IDENTITY_COHORT — Is each input the person of its row?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    docs/design/sample-identity.md. IDENTITY_ROSTER writes the run's declared
    samples, one per line. IDENTITY_BIND binds a row's primary inputs to its
    sample with og identity (scripts/lib/identity.sh, identity_row):

    - the label rules, on each header: a BAM whose read groups name two
      samples, a VCF with no or several sample columns, and a label that is
      another row's declared name stop the run;
    - the genotype rule, with somalier and --somalier_sites: the row's
      first input sets the sample's anchor; every later input (the VCF of a
      BAM+VCF row, a new file in a later run) must be the same person, and
      a label another sample holds is settled by the genotypes. somalier
      relate runs with --unknown for a whole-genome VCF; an exome
      (--model_type WES) or chip VCF cannot be compared. Too few shared
      sites, or a pair that cannot be compared, stops the run unless
      --allow_unverified_identity is set (status inconclusive_override).
      Without --somalier_sites nothing is compared and nothing is refused
      for its genotypes: a pairing is accepted as not_checked, with a
      WARNING that says how to turn the check on.

    The record (labels, header digests and the anchor's somalier sketch, no
    genotype) goes to <outdir>/.owngenome-identity/<id>/, copied, never
    linked, in a folder only the owner can read. <id>.identity.tsv, the
    status the report shows, goes to the sample's qc folder: it names no
    label and no genotype.

    A row is bound against its own record and the records of earlier runs,
    not those of this run's other rows: rows never wait for each other.
    IDENTITY_COHORT runs once every row is bound and settles the labels
    rows of this run share (identity_cohort): two people keep the shared
    label, one person under two rows stops the run, two chips share it.
    main.nf holds every supplied BAM, VCF and gVCF back until it is done.

    identity_private, called by main.nf at launch, makes the records' folder
    owner-only before any task publishes into it, and moves the somalier
    sketches older runs published to <sample>/qc/somalier into it.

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
    def specs = [roles, il, xl].transpose().collect { r, f, x -> "'${r}=${f}=${x}'" }.join(' ')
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

process IDENTITY_COHORT {
    label 'process_single'

    input:
    path(records, stageAs: 'records/*')   // every row's record folder, named by its sample
    path(roster)
    path(sites)                           // somalier's sites, or [] for label rules only
    path(identity_lib)

    output:
    path "cohort.tsv",   emit: done
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def allow = params.allow_unverified_identity?.toString() == 'true' ? 'accept' : ''
    def sites_path = sites ? "${sites}" : ''
    """
    . ./${identity_lib}
    mkdir -p genome/.owngenome-identity
    for r in records/*; do ln -s "\$(cd "\$r" && pwd)" "genome/.owngenome-identity/\$(basename "\$r")"; done
    IDENTITY_SITES='${sites_path}' OG_IDENTITY_UNVERIFIED='${allow}' \\
        identity_cohort genome work '${roster}' > cohort.tsv

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    somalier: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    printf 'pairs\\t0\\n' > cohort.tsv
    printf '"%s":\\n    somalier: %s\\n    owngenome: stub\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" > versions.yml
    """
}

// The records' folder, <outdir>/.owngenome-identity, made owner-only before
// any task publishes into it: Nextflow's publishDir copies keep no mode, and
// the records hold each sample's somalier sketch. Older runs published those
// sketches to <sample>/qc/somalier; they move into the sample's record
// folder (docs/design/sample-identity.md, question 5).
def identity_private(root, List samples, outdir) {
    def owner = PosixFilePermissions.fromString('rwx------')
    def make = { dir ->
        Files.createDirectories(dir)
        try {
            Files.setPosixFilePermissions(dir, owner)
        } catch (UnsupportedOperationException ignored) {
            // A file system with no POSIX modes: nothing to set.
        }
    }
    make(root)
    samples.each { sample ->
        def old = outdir.resolve("${sample}/qc/somalier")
        if (!Files.isDirectory(old)) {
            return
        }
        def sketches = old.listFiles().findAll { f -> f.name.endsWith('.somalier') }
        if (!sketches) {
            return
        }
        def keep = root.resolve("${sample}/qc-somalier")
        make(root.resolve("${sample}"))
        make(keep)
        sketches.each { f ->
            Files.move(f, keep.resolve(f.name), StandardCopyOption.REPLACE_EXISTING)
        }
        log.info "Sample '${sample}': moved ${sketches.size()} somalier sketch file(s) from qc/somalier " +
                 "into the private .owngenome-identity folder"
    }
}
