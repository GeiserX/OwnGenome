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
      relate never runs with --unknown, so a VCF that lists only its
      variant calls is compared at the sites both inputs called; one under
      1,000 such sites is kept as not_checked with a WARNING. A chip VCF
      cannot be compared. --model_type WES changes nothing here: coverage
      comes from the bytes. Too few shared sites between a gVCF, BAM or
      CRAM and the anchor, or a pair that cannot be compared, stops the run
      unless --allow_unverified_identity is set (status
      inconclusive_override). Without --somalier_sites nothing is compared
      and nothing is refused for its genotypes: a pairing is accepted as
      not_checked, with a WARNING that says how to turn the check on.

    The record (labels, header and content digests and the anchor's
    somalier sketch, no genotype) and <id>.identity.tsv, the status the
    report shows (no label and no genotype), are published by
    IDENTITY_COHORT once it accepts the run's rows: the record to
    <outdir>/.owngenome-identity/<id>/, copied, never linked, in a folder
    only the owner can read, and the status to the sample's qc folder. A
    refused run leaves no new record behind.

    A row is bound against its own record and the records of earlier runs,
    not those of this run's other rows: rows never wait for each other.
    IDENTITY_COHORT runs once every row is bound and settles the labels
    rows of this run share (identity_cohort): two people keep the shared
    label, one person under two rows stops the run, two chips share it.
    It relates every other pair of sketched anchors too: one person's
    genotypes under two rows with different labels stop the run as well,
    unless the run has --allow_unverified_identity (identical twins).
    Each row reads the labels of the inputs this try staged: an input an
    earlier try bound and this one left out pairs the row with no one.
    A pair it keeps under --allow_unverified_identity, or keeps with no
    comparison, marks both samples' status files inconclusive_override or
    not_checked, so the report, the run log and every export read the
    caveat as a row's own would. main.nf holds
    every supplied BAM, VCF and gVCF back until it is done.

    identity_private, called by main.nf at launch, makes the records' folder
    owner-only before any task publishes into it, and moves the somalier
    sketches older runs published to <sample>/qc/somalier into it.

    Equivalent to: scripts/lib/identity.sh in the step scripts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process IDENTITY_ROSTER {
    label 'process_single'

    input:
    env('OG_ROSTER')   // the samples, space-separated, so no name is in the script

    output:
    path "roster.txt",   emit: roster
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Sample names hold only letters, digits, '.', '_' and '-' (intake),
    // so the unquoted list splits into one name per word.
    """
    printf '%s\\n' \$OG_ROSTER > roster.txt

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
    // The row, never the sample: Nextflow prints the tag in the run log.
    tag "row ${row}"
    label 'process_low'

    // Nothing is published here: IDENTITY_COHORT publishes the record and
    // the status once it accepts the run's rows.

    input:
    // The sample reaches the task as OG_SAMPLE, in its environment, so the
    // command Nextflow prints when a task fails does not name it.
    // roles: bam, cram, vcf or gvcf, one per input, the anchor first;
    // bam:cram for the BAM CRAM_TO_BAM wrote, so a message names column cram.
    // kinds: per input, its extension and its index's (['vcf.gz', 'tbi']).
    // Each input, index and intake receipt is staged under a fixed name.
    tuple val(meta), val(row), env('OG_SAMPLE'), val(roles), val(kinds),
          path(inputs, stageAs: 'in?/in'), path(indexes, stageAs: 'ix?/in.idx'), path(receipts, stageAs: 'rc?/in.receipt')
    path(roster)
    path(prior, stageAs: 'prior')   // the run's .owngenome-identity folder, or an empty one
    path(sites)                     // somalier's sites, or [] for label rules only
    path(reference)
    path(reference_fai)
    path(identity_lib)

    output:
    tuple val(meta), path("*.identity.tsv"), emit: binding
    path "rec/*",                            emit: record
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Each input is checked against its intake receipt, then linked under
    // the extensions htslib reads (n1.vcf.gz, n1.vcf.gz.tbi); identity_row
    // gets role, file and index by those links. No file name is written
    // into the script.
    def links = identity_links(row, roles, kinds)
    def specs = identity_specs(roles, kinds)
    def allow = params.allow_unverified_identity?.toString() == 'true' ? 'accept' : ''
    def sites_path = sites ? "${sites}" : ''
    def assay = params.model_type == 'WES' ? 'exome' : 'wgs'
    """
    ${links}
    . ./${identity_lib}
    IDENTITY_SITES='${sites_path}' IDENTITY_REF='${reference}' IDENTITY_RUN='${workflow.runName}' \\
        IDENTITY_ASSAY='${assay}' OG_IDENTITY_UNVERIFIED='${allow}' \\
        identity_row "\$OG_SAMPLE" genome work '${roster}' prior "\$OG_SAMPLE.identity.tsv" ${specs}
    mkdir -m 700 rec
    cp -R "genome/.owngenome-identity/\$OG_SAMPLE" "rec/\$OG_SAMPLE"
    chmod 700 "rec/\$OG_SAMPLE"

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    somalier: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    // roles: the roles the row was bound with, for the stub run's checks.
    def links = identity_links(row, roles, kinds)
    """
    ${links}
    mkdir -p "rec/\$OG_SAMPLE"
    printf 'key\\tvalue\\nsample\\t%s\\nidentity\\tnot_checked\\ninputs\\t0\\nnote\\tNOT CHECKED: a stub run\\nroles\\t%s\\n' "\$OG_SAMPLE" '${roles.join(' ')}' > "\$OG_SAMPLE.identity.tsv"
    printf '"%s":\\n    somalier: %s\\n    owngenome: stub\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" > versions.yml
    """
}

process IDENTITY_COHORT {
    label 'process_single'

    // Only once the cohort accepts the rows: a refused run publishes no
    // record, so a retry is checked again rather than reusing its anchors.
    // Each sample's final status, under its own qc folder. Both copies
    // overwrite what an earlier attempt published: a resumed run must show
    // this run's status and record, never an older one.
    publishDir "${params.outdir}", mode: params.publish_dir_mode, overwrite: true,
        saveAs: { f ->
            def n = f.tokenize('/')[-1]
            n.endsWith('.identity.tsv') ? "${n - ~/\.identity\.tsv$/}/qc/${n}" : null
        }
    // Each record, copied: a link into the work folder would leave it there.
    publishDir "${params.outdir}/.owngenome-identity", mode: 'copy', overwrite: true,
        saveAs: { f ->
            // keep/<id>, the one output that is a record folder.
            def n = f.tokenize('/')[-1]
            def other = n in ['cohort.tsv', 'versions.yml'] || n.endsWith('.identity.tsv')
            (f.startsWith('keep/') || f == n) && !other ? n : null
        }

    input:
    path(records, stageAs: 'records/*')   // every row's record folder, named by its sample
    path(statuses, stageAs: 'bound/*')    // every row's <id>.identity.tsv, as IDENTITY_BIND wrote it
    path(roster)
    path(sites)                           // somalier's sites, or [] for label rules only
    path(identity_lib)

    output:
    path "cohort.tsv",              emit: done
    path "status/*.identity.tsv",   emit: status
    path "keep/*",                  emit: records
    path "versions.yml",            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def allow = params.allow_unverified_identity?.toString() == 'true' ? 'accept' : ''
    def sites_path = sites ? "${sites}" : ''
    """
    . ./${identity_lib}
    mkdir -p genome/.owngenome-identity status
    mkdir -m 700 keep
    # Copies of the records, to publish once accepted; the cohort reads them.
    for r in records/*; do
        [ -e "\$r" ] || continue
        cp -RL "\$r" "keep/\$(basename "\$r")"
        chmod 700 "keep/\$(basename "\$r")"
        ln -s "\$PWD/keep/\$(basename "\$r")" "genome/.owngenome-identity/\$(basename "\$r")"
    done
    # Copies: a caveat rewrites them, never IDENTITY_BIND's own files.
    for f in bound/*.identity.tsv; do [ -e "\$f" ] || continue; cp -L "\$f" status/; done
    IDENTITY_SITES='${sites_path}' OG_IDENTITY_UNVERIFIED='${allow}' \\
        identity_cohort genome work '${roster}' status > cohort.tsv

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    somalier: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    mkdir status keep
    for f in bound/*.identity.tsv; do [ -e "\$f" ] || continue; cp -L "\$f" status/; done
    for r in records/*; do [ -e "\$r" ] || continue; cp -RL "\$r" keep/; done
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
    identity_owner_dir(root)
    def moved = 0
    def rows = 0
    samples.each { sample ->
        def old = outdir.resolve("${sample}/qc/somalier")
        if (!java.nio.file.Files.isDirectory(old)) {
            return
        }
        def sketches = old.listFiles().findAll { f -> f.name.endsWith('.somalier') }
        if (!sketches) {
            return
        }
        def keep = root.resolve("${sample}/qc-somalier")
        identity_owner_dir(root.resolve("${sample}"))
        identity_owner_dir(keep)
        sketches.each { f ->
            java.nio.file.Files.move(f, keep.resolve(f.name), java.nio.file.StandardCopyOption.REPLACE_EXISTING)
        }
        moved += sketches.size()
        rows += 1
    }
    // Counts only: the log never names a sample.
    if (moved) {
        log.info "Moved ${moved} somalier sketch file(s) of ${rows} sample(s) from <sample>/qc/somalier " +
                 "into the private .owngenome-identity folder"
    }
}

// A folder only its owner can read, made with its parents.
def identity_owner_dir(dir) {
    java.nio.file.Files.createDirectories(dir)
    try {
        java.nio.file.Files.setPosixFilePermissions(dir, java.nio.file.attribute.PosixFilePermissions.fromString('rwx------'))
    } catch (UnsupportedOperationException ignored) {
        // A file system with no POSIX modes: nothing to set.
    }
}

// IDENTITY_BIND's script lines: each staged input checked against its
// intake receipt (a converted BAM keeps the CRAM column and its new BAM role), then
// linked under the extensions htslib reads.
def identity_links(row, List roles, List kinds) {
    def lines = []
    // Reject an extra or missing companion, even if all the expected
    // receipts happen to match. Count the neutral staged paths only.
    ['in*/in', 'ix*/in.idx', 'rc*/in.receipt'].each { pattern ->
        lines << "set -- ${pattern}"
        lines << "[ \$# -eq ${roles.size()} ] || { echo 'ERROR: samplesheet row ${row}: wrong number of intake files, indexes or receipts' >&2; exit 1; }"
    }
    roles.eachWithIndex { role, i ->
        def n = i + 1
        lines << "og-intake-receipt check ${row} ${role} in${n}/in ix${n}/in.idx rc${n}/in.receipt"
        lines << "ln -s in${n}/in n${n}.${kinds[i][0]}"
        lines << "ln -s ix${n}/in.idx n${n}.${kinds[i][0]}.${kinds[i][1]}"
    }
    return lines.join('\n    ')
}

// identity_row's input specs: role, file and index of each input, by the
// links identity_links makes.
def identity_specs(List roles, List kinds) {
    def specs = []
    roles.eachWithIndex { role, i ->
        def n = i + 1
        specs << "${role} n${n}.${kinds[i][0]} n${n}.${kinds[i][0]}.${kinds[i][1]}"
    }
    return specs.join(' ')
}

// An input's kind for identity_links: the extension it is linked under
// and its index's ('bam' and 'bai', 'vcf.gz' and 'tbi' or 'csi').
def identity_kind(String role, index) {
    def ext = role.startsWith('bam') ? 'bam' : (role == 'cram' ? 'cram' : 'vcf.gz')
    def ix = index.name.endsWith('.csi') ? 'csi' : (ext == 'bam' ? 'bai' : (ext == 'cram' ? 'crai' : 'tbi'))
    return [ext, ix]
}
