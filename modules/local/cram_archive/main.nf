/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CRAM_ARCHIVE, CRAM_TO_BAM — Alignments as CRAM, about half the size of a BAM
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CRAM_ARCHIVE writes <id>_sorted.cram (+ .crai) beside the published BAM
    and fails the task unless the CRAM passes `samtools quickcheck` and its
    `samtools flagstat` and full-content checksums equal the BAM's. It never deletes the
    BAM: delete it yourself once the CRAM is there, or use
    scripts/34-cram-archive.sh --delete-bam. A CRAM can only be read with the
    reference it was written with: keep that FASTA. It takes the same lock as
    that script, beside the BAM, so the two never work on one BAM at once.

    CRAM_TO_BAM reads a samplesheet row given as cram,crai: it writes the BAM
    every BAM step of this pipeline reads, in the work directory only, and
    checks it against the CRAM the same way.

    Equivalent to: scripts/34-cram-archive.sh (and its --restore)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CRAM_ARCHIVE {
    tag "$meta.id"
    label 'process_medium'

    // The CRAM is tens of GB: as for the BAM in modules/local/align_minimap2/main.nf
    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: params.publish_bam_mode ?: params.publish_dir_mode, pattern: '*.cram', overwrite: 'standard', saveAs: { n -> !meta.realigned ? n : null }
    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: params.publish_dir_mode, pattern: '*.cram.{crai,flagstat,checksum}', overwrite: true, saveAs: { n -> !meta.realigned ? n : null }
    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: 'link', pattern: '*.cram', overwrite: 'standard', saveAs: { n -> meta.realigned && !meta.archive_check && meta.archive_mode == 'link' ? "realigned/${meta.realign_key}/${meta.realign_gen}/archive/${n}" : null }
    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: 'copy', pattern: '*.cram', overwrite: 'standard', saveAs: { n -> meta.realigned && !meta.archive_check && meta.archive_mode != 'link' ? "realigned/${meta.realign_key}/${meta.realign_gen}/archive/${n}" : null }
    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: 'copy', pattern: '*.cram.{crai,flagstat,checksum}', overwrite: true, saveAs: { n -> meta.realigned && !meta.archive_check ? "realigned/${meta.realign_key}/${meta.realign_gen}/archive/${n}" : null }

    input:
    tuple val(meta), path(bam), path(bai), path(prior, stageAs: 'prior/*')
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_sorted.cram"), path("${meta.id}_sorted.cram.crai"), emit: cram
    tuple val(meta), path("${meta.id}_sorted.cram.flagstat"),                            emit: flagstat
    tuple val(meta), path("${meta.id}_sorted.cram.checksum"),                            emit: checksum
    tuple val(meta), path('archive.sha256'), emit: receipt, optional: true
    path "versions.yml",                                                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS

    # Bind the verified BAM and the four archive files in a fixed order.
    archive_receipt() {
        sha256sum "${bam}" ${meta.id}_sorted.cram{,.crai,.flagstat,.checksum} | cut -d' ' -f1 > archive.sha256
        test "\$(head -1 archive.sha256)" = "${meta.bam_sha ?: ''}"
    }
    if ${meta.archive_check ? 'true' : 'false'}; then
        # These links stay in the task. Both archive publishers are disabled.
        ln -s prior/${meta.id}_sorted.cram{,.crai,.flagstat,.checksum} .
        archive_receipt
        if ! cmp archive.sha256 prior/archive.sha256; then
            echo "Archive digest mismatch for ${meta.id}. Use a fresh results directory." >&2
            exit 1
        fi
        samtools quickcheck -v ${meta.id}_sorted.cram
        exit 0
    fi

    # The lock scripts/34-cram-archive.sh takes: <BAM without .bam>.lock beside
    # the BAM this row names (the staged input links to it). While a bash
    # archive, --delete-bam or --restore of that BAM runs, this task stops
    # instead of reading a BAM that may be deleted under it, and while this
    # task runs, they stop. A BAM in a directory this task cannot write to
    # (or an image without flock) is read without the lock, with a warning.
    bam_src=\$(readlink ${bam} || echo ${bam})
    lock="\${bam_src%.bam}.lock"
    if ${meta.realigned}; then lock="\$PWD/archive.lock"; fi
    if command -v flock >/dev/null && { [ -e "\$lock" ] || touch "\$lock" 2>/dev/null; } && [ -r "\$lock" ]; then
        exec 9<"\$lock"
        if ! flock -n 9; then
            echo "ERROR: another archive or restore of ${meta.id} is running: it holds \$lock. Let it finish, then run this again." >&2
            exit 1
        fi
    else
        echo "WARNING: could not take the lock \$lock; nothing stops scripts/34-cram-archive.sh from changing ${bam} during this task." >&2
    fi
    samtools view -@ ${task.cpus} -C --reference ${reference} --output-fmt-option store_md=1 --output-fmt-option store_nm=1 -o ${meta.id}_sorted.cram ${bam}
    samtools index -@ ${task.cpus} ${meta.id}_sorted.cram
    samtools quickcheck -v ${meta.id}_sorted.cram
    samtools flagstat -@ ${task.cpus} ${bam} > bam.flagstat
    samtools flagstat -@ ${task.cpus} --input-fmt-option reference=${reference} ${meta.id}_sorted.cram \\
        > ${meta.id}_sorted.cram.flagstat
    if ! diff bam.flagstat ${meta.id}_sorted.cram.flagstat >&2; then
        echo "ERROR: the CRAM of ${meta.id} does not hold the same reads as its BAM (flagstat above: < BAM, > CRAM)" >&2
        exit 1
    fi
    # Match every record field and tag, independent of read/tag/group order.
    # MD/NM are stored explicitly and never regenerated while checking.
    # pipefail must propagate decoder failures through tail and sort.
    set -o pipefail
    checksum_rows() {
        samtools checksum -@ ${task.cpus} -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' "\$@" | tail -n +2 | LC_ALL=C sort
    }
    checksum_rows ${bam} > bam.checksum
    checksum_rows --input-fmt-option reference=${reference} --input-fmt-option decode_md=0 ${meta.id}_sorted.cram > ${meta.id}_sorted.cram.checksum
    if [ ! -s bam.checksum ] || [ ! -s ${meta.id}_sorted.cram.checksum ] || ! diff bam.checksum ${meta.id}_sorted.cram.checksum >&2; then
        echo "ERROR: the CRAM content of ${meta.id} differs from its BAM" >&2
        exit 1
    fi
    echo "${meta.id}: BAM \$(du -k ${bam} | cut -f1) kB, CRAM \$(du -k ${meta.id}_sorted.cram | cut -f1) kB, flagstat and content checksums equal"

    if ${meta.realigned}; then archive_receipt; fi
    """

    stub:
    """
    touch ${meta.id}_sorted.cram ${meta.id}_sorted.cram.crai ${meta.id}_sorted.cram.flagstat ${meta.id}_sorted.cram.checksum

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process CRAM_TO_BAM {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(cram, stageAs: "source/input.cram"), path(crai, stageAs: "source/input.cram.crai")
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_from_cram.bam"), path("${meta.id}_from_cram.bam.bai"), path('handoff.sha256'), emit: bam
    path "versions.yml",                                                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # A CRAM whose last writer stored MD and NM (CRAM_ARCHIVE, step 34) decodes
    # with generation off, so a tag the BAM lacked stays missing. Any other
    # CRAM (an older step 34, sarek) holds only the MD/NM that differ from the
    # reference and decodes with the samtools default, which regenerates them.
    # A header that cannot be read says neither, so the task stops there.
    mkdir -p md5
    export REF_PATH="\$PWD/md5/%s" REF_CACHE="\$PWD/md5/%s"
    if ! samtools view -H --no-PG ${cram} | awk -F '\\t' -v OFS='\\t' '
        \$1=="@SQ" { line=\$1; for(i=2;i<=NF;i++) if(\$i !~ /^UR:/) line=line OFS \$i; print line; next }
        {print}' > cram.header || [ ! -s cram.header ]; then
        echo "ERROR: samtools could not read the header of ${cram}, which says how to decode it" >&2
        exit 1
    fi
    decode=""
    if awk '/^@PG/ { last = \$0 } END { exit !(last ~ /store_md=1/ && last ~ /store_nm=1/) }' cram.header; then
        decode="--input-fmt-option decode_md=0"
    fi
    decode_cram() {
        samtools reheader -P cram.header ${cram} | samtools view -@ ${task.cpus} -u --reference ${reference} \$decode -
    }
    decode_cram | samtools view -b -o ${meta.id}_from_cram.bam -
    samtools index -@ ${task.cpus} ${meta.id}_from_cram.bam
    samtools quickcheck -v ${meta.id}_from_cram.bam
    decode_cram | samtools flagstat -@ ${task.cpus} - > cram.flagstat
    samtools flagstat -@ ${task.cpus} ${meta.id}_from_cram.bam > bam.flagstat
    if ! diff cram.flagstat bam.flagstat >&2; then
        echo "ERROR: the BAM written from ${cram} does not hold the same reads (flagstat above: < CRAM, > BAM)" >&2
        exit 1
    fi

    # Match every record field and tag, independent of read/tag/group order.
    # The CRAM decodes the way the BAM was written from it.
    # pipefail must propagate decoder failures through tail and sort.
    set -o pipefail
    checksum_rows() {
        samtools checksum -@ ${task.cpus} -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' "\$@" | tail -n +2 | LC_ALL=C sort
    }
    decode_cram | checksum_rows - > cram.checksum
    checksum_rows ${meta.id}_from_cram.bam > bam.checksum
    if [ ! -s cram.checksum ] || [ ! -s bam.checksum ] || ! diff cram.checksum bam.checksum >&2; then
        echo "ERROR: the restored BAM content differs from ${cram}" >&2
        exit 1
    fi

    sha256sum ${meta.id}_from_cram.bam ${meta.id}_from_cram.bam.bai | cut -d' ' -f1 > handoff.sha256
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_from_cram.bam ${meta.id}_from_cram.bam.bai

    sha256sum ${meta.id}_from_cram.bam ${meta.id}_from_cram.bam.bai | cut -d' ' -f1 > handoff.sha256
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
