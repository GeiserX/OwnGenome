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

    publishDir { "${params.outdir}/${meta.id}/aligned" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_sorted.cram"), path("${meta.id}_sorted.cram.crai"), emit: cram
    tuple val(meta), path("${meta.id}_sorted.cram.flagstat"),                            emit: flagstat
    tuple val(meta), path("${meta.id}_sorted.cram.checksum"),                            emit: checksum
    path "versions.yml",                                                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # The lock scripts/34-cram-archive.sh takes: <BAM without .bam>.lock beside
    # the BAM this row names (the staged input links to it). While a bash
    # archive, --delete-bam or --restore of that BAM runs, this task stops
    # instead of reading a BAM that may be deleted under it, and while this
    # task runs, they stop. A BAM in a directory this task cannot write to
    # (or an image without flock) is read without the lock, with a warning.
    bam_src=\$(readlink ${bam} || echo ${bam})
    lock="\${bam_src%.bam}.lock"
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

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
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
    // An intake task: the CRAM is staged under a fixed name and checked
    // against its intake receipt first, the sample comes from the
    // environment, and the BAM leaves with a receipt of its own.
    tag "row ${row}"
    label 'process_medium'

    input:
    tuple val(meta), val(row), env('OG_SAMPLE'), path(cram, stageAs: 'in.cram'), path(crai, stageAs: 'in.cram.crai'),
          path(receipt, stageAs: 'in.receipt')
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_from_cram.bam"), path("${meta.id}_from_cram.bam.bai"), path('bam.receipt'), emit: bam
    path "versions.yml",                                                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    og-intake-receipt check ${row} cram in.cram in.cram.crai in.receipt
    bam="\${OG_SAMPLE}_from_cram.bam"
    # A CRAM whose last writer stored MD and NM (CRAM_ARCHIVE, step 34) decodes
    # with generation off, so a tag the BAM lacked stays missing. Any other
    # CRAM (an older step 34, sarek) holds only the MD/NM that differ from the
    # reference and decodes with the samtools default, which regenerates them.
    decode=""
    if samtools view -H --no-PG in.cram | awk '/^@PG/ { last = \$0 } END { exit !(last ~ /store_md=1/ && last ~ /store_nm=1/) }'; then
        decode="--input-fmt-option decode_md=0"
    fi
    samtools view -@ ${task.cpus} -b --reference ${reference} \$decode -o "\$bam" in.cram
    samtools index -@ ${task.cpus} "\$bam"
    samtools quickcheck -v "\$bam"
    samtools flagstat -@ ${task.cpus} --input-fmt-option reference=${reference} in.cram > cram.flagstat
    samtools flagstat -@ ${task.cpus} "\$bam" > bam.flagstat
    if ! diff cram.flagstat bam.flagstat >&2; then
        echo "ERROR: the BAM written from the CRAM does not hold the same reads (flagstat above: < CRAM, > BAM)" >&2
        exit 1
    fi

    # Match every record field and tag, independent of read/tag/group order.
    # The CRAM decodes the way the BAM was written from it.
    # pipefail must propagate decoder failures through tail and sort.
    set -o pipefail
    checksum_rows() {
        samtools checksum -@ ${task.cpus} -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' "\$@" | tail -n +2 | LC_ALL=C sort
    }
    checksum_rows --input-fmt-option reference=${reference} \$decode in.cram > cram.checksum
    checksum_rows "\$bam" > bam.checksum
    if [ ! -s cram.checksum ] || [ ! -s bam.checksum ] || ! diff cram.checksum bam.checksum >&2; then
        echo "ERROR: the restored BAM content differs from the CRAM" >&2
        exit 1
    fi
    og-intake-receipt write ${row} bam:cram "\$bam" "\$bam.bai" bam.receipt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    og-intake-receipt check ${row} cram in.cram in.cram.crai in.receipt
    touch "\${OG_SAMPLE}_from_cram.bam" "\${OG_SAMPLE}_from_cram.bam.bai"
    og-intake-receipt write ${row} bam:cram "\${OG_SAMPLE}_from_cram.bam" "\${OG_SAMPLE}_from_cram.bam.bai" bam.receipt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
