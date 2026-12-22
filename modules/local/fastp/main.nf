/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FASTP — Read QC and adapter trimming before alignment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Adapter trimming by pair overlap (fastp's default) and by the adapter
    sequence it auto-detects (--detect_adapter_for_pe), Q20 sliding-window
    trimming from both ends, polyG tail removal and a 36 bp length floor, with
    the flags of scripts/01b-fastp-qc.sh. -g forces the polyG trimming on every read,
    whatever the instrument: fastp turns it on by itself only for reads named
    with a NovaSeq or NextSeq instrument ID, and many FASTQs carry none. It
    cuts a 3' run of 10 or more G without reading base quality, so a read
    that ends inside a real G run loses that tail too. The trimmed reads go to
    fastq_trimmed/, under the names the script writes, so they never share a
    name with the staged input (fastp would write through the input's symlink).

    Skipped with --skip_trim (the script's SKIP_TRIM=true).

    R1 and R2 must hold the same number of records: fastp stops at the end of
    the shorter file with only a warning and writes two trimmed files of the
    same length, so ALIGN_MINIMAP2's read count, which compares the BAM with
    the trimmed pair, cannot see the reads it dropped. The task counts both
    raw files beside fastp and fails when they differ, as step 01b does
    (scripts/lib/common.sh, mate_count_check). ext.read_count_check = 'warn'
    (a -c config: withName 'FASTP') goes on with a warning, as
    READ_COUNT_CHECK=warn does for step 01b.

    Equivalent to: scripts/01b-fastp-qc.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process FASTP {
    tag "$meta.id"
    label 'process_medium'

    // The reports only: the trimmed reads are as large as the input and go
    // straight to alignment, so they stay in the work directory.
    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_dir_mode, overwrite: true, pattern: 'fastq_trimmed/*_fastp.*'

    input:
    tuple val(meta), path(fastq_1), path(fastq_2)

    output:
    tuple val(meta), path("fastq_trimmed/${meta.id}_R1.fastq.gz"), path("fastq_trimmed/${meta.id}_R2.fastq.gz"), emit: reads
    tuple val(meta), path("fastq_trimmed/${meta.id}_fastp.json"),  emit: json
    tuple val(meta), path("fastq_trimmed/${meta.id}_fastp.html"),  emit: html
    path "versions.yml",                                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def read_count_check = task.ext.read_count_check ?: 'fail'
    if (!(read_count_check in ['fail', 'warn'])) {
        error "FASTP: ext.read_count_check must be 'fail' or 'warn', got '${read_count_check}'"
    }
    // The raw read counters run beside fastp, one gzip per FASTQ, each in a
    // subshell with pipefail so that wait returns a gzip error too. awk
    // prints the records (lines / 4) or exits 3 when the lines are not a
    // multiple of 4, as FASTQ_RECORDS_AWK in scripts/lib/common.sh does. The
    // counts go to fastq_trimmed/, like the trimmed reads: beside the staged
    // inputs, a raw file of the same name would be overwritten.
    def count_awk = 'END { if (NR % 4) { printf "%.0f lines, not a multiple of 4: a record is cut short\\n", NR > "/dev/stderr"; exit 3 } printf "%.0f\\n", NR / 4 }'
    """
    mkdir -p fastq_trimmed
    ( set -o pipefail; gzip -cdf ${fastq_1} | awk '${count_awk}' > fastq_trimmed/r1.count ) &
    r1_pid=\$!
    ( set -o pipefail; gzip -cdf ${fastq_2} | awk '${count_awk}' > fastq_trimmed/r2.count ) &
    r2_pid=\$!
    fastp \\
        -i ${fastq_1} \\
        -I ${fastq_2} \\
        -o fastq_trimmed/${meta.id}_R1.fastq.gz \\
        -O fastq_trimmed/${meta.id}_R2.fastq.gz \\
        --detect_adapter_for_pe \\
        --qualified_quality_phred 20 \\
        --cut_tail \\
        --cut_mean_quality 20 \\
        --length_required 36 \\
        -g \\
        -R ${meta.id} \\
        -j fastq_trimmed/${meta.id}_fastp.json \\
        -h fastq_trimmed/${meta.id}_fastp.html \\
        -w ${task.cpus}

    wait \$r1_pid && wait \$r2_pid \\
        || { echo "ERROR: could not count the records of ${fastq_1} and ${fastq_2} (see the message above)" >&2; exit 1; }
    n1=\$(cat fastq_trimmed/r1.count)
    n2=\$(cat fastq_trimmed/r2.count)
    rm -f fastq_trimmed/r1.count fastq_trimmed/r2.count
    if [ "\$n1" -eq "\$n2" ]; then
        echo "Raw pair: R1 and R2 hold \$n1 records each."
    else
        level=ERROR
        [ "${read_count_check}" = fail ] || level=WARNING
        extra=\$(( n1 > n2 ? n1 - n2 : n2 - n1 ))
        echo "\$level: ${fastq_1} holds \$n1 records but ${fastq_2} holds \$n2: the two files of a pair must hold the same number." >&2
        echo "  fastp stops at the end of the shorter file with only a warning, so the \$extra extra reads of the other" >&2
        echo "  would be dropped before alignment, where the read count cannot see them. One of the files is most" >&2
        echo "  likely incomplete: get both again. See docs/troubleshooting.md, \\"The BAM lost reads\\"." >&2
        if [ "${read_count_check}" = warn ]; then
            echo "  ext.read_count_check = 'warn': going on." >&2
        else
            echo "  For an input you know is odd, ext.read_count_check = 'warn' on FASTP goes on anyway." >&2
            exit 1
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir -p fastq_trimmed
    echo | gzip > fastq_trimmed/${meta.id}_R1.fastq.gz
    echo | gzip > fastq_trimmed/${meta.id}_R2.fastq.gz
    touch fastq_trimmed/${meta.id}_fastp.json fastq_trimmed/${meta.id}_fastp.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
