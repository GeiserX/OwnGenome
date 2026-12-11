/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MOSDEPTH — Fast per-base and per-region coverage statistics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Computes precise per-base depth from actual alignments (not just the index).
    Outputs coverage distributions, threshold summaries, and region BED files:
    500 bp windows for a whole genome, or, with --capture_bed (--model_type
    WES), the capture regions, so an exome's summary gives its on-target
    depth (the script's CAPTURE_BED).

    A second pass over the genes of assets/callability_genes.tsv counts, per
    gene on chr1-22, X and Y, the bases with 10 or more reads of MAPQ 20 or
    more: ${id}_callability.bed.gz, which the report reads to list the genes
    this genome could not read reliably (og summary collect). When the
    tables also hold assets/callability_exons.tsv, the coding exons of those
    genes ride in the same pass into ${id}_callability_exons.bed.gz, so a
    gene with an unread coding exon is not passed on its whole body.

    Equivalent to: scripts/16b-mosdepth.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// mosdepth's windows, written once: the script passes them and the stub
// prints them, so tests/e2e/nf-exome-1-stub.sh checks what runs. An exome's
// capture BED, else 500 bp windows.
def mosdepth_by(capture_bed) {
    return "--by ${capture_bed ?: 500}"
}

// An exome's stub summary: 0x over its capture regions, since the stub reads
// no BAM, so an exome's stub run logs the thin-exome warning
// (tests/e2e/nf-exome-1-stub.sh checks it).
def stub_exome_summary(prefix) {
    return "printf 'chrom\\tlength\\tbases\\tmean\\tmin\\tmax\\ntotal_region\\t6\\t0\\t0.00\\t0\\t0\\n' > ${prefix}.mosdepth.summary.txt"
}

// The warning for an exome read under 10x over its capture regions, from
// MOSDEPTH's summary, or '' when it reads 10x or more: bin/thin-exome-warning,
// which step 16b prints too, so both runners say the same. A task that
// succeeds has its stderr shown nowhere, so the workflow logs it
// (workflows/bam_analysis.nf). The summary's text goes to the script on
// stdin, so a work folder in object storage is read too.
def thin_exome_warning(summary) {
    def run = ['bash', "${projectDir}/bin/thin-exome-warning", '-'].execute()
    def out = new StringBuilder()
    def err = new StringBuilder()
    // The script prints at its end only, so writing all of stdin first
    // cannot block on its output.
    try {
        run.outputStream.withWriter('UTF-8') { w -> w << summary.text }
    } catch (IOException ignored) {
        // it stopped before reading all of it
    }
    run.waitForProcessOutput(out, err)
    return out.toString().trim()
}

// scripts/lib/capture-bed-exons.sh on a capture BED whose text is bed_text,
// against GENCODE's exons `exons` (read into a local copy, so exons in object
// storage are read too); NAME names the BED. Returns [warning, error]: the
// warning, or '' when fewer than a quarter of its bases are not off the
// exons; the error, or '' when the check ran. main.nf logs both at the start
// of a run; capture_bed_exons_note() gives MOSDEPTH the warning to publish.
def capture_bed_exons_check(String bed_text, exons, String name) {
    def exons_copy = java.nio.file.Files.createTempFile('capture-bed-exons',
        exons.name.endsWith('.gz') ? '.bed.gz' : '.bed')
    exons_copy.toFile().deleteOnExit()
    exons.withInputStream { s ->
        java.nio.file.Files.copy(s, exons_copy, java.nio.file.StandardCopyOption.REPLACE_EXISTING)
    }
    def run = ['bash', "${projectDir}/scripts/lib/capture-bed-exons.sh", '-',
               exons_copy.toString(), name].execute()
    def out = new StringBuilder()
    def err = new StringBuilder()
    // It prints at its end only, so writing all of stdin first cannot block
    // on its output.
    try {
        run.outputStream.withWriter('UTF-8') { w -> w << bed_text }
    } catch (IOException ignored) {
        // it stopped before reading all of it; its exit status says why
    }
    run.waitForProcessOutput(out, err)
    java.nio.file.Files.deleteIfExists(exons_copy)
    if (run.exitValue() != 0) {
        return ['', err.toString().trim() ?: "capture-bed-exons.sh exited ${run.exitValue()}"]
    }
    return [out.toString().trim(), '']
}

// S in single quotes for a task's bash script.
def shell_quote(String s) {
    return "'" + s.replace("'", "'\\''") + "'"
}

// The share-of-exons warning on --capture_bed that MOSDEPTH publishes beside
// its summary (<id>_capture_bed_exons.txt, as step 16b writes it), so og
// summary collect puts it on the coverage section and the reports, the live
// page and the genome facts show it with the depth. '' without one: no
// --capture_bed, --capture_bed_panel, no --gencode_exons, or a BED that
// passes.
def capture_bed_exons_note() {
    if (!params.capture_bed || params.capture_bed_panel || !params.gencode_exons) {
        return ''
    }
    def capture = file(params.capture_bed, checkIfExists: true)
    def text = capture.name.endsWith('.gz')
        ? new java.util.zip.GZIPInputStream(capture.newInputStream()).getText('UTF-8')
        : capture.text
    return capture_bed_exons_check(text, file(params.gencode_exons, checkIfExists: true),
                                   params.capture_bed.toString())[0]
}

process MOSDEPTH {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/coverage" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)
    path(callability_tables)  // assets/callability_genes.tsv, and assets/callability_exons.tsv when exons are measured
    path(capture_bed)         // --capture_bed with --model_type WES, or []
    val(capture_note)         // capture_bed_exons_note(): the BED's share-of-exons warning, or ''

    output:
    tuple val(meta), path("*.mosdepth.summary.txt"),     emit: summary
    tuple val(meta), path("*.mosdepth.global.dist.txt"), emit: global_dist
    tuple val(meta), path("*.regions.bed.gz"),           emit: regions_bed, optional: true
    tuple val(meta), path("*.thresholds.bed.gz"),        emit: thresholds_bed, optional: true
    tuple val(meta), path("*_callability*.bed.gz"),      emit: callability   // the gene table, and the exon table when exons were measured
    tuple val(meta), path("*_capture_bed_exons.txt"),    emit: capture_note, optional: true
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def note = capture_note ? capture_note.toString() : ''
    """
    ${note ? "printf '%s\\n' ${shell_quote(note)} > ${prefix}_capture_bed_exons.txt" : ''}
    mosdepth \\
        ${mosdepth_by(capture_bed)} \\
        --fast-mode \\
        --no-per-base \\
        --threads ${task.cpus} \\
        --thresholds 1,5,10,15,20,30,50 \\
        ${prefix} \\
        ${bam}

    # Gene callability, as scripts/16b-mosdepth.sh: the genes with a position
    # (not the ALT-only ones) and the coding exons of those genes in the exon
    # table, in one pass; reads of MAPQ 20 or more, bases at 10x or more. The
    # rows named GENE:exonN go to the exon table, the others to the gene table.
    # It writes into callability/, so its own summary and region files never
    # match the globs of the outputs above. No --fast-mode: without it the
    # bases where the two mates of a pair overlap count once and the bases of a
    # CIGAR deletion do not count, so a gene is read only when 10 fragments
    # cover it.
    mkdir -p callability
    genes=""; exons=""
    for f in ${callability_tables}; do
        case "\$f" in
            *callability_exons.tsv) exons=\$f ;;
            *) genes=\$f ;;
        esac
    done
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$1 != "gene" && \$4 ~ /^[0-9]+\$/ {print \$3, \$4, \$5, \$1}' \
        "\$genes" > callability/genes.bed
    : > callability/exons.bed
    if [ -n "\$exons" ]; then
        awk -F'\\t' -v OFS='\\t' 'NR == FNR {g[\$4] = 1; next}
            !/^#/ && \$1 != "exon" && (\$2 in g) {print \$4, \$5, \$6, \$1}' callability/genes.bed "\$exons" > callability/exons.bed
    fi
    cat callability/genes.bed callability/exons.bed > callability/regions.bed
    mosdepth \\
        --by callability/regions.bed \\
        --mapq 20 \\
        --no-per-base \\
        --threads ${task.cpus} \\
        --thresholds 10 \\
        callability/c \\
        ${bam}
    if [ -s callability/exons.bed ]; then
        gzip -dc callability/c.thresholds.bed.gz | awk -F'\\t' \\
            'NR == 1 {print > "callability/g"; print > "callability/e"; next}
             \$4 ~ /:exon[0-9]+\$/ {print > "callability/e"; next} {print > "callability/g"}'
        gzip -nc callability/g > ${prefix}_callability.bed.gz
        gzip -nc callability/e > ${prefix}_callability_exons.bed.gz
    else
        mv callability/c.thresholds.bed.gz ${prefix}_callability.bed.gz
    fi
    rm -rf callability

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    // The stub prints the windows the script passes (tests/e2e/nf-exome-1-stub.sh reads them).
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "mosdepth options: ${mosdepth_by(capture_bed)}"
    ${capture_note ? "printf '%s\\n' ${shell_quote(capture_note.toString())} > ${prefix}_capture_bed_exons.txt" : ''}
    ${capture_bed ? stub_exome_summary(prefix) : "touch ${prefix}.mosdepth.summary.txt"}
    touch ${prefix}.mosdepth.global.dist.txt
    echo | gzip > ${prefix}.regions.bed.gz
    echo | gzip > ${prefix}_callability.bed.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
