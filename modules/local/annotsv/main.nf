/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ANNOTSV — Annotate structural variants with ACMG pathogenicity classification
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Classifies each SV into ACMG class 1-5 and adds gene/disease annotations.

    The biocontainer holds AnnotSV's code but none of its annotation data, so
    the annotation directory (setup.sh's annotsv_annotations/, which holds
    Annotations_Human/) comes in through --annotsv_annotations. setup.sh adds
    gnomAD-SV's common SVs to its benign set and mane_select_refseq.txt, the
    MANE Select transcripts passed as -txFile; the task stops without them.

    Before AnnotSV, og sv svlen-fix records the net change in SVLEN and
    preserves the full reference span in END. An adapter projects exact
    sequence deletions onto the changed bases for overlap and frame.
    og sv add-callers adds the Delly (PASS) and
    CNVpytor (e-val < 0.01, q0 < 0.5) deletions and duplications no Manta
    call covers, each record with its caller in INFO SVCALLER; either input
    may be [] when that caller did not run. A Delly call longer than 1,000 bp
    also needs its read-depth copy number (FORMAT RDCN) to show the change,
    judged against 1 copy on a male's chrX and chrY outside the PARs
    (assets/par_grch38.bed, meta.sex) and 2 elsewhere. -bracketedAltMode DEL,DUP,INS
    keeps a breakend pair MANTA left on purpose (a lone inversion junction of
    1 Mb or more) from being read as a whole-span inversion. The class 4 and
    5 rows are written to their own table, found by column name, and
    og sv postfilter writes each of them with its caller, whether a
    deletion sits on the exon edges of one transcript of AnnotSV's genes
    file, its benign-set frequency ("no frequency data" when AnnotSV gives
    none), whether that benign record is about the call's size or much
    larger (Benign_match), its clinical common status from the benign BEDs,
    its read-depth support (a Delly RDCN
    against the same sex- and PAR-aware normal copies) and the rules of
    assets/sv_rule_regions.tsv, which set aside (Review_status, with
    AnnotSV's class kept) a call inside a coding tandem repeat, the IG and TR loci or the MHC,
    one the depth contradicts, and one whose gene symbol is a pseudogene's
    alias (<id>_sv_class4_5_checked.tsv). bin/annotsv-status writes
    <id>_annotsv_status.tsv: classified, no_input (no SV to classify) or
    unavailable (SVs in, no SV with a class out), with the input,
    annotated, unannotated and classified SV counts. When unavailable, the checked table is left empty
    and the report shows the screen as unavailable, not as 0 SVs.

    Equivalent to: scripts/05-annotsv.sh, which reads the same duphold-filtered
    calls when step 15 wrote them, and Manta's calls (with a note) otherwise.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ANNOTSV {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/annotsv" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(sv_vcf), path(delly_vcf), path(cnvpytor_vcf), path(cnvpytor_calls)  // optional VCFs and step-18 table
    path(annotations_dir)
    path(par_bed)        // assets/par_grch38.bed
    path(sv_rules)       // assets/sv_rule_regions.tsv
    path(annotsv_adapter) // bin/annotsv-deletions.tcl

    output:
    tuple val(meta), path("${meta.id}_sv_annotated.tsv"), emit: annotated_tsv
    tuple val(meta), path("${meta.id}_sv_class4_5.tsv"),  emit: class4_5_tsv
    tuple val(meta), path("${meta.id}_sv_class4_5_checked.tsv"), emit: class4_5_checked
    tuple val(meta), path("${meta.id}_annotsv_status.tsv"), emit: status
    tuple val(meta), path("${meta.id}_annotsv_input.vcf"), emit: input_vcf
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def delly_arg    = delly_vcf    ? "--delly ${delly_vcf}" : ''
    def cnvpytor_arg = cnvpytor_vcf && cnvpytor_calls ? "--cnvpytor ${cnvpytor_vcf}" : ''
    """
    for f in ${annotations_dir}/mane_select_refseq.txt \\
             ${annotations_dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed; do
        if [ ! -s "\$f" ]; then
            echo "ERROR: \$f not found: AnnotSV's data lacks the MANE Select list or gnomAD-SV's common SVs." >&2
            echo "  Run ./scripts/setup.sh --annotsv-data <genome_dir> to add them, or see docs/05-annotsv.md." >&2
            exit 1
        fi
    done

    og sv svlen-fix ${sv_vcf} \\
        | og sv add-callers --base - --base-name manta --sex '${meta.sex ?: ''}' --par-bed ${par_bed} ${delly_arg} ${cnvpytor_arg} \\
        > ${meta.id}_annotsv_input.vcf

    tclsh ${annotsv_adapter} \\
        -SVinputFile ${meta.id}_annotsv_input.vcf \\
        -outputFile ${meta.id}_sv_annotated.tsv \\
        -outputDir . \\
        -genomeBuild GRCh38 \\
        -annotationsDir ${annotations_dir} \\
        -annotationMode both \\
        -txFile ${annotations_dir}/mane_select_refseq.txt \\
        -bracketedAltMode DEL,DUP,INS

    # Whether AnnotSV classified its input; it writes no table when it had
    # no SV to annotate, and may write none, or none with classes, when it
    # fails on SVs it was given.
    table=/dev/null
    if [ -s ${meta.id}_sv_annotated.tsv ]; then table=${meta.id}_sv_annotated.tsv; fi
    annotsv-status ${meta.id}_annotsv_input.vcf "\$table" > ${meta.id}_annotsv_status.tsv
    status=\$(awk -F'\\t' 'NR == 2 { print \$1 }' ${meta.id}_annotsv_status.tsv)
    [ -s ${meta.id}_sv_annotated.tsv ] || : > ${meta.id}_sv_annotated.tsv
    if [ "\$status" = classified ]; then
        annotsv-class45 ${meta.id}_sv_annotated.tsv > ${meta.id}_sv_class4_5.tsv
        # An SV AnnotSV left out, or annotated without ranking it (ACMG_class
        # NA), has no class and is not in the class 4-5 count, as step 05 says.
        awk -F'\\t' 'NR == 2 && \$5 < \$2 { printf "NOTE: AnnotSV gave a class to %d of %d SVs; the other %d have no class (%d annotated without a class, %d unannotated) and are not in the class 4-5 count.\\n", \$5, \$2, \$2 - \$5, \$3 - \$5, \$4 }' ${meta.id}_annotsv_status.tsv
    else
        : > ${meta.id}_sv_class4_5.tsv
    fi

    # Each class 4 or 5 SV with its caller, an exon-edge flag for a deletion,
    # its benign-set frequency or "no frequency data", its benign match, its
    # clinical common status, its depth support and the class after the rule
    # table. The reports join the step 22 support count.
    # With no classification (unavailable) the checked table stays empty and
    # the status file tells the report why.
    genes=${annotations_dir}/Annotations_Human/Genes/GRCh38/genes.RefSeq.sorted.bed
    genes_arg=()
    if [ -s "\$genes" ]; then genes_arg=(--genes "\$genes"); fi
    if [ "\$status" = classified ] || [ "\$status" = no_input ]; then
        og sv postfilter --class45 ${meta.id}_sv_class4_5.tsv --status ${meta.id}_annotsv_status.tsv \${genes_arg[@]+"\${genes_arg[@]}"} \\
            --benign-dir "${annotations_dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38" \\
            --rules ${sv_rules} --sex '${meta.sex ?: ''}' --par-bed ${par_bed} --out ${meta.id}_sv_class4_5_checked.tsv
    else
        echo "NOTE: AnnotSV gave no SV a class (it classes only deletions and duplications of 50 bp or more); the report shows the class 4-5 screen as unavailable." >&2
        : > ${meta.id}_sv_class4_5_checked.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_sv_annotated.tsv ${meta.id}_sv_class4_5.tsv ${meta.id}_sv_class4_5_checked.tsv ${meta.id}_annotsv_input.vcf
    printf 'status\\tinput_svs\\tannotated_svs\\tunannotated_svs\\tclassified_svs\\nno_input\\t0\\t0\\t0\\t0\\n' > ${meta.id}_annotsv_status.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
 * The run-log lines for one ANNOTSV status file (<id>_annotsv_status.tsv,
 * bin/annotsv-status): AnnotSV classified none of the SVs it was given, or
 * only some of them, as step 05 says. None when every SV has a class or
 * there was none. workflows/sv.nf logs them: the task's own NOTE and
 * WARNING stay in its work folder. They name counts, never the sample: the
 * sample's status file and report hold the rest.
 */
def annotsv_status_lines(status_file) {
    def rows = status_file.readLines()
    if (rows.size() < 2) {
        return []
    }
    def v = [rows[0].split('\t').toList(), rows[1].split('\t').toList()].transpose().collectEntries { it }
    def total = (v.input_svs ?: '0').toInteger()
    def annotated = (v.annotated_svs ?: '0').toInteger()
    def classified = (v.classified_svs ?: '0').toInteger()
    def unannotated = (v.unannotated_svs ?: '0').toInteger()
    if (v.status == 'unavailable') {
        return ["AnnotSV gave a class to 0 of ${total} ${total == 1 ? 'SV' : 'SVs'} of a sample " +
                "(${annotated} annotated without a class, ${unannotated} unannotated). " +
                "It classes only deletions and duplications of 50 bp or more. " +
                "The report shows the class 4-5 screen as unavailable, not as 0 SVs."]
    }
    if (v.status == 'classified' && classified < total) {
        def none = total - classified
        return ["AnnotSV gave a class to ${classified} of ${total} SVs of a sample; " +
                "the other ${none} have no class (${annotated - classified} annotated without a class, " +
                "${unannotated} unannotated) and are not in the class 4-5 count."]
    }
    return []
}
