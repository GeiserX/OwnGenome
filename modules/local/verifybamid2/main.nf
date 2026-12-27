/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VERIFYBAMID2 — How much of the sample is someone else's DNA?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Estimates FREEMIX, the share of reads from another person, from allele
    balance at the 100,000 markers of the 1000 Genomes panel that
    --verifybamid2_panel holds (a folder with the .UD, .mu and .bed files
    scripts/setup.sh installs). VerifyBamID2 refuses to estimate when fewer
    than 1,000 markers have reads (a targeted or sliced BAM); the task then
    runs it again with --DisableSanityCheck and writes "skipped" to
    <id>.marker_check, so the report says the marker check was skipped.
    The second line of <id>.marker_check is the number of markers the check
    kept ("N SNP markers remained after sanity check" in the first run's
    log; the run without the check does not log it), empty when the log
    has no such line. SAMPLE_QC compares FREEMIX with --freemix_warn and
    calls it uncertain on a skipped check or fewer than 5,000 markers;
    contamination never stops the run.

    Equivalent to: the VerifyBamID2 part of scripts/33-sample-qc.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process VERIFYBAMID2 {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/qc/verifybamid2" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*.{selfSM,Ancestry,log}"

    input:
    tuple val(meta), path(bam), path(bai)
    path(reference)
    path(reference_fai)
    path(panel)

    output:
    tuple val(meta), path("${meta.id}.selfSM"), path("${meta.id}.marker_check"), emit: selfsm
    path "${meta.id}.Ancestry",                                    emit: ancestry, optional: true
    path "${meta.id}.log",                                         emit: log
    path "versions.yml",                                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // An exome reads few of the genome-wide panel's 100,000 markers, so the
    // marker check fails and the estimate is redone unfiltered. With
    // --model_type WES, VerifyBamID2's own exome panel (10,000 markers in
    // exons) is used when the folder holds it in exome/, one panel per folder,
    // with its .mu and .bed: an install cut short keeps the genome-wide panel.
    // The tasks run under bash -euo pipefail (conf/base.config): a glob, not
    // find | head, so a missing exome/ or many files cannot stop the task
    // (tests/test_verifybamid2_panel.sh runs these lines).
    def exome = params.model_type == 'WES'
    """
    # One stream: Nextflow's wrapper copies stdout and stderr into one log with two
    # tee processes, and the tee of Ubuntu 26.04 can write over the other's lines.
    exec >&2
    UD=""
    if ${exome} && [ -d ${panel}/exome ]; then
        for f in ${panel}/exome/*.UD; do
            if [ -e "\$f" ] && [ -e "\${f%.UD}.mu" ] && [ -e "\${f%.UD}.bed" ]; then UD=\$f; break; fi
        done
    fi
    if [ -z "\$UD" ]; then
        for f in ${panel}/*.UD; do
            if [ -e "\$f" ]; then UD=\$f; break; fi
        done
    fi
    if [ -z "\$UD" ]; then
        echo "ERROR: --verifybamid2_panel ${panel} holds no .UD file (scripts/setup.sh installs the panel)" >&2
        exit 1
    fi
    PREFIX=\${UD%.UD}
    echo "VerifyBamID2 panel: \$PREFIX"
    vb2() {
        verifybamid2 --SVDPrefix "\$PREFIX" --Reference ${reference} --BamFile ${bam} \\
            --Output ${meta.id} --NumThread ${task.cpus} "\$@" > ${meta.id}.log 2>&1
    }
    MARKER_CHECK=passed
    VB_RC=0
    vb2 || VB_RC=\$?
    MARKERS=\$(sed -n '/SNP markers remained after sanity check/{s/.* \\([0-9][0-9]*\\) SNP markers remained.*/\\1/p;q;}' ${meta.id}.log)
    if [ "\$VB_RC" -ne 0 ]; then
        if grep -q 'Insufficient Available markers' ${meta.id}.log; then
            echo "Too few panel markers have reads for VerifyBamID2's marker check (it needs more than 1,000 and more than a tenth of the panel): running again with --DisableSanityCheck"
            MARKER_CHECK=skipped
            vb2 --DisableSanityCheck || { tail -n 20 ${meta.id}.log >&2; exit 1; }
        else
            tail -n 20 ${meta.id}.log >&2
            exit 1
        fi
    fi
    printf '%s\\n%s\\n' "\$MARKER_CHECK" "\$MARKERS" > ${meta.id}.marker_check
    cat ${meta.id}.selfSM

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verifybamid2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'passed\\n100000\\n' > ${meta.id}.marker_check
    printf '#SEQ_ID\\tRG\\tCHIP_ID\\t#SNPS\\t#READS\\tAVG_DP\\tFREEMIX\\n%s\\tNA\\tNA\\t100000\\t1\\t30\\t0.001\\n' ${meta.id} > ${meta.id}.selfSM
    touch ${meta.id}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        verifybamid2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
