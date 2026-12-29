/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CYRIUS — CYP2D6 star allele calling from WGS BAM (opt-in: --tools cyrius)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CYP2D6 is the hardest pharmacogene to call because of its pseudogene (CYP2D7)
    and complex structural variants (deletions, duplications, hybrids).
    Cyrius uses depth-based analysis specifically designed for CYP2D6.

    Cyrius 1.1.1 has had no release since 2021 and is under the PolyForm
    Strict licence 1.0.0 (non-commercial use only), so it is opt-in. It runs
    from the directory `scripts/setup.sh --cyrius` installs (--cyrius_install),
    hash-locked by scripts/cyrius-constraints.txt, with no network, as every
    other task. It is the second CYP2D6 caller PGX_CONSENSUS needs before a
    CYP2D6 call reaches PharmCAT.

    The depth CYP2D6_DEPTH measured is judged first
    (og pgx cyp2d6-check): when the reads there are multi-mapped, the
    call's Filter becomes CYP2D6_depth_unreliable and PGX_CONSENSUS does not
    pass it on. Before anything else og reads the BAM's header: on long reads
    (PacBio or ONT) Cyrius, a short-read depth caller, does not
    run and its install is not checked, the result is a no-call with the
    Filter not_run_long_reads, and the check says unsupported_platform. On
    short reads without a current install the result is a no-call too, with
    the Filter not_installed. A Cyrius that is installed and fails, or a BAM
    whose header cannot be read, fails the task.

    Equivalent to: scripts/21-cyrius.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CYRIUS {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/cyrius" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(bam), path(bai), path(depth_q0), path(depth_q1)
    // The install's stamp and the install itself (setup.sh --cyrius:
    // GENOME_DIR/tools/cyrius-<version>), or '' and [] without one
    tuple val(stamp), path(cyrius_install)
    path(cyrius_lock)     // scripts/cyrius-constraints.txt, which the install must come from
    path(cyrius_sh)       // scripts/lib/cyrius.sh

    output:
    tuple val(meta), path("*_cyp2d6.tsv"),                       emit: cyp2d6_results
    tuple val(meta), path("${meta.id}_cyp2d6_depth_check.tsv"),  emit: depth_check
    path "versions.yml",                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    . ./${cyrius_sh}
    CHECK=${meta.id}_cyp2d6_depth_check.tsv
    # The BAM's platform first: og writes the check here only for long reads
    # (PacBio or ONT), and then Cyrius, a short-read depth caller, does
    # not run, so neither its install nor the depth matters.
    og pgx cyp2d6-check --bam ${bam} --out \$CHECK
    if [ "\$(awk -F'\\t' '\$1 == "status" {print \$2}' \$CHECK 2>/dev/null)" = unsupported_platform ]; then
        printf 'Sample\\tGenotype\\tFilter\\n%s\\tNone\\tnot_run_long_reads\\n' "${prefix}" > ${prefix}_cyp2d6.tsv
        echo "NOTICE: \$(awk -F'\\t' '\$1 == "message" {print \$2}' \$CHECK)"
    else
        # Written with or without an install, so an earlier run's check never
        # stays beside this run's result.
        og pgx cyp2d6-check --all ${depth_q0} --mapq1 ${depth_q1} --bam ${bam} --out \$CHECK
        DEPTH_STATUS=\$(awk -F'\\t' '\$1 == "status" {print \$2}' \$CHECK)
        LOCK=\$(sha256sum ${cyrius_lock} | cut -d' ' -f1)

        # The stamp setup.sh --cyrius writes: this image and this lock file.
        if ! cyrius_installed "${cyrius_install ?: 'none'}/INSTALLED" "${task.container}" "\$LOCK"; then
            cyrius_not_installed "${prefix}" ${prefix}_cyp2d6.tsv
        else
            echo "${bam}" > manifest.txt
            PYTHONPATH="\$PWD/${cyrius_install}" python3 -m cyrius --manifest manifest.txt --genome 38 --prefix ${prefix}_cyp2d6 --outDir ./ --threads ${task.cpus}

            # Keep Cyrius's genotype for the record; the Filter says it cannot be used.
            if [ "\$DEPTH_STATUS" != ok ]; then
                awk -F'\\t' -v OFS='\\t' 'NR > 1 {\$3 = "CYP2D6_depth_unreliable"} {print}' ${prefix}_cyp2d6.tsv > cyp2d6.tmp
                mv cyp2d6.tmp ${prefix}_cyp2d6.tsv
                echo "WARNING: \$(awk -F'\\t' '\$1 == "message" {print \$2}' \$CHECK)"
            fi
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # A stub run with real reads still goes by their platform and the install.
    . ./${cyrius_sh}
    CHECK=${meta.id}_cyp2d6_depth_check.tsv
    [ ! -s ${bam} ] || og pgx cyp2d6-check --bam ${bam} --out \$CHECK
    if [ -e \$CHECK ]; then
        printf 'Sample\\tGenotype\\tFilter\\n${prefix}\\tNone\\tnot_run_long_reads\\n' > ${prefix}_cyp2d6.tsv
    else
        printf 'metric\\tvalue\\nstatus\\tok\\nmessage\\tstub\\n' > \$CHECK
        printf 'Sample\\tGenotype\\tFilter\\n${prefix}\\t*1/*1\\tPASS\\n' > ${prefix}_cyp2d6.tsv
        [ -n "${stamp}" ] || cyrius_not_installed "${prefix}" ${prefix}_cyp2d6.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
