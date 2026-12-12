/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CYP2D6_DEPTH and PGX_CONSENSUS — what the BAM-based callers tell PharmCAT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CYP2D6_DEPTH runs mosdepth over CYP2D6 and two flanks, once for all reads
    and once for MAPQ >= 1, before pypgx or Cyrius calls copy number from
    depth. CYP2D6_PLATFORM first routes long reads away from both
    CYP2D6_DEPTH and CYRIUS. Short-read callers judge the two files with
    og pgx cyp2d6-check, which also refuses regions other than its own,
    so the copy of them below cannot drift unnoticed.

    PGX_CONSENSUS runs og pgx outside-calls: PharmCAT's outside-call file
    (HLA-A and HLA-B from T1K, with --hla_qc only when OptiType agrees;
    CYP2D6 only when pypgx and Cyrius agree and the
    depth check passed) and the consensus table that says what each caller
    said, the two written together or not at all. PHARMCAT reads the file
    with -po.

    Equivalent to: the depth check of scripts/32-pypgx.sh and
    scripts/21-cyrius.sh, and scripts/36-pgx-consensus.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// PyPGx alone also needs the route. Only a requested Cyrius publishes TSVs here.
// Run the same header check in stub workflows that supply a real BAM.
// The repository's empty stub inputs have no read groups to inspect.
process CYP2D6_PLATFORM {
    label 'process_single'
    publishDir { "${params.outdir}/${meta.id}/cyrius" }, mode: params.publish_dir_mode, pattern: '*.tsv'

    input:
    tuple val(meta), path(bam, stageAs: 'input.bam')
    val(run_cyrius)

    output:
    tuple val(meta), env('ROUTE'), emit: platform
    tuple val(meta), path("${meta.id}_cyp2d6.tsv"), emit: no_call, optional: true
    tuple val(meta), path("${meta.id}_cyp2d6_depth_check.tsv"), emit: depth_check, optional: true
    path "versions.yml", emit: versions

    script:
    """
    ROUTE=short
    if [ "${workflow.stubRun}" != true ] || [ -s input.bam ]; then
        og pgx cyp2d6-check --bam input.bam --out check.tsv
        if [ -s check.tsv ]; then
            grep -q '^status[[:space:]]unsupported_platform' check.tsv || exit 1
            ROUTE=long
            echo "NOTICE: CYP2D6 short-read callers skipped (unsupported_platform)"
            if [ "${run_cyrius}" = true ]; then
                mv check.tsv ${meta.id}_cyp2d6_depth_check.tsv
                printf 'Sample\\tGenotype\\tFilter\\n%s\\tNone\\tnot_run_long_reads\\n' "${meta.id}" > ${meta.id}_cyp2d6.tsv
            fi
        fi
    fi
    og_tree=stub
    if [ "${workflow.stubRun}" != true ]; then og_tree=\$(og --tree-hash); fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: \$og_tree
    END_VERSIONS
    """
}

process CYP2D6_DEPTH {
    tag "$meta.id"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.cyp2d6.q0.regions.bed.gz"), path("${meta.id}.cyp2d6.q1.regions.bed.gz"), emit: regions
    path "versions.yml",                                                                                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The regions of `og pgx cyp2d6-bed` (GRCh38, 0-based).
    """
    # Long reads: no short-read depth to measure (og writes the check only
    # for PL:PACBIO or PL:ONT read groups).
    og pgx cyp2d6-check --bam ${bam} --out platform_check.tsv
    if [ "\$(awk -F'\\t' '\$1 == "status" {print \$2}' platform_check.tsv 2>/dev/null)" = unsupported_platform ]; then
        echo "NOTICE: \$(awk -F'\\t' '\$1 == "message" {print \$2}' platform_check.tsv); CYP2D6 depth not measured"
        for q in 0 1; do : | gzip -c > "${meta.id}.cyp2d6.q\$q.regions.bed.gz"; done
    else
        printf 'chr22\\t42050000\\t42100000\\tflank\\nchr22\\t42123192\\t42132032\\tCYP2D6\\nchr22\\t42200000\\t42250000\\tflank\\n' \\
            > cyp2d6_regions.bed
        for q in 0 1; do
            mosdepth -n -c chr22 -t ${task.cpus} -Q "\$q" -b cyp2d6_regions.bed "${meta.id}.cyp2d6.q\$q" ${bam}
        done
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'chr22\\t42050000\\t42100000\\tflank\\t30\\nchr22\\t42123192\\t42132032\\tCYP2D6\\t20\\nchr22\\t42200000\\t42250000\\tflank\\t30\\n' \\
        | gzip -c > ${meta.id}.cyp2d6.q0.regions.bed.gz
    cp ${meta.id}.cyp2d6.q0.regions.bed.gz ${meta.id}.cyp2d6.q1.regions.bed.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process PGX_CONSENSUS {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/pgx_consensus" }, mode: params.publish_dir_mode

    input:
    // each file is [] when its step did not run for the sample
    tuple val(meta), path(hla_genotype), path(pypgx_summary), path(cyrius_tsv), path(depth_check), path(optitype_result)

    output:
    tuple val(meta), path("${meta.id}_outside_calls.tsv"), emit: calls
    tuple val(meta), path("${meta.id}_pgx_consensus.tsv"), emit: consensus
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = []
    if (hla_genotype)  { args << "--hla ${hla_genotype}" }
    if (pypgx_summary) { args << "--pypgx ${pypgx_summary}" }
    if (cyrius_tsv)    { args << "--cyrius ${cyrius_tsv}" }
    if (depth_check)   { args << "--depth-check ${depth_check}" }
    // --hla_qc: HLA-A and HLA-B pass only when OptiType agrees with T1K;
    // without its result (HLA_QC did not run for the sample) both are held back
    if (optitype_result) { args << "--optitype ${optitype_result}" }
    if (params.hla_qc)   { args << "--require-optitype" }
    """
    og pgx outside-calls \\
        --calls ${meta.id}_outside_calls.tsv \\
        --consensus ${meta.id}_pgx_consensus.tsv \\
        ${args.join(' ')}

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$og_tree" > versions.yml
    """

    stub:
    """
    if [ -n "${cyrius_tsv}" ] && grep -q not_installed "${cyrius_tsv}"; then
        og pgx outside-calls --cyrius ${cyrius_tsv} --calls ${meta.id}_outside_calls.tsv --consensus ${meta.id}_pgx_consensus.tsv
    elif [ -n "${depth_check}" ] && grep -q unsupported_platform "${depth_check}"; then
        og pgx outside-calls --depth-check ${depth_check} --calls ${meta.id}_outside_calls.tsv --consensus ${meta.id}_pgx_consensus.tsv
    else
        touch ${meta.id}_outside_calls.tsv
        printf 'Gene\\tResult\\tOutside_call\\tReason\\tEvidence\\n' > ${meta.id}_pgx_consensus.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}
