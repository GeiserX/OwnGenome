/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DUPHOLD — Annotate structural variants with depth-based quality metrics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Adds per-sample FORMAT fields DHFC (depth fold-change against the
    chromosome), DHBFC (against GC-matched bins) and DHFFC (against the
    flanking regions) to an SV VCF.

    Two processes:
      1. DUPHOLD         — duphold image, annotation only    -> sv_duphold/
      2. DUPHOLD_FILTER  — bcftools image, flags DEL/DUP up to 300 bp.
                           Above 300 bp drops DELs with DHFFC >= 0.7 and
                           DUPs with DHBFC <= 1.3 (duphold's recommended
                           cut-offs; 2.6 for a man's DUP in the
                           pseudoautosomal regions); other types and records
                           without a value are kept           -> sv_filtered/

    Equivalent to: scripts/15-duphold.sh, which writes both files under
    duphold/ with the same filter expression
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process DUPHOLD {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/sv_duphold" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(sv_vcf), path(bam), path(bai)
    path(reference)
    path(reference_fai)

    output:
    tuple val(meta), path("${meta.id}_sv_duphold.vcf"), emit: annotated_vcf
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    duphold \\
        -v ${sv_vcf} \\
        -b ${bam} \\
        -f ${reference} \\
        -o ${meta.id}_sv_duphold.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        duphold: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_sv_duphold.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        duphold: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process DUPHOLD_FILTER {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/sv_filtered" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(annotated_vcf)

    output:
    tuple val(meta), path("${meta.id}_sv_filtered.vcf.gz"),     emit: filtered_vcf
    tuple val(meta), path("${meta.id}_sv_filtered.vcf.gz.tbi"), emit: filtered_vcf_index
    tuple val(meta), path("${meta.id}_sv_filtered.log"),        emit: log
    path "versions.yml",                                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def tagSmall = file("${projectDir}/scripts/lib/duphold-small.awk", checkIfExists: true).text
    """
    awk '${tagSmall}' ${annotated_vcf} > tagged.vcf
    # Above 300 bp, deletions keep only when the depth drop against the flanks is real
    # (DHFFC < 0.7); duplications only when the gain against GC-matched bins
    # is real (DHBFC > 1.3). Missing values compare false, so those records stay.
    # In a man, a duplication with at least half of its bases in the
    # pseudoautosomal regions needs DHBFC > 2.6: he has two copies there and one
    # of the rest of chrX, so normal depth reads about 2.
    SEX='${meta.sex ?: ''}'
    DEL_DROP='(INFO/DH_SMALL=0 && INFO/SVTYPE="DEL" && FMT/DHFFC[0] >= 0.7)'
    DUP_DROP='(INFO/DH_SMALL=0 && INFO/SVTYPE="DUP" && FMT/DHBFC[0] <= 1.3)'
    if [ "\$SEX" = male ]; then
      # POS-END has at least half of its bases in a region s-e when
      # |POS - s| + |END - e| <= e - s; the regions are assets/par_grch38.bed's.
      IN_PAR='(CHROM="chrX" || CHROM="chrY") && ABS(POS-10000) + ABS(INFO/END-2781479) <= 2771479'
      IN_PAR="(\${IN_PAR}) || (CHROM=\\"chrX\\" && ABS(POS-155701382) + ABS(INFO/END-156030895) <= 329513)"
      IN_PAR="\${IN_PAR} || (CHROM=\\"chrY\\" && ABS(POS-56887902) + ABS(INFO/END-57217415) <= 329513)"
      DUP_DROP="\${DUP_DROP} || (INFO/DH_SMALL=0 && INFO/SVTYPE=\\"DUP\\" && FMT/DHBFC[0] <= 2.6 && (\${IN_PAR}))"
    fi
    FILTER_EXPR="\${DEL_DROP} || \${DUP_DROP}"
    bcftools view \\
        -e "\$FILTER_EXPR" \\
        tagged.vcf -Oz -o ${meta.id}_sv_filtered.vcf.gz
    bcftools index -t ${meta.id}_sv_filtered.vcf.gz

    N_IN=\$(bcftools view -H tagged.vcf | wc -l)
    N_OUT=\$(bcftools view -H ${meta.id}_sv_filtered.vcf.gz | wc -l)
    N_DEL=\$(bcftools view -H -i "\$DEL_DROP" tagged.vcf | wc -l)
    N_DUP=\$(bcftools view -H -i "\$DUP_DROP" tagged.vcf | wc -l)
    {
        echo "duphold filter for ${meta.id}: kept \${N_OUT} of \${N_IN} records"
        echo "  removed \${N_DEL} DEL with DHFFC >= 0.7 and \${N_DUP} DUP with DHBFC <= 1.3 (2.6 in a man's pseudoautosomal regions)"
        if [ "\${N_OUT}" -eq "\${N_IN}" ]; then
            echo "  nothing removed: no DEL or DUP failed the depth check"
        fi
    } | tee ${meta.id}_sv_filtered.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_sv_filtered.vcf.gz ${meta.id}_sv_filtered.vcf.gz.tbi ${meta.id}_sv_filtered.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
