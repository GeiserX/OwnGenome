/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Y_STR — Y-STR repeat counts (FamilyTreeDNA's Y-111 markers) with HipSTR
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Opt-in ('y_str' in --tools). Runs on male samples only:
    workflows/bam_analysis.nf passes the BAMs whose sex is male, the sex
    INDEXCOV has checked against the reads.

    One task: og y str-bed (bin/og) writes HipSTR's region file from
    assets/ystr_panel.tsv, HipSTR genotypes those chrY regions, and og y
    str-report writes the table in
    FamilyTreeDNA's order and its CSV. Multi-copy markers and repeats
    longer than the reads can span (og bam read-length: the longest of
    the BAM's first primary reads) are listed as not callable.

    Equivalent to: scripts/45-y-str.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process Y_STR {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/y_str" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(bam), path(bai)
    path(reference)
    path(reference_fai)
    path(panel)        // assets/ystr_panel.tsv

    output:
    tuple val(meta), path("${meta.id}_y_str.tsv"), emit: table
    tuple val(meta), path("${meta.id}_y_str.csv"), emit: csv
    tuple val(meta), path("${meta.id}_y_str.vcf.gz"), path("${meta.id}_y_str.log"), emit: calls
    path "versions.yml",                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    og y str-bed --panel ${panel} --out regions.bed
    HipSTR --bams ${bam} --fasta ${reference} --regions regions.bed --str-vcf ${meta.id}_y_str.vcf.gz \\
        --bam-samps ${meta.id} --bam-libs ${meta.id} --haploid-chrs chrY --def-stutter-model --min-reads 5 \\
        --max-str-len 150 --output-filters --log ${meta.id}_y_str.log
    read_length=\$(og bam read-length ${bam})
    og y str-report --panel ${panel} --vcf ${meta.id}_y_str.vcf.gz --log ${meta.id}_y_str.log \\
        --tsv ${meta.id}_y_str.tsv --csv ${meta.id}_y_str.csv --read-length \$read_length

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hipstr: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'order\\tpanel\\tmarker\\tcount\\tconfidence\\treads\\tstutter_reads\\tflank_indel_reads\\tq\\tnote\\n1\\tY-12\\tDYS393\\t\\tno call\\t\\t\\t\\t\\tstub\\n' > ${meta.id}_y_str.tsv
    printf 'marker,value,confidence,scale\\nDYS393,,no call,\\n' > ${meta.id}_y_str.csv
    touch ${meta.id}_y_str.vcf.gz ${meta.id}_y_str.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hipstr: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
