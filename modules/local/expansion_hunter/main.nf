/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    EXPANSION_HUNTER — Short tandem repeat (STR) expansion detection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Screens for pathogenic repeat expansions: Huntington's, Fragile X,
    Friedreich's ataxia, ALS/FTD, SCAs, myotonic dystrophy, etc.
    Runs on --expansion_catalog: run-all.sh passes STRchive's 82 disease loci
    (reference/strchive-<version>/catalog.json, built by setup.sh with
    og str catalog) when setup.sh installed it, else the 31-locus
    GRCh38 catalog bundled in the image (EH_CATALOG=bundled picks that one).
    STRANGER takes the same catalog.

    Short reads only: a BAM whose read groups say PL:PACBIO or PL:ONT
    (og longread platform) gets no run and <id>_eh_not_run.txt instead,
    which the report reads; STRANGER then gets nothing for the sample.

    Equivalent to: scripts/09-expansion-hunter.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process EXPANSION_HUNTER {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/expansion_hunter" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(bam), path(bai)
    path(reference)
    path(reference_fai)
    path(variant_catalog, stageAs: 'input_catalog.json')   // never the name of the copy below

    output:
    tuple val(meta), path("*.vcf"),    emit: vcf, optional: true
    tuple val(meta), path("*.json"),   emit: json, optional: true
    tuple val(meta), path("*_eh_not_run.txt"), emit: not_run, optional: true
    tuple val(meta), path("*_realigned.bam"), emit: bamlet, optional: true
    path "versions.yml",               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def sex_flag = meta.sex ? "--sex ${meta.sex}" : ""
    """
    # Short reads only (step 09 does the same): ExpansionHunter sizes a
    # repeat from reads of one fixed length, so its sizes from PacBio or
    # Oxford Nanopore reads are not valid.
    long_reads=\$(og longread platform ${bam})
    if [ -n "\$long_reads" ]; then
        echo "not run: long reads (PL:\${long_reads// /, PL:}); ExpansionHunter sizes repeats from short reads" > ${prefix}_eh_not_run.txt
        cat ${prefix}_eh_not_run.txt
    else
        ExpansionHunter \\
            --reads ${bam} \\
            --reference ${reference} \\
            --variant-catalog ${variant_catalog} \\
            --output-prefix ${prefix}_eh \\
            --threads ${task.cpus} \\
            ${sex_flag}
        # The VCF and JSON are optional outputs only for the case above.
        for f in ${prefix}_eh.vcf ${prefix}_eh.json; do
            [ -s "\$f" ] || { echo "ERROR: ExpansionHunter wrote no \$f" >&2; exit 1; }
        done

        # The catalog that ran, published beside the VCF as step 09 does, so a
        # later scripts/09b-stranger.sh grades with the same loci and thresholds.
        cp ${variant_catalog} ${prefix}_eh_catalog.json
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        expansionhunter: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_eh.vcf ${prefix}_eh.json ${prefix}_eh_catalog.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        expansionhunter: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
