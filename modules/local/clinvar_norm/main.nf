/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ClinVar normalised once per run, for CLINVAR_SCREEN
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The ClinVar pathogenic subset split into one record per ALT and
    left-aligned against the reference, as CLINVAR_SCREEN normalises each
    sample's calls: bcftools isec matches identical REF and ALT only, so both
    sides must be normalised the same way.

    It reads only ClinVar's contigs that the reference has: bcftools norm
    stops at the first record whose contig the reference lacks (ClinVar's
    NT_ contigs). That depends on ClinVar and the reference alone, so one task
    serves every sample of the run.

    ClinVar and the reference are staged inputs, so Nextflow runs this task
    again for another release or reference, and a resumed run reuses it only
    for the same files. Nothing is read from beside the source file: a copy
    kept there can be older than the release it sits next to
    (docs/design/cache-keys.md, listed case 2).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CLINVAR_NORM {
    tag "${clinvar.name}"
    label 'process_single'

    input:
    path(clinvar)
    path(clinvar_index)
    path(reference)
    path(reference_fai)

    output:
    tuple path("clinvar_norm.vcf.gz"), path("clinvar_norm.vcf.gz.tbi"), emit: norm
    path "versions.yml",                                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail
    cut -f1 ${reference_fai} | sort -u > ref_contigs.txt
    bcftools index -s ${clinvar} | awk '\$3 > 0 { print \$1 }' | sort -u > clinvar_contigs.txt
    # Targets with a constant end: a header without contig lengths cannot shorten them
    comm -12 clinvar_contigs.txt ref_contigs.txt | awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' > clinvar_targets.tsv
    bcftools view -T clinvar_targets.tsv -Ou ${clinvar} \\
        | bcftools norm -m -any -c w -f ${reference} -Oz -o clinvar_norm.vcf.gz -
    bcftools index -t clinvar_norm.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch clinvar_norm.vcf.gz clinvar_norm.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
