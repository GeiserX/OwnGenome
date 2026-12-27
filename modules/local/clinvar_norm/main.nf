/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ClinVar normalised once per run, for CLINVAR_SCREEN
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The ClinVar pathogenic subset split into one record per ALT and
    left-aligned against the reference, as CLINVAR_SCREEN normalises each
    sample's calls: bcftools isec matches identical REF and ALT only, so both
    sides must be normalised the same way.

    It reads only the contigs of the two ClinVar files (the P/LP file and,
    with --clinvar_conflicting, the conflicting subset) that the reference
    has: bcftools norm stops at the first record whose contig the reference
    lacks (ClinVar's NT_ contigs). That depends on ClinVar and the reference
    alone, so one task serves every sample of the run. The contigs come from the
    records, because an index older than its file can leave one out.

    ClinVar, the reference and their indexes are staged inputs, each with
    its digest, so Nextflow runs this task again for another release or
    reference, even one replaced at the same path, size and time, and a
    resumed run reuses it only for the same content. Nothing is read from
    beside the source file: a copy kept there can be older than the release it
    sits next to (docs/design/cache-keys.md, listed case 2).

    A file given as a URL (https, s3 and so on) has no digest: the digest
    would download it on the launch host. Its id is then 'remote', Nextflow
    keys it on its address, size and time, and og cache verify leaves it out.

    A digest names the bytes at launch, and a staged file is a link to the
    file as it is when the task reads it. So the task starts with og cache
    verify, which fails when a staged file is no longer the one its digest
    names, and ends with og cache verify --unchanged, which fails when one
    changed while it ran. A failed task is never cached: the next -resume
    runs it again on the file then on disk (docs/design/cache-keys.md,
    "Operating assumptions", rule 3).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CLINVAR_NORM {
    tag "${clinvar.name}"
    label 'process_single'

    input:
    // Each file with its digest: Nextflow keys a staged file on its path,
    // size and time, so the digest makes a file replaced at the same path,
    // size and time a new task (docs/design/cache-keys.md).
    tuple val(clinvar_id), path(clinvar)
    tuple val(clinvar_index_id), path(clinvar_index)
    tuple val(reference_id), path(reference)
    tuple val(reference_fai_id), path(reference_fai)
    // The conflicting subset adds its own contigs; '', [], '', [] without one.
    tuple val(conflicting_id), path(conflicting, stageAs: 'clinvar_conflicting_plp.vcf.gz'), val(conflicting_index_id), path(conflicting_index, stageAs: 'clinvar_conflicting_plp.vcf.gz.tbi')

    output:
    tuple path("clinvar_norm.vcf.gz"), path("clinvar_norm.vcf.gz.tbi"), emit: norm
    path "versions.yml",                                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def has_conflicting = conflicting ? 'yes' : 'no'
    def conflicting_pairs = conflicting ? "${conflicting_id} ${conflicting} ${conflicting_index_id} ${conflicting_index}" : ''
    """
    set -euo pipefail
    # Each file with the digest of the launch. A remote file has none to check.
    set -- ${clinvar_id} ${clinvar} ${clinvar_index_id} ${clinvar_index} \\
        ${reference_id} ${reference} ${reference_fai_id} ${reference_fai} ${conflicting_pairs}
    CHECKED=()
    while [ \$# -gt 0 ]; do
        [ "\$1" = remote ] || CHECKED+=("\$1" "\$2")
        shift 2
    done
    if [ "\${#CHECKED[@]}" -gt 0 ]; then og cache verify "\${CHECKED[@]}"; fi
    cut -f1 ${reference_fai} | sort -u > ref_contigs.txt
    bcftools query -f '%CHROM\\n' ${clinvar} | uniq | sort -u > clinvar_contigs.txt
    comm -12 clinvar_contigs.txt ref_contigs.txt > plp_keep.txt
    # No contig in common would normalise an empty copy, and every screen
    # would find no hits that look clean: stop, as step 06 does.
    if [ ! -s plp_keep.txt ]; then
        echo "ERROR: ${clinvar} and ${reference} have no contig name in common." >&2
        echo "  Reference contigs: \$(awk 'NR <= 3' ref_contigs.txt | paste -sd' ' -) ..." >&2
        echo "  ClinVar contigs:   \$(awk 'NR <= 3' clinvar_contigs.txt | paste -sd' ' -) ..." >&2
        if ! grep -q '^chr' clinvar_contigs.txt; then
            echo "  The ClinVar file is not chr-named: use clinvar_pathogenic_chr.vcf.gz from scripts/setup.sh." >&2
        fi
        exit 1
    fi
    # The same contigs as CLINVAR_SCREEN's own list, so a conflicting record on a
    # contig the P/LP file has no record on is still screened.
    cp plp_keep.txt clinvar_keep.txt
    if [ "${has_conflicting}" = yes ]; then
        bcftools query -f '%CHROM\\n' clinvar_conflicting_plp.vcf.gz | uniq | sort -u \\
            | comm -12 - ref_contigs.txt | sort -u - plp_keep.txt > clinvar_keep.txt
    fi
    # Targets with a constant end: a header without contig lengths cannot shorten them
    awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' clinvar_keep.txt > clinvar_targets.tsv
    bcftools view -T clinvar_targets.tsv -Ou ${clinvar} \\
        | bcftools norm -m -any -c w -f ${reference} -Oz -o clinvar_norm.vcf.gz -
    bcftools index -t clinvar_norm.vcf.gz
    if [ "\${#CHECKED[@]}" -gt 0 ]; then og cache verify --unchanged; fi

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
