/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Mitochondrial Haplogroup — Determine maternal lineage from mtDNA variants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The chrM calls haplogrep3 reads are MITO_VARIANTS' Mutect2 calls when
    mito_variants ran for the sample (passing alleles, one per record),
    else the chrM records of the sample's
    VCF; MITO_EXTRACT_CHRM writes either, and <id>_chrM.fasta, the
    sample's mtDNA sequence (the file YFull's mtDNA analysis reads; nothing
    is uploaded). MITO_HAPLOGROUP classifies them with haplogrep3;
    HAPLOCHECK looks for a second haplogroup in the Mutect2 allele fractions
    (contamination).

    Equivalent to: scripts/12-mito-haplogroup.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { jvmXmx } from '../jvm_heap'

process MITO_EXTRACT_CHRM {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode, overwrite: true, pattern: "*_chrM.fasta"

    input:
    // source: 'mutect2' (MITO_VARIANTS' chrM calls, index not needed) or
    // 'vcf' (the sample's VCF with its index); bam and bai: the sample's
    // BAM, or [] for a sample without one
    tuple val(meta), path(vcf), path(vcf_index), val(source), path(bam), path(bai)
    path(reference)
    path(reference_fai)
    path(allele_filter)
    path(depth_mask)

    output:
    tuple val(meta), path("*_chrM.vcf.gz"), path("*_chrM.vcf.gz.tbi"), emit: chrm_vcf, optional: true
    tuple val(meta), path("${meta.id}_chrM.fasta"),                    emit: fasta, optional: true
    path "versions.yml",                                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def extract = source == 'mutect2'
        ? "gzip -dc ${vcf} | awk -f ${allele_filter} | bcftools norm -m-any -Ou | bcftools view -i 'INFO/OG_MITO_PASS=1' -Ou | bcftools annotate -x INFO/OG_MITO_PASS -Oz -o ${meta.id}_chrM.vcf.gz"
        : "bcftools view -r chrM ${vcf} -Oz -o ${meta.id}_chrM.vcf.gz"
    // The FASTA, as in scripts/12-mito-haplogroup.sh: the reference chrM with
    // the majority alleles (Mutect2 AF >= 0.5, or a haploid or homozygous ALT call of the VCF); -H A
    // writes the ALT of a kept call, never an IUPAC code. With the BAM, a
    // position with fewer than 10 reads is N; without it, a position without
    // a call reads as the reference, and the record is named
    // <id>_chrM_reference_filled with why. No kept call (no record, or no-calls
    // only): no FASTA. A chip (array) VCF from chip-to-vcf.sh types too few
    // chrM positions for a haplogroup (docs/chip-data-guide.md), so the step
    // writes nothing for it and haplogrep3 does not run.
    def keep = source == 'mutect2' ? 'FMT/AF>=0.5' : 'GT="A" || GT="AA"'
    def has_bam = bam ? 'true' : ''
    """
    set -o pipefail
    CHIP=0
    if [ "${source}" = vcf ]; then
        CHIP=\$(bcftools view -h ${vcf} | grep -Fxc '##source=OwnGenome-chip-to-vcf' || true)
    fi
    if [ "\$CHIP" != 0 ]; then
        echo "mtDNA haplogroup: skipped (${vcf} is a chip (array) export, which types too few chrM positions; docs/chip-data-guide.md)" >&2
    else
    ${extract}
    bcftools index -t ${meta.id}_chrM.vcf.gz

    read -r LEN OFF LB LW < <(awk -F'\\t' '\$1 == "chrM" { print \$2, \$3, \$4, \$5 }' ${reference_fai}) || true
    [ -n "\${LEN:-}" ] || { echo "ERROR: no chrM in ${reference_fai}" >&2; exit 1; }
    { echo ">chrM"; dd if="\$(readlink -f ${reference})" bs=1 skip="\$OFF" count="\$((LEN + (LEN + LB - 1) / LB * (LW - LB)))" status=none; } > chrM_ref.fa
    if [ "\$(bcftools view -H -i '${keep}' ${meta.id}_chrM.vcf.gz | wc -l)" -eq 0 ]; then
        echo "mtDNA FASTA: not written (no chrM call to apply: no record, only no-calls, or no majority allele)" >&2
    else
        mask=()
        FASTA_ID="${meta.id}_chrM"
        if [ -n "${has_bam}" ]; then
            bcftools mpileup -f ${reference} -r chrM -q 20 -Q 10 -B -a FORMAT/DP -Ou '${bam}##idx##${bai}' \
                | bcftools query -f '%POS\\t[%DP]\\n' \
                | awk -v len="\$LEN" -v min=10 -v chrom=chrM -f ${depth_mask} > chrM_mask.bed
            mask=(--mask chrM_mask.bed)
        else
            echo "mtDNA FASTA: no BAM, so a position without a call reads as the reference, read or not; the record is named ${meta.id}_chrM_reference_filled" >&2
            FASTA_ID="${meta.id}_chrM_reference_filled read depth unknown (no BAM): a position without a call is the reference base, whether reads covered it or not"
        fi
        bcftools consensus -f chrM_ref.fa \${mask[@]+"\${mask[@]}"} -H A -i '${keep}' ${meta.id}_chrM.vcf.gz \
            | awk -v n="\$FASTA_ID" 'NR == 1 { print ">" n; next } 1' > ${meta.id}_chrM.fasta
    fi
    rm -f chrM_ref.fa chrM_mask.bed
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_chrM.vcf.gz
    touch ${meta.id}_chrM.vcf.gz.tbi
    printf '>${meta.id}_chrM\\nN\\n' > ${meta.id}_chrM.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process MITO_HAPLOGROUP {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(chrm_vcf), path(chrm_vcf_index)

    output:
    tuple val(meta), path("*_haplogroup.txt"), emit: haplogroup
    path "versions.yml",                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The wrapper starts Java with -Xmx10G whatever the task's memory; only
    // _JAVA_OPTIONS, which the JVM reads after the command line, overrides it.
    def xmx = jvmXmx(task.memory)
    """
    export _JAVA_OPTIONS="${xmx}"
    # The pinned Bioconda build uses the config and trees beside its jar
    # when the task directory has no haplogrep3.yaml. Stay in the task
    # directory, with no network, as the image smoke test does.
    haplogrep3 classify \\
        --tree phylotree-fu-rcrs@1.2 \\
        --hetLevel 0.9 \\
        --input "${chrm_vcf}" \\
        --output "${meta.id}_haplogroup.txt" \\
        --extend-report
    # The called haplogroup and the reports' note under it, or "not called"
    # and no note, as step 12 prints them (bin/haplogrep3-call): never the
    # table's other columns.
    if [ -f "${meta.id}_haplogroup.txt" ]; then awk -f "\$(command -v haplogrep3-call)" "${meta.id}_haplogroup.txt"; fi
    REPORTED=\$( { haplogrep3 --version 2>&1 || true; } | awk '!v && match(\$0, /[0-9]+\\.[0-9]+(\\.[0-9]+)*/) { v = substr(\$0, RSTART, RLENGTH) } END { print (v != "" ? v : "unknown") }')

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        haplogrep3_reported: \${REPORTED}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_haplogroup.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplogrep3: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}


process HAPLOCHECK {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/mito" }, mode: params.publish_dir_mode, overwrite: true

    input:
    tuple val(meta), path(chrm_vcf), path(chrm_vcf_index)

    output:
    tuple val(meta), path("${meta.id}_haplocheck.txt"), emit: report
    // Only the raw report (--raw) names the major and minor haplogroups.
    tuple val(meta), path("${meta.id}_haplocheck.raw.txt"), emit: raw
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The wrapper sets no heap: JAVA_TOOL_OPTIONS gives it one.
    def xmx = jvmXmx(task.memory)
    """
    JAVA_TOOL_OPTIONS="${xmx}" haplocheck --raw --out ${meta.id}_haplocheck.txt ${chrm_vcf}
    [ -s ${meta.id}_haplocheck.txt ] || { echo "ERROR: haplocheck wrote no report" >&2; exit 1; }
    awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) { h = \$i; gsub(/"/, "", h); c[h] = i }; next }
        NR == 2 { s = \$c["Contamination Status"]; gsub(/"/, "", s)
                  if (s == "YES") print "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved." }' ${meta.id}_haplocheck.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplocheck: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_haplocheck.txt ${meta.id}_haplocheck.raw.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplocheck: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
