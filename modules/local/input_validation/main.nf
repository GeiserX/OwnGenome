/*
 * Gate supplied files before they enter the analysis channels.
 * The shared checker is staged so local and container runs use the same code.
 */

process GVCF_PRECHECK {
    tag "$meta.id"
    label 'process_single'
    stageInMode 'copy'

    input:
    tuple val(meta), path(vcf, stageAs: 'variants/*'), path(vcf_index, stageAs: 'variants/*'),
          path(gvcf, stageAs: 'companion/*'), path(gvcf_index, stageAs: 'companion/*'), path(provenance)
    path reference_fai
    path validator

    // The staged inputs include companion/. Publish the filenames under checked/.
    output:
    tuple val(meta), path("checked/${gvcf.name.tokenize('/').last()}"),
          path("checked/${gvcf.name.tokenize('/').last()}.${gvcf_index.name.tokenize('.').last()}"), emit: gvcf
    tuple val(meta), path(vcf, includeInputs: true), path(vcf_index, includeInputs: true), emit: vcf
    path "versions.yml", emit: versions

    script:
    def index_type = gvcf_index.name.endsWith('.csi') ? 'csi' : 'tbi'
    """
    bash "${validator}" check-pair "${reference_fai}" "${provenance}" "${vcf}" "${vcf_index}" "${gvcf}" "${gvcf_index}"
    mkdir checked
    bash "${validator}" normalize "${gvcf}" "${reference_fai}" gVCF "checked/${gvcf.name.tokenize('/').last()}" ${index_type}
    if [ ! -e "checked/${gvcf.name.tokenize('/').last()}" ]; then
        ln -s "\$PWD/${gvcf}" "checked/${gvcf.name.tokenize('/').last()}"
        ln -s "\$PWD/${gvcf_index}" "checked/${gvcf.name.tokenize('/').last()}.${index_type}"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir checked
    touch "checked/${gvcf.name.tokenize('/').last()}" "checked/${gvcf.name.tokenize('/').last()}.${gvcf_index.name.tokenize('.').last()}"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process ALIGNMENT_PRECHECK {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(alignment), path(index)
    path reference
    path reference_fai
    path reference_dict
    path validator

    output:
    tuple val(meta), path(alignment, includeInputs: true), path(index, includeInputs: true), emit: alignment
    path "versions.yml", emit: versions

    script:
    def dict = reference_dict ?: ''
    """
    bash "${validator}" alignment "${alignment}" "${reference}" "${reference_fai}" "${dict}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
 * A samplesheet row that gives an alignment and a VCF: both must be one
 * person. input-validation.sh identity, a genotype concordance check, reads
 * up to 2000 of the VCF's autosomal 0/1 and 1/1 SNPs in the alignment. More
 * than 20% of them with another genotype stops the run; fewer than 100 sites
 * with 10 reads cannot tell, and the table says `unverified`. The cutoffs are
 * pipeline heuristics. main.nf holds the row's VCF until the table is
 * written, warns on `unverified`, and gives the status and counts to
 * HTML_REPORT, which writes them to run_manifest.tsv for the report's head.
 */
process BAM_VCF_IDENTITY {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(bam), path(bai), path(vcf, stageAs: 'given/*'), path(vcf_index, stageAs: 'given/*')
    path reference
    path reference_fai  // staged beside the FASTA
    path validator

    output:
    tuple val(meta), path("${meta.id}.bam_vcf_identity.tsv"), emit: identity
    path "versions.yml", emit: versions

    script:
    """
    bash "${validator}" identity "${bam}" "${vcf}" "${reference}" "${reference_fai}" "${meta.id}.bam_vcf_identity.tsv"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'status\\tcounted_sites\\tdiscordant_sites\\nsame\\t0\\t0\\n' > "${meta.id}.bam_vcf_identity.tsv"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
