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
    def vcf_index_type = vcf_index.name.endsWith('.csi') ? 'csi' : 'tbi'
    def g = gvcf.name.tokenize('/').last()
    def v = vcf.name.tokenize('/').last()
    """
    # The user's indexes are never read (VCF_PRECHECK says why): both are built
    # here from the data before the checks read the contigs. The pair record
    # still binds the user's index files, as they were recorded.
    mkdir checked norm fresh
    ln -s "\$PWD/${vcf}" "fresh/${v}"
    if [ "${vcf_index_type}" = csi ]; then bcftools index -c "fresh/${v}"; else bcftools index -t "fresh/${v}"; fi
    ln -s "\$PWD/${gvcf}" "checked/${g}"
    if [ "${index_type}" = csi ]; then bcftools index -c "checked/${g}"; else bcftools index -t "checked/${g}"; fi
    bash "${validator}" check-pair "${reference_fai}" "${provenance}" "fresh/${v}" "${vcf_index}" "checked/${g}" "${gvcf_index}"
    bash "${validator}" normalize "checked/${g}" "${reference_fai}" gVCF "norm/${g}" ${index_type}
    if [ -e "norm/${g}" ]; then
        mv -f "norm/${g}" "checked/${g}"
        mv -f "norm/${g}.${index_type}" "checked/${g}.${index_type}"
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

    // call_model: the DeepVariant model that will call a row with no VCF, or
    // '' for a row that brings its VCF. The checker refuses a long-read BAM
    // (by its @RG or @PG lines) that a short-read model would call, and a file
    // samtools quickcheck refuses, such as one a copy cut short.
    input:
    tuple val(meta), path(alignment), path(index), val(call_model)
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
    bash "${validator}" alignment "${alignment}" "${reference}" "${reference_fai}" "${dict}" "${call_model}"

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
