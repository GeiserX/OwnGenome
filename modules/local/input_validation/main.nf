/*
 * Gate supplied files before they enter the analysis channels.
 * The shared checker is staged so local and container runs use the same code.
 */

process INTAKE_FORMAT {
    // The intake gate (workflows/intake.nf): every BAM, CRAM, VCF and
    // gVCF a samplesheet row gives comes here once, before any other task
    // reads it. og reads the file's bytes and refuses a file whose bytes
    // are another format than its column claims; a refusal names the
    // samplesheet row and column only. It emits the role it read, which
    // every later step routes on, with the row and column for messages.
    tag "row ${row}"
    label 'process_single'

    input:
    tuple val(meta), val(row), val(column), path(input, stageAs: 'intake/*'), path(index, stageAs: 'intake/*')

    output:
    tuple val(meta), val(row), val(column), env('ROLE'), path(input, includeInputs: true), path(index, includeInputs: true), emit: input
    path "versions.yml", emit: versions

    script:
    """
    # og is on every task's PATH from bin/.
    ROLE=\$(og identity format --role "${column}" --row "${row}" --column "${column}" --input "${input}" |
        awk -F'\t' '\$1 == "format" { print \$2 }')
    [ -n "\$ROLE" ]

    og_tree=\$(og --tree-hash)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: \$og_tree
    END_VERSIONS
    """

    stub:
    """
    ROLE=${column}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

process GVCF_PRECHECK {
    tag "${at}"
    label 'process_single'
    stageInMode 'copy'

    input:
    tuple val(meta), val(at), path(vcf, stageAs: 'variants/*'), path(vcf_index, stageAs: 'variants/*'),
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
    export OG_INPUT_AT='${at}'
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
    tag "${at}"
    label 'process_single'

    input:
    tuple val(meta), val(at), val(role), path(alignment), path(index)
    path reference
    path reference_fai
    path reference_dict
    path validator

    output:
    tuple val(meta), val(role), path(alignment, includeInputs: true), path(index, includeInputs: true), emit: alignment
    path "versions.yml", emit: versions

    script:
    def dict = reference_dict ?: ''
    // `role` is the one INTAKE_FORMAT read from the file's bytes.
    """
    export OG_INPUT_AT='${at}'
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
