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
    label 'process_low'
    cache 'deep'

    input:
    tuple val(meta), path(alignment, stageAs: 'source/*'), path(index, stageAs: 'index/*'),
          val(call_model), val(has_vcf), val(policy), path(decode, stageAs: 'decode/*'), path(installed, stageAs: 'installed/*')
    path(reference, stageAs: 'target/*')
    path(reference_fai, stageAs: 'target/*')
    path(reference_dict, stageAs: 'dict/*')
    path validator
    path(recipe, stageAs: 'recipe/*')

    output:
    tuple val(meta), path('route.tsv'), emit: alignment
    path "versions.yml", emit: versions

    script:
    """
    ref=(target/*)
    bash input-validation.sh classify source/* "\${ref[0]}" "\${ref[0]}.fai" "" "${call_model}" "${policy.model}" > verdict
    test "\$(wc -l < verdict)" = 1
    if grep -qx match verdict; then
        echo match > route.tsv
    else
        grep -q '^recover[[:space:]].' verdict
        cat verdict >&2
        if ${has_vcf}; then
            echo 'The VCF belongs to another or unverified alignment. Choose BAM or CRAM alone to realign and call into an empty results folder, or choose VCF-only Path C.' >&2
            exit 1
        fi
        digest() { sha256sum "\$@" | cut -d' ' -f1; }
        src=\$(digest source/*)
        target_sha=\$(digest target/* | sha256sum | cut -d' ' -f1)
        # An installed index is usable only with a complete, current receipt.
        proof=-
        if [ -d installed ]; then
            receipt=(installed/*.realign.sha256)
            prefix=\${receipt[0]%.realign.sha256}
            . recipe/versions.env
            if [ '${policy.aligner}' = bwamem2 ]; then
                parts=(.0123 .amb .ann .pac .bwt.2bit.64)
                printf '%s\\n' "\$BWAMEM2_IMAGE" mem-K100000000 > expected
                expected_md5=\$(md5sum "\${ref[0]}" | cut -d' ' -f1)
                recorded_md5=\$(cat "\$prefix.bwa-mem2.md5")
                test "\$expected_md5" = "\$recorded_md5" || echo stale >> expected
            else
                parts=('')
                printf '%s\\n' "\$MINIMAP2_IMAGE" sr > expected
            fi
            digest target/* >> expected
            for x in "\${parts[@]}"; do digest "\$prefix\$x" >> expected; done
            if cmp -s expected "\${receipt[0]}"; then proof=\$(digest expected); fi
        fi
        key=\$({
            printf '%s\\n' realign-nf-v1 '${meta.id}' '${policy.kind}' '${policy.aligner}' '${policy.trim}' '${policy.fetch}' "\$src" "\$proof"
            og --tree-hash
            echo "\$target_sha"
            digest input-validation.sh recipe/*
            if [ -d decode ]; then digest decode/*; fi
        } | sha256sum | cut -d' ' -f1)
        printf 'recover\\t%s\\t%s\\t%s\\t%s\\n' "\$key" "\$src" "\$proof" "\$target_sha" > route.tsv
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    def mismatch = meta.id in ['stub_realign', 'stub_refget', 'stub_hit']
    def target_sha = 'd' * 64
    def key = (meta.id == 'stub_hit' ? 'a' : meta.id == 'stub_refget' ? 'b' : 'c') * 64
    """
    echo '${mismatch ? "recover\t${key}\t${key}\t-\t${target_sha}" : "match"}' > route.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
