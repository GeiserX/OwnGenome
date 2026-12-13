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
    // every later step routes on, with the row and column for messages,
    // and a receipt (bin/og-intake-receipt): the row, the column, the role
    // and the sha256 of the file and its index. Every later intake task
    // checks the receipt before it reads the file, so a file that reaches
    // one without passing here stops the run.
    // The file is staged under a fixed name, and the original goes on as a
    // value: neither the sample nor the file's name is in the task script,
    // which Nextflow prints whole when a task fails.
    tag "row ${row}"
    label 'process_single'

    input:
    tuple val(meta), val(row), val(column), val(source), path(input, stageAs: 'in.data'), path(index, stageAs: 'in.index')

    output:
    tuple val(meta), val(row), val(column), env('ROLE'), val(source), path('in.receipt'), emit: input
    path "versions.yml", emit: versions

    script:
    """
    # og is on every task's PATH from bin/.
    ROLE=\$(og identity format --role "${column}" --row "${row}" --column "${column}" --input in.data |
        awk -F'\t' '\$1 == "format" { print \$2 }')
    [ "\$ROLE" = "${column}" ]
    og-intake-receipt write "${row}" "\$ROLE" in.data in.index in.receipt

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
    og-intake-receipt write "${row}" "\$ROLE" in.data in.index in.receipt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}

process CALLED_RECEIPT {
    // Verify the receipt written alongside the caller's outputs. Never
    // mint a receipt for an arbitrary pair routed into this process.
    tag "row ${row}"
    label 'process_single'

    input:
    tuple val(meta), val(row), path(vcf, stageAs: 'in.vcf.gz'), path(vcf_index, stageAs: 'in.vcf.gz.idx'),
          path(receipt, stageAs: 'caller.receipt')

    output:
    tuple val(meta), path('in.receipt'), emit: receipt
    path "versions.yml", emit: versions

    script:
    """
    og-intake-receipt check "${row}" called in.vcf.gz in.vcf.gz.idx caller.receipt
    cp caller.receipt in.receipt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    og-intake-receipt check "${row}" called in.vcf.gz in.vcf.gz.idx caller.receipt
    cp caller.receipt in.receipt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process GVCF_PRECHECK {
    // A row's VCF and its companion gVCF, staged under fixed names; their
    // names reach the script only through the environment. Both receipts
    // are checked first. The VCF copies (stageInMode copy) and the checked
    // gVCF leave under their own names, with their receipts.
    tag "samplesheet row ${row}, columns vcf and gvcf"
    label 'process_single'
    stageInMode 'copy'

    input:
    tuple val(meta), val(row), val(names), env('OG_VCF_NAME'), env('OG_GVCF_NAME'),
          path(vcf, stageAs: 'variants/in.vcf.gz'), path(vcf_index, stageAs: 'variants/in.vcf.gz.idx'), path(vcf_receipt, stageAs: 'in.vcf.receipt'),
          path(gvcf, stageAs: 'companion/in.g.vcf.gz'), path(gvcf_index, stageAs: 'companion/in.g.vcf.gz.idx'), path(gvcf_receipt, stageAs: 'in.gvcf.receipt'),
          path(provenance, stageAs: 'in.pair.tsv')
    path reference_fai
    path validator

    // names: the VCF's and the gVCF's file names, and their index types.
    output:
    tuple val(meta), path("checked/${names[1]}"), path("checked/${names[1]}.${names[3]}"), path('checked/in.receipt'), emit: gvcf
    tuple val(meta), path("variants/${names[0]}", includeInputs: true), path("variants/${names[0]}.${names[2]}", includeInputs: true),
          path('in.vcf.receipt', includeInputs: true), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    og-intake-receipt check ${row} vcf variants/in.vcf.gz variants/in.vcf.gz.idx in.vcf.receipt
    og-intake-receipt check ${row} gvcf companion/in.g.vcf.gz companion/in.g.vcf.gz.idx in.gvcf.receipt
    export OG_INPUT_AT='samplesheet row ${row}, columns vcf and gvcf'
    # Receipts and pair provenance bind the original indexes. Read contigs
    # using fresh indexes built from the checked data before normalization.
    mkdir checked norm fresh
    ln -s "\$PWD/variants/in.vcf.gz" fresh/in.vcf.gz
    ln -s "\$PWD/companion/in.g.vcf.gz" fresh/in.g.vcf.gz
    if [ "${names[2]}" = csi ]; then bcftools index -c fresh/in.vcf.gz; else bcftools index -t fresh/in.vcf.gz; fi
    if [ "${names[3]}" = csi ]; then bcftools index -c fresh/in.g.vcf.gz; else bcftools index -t fresh/in.g.vcf.gz; fi
    bash "${validator}" check-pair "${reference_fai}" in.pair.tsv fresh/in.vcf.gz variants/in.vcf.gz.idx fresh/in.g.vcf.gz companion/in.g.vcf.gz.idx
    bash "${validator}" normalize fresh/in.g.vcf.gz "${reference_fai}" gVCF norm/in.g.vcf.gz ${names[3]}
    if [ -e norm/in.g.vcf.gz ]; then
        mv norm/in.g.vcf.gz "checked/\$OG_GVCF_NAME"
        mv norm/in.g.vcf.gz.${names[3]} "checked/\$OG_GVCF_NAME.${names[3]}"
    else
        mv fresh/in.g.vcf.gz "checked/\$OG_GVCF_NAME"
        mv fresh/in.g.vcf.gz.${names[3]} "checked/\$OG_GVCF_NAME.${names[3]}"
    fi
    og-intake-receipt write ${row} gvcf "checked/\$OG_GVCF_NAME" "checked/\$OG_GVCF_NAME.${names[3]}" checked/in.receipt
    # The VCF copies leave under the VCF's own name.
    [ "\$OG_VCF_NAME" = in.vcf.gz ] || mv variants/in.vcf.gz "variants/\$OG_VCF_NAME"
    mv variants/in.vcf.gz.idx "variants/\$OG_VCF_NAME.${names[2]}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    og-intake-receipt check ${row} vcf variants/in.vcf.gz variants/in.vcf.gz.idx in.vcf.receipt
    og-intake-receipt check ${row} gvcf companion/in.g.vcf.gz companion/in.g.vcf.gz.idx in.gvcf.receipt
    mkdir checked
    touch "checked/\$OG_GVCF_NAME" "checked/\$OG_GVCF_NAME.${names[3]}"
    og-intake-receipt write ${row} gvcf "checked/\$OG_GVCF_NAME" "checked/\$OG_GVCF_NAME.${names[3]}" checked/in.receipt
    [ "\$OG_VCF_NAME" = in.vcf.gz ] || mv variants/in.vcf.gz "variants/\$OG_VCF_NAME"
    mv variants/in.vcf.gz.idx "variants/\$OG_VCF_NAME.${names[2]}"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process ALIGNMENT_PRECHECK {
    // The alignment is staged under a fixed name and checked against its
    // receipt first; the original goes on as a value.
    tag "samplesheet row ${row}, column ${role}"
    label 'process_single'

    input:
    tuple val(meta), val(row), val(role), val(source), path(alignment, stageAs: 'in.aln'), path(index, stageAs: 'in.aln.idx'),
          path(receipt, stageAs: 'in.receipt')
    path reference
    path reference_fai
    path reference_dict
    path validator

    output:
    tuple val(meta), val(role), val(source), path(receipt, includeInputs: true), emit: alignment
    path "versions.yml", emit: versions

    script:
    def dict = reference_dict ?: ''
    def ext = role == 'cram' ? 'cram' : 'bam'
    def ix = role == 'cram' ? 'crai' : 'bai'
    // `role` is the one INTAKE_FORMAT read from the file's bytes.
    """
    og-intake-receipt check ${row} ${role} in.aln in.aln.idx in.receipt
    ln -s in.aln in.${ext}
    ln -s in.aln.idx in.${ext}.${ix}
    export OG_INPUT_AT='samplesheet row ${row}, column ${role}'
    bash "${validator}" alignment in.${ext} "${reference}" "${reference_fai}" "${dict}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    og-intake-receipt check ${row} ${role} in.aln in.aln.idx in.receipt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

// The type of a VCF's index, by its name: csi or tbi.
def intake_index_kind(index) {
    return index.name.endsWith('.csi') ? 'csi' : 'tbi'
}
