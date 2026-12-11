/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ROH — Runs of Homozygosity (consanguinity screening)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Detects long stretches of homozygous DNA that indicate shared ancestry.
    The summary keeps chr1 to chr22 only and leaves out the part of each segment in a
    centromere or heterochromatin band (masked_bands below), where few
    markers map. With --roh_af_panel (setup.sh installs it under roh_af/)
    bcftools roh reads each site's population frequency from the panel and
    uses the panel's sites only: the global AF, or one continental group's
    when step 26's ancestry table gives that group 0.8 or more. Without it
    every site gets 0.4 (--AF-dflt 0.4).

    Equivalent to: scripts/11-roh-analysis.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ROH {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/roh" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(vcf_index), path(ancestry)   // ancestry: step 26's table, or []
    // Keep the panel and index together in their own staging directory.
    // A checked sample VCF can have the same basename as the AF panel.
    tuple path(af_panel, stageAs: 'af-panel/*'), path(af_panel_index, stageAs: 'af-panel/*')

    output:
    tuple val(meta), path("*_roh.txt"),         emit: roh_regions
    tuple val(meta), path("*_roh_summary.txt"), emit: roh_summary
    path "versions.yml",                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def panel = af_panel ? af_panel.toString() : ''
    def panel_name = panel ? panel.tokenize('/').last() : ''
    def anc     = ancestry ? ancestry.name : ''
    def helpers = "${moduleDir}/../../../scripts/lib"
    def array_fill = file("${helpers}/roh-array-fill.sh", checkIfExists: true).text
    def reference_alleles = file("${helpers}/prs-reference-alleles.awk", checkIfExists: true).text
    """
    # Auto-detect chip data: if FORMAT/PL is absent, use -G30 (genotype-only mode)
    HAS_PL=\$(bcftools view -h ${vcf} | grep -c '##FORMAT=<ID=PL' || true)
    # An array VCF from scripts/chip-to-vcf.sh (its source line, or the older
    # one): its probes typed homozygous reference have no ALT allele (below).
    ARRAY=\$(bcftools view -h ${vcf} | grep -Fxc -e '##source=OwnGenome-chip-to-vcf' -e '##PGP_SOURCE=genotyping_array' || true)

    # The allele frequencies, picked and cut as scripts/11-roh-analysis.sh
    # does: the panel's global AF, or one continental group's when step 26
    # gives it 0.8 or more (EUR reads gnomAD's nfe), in a 4-column file of
    # the group's AF of 0.01 to 0.99 that og roh af-file writes and indexes.
    # --AF-file restricts the markers to the panel's sites by itself. Without
    # the panel: 0.4 at every site.
    set -o pipefail
    AF_LINE=""
    AF_FILE=""
    if [ -n "${panel}" ]; then
        GROUP=\$( [ ! -s "${anc}" ] || awk -F'\\t' '\$1 ~ /^probability_(AFR|AMR|EAS|EUR|SAS)\$/ && \$2 + 0 >= 0.8 {print substr(\$1, 13), \$2}' "${anc}")
        if [ -z "\${GROUP}" ]; then
            AF_FILE="${panel}"
            # No table: no ancestry asked for, or PRS failed (it is
            # report-only, so ROH goes on without its table).
            if [ -s "${anc}" ]; then
                AF_DESC="global (panel ${panel_name}); no step 26 group at 0.8 or more"
            else
                AF_DESC="global (panel ${panel_name}); no step 26 ancestry table"
            fi
        else
            read -r POP PROB <<< "\${GROUP}"
            case "\${POP}" in AFR) GNOMAD_GROUP=afr ;; AMR) GNOMAD_GROUP=amr ;; EAS) GNOMAD_GROUP=eas ;; EUR) GNOMAD_GROUP=nfe ;; SAS) GNOMAD_GROUP=sas ;; esac
            og roh af-file --panel "${panel}" --group "\${GNOMAD_GROUP}" --out ${meta.id}_roh_af.tsv.gz
            AF_FILE="${meta.id}_roh_af.tsv.gz"
            AF_DESC="\${GNOMAD_GROUP} (panel ${panel_name}); step 26 gives \${POP} \${PROB}"
        fi
        ROH_FLAGS=(--AF-file "\${AF_FILE}")
        AF_LINE="# AF used: \${AF_DESC}"
    else
        ROH_FLAGS=(--AF-dflt 0.4)
    fi
    if [ "\${HAS_PL}" -eq 0 ]; then
        ROH_FLAGS+=(-G30)
    fi

    # Only PASS calls (and records with no filter, as chip VCFs have), as in
    # scripts/11-roh-analysis.sh. pipefail: a failed view must fail the task.
    # An array VCF writes each probe typed homozygous reference with no ALT
    # (ALT '.', GT 0/0), which bcftools roh skips. With the panel,
    # roh-array-fill.sh gives each the panel's REF,ALT where the panel has
    # that SNP with the same REF, as the bash step does. Without the panel
    # they stay out (a flat AF of 0.4 would make runs that are not there).
    ARRAY_LINE=""
    if [ "\${ARRAY}" -gt 0 ] && [ -n "\${AF_FILE}" ]; then
        cat > roh-array-fill.sh <<'OG_ROH_ARRAY_FILL'
${array_fill}
OG_ROH_ARRAY_FILL
        cat > prs-reference-alleles.awk <<'OG_PRS_REFERENCE_ALLELES'
${reference_alleles}
OG_PRS_REFERENCE_ALLELES
        ARRAY_COUNTS=\$(bash roh-array-fill.sh ${vcf} "\${AF_FILE}" roh_input.vcf)
        bcftools roh "\${ROH_FLAGS[@]}" -o ${meta.id}_roh.txt roh_input.vcf
        rm -f roh_input.vcf roh-array-fill.sh prs-reference-alleles.awk
        read -r N_NOALT N_HOMREF N_FILLED <<< "\${ARRAY_COUNTS}"
        ARRAY_LINE="# Array probes with no ALT: \${N_NOALT}, typed 0/0: \${N_HOMREF}, given the panel's REF,ALT and used: \${N_FILLED}, left out: \$((N_NOALT - N_FILLED))"
    else
        bcftools view -f PASS,. -Ou ${vcf} \\
            | bcftools roh "\${ROH_FLAGS[@]}" -o ${meta.id}_roh.txt -
        if [ "\${ARRAY}" -gt 0 ]; then
            N_NOALT=\$(bcftools view -f PASS,. -H ${vcf} | awk -F'\\t' '\$5 == "." {n++} END {print n+0}')
            ARRAY_LINE="# Array probes with no ALT: \${N_NOALT}, left out (no allele-frequency panel to give them an ALT)"
        fi
    fi
    # The table names the frequencies it was found with, when they came from
    # the panel, and an array run how many no-ALT probes it used, as the bash
    # step writes them.
    if [ -n "\${AF_LINE}" ] || [ -n "\${ARRAY_LINE}" ]; then
        { [ -z "\${AF_LINE}" ] || printf '%s\\n' "\${AF_LINE}"
          [ -z "\${ARRAY_LINE}" ] || printf '%s\\n' "\${ARRAY_LINE}"
          cat ${meta.id}_roh.txt; } > ${meta.id}_roh.txt.tmp
        mv -f ${meta.id}_roh.txt.tmp ${meta.id}_roh.txt
    fi
    echo "Markers used by bcftools roh: \$(grep -c '^ST' ${meta.id}_roh.txt || true)"
    if [ -n "\${ARRAY_LINE}" ]; then echo "\${ARRAY_LINE#\\# }"; fi
    # The summary withholds the relationship band and the UPD flag when no
    # panel filled the no-ALT probes or more than half were left out, as
    # the bash step says.
    if [ -n "\${ARRAY_LINE}" ] && [ "\${N_NOALT}" -gt 0 ] && { [ -z "\${N_FILLED:-}" ] || [ \$((2 * (N_NOALT - N_FILLED))) -gt "\${N_NOALT}" ]; }; then
        echo "NOTE: most of this array's probes with no ALT were not used: no relationship band or UPD flag, and F_ROH is a lower bound."
    fi

    # Summary: autosomal segments with 5 Mb or more outside GRCh38's
    # centromere and heterochromatin bands (MASKED_BANDS in og's step 11
    # code, the one copy), the threshold of docs/11-roh-analysis.md;
    # length_bp and length_mb are of that part. The bash step runs the same
    # command.
    og roh summary --sample ${meta.id} --roh ${meta.id}_roh.txt --out ${meta.id}_roh_summary.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_roh.txt ${meta.id}_roh_summary.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
