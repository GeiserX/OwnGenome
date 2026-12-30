/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SLIVAR — Variant prioritization and compound heterozygote detection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Prioritizes clinically interesting variants using tiered filters (rare HIGH,
    rare MODERATE + deleterious predictors, ClinVar pathogenic) and detects
    compound heterozygote candidates. Optionally annotates results with gnomAD
    gene constraint metrics (LOEUF, pLI).

    Rarity is the rule of scripts/23 and scripts/31: og vcf csq-rank (bin/og on
    the task PATH) gives each record PGP_FREQ, and a HIGH or MODERATE record with
    no known frequency goes into its own freq_unknown tier instead of the
    rare ones; the prioritized VCF still includes it. The summary TSV ends
    with MAX_AF, gnomADe_AF, gnomADg_AF, FREQ_TIER, TRANSCRIPT and
    MANE_Consequence, as the script's. This module writes no per-variant
    compound-het TSV (the script does).

    Four processes, each in its own pinned image:
      SLIVAR_PRIORITIZE  bcftools image: tiers, prioritized VCF, PED, summary TSV
      SLIVAR             slivar image:   compound-hets on the prioritized VCF
      COMPHET_PHASE      pypgx image:    each compound-het pair cis, trans or
                                         unknown from the sample's BAM, the
                                         pairs table scripts/31 writes
      CODON_PHASE        pypgx image:    the SNVs that share a codon, read
                                         together, from the VEP or vcfanno
                                         VCF and the sample's BAM

    Equivalent to: scripts/31-slivar.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SLIVAR_PRIORITIZE {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.outdir}/${meta.id}/slivar" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_{prioritized.vcf.gz,prioritized.vcf.gz.tbi,slivar_summary.tsv}"

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(gnomad_constraint)

    output:
    tuple val(meta), path("*_prioritized.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_prioritized.vcf.gz.tbi"), emit: vcf_index
    tuple val(meta), path("${meta.id}.ped"),           emit: ped
    tuple val(meta), path("*_slivar_summary.tsv"),     emit: summary_tsv
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def has_constraint = gnomad_constraint ? true : false
    """
    # --- Every tier reads PASS records only: with none, all would come out empty ---
    # VCF_PRECHECK gives an accepted unfiltered VCF as a copy whose FILTER '.' says PASS.
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\n' ${vcf} | filter-ledger PASS > filter_ledger.tsv
    filter-ledger --need-pass filter_ledger.tsv ${vcf}

    # --- Generate PED file for single sample (SLIVAR reads it) ---
    SAMPLE_NAME=\$(bcftools query -l ${vcf} | awk 'NR == 1')
    echo -e "\${SAMPLE_NAME}\\t\${SAMPLE_NAME}\\t0\\t0\\t0\\t-9" > ${meta.id}.ped

    # --- Which CSQ fields does the input carry? ---
    # Tested explicitly (as CLINICAL_FILTER does) instead of falling back with
    # `A | B || C | D`, which hid real failures behind the fallback branch.
    bcftools +split-vep -l ${vcf} > csq_fields.txt
    HAS_CLINSIG=0
    awk '\$2 == "CLIN_SIG" { f = 1 } END { exit !f }' csq_fields.txt && HAS_CLINSIG=1
    # Rarity, as scripts/31-slivar.sh: VEP's MAX_AF (highest frequency in any
    # 1000 Genomes or gnomAD exome/genome population), else gnomADe_AF and
    # gnomADg_AF, applied by og vcf csq-rank (PGP_FREQ). Exome frequency
    # alone calls a variant common in genomes but absent from exomes rare.
    has_csq() { awk -v f="\$1" '\$2 == f { x = 1 } END { exit !x }' csq_fields.txt; }
    rank() { og vcf csq-rank --keep "\$1"; }
    HAS_FREQ=0
    for f in MAX_AF gnomADe_AF gnomADg_AF; do
        if has_csq "\${f}"; then HAS_FREQ=1; fi
    done
    if [ "\${HAS_FREQ}" -eq 0 ]; then
        echo "WARNING: no MAX_AF, gnomADe_AF or gnomADg_AF in the CSQ fields; rare tiers are not filtered by frequency." >&2
    fi
    # PASS records, ranked, the common ones left out. Rare: a known frequency
    # below 1%, or any record when the CSQ has no frequency field at all.
    bcftools view -f PASS ${vcf} | rank noncommon | bcftools view -Oz -o ranked.vcf.gz
    RARE_FREQ='(INFO/PGP_FREQ="rare" || INFO/PGP_FREQ="none")'

    # --- Filter 1: rare_high (PASS + HIGH impact + rare) ---
    # As in step 23, rank MANE Select and HIGH or MODERATE MANE Plus Clinical
    # consequences together. The fallback is canonical, then any transcript.
    bcftools view -i "INFO/PGP_IMPACT=\\"HIGH\\" && \${RARE_FREQ}" ranked.vcf.gz -Oz -o ${meta.id}_rare_high.vcf.gz
    bcftools index -t ${meta.id}_rare_high.vcf.gz

    # --- Filter 2: rare_moderate_deleterious (two-pass: CSQ then INFO predictors) ---
    # Pass 1: rare MODERATE as the worst consequence (split-vep) or on the
    # MANE/canonical transcript, as scripts/31
    bcftools +split-vep ranked.vcf.gz -c IMPACT -s worst | \\
        bcftools view -i "(INFO/IMPACT=\\"MODERATE\\" || INFO/PGP_IMPACT=\\"MODERATE\\") && \${RARE_FREQ}" -Oz -o ${meta.id}_rare_moderate_all.vcf.gz
    bcftools index -t ${meta.id}_rare_moderate_all.vcf.gz

    # Pass 2: gate on deleteriousness predictors in INFO fields (added by vcfanno)
    # Build predictor expression from available INFO fields in the VCF header
    PREDICTOR_PARTS=""
    INFO_HEADER=\$(bcftools view -h ${meta.id}_rare_moderate_all.vcf.gz | grep '^##INFO' || true)

    grep -q 'ID=CADD_PHRED,' <<< "\$INFO_HEADER" && \\
        PREDICTOR_PARTS="\${PREDICTOR_PARTS:+\${PREDICTOR_PARTS} || }INFO/CADD_PHRED>=20"
    grep -q 'ID=CADD_PHRED_indel,' <<< "\$INFO_HEADER" && \\
        PREDICTOR_PARTS="\${PREDICTOR_PARTS:+\${PREDICTOR_PARTS} || }INFO/CADD_PHRED_indel>=20"
    grep -q 'ID=REVEL' <<< "\$INFO_HEADER" && \\
        PREDICTOR_PARTS="\${PREDICTOR_PARTS:+\${PREDICTOR_PARTS} || }INFO/REVEL>=0.5"
    grep -q 'ID=AM_class' <<< "\$INFO_HEADER" && \\
        PREDICTOR_PARTS="\${PREDICTOR_PARTS:+\${PREDICTOR_PARTS} || }INFO/AM_class=\\"likely_pathogenic\\""
    # SpliceAI is ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
    # per gene joined by ',', as scripts/31-slivar.sh: awk flags a record with
    # a delta score of 0.2 or more for a gene on a record ALT (PGP_SPLICEAI).
    # A score of 0.00 predicts no splice change, so a value alone is no hit.
    HAS_SPLICEAI=0
    grep -q -e 'ID=SpliceAI,' -e 'ID=SpliceAI_indel,' <<< "\$INFO_HEADER" && HAS_SPLICEAI=1
    [ "\${HAS_SPLICEAI}" -eq 1 ] && \\
        PREDICTOR_PARTS="\${PREDICTOR_PARTS:+\${PREDICTOR_PARTS} || }INFO/PGP_SPLICEAI=1"
    spliceai_mark() {
        if [ "\${HAS_SPLICEAI}" -eq 0 ]; then cat; return; fi
        awk -F'\\t' 'BEGIN { OFS = "\\t" }
            /^##/ { print; next }
            /^#CHROM/ {
                print "##INFO=<ID=PGP_SPLICEAI,Number=0,Type=Flag,Description=\\"A SpliceAI delta score of 0.2 or more for some gene (step 31)\\">"
                print; next
            }
            {
                hit = 0
                for (alt in alts) delete alts[alt]
                nalt = split(\$5, record_alts, ",")
                for (k = 1; k <= nalt; k++) alts[record_alts[k]] = 1
                n = split(\$8, kv, ";")
                for (i = 1; i <= n; i++) {
                    if (kv[i] !~ /^SpliceAI(_indel)?=/) continue
                    v = kv[i]; sub(/^[^=]*=/, "", v)
                    na = split(v, genes, ",")
                    for (a = 1; a <= na; a++) {
                        split(genes[a], sp, "|")
                        if (!(sp[1] in alts)) continue
                        for (j = 3; j <= 6; j++) if (sp[j] != "" && sp[j] != "." && sp[j] + 0 >= 0.2) hit = 1
                    }
                }
                if (hit) \$8 = (\$8 == "." ? "PGP_SPLICEAI" : \$8 ";PGP_SPLICEAI")
                print
            }'
    }
    spliceai_unmark() {
        if [ "\${HAS_SPLICEAI}" -eq 0 ]; then bcftools view "\$@"; return; fi
        bcftools annotate -x INFO/PGP_SPLICEAI "\$@"
    }

    if [ -n "\${PREDICTOR_PARTS}" ]; then
        echo "  Filtering MODERATE variants with predictors: \${PREDICTOR_PARTS}"
        bcftools view ${meta.id}_rare_moderate_all.vcf.gz | spliceai_mark | \\
            bcftools view -i "\${PREDICTOR_PARTS}" -Ou | \\
            spliceai_unmark -Oz -o ${meta.id}_rare_moderate_del.vcf.gz
    else
        echo "  WARNING: No vcfanno predictor annotations found — including all rare MODERATE variants."
        echo "  Run vcfanno for CADD/REVEL/AlphaMissense/SpliceAI filtering."
        cp ${meta.id}_rare_moderate_all.vcf.gz ${meta.id}_rare_moderate_del.vcf.gz
    fi
    bcftools index -t ${meta.id}_rare_moderate_del.vcf.gz

    TIER_FILES=(${meta.id}_rare_high.vcf.gz ${meta.id}_rare_moderate_del.vcf.gz)

    # --- Filter 2b: freq_unknown (PASS + HIGH or MODERATE + no known frequency; not rare) ---
    if [ "\${HAS_FREQ}" -eq 1 ]; then
        bcftools +split-vep ranked.vcf.gz -c IMPACT -s worst -i 'IMPACT="HIGH" || IMPACT="MODERATE"' | \\
            bcftools view -i 'INFO/PGP_FREQ="unknown"' -Oz -o ${meta.id}_freq_unknown.vcf.gz
        bcftools index -t ${meta.id}_freq_unknown.vcf.gz
        TIER_FILES+=(${meta.id}_freq_unknown.vcf.gz)
    fi

    # --- Filter 3: clinvar_pathogenic (ranked too, for the summary columns) ---
    # As CLINICAL_FILTER: ClinVar_CLNSIG is the --clinvar file VEP annotated
    # with --custom, so it follows a ClinVar refresh; CLIN_SIG comes from the
    # cache release and is the fallback.
    if has_csq ClinVar_CLNSIG; then
        echo "ClinVar tier: ClinVar_CLNSIG (the --clinvar file, through VEP --custom)" >&2
        bcftools view -f PASS ${vcf} | \\
            bcftools +split-vep - -c ClinVar_CLNSIG \\
                -i 'ClinVar_CLNSIG~"athogenic" && ClinVar_CLNSIG!~"onflicting"' \\
            | rank all | bcftools view -Oz -o ${meta.id}_clinvar_path.vcf.gz
        bcftools index -t ${meta.id}_clinvar_path.vcf.gz
        TIER_FILES+=(${meta.id}_clinvar_path.vcf.gz)
    elif [ "\${HAS_CLINSIG}" -eq 1 ]; then
        echo "ClinVar tier: VEP's cached CLIN_SIG (set --clinvar for the current ClinVar file)" >&2
        bcftools view -f PASS ${vcf} | \\
            bcftools +split-vep - -c CLIN_SIG \\
                -i 'CLIN_SIG~"pathogenic" && CLIN_SIG!~"conflicting"' \\
            | rank all | bcftools view -Oz -o ${meta.id}_clinvar_path.vcf.gz
        bcftools index -t ${meta.id}_clinvar_path.vcf.gz
        TIER_FILES+=(${meta.id}_clinvar_path.vcf.gz)
    else
        echo "ClinVar tier skipped (neither ClinVar_CLNSIG nor CLIN_SIG in the CSQ fields)"
    fi

    # --- Merge tiers into prioritized VCF ---
    # As in step 31, join tiers with records or write the ranked VCF's header.
    MERGE_FILES=()
    for tier in "\${TIER_FILES[@]}"; do
        [ -s "\$tier" ] || continue
        records=\$(bcftools index -n "\$tier")
        if [ "\$records" -gt 0 ]; then MERGE_FILES+=("\$tier"); fi
    done
    if [ "\${#MERGE_FILES[@]}" -gt 0 ]; then
        bcftools concat -a -D "\${MERGE_FILES[@]}" | \\
            bcftools sort -Oz -o ${meta.id}_prioritized.vcf.gz
    else
        bcftools view -h -Oz -o ${meta.id}_prioritized.vcf.gz ranked.vcf.gz
    fi
    bcftools index -t ${meta.id}_prioritized.vcf.gz

    # --- Generate summary TSV with optional gnomAD constraint enrichment ---
    # The last six columns as scripts/31: the frequency fields VEP wrote ('.'
    # for one it did not), the tier, the ranked transcript set and the MANE
    # consequence ('.' without a MANE transcript).
    EXTRA_FMT=""
    for f in MAX_AF gnomADe_AF gnomADg_AF; do
        if has_csq "\${f}"; then EXTRA_FMT="\${EXTRA_FMT}\\t%\${f}"; else EXTRA_FMT="\${EXTRA_FMT}\\t."; fi
    done
    {
        printf 'CHROM\\tPOS\\tREF\\tALT\\tIMPACT\\tSYMBOL\\tConsequence\\tExisting_variation\\tGT\\tMAX_AF\\tgnomADe_AF\\tgnomADg_AF\\tFREQ_TIER\\tTRANSCRIPT\\tMANE_Consequence\\n'
        bcftools +split-vep \\
            ${meta.id}_prioritized.vcf.gz \\
            -f "%CHROM\\t%POS\\t%REF\\t%ALT\\t%IMPACT\\t%SYMBOL\\t%Consequence\\t%Existing_variation[\\t%GT]\${EXTRA_FMT}\\t%INFO/PGP_FREQ\\t%INFO/PGP_TX\\t%INFO/PGP_CSQ\\n" \\
            -s worst -d \\
            | awk -F'\\t' 'BEGIN {OFS = "\\t"} \$(NF - 1) != "MANE" && \$(NF - 1) != "MANE_PLUS_CLINICAL" {\$NF = "."} {print}'
    } > ${meta.id}_variants_raw.tsv

    if [ "${has_constraint}" = "true" ]; then
        # og table constraint-join (bin/og on the task PATH), the loader
        # scripts/23 and scripts/31 run: canonical rows only, the Ensembl row
        # over the RefSeq one, mis.z_score; it exits non-zero when rows carry
        # gene symbols and not one matches the table.
        og table constraint-join --gene-col SYMBOL --constrained \\
            ${gnomad_constraint} ${meta.id}_variants_raw.tsv > ${meta.id}_slivar_summary.tsv
    else
        mv ${meta.id}_variants_raw.tsv ${meta.id}_slivar_summary.tsv
    fi

    # Clean up intermediate files
    rm -f ${meta.id}_variants_raw.tsv ${meta.id}_rare_high.vcf.gz* ${meta.id}_rare_moderate_del.vcf.gz* \\
          ${meta.id}_rare_moderate_all.vcf.gz* ${meta.id}_clinvar_path.vcf.gz* ${meta.id}_freq_unknown.vcf.gz* \\
          ranked.vcf.gz csq_fields.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_prioritized.vcf.gz
    touch ${meta.id}_prioritized.vcf.gz.tbi
    touch ${meta.id}.ped
    printf 'CHROM\\tPOS\\tREF\\tALT\\tIMPACT\\tSYMBOL\\tConsequence\\tExisting_variation\\tGT\\tMAX_AF\\tgnomADe_AF\\tgnomADg_AF\\tFREQ_TIER\\tTRANSCRIPT\\tMANE_Consequence\\n' > ${meta.id}_slivar_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process SLIVAR {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/slivar" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_compound_hets.vcf.gz"

    input:
    tuple val(meta), path(vcf), path(ped)

    output:
    tuple val(meta), path("*_compound_hets.vcf.gz"), emit: compound_het_vcf
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # slivar writes the bgzipped VCF itself (the .gz name selects it), so its
    # own exit status fails the task: a crash must not read as "no compound
    # hets". Its stderr stays in the task log.
    # --skip: slivar's default also skips intron, splice_region, UTR, NMD and
    # non-coding consequences, which would drop a ClinVar pathogenic intronic
    # or splice-region allele SLIVAR_PRIORITIZE kept. The tiers already chose
    # what enters, so only consequences outside any gene are skipped.
    # Limitation: slivar 0.3.4 deduplicates pairs by variant keys and sample,
    # not by gene, so a pair in two overlapping genes (including an intronic
    # overlap) keeps only the first gene's slivar_comphet annotation.
    slivar compound-hets \\
        --allow-non-trios \\
        --skip intergenic_region,upstream_gene,downstream_gene \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --out-vcf ${meta.id}_compound_hets.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_compound_hets.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
    COMPHET_PHASE — the phase of each compound-het pair, from the reads
    og comphet phase (the rule scripts/31-slivar.sh runs) counts, for each
    pair SLIVAR found, the reads and read pairs that cover both positions:
    alt with alt or ref with ref is cis (one copy of the gene carries both),
    alt with ref is trans (both copies are hit). It writes
    <id>_compound_het_pairs.tsv with the verdict and the counts. bam and bai
    are [] for a sample without a BAM: every pair is then unknown, with the
    reason. og reads the BAM itself (no pysam); the task keeps PYPGX_IMAGE
    (conf/containers.config), as the bash step does.

    Equivalent to: scripts/31-slivar.sh, the phase of the pairs
*/
process COMPHET_PHASE {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/slivar" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_compound_het_pairs.tsv"

    input:
    // Fixed names: a samplesheet path may hold any character, and these go on a command line.
    tuple val(meta), path(vcf, stageAs: 'compound_hets.vcf.gz'), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai')

    output:
    tuple val(meta), path("${meta.id}_compound_het_pairs.tsv"), emit: pairs
    path "versions.yml",                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def reads = bam ? "--bam ${bam}" : "--skip 'no BAM for this sample in the samplesheet'"
    """
    og comphet phase --vcf ${vcf} --out ${meta.id}_compound_het_pairs.tsv --evidence-sample "${meta.id}" ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf 'GENE\\tCHROM\\tPOS_1\\tREF_1\\tALT_1\\tPOS_2\\tREF_2\\tALT_2\\tDISTANCE\\tPHASE\\tCIS_READS\\tTRANS_READS\\tPHASE_NOTE\\tPGP_READ_PHASE_V2\\n' > ${meta.id}_compound_het_pairs.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
    CODON_PHASE — the SNVs that share a codon, read together
    VEP annotates each record alone. og comphet codons (the rule
    scripts/31-slivar.sh runs) lists each codon with two or more SNVs and
    calculates what applying only those substitutions to the reference codon
    would spell, beside raw genotypes, per-pair caller GT/PS phase, and
    fragment counts. It reads the whole annotated VCF, because the partner of
    a rare SNV can be common or synonymous. A VCF whose CSQ has no Codons field
    gives a file that says so: without one, the table of an earlier run would
    stay in the results folder.

    Equivalent to: scripts/31-slivar.sh, the SNVs that share a codon
*/
process CODON_PHASE {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/slivar" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_same_codon.tsv"

    input:
    // Fixed names: a samplesheet path may hold any character, and these go on a command line.
    tuple val(meta), path(vcf, stageAs: 'annotated.vcf.gz'), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai')

    output:
    tuple val(meta), path("${meta.id}_same_codon.tsv"), emit: codons
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def reads = bam ? "--bam ${bam}" : "--skip 'no BAM for this sample in the samplesheet'"
    """
    og comphet codons --vcf ${vcf} --out ${meta.id}_same_codon.tsv --evidence-sample "${meta.id}" ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    printf '# Limit: missing calls, other changes in this codon, nearby insertions or deletions, and earlier frameshifts in the gene are not checked. Confirm before use.\\n' > ${meta.id}_same_codon.tsv
    printf 'SAMPLE\\tGENE\\tTRANSCRIPT\\tCODON_POS\\tREF_CODON\\tREF_AA\\tVARIANTS\\tGENOTYPES\\tPHASE_SETS\\tCALLER_PHASE\\tREAD_COUNTS\\tREADS_NOTE\\tCOMBINED_CODON\\tCOMBINED_AA\\tEFFECT\\tEXCLUDED_IN_CODON\\tLOWEST_AF\\tFREQ_TIER\\tIN_FILE_NOTE\\tSTATUS\\tREADING\\n' >> ${meta.id}_same_codon.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
