/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ClinVar Pathogenic Screen — intersect sample VCF with ClinVar pathogenic/LP variants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Finds known disease-causing variants the person carries by intersecting
    PASS variants against the ClinVar pathogenic subset. Writes
    <id>_clinvar_hits.vcf: the sample's matching records the person carries
    (genotype with an ALT allele) with ClinVar's ID, GENEINFO, CLNSIG and
    CLNREVSTAT copied on, and ClinVar's condition (CLNDN, CLNDISDB) when the
    ClinVar file defines it; <id>_clinvar_hits.tsv: the same hits, one row each;
    and prints the hits per ClinVar review-status star tier.

    Both files are read only on the contigs they share with each other and
    with the reference: bcftools norm stops at the first record whose contig
    the reference lacks (a vendor scaffold, ClinVar's NT_ contigs), and a
    record on a contig the other file lacks cannot match anyway.

    Two neighbouring records that can be one allele are also matched as their
    combined allele (og clinvar join-adjacent): a matched combined
    record is a hit of its own (INFO/PGP_JOINED_FROM) and its parts are
    marked PGP_PART_OF. A hit outside one, with a called variant at most 10
    bases away that can sit on its haplotype, is marked PGP_NEIGHBOUR: the
    nearby change on the same copy may affect how it is interpreted. With
    GENCODE's gene lines (--hla_genes) a neighbour outside the hit's gene is
    left out; without them each is marked gene_unchecked.

    A hit whose call has a genotype quality below ext.min_gq (default 30) or
    a depth below ext.min_dp (default 10) is a low-confidence call; a floor
    other than the default goes into the hits VCF as
    ##PGP_CALL_FLOOR=GQ=..,DP=.., which og clinvar hits and the report
    read (without the line they use the default). Set it in a config with
    withName: 'CLINVAR_SCREEN' { ext.min_gq = 20; ext.min_dp = 8 }
    (scripts/06 reads CLINVAR_MIN_GQ and CLINVAR_MIN_DP).

    A multiallelic record is split with the other alt allele written as
    missing (bcftools norm --multi-overlaps .): a 1/2 call gives 1/. and ./1,
    never a het, since the other copy holds the other alt (one length of a
    poly-T tract), not the reference.

    <id>_clinvar_deep_intronic.tsv gives the sample's call at every site of
    assets/deep_intronic_sites.tsv (known pathogenic deep intronic alleles),
    carrier or not: a genotype, "ref" with the GQ of the record or of the
    gVCF block over the site ("ref (low confidence)" for a filtered call or
    one below ext.min_gq or without a GQ, "ref (shallow)" below ext.min_dp),
    or why there is no call. gvcf and gvcf_index are [] for a sample without
    a gVCF.

    <id>_clinvar_conflicting.tsv lists, apart from the hits, the sample's
    records that match a record of the conflicting subset (--clinvar_conflicting,
    clinvar/clinvar_conflicting_plp_chr.vcf.gz from scripts/setup.sh: ClinVar
    records labelled conflicting that at least one lab submitted as Pathogenic
    or Likely_pathogenic), with the submitter split, the stars and the
    condition, written by og clinvar conflicting-hits. They are never hits.
    conflicting and conflicting_index are [] without --clinvar_conflicting:
    the table then starts "# not checked:" and has no row.

    The log counts the sample records whose REF differs from the reference
    (bcftools norm -c w warns REF_MISMATCH and keeps them as written).

    <id>_clinvar_ledger.tsv says, for SNVs, indels and other variants, how many
    records the VCF holds and how many the screen read or left out (another
    FILTER, FILTER '.' beside PASS records, a contig ClinVar lacks, a REF that
    is not the reference's), written by bin/filter-ledger. A type whose records
    all have FILTER '.' while another has PASS ones is a WARNING in the log.

    CLINVAR_CDNA_CHECK, below, runs scripts/06's cDNA read check
    (og cdna check) on these hits: <id>_clinvar_cdna_check.tsv says for
    each hit whether its alt reads look like spliced cDNA, and names a hit at
    a site of assets/construct_variants.tsv. It needs the sample's BAM and
    --gencode_exons; without either it writes every hit as not_checked, with
    the reason, as scripts/06 does. It also runs og cdna scan over every
    exon: <id>_clinvar_cdna_scan.tsv.

    Equivalent to: scripts/06-clinvar-screen.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CLINVAR_SCREEN {
    tag "$meta.id"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/clinvar" }, mode: params.publish_dir_mode, overwrite: true

    input:
    // Fixed names for the gVCF: [] stages nothing for a sample without one.
    tuple val(meta), path(vcf), path(vcf_index), path(gvcf, stageAs: 'sample.g.vcf.gz'), path(gvcf_index, stageAs: 'sample.g.vcf.gz.tbi')
    path(clinvar)
    path(clinvar_index)
    // ClinVar split and left-aligned by CLINVAR_NORM, once per run.
    tuple path(clinvar_norm, stageAs: 'clinvar_norm.vcf.gz'), path(clinvar_norm_index, stageAs: 'clinvar_norm.vcf.gz.tbi')
    // [] and [] without --clinvar_conflicting: the table then says "not checked".
    tuple path(conflicting, stageAs: 'clinvar_conflicting_plp.vcf.gz'), path(conflicting_index, stageAs: 'clinvar_conflicting_plp.vcf.gz.tbi')
    path(reference)
    path(reference_fai)
    path(sites, stageAs: 'deep_intronic_sites.tsv')
    // GENCODE's gene lines (--hla_genes) with their digest, or '' and []: the
    // neighbour gene check. Nextflow keys a staged file on its path, size and
    // time, so the digest makes a file replaced at the same path a new task
    // (content_id in workflows/pgx.nf, docs/design/cache-keys.md).
    tuple val(genes_id), path(genes, stageAs: 'gencode_genes.gtf')

    output:
    // The emit keeps its old name (isec_dir) so workflows/pgx.nf needs no change;
    // it now carries the annotated hits VCF, not the isec directory.
    tuple val(meta), path("${meta.id}_clinvar_hits.vcf"), emit: isec_dir
    tuple val(meta), path("${meta.id}_clinvar_hits.tsv"), emit: hits_tsv
    tuple val(meta), path("*_pass.vcf.gz"),      emit: pass_vcf
    tuple val(meta), path("*_pass.vcf.gz.tbi"),  emit: pass_vcf_index
    tuple val(meta), path("${meta.id}_clinvar_deep_intronic.tsv"), emit: deep_intronic
    tuple val(meta), path("${meta.id}_clinvar_conflicting.tsv"), emit: conflicting
    tuple val(meta), path("${meta.id}_clinvar_ledger.tsv"), emit: ledger
    path "versions.yml",                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def min_gq = task.ext.min_gq != null ? task.ext.min_gq : 30
    def min_dp = task.ext.min_dp != null ? task.ext.min_dp : 10
    if (!(min_gq.toString() ==~ /[0-9]+/) || !(min_dp.toString() ==~ /[0-9]+/)) {
        error "CLINVAR_SCREEN: ext.min_gq and ext.min_dp must be whole numbers, got '${min_gq}' and '${min_dp}'"
    }
    def floor_line = (min_gq.toString() == '30' && min_dp.toString() == '10') ? '' : "##PGP_CALL_FLOOR=GQ=${min_gq},DP=${min_dp}"
    def has_gvcf = gvcf ? 'yes' : 'no'
    def has_conflicting = conflicting ? 'yes' : 'no'
    def genes_arg = genes ? '--genes gencode_genes.gtf' : ''
    // A remote file has no digest to check.
    def genes_check = genes && genes_id != 'remote'
    def genes_verify = genes_check ? "og cache verify ${genes_id} gencode_genes.gtf" : ''
    def genes_unchanged = genes_check ? 'og cache verify --unchanged' : ''
    def genes_notice = genes ? '' : 'echo "NOTICE: no GENCODE gene annotation (--hla_genes); the called neighbours of ClinVar hits are not checked against their gene"'
    """
    set -euo pipefail
    # One stream: Nextflow's wrapper copies stdout and stderr into one log with two
    # tee processes, and the tee of Ubuntu 26.04 can write over the other's lines.
    exec >&2
    # The gene file is still the one of the launch.
    ${genes_verify}

    # Step 0: the contigs the sample and a ClinVar file both hold records on, that
    # the reference has too. No contig in common with the P/LP file would give
    # zero hits that look clean, so stop and say which file is named the other way.
    # All three files' contigs come from their records, not their indexes: an index
    # older than its file can leave a contig out, and the screen would skip it without a word.

    cut -f1 ${reference_fai} | sort -u > ref_contigs.txt
    bcftools query -f '%CHROM\\n' ${vcf} | uniq | sort -u > sample_contigs.txt
    bcftools query -f '%CHROM\\n' ${clinvar} | uniq | sort -u > clinvar_contigs.txt
    comm -12 clinvar_contigs.txt ref_contigs.txt > plp_keep.txt
    comm -12 sample_contigs.txt plp_keep.txt > sample_plp.txt
    # The conflicting subset (step 3c) is screened on its own contigs too: a contig
    # the P/LP file holds no record on can still hold a conflicting record that a
    # lab calls pathogenic. The extra contigs hold no P/LP record, so the hits stay
    # the same.
    cp plp_keep.txt clinvar_keep.txt
    if [ "${has_conflicting}" = yes ]; then
        bcftools query -f '%CHROM\\n' clinvar_conflicting_plp.vcf.gz | uniq | sort -u \
            | comm -12 - ref_contigs.txt | sort -u - plp_keep.txt > clinvar_keep.txt
    fi
    comm -12 sample_contigs.txt clinvar_keep.txt > sample_keep.txt
    if [ ! -s sample_plp.txt ]; then
        echo "ERROR: ${vcf} and ${clinvar} have no contig name in common." >&2
        echo "  Sample contigs:  \$(awk 'NR <= 3' sample_contigs.txt | paste -sd' ' -) ..." >&2
        echo "  ClinVar contigs: \$(awk 'NR <= 3' clinvar_contigs.txt | paste -sd' ' -) ..." >&2
        if ! grep -q '^chr' sample_contigs.txt; then
            echo "  The sample VCF is not chr-named: rename its contigs (docs/vcf-first.md)." >&2
        elif ! grep -q '^chr' clinvar_contigs.txt; then
            echo "  The ClinVar file is not chr-named: use clinvar_pathogenic_chr.vcf.gz from scripts/setup.sh." >&2
        fi
        exit 1
    fi
    # Targets with a constant end: a header without contig lengths cannot shorten them
    awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' clinvar_keep.txt > clinvar_targets.tsv
    awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' sample_keep.txt > sample_targets.tsv
    comm -23 sample_contigs.txt sample_keep.txt > sample_dropped.txt

    # Step 1: ClinVar split and left-aligned, by CLINVAR_NORM from this run's ClinVar
    # file and reference. Nothing beside the source file is read: a copy kept there
    # can be older than the release it sits next to (docs/design/cache-keys.md).
    CLINVAR_NORM=${clinvar_norm}
    # Step 1b: only the Pathogenic and Likely_pathogenic records, by setup's own
    # rule for clinvar_pathogenic_chr.vcf.gz (og-setup install/base/clinvar.rs).
    # Every record left is read as a P/LP hit downstream, so a full ClinVar file
    # passed as --clinvar would make benign and uncertain alleles hits. The
    # setup subset passes unchanged. Conflicting records stay out: they have
    # their own table (--clinvar_conflicting). The subset is CLINVAR_PLP, and
    # only the matching reads it: CLINVAR_NORM stays the whole normalised
    # copy, so the build check reads every record the operator supplied.
    bcftools view --no-version -i 'CLNSIG~"Pathogenic" || CLNSIG~"Likely_pathogenic"' \\
        -Oz -o clinvar_plp.vcf.gz "\${CLINVAR_NORM}"
    bcftools index -t clinvar_plp.vcf.gz
    NOT_PLP=\$(( \$(bcftools index -n "\${CLINVAR_NORM}") - \$(bcftools index -n clinvar_plp.vcf.gz) ))
    if [ "\${NOT_PLP}" -gt 0 ]; then
        echo "NOTICE: \${NOT_PLP} records of ${clinvar} are not Pathogenic or Likely_pathogenic and are left out; --clinvar takes clinvar_pathogenic_chr.vcf.gz from scripts/setup.sh"
    fi
    CLINVAR_PLP=clinvar_plp.vcf.gz

    # Step 1b: the ClinVar file must be on this run's build, reused copy or not.
    # A GRCh37 file renamed to chr names passes the contig check above, then
    # misses true hits and matches alleles at unrelated loci. og clinvar
    # ref-check refuses it when its ##reference= line names GRCh37 or hg19, or
    # when bcftools norm -c w finds a REF the reference lacks in more than 1 in
    # 100 of its records.
    bcftools norm -c w -f ${reference} -Ou -o /dev/null "\${CLINVAR_NORM}" 2> clinvar_refcheck.log \\
        || { cat clinvar_refcheck.log >&2; exit 1; }
    og clinvar ref-check --log clinvar_refcheck.log --label ${clinvar} "\${CLINVAR_NORM}"

    # Step 2: PASS records, or '.,PASS' when the caller never writes PASS
    # A failed bcftools fails the task (bash -o pipefail), never reads as "no
    # PASS record"; awk reads to the end, so bcftools never dies of SIGPIPE.
    HAS_PASS=\$(bcftools view -H -f PASS -G ${vcf} | awk 'END { print (NR > 0) }')
    if [ "\${HAS_PASS}" -gt 0 ]; then
        FILTER=PASS
    else
        FILTER=.,PASS
        echo "NOTICE: ${vcf} has no PASS record; using records with FILTER '.' or PASS"
    fi
    if [ -s sample_dropped.txt ]; then
        awk -v OFS='\\t' '{ print \$1, 1, 2147483647 }' sample_dropped.txt > sample_dropped.tsv
        LEFT_OUT=\$(bcftools view -H -f "\${FILTER}" -R sample_dropped.tsv ${vcf} | wc -l | tr -d ' ')
        echo "NOTICE: \${LEFT_OUT} '\${FILTER}' records left out: they lie on \$(grep -c . sample_dropped.txt) contigs that ClinVar or the reference lacks (first ones: \$(awk 'NR <= 5' sample_dropped.txt | paste -sd, -))"
    fi
    # --multi-overlaps .: a 1/2 record splits into 1/. and ./1, not 1/0 and 0/1.
    # -c w warns REF_MISMATCH for a record whose REF is not the reference's and
    # keeps it as written; such a record matches no ClinVar allele, so the log counts them.
    if ! bcftools view -f "\${FILTER}" -T sample_targets.tsv -Ou ${vcf} | \\
        bcftools norm -m -any --old-rec-tag PGP_SPLIT_FROM --multi-overlaps . -c w -f ${reference} -Oz -o ${meta.id}_pass.vcf.gz - 2> norm.log; then
        cat norm.log >&2
        exit 1
    fi
    cat norm.log >&2
    REF_MISMATCH=\$(grep -c '^REF_MISMATCH' norm.log || true)
    # Step 2a: the ledger (bin/filter-ledger on the task PATH), as scripts/06
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\n' ${vcf} \\
        | filter-ledger "\${FILTER}" sample_dropped.txt norm.log > ${meta.id}_clinvar_ledger.tsv
    filter-ledger --notes ${meta.id}_clinvar_ledger.tsv ${vcf}
    bcftools index -t ${meta.id}_pass.vcf.gz
    if [ "\$(bcftools index -n ${meta.id}_pass.vcf.gz)" -eq 0 ]; then
        echo "ERROR: no records left after the '\${FILTER}' filter on the shared contigs" >&2
        exit 1
    fi

    # Step 2b: the combined alleles. A caller can write one complex allele (a
    # delins) as two records a few bases apart on the same haplotype; matched
    # one by one, the parts can hit single-submitter ClinVar records and miss
    # the better reviewed record for the whole allele. bcftools norm -m +any
    # joins only records at the same position, so og clinvar join-adjacent
    # (bin/og, on the task PATH) builds the allele of each pair of neighbours
    # that can be one allele, with the reference bases between the parts read
    # from the reference, left-aligned the way ClinVar is. The candidates
    # matched below are the split calls plus these.
    bcftools view ${meta.id}_pass.vcf.gz \\
        | og clinvar join-adjacent --mode build --fasta ${reference} \\
        | bcftools norm --no-version -c w -d exact -f ${reference} -Oz -o joined.vcf.gz -
    bcftools index -t joined.vcf.gz
    # The candidates lose their ID and the ClinVar tags their header defines, as
    # scripts/06 does: bcftools annotate leaves a tag in place when the matched
    # ClinVar record has no value for it, so a sample VCF annotated before would
    # pass its own old condition or significance off as ClinVar's.
    stale_tags="ID\$(bcftools view -h ${meta.id}_pass.vcf.gz | awk '
        BEGIN { n = split("GENEINFO CLNSIG CLNSIGCONF CLNREVSTAT CLNDN CLNDISDB", t, " "); for (i = 1; i <= n; i++) want[t[i]] = 1 }
        /^##INFO=</ {
            line = \$0; gsub(/"[^"]*"/, "", line)
            if (match(line, /(^##INFO=<|,)ID=[^,>]+/)) {
                id = substr(line, RSTART, RLENGTH); sub(/^.*ID=/, "", id)
                if (id in want && !seen[id]++) s = s ",INFO/" id
            }
        }
        END { printf "%s", s }')"
    bcftools concat --no-version -a -Ou ${meta.id}_pass.vcf.gz joined.vcf.gz \\
        | bcftools annotate --no-version -x "\${stale_tags}" -Oz -o candidates.vcf.gz
    bcftools index -t candidates.vcf.gz
    echo "Combined alleles of neighbouring records: \$(bcftools index -n joined.vcf.gz)"

    # Step 3: sample records matching a ClinVar allele, with ClinVar's ID, gene,
    # significance and review status copied on, kept only where the genotype
    # carries an ALT allele. The match is by allele, so after the split above a
    # 0/0 or ./. record, the 0/0 half of a multiallelic record and a
    # reference-only ALT '.' row would otherwise be listed as hits. The test is a
    # non-zero allele index anywhere in GT, not GT="alt", which drops a half
    # call such as ./1 that does carry the ALT allele.
    # (annotate -a needs an indexed target, so the shared records go to a file first.)
    # --no-version: no command line, with ClinVar's absolute path, in the header.
    # Last, the tag pass marks each part of a matched combined allele
    # (PGP_PART_OF), two hits in one gene that can be one allele but
    # matched no combined record (PGP_ONE_ALLELE), and, from the split calls,
    # a hit with a called variant at most 10 bases away that can sit on its
    # haplotype (PGP_NEIGHBOUR, cis or phase unknown).
    # The condition goes on too, as scripts/06 copies it: CLNDN (ClinVar's
    # disease name) and CLNDISDB (its disease database ids), so a later step
    # can tell which of a gene's diseases ClinVar asserted. bcftools annotate
    # stops on a tag the ClinVar file does not define, so each is copied only
    # when the file's header defines it (every ClinVar release does).
    clinvar_cols="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNREVSTAT\$(bcftools view -h "\${CLINVAR_NORM}" | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
    case "\${clinvar_cols}" in
        *CLNDN*CLNDISDB) ;;
        *) echo "NOTICE: \${CLINVAR_NORM} does not define CLNDN and CLNDISDB; the hits carry no ClinVar condition" ;;
    esac
    bcftools isec --no-version -n=2 -w1 -Oz -o shared.vcf.gz candidates.vcf.gz "\${CLINVAR_PLP}"
    bcftools index -t shared.vcf.gz
    bcftools annotate --no-version -a "\${CLINVAR_PLP}" --pair-logic exact \\
        -c "\${clinvar_cols}" -Ou shared.vcf.gz \\
        | bcftools view --no-version -i 'GT~"[1-9]"' -Ov -o hits_untagged.vcf
    ${genes_notice}
    # Keep the record count with the VCF so step 39 can detect a truncated copy,
    # and the ##fileDate of the ClinVar file matched against, as scripts/06 does.
    og clinvar join-adjacent --mode tag --calls ${meta.id}_pass.vcf.gz ${genes_arg} hits_untagged.vcf > hits_tagged.vcf
    clinvar_filedate=\$(bcftools view -h "\${CLINVAR_NORM}" | awk -F= '/^##fileDate=/ && d == "" { d = \$2 } END { print d }')
    awk -v l="${floor_line}" -v fd="\${clinvar_filedate}" '
        NR == FNR { if (\$0 !~ /^#/) n++; next }
        /^#CHROM/ { print "##PGP_CLINVAR_HIT_COUNT=" n+0; if (l != "") print l; if (fd != "") print "##PGP_CLINVAR_FILEDATE=" fd }
        { print }
    ' hits_tagged.vcf hits_tagged.vcf > ${meta.id}_clinvar_hits.vcf

    # The same hits as a table, one row per hit, as scripts/06 writes it
    # (og clinvar hits --table): the record's nine columns, then the marks
    # the reports show and CLNDN
    og clinvar hits --table ${meta.id}_clinvar_hits.vcf > ${meta.id}_clinvar_hits.tsv

    # Step 3c: the conflicting records some labs call pathogenic, matched as
    # scripts/06 matches them (the same candidates, the subset split and
    # left-aligned on the same contigs), in their own table. Nothing above
    # reads them, so the hits stay exactly what they were.
    if [ "${has_conflicting}" = yes ]; then
        conf_cols="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNSIGCONF,INFO/CLNREVSTAT\$(bcftools view -h clinvar_conflicting_plp.vcf.gz | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
        # The subset must be on this run's build too (Step 1b).
        bcftools view -T clinvar_targets.tsv -Ou clinvar_conflicting_plp.vcf.gz \\
            | bcftools norm --no-version -m -any -c w -f ${reference} -Oz -o conflicting_norm.vcf.gz - 2> conflicting_norm.log \\
            || { cat conflicting_norm.log >&2; exit 1; }
        og clinvar ref-check --log conflicting_norm.log --label clinvar_conflicting_plp.vcf.gz conflicting_norm.vcf.gz
        bcftools index -t conflicting_norm.vcf.gz
        bcftools isec --no-version -n=2 -w1 -Oz -o conflicting_shared.vcf.gz candidates.vcf.gz conflicting_norm.vcf.gz
        bcftools index -t conflicting_shared.vcf.gz
        bcftools annotate --no-version -a conflicting_norm.vcf.gz --pair-logic exact -c "\${conf_cols}" -Ou conflicting_shared.vcf.gz \\
            | bcftools view --no-version -i 'GT~"[1-9]"' -Ov \\
            | og clinvar conflicting-hits --min-gq ${min_gq} --min-dp ${min_dp} > ${meta.id}_clinvar_conflicting.tsv
    else
        og clinvar conflicting-hits --skip 'no --clinvar_conflicting; run setup.sh --refresh clinvar and pass clinvar/clinvar_conflicting_plp_chr.vcf.gz' \\
            > ${meta.id}_clinvar_conflicting.tsv
    fi
    if grep -q '^# not checked: ' ${meta.id}_clinvar_conflicting.tsv; then
        echo "Conflicting records some labs call pathogenic: \$(sed -n '1s/^# //p' ${meta.id}_clinvar_conflicting.tsv)"
    else
        echo "Conflicting records some labs call pathogenic (review with a clinician; not hits): \$(awk 'NR > 1' ${meta.id}_clinvar_conflicting.tsv | grep -c . || true) in ${meta.id}_clinvar_conflicting.tsv"
    fi

    # Step 3b: the always-report list, as scripts/06 builds it: each site's
    # record among the split PASS records, else the gVCF record over it (a
    # reference block gives "ref" with its GQ), else no call, with why; the
    # FILTER, GQ and depth (DP, and a gVCF block's MIN_DP) of a call are read
    # against the floors.
    # query_format FILE: '.' for a GQ, DP or MIN_DP its header does not define.
    query_format() {
        gq=.; dp=.; min_dp=.
        bcftools view -h "\$1" > query_header.txt
        if grep -q '^##FORMAT=<ID=GQ,' query_header.txt; then gq='[%GQ]'; fi
        if grep -q '^##FORMAT=<ID=DP,' query_header.txt; then dp='[%DP]'; fi
        if grep -q '^##FORMAT=<ID=MIN_DP,' query_header.txt; then min_dp='[%MIN_DP]'; fi
        printf '%%CHROM\\\\t%%POS\\\\t%%END\\\\t%%REF\\\\t%%ALT\\\\t[%%GT]\\\\t%s\\\\t%s\\\\t%%FILTER\\\\t%s\\\\n' "\$gq" "\$dp" "\$min_dp"
    }
    # header_contigs FILE: the contigs FILE's header declares, one a line; a
    # site on another contig was not in the input
    header_contigs() {
        bcftools view -h "\$1" | sed -n 's/^##contig=<ID=\\([^,>]*\\).*/\\1/p'
    }
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$1 != "chrom" && NF >= 7 { print \$1, \$2 }' ${sites} | sort -k1,1 -k2,2n -u > sites_pos.tsv
    # The gVCF query reads every record over a site's full REF span.
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$1 != "chrom" && NF >= 7 { print \$1, \$2, \$2 + length(\$3) - 1 }' ${sites} | sort -k1,1 -k2,2n -k3,3n -u > sites_span.tsv
    bcftools query -T sites_pos.tsv -f "\$(query_format ${meta.id}_pass.vcf.gz)" -o sites_vcf.txt ${meta.id}_pass.vcf.gz
    : > sites_gvcf.txt
    if [ "${has_gvcf}" = yes ]; then
        bcftools query -R sites_span.tsv -f "\$(query_format sample.g.vcf.gz)" -o sites_gvcf.txt sample.g.vcf.gz
    fi
    {
        header_contigs ${meta.id}_pass.vcf.gz
        if [ "${has_gvcf}" = yes ]; then header_contigs sample.g.vcf.gz; fi
    } | sort -u > sites_contigs.txt
    og clinvar deep-intronic ${has_gvcf == 'yes' ? '' : '--no-gvcf '}--min-gq ${min_gq} --min-dp ${min_dp} --contigs sites_contigs.txt ${sites} sites_vcf.txt sites_gvcf.txt \\
        > ${meta.id}_clinvar_deep_intronic.tsv
    echo "Known deep intronic sites, always reported:"
    awk -F'\\t' 'NR > 1 { printf "  %s %s %s:%s %s>%s: %s%s\\n", \$5, \$6, \$1, \$2, \$3, \$4, \$8, (\$9 != "" ? ", " \$9 : "") }' \\
        ${meta.id}_clinvar_deep_intronic.tsv

    HITS=\$(grep -c -v '^#' ${meta.id}_clinvar_hits.vcf || true)
    echo "ClinVar pathogenic hits: \${HITS}"
    # Grouped by ClinVar review stars, as scripts/06 prints them
    # (og clinvar hits, bin/og on the task PATH).
    if [ "\${HITS}" -gt 0 ]; then
        og clinvar hits --with-call-evidence ${meta.id}_clinvar_hits.vcf > hit_rows.tsv
        echo "By review status (ClinVar stars):"
        cut -f1 hit_rows.tsv | sort -nr | uniq -c \\
            | awk '{printf "  %d star%s: %d\\n", \$2, (\$2 == 1 ? "" : "s"), \$1}'
        read -r BELOW HELD < <(awk -F'\\t' '\$13 == "yes" { if (\$14 == ".") below++; else held++ } END { print below+0, held+0 }' hit_rows.tsv)
        if [ "\${HELD}" -gt 0 ]; then
            echo "Calls needing clinical confirmation among them: \${HELD}"
        fi
        if [ "\${BELOW}" -gt 0 ] || [ "\${HELD}" -eq 0 ]; then
            echo "Low-confidence calls among them (GQ below ${min_gq} or DP below ${min_dp}): \${BELOW}"
        fi
    fi
    # CFTR 5T (c.1210-12T[5], ClinVar 242535) is variable-penetrance (as scripts/06): its effect
    # depends on the TG repeat on the same copy and on the other copy.
    if awk -F'\\t' 'NR > 1 && \$7 ~ /(^|\\|)CFTR:/ { n = split(\$6, id, ";"); for (i = 1; i <= n; i++) if (id[i] == "242535") f = 1 } END { exit !f }' ${meta.id}_clinvar_hits.tsv; then
      echo "NOTE: a hit is CFTR 5T (c.1210-12T[5], ClinVar 242535), a variable-penetrance allele: its effect depends on the TG repeat on the same copy (TG12 or TG13 raise the risk, TG11 less) and on what the other copy carries. Step 09's CFTR TG and poly-T row says which TG sits on the 5T copy when it can be read (STR_EXTRA_LOCI=yes at setup adds the tract)."
    fi
    echo "Records whose REF differs from the reference (REF_MISMATCH): \${REF_MISMATCH}"
    if [ "\${REF_MISMATCH}" -gt 0 ]; then
        echo "NOTICE: \${REF_MISMATCH} sample records have a REF that is not the reference's (bcftools norm REF_MISMATCH above): they stay as written and match only a ClinVar allele with the same wrong REF, so a finding there can be missed. Check that the VCF was called on this reference."
    fi
    ${genes_unchanged}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_clinvar_hits.vcf ${meta.id}_clinvar_hits.tsv ${meta.id}_clinvar_deep_intronic.tsv ${meta.id}_clinvar_conflicting.tsv
    touch ${meta.id}_clinvar_ledger.tsv
    touch ${meta.id}_pass.vcf.gz
    touch ${meta.id}_pass.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

/*
    CLINVAR_CDNA_CHECK — step 06's cDNA read check of each ClinVar hit
    Spliced cDNA or expression-vector DNA (a lab contaminant) gives alt reads
    clipped exactly at an exon edge, with the rest of the read on the next
    exon; og cdna check counts them for each hit and flags the hit when
    most alt reads are clipped that way and few ref reads are. It reads only
    the reads at the hits; og reads the BAM itself (no pysam). The task keeps
    PYPGX_IMAGE (conf/containers.config), as the bash step does.
    bam and bai are [] for a sample without a BAM, exons [] without
    --gencode_exons: the table then says "not checked" and why. construct is
    assets/construct_variants.tsv: a hit at one of its sites is named in the
    construct_site column and printed with its counts, whatever the verdict.
    Then og cdna scan reads the reads over every exon and writes
    <id>_clinvar_cdna_scan.tsv, the loci with reads across two or more exon
    junctions; ext.cdna_scan = false skips it (the table then says so).

    source 'cpsr' runs the same check on CPSR's P/LP rows instead (the
    CLINICAL workflow): hits_tsv is CPSR's classification table, read with
    og cdna check --cpsr, and the task writes cpsr/<id>_cpsr_cdna_check.tsv
    and no scan, as scripts/17 does. construct is [] there, as scripts/17
    passes no construct catalog.

    Equivalent to: scripts/06-clinvar-screen.sh, step 4, and
    scripts/17-cpsr.sh, the cDNA read check
*/
process CLINVAR_CDNA_CHECK {
    tag "$meta.id"
    label 'process_single'

    // The tables only: CLINVAR_SCREEN's (CPSR's) versions.yml is the one in clinvar/ (cpsr/).
    publishDir { "${params.outdir}/${meta.id}/clinvar" }, mode: params.publish_dir_mode, overwrite: true, pattern: '*_clinvar_cdna_*.tsv'
    publishDir { "${params.outdir}/${meta.id}/cpsr" }, mode: params.publish_dir_mode, overwrite: true, pattern: '*_cpsr_cdna_check.tsv'

    input:
    // Fixed names: a samplesheet path may hold any character, and these go on a command line.
    tuple val(meta), path(hits_tsv), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai')
    path(exons, stageAs: 'exons.bed')
    path(construct, stageAs: 'construct_variants.tsv')
    val(source)   // 'clinvar' (step 06's hits) or 'cpsr' (step 17's classification table)

    output:
    // One source per task: the clinvar tables, or the cpsr one.
    tuple val(meta), path("${meta.id}_clinvar_cdna_check.tsv"), emit: cdna_check,      optional: true
    tuple val(meta), path("${meta.id}_clinvar_cdna_scan.tsv"),  emit: cdna_scan,       optional: true
    tuple val(meta), path("${meta.id}_cpsr_cdna_check.tsv"),    emit: cpsr_cdna_check, optional: true
    path "versions.yml",                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!(source in ['clinvar', 'cpsr'])) {
        error "CLINVAR_CDNA_CHECK: source must be 'clinvar' or 'cpsr', not '${source}'"
    }
    def reads = !bam ? "--skip 'no BAM for this sample in the samplesheet'" :
                !exons ? "--skip 'no GENCODE exons (--gencode_exons)'" :
                "--bam ${bam} --exons ${exons}"
    def scan = task.ext.cdna_scan == false ? "--skip 'ext.cdna_scan = false'" : reads
    def rows = source == 'cpsr' ? "--cpsr ${hits_tsv}" : "--hits ${hits_tsv}"
    def cons = construct ? "--construct ${construct}" : ''
    // The scan reads every exon, whatever the rows: once per sample, with step 06.
    def scan_cmd = source == 'clinvar' ? "og cdna scan --out ${meta.id}_clinvar_cdna_scan.tsv ${scan}" : ''
    """
    og cdna check ${rows} --out ${meta.id}_${source}_cdna_check.tsv ${cons} ${reads}
    ${scan_cmd}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_${source}_cdna_check.tsv
    ${source == 'clinvar' ? "touch ${meta.id}_clinvar_cdna_scan.tsv" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
