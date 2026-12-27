/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VCF_PRECHECK — Look at each input VCF once, before any analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Reports three facts per sample; main.nf decides what to do with them,
    so every stop names the sample and says how to fix the file. The
    sample count, build and FORMAT order checks stop here on invalid input.

    FILTER values. Clinical filter and slivar keep only FILTER=PASS records.
    FILTER_STATUS:
      pass         — at least one PASS record; the VCF is used as given
      no_pass      — no PASS record and neither fallback applies; main.nf
                     stops the run naming the sample
      unfiltered   — --allow_unfiltered enables the PASS copy for all steps
                     when the VCF has FILTER '.' records
      array_review — a tagged array VCF (##source=OwnGenome-chip-to-vcf or
                     ##PGP_SOURCE=genotyping_array): all-dot, or with PASS
                     records but no --allow_unfiltered. It gets a copy for
                     clinical filter and slivar. PGx requires opt-in,
                     whatever the FILTER values say.
    The working copy rewrites FILTER '.' to PASS and preserves other FILTER
    values and the source tag.
    The fallback applies only when the file has no PASS record at all, and
    the log says so. A file with some PASS records is never relaxed.

    Contig names. Harmonize supported primary aliases with the GRCh38
    reference. A canonical name and one of its aliases cannot coexist.

    gVCF. PharmCAT refuses a gVCF, and it decides by the file name too
    (.g.vcf, .genomic.vcf). GVCF:
      blocks  — a ##GVCFBlock header line, or a reference-only record (ALT
                <*>, <NON_REF> or '.') that carries INFO/END, or (VCF 4.5)
                an ALT <*> or <NON_REF> record whose FORMAT has LEN, the
                block length per sample, when ##FORMAT=<ID=LEN is declared
      name    — no blocks, but the file name contains .g.vcf or .genomic.vcf
      none    — neither

    Samples. One samplesheet row is one person. A joint-called VCF holds
    one genotype column per person: slivar keeps the first column's name
    and the other steps read every column, so the results would mix people
    or cover one of them without saying so. A VCF with more than one
    sample stops here, with the sample count, the first five names and the
    bcftools command that keeps one of them. A VCF with no named sample (a
    sites-only file) holds nobody's genotypes, so it stops too.

    Genotype order. If GT is present, it must be the first FORMAT key.
    Several readers take the first sample value as the genotype, so a
    DP:GT:GQ record would read depth as the genotype. Refuse the first such
    record with exit 2 during the FILTER/reference-block scan. Records
    without GT are allowed by this ordering check.

    Sex. A row that declares a sex has it read against the VCF: the share
    of heterozygous calls among the ALT SNV calls on chrX outside the PARs
    (below 15% one X, above 35% two). A disagreement stops the run, or with
    --sex_check warn is logged; fewer than 100 such calls is not checked.

    Build. The pipeline is GRCh38 only. A ##contig line for chr1-22, chrX or
    chrY (or 1-22, X, Y) whose length is not GRCh38's stops here, naming the
    contigs: a GRCh37 (hg19) file named the chr way would otherwise run to
    the end with every coordinate wrong. The lengths are those of the
    reference setup.sh installs (NCBI's no-ALT analysis set), the same for
    every GRCh38 build.
    Those lengths are the file's own claim: a GRCh37 file whose header was
    rewritten, or one a converter gave GRCh38's names, passes them. So the
    REF bases are compared with the reference whatever the header says
    (ref-anchors in scripts/lib/input-validation.sh, which og setup check
    runs too): of the records that can tell the builds apart, the first 1000
    and one of each 100 kb window every 5 Mb. A record cannot when it lies
    where GRCh37 and GRCh38 have the same positions. On GRCh38 none or almost
    none differ; on another build most do. More than 5% different stops here,
    naming the count and the rate (a line drawn, not measured); under GRCh38
    lengths it takes three such records, so one odd record in a small file is
    not a build. Fewer than 20 compared records can stop the run by that rule
    too. When they do not, or bcftools norm fails, nothing proves the build:
    the run goes on, and main.nf warns with the count.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process VCF_PRECHECK {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path reference
    path reference_fai
    path validator

    output:
    tuple val(meta), env('FILTER_STATUS'), env('FILTER_COUNTS'), env('GVCF'), emit: status
    tuple val(meta), path("checked/${vcf.name}"),
                     path("checked/${vcf.name}.${vcf_index.name.tokenize('.').last()}"), emit: prepared
    tuple val(meta), path("${meta.id}.unfiltered_as_pass.vcf.gz"),
                     path("${meta.id}.unfiltered_as_pass.vcf.gz.tbi"), emit: relaxed, optional: true
    path "versions.yml",                                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def allow_unfiltered = params.allow_unfiltered?.toString() == 'true' ? 'true' : 'false'
    def index_type = vcf_index.name.endsWith('.csi') ? 'csi' : 'tbi'
    def declared_sex = meta.sex ? meta.sex.toString().toLowerCase() : ''
    def sex_check = params.sex_check?.toString() == 'warn' ? 'warn' : 'fail'
    """
    # One stream: Nextflow's wrapper copies stdout and stderr into one log with two
    # tee processes, and the tee of Ubuntu 26.04 can write over the other's lines.
    exec >&2

    # The user's index is never read: a stale one, or one made for another
    # file, hides a contig from every reader (bcftools index -s reads the
    # contigs from the index), the alias check of normalize first. The index
    # is built here from the data before anything reads the file, once, since
    # Nextflow caches the task (docs/design/cache-keys.md).
    mkdir checked norm
    ln -s "\$PWD/${vcf}" "checked/${vcf.name}"
    if [ "${index_type}" = csi ]; then bcftools index -c "checked/${vcf.name}"; else bcftools index -t "checked/${vcf.name}"; fi
    # Chromosome aliases (1, MT) renamed, and INFO keys and header lines that
    # start with PGP_ left out: they are the pipeline's own names, and every
    # later module trusts them. normalize writes a copy only when it must.
    bash "${validator}" normalize "checked/${vcf.name}" "${reference_fai}" VCF "norm/${vcf.name}" ${index_type}
    if [ -e "norm/${vcf.name}" ]; then
        mv -f "norm/${vcf.name}" "checked/${vcf.name}"
        mv -f "norm/${vcf.name}.${index_type}" "checked/${vcf.name}.${index_type}"
    fi

    # gVCF: by name (PharmCAT's own rule), by header, or by reference blocks
    GVCF=none
    case "${vcf.name}" in
        *.g.vcf*|*.genomic.vcf*) GVCF=name ;;
    esac
    bcftools view -h "checked/${vcf.name}" > header.txt

    # One sample per row: the #CHROM columns after FORMAT are the samples
    awk -F'\\t' '/^#CHROM/ { for (i = 10; i <= NF; i++) if (\$i != "") print \$i }' header.txt > samples.txt
    N_SAMPLES=\$(wc -l < samples.txt | tr -d ' ')
    if [ "\${N_SAMPLES}" -eq 0 ]; then
        {
            echo "ERROR: Sample '${meta.id}': ${vcf.name} holds no sample: its #CHROM line names nobody after FORMAT."
            echo "A sites-only file lists variants without genotypes, so no step can say what this person carries."
            echo "Give the VCF that has the person's genotype column, or start from the BAM or the FASTQ."
        } >&2
        exit 1
    fi
    if [ "\${N_SAMPLES}" -gt 1 ]; then
        NAMES=\$(awk 'NR <= 5' samples.txt | paste -sd, - | sed 's/,/, /g')
        if [ "\${N_SAMPLES}" -gt 5 ]; then NAMES="\${NAMES}, ..."; fi
        # Shell-quoted: a sample name is free text, and the command is for copying
        FIRST=\$(awk 'NR == 1' samples.txt)
        FIRST_Q=\$(printf '%q' "\${FIRST}")
        VCF_Q=\$(printf '%q' "${vcf.name}")
        {
            echo "ERROR: Sample '${meta.id}': ${vcf.name} holds \${N_SAMPLES} samples (\${NAMES})."
            echo "One samplesheet row is one sample, and the steps would mix their genotypes. Keep one"
            echo "sample's column, index the new file, and give each sample its own row, for example:"
            echo "    bcftools view -s \${FIRST_Q} -a -c 1 -Oz -o \${FIRST_Q}.vcf.gz \${VCF_Q}"
            echo "    bcftools index -t \${FIRST_Q}.vcf.gz"
            echo "(-a drops the ALT alleles that sample does not carry, -c 1 the sites where it carries none:"
            echo "the result is a variant-only VCF, which suits a joint-called file.)"
            echo "A file that lists every site for every sample, such as a chip or array export, holds 0/0"
            echo "calls that later steps read. Split it, and a gvcf, with -s alone, so they stay:"
            echo "    bcftools view -s \${FIRST_Q} -Oz -o \${FIRST_Q}.vcf.gz \${VCF_Q}"
        } >&2
        exit 1
    fi

    # Build: every ##contig length of chr1-22, X and Y must be GRCh38's
    awk -v grch38='1:248956422 2:242193529 3:198295559 4:190214555 5:181538259 6:170805979 7:159345973 8:145138636 9:138394717 10:133797422 11:135086622 12:133275309 13:114364328 14:107043718 15:101991189 16:90338345 17:83257441 18:80373285 19:58617616 20:64444167 21:46709983 22:50818468 X:156040895 Y:57227415' '
        BEGIN { n = split(grch38, a, " "); for (i = 1; i <= n; i++) { split(a[i], kv, ":"); want[kv[1]] = kv[2] } }
        /^##contig=</ {
            id = ""; len = ""
            if (match(\$0, /[<,]ID=[^,>]+/)) id = substr(\$0, RSTART + 4, RLENGTH - 4)
            if (match(\$0, /[<,]length=[0-9]+/)) len = substr(\$0, RSTART + 8, RLENGTH - 8)
            key = id; sub(/^chr/, "", key)
            if ((key in want) && len != "") {
                n_len++
                if (len != want[key]) print id " " len " " want[key]
            }
        }
        END { print n_len + 0 > "build_lengths.txt" }' header.txt > build_mismatch.txt
    if [ -s build_mismatch.txt ]; then
        N_WRONG=\$(wc -l < build_mismatch.txt | tr -d ' ')
        {
            echo "ERROR: Sample '${meta.id}': ${vcf.name} is not on GRCh38. Its header gives \${N_WRONG} contig length(s) that"
            echo "GRCh38 does not have:"
            awk 'NR <= 5 { printf "    %s length %s (GRCh38: %s)\\n", \$1, \$2, \$3 }' build_mismatch.txt
            if grep -Eq '^(chr)?1 249250621 ' build_mismatch.txt; then
                echo "A chr1 length of 249250621 is GRCh37 (hg19)."
            fi
            echo "The pipeline needs GRCh38: every position would be read on the wrong build. Renaming the"
            echo "contigs does not fix that. Get a GRCh38 VCF from your provider, or start from the FASTQ"
            echo "so the pipeline aligns and calls the reads on GRCh38 (docs/vendor-guide.md, Genome Build)."
        } >&2
        exit 1
    fi

    # Build, by the REF bases: the header's lengths are what the file says
    # about itself, the bases at its own positions are evidence.
    if [ "\$(cat build_lengths.txt)" -gt 0 ]; then
        CLAIM="Its header gives GRCh38's contig lengths, but"
        MIN_DIFF=3
    else
        CLAIM="Its header gives no contig lengths, and"
        MIN_DIFF=1
    fi
    BUILD_NOTE=
    if bash "${validator}" ref-anchors "checked/${vcf.name}" ${reference} ${reference_fai} > ref_anchors.txt; then
        read -r N_SPOT N_DIFF < ref_anchors.txt
        # Too few of them prove nothing: main.nf says so with this text.
        if [ "\${N_SPOT}" -lt 20 ]; then
            BUILD_NOTE="; build not proven: \${N_SPOT} records that can tell GRCh38 from another build"
        fi
        if [ "\${N_SPOT}" -eq 0 ]; then
            echo "${meta.id}: no record that could tell GRCh38 from GRCh37: REF bases not compared"
            if [ "\${MIN_DIFF}" -eq 1 ]; then
                echo "WARNING: ${meta.id}: nothing in ${vcf.name} shows its build: the header gives no contig lengths, and no record could be compared. Check that it is on GRCh38 (docs/vendor-guide.md, Genome Build)." >&2
            else
                echo "WARNING: ${meta.id}: only the header of ${vcf.name} says that it is on GRCh38: no record could be compared. Check it (docs/vendor-guide.md, Genome Build)." >&2
            fi
        else
            PCT=\$(awk -v d="\${N_DIFF}" -v n="\${N_SPOT}" 'BEGIN { printf "%.1f", 100 * d / n }')
            NOTE=
            if [ "\${N_SPOT}" -lt 20 ]; then NOTE=": too few to show the build"; fi
            echo "${meta.id}: REF bases differ from the reference in \${N_DIFF} of \${N_SPOT} compared records (\${PCT}%)\${NOTE}"
            if [ "\${N_DIFF}" -ge "\${MIN_DIFF}" ] && [ \$((N_DIFF * 20)) -gt "\${N_SPOT}" ]; then
                {
                    echo "ERROR: Sample '${meta.id}': ${vcf.name} is not on GRCh38. \${CLAIM}"
                    echo "its REF bases are not the reference's: they differ in \${N_DIFF} of \${N_SPOT} compared records (\${PCT}%)."
                    echo "On GRCh38 none or almost none differ; more than 5% stops the run. The file is on another build"
                    echo "(GRCh37, hg19, for example), and every position would be read on the wrong one. Renaming the"
                    echo "contigs or changing the header does not fix that. Get a GRCh38 VCF from your provider, or"
                    echo "start from the FASTQ so the pipeline aligns and calls the reads on GRCh38"
                    echo "(docs/vendor-guide.md, Genome Build)."
                } >&2
                exit 1
            fi
        fi
    else
        BUILD_NOTE="; build not proven: its REF bases could not be compared"
        echo "WARNING: ${meta.id}: could not compare the REF bases of ${vcf.name} with the reference (see above)" >&2
    fi

    if grep -q '^##GVCFBlock' header.txt; then
        GVCF=blocks
    fi
    # Keep the header rule for INFO/END, as in the former bcftools query.
    HAS_END=0
    if grep -q '^##INFO=<ID=END,' header.txt; then
        HAS_END=1
    fi
    # VCF 4.5 gives a block's length per sample in FORMAT/LEN, with or
    # without INFO/END.
    HAS_LEN=0
    if grep -q '^##FORMAT=<ID=LEN,' header.txt; then
        HAS_LEN=1
    fi

    # One streaming pass: FILTER counts, reference blocks and FORMAT order.
    # Consume every record even on error, so pipefail returns exit 2 instead
    # of an upstream SIGPIPE. Keep only the first offending locus, not rows.
    bcftools view -H "checked/${vcf.name}" \\
        | awk -F'\\t' -v has_end="\${HAS_END}" -v has_len="\${HAS_LEN}" -v sample='${meta.id}' -v file='${vcf.name}' '
            { if (\$7 == "PASS") p++; else if (\$7 == ".") d++; else o++ }
            (has_end && \$8 ~ /(^|;)END=[0-9]+(;|\$)/ && (\$5 == "<*>" || \$5 == "<NON_REF>" || \$5 == ".")) ||
                (has_len && NF >= 9 && \$9 ~ /(^|:)LEN(:|\$)/ && (\$5 == "<*>" || \$5 == "<NON_REF>")) { b++ }
            NF >= 9 && \$9 ~ /(^|:)GT(:|\$)/ && \$9 !~ /^GT(:|\$)/ && bad == "" {
                bad = \$1 ":" \$2; format = \$9
            }
            END {
                if (bad != "") {
                    printf "ERROR: Sample \\047%s\\047: %s has GT after another FORMAT key at %s (FORMAT %s).\\n", sample, file, bad, format > "/dev/stderr"
                    print "GT must be the first FORMAT key when present. Otherwise depth or quality can be read as the genotype." > "/dev/stderr"
                    print "Ask the provider for a corrected VCF, or reorder FORMAT keys and each sample\\047s values together." > "/dev/stderr"
                    print "Then compress with bcftools view -Oz -o corrected.vcf.gz corrected.vcf and index with bcftools index -t corrected.vcf.gz." > "/dev/stderr"
                    print "bcftools norm alone does not move GT to the first position." > "/dev/stderr"
                    exit 2
                }
                printf "%d %d %d %d\\n", p, d, o, b
            }' > filter_counts.txt
    read -r N_PASS N_DOT N_OTHER N_BLOCKS < filter_counts.txt
    FILTER_COUNTS="PASS=\${N_PASS} .=\${N_DOT} other=\${N_OTHER}"
    # One PASS record makes every step read PASS records only. A type of
    # variant whose records all say '.' (indels, when a caller filtered the
    # SNVs alone) is then read by none of them: main.nf warns with this text.
    if [ "\${N_PASS}" -gt 0 ] && [ "\${N_DOT}" -gt 0 ]; then
        bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\n' "checked/${vcf.name}" | filter-ledger PASS > filter_ledger.tsv
        filter-ledger --notes filter_ledger.tsv "${vcf.name}" >&2
        FILTER_COUNTS+=\$(awk -F'\\t' '\$NF == "half_filtered" { printf "; half-filtered: %d %s records with no PASS", \$3, \$1 }' filter_ledger.tsv)
    fi
    FILTER_COUNTS+="\${BUILD_NOTE}"
    echo "${meta.id}: FILTER counts \${FILTER_COUNTS}"
    if [ "\${N_BLOCKS}" -gt 0 ]; then
        GVCF=blocks
    fi
    echo "${meta.id}: gVCF \${GVCF}, reference-block records \${N_BLOCKS}"

    # Sex: the declared sex picks the PRS sex-specific percentiles and the
    # consumer export's chrX and chrY ploidy, and the BAM checks (INDEXCOV,
    # somalier) never see a VCF-only row. Among the PASS (or '.') SNV calls
    # that carry an ALT allele on chrX outside the PARs (GRCh38
    # 2781480-155701382), one X gives almost no heterozygous call and two X
    # give about half or more: below 15% reads male, above 35% female, and
    # in between is not decided. Fewer than 100 such calls (a sparse chip
    # VCF) is not checked. A disagreement stops the run, or is logged with
    # --sex_check warn. chrY calls outside its PARs only go in the message.
    DECLARED_SEX='${declared_sex}'
    SEX_CHECK='${sex_check}'
    if [ -z "\${DECLARED_SEX}" ]; then
        echo "${meta.id}: no sex declared: not checked against the VCF"
    else
        bcftools view -H -f 'PASS,.' -v snps -t chrX,chrY "checked/${vcf.name}" \\
            | awk -F'\\t' '
                {
                    if (NF < 10 || \$9 !~ /^GT(:|\$)/) next
                    split(\$10, f, ":")
                    n = split(f[1], a, /[\\/|]/)
                    n_alt = split(\$5, alt_values, ",")
                    snv = 0
                    for (i = 1; i <= n; i++) {
                        if (a[i] != "." && a[i] > 0 && a[i] <= n_alt &&
                            length(\$4) == 1 && length(alt_values[a[i]]) == 1) snv = 1
                    }
                    if (!snv) next
                    alt = 0; het = 0
                    if (n == 1 && a[1] != "." && a[1] > 0) alt = 1
                    if (n == 2 && a[1] != "." && a[2] != ".") {
                        alt = (a[1] > 0 || a[2] > 0)
                        het = (a[1] != a[2])
                    }
                    if (!alt || \$2 < 2781480) next
                    if (\$1 == "chrX" && \$2 <= 155701382) { x++; h += het }
                    if (\$1 == "chrY" && \$2 <= 56887902) y++
                }
                END { printf "%d %d %d\\n", x, h, y }' > sex_counts.txt
        read -r N_X N_X_HET N_Y < sex_counts.txt
        if [ "\${N_X}" -lt 100 ]; then
            echo "${meta.id}: sex not checked against the VCF: \${N_X} ALT SNV calls on chrX outside the PARs (needs 100)"
        else
            read -r HET_PCT INFERRED_SEX <<< "\$(awk -v h="\${N_X_HET}" -v n="\${N_X}" 'BEGIN {
                f = h / n; printf "%.1f %s\\n", 100 * f, (f < 0.15 ? "male" : (f > 0.35 ? "female" : "undecided")) }')"
            SEX_FACTS="\${N_X_HET} of \${N_X} ALT SNV calls on chrX outside the PARs are heterozygous (\${HET_PCT}%), and \${N_Y} chrY ones"
            echo "${meta.id}: \${SEX_FACTS}: reads as \${INFERRED_SEX}, declared \${DECLARED_SEX}"
            if [ "\${INFERRED_SEX}" != undecided ] && [ "\${INFERRED_SEX}" != "\${DECLARED_SEX}" ]; then
                SEX_MSG="Sample '${meta.id}': the samplesheet declares \${DECLARED_SEX}, but ${vcf.name} reads as \${INFERRED_SEX}: \${SEX_FACTS}. The declared sex picks the sex-specific PRS percentiles and the chrX and chrY ploidy of the consumer export."
                if [ "\${SEX_CHECK}" = warn ]; then
                    echo "WARNING: \${SEX_MSG} --sex_check warn is set: going on with \${DECLARED_SEX}." >&2
                else
                    echo "ERROR: \${SEX_MSG} Correct the sex column, or rerun with --sex_check warn to go on with the declared sex." >&2
                    exit 1
                fi
            fi
        fi
    fi  # the sex check

    # Array provenance, as og_clinvar::array_source reads it. FILTER says
    # which site filters a record passed, not which assay made the call, so
    # a tagged array VCF whose records say PASS still needs the opt-in for PGx.
    # Older chip-to-vcf files keep only bcftools' converter command line.
    ARRAY=0
    if awk '
        \$0 == "##source=OwnGenome-chip-to-vcf" || \$0 == "##PGP_SOURCE=genotyping_array" { found = 1 }
        index(\$0, "##bcftools_convertCommand=convert --tsv2vcf ") == 1 && index(\$0, "/raw/") && index(\$0, "_tsv2vcf.tsv") { found = 1 }
        END { exit !found }' header.txt; then
        ARRAY=1
    fi

    if [ "\${N_PASS}" -gt 0 ] && [ "\${ARRAY}" -eq 1 ] && [ "${allow_unfiltered}" != "true" ]; then
        FILTER_STATUS=array_review
    elif [ "\${N_PASS}" -gt 0 ]; then

        FILTER_STATUS=pass
    elif [ "\${N_DOT}" -eq 0 ]; then
        FILTER_STATUS=no_pass
    elif [ "${allow_unfiltered}" = "true" ]; then
        FILTER_STATUS=unfiltered
    elif [ "\${N_OTHER}" -eq 0 ] && [ "\${ARRAY}" -eq 1 ]; then
        FILTER_STATUS=array_review
    else
        FILTER_STATUS=no_pass
    fi

    # The copy relaxes FILTER '.' only when no record says PASS; a tagged
    # array VCF with PASS records keeps its FILTER values as given.
    RELAX=0
    if [ "\${N_PASS}" -eq 0 ]; then
        RELAX=1
    fi
    if [ "\${FILTER_STATUS}" = "array_review" ] && [ "\${RELAX}" -eq 1 ]; then
        echo "WARNING: ${meta.id} is a genotyping array VCF with no PASS record (array_review: PGx only with --allow_unfiltered), treating FILTER '.' as PASS in the working copy" >&2
    elif [ "\${FILTER_STATUS}" = "array_review" ]; then
        echo "WARNING: ${meta.id} is a genotyping array VCF (array_review): FILTER PASS does not enable PGx on array calls without --allow_unfiltered" >&2
    elif [ "\${FILTER_STATUS}" = "unfiltered" ]; then
        echo "WARNING: ${meta.id} has no PASS record (unfiltered), treating FILTER '.' as PASS in the working copy" >&2
    fi
    if [ "\${FILTER_STATUS}" = "unfiltered" ] || [ "\${FILTER_STATUS}" = "array_review" ]; then
        bcftools view "checked/${vcf.name}" \\
            | awk -F'\\t' -v OFS='\\t' -v relax="\${RELAX}" '/^#/ { print; next } relax && \$7 == "." { \$7 = "PASS" } { print }' \\
            | bcftools view -Oz -o ${meta.id}.unfiltered_as_pass.vcf.gz
        bcftools index -t ${meta.id}.unfiltered_as_pass.vcf.gz
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    FILTER_STATUS=pass
    FILTER_COUNTS="stub"
    GVCF=none
    mkdir checked
    touch "checked/${vcf.name}" "checked/${vcf.name}.${vcf_index.name.tokenize('.').last()}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
