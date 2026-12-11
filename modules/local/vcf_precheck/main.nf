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
      array_review — a tagged all-dot chip-to-vcf export gets a PASS copy
                     for clinical filter and slivar. PGx requires opt-in.
    The working copy rewrites FILTER '.' to PASS and preserves other FILTER
    values and the source tag.
    The fallback applies only when the file has no PASS record at all, and
    the log says so. A file with some PASS records is never relaxed.

    Contig names. Harmonize supported primary aliases with the GRCh38
    reference. A canonical name and one of its aliases cannot coexist.

    gVCF. PharmCAT refuses a gVCF, and it decides by the file name too
    (.g.vcf, .genomic.vcf). GVCF:
      blocks  — a ##GVCFBlock header line, or a reference-only record (ALT
                <*>, <NON_REF> or '.') that carries INFO/END
      name    — no blocks, but the file name contains .g.vcf or .genomic.vcf
      none    — neither

    Samples. One samplesheet row is one person. A joint-called VCF holds
    one genotype column per person: slivar keeps the first column's name
    and the other steps read every column, so the results would mix people
    or cover one of them without saying so. A VCF with more than one
    sample stops here, with the sample count, the first five names and the
    bcftools command that keeps one of them.

    Genotype order. If GT is present, it must be the first FORMAT key.
    Several readers take the first sample value as the genotype, so a
    DP:GT:GQ record would read depth as the genotype. Refuse the first such
    record with exit 2 during the FILTER/reference-block scan. Records
    without GT are allowed by this ordering check.

    Build. The pipeline is GRCh38 only. A ##contig line for chr1-22, chrX or
    chrY (or 1-22, X, Y) whose length is not GRCh38's stops here, naming the
    contigs: a GRCh37 (hg19) file named the chr way would otherwise run to
    the end with every coordinate wrong. The lengths are those of the
    reference setup.sh installs (NCBI's no-ALT analysis set), the same for
    every GRCh38 build. Lengths are header lines, so the build is also read
    from the records, whatever the lengths say: input-validation.sh
    refcheck compares the REF bases of up to 100 records of every reference
    contig that has records with the reference, the same check the
    standalone Bash steps and validate-setup.sh run. bcftools norm -c x
    drops a record whose REF differs, and the records it keeps give the
    count. A file called on this reference has none or almost none. More
    than 5% different on any one contig stops here, naming the count, the
    rate and each such contig (a line drawn, not measured).
    Records of which none is on a reference contig, or a comparison bcftools
    norm cannot make, leave the build unverified, and that stops here too.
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
    """
    mkdir checked
    bash "${validator}" normalize "${vcf}" "${reference_fai}" VCF "checked/${vcf.name}" ${index_type}
    if [ ! -e "checked/${vcf.name}" ]; then
        ln -s "\$PWD/${vcf}" "checked/${vcf.name}"
        ln -s "\$PWD/${vcf_index}" "checked/${vcf.name}.${index_type}"
    fi

    # gVCF: by name (PharmCAT's own rule), by header, or by reference blocks
    GVCF=none
    case "${vcf.name}" in
        *.g.vcf*|*.genomic.vcf*) GVCF=name ;;
    esac
    bcftools view -h "checked/${vcf.name}" > header.txt

    # One sample per row: the #CHROM columns after FORMAT are the samples
    awk -F'\\t' '/^#CHROM/ { for (i = 10; i <= NF; i++) print \$i }' header.txt > samples.txt
    N_SAMPLES=\$(wc -l < samples.txt | tr -d ' ')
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
            echo "the result is a variant-only VCF. Split a gvcf for that row with -s alone, so its reference"
            echo "blocks stay.)"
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
            if ((key in want) && len != "" && len != want[key]) print id " " len " " want[key]
        }' header.txt > build_mismatch.txt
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

    # Build, from the records: the shared intake check compares the REF
    # bases of records spread over every reference contig with the
    # reference, whatever the header lengths say (a GRCh37 file given GRCh38
    # lengths by bcftools reheader --fai keeps GRCh37 positions). More than
    # 5% different, or no comparison it can make, stops here.
    bash "${validator}" refcheck "checked/${vcf.name}" "${reference}" "${reference_fai}" "Sample '${meta.id}': ${vcf.name}"

    if grep -q '^##GVCFBlock' header.txt; then
        GVCF=blocks
    fi
    # Keep the header rule for INFO/END, as in the former bcftools query.
    HAS_END=0
    if grep -q '^##INFO=<ID=END,' header.txt; then
        HAS_END=1
    fi

    # One streaming pass: FILTER counts, reference blocks and FORMAT order.
    # Consume every record even on error, so pipefail returns exit 2 instead
    # of an upstream SIGPIPE. Keep only the first offending locus, not rows.
    bcftools view -H "checked/${vcf.name}" \\
        | awk -F'\\t' -v has_end="\${HAS_END}" -v sample='${meta.id}' -v file='${vcf.name}' '
            { if (\$7 == "PASS") p++; else if (\$7 == ".") d++; else o++ }
            has_end && \$8 ~ /(^|;)END=[0-9]+(;|\$)/ && (\$5 == "<*>" || \$5 == "<NON_REF>" || \$5 == ".") { b++ }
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
    echo "${meta.id}: FILTER counts \${FILTER_COUNTS}"
    if [ "\${N_BLOCKS}" -gt 0 ]; then
        GVCF=blocks
    fi
    echo "${meta.id}: gVCF \${GVCF}, reference-block records \${N_BLOCKS}"

    if [ "\${N_PASS}" -gt 0 ]; then
        FILTER_STATUS=pass
    elif [ "\${N_DOT}" -eq 0 ]; then
        FILTER_STATUS=no_pass
    elif [ "${allow_unfiltered}" = "true" ]; then
        FILTER_STATUS=unfiltered
    elif [ "\${N_OTHER}" -eq 0 ] && grep -Fxq '##source=OwnGenome-chip-to-vcf' header.txt; then
        FILTER_STATUS=array_review
    else
        FILTER_STATUS=no_pass
    fi

    if [ "\${FILTER_STATUS}" = "unfiltered" ] || [ "\${FILTER_STATUS}" = "array_review" ]; then
        echo "WARNING: ${meta.id} has no PASS record (\${FILTER_STATUS}), treating FILTER '.' as PASS in the working copy" >&2
        bcftools view "checked/${vcf.name}" \\
            | awk -F'\\t' -v OFS='\\t' '/^#/ { print; next } \$7 == "." { \$7 = "PASS" } { print }' \\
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
