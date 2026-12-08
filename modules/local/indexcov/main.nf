/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INDEXCOV — Coverage QC and the sex check, from the BAM index alone
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    goleft indexcov reads only the .bai (seconds per sample) and writes
    per-chromosome coverage plots and a .ped row with the sex it infers from
    the chrX and chrY copy numbers.

    The process only reports: <sample>_sex_check.tsv holds the inferred sex
    (male, female or unknown) and CNchrX and CNchrY, read from the .ped by
    column name. workflows/upstream.nf compares it with the samplesheet's
    sex before DeepVariant or any other BAM step starts, since they take the
    declared sex: a mismatch is logged (the default --sex_check warn) or
    stops the run (--sex_check fail). A row with no sex takes the sex
    SEX_FROM_COVERAGE calls from the .ped's copy numbers instead.

    Equivalent to: scripts/16-indexcov.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process INDEXCOV {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_sex_check.tsv"), emit: sex
    tuple val(meta), path("indexcov"),                 emit: indexcov
    path "versions.yml",                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    goleft indexcov --directory indexcov ${bam}
    PED=indexcov/indexcov-indexcov.ped
    if [ ! -s "\$PED" ]; then
        echo "ERROR: goleft wrote no \$PED" >&2
        exit 1
    fi

    # goleft's .ped columns: #family_id sample_id paternal_id maternal_id sex
    # phenotype CNchrX CNchrY ...; sex in PED coding (1 male, 2 female).
    awk -v OFS='\\t' '
        /^#/ { for (i = 1; i <= NF; i++) { h = \$i; sub(/^#/, "", h); col[h] = i } next }
        { split(\$0, f) }
        END {
            if (!("sex" in col)) { print "ERROR: no sex column in the .ped header" > "/dev/stderr"; exit 1 }
            s = f[col["sex"]]
            sex = (s == "1") ? "male" : (s == "2") ? "female" : "unknown"
            x = ("CNchrX" in col) ? f[col["CNchrX"]] : "NA"
            y = ("CNchrY" in col) ? f[col["CNchrY"]] : "NA"
            print "inferred_sex", "CNchrX", "CNchrY"
            print sex, x, y
        }' "\$PED" > ${meta.id}_sex_check.tsv
    cat ${meta.id}_sex_check.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        goleft: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    // The stub agrees with the samplesheet, so a stub run never stops here,
    // unless the BAM's name holds ".stub-male.": that BAM reads male whatever
    // the row says (tests/test_sex_optional.sh: a sex inferred from the
    // index reaches DeepVariant; a declared female is a mismatch). Any other
    // row with no sex reads unknown.
    // Its .ped carries the copy numbers SEX_FROM_COVERAGE reads: 1 and 1
    // for male, 2 and 0 for female, 1.48 and 0.31 for unknown.
    def stub_sex = bam.name.contains('.stub-male.') ? 'male' : (meta.sex ?: 'unknown')
    def cn = [male: '1.00\\t1.00', female: '2.00\\t0.00'][stub_sex] ?: '1.48\\t0.31'
    """
    mkdir -p indexcov
    printf 'inferred_sex\\tCNchrX\\tCNchrY\\n%s\\tNA\\tNA\\n' ${stub_sex} > ${meta.id}_sex_check.tsv
    printf '#family_id\\tsample_id\\tpaternal_id\\tmaternal_id\\tsex\\tphenotype\\tCNchrX\\tCNchrY\\tbins.out\\tbins.lo\\tbins.hi\\tbins.in\\tslope\\tp.out\\n' > indexcov/indexcov-indexcov.ped
    printf 'unknown\\t%s\\t-9\\t-9\\t-9\\t-9\\t%b\\t9000\\t4000\\t1500\\t160000\\t0.950\\t0.06\\n' ${meta.id} '${cn}' >> indexcov/indexcov-indexcov.ped

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        goleft: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
