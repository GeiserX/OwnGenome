/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CPIC Lookup — Drug-gene recommendations from PharmCAT results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Reads PharmCAT's report.json with og pgx cpic-report (bin/og, on the task
    PATH; the same code scripts/27-cpic-lookup.sh and cargo test -p og-pgx
    run) and writes the gene phenotypes and the medications PharmCAT's own report
    matches to them. With the PYPGX summary it also writes the PharmCAT/pypgx
    comparison (published to pypgx/, as the bash steps do) and warns, in the
    recommendations, about a gene PharmCAT could not call but pypgx did.
    An exome does not run PYPGX: with the VCF in its place, it checks CYP2C19
    against rs4244285 there, as the summary's marker evidence would, and says
    which checks were not done.
    With PGX_CONSENSUS's table it lists the calls other tools gave PharmCAT
    (HLA from T1K, an agreed CYP2D6) and why a gene was held back. When
    PharmCAT has no single result for CYP4F2 or VKORC1, whose warfarin rule
    rests on one position, it adds the genotype PharmCAT read there, labelled
    as a single-position fallback, not a PharmCAT call.
    With --medications (opt-in, a list the user gives) and
    assets/pgx_inhibitors.tsv, a strong or moderate CYP2D6 inhibitor on the
    list gives CYP2D6 a phenoconverted phenotype by CPIC's activity-score
    rule, beside the genotype one; an inhibitor of CYP2C19, CYP2C9, CYP3A4
    or CYP3A5 gets a note.
    With CLINVAR_SCREEN's hits table and assets/pgx_contraindications.tsv, a
    pathogenic or likely pathogenic hit in one of its disease genes (POLG
    and the urea-cycle genes with valproate, HPRT1 with mycophenolate) adds
    a WARNING naming the drug, or a NOTE for one heterozygous hit in a
    recessive urea-cycle gene (a carrier); without the hits the report says
    they were not checked.
    With the VCF or gVCF PharmCAT read, a header from chip-to-vcf.sh (genotyping
    array data) labels every gene result and drug line as an array call to
    confirm with clinical testing.
    Fails when the report yields no gene.

    Equivalent to: scripts/27-cpic-lookup.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The pypgx options: its summary, or the VCF to read the CYP2C19 marker from
// (an exome), or neither. The script and the stub both use them.
def pypgx_options(id, pypgx_summary, marker_vcf) {
    if (pypgx_summary) {
        return "--pypgx ${pypgx_summary} --comparison ${id}_pharmcat_comparison.tsv"
    }
    return marker_vcf ? "--marker-vcf ${marker_vcf}" : ''
}

process CPIC_LOOKUP {
    tag "$meta.id"
    label 'process_single'

    publishDir { "${params.outdir}/${meta.id}/cpic" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_{cpic_recommendations.txt,phenotypes.tsv,cpic.proof}"
    publishDir { "${params.outdir}/${meta.id}/pypgx" }, mode: params.publish_dir_mode, overwrite: true,
        pattern: "*_pharmcat_comparison.tsv"

    input:
    // pypgx_summary is [] when pypgx is not in --tools; consensus is [] when
    // PGX_CONSENSUS did not run for the sample; clinvar_hits is [] when
    // CLINVAR_SCREEN did not run for it; medications is the --medications
    // list for the sample --medications_sample names and [] for every other
    // sample (or without --medications), so no one else's task stages it;
    // marker_vcf is the sample's VCF, with its index (og reads no VCF without
    // one), on an exome, else []; pharmcat_vcf is the gVCF or VCF PharmCAT's
    // calls come from, whose header says whether they are from a genotyping
    // array, in a folder of its own: it can be marker_vcf's file
    tuple val(meta), path(pharmcat_json), path(pypgx_summary), path(consensus), path(clinvar_hits), path(medications), path(marker_vcf), path(marker_vcf_index),
        path(pharmcat_vcf, stageAs: 'source-vcf/*')
    // inhibitors is assets/pgx_inhibitors.tsv; contraindications is
    // assets/pgx_contraindications.tsv
    path(inhibitors)
    path(contraindications)

    output:
    tuple val(meta), path("${meta.id}_cpic_recommendations.txt"), emit: recommendations
    tuple val(meta), path("${meta.id}_phenotypes.tsv"),           emit: phenotypes
    tuple val(meta), path("${meta.id}_cpic.proof"),               emit: proof, optional: true
    tuple val(meta), path("${meta.id}_pharmcat_comparison.tsv"),  emit: comparison, optional: true
    path "versions.yml",                                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def pypgx_args = pypgx_options(meta.id, pypgx_summary, marker_vcf)
    def consensus_args = consensus ? "--consensus ${consensus}" : ''
    def medication_args = medications ? "--medications ${medications} --inhibitors ${inhibitors}" : ''
    def contra_args = contraindications ? "--contraindications ${contraindications}" : ''
    def hits_args = contraindications && clinvar_hits ? "--clinvar-hits ${clinvar_hits}" : ''
    def vcf_args = pharmcat_vcf ? "--vcf ${pharmcat_vcf}" : ''
    """
    og pgx cpic-report \\
        --sample ${meta.id} \\
        --report ${pharmcat_json} \\
        --outdir . \\
        ${pypgx_args} \\
        ${consensus_args} \\
        ${medication_args} \\
        ${contra_args} \\
        ${hits_args} \\
        ${vcf_args}

    og_tree=\$(og --tree-hash)
    printf '"%s":\\n    ubuntu: %s\\n    og: %s\\n    owngenome: %s\\n' "${task.process}" "${task.container.replaceFirst(/^[^:@]+[:@]/, '')}" "\$(og --version)" "\$og_tree" > versions.yml
    """

    stub:
    """
    echo "cpic-report options: ${pypgx_options(meta.id, pypgx_summary, marker_vcf)}"
    touch ${meta.id}_cpic_recommendations.txt
    printf 'Gene\\tDiplotype\\tPhenotype\\tStatus\\n' > ${meta.id}_phenotypes.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ubuntu: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
        owngenome: stub
    END_VERSIONS
    """
}
