/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INTAKE — the intake gate, the one place the samplesheet is read
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    docs/design/sample-identity.md. Only this file reads --input. It
    gives the rest of the pipeline two things:

    - intake_rows(): the checked samplesheet's facts, one per row, with no
      path in them: the sample, its row number, its sex and the names of
      the columns the row fills. main.nf decides on these at launch.
    - INTAKE: each BAM, CRAM, VCF and gVCF a row gives, through
      INTAKE_FORMAT once, as [meta, row, column, role, [file, index],
      receipt]. og identity format checks the column's role against the
      file's bytes and stops the run on a mismatch, naming the row and
      column. Every step after the gate gets the role INTAKE_FORMAT read,
      never the column, so a VCF in the gvcf column stops here, before
      GVCF_PRECHECK reads or normalizes it. FASTQ files make no format
      claim og can check: the aligners read them. A row's call-pair
      provenance is a table GVCF_PRECHECK checks against the pair.

    The gate holds at run time, not by a scan of the code. INTAKE_FORMAT
    writes a receipt for each file (bin/og-intake-receipt): the row, the
    column, the role and the sha256 of the file and its index. Every later
    intake task (VCF_PRECHECK, GVCF_PRECHECK, ALIGNMENT_PRECHECK,
    CRAM_TO_BAM, IDENTITY_BIND) checks it before reading the file.
    IDENTITY_BIND also checks the companion count. CALLED_RECEIPT
    checks the receipt DeepVariant wrote for its own VCF and index.
    A missing or mismatched receipt stops the run. No function
    here returns a row with its paths: intake_rows() returns facts, and
    intake_check() only checks rows it is given.

    Columns: sample, then one starting point per row:
      fastq_1,fastq_2  reads: trimmed, aligned and called here
      bam,bam_index    a BAM without a VCF: called here
      cram,crai        a CRAM instead of the BAM (read with --reference,
                       which must be the FASTA it was written with)
      vcf,vcf_index    a VCF from any caller, with bam,bam_index or
                       cram,crai optional, and gvcf,gvcf_index optional:
                       the gVCF of the same calls (step 03 writes one), read
                       by PharmCAT and PRS as DEEPVARIANT's would be
    and sex (male or female), required on every row that is called. Rows
    are read and checked before any task starts, so a bad row stops the run
    at once.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INTAKE_FORMAT } from '../modules/local/input_validation/main'

// The columns a row may fill besides sample and sex.
def intake_columns() {
    return ['fastq_1', 'fastq_2', 'bam', 'bam_index', 'cram', 'crai', 'vcf', 'vcf_index',
            'gvcf', 'gvcf_index', 'gvcf_provenance']
}

// Checks the samplesheet's rows and returns their facts (intake_facts).
// A message names the row by its place in the samplesheet (and its
// column), never by the sample's name, a label or a path.
def intake_check(List rows, List tools_list) {
    def prs_requires_gvcf = tools_list.contains('prs') && params.pgs_scoring &&
                            params.prs_keep_ambiguous.toString() == 'true'
    def seen = [:]
    rows.eachWithIndex { row, i ->
        def at = "samplesheet row ${i + 1}"
        if (!row.sample) {
            error "${at} has no 'sample' value. Columns found: ${row.keySet()}"
        }
        // Sanitize sample ID — used in shell commands, file paths, and HTML output
        if (!(row.sample ==~ /^[a-zA-Z0-9._-]+$/) || row.sample in ['.', '..']) {
            error "${at}: the sample name contains invalid characters. Use only a-z, A-Z, 0-9, '.', '_', '-'"
        }
        // CPSR and og take the id as an argument value, where '-x' would
        // read as an option. (CPSR's 3 to 40 characters are handled by
        // bin/cpsr_sample_id.)
        if (row.sample.startsWith('-')) {
            error "${at}: the sample name starts with '-', which tools read as an option. Start it with a letter or digit."
        }
        // The sample's records live in a folder named after it, and og
        // skips dot folders: a name that starts with '.' would hide them
        // from the next run.
        if (row.sample.startsWith('.')) {
            error "${at}: the sample name starts with '.', which would hide the sample's identity record from the next run. Start it with a letter or digit."
        }
        // Sample ids name the output directory and key every per-sample join
        if (seen.containsKey(row.sample)) {
            error "samplesheet rows ${seen[row.sample]} and ${i + 1} name the same sample. Each sample needs exactly one row."
        }
        seen[row.sample] = i + 1
        // Pairs go together
        [['fastq_1', 'fastq_2'], ['bam', 'bam_index'], ['cram', 'crai'], ['vcf', 'vcf_index'], ['gvcf', 'gvcf_index']].each { a, b ->
            if (row[a] && !row[b]) {
                error "${at}: column '${a}' is given without '${b}'. Both are required together."
            }
            if (!row[a] && row[b]) {
                error "${at}: column '${b}' is given without '${a}'. Both are required together."
            }
        }
        if (row.fastq_1 && (row.bam || row.cram || row.vcf)) {
            error "${at}: a row starts from FASTQ or from a BAM, CRAM or VCF, not both. " +
                  "Remove the fastq columns to use the BAM, CRAM or VCF, or the other columns to align the reads."
        }
        if (row.gvcf && !row.vcf) {
            error "${at}: a gvcf goes with the vcf it belongs to. A row without a VCF is " +
                  "called here, and DEEPVARIANT writes its own gVCF: remove the gvcf columns, or add the vcf."
        }
        if (row.gvcf_provenance && !row.gvcf) {
            error "${at}: gvcf_provenance requires gvcf and gvcf_index."
        }
        // A supplied VCF bypasses DeepVariant. Refuse an invalid PRS option
        // here, before report-only task handling can turn it into a skipped result.
        if (prs_requires_gvcf && row.vcf && !row.gvcf) {
            error "${at}: --prs_keep_ambiguous needs the sample's gVCF (WGS). " +
                  "Add the 'gvcf' and 'gvcf_index' columns for this VCF, or leave --prs_keep_ambiguous out."
        }
        if (row.bam && row.cram) {
            error "${at}: the row has both a BAM and a CRAM. Keep one of them."
        }
        if (row.cram && !(row.cram ==~ /.*\.cram$/)) {
            error "${at}, column cram: the file name does not end in .cram. " +
                  "A BAM goes in the bam column."
        }
        if (!row.fastq_1 && !row.bam && !row.cram && !row.vcf) {
            error "${at}: the row has no input. Give fastq_1 and fastq_2, or bam and bam_index, " +
                  "or cram and crai, or vcf and vcf_index (with an optional bam and bam_index, or cram and crai)."
        }
        // Sex sets the chrX/chrY ploidy of DeepVariant and of ExpansionHunter
        // (whose default is female), and INDEXCOV checks it against the BAM
        if (row.sex && !(row.sex.toLowerCase() in ['male', 'female'])) {
            error "${at}, column sex: the value is not recognised. Use 'male' or 'female'."
        }
        if ((row.fastq_1 || ((row.bam || row.cram) && !row.vcf)) && !row.sex) {
            error "${at}: DeepVariant calls this row and needs the sample's sex: a male sample " +
                  "is called haploid on chrX and chrY outside the pseudoautosomal regions. Add a 'sex' column " +
                  "(male or female)."
        }
        if (tools_list.contains('expansion_hunter') && (row.bam || row.cram) && !row.sex) {
            error "${at}: expansion_hunter needs the sample's sex to genotype chrX loci. " +
                  "Add a 'sex' column (male or female) to the samplesheet, or remove 'expansion_hunter' from --tools."
        }
    }
    return intake_facts(rows)
}

// A row's facts: no path, only what main.nf decides on.
def intake_facts(List rows) {
    def columns = intake_columns()
    return rows.withIndex().collect { row, i ->
        [sample: row.sample, row: i + 1, sex: row.sex ? row.sex.toLowerCase() : null,
         given: columns.findAll { c -> row[c] }]
    }
}

// The checked samplesheet's facts, one per row, in its order.
def intake_rows(List tools_list) {
    if (!params.input) {
        error "Please provide a samplesheet with --input <samplesheet.csv>"
    }
    return intake_check(file(params.input, checkIfExists: true).splitCsv(header: true, strip: true), tools_list)
}

// The meta map of a row: its sample and sex.
def intake_meta(Map row) {
    return [id: row.sample, sex: row.sex ? row.sex.toLowerCase() : null]
}

workflow INTAKE {
    take:
    rows        // intake_rows(tools_list): the facts main.nf decided on
    tools_list

    main:
    // Read again here, so no row leaves this file. The facts must be the
    // ones main.nf decided on: a samplesheet changed in between stops the run.
    def sheet = file(params.input, checkIfExists: true).splitCsv(header: true, strip: true)
    if (intake_check(sheet, tools_list) != rows) {
        error "the samplesheet changed while the run was starting. Start the run again."
    }
    def index_of = [bam: 'bam_index', cram: 'crai', vcf: 'vcf_index', gvcf: 'gvcf_index']
    ch_intake = channel.fromList(sheet.withIndex().collectMany { row, i ->
        index_of.findAll { column, _index -> row[column] }.collect { column, index ->
            def f = file(row[column], checkIfExists: true)
            def x = file(row[index], checkIfExists: true)
            [intake_meta(row), i + 1, column, [f, x], f, x]
        }
    })
    ch_fastq = channel.fromList(sheet.findAll { row -> row.fastq_1 }.collect { row ->
        [intake_meta(row), file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]
    })
    ch_proof = channel.fromList(sheet.withIndex().findAll { row, _i -> row.gvcf }.collect { row, i ->
        def proof = file(row.gvcf_provenance ?: "${row.gvcf}.pair.tsv")
        if (!proof.exists()) {
            error "samplesheet row ${i + 1}, column gvcf_provenance: the companion gVCF has no " +
                  "call-pair provenance. Supply gvcf_provenance (docs/nextflow.md) or remove the companion gVCF columns."
        }
        [row.sample, proof]
    })
    INTAKE_FORMAT(ch_intake)

    emit:
    checked  = INTAKE_FORMAT.out.input   // [meta, row, column, role, [file, index], receipt]
    fastq    = ch_fastq                  // [meta, fastq_1, fastq_2]
    proof    = ch_proof                  // [sample, call-pair provenance]
    versions = INTAKE_FORMAT.out.versions
}
