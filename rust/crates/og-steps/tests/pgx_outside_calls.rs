//! `og pgx outside-calls`: what reaches PharmCAT as an outside call, and
//! `og pgx pypgx-summary`, step 32's summary.
//!
//! CYP2D6 reaches PharmCAT only when pypgx and a second caller (Cyrius) give
//! the same diplotype and the depth check passed; HLA-A and HLA-B come from
//! T1K. Each case runs the verb on synthetic inputs (`tests/fixtures/pgx/`)
//! and compares both files it writes, byte for byte:
//!
//! 1. disagree: pypgx and Cyrius differ, no outside call, 'indeterminate';
//! 2. one missing: pypgx only (Cyrius not run), no outside call;
//! 3. agree: both give the same diplotype, depth ok, the call is passed;
//! 4. depth: both agree, but the depth check found multi-mapped reads (4b:
//!    no depth check at all);
//! 5. no call: Cyrius ran but made no call, one caller only;
//! 6. HLA: T1K's HLA-A and HLA-B, truncated to two fields;
//! 7. HLA edges: one allele (no corroboration); an allele of quality 0.
//!
//! What step 27 (`og pgx cpic-report --consensus`) makes of these tables
//! (cases 8 to 10) is tested in `og-pgx`
//! (`tests/port_tests_pgx_outside.rs`), on the tables
//! [`consensus_tables_the_cpic_report_tests_read`] holds to this verb.
//!
//! Step 32's summary and the probable CYP2D6 call:
//!
//! 11. the star alleles of a diplotype and the defining-variant evidence of
//!     one call are the crate's own unit tests (`pypgx_summary::tests`);
//! 13. pypgx alone with the depth check ok and PASS defining variants: the
//!     outside-call file stays empty and step 36's row stays indeterminate
//!     (the reports' probable call itself is `og summary collect`'s rule,
//!     tested in `og-summary`'s `collect/pgx.rs`);
//! 14. the whole verb on pypgx results archives, pypgx's own tables (rows
//!     of pypgx 0.26.0's gene and allele tables,
//!     `tests/fixtures/pgx/summary/`) and an indexed VCF: GSTT1 not
//!     callable on this reference (not FAILED), a gene without results
//!     FAILED, pypgx's CNV call for a BAM gene only, the evidence columns
//!     per gene, byte for byte what the Python it replaced wrote with the
//!     real pypgx and pysam; the tables found beside the pypgx on PATH;
//! 15. both files or neither: a consensus table that cannot be written
//!     leaves no outside-call file behind.
//!
//! The PATH cases run the verb in a child copy of this test binary
//! ([`og_child`]), so the child's PATH is its own.

use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use og_steps::pgx_rules::outside_calls_cli;

const HEADER: &str = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
const NO_HLA: &str = "HLA-A\tnot typed\tno\tHLA typing (step 08) did not run\t-\n\
                      HLA-B\tnot typed\tno\tHLA typing (step 08) did not run\t-\n";
const MULTIMAPPED: &str = "CYP2D6 copy number unreliable: reads are multi-mapped \
                           (was this BAM aligned to a reference with ALT contigs?)";
const NO_CYP2D6: &str = "CYP2D6\tindeterminate\tno\tno caller made a call\
                         \tpypgx: not run; Cyrius: not run; depth check: not run\n";

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures/pgx")
}

fn fx(name: &str) -> String {
    fixtures().join(name).to_string_lossy().into_owned()
}

/// A scratch directory of one test: emptied when made, removed when
/// dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pgx-outside-{name}"));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The two files `og pgx outside-calls` writes for these inputs (option,
/// fixture name), or the exit code and stderr when it failed.
fn run(tag: &str, inputs: &[(&str, &str)]) -> (String, String) {
    let tmp = Scratch::new(tag);
    let (calls, cons) = (tmp.path("calls.tsv"), tmp.path("consensus.tsv"));
    let mut args = vec![
        "--calls".to_owned(),
        calls.clone(),
        "--consensus".to_owned(),
        cons.clone(),
    ];
    for (opt, name) in inputs {
        args.push(format!("--{opt}"));
        args.push(fx(name));
    }
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = outside_calls_cli(&args, &mut out, &mut err);
    if code != 0 {
        let e = String::from_utf8_lossy(&err);
        return (format!("exit {code}: {}", e.trim()), String::new());
    }
    (
        fs::read_to_string(calls).unwrap(),
        fs::read_to_string(cons).unwrap(),
    )
}

fn case(desc: &str, want_calls: &str, want_consensus: &str, inputs: &[(&str, &str)]) {
    let (calls, cons) = run(&desc.replace(' ', "_"), inputs);
    assert_eq!(calls, want_calls, "{desc}: outside calls");
    assert_eq!(cons, want_consensus, "{desc}: consensus");
}

const PYPGX_12: (&str, &str) = ("pypgx", "pypgx_cyp2d6_1_2.tsv");
const CYRIUS_12: (&str, &str) = ("cyrius", "cyrius_1_2.tsv");
const DEPTH_OK: (&str, &str) = ("depth-check", "depth_check_ok.tsv");

/// Written first: a naive "take pypgx" passes pypgx's call on and fails
/// here.
#[test]
fn case1_pypgx_and_cyrius_disagree() {
    case(
        "1 disagree",
        "",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\
             \tpypgx: *1/*4; Cyrius: *1/*2; depth check: ok\n"
        ),
        &[("pypgx", "pypgx_cyp2d6_1_4.tsv"), CYRIUS_12, DEPTH_OK],
    );
}

#[test]
fn case2_one_caller_missing() {
    case(
        "2 one missing",
        "",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tone caller only: a second caller must agree (Cyrius: setup.sh --cyrius)\
             \tpypgx: *1/*2; Cyrius: not run; depth check: ok\n"
        ),
        &[PYPGX_12, DEPTH_OK],
    );
}

#[test]
fn case3_both_agree_and_the_depth_check_passed() {
    case(
        "3 agree",
        "CYP2D6\t*1/*2\n",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\t*1/*2\tyes\tpypgx and Cyrius agree; the depth check passed\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: ok\n"
        ),
        &[PYPGX_12, CYRIUS_12, DEPTH_OK],
    );
}

/// What `og pgx outside-calls` writes for this pypgx summary, with Cyrius's
/// `*1/*2` and a depth check that passed: the outside-call file and the
/// CYP2D6 row of the consensus.
fn cyp2d6_with_pypgx(tag: &str, pypgx: &str) -> (String, String) {
    let tmp = Scratch::new(tag);
    let summary = tmp.path("pypgx.tsv");
    fs::write(&summary, pypgx).unwrap();
    let (calls, cons) = (tmp.path("calls.tsv"), tmp.path("consensus.tsv"));
    let args: Vec<String> = [
        "--calls",
        &calls,
        "--consensus",
        &cons,
        "--pypgx",
        &summary,
        "--cyrius",
        &fx(CYRIUS_12.1),
        "--depth-check",
        &fx(DEPTH_OK.1),
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = outside_calls_cli(&args, &mut out, &mut err);
    assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
    let row = fs::read_to_string(cons)
        .unwrap()
        .lines()
        .find(|l| l.starts_with("CYP2D6\t"))
        .unwrap()
        .to_owned();
    (fs::read_to_string(calls).unwrap(), row)
}

const ONE_CALLER_ROW: &str = "CYP2D6\tindeterminate\tno\tone caller only: a second caller must agree (Cyrius: setup.sh --cyrius)";
const AGREED_ROW: &str = "CYP2D6\t*1/*2\tyes\tpypgx and Cyrius agree; the depth check passed\tpypgx: *1/*2; Cyrius: *1/*2; depth check: ok";

/// Step 32 writes one CYP2D6 row. Rows of the gene that differ are no call
/// of pypgx, whatever their order: the row that agrees with Cyrius must not
/// be the one compared when it comes first.
#[test]
fn case16_cyp2d6_rows_of_pypgx_that_differ_pass_nothing_in_either_order() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n";
    let agrees = "CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\n";
    let other = "CYP2D6\t*10/*10\tIntermediate Metabolizer\tNormal\tBAM\tcalled\n";
    let other_cnv = "CYP2D6\t*1/*2\tNormal Metabolizer\tWholeDup1\tBAM\tcalled\n";
    for (tag, rows) in [
        ("agrees-other", format!("{agrees}{other}")),
        ("other-agrees", format!("{other}{agrees}")),
        ("agrees-cnv", format!("{agrees}{other_cnv}")),
        ("cnv-agrees", format!("{other_cnv}{agrees}")),
    ] {
        let (calls, row) = cyp2d6_with_pypgx(&format!("rows-{tag}"), &format!("{head}{rows}"));
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its summary lists CYP2D6 in rows that differ); Cyrius: *1/*2; depth check: ok"
            ),
            "{tag}"
        );
    }
    // The control: one row, and the same row twice.
    for (tag, rows) in [
        ("one", agrees.to_owned()),
        ("twice", format!("{agrees}{agrees}")),
    ] {
        let (calls, row) = cyp2d6_with_pypgx(&format!("rows-{tag}"), &format!("{head}{rows}"));
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// Step 32 writes `called` beside every diplotype it called. A CYP2D6 row
/// with a diplotype and another status, or none, is no call of pypgx, also
/// when Cyrius gives the same diplotype.
#[test]
fn case17_a_cyp2d6_row_of_pypgx_without_the_status_called_passes_nothing() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_filter\tQuality\n";
    let row = |status: &str| {
        format!(
            "{head}CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\t{status}\tPASS\tok (defining ALT copies verified)\n"
        )
    };
    for (tag, status, said) in [
        (
            "failed",
            "failed",
            "its CYP2D6 row has the status failed, not called",
        ),
        (
            "no-call",
            "no call",
            "its CYP2D6 row has the status no call, not called",
        ),
        ("blank", "", "its CYP2D6 row has a diplotype and no status"),
        (
            "case",
            "CALLED",
            "its CYP2D6 row has the status CALLED, not called",
        ),
    ] {
        let (calls, got) = cyp2d6_with_pypgx(&format!("status-{tag}"), &row(status));
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            got,
            format!("{ONE_CALLER_ROW}\tpypgx: no call ({said}); Cyrius: *1/*2; depth check: ok"),
            "{tag}"
        );
    }
    let (calls, got) = cyp2d6_with_pypgx("status-called", &row("called"));
    assert_eq!(calls, "CYP2D6\t*1/*2\n");
    assert_eq!(got, AGREED_ROW);
}

/// Step 32 writes one CYP2D6 row. Two rows with the same diplotype and
/// copy number that differ in any other cell (the lowest genotype quality,
/// the count of defining variants) are two results: no call of pypgx,
/// whatever their order. Step 27 and the summary read the rows the same
/// way. The control is the row alone, and the row twice.
#[test]
fn case18_cyp2d6_rows_of_pypgx_that_differ_in_any_cell_pass_nothing_in_either_order() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
    let row = |variants: &str, gq: &str| {
        format!(
            "CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\t{variants}\t{gq}\tchr22:42127941 G>A GQ 50 AD 20,20\tPASS\tok (defining ALT copies verified)\n"
        )
    };
    let whole = row("1/1 in the VCF", "50");
    let low_gq = row("1/1 in the VCF", "10");
    let fewer = row("0/1 in the VCF", "50");
    for (tag, rows) in [
        ("whole-gq", format!("{whole}{low_gq}")),
        ("gq-whole", format!("{low_gq}{whole}")),
        ("whole-fewer", format!("{whole}{fewer}")),
        ("fewer-whole", format!("{fewer}{whole}")),
    ] {
        let (calls, row) = cyp2d6_with_pypgx(&format!("cells-{tag}"), &format!("{head}{rows}"));
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its summary lists CYP2D6 in rows that differ); Cyrius: *1/*2; depth check: ok"
            ),
            "{tag}"
        );
    }
    for (tag, rows) in [
        ("one", whole.clone()),
        ("twice", format!("{whole}{whole}")),
        // Spaces at the end of a cell are no other value.
        (
            "spaced",
            format!("{whole}{}", whole.replace("\t50\t", "\t50 \t")),
        ),
    ] {
        let (calls, row) = cyp2d6_with_pypgx(&format!("cells-{tag}"), &format!("{head}{rows}"));
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// The status column is `Status` however the header spells it: with a
/// space after it, or in another case. A row that says `failed` there
/// passes nothing. A header that names the column twice cannot say which
/// cell is the status, so the summary gives no call, in either order of
/// the two cells. The controls are the same headers with `called`, and a
/// table of an earlier step 32, which has no status column at all.
#[test]
fn case19_a_status_column_of_pypgx_that_is_spaced_or_named_twice_passes_nothing() {
    let cells = "CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM";
    let table = |status_head: &str, status: &str| {
        format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t{status_head}\n{cells}\t{status}\n")
    };
    for (tag, status_head) in [
        ("spaced", "Status "),
        ("led", " Status"),
        ("upper", "STATUS"),
    ] {
        let (calls, got) = cyp2d6_with_pypgx(&format!("head-{tag}"), &table(status_head, "failed"));
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            got,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its CYP2D6 row has the status failed, not called); Cyrius: *1/*2; depth check: ok"
            ),
            "{tag}"
        );
        let (calls, got) =
            cyp2d6_with_pypgx(&format!("head-{tag}-called"), &table(status_head, "called"));
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(got, AGREED_ROW, "{tag}");
    }
    for (tag, status_head, status) in [
        ("failed-called", "Status\tStatus", "failed\tcalled"),
        ("called-failed", "Status\tStatus", "called\tfailed"),
        ("called-twice", "Status\tStatus", "called\tcalled"),
        ("spaced-twin", "Status\tStatus ", "failed\tcalled"),
    ] {
        let (calls, got) = cyp2d6_with_pypgx(&format!("twice-{tag}"), &table(status_head, status));
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            got,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its summary names the column Status more than once); Cyrius: *1/*2; depth check: ok"
            ),
            "{tag}"
        );
    }
    // An earlier step 32 wrote no status column: its row is read as before.
    let legacy = format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\n{cells}\n");
    let (calls, got) = cyp2d6_with_pypgx("head-legacy", &legacy);
    assert_eq!(calls, "CYP2D6\t*1/*2\n");
    assert_eq!(got, AGREED_ROW);
}

#[test]
fn case4_depth_unreliable_or_not_run() {
    case(
        "4 depth unreliable",
        "",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\t{MULTIMAPPED}\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable\n"
        ),
        &[
            PYPGX_12,
            CYRIUS_12,
            ("depth-check", "depth_check_multimapped.tsv"),
        ],
    );
    case(
        "4b no depth check",
        "",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tthe CYP2D6 depth check did not run\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: not run\n"
        ),
        &[PYPGX_12, CYRIUS_12],
    );
}

#[test]
fn case5_cyrius_made_no_call() {
    case(
        "5 Cyrius made no call",
        "",
        &format!(
            "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tone caller only: a second caller must agree (Cyrius: setup.sh --cyrius)\
             \tpypgx: *1/*2; Cyrius: no call (None, Not_assigned_to_haplotypes); depth check: ok\n"
        ),
        &[PYPGX_12, ("cyrius", "cyrius_none.tsv"), DEPTH_OK],
    );
}

#[test]
fn case6_hla_from_t1k() {
    case(
        "6 HLA from T1K",
        "HLA-A\t*02:01/*24:02\nHLA-B\t*07:02/*44:02\n",
        &format!(
            "{HEADER}HLA-A\t*02:01/*24:02\tyes\tT1K (step 08)\tHLA-A*02:01:01 (quality 60); HLA-A*24:02:01 (quality 60)\n\
             HLA-B\t*07:02/*44:02\tyes\tT1K (step 08)\tHLA-B*07:02:01 (quality 60); HLA-B*44:02:01 (quality 48)\n\
             {NO_CYP2D6}"
        ),
        &[("hla", "t1k_genotype.tsv")],
    );
}

#[test]
fn case7_hla_one_allele_and_an_allele_of_quality_0() {
    case(
        "7 HLA one allele, and an allele of quality 0",
        "",
        &format!(
            "{HEADER}HLA-A\tindeterminate\tno\tT1K reports one allele: homozygous or a missing second copy\tHLA-A*02:01:01 (quality 60)\n\
             HLA-B\tindeterminate\tno\tT1K gives an allele quality 0 or below (T1K says to ignore it)\
             \tHLA-B*07:02:01 (quality 60); HLA-B*44:02:01 (quality 0)\n\
             {NO_CYP2D6}"
        ),
        &[("hla", "t1k_genotype_homozygous_lowqual.tsv")],
    );
}

/// The consensus tables `og-pgx`'s `tests/port_tests_pgx_outside.rs` hands
/// to `og pgx cpic-report` (cases 8 to 10), as literal text there: they
/// must be what this verb writes for those inputs.
#[test]
fn consensus_tables_the_cpic_report_tests_read() {
    let held = format!(
        "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tone caller only: a second caller must agree (Cyrius: setup.sh --cyrius)\
         \tpypgx: *1/*4; Cyrius: not run; depth check: ok\n"
    );
    case(
        "8 CYP2D6 held back",
        "",
        &held,
        &[("pypgx", "pypgx_cyp2d6_1_4.tsv"), DEPTH_OK],
    );
    case(
        "9 HLA of PharmCAT's example",
        "HLA-A\t*02:01/*24:02\nHLA-B\t*15:02/*57:01\n",
        &format!(
            "{HEADER}HLA-A\t*02:01/*24:02\tyes\tT1K (step 08)\tHLA-A*02:01:01 (quality 60); HLA-A*24:02:01 (quality 60)\n\
             HLA-B\t*15:02/*57:01\tyes\tT1K (step 08)\tHLA-B*15:02:01 (quality 60); HLA-B*57:01:01 (quality 48)\n\
             {NO_CYP2D6}"
        ),
        &[("hla", "t1k_genotype_docs_example.tsv")],
    );
}

const SUMMARY_HEADER: [&str; 11] = [
    "Gene",
    "Diplotype",
    "Phenotype",
    "CNV_call",
    "Source",
    "Status",
    "Defining_variants",
    "Min_GQ",
    "Weakest_variant",
    "Defining_filter",
    "Quality",
];

#[test]
fn case13_pypgx_alone_passes_nothing() {
    let tmp = Scratch::new("13");
    let summ = tmp.path("pypgx.tsv");
    fs::write(
        &summ,
        format!(
            "{}\nCYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\t1/1 in the VCF\t50\
             \tchr22:42126611 C>G GQ 50 AD 20,22\tPASS\tok\n",
            SUMMARY_HEADER.join("\t")
        ),
    )
    .unwrap();
    let (calls, cons) = (tmp.path("c.tsv"), tmp.path("k.tsv"));
    let args: Vec<String> = [
        "--calls",
        &calls,
        "--consensus",
        &cons,
        "--pypgx",
        &summ,
        "--depth-check",
        &fx("depth_check_ok.tsv"),
    ]
    .map(str::to_owned)
    .to_vec();
    assert_eq!(
        outside_calls_cli(&args, &mut Vec::new(), &mut Vec::new()),
        0
    );
    assert_eq!(
        fs::read_to_string(&calls).unwrap(),
        "",
        "13 the outside-call file stays empty for a probable call"
    );
    let cons = fs::read_to_string(&cons).unwrap();
    let last: Vec<&str> = cons.lines().last().unwrap().split('\t').take(4).collect();
    assert_eq!(
        last,
        [
            "CYP2D6",
            "indeterminate",
            "no",
            "one caller only: a second caller must agree (Cyrius: setup.sh --cyrius)"
        ],
        "13 step 36's row stays indeterminate, one caller only"
    );
}

// --- 14: the verb on pypgx's results archives and tables and an indexed VCF

/// `sample.vcf.gz` (bgzip and tabix of bcftools 1.24) holds these records.
const SUMMARY_VCF: &str = "##fileformat=VCFv4.2
##contig=<ID=chr10,length=133797422>
##contig=<ID=chr22,length=50818468>
##FILTER=<ID=RefCall,Description=\"ref\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/1:60:0,31
chr10\t94775360\t.\tAGGGGGGGG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/1:40:10,10
chr10\t94775367\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD\t0/1:48:20,19
chr10\t94781859\t.\tG\tA,C\t50\tPASS\t.\tGT:GQ:AD\t0/1:12:26,3,.
chr22\t42126611\t.\tC\tG\t50\tRefCall\t.\tGT:GQ:AD\t0/0:50:20,22
";

/// The archived PyPGx 0.26.0 summary for these inputs, with current
/// CYP2D6 evidence rules applied to the CYP2D6 row.
fn summary_want() -> Vec<Vec<String>> {
    let rows: [&[&str]; 7] = [
        &[
            "GSTM1",
            "*0/*0",
            "no pypgx phenotype rule",
            "WholeDel2",
            "BAM",
            "called",
            "none",
            "N/A",
            "N/A",
            "none",
            "N/A",
        ],
        &[
            "GSTT1",
            "N/A",
            "N/A",
            "N/A",
            "BAM",
            "not callable on this reference",
            "N/A",
            "N/A",
            "N/A",
            "N/A",
            "N/A",
        ],
        &[
            "CYP2D6",
            "*1/*2x2",
            "Indeterminate (CYP2D6 variant evidence)",
            "Duplication",
            "BAM",
            "called",
            "0/2 in the VCF",
            "N/A",
            "N/A",
            "not in the VCF: chr22:42126611 C>G, chr22:42127941 G>A; CYP2D6 reference allele not verified",
            "ok",
        ],
        &[
            "CYP2B6", "FAILED", "N/A", "N/A", "BAM", "failed", "N/A", "N/A", "N/A", "N/A", "N/A",
        ],
        &[
            "CYP2C19",
            "Indeterminate",
            "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)",
            "N/A",
            "VCF",
            "no call",
            "3/3 in the VCF",
            "12",
            "chr10:94781859 G>A GQ 12 AD 26,3,.",
            "PASS; CYP2C19 review: Incomplete, conflicting or low-quality rs4244285 genotype for the caller diplotype *2/*17",
            "low-confidence: check the reads",
        ],
        &[
            "CYP2C9",
            "Indeterminate",
            "Indeterminate",
            "N/A",
            "VCF",
            "no call",
            "N/A",
            "N/A",
            "N/A",
            "N/A",
            "N/A",
        ],
        &[
            "NUDT15",
            "*1/*99",
            "Indeterminate (diplotype not in the CPIC thiopurine table)",
            "N/A",
            "VCF",
            "called",
            "unknown",
            "N/A",
            "N/A",
            "not in pypgx's table: *99",
            "N/A",
        ],
    ];
    // Core_dosage is empty on every row: the CYP2C19 marker's GQ 12 is
    // below the floor, so no dosage is verified.
    std::iter::once(
        og_steps::pypgx_summary::SUMMARY_HEADER
            .map(str::to_owned)
            .to_vec(),
    )
    .chain(rows.iter().map(|r| {
        r.iter()
            .map(|s| (*s).to_owned())
            .chain([String::new()])
            .collect()
    }))
    .collect()
}

const SUMMARY_LOG: &str = "Genes called: 3/7\n\
    WARNING: star alleles resting on a variant below GQ 20, check the reads: \
    CYP2C19 Indeterminate (chr10:94781859 G>A GQ 12 AD 26,3,.)\n";

/// A zip file of `(name, content)` members, deflated, as Python's
/// `zipfile.ZipFile(..., ZIP_DEFLATED)` writes it.
fn write_zip(path: &Path, members: &[(&str, &str)]) {
    use flate2::Compression;
    use flate2::write::DeflateEncoder;
    let mut out = Vec::new();
    let mut central = Vec::new();
    for (name, body) in members {
        let mut crc = flate2::Crc::new();
        crc.update(body.as_bytes());
        let mut enc = DeflateEncoder::new(Vec::new(), Compression::default());
        enc.write_all(body.as_bytes()).unwrap();
        let data = enc.finish().unwrap();
        let offset = u32::try_from(out.len()).unwrap();
        let sizes = [
            crc.sum(),
            u32::try_from(data.len()).unwrap(),
            u32::try_from(body.len()).unwrap(),
        ];
        let name_len = u16::try_from(name.len()).unwrap();
        // Local header: version 20, no flags, deflated, 1980-01-01 00:00.
        out.extend_from_slice(&0x0403_4b50_u32.to_le_bytes());
        for v in [20_u16, 0, 8, 0, 0x21] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        for v in sizes {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out.extend_from_slice(&name_len.to_le_bytes());
        out.extend_from_slice(&0_u16.to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&data);
        central.extend_from_slice(&0x0201_4b50_u32.to_le_bytes());
        for v in [20_u16, 20, 0, 8, 0, 0x21] {
            central.extend_from_slice(&v.to_le_bytes());
        }
        for v in sizes {
            central.extend_from_slice(&v.to_le_bytes());
        }
        for v in [name_len, 0, 0, 0, 0] {
            central.extend_from_slice(&v.to_le_bytes());
        }
        central.extend_from_slice(&0_u32.to_le_bytes());
        central.extend_from_slice(&offset.to_le_bytes());
        central.extend_from_slice(name.as_bytes());
    }
    let cd_offset = u32::try_from(out.len()).unwrap();
    let count = u16::try_from(members.len()).unwrap();
    let cd_len = u32::try_from(central.len()).unwrap();
    out.extend_from_slice(&central);
    out.extend_from_slice(&0x0605_4b50_u32.to_le_bytes());
    for v in [0_u16, 0, count, count] {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&cd_len.to_le_bytes());
    out.extend_from_slice(&cd_offset.to_le_bytes());
    out.extend_from_slice(&0_u16.to_le_bytes());
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, out).unwrap();
}

/// A pypgx results archive: `metadata.txt` and the sample table `data.tsv`
/// in one folder, as pypgx's `Archive.to_file` writes it.
fn results_zip(path: &Path, genotype: &str, phenotype: &str, cnv: &str) {
    write_zip(
        path,
        &[
            (
                "abc123/metadata.txt",
                "Gene=X\nAssembly=GRCh38\nSemanticType=SampleTable[Results]\n",
            ),
            (
                "abc123/data.tsv",
                &format!(
                    "\tVariantData\tCNV\tCandidates\tGenotype\tPhenotype\n\
                     S\tx\t{cnv}\t*1\t{genotype}\t{phenotype}\n"
                ),
            ),
        ],
    );
}

fn write_indexed_vcf(path: &Path, text: &str) {
    let mut writer = og_io::bgzf::Writer::new(
        fs::File::create(path).unwrap(),
        std::num::NonZeroUsize::new(1).unwrap(),
    )
    .unwrap();
    writer.write_all(text.as_bytes()).unwrap();
    writer.finish().unwrap();
    og_io::tabix_write::build(fs::File::open(path).unwrap())
        .unwrap()
        .write_tbi(&path.with_extension("gz.tbi"), true)
        .unwrap();
}

fn cyp2c19_summary(tmp: &Scratch, vcf: &str, table: String, genotype: Option<&str>) -> Vec<String> {
    let outbase = tmp.0.join("out");
    let out = tmp.path("cyp2c19.tsv");
    if let Some(genotype) = genotype {
        results_zip(
            &outbase.join("CYP2C19/results.zip"),
            genotype,
            "Intermediate Metabolizer",
            "Normal",
        );
    }
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec!["CYP2C19".to_owned()],
        vcf: fx(vcf),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        long_read: false,
        gq_floor: 20,
        pypgx_data: Some(table),
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect()
}

#[test]
fn cyp2c19_observed_alt_is_held_when_allele_definitions_are_unavailable() {
    let d = Scratch::new("cyp2c19-no-tables");
    let held = cyp2c19_summary(
        &d,
        "summary/clinical-evidence.vcf.gz",
        d.path("missing-tables"),
        Some("*38/*38"),
    );
    assert_eq!(held[1], "Indeterminate", "{held:?}");
    assert_eq!(held[6], "rs4244285-A observed (1 copy)");
    assert_eq!(held[11], "1", "the verified dosage has its own column");
    assert!(
        held[9].contains("allele definitions are unavailable"),
        "{held:?}"
    );

    let explained = cyp2c19_summary(
        &d,
        "summary/clinical-evidence.vcf.gz",
        fx("summary"),
        Some("*2/*17"),
    );
    assert_eq!(explained[1], "*2/*17", "{explained:?}");
    assert_eq!(explained[11], "1", "{explained:?}");
}

#[test]
fn cyp2c19_review_explains_sample_filter_without_changing_dosage_field() {
    let d = Scratch::new("cyp2c19-sample-ft");
    let row = cyp2c19_summary(
        &d,
        "summary/cyp2c19-filtered.vcf.gz",
        fx("summary"),
        Some("*38/*38"),
    );
    assert_eq!(row[1], "Indeterminate");
    assert_eq!(row[6], "rs4244285-A needs verification");
    assert!(row[9].contains("sample FT LowGQ"), "{row:?}");
    assert_eq!(row[10], "diplotype needs review");
    assert_eq!(row[11], "", "a failed sample genotype verifies no dosage");
}

#[test]
fn cyp2c19_keeps_passing_marker_evidence_when_the_archive_is_missing() {
    let d = Scratch::new("cyp2c19-missing-archive");
    let row = cyp2c19_summary(&d, "summary/clinical-evidence.vcf.gz", fx("summary"), None);
    assert_eq!(row[1], "FAILED");
    assert!(
        row[2].contains("rs4244285-A needs diplotype review"),
        "{row:?}"
    );
    assert_eq!(row[5], "failed");
    assert_eq!(row[6], "rs4244285-A observed (1 copy)");
    assert_eq!(row[11], "1");

    let zero = d.0.join("verified-zero.vcf.gz");
    write_indexed_vcf(
        &zero,
        &format!(
            "{CYP2C19_VCF_HEADER}chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/0:45:39,0\n"
        ),
    );
    // Zero verified A copies leave a failed run nothing to explain: an
    // ordinary failure that keeps its verified dosage, not a *2 review.
    let reference = cyp2c19_summary(&d, &zero.to_string_lossy(), fx("summary"), None);
    assert_eq!(reference[1], "FAILED");
    assert_eq!(reference[5], "failed");
    assert_eq!(reference[11], "0");
    assert!(
        !reference[2].contains("rs4244285-A needs diplotype review"),
        "{reference:?}"
    );

    let without_a = d.0.join("no-marker-alt.vcf.gz");
    write_indexed_vcf(
        &without_a,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr10,length=133797422>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr10\t94781859\t.\tG\tC\t50\tPASS\t.\tGT\t0/1\n",
    );
    let absent = cyp2c19_summary(&d, &without_a.to_string_lossy(), fx("summary"), None);
    assert_eq!(absent[1], "FAILED");
    assert_eq!(absent[2], "N/A");
    assert_eq!(absent[5], "failed");
    assert_eq!(absent[6], "N/A");
    assert_eq!(absent[11], "");
}

const CYP2C19_VCF_HEADER: &str = "##fileformat=VCFv4.2
##contig=<ID=chr9,length=138394717>
##contig=<ID=chr10,length=133797422>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
";

#[test]
fn cyp2c19_partial_reference_at_the_matching_marker_triggers_review() {
    let d = Scratch::new("cyp2c19-partial-reference");
    let vcf = d.0.join("partial-reference.vcf.gz");
    let text = format!(
        "{CYP2C19_VCF_HEADER}chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/.:45:39,0\n"
    );
    write_indexed_vcf(&vcf, &text);
    let row = cyp2c19_summary(&d, &vcf.to_string_lossy(), fx("summary"), Some("*1/*2"));
    assert_eq!(row[1], "Indeterminate");
    assert_eq!(row[5], "no call");
    assert_eq!(row[6], "rs4244285-A needs verification");
    assert!(row[8].contains("GT 0/."), "{row:?}");
    assert_eq!(row[11], "");
}

#[test]
fn cyp2c19_low_gq_partial_marker_holds_only_valid_passing_evidence() {
    let d = Scratch::new("cyp2c19-low-gq-partial");
    let vcf = d.0.join("low-gq-partial.vcf.gz");
    for (gt, gq, filter, ft, held) in [
        ("0/.", "12", "PASS", "PASS", true),
        (".|0", ".", "PASS", ".", true),
        ("0/0", "12", "PASS", "PASS", false),
        ("0/./0", "12", "PASS", "PASS", false),
        ("3/.", "12", "PASS", "PASS", false),
        ("0/.", "12", "LowQual", "PASS", false),
        ("0/.", "12", "PASS", "LowGQ", false),
    ] {
        let text = format!(
            "{CYP2C19_VCF_HEADER}chr10\t94781859\t.\tG\tA\t50\t{filter}\t.\tGT:GQ:AD:FT\t{gt}:{gq}:39,0:{ft}\n"
        );
        write_indexed_vcf(&vcf, &text);
        let row = cyp2c19_summary(&d, &vcf.to_string_lossy(), fx("summary"), Some("*1/*2"));
        assert_eq!(row[11], "", "{gt} GQ {gq} {filter} FT {ft}: {row:?}");
        let review = row[2].contains("rs4244285-A needs diplotype review");
        assert_eq!(review, held, "{gt} GQ {gq} {filter} FT {ft}: {row:?}");
        if held {
            assert_eq!(
                (row[1].as_str(), row[5].as_str()),
                ("Indeterminate", "no call")
            );
            assert!(row[9].contains("Incomplete, conflicting or low-quality rs4244285 genotype"));
            if gq == "12" {
                assert_eq!(row[10], og_steps::pypgx_summary::LOW_GQ);
            }
        } else {
            assert_eq!((row[1].as_str(), row[5].as_str()), ("*1/*2", "called"));
        }
    }
}

#[test]
fn cyp2c19_verified_dosage_respects_passing_partial_calls() {
    let d = Scratch::new("cyp2c19-partial-conflict");
    let vcf = d.0.join("partial-conflict.vcf.gz");
    let row = || cyp2c19_summary(&d, &vcf.to_string_lossy(), fx("summary"), Some("*2/*2"));
    let records = format!(
        "{CYP2C19_VCF_HEADER}chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t1/1:45:0,39\n"
    );
    for (gt, gq, expected) in [("0/.", 45, ""), ("./1", 45, "2"), ("0/.", 12, "2")] {
        let text =
            format!("{records}chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t{gt}:{gq}:20,19\n");
        write_indexed_vcf(&vcf, &text);
        let result = row();
        assert_eq!(result[11], expected, "{gt} at GQ {gq}: {result:?}");
        if expected.is_empty() {
            assert_eq!(result[1], "Indeterminate");
            assert_eq!(result[5], "no call");
        } else {
            assert_eq!(result[1], "*2/*2");
            assert_eq!(result[5], "called");
        }
    }
}

#[test]
fn cyp2c19_retains_low_gq_defining_evidence_when_the_core_marker_disagrees() {
    let d = Scratch::new("cyp2c19-defining-low-gq");
    let vcf = d.0.join("defining-low-gq.vcf.gz");
    let text = format!(
        "{CYP2C19_VCF_HEADER}\
         chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/1:12:13,7\n\
         chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/1:45:20,19\n"
    );
    write_indexed_vcf(&vcf, &text);
    let row = cyp2c19_summary(&d, &vcf.to_string_lossy(), fx("summary"), Some("*1/*17"));
    assert_eq!(row[1], "Indeterminate");
    assert_eq!(row[5], "no call");
    assert_eq!(
        &row[6..9],
        ["1/1 in the VCF", "12", "chr10:94761900 C>T GQ 12 AD 13,7"]
    );
    assert!(
        row[9].ends_with(
            "CYP2C19 review: rs4244285-A is not accounted for by the caller diplotype *1/*17"
        ),
        "{row:?}"
    );
    assert_eq!(row[10], og_steps::pypgx_summary::LOW_GQ);
    assert_eq!(row[11], "1");
}

#[test]
fn cyp2c19_checks_verified_zero_and_keeps_missing_or_conflicting_dosage_unverified() {
    let d = Scratch::new("cyp2c19-verified-zero");
    let data = d.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::copy(fx("summary/gene-table.csv"), data.join("gene-table.csv")).unwrap();
    let mut alleles = fs::read_to_string(fx("summary/allele-table.csv")).unwrap();
    // The CYP2C19 reference allele row from the pinned PyPGx 0.26.0 table.
    alleles.push_str("CYP2C19,*1,N/A,Normal Function,N/A,N/A,10-94842866-A-G,N/A,FALSE\n");
    fs::write(data.join("allele-table.csv"), alleles).unwrap();
    let table = data.to_string_lossy();
    let vcf = d.0.join("dosage.vcf.gz");
    let row = |call| cyp2c19_summary(&d, &vcf.to_string_lossy(), table.to_string(), Some(call));
    let zero = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/0:45:39,0\n";
    let alternate = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/1:45:20,19\n";

    write_indexed_vcf(&vcf, &format!("{CYP2C19_VCF_HEADER}{zero}"));
    let mismatched = row("*1/*2");
    assert_eq!(mismatched[1], "Indeterminate");
    assert_eq!(mismatched[5], "no call");
    assert_eq!(mismatched[6], "rs4244285-A absent (0 copies)");
    assert!(mismatched[9].contains("Verified rs4244285-A dosage of 0"));
    assert_eq!(mismatched[11], "0");
    let reference = row("*1/*1");
    assert_eq!(reference[1], "*1/*1");
    assert_eq!(reference[5], "called");
    assert_eq!(reference[11], "0");
    assert_eq!(
        row("*1/*99")[5],
        "no call",
        "undefined alleles do not explain verified zero"
    );
    // A no-call has nothing to explain at zero A copies: no *2 review.
    let no_call = row("Indeterminate");
    assert_eq!(no_call[1], "Indeterminate");
    assert!(
        !no_call[2].contains("rs4244285-A needs diplotype review"),
        "{no_call:?}"
    );
    assert_eq!(no_call[11], "0");

    write_indexed_vcf(&vcf, &format!("{CYP2C19_VCF_HEADER}{zero}{alternate}"));
    let conflicting = row("*1/*2");
    assert_eq!(conflicting[5], "no call");
    assert_eq!(conflicting[6], "rs4244285-A needs verification");
    assert!(conflicting[11].is_empty());

    write_indexed_vcf(
        &vcf,
        &format!(
            "{CYP2C19_VCF_HEADER}chr10\t94781859\t.\tG\tC\t50\tPASS\t.\tGT:GQ:AD\t0/1:45:20,19\n"
        ),
    );
    let missing = row("*1/*2");
    assert_eq!(missing[1], "*1/*2");
    assert_eq!(missing[5], "called");
    assert!(missing[11].is_empty());
}

#[test]
fn cyp2c19_marker_query_error_keeps_summary_in_both_archive_states() {
    let d = Scratch::new("cyp2c19-marker-error");
    let vcf = d.0.join("marker-error.vcf.gz");
    let mut writer = og_io::bgzf::Writer::new(
        fs::File::create(&vcf).unwrap(),
        std::num::NonZeroUsize::new(1).unwrap(),
    )
    .unwrap();
    // Keep the header and first record readable. Corrupt only the separate
    // block that holds the CYP2C19 marker, after indexing the valid file.
    writeln!(
        writer,
        "{CYP2C19_VCF_HEADER}chr9\t100\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/1:45:20,19"
    )
    .unwrap();
    writer.flush().unwrap();
    let marker_offset = usize::try_from(fs::metadata(&vcf).unwrap().len()).unwrap();
    writeln!(
        writer,
        "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD\t0/1:45:20,19"
    )
    .unwrap();
    writer.finish().unwrap();
    og_io::tabix_write::build(fs::File::open(&vcf).unwrap())
        .unwrap()
        .write_tbi(&vcf.with_extension("gz.tbi"), true)
        .unwrap();
    let mut bytes = fs::read(&vcf).unwrap();
    bytes[marker_offset] = 0;
    fs::write(&vcf, bytes).unwrap();

    // The index beside the file is not og's, so og builds its own from the
    // whole file and finds the corrupt block when it opens the VCF.
    assert!(og_steps::pypgx_summary::Vcf::open(&vcf.to_string_lossy()).is_err());
    let outbase = d.0.join("out");
    results_zip(
        &outbase.join("GSTM1/results.zip"),
        "*0/*0",
        "Indeterminate",
        "WholeDel2",
    );
    let out = d.path("summary.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.to_string_lossy().into_owned(),
        bam_genes: vec!["GSTM1".to_owned()],
        vcf_genes: vec!["CYP2C19".to_owned()],
        vcf: vcf.to_string_lossy().into_owned(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        long_read: false,
        gq_floor: 20,
        pypgx_data: Some(fx("summary")),
    };
    for (archive, want_count, want_diplotype, want_status) in [
        (false, "Genes called: 1/2\n", "FAILED", "failed"),
        (true, "Genes called: 2/2\n", "*1/*1", "called"),
    ] {
        if archive {
            results_zip(
                &outbase.join("CYP2C19/results.zip"),
                "*1/*1",
                "Normal Metabolizer",
                "Normal",
            );
        }
        let mut err = Vec::new();
        let stdout = og_steps::pypgx_summary::summary(&args, &mut err).unwrap();
        assert_eq!(stdout, want_count);
        assert!(
            String::from_utf8_lossy(&err).contains("the defining variants are not looked up"),
            "{}",
            String::from_utf8_lossy(&err)
        );
        let summary = fs::read_to_string(&out).unwrap();
        let mut rows = summary.lines().skip(1);
        assert!(rows.next().unwrap().starts_with("GSTM1\t*0/*0\t"));
        let cyp2c19: Vec<_> = rows.next().unwrap().split('\t').collect();
        assert_eq!(
            (cyp2c19[0], cyp2c19[1], cyp2c19[5], cyp2c19[11]),
            ("CYP2C19", want_diplotype, want_status, "")
        );
    }
}

/// The NUDT15 rows of pypgx 0.26.0's `allele-table.csv`, as the image
/// ships them: `*3` and `*5` are each defined by one GRCh38 core variant.
const NUDT15_ALLELES: &str =
    "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV
NUDT15,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE
NUDT15,*3,N/A,No Function,13-48619855-C-T,N/A,13-48045719-C-T,N/A,FALSE
NUDT15,*5,N/A,Uncertain Function,13-48611934-G-A,N/A,13-48037798-G-A,N/A,FALSE
";

/// Step 32's NUDT15 row for a `*3/*5` call: the pinned allele table, and a
/// synthetic bgzipped, indexed VCF with these two records (`*5`, then
/// `*3`), each `ALT GT PS`.
fn nudt15_summary(tmp: &Scratch, star5: [&str; 3], star3: [&str; 3]) -> Vec<String> {
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::copy(
        fixtures().join("summary/gene-table.csv"),
        data.join("gene-table.csv"),
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), NUDT15_ALLELES).unwrap();
    let record = |pos: &str, r: &str, [alt, gt, ps]: [&str; 3]| {
        let alleles = 1 + alt.split(',').count();
        let ad = (0..alleles)
            .map(|i| {
                let called = gt
                    .split(['/', '|'])
                    .any(|a| a.parse::<usize>().ok() == Some(i));
                if called { "20" } else { "0" }
            })
            .collect::<Vec<_>>()
            .join(",");
        format!("chr13\t{pos}\t.\t{r}\t{alt}\t50\tPASS\t.\tGT:GQ:AD:PS\t{gt}:50:{ad}:{ps}\n")
    };
    let text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr13,length=114364328>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{}{}",
        record("48037798", "G", star5),
        record("48045719", "C", star3),
    );
    let vcf = tmp.0.join("nudt15.vcf.gz");
    write_indexed_vcf(&vcf, &text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("NUDT15/results.zip"),
        "*3/*5",
        "Poor Metabolizer",
        "Normal",
    );
    let out = tmp.path("nudt15.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec!["NUDT15".to_owned()],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        long_read: false,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect()
}

#[test]
fn nudt15_star3_star5_phase_is_read_from_the_pinned_definitions() {
    let unresolved = "Indeterminate (thiopurine diplotype evidence)";
    for (name, star5, star3, want) in [
        (
            "trans",
            ["A", "1|0", "100"],
            ["T", "0|1", "100"],
            "Poor Metabolizer",
        ),
        (
            "trans-other-alt",
            ["A", "1|0", "100"],
            ["T,G", "2|1", "100"],
            unresolved,
        ),
        ("cis", ["A", "1|0", "100"], ["T", "1|0", "100"], unresolved),
        (
            "cis-other-alt",
            ["A", "1|0", "100"],
            ["T,G", "1|2", "100"],
            unresolved,
        ),
        (
            "two-phase-sets",
            ["A", "1|0", "100"],
            ["T", "0|1", "200"],
            unresolved,
        ),
        (
            "unphased",
            ["A", "1/0", "100"],
            ["T", "0/1", "100"],
            unresolved,
        ),
    ] {
        let tmp = Scratch::new(&format!("nudt15-{name}"));
        let row = nudt15_summary(&tmp, star5, star3);
        assert_eq!(
            (row[1].as_str(), row[2].as_str(), row[6].as_str()),
            ("*3/*5", want, "2/2 in the VCF"),
            "{name}: {row:?}"
        );
        assert_eq!(row[11], "", "{name}: Core_dosage is for CYP2C19 only");
    }
}

/// The TPMT rows of pypgx 0.26.0's `allele-table.csv` that the TPMT tests
/// use: `*3A` is the `*3B` and `*3C` variants together.
const TPMT_ALLELES: &str =
    "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV
TPMT,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE
TPMT,*3A,N/A,No Function,N/A,N/A,\"6-18130687-T-C,6-18138997-C-T\",N/A,FALSE
TPMT,*3B,N/A,No Function,N/A,N/A,6-18138997-C-T,N/A,FALSE
TPMT,*3C,N/A,No Function,N/A,N/A,6-18130687-T-C,N/A,FALSE
TPMT,*5,N/A,Uncertain Function,N/A,N/A,6-18147910-A-G,N/A,FALSE
TPMT,*8,N/A,Uncertain Function,N/A,N/A,6-18130762-C-T,N/A,FALSE
";

/// Step 32's TPMT phenotype for pypgx's `diplotype` and `phenotype`, with
/// a synthetic indexed VCF holding the `*3C`, `*8`, `*3B` and `*5` sites at
/// these `GT:PS` values (`-` leaves a site out of the VCF). `None`: no VCF.
fn tpmt_phenotype(
    alleles: &str,
    tmp: &Scratch,
    diplotype: &str,
    phenotype: &str,
    gts: Option<[&str; 4]>,
) -> String {
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::write(
        data.join("gene-table.csv"),
        "Gene,Target,Control,Paralog,Variants,SV,PhenotypeMethod\n\
         TPMT,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n",
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), alleles).unwrap();
    let mut text = "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr6,length=170805979>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        .to_owned();
    for ((pos, r, alt), gt) in [
        ("18130687", "T", "C"),
        ("18130762", "C", "T"),
        ("18138997", "C", "T"),
        ("18147910", "A", "G"),
    ]
    .into_iter()
    .zip(gts.unwrap_or(["-"; 4]))
    {
        if gt != "-" {
            text.push_str(&format!(
                "chr6\t{pos}\t.\t{r}\t{alt}\t50\tPASS\t.\tGT:GQ:AD:PS\t{gt}:50:20,20:100\n"
            ));
        }
    }
    let vcf = tmp.0.join("tpmt.vcf.gz");
    if gts.is_some() {
        write_indexed_vcf(&vcf, &text);
    }
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("TPMT/results.zip"),
        diplotype,
        phenotype,
        "Normal",
    );
    let out = tmp.path("tpmt.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec!["TPMT".to_owned()],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let row: Vec<String> = fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    assert_eq!(row[1], diplotype);
    row[2].clone()
}

#[test]
fn tpmt_reference_requires_defining_sites() {
    let tmp = Scratch::new("tpmt-no-sites");
    let reference_only = TPMT_ALLELES.lines().take(2).collect::<Vec<_>>().join("\n");
    assert_eq!(
        tpmt_phenotype(
            &reference_only,
            &tmp,
            "*1/*1",
            "Indeterminate",
            Some(["./."; 4])
        ),
        "Indeterminate (*1 not verified: a defining site has no passing reference call)"
    );
}

#[test]
fn tpmt_incomplete_diplotype_cannot_keep_an_archive_phenotype() {
    let tmp = Scratch::new("tpmt-incomplete");
    assert_eq!(
        tpmt_phenotype(
            TPMT_ALLELES,
            &tmp,
            "*1",
            "Normal Metabolizer",
            Some(["./."; 4])
        ),
        "Indeterminate (thiopurine diplotype evidence)"
    );
}

#[test]
fn tpmt_nonreference_alleles_need_a_defining_alt() {
    let tmp = Scratch::new("tpmt-no-core");
    let missing_core = TPMT_ALLELES.replace("6-18147910-A-G", "N/A");
    assert_eq!(
        tpmt_phenotype(
            &missing_core,
            &tmp,
            "*5/*5",
            "Indeterminate",
            Some(["0/0"; 4])
        ),
        "Indeterminate (thiopurine diplotype evidence)"
    );
}

#[test]
fn tpmt_phenotypes_come_from_the_cpic_snapshot_not_pypgx_labels() {
    let unverified = "Indeterminate (thiopurine diplotype evidence)";
    let unlisted = "Indeterminate (diplotype not in the CPIC thiopurine table)";
    let reference =
        "Indeterminate (*1 not verified: a defining site has no passing reference call)";
    // GTs at the *3C, *8, *3B and *5 sites.
    for (name, diplotype, pypgx, gts, want) in [
        (
            "star1-star5",
            "*1/*5",
            "Indeterminate",
            ["0/0", "0/0", "0/0", "0/1"],
            "Intermediate Metabolizer",
        ),
        (
            "star1-star8",
            "*1/*8",
            "Indeterminate",
            ["0/0", "0/1", "0/0", "0/0"],
            "Normal Metabolizer",
        ),
        (
            "star3c-star5",
            "*3C/*5",
            "Possible Intermediate Metabolizer",
            ["1|0", "0|0", "0|0", "0|1"],
            "Poor Metabolizer",
        ),
        (
            "star3a-star5",
            "*3A/*5",
            "Possible Intermediate Metabolizer",
            ["1|0", "0|0", "1|0", "0|1"],
            "Poor Metabolizer",
        ),
        (
            "star3a-star5-unphased",
            "*3A/*5",
            "Possible Intermediate Metabolizer",
            ["0/1", "0/0", "0/1", "0/1"],
            unverified,
        ),
        (
            "star1-star3a-cis",
            "*1/*3A",
            "Intermediate Metabolizer",
            ["1|0", "0|0", "1|0", "0|0"],
            "Intermediate Metabolizer",
        ),
        (
            "star1-star3a-unphased",
            "*1/*3A",
            "Intermediate Metabolizer",
            ["0/1", "0/0", "0/1", "0/0"],
            unverified,
        ),
        (
            "star1-star5-homozygous",
            "*1/*5",
            "Indeterminate",
            ["0/0", "0/0", "0/0", "1/1"],
            unverified,
        ),
        (
            "unlisted",
            "*1/*5x2",
            "Intermediate Metabolizer",
            ["0/0", "0/0", "0/0", "0/1"],
            unlisted,
        ),
        (
            "star1-star1",
            "*1/*1",
            "Normal Metabolizer",
            ["0/0", "0/0", "0/0", "0/0"],
            "Normal Metabolizer",
        ),
        // *1 has no defining ALT: a copy is wild type only where every
        // other defining site has a passing reference call.
        (
            "star1-star1-no-called",
            "*1/*1",
            "Indeterminate",
            ["./.", "./.", "./.", "./."],
            reference,
        ),
        (
            "star1-star1-site-missing",
            "*1/*1",
            "Normal Metabolizer",
            ["0/0", "0/0", "-", "0/0"],
            reference,
        ),
        (
            "star1-star8-site-missing",
            "*1/*8",
            "Normal Metabolizer",
            ["0/0", "0/1", "0/0", "-"],
            reference,
        ),
        // A defining ALT the diplotype does not explain holds any diplotype.
        (
            "star1-star1-extra-alt",
            "*1/*1",
            "Normal Metabolizer",
            ["0/0", "0/0", "0/0", "0/1"],
            unverified,
        ),
        (
            "star3c-star5-extra-alt",
            "*3C/*5",
            "Possible Intermediate Metabolizer",
            ["1|0", "0/1", "0|0", "0|1"],
            unverified,
        ),
    ] {
        let tmp = Scratch::new(&format!("tpmt-{name}"));
        assert_eq!(
            tpmt_phenotype(TPMT_ALLELES, &tmp, diplotype, pypgx, Some(gts)),
            want,
            "{name}"
        );
    }
    let tmp = Scratch::new("tpmt-no-vcf");
    assert_eq!(
        tpmt_phenotype(TPMT_ALLELES, &tmp, "*1/*1", "Normal Metabolizer", None),
        reference,
        "no VCF"
    );
}

/// pypgx 0.26.0's NUDT15 `*1` and `*9`, a six-base deletion.
const NUDT15_STAR9: &str =
    "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV
NUDT15,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE
NUDT15,*9,N/A,No Function,N/A,N/A,13-48037782-AGGAGTC-A,N/A,FALSE
";

/// Step 32's phenotype of a NUDT15 `*1/*1` with these VCF records (without
/// `chr13`) and samples.
fn nudt15_star1(name: &str, samples: &str, records: &[&str]) -> String {
    let tmp = Scratch::new(&format!("nudt15-ref-{name}"));
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::copy(
        fixtures().join("summary/gene-table.csv"),
        data.join("gene-table.csv"),
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), NUDT15_STAR9).unwrap();
    let mut text = format!(
        "##fileformat=VCFv4.5\n\
         ##contig=<ID=chr13,length=114364328>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"l\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
    );
    for r in records {
        text.push_str(&format!("chr13\t{r}\n"));
    }
    let vcf = tmp.0.join("nudt15.vcf.gz");
    write_indexed_vcf(&vcf, &text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("NUDT15/results.zip"),
        "*1/*1",
        "Normal Metabolizer",
        "Normal",
    );
    let out = tmp.path("nudt15.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec!["NUDT15".to_owned()],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let table = fs::read_to_string(out).unwrap();
    table
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(2)
        .unwrap()
        .to_owned()
}

const STAR1_NORMAL: &str = "Normal Metabolizer";
const STAR1_NOT_VERIFIED: &str =
    "Indeterminate (*1 not verified: a defining site has no passing reference call)";
/// A passing reference call over the whole REF of `*9`.
const STAR9_REF: &str = "48037782\t.\tAGGAGTC\tA\t50\tPASS\t.\tGT:GQ\t0/0:50";

/// A deletion is ruled out only by reads over every base it removes. A
/// reference call at its first base alone says nothing of the others.
#[test]
fn a_deletion_site_needs_a_reference_call_over_its_whole_ref() {
    let base = |i: usize| {
        format!(
            "{}\t.\t{}\t.\t50\tPASS\t.\tGT:GQ\t0/0:50",
            48_037_782 + i,
            &"AGGAGTC"[i..=i]
        )
    };
    let every: Vec<String> = (0..7).map(base).collect();
    let every: Vec<&str> = every.iter().map(String::as_str).collect();
    for (name, records, want) in [
        ("whole-ref", vec![STAR9_REF], STAR1_NORMAL),
        ("every-base", every.clone(), STAR1_NORMAL),
        (
            "block",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\tEND=48037800\tGT:GQ\t0/0:50"],
            STAR1_NORMAL,
        ),
        (
            "block-star-len",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\t.\tGT:GQ:LEN\t0/0:50:101"],
            STAR1_NORMAL,
        ),
        (
            "block-non-ref-len",
            vec!["48037700\t.\tT\t<NON_REF>\t.\tPASS\t.\tGT:GQ:LEN\t0/0:50:101"],
            STAR1_NORMAL,
        ),
        (
            "block-star-len-short",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\t.\tGT:GQ:LEN\t0/0:50:88"],
            STAR1_NOT_VERIFIED,
        ),
        (
            "block-non-ref-len-short",
            vec!["48037700\t.\tT\t<NON_REF>\t.\tPASS\t.\tGT:GQ:LEN\t0/0:50:88"],
            STAR1_NOT_VERIFIED,
        ),
        (
            "block-len-overrides-end",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\tEND=48037800\tGT:GQ:LEN\t0/0:50:88"],
            STAR1_NOT_VERIFIED,
        ),
        (
            "block-len-missing-falls-back-to-end",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\tEND=48037800\tGT:GQ:LEN\t0/0:50:."],
            STAR1_NORMAL,
        ),
        ("first-base", every[..1].to_vec(), STAR1_NOT_VERIFIED),
        ("last-base-missing", every[..6].to_vec(), STAR1_NOT_VERIFIED),
        (
            "block-ends-inside",
            vec!["48037700\t.\tT\t<*>\t.\tPASS\tEND=48037787\tGT:GQ\t0/0:50"],
            STAR1_NOT_VERIFIED,
        ),
        // END of a symbolic deletion that is not there is no read of the bases.
        (
            "symbolic-deletion",
            vec!["48037782\t.\tA\t<DEL>\t.\tPASS\tEND=48037900\tGT:GQ\t0/0:50"],
            STAR1_NOT_VERIFIED,
        ),
        (
            "other-reference-base",
            vec!["48037782\t.\tAGGAGTT\tA\t50\tPASS\t.\tGT:GQ\t0/0:50"],
            STAR1_NOT_VERIFIED,
        ),
    ] {
        assert_eq!(nudt15_star1(name, "S", &records), want, "{name}");
    }
}

/// The first of several samples is not this person's call.
#[test]
fn a_reference_call_needs_a_vcf_of_one_sample() {
    let two = format!("{STAR9_REF}\t0/1:50");
    assert_eq!(
        nudt15_star1("two-samples", "S\tT", &[&two]),
        STAR1_NOT_VERIFIED
    );
}

/// A reference call does not stand beside another record over the same bases
/// that is no passing reference call, whichever comes first.
const THIOPURINE_EVIDENCE: &str = "Indeterminate (thiopurine diplotype evidence)";

#[test]
fn a_reference_call_is_undone_by_another_record_over_the_site() {
    for (name, other, want) in [
        (
            "no-call",
            "48037782\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t./.:50",
            STAR1_NOT_VERIFIED,
        ),
        (
            "low-gq",
            "48037782\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/0:3",
            STAR1_NOT_VERIFIED,
        ),
        (
            "failed",
            "48037782\t.\tA\tG\t50\tRefCall\t.\tGT:GQ\t0/0:50",
            STAR1_NOT_VERIFIED,
        ),
        (
            "other-alt",
            "48037782\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50",
            THIOPURINE_EVIDENCE,
        ),
    ] {
        for (order, records) in [
            ("after", [STAR9_REF, other]),
            ("before", [other, STAR9_REF]),
        ] {
            assert_eq!(
                nudt15_star1(&format!("{name}-{order}"), "S", &records),
                want,
                "{name}, {order}"
            );
        }
    }
    // Inside the deleted bases, at a later position.
    let inside = "48037785\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:50";
    assert_eq!(
        nudt15_star1("inside", "S", &[STAR9_REF, inside]),
        THIOPURINE_EVIDENCE
    );
    // Control: two passing reference calls stand.
    let same = "48037782\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/0:50";
    assert_eq!(
        nudt15_star1("both-pass", "S", &[STAR9_REF, same]),
        STAR1_NORMAL
    );
}

/// Step 32's phenotype for `gene` and `diplotype`, given a synthetic allele
/// table and explicit VCF body lines on `chrom`.
fn thiopurine_records_phenotype(
    label: &str,
    gene: &str,
    diplotype: &str,
    alleles: &str,
    chrom: &str,
    contig_len: u64,
    records: &[&str],
) -> String {
    let tmp = Scratch::new(label);
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::write(
        data.join("gene-table.csv"),
        format!(
            "Gene,Target,Control,Paralog,Variants,SV,PhenotypeMethod\n{gene},TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n"
        ),
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), alleles).unwrap();
    let mut text = format!(
        "##fileformat=VCFv4.5\n\
##contig=<ID={chrom},length={contig_len}>\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"s\">\n\
##INFO=<ID=SVCLAIM,Number=A,Type=String,Description=\"c\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=FT,Number=1,Type=String,Description=\"f\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"l\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    for r in records {
        text.push_str(chrom);
        text.push('\t');
        text.push_str(r);
        text.push('\n');
    }
    let vcf = tmp.0.join("sample.vcf.gz");
    write_indexed_vcf(&vcf, &text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join(format!("{gene}/results.zip")),
        diplotype,
        "Normal Metabolizer",
        "Normal",
    );
    let out = tmp.path("summary.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec![gene.to_owned()],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let row: Vec<String> = fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    assert_eq!(row[1], diplotype);
    row[2].clone()
}

/// At a TPMT defining site, an unexplained ALT in a multiallelic genotype or
/// split record holds the diplotype as Indeterminate, while a 0/1 call keeps
/// the phenotype and a phased pair of two known star alleles at the same
/// position is still called.
#[test]
fn tpmt_unexplained_alt_at_defining_site_holds_diplotype() {
    let ref_3c = "18130687\t.\tT\tC\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    let ref_3b = "18138997\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    let ref_5 = "18147910\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";

    for (name, gt, want) in [
        ("het-ref-0-1", "0/1", "Normal Metabolizer"),
        ("multiallelic-1-2", "1/2", THIOPURINE_EVIDENCE),
        ("multiallelic-2-1", "2/1", THIOPURINE_EVIDENCE),
        ("multiallelic-1-bar-2", "1|2", THIOPURINE_EVIDENCE),
        ("multiallelic-2-2", "2/2", THIOPURINE_EVIDENCE),
    ] {
        let site8 = format!("18130762\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:AD:PS\t{gt}:50:20,20,20:100");
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("tpmt-unexp-{name}"),
                "TPMT",
                "*1/*8",
                TPMT_ALLELES,
                "chr6",
                170_805_979,
                &[ref_3c, &site8, ref_3b, ref_5],
            ),
            want,
            "TPMT *1/*8 {name}"
        );
    }

    // Two split records at the *8 defining site: unexplained C>G holds *1/*8
    // in either order, unphased or phased.
    let s8_t = "18130762\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0/1:50:20,20:100";
    let s8_g = "18130762\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/1:50:20,20:100";
    let s8_t_ph = "18130762\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0|1:50:20,20:100";
    let s8_g_ph = "18130762\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t1|0:50:20,20:100";
    let s8_g_low_gq = "18130762\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/1:3:20,20:100";
    let s8_g_low_qual = "18130762\t.\tC\tG\t50\tLowQual\t.\tGT:GQ:AD:PS\t0/1:50:20,20:100";
    let s8_g_ft_fail = "18130762\t.\tC\tG\t50\tPASS\t.\tGT:GQ:FT:AD:PS\t0/1:50:LowQual:20,20:100";
    let s8_g_ref = "18130762\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    for (name, pair, want) in [
        ("split-after", [s8_t, s8_g], THIOPURINE_EVIDENCE),
        ("split-before", [s8_g, s8_t], THIOPURINE_EVIDENCE),
        ("split-phased", [s8_t_ph, s8_g_ph], THIOPURINE_EVIDENCE),
        ("split-low-gq", [s8_t, s8_g_low_gq], THIOPURINE_EVIDENCE),
        (
            "split-failed-filter",
            [s8_t, s8_g_low_qual],
            THIOPURINE_EVIDENCE,
        ),
        ("split-failed-ft", [s8_t, s8_g_ft_fail], THIOPURINE_EVIDENCE),
        (
            "split-passing-0-0-control",
            [s8_t, s8_g_ref],
            "Normal Metabolizer",
        ),
    ] {
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("tpmt-{name}"),
                "TPMT",
                "*1/*8",
                TPMT_ALLELES,
                "chr6",
                170_805_979,
                &[ref_3c, pair[0], pair[1], ref_3b, ref_5],
            ),
            want,
            "TPMT *1/*8 {name}"
        );
    }

    // Two known star alleles sharing one defining position (*2 at C>G, *8 at
    // C>T): phased trans calls (multiallelic or split) are still called.
    let shared_pos_alleles =
        format!("{TPMT_ALLELES}TPMT,*2,N/A,No Function,N/A,N/A,6-18130762-C-G,N/A,FALSE\n");
    for (name, recs, want) in [
        (
            "known-pair-1-bar-2",
            vec![
                ref_3c,
                "18130762\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:AD:PS\t1|2:50:0,20,20:100",
                ref_3b,
                ref_5,
            ],
            "Intermediate Metabolizer",
        ),
        (
            "known-pair-2-bar-1",
            vec![
                ref_3c,
                "18130762\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:AD:PS\t2|1:50:0,20,20:100",
                ref_3b,
                ref_5,
            ],
            "Intermediate Metabolizer",
        ),
        (
            "known-pair-split-phased",
            vec![ref_3c, s8_t_ph, s8_g_ph, ref_3b, ref_5],
            "Intermediate Metabolizer",
        ),
        (
            "known-pair-unphased",
            vec![
                ref_3c,
                "18130762\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:AD:PS\t1/2:50:0,20,20:100",
                ref_3b,
                ref_5,
            ],
            THIOPURINE_EVIDENCE,
        ),
    ] {
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("tpmt-{name}"),
                "TPMT",
                "*2/*8",
                &shared_pos_alleles,
                "chr6",
                170_805_979,
                &recs,
            ),
            want,
            "TPMT *2/*8 {name}"
        );
    }
}

/// At a NUDT15 defining site, an unexplained ALT in a multiallelic genotype or
/// split record holds *1/*3 as Indeterminate while 0/1 keeps the phenotype.
#[test]
fn nudt15_unexplained_alt_at_defining_site_holds_diplotype() {
    let ref_5 = "48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    for (name, gt, want) in [
        ("het-ref-0-1", "0/1", "Intermediate Metabolizer"),
        ("multiallelic-1-2", "1/2", THIOPURINE_EVIDENCE),
        ("multiallelic-2-1", "2/1", THIOPURINE_EVIDENCE),
        ("multiallelic-1-bar-2", "1|2", THIOPURINE_EVIDENCE),
        ("multiallelic-2-2", "2/2", THIOPURINE_EVIDENCE),
    ] {
        let site3 = format!("48045719\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:AD:PS\t{gt}:50:20,20,20:100");
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("nudt15-unexp-{name}"),
                "NUDT15",
                "*1/*3",
                NUDT15_ALLELES,
                "chr13",
                114_364_328,
                &[ref_5, &site3],
            ),
            want,
            "NUDT15 *1/*3 {name}"
        );
    }

    let s3_t = "48045719\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0/1:50:20,20:100";
    let s3_g = "48045719\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/1:50:20,20:100";
    for (name, pair) in [
        ("split-after", [s3_t, s3_g]),
        ("split-before", [s3_g, s3_t]),
    ] {
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("nudt15-{name}"),
                "NUDT15",
                "*1/*3",
                NUDT15_ALLELES,
                "chr13",
                114_364_328,
                &[ref_5, pair[0], pair[1]],
            ),
            THIOPURINE_EVIDENCE,
            "NUDT15 *1/*3 {name}"
        );
    }
}

/// A homopolymer deletion whose VCF REF overlaps a defining site's first base
/// (`48037781 AA>A`) must hold `*1/*1` as Indeterminate rather than crediting
/// the deleted base as reference.
#[test]
fn nudt15_star1_homopolymer_deletion_at_anchor_holds_diplotype() {
    assert_eq!(
        nudt15_star1(
            "homopolymer-aa-to-a",
            "S",
            &[
                "48037781\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:50",
                "48037783\t.\tGGAGTC\t.\t50\tPASS\t.\tGT:GQ\t0/0:50",
            ],
        ),
        THIOPURINE_EVIDENCE
    );
}

/// Intended conservative holds under the simple exact-membership rule:
/// any called ALT on an overlapping record that does not match one of the
/// diplotype's own defining variants holds the call as Indeterminate,
/// including a `*` spanning-deletion marker inside an explained deletion and
/// a distant SNV sharing an `END`-extended record with an uncalled `<DEL>`.
#[test]
fn nudt15_simple_rule_intended_conservative_holds() {
    // Intended conservative hold (a): `*` spanning-deletion marker inside *9.
    assert_eq!(
        thiopurine_records_phenotype(
            "nudt15-conservative-star-marker",
            "NUDT15",
            "*1/*9",
            NUDT15_STAR9,
            "chr13",
            114_364_328,
            &[
                "48037782\t.\tAGGAGTC\tA\t50\tPASS\t.\tGT:GQ:PS\t0|1:50:100",
                "48037785\t.\tA\tT,*\t50\tPASS\t.\tGT:GQ:PS\t0|2:50:100",
            ],
        ),
        THIOPURINE_EVIDENCE,
        "intended conservative hold: * marker on an overlapping record"
    );

    // Intended conservative hold (b): distant SNV sharing an END-extended record.
    assert_eq!(
        thiopurine_records_phenotype(
            "nudt15-conservative-end-extended-record",
            "NUDT15",
            "*1/*9",
            NUDT15_STAR9,
            "chr13",
            114_364_328,
            &[
                "48037700\t.\tT\tC,<DEL>\t50\tPASS\tSVLEN=.,100;END=48037800;SVCLAIM=.,DJ\tGT:GQ\t0/1:50",
                "48037782\t.\tAGGAGTC\tA\t50\tPASS\t.\tGT:GQ\t0/1:50",
            ],
        ),
        THIOPURINE_EVIDENCE,
        "intended conservative hold: called ALT sharing an END-extended overlapping record"
    );
}

/// A symbolic `<DEL>` described by `INFO/SVLEN` without `INFO/END` must be
/// returned by tabix overlap queries just like one with `INFO/END`, including
/// its last deleted base after the anchor, while one ending one base short
/// does not overlap the site.
#[test]
fn tpmt_and_nudt15_symbolic_deletion_with_svlen_without_end_holds_diplotype() {
    let ref_3c = "18130687\t.\tT\tC\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    let ref_3b = "18138997\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    let ref_5 = "18147910\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t0/0:50:40,0:100";
    let star8 = "18130762\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS\t0|1:50:100";

    for (name, del_info, want) in [
        (
            "svlen-only-spans-site",
            "SVLEN=24;SVCLAIM=DJ",
            THIOPURINE_EVIDENCE,
        ),
        (
            "svlen-with-end-spans-site",
            "SVLEN=24;END=18130774;SVCLAIM=DJ",
            THIOPURINE_EVIDENCE,
        ),
        ("negative-svlen-only", "SVLEN=-24", THIOPURINE_EVIDENCE),
        (
            "svlen-last-deleted-base-hits-site",
            "SVLEN=12;SVCLAIM=DJ",
            THIOPURINE_EVIDENCE,
        ),
        (
            "svlen-one-base-short",
            "SVLEN=11;SVCLAIM=DJ",
            "Normal Metabolizer",
        ),
        (
            "svlen-with-end-one-base-short",
            "SVLEN=11;END=18130761;SVCLAIM=DJ",
            "Normal Metabolizer",
        ),
    ] {
        let del = format!("18130750\t.\tN\t<DEL>\t50\tPASS\t{del_info}\tGT:GQ:PS\t1|0:50:100");
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("tpmt-svlen-{name}"),
                "TPMT",
                "*1/*8",
                TPMT_ALLELES,
                "chr6",
                170_805_979,
                &[ref_3c, &del, star8, ref_3b, ref_5],
            ),
            want,
            "TPMT *1/*8 {name}"
        );
    }

    let star9_het = "48037782\t.\tAGGAGTC\tA\t50\tPASS\t.\tGT:GQ\t0/1:50";
    for (name, del_info, want) in [
        (
            "svlen-only-spans-site",
            "SVLEN=.,100;SVCLAIM=.,DJ",
            THIOPURINE_EVIDENCE,
        ),
        (
            "svlen-with-end-spans-site",
            "SVLEN=.,100;END=48037800;SVCLAIM=.,DJ",
            THIOPURINE_EVIDENCE,
        ),
        (
            "svlen-last-deleted-base-hits-site",
            "SVLEN=.,82;SVCLAIM=.,DJ",
            THIOPURINE_EVIDENCE,
        ),
        (
            "svlen-one-base-short",
            "SVLEN=.,81;SVCLAIM=.,DJ",
            "Intermediate Metabolizer",
        ),
    ] {
        let del = format!("48037700\t.\tT\tC,<DEL>\t50\tPASS\t{del_info}\tGT:GQ\t0/2:50");
        assert_eq!(
            thiopurine_records_phenotype(
                &format!("nudt15-svlen-{name}"),
                "NUDT15",
                "*1/*9",
                NUDT15_STAR9,
                "chr13",
                114_364_328,
                &[&del, star9_het],
            ),
            want,
            "NUDT15 *1/*9 {name}"
        );
    }
}

const CHILD: &str = "OG_PORT_TESTS_PGX_CHILD";
const MARK: &str = "\u{1e}og-child\u{1e}";

/// Not a test of its own: the child [`og`] starts runs
/// `og pgx pypgx-summary` here with the argv it was handed, then exits with
/// the verb's code. In the normal test run it returns at once.
#[test]
fn og_child() {
    let Some(argv) = std::env::var_os(CHILD) else {
        return;
    };
    let argv: Vec<String> = argv
        .to_string_lossy()
        .split('\u{1f}')
        .map(str::to_owned)
        .collect();
    let (mut out, mut err) = (std::io::stdout().lock(), std::io::stderr().lock());
    let _ = write!(out, "{MARK}");
    let _ = write!(err, "{MARK}");
    let code = og_steps::pypgx_summary::cli(&argv, &mut out, &mut err);
    let _ = out.flush();
    let _ = err.flush();
    std::process::exit(i32::from(code));
}

/// `og pgx pypgx-summary ARGV` in a child copy of this test binary, with
/// `path` as its PATH: (exit code, stdout, stderr).
fn og(argv: &[String], path: &str) -> (i32, String, String) {
    let child = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "og_child",
            "--nocapture",
            "--test-threads=1",
            "-q",
        ])
        .env(CHILD, argv.join("\u{1f}"))
        .env("PATH", path)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let out = child.wait_with_output().unwrap();
    let code = out.status.code().unwrap_or(-1);
    let (so, se) = (
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr),
    );
    let after = |s: &str| match s.split_once(MARK) {
        Some((_, rest)) => rest.to_owned(),
        None => panic!("the child never reached the verb: {s}"),
    };
    (code, after(&so), after(&se))
}

/// The verb on the five results archives: (exit code, stdout, stderr,
/// rows of the summary).
fn summary(
    tmp: &Scratch,
    extra: &[&str],
    path: Option<&str>,
) -> (i32, String, String, Vec<Vec<String>>) {
    let outbase = tmp.0.join("out");
    let out = tmp.path("summary.tsv");
    for (gene, g, p, c) in [
        ("CYP2C19", "*2/*17", "Intermediate Metabolizer", "Normal"),
        ("GSTM1", "*0/*0", "Indeterminate", "WholeDel2"),
        ("CYP2D6", "*1/*2x2", "Normal Metabolizer", "Duplication"),
        ("CYP2C9", "Indeterminate", "Indeterminate", "NA"),
        ("NUDT15", "*1/*99", "", "Normal"),
    ] {
        results_zip(&outbase.join(gene).join("results.zip"), g, p, c);
    }
    let mut argv: Vec<String> = [
        "--outbase",
        &outbase.to_string_lossy(),
        "--bam-genes",
        "GSTM1 GSTT1 CYP2D6 CYP2B6",
        "--vcf-genes",
        "CYP2C19 CYP2C9 NUDT15",
        "--vcf",
        &fx("summary/sample.vcf.gz"),
        "--not-callable",
        "GSTT1",
        "--out",
        &out,
    ]
    .map(str::to_owned)
    .to_vec();
    argv.extend(extra.iter().map(|s| (*s).to_owned()));
    let (code, so, se) = match path {
        Some(p) => og(&argv, p),
        None => {
            let (mut so, mut se) = (Vec::new(), Vec::new());
            let code = og_steps::pypgx_summary::cli(&argv, &mut so, &mut se);
            (
                i32::from(code),
                String::from_utf8(so).unwrap(),
                String::from_utf8(se).unwrap(),
            )
        }
    };
    let rows = fs::read_to_string(&out)
        .map(|t| {
            t.lines()
                .map(|l| l.split('\t').map(str::to_owned).collect())
                .collect()
        })
        .unwrap_or_default();
    (code, so, se, rows)
}

#[test]
fn case14_the_fixture_vcf_holds_the_records_the_test_names() {
    let raw = fs::read(fx("summary/sample.vcf.gz")).unwrap();
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(&raw[..])
        .read_to_string(&mut text)
        .unwrap();
    assert_eq!(
        text, SUMMARY_VCF,
        "14 the fixture VCF holds the records the test names"
    );
}

#[test]
fn case14_the_summary_qualifies_cyp2d6_variant_evidence() {
    let tmp = Scratch::new("14a");
    let data = fx("summary");
    let (code, so, se, rows) = summary(&tmp, &["--pypgx-data", &data], None);
    assert_eq!(
        (code, se.as_str()),
        (0, ""),
        "14 the subcommand exits 0, without a warning"
    );
    assert_eq!(
        rows,
        summary_want(),
        "14 the summary includes the revised CYP2D6 evidence"
    );
    assert_eq!(
        so, SUMMARY_LOG,
        "14 the log counts calls after the CYP2C19 hold"
    );
}

/// A long-read BAM (`--long-read`): every BAM gene is not callable on long
/// reads, even with a results archive left in place; the VCF genes are
/// read as usual, and GSTT1 stays not callable on this reference.
#[test]
fn case14_long_reads_call_no_bam_gene() {
    let tmp = Scratch::new("14-long-read");
    let data = fx("summary");
    let (code, _, _, rows) = summary(&tmp, &["--pypgx-data", &data, "--long-read"], None);
    assert_eq!(code, 0);
    let row = |g: &str| rows.iter().find(|r| r[0] == g).unwrap().clone();
    for g in ["GSTM1", "CYP2D6", "CYP2B6"] {
        assert_eq!(
            row(g)[1..6],
            [
                "N/A",
                "N/A",
                "N/A (long reads: pypgx's copy-number model is for short reads)",
                "BAM",
                "not callable on long reads by this path"
            ],
            "{g}"
        );
    }
    assert_eq!(row("GSTT1")[5], "not callable on this reference");
    assert_eq!(
        row("CYP2C19")[1],
        summary_want().iter().find(|r| r[0] == "CYP2C19").unwrap()[1]
    );
}

#[test]
fn case14_pypgx_tables_beside_the_pypgx_on_path() {
    // pypgx's tables found beside the pypgx on PATH, for the Python its #!
    // line names (the image also has a link between the two versioned directories).
    let tmp = Scratch::new("14b");
    let prefix = tmp.0.join("prefix");
    let data = prefix.join("lib/python3.12/site-packages/pypgx/api/data");
    fs::create_dir_all(&data).unwrap();
    for name in ["gene-table.csv", "allele-table.csv"] {
        fs::copy(fixtures().join("summary").join(name), data.join(name)).unwrap();
    }
    let target = "python3.12";
    let link = prefix.join("lib/python3.1");
    std::os::unix::fs::symlink(target, link).unwrap();
    fs::create_dir_all(prefix.join("bin")).unwrap();
    let pypgx = prefix.join("bin/pypgx");
    fs::write(pypgx.as_path(), "#!/usr/local/bin/python3.12\n").unwrap();
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&pypgx, fs::Permissions::from_mode(0o755)).unwrap();
    }
    let path = format!(
        "{}:{}",
        prefix.join("bin").display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let (code, _, _, rows) = summary(&tmp, &[], Some(&path));
    assert_eq!(
        (code, rows),
        (0, summary_want()),
        "14 pypgx's tables are found beside the pypgx on PATH"
    );
}

#[test]
fn case14_without_pypgx_tables_the_evidence_says_not_looked_up() {
    let tmp = Scratch::new("14c");
    // An empty folder as PATH: no pypgx, so no tables beside it.
    let empty = tmp.0.join("empty-path");
    fs::create_dir_all(&empty).unwrap();
    let (code, _, se, rows) = summary(&tmp, &[], Some(&empty.to_string_lossy()));
    let evidence = rows.get(3).map(|r| r[6..11].to_vec());
    assert_eq!(
        (code, evidence, se.contains("WARNING: no pypgx tables")),
        (
            0,
            Some(
                [
                    "not looked up",
                    "N/A",
                    "N/A",
                    "N/A; CYP2D6 reference allele not verified",
                    "N/A",
                ]
                .map(str::to_owned)
                .to_vec()
            ),
            true
        ),
        "14 without pypgx's tables the evidence says not looked up, and why"
    );
}

#[test]
fn case15_both_files_or_neither() {
    let tmp = Scratch::new("15");
    let calls = tmp.path("calls.tsv");
    let args: Vec<String> = [
        "--calls",
        &calls,
        "--consensus",
        &tmp.path("no-such-dir/consensus.tsv"),
        "--hla",
        &fx("t1k_genotype.tsv"),
    ]
    .map(str::to_owned)
    .to_vec();
    let code = outside_calls_cli(&args, &mut Vec::new(), &mut Vec::new());
    let left: Vec<_> = fs::read_dir(&tmp.0).unwrap().collect();
    assert_eq!(
        (code, Path::new(&calls).exists(), left.len()),
        (1, false, 0),
        "15 the consensus cannot be written: exit 1, and no outside-call file"
    );
}

/// `--depth-check`: a BAM gene other than CYP2D6 whose depth check is not
/// `ok` (or is missing) is Indeterminate, its copy number not a call;
/// CYP2D6, with its own check, and a gene that passed keep their calls.
#[test]
fn case14_a_bam_gene_that_failed_its_depth_check_is_indeterminate() {
    let data = fx("summary");
    let gstm1 = |tag: &str, check: Option<&str>| {
        let tmp = Scratch::new(&format!("14-depth-{tag}"));
        let path = tmp.path("depth_check.tsv");
        if let Some(rows) = check {
            fs::write(&path, format!("{}\n{rows}", og_bam_header())).unwrap();
        }
        let (code, _, se, rows) =
            summary(&tmp, &["--pypgx-data", &data, "--depth-check", &path], None);
        assert_eq!(code, 0, "{tag}: {se}");
        let row = |g: &str| rows.iter().find(|r| r[0] == g).unwrap().clone();
        (row("GSTM1"), row("CYP2D6"), se)
    };
    let shallow = "GSTM1\tunreliable\tGSTM1 copy number unreliable (depth): VDR has under 10x\t3.00\t2.90\t4.00\t3.90\n";
    let (g, cyp, se) = gstm1("shallow", Some(shallow));
    assert_eq!(
        g[1..6],
        [
            "Indeterminate",
            "Indeterminate (depth check)",
            "N/A (depth check)",
            "BAM",
            "no call (depth check)"
        ],
        "{g:?}"
    );
    assert!(se.contains("GSTM1 copy number unreliable (depth)"), "{se}");
    assert_eq!(cyp[1], "*1/*2x2", "CYP2D6 has its own check");

    let (g, _, se) = gstm1("missing", None);
    assert_eq!(
        g[5], "no call (depth check)",
        "an unread check passes nothing"
    );
    assert!(se.contains("cannot read the depth check"), "{se}");

    let ok = "GSTM1\tok\tGSTM1 depth is fit for a copy-number call\t0.10\t0.10\t30.00\t29.90\n";
    let (g, _, _) = gstm1("ok", Some(ok));
    assert_eq!((g[1].as_str(), g[3].as_str()), ("*0/*0", "WholeDel2"));
}

fn og_bam_header() -> &'static str {
    "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1"
}

/// CYP2D6 rows in the layout of pypgx's `allele-table.csv`: `*4` by one
/// GRCh38 core variant, `*2` by two, `*41` by those two and one more, `*1`
/// and the `*5` deletion by none.
const CYP2D6_ALLELES: &str =
    "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV
CYP2D6,*1,1,Normal Function,N/A,N/A,N/A,N/A,FALSE
CYP2D6,*2,1,Normal Function,N/A,N/A,\"22-42126611-C-G,22-42127941-G-A\",N/A,FALSE
CYP2D6,*4,0,No Function,N/A,N/A,22-42128945-C-T,N/A,FALSE
CYP2D6,*41,0.25,Decreased Function,N/A,N/A,\"22-42126611-C-G,22-42127803-C-T,22-42127941-G-A\",N/A,FALSE
CYP2D6,*5,0,No Function,N/A,N/A,N/A,N/A,TRUE
";

/// Step 32's CYP2D6 row for pypgx's `genotype`, with these records in the
/// VCF: (position, REF, ALT, GT), each PASS at GQ 50.
fn cyp2d6_summary(
    tmp: &Scratch,
    genotype: &str,
    records: &[(&str, &str, &str, &str)],
) -> Vec<String> {
    cyp2d6_summary_of(tmp, genotype, records, CYP2D6_ALLELES, "Normal")
}

/// [`cyp2d6_summary`] with pypgx's allele table as `alleles` and its
/// copy-number call of the gene as `cnv`.
fn cyp2d6_summary_of(
    tmp: &Scratch,
    genotype: &str,
    records: &[(&str, &str, &str, &str)],
    alleles: &str,
    cnv: &str,
) -> Vec<String> {
    cyp2d6_summary_beside(tmp, genotype, records, alleles, cnv, None)
}

/// [`cyp2d6_summary_of`], with a second sample of this GT in each record.
fn cyp2d6_summary_beside(
    tmp: &Scratch,
    genotype: &str,
    records: &[(&str, &str, &str, &str)],
    alleles: &str,
    cnv: &str,
    second: Option<&str>,
) -> Vec<String> {
    let more = second.map_or(String::new(), |gt| format!("\t{gt}:50:20,20"));
    let name = second.map_or("", |_| "\tS2");
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::copy(
        fixtures().join("summary/gene-table.csv"),
        data.join("gene-table.csv"),
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), alleles).unwrap();
    let body: String = records
        .iter()
        .map(|(pos, r, alt, gt)| {
            format!("chr22\t{pos}\t.\t{r}\t{alt}\t50\tPASS\t.\tGT:GQ:AD\t{gt}:50:20,20{more}\n")
        })
        .collect();
    let text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr22,length=50818468>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{name}\n{body}"
    );
    let vcf = tmp.0.join("cyp2d6.vcf.gz");
    write_indexed_vcf(&vcf, &text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("CYP2D6/results.zip"),
        genotype,
        "Indeterminate",
        cnv,
    );
    let out = tmp.path("cyp2d6.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: vec!["CYP2D6".to_owned()],
        vcf_genes: Vec::new(),
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect()
}

/// A `*4/*4` call with the `*4` variant on both copies is verified by the
/// genotypes only as a plain two-copy call that one record stands behind.
/// pypgx's own marks say when it is not one: the allele table's `SV` mark
/// of an allele (or a table that does not say), and its copy-number call of
/// the gene. Two records of the variant give no one ALT copy number.
#[test]
fn cyp2d6_is_not_verified_against_a_structural_mark_a_copy_number_change_or_two_records() {
    type Record = (&'static str, &'static str, &'static str, &'static str);
    const VERIFIED: &str = og_steps::pgx_rules::CYP2D6_GT_VERIFIED;
    const HELD: &str = "Indeterminate (CYP2D6 variant evidence)";
    let hom: Record = ("42128945", "C", "T", "1/1");
    let het: Record = ("42128945", "C", "T", "0/1");
    let marked = CYP2D6_ALLELES.replace(
        "CYP2D6,*4,0,No Function,N/A,N/A,22-42128945-C-T,N/A,FALSE",
        "CYP2D6,*4,0,No Function,N/A,N/A,22-42128945-C-T,N/A,TRUE",
    );
    assert_ne!(marked, CYP2D6_ALLELES);
    let unmarked: String = CYP2D6_ALLELES
        .lines()
        .map(|line| format!("{}\n", line.rsplit_once(',').unwrap().0))
        .collect();
    assert!(unmarked.starts_with("Gene,") && !unmarked.contains("SV"));
    /// A case: its name, the allele table, pypgx's copy-number call, the
    /// records, and what the Defining_filter cell says when not verified.
    type Case<'a> = (&'a str, &'a str, &'a str, Vec<Record>, Option<&'a str>);
    let cases: Vec<Case> = vec![
        ("control", CYP2D6_ALLELES, "Normal", vec![hom], None),
        // No copy-number call shows nothing: only an explicit Normal says
        // the gene is two plain copies.
        (
            "no-copy-number-call",
            CYP2D6_ALLELES,
            "N/A",
            vec![hom],
            Some("pypgx gave no copy-number call"),
        ),
        (
            "copy-number-dot",
            CYP2D6_ALLELES,
            ".",
            vec![hom],
            Some("pypgx gave no copy-number call"),
        ),
        (
            "copy-number-empty",
            CYP2D6_ALLELES,
            "",
            vec![hom],
            Some("pypgx gave no copy-number call"),
        ),
        (
            "structural-mark",
            &marked,
            "Normal",
            vec![hom],
            Some("not a plain two-copy call"),
        ),
        (
            "no-structural-column",
            &unmarked,
            "Normal",
            vec![hom],
            Some("pypgx's allele table does not say whether *4 is a structural allele"),
        ),
        (
            "duplication",
            CYP2D6_ALLELES,
            "WholeDup1",
            vec![hom],
            Some("pypgx's copy-number call is WholeDup1"),
        ),
        (
            "deletion",
            CYP2D6_ALLELES,
            "WholeDel1",
            vec![hom],
            Some("pypgx's copy-number call is WholeDel1"),
        ),
        (
            "copy-number-not-settled",
            CYP2D6_ALLELES,
            "Indeterminate",
            vec![hom],
            Some("pypgx's copy-number call is Indeterminate"),
        ),
        (
            "two-records-alike",
            CYP2D6_ALLELES,
            "Normal",
            vec![hom, hom],
            Some("is in 2 records, which give no one ALT copy number"),
        ),
        (
            "two-records-differ",
            CYP2D6_ALLELES,
            "Normal",
            vec![hom, het],
            Some("is in 2 records, which give no one ALT copy number"),
        ),
        (
            "two-records-differ-reversed",
            CYP2D6_ALLELES,
            "Normal",
            vec![het, hom],
            Some("is in 2 records, which give no one ALT copy number"),
        ),
    ];
    for (name, alleles, cnv, records, why) in cases {
        let tmp = Scratch::new(&format!("cyp2d6-marks-{name}"));
        let row = cyp2d6_summary_of(&tmp, "*4/*4", &records, alleles, cnv);
        assert_eq!(
            (row[1].as_str(), row[5].as_str()),
            ("*4/*4", "called"),
            "{name}: {row:?}"
        );
        match why {
            None => assert_eq!(
                (row[2].as_str(), row[9].as_str(), row[10].as_str()),
                ("Poor Metabolizer", "PASS", VERIFIED),
                "{name}: {row:?}"
            ),
            Some(why) => {
                assert_eq!(row[2], HELD, "{name}: {row:?}");
                assert_ne!(row[10], VERIFIED, "{name}: {row:?}");
                assert!(row[9].contains(why), "{name}: {row:?}");
            }
        }
    }
}

/// A record with a second sample is not counted, so it verifies no copy
/// number: not of a call that the first sample contradicts, and not of one
/// that it fits.
#[test]
fn cyp2d6_is_not_verified_by_a_record_of_two_samples() {
    const VERIFIED: &str = og_steps::pgx_rules::CYP2D6_GT_VERIFIED;
    for (n, (gt, second, why)) in [
        ("0/1", None, Some("GT 0/1 has 1 ALT copy")),
        (
            "0/1",
            Some("0/0"),
            Some("no genotype of exactly one sample"),
        ),
        (
            "0/1",
            Some("1/1"),
            Some("no genotype of exactly one sample"),
        ),
        (
            "1/1",
            Some("1/1"),
            Some("no genotype of exactly one sample"),
        ),
        // The control: one sample with the variant on both copies.
        ("1/1", None, None),
    ]
    .into_iter()
    .enumerate()
    {
        let tmp = Scratch::new(&format!("cyp2d6-two-samples-{n}"));
        let records = [("42128945", "C", "T", gt)];
        let row = cyp2d6_summary_beside(&tmp, "*4/*4", &records, CYP2D6_ALLELES, "Normal", second);
        assert_eq!(
            row[10] == VERIFIED,
            why.is_none(),
            "{gt} {second:?}: {row:?}"
        );
        assert_eq!(row[2] == "Poor Metabolizer", why.is_none(), "{row:?}");
        assert!(row[9].contains(why.unwrap_or("PASS")), "{row:?}");
    }
}

/// Mixed-width multi-sample VCF (two-sample header, 11-column unexplained ALT
/// row, 10-column defining-site row) must never mint CYP2D6_GT_VERIFIED.
struct RunOut {
    code: u8,
    err: String,
}

fn write(path: &Path, text: &str) {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).unwrap();
    }
    fs::write(path, text).unwrap();
}

fn run_summary(args: &[&str]) -> RunOut {
    let owned: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let mut err = Vec::new();
    let code = og_steps::pypgx_summary::cli(&owned, &mut Vec::new(), &mut err);
    RunOut {
        code,
        err: String::from_utf8_lossy(&err).into_owned(),
    }
}

fn tsv(path: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

#[test]
fn cyp2d6_rejects_mixed_width_multisample_and_dual_contig_vcfs() {
    const VERIFIED: &str = og_steps::pgx_rules::CYP2D6_GT_VERIFIED;
    const HOLD: &str = "Indeterminate (CYP2D6 variant evidence)";

    // Case 1: mixed-width multi-sample input (two-sample header, 11-col extra ALT + 10-col row).
    let tmp = Scratch::new("cyp2d6-mixed-width-multi");
    let vcf = tmp.0.join("mixed.vcf.gz");
    write_indexed_vcf(
        &vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr22,length=50818468>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
            "chr22\t42127803\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\t0/0:50\n",
            "chr22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:50\n",
        ),
    );
    let data = tmp.0.join("pypgx-data");
    write(&data.join("allele-table.csv"), CYP2D6_ALLELES);
    write(
        &data.join("gene-table.csv"),
        "Gene,Target,PhenotypeMethod\nCYP2D6,TRUE,ActivityScore\n",
    );
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("CYP2D6/results.zip"),
        "*4/*4",
        "Poor Metabolizer",
        "Normal",
    );
    let out = tmp.0.join("summary.tsv");
    let r = run_summary(&[
        "--outbase",
        outbase.to_str().unwrap(),
        "--bam-genes",
        "CYP2D6",
        "--vcf-genes",
        "",
        "--vcf",
        vcf.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
        "--pypgx-data",
        data.to_str().unwrap(),
    ]);
    assert_eq!(r.code, 0, "{}", r.err);
    let rows = tsv(&out);
    assert_ne!(rows[1][10], VERIFIED, "{rows:?}");
    assert_eq!(rows[1][2], HOLD, "{rows:?}");

    // Case 2: dual-contig spelling (chr22:42128945 C>T 1/1 + 22:42127803 C>T 0/1) must hold.
    let tmp2 = Scratch::new("cyp2d6-dual-contig");
    let vcf2 = tmp2.0.join("dual.vcf.gz");
    write_indexed_vcf(
        &vcf2,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr22,length=50818468>\n",
            "##contig=<ID=22,length=50818468>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:50\n",
            "22\t42127803\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n",
        ),
    );
    let data2 = tmp2.0.join("pypgx-data");
    write(&data2.join("allele-table.csv"), CYP2D6_ALLELES);
    write(
        &data2.join("gene-table.csv"),
        "Gene,Target,PhenotypeMethod\nCYP2D6,TRUE,ActivityScore\n",
    );
    let outbase2 = tmp2.0.join("out");
    results_zip(
        &outbase2.join("CYP2D6/results.zip"),
        "*4/*4",
        "Poor Metabolizer",
        "Normal",
    );
    let out2 = tmp2.0.join("summary.tsv");
    let r2 = run_summary(&[
        "--outbase",
        outbase2.to_str().unwrap(),
        "--bam-genes",
        "CYP2D6",
        "--vcf-genes",
        "",
        "--vcf",
        vcf2.to_str().unwrap(),
        "--out",
        out2.to_str().unwrap(),
        "--pypgx-data",
        data2.to_str().unwrap(),
    ]);
    assert_eq!(r2.code, 0, "{}", r2.err);
    let rows2 = tsv(&out2);
    assert_ne!(rows2[1][10], VERIFIED, "{rows2:?}");
    assert_eq!(rows2[1][2], HOLD, "{rows2:?}");

    // Case 3: header-only alias (both chr22 and 22 in header, only 22 indexed) verifies cleanly.
    let tmp3 = Scratch::new("cyp2d6-header-alias");
    let vcf3 = tmp3.0.join("alias.vcf.gz");
    write_indexed_vcf(
        &vcf3,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr22,length=50818468>\n",
            "##contig=<ID=22,length=50818468>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:50\n",
        ),
    );
    let data3 = tmp3.0.join("pypgx-data");
    write(&data3.join("allele-table.csv"), CYP2D6_ALLELES);
    write(
        &data3.join("gene-table.csv"),
        "Gene,Target,PhenotypeMethod\nCYP2D6,TRUE,ActivityScore\n",
    );
    let outbase3 = tmp3.0.join("out");
    results_zip(
        &outbase3.join("CYP2D6/results.zip"),
        "*4/*4",
        "Poor Metabolizer",
        "Normal",
    );
    let out3 = tmp3.0.join("summary.tsv");
    let r3 = run_summary(&[
        "--outbase",
        outbase3.to_str().unwrap(),
        "--bam-genes",
        "CYP2D6",
        "--vcf-genes",
        "",
        "--vcf",
        vcf3.to_str().unwrap(),
        "--out",
        out3.to_str().unwrap(),
        "--pypgx-data",
        data3.to_str().unwrap(),
    ]);
    assert_eq!(r3.code, 0, "{}", r3.err);
    let rows3 = tsv(&out3);
    assert_eq!(rows3[1][10], VERIFIED, "{rows3:?}");
    assert_eq!(rows3[1][2], "Poor Metabolizer", "{rows3:?}");
}

/// The CYP2C19 marker is read from single-sample records only: a second
/// sample leaves it not read, never a dosage.
#[test]
fn cyp2c19_marker_of_two_samples_is_no_dosage() {
    use og_steps::pypgx_summary::{Cyp2c19Marker, cyp2c19_vcf_marker};
    let tmp = Scratch::new("cyp2c19-two-samples");
    for (n, (name, second, want)) in [
        ("", "", Cyp2c19Marker::Dosage(1)),
        ("\tS2", "\t0/1:50", Cyp2c19Marker::NotRead),
    ]
    .into_iter()
    .enumerate()
    {
        let vcf = tmp.0.join(format!("{n}.vcf.gz"));
        let text = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{name}\n\
             chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:50{second}\n"
        );
        write_indexed_vcf(&vcf, &text);
        let got = cyp2c19_vcf_marker(&vcf.display().to_string(), 20).unwrap();
        assert_eq!(got, want, "{name:?}");
    }
}

/// pypgx alone is taken at its word for CYP2D6 only when the VCF shows each
/// defining variant on as many copies as the call needs. One copy of the
/// `*4` variant does not verify `*4/*4`. A call with a duplication, a
/// hybrid or the deletion has copies a diploid genotype cannot count, so
/// the genotypes verify none of them.
#[test]
fn cyp2d6_is_verified_only_when_the_alt_copies_fit_a_two_copy_call() {
    /// A record: position, REF, ALT and the sample's GT.
    type Record = (&'static str, &'static str, &'static str, &'static str);
    /// A case: its name, pypgx's call, the records, the phenotype when
    /// verified, and what the Defining_filter cell says when it is not.
    type Case = (
        &'static str,
        &'static str,
        Vec<Record>,
        Option<&'static str>,
        &'static str,
    );
    const VERIFIED: &str = og_steps::pgx_rules::CYP2D6_GT_VERIFIED;
    const HELD: &str = "Indeterminate (CYP2D6 variant evidence)";
    let (c611, c803, c941, c945) = (
        ("42126611", "C", "G"),
        ("42127803", "C", "T"),
        ("42127941", "G", "A"),
        ("42128945", "C", "T"),
    );
    let at = |(pos, r, alt): (&'static str, &'static str, &'static str), gt: &'static str| {
        (pos, r, alt, gt)
    };
    let cases: Vec<Case> = vec![
        (
            "hom-on-het",
            "*4/*4",
            vec![at(c945, "0/1")],
            None,
            "the call needs 2",
        ),
        (
            "hom-on-hom",
            "*4/*4",
            vec![at(c945, "1/1")],
            Some("Poor Metabolizer"),
            "",
        ),
        (
            "hom-second-alt",
            "*4/*4",
            vec![("42128945", "C", "A,T", "2/2")],
            Some("Poor Metabolizer"),
            "",
        ),
        (
            "hom-on-two-alts",
            "*4/*4",
            vec![("42128945", "C", "A,T", "1/2")],
            None,
            "the call needs 2",
        ),
        (
            "het-pair-unphased",
            "*2/*4",
            vec![at(c611, "0/1"), at(c941, "0/1"), at(c945, "0/1")],
            None,
            "phase does not verify",
        ),
        (
            "het-pair-phased-cis-conflict",
            "*2/*4",
            vec![at(c611, "1|0"), at(c941, "1|0"), at(c945, "1|0")],
            None,
            "phase does not verify",
        ),
        (
            "het-pair-phased-trans",
            "*2/*4",
            vec![at(c611, "1|0"), at(c941, "1|0"), at(c945, "0|1")],
            Some("Intermediate Metabolizer"),
            "",
        ),
        (
            "het-pair-phased-opposite-orientation",
            "*2/*4",
            vec![at(c611, "0|1"), at(c941, "0|1"), at(c945, "1|0")],
            Some("Intermediate Metabolizer"),
            "",
        ),
        (
            "het-pair-phased-swapped-diplotype",
            "*4/*2",
            vec![at(c611, "1|0"), at(c941, "1|0"), at(c945, "0|1")],
            Some("Intermediate Metabolizer"),
            "",
        ),
        (
            "extra-alt-at-other-defining-site",
            "*4/*4",
            vec![at(c803, "0/1"), at(c945, "1/1")],
            None,
            "unexplained ALT",
        ),
        (
            "extra-alt-at-same-defining-site",
            "*2/*4",
            vec![
                at(c611, "1|0"),
                at(c941, "1|0"),
                ("42128945", "C", "T,A", "2|1"),
            ],
            None,
            "unexplained ALT",
        ),
        (
            "het-on-hom",
            "*2/*4",
            vec![at(c611, "0/1"), at(c941, "0/1"), at(c945, "1/1")],
            None,
            "the call needs 1",
        ),
        (
            "shared-variants",
            "*2/*41",
            vec![at(c611, "1/1"), at(c803, "0/1"), at(c941, "1/1")],
            Some("Normal Metabolizer"),
            "",
        ),
        (
            "shared-on-het",
            "*2/*41",
            vec![at(c611, "0/1"), at(c803, "0/1"), at(c941, "1/1")],
            None,
            "the call needs 2",
        ),
        (
            "same-allele-twice",
            "*2/*2",
            vec![at(c611, "1/1"), at(c941, "1/1")],
            Some("Normal Metabolizer"),
            "",
        ),
        (
            "duplication",
            "*2x2/*4",
            vec![at(c611, "0/1"), at(c941, "0/1"), at(c945, "0/1")],
            None,
            "not a plain two-copy call",
        ),
        (
            "deletion",
            "*4/*5",
            vec![at(c945, "1/1")],
            None,
            "not a plain two-copy call",
        ),
        (
            "hybrid",
            "*4+*2/*4",
            vec![at(c611, "0/1"), at(c941, "0/1"), at(c945, "1/1")],
            None,
            "not a plain two-copy call",
        ),
        // The reference allele has no variant to verify: held as before.
        (
            "reference",
            "*1/*4",
            vec![at(c945, "0/1")],
            None,
            "CYP2D6 reference allele not verified",
        ),
    ];
    for (name, genotype, records, verified, why) in cases {
        let tmp = Scratch::new(&format!("cyp2d6-dosage-{name}"));
        let row = cyp2d6_summary(&tmp, genotype, &records);
        assert_eq!(
            (row[1].as_str(), row[5].as_str()),
            (genotype, "called"),
            "{name}: {row:?}"
        );
        match verified {
            Some(phenotype) => assert_eq!(
                (row[2].as_str(), row[9].as_str(), row[10].as_str()),
                (phenotype, "PASS", VERIFIED),
                "{name}: {row:?}"
            ),
            None => {
                assert_eq!(row[2], HELD, "{name}: {row:?}");
                assert_ne!(row[10], VERIFIED, "{name}: {row:?}");
                assert!(row[9].contains(why), "{name}: {row:?}");
            }
        }
    }
}

/// Step 36 boundary: when PyPGx's CYP2D6 row is held by the strict phase or
/// unexplained-ALT check, an agreeing PASS Cyrius call with an `ok` depth check
/// still passes consensus while flagging weak PyPGx evidence.
#[test]
fn cyp2d6_held_by_phase_still_passes_step36_with_agreeing_cyrius_as_weak_evidence() {
    let tmp = Scratch::new("cyp2d6-cyrius-boundary");
    let row = cyp2d6_summary(
        &tmp,
        "*4/*41",
        &[
            ("42126611", "C", "G", "1|0"),
            ("42127803", "C", "T", "1|0"),
            ("42127941", "G", "A", "1|0"),
            ("42128945", "C", "T", "1|0"),
        ],
    );
    assert_eq!(row[2], "Indeterminate (CYP2D6 variant evidence)");
    assert!(row[9].contains("phase does not verify"), "{row:?}");
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
    let table = format!("{head}{}\n", row.join("\t"));
    let pypgx_tsv = tmp.path("pypgx.tsv");
    let cyrius_tsv = tmp.path("cyrius.tsv");
    let depth_tsv = tmp.path("depth.tsv");
    fs::write(&pypgx_tsv, &table).unwrap();
    let cyrius_head = "Sample\tGenotype\tFilter\n";
    fs::write(&cyrius_tsv, format!("{cyrius_head}S\t*4/*41\tPASS\n")).unwrap();
    fs::write(&depth_tsv, "status\tok\nmessage\t\n").unwrap();
    let inputs = og_steps::pgx_rules::Inputs {
        pypgx: Some(pypgx_tsv),
        cyrius: Some(cyrius_tsv),
        depth_check: Some(depth_tsv),
        ..Default::default()
    };
    let rows = og_steps::pgx_rules::decide(&inputs).unwrap();
    let cyp = rows.iter().find(|r| r.gene == "CYP2D6").unwrap();
    assert_eq!(
        cyp.decision,
        og_steps::pgx_rules::Decision::Passed("*4/*41".to_owned())
    );
    assert!(
        cyp.evidence
            .contains("weak evidence (CYP2D6 phase does not verify"),
        "{}",
        cyp.evidence
    );
}

#[test]
fn cyp2d6_rejects_disconnected_phase_sets_for_multi_site_pair() {
    let tmp = Scratch::new("cyp2d6-disconnected-ps");
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::copy(
        fixtures().join("summary/gene-table.csv"),
        data.join("gene-table.csv"),
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), CYP2D6_ALLELES).unwrap();
    let vcf_text = "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr22,length=50818468>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr22\t42126611\t.\tC\tG\t50\tPASS\t.\tGT:GQ:AD:PS\t1|0:50:20,20:100\n\
         chr22\t42127941\t.\tG\tA\t50\tPASS\t.\tGT:GQ:AD:PS\t1|0:50:20,20:100\n\
         chr22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD:PS\t0|1:50:20,20:200\n";
    let vcf = tmp.0.join("cyp2d6.vcf.gz");
    write_indexed_vcf(&vcf, vcf_text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("CYP2D6/results.zip"),
        "*2/*4",
        "Indeterminate",
        "Normal",
    );
    let out = tmp.path("cyp2d6.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: vec!["CYP2D6".to_owned()],
        vcf_genes: Vec::new(),
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let row: Vec<String> = fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    assert_eq!(row[2], "Indeterminate (CYP2D6 variant evidence)", "{row:?}");
    assert!(row[9].contains("phase does not verify"), "{row:?}");
    assert_ne!(row[10], og_steps::pgx_rules::CYP2D6_GT_VERIFIED, "{row:?}");
}

/// A table of this step 32 whose status column has lost its name, or has a
/// name that is not `Status`, is no table of an earlier step 32. An
/// earlier table shows what it is: every column has a name step 32 has
/// written, and no cell stands past the header. Any other header with no
/// status column gives no call, whatever the cell says, so a row that
/// `failed` is not read as a call. The controls are the three layouts
/// earlier versions of step 32 wrote.
#[test]
fn case20_a_pypgx_table_with_a_damaged_status_name_is_no_earlier_layout() {
    let cells = "CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM";
    let short = |status_head: &str, status: &str| {
        format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t{status_head}\n{cells}\t{status}\n")
    };
    let whole = |status_head: &str, status: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t{status_head}\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\tCore_dosage\n\
             {cells}\t{status}\t1/1 in the VCF\t50\tchr22:42127941 G>A GQ 50 AD 20,20\tPASS\tok (defining ALT copies verified)\t\n"
        )
    };
    let no_call = format!("{ONE_CALLER_ROW}\tpypgx: no call (its summary has no Status column ");
    for (tag, status_head) in [("blank", ""), ("misspelled", "Statu"), ("spaces", "  ")] {
        for status in ["failed", "called"] {
            for (layout, table) in [
                ("short", short(status_head, status)),
                ("whole", whole(status_head, status)),
            ] {
                let tag = format!("damaged-{tag}-{status}-{layout}");
                let (calls, got) = cyp2d6_with_pypgx(&tag, &table);
                assert_eq!(calls, "", "{tag}");
                assert!(got.starts_with(&no_call), "{tag}: {got}");
            }
        }
    }
    // The header ends before the status cell: the row has a cell more.
    let cut = format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\n{cells}\tfailed\n");
    let (calls, got) = cyp2d6_with_pypgx("damaged-cut", &cut);
    assert_eq!(calls, "");
    assert_eq!(
        got,
        format!(
            "{ONE_CALLER_ROW}\tpypgx: no call (its summary has no Status column and a row with more cells than its header); Cyrius: *1/*2; depth check: ok"
        )
    );
    assert_eq!(
        cyp2d6_with_pypgx("damaged-misspelled-exact", &short("Statu", "failed")).1,
        format!(
            "{ONE_CALLER_ROW}\tpypgx: no call (its summary has no Status column and the column Statu, which step 32 never wrote); Cyrius: *1/*2; depth check: ok"
        )
    );
    for (tag, table) in [
        (
            "first",
            "Gene\tDiplotype\tPhenotype\tActivityScore\tSV_detected\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\t2.0\tNo\tBAM\n",
        ),
        (
            "second",
            "Gene\tDiplotype\tPhenotype\tSV_detected\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\tNo\tBAM\n",
        ),
        (
            "third",
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\n",
        ),
        ("current", &whole("Status", "called")),
    ] {
        let (calls, got) = cyp2d6_with_pypgx(&format!("earlier-{tag}"), table);
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(got, AGREED_ROW, "{tag}");
    }
}

/// The depth check gives one status. A check that says `unreliable` and
/// `ok` passes nothing, whichever comes last, and so does `ok` beside any
/// other text. The control is `ok` alone and `ok` twice.
#[test]
fn case21_depth_statuses_that_differ_pass_nothing_in_either_order() {
    let run = |tag: &str, depth: &str| {
        let tmp = Scratch::new(tag);
        let check = tmp.path("depth.tsv");
        fs::write(&check, depth).unwrap();
        let (calls, cons) = (tmp.path("calls.tsv"), tmp.path("consensus.tsv"));
        let args: Vec<String> = [
            "--calls",
            &calls,
            "--consensus",
            &cons,
            "--pypgx",
            &fx(PYPGX_12.1),
            "--cyrius",
            &fx(CYRIUS_12.1),
            "--depth-check",
            &check,
        ]
        .map(str::to_owned)
        .to_vec();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = outside_calls_cli(&args, &mut out, &mut err);
        assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
        let row = fs::read_to_string(cons)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("CYP2D6\t"))
            .unwrap()
            .to_owned();
        (fs::read_to_string(calls).unwrap(), row)
    };
    let ok = "status\tok\n";
    let unreliable = "status\tunreliable\nmessage\treads are multi-mapped\n";
    for (tag, depth) in [
        ("unreliable-ok", format!("{unreliable}{ok}")),
        ("ok-unreliable", format!("{ok}{unreliable}")),
        ("ok-spaced", format!("{ok}status\tok \n")),
        ("spaced-ok", format!("status\tok \n{ok}")),
    ] {
        let (calls, row) = run(&format!("depth-{tag}"), &depth);
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            "CYP2D6\tindeterminate\tno\tthe CYP2D6 depth check gives more than one status\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable (the depth check gives more than one status)",
            "{tag}"
        );
    }
    for (tag, depth) in [("one", ok.to_owned()), ("twice", format!("{ok}{ok}"))] {
        let (calls, row) = run(&format!("depth-{tag}"), &depth);
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// What `og pgx outside-calls` writes for this depth check, with pypgx's
/// and Cyrius's `*1/*2`: the outside-call file and the CYP2D6 row of the
/// consensus.
fn cyp2d6_with_depth(tag: &str, depth: &str) -> (String, String) {
    let tmp = Scratch::new(tag);
    let check = tmp.path("depth.tsv");
    fs::write(&check, depth).unwrap();
    let (calls, cons) = (tmp.path("calls.tsv"), tmp.path("consensus.tsv"));
    let args: Vec<String> = [
        "--calls",
        &calls,
        "--consensus",
        &cons,
        "--pypgx",
        &fx(PYPGX_12.1),
        "--cyrius",
        &fx(CYRIUS_12.1),
        "--depth-check",
        &check,
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = outside_calls_cli(&args, &mut out, &mut err);
    assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
    let row = fs::read_to_string(cons)
        .unwrap()
        .lines()
        .find(|l| l.starts_with("CYP2D6\t"))
        .unwrap()
        .to_owned();
    (fs::read_to_string(calls).unwrap(), row)
}

/// A status row of the depth check that gives no status (the line ends
/// at the key, or the value is empty) is a damaged row: the check has no
/// status to trust, beside an `ok` row or alone, and the reason says so.
/// The control is the `ok` row alone.
#[test]
fn case22_a_depth_status_row_with_no_value_passes_nothing() {
    let ok = "status\tok\n";
    let (calls, row) = cyp2d6_with_depth("depth-cut-control", ok);
    assert_eq!(calls, "CYP2D6\t*1/*2\n");
    assert_eq!(row, AGREED_ROW);
    for (tag, depth) in [
        ("bare-ok", format!("status\n{ok}")),
        ("ok-bare", format!("{ok}status\n")),
        ("bare", "status\n".to_owned()),
        ("blank-ok", format!("status\t\n{ok}")),
        ("ok-blank", format!("{ok}status\t\n")),
        ("spaces-ok", format!("status\t  \n{ok}")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-cut-{tag}"), &depth);
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            "CYP2D6\tindeterminate\tno\ta status row of the CYP2D6 depth check has no value\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable (a status row of the depth check has no value)",
            "{tag}"
        );
    }
}

/// The status key of the depth check counts without the spaces around it
/// and in any case, so `unreliable` under `status ` is not hidden from
/// the `ok` row beside it, in either order. The controls are a padded key
/// with `ok`, alone and beside the plain one.
#[test]
fn case26_a_depth_status_under_a_padded_key_is_not_hidden() {
    let ok = "status\tok\n";
    for (tag, depth) in [
        ("padded-first", format!("status \tunreliable\n{ok}")),
        ("padded-last", format!("{ok}status \tunreliable\n")),
        ("led-first", format!(" status\tunreliable\n{ok}")),
        ("upper-first", format!("STATUS\tunreliable\n{ok}")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-key-{tag}"), &depth);
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            "CYP2D6\tindeterminate\tno\tthe CYP2D6 depth check gives more than one status\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable (the depth check gives more than one status)",
            "{tag}"
        );
    }
    let (calls, row) = cyp2d6_with_depth(
        "depth-key-padded-alone",
        "status \tunreliable\nmessage\treads are multi-mapped\n",
    );
    assert_eq!(calls, "");
    assert_eq!(
        row,
        "CYP2D6\tindeterminate\tno\treads are multi-mapped\tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable"
    );
    for (tag, depth) in [
        ("padded", "status \tok\n".to_owned()),
        ("padded-twice", format!(" Status\tok\n{ok}")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-key-ok-{tag}"), &depth);
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// A header with no status column is an earlier layout only when no row
/// has a filled cell past it, however far past it. The control is a row
/// with empty cells past the header.
#[test]
fn case23_a_cell_far_past_the_header_is_not_an_earlier_layout() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\n";
    let cells = "CYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM";
    for tabs in [1, 64, 65, 66, 400] {
        let table = format!("{head}{cells}{}failed\n", "\t".repeat(tabs));
        let (calls, got) = cyp2d6_with_pypgx(&format!("far-{tabs}"), &table);
        assert_eq!(calls, "", "{tabs} tabs");
        assert_eq!(
            got,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its summary has no Status column and a row with more cells than its header); Cyrius: *1/*2; depth check: ok"
            ),
            "{tabs} tabs"
        );
    }
    let (calls, got) =
        cyp2d6_with_pypgx("far-empty", &format!("{head}{cells}{}\n", "\t".repeat(70)));
    assert_eq!(calls, "CYP2D6\t*1/*2\n");
    assert_eq!(got, AGREED_ROW);
}

/// A header names no column twice, in any case: `ActivityScore` and
/// `activityscore` are one column named twice, so the table is no
/// earlier layout and gives no call. The control is the earlier layout
/// with each name once.
#[test]
fn case27_a_column_named_twice_in_two_cases_is_no_earlier_layout() {
    let once = "Gene\tDiplotype\tPhenotype\tActivityScore\tSV_detected\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\t2.0\tNo\tBAM\n";
    let (calls, got) = cyp2d6_with_pypgx("twice-case-control", once);
    assert_eq!(calls, "CYP2D6\t*1/*2\n");
    assert_eq!(got, AGREED_ROW);
    for (tag, table, named) in [
        (
            "activity",
            "Gene\tDiplotype\tPhenotype\tActivityScore\tactivityscore\tSV_detected\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\t2.0\t0.0\tNo\tBAM\n",
            "activityscore",
        ),
        (
            "sv",
            "Gene\tDiplotype\tPhenotype\tSV_DETECTED\tSV_detected \tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\tNo\tYes\tBAM\n",
            "SV_detected",
        ),
    ] {
        let (calls, got) = cyp2d6_with_pypgx(&format!("twice-case-{tag}"), table);
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            got,
            format!(
                "{ONE_CALLER_ROW}\tpypgx: no call (its summary names the column {named} more than once); Cyrius: *1/*2; depth check: ok"
            ),
            "{tag}"
        );
    }
}

/// Two rows of CYP2D6 that are the same but for the case of the gene's
/// name, or the spaces around it, are one row: the call passes, in
/// either order, as it does for one row in lower case. The control is
/// rows of the two spellings whose diplotypes differ.
#[test]
fn case25_rows_of_cyp2d6_under_two_spellings_of_its_name_are_one_row() {
    let current = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n";
    let row = |gene: &str| format!("{gene}\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\n");
    for (tag, rows) in [
        ("lower-first", format!("{}{}", row("cyp2d6"), row("CYP2D6"))),
        (
            "lower-last",
            format!("{}{}", row("CYP2D6"), row(" cyp2d6 ")),
        ),
        ("lower-alone", row("cyp2d6")),
    ] {
        let (calls, got) =
            cyp2d6_with_pypgx(&format!("spelling-{tag}"), &format!("{current}{rows}"));
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(got, AGREED_ROW, "{tag}");
    }
    let differ = format!(
        "{current}{}{}",
        row("cyp2d6"),
        row("CYP2D6").replace("*1/*2", "*1/*4")
    );
    let (calls, got) = cyp2d6_with_pypgx("spelling-differ", &differ);
    assert_eq!(calls, "");
    assert!(got.starts_with("CYP2D6\tindeterminate\tno\t"), "{got}");
}

/// Step 32 reads one verdict for a gene from the gene depth check. Rows
/// of a gene that differ, and a row with no status, are no `ok`: the copy
/// number is no call and the gene is not counted as called, whichever
/// row comes last. The gene's name counts without the spaces around it
/// and in any case. The controls are the `ok` row alone, twice, and under
/// a padded name in lower case.
#[test]
fn case24_gene_depth_rows_that_differ_are_no_copy_number_in_either_order() {
    let data = fx("summary");
    let gstm1 = |tag: &str, check: &str| {
        let tmp = Scratch::new(&format!("24-depth-{tag}"));
        let path = tmp.path("depth_check.tsv");
        fs::write(&path, format!("{}\n{check}", og_bam_header())).unwrap();
        let (code, so, se, rows) =
            summary(&tmp, &["--pypgx-data", &data, "--depth-check", &path], None);
        assert_eq!(code, 0, "{tag}: {se}");
        let row = rows.iter().find(|r| r[0] == "GSTM1").unwrap().clone();
        let called = so
            .lines()
            .find_map(|l| l.strip_prefix("Genes called: "))
            .unwrap_or_else(|| panic!("{tag}: {so}"))
            .to_owned();
        (row, called, se)
    };
    let ok = "GSTM1\tok\tGSTM1 depth is fit for a copy-number call\t0.10\t0.10\t30.00\t29.90\n";
    let shallow = "GSTM1\tunreliable\tGSTM1 copy number unreliable (depth): VDR has under 10x\t3.00\t2.90\t4.00\t3.90\n";
    let (kept, called_with, _) = gstm1("ok", ok);
    assert_eq!(
        (kept[1].as_str(), kept[3].as_str(), kept[5].as_str()),
        ("*0/*0", "WholeDel2", "called")
    );
    let (dropped, called_without, _) = gstm1("shallow", shallow);
    assert_eq!(dropped[5], "no call (depth check)");
    assert_ne!(called_with, called_without);
    for (tag, check, why) in [
        (
            "unreliable-ok",
            format!("{shallow}{ok}"),
            "the depth check gives GSTM1 more than one status",
        ),
        (
            "ok-unreliable",
            format!("{ok}{shallow}"),
            "the depth check gives GSTM1 more than one status",
        ),
        (
            "lower-unreliable-ok",
            format!("{}{ok}", shallow.replacen("GSTM1", "gstm1", 1)),
            "the depth check gives GSTM1 more than one status",
        ),
        (
            "cut-ok",
            format!("GSTM1\n{ok}"),
            "a row of the depth check gives GSTM1 no status",
        ),
        (
            "ok-cut",
            format!("{ok}GSTM1\n"),
            "a row of the depth check gives GSTM1 no status",
        ),
    ] {
        let (g, called, se) = gstm1(tag, &check);
        assert_eq!(
            g[1..6],
            [
                "Indeterminate",
                "Indeterminate (depth check)",
                "N/A (depth check)",
                "BAM",
                "no call (depth check)"
            ],
            "{tag}: {g:?}"
        );
        assert_eq!(called, called_without, "{tag}");
        assert!(se.contains(why), "{tag}: {se}");
    }
    for (tag, check) in [
        ("twice", format!("{ok}{ok}")),
        ("lower-padded", ok.replacen("GSTM1", " gstm1 ", 1)),
    ] {
        let (g, called, _) = gstm1(tag, &check);
        assert_eq!(g, kept, "{tag}");
        assert_eq!(called, called_with, "{tag}");
    }
}

/// A key or a status of the CYP2D6 depth check in quotes is the key or
/// the status: `"status"` is the status row, so an `unreliable` under it
/// is not hidden from the `ok` row beside it, in either order. A key that
/// opens a quote and does not close it is a damaged row, and the check
/// then has no status to trust. The controls are an `ok` under the quoted
/// key, alone and beside the plain one, and a quoted `ok`.
#[test]
fn case28_a_depth_status_under_a_quoted_key_is_not_hidden() {
    let ok = "status\tok\n";
    for (tag, depth) in [
        ("quoted-first", format!("\"status\"\tunreliable\n{ok}")),
        ("quoted-last", format!("{ok}\"status\"\tunreliable\n")),
        ("padded-first", format!(" \"Status\" \tunreliable\n{ok}")),
        ("value-first", format!("status\t\"unreliable\"\n{ok}")),
        ("value-last", format!("{ok}status\t\"unreliable\"\n")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-quote-{tag}"), &depth);
        assert_eq!(calls, "", "{tag}");
        assert_eq!(
            row,
            "CYP2D6\tindeterminate\tno\tthe CYP2D6 depth check gives more than one status\
             \tpypgx: *1/*2; Cyrius: *1/*2; depth check: unreliable (the depth check gives more than one status)",
            "{tag}"
        );
    }
    for (tag, depth) in [
        ("open-first", format!("\"status\tunreliable\n{ok}")),
        ("open-last", format!("{ok}\"status\tunreliable\n")),
        ("inner-first", format!("\"sta\"\"tus\"\tunreliable\n{ok}")),
        ("open-value", format!("{ok}status\t\"unreliable\n")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-quote-{tag}"), &depth);
        assert_eq!(calls, "", "{tag}");
        assert!(
            row.starts_with("CYP2D6\tindeterminate\tno\t"),
            "{tag}: {row}"
        );
    }
    for (tag, depth) in [
        ("quoted", "\"status\"\tok\n".to_owned()),
        ("quoted-twice", format!("\"status\"\tok\n{ok}")),
        ("quoted-value", format!("status\t\"ok\"\n{ok}")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("depth-quote-ok-{tag}"), &depth);
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// Step 32 reads the gene depth check by its header. The first line must
/// name `gene`, `status` and `message`, each once in any case, and a cell
/// is taken by the name of its column. A table with no header, with a
/// column named twice, with a row cut short after the status, or with a
/// gene in quotes whose rows differ, gives GSTM1 no copy number and does
/// not count it as called, whichever row comes last. The controls are
/// whole rows under the header as written, under a header in another
/// order with the cells in that order, and with the names in quotes.
#[test]
fn case29_a_gene_depth_table_is_read_by_a_whole_header_and_whole_rows() {
    let data = fx("summary");
    let gstm1 = |tag: &str, table: &str| {
        let tmp = Scratch::new(&format!("29-depth-{tag}"));
        let path = tmp.path("depth_check.tsv");
        fs::write(&path, table).unwrap();
        let (code, so, se, rows) =
            summary(&tmp, &["--pypgx-data", &data, "--depth-check", &path], None);
        assert_eq!(code, 0, "{tag}: {se}");
        let row = rows.iter().find(|r| r[0] == "GSTM1").unwrap().clone();
        let called = so
            .lines()
            .find_map(|l| l.strip_prefix("Genes called: "))
            .unwrap_or_else(|| panic!("{tag}: {so}"))
            .to_owned();
        (row, called)
    };
    let head = format!("{}\n", og_bam_header());
    let depths = "\t0.10\t0.10\t30.00\t29.90\n";
    let ok = format!("GSTM1\tok\tGSTM1 depth is fit for a copy-number call{depths}");
    let shallow = format!("GSTM1\tunreliable\tGSTM1 copy number unreliable (depth){depths}");
    let (kept, called_with) = gstm1("ok", &format!("{head}{ok}"));
    assert_eq!(
        (kept[1].as_str(), kept[3].as_str(), kept[5].as_str()),
        ("*0/*0", "WholeDel2", "called")
    );
    let (dropped, called_without) = gstm1("shallow", &format!("{head}{shallow}"));
    assert_eq!(dropped[5], "no call (depth check)");
    assert_ne!(called_with, called_without);
    let twice = head.replacen("status\t", "status\tSTATUS\t", 1);
    let swapped = head.replacen("gene\tstatus", "status\tgene", 1);
    // Every case runs, so a failure names all the cases that kept the call.
    let mut kept_call = Vec::new();
    for (tag, table) in [
        ("no-header-unreliable-ok", format!("{shallow}{ok}")),
        ("no-header-ok-unreliable", format!("{ok}{shallow}")),
        ("no-header-ok-ok", format!("{ok}{ok}")),
        (
            "no-status-column",
            format!("{}{ok}", head.replacen("status", "state", 1)),
        ),
        (
            "no-gene-column",
            format!("{}{ok}", head.replacen("gene", "name", 1)),
        ),
        (
            "no-message-column",
            format!("{}{ok}", head.replacen("message", "note", 1)),
        ),
        (
            "status-twice",
            format!("{twice}GSTM1\tok\tunreliable\tshallow{depths}"),
        ),
        (
            "status-twice-reversed",
            format!("{twice}GSTM1\tunreliable\tok\tfit{depths}"),
        ),
        (
            "gene-twice",
            format!(
                "{}GSTM1\tGSTM1\tok\tfit{depths}",
                head.replacen("gene\t", "gene\tGene \t", 1)
            ),
        ),
        ("header-order-not-the-rows", format!("{swapped}{ok}")),
        ("cut-after-status", format!("{head}GSTM1\tok\n")),
        ("cut-after-message", format!("{head}GSTM1\tok\tfit\n")),
        (
            "one-cell-more",
            format!("{head}{}\t1\n", ok.trim_end_matches('\n')),
        ),
        (
            "quoted-unreliable-ok",
            format!("{head}{}{ok}", shallow.replacen("GSTM1", "\"GSTM1\"", 1)),
        ),
        (
            "ok-quoted-unreliable",
            format!("{head}{ok}{}", shallow.replacen("GSTM1", "\"GSTM1\"", 1)),
        ),
        (
            "open-quote-unreliable-ok",
            format!("{head}{}{ok}", shallow.replacen("GSTM1", "\"GSTM1", 1)),
        ),
        (
            "ok-quoted-status-unreliable",
            format!(
                "{head}{ok}{}",
                shallow.replacen("unreliable", "\"unreliable\"", 1)
            ),
        ),
    ] {
        let (g, called) = gstm1(tag, &table);
        if g[5] != "no call (depth check)" || called != called_without {
            kept_call.push(tag);
            continue;
        }
        assert_eq!(
            g[1..5],
            [
                "Indeterminate",
                "Indeterminate (depth check)",
                "N/A (depth check)",
                "BAM"
            ],
            "{tag}: {g:?}"
        );
    }
    assert!(
        kept_call.is_empty(),
        "GSTM1 kept its call for: {kept_call:?}"
    );
    for (tag, table) in [
        ("twice", format!("{head}{ok}{ok}")),
        (
            "header-order",
            format!("{swapped}ok\tGSTM1\tGSTM1 depth is fit for a copy-number call{depths}"),
        ),
        (
            "quoted-names",
            format!(
                "{}{}",
                head.replacen("gene\tstatus", "\"Gene\"\t\" status \"", 1),
                ok.replacen("GSTM1\tok", "\"GSTM1\"\t\"ok\"", 1)
            ),
        ),
    ] {
        let (g, called) = gstm1(tag, &table);
        assert_eq!(g, kept, "{tag}");
        assert_eq!(called, called_with, "{tag}");
    }
}

/// What `og pgx outside-calls` writes when pypgx and Cyrius both give
/// `diplotype`, with a depth check that passed: the outside-call file and
/// the CYP2D6 row of the consensus.
fn cyp2d6_agreeing_on(tag: &str, diplotype: &str) -> (String, String) {
    let tmp = Scratch::new(tag);
    let (pypgx, cyrius) = (tmp.path("pypgx.tsv"), tmp.path("cyrius.tsv"));
    fs::write(
        &pypgx,
        format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
             CYP2D6\t{diplotype}\tPoor Metabolizer\tNormal\tBAM\tcalled\n"
        ),
    )
    .unwrap();
    fs::write(
        &cyrius,
        format!("Sample\tGenotype\tFilter\nS1\t{diplotype}\tPASS\n"),
    )
    .unwrap();
    let (calls, cons) = (tmp.path("calls.tsv"), tmp.path("consensus.tsv"));
    let args: Vec<String> = [
        "--calls",
        &calls,
        "--consensus",
        &cons,
        "--pypgx",
        &pypgx,
        "--cyrius",
        &cyrius,
        "--depth-check",
        &fx(DEPTH_OK.1),
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = outside_calls_cli(&args, &mut out, &mut err);
    assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
    let row = fs::read_to_string(cons)
        .unwrap()
        .lines()
        .find(|l| l.starts_with("CYP2D6\t"))
        .unwrap()
        .to_owned();
    (fs::read_to_string(calls).unwrap(), row)
}

/// A diplotype is two haplotypes. A text with three parts (`*4/*4/*4`),
/// or with a no-call in the place of an allele (`*4/N/A`, `*4/?`, a part
/// of a tandem), is no call of either caller, so the two cannot agree on
/// it and nothing is passed on. The rule is the one every reader of a
/// diplotype uses. The controls are a pair, a tandem and a duplication.
#[test]
fn case30_a_text_that_is_not_two_resolved_haplotypes_is_no_call_to_agree_on() {
    use og_steps::pgx_rules::is_call;
    let unresolved = [
        "*4/N/A",
        "N/A/*4",
        "*4/*4/*4",
        "*4/*4/",
        "*1/*2/*3/*4",
        "*4/?",
        "?/*4",
        "*4/NA",
        "*4/.",
        "*4/none",
        "*4/Unknown",
        "*4/no_call",
        "*4/No Call",
        "*4/uncalled",
        "*4/missing",
        "*4/*36+?",
        "*4/+*10",
        "*4+/*10",
        "no_call",
        "uncalled",
        "missing",
        "?",
    ];
    let mut passed = Vec::new();
    for (n, diplotype) in unresolved.iter().enumerate() {
        if is_call(diplotype) {
            passed.push(format!("{diplotype} is a call"));
        }
        let (calls, row) = cyp2d6_agreeing_on(&format!("30-unresolved-{n}"), diplotype);
        if !calls.is_empty() || !row.starts_with("CYP2D6\tindeterminate\tno\t") {
            passed.push(format!("{diplotype} was passed on: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
    for (n, diplotype) in ["*4/*4", "*1/*36x2+*10", "*1x2/*4", "*68+*4/*5"]
        .iter()
        .enumerate()
    {
        assert!(is_call(diplotype), "{diplotype}");
        let (calls, row) = cyp2d6_agreeing_on(&format!("30-control-{n}"), diplotype);
        assert_eq!(calls, format!("CYP2D6\t{diplotype}\n"), "{diplotype}");
        assert!(
            row.starts_with(&format!("CYP2D6\t{diplotype}\tyes\t")),
            "{diplotype}: {row}"
        );
    }
}

/// A quote at one end of a cell of the CYP2D6 depth check, or inside it,
/// is a damaged cell, and one damaged cell leaves the check with no status
/// to trust: `status"` beside `status` must not be a key of its own that
/// hides its `unreliable`, in either order, and neither must a damaged
/// value in a row that is no status row. The controls are whole quotes.
#[test]
fn case31_a_quote_at_one_end_of_a_depth_check_cell_hides_no_status() {
    let ok = "status\tok\n";
    let mut passed = Vec::new();
    for (tag, depth) in [
        ("close-key-first", format!("status\"\tunreliable\n{ok}")),
        ("close-key-last", format!("{ok}status\"\tunreliable\n")),
        (
            "padded-open-key-first",
            format!(" \"status\tunreliable\n{ok}"),
        ),
        (
            "padded-open-key-last",
            format!("{ok} \"status\tunreliable\n"),
        ),
        ("inner-key-first", format!("sta\"tus\tunreliable\n{ok}")),
        ("inner-key-last", format!("{ok}sta\"tus\tunreliable\n")),
        ("close-value", format!("{ok}status\tunreliable\"\n")),
        ("padded-open-value", format!("status\t \"unreliable\n{ok}")),
        ("other-row-open-value", format!("{ok}message\t\"shallow\n")),
        ("other-row-close-key", format!("{ok}message\"\tshallow\n")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("31-quote-{tag}"), &depth);
        if !calls.is_empty() || !row.starts_with("CYP2D6\tindeterminate\tno\t") {
            passed.push(format!("{tag}: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
    for (tag, depth) in [
        ("padded-quoted-key", " \"status\" \tok\n".to_owned()),
        ("quoted-message", format!("{ok}\"message\"\t\"fit\"\n")),
    ] {
        let (calls, row) = cyp2d6_with_depth(&format!("31-quote-ok-{tag}"), &depth);
        assert_eq!(calls, "CYP2D6\t*1/*2\n", "{tag}");
        assert_eq!(row, AGREED_ROW, "{tag}");
    }
}

/// A cell with a quote at one end, in any row and any column of the gene
/// depth check, and a row that names no gene, damage the whole table: such
/// a row may be a row of any gene, so GSTM1 keeps no copy number beside
/// it, whichever row comes last. Read as a gene of its own, ` "GSTM1` hid
/// its `unreliable` beside the `ok` of `GSTM1`. The control is the table
/// with whole quotes.
#[test]
fn case32_a_damaged_quote_in_the_gene_depth_table_keeps_no_copy_number() {
    let data = fx("summary");
    let gstm1 = |tag: &str, table: &str| {
        let tmp = Scratch::new(&format!("32-depth-{tag}"));
        let path = tmp.path("depth_check.tsv");
        fs::write(&path, table).unwrap();
        let (code, so, se, rows) =
            summary(&tmp, &["--pypgx-data", &data, "--depth-check", &path], None);
        assert_eq!(code, 0, "{tag}: {se}");
        let row = rows.iter().find(|r| r[0] == "GSTM1").unwrap().clone();
        let called = so
            .lines()
            .find_map(|l| l.strip_prefix("Genes called: "))
            .unwrap_or_else(|| panic!("{tag}: {so}"))
            .to_owned();
        (row, called)
    };
    let head = format!("{}\n", og_bam_header());
    let depths = "\t0.10\t0.10\t30.00\t29.90\n";
    let ok = format!("GSTM1\tok\tGSTM1 depth is fit for a copy-number call{depths}");
    let shallow = format!("GSTM1\tunreliable\tGSTM1 copy number unreliable (depth){depths}");
    let (kept, called_with) = gstm1("ok", &format!("{head}{ok}"));
    assert_eq!(
        (kept[1].as_str(), kept[3].as_str(), kept[5].as_str()),
        ("*0/*0", "WholeDel2", "called")
    );
    let (_, called_without) = gstm1("shallow", &format!("{head}{shallow}"));
    let named = |name: &str| shallow.replacen("GSTM1", name, 1);
    let mut kept_call = Vec::new();
    for (tag, table) in [
        (
            "padded-open-first",
            format!("{head}{}{ok}", named(" \"GSTM1")),
        ),
        (
            "padded-open-last",
            format!("{head}{ok}{}", named(" \"GSTM1")),
        ),
        ("close-first", format!("{head}{}{ok}", named("GSTM1\""))),
        ("close-last", format!("{head}{ok}{}", named("GSTM1\""))),
        ("inner-first", format!("{head}{}{ok}", named("GS\"TM1"))),
        ("inner-last", format!("{head}{ok}{}", named("GS\"TM1"))),
        (
            "doubled-last",
            format!("{head}{ok}{}", named("\"\"GSTM1\"\"")),
        ),
        (
            "close-status-last",
            format!(
                "{head}{ok}{}",
                shallow.replacen("unreliable", "unreliable\"", 1)
            ),
        ),
        (
            "open-message-other-gene",
            format!("{head}{ok}GSTT1\tunreliable\t\"shallow{depths}"),
        ),
        ("no-gene-last", format!("{head}{ok}{}", named(""))),
        ("no-gene-first", format!("{head}{}{ok}", named(" "))),
        (
            "open-header",
            format!("{}{ok}", head.replacen("status", "\"status", 1)),
        ),
    ] {
        let (g, called) = gstm1(tag, &table);
        if g[5] != "no call (depth check)" || called != called_without {
            kept_call.push(tag);
        }
    }
    assert!(
        kept_call.is_empty(),
        "GSTM1 kept its call for: {kept_call:?}"
    );
    let (g, called) = gstm1(
        "whole-quotes",
        &format!(
            "{head}{}",
            ok.replacen("GSTM1\tok", " \"GSTM1\" \t\"ok\"", 1)
        ),
    );
    assert_eq!(g, kept);
    assert_eq!(called, called_with);
}

/// A CYP2D6 result is a diplotype of star alleles by their grammar: `*`,
/// a number, at most two capital letters, a suballele number and a copy
/// count, two haplotypes, tandems joined by `+`. Two callers that give the
/// same other text (`*4/*?`, `*4/*Unknown`, `4/4`) agree on no call, and
/// nothing of it reaches PharmCAT's input. The controls are the forms the
/// callers and PharmCAT write.
#[test]
fn case33_two_callers_that_agree_on_a_text_that_is_no_star_diplotype_pass_nothing() {
    use og_steps::pgx_rules::{is_cyp2d6_call, is_passed_call, star_allele};
    let no_diplotype = [
        "*4/*?",
        "*?/*4",
        "*4/*Unknown",
        "*4/*unknown",
        "*4/*4+*.",
        "*4/*.",
        "*4/*4|*5",
        "*4|*5",
        "4/4",
        "*4/4",
        "*4/*",
        "*4/**4",
        "*4/*4x",
        "*4/*4x2x2",
        "*4/*4.",
        "*4/*.4",
        "*4/*4.1.2",
        "*4/*x2",
        "*4/*4ABC",
        "*4/*4a",
        "*4/*-4",
        "*4/* 4",
        "*4/*4 or *5",
        "*4/(*4)",
        "*4/[*4]",
        "*4/*N",
        "*4/*4≥3",
    ];
    let mut passed = Vec::new();
    for (n, diplotype) in no_diplotype.iter().enumerate() {
        if is_cyp2d6_call(diplotype) || is_passed_call("cyp2d6", diplotype) {
            passed.push(format!("{diplotype} is a CYP2D6 call"));
        }
        let (calls, row) = cyp2d6_agreeing_on(&format!("33-no-star-{n}"), diplotype);
        if !calls.is_empty()
            || !row.starts_with("CYP2D6\tindeterminate\tno\tno caller made a call\t")
        {
            passed.push(format!("{diplotype} was passed on: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
    for allele in ["*?", "*", "4", "*4|*5", "*Unknown", "*.", "* 4", "*4 "] {
        assert!(!star_allele(allele), "{allele}");
    }
    // The spaces around a haplotype are not read, and are not passed on.
    assert!(is_cyp2d6_call(" *4 / *4 "));
    let (calls, row) = cyp2d6_agreeing_on("33-spaces", "*36 + *10 / *4");
    assert_eq!(calls, "CYP2D6\t*36+*10/*4\n", "{row}");
    for (n, diplotype) in [
        "*4/*4",
        "*4A/*10B",
        "*1.001/*4.013",
        "*1x≥3/*4",
        "*1x>=3/*4",
        "*2xN/*4",
        "*2x2/*4",
        "*36+*10/*68+*4",
        "*1/*36x2+*10",
        "*139/*5",
    ]
    .iter()
    .enumerate()
    {
        assert!(is_cyp2d6_call(diplotype), "{diplotype}");
        assert!(is_passed_call("CYP2D6", diplotype), "{diplotype}");
        let (calls, row) = cyp2d6_agreeing_on(&format!("33-star-{n}"), diplotype);
        assert_eq!(calls, format!("CYP2D6\t{diplotype}\n"), "{diplotype}");
        assert!(
            row.starts_with(&format!("CYP2D6\t{diplotype}\tyes\t")),
            "{diplotype}: {row}"
        );
    }
}

/// An HLA result is two allele names of two fields or more, each field a
/// number. A text in the place of an allele in T1K's file (`HLA-A*?`,
/// `HLA-A*Unknown`, a name of one field) is no name, so the gene is held
/// back, with one caller and with two that agree on the text, and nothing
/// of it reaches PharmCAT's input. The controls are names of two fields,
/// with more fields and with an expression suffix.
#[test]
fn case34_an_hla_allele_that_is_no_allele_name_is_not_passed_on() {
    use og_steps::pgx_rules::{hla_allele, is_passed_call};
    let hla_a = |tag: &str, first: &str, second: &str, optitype: Option<[&str; 2]>| {
        let tmp = Scratch::new(&format!("34-hla-{tag}"));
        let (t1k, calls, cons) = (
            tmp.path("t1k.tsv"),
            tmp.path("calls.tsv"),
            tmp.path("consensus.tsv"),
        );
        fs::write(
            &t1k,
            format!("HLA-A\t2\t{first}\t50.0\t60\t{second}\t50.0\t60\n"),
        )
        .unwrap();
        let mut args: Vec<String> = ["--calls", &calls, "--consensus", &cons, "--hla", &t1k]
            .map(str::to_owned)
            .to_vec();
        if let Some([a1, a2]) = optitype {
            let path = tmp.path("optitype.tsv");
            fs::write(
                &path,
                format!(
                    "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n0\t{a1}\t{a2}\tB*07:02\tB*44:02\tC*07:02\tC*05:01\t100\t90.0\n"
                ),
            )
            .unwrap();
            args.extend(["--optitype".to_owned(), path]);
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = outside_calls_cli(&args, &mut out, &mut err);
        assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
        let row = fs::read_to_string(cons)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("HLA-A\t"))
            .unwrap()
            .to_owned();
        (fs::read_to_string(calls).unwrap(), row)
    };
    let mut passed = Vec::new();
    for (tag, first, second, optitype) in [
        ("mark", "HLA-A*?", "HLA-A*08:01:01", None),
        ("mark-last", "HLA-A*08:01:01", "HLA-A*?", None),
        (
            "mark-two-callers",
            "HLA-A*?",
            "HLA-A*08:01:01",
            Some(["A*?", "A*08:01"]),
        ),
        ("word", "HLA-A*Unknown", "HLA-A*08:01:01", None),
        (
            "word-two-callers",
            "HLA-A*Unknown",
            "HLA-A*08:01:01",
            Some(["A*Unknown", "A*08:01"]),
        ),
        ("one-field", "HLA-A*02", "HLA-A*08:01:01", None),
        ("letters", "HLA-A*AB:CD", "HLA-A*08:01:01", None),
        ("bare", "HLA-A", "HLA-A*08:01:01", None),
    ] {
        let (calls, row) = hla_a(tag, first, second, optitype);
        if !calls.is_empty() || !row.starts_with("HLA-A\tindeterminate\tno\t") {
            passed.push(format!("{tag}: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
    for result in [
        "*?/*08:01",
        "*08:01/*?",
        "*02/*08:01",
        "4/4",
        "*08:01",
        "*08:01/*08:01/*08:01",
    ] {
        assert!(!is_passed_call("HLA-A", result), "{result}");
        assert!(!is_passed_call("b", result), "{result}");
    }
    for allele in [
        "*?", "*02", "*2:1", "02:01", "*02:01X", "*02:01:", "*02::01", "*02:01 ",
    ] {
        assert!(!hla_allele(allele), "{allele}");
    }
    for allele in [
        "*02:01",
        "*57:01",
        "*02:53N",
        "*02:01:01:01",
        "*15:02:01",
        "*02:101",
    ] {
        assert!(hla_allele(allele), "{allele}");
    }
    for (tag, first, second, optitype, want) in [
        (
            "two-fields",
            "HLA-A*02:01:01",
            "HLA-A*08:01:01",
            None,
            "*02:01/*08:01",
        ),
        (
            "two-callers",
            "HLA-A*02:01:01",
            "HLA-A*08:01:01",
            Some(["A*02:01", "A*08:01"]),
            "*02:01/*08:01",
        ),
        (
            "suffix",
            "HLA-A*02:53:01N",
            "HLA-A*08:01:01",
            None,
            "*02:53/*08:01",
        ),
    ] {
        let (calls, row) = hla_a(tag, first, second, optitype);
        assert_eq!(calls, format!("HLA-A\t{want}\n"), "{tag}: {row}");
        assert!(
            row.starts_with(&format!("HLA-A\t{want}\tyes\t")),
            "{tag}: {row}"
        );
    }
}

/// A copy count of a star allele is a whole number of 1 or more, written
/// without a zero in front. An allele with no copy (`*4x0`) is not there,
/// so a diplotype with one is no CYP2D6 call: two callers that agree on it
/// pass nothing on. The controls are counts of 1 and more.
#[test]
fn case35_a_copy_count_of_a_star_allele_is_one_or_more() {
    use og_steps::pgx_rules::{is_cyp2d6_call, is_passed_call, star_allele};
    let mut passed = Vec::new();
    for (n, diplotype) in [
        "*4/*4x0",
        "*4x0/*4",
        "*4/*4x00",
        "*4/*4x02",
        "*4/*4x≥0",
        "*4/*4x>=0",
        "*1/*36x0+*10",
    ]
    .iter()
    .enumerate()
    {
        if is_cyp2d6_call(diplotype) || is_passed_call("CYP2D6", diplotype) {
            passed.push(format!("{diplotype} is a CYP2D6 call"));
        }
        let (calls, row) = cyp2d6_agreeing_on(&format!("35-zero-{n}"), diplotype);
        if !calls.is_empty()
            || !row.starts_with("CYP2D6\tindeterminate\tno\tno caller made a call\t")
        {
            passed.push(format!("{diplotype} was passed on: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
    for allele in ["*4x0", "*4x00", "*4x01", "*4x≥0", "*4x>=0"] {
        assert!(!star_allele(allele), "{allele}");
    }
    for allele in [
        "*4x1", "*4x2", "*4x10", "*4x≥1", "*4x>=3", "*4xN", "*10", "*100",
    ] {
        assert!(star_allele(allele), "{allele}");
    }
}

/// Step 32 asks CYP2D6's own rule before it writes `called`: a text of
/// pypgx that is no diplotype of star alleles is `no call` in its
/// summary, so no later reader meets it as a call. The controls are calls
/// step 32 does write `called` for.
#[test]
fn case36_step_32_calls_cyp2d6_only_with_a_diplotype_of_star_alleles() {
    let status = og_steps::pypgx_summary::SUMMARY_HEADER
        .iter()
        .position(|name| *name == "Status")
        .unwrap();
    let mut called = Vec::new();
    for (n, genotype) in ["*4/*?", "*4/*Unknown", "*4/*4|*5", "4/4", "*4/*4x0"]
        .iter()
        .enumerate()
    {
        let tmp = Scratch::new(&format!("36-step32-{n}"));
        let row = cyp2d6_summary(&tmp, genotype, &[]);
        if row[status] != "no call" {
            called.push(format!("{genotype}: {}", row[status]));
        }
    }
    assert!(called.is_empty(), "{called:#?}");
    for (n, genotype) in ["*1/*1", "*1/*5", "*1x2/*1"].iter().enumerate() {
        let tmp = Scratch::new(&format!("36-step32-star-{n}"));
        assert_eq!(
            cyp2d6_summary(&tmp, genotype, &[])[status],
            "called",
            "{genotype}"
        );
    }
}

/// Every candidate of each of T1K's alleles is read whole before a tie is
/// cut to one name or a name to two fields. A candidate that is no allele
/// name of the row's gene leaves the gene with no result: a third field
/// that is no number (`HLA-B*57:01:xx`), a tie with a text that is none
/// (`HLA-B*07:01:01,HLA-B*?`, in either order), a field of one digit, an
/// empty field, a suffix that is not at the end, and an allele of another
/// gene. The controls are whole names, a tie of two names PharmCAT acts
/// on neither of, and a suffix at the end of the last field.
#[test]
fn case37_every_hla_candidate_is_read_whole_before_one_is_cut_or_chosen() {
    use og_steps::pgx_rules::NO_HLA_ALLELE_NAME;
    let hla_b = |tag: &str, first: &str, second: &str, optitype: Option<[&str; 2]>| {
        let tmp = Scratch::new(&format!("37-hla-{tag}"));
        let (t1k, calls, cons) = (
            tmp.path("t1k.tsv"),
            tmp.path("calls.tsv"),
            tmp.path("consensus.tsv"),
        );
        fs::write(
            &t1k,
            format!("HLA-B\t2\t{first}\t50.0\t60\t{second}\t50.0\t60\n"),
        )
        .unwrap();
        let mut args: Vec<String> = ["--calls", &calls, "--consensus", &cons, "--hla", &t1k]
            .map(str::to_owned)
            .to_vec();
        if let Some([b1, b2]) = optitype {
            let path = tmp.path("optitype.tsv");
            fs::write(
                &path,
                format!(
                    "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n0\tA*01:01\tA*02:01\t{b1}\t{b2}\tC*07:02\tC*05:01\t100\t90.0\n"
                ),
            )
            .unwrap();
            args.extend(["--optitype".to_owned(), path]);
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = outside_calls_cli(&args, &mut out, &mut err);
        assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
        let row = fs::read_to_string(cons)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("HLA-B\t"))
            .unwrap()
            .to_owned();
        (fs::read_to_string(calls).unwrap(), row)
    };
    for (tag, first, second, want) in [
        ("whole", "HLA-B*57:01:01", "HLA-B*08:01:01", "*57:01/*08:01"),
        (
            "tie",
            "HLA-B*07:02:01,HLA-B*07:05:01",
            "HLA-B*08:01:01",
            "*07:02/*08:01",
        ),
        (
            "suffix",
            "HLA-B*07:02:01N",
            "HLA-B*08:01:01",
            "*07:02/*08:01",
        ),
    ] {
        let (_, row) = hla_b(tag, first, second, None);
        assert!(
            row.starts_with(&format!("HLA-B\t{want}\tyes\t")),
            "{tag}: {row}"
        );
    }
    let mut passed = Vec::new();
    for (tag, first, second, optitype) in [
        ("third-field", "HLA-B*57:01:xx", "HLA-B*08:01:01", None),
        (
            "third-field-two-callers",
            "HLA-B*57:01:xx",
            "HLA-B*08:01:01",
            Some(["B*57:01", "B*08:01"]),
        ),
        (
            "tie-mark-last",
            "HLA-B*07:01:01,HLA-B*?",
            "HLA-B*08:01:01",
            None,
        ),
        (
            "tie-mark-first",
            "HLA-B*?,HLA-B*07:01:01",
            "HLA-B*08:01:01",
            None,
        ),
        (
            "tie-mark-second-allele",
            "HLA-B*08:01:01",
            "HLA-B*07:01:01,HLA-B*?",
            None,
        ),
        ("one-digit", "HLA-B*57:1", "HLA-B*08:01:01", None),
        ("empty-field", "HLA-B*57:01:", "HLA-B*08:01:01", None),
        ("inner-suffix", "HLA-B*07:02N:01", "HLA-B*08:01:01", None),
        ("other-gene", "HLA-C*07:01:01", "HLA-B*08:01:01", None),
        (
            "second-caller-third-field",
            "HLA-B*07:02:01",
            "HLA-B*08:01:01",
            Some(["B*07:02:xx", "B*08:01"]),
        ),
    ] {
        let (calls, row) = hla_b(tag, first, second, optitype);
        if !row.starts_with("HLA-B\tindeterminate\tno\t") || calls.contains("HLA-B") {
            passed.push(format!("{tag}: {row}"));
        } else if optitype.is_none() && !row.contains(NO_HLA_ALLELE_NAME) {
            passed.push(format!("{tag}: another reason: {row}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
}

/// A candidate of T1K's allele field that is empty is a candidate that
/// cannot be read: a comma at the end or at the start, two commas, and a
/// bare `HLA-` leave the gene with no result, by the same rule as a text
/// that is no allele name. OptiType gives one allele in a cell: a cell
/// with several is none, and its first one must not be taken as the
/// call. The controls are the same alleles written whole.
#[test]
fn case38_an_empty_hla_candidate_and_an_optitype_cell_of_several_alleles_pass_nothing() {
    use og_steps::pgx_rules::NO_HLA_ALLELE_NAME;
    let hla_b = |tag: &str, first: &str, second: &str, optitype: Option<[&str; 2]>| {
        let tmp = Scratch::new(&format!("38-hla-{tag}"));
        let (t1k, calls, cons, conc) = (
            tmp.path("t1k.tsv"),
            tmp.path("calls.tsv"),
            tmp.path("consensus.tsv"),
            tmp.path("concordance.tsv"),
        );
        fs::write(
            &t1k,
            format!("HLA-B\t2\t{first}\t50.0\t60\t{second}\t50.0\t60\n"),
        )
        .unwrap();
        let mut args: Vec<String> = ["--calls", &calls, "--consensus", &cons, "--hla", &t1k]
            .map(str::to_owned)
            .to_vec();
        let mut agree = String::new();
        if let Some([b1, b2]) = optitype {
            let path = tmp.path("optitype.tsv");
            fs::write(
                &path,
                format!(
                    "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n0\tA*01:01\tA*02:01\t{b1}\t{b2}\tC*07:02\tC*05:01\t100\t90.0\n"
                ),
            )
            .unwrap();
            og_steps::pgx_rules::hla_concordance(&t1k, &path, &conc).unwrap();
            agree = fs::read_to_string(&conc)
                .unwrap()
                .lines()
                .find(|l| l.starts_with("HLA-B\t"))
                .unwrap_or_default()
                .to_owned();
            args.extend(["--optitype".to_owned(), path]);
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = outside_calls_cli(&args, &mut out, &mut err);
        assert_eq!(code, 0, "{tag}: {}", String::from_utf8_lossy(&err));
        let row = fs::read_to_string(cons)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("HLA-B\t"))
            .unwrap()
            .to_owned();
        (fs::read_to_string(calls).unwrap(), row, agree)
    };
    let other = "HLA-B*08:01:01";
    let (_, row, _) = hla_b("whole", "HLA-B*57:01:01", other, None);
    assert!(row.starts_with("HLA-B\t*57:01/*08:01\tyes\t"), "{row}");
    let (_, row, agree) = hla_b(
        "whole-two-callers",
        "HLA-B*57:01:01",
        other,
        Some(["B*57:01:01", "B*08:01"]),
    );
    assert!(row.starts_with("HLA-B\t*57:01/*08:01\tyes\t"), "{row}");
    assert!(agree.contains("\tyes"), "{agree}");
    let mut passed = Vec::new();
    for (tag, first, second) in [
        ("comma-last", "HLA-B*57:01:01,", other),
        ("comma-first", ",HLA-B*57:01:01", other),
        ("two-commas", "HLA-B*57:01:01,,HLA-B*57:01:02", other),
        ("bare-prefix", "HLA-B*57:01:01,HLA-", other),
        ("comma-last-second-allele", other, "HLA-B*57:01:01,"),
    ] {
        let (calls, row, _) = hla_b(tag, first, second, None);
        if !row.starts_with("HLA-B\tindeterminate\tno\t")
            || !row.contains(NO_HLA_ALLELE_NAME)
            || calls.contains("HLA-B")
        {
            passed.push(format!("{tag}: {row}"));
        }
    }
    for (tag, cells) in [
        ("cell-of-two", ["B*57:01:01,B*15:02", "B*08:01"]),
        ("cell-of-two-last", ["B*57:01", "B*08:01:01,B*15:02"]),
        ("cell-comma-last", ["B*57:01,", "B*08:01"]),
    ] {
        let (calls, row, agree) = hla_b(tag, "HLA-B*57:01:01", other, Some(cells));
        if !row.starts_with("HLA-B\tindeterminate\tno\t") || calls.contains("HLA-B") {
            passed.push(format!("{tag}: {row}"));
        }
        if agree.contains("\tyes") {
            passed.push(format!("{tag}: the callers agree: {agree}"));
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
}

/// Step 32's table rows (header left out) for VCF genes whose pypgx
/// results give `(gene, genotype, phenotype)`, with the archived allele and
/// gene tables and a VCF with no records.
fn step32_rows(tmp: &Scratch, calls: &[(&str, &str, &str)]) -> Vec<Vec<String>> {
    let vcf = tmp.0.join("empty.vcf.gz");
    write_indexed_vcf(
        &vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=chr13,length=114364328>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    let outbase = tmp.0.join("out");
    for (gene, genotype, phenotype) in calls {
        results_zip(
            &outbase.join(format!("{gene}/results.zip")),
            genotype,
            phenotype,
            "Normal",
        );
    }
    let out = tmp.path("step32.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: calls.iter().map(|c| c.0.to_owned()).collect(),
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(fixtures().join("summary").display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    fs::read_to_string(out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

#[test]
fn step32_marks_legacy_labels_and_holds_the_retired_nudt15_star2() {
    let tmp = Scratch::new("step32-legacy");
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::write(
        data.join("gene-table.csv"),
        "Gene,Target,Control,Paralog,Variants,SV,PhenotypeMethod\n\
         CYP2B6,TRUE,FALSE,CYP2B7,TRUE,TRUE,Diplotype\n\
         CYP2C9,TRUE,FALSE,N/A,TRUE,FALSE,Score\n\
         CYP2C19,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         CYP2D6,TRUE,FALSE,CYP2D7,TRUE,TRUE,Score\n\
         CYP3A5,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         DPYD,TRUE,FALSE,N/A,TRUE,FALSE,Score\n\
         G6PD,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         NUDT15,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         SLCO1B1,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         TPMT,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         UGT1A1,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         VKORC1,TRUE,FALSE,N/A,TRUE,FALSE,None\n",
    )
    .unwrap();
    let alleles = "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n\
        CYP2B6,*6,N/A,Decreased Function,N/A,N/A,19-41006936-G-T,N/A,FALSE\n\
        CYP2B6,*35,N/A,Unknown Function,N/A,N/A,19-41009358-A-G,N/A,FALSE\n\
        SLCO1B1,*5,N/A,No Function,N/A,N/A,12-21178615-T-C,N/A,FALSE\n\
        SLCO1B1,*41,N/A,Unknown Function,N/A,N/A,12-21176804-A-G,N/A,FALSE\n\
        CYP2C9,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        CYP2C9,*3,N/A,No Function,N/A,N/A,10-94981296-A-C,N/A,FALSE\n\
        NUDT15,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        NUDT15,*2,N/A,No Function,N/A,N/A,13-48037782-C-T,N/A,FALSE\n";
    fs::write(data.join("allele-table.csv"), alleles).unwrap();
    let vcf = tmp.0.join("verified.vcf.gz");
    write_indexed_vcf(
        &vcf,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr10,length=133797422>\n\
         ##contig=<ID=chr12,length=133275309>\n\
         ##contig=<ID=chr13,length=114364328>\n\
         ##contig=<ID=chr19,length=58617616>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr10\t94981296\t.\tA\tC\t50\tPASS\t.\tGT:GQ:AD\t0/1:50:20,20\n\
         chr12\t21176804\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD\t0|1:50:20,20\n\
         chr12\t21178615\t.\tT\tC\t50\tPASS\t.\tGT:GQ:AD\t1|0:50:20,20\n\
         chr19\t41006936\t.\tG\tT\t50\tPASS\t.\tGT:GQ:AD\t1|0:50:20,20\n\
         chr19\t41009358\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD\t0|1:50:20,20\n",
    );
    let outbase = tmp.0.join("out");
    for (gene, genotype, phenotype) in [
        ("CYP2B6", "*6/*35", "Poor Metabolizer"),
        ("SLCO1B1", "*5/*41", "Possible Decreased Function"),
        ("CYP2C9", "*1/*3", "Intermediate Metabolizer"),
        ("NUDT15", "*1/*2", "Intermediate Metabolizer"),
    ] {
        results_zip(
            &outbase.join(format!("{gene}/results.zip")),
            genotype,
            phenotype,
            "Normal",
        );
    }
    let out = tmp.path("step32.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec![
            "CYP2B6".to_owned(),
            "SLCO1B1".to_owned(),
            "CYP2C9".to_owned(),
            "NUDT15".to_owned(),
        ],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let rows: Vec<Vec<String>> = fs::read_to_string(out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect();
    let phenotype = |gene: &str| {
        let row = rows
            .iter()
            .find(|r| r[0] == gene)
            .unwrap_or_else(|| panic!("{gene}: {rows:?}"));
        (row[1].clone(), row[2].clone())
    };
    // Verified calls keep legacy label marks for CYP2B6 and SLCO1B1.
    assert_eq!(
        phenotype("CYP2B6"),
        (
            "*6/*35".to_owned(),
            "Poor Metabolizer (legacy pypgx 0.26.0 label)".to_owned()
        )
    );
    assert_eq!(
        phenotype("SLCO1B1").1,
        "Possible Decreased Function (legacy pypgx 0.26.0 label)"
    );
    // Without VCF evidence, CYP2B6 is held (no legacy label appended).
    let unverified = step32_rows(
        &Scratch::new("step32-legacy-unverified"),
        &[("CYP2B6", "*6/*35", "Poor Metabolizer")],
    );
    assert_eq!(unverified[0][2], og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD);
    // No diplotype, so no allele whose function CPIC could have changed.
    let none = step32_rows(
        &Scratch::new("step32-legacy-none"),
        &[("CYP2B6", "Indeterminate", "Indeterminate")],
    );
    assert_eq!(none[0][1..3], ["Indeterminate", "Indeterminate"]);
    // Another verified gene keeps pypgx's label as it is.
    assert_eq!(phenotype("CYP2C9").1, "Intermediate Metabolizer");
    // NUDT15 *2 is retired: no phenotype from the snapshot's legacy rows.
    assert_eq!(
        phenotype("NUDT15"),
        (
            "*1/*2".to_owned(),
            "Indeterminate (NUDT15 *2 is a retired allele name; CPIC gives it no current phenotype)"
                .to_owned()
        )
    );
}

/// Malformed GT tokens (e.g. `+1/+1`) at CYP2C19 rs4244285 must never be
/// dropped into verified zero or NotRead: both standalone marker and summary
/// return Unresolved with blank Core_dosage, alone and beside 0/0 in either
/// order, while a clean 0/0 control stays verified Dosage(0).
#[test]
fn cyp2c19_malformed_gt_returns_unresolved_and_blank_core_dosage() {
    use og_steps::pypgx_summary::{Cyp2c19Marker, cyp2c19_vcf_marker};
    let d = Scratch::new("cyp2c19-malformed-gt");
    let zero = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/0:50\n";
    let bad = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t+1/+1:50\n";

    // Clean zero control
    let vcf_clean = d.0.join("clean.vcf.gz");
    write_indexed_vcf(&vcf_clean, &format!("{CYP2C19_VCF_HEADER}{zero}"));
    assert_eq!(
        cyp2c19_vcf_marker(&vcf_clean.display().to_string(), 20).unwrap(),
        Cyp2c19Marker::Dosage(0)
    );
    let clean_row = cyp2c19_summary(
        &d,
        &vcf_clean.to_string_lossy(),
        fx("summary"),
        Some("*17/*17"),
    );
    assert_eq!(clean_row[11], "0", "{clean_row:?}");
    assert_eq!(clean_row[1], "*17/*17", "{clean_row:?}");

    let bad_low_gq = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t+1/+1:12\n";
    let bad_lowqual = "chr10\t94781859\t.\tG\tA\t50\tLowQual\t.\tGT:GQ\t+1/+1:50\n";
    let bad_ft = "chr10\t94781859\t.\tG\tA\t50\tPASS\t.\tGT:GQ:FT\t+1/+1:50:LowGQ\n";

    // Malformed alone (passing, low GQ, LowQual, failed FT), 0/0 then +1/+1,
    // and +1/+1 then 0/0 -> all Unresolved + blank Core_dosage + review phenotype.
    for (tag, body) in [
        ("bad-alone", bad.to_owned()),
        ("bad-low-gq", bad_low_gq.to_owned()),
        ("bad-lowqual", bad_lowqual.to_owned()),
        ("bad-failed-ft", bad_ft.to_owned()),
        ("zero-then-bad", format!("{zero}{bad}")),
        ("bad-then-zero", format!("{bad}{zero}")),
    ] {
        let vcf = d.0.join(format!("{tag}.vcf.gz"));
        write_indexed_vcf(&vcf, &format!("{CYP2C19_VCF_HEADER}{body}"));
        assert_eq!(
            cyp2c19_vcf_marker(&vcf.display().to_string(), 20).unwrap(),
            Cyp2c19Marker::Unresolved,
            "{tag}: standalone marker"
        );
        let row = cyp2c19_summary(&d, &vcf.to_string_lossy(), fx("summary"), Some("*17/*17"));
        assert_eq!(row[11], "", "{tag}: Core_dosage must stay blank: {row:?}");
        assert_eq!(row[1], "Indeterminate", "{tag}: {row:?}");
        assert!(
            row[2].contains("rs4244285-A needs diplotype review"),
            "{tag}: {row:?}"
        );
    }
}

/// Duplicate evidence FORMAT keys (`GT:GT`, `FT:FT`, `GQ:GQ`, `PS:PS`) cannot
/// supply positive proof for CYP2D6 or hide a called ALT at an unused defining
/// site, in either field order, while a clean single-GT record and a genuinely
/// missing unused defining site still receive `CYP2D6_GT_VERIFIED`.
#[test]
fn duplicate_format_keys_cannot_supply_positive_proof_or_hide_unexplained_alt() {
    const VERIFIED: &str = og_steps::pgx_rules::CYP2D6_GT_VERIFIED;
    const HELD: &str = "Indeterminate (CYP2D6 variant evidence)";
    let alleles = concat!(
        "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n",
        "CYP2D6,*1,1.0,Normal Function,N/A,N/A,N/A,N/A,FALSE\n",
        "CYP2D6,*4,0.0,No Function,N/A,N/A,22-42128945-C-T,N/A,FALSE\n",
        "CYP2D6,*10,0.25,Decreased Function,N/A,N/A,22-42130692-G-A,N/A,FALSE\n",
    );
    let run_cyp2d6 = |tag: &str, body: &str| {
        let tmp = Scratch::new(tag);
        let data = tmp.0.join("pypgx-data");
        fs::create_dir_all(&data).unwrap();
        fs::copy(
            fixtures().join("summary/gene-table.csv"),
            data.join("gene-table.csv"),
        )
        .unwrap();
        fs::write(data.join("allele-table.csv"), alleles).unwrap();
        let vcf = tmp.0.join("cyp2d6.vcf.gz");
        write_indexed_vcf(
            &vcf,
            &format!(
                "##fileformat=VCFv4.2\n##contig=<ID=chr22,length=50818468>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{body}"
            ),
        );
        let outbase = tmp.0.join("out");
        results_zip(
            &outbase.join("CYP2D6/results.zip"),
            "*4/*4",
            "Indeterminate",
            "Normal",
        );
        let out = tmp.path("cyp2d6.tsv");
        let args = og_steps::pypgx_summary::Args {
            outbase: outbase.display().to_string(),
            bam_genes: vec!["CYP2D6".to_owned()],
            vcf_genes: Vec::new(),
            vcf: vcf.display().to_string(),
            out: out.clone(),
            not_callable: Vec::new(),
            depth_check: None,
            gq_floor: 20,
            pypgx_data: Some(data.display().to_string()),
            long_read: false,
        };
        og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
        fs::read_to_string(out)
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };

    // Clean single-GT control (unused *10 site genuinely missing -> allowed)
    let clean = run_cyp2d6(
        "dup-fmt-clean",
        "chr22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:50\n",
    );
    assert_eq!(
        (clean[2].as_str(), clean[9].as_str(), clean[10].as_str()),
        ("Poor Metabolizer", "PASS", VERIFIED),
        "{clean:?}"
    );

    // Duplicate GT, FT, GQ, and PS on the defining site in both orders -> held
    for (tag, fmt_col, sample_col) in [
        ("dup-gt-11-00", "GT:GT:GQ", "1/1:0/0:50"),
        ("dup-gt-00-11", "GT:GT:GQ", "0/0:1/1:50"),
        ("dup-ft-pass-fail", "FT:FT:GT:GQ", "PASS:LowGQ:1/1:50"),
        ("dup-ft-fail-pass", "FT:FT:GT:GQ", "LowGQ:PASS:1/1:50"),
        ("dup-gq-50-10", "GQ:GQ:GT", "50:10:1/1"),
        ("dup-gq-10-50", "GQ:GQ:GT", "10:50:1/1"),
        ("dup-ps-100-200", "GT:GQ:PS:PS", "1/1:50:100:200"),
        ("dup-ps-200-100", "GT:GQ:PS:PS", "1/1:50:200:100"),
        ("dup-ad-0-40-40-0", "GT:GQ:AD:AD", "1/1:50:0,40:40,0"),
    ] {
        let row = run_cyp2d6(
            tag,
            &format!("chr22\t42128945\t.\tC\tT\t50\tPASS\t.\t{fmt_col}\t{sample_col}\n"),
        );
        assert_eq!(row[2], HELD, "{tag}: must hold: {row:?}");
        assert_ne!(row[10], VERIFIED, "{tag}: must not verify: {row:?}");
    }

    // Duplicate GT on unused defining site (*10) hiding 0/1 behind 0/0 in both orders -> held
    for (tag, sample_col) in [
        ("dup-unused-00-01", "0/0:0/1:50"),
        ("dup-unused-01-00", "0/1:0/0:50"),
    ] {
        let row = run_cyp2d6(
            tag,
            &format!(
                "chr22\t42128945\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:50\n\
                 chr22\t42130692\t.\tG\tA\t50\tPASS\t.\tGT:GT:GQ\t{sample_col}\n"
            ),
        );
        assert_eq!(row[2], HELD, "{tag}: must hold: {row:?}");
        assert_ne!(row[10], VERIFIED, "{tag}: must not verify: {row:?}");
    }
}

/// Helper for nine-gene verification tests: runs step 32 summary with custom
/// pinned allele table, VCF text, source ("BAM" or "VCF"), gene, diplotype, phenotype, CNV.
#[allow(clippy::too_many_arguments)]
fn run_nine_gene_case(
    tag: &str,
    alleles_csv: &str,
    vcf_body: &str,
    extra_sample_header: &str,
    gene: &str,
    source_bam: bool,
    diplotype: &str,
    archive_pheno: &str,
    cnv: &str,
) -> Vec<String> {
    let tmp = Scratch::new(tag);
    let data = tmp.0.join("pypgx-data");
    fs::create_dir_all(&data).unwrap();
    fs::write(
        data.join("gene-table.csv"),
        "Gene,Target,Control,Paralog,Variants,SV,PhenotypeMethod\n\
         CYP2B6,TRUE,FALSE,CYP2B7,TRUE,TRUE,Diplotype\n\
         CYP2C9,TRUE,FALSE,N/A,TRUE,FALSE,Score\n\
         CYP2C19,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         CYP2D6,TRUE,FALSE,CYP2D7,TRUE,TRUE,Score\n\
         CYP3A5,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         DPYD,TRUE,FALSE,N/A,TRUE,FALSE,Score\n\
         G6PD,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         NUDT15,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         SLCO1B1,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         TPMT,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         UGT1A1,TRUE,FALSE,N/A,TRUE,FALSE,Diplotype\n\
         VKORC1,TRUE,FALSE,N/A,TRUE,FALSE,None\n",
    )
    .unwrap();
    fs::write(data.join("allele-table.csv"), alleles_csv).unwrap();
    let vcf_text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##contig=<ID=chr10,length=133797422>\n\
         ##contig=<ID=chr19,length=58617616>\n\
         ##contig=<ID=chrX,length=156040895>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{extra_sample_header}\n\
         {vcf_body}"
    );
    let vcf = tmp.0.join("in.vcf.gz");
    write_indexed_vcf(&vcf, &vcf_text);
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join(format!("{gene}/results.zip")),
        diplotype,
        archive_pheno,
        cnv,
    );
    let out = tmp.path("out.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: if source_bam {
            vec![gene.to_owned()]
        } else {
            Vec::new()
        },
        vcf_genes: if source_bam {
            Vec::new()
        } else {
            vec![gene.to_owned()]
        },
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(data.display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    fs::read_to_string(out)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect()
}

/// DPYD `c.1905+1G>A (*2A)` is looked up whole before `+` splitting, and both
/// heterozygote (`*2A/Reference`: 0/1 passes, 1/1 holds) and homozygote
/// (`*2A/*2A`: 1/1 passes, 0/1 holds) dosage controls are verified.
#[test]
fn dpyd_whole_haplotype_lookup_and_both_dosage_directions() {
    const HOLD: &str = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
    let alleles = "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n\
        DPYD,Reference,1,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        DPYD,c.1905+1G>A (*2A),0,No Function,1-97915614-C-T,N/A,1-97450058-C-T,N/A,FALSE\n";
    let het_dip = "c.1905+1G>A (*2A)/Reference";
    let hom_dip = "c.1905+1G>A (*2A)/c.1905+1G>A (*2A)";
    let rec = |gt: &str| format!("chr1\t97450058\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t{gt}:50:20,20\n");

    let het_ok = run_nine_gene_case(
        "dpyd-het-ok",
        alleles,
        &rec("0/1"),
        "",
        "DPYD",
        false,
        het_dip,
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(het_ok[2], "Intermediate Metabolizer", "{het_ok:?}");
    assert_eq!(het_ok[5], "called");
    assert_eq!(het_ok[6], "1/1 in the VCF");

    let het_bad = run_nine_gene_case(
        "dpyd-het-1-1",
        alleles,
        &rec("1/1"),
        "",
        "DPYD",
        false,
        het_dip,
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(het_bad[2], HOLD, "{het_bad:?}");
    assert_eq!(het_bad[5], "called");

    let hom_ok = run_nine_gene_case(
        "dpyd-hom-ok",
        alleles,
        &rec("1/1"),
        "",
        "DPYD",
        false,
        hom_dip,
        "Poor Metabolizer",
        "N/A",
    );
    assert_eq!(hom_ok[2], "Poor Metabolizer", "{hom_ok:?}");

    let hom_bad = run_nine_gene_case(
        "dpyd-hom-0-1",
        alleles,
        &rec("0/1"),
        "",
        "DPYD",
        false,
        hom_dip,
        "Poor Metabolizer",
        "N/A",
    );
    assert_eq!(hom_bad[2], HOLD, "{hom_bad:?}");
}

/// G6PD ploidy is handled before the generic structural branch: Female and
/// AssumeNormal use diploid dosage, Male accepts `<allele>/MALE` and
/// `MALE/<allele>` with haploid `1` or single-X `1/1` while holding `0/1`
/// and conflicting sex markers.
#[test]
fn g6pd_female_and_male_ploidy_rules_and_sex_marker_conflicts() {
    const HOLD: &str = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
    let alleles = "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n\
        G6PD,B (reference),N/A,Class IV (Normal),N/A,N/A,N/A,N/A,FALSE\n\
        G6PD,MALE,N/A,Sex Chromosome,N/A,N/A,N/A,N/A,TRUE\n\
        G6PD,A,N/A,Class IV (Normal),X-153763492-T-C,N/A,X-154535277-T-C,N/A,FALSE\n";
    let rec = |gt: &str| format!("chrX\t154535277\t.\tT\tC\t50\tPASS\t.\tGT:GQ:AD\t{gt}:50:0,30\n");

    for cnv in ["Female", "AssumeNormal"] {
        let pass = run_nine_gene_case(
            &format!("g6pd-{cnv}-ok"),
            alleles,
            &rec("1/1"),
            "",
            "G6PD",
            true,
            "A/A",
            "Normal",
            cnv,
        );
        assert_eq!(pass[2], "Normal", "{cnv}: {pass:?}");
        let fail = run_nine_gene_case(
            &format!("g6pd-{cnv}-het"),
            alleles,
            &rec("0/1"),
            "",
            "G6PD",
            true,
            "A/A",
            "Normal",
            cnv,
        );
        assert_eq!(fail[2], HOLD, "{cnv}: {fail:?}");
    }
    for dip in ["A/MALE", "MALE/A"] {
        for gt in ["1", "1/1"] {
            let pass = run_nine_gene_case(
                &format!("g6pd-male-{}-{gt}", dip.replace('/', "_")),
                alleles,
                &rec(gt),
                "",
                "G6PD",
                true,
                dip,
                "Normal",
                "Male",
            );
            assert_eq!(pass[2], "Normal", "{dip} {gt}: {pass:?}");
        }
        let het_hold = run_nine_gene_case(
            &format!("g6pd-male-het-{}", dip.replace('/', "_")),
            alleles,
            &rec("0/1"),
            "",
            "G6PD",
            true,
            dip,
            "Normal",
            "Male",
        );
        assert_eq!(het_hold[2], HOLD, "{dip} 0/1: {het_hold:?}");
    }
    // Conflicting sex markers hold.
    let conflict1 = run_nine_gene_case(
        "g6pd-sex-conflict-1",
        alleles,
        &rec("1"),
        "",
        "G6PD",
        true,
        "A/MALE",
        "Normal",
        "Female",
    );
    assert_eq!(conflict1[2], HOLD, "{conflict1:?}");
    let conflict2 = run_nine_gene_case(
        "g6pd-sex-conflict-2",
        alleles,
        &rec("1/1"),
        "",
        "G6PD",
        true,
        "A/A",
        "Normal",
        "Male",
    );
    assert_eq!(conflict2[2], HOLD, "{conflict2:?}");
}

/// UGT1A1 pinned `*28` (`CAT>CATAT`) and `*37` (`CAT>CATATAT`) synonyms work
/// in membership, lookup, dosage and phase: joint `1/2` and reordered `2/1`
/// pass without PS; canonical+alias duplicates, unphased split records, cis
/// split records, and called unknown 3rd ALTs hold.
#[test]
fn ugt1a1_pinned_synonyms_joint_reordered_duplicates_split_and_unknown_alt() {
    const HOLD: &str = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
    let alleles = "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n\
        UGT1A1,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        UGT1A1,*28,N/A,Decreased Function,2-234668879-C-CAT,N/A,2-233760233-C-CAT,N/A,FALSE\n\
        UGT1A1,*36,N/A,Increased Function,2-234668879-CAT-C,N/A,2-233760233-CAT-C,N/A,FALSE\n\
        UGT1A1,*37,N/A,Decreased Function,2-234668879-C-CATAT,N/A,2-233760233-C-CATAT,N/A,FALSE\n";

    // Joint `CAT>CATAT,C 1/2` passes without PS.
    let joint = run_nine_gene_case(
        "ugt-joint",
        alleles,
        "chr2\t233760233\t.\tCAT\tCATAT,C\t50\tPASS\t.\tGT:GQ:AD\t1/2:50:0,20,20\n",
        "",
        "UGT1A1",
        false,
        "*28/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(joint[2], "Intermediate Metabolizer", "{joint:?}");

    // Reordered `CAT>C,CATAT 2/1` passes without PS.
    let reordered = run_nine_gene_case(
        "ugt-reordered",
        alleles,
        "chr2\t233760233\t.\tCAT\tC,CATAT\t50\tPASS\t.\tGT:GQ:AD\t2/1:50:0,20,20\n",
        "",
        "UGT1A1",
        false,
        "*28/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(reordered[2], "Intermediate Metabolizer", "{reordered:?}");

    // `*37/*36` with pinned `*37` synonym `CAT>CATATAT,C 1/2` passes without PS.
    let star37 = run_nine_gene_case(
        "ugt-star37",
        alleles,
        "chr2\t233760233\t.\tCAT\tCATATAT,C\t50\tPASS\t.\tGT:GQ:AD\t1/2:50:0,20,20\n",
        "",
        "UGT1A1",
        false,
        "*37/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(star37[2], "Intermediate Metabolizer", "{star37:?}");

    // Canonical + alias duplicate records hold.
    let dup = run_nine_gene_case(
        "ugt-dup",
        alleles,
        "chr2\t233760233\t.\tC\tCAT\t50\tPASS\t.\tGT:GQ:AD\t1|0:50:20,20\n\
         chr2\t233760233\t.\tCAT\tCATAT\t50\tPASS\t.\tGT:GQ:AD\t1|0:50:20,20\n\
         chr2\t233760233\t.\tCAT\tC\t50\tPASS\t.\tGT:GQ:AD\t0|1:50:20,20\n",
        "",
        "UGT1A1",
        false,
        "*28/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(dup[2], HOLD, "{dup:?}");

    // Separate split records: phased trans passes, unphased holds.
    let split_ok = run_nine_gene_case(
        "ugt-split-ok",
        alleles,
        "chr2\t233760233\t.\tC\tCAT\t50\tPASS\t.\tGT:GQ:AD\t1|0:50:20,20\n\
         chr2\t233760233\t.\tCAT\tC\t50\tPASS\t.\tGT:GQ:AD\t0|1:50:20,20\n",
        "",
        "UGT1A1",
        false,
        "*28/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(split_ok[2], "Intermediate Metabolizer", "{split_ok:?}");

    let split_unphased = run_nine_gene_case(
        "ugt-split-unphased",
        alleles,
        "chr2\t233760233\t.\tC\tCAT\t50\tPASS\t.\tGT:GQ:AD\t0/1:50:20,20\n\
         chr2\t233760233\t.\tCAT\tC\t50\tPASS\t.\tGT:GQ:AD\t0/1:50:20,20\n",
        "",
        "UGT1A1",
        false,
        "*28/*36",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(split_unphased[2], HOLD, "{split_unphased:?}");

    // Called unknown 3rd ALT holds on *1/*28 (isolates unexplained ALT check) while 1/0 passes.
    let ugt_1_28_ok = run_nine_gene_case(
        "ugt-1-28-ok",
        alleles,
        "chr2\t233760233\t.\tCAT\tCATAT,C,T\t50\tPASS\t.\tGT:GQ:AD\t1/0:50:20,20,0,0\n",
        "",
        "UGT1A1",
        false,
        "*1/*28",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(
        ugt_1_28_ok[2], "Intermediate Metabolizer",
        "{ugt_1_28_ok:?}"
    );

    let third_alt = run_nine_gene_case(
        "ugt-third-alt",
        alleles,
        "chr2\t233760233\t.\tCAT\tCATAT,C,T\t50\tPASS\t.\tGT:GQ:AD\t1/3:50:0,20,0,20\n",
        "",
        "UGT1A1",
        false,
        "*1/*28",
        "Intermediate Metabolizer",
        "N/A",
    );
    assert_eq!(third_alt[2], HOLD, "{third_alt:?}");
    assert!(third_alt[9].contains("unexplained ALT"), "{third_alt:?}");
}

/// CYP2C19 `*17/*17` dosage & conflicting `0/0` duplicate, CYP2B6 `*1/*6x2`
/// structural hold, multi-sample default pair hold, out-of-range `0/2` invalid GT,
/// and unaffected `NAT2` under missing tables / unknown target gene.
#[test]
fn nine_genes_dosage_structural_invalid_gt_multisample_and_nat2_isolation() {
    const HOLD: &str = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
    let alleles = "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n\
        CYP2C19,*38,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        CYP2C19,*17,N/A,Increased Function,N/A,N/A,10-94761900-C-T,N/A,FALSE\n\
        CYP2C9,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        CYP2C9,*2,N/A,Decreased Function,N/A,N/A,10-94942290-C-T,N/A,FALSE\n\
        CYP2B6,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n\
        CYP2B6,*6,N/A,Decreased Function,N/A,N/A,19-41006936-G-T,N/A,FALSE\n";

    // CYP2C19 *17/*17: 1/1 passes, 0/1 holds, 0/0 holds, conflicting 0/0 + 1/1 holds.
    let c19_ok = run_nine_gene_case(
        "c19-17-ok",
        alleles,
        "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t1/1:50:0,40\n",
        "",
        "CYP2C19",
        false,
        "*17/*17",
        "Ultrarapid Metabolizer",
        "N/A",
    );
    assert_eq!(c19_ok[2], "Ultrarapid Metabolizer", "{c19_ok:?}");

    for (tag, body) in [
        (
            "het",
            "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/1:50:20,20\n",
        ),
        (
            "ref",
            "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/0:50:40,0\n",
        ),
        (
            "conflicting-ref-dup",
            "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/0:50:40,0\n\
             chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t1/1:50:0,40\n",
        ),
    ] {
        let held = run_nine_gene_case(
            &format!("c19-17-{tag}"),
            alleles,
            body,
            "",
            "CYP2C19",
            false,
            "*17/*17",
            "Ultrarapid Metabolizer",
            "N/A",
        );
        assert_eq!(held[2], HOLD, "{tag}: {held:?}");
        assert_eq!(held[5], "called", "{tag}");
    }

    // Default reference pair with 0 rows passes on a single-sample header and holds on two samples.
    let single = run_nine_gene_case(
        "c9-single-default",
        alleles,
        "",
        "",
        "CYP2C9",
        false,
        "*1/*1",
        "Normal Metabolizer",
        "N/A",
    );
    assert_eq!(single[2], "Normal Metabolizer", "{single:?}");

    let multi = run_nine_gene_case(
        "c9-multi-default",
        alleles,
        "",
        "\tS2",
        "CYP2C9",
        false,
        "*1/*1",
        "Normal Metabolizer",
        "N/A",
    );
    assert_eq!(multi[2], HOLD, "{multi:?}");
    assert!(multi[9].contains("one sample"), "{multi:?}");

    // Out-of-range GT `0/2` on a 1-ALT row holds (distinct Invalid, never absent).
    let invalid_gt = run_nine_gene_case(
        "c19-invalid-0-2",
        alleles,
        "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/2:50:20,20\n",
        "",
        "CYP2C19",
        false,
        "*38/*38",
        "Normal Metabolizer",
        "N/A",
    );
    assert_eq!(invalid_gt[2], HOLD, "{invalid_gt:?}");

    // Structural CYP2B6 `*1/*6x2` with an unexplained ALT (`G>T,A 1/2`) holds on the unexplained
    // ALT scan while preserving raw Diplotype, CNV_call, Status=called.
    let dup_b6 = run_nine_gene_case(
        "b6-dup-extra-alt",
        alleles,
        "chr19\t41006936\t.\tG\tT,A\t50\tPASS\t.\tGT:GQ:AD\t1/2:50:0,20,20\n",
        "",
        "CYP2B6",
        true,
        "*1/*6x2",
        "Intermediate Metabolizer",
        "WholeDup1",
    );
    assert_eq!(dup_b6[1], "*1/*6x2");
    assert_eq!(dup_b6[2], HOLD, "{dup_b6:?}");
    assert_eq!(dup_b6[3], "WholeDup1");
    assert_eq!(dup_b6[5], "called");
    assert!(dup_b6[9].contains("unexplained ALT"), "{dup_b6:?}");

    // Structural CYP2B6 `*1/*6x2` without an extra ALT also holds on the structural/CNV check.
    let dup_b6_struct = run_nine_gene_case(
        "b6-dup-struct",
        alleles,
        "chr19\t41006936\t.\tG\tT\t50\tPASS\t.\tGT:GQ:AD\t0/1:50:20,20\n",
        "",
        "CYP2B6",
        true,
        "*1/*6x2",
        "Intermediate Metabolizer",
        "WholeDup1",
    );
    assert_eq!(dup_b6_struct[1], "*1/*6x2");
    assert_eq!(dup_b6_struct[2], HOLD, "{dup_b6_struct:?}");
    assert_eq!(dup_b6_struct[3], "WholeDup1");
    assert_eq!(dup_b6_struct[5], "called");
    assert!(
        dup_b6_struct[9].contains("copy-number"),
        "{dup_b6_struct:?}"
    );

    // NAT2 (low-risk, outside the explicit 9-gene allowlist) is NEVER given PYPGX_EVIDENCE_HOLD
    // even when an unknown target gene clears `no_rule`.
    let tmp = Scratch::new("nat2-isolated");
    let vcf = tmp.0.join("empty.vcf.gz");
    write_indexed_vcf(
        &vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    let outbase = tmp.0.join("out");
    results_zip(
        &outbase.join("NAT2/results.zip"),
        "*4/*5",
        "Indeterminate",
        "N/A",
    );
    results_zip(
        &outbase.join("CYP2C19/results.zip"),
        "*17/*17",
        "Ultrarapid Metabolizer",
        "N/A",
    );
    results_zip(
        &outbase.join("UNKNOWN_GENE/results.zip"),
        "*1/*1",
        "Indeterminate",
        "N/A",
    );
    let out = tmp.path("nat2.tsv");
    let args = og_steps::pypgx_summary::Args {
        outbase: outbase.display().to_string(),
        bam_genes: Vec::new(),
        vcf_genes: vec![
            "NAT2".to_owned(),
            "CYP2C19".to_owned(),
            "UNKNOWN_GENE".to_owned(),
        ],
        vcf: vcf.display().to_string(),
        out: out.clone(),
        not_callable: Vec::new(),
        depth_check: None,
        gq_floor: 20,
        pypgx_data: Some(fixtures().join("summary").display().to_string()),
        long_read: false,
    };
    og_steps::pypgx_summary::summary(&args, &mut Vec::new()).unwrap();
    let table: Vec<Vec<String>> = fs::read_to_string(out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect();
    let nat2 = table.iter().find(|r| r[0] == "NAT2").unwrap();
    let c19 = table.iter().find(|r| r[0] == "CYP2C19").unwrap();
    assert_ne!(
        nat2[2], HOLD,
        "NAT2 must not pick up PYPGX_EVIDENCE_HOLD: {nat2:?}"
    );
    assert_eq!(c19[2], HOLD, "{c19:?}");
}

/// Regressions for invalid split rows, contig aliases, gene-list casing, duplicate FORMAT keys, and malformed GT tokens:
/// 1. NUDT15 `*3/*5` with an invalid split row (`0/2` on 1-ALT) beside `C>T,G 2|1` holds in BOTH
///    row orders while the clean trans control stays Poor Metabolizer.
/// 2. Header-only contig alias (`chr10` + `10` in header, only `10` indexed) still catches
///    `10:94761900 C>T 0/1` for `CYP2C19 *38/*38` and verifies `10:94761900 C>T 1/1` for `*17/*17`.
/// 3. Lowercase CLI `--vcf-genes cyp2c19` is canonicalized identically to `CYP2C19`.
/// 4. Malformed GT token `+1/+1` and complete unsupported ploidy `0/0/0` both hold.
#[test]
fn invalid_split_rows_contig_aliases_gene_case_and_gt_tokens() {
    const HOLD: &str = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
    const THIO_HOLD: &str = "Indeterminate (thiopurine diplotype evidence)";

    // 1. NUDT15 *3/*5: invalid split row beside trans-other-alt holds in both row orders;
    //    clean trans control passes as Poor Metabolizer.
    let nudt_alleles = concat!(
        "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n",
        "NUDT15,*1,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n",
        "NUDT15,*3,N/A,No Function,N/A,N/A,13-48045719-C-T,N/A,FALSE\n",
        "NUDT15,*5,N/A,Uncertain Function,N/A,N/A,13-48037798-G-A,N/A,FALSE\n",
    );
    let nudt_gene_table = "Gene,Target,PhenotypeMethod\nNUDT15,TRUE,ActivityScore\n";
    let run_nudt = |tag: &str, body: &str| {
        let tmp = Scratch::new(tag);
        let vcf = tmp.0.join("in.vcf.gz");
        write_indexed_vcf(
            &vcf,
            &format!(
                concat!(
                    "##fileformat=VCFv4.2\n",
                    "##contig=<ID=chr13,length=114364328>\n",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
                    "{}"
                ),
                body
            ),
        );
        let data = tmp.0.join("pypgx-data");
        write(&data.join("allele-table.csv"), nudt_alleles);
        write(&data.join("gene-table.csv"), nudt_gene_table);
        let outbase = tmp.0.join("out");
        results_zip(
            &outbase.join("NUDT15/results.zip"),
            "*3/*5",
            "Poor Metabolizer",
            "N/A",
        );
        let out = tmp.0.join("summary.tsv");
        let r = run_summary(&[
            "--outbase",
            outbase.to_str().unwrap(),
            "--bam-genes",
            "",
            "--vcf-genes",
            "NUDT15",
            "--vcf",
            vcf.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--pypgx-data",
            data.to_str().unwrap(),
        ]);
        assert_eq!(r.code, 0, "{tag}: {}", r.err);
        tsv(&out)[1].clone()
    };
    let clean_trans = run_nudt(
        "nudt-clean-trans",
        concat!(
            "chr13\t48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS\t1|0:50:100\n",
            "chr13\t48045719\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS\t0|1:50:100\n",
        ),
    );
    assert_eq!(clean_trans[2], "Poor Metabolizer", "{clean_trans:?}");

    let invalid_first = run_nudt(
        "nudt-invalid-first",
        concat!(
            "chr13\t48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS\t1|0:50:100\n",
            "chr13\t48045719\t.\tC\tA\t50\tPASS\t.\tGT:GQ\t0/2:50\n",
            "chr13\t48045719\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:PS\t2|1:50:100\n",
        ),
    );
    assert_eq!(invalid_first[2], THIO_HOLD, "{invalid_first:?}");

    let invalid_second = run_nudt(
        "nudt-invalid-second",
        concat!(
            "chr13\t48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS\t1|0:50:100\n",
            "chr13\t48045719\t.\tC\tT,G\t50\tPASS\t.\tGT:GQ:PS\t2|1:50:100\n",
            "chr13\t48045719\t.\tC\tA\t50\tPASS\t.\tGT:GQ\t0/2:50\n",
        ),
    );
    assert_eq!(invalid_second[2], THIO_HOLD, "{invalid_second:?}");

    // Isolated Invalid-only control: clean C>T 0|1 beside malformed C>A 0/2
    // (no unexplained G allele) must still hold in both row orders; removing
    // only the C>A 0/2 row is `clean_trans` above ("Poor Metabolizer").
    let invalid_only_first = run_nudt(
        "nudt-invalid-only-first",
        concat!(
            "chr13\t48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS\t1|0:50:100\n",
            "chr13\t48045719\t.\tC\tA\t50\tPASS\t.\tGT:GQ\t0/2:50\n",
            "chr13\t48045719\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS\t0|1:50:100\n",
        ),
    );
    assert_eq!(invalid_only_first[2], THIO_HOLD, "{invalid_only_first:?}");

    let invalid_only_second = run_nudt(
        "nudt-invalid-only-second",
        concat!(
            "chr13\t48037798\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS\t1|0:50:100\n",
            "chr13\t48045719\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS\t0|1:50:100\n",
            "chr13\t48045719\t.\tC\tA\t50\tPASS\t.\tGT:GQ\t0/2:50\n",
        ),
    );
    assert_eq!(invalid_only_second[2], THIO_HOLD, "{invalid_only_second:?}");

    // 2. Header-only contig alias (`chr10` + `10` in header, only `10` indexed).
    let alleles = concat!(
        "Gene,StarAllele,ActivityScore,Function,GRCh37Core,GRCh37Tag,GRCh38Core,GRCh38Tag,SV\n",
        "CYP2C19,*38,N/A,Normal Function,N/A,N/A,N/A,N/A,FALSE\n",
        "CYP2C19,*17,N/A,Increased Function,N/A,N/A,10-94761900-C-T,N/A,FALSE\n",
    );
    let gene_table = "Gene,Target,PhenotypeMethod\nCYP2C19,TRUE,ActivityScore\n";
    for (tag, dip, phen, gt, want_phen) in [
        (
            "c19-alias-default-hold",
            "*38/*38",
            "Normal Metabolizer",
            "0/1:50",
            HOLD,
        ),
        (
            "c19-alias-17-ok",
            "*17/*17",
            "Ultrarapid Metabolizer",
            "1/1:50",
            "Ultrarapid Metabolizer",
        ),
    ] {
        let tmp = Scratch::new(tag);
        let vcf = tmp.0.join("alias.vcf.gz");
        write_indexed_vcf(
            &vcf,
            &format!(
                concat!(
                    "##fileformat=VCFv4.2\n",
                    "##contig=<ID=chr10,length=133797422>\n",
                    "##contig=<ID=10,length=133797422>\n",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
                    "10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t{}\n"
                ),
                gt
            ),
        );
        let data = tmp.0.join("pypgx-data");
        write(&data.join("allele-table.csv"), alleles);
        write(&data.join("gene-table.csv"), gene_table);
        let outbase = tmp.0.join("out");
        results_zip(&outbase.join("CYP2C19/results.zip"), dip, phen, "N/A");
        let out = tmp.0.join("summary.tsv");
        let r = run_summary(&[
            "--outbase",
            outbase.to_str().unwrap(),
            "--bam-genes",
            "",
            "--vcf-genes",
            "CYP2C19",
            "--vcf",
            vcf.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--pypgx-data",
            data.to_str().unwrap(),
        ]);
        assert_eq!(r.code, 0, "{tag}: {}", r.err);
        let row = &tsv(&out)[1];
        assert_eq!(row[2], want_phen, "{tag}: {row:?}");
    }

    // 3. Lowercase CLI `--vcf-genes cyp2c19` vs uppercase `CYP2C19` without tables/VCF both hold.
    for (tag, cli_gene) in [
        ("cli-lower-cyp2c19", "cyp2c19"),
        ("cli-upper-cyp2c19", "CYP2C19"),
    ] {
        let tmp = Scratch::new(tag);
        let outbase = tmp.0.join("out");
        results_zip(
            &outbase.join(cli_gene).join("results.zip"),
            "*17/*17",
            "Ultrarapid Metabolizer",
            "N/A",
        );
        let out = tmp.0.join("summary.tsv");
        let r = run_summary(&[
            "--outbase",
            outbase.to_str().unwrap(),
            "--bam-genes",
            "",
            "--vcf-genes",
            cli_gene,
            "--vcf",
            tmp.0.join("missing.vcf.gz").to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]);
        assert_eq!(r.code, 0, "{tag}: {}", r.err);
        let row = &tsv(&out)[1];
        assert_eq!(row[0], "CYP2C19", "{tag}: {row:?}");
        assert_eq!(row[2], HOLD, "{tag}: {row:?}");
    }

    // 4. Malformed GT token `+1/+1` and complete unsupported ploidy `0/0/0` both hold.
    let plus_gt = run_nine_gene_case(
        "c19-plus-gt",
        alleles,
        "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t+1/+1:50:0,40\n",
        "",
        "CYP2C19",
        false,
        "*17/*17",
        "Ultrarapid Metabolizer",
        "N/A",
    );
    assert_eq!(plus_gt[2], HOLD, "{plus_gt:?}");

    let triploid_gt = run_nine_gene_case(
        "c19-triploid-000",
        alleles,
        "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ:AD\t0/0/0:50:40,0\n",
        "",
        "CYP2C19",
        false,
        "*38/*38",
        "Normal Metabolizer",
        "N/A",
    );
    assert_eq!(triploid_gt[2], HOLD, "{triploid_gt:?}");

    // 5. Duplicate FORMAT GT keys on an unused defining site of a default pair
    //    cannot hide a called ALT behind 0/0 in either field order, while a
    //    clean single-GT reference record passes.
    let clean_default = run_nine_gene_case(
        "c19-default-clean-single-gt",
        alleles,
        "chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/0:50\n",
        "",
        "CYP2C19",
        false,
        "*38/*38",
        "Normal Metabolizer",
        "N/A",
    );
    assert_eq!(clean_default[2], "Normal Metabolizer", "{clean_default:?}");
    for (tag, sample_col) in [
        ("c19-default-dup-gt-00-01", "0/0:0/1:50"),
        ("c19-default-dup-gt-01-00", "0/1:0/0:50"),
    ] {
        let held = run_nine_gene_case(
            tag,
            alleles,
            &format!("chr10\t94761900\t.\tC\tT\t50\tPASS\t.\tGT:GT:GQ\t{sample_col}\n"),
            "",
            "CYP2C19",
            false,
            "*38/*38",
            "Normal Metabolizer",
            "N/A",
        );
        assert_eq!(held[2], HOLD, "{tag}: {held:?}");
    }
}
