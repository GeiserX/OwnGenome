//! What step 27 (`og pgx cpic-report --consensus`) makes of step 36's
//! consensus table (`og pgx outside-calls`):
//!
//! 8. CYP2D6 held back: the CPIC report says so, names the drugs it
//!    affects, and drops the pypgx-only warning it prints without the table;
//! 9. HLA passed on: the CPIC report lists it in the outside-call section
//!    and marks the gene PharmCAT reports with callSource OUTSIDE;
//! 10. a stale report: PharmCAT's report has outside calls the consensus
//!     does not pass on (another HLA-B, a CYP2D6 now held back, or no
//!     readable table at all); they give no drug guidance and the report
//!     says to rerun step 07.
//!
//! The consensus tables are the literal text `og pgx outside-calls` writes
//! for the named fixtures of `tests/fixtures/pgx/`; `og-steps`'s
//! `tests/pgx_outside_calls.rs` holds the verb to exactly these tables.

use std::fs;
use std::path::{Path, PathBuf};

const HEADER: &str = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
const NO_HLA: &str = "HLA-A\tnot typed\tno\tHLA typing (step 08) did not run\t-\n\
                      HLA-B\tnot typed\tno\tHLA typing (step 08) did not run\t-\n";
const NO_CYP2D6: &str = "CYP2D6\tindeterminate\tno\tno caller made a call\
                         \tpypgx: not run; Cyrius: not run; depth check: not run\n";

/// `--pypgx pypgx_cyp2d6_1_4.tsv --depth-check depth_check_ok.tsv`.
fn held_back() -> String {
    format!(
        "{HEADER}{NO_HLA}CYP2D6\tindeterminate\tno\tone caller only: a second caller must agree (Cyrius: setup.sh --cyrius)\
         \tpypgx: *1/*4; Cyrius: not run; depth check: ok\n"
    )
}

/// `--hla t1k_genotype_docs_example.tsv`.
fn hla_docs_example() -> String {
    format!(
        "{HEADER}HLA-A\t*02:01/*24:02\tyes\tT1K (step 08)\tHLA-A*02:01:01 (quality 60); HLA-A*24:02:01 (quality 60)\n\
         HLA-B\t*15:02/*57:01\tyes\tT1K (step 08)\tHLA-B*15:02:01 (quality 60); HLA-B*57:01:01 (quality 48)\n\
         {NO_CYP2D6}"
    )
}

/// `--hla t1k_genotype.tsv`.
fn hla_other() -> String {
    format!(
        "{HEADER}HLA-A\t*02:01/*24:02\tyes\tT1K (step 08)\tHLA-A*02:01:01 (quality 60); HLA-A*24:02:01 (quality 60)\n\
         HLA-B\t*07:02/*44:02\tyes\tT1K (step 08)\tHLA-B*07:02:01 (quality 60); HLA-B*44:02:01 (quality 48)\n\
         {NO_CYP2D6}"
    )
}

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// A scratch directory of one test: emptied when made, removed when
/// dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pgx-cons-{name}"));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

enum Table {
    None,
    Text(String),
    Missing,
}

/// The recommendations text of `og pgx cpic-report` on a PharmCAT fixture
/// report, with pypgx's fixture summary and a consensus table when given.
fn cpic(tag: &str, report: &str, pypgx: Option<&str>, table: Table) -> String {
    let tmp = Scratch::new(tag);
    let dir = tmp.0.to_string_lossy().into_owned();
    let mut args: Vec<String> = vec![
        "cpic-report".into(),
        "--sample".into(),
        "T".into(),
        "--outdir".into(),
        dir,
        "--report".into(),
        repo()
            .join("tests/fixtures/pharmcat")
            .join(report)
            .to_string_lossy()
            .into_owned(),
    ];
    if let Some(p) = pypgx {
        args.push("--pypgx".into());
        args.push(
            repo()
                .join("tests/fixtures/pgx")
                .join(p)
                .to_string_lossy()
                .into_owned(),
        );
    }
    let cons = tmp.0.join(match table {
        Table::Missing => "missing.tsv",
        _ => "consensus.tsv",
    });
    match &table {
        Table::None => {}
        Table::Text(t) => {
            fs::write(&cons, t).unwrap();
            args.push("--consensus".into());
            args.push(cons.to_string_lossy().into_owned());
        }
        Table::Missing => {
            args.push("--consensus".into());
            args.push(cons.to_string_lossy().into_owned());
        }
    }
    let rc = og_pgx::main(&args);
    if rc != 0 {
        return format!("exit {rc}");
    }
    fs::read_to_string(tmp.0.join("T_cpic_recommendations.txt")).unwrap()
}

/// The Affected Medications section of a recommendations text.
fn medications(text: &str) -> &str {
    let rest = text
        .split_once("Affected Medications:")
        .map_or(text, |(_, r)| r);
    rest.split("Calls From Other Tools")
        .next()
        .unwrap_or_default()
}

const DOCS: &str = "pharmcat-docs-example.json";

/// Case 8: the 3.4.0 report of the fixture: PharmCAT has no CYP2D6 result.
#[test]
fn case8_cyp2d6_held_back() {
    let plain = cpic(
        "8plain",
        "report-3.4.0.json",
        Some("pypgx_cyp2d6_1_4.tsv"),
        Table::None,
    );
    assert!(
        plain.contains("WARNING: PharmCAT has no result for CYP2D6, but pypgx"),
        "8 control: without the table, pypgx's call alone draws a warning"
    );
    let held = cpic(
        "8held",
        "report-3.4.0.json",
        Some("pypgx_cyp2d6_1_4.tsv"),
        Table::Text(held_back()),
    );
    assert!(
        held.contains("Calls From Other Tools (outside calls, step 36):"),
        "8 the report has the outside-call section"
    );
    assert!(
        held.contains("CYP2D6   indeterminate            not passed to PharmCAT: one caller only"),
        "8 CYP2D6 is indeterminate and why"
    );
    assert!(
        held.contains("No drug guidance is given for CYP2D6 here. Drugs affected by CYP2D6: "),
        "8 it names the drugs CYP2D6 affects"
    );
    assert!(
        !held.contains("PharmCAT has no result for CYP2D6"),
        "8 no pypgx-only warning for the held-back gene"
    );
}

/// Case 9: PharmCAT's example report has HLA-B from an outside call (and CYP2D6
/// and MT-RNR1, which this consensus does not pass on: case 10).
#[test]
fn case9_hla_passed_on() {
    let passed = cpic("9", DOCS, None, Table::Text(hla_docs_example()));
    assert!(
        passed.contains(
            "HLA-B    *15:02/*57:01            passed to PharmCAT from T1K (step 08); PharmCAT reports it as an outside call."
        ),
        "9 HLA-B is listed as passed from T1K"
    );
    assert!(
        passed.contains("[outside call]"),
        "9 the gene line marks PharmCAT's outside call"
    );
    assert!(
        passed.contains("  HLA-B -- "),
        "9 the confirmed HLA-B keeps its drug guidance"
    );
    assert!(
        !passed.contains("outside call HLA-B"),
        "9 no stale warning for the confirmed HLA-B"
    );
}

/// Case 10: outside calls the consensus does not pass on.
#[test]
fn case10_a_stale_report() {
    // No table given at all: nothing confirms the outside calls of the
    // step 36 genes, whatever the reason the table was left out.
    let plain = cpic("10plain", DOCS, None, Table::None);
    for gene in ["CYP2D6", "HLA-B"] {
        assert!(
            !medications(&plain).contains(&format!("  {gene} -- ")),
            "10 without the table, the example's {gene} outside call gets no drug guidance"
        );
        assert!(
            plain.contains(&format!(
                "WARNING: PharmCAT's report has the outside call {gene} "
            )),
            "10 without the table, the report names the {gene} outside call"
        );
    }
    assert!(
        plain.contains("No consensus table was given, so no outside call is confirmed."),
        "10 without the table, the report says that none was given"
    );
    assert!(
        medications(&plain).contains("  NAT2 -- "),
        "10 control: without the table, PharmCAT's own NAT2 call keeps its drug guidance"
    );
    // The control: the table that passed both calls on confirms them.
    let both = format!(
        "{HEADER}HLA-B\t*15:02/*57:01\tyes\tT1K (step 08)\t-\n\
         CYP2D6\t*1/*3\tyes\ttwo callers agree\t-\n"
    );
    let confirmed = cpic("10confirmed", DOCS, None, Table::Text(both));
    for gene in ["CYP2D6", "HLA-B"] {
        assert!(
            medications(&confirmed).contains(&format!("  {gene} -- ")),
            "10 control: with its row, the example's {gene} has drug guidance"
        );
    }
    let other = cpic("10other", DOCS, None, Table::Text(hla_other()));
    assert!(
        !medications(&other).contains("  HLA-B -- "),
        "10 HLA-B of another call gets no drug guidance"
    );
    assert!(
        other.contains(
            "WARNING: PharmCAT's report has the outside call HLA-B *15:02/*57:01, which the consensus does not pass on"
        ),
        "10 the report says the HLA-B outside call is stale"
    );
    assert!(
        other.contains(
            "HLA-B    *07:02/*44:02            passed to PharmCAT from T1K (step 08); PharmCAT's report does not list it"
        ),
        "10 the consensus HLA-B is not shown as PharmCAT's"
    );
    let held = cpic("10held", DOCS, None, Table::Text(held_back()));
    assert!(
        !medications(&held).contains("  CYP2D6 -- "),
        "10 a held-back CYP2D6 gets no drug guidance from an older report"
    );
    assert!(
        held.contains(
            "WARNING: PharmCAT's report has the outside call CYP2D6 *1/*3, which the consensus does not pass on"
        ),
        "10 the report says the CYP2D6 outside call is stale"
    );
    assert!(
        held.contains("Rerun step 07, then this step. No drug guidance is given for CYP2D6 here."),
        "10 and says how to fix it"
    );
    let gone = cpic("10gone", DOCS, None, Table::Missing);
    assert!(
        !medications(&gone).contains("  HLA-B -- "),
        "10 with the table missing, no outside call gets drug guidance"
    );
    assert!(
        gone.contains("Run step 36 again, then steps 07 and 27."),
        "10 with the table missing, the report says to run step 36 again"
    );
}

/// The Affected Medications block of one gene.
fn gene_block<'a>(text: &'a str, gene: &str) -> &'a str {
    let meds = medications(text);
    let head = format!("  {gene} -- ");
    meds.split_once(head.as_str()).map_or("", |(_, rest)| {
        rest.split("\n\n").next().unwrap_or_default()
    })
}

/// Case 10, joint guidance: PharmCAT's phenytoin recommendation names CYP2C9
/// and HLA-B together. With the example's CYP2C9 made an intermediate
/// metabolizer, a stale HLA-B call must take that recommendation out of
/// CYP2C9's guidance too, since HLA-B*15:02 comes before CYP2C9 dosing.
/// DPWG's phenytoin row names CYP2C9 alone and stays.
#[test]
fn case10_a_stale_hla_b_withdraws_the_joint_phenytoin_guidance() {
    let text = fs::read_to_string(repo().join("tests/fixtures/pharmcat").join(DOCS))
        .unwrap()
        .replace(
            "\"CYP2C9\":\"Normal Metabolizer\"",
            "\"CYP2C9\":\"Intermediate Metabolizer\"",
        )
        .replace(
            "\"gene\":\"CYP2C9\",\"label\":\"*1/*1\",\"phenotypes\":[\"Normal Metabolizer\"]",
            "\"gene\":\"CYP2C9\",\"label\":\"*1/*1\",\"phenotypes\":[\"Intermediate Metabolizer\"]",
        );
    let tmp = Scratch::new("10joint-report");
    let report = tmp.0.join("report.json");
    fs::write(&report, text).unwrap();
    let report = report.to_string_lossy().into_owned();
    let confirmed = cpic("10joint-ok", &report, None, Table::Text(hla_docs_example()));
    assert!(
        gene_block(&confirmed, "CYP2C9").contains("- phenytoin [CPIC"),
        "10 control: with HLA-B confirmed, CYP2C9 lists the joint phenytoin guidance: {confirmed}"
    );
    let stale = cpic("10joint-stale", &report, None, Table::Text(hla_other()));
    let block = gene_block(&stale, "CYP2C9");
    assert!(
        block.contains("Drugs with guidance"),
        "10 CYP2C9 keeps its other guidance: {stale}"
    );
    assert!(
        !block.contains("- phenytoin [CPIC"),
        "10 a stale HLA-B withdraws the joint CPIC phenytoin guidance from CYP2C9: {block}"
    );
    assert!(
        stale.contains("Drugs affected by HLA-B: ") && stale.contains("phenytoin"),
        "10 the stale warning still names phenytoin among HLA-B's drugs"
    );
}

#[test]
fn case10_a_placeholder_hla_a_keeps_carbamazepine_guidance() {
    // The PharmCAT example's CPIC annotation uses an undetermined HLA-A
    // diplotype and a positive HLA-B result. Give the gene section a stale
    // HLA-A outside call while preserving that annotation.
    let text = r#"{
        "genes": {
            "HLA-A": {"callSource": "OUTSIDE", "sourceDiplotypes": [
                {"label": "*02:01/*31:01", "phenotypes": ["*31:01 positive"]}
            ]},
            "HLA-B": {"callSource": "OUTSIDE", "sourceDiplotypes": [
                {"label": "*15:02/*57:01", "phenotypes": ["*15:02 positive"]}
            ]}
        },
        "drugs": {"CPIC Guideline Annotation": {"carbamazepine": {
            "guidelines": [{"annotations": [{
                "implications": ["HLA-A: n/a", "HLA-B: Greater risk of carbamazepine-induced SJS/TEN"],
                "phenotypes": {"HLA-B": "*15:02 positive"},
                "classification": "Strong",
                "population": "CBZ naive",
                "drugRecommendation": "If patient is carbamazepine-naïve, do not use carbamazepine.",
                "genotypes": [{"diplotypes": [
                    {"gene": "HLA-A", "label": "Unknown/Unknown"},
                    {"gene": "HLA-B", "label": "*15:02/*57:01"}
                ]}]
            }]}]
        }}}
    }"#;
    let tmp = Scratch::new("10-carbamazepine-report");
    let report = tmp.0.join("report.json");
    for (case, text, keeps_guidance) in [
        ("n/a implication", text.to_owned(), true),
        (
            "missing implication",
            text.replace(r#""HLA-A: n/a", "#, ""),
            true,
        ),
        (
            "meaningful implication",
            text.replace("HLA-A: n/a", "HLA-A: Increased risk"),
            false,
        ),
    ] {
        fs::write(&report, text).unwrap();
        let stale = cpic(
            "10-carbamazepine",
            report.to_str().unwrap(),
            None,
            Table::Text(hla_docs_example()),
        );
        assert!(
            stale.contains("outside call HLA-A *02:01/*31:01"),
            "{stale}"
        );
        let block = gene_block(&stale, "HLA-B");
        assert_eq!(
            block.contains("do not use carbamazepine"),
            keeps_guidance,
            "{case}: {block}"
        );
    }
}

/// Case 11: step 36 passed HLA-A and HLA-B, but PharmCAT's report was made
/// without them (3.4.0 fixture: no outside calls). The report warns, names
/// the drugs, and does not call the genes uncallable.
#[test]
fn case11_a_passed_call_missing_from_the_report() {
    let text = cpic(
        "11",
        "report-3.4.0.json",
        None,
        Table::Text(hla_docs_example()),
    );
    let warn = text
        .lines()
        .find(|l| l.starts_with("  WARNING: Step 36 passed HLA-B"))
        .unwrap_or_else(|| panic!("11 a WARNING for the missing HLA-B: {text}"));
    assert!(
        warn.starts_with(
            "  WARNING: Step 36 passed HLA-B *15:02/*57:01 to PharmCAT, but PharmCAT's report has no outside call for HLA-B: it ran without it. Rerun step 07, then this step. No drug guidance is given for HLA-B here."
        ) && warn.contains("abacavir"),
        "11 the warning names the call, the fix and abacavir: {warn}"
    );
    assert!(
        text.contains("  WARNING: Step 36 passed HLA-A *02:01/*24:02 to PharmCAT"),
        "11 HLA-A gets the same warning: {text}"
    );
    let uncallable = text.split_once("Uncallable Genes:").map_or("", |(_, r)| r);
    assert!(
        uncallable.contains(
            "  HLA-B -- passed by step 36 but missing from this PharmCAT report: rerun step 07; no guidance shown"
        ) && !uncallable.contains("HLA-B -- No Result (not callable from available data)"),
        "11 the uncallable section says why HLA-B has no result: {uncallable}"
    );
    assert!(
        uncallable.contains("CYP2D6 -- No Result (not callable from available data)"),
        "11 control: CYP2D6, not passed, keeps the plain line: {uncallable}"
    );
}

/// Case 12: step 36 passed HLA-B, and the PharmCAT JSON has no HLA-B entry at
/// all (all present genes are called). Uncallable Genes still lists HLA-B as
/// missing and does not say all genes were called.
#[test]
fn case12_passed_gene_absent_from_json_is_listed_as_missing() {
    let text = r#"{
        "genes": {
            "CYP2C19": {"sourceDiplotypes": [
                {"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}
            ]}
        }
    }"#;
    let tmp = Scratch::new("12-absent-gene");
    let report = tmp.0.join("report.json");
    fs::write(&report, text).unwrap();
    let out = cpic(
        "12",
        report.to_str().unwrap(),
        None,
        Table::Text(hla_docs_example()),
    );
    let uncallable = out.split_once("Uncallable Genes:").map_or("", |(_, r)| r);
    assert!(
        uncallable.contains(
            "  HLA-B -- passed by step 36 but missing from this PharmCAT report: rerun step 07; no guidance shown"
        ),
        "12 absent HLA-B should appear in Uncallable Genes: {uncallable}"
    );
    assert!(
        !uncallable.contains("all genes were successfully called"),
        "12 empty-section line must not appear when passed genes are missing: {uncallable}"
    );
}

/// Case 13: step 36 passed CYP2D6, and the PharmCAT JSON (geneResults layout)
/// has a called CYP2D6 *4/*4 Poor Metabolizer result that is PharmCAT's own
/// (`callSource` `MATCHER`). Drug guidance is still shown, so the Step 36
/// warning does not claim guidance is withheld and Uncallable Genes does
/// not list CYP2D6.
#[test]
fn case13_passed_gene_with_non_outside_call_keeps_guidance_and_accurate_warning() {
    let text = r#"{
        "geneResults": [
            {"gene": "CYP2D6", "diplotype": "*4/*4", "phenotype": "Poor Metabolizer", "callSource": "MATCHER"}
        ]
    }"#;
    let tmp = Scratch::new("13-non-outside-call");
    let report = tmp.0.join("report.json");
    fs::write(&report, text).unwrap();
    let table = format!(
        "{HEADER}{NO_HLA}CYP2D6\t*1/*1\tyes\tcyrius+pypgx agree\tcyrius=*1/*1; pypgx=*1/*1\n"
    );
    let out = cpic("13", report.to_str().unwrap(), None, Table::Text(table));
    let warn = out
        .lines()
        .find(|l| l.starts_with("  WARNING: Step 36 passed CYP2D6"))
        .unwrap_or_else(|| panic!("13 expected Step 36 warning for CYP2D6: {out}"));
    assert!(
        warn.contains("showing PharmCAT's own call instead")
            && !warn.contains("No drug guidance is given for CYP2D6 here"),
        "13 warning must distinguish missing outside call from missing guidance: {warn}"
    );
    let uncallable = out.split_once("Uncallable Genes:").map_or("", |(_, r)| r);
    assert!(
        !uncallable.contains("CYP2D6 -- passed by step 36"),
        "13 called non-outside CYP2D6 must not be listed as uncallable: {uncallable}"
    );
}

/// A row of step 36 says `yes` only beside a call of its gene: two
/// resolved haplotypes, of star alleles for CYP2D6 and of allele names
/// for an HLA gene. A row that says `yes` beside a no-call text, beside a
/// pair with a no-call in the place of an allele, or beside a text of
/// three parts, is no row step 36 writes: it is damaged, and it confirms
/// no outside call. The controls are the calls step 36 passes on.
#[test]
fn case14_a_row_that_passes_a_no_call_on_is_damaged_and_confirms_nothing() {
    use og_pgx::sections::{Step36, step36_row};
    use og_pgx::tables::parse_consensus;
    let rows = |gene: &str, result: &str| {
        parse_consensus(&format!("{HEADER}{gene}\t{result}\tyes\ttest\ttest\n")).unwrap()
    };
    for (gene, result) in [
        ("CYP2D6", "*4/*4"),
        ("CYP2D6", "*1/*36x2+*10"),
        ("cyp2d6", "*68+*4/*5"),
        ("HLA-B", "*57:01/*08:01"),
        ("HLA-A", "*02:53/*31:01"),
        ("B", "*07:02/*08:67N"),
        ("HLA-B", "*07:02:01/*08:01:01:01"),
        ("CYP2D6", "*4A/*1x≥3"),
        ("CYP2D6", "*4.013/*2xN"),
    ] {
        let rows = rows(gene, result);
        assert!(!rows[0].malformed, "{gene} {result}");
        assert_eq!(step36_row(&rows, gene), Step36::Passed(result), "{gene}");
    }
    // Every case runs, so a failure names all the rows that passed.
    let mut passed = Vec::new();
    for gene in ["CYP2D6", "HLA-A", "HLA-B", "hla-b", "B"] {
        let own = if gene == "CYP2D6" { "*4" } else { "*57:01" };
        let mut results: Vec<String> = [
            "indeterminate",
            "Indeterminate",
            ".",
            "N/A",
            "n/a",
            "na",
            "?",
            "none",
            "no_call",
            "no call",
            "uncalled",
            "unknown",
            "missing",
            "not called",
            "failed",
        ]
        .map(str::to_owned)
        .to_vec();
        for half in [
            "Indeterminate",
            "N/A",
            "?",
            ".",
            "na",
            "none",
            "unknown",
            "missing",
            "",
            // A text that is no allele name by the gene's grammar.
            "*?",
            "*Unknown",
            "*.",
            "*",
            "4",
            "*4|*5",
            "* 4",
        ] {
            results.push(format!("{own}/{half}"));
            results.push(format!("{half}/{own}"));
        }
        results.push(format!("{own}/{own}/{own}"));
        results.push(own.to_owned());
        results.push(format!("{own};{own}/{own}"));
        // An HLA name of one field: PharmCAT answers for two.
        if gene != "CYP2D6" {
            results.push("*07/*08".to_owned());
            results.push(format!("{own}/*07"));
        }
        // A name of another kind of gene.
        results.push(if gene == "CYP2D6" {
            "4/4".to_owned()
        } else {
            "*57:01/*x".to_owned()
        });
        for result in results {
            let rows = rows(gene, &result);
            if rows.len() != 1 || !rows[0].malformed || step36_row(&rows, gene) != Step36::Conflict
            {
                passed.push(format!("{gene} {result:?}"));
            }
        }
    }
    assert!(passed.is_empty(), "{passed:#?}");
}
