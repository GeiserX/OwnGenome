//! The PGx, HLA and mitochondrial sections of the reports (og report
//! render), and the summary data they show (og summary collect), on
//! synthetic inputs. These are the checks of the old
//! tests/test_hla_report.py and tests/test_mito_extended.py, and the rules
//! of the CYP2D6 verdict line and the KIR block.
//!
//! Each detector is shown red: the table checks on a planted bad table, the
//! derivations on a swapped allele, the report lines on the summary without
//! the input that makes them.

use std::fs;
use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::sections::{hla, pgx};
use og_render::{html, text};
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps, loads};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// A fresh scratch folder for one test.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-render-pgx-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).expect("scratch folder");
    d
}

/// og summary collect on one sample folder, every section, with ASSETS.
fn collect_with(sample: &str, dir: &Path, assets: &Path) -> String {
    let input = Input {
        sample: sample.to_owned(),
        sample_dir: dir.display().to_string(),
        declared_sex: None,
        assets: assets.display().to_string(),
        group: Group::All,
        tables: root().join("bin").display().to_string(),
    };
    let v = post::collect(&input).expect("a summary");
    dumps(
        &v,
        &Dump {
            indent: Some(1),
            ..Dump::default()
        },
    )
    .expect("json")
}

fn collect(sample: &str, dir: &Path) -> String {
    collect_with(sample, dir, &root().join("assets"))
}

fn reports(json: &str) -> (String, String) {
    let s = Summary::parse(json).expect("a summary");
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

/// `doc[a][b]...`, or `Null` where a key is missing.
fn at<'a>(doc: &'a Value, path: &[&str]) -> &'a Value {
    let mut v = doc;
    for k in path {
        v = match v {
            Value::Object(o) => o.get(*k).unwrap_or(&Value::Null),
            _ => &Value::Null,
        };
    }
    v
}

fn s(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

/// The errors og dev schema finds in a summary.
fn schema_errors(json: &str) -> Vec<String> {
    let schema = loads(
        &fs::read_to_string(root().join("tests/schema/summary.schema.json")).expect("schema"),
    )
    .expect("schema json");
    og_dev::schema::validate(&schema, &loads(json).expect("summary json")).expect("a schema")
}

// --- HLA ------------------------------------------------------------------------------

const COLUMNS: [&str; 6] = [
    "allele",
    "kind",
    "association",
    "pmids",
    "citation",
    "context",
];
const REQUIRED: [&str; 14] = [
    "A*31:01",
    "B*15:02",
    "B*57:01",
    "B*58:01",
    "B*27",
    "C*06:02",
    "DQB1*06:02",
    "DRB1*15:01",
    "DRB1*01:01",
    "DRB1*04:01",
    "DRB1*04:04",
    "DRB1*04:05",
    "DRB1*04:08",
    "DRB1*14:02",
];

/// `[A-Z]+[0-9]?\*[0-9]{2}(:[0-9]{2,3})?`: an allele group at a field
/// boundary.
fn allele_group(a: &str) -> bool {
    let Some((gene, fields)) = a.split_once('*') else {
        return false;
    };
    let letters = gene.trim_end_matches(|c: char| c.is_ascii_digit());
    let digits = gene.len() - letters.len();
    let f: Vec<&str> = fields.split(':').collect();
    !letters.is_empty()
        && letters.chars().all(|c| c.is_ascii_uppercase())
        && digits <= 1
        && f[0].len() == 2
        && f.iter()
            .all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit()))
        && match f.len() {
            1 => true,
            2 => (2..=3).contains(&f[1].len()),
            _ => false,
        }
}

/// Every schema problem of an allele table.
fn table_errors(text: &str) -> Vec<String> {
    let (mut errs, mut head, mut seen) = (Vec::new(), None::<Vec<String>>, Vec::<String>::new());
    for (n, line) in text.lines().enumerate().map(|(i, l)| (i + 1, l)) {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if head.is_none() {
            if c != COLUMNS {
                errs.push(format!("header {c:?}"));
            }
            head = Some(c.iter().map(|x| (*x).to_owned()).collect());
            continue;
        }
        if c.len() != COLUMNS.len() {
            errs.push(format!("line {n}: {} columns", c.len()));
            continue;
        }
        let (allele, kind, assoc, pmids, cite) = (c[0], c[1], c[2], c[3], c[4]);
        if !allele_group(allele) {
            errs.push(format!("line {n}: allele {allele:?}"));
        }
        if !matches!(kind, "drug" | "drug-limited" | "disease") {
            errs.push(format!("line {n}: kind {kind:?}"));
        }
        if assoc.trim().is_empty() {
            errs.push(format!("line {n}: no association"));
        }
        if pmids.is_empty()
            || !pmids
                .split(',')
                .all(|p| !p.is_empty() && p.chars().all(|c| c.is_ascii_digit()))
        {
            errs.push(format!("line {n}: pmids {pmids:?}"));
        }
        if cite.trim().is_empty() {
            errs.push(format!("line {n}: no citation"));
        }
        // The context is optional; when given it names its own source.
        let context = c[5];
        let sourced = context.is_empty() || (context.ends_with(").") && context.contains(" ("));
        if !sourced {
            errs.push(format!("line {n}: context {context:?} names no source"));
        }
        if seen.iter().any(|x| x == allele) {
            errs.push(format!("line {n}: duplicate {allele}"));
        }
        seen.push(allele.to_owned());
    }
    errs.extend(
        REQUIRED
            .iter()
            .filter(|a| !seen.iter().any(|x| x == *a))
            .map(|a| format!("missing {a}")),
    );
    errs
}

/// One allele of a T1K row: (allele, quality), or `None` for T1K's
/// one-allele row.
type Pair<'a> = Option<(&'a str, i32)>;

/// T1K's genotype TSV.
fn t1k(rows: &[(&str, &str, i32, Pair<'_>)]) -> String {
    rows.iter()
        .map(|(gene, a1, q1, two)| match two {
            None => format!("{gene}\t1\t{a1}\t30\t{q1}\t.\t0\t-1\n"),
            Some((a2, q2)) => format!("{gene}\t2\t{a1}\t30\t{q1}\t{a2}\t20\t{q2}\n"),
        })
        .collect()
}

/// The summary of a sample folder that holds only T1K's genotype TSV.
fn hla_summary(work: &Path, name: &str, rows: &[(&str, &str, i32, Pair<'_>)]) -> String {
    let d = work.join(name).join("S");
    fs::create_dir_all(d.join("hla_t1k")).expect("folder");
    fs::write(d.join("hla_t1k/S_hla_genotype.tsv"), t1k(rows)).expect("t1k");
    collect("S", &d)
}

fn coeliac(json: &str) -> Value {
    at(
        &loads(json).expect("json"),
        &["sections", "hla", "data", "derived", "coeliac"],
    )
    .clone()
}

fn reason_of(json: &str, allele: &str) -> String {
    let v = loads(json).expect("json");
    let Value::Array(rows) = at(&v, &["sections", "hla", "data", "derived", "alleles"]) else {
        panic!("no allele table");
    };
    rows.iter()
        .find(|r| s(at(r, &["allele"])) == allele)
        .map(|r| s(at(r, &["reason"])).to_owned())
        .unwrap_or_default()
}

fn state_of(json: &str, allele: &str) -> String {
    let v = loads(json).expect("json");
    let Value::Array(rows) = at(&v, &["sections", "hla", "data", "derived", "alleles"]) else {
        panic!("no allele table");
    };
    rows.iter()
        .find(|r| s(at(r, &["allele"])) == allele)
        .map(|r| s(at(r, &["state"])).to_owned())
        .unwrap_or_default()
}

/// The table's association text of `allele`.
fn association(table: &str, allele: &str) -> String {
    table
        .lines()
        .find(|l| l.split('\t').next() == Some(allele))
        .and_then(|l| l.split('\t').nth(2))
        .unwrap_or_default()
        .to_owned()
}

#[test]
fn the_drug_reaction_rows_name_every_cpic_drug_and_no_ancestry_limit() {
    // CPIC (Phillips 2018, PMID 29392710; Karnes 2021, PMID 32779747) applies
    // to any carrier: B*15:02 covers carbamazepine, oxcarbazepine, phenytoin
    // and fosphenytoin, A*31:01 carbamazepine. The discovery cohort is
    // context, not a limit on who is at risk.
    let table = fs::read_to_string(root().join("bin/hla_alleles.tsv")).expect("table");
    let b1502 = association(&table, "B*15:02");
    for drug in [
        "carbamazepine",
        "oxcarbazepine",
        "phenytoin",
        "fosphenytoin",
    ] {
        assert!(b1502.contains(drug), "B*15:02 names {drug}: {b1502}");
    }
    let a3101 = association(&table, "A*31:01");
    assert!(a3101.contains("carbamazepine"), "{a3101}");
    for (allele, text) in [("B*15:02", &b1502), ("A*31:01", &a3101)] {
        assert!(
            text.contains("any carrier")
                && !text.ends_with(" in Han Chinese")
                && !text.ends_with(" in Europeans"),
            "{allele}: {text}"
        );
    }
}

#[test]
fn the_hla_allele_table_passes_its_schema_and_each_planted_problem_is_caught() {
    let good = fs::read_to_string(root().join("bin/hla_alleles.tsv")).expect("table");
    assert_eq!(table_errors(&good), Vec::<String>::new());
    for (what, bad) in [
        ("a wrong kind", good.replacen("\tdrug\t", "\tdrugs\t", 1)),
        (
            "a PubMed id that is not a number",
            good.replace("\t18256392,", "\tPMID18256392,"),
        ),
        (
            "a duplicate allele",
            format!("{good}B*27\tdisease\tx\t1\ty\t\n"),
        ),
        (
            "a missing required allele",
            good.replace("C*06:02\t", "C*07:02\t"),
        ),
        (
            "a context with no source",
            good.replace(" (Kadotani 1998, Genome Res).", "."),
        ),
        (
            "a three-field allele",
            good.replace("B*58:01\t", "B*58:01:01\t"),
        ),
    ] {
        assert!(!table_errors(&bad).is_empty(), "not caught: {what}");
    }
    // og summary collect reads the same rows, in order; a `drug-limited`
    // row only when T1K may have called it (not here).
    let work = scratch("table");
    let json = hla_summary(
        &work,
        "table",
        &[("HLA-B", "B*57:01:01", 40, Some(("B*08:01:01", 40)))],
    );
    let v = loads(&json).expect("json");
    let Value::Array(rows) = at(&v, &["sections", "hla", "data", "derived", "alleles"]) else {
        panic!("no allele table");
    };
    let got: Vec<&str> = rows.iter().map(|r| s(at(r, &["allele"]))).collect();
    let want: Vec<&str> = good
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .skip(1)
        .filter(|l| l.split('\t').nth(1) != Some("drug-limited"))
        .map(|l| l.split('\t').next().unwrap_or(""))
        .collect();
    assert_eq!(got, want);
    let _ = fs::remove_dir_all(work);
}

/// A carrier of B*15:11, an HLA-B75 allele CPIC lists with carbamazepine
/// on limited evidence, gets a `drug-limited` row that the summary schema
/// accepts.
#[test]
fn a_b75_carrier_summary_passes_the_schema() {
    let work = scratch("b75");
    let json = hla_summary(
        &work,
        "b1511",
        &[("HLA-B", "B*15:11:01", 40, Some(("B*07:02:01", 40)))],
    );
    assert_eq!(state_of(&json, "B*15:11"), "present");
    let v = loads(&json).expect("json");
    let Value::Array(rows) = at(&v, &["sections", "hla", "data", "derived", "alleles"]) else {
        panic!("no allele table");
    };
    let row = rows
        .iter()
        .find(|r| s(at(r, &["allele"])) == "B*15:11")
        .expect("a B*15:11 row");
    assert_eq!(s(at(row, &["kind"])), "drug-limited");
    assert_eq!(schema_errors(&json), Vec::<String>::new());
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_coeliac_dq_types_and_the_dqb1_02_dose_follow_the_alleles() {
    let work = scratch("coeliac");
    let cis = hla_summary(
        &work,
        "cis",
        &[
            ("HLA-DQA1", "DQA1*05:01:01", 40, Some(("DQA1*01:01:01", 40))),
            ("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*05:01:01", 40))),
            ("HLA-DRB1", "DRB1*03:01:01", 40, Some(("DRB1*01:01:01", 40))),
            ("HLA-B", "B*57:01:01", 40, Some(("B*08:01:01", 40))),
        ],
    );
    let c = coeliac(&cis);
    assert_eq!(s(at(&c, &["status"])), "derived");
    assert_eq!(s(at(&c, &["dq2_5"])), "present");
    assert!(
        s(at(&c, &["dq2_5_phase"])).starts_with("likely cis"),
        "{c:?}"
    );
    assert_eq!(
        (s(at(&c, &["dq2_2"])), s(at(&c, &["dq8"]))),
        ("absent", "absent")
    );
    assert_eq!(at(&c, &["dqb1_02_dose"]), &Value::Int(1));
    assert_eq!(at(&c, &["dqa1_05_dose"]), &Value::Int(1));
    assert_eq!(schema_errors(&cis), Vec::<String>::new());
    let trans = coeliac(&hla_summary(
        &work,
        "trans",
        &[
            ("HLA-DQA1", "DQA1*05:05:01", 40, Some(("DQA1*02:01:01", 40))),
            ("HLA-DQB1", "DQB1*03:01:01", 40, Some(("DQB1*02:02:01", 40))),
            ("HLA-DRB1", "DRB1*11:01:01", 40, Some(("DRB1*07:01:01", 40))),
        ],
    ));
    assert_eq!(s(at(&trans, &["dq2_5"])), "present");
    assert!(s(at(&trans, &["dq2_5_phase"])).starts_with("possible trans"));
    assert_eq!(s(at(&trans, &["dq2_2"])), "present");
    let dq22 = coeliac(&hla_summary(
        &work,
        "dq22",
        &[
            ("HLA-DQA1", "DQA1*02:01:01", 40, Some(("DQA1*01:02:01", 40))),
            ("HLA-DQB1", "DQB1*02:02:01", 40, Some(("DQB1*06:02:01", 40))),
        ],
    ));
    assert_eq!(
        (
            s(at(&dq22, &["dq2_5"])),
            s(at(&dq22, &["dq2_2"])),
            s(at(&dq22, &["dq8"]))
        ),
        ("absent", "present", "absent")
    );
    assert_eq!(at(&dq22, &["dq2_5_phase"]), &Value::Null);
    // DQ2.2 is DQA1*02 with any DQB1*02, not only DQB1*02:02.
    let dq22b = coeliac(&hla_summary(
        &work,
        "dq22b",
        &[
            ("HLA-DQA1", "DQA1*02:01:01", 40, Some(("DQA1*01:02:01", 40))),
            ("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*06:02:01", 40))),
        ],
    ));
    assert_eq!(
        (s(at(&dq22b, &["dq2_5"])), s(at(&dq22b, &["dq2_2"]))),
        ("absent", "present")
    );
    // The alpha half of DQ2.5 alone: every named type is absent, so the
    // DQA1*05 dose is the only line that shows it.
    let half = hla_summary(
        &work,
        "half",
        &[
            ("HLA-DQA1", "DQA1*05:05:01", 40, Some(("DQA1*01:02:01", 40))),
            ("HLA-DQB1", "DQB1*03:01:01", 40, Some(("DQB1*06:02:01", 40))),
        ],
    );
    let h = coeliac(&half);
    assert_eq!(
        (
            s(at(&h, &["dq2_5"])),
            s(at(&h, &["dq2_2"])),
            s(at(&h, &["dq8"]))
        ),
        ("absent", "absent", "absent")
    );
    assert_eq!(at(&h, &["dqb1_02_dose"]), &Value::Int(0));
    assert_eq!(at(&h, &["dqa1_05_dose"]), &Value::Int(1));
    assert_eq!(schema_errors(&half), Vec::<String>::new());
    let (txt, page) = reports(&half);
    let w = "DQA1*05 copies: 1 (the other half of DQ2.5; DQA1*05 alone is common and carries little risk)";
    assert!(txt.contains(w), "{txt}");
    assert!(page.contains(&og_render::escape::e(w).into_owned()));
    let dq8 = coeliac(&hla_summary(
        &work,
        "dq8",
        &[
            ("HLA-DQA1", "DQA1*03:01:01", 40, Some(("DQA1*01:01:01", 40))),
            ("HLA-DQB1", "DQB1*03:02:01", 40, Some(("DQB1*05:01:01", 40))),
        ],
    ));
    assert_eq!(
        (s(at(&dq8, &["dq8"])), s(at(&dq8, &["dq2_5"]))),
        ("present", "absent")
    );
    assert_eq!(at(&dq8, &["dqb1_02_dose"]), &Value::Int(0));
    // Red control: DQA1*05:01 swapped for DQA1*01:01, so no DQ2.5.
    let red = coeliac(&hla_summary(
        &work,
        "red",
        &[
            ("HLA-DQA1", "DQA1*01:01:01", 40, Some(("DQA1*01:02:01", 40))),
            ("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*05:01:01", 40))),
            ("HLA-DRB1", "DRB1*03:01:01", 40, Some(("DRB1*01:01:01", 40))),
        ],
    ));
    assert_eq!(s(at(&red, &["dq2_5"])), "absent");
    assert_eq!(at(&red, &["dq2_5_phase"]), &Value::Null);
    let low = coeliac(&hla_summary(
        &work,
        "low",
        &[
            ("HLA-DQA1", "DQA1*05:01:01", 0, Some(("DQA1*01:01:01", 40))),
            ("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*05:01:01", 40))),
        ],
    ));
    assert_eq!(s(at(&low, &["status"])), "not_determined");
    assert_eq!(at(&low, &["dq2_5"]), &Value::Null);
    assert!(s(at(&low, &["reason"])).contains("HLA-DQA1 low confidence"));
    assert_eq!(at(&low, &["dqb1_02_dose"]), &Value::Int(1));
    let two = coeliac(&hla_summary(
        &work,
        "two",
        &[("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*02:02:01", 40)))],
    ));
    assert_eq!(at(&two, &["dqb1_02_dose"]), &Value::Int(2));
    let hom = coeliac(&hla_summary(
        &work,
        "hom",
        &[("HLA-DQB1", "DQB1*02:01:01", 40, None)],
    ));
    assert_eq!(
        pycompat::value::get(&hom, "dqb1_02_dose").unwrap(),
        Some(&Value::Null),
        "T1K's single allele requires an explicit unknown dose"
    );
    assert_eq!(s(at(&hom, &["reason"])), "HLA-DQA1 not typed");
    assert_eq!(at(&hom, &["dqa1_05_dose"]), &Value::Null);
    assert_eq!(at(&hom, &["dqa1_05"]), &Value::Null);
    // One reported DQA1*05 allele with no DQB1*02: the second copy is not
    // resolved, so the dose stays unknown, but DQA1*05 is there.
    let single = hla_summary(
        &work,
        "single05",
        &[
            ("HLA-DQA1", "DQA1*05:05:01", 40, None),
            ("HLA-DQB1", "DQB1*03:01:01", 40, Some(("DQB1*06:02:01", 40))),
        ],
    );
    let one = coeliac(&single);
    assert_eq!(at(&one, &["dqa1_05_dose"]), &Value::Null);
    assert_eq!(s(at(&one, &["dqa1_05"])), "present");
    assert_eq!(at(&one, &["dqb1_02_dose"]), &Value::Int(0));
    assert_eq!(schema_errors(&single), Vec::<String>::new());
    let (txt, page) = reports(&single);
    let w = "DQA1*05 copies: at least 1, the other copy not resolved (the other half of DQ2.5; DQA1*05 alone is common and carries little risk)";
    assert!(txt.contains(w), "{txt}");
    assert!(page.contains(&og_render::escape::e(w).into_owned()));
    // One reported allele that is not DQA1*05 says nothing of the other copy.
    let other = coeliac(&hla_summary(
        &work,
        "single01",
        &[("HLA-DQA1", "DQA1*01:02:01", 40, None)],
    ));
    assert_eq!(at(&other, &["dqa1_05_dose"]), &Value::Null);
    assert_eq!(s(at(&other, &["dqa1_05"])), "uncertain");
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_allele_table_reads_present_absent_uncertain_and_not_determined() {
    let work = scratch("alleles");
    let cis = hla_summary(
        &work,
        "cis",
        &[("HLA-B", "B*57:01:01", 40, Some(("B*08:01:01", 40)))],
    );
    assert_eq!(state_of(&cis, "B*57:01"), "present");
    let b7 = hla_summary(
        &work,
        "b7",
        &[("HLA-B", "B*07:02:01", 40, Some(("B*08:01:01", 40)))],
    );
    assert_eq!(state_of(&b7, "B*57:01"), "absent");
    assert_eq!(state_of(&b7, "B*58:01"), "absent");
    let one = "T1K reported one allele type: homozygous, or a second copy not detected";
    assert_eq!(reason_of(&b7, "B*57:01"), "", "two alleles need no reason");
    let single = hla_summary(&work, "single", &[("HLA-B", "B*07:02:01", 40, None)]);
    assert_eq!(state_of(&single, "B*57:01"), "uncertain");
    assert_eq!(reason_of(&single, "B*57:01"), one);
    // Both reports say why, and the locus line shows the one-allele state:
    // for HLA-B without step 36's table, as the reason it is not passed on.
    let (txt, page) = reports(&single);
    for w in [
        "B*07:02:01 (quality 40); T1K reports one allele: homozygous or a missing second copy, not passed to PharmCAT",
        &format!("B*57:01 uncertain ({one}): abacavir hypersensitivity"),
    ] {
        assert!(txt.contains(w), "text: {w}\n{txt}");
        assert!(
            page.contains(&og_render::escape::e(w).into_owned()),
            "HTML: {w}"
        );
    }
    // Another locus says it on the locus line itself.
    let single_c = hla_summary(&work, "single-c", &[("HLA-C", "C*07:02:01", 40, None)]);
    let (txt, page) = reports(&single_c);
    let w = "C*07:02:01 (quality 40); one allele type reported (homozygous or a copy not detected)";
    assert!(txt.contains(w), "text: {w}\n{txt}");
    assert!(
        page.contains(&og_render::escape::e(w).into_owned()),
        "HTML: {w}"
    );
    let tied = hla_summary(
        &work,
        "single-tied",
        &[("HLA-B", "B*57:03:01,B*57:01:01", 40, None)],
    );
    assert_eq!(state_of(&tied, "B*57:01"), "uncertain");
    assert_eq!(
        reason_of(&tied, "B*57:01"),
        format!("tied candidates or a null or questionable-expression form fit; {one}")
    );
    let single = hla_summary(&work, "single-risk", &[("HLA-B", "B*57:01:01", 40, None)]);
    assert_eq!(state_of(&single, "B*57:01"), "present");
    assert_eq!(reason_of(&single, "B*57:01"), "");
    assert_eq!(state_of(&single, "B*58:01"), "uncertain");
    assert_eq!(reason_of(&single, "B*58:01"), one);
    let grp = hla_summary(
        &work,
        "b27",
        &[
            (
                "HLA-B",
                "B*27:05:02",
                40,
                Some(("B*57:03:01,B*57:01:01", 40)),
            ),
            ("HLA-C", "C*06:02:01", 0, Some(("C*07:01:01", 40))),
        ],
    );
    assert_eq!(state_of(&grp, "B*27"), "present");
    assert_eq!(state_of(&grp, "B*57:01"), "uncertain");
    // C*06:02 has quality 0 and C*07:01 quality 40: the good allele does
    // not carry C*06:02 and the weak one leaves it open.
    assert_eq!(state_of(&grp, "C*06:02"), "uncertain");
    assert_eq!(state_of(&grp, "DQB1*06:02"), "not_determined");
    let _ = fs::remove_dir_all(work);
}

#[test]
fn a_b27_row_names_its_subtype_and_qualifies_b27_06_and_b27_09() {
    let work = scratch("b27-subtype");
    let row = |name: &str, first: &str| {
        let json = hla_summary(
            &work,
            name,
            &[("HLA-B", first, 40, Some(("B*08:01:01", 40)))],
        );
        assert_eq!(schema_errors(&json), Vec::<String>::new());
        assert_eq!(state_of(&json, "B*27"), "present", "{name}");
        let (txt, page) = reports(&json);
        let line = txt
            .lines()
            .find(|l| l.contains("B*27 present"))
            .unwrap_or_else(|| panic!("{name}: no B*27 line: {txt}"))
            .trim()
            .to_owned();
        assert!(page.contains("B*27 present ("), "{name}: HTML");
        line
    };
    let cite = "ankylosing spondylitis (Brewerton 1973, Lancet; Schlosstein 1973, N Engl J Med)";
    // B*27:05 carries the association: the subtype is shown, no caveat.
    assert_eq!(
        row("b2705", "B*27:05:02"),
        format!("B*27 present (B*27:05): {cite}")
    );
    // B*27:09 and B*27:06 showed little or no association.
    assert_eq!(
        row("b2709", "B*27:09:01"),
        format!(
            "B*27 present (B*27:09): {cite}; B*27:09 showed little or no association with ankylosing spondylitis in the populations studied (D'Amato 1995, Eur J Immunol)"
        )
    );
    // A tie that includes one names both and keeps the caveat.
    assert_eq!(
        row("tie", "B*27:05:02,B*27:06:01"),
        format!(
            "B*27 present (B*27:05, B*27:06): {cite}; B*27:06 showed little or no association with ankylosing spondylitis in the populations studied (L\u{f3}pez-Larrea 1995, Tissue Antigens)"
        )
    );
    // Beside a partner of quality 0, or with no second allele reported, the
    // caveat stays, but it must not read as an all-clear: the line says the
    // other allele could be an associated subtype. The weak partner's own
    // subtype is not named.
    for (name, allele, partner) in [
        ("b2709-weak", "B*27:09:01", Some(("B*27:05:02", 0))),
        ("b2706-weak", "B*27:06:01", Some(("B*08:01:01", 0))),
        ("b2709-one", "B*27:09:01", None),
    ] {
        let json = hla_summary(&work, name, &[("HLA-B", allele, 40, partner)]);
        assert_eq!(schema_errors(&json), Vec::<String>::new());
        let subtype = &allele[..7];
        let (txt, page) = reports(&json);
        let line = txt
            .lines()
            .find(|l| l.contains("B*27 present"))
            .expect("a B*27 line");
        assert!(
            line.contains(&format!("({subtype})"))
                && line.contains(&format!("{subtype} showed little or no association")),
            "{name}: {line}"
        );
        let open = "; the other HLA-B allele is unresolved and could be an associated B*27 subtype";
        assert!(line.contains(open), "{name}: {line}");
        assert!(page.contains(open), "{name}: HTML");
    }
    let _ = fs::remove_dir_all(work);
}

#[test]
fn one_t1k_allele_of_hla_b_says_why_it_is_not_passed_to_pharmcat() {
    let work = scratch("hla-one");
    let json = hla_summary(&work, "one", &[("HLA-B", "B*07:02:01", 40, None)]);
    assert_eq!(schema_errors(&json), Vec::<String>::new());
    let (txt, page) = reports(&json);
    let want =
        "; T1K reports one allele: homozygous or a missing second copy, not passed to PharmCAT";
    assert!(txt.contains(want), "{txt}");
    assert!(page.contains(want), "HTML");
    let _ = fs::remove_dir_all(work);
}

#[test]
fn a_good_risk_allele_stays_present_beside_a_low_confidence_partner() {
    // T1K typed B*57:01:01 with quality 60 and the other HLA-B allele with
    // quality 0. T1K's authors say to ignore the weak allele, not the gene,
    // and one copy of B*57:01 is enough to be positive: the row is
    // present, naming the weak partner. HLA-B stays withheld from PharmCAT.
    let work = scratch("weak-partner");
    let weak = hla_summary(
        &work,
        "weak-partner",
        &[("HLA-B", "B*57:01:01", 60, Some(("B*07:02:01", 0)))],
    );
    assert_eq!(state_of(&weak, "B*57:01"), "present");
    assert_eq!(
        reason_of(&weak, "B*57:01"),
        "other HLA-B allele low confidence (T1K quality 0)"
    );
    // A good allele that is not the group leaves it uncertain, not absent.
    assert_eq!(state_of(&weak, "B*58:01"), "uncertain");
    assert_eq!(
        reason_of(&weak, "B*58:01"),
        "other HLA-B allele low confidence (T1K quality 0)"
    );
    // The reason gives the weak partner's own quality, here below 0.
    let negative = hla_summary(
        &work,
        "weak-negative",
        &[("HLA-B", "B*57:01:01", 60, Some(("B*07:02:01", -1)))],
    );
    assert_eq!(state_of(&negative, "B*57:01"), "present");
    assert_eq!(
        reason_of(&negative, "B*57:01"),
        "other HLA-B allele low confidence (T1K quality -1)"
    );
    // Both alleles weak: nothing to judge on, still not determined.
    let none = hla_summary(
        &work,
        "weak-both",
        &[("HLA-B", "B*57:01:01", 0, Some(("B*07:02:01", 0)))],
    );
    assert_eq!(state_of(&none, "B*57:01"), "not_determined");
    let v = loads(&weak).expect("json");
    let Value::Array(loci) = at(&v, &["sections", "hla", "data", "loci"]) else {
        panic!("no loci");
    };
    let b = loci
        .iter()
        .find(|l| s(at(l, &["gene"])) == "HLA-B")
        .expect("HLA-B");
    assert_eq!(at(b, &["withheld_from_pharmcat"]), &Value::Bool(true));
    let _ = fs::remove_dir_all(work);
}

#[test]
fn both_reports_show_the_hla_rows_the_derived_lines_and_the_note() {
    let work = scratch("hla-report");
    let many: Vec<String> = (1..=12).map(|i| format!("DRB5*01:{i:02}")).collect();
    let many = many.join(",");
    let cap = hla_summary(
        &work,
        "cap",
        &[
            ("HLA-DRB5", &many, 0, None),
            ("HLA-HFE", "HFE*001:01", 40, Some(("HFE*002:01", 40))),
            ("HLA-DQA1", "DQA1*05:01:01", 40, Some(("DQA1*01:01:01", 40))),
            ("HLA-DQB1", "DQB1*02:01:01", 40, Some(("DQB1*05:01:01", 40))),
            ("HLA-B", "B*57:01:01", 40, Some(("B*08:01:01", 40))),
        ],
    );
    let v = loads(&cap).expect("json");
    let Value::Array(loci) = at(&v, &["sections", "hla", "data", "loci"]) else {
        panic!("no loci");
    };
    let drb5 = loci
        .iter()
        .find(|l| s(at(l, &["gene"])) == "HLA-DRB5")
        .expect("DRB5");
    assert_eq!(
        at(drb5, &["alleles"]),
        &Value::Array(vec![Value::Str("DRB5*01:01,DRB5*01:02,DRB5*01:03".into())])
    );
    assert_eq!(
        at(drb5, &["candidates"]),
        &Value::Array(vec![Value::Int(12)])
    );
    let hfe = loci
        .iter()
        .find(|l| s(at(l, &["gene"])) == "HLA-HFE")
        .expect("HFE");
    assert!(
        s(at(hfe, &["label"])).starts_with("T1K sequence allele, not the HFE C282Y/H63D genotype")
    );
    assert_eq!(schema_errors(&cap), Vec::<String>::new());
    let (txt, page) = reports(&cap);
    assert!(
        txt.contains("HLA-DRB5 no confident call (12 candidates, quality 0); low confidence"),
        "{txt}"
    );
    assert!(!txt.contains("DRB5*01:04") && !page.contains("DRB5*01:04"));
    assert!(page.contains("no confident call (12 candidates, quality 0)"));
    assert_eq!(txt.matches("not the HFE C282Y/H63D genotype").count(), 1);
    assert_eq!(page.matches("not the HFE C282Y/H63D genotype").count(), 1);
    let want = [
        "Coeliac DQ: DQ2.5 present, phase unknown (HLA-DRB1 not typed); DQ2.2 absent; DQ8 absent",
        "DQB1*02 copies: 1",
        "DQA1*05 copies: 1 (the other half of DQ2.5; DQA1*05 alone is common and carries little risk)",
        "B*57:01 present: abacavir hypersensitivity; flucloxacillin liver injury (rare even in carriers; routine testing before flucloxacillin is not recommended)",
        "C*06:02 not determined (HLA-C not typed)",
    ];
    for w in want {
        assert!(txt.contains(w), "text: {w}");
        assert!(
            page.contains(&og_render::escape::e(w).into_owned()),
            "HTML: {w}"
        );
    }
    assert!(txt.contains("not a diagnosis"));
    let note = og_render::notes::HLA_DERIVED_NOTE;
    assert!(page.contains(&format!(
        "<p class=\"caveat\">{}</p>",
        og_render::escape::e(note)
    )));
    // No clinical advice in the derived lines or the note.
    let advice = |t: &str| {
        let t = t.to_lowercase();
        ["you should", "you must", "consult", "treat"]
            .iter()
            .any(|w| t.contains(w))
    };
    let derived = hla::hla_derived_lines(Some(at(&v, &["sections", "hla", "data", "derived"])))
        .expect("lines");
    assert!(!advice(&format!("{} {note}", derived.join(" "))));
    assert!(
        advice("you should consult"),
        "red control of the advice check"
    );
    // Red control: without T1K's table the section is not run, and neither
    // report prints a derived line.
    let none = collect("S", &work.join("none"));
    let (txt, page) = reports(&none);
    assert!(!txt.contains("Coeliac DQ") && !page.contains("Coeliac DQ"));
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_hla_note_asks_for_a_clinical_test_before_a_drug_and_for_transplant_matching() {
    let work = scratch("hla-confirm");
    let cap = hla_summary(
        &work,
        "cap",
        &[("HLA-B", "B*57:01:01", 40, Some(("B*08:01:01", 40)))],
    );
    let (txt, page) = reports(&cap);
    let want = "Before starting a drug linked to an HLA allele, confirm the allele, present or absent, with a clinical HLA test. Transplant matching needs clinical HLA typing.";
    assert!(txt.contains(want), "{txt}");
    assert!(page.contains(&og_render::escape::e(want).into_owned()));
}

/// DQB1*06:02 is common and narcolepsy rare: a present line says so, with
/// its source; an absent line does not.
#[test]
fn a_present_dqb1_0602_says_how_common_it_is() {
    let work = scratch("hla-dqb1-0602");
    let line = "DQB1*06:02 present: narcolepsy with cataplexy (Mignot 2001, Am J Hum Genet). \
                Common: about 12-38% of people carry it, depending on ancestry, and narcolepsy \
                with cataplexy affects about 0.02-0.18% of people, so most carriers never develop \
                it (Kadotani 1998, Genome Res).";
    let present = hla_summary(
        &work,
        "present",
        &[("HLA-DQB1", "DQB1*06:02:01", 40, Some(("DQB1*02:01:01", 40)))],
    );
    assert_eq!(schema_errors(&present), Vec::<String>::new());
    let (txt, page) = reports(&present);
    assert!(txt.contains(line), "text: {txt}");
    assert!(
        page.contains(&og_render::escape::e(line).into_owned()),
        "HTML"
    );
    let absent = hla_summary(
        &work,
        "absent",
        &[("HLA-DQB1", "DQB1*05:01:01", 40, Some(("DQB1*02:01:01", 40)))],
    );
    let (txt, _) = reports(&absent);
    assert!(
        txt.contains("DQB1*06:02 absent: narcolepsy with cataplexy (Mignot 2001, Am J Hum Genet)")
            && !txt.contains("12-38%"),
        "absent: no frequency line: {txt}"
    );
    let _ = fs::remove_dir_all(work);
}

/// The KIR block of the text report, as one string.
fn kir_block(txt: &str) -> String {
    let start = txt
        .find("  KIR genes (T1K, KIR=true):")
        .expect("a KIR block");
    let rest = &txt[start..];
    let end = rest.find("\n\n").unwrap_or(rest.len());
    rest[..end].to_owned()
}

#[test]
fn the_kir_block_lists_each_typed_gene_then_the_genes_with_no_allele() {
    let kir = loads(
        r#"{"reason": "", "typed": [{"gene": "KIR2DL1", "alleles": ["KIR2DL1*001", "KIR2DL1*002"],
            "quality": ["30", ""]}, {"gene": "KIR3DL2", "alleles": ["KIR3DL2*007"], "quality": [12, "x"]}],
            "not_called": ["KIR2DS1", "KIR3DS1"]}"#,
    )
    .expect("json");
    assert_eq!(
        hla::kir_lines(&kir).expect("lines"),
        [
            (
                "KIR2DL1".to_owned(),
                "KIR2DL1*001 (quality 30) / KIR2DL1*002".to_owned()
            ),
            ("KIR3DL2".to_owned(), "KIR3DL2*007 (quality 12)".to_owned()),
            (
                String::new(),
                "No allele called (absent, or too few reads): KIR2DS1, KIR3DS1".to_owned()
            ),
        ]
    );
    // A gene the summary marks low confidence says so, and a capped
    // quality-0 allele reads as no confident call.
    let weak = loads(
        r#"{"reason": "", "typed": [{"gene": "KIR3DL2", "alleles": ["KIR3DL2*001,KIR3DL2*002,KIR3DL2*003"],
            "quality": ["0"], "candidates": [5], "low_confidence": true}], "not_called": []}"#,
    )
    .expect("json");
    assert_eq!(
        hla::kir_lines(&weak).expect("lines"),
        [(
            "KIR3DL2".to_owned(),
            "no confident call (5 candidates, quality 0); low confidence (T1K quality 0 or below)"
                .to_owned()
        )]
    );
    let why = loads(r#"{"reason": "KIR=false", "typed": [], "not_called": ["X"]}"#).expect("json");
    assert_eq!(
        hla::kir_lines(&why).expect("lines"),
        [(String::new(), "KIR=false".to_owned())]
    );
    let summary = synthetic(&format!(
        r#""hla": {{"title": "HLA", "state": "ok", "source": "x", "file_date": null, "note": null,
            "data": {{"loci": [], "kir": {}}}}}"#,
        dumps(&kir, &Dump::default()).expect("json")
    ));
    let (txt, page) = reports(&summary);
    assert_eq!(
        kir_block(&txt),
        "  KIR genes (T1K, KIR=true):\n    KIR2DL1  KIR2DL1*001 (quality 30) / KIR2DL1*002\n    \
         KIR3DL2  KIR3DL2*007 (quality 12)\n    No allele called (absent, or too few reads): KIR2DS1, \
         KIR3DS1\n  KIR genotypes as T1K typed them. No step interprets them: they matter for transplant \
         matching and some immune conditions, not for drug guidance."
    );
    assert!(page.contains(
        "<span class=\"label\">KIR2DL1</span><span class=\"value\">KIR2DL1*001 (quality 30) / KIR2DL1*002</span>"
    ));
    assert!(page.contains(
        "<p class=\"note\">No allele called (absent, or too few reads): KIR2DS1, KIR3DS1</p>"
    ));
}

// --- CYP2D6 ---------------------------------------------------------------------------

/// A summary with the frame's keys and the sections and top-level keys of
/// `sections` (a JSON object body).
fn synthetic(sections: &str) -> String {
    synthetic_with(sections, r#""cyp2d6": null"#)
}

fn synthetic_with(sections: &str, top: &str) -> String {
    format!(
        r#"{{"schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": null}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": "IPD-IMGT/HLA 3.60"}},
 "manifest": [], "sections": {{{sections}}}, {top}, "not_run": [], "not_assessed": []}}"#
    )
}

#[test]
fn the_cyp2d6_verdict_line_says_where_the_call_went_and_why() {
    let c =
        |cons: &str| loads(&format!(r#"{{"calls": {{}}, "consensus": {cons}}}"#)).expect("json");
    assert_eq!(
        pgx::cyp2d6_verdict(&c(
            r#"{"result": "*1/*2", "passed_to_pharmcat": true, "reason": "pypgx and Cyrius agree"}"#
        ))
        .expect("line"),
        "*1/*2, passed to PharmCAT (pypgx and Cyrius agree)"
    );
    assert_eq!(
        pgx::cyp2d6_verdict(&c(r#"{"result": null, "passed_to_pharmcat": false}"#)).expect("line"),
        "?, not passed to PharmCAT (no reason given)"
    );
    assert_eq!(pgx::cyp2d6_verdict(&c("null")).expect("line"), "");
    let top = r#""cyp2d6": {"calls": {"PharmCAT": "*1/*4", "pypgx": "*1/*2", "Cyrius": null},
        "agree": false, "consensus": {"result": "*1/*4", "passed_to_pharmcat": false,
        "reason": "the callers disagree"}, "probable": null}"#;
    let (txt, page) = reports(&synthetic_with(
        r#""cpic": {"state": "ok", "data": {"undocumented_checked": true, "genes": [], "warnings": []}}"#,
        top,
    ));
    assert!(
        txt.contains(
            "  PharmCAT (step 36's call)  *1/*4\n  pypgx                      *1/*2\n  Cyrius                     not run\n  \
             pypgx and Cyrius agree: NO, review before acting on CYP2D6\n  \
             Step 36: *1/*4, not passed to PharmCAT (the callers disagree)\n"
        ),
        "{txt}"
    );
    assert!(page.contains(
        "<span class=\"label\">Step 36</span><span class=\"value\"><span class=\"badge badge-yellow\">*1/*4</span>"
    ));
    assert!(page.contains("<p class=\"note\">Not passed to PharmCAT: the callers disagree</p>"));
    // Red control: with no call and no verdict the text report has no block.
    let empty = r#""cyp2d6": {"calls": {"PharmCAT": null}, "agree": null, "consensus": null, "probable": null}"#;
    let (txt, _) = reports(&synthetic_with("", empty));
    assert!(!txt.contains("CYP2D6 across callers"));
    // A summary without the block (collected by part) shows none.
    let (txt, page) = reports(&synthetic(""));
    assert!(!txt.contains("CYP2D6 across callers") && !page.contains("CYP2D6 Across Callers"));
}

// --- mitochondrial variants --------------------------------------------------------

const EK_HEAD: &str = "\"Title\";\"5' breakpoint\";\"3' breakpoint\";\"Freq\";\"Freq For\";\"Freq Rev\";\
\"5' Blast\";\"3' Blast\";\"5' Depth\";\"3' Depth\";\"Repetition\"\n";

fn run_mito(verb: &str, args: &[&str]) -> u8 {
    let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    og_summary::mito::cli(Some(verb), &args, &mut Vec::new(), &mut Vec::new())
}

/// A sample folder with a chrM VCF of (pos, ref, alt, AF), and eKLIPse's
/// deletions and the idxstats when given.
fn mito_dir(
    work: &Path,
    name: &str,
    records: &[(u32, &str, &str, &str)],
    deletions: Option<&[(u32, u32, f64)]>,
    idxstats: Option<String>,
) -> PathBuf {
    let d = work.join(name);
    fs::create_dir_all(d.join("mito")).expect("folder");
    let mut vcf = "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        .to_owned();
    for (pos, r, a, af) in records {
        vcf += &format!("chrM\t{pos}\t.\t{r}\t{a}\t.\tPASS\t.\tGT:AF\t0/1:{af}\n");
    }
    fs::write(d.join(format!("mito/{name}_chrM_filtered.vcf.gz")), vcf).expect("vcf");
    if let Some(rows) = deletions {
        let mut csv = EK_HEAD.to_owned();
        for (b5, b3, lvl) in rows {
            let v = lvl.to_string().replace('.', ",");
            csv += &format!(
                "\"{name}\";\"{b5}\";\"{b3}\";\"{v}\";\"{v}\";\"{v}\";\"12\";\"14\";\"390.0\";\"402.0\";\"none\"\n"
            );
        }
        let p = work.join(format!("{name}_eklipse.csv"));
        fs::write(&p, csv).expect("csv");
        let out = d.join(format!("mito/{name}_chrM_deletions.tsv"));
        assert_eq!(
            run_mito(
                "deletions",
                &[
                    "--eklipse",
                    &p.display().to_string(),
                    "--out",
                    &out.display().to_string()
                ]
            ),
            0
        );
    }
    if let Some(text) = idxstats {
        let p = work.join(format!("{name}.idxstats"));
        fs::write(&p, text).expect("idxstats");
        let out = d.join(format!("mito/{name}_mtdna_copies.tsv"));
        assert_eq!(
            run_mito(
                "copies",
                &[
                    "--idxstats",
                    &p.display().to_string(),
                    "--out",
                    &out.display().to_string()
                ]
            ),
            0
        );
    }
    d
}

fn mito_data(json: &str) -> Value {
    at(&loads(json).expect("json"), &["sections", "mito", "data"]).clone()
}

fn idxstats(chrm: u64, per_chrom: u64) -> String {
    let mut s: String = (1..=22)
        .map(|i| format!("chr{i}\t50000000\t{per_chrom}\t0\n"))
        .collect();
    s += &format!("chrX\t156040895\t{per_chrom}\t0\nchrM\t16569\t{chrm}\t0\n*\t0\t0\t500\n");
    s
}

#[test]
fn the_mito_list_has_its_columns_an_id_on_every_row_and_its_first_rows() {
    let text = fs::read_to_string(root().join("assets/mito_confirmed.tsv")).expect("list");
    let errors = |t: &str| -> Vec<String> {
        let mut rows = t.lines().filter(|l| !l.starts_with('#'));
        let head = rows.next().unwrap_or("");
        let cols = [
            "kind",
            "pos",
            "end",
            "ref",
            "alt",
            "hgvs",
            "gene",
            "disease",
            "clinvar_id",
            "pmids",
            "heteroplasmy_note",
        ];
        if head.split('\t').collect::<Vec<_>>() != cols {
            return vec!["header".into()];
        }
        let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
        let mut out = Vec::new();
        for r in rows {
            let c: Vec<&str> = r.split('\t').collect();
            if c.len() != cols.len() {
                out.push(format!("{r}: columns"));
                continue;
            }
            let (cv, pm) = (!matches!(c[8], "" | "."), !matches!(c[9], "" | "."));
            if !cv && !pm {
                out.push(format!("{}: neither a ClinVar id nor a PubMed id", c[5]));
            }
            if cv && !digits(c[8]) {
                out.push(format!("{}: ClinVar id", c[5]));
            }
            if pm && !c[9].split(';').all(digits) {
                out.push(format!("{}: PubMed ids", c[5]));
            }
            if !matches!(c[0], "snv" | "deletion") {
                out.push(format!("{}: kind", c[5]));
            } else {
                let (p, e) = (c[1].parse::<u32>().ok(), c[2].parse::<u32>().ok());
                if !matches!((p, e), (Some(p), Some(e)) if 1 <= p && p <= e && e <= 16569) {
                    out.push(format!("{}: positions", c[5]));
                }
            }
        }
        out
    };
    assert_eq!(errors(&text), Vec::<String>::new());
    for want in [
        "m.3243A>G",
        "m.8344A>G",
        "m.11778G>A",
        "m.3460G>A",
        "m.14484T>C",
    ] {
        assert!(text.contains(&format!("\t{want}\t")), "{want}");
    }
    assert!(
        text.lines()
            .any(|l| l.starts_with("deletion\t8470\t13446\t"))
    );
    // LHON penetrance is incomplete and depends on sex, and smoking raises it
    // (GeneReviews NBK1174; Kirkman 2009): each LHON row's note says so.
    for want in ["m.11778G>A", "m.3460G>A", "m.14484T>C"] {
        let row = text
            .lines()
            .find(|l| l.contains(&format!("\t{want}\t")))
            .expect(want);
        let note = row.rsplit('\t').next().unwrap_or("");
        for part in [
            "about half of male",
            "about one in ten female",
            "Smoking and heavy alcohol raise the risk",
            "a father passes it to none",
        ] {
            assert!(note.contains(part), "{want}: {part} in {note}");
        }
    }
    let bad =
        format!("{text}snv\t3271\t3271\tT\tC\tm.3271T>C\tMT-TL1\tMELAS\t.\t.\tno id at all\n");
    assert!(
        errors(&bad)
            .iter()
            .any(|e| e.contains("neither a ClinVar id nor a PubMed id")),
        "red control: a planted row with neither id"
    );
}

#[test]
fn contaminated_mitochondrial_disease_hit_keeps_evidence_without_attribution() {
    let work = scratch("mito-contaminated");
    let d = mito_dir(&work, "SMIX", &[(3243, "A", "G", "0.10")], None, None);
    fs::write(
        d.join("mito/SMIX_haplocheck.txt"),
        "\"Sample\"\t\"Contamination Status\"\t\"Contamination Level\"\n\"SMIX\"\t\"YES\"\t\"0.10\"\n",
    )
    .unwrap();
    let json = collect("SMIX", &d);
    let (txt, page) = reports(&json);
    for report in [&txt, &page] {
        assert!(
            report.contains("origin unresolved (possible contamination)"),
            "{report}"
        );
        assert!(report.contains("AF 0.10"), "{report}");
    }
    assert!(
        txt.contains("Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): 0"),
        "{txt}"
    );
    assert!(page.contains("Listed mtDNA disease variants (short list; not a full screen)</span><span class=\"value\"><span class=\"badge badge-gray\">0<"), "{page}");
    for report in [&txt, &page] {
        assert!(
            report.contains("Other disease-causing mtDNA variants show only in the ClinVar pathogenic or likely pathogenic count"),
            "{report}"
        );
    }
}

#[test]
fn a_confirmed_variant_shows_with_its_level_in_the_summary_and_both_reports() {
    let work = scratch("confirmed");
    let d = mito_dir(
        &work,
        "S3243",
        &[
            (73, "A", "G", "1.00"),
            (3243, "A", "G", "0.12"),
            (16519, "T", "C", "0.998"),
        ],
        None,
        None,
    );
    fs::write(
        d.join("mito/S3243_haplocheck.txt"),
        "Sample\tContamination Status\tContamination Level\nS3243\tNO\t0.00\n",
    )
    .unwrap();
    let json = collect("S3243", &d);
    let data = mito_data(&json);
    let Value::Array(conf) = at(&data, &["confirmed"]) else {
        panic!("no confirmed list: {data:?}");
    };
    assert_eq!(conf.len(), 1);
    assert_eq!(s(at(&conf[0], &["hgvs"])), "m.3243A>G");
    assert_eq!(s(at(&conf[0], &["af"])), "0.12");
    let (txt, page) = reports(&json);
    assert!(
        txt.contains("m.3243A>G (MT-TL1)  AF 0.12  filter PASS  MELAS"),
        "{txt}"
    );
    assert!(page.contains(
        "Listed mtDNA disease variants (short list; not a full screen)</span><span class=\"value\"><span class=\"badge badge-yellow\">1<"
    ));
    assert!(page.contains("m.3243A&gt;G (MT-TL1)  AF 0.12"));
    // Red control: the same VCF without m.3243A>G lists none.
    let d = mito_dir(
        &work,
        "Snone",
        &[(73, "A", "G", "1.00"), (16519, "T", "C", "0.998")],
        None,
        None,
    );
    let json = collect("Snone", &d);
    assert_eq!(
        at(&mito_data(&json), &["confirmed"]),
        &Value::Array(Vec::new())
    );
    let (txt, _) = reports(&json);
    assert!(txt.contains("Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): 0"));
    // Without the list there is no count, only why.
    let no_assets = work.join("no-assets");
    fs::create_dir_all(&no_assets).expect("folder");
    let json = collect_with("Snone", &d, &no_assets);
    let data = mito_data(&json);
    assert_eq!(at(&data, &["confirmed"]), &Value::Null);
    assert!(s(at(&data, &["confirmed_note"])).contains("mito_confirmed.tsv is not in"));
    let (txt, page) = reports(&json);
    assert!(!txt.contains("Listed mtDNA disease variants (a short"));
    assert!(!page.contains("Listed mtDNA disease variants (short list; not a full screen)</span>"));
    assert!(txt.contains("Listed mtDNA disease variants: not checked"));
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_copy_number_shows_in_both_reports_or_why_it_is_missing() {
    let work = scratch("copies");
    let per = 200 * 50_000;
    let chrm = (100.0 * 16569.0 * per as f64 / 50_000_000.0).round() as u64;
    let d = mito_dir(&work, "Snocn", &[(73, "A", "G", "1.00")], None, None);
    let json = collect("Snocn", &d);
    let data = mito_data(&json);
    assert_eq!(at(&data, &["copies"]), &Value::Null);
    assert!(s(at(&data, &["copies_note"])).contains("mtdna_copies.tsv"));
    let (txt, page) = reports(&json);
    assert!(txt.contains("mtDNA copy number: not counted ("));
    assert!(page.contains("mtDNA copy number: not counted ("));
    let d = mito_dir(
        &work,
        "Scn",
        &[(73, "A", "G", "1.00")],
        None,
        Some(idxstats(chrm, per)),
    );
    let (txt, page) = reports(&collect("Scn", &d));
    let n = |t: &str, lead: &str| -> f64 {
        let at = t.find(lead).expect(lead) + lead.len();
        t[at..]
            .split(|c: char| !(c.is_ascii_digit() || c == '.'))
            .next()
            .and_then(|x| x.parse().ok())
            .unwrap_or(0.0)
    };
    let got = n(&txt, "mtDNA copy number: ");
    assert!((200.0..210.0).contains(&got), "{got}");
    let got = n(&page, "mtDNA copies per cell</span><span class=\"value\">");
    assert!((200.0..210.0).contains(&got), "{got}");
    let _ = fs::remove_dir_all(work);
}

/// The count comes from read counts per base, not aligned bases: it stands
/// for depth only when chrM and autosomal reads have about the same length.
#[test]
fn the_copy_number_note_says_it_assumes_comparable_read_lengths() {
    let work = scratch("copies-note");
    let per = 200 * 50_000;
    let chrm = (100.0 * 16569.0 * per as f64 / 50_000_000.0).round() as u64;
    let d = mito_dir(
        &work,
        "Scnn",
        &[(73, "A", "G", "1.00")],
        None,
        Some(idxstats(chrm, per)),
    );
    let (txt, page) = reports(&collect("Scnn", &d));
    for report in [&txt, &page] {
        for want in [
            "a read-count proxy for depth",
            "about the same aligned length",
            "not valid for a long-read BAM",
        ] {
            assert!(report.contains(want), "{want}");
        }
    }
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_large_deletions_are_counted_listed_and_named() {
    let work = scratch("deletions");
    let d = mito_dir(
        &work,
        "Sdel",
        &[(73, "A", "G", "1.00")],
        Some(&[
            (8469, 13447, 10.2),
            (8482, 13460, 2.5),
            (9000, 14000, 3.1),
            (5000, 7000, 0.4),
        ]),
        None,
    );
    let json = collect("Sdel", &d);
    let dl = at(&mito_data(&json), &["deletions"]).clone();
    let Value::Array(listed) = at(&dl, &["listed"]) else {
        panic!("no deletions: {dl:?}");
    };
    let num = |v: &Value| match v {
        Value::Int(i) => *i,
        _ => -1,
    };
    let named: Vec<(i128, i128)> = listed
        .iter()
        .filter(|r| !matches!(at(r, &["known"]), Value::Null))
        .map(|r| (num(at(r, &["bkp5"])), num(at(r, &["bkp3"]))))
        .collect();
    assert_eq!(named, [(8469, 13447), (8482, 13460)]);
    assert!(
        listed
            .iter()
            .any(|r| num(at(r, &["bkp5"])) == 9000 && matches!(at(r, &["known"]), Value::Null))
    );
    assert_eq!((at(&dl, &["total"]), listed.len()), (&Value::Int(4), 3));
    let (txt, page) = reports(&json);
    assert!(page.contains(">Large deletions (eKLIPse)</span><span class=\"value\">4<"));
    assert!(page.contains(
        "Named in the confirmed list</span><span class=\"value\"><span class=\"badge badge-yellow\">2<"
    ));
    let line = txt
        .lines()
        .find(|l| l.contains("m.8470_13446del (4977 bp)  level 10.2%"))
        .expect("the common deletion");
    assert!(
        line.contains("The common 4977 bp deletion") && line.contains("ClinVar 430680"),
        "{line}"
    );
    assert!(txt.contains("often found in muscle and not in blood"));
    // Red control: a table with no deletion lists none.
    let d = mito_dir(&work, "Snodel", &[(73, "A", "G", "1.00")], Some(&[]), None);
    let dl = at(&mito_data(&collect("Snodel", &d)), &["deletions"]).clone();
    assert_eq!(at(&dl, &["total"]), &Value::Int(0));
    assert_eq!(at(&dl, &["listed"]), &Value::Array(Vec::new()));
    let _ = fs::remove_dir_all(work);
}

#[test]
fn a_trace_of_the_common_deletion_says_it_builds_up_with_age() {
    let work = scratch("deletion-trace");
    let trace = "Low level: traces like this build up with age in healthy tissue";
    for (level, low) in [(0.3, true), (12.0, false)] {
        let id = if low { "Strace" } else { "Shigh" };
        let d = mito_dir(
            &work,
            id,
            &[(73, "A", "G", "1.00")],
            Some(&[(8469, 13447, level)]),
            None,
        );
        let json = collect(id, &d);
        let Value::Array(listed) = at(&mito_data(&json), &["deletions", "listed"]).clone() else {
            panic!("no deletions listed at {level}%");
        };
        let row = listed[0].clone();
        assert!(
            !matches!(at(&row, &["known"]), Value::Null),
            "the common deletion is named at {level}%"
        );
        assert_eq!(
            matches!(row, Value::Object(ref m) if m.get("low_level") == Some(&Value::Bool(true))),
            low,
            "low_level at {level}%: {row:?}"
        );
        let (txt, page) = reports(&json);
        let line = txt
            .lines()
            .find(|l| l.contains("m.8470_13446del (4977 bp)  level "))
            .expect("the common deletion");
        assert!(line.contains("The common 4977 bp deletion"), "{line}");
        assert_eq!(line.contains(trace), low, "{line}");
        assert_eq!(page.contains(trace), low, "the page at {level}%");
    }
    let _ = fs::remove_dir_all(work);
}

#[test]
fn only_the_same_deletion_gets_the_common_deletion_name() {
    let work = scratch("deletions-near");
    let d = mito_dir(
        &work,
        "Snear",
        &[(73, "A", "G", "1.00")],
        Some(&[
            // The common deletion at both ends of its 13 bp repeat.
            (8469, 13447, 10.2),
            (8482, 13460, 2.5),
            // Within 50 bp of both ends, but 5,077 bp long.
            (8419, 13497, 3.0),
            // 4,977 bp, but shifted past the repeat.
            (8499, 13477, 0.4),
            // One base longer (4,978 bp) at the same start.
            (8469, 13448, 0.5),
            // 4,977 bp, but one base before the repeat.
            (8468, 13446, 0.6),
            // 4,977 bp, but one base past the repeat.
            (8483, 13461, 0.7),
        ]),
        None,
    );
    let json = collect("Snear", &d);
    let dl = at(&mito_data(&json), &["deletions"]).clone();
    let Value::Array(listed) = at(&dl, &["listed"]) else {
        panic!("no deletions: {dl:?}");
    };
    let num = |v: &Value| match v {
        Value::Int(i) => *i,
        _ => -1,
    };
    let row = |b5: i128| {
        listed
            .iter()
            .find(|r| num(at(r, &["bkp5"])) == b5)
            .unwrap_or_else(|| panic!("{b5} not listed: {listed:?}"))
    };
    for b5 in [8469, 8482] {
        assert!(!matches!(at(row(b5), &["known"]), Value::Null), "{b5}");
    }
    for b5 in [8419, 8499, 8468, 8483] {
        let r = row(b5);
        match r {
            Value::Object(m) => assert!(!m.contains_key("known"), "{b5}: {r:?}"),
            _ => panic!("{r:?}"),
        }
        assert_eq!(
            at(r, &["near_known"]),
            &Value::Str("m.8483_13459del".into())
        );
    }
    // The 4,978 bp deletion shares its start with a named one: find it by
    // its end.
    let longer = listed
        .iter()
        .find(|r| num(at(r, &["bkp3"])) == 13448)
        .unwrap_or_else(|| panic!("13448 not listed: {listed:?}"));
    match longer {
        Value::Object(m) => assert!(!m.contains_key("known"), "{longer:?}"),
        _ => panic!("{longer:?}"),
    }
    assert_eq!(
        at(longer, &["near_known"]),
        &Value::Str("m.8483_13459del".into())
    );
    // Both reports say a near deletion's breakpoints do not establish a
    // match, with no ClinVar ID, and name the confirmed ones with theirs.
    let (txt, page) = reports(&json);
    let near = "m.8420_13496del (5077 bp)";
    for doc in [&txt, &page] {
        let line = doc
            .lines()
            .find(|l| l.contains(near))
            .unwrap_or_else(|| panic!("{near} not shown: {doc}"));
        assert!(
            line.contains(
                "near the listed deletion m.8483_13459del, but its reported breakpoints do not \
                 establish a match to it (another length or position): the catalog assigns it no \
                 ClinVar ID; confirm the breakpoints"
            ),
            "{line}"
        );
        assert!(!line.contains("ClinVar 430680"), "{line}");
        assert!(doc.contains("ClinVar 430680"), "{doc}");
    }
    let _ = fs::remove_dir_all(work);
}

/// A summary written before the junction test may name the common
/// deletion for a deletion that is not it (5,077 bp, within 50 bp of both
/// ends). `og report render --summary` on such a saved summary must not
/// print ClinVar 430680 for it or count it as named; the common deletion
/// itself keeps its name.
#[test]
fn a_saved_summary_names_the_common_deletion_only_for_the_same_deletion() {
    let work = scratch("deletions-legacy");
    let d = mito_dir(
        &work,
        "Slegacy",
        &[(73, "A", "G", "1.00")],
        Some(&[(8469, 13447, 10.2), (8419, 13497, 3.0)]),
        None,
    );
    let mut doc = loads(&collect("Slegacy", &d)).expect("a summary");
    // What the old collector wrote: the 5,077 bp row with the common
    // deletion's `known`, copied from the row that is the common deletion.
    let Value::Object(top) = &mut doc else {
        panic!()
    };
    let Some(Value::Object(sections)) = top.get_mut("sections") else {
        panic!()
    };
    let Some(Value::Object(mito)) = sections.get_mut("mito") else {
        panic!()
    };
    let Some(Value::Object(data)) = mito.get_mut("data") else {
        panic!()
    };
    let Some(Value::Object(dels)) = data.get_mut("deletions") else {
        panic!()
    };
    let Some(Value::Array(listed)) = dels.get_mut("listed") else {
        panic!()
    };
    let known = listed
        .iter()
        .find_map(|r| match r {
            Value::Object(m) if m.get("bkp5") == Some(&Value::Int(8469)) => m.get("known").cloned(),
            _ => None,
        })
        .expect("the common deletion is named");
    for r in listed.iter_mut() {
        if let Value::Object(m) = r
            && m.get("bkp5") == Some(&Value::Int(8419))
        {
            m.shift_remove("near_known");
            m.insert("known".into(), known.clone());
        }
    }
    let (txt, page) = reports(&dumps(&doc, &Dump::default()).expect("json"));
    let legacy = "m.8420_13496del (5077 bp)";
    for doc in [&txt, &page] {
        let line = doc
            .lines()
            .find(|l| l.contains(legacy))
            .unwrap_or_else(|| panic!("{legacy} not shown: {doc}"));
        assert!(!line.contains("ClinVar 430680"), "{line}");
        assert!(
            line.contains("its reported breakpoints do not establish a match to it"),
            "{line}"
        );
        let common = doc
            .lines()
            .find(|l| l.contains("m.8470_13446del (4977 bp)"))
            .expect("the common deletion");
        assert!(common.contains("ClinVar 430680"), "{common}");
    }
    assert!(
        txt.contains("of them 1 named in assets/mito_confirmed.tsv"),
        "{txt}"
    );
    assert!(page.contains(
        "Named in the confirmed list</span><span class=\"value\"><span class=\"badge badge-yellow\">1<"
    ));
    let _ = fs::remove_dir_all(work);
}

#[test]
fn the_eklipse_image_is_pinned_by_digest_and_names_its_upstream_commit() {
    let env = fs::read_to_string(root().join("versions.env")).expect("versions.env");
    let line = env
        .lines()
        .find(|l| l.starts_with("EKLIPSE_IMAGE="))
        .expect("EKLIPSE_IMAGE");
    let image = line
        .strip_prefix("EKLIPSE_IMAGE=\"")
        .and_then(|r| r.split('"').next())
        .unwrap_or("");
    let (name, digest) = image.split_once("@sha256:").unwrap_or(("", ""));
    assert!(name.contains(':') && digest.len() == 64, "{line}");
    assert!(
        digest
            .chars()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
    );
    assert!(
        line.contains("3606cb2edac983d2623ddc667b49206c3d01373c"),
        "{line}"
    );
}

/// og summary collect and og-render each hold the candidate cap
/// (`MAX_CANDIDATES`). The collect one is private, so this checks the rule
/// they share instead of the two numbers: at quality 0, the report says "no
/// confident call" exactly when collect cut the candidates down. A change to
/// one cap and not the other makes one count of candidates disagree.
#[test]
fn the_report_withholds_an_allele_exactly_when_collect_cut_its_candidates() {
    let work = scratch("hla-cap");
    let mut seen = (false, false);
    for n in 1..=6 {
        let cands: Vec<String> = (1..=n).map(|i| format!("A*01:{i:02}")).collect();
        let cands = cands.join(",");
        let json = hla_summary(&work, &format!("n{n}"), &[("HLA-A", &cands, 0, None)]);
        let v = loads(&json).expect("json");
        let Value::Array(loci) = at(&v, &["sections", "hla", "data", "loci"]) else {
            panic!("no loci");
        };
        let a = loci
            .iter()
            .find(|l| s(at(l, &["gene"])) == "HLA-A")
            .expect("HLA-A");
        let Value::Array(kept) = at(a, &["alleles"]) else {
            panic!("no alleles");
        };
        let cut = s(&kept[0]) != cands;
        let withheld = hla::hla_text(a)
            .expect("the HLA line")
            .contains("no confident call");
        assert_eq!(
            cut, withheld,
            "{n} candidates: collect cut them {cut}, the report withholds {withheld}"
        );
        if cut {
            seen.0 = true;
        } else {
            seen.1 = true;
        }
    }
    assert_eq!(seen, (true, true), "1 to 6 candidates must cross the cap");
}

/// The listed rows of a summary's deletions, to edit as an older collector
/// wrote them.
fn listed_rows(doc: &mut Value) -> &mut Vec<Value> {
    let mut v = doc;
    for k in ["sections", "mito", "data", "deletions", "listed"] {
        v = match v {
            Value::Object(m) => m.get_mut(k).expect(k),
            _ => panic!("{k}"),
        };
    }
    match v {
        Value::Array(rows) => rows,
        _ => panic!("listed"),
    }
}

/// The report line of the deletion written `span`.
fn line_of<'a>(doc: &'a str, span: &str) -> &'a str {
    doc.lines()
        .find(|l| l.contains(span))
        .unwrap_or_else(|| panic!("{span} not shown: {doc}"))
}

/// A 5,077 bp call near the common deletion, with no Haplocheck report:
/// it gets no name and no ClinVar ID, but whose deletion it is stays
/// unresolved, in a fresh summary and in an older one that named it.
#[test]
fn a_near_or_renamed_deletion_keeps_its_unresolved_origin() {
    let work = scratch("deletions-origin");
    let d = mito_dir(
        &work,
        "Sorigin",
        &[(73, "A", "G", "1.00")],
        Some(&[(8469, 13447, 10.2), (8419, 13497, 3.0)]),
        None,
    );
    let json = collect("Sorigin", &d);
    let mut doc = loads(&json).expect("a summary");
    let near = listed_rows(&mut doc)
        .iter()
        .find(|r| at(r, &["bkp5"]) == &Value::Int(8419))
        .cloned()
        .expect("the near row");
    // Its own field: a reader older than `near_known` reads
    // `origin_unresolved` on a deletion as the catalog deletion's.
    assert_eq!(
        at(&near, &["near_origin_unresolved"]),
        &Value::Bool(true),
        "{near:?}"
    );
    assert!(
        matches!(&near, Value::Object(m) if !m.contains_key("origin_unresolved")),
        "{near:?}"
    );
    let span = "m.8420_13496del (5077 bp)";
    let (txt, page) = reports(&json);
    for doc in [&txt, &page] {
        let line = line_of(doc, span);
        assert!(
            line.contains("origin unresolved (possible contamination)"),
            "{line}"
        );
        assert!(!line.contains("ClinVar 430680"), "{line}");
    }
    // An older summary that named it: the warning stays beside the
    // mismatch.
    let rows = listed_rows(&mut doc);
    let known = rows
        .iter()
        .find_map(|r| match r {
            Value::Object(m) if m.get("bkp5") == Some(&Value::Int(8469)) => m.get("known").cloned(),
            _ => None,
        })
        .expect("the common deletion is named");
    for r in rows.iter_mut() {
        if let Value::Object(m) = r
            && m.get("bkp5") == Some(&Value::Int(8419))
        {
            m.shift_remove("near_known");
            m.insert("known".into(), known.clone());
        }
    }
    let (txt, page) = reports(&dumps(&doc, &Dump::default()).expect("json"));
    for doc in [&txt, &page] {
        let line = line_of(doc, span);
        assert!(line.contains("do not establish a match to it"), "{line}");
        assert!(
            line.contains("origin unresolved (possible contamination)"),
            "{line}"
        );
        assert!(!line.contains("ClinVar 430680"), "{line}");
    }
    let _ = fs::remove_dir_all(work);
}

/// The test of a named deletion uses that deletion's own bounds. A catalog
/// deletion with no direct repeat (left- and right-aligned starts both
/// 1000) matches only at 1000, in the collector and in the reports, also
/// for an older summary whose `known` carries no `pos`. ClinVar 430680 in
/// such an older summary keeps its 13 bp range, both ends included.
#[test]
fn a_named_deletion_is_checked_against_its_own_bounds() {
    let work = scratch("deletions-bounds");
    // A copy of the assets whose confirmed list has one more deletion, with
    // an invented ID, kept apart from any real record.
    let assets = work.join("assets");
    fs::create_dir_all(&assets).expect("assets");
    for e in fs::read_dir(root().join("assets")).expect("assets") {
        let e = e.expect("entry");
        if e.file_type().expect("type").is_file() {
            fs::copy(e.path(), assets.join(e.file_name())).expect("copy");
        }
    }
    let list = fs::read_to_string(assets.join("mito_confirmed.tsv")).expect("list");
    fs::write(
        assets.join("mito_confirmed.tsv"),
        format!(
            "{list}deletion\t1000\t1999\t.\t.\tm.1000_1999del\tMT-SYN\tA synthetic deletion\t900001\t1\tSynthetic.\n"
        ),
    )
    .expect("list");
    let d = mito_dir(
        &work,
        "Sbounds",
        &[(73, "A", "G", "1.00")],
        Some(&[
            (999, 2000, 5.0),
            (998, 1999, 4.0),
            (8469, 13447, 10.2),
            (8482, 13460, 2.5),
            (8468, 13446, 0.6),
            (8483, 13461, 0.7),
        ]),
        None,
    );
    let json = collect_with("Sbounds", &d, &assets);
    let mut doc = loads(&json).expect("a summary");
    let rows = listed_rows(&mut doc);
    let row = |b5: i128| {
        rows.iter()
            .find(|r| at(r, &["bkp5"]) == &Value::Int(b5))
            .unwrap_or_else(|| panic!("{b5} not listed"))
            .clone()
    };
    assert_eq!(s(at(&row(999), &["known", "clinvar_id"])), "900001");
    assert_eq!(s(at(&row(998), &["near_known"])), "m.1000_1999del");
    // An older summary: every `known` without `pos`, and the near rows
    // named, as the 13 bp tolerance of the round before would have.
    let synthetic = at(&row(999), &["known"]).clone();
    let common = at(&row(8469), &["known"]).clone();
    let strip = |k: &Value| match k {
        Value::Object(m) => {
            let mut m = m.clone();
            m.shift_remove("pos");
            Value::Object(m)
        }
        _ => panic!("{k:?}"),
    };
    for r in rows.iter_mut() {
        let Value::Object(m) = r else { panic!() };
        let named = match m.get("bkp5") {
            Some(Value::Int(998 | 999)) => strip(&synthetic),
            Some(Value::Int(8468 | 8469 | 8482 | 8483)) => strip(&common),
            _ => continue,
        };
        m.shift_remove("near_known");
        m.insert("known".into(), named);
    }
    let (txt, page) = reports(&dumps(&doc, &Dump::default()).expect("json"));
    for doc in [&txt, &page] {
        for (span, named) in [
            ("m.1000_1999del (1000 bp)", true),
            ("m.999_1998del (1000 bp)", false),
            ("m.8470_13446del (4977 bp)", true),
            ("m.8483_13459del (4977 bp)", true),
            ("m.8469_13445del (4977 bp)", false),
            ("m.8484_13460del (4977 bp)", false),
        ] {
            let line = line_of(doc, span);
            assert_eq!(line.contains("; ClinVar "), named, "{span}: {line}");
            assert_eq!(
                line.contains("do not establish a match to it"),
                !named,
                "{span}: {line}"
            );
        }
    }
    let _ = fs::remove_dir_all(work);
}

// --- CPIC call source -----------------------------------------------------------------

/// A summary collected from a saved step 27 phenotypes table, with the
/// PharmCAT report and the proof record that step 27 leaves beside it.
fn cpic_summary(work: &Path, name: &str, table: &str) -> String {
    let dir = work.join(name);
    fs::create_dir_all(dir.join("cpic")).expect("cpic folder");
    fs::create_dir_all(dir.join("pharmcat")).expect("pharmcat folder");
    let report = r#"{"pharmcatVersion":"3.4.0","genes":{
        "DPYD":{"geneSymbol":"DPYD","callSource":"MATCHER","sourceDiplotypes":[
            {"label":"*1/*2A","phenotypes":["Intermediate Metabolizer"]}]},
        "CYP3A5":{"geneSymbol":"CYP3A5","callSource":"MATCHER","sourceDiplotypes":[
            {"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
    let recommendations = "Synthetic\n";
    let proof = og_summary::pgx_holds::format_cpic_proof(
        report.as_bytes(),
        table.as_bytes(),
        recommendations.as_bytes(),
        None,
        false,
    );
    for (file, body) in [
        ("pharmcat/S.report.json", report),
        ("cpic/S_phenotypes.tsv", table),
        ("cpic/S_cpic_recommendations.txt", recommendations),
        ("cpic/S_cpic.proof", &proof),
    ] {
        fs::write(dir.join(file), body).expect("step 27 file");
    }
    collect("S", &dir)
}

/// Step 27's Call_source column (genotyping array data) reaches the summary
/// rebuilt from the saved table, with no WARNING in the recommendations
/// text, and both reports then mark every non-normal row and the section
/// as array calls; a table without the column shows neither.
#[test]
fn both_reports_mark_cpic_calls_from_array_data_from_the_saved_table() {
    let work = scratch("cpic-call-source");
    let review = "Genotyping array call. Confirm with clinical testing";
    let chip = cpic_summary(
        &work,
        "chip",
        "Gene\tDiplotype\tPhenotype\tStatus\tCall_source\n\
         DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\tgenotyping array\n\
         CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\tgenotyping array\n",
    );
    let v = loads(&chip).expect("json");
    let Value::Array(genes) = at(&v, &["sections", "cpic", "data", "genes"]) else {
        panic!("no CPIC genes: {chip}");
    };
    assert!(
        genes
            .iter()
            .all(|g| s(at(g, &["call_source"])) == "genotyping array"),
        "every gene keeps the array source: {genes:?}"
    );
    assert_eq!(schema_errors(&chip), Vec::<String>::new());
    let (txt, page) = reports(&chip);
    assert!(
        txt.lines().any(|l| l == format!("  {review}.")),
        "the text report marks the section: {txt}"
    );
    assert!(
        txt.lines()
            .any(|l| l.contains("DPYD")
                && l.ends_with(&format!("Intermediate Metabolizer [{review}]"))),
        "the text report marks the DPYD row: {txt}"
    );
    assert!(
        page.contains(&format!(
            "<td>DPYD</td><td>*1/*2A</td><td>Intermediate Metabolizer [{review}]</td>"
        )),
        "the HTML report marks the DPYD row"
    );
    assert!(
        page.contains("Call source</span>") && page.contains(review),
        "the HTML report's CPIC card names the call source"
    );

    let unknown = cpic_summary(
        &work,
        "unknown",
        "Gene\tDiplotype\tPhenotype\tStatus\tCall_source\n\
         DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\tunknown\n",
    );
    let (txt, page) = reports(&unknown);
    let unknown_review = og_summary::collect::pgx::UNKNOWN_SOURCE_REVIEW;
    assert!(
        txt.contains(&format!("Intermediate Metabolizer [{unknown_review}]"))
            && page.contains(&format!("Intermediate Metabolizer [{unknown_review}]")),
        "both reports mark a call of unknown source: {txt}"
    );

    let plain = cpic_summary(
        &work,
        "plain",
        "Gene\tDiplotype\tPhenotype\tStatus\n\
         DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\n",
    );
    assert!(!plain.contains("call_source"), "no column, no key");
    let (txt, page) = reports(&plain);
    assert!(
        !txt.contains(review) && !page.contains(review) && !page.contains("Call source</span>"),
        "control: a table without the column gives no array note"
    );
}

#[test]
fn mixed_array_and_outside_section_note_names_only_array_genes() {
    let genes = vec![
        loads(r#"{"gene":"CYP2C19","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal","call_source":"genotyping array"}"#).unwrap(),
        loads(r#"{"gene":"CYP2D6","diplotype":"*4/*4","phenotype":"Poor Metabolizer","status":"non-normal","call_source":""}"#).unwrap(),
    ];
    let note = og_render::sections::pgx::cpic_source_review(&genes)
        .expect("mixed section must carry scoped call-source note");
    assert!(note.contains("Sources differ by gene"), "{note}");
    assert!(note.contains("CYP2C19"), "{note}");
    assert!(
        !note.contains("CYP2D6"),
        "outside call must not be named as array: {note}"
    );
}
