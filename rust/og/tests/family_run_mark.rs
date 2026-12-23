//! A family verdict counts only for the run it belongs to: `og family
//! prepare`, `check`, `report` and `og live family page`, run as step 38 and
//! the Nextflow family workflow run them, on one folder that is used twice.
//!
//! 1. run 1 matches, run 2 is refused: the page, the tables and the report
//!    show the refusal, and nothing of run 1;
//! 2. run 2 stops before its check: run 1's match is not shown;
//! 3. the same with changed parents;
//! 4. control: a run that finishes shows its match and its results.
//!
//! A folder of a version without the mark must be checked again, and one
//! more look at a finished folder (a `-resume` with nothing new) keeps the
//! match.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use pycompat::json::{Value, loads};

fn input(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/parity/inputs/family")
        .join(name)
}

fn folder(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("family-run-mark-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn og(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_og"))
        .args(args)
        .output()
        .unwrap()
}

fn text(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn prepare(d: &Path, pedigree: &Path, run: &str) {
    let gvcf = |s: &str| format!("{s}={}", text(&input(&format!("{s}.g.vcf"))));
    let out = og(&[
        "family",
        "prepare",
        "--pedigree",
        text(pedigree),
        "--gvcf",
        &gvcf("kid"),
        "--gvcf",
        &gvcf("dad"),
        "--gvcf",
        &gvcf("mum"),
        "--run",
        run,
        "--out-dir",
        text(d),
    ]);
    assert!(out.status.success(), "{out:?}");
}

/// The check's exit code, on somalier's `pairs`.
fn check(d: &Path, pairs: &Path) -> i32 {
    og(&[
        "family",
        "check",
        "--members",
        text(&d.join("members.tsv")),
        "--pairs",
        text(pairs),
        "--out",
        text(&d.join("relationships.tsv")),
        "--sex-out",
        text(&d.join("sex_check.tsv")),
        "--refused-report",
        text(&d.join("family_report.md")),
    ])
    .status
    .code()
    .unwrap()
}

fn report(d: &Path) {
    let out = og(&[
        "family",
        "report",
        "--members",
        text(&d.join("members.tsv")),
        "--relationships",
        text(&d.join("relationships.tsv")),
        "--vcf",
        text(&input("trio.vcf")),
        "--out-dir",
        text(d),
    ]);
    assert!(out.status.success(), "{out:?}");
}

/// Somalier's table with the child and the father measured as unrelated.
fn swapped_pairs(d: &Path) -> PathBuf {
    let ok = fs::read_to_string(input("pairs-ok.tsv")).unwrap();
    let head: Vec<&str> = ok.lines().next().unwrap().split('\t').collect();
    let rel = head.iter().position(|c| *c == "relatedness").unwrap();
    let mut changed = 0;
    let lines: Vec<String> = ok
        .lines()
        .map(|l| {
            let mut c: Vec<&str> = l.split('\t').collect();
            if c.contains(&"kid") && c.contains(&"dad") {
                c[rel] = "0.001";
                changed += 1;
            }
            c.join("\t")
        })
        .collect();
    assert_eq!(changed, 1, "one row of the child and the father");
    let p = d.with_extension("pairs.tsv");
    fs::write(&p, lines.join("\n") + "\n").unwrap();
    p
}

fn page(d: &Path) -> Value {
    let out = og(&["live", "family", "page", text(d), "--name", "fam"]);
    assert!(out.status.success(), "{out:?}");
    loads(&String::from_utf8(out.stdout).unwrap()).unwrap()
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    static NULL: Value = Value::Null;
    path.iter().fold(v, |v, k| match v {
        Value::Object(o) => o.get(*k).unwrap_or(&NULL),
        _ => &NULL,
    })
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => &[],
    }
}

fn state(p: &Value) -> &str {
    match at(p, &["state", "check", "state"]) {
        Value::Str(s) => s,
        _ => "",
    }
}

fn verdicts(p: &Value) -> Vec<&str> {
    list(at(p, &["relationships"]))
        .iter()
        .filter_map(|r| match at(r, &["verdict"]) {
            Value::Str(s) => Some(s.as_str()),
            _ => None,
        })
        .collect()
}

/// The results of a run on the page: stretches, new alleles, their files.
fn results(p: &Value) -> (usize, usize, bool) {
    let segments = match at(p, &["segments"]) {
        Value::Object(o) => o.len(),
        _ => 0,
    };
    let map = list(at(p, &["state", "files"]))
        .iter()
        .any(|f| matches!(f, Value::Str(s) if s.ends_with("_segments.svg")));
    (segments, list(at(p, &["de_novo"])).len(), map)
}

/// A folder with one finished run whose check matched. The small joint VCF
/// gives no inherited stretch, so its table gets an invented one.
fn finished(name: &str) -> PathBuf {
    let d = folder(name);
    prepare(&d, &input("trio.tsv"), "run-1");
    assert_eq!(check(&d, &input("pairs-ok.tsv")), 0);
    report(&d);
    let segments = d.join("kid_segments.tsv");
    let mut table = fs::read_to_string(&segments).unwrap();
    assert_eq!(table.lines().count(), 1, "only the header: {table}");
    table.push_str("kid\tpaternal\tdad\tchr1\t1000\t90000\t89001\t25\t0\tgrandpa\tgenotype\n");
    fs::write(&segments, table).unwrap();
    d
}

fn assert_nothing_shown(p: &Value, why: &str) {
    assert!(verdicts(p).is_empty(), "{why}: {:?}", verdicts(p));
    assert_eq!(results(p), (0, 0, false), "{why}");
}

#[test]
fn a_finished_run_shows_its_match_and_its_results() {
    let d = finished("control");
    for look in ["first look", "a second look at the same files"] {
        let p = page(&d);
        assert_eq!(state(&p), "passed", "{look}");
        assert_eq!(verdicts(&p).len(), 3, "{look}");
        assert!(!verdicts(&p).contains(&"mismatch"), "{look}");
        let (segments, de_novo, map) = results(&p);
        assert!(
            segments > 0 && de_novo > 0 && map,
            "{look}: {:?}",
            results(&p)
        );
    }
}

#[test]
fn a_refused_second_run_replaces_the_match_everywhere() {
    let d = finished("refused");
    prepare(&d, &input("trio.tsv"), "run-2");
    assert_eq!(check(&d, &swapped_pairs(&d)), 1);
    let p = page(&d);
    assert_eq!(state(&p), "refused");
    assert_eq!(verdicts(&p).iter().filter(|v| **v == "mismatch").count(), 1);
    assert_eq!(
        results(&p),
        (0, 0, false),
        "run 1's results after a refusal"
    );
    let md = fs::read_to_string(d.join("family_report.md")).unwrap();
    assert!(
        md.contains("**Refused.**") && md.contains("dad and kid") && !md.contains("## kid"),
        "{md}"
    );
}

#[test]
fn a_second_run_that_stops_before_its_check_shows_no_old_match() {
    let d = finished("stopped");
    prepare(&d, &input("trio.tsv"), "run-2");
    let p = page(&d);
    assert_eq!(state(&p), "again");
    assert_nothing_shown(&p, "run 2 stopped in the joint call");
}

#[test]
fn a_second_run_with_other_parents_that_stops_shows_no_old_match() {
    let d = finished("parents");
    let ped = d.with_extension("pedigree.tsv");
    let text = fs::read_to_string(input("trio.tsv")).unwrap();
    let cut = text
        .lines()
        .map(|l| {
            let mut c: Vec<&str> = l.split('\t').collect();
            if c[0] == "kid" {
                c[2] = "";
            }
            c.join("\t")
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert_ne!(cut.trim_end(), text.trim_end());
    fs::write(&ped, cut + "\n").unwrap();
    // the same id on purpose: the changed parents alone must be enough
    prepare(&d, &ped, "run-1");
    let p = page(&d);
    assert_eq!(state(&p), "again");
    assert_nothing_shown(&p, "run 2 stopped, the parents changed");
}

#[test]
fn a_checked_run_that_stops_before_its_report_shows_no_old_results() {
    let d = finished("no-report");
    prepare(&d, &input("trio.tsv"), "run-2");
    assert_eq!(check(&d, &input("pairs-ok.tsv")), 0);
    let p = page(&d);
    assert_eq!(state(&p), "passed");
    assert_eq!(verdicts(&p).len(), 3);
    assert_eq!(
        results(&p),
        (0, 0, false),
        "run 1's results beside run 2's check"
    );
}

#[test]
fn a_folder_of_an_older_version_must_be_checked_again() {
    let d = finished("older");
    let rel = d.join("relationships.tsv");
    let cut: Vec<String> = fs::read_to_string(&rel)
        .unwrap()
        .lines()
        .map(|l| l.rsplit_once('\t').unwrap().0.to_owned())
        .collect();
    assert!(cut[0].ends_with("\treason"));
    fs::write(&rel, cut.join("\n") + "\n").unwrap();
    let p = page(&d);
    assert_eq!(state(&p), "again");
    assert_nothing_shown(&p, "no run is named");
}
