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
    check_with(d, pairs, &[])
}

/// The same with more arguments. Every member's reads show the declared sex.
fn check_with(d: &Path, pairs: &Path, more: &[&str]) -> i32 {
    let samples = d.with_extension("samples.tsv");
    fs::write(
        &samples,
        "#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n\
         f\tkid\t30\t0.01\t350\t0\t200\t40\t15\nf\tdad\t30\t0.01\t350\t0\t200\t40\t15\n\
         f\tmum\t30\t0.01\t350\t150\t200\t40\t0.1\n",
    )
    .unwrap();
    let base = [
        "family",
        "check",
        "--members",
        text(&d.join("members.tsv")),
        "--pairs",
        text(pairs),
        "--samples",
        text(&samples),
        "--out",
        text(&d.join("relationships.tsv")),
        "--sex-out",
        text(&d.join("sex_check.tsv")),
        "--refused-report",
        text(&d.join("family_report.md")),
    ]
    .map(str::to_owned);
    let args: Vec<&str> = base
        .iter()
        .map(String::as_str)
        .chain(more.iter().copied())
        .collect();
    og(&args).status.code().unwrap()
}

fn report(d: &Path) {
    let out = try_report(d);
    assert!(out.status.success(), "{out:?}");
}

fn try_report(d: &Path) -> Output {
    og(&[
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
    ])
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

/// The kid's de novo line: `Some(None)` when the page says null, which means
/// it cannot tell. `None` when the line has no such field: the page then
/// reads "not assessed".
fn de_novo_assessed(p: &Value) -> Option<Option<bool>> {
    let Value::Object(line) = at(p, &["trio_status", "kid", "de_novo"]) else {
        return None;
    };
    match line.get("assessed")? {
        Value::Bool(b) => Some(Some(*b)),
        Value::Null => Some(None),
        _ => None,
    }
}

/// `og family report` runs again on the same `members.tsv` and stops after
/// `de_novo.tsv`, before `trio_sites.tsv`: the count beside the new table is
/// the first report's.
#[test]
fn a_report_that_stops_between_its_tables_leaves_no_count_of_the_one_before() {
    let d = finished("mixed-tables");
    assert_eq!(de_novo_assessed(&page(&d)), Some(Some(true)), "control");
    let sites = fs::read_to_string(d.join("trio_sites.tsv")).unwrap();
    // A folder at the path of the table between the two stops the report.
    fs::remove_file(d.join("compound_het.tsv")).unwrap();
    fs::create_dir_all(d.join("compound_het.tsv/x")).unwrap();
    let out = try_report(&d);
    assert!(!out.status.success(), "control: the report stops: {out:?}");
    assert_eq!(
        fs::read_to_string(d.join("trio_sites.tsv")).unwrap(),
        sites,
        "control: the old count is still there"
    );
    let p = page(&d);
    assert_eq!(results(&p), (0, 0, false), "a report that did not finish");
    assert_eq!(de_novo_assessed(&p), Some(Some(false)));

    fs::remove_dir_all(d.join("compound_het.tsv")).unwrap();
    report(&d);
    assert_eq!(
        de_novo_assessed(&page(&d)),
        Some(Some(true)),
        "a report that finishes gives the count back"
    );
}

/// A count or a table that is not the one the report was written with, as a
/// step 38 older than the count or a half-copied folder leaves it.
#[test]
fn a_count_of_another_report_says_nothing_about_the_child() {
    for f in ["trio_sites.tsv", "de_novo.tsv"] {
        let d = finished(&format!("other-{f}"));
        let old = fs::read_to_string(d.join(f)).unwrap();
        let head = old.lines().next().unwrap();
        let other = match f {
            "trio_sites.tsv" => format!("{head}\nkid\t0\n"),
            _ => format!("{head}\n"),
        };
        assert_ne!(other, old, "control: {f} changes");
        fs::write(d.join(f), other).unwrap();
        assert_eq!(de_novo_assessed(&page(&d)), Some(None), "{f}");
        fs::write(d.join(f), old).unwrap();
        assert_eq!(
            de_novo_assessed(&page(&d)),
            Some(Some(true)),
            "control: {f} of the same report"
        );
    }
}

#[test]
fn a_checked_run_that_stops_before_its_report_shows_no_old_results() {
    let d = finished("no-report");
    prepare(&d, &input("trio.tsv"), "run-2");
    assert_eq!(check(&d, &input("pairs-ok.tsv")), 0);
    let p = page(&d);
    assert_eq!(state(&p), "again", "the report is of run 1");
    assert_nothing_shown(&p, "run 1's results beside run 2's check");
    fs::remove_file(d.join("family_report.md")).unwrap();
    let p = page(&d);
    assert_eq!(state(&p), "passed", "the report comes last");
    assert_eq!(verdicts(&p).len(), 3);
    assert_eq!(results(&p), (0, 0, false), "the other files of run 1");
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

#[test]
fn a_check_without_its_sex_table_or_its_pairs_is_no_match() {
    let d = finished("half-check");
    let sex = d.join("sex_check.tsv");
    let whole = fs::read_to_string(&sex).unwrap();
    assert_eq!(state(&page(&d)), "passed", "control: both tables");
    let head = format!("{}\n", whole.lines().next().unwrap());
    for text in [None, Some(head)] {
        match &text {
            None => fs::remove_file(&sex).unwrap(),
            Some(t) => fs::write(&sex, t).unwrap(),
        }
        let p = page(&d);
        assert_eq!(state(&p), "unreadable", "sex_check.tsv: {text:?}");
        assert_eq!(
            *at(&p, &["state", "check", "unreadable"]),
            Value::Str("sex_check.tsv".into()),
            "the page can name the table"
        );
        assert_eq!(verdicts(&p).len(), 0, "the pairs alone are no check");
        assert!(!serves(&p, "relationships.tsv"), "nor their file");
        assert_eq!(
            results(&p),
            (0, 0, false),
            "two parents' samples can be swapped"
        );
        assert!(!serves(&p, "family_report.md"), "nor in the report");
    }
    fs::write(&sex, whole).unwrap();
    fs::remove_file(d.join("relationships.tsv")).unwrap();
    let p = page(&d);
    assert_eq!(state(&p), "again", "no pairs");
    assert_nothing_shown(&p, "the sexes alone are no match");
}

/// Whether the page's list of files has `name`.
fn serves(p: &Value, name: &str) -> bool {
    list(at(p, &["state", "files"])).contains(&Value::Str(name.into()))
}

#[test]
fn a_changed_pedigree_leaves_no_result_in_the_report_or_on_the_page() {
    let d = finished("changed");
    assert!(serves(&page(&d), "family_report.md"), "control");
    let ped = d.with_extension("changed.tsv");
    let trio = fs::read_to_string(input("trio.tsv")).unwrap();
    fs::write(&ped, trio.replace("kid\tmale", "kid\tfemale")).unwrap();
    assert_eq!(
        check_with(&d, &input("pairs-ok.tsv"), &["--pedigree", text(&ped)]),
        1
    );
    let md = fs::read_to_string(d.join("family_report.md")).unwrap();
    assert!(
        md.contains("**Not checked.** The pedigree changed for kid since") && !md.contains("## "),
        "{md}"
    );
    assert!(!md.contains("Refused"), "no verdict was made: {md}");
    let p = page(&d);
    assert_eq!(state(&p), "again", "the tables are of the pedigree before");
    assert_nothing_shown(&p, "the pedigree changed");
    assert!(
        serves(&p, "family_report.md"),
        "it says only why there is no result"
    );
}

#[test]
fn a_refused_family_serves_only_the_report_that_says_so() {
    let d = finished("refused-report");
    let full = fs::read_to_string(d.join("family_report.md")).unwrap();
    assert_eq!(check(&d, &swapped_pairs(&d)), 1);
    assert!(serves(&page(&d), "family_report.md"), "the refusal");
    // the check refused and could not write its report
    fs::write(d.join("family_report.md"), full).unwrap();
    let p = page(&d);
    assert_eq!(state(&p), "refused");
    assert!(!serves(&p, "family_report.md"), "the results of before");
}

#[test]
fn the_report_refuses_the_check_of_another_run() {
    let d = finished("mixed");
    let rel = d.join("relationships.tsv");
    let first = fs::read_to_string(&rel).unwrap();
    prepare(&d, &input("trio.tsv"), "run-2");
    let run = || {
        og(&[
            "family",
            "report",
            "--members",
            text(&d.join("members.tsv")),
            "--relationships",
            text(&rel),
            "--vcf",
            text(&input("trio.vcf")),
            "--out-dir",
            text(&d),
        ])
    };
    let before = fs::read_to_string(d.join("family_report.md")).unwrap();
    let out = run();
    let err = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        !out.status.success() && err.contains("--relationships") && err.contains("another run"),
        "{out:?}"
    );
    assert_eq!(
        fs::read_to_string(d.join("family_report.md")).unwrap(),
        before
    );
    // controls: this run's check, and a table without the column
    assert_eq!(check(&d, &input("pairs-ok.tsv")), 0);
    assert_ne!(fs::read_to_string(&rel).unwrap(), first);
    assert!(run().status.success());
    let cut: Vec<&str> = first
        .lines()
        .map(|l| l.rsplit_once('\t').unwrap().0)
        .collect();
    fs::write(&rel, cut.join("\n") + "\n").unwrap();
    assert!(run().status.success());
}
