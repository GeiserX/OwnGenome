//! `og live family` (og-live's family module) on tests/fixtures/families_live
//! and on the demo's invented trio (tests/fixtures/live/demo/DEMO-FAMILY).
//! Moved here from tests/test_live_family_depth.py and from the checks of
//! tests/test_owngenome_live_family.py that read the family plugin's data
//! (the checks of the Python site that served it are gone with that file):
//!
//! - the family folders are listed as runs of kind family, a sample's folder
//!   is not; family_a's state: its members, each child with its parents and
//!   map, the relationship check, the shared segments, the couple screen
//!   counted from step 39's table, the plan and exactly the result files
//!   that exist (a file no step writes and a link out of the folder are not
//!   among them); a members file with a header and no rows is an error;
//! - each child's stretches are its `<child>_segments.tsv` row for row, and
//!   the chromosome lengths the painting scales by are GRCh38's chr1 to
//!   chr22 and chrX; the compound-het pairs come in trans first, and every
//!   de novo row is there; a family without the trio files says so and
//!   lists nothing;
//! - the members side by side: one row per gene or system any member's
//!   summary.json has, '.' where a member's summary lacks the row, "no
//!   summary yet" for a member without one, a stale value flagged in its
//!   own cell, every blood group system step 41 typed in step 41's order,
//!   and a summary of a shape the report never writes costing its member's
//!   column only; a summary.json linking out of its run is never read;
//! - each child's trio status, and the compound-het line told by the child's
//!   step 23 candidates;
//! - a file of the family that cannot be read: no family.json, the family
//!   listed unreadable.
//!
//! Each check runs again on a planted mistake and must fail there. The
//! wording check for family.json runs in tests/results_journal.rs.

use og_live::family::{
    Given, candidates_given, cli, families, family_page, family_state, hold_refused,
    member_summary, members_of, read_tsv, refused_families, served_files, side_by_side,
    side_by_side_in, site_page, step41_order, with_candidates,
};
use og_pedigree::run_mark;
use pycompat::json::{Dump, Value, dumps, loads};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, SystemTime};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn demo() -> PathBuf {
    repo().join("tests/fixtures/live/demo/DEMO-FAMILY")
}

fn tmp(name: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "family-page-{name}-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    fs::canonicalize(&d).unwrap()
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for e in fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        let (src, dst) = (e.path(), to.join(e.file_name()));
        let ft = e.file_type().unwrap();
        if ft.is_symlink() {
            std::os::unix::fs::symlink(fs::read_link(&src).unwrap(), &dst).unwrap();
        } else if ft.is_dir() {
            copy_tree(&src, &dst);
        } else {
            fs::copy(&src, &dst).unwrap();
        }
    }
}

const PLAN_HEAD: &str = "family\tanalysis\tmembers\tdecision\treason\n";

/// tests/fixtures/families_live as a GENOME_DIR, with a sample run in no family.
fn genome() -> PathBuf {
    let root = tmp("genome");
    copy_tree(&repo().join("tests/fixtures/families_live"), &root);
    // two rows as og family plan writes them
    let all = "child_a, child_b, father_a, mother_a, gf_a, gm_a";
    fs::write(
        root.join("family_a/family_plan.tsv"),
        format!(
            "{PLAN_HEAD}family_a\tjoint_call\t{}\truns\tGLnexus joint call, somalier relationship check and the family report of {all}\n\
             family_a\tcouple_carrier\tfather_a,mother_a\truns\tcarrier screen of father_a and mother_a\n",
            all.replace(", ", ",")
        ),
    )
    .unwrap();
    fs::create_dir_all(root.join("loner/logs")).unwrap();
    root
}

fn j(text: &str) -> Value {
    loads(text).unwrap_or_else(|e| panic!("{e}: {text}"))
}

fn show(v: &Value) -> String {
    dumps(v, &Dump::default()).unwrap()
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    static NULL: Value = Value::Null;
    let mut v = v;
    for k in path {
        v = match v {
            Value::Object(o) => o.get(*k).unwrap_or(&NULL),
            Value::Array(a) => k
                .parse::<usize>()
                .ok()
                .and_then(|i| a.get(i))
                .unwrap_or(&NULL),
            _ => &NULL,
        };
    }
    v
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => &[],
    }
}

/// Gives the check's tables and the reports in `d` the mark of its
/// members.tsv, as a run that wrote them all leaves them.
fn mark_as_one_run(d: &Path) {
    let mark = run_mark::of_members(d.join("members.tsv")).unwrap();
    for f in ["relationships.tsv", "sex_check.tsv"] {
        let Ok(text) = fs::read_to_string(d.join(f)) else {
            continue;
        };
        let mut lines = text.lines();
        let head = lines.next().unwrap();
        let n = head.split('\t').position(|c| c == run_mark::COLUMN);
        let mut out = match n {
            Some(_) => format!("{head}\n"),
            None => format!("{head}\t{}\n", run_mark::COLUMN),
        };
        for l in lines {
            let mut cells: Vec<&str> = l.split('\t').collect();
            cells.truncate(n.unwrap_or(cells.len()));
            cells.push(&mark);
            out.push_str(&cells.join("\t"));
            out.push('\n');
        }
        fs::write(d.join(f), out).unwrap();
    }
    for f in ["family_report.md", "ibd_report.md"] {
        if d.join(f).is_file() {
            fs::write(
                d.join(f),
                format!("# A report\n\n{}", run_mark::line(&mark)),
            )
            .unwrap();
        }
    }
}

/// A sex table with a row for each sequenced member, all as declared.
fn sexes(d: &Path) -> String {
    let mut t = "sample\tverdict\treason\n".to_owned();
    for (s, m) in members_of(d).unwrap() {
        if m.sequenced {
            t += &format!("{s}\tok\t{}, as declared\n", m.sex);
        }
    }
    t
}

/// The check's two tables anew, with a row for each sequenced member and
/// each pair of them, all as declared.
fn check_all(d: &Path) {
    let people = members_of(d).unwrap();
    let names: Vec<&String> = people
        .iter()
        .filter(|(_, m)| m.sequenced)
        .map(|(s, _)| s)
        .collect();
    let mut t = "sample_a\tsample_b\tverdict\treason\n".to_owned();
    for (i, a) in names.iter().enumerate() {
        for b in &names[i + 1..] {
            t += &format!("{a}\t{b}\tok\tas declared\n");
        }
    }
    fs::write(d.join("relationships.tsv"), t).unwrap();
    fs::write(d.join("sex_check.tsv"), sexes(d)).unwrap();
    mark_as_one_run(d);
}

/// Writes the family report of `d` anew, as the last file of the report that
/// wrote its `de_novo.tsv` and `trio_sites.tsv`.
fn seal(d: &Path) {
    let mark = run_mark::of_members(d.join("members.tsv")).unwrap();
    let screen = run_mark::screen(d).unwrap();
    fs::write(
        d.join("family_report.md"),
        format!(
            "# A report\n\n{}{}",
            run_mark::screen_line(&screen),
            run_mark::line(&mark)
        ),
    )
    .unwrap();
}

fn st(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

fn state(root: &Path, name: &str) -> Value {
    family_state(name, &root.join(name)).unwrap()
}

// --- the family's state ---------------------------------------------------------------------

const CHILDREN: &str = r#"[{"child": "child_a", "father": "father_a", "mother": "mother_a",
  "segments": "/family/family_a/child_a_segments.svg"},
 {"child": "child_b", "father": "father_a", "mother": "mother_a", "segments": null},
 {"child": "father_a", "father": "gf_a", "mother": "gm_a", "segments": null},
 {"child": "mother_a", "father": null, "mother": "gm_m", "segments": null}]"#;
const FILES: [&str; 9] = [
    "child_a_segments.svg",
    "couple_father_a_mother_a.md",
    "couple_father_a_mother_a.tsv",
    "family_plan.tsv",
    "family_report.md",
    "ibd_pairs.tsv",
    "ibd_report.md",
    "members.tsv",
    "relationships.tsv",
];

fn children_problems(s: &Value) -> Vec<String> {
    let mut out = Vec::new();
    if *at(s, &["children"]) != j(CHILDREN) {
        out.push(format!("children {}", show(at(s, &["children"]))));
    }
    let seq: Vec<(&str, bool)> = list(at(s, &["members"]))
        .iter()
        .map(|m| {
            (
                st(at(m, &["sample"])),
                *at(m, &["sequenced"]) == Value::Bool(true),
            )
        })
        .collect();
    let want = [
        ("child_a", true),
        ("child_b", true),
        ("father_a", true),
        ("mother_a", true),
        ("gf_a", true),
        ("gm_a", true),
        ("gm_m", false),
    ];
    if seq != want {
        out.push(format!("members {seq:?}"));
    }
    out
}

#[test]
fn the_family_folders_are_runs_of_kind_family() {
    let root = genome();
    let fams = families(&root);
    let names: Vec<&str> = fams.iter().map(|f| st(at(f, &["name"]))).collect();
    assert_eq!(
        names,
        ["family_a", "family_b"],
        "child_a and loner are not families"
    );
    assert!(
        fams.iter()
            .all(|f| st(at(f, &["kind"])) == "family"
                && *at(f, &["unreadable"]) == Value::Bool(false))
    );
    assert_eq!(
        st(at(&fams[0], &["dir"])),
        root.join("family_a").to_str().unwrap()
    );
    assert_eq!(list(at(&fams[0], &["members"])).len(), 7);
    // the command line lists the same
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = cli(
        &["families".into(), root.to_string_lossy().into_owned()],
        &mut out,
        &mut err,
    );
    assert_eq!(code, 0);
    assert_eq!(j(&String::from_utf8(out).unwrap()), Value::Array(fams));
}

#[test]
fn an_absent_unsequenced_member_keeps_the_family_report() {
    let root = tmp("absent-unsequenced");
    let family = root.join("family");
    fs::create_dir(&family).unwrap();
    for member in ["here", "there"] {
        fs::create_dir(root.join(member)).unwrap();
    }
    fs::write(
        family.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nabsent\tfemale\t\t\t\tno\tno\nhere\tmale\t\t\t\tyes\tyes\nthere\tfemale\t\t\t\tyes\tyes\n",
    )
    .unwrap();
    fs::write(family.join("family_report.md"), "Fixture report\n").unwrap();
    check_all(&family);
    assert!(!root.join("absent").exists());
    let page = family_state("family", &family).unwrap();
    assert!(
        list(at(&page, &["files"]))
            .iter()
            .any(|v| st(v) == "family_report.md"),
        "an absent unsequenced member must not hide the family report"
    );
}

#[test]
fn a_refused_existing_member_preference_hides_the_family_report() {
    let root = tmp("refused-member-preference");
    let family = root.join("family");
    let member = root.join("member");
    fs::create_dir(&family).unwrap();
    fs::create_dir(&member).unwrap();
    fs::write(
        family.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nmember\tfemale\t\t\t\tyes\tyes\n",
    )
    .unwrap();
    fs::write(family.join("family_report.md"), "Fixture report\n").unwrap();
    mark_as_one_run(&family);
    let source = tmp("preference-source").join("preference");
    fs::write(&source, "true\n").unwrap();
    std::os::unix::fs::symlink(
        &source,
        member.join(og_summary::secondary_findings::PREFERENCE),
    )
    .unwrap();

    let page = family_state("family", &family).unwrap();
    assert!(
        !list(at(&page, &["files"]))
            .iter()
            .any(|v| st(v) == "family_report.md")
    );
}

#[test]
fn family_a_state_is_what_the_steps_wrote() {
    let root = genome();
    let s = state(&root, "family_a");
    assert_eq!(children_problems(&s), Vec::<String>::new());
    let rel: Vec<(&str, &str, &str)> = list(at(&s, &["relationships"]))
        .iter()
        .map(|r| {
            (
                st(at(r, &["a"])),
                st(at(r, &["b"])),
                st(at(r, &["verdict"])),
            )
        })
        .collect();
    assert_eq!(
        (rel.len(), &rel[..2]),
        (
            15,
            &[("child_a", "father_a", "ok"), ("child_a", "child_b", "ok")][..]
        ),
        "the relationship check as step 38 wrote it"
    );
    assert_eq!(
        *at(&s, &["ibd_pairs"]),
        j(
            r#"[{"a": "child_a", "b": "child_b", "declared": "full siblings", "shared_cm": "2550.0", "degree": "first (full siblings)"}]"#
        ),
        "the shared segments as step 38 wrote them"
    );
    assert_eq!(
        *at(&s, &["couples"]),
        j(
            r#"[{"a": "father_a", "b": "mother_a", "relatedness": "0.01", "related_degree": null, "report": "/family/family_a/couple_father_a_mother_a.md",
               "table": "/family/family_a/couple_father_a_mother_a.tsv", "screened": true, "held": false, "held_text": null, "shared": 1, "x_linked": 1, "unresolved": 0},
              {"a": "gf_a", "b": "gm_a", "relatedness": "0.01", "related_degree": null, "report": null, "table": null, "screened": false, "held": false, "held_text": null, "shared": 0, "x_linked": 0, "unresolved": 0}]"#
        ),
        "the couple screen counted from step 39's table, the grandparents not screened"
    );
    let plan: Vec<&str> = list(at(&s, &["plan"]))
        .iter()
        .map(|r| st(at(r, &["analysis"])))
        .collect();
    assert_eq!(plan, ["joint_call", "couple_carrier"]);
    let files: Vec<&str> = list(at(&s, &["files"])).iter().map(st).collect();
    assert_eq!(
        files, FILES,
        "exactly the result files that exist (notes.txt is written by no step)"
    );
    assert_eq!(st(at(&s, &["pedigree"])), "/family/family_a/pedigree.svg");
    let b = state(&root, "family_b");
    assert_eq!(
        *at(&b, &["couples"]),
        j(
            r#"[{"a": "partner_x", "b": "partner_y", "relatedness": null, "related_degree": null, "report": null, "table": null, "screened": false, "held": false, "held_text": null, "shared": 0, "x_linked": 0, "unresolved": 0}]"#
        ),
        "family_b (pedigree.tsv only): a couple not screened yet"
    );
}

/// Step 38's checks say whether the family's results are ones it checked:
/// a pair or a member's sex that disagrees with the pedigree stopped it, and
/// what the folder still holds is not from a checked run. Pairs with no
/// `sex_check.tsv` beside them are not a whole check.
#[test]
fn a_refused_check_is_in_the_state_and_the_page() {
    let root = genome();
    let d = root.join("family_a");
    let check = |want: &str, why: &str| {
        let s = state(&root, "family_a");
        assert_eq!(*at(&s, &["check"]), j(want), "{why}");
        let page = family_page("family_a", &d).unwrap();
        assert_eq!(*at(&page, &["state", "check"]), j(want), "{why}, the page");
    };
    let sex = d.join("sex_check.tsv");
    fs::remove_file(&sex).unwrap();
    check(
        r#"{"state": "unreadable", "refused": false, "sex": null, "unreadable": "sex_check.tsv"}"#,
        "every pair ok and no sex check: neither refused nor passed",
    );
    fs::write(&sex, sexes(&d)).unwrap();
    mark_as_one_run(&d);
    check(
        r#"{"state": "passed", "refused": false, "sex": []}"#,
        "a checked family",
    );
    let disagrees = sexes(&d).replace(
        "father_a\tok\tmale, as declared",
        "father_a\tmismatch\tdeclared male, but the reads look female",
    );
    fs::write(&sex, &disagrees).unwrap();
    mark_as_one_run(&d);
    check(
        r#"{"state": "refused", "refused": true, "sex": [{"sample": "father_a", "verdict": "mismatch", "reason": "declared male, but the reads look female"}]}"#,
        "a swap that keeps every pair's relatedness",
    );
    let rel = d.join("relationships.tsv");
    let text = fs::read_to_string(&rel).unwrap();
    assert!(text.contains("\tok\t"));
    fs::write(&rel, text.replacen("\tok\t", "\tmismatch\t", 1)).unwrap();
    fs::write(&sex, sexes(&d)).unwrap();
    mark_as_one_run(&d);
    check(
        r#"{"state": "refused", "refused": true, "sex": []}"#,
        "a pair that disagrees",
    );
    fs::remove_file(&sex).unwrap();
    check(
        r#"{"state": "again", "refused": false, "sex": null, "unreadable": "sex_check.tsv"}"#,
        "not a whole check, so it says nothing, and the missing table is named",
    );
}

/// The live site takes a refused couple out of a saved summary, and says what
/// to do. A second family that accepts the couple does not bring it back; a new
/// check that accepts the refused one does.
#[test]
fn a_refused_couple_has_no_chance_until_a_check_accepts_it() {
    let root = genome();
    let rel = |fam: &str| root.join(fam).join("relationships.tsv");
    mark_as_one_run(&root.join("family_a"));
    copy_tree(&root.join("family_a"), &root.join("family_z"));
    let accepted = fs::read_to_string(rel("family_a")).unwrap();
    let saved = j(
        r#"{"sample": "father_a", "sections": {"couple": {"title": "Couple", "data": {"partner": "mother_a", "shared": [{"risk": "1 in 4"}]}}}}"#,
    );
    let served = || {
        let mut v = saved.clone();
        hold_refused(&refused_families(&root), &root.join("father_a"), &mut v);
        v
    };
    assert_eq!(served(), saved, "both families accept the couple");
    fs::write(
        rel("family_a"),
        accepted.replacen("\tok\t", "\tmismatch\t", 1),
    )
    .unwrap();
    let text = show(&served());
    assert!(!text.contains("1 in 4"), "{text}");
    assert!(
        text.contains("run the family check again (step 38, or the pipeline with the pedigree)"),
        "{text}"
    );
    fs::write(rel("family_a"), accepted).unwrap();
    assert_eq!(served(), saved, "the new check accepts it");
}

/// The couple carries the relatedness somalier measured, and its degree at
/// third degree or closer: related partners can share a variant that the
/// screen does not count. A pair without a value, a table of another run and
/// a refused family give none.
#[test]
fn a_couple_carries_the_partners_measured_relatedness() {
    let root = tmp("couple-related");
    let couple = |name: &str, relatedness: &str, verdict: &str, current: bool| {
        let d = root.join(name);
        fs::create_dir(&d).unwrap();
        fs::write(
            d.join("members.tsv"),
            "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n\
             pa\tmale\t\t\tpb\tyes\tyes\npb\tfemale\t\t\tpa\tyes\tyes\n",
        )
        .unwrap();
        // The table names the pair the other way round.
        fs::write(
            d.join("relationships.tsv"),
            format!(
                "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tverdict\treason\n\
                 pb\tpa\tpartners\t0\t{relatedness}\t{verdict}\tfixture\n"
            ),
        )
        .unwrap();
        fs::write(
            d.join("sex_check.tsv"),
            "sample\tverdict\treason\npa\tok\tmale\npb\tok\tfemale\n",
        )
        .unwrap();
        mark_as_one_run(&d);
        if !current {
            let m = d.join("members.tsv");
            let text = fs::read_to_string(&m).unwrap();
            fs::write(&m, format!("{text}pc\tmale\t\t\t\tyes\tyes\n")).unwrap();
        }
        let page = family_state(name, &d).unwrap();
        let c = list(at(&page, &["couples"]))[0].clone();
        (
            at(&c, &["relatedness"]).clone(),
            at(&c, &["related_degree"]).clone(),
        )
    };
    let none = (Value::Null, Value::Null);
    assert_eq!(
        couple("cousins", "0.13", "warn", true),
        (j(r#""0.13""#), j(r#""third degree""#))
    );
    assert_eq!(
        couple("unrelated", "0.02", "ok", true),
        (j(r#""0.02""#), Value::Null)
    );
    assert_eq!(couple("few-sites", "0.13", "not_checked", true), none);
    assert_eq!(couple("no-value", "nan", "ok", true), none);
    assert_eq!(couple("refused", "0.13", "mismatch", true), none);
    assert_eq!(couple("stale", "0.13", "warn", false), none);
    // Without a readable sex check, a refusal cannot be ruled out: no value.
    let d = root.join("cousins");
    let related = || {
        let page = family_state("cousins", &d).unwrap();
        at(&list(at(&page, &["couples"]))[0], &["relatedness"]).clone()
    };
    assert_eq!(related(), j(r#""0.13""#));
    fs::write(d.join("sex_check.tsv"), "").unwrap();
    assert_eq!(related(), Value::Null);
}

/// While step 38 runs again after it refused the family, nothing says any
/// longer that it was refused, and no result comes back: the couple below says
/// that the check is not finished.
#[test]
fn a_refused_family_shows_no_couple_screen_while_step_38_runs_again() {
    let root = genome();
    let d = root.join("family_a");
    let pairs = d.join("relationships.tsv");
    let text = fs::read_to_string(&pairs).unwrap();
    fs::write(&pairs, text.replacen("\tok\t", "\tmismatch\t", 1)).unwrap();
    let couple = || {
        let page = family_page("family_a", &d).unwrap();
        assert_eq!(show(at(&page, &["couples"])), "{}");
        let s = at(&page, &["state"]);
        let files = show(at(s, &["files"]));
        assert!(!files.contains("couple_"), "{files}");
        let c = &list(at(s, &["couples"]))[0];
        assert_eq!(at(c, &["held"]), &Value::Bool(true));
        assert_eq!(at(c, &["shared"]), &Value::Int(0));
        (
            st(at(s, &["check", "state"])).to_owned(),
            st(at(c, &["held_text"])).to_owned(),
        )
    };
    let (state, says) = couple();
    assert_eq!(state, "refused");
    assert_eq!(
        says,
        "father_a and mother_a: the carrier screen is not shown, because the relationship check refused \
         this family (step 38)."
    );
    let old = d.join("previous/20260101T000000Z-1");
    fs::create_dir_all(&old).unwrap();
    for f in [
        "relationships.tsv",
        "sex_check.tsv",
        "family_report.md",
        "ibd_report.md",
    ] {
        fs::rename(d.join(f), old.join(f)).unwrap();
    }
    let (state, says) = couple();
    assert_eq!(state, "again");
    assert_eq!(
        says,
        "father_a and mother_a: the carrier screen is not shown: the family's relationship check (step 38) \
         is not finished. If step 38 is running, wait until it ends. If not, run it again."
    );
    // nothing is read in previous/: a check there that passed changes nothing
    fs::write(old.join("relationships.tsv"), &text).unwrap();
    assert_eq!(couple().0, "again");
    fs::write(&pairs, &text).unwrap();
    fs::rename(old.join("sex_check.tsv"), d.join("sex_check.tsv")).unwrap();
    let page = family_page("family_a", &d).unwrap();
    let c = &list(at(&page, &["state", "couples"]))[0];
    assert_eq!(
        at(c, &["held"]),
        &Value::Bool(false),
        "the new check passed"
    );
}

/// The page of a family that passed holds the couple of a person whom another
/// family's check refused, and says that it is about another folder.
#[test]
fn the_check_of_another_family_holds_a_couple_here_too() {
    let root = genome();
    let other = root.join("family_c");
    fs::create_dir(&other).unwrap();
    fs::write(
        other.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nmother_a\tfemale\t\t\t\tyes\tyes\nz\tmale\t\t\t\tyes\tyes\n",
    )
    .unwrap();
    check_all(&other);
    let couple = || {
        let page = family_page("family_a", &root.join("family_a")).unwrap();
        let couples = show(at(&page, &["couples"]));
        let c = list(at(&page, &["state", "couples"]))[0].clone();
        let check = st(at(&page, &["state", "check", "state"])).to_owned();
        (
            couples.contains("\"father_a mother_a\""),
            check,
            st(at(&c, &["held_text"])).to_owned(),
        )
    };
    assert_eq!(couple(), (true, "passed".into(), String::new()), "control");
    let pairs = other.join("relationships.tsv");
    let text = fs::read_to_string(&pairs).unwrap();
    fs::write(&pairs, text.replace("\tok\t", "\tmismatch\t")).unwrap();
    let want = "father_a and mother_a: the carrier screen is not shown, because of the relationship check of \
                another family folder (step 38).";
    assert_eq!(couple(), (false, "passed".into(), want.into()));
}

/// `sex_check.tsv` or a report of step 38 that cannot be read leaves out only
/// what rests on it: the page and the members stay, and the check names the
/// file. The pairs alone are no whole check, so the page neither shows nor
/// offers them until the file can be read again.
#[test]
fn a_check_file_that_cannot_be_read_does_not_take_the_page_away() {
    let root = genome();
    let d = root.join("family_a");
    let sex = d.join("sex_check.tsv");
    fs::write(&sex, sexes(&d)).unwrap();
    mark_as_one_run(&d);
    if !blocked(&sex) {
        unblock(&sex);
        eprintln!("[SKIP] chmod 0 does not stop this user reading");
        return;
    }
    unblock(&sex);
    let whole = family_page("family_a", &d).unwrap();
    let count = |p: &Value, k: &str| list(at(p, &[k])).len();
    // The rows of the pairs, in the page and in its state, and their file.
    let pairs = |p: &Value| {
        let files = show(at(p, &["state", "files"]));
        (
            count(p, "relationships"),
            list(at(p, &["state", "relationships"])).len(),
            files.contains("\"relationships.tsv\""),
        )
    };
    let all = pairs(&whole);
    assert!(all.0 > 0 && all.1 > 0 && all.2 && count(&whole, "ibd_pairs") > 0);

    assert!(blocked(&sex));
    let page = family_page("family_a", &d);
    let fams = families(&root);
    unblock(&sex);
    let page = page.expect("the page is built without sex_check.tsv");
    let want =
        r#"{"state": "unreadable", "refused": false, "sex": null, "unreadable": "sex_check.tsv"}"#;
    assert_eq!(*at(&page, &["state", "check"]), j(want));
    assert_eq!(
        *at(&page, &["layout"]),
        *at(&whole, &["layout"]),
        "the layout does not rest on it"
    );
    assert_eq!(pairs(&page), (0, 0, false), "a part of a check");
    assert_eq!(pairs(&family_page("family_a", &d).unwrap()), all, "back");
    let table = fs::read(&sex).unwrap();
    fs::remove_file(&sex).unwrap();
    let page = family_page("family_a", &d).unwrap();
    assert_eq!(pairs(&page), (0, 0, false), "the sexes are not there");
    fs::write(&sex, table).unwrap();
    assert_eq!(pairs(&family_page("family_a", &d).unwrap()), all, "back");
    assert_eq!(count(&page, "ibd_pairs"), 0, "the sexes may disagree");
    assert_eq!(show(at(&page, &["couples"])), "{}", "nor a couple screen");
    let couple = &list(at(&page, &["state", "couples"]))[0];
    assert_eq!(
        at(couple, &["held"]),
        &Value::Bool(true),
        "{}",
        show(couple)
    );
    assert!(st(at(couple, &["held_text"])).contains("(step 38) is not finished"));
    assert_eq!(*at(&fams[0], &["unreadable"]), Value::Bool(false));

    let report = d.join("ibd_report.md");
    assert!(blocked(&report));
    let page = family_page("family_a", &d);
    unblock(&report);
    let page = page.expect("the page is built without ibd_report.md");
    let want = r#"{"state": "passed", "refused": false, "sex": [], "unreadable": "ibd_report.md"}"#;
    assert_eq!(*at(&page, &["state", "check"]), j(want));
    assert_eq!(count(&page, "ibd_pairs"), 0);
    assert_eq!(*at(&page, &["segments"]), *at(&whole, &["segments"]));

    let rel = d.join("relationships.tsv");
    let text = fs::read_to_string(&rel).unwrap();
    fs::write(&rel, text.replacen("\tok\t", "\tmismatch\t", 1)).unwrap();
    assert!(blocked(&sex));
    let page = family_page("family_a", &d);
    unblock(&sex);
    let page = page.unwrap();
    assert_eq!(
        *at(&page, &["state", "check", "state"]),
        Value::Str("again".into()),
        "a pair that disagrees, without the sexes"
    );
}

/// A family of two partners that passed, with their couple's two files.
fn partners(a: &str, b: &str, file: &str, of: (&str, &str)) -> PathBuf {
    let d = tmp("partners").join("fam");
    fs::create_dir(&d).unwrap();
    fs::write(
        d.join("members.tsv"),
        format!(
            "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\n\
             {a}\tfemale\t\t\t{b}\tyes\tyes\tr\n{b}\tmale\t\t\t{a}\tyes\tyes\tr\n"
        ),
    )
    .unwrap();
    check_all(&d);
    let from = repo().join("tests/fixtures/families_live/family_a/couple_father_a_mother_a.tsv");
    let table = fs::read_to_string(from).unwrap();
    let table = table.replace("father_a", of.0).replace("mother_a", of.1);
    fs::write(d.join(format!("{file}.tsv")), table).unwrap();
    let report = format!("# Couple carrier screen: {} and {}\n", of.0, of.1);
    fs::write(d.join(format!("{file}.md")), report).unwrap();
    d
}

/// The rows of the page's one couple, and whether it offers their two files.
fn couple_of(d: &Path) -> (usize, usize) {
    let page = family_page("fam", d).unwrap();
    let rows = match at(&page, &["couples"]) {
        Value::Object(o) => o.values().map(|rows| list(rows).len()).sum(),
        _ => 0,
    };
    let files = list(at(&page, &["state", "files"])).iter();
    let files = files.filter(|f| st(f).starts_with("couple_"));
    (rows, files.count())
}

/// `couple_A_B_C` is a file of A and B_C, or of A_B and C. The page of the
/// first two offers it only when it is theirs.
#[test]
fn a_couple_file_of_two_others_with_the_same_name_is_not_offered() {
    let (rows, files) = couple_of(&partners("A", "B_C", "couple_A_B_C", ("A", "B_C")));
    assert!(rows > 0 && files == 2, "control: {rows} {files}");
    let d = partners("A", "B_C", "couple_A_B_C", ("A_B", "C"));
    assert_eq!(couple_of(&d), (0, 0));
    // A table without a row is of the report beside it.
    let header = |d: &Path| {
        let f = d.join("couple_A_B_C.tsv");
        let text = fs::read_to_string(&f).unwrap();
        fs::write(&f, format!("{}\n", text.lines().next().unwrap())).unwrap();
    };
    header(&d);
    assert_eq!(couple_of(&d), (0, 0));
    let d = partners("A", "B_C", "couple_A_B_C", ("A", "B_C"));
    header(&d);
    assert_eq!(couple_of(&d), (0, 2));
}

/// `NA` is a name for a sample. Where no sample has it, it is no relative.
#[test]
fn a_sample_named_na_is_on_the_page_of_a_family_that_passed() {
    let d = partners("B", "NA", "couple_B_NA", ("B", "NA"));
    let page = family_page("fam", &d).unwrap();
    assert_eq!(st(at(&page, &["state", "check", "state"])), "passed");
    let members = show(at(&page, &["state", "members"]));
    assert!(members.contains("\"NA\""), "{members}");
    let (rows, files) = couple_of(&d);
    assert!(rows > 0 && files == 2, "{rows} {files}");
    // The same two words with no such sample: B has no partner.
    let members = d.join("members.tsv");
    let text = fs::read_to_string(&members).unwrap();
    fs::write(
        &members,
        text.replace("\nNA\tmale\t\t\tB", "\nC\tmale\t\t\t"),
    )
    .unwrap();
    check_all(&d);
    let page = family_page("fam", &d).unwrap();
    assert_eq!(st(at(&page, &["state", "check", "state"])), "passed");
    assert_eq!(show(at(&page, &["state", "couples"])), "[]");
    assert_eq!(couple_of(&d), (0, 0));
}

/// Step 38's reason for declared full siblings at 0 of 12,000 opposite
/// homozygotes (og family check).
const SIBLING_WARNING: &str = "first degree, but opposite homozygotes at only 0.0% of sites, the \
    pattern of a parent and child, who share an allele at every site (full siblings usually do \
    not). The 1% cut is not validated for siblings across ancestry, marker coverage and related \
    parents: check this pedigree line";

/// Declared full siblings with a parent and child's opposite homozygotes:
/// step 38's `warn` keeps its reason, the cut not validated for siblings,
/// in the state (the results' family card) and on the family page (its
/// rows and its state).
#[test]
fn a_sibling_warning_keeps_its_reason_in_the_state_and_the_page() {
    let root = genome();
    let p = root.join("family_a/relationships.tsv");
    let text = fs::read_to_string(&p).unwrap();
    let ok = "child_a\tchild_b\tfull siblings\t0.5\t0.51\t200\t0.04\t2600\t5000\tok\tsame degree as declared";
    assert!(text.contains(ok));
    fs::write(
        &p,
        text.replace(
            ok,
            &format!("child_a\tchild_b\tfull siblings\t0.5\t0.50\t0\t0\t6000\t12000\twarn\t{SIBLING_WARNING}"),
        ),
    )
    .unwrap();
    let pair = |rows: &Value, b: &str| -> (String, String) {
        let row = list(rows)
            .iter()
            .find(|r| st(at(r, &[b])) == "child_b")
            .unwrap_or_else(|| panic!("no child_b row: {}", show(rows)));
        (
            st(at(row, &["verdict"])).to_owned(),
            st(at(row, &["reason"])).to_owned(),
        )
    };
    let want = ("warn".to_owned(), SIBLING_WARNING.to_owned());
    let s = state(&root, "family_a");
    assert_eq!(pair(at(&s, &["relationships"]), "b"), want);
    let page = family_page("family_a", &root.join("family_a")).unwrap();
    assert_eq!(pair(at(&page, &["relationships"]), "sample_b"), want);
    assert_eq!(pair(at(&page, &["state", "relationships"]), "b"), want);
}

#[test]
fn control_a_swapped_parent_in_the_state() {
    let root = genome();
    let p = root.join("family_a/members.tsv");
    let text = fs::read_to_string(&p).unwrap();
    fs::write(
        &p,
        text.replace(
            "child_a\tfemale\tfather_a\tmother_a",
            "child_a\tfemale\tgf_a\tmother_a",
        ),
    )
    .unwrap();
    assert!(
        !children_problems(&state(&root, "family_a")).is_empty(),
        "control: a swapped parent was NOT caught"
    );
}

#[test]
fn a_link_out_of_the_folder_is_not_listed_or_read() {
    let root = genome();
    let rep = root.join("family_a/ibd_report.md");
    fs::remove_file(&rep).unwrap();
    std::os::unix::fs::symlink(repo().join("README.md"), &rep).unwrap();
    let outside = root.join("outside-folder-name.tsv");
    fs::write(&outside, "sample_a\tsample_b\tverdict\nx\ty\tok\n").unwrap();
    let rel = root.join("family_a/relationships.tsv");
    fs::remove_file(&rel).unwrap();
    std::os::unix::fs::symlink(&outside, &rel).unwrap();
    let s = state(&root, "family_a");
    let files: Vec<&str> = list(at(&s, &["files"])).iter().map(st).collect();
    assert!(
        !files.contains(&"ibd_report.md") && !files.contains(&"relationships.tsv"),
        "{files:?}"
    );
    assert!(
        list(at(&s, &["relationships"])).is_empty(),
        "a table linking out of the folder is not read"
    );
    assert!(!show(&s).contains("outside-folder-name"));
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = cli(
        &[
            "files".into(),
            root.join("family_a").to_string_lossy().into_owned(),
        ],
        &mut out,
        &mut err,
    );
    assert_eq!(code, 0);
    assert_eq!(
        j(&String::from_utf8(out).unwrap()),
        *at(&s, &["files"]),
        "og live family files is the state's list"
    );
}

#[test]
fn a_members_file_with_no_rows_is_an_error() {
    let root = genome();
    let empty = root.join("family_empty");
    fs::create_dir_all(&empty).unwrap();
    let head = fs::read_to_string(root.join("family_a/members.tsv")).unwrap();
    fs::write(
        empty.join("members.tsv"),
        head.lines().next().unwrap().to_owned() + "\n",
    )
    .unwrap();
    let s = state(&root, "family_empty");
    let fixed = "the pedigree could not be read: og live family files FOLDER says why";
    assert_eq!(st(at(&s, &["error"])), fixed, "{}", show(&s));
    let fam = families(&root)
        .into_iter()
        .find(|f| st(at(f, &["name"])) == "family_empty")
        .unwrap();
    assert!(
        list(at(&fam, &["members"])).is_empty() && *at(&fam, &["unreadable"]) == Value::Bool(true)
    );
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = cli(
        &["svg".into(), empty.to_string_lossy().into_owned()],
        &mut out,
        &mut err,
    );
    assert_eq!(code, 2, "no pedigree to draw");
    let page = family_page("family_empty", &empty).unwrap();
    assert_eq!(*at(&page, &["layout"]), Value::Null);
}

/// chmod 0 blocks the read unless the test runs as root.
fn blocked(p: &Path) -> bool {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(p, fs::Permissions::from_mode(0o000)).unwrap();
    fs::read(p).is_err()
}

fn unblock(p: &Path) {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(p, fs::Permissions::from_mode(0o644)).unwrap();
}

#[test]
fn a_file_that_cannot_be_read_gives_no_page_and_an_unreadable_family() {
    let root = genome();
    let d = root.join("family_a");
    let rel = d.join("relationships.tsv");
    if !blocked(&rel) {
        unblock(&rel);
        eprintln!("[SKIP] chmod 0 does not stop this user reading");
        return;
    }
    let page = family_page("family_a", &d);
    let fams = families(&root);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = cli(
        &["page".into(), d.to_string_lossy().into_owned()],
        &mut out,
        &mut err,
    );
    unblock(&rel);
    assert!(page.is_err(), "family.json is not built");
    let err = String::from_utf8(err).unwrap();
    assert!(
        code == 1 && out.is_empty() && err.contains("PermissionError") && !err.contains("/"),
        "{code} {err}"
    );
    let a = &fams[0];
    assert!(
        *at(a, &["unreadable"]) == Value::Bool(true) && list(at(a, &["members"])).len() == 7,
        "{}",
        show(a)
    );
    let reopened = families(&root);
    assert_eq!(
        *at(&reopened[0], &["unreadable"]),
        Value::Bool(false),
        "readable again at once"
    );
    let mem = d.join("members.tsv");
    if blocked(&mem) {
        let fams = families(&root);
        unblock(&mem);
        assert!(
            list(at(&fams[0], &["members"])).is_empty()
                && *at(&fams[0], &["unreadable"]) == Value::Bool(true)
        );
    } else {
        unblock(&mem);
    }
}

// --- the depth of the page: stretches, trio tables ----------------------------------------

fn segment_problems(page: &Value, d: &Path) -> Vec<String> {
    let rows = read_tsv(&d.join("DEMO-003_segments.tsv")).unwrap();
    let got = list(at(page, &["segments", "DEMO-003"]));
    let mut out = Vec::new();
    let key = |r: &Value| ["side", "chrom", "start", "end"].map(|k| st(at(r, &[k])).to_owned());
    let want: Vec<[String; 4]> = rows
        .iter()
        .map(|r| ["side", "chrom", "start", "end"].map(|k| r.get(k).cloned().unwrap_or_default()))
        .collect();
    if rows.is_empty() || got.iter().map(key).collect::<Vec<_>>() != want {
        out.push(format!(
            "{} stretches against {} rows",
            got.len(),
            rows.len()
        ));
    }
    let chroms: Vec<&str> = list(at(page, &["chrom_lengths"]))
        .iter()
        .map(|c| st(at(c, &["0"])))
        .collect();
    let want: Vec<String> = (1..=22)
        .map(|i| format!("chr{i}"))
        .chain(["chrX".into()])
        .collect();
    if chroms != want {
        out.push(format!("lengths {chroms:?}"));
    }
    if *at(page, &["chrom_lengths", "0", "1"]) != Value::Int(248956422) {
        out.push("chr1's length".into());
    }
    out
}

fn pair_problems(page: &Value) -> Vec<String> {
    let rank = |p: &str| match p {
        "in trans" => 0,
        "in cis" => 2,
        _ => 1,
    };
    let phases: Vec<&str> = list(at(page, &["compound_het"]))
        .iter()
        .map(|r| st(at(r, &["phase"])))
        .collect();
    let mut sorted = phases.clone();
    sorted.sort_by_key(|p| rank(p));
    let mut out = Vec::new();
    if phases.first() != Some(&"in trans") || phases != sorted {
        out.push(format!("order {phases:?}"));
    }
    if list(at(page, &["de_novo"])).len() != 2 {
        out.push("de novo rows".into());
    }
    out
}

#[test]
fn stretches_and_trio_tables_as_the_steps_wrote_them() {
    let page = family_page("DEMO-FAMILY", &demo()).unwrap();
    assert_eq!(segment_problems(&page, &demo()), Vec::<String>::new());
    let mut wrong = page.clone();
    if let Value::Object(o) = &mut wrong
        && let Some(Value::Object(s)) = o.get_mut("segments")
        && let Some(Value::Array(a)) = s.get_mut("DEMO-003")
    {
        a.reverse();
    }
    assert!(
        !segment_problems(&wrong, &demo()).is_empty(),
        "control: the stretches in another order"
    );
    assert_eq!(
        pair_problems(&page),
        Vec::<String>::new(),
        "the compound-het pairs in trans first, both de novo rows"
    );
    let mut planted = page.clone();
    let file_order: Vec<Value> = read_tsv(&demo().join("compound_het.tsv"))
        .unwrap()
        .iter()
        .map(|r| {
            Value::Object(
                r.iter()
                    .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                    .collect(),
            )
        })
        .collect();
    if let Value::Object(o) = &mut planted {
        o.insert("compound_het".into(), Value::Array(file_order));
    }
    assert!(
        !pair_problems(&planted).is_empty(),
        "control: the pairs left in file order"
    );
    // the de novo row's own columns only: the parents' depth and quality are not on the page
    let row = at(&page, &["de_novo", "0"]);
    assert!(
        *at(row, &["father_dp"]) == Value::Null && st(at(row, &["child_ab"])) == "0.47",
        "{}",
        show(row)
    );
}

fn bare_ok(p: &Value) -> bool {
    *at(p, &["trio_files"]) == j(r#"{"de_novo.tsv": false, "compound_het.tsv": false}"#)
        && list(at(p, &["de_novo"])).is_empty()
        && list(at(p, &["compound_het"])).is_empty()
        && *at(p, &["segments"]) == j("{}")
}

#[test]
fn a_family_without_the_trio_files_says_so() {
    let bare = tmp("bare");
    fs::copy(demo().join("members.tsv"), bare.join("members.tsv")).unwrap();
    assert!(bare_ok(&family_page("bare", &bare).unwrap()));
    for f in [
        "de_novo.tsv",
        "relationships.tsv",
        "sex_check.tsv",
        "family_report.md",
    ] {
        fs::copy(demo().join(f), bare.join(f)).unwrap();
    }
    assert!(
        !bare_ok(&family_page("bare", &bare).unwrap()),
        "control: a planted de_novo.tsv"
    );
}

// --- a refused family's results in a member's summary -----------------------------------------

/// A couple table with no finding names no partner, so the pedigree of the
/// refused family does.
#[test]
fn a_refused_couple_with_no_finding_is_held_too() {
    let people = |partner: &str| {
        let root = tmp("couple-people");
        let d = root.join("fam");
        fs::create_dir(&d).unwrap();
        fs::write(
            d.join("members.tsv"),
            format!("sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nS1\tfemale\t\t\t{partner}\tyes\tyes\nS2\tmale\t\t\t\tyes\tyes\n"),
        )
        .unwrap();
        fs::write(
            d.join("relationships.tsv"),
            "sample_a\tsample_b\tverdict\treason\nS1\tS2\tmismatch\tfixture\n",
        )
        .unwrap();
        fs::write(d.join("sex_check.tsv"), sexes(&d)).unwrap();
        mark_as_one_run(&d);
        refused_families(&root)
    };
    let state = |sample: &str, section: &str, refused: &og_pedigree::gate::Gate| {
        let mut v = j(&format!(
            r#"{{"sample": "{sample}", "sections": {{"couple": {section}}}, "not_assessed": []}}"#
        ));
        og_live::family::hold_refused(refused, sample.as_ref(), &mut v);
        st(at(&v, &["sections", "couple", "state"])).to_owned()
    };
    let empty = r#"{"title": "Couple", "state": "ok", "data": {"partner": null, "shared": []}}"#;
    let couple = people("S2");
    assert_eq!(state("S1", empty, &couple), "unreadable");
    assert_eq!(
        state("S2", empty, &couple),
        "unreadable",
        "named by the other"
    );
    // S1's own sample may be another person's: held with any partner
    assert_eq!(state("S1", empty, &people("")), "unreadable");
    let outside = r#"{"title": "Couple", "state": "ok", "data": {"partner": "S7"}}"#;
    assert_eq!(state("S1", outside, &couple), "unreadable");
    // controls: a person outside the family, and no couple screen
    assert_eq!(state("S9", empty, &couple), "ok");
    assert_eq!(state("S9", outside, &couple), "ok");
    assert_eq!(
        state(
            "S1",
            r#"{"title": "Couple", "state": "not_run", "data": {}}"#,
            &couple
        ),
        "not_run"
    );
}

// --- the members side by side -------------------------------------------------------------

fn summary(cyp: &str, cpic: &[(&str, &str, &str)], hap: &str, y: Option<&str>) -> Value {
    let genes: Vec<String> = cpic
        .iter()
        .map(|(g, d, p)| format!(r#"{{"gene": "{g}", "diplotype": "{d}", "phenotype": "{p}"}}"#))
        .collect();
    let y = y
        .map(|y| format!(r#", "y_tree": {{"state": "ok", "data": {{"haplogroup": "{y}"}}}}"#))
        .unwrap_or_default();
    j(&format!(
        r#"{{"cyp2d6": {{"calls": {{"pypgx": "{cyp}", "Cyrius": "{cyp}"}}, "agree": true}}, "sections": {{
           "cpic": {{"state": "ok", "data": {{"genes": [{}]}}}},
           "haplogroup": {{"state": "ok", "data": {{"haplogroup": "{hap}"}}}},
           "bloodtype": {{"state": "ok", "data": {{"abo": "A1", "rhd": "D+"}}}}{y}}}}}"#,
        genes.join(", ")
    ))
}

fn set(v: &mut Value, path: &[&str], x: Value) {
    let mut v = v;
    for k in &path[..path.len() - 1] {
        v = match v {
            Value::Object(o) => o
                .entry((*k).to_owned())
                .or_insert_with(|| Value::Object(Default::default())),
            _ => panic!("not an object at {k}"),
        };
    }
    if let Value::Object(o) = v {
        o.insert(path[path.len() - 1].to_owned(), x);
    }
}

fn stale_summary(state: &str) -> Value {
    let mut s = summary(
        "*1/*1",
        &[("DPYD", "Reference/Reference", "Normal Metabolizer")],
        "H1",
        None,
    );
    set(
        &mut s,
        &["sections", "bloodtype"],
        j(&format!(
            r#"{{"state": "{state}", "data": {{"abo": "A1", "rhd": "D+", "systems": [{{"system": "ABO", "phenotype": "A1"}},
               {{"system": "RhD", "phenotype": "D+"}}, {{"system": "Kell", "phenotype": "K-k+"}},
               {{"system": "Duffy", "phenotype": "Fy(a+b-)"}}]}}}}"#
        )),
    );
    s
}

/// Every side-by-side source present and complete, with PharmCAT's CYP2D6
/// call, the Y haplogroup from y_haplogroup alone (the fallback), and one
/// section, `key`, in the given state.
fn source_summary(key: &str, state: &str) -> Value {
    let mut s = summary(
        "*1/*1",
        &[("DPYD", "Reference/Reference", "Normal Metabolizer")],
        "H1",
        None,
    );
    set(
        &mut s,
        &["cyp2d6", "calls", "PharmCAT"],
        Value::Str("*1/*1".into()),
    );
    set(
        &mut s,
        &["sections", "hla"],
        j(
            r#"{"state": "ok", "data": {"loci": [{"gene": "HLA-A", "alleles": ["A*01:01", "A*02:01"]}]}}"#,
        ),
    );
    set(
        &mut s,
        &["sections", "y_haplogroup"],
        j(r#"{"state": "ok", "data": {"haplogroup": "R-M269"}}"#),
    );
    set(
        &mut s,
        &["sections", key, "state"],
        Value::Str(state.into()),
    );
    s
}

fn names(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_owned()).collect()
}

fn sums(pairs: &[(&str, Option<Value>)]) -> HashMap<String, Option<Value>> {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_owned(), v.clone()))
        .collect()
}

fn abc() -> HashMap<String, Option<Value>> {
    sums(&[
        (
            "A",
            Some(summary(
                "*1/*4",
                &[
                    ("CYP2D6", "*1/*4", "Intermediate Metabolizer"),
                    ("CYP2C19", "*1/*2", "Intermediate Metabolizer"),
                    ("DPYD", "Reference/Reference", "Normal Metabolizer"),
                ],
                "H1",
                Some("I-M253"),
            )),
        ),
        (
            "B",
            Some(summary(
                "*1/*1",
                &[("DPYD", "Reference/Reference", "Normal Metabolizer")],
                "U5",
                None,
            )),
        ),
        ("C", None),
    ])
}

fn row<'a>(sb: &'a Value, group: &str, label: &str) -> Option<&'a Value> {
    list(at(sb, &["rows"]))
        .iter()
        .find(|r| st(at(r, &["group"])) == group && st(at(r, &["label"])) == label)
}

fn values(sb: &Value, group: &str, label: &str) -> Vec<String> {
    row(sb, group, label)
        .map(|r| {
            list(at(r, &["values"]))
                .iter()
                .map(|v| st(v).to_owned())
                .collect()
        })
        .unwrap_or_default()
}

fn side_problems(sb: &Value) -> Vec<String> {
    let want: [(&str, &str, [&str; 3]); 6] = [
        (
            "Medicines",
            "CYP2D6 (callers)",
            [
                "pypgx *1/*4, Cyrius *1/*4 (callers agree)",
                "pypgx *1/*1, Cyrius *1/*1 (callers agree)",
                "no summary yet",
            ],
        ),
        (
            "Medicines",
            "CYP2C19",
            ["*1/*2 \"Intermediate Metabolizer\"", ".", "no summary yet"],
        ),
        (
            "Medicines",
            "CYP2D6",
            ["*1/*4 \"Intermediate Metabolizer\"", ".", "no summary yet"],
        ),
        (
            "Medicines",
            "DPYD",
            [
                "Reference/Reference \"Normal Metabolizer\"",
                "Reference/Reference \"Normal Metabolizer\"",
                "no summary yet",
            ],
        ),
        (
            "Haplogroups",
            "Y chromosome",
            ["I-M253", ".", "no summary yet"],
        ),
        ("Blood groups", "ABO", ["A1", "A1", "no summary yet"]),
    ];
    let mut out: Vec<String> = want
        .iter()
        .filter(|(g, l, v)| values(sb, g, l) != *v)
        .map(|(g, l, v)| format!("{g} {l}: {:?} != {v:?}", values(sb, g, l)))
        .collect();
    if *at(sb, &["members"]) != j(r#"["A", "B", "C"]"#) {
        out.push("members".into());
    }
    let order = ["Medicines", "HLA", "Haplogroups", "Blood groups"];
    let groups: Vec<usize> = list(at(sb, &["rows"]))
        .iter()
        .map(|r| {
            order
                .iter()
                .position(|g| *g == st(at(r, &["group"])))
                .unwrap()
        })
        .collect();
    if !groups.is_sorted() {
        out.push(format!("groups out of order {groups:?}"));
    }
    out
}

#[test]
fn the_members_side_by_side() {
    let sb = side_by_side(&names(&["A", "B", "C"]), &abc());
    assert_eq!(side_problems(&sb), Vec::<String>::new());
    let mut dropped = abc();
    dropped.insert("A".into(), None);
    assert!(
        !side_problems(&side_by_side(&names(&["A", "B", "C"]), &dropped)).is_empty(),
        "control: member A's summary dropped"
    );
}

/// A gene PharmCAT and pypgx (step 32) disagree on: the member's CPIC cell
/// names pypgx's call and says PharmCAT's is not confirmed; another gene,
/// and another member, keep the plain call.
#[test]
fn a_gene_pharmcat_and_pypgx_disagree_on_reads_as_not_confirmed() {
    let mut members = abc();
    let a = members.get_mut("A").unwrap().as_mut().unwrap();
    set(
        a,
        &["sections", "pypgx"],
        j(r#"{"state": "ok", "data": {"comparison": {"conflicts": 1,
            "conflict_genes": [{"gene": "CYP2C19", "pharmcat": "*1/*2", "pypgx": "*2/*2"}]}}}"#),
    );
    let sb = side_by_side(&names(&["A", "B", "C"]), &members);
    assert_eq!(
        values(&sb, "Medicines", "CYP2C19"),
        [
            "*1/*2 \"Intermediate Metabolizer\" (pypgx *2/*2: not confirmed)",
            ".",
            "no summary yet"
        ]
    );
    // Both phenotypes normal, no copy-number change: pypgx's call alone.
    let a = members.get_mut("A").unwrap().as_mut().unwrap();
    set(
        a,
        &["sections", "pypgx"],
        j(
            r#"{"state": "ok", "data": {"comparison": {"conflicts": 1, "conflict_genes": [
            {"gene": "CYP2C19", "pharmcat": "*1/*2", "pypgx": "*2/*2", "both_normal": true}]}}}"#,
        ),
    );
    let sb = side_by_side(&names(&["A", "B", "C"]), &members);
    assert_eq!(
        values(&sb, "Medicines", "CYP2C19")[0],
        "*1/*2 \"Intermediate Metabolizer\" (pypgx *2/*2)"
    );
    assert_eq!(
        values(&sb, "Medicines", "CYP2D6"),
        ["*1/*4 \"Intermediate Metabolizer\"", ".", "no summary yet"]
    );
    // Step 27 read a file of an earlier run too: the cell says both.
    for (normal, said) in [("false", ": not confirmed"), ("true", "")] {
        let a = members.get_mut("A").unwrap().as_mut().unwrap();
        set(
            a,
            &["sections", "cpic", "older_files"],
            j(r#"[{"file": "pypgx/A_pypgx_summary.tsv"}]"#),
        );
        set(
            a,
            &["sections", "pypgx"],
            j(&format!(
                r#"{{"state": "ok", "data": {{"comparison": {{"conflicts": 1, "conflict_genes": [
                {{"gene": "CYP2C19", "pharmcat": "*1/*2", "pypgx": "*2/*2", "both_normal": {normal}}}]}}}}}}"#
            )),
        );
        let sb = side_by_side(&names(&["A", "B", "C"]), &members);
        assert_eq!(
            values(&sb, "Medicines", "CYP2C19")[0],
            format!(
                "*1/*2 \"Intermediate Metabolizer\" (pypgx *2/*2{said}) (in part from an earlier run)"
            )
        );
    }
}

/// Step 32 alone ran again after step 27: the comparison is gone, step 27's
/// warning is not. The cell stays "not confirmed" and names no pypgx call.
#[test]
fn a_disagreement_of_an_earlier_comparison_stays_in_the_cell() {
    let mut members = abc();
    let a = members.get_mut("A").unwrap().as_mut().unwrap();
    let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*2 (Intermediate Metabolizer), pypgx called *2/*2 (Poor Metabolizer).";
    set(
        a,
        &["sections", "cpic", "data", "warnings"],
        j(&format!(r#"["{warning}"]"#)),
    );
    set(
        a,
        &["sections", "pypgx"],
        j(r#"{"state": "ok", "data": {"genes_called": 1}}"#),
    );
    let sb = side_by_side(&names(&["A", "B", "C"]), &members);
    assert_eq!(
        values(&sb, "Medicines", "CYP2C19")[0],
        "*1/*2 \"Intermediate Metabolizer\" (not confirmed: step 27 compared an earlier pypgx call, which differed; run step 27 again)"
    );
    // Control: another gene keeps the plain call.
    assert_eq!(
        values(&sb, "Medicines", "CYP2D6")[0],
        "*1/*4 \"Intermediate Metabolizer\""
    );
}

/// A member's CPIC call that step 27 marked as genotyping array data keeps
/// that note on the family page; a call without it shows none.
#[test]
fn a_cpic_call_from_array_data_is_marked_side_by_side() {
    let review = "Genotyping array call. Confirm with clinical testing";
    let mut chip = summary(
        "*1/*1",
        &[("DPYD", "*1/*2A", "Intermediate Metabolizer")],
        "H1",
        None,
    );
    set(
        &mut chip,
        &["sections", "cpic", "data", "genes"],
        j(
            r#"[{"gene": "DPYD", "diplotype": "*1/*2A", "phenotype": "Intermediate Metabolizer",
              "call_source": "genotyping array"}]"#,
        ),
    );
    let plain = summary(
        "*1/*1",
        &[("DPYD", "*1/*2A", "Intermediate Metabolizer")],
        "H1",
        None,
    );
    let sb = side_by_side(
        &names(&["A", "B"]),
        &sums(&[("A", Some(chip)), ("B", Some(plain))]),
    );
    assert_eq!(
        values(&sb, "Medicines", "DPYD"),
        vec![
            format!("*1/*2A \"Intermediate Metabolizer\" [{review}]"),
            "*1/*2A \"Intermediate Metabolizer\"".to_owned(),
        ]
    );
}

#[test]
fn the_haplogroup_rows_carry_the_one_line_note() {
    use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};
    let sb = side_by_side(&names(&["A", "B", "C"]), &abc());
    let note = |g: &str, l: &str| row(&sb, g, l).map(|r| at(r, &["note"]).clone());
    assert_eq!(
        note("Haplogroups", "Mitochondrial"),
        Some(Value::Str(MT_HAPLOGROUP_NOTE.into())),
        "the mitochondrial haplogroup row carries the report's note"
    );
    assert_eq!(
        note("Haplogroups", "Y chromosome"),
        Some(Value::Str(Y_HAPLOGROUP_NOTE.into())),
        "the Y haplogroup row carries the report's note"
    );
    // Which members have a called haplogroup: never one whose cell says why there is none.
    for (label, key) in [
        ("Mitochondrial", "haplogroup"),
        ("Y chromosome", "y_haplogroup"),
    ] {
        let r = row(&sb, "Haplogroups", label).expect("the row");
        let (Value::Array(values), Value::Array(called)) = (at(r, &["values"]), at(r, &["called"]))
        else {
            panic!("{key}: values and called are lists");
        };
        assert_eq!(values.len(), called.len());
        for (v, c) in values.iter().zip(called) {
            let none = matches!(v, Value::Str(x) if [".", "insufficient markers", "no summary yet"].contains(&x.as_str()));
            assert_eq!(*c, Value::Bool(!none), "{key}: {}", show(v));
        }
        assert!(called.contains(&Value::Bool(true)), "{key}");
    }
    // control: a row that is no haplogroup carries no note
    assert_eq!(note("Blood groups", "ABO"), Some(Value::Null));
}

/// A section with a file of an earlier run adds that to its cell. A no-call
/// stays a no-call then, and a haplogroup stays called.
#[test]
fn an_older_no_call_is_no_called_haplogroup() {
    let person = |mt: &str, y: &str| {
        let sec = |hg: &str| {
            format!(r#"{{"state":"ok","older_files":["x.txt"],"data":{{"haplogroup":"{hg}"}}}}"#)
        };
        j(&format!(
            r#"{{"sections":{{"haplogroup":{},"y_haplogroup":{}}}}}"#,
            sec(mt),
            sec(y)
        ))
    };
    let summaries = sums(&[
        ("A", Some(person("H1a", "R-M269"))),
        ("B", Some(person(".", "insufficient markers"))),
        ("C", Some(person("NA", "NA"))),
    ]);
    let sb = side_by_side(&names(&["A", "B", "C"]), &summaries);
    for label in ["Mitochondrial", "Y chromosome"] {
        let r = row(&sb, "Haplogroups", label).expect("the row");
        let Value::Array(values) = at(r, &["values"]) else {
            panic!("{label}: values is a list");
        };
        assert!(
            values
                .iter()
                .all(|v| show(v).contains("in part from an earlier run")),
            "{label}: the case is about cells with that text"
        );
        assert_eq!(
            *at(r, &["called"]),
            Value::Array(vec![
                Value::Bool(true),
                Value::Bool(false),
                Value::Bool(false)
            ]),
            "{label}"
        );
    }
}

/// The one-line note goes with a haplogroup: a row of no-calls has none,
/// whether each says why or the member has no such section.
#[test]
fn a_row_without_a_called_haplogroup_carries_no_note() {
    use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};
    let person = |mt: &str, y: &str| {
        let sec = |hg: &str| format!(r#"{{"state":"ok","data":{{"haplogroup":"{hg}"}}}}"#);
        Some(j(&format!(
            r#"{{"sections":{{"haplogroup":{},"y_haplogroup":{}}}}}"#,
            sec(mt),
            sec(y)
        )))
    };
    let people = names(&["A", "B", "C"]);
    let notes = |a: Option<Value>| {
        let sb = side_by_side(
            &people,
            &sums(&[
                ("A", a),
                ("B", person(".", "insufficient markers")),
                (
                    "C",
                    person("NA", "no placement passed Yleaf's quality checks"),
                ),
            ]),
        );
        ["Mitochondrial", "Y chromosome"].map(|label| {
            let r = row(&sb, "Haplogroups", label).expect("the row stays");
            at(r, &["note"]).clone()
        })
    };
    assert_eq!(notes(person("NA", "NA")), [Value::Null, Value::Null]);
    assert_eq!(notes(None), [Value::Null, Value::Null]);
    // control: one called member brings the note back
    assert_eq!(
        notes(person("H1a", "R-M269")),
        [
            Value::Str(MT_HAPLOGROUP_NOTE.into()),
            Value::Str(Y_HAPLOGROUP_NOTE.into())
        ]
    );
}

#[test]
fn a_summary_linking_out_of_its_run_is_never_read() {
    let root = tmp("root");
    let run = root.join("A");
    fs::create_dir_all(&run).unwrap();
    let outside = root
        .parent()
        .unwrap()
        .join(format!("outside-{}.json", std::process::id()));
    fs::write(&outside, show(abc()["A"].as_ref().unwrap())).unwrap();
    std::os::unix::fs::symlink(&outside, run.join("summary.json")).unwrap();
    assert_eq!(
        member_summary(&root, Some(&run)),
        None,
        "a summary.json linking out of its run is not read"
    );
    // control: the same file inside the run is read
    fs::remove_file(run.join("summary.json")).unwrap();
    fs::copy(&outside, run.join("summary.json")).unwrap();
    fs::remove_file(&outside).unwrap();
    assert!(
        member_summary(&root, Some(&run)).is_some(),
        "control: the inside check reads a plain file"
    );
    // a run folder that links out of the root: never read either
    let elsewhere = tmp("elsewhere");
    fs::copy(run.join("summary.json"), elsewhere.join("summary.json")).unwrap();
    std::os::unix::fs::symlink(&elsewhere, root.join("B")).unwrap();
    assert_eq!(member_summary(&root, Some(&root.join("B"))), None);
    fs::write(run.join("summary.json"), "[1, 2]").unwrap();
    assert_eq!(
        member_summary(&root, Some(&run)),
        None,
        "a summary that is not an object"
    );
    fs::write(run.join("summary.json"), "{not json").unwrap();
    assert_eq!(member_summary(&root, Some(&run)), None);
}

fn stale_problems(sb: &Value) -> Vec<String> {
    let mut out: Vec<String> = list(at(sb, &["rows"]))
        .iter()
        .filter_map(|r| {
            let want = j(&format!(
                "[{}, false, false]",
                st(at(r, &["group"])) == "Blood groups"
            ));
            (*at(r, &["stale"]) != want)
                .then(|| format!("{}: {}", st(at(r, &["label"])), show(at(r, &["stale"]))))
        })
        .collect();
    if list(at(sb, &["rows"])).is_empty() {
        out.push("no rows".into());
    }
    out
}

fn blood_problems(sb: &Value) -> Vec<String> {
    let rows: Vec<&Value> = list(at(sb, &["rows"]))
        .iter()
        .filter(|r| st(at(r, &["group"])) == "Blood groups")
        .collect();
    let labels: Vec<&str> = rows.iter().map(|r| st(at(r, &["label"]))).collect();
    let mut out = Vec::new();
    if labels != ["ABO", "RhD", "Kell", "Duffy"] {
        out.push(format!("blood rows {labels:?}"));
    }
    if values(sb, "Blood groups", "Kell")
        .first()
        .map(String::as_str)
        != Some("K-k+")
        || values(sb, "Blood groups", "Duffy")
            .first()
            .map(String::as_str)
            != Some("Fy(a+b-)")
    {
        out.push("values".into());
    }
    out
}

fn abc7(a: Value) -> HashMap<String, Option<Value>> {
    sums(&[
        ("A", Some(a)),
        ("B", Some(summary("*1/*1", &[], "U5", None))),
        ("C", None),
    ])
}

#[test]
fn a_stale_value_is_flagged_in_its_own_cell() {
    let sb = side_by_side(&names(&["A", "B", "C"]), &abc7(stale_summary("stale")));
    assert_eq!(stale_problems(&sb), Vec::<String>::new());
    let complete = side_by_side(&names(&["A", "B", "C"]), &abc7(stale_summary("ok")));
    assert!(
        !stale_problems(&complete).is_empty(),
        "control: the stale section made complete"
    );
    let label = |r: &Value| st(at(r, &["label"])).to_owned();
    for (key, want) in [
        ("cpic", vec!["CYP2D6 (callers)", "DPYD"]),
        ("hla", vec!["HLA-A"]),
        ("haplogroup", vec!["Mitochondrial"]),
        ("y_haplogroup", vec!["Y chromosome"]),
    ] {
        let sb = side_by_side(
            &names(&["A"]),
            &sums(&[("A", Some(source_summary(key, "stale")))]),
        );
        let mut got: Vec<String> = list(at(&sb, &["rows"]))
            .iter()
            .filter(|r| *at(r, &["stale", "0"]) == Value::Bool(true))
            .map(label)
            .collect();
        got.sort();
        assert_eq!(
            got, want,
            "{key}: each stale source flags its own cells only"
        );
    }
    let sb = side_by_side(
        &names(&["A"]),
        &sums(&[("A", Some(source_summary("cpic", "ok")))]),
    );
    assert!(
        list(at(&sb, &["rows"]))
            .iter()
            .all(|r| *at(r, &["stale", "0"]) == Value::Bool(false)),
        "control: the CPIC section made complete flags nothing"
    );
}

#[test]
fn every_blood_group_system_in_step_41s_order() {
    let sb = side_by_side(&names(&["A", "B", "C"]), &abc7(stale_summary("stale")));
    assert_eq!(blood_problems(&sb), Vec::<String>::new());
    let mut emptied = stale_summary("stale");
    set(
        &mut emptied,
        &["sections", "bloodtype", "data", "systems"],
        j("[]"),
    );
    assert!(
        !blood_problems(&side_by_side(&names(&["A", "B", "C"]), &abc7(emptied))).is_empty(),
        "control: the systems list emptied"
    );
    let with_systems = |drop: &str, kidd: bool| {
        let mut s = stale_summary("ok");
        let mut systems: Vec<Value> =
            list(at(&s, &["sections", "bloodtype", "data", "systems"])).to_vec();
        if kidd {
            systems.push(j(r#"{"system": "Kidd", "phenotype": "Jk(a+b+)"}"#));
        }
        systems.retain(|x| st(at(x, &["system"])) != drop);
        set(
            &mut s,
            &["sections", "bloodtype", "data", "systems"],
            Value::Array(systems),
        );
        s
    };
    let merged = |a: Value, b: Value, order: &[String]| -> Vec<String> {
        let sb = side_by_side_in(
            &names(&["A", "B"]),
            &sums(&[("A", Some(a)), ("B", Some(b))]),
            order,
        );
        list(at(&sb, &["rows"]))
            .iter()
            .filter(|r| st(at(r, &["group"])) == "Blood groups")
            .map(|r| st(at(r, &["label"])).to_owned())
            .collect()
    };
    let order = step41_order();
    assert_eq!(
        merged(with_systems("Kell", false), stale_summary("ok"), &order),
        ["ABO", "RhD", "Kell", "Duffy"]
    );
    let got = merged(
        with_systems("Duffy", true),
        with_systems("Kell", true),
        &order,
    );
    assert_eq!(
        got,
        ["ABO", "RhD", "Kell", "Duffy", "Kidd"],
        "a system only a later member has keeps step 41's order"
    );
    assert_ne!(
        merged(with_systems("Duffy", true), with_systems("Kell", true), &[]),
        ["ABO", "RhD", "Kell", "Duffy", "Kidd"],
        "control: step 41's order taken away"
    );
    assert_eq!(
        &order[..5],
        ["ABO", "RhD", "RhCE", "Kell", "Duffy"],
        "the page's order is og bloodtype systems'"
    );
}

#[test]
fn the_family_abo_cell_shows_the_h_deficiency_phenotype() {
    let mut summary = stale_summary("ok");
    set(
        &mut summary,
        &["sections", "bloodtype", "data", "abo"],
        j(r#""Oh (Bombay)""#),
    );
    set(
        &mut summary,
        &["sections", "bloodtype", "data", "systems"],
        j(r#"[{"system":"ABO","phenotype":"Oh (Bombay)","genotype":"A1/B"}]"#),
    );
    let table = side_by_side(&names(&["A"]), &sums(&[("A", Some(summary))]));
    assert_eq!(values(&table, "Blood groups", "ABO"), ["Oh (Bombay)"]);
}

#[test]
fn a_low_or_medium_blood_group_call_says_so_in_its_family_cell() {
    let mut summary = stale_summary("ok");
    set(
        &mut summary,
        &["sections", "bloodtype", "data", "abo"],
        j(r#""A1""#),
    );
    set(
        &mut summary,
        &["sections", "bloodtype", "data", "rhd"],
        j(r#""D+""#),
    );
    set(
        &mut summary,
        &["sections", "bloodtype", "data", "systems"],
        j(r#"[{"system":"ABO","phenotype":"A1","confidence":"low"},
              {"system":"RhD","phenotype":"D+","confidence":"high"},
              {"system":"MNS","phenotype":"M+N+ S+s+","confidence":"medium"}]"#),
    );
    let table = side_by_side(&names(&["A"]), &sums(&[("A", Some(summary))]));
    // The side-by-side view has no confidence column: the cell says it.
    assert_eq!(
        values(&table, "Blood groups", "ABO"),
        ["A1 (low confidence)"]
    );
    assert_eq!(values(&table, "Blood groups", "RhD"), ["D+"]);
    assert_eq!(
        values(&table, "Blood groups", "MNS"),
        ["M+N+ S+s+ (medium confidence)"]
    );
}

type Summaries = HashMap<String, Option<Value>>;

fn malformed_problems(read: &dyn Fn(&[String], &Summaries) -> Value) -> Vec<String> {
    let mut out = Vec::new();
    let three = names(&["A", "B", "C"]);
    for bad in [
        r#"{"sections": ["not", "a", "mapping"]}"#,
        r#"{"cyp2d6": "CYP2D6 *1/*4"}"#,
        r#"{"sections": {"cpic": {"state": "ok", "data": {"genes": [{"gene": ["CYP2D6"]}]}}}}"#,
    ] {
        let mut s = abc();
        s.insert("B".into(), Some(j(bad)));
        let got = read(&three, &s);
        let mut none = abc();
        none.insert("B".into(), None);
        let want = side_by_side(&three, &none);
        for r in list(at(&want, &["rows"])) {
            let (g, l) = (st(at(r, &["group"])), st(at(r, &["label"])));
            let cols = values(&got, g, l);
            if cols.first().map(String::as_str) != Some(st(at(r, &["values", "0"])))
                || cols.get(1).map(String::as_str) != Some("summary not readable")
            {
                out.push(format!("{bad}: {l} {cols:?}"));
            }
        }
    }
    out
}

#[test]
fn a_summary_of_a_shape_never_written_costs_its_column_only() {
    assert_eq!(
        malformed_problems(&|n, s| side_by_side(n, s)),
        Vec::<String>::new()
    );
    // the planted mistake: a bad summary read as one with no rows, never said
    let quiet = |n: &[String], s: &HashMap<String, Option<Value>>| {
        let mut s = s.clone();
        s.insert("B".into(), Some(j("{}")));
        side_by_side(n, &s)
    };
    assert!(
        !malformed_problems(&quiet).is_empty(),
        "control: a bad summary shown as '.' in every row"
    );
}

// --- each child's trio status ---------------------------------------------------------------

/// The lines of `status` that are not as wanted. `None` wants an explicit
/// null: a line without the field reads "not assessed" on the page.
fn trio_problems(status: &Value, want: &[(&str, &str, Option<bool>, &str)]) -> Vec<String> {
    want.iter()
        .filter_map(|(child, key, assessed, words)| {
            let got = at(status, &[child, key]);
            let field = match got {
                Value::Object(line) => line.get("assessed"),
                _ => None,
            };
            let as_wanted = match field {
                Some(Value::Bool(b)) => *assessed == Some(*b),
                Some(Value::Null) => assessed.is_none(),
                _ => false,
            };
            (!as_wanted || !st(at(got, &["why"])).contains(words))
                .then(|| format!("{child} {key}: {}", show(got)))
        })
        .collect()
}

struct Trio {
    dir: PathBuf,
    plan: PathBuf,
    plan_text: String,
    secret: PathBuf,
}

/// The demo's trio with a second child, DEMO-004, whose mother DEMO-005 is
/// not sequenced, and compound_het.tsv a link out of the folder.
fn trio() -> Trio {
    let work = tmp("trio");
    let dir = work.join("trio");
    copy_tree(&demo(), &dir);
    let mut m = fs::read_to_string(dir.join("members.tsv")).unwrap();
    m.push_str(
        "DEMO-004\tfemale\tDEMO-001\tDEMO-005\t\tyes\tyes\nDEMO-005\tfemale\t\t\t\tyes\tno\n",
    );
    fs::write(dir.join("members.tsv"), m).unwrap();
    check_all(&dir);
    let plan = dir.join("family_plan.tsv");
    let plan_text = fs::read_to_string(&plan).unwrap();
    fs::write(
        &plan,
        plan_text.replace(
            "DEMO-001,DEMO-002,DEMO-003\t",
            "DEMO-001,DEMO-002,DEMO-003,DEMO-004\t",
        ),
    )
    .unwrap();
    let secret = work.join("elsewhere-private-name.tsv");
    fs::copy(dir.join("compound_het.tsv"), &secret).unwrap();
    fs::remove_file(dir.join("compound_het.tsv")).unwrap();
    std::os::unix::fs::symlink(&secret, dir.join("compound_het.tsv")).unwrap();
    Trio {
        dir,
        plan,
        plan_text,
        secret,
    }
}

/// run-all.sh writes the plan again from the family file, and the page's
/// people come from the last step 38: a sample that only the plan names is on
/// no part of the page, and the page does not open the plan.
#[test]
fn a_plan_that_names_a_sample_the_page_does_not_list() {
    let dir = tmp("newer-plan").join("DEMO-FAMILY");
    copy_tree(&demo(), &dir);
    let plan = dir.join("family_plan.tsv");
    let text = fs::read_to_string(&plan).unwrap();
    let read = |text: &str| {
        fs::write(&plan, text).unwrap();
        let page = family_page("DEMO-FAMILY", &dir).unwrap();
        let served = served_files(&dir, &members_of(&dir).unwrap());
        (page, served.iter().any(|f| f == "family_plan.tsv"))
    };
    let (page, served) = read(&text);
    assert!(served, "a plan of the page's own people can be opened");
    let whole = show(at(&page, &["state", "plan"]));
    assert!(
        whole.contains("carrier screen of DEMO-001 and DEMO-002"),
        "{whole}"
    );
    let header = text.lines().next().unwrap();
    let family = text.lines().nth(1).unwrap().split('\t').next().unwrap();
    for row in [
        // in the members column and in the reason
        "joint_call\tDEMO-001,DEMO-009\twaiting\tDEMO-009 has no gVCF yet: run run-all.sh DEMO-009 first",
        "trio_phasing\tDEMO-009\tskipped\tno child has both parents sequenced (DEMO-009 has one); phasing by inheritance needs a trio",
        // in the reason alone
        "joint_call\tDEMO-001,DEMO-002\truns\tGLnexus joint call, somalier relationship check and the family report of DEMO-001, DEMO-002; left out: DEMO-003 has no gVCF yet: run run-all.sh DEMO-003 first; DEMO-009 has no gVCF yet: run run-all.sh DEMO-009 first (run step 38 again after its run)",
    ] {
        fs::remove_file(dir.join("de_novo.tsv")).ok();
        let (page, served) = read(&format!("{header}\n{family}\t{row}\n"));
        assert!(!show(&page).contains("DEMO-009"), "{row}: {}", show(&page));
        assert!(!served, "{row}: the page opens the plan");
        let plan = show(at(&page, &["state", "plan"]));
        assert!(plan.contains("run step 38 again"), "{row}: {plan}");
    }
    fs::write(&plan, &text).unwrap();
    // step 39 writes pedigree.tsv too, before step 38 has written its members
    let pedigree = dir.join("pedigree.tsv");
    let own = "sample\tsex\tfather\tmother\tpartner\n\
               DEMO-001\tmale\t.\t.\tDEMO-002\n\
               DEMO-002\tfemale\t.\t.\tDEMO-001\n\
               DEMO-003\tfemale\tDEMO-001\tDEMO-002\t.\n";
    let opens = |text: &str| {
        fs::write(&pedigree, text).unwrap();
        served_files(&dir, &members_of(&dir).unwrap())
            .iter()
            .any(|f| f == "pedigree.tsv")
    };
    assert!(opens(own), "a pedigree of the page's own people");
    assert!(opens(&format!("#{own}")), "a header that starts with #");
    for other in [
        format!("{own}DEMO-009\tfemale\t.\t.\t.\n"),
        own.replace("DEMO-003\tfemale\tDEMO-001", "DEMO-003\tfemale\tDEMO-009"),
        format!("{own}# DEMO-009\tfemale\t.\t.\t.\n"),
        "not a pedigree of DEMO-009\n".to_owned(),
        // a column of the user's own, also in a file that is read as members.tsv
        "sample\tnote\nDEMO-001\tsister of DEMO-009\n".to_owned(),
        "sample\tsequenced\tnote\nDEMO-001\tyes\tsister of DEMO-009\n".to_owned(),
        // the reader keeps the last of two columns with one name
        "sample\tpartner\tpartner\nDEMO-001\tDEMO-009\tDEMO-002\n".to_owned(),
    ] {
        assert!(!opens(&other), "{other}");
    }
    // a waiting sample that the page lists is still named
    let own = "joint_call\tDEMO-001,DEMO-002\twaiting\tDEMO-003 has no gVCF yet: run run-all.sh DEMO-003 first";
    let (page, served) = read(&format!("{header}\n{family}\t{own}\n"));
    assert!(served && show(at(&page, &["state", "plan"])).contains("DEMO-003 has no gVCF yet"));
}

/// The page shows and opens a plan only in the form og family plan writes: a
/// comment, a cell or a column of the user's own, or a reason in other words
/// can hold anything.
#[test]
fn a_plan_in_another_form_is_not_shown() {
    let dir = tmp("other-plan").join("DEMO-FAMILY");
    copy_tree(&demo(), &dir);
    let plan = dir.join("family_plan.tsv");
    let own = fs::read_to_string(&plan).unwrap();
    let read = |text: &str| {
        fs::write(&plan, text).unwrap();
        let page = show(&family_page("DEMO-FAMILY", &dir).unwrap());
        let files = served_files(&dir, &members_of(&dir).unwrap());
        (page, files.iter().any(|f| f == "family_plan.tsv"))
    };
    let (page, opens) = read(&own);
    assert!(opens && page.contains("carrier screen of DEMO-001 and DEMO-002"));
    let secret = "/srv/private/DEMO-009";
    let mut wrong = Vec::new();
    for (what, text) in [
        ("a comment line", format!("{own}# {secret}\n")),
        ("a comment before the header", format!("# {secret}\n{own}")),
        ("an extra cell", format!("{}\t{secret}\n", own.trim_end())),
        (
            "an extra column",
            own.replace("\treason\n", &format!("\treason\t{secret}\n")),
        ),
        ("one line", format!("{secret}\n")),
        (
            "a reason in other words",
            own.replace("WhatsHap phases", &format!("{secret} phases")),
        ),
        (
            "text after a reason",
            own.replace("and DEMO-002\n", &format!("and DEMO-002 {secret}\n")),
        ),
        (
            "another analysis",
            own.replace("\ttrio_phasing\t", &format!("\t{secret}\t")),
        ),
        (
            "another decision",
            own.replace("\truns\tcarrier", &format!("\t{secret}\tcarrier")),
        ),
        (
            "another family",
            own.replacen("DEMO-FAMILY\t", &format!("{secret}\t"), 1),
        ),
    ] {
        assert!(text.contains(secret), "{what}: the case changed nothing");
        let (page, opens) = read(&text);
        if page.contains(secret) {
            wrong.push(format!("{what}: on the page"));
        }
        if opens {
            wrong.push(format!("{what}: in the file the page opens"));
        }
    }
    assert_eq!(wrong, Vec::<String>::new());
}

/// Every plan and members file that og family wrote for the recorded cases is
/// shown word for word and can be opened.
#[test]
fn a_plan_of_og_family_is_shown_whole() {
    let golden = repo().join("tests/parity/golden/family");
    let mut plans = 0;
    for case in fs::read_dir(&golden).unwrap() {
        let case = case.unwrap().path();
        for file in ["plan.tsv", "out/family_plan.tsv"] {
            let Ok(text) = fs::read_to_string(case.join(file)) else {
                continue;
            };
            let what = case.file_name().unwrap().to_str().unwrap().to_owned();
            let rows: Vec<Vec<&str>> = text
                .lines()
                .skip(1)
                .map(|l| l.split('\t').collect())
                .collect();
            let dir = tmp("own-plan").join(rows[0][0]);
            fs::create_dir(&dir).unwrap();
            let members = fs::read_to_string(case.join("out/members.tsv")).unwrap_or_else(|_| {
                let named: std::collections::BTreeSet<&str> =
                    rows.iter().flat_map(|r| r[2].split(',')).collect();
                let mut m =
                    "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n".to_owned();
                for s in named.into_iter().filter(|s| *s != ".") {
                    m.push_str(&format!("{s}\t\t\t\t\tyes\tyes\n"));
                }
                m
            });
            fs::write(dir.join("members.tsv"), members).unwrap();
            fs::write(dir.join("family_plan.tsv"), &text).unwrap();
            let state = family_state(rows[0][0], &dir).unwrap();
            let shown: Vec<Vec<&str>> = list(at(&state, &["plan"]))
                .iter()
                .map(|r| {
                    ["analysis", "members", "decision", "reason"]
                        .map(|k| st(at(r, &[k])))
                        .to_vec()
                })
                .collect();
            let want: Vec<Vec<&str>> = rows.iter().map(|r| r[1..].to_vec()).collect();
            assert_eq!(shown, want, "{what}");
            let files = served_files(&dir, &members_of(&dir).unwrap());
            for f in ["family_plan.tsv", "members.tsv"] {
                assert!(files.iter().any(|x| x == f), "{what}: {f} cannot be opened");
            }
            plans += 1;
        }
    }
    assert!(plans > 9, "{plans} plans read");
}

/// Nextflow writes one family into `family/`, whatever its own name is. The
/// page has the plan's rows, but neither that name nor a link to the file.
#[test]
fn a_plan_with_another_family_name_keeps_its_rows() {
    let dir = tmp("nextflow-family").join("family");
    copy_tree(&demo(), &dir);
    let plan = dir.join("family_plan.tsv");
    let own = fs::read_to_string(&plan).unwrap();
    let page = family_page("family", &dir).unwrap();
    let rows = list(at(&page, &["state", "plan"]));
    assert_eq!(rows.len(), 5);
    assert_eq!(
        st(at(&rows[4], &["reason"])),
        "carrier screen of DEMO-001 and DEMO-002"
    );
    let text = show(&page);
    assert!(!text.contains("DEMO-FAMILY"), "{text}");
    assert!(!text.contains("family_plan.tsv"), "a dead link: {text}");
    // control: a plan with the name that a pedigree without one gets
    fs::write(&plan, own.replace("DEMO-FAMILY\t", "family\t")).unwrap();
    let text = show(&family_page("family", &dir).unwrap());
    assert!(text.contains("family_plan.tsv"), "{text}");
}

/// members.tsv can be opened only in the form og family prepare writes, and a
/// relative with no row of their own closes the family.
#[test]
fn a_members_file_in_another_form_is_not_opened() {
    let dir = tmp("other-members").join("DEMO-FAMILY");
    copy_tree(&demo(), &dir);
    let path = dir.join("members.tsv");
    let own = fs::read_to_string(&path).unwrap();
    let mut wrong = Vec::new();
    let opens = |text: &str| {
        fs::write(&path, text).unwrap();
        served_files(&dir, &members_of(&dir).unwrap())
            .iter()
            .any(|f| f == "members.tsv")
    };
    let with = |run: &str| {
        own.replace("\tsequenced\n", "\tsequenced\trun\n")
            .replace("\tyes\n", &format!("\tyes\t{run}\n"))
    };
    assert!(opens(&own));
    assert!(
        opens(&with("20261224T101112Z-4242-31337")),
        "a run of step 38"
    );
    assert!(
        opens(&with("4f-0a1b2c3d4e5f60718293a4b5c6d7e8")),
        "a run of Nextflow"
    );
    for text in [
        format!("{own}# DEMO-009\n"),
        format!("{own}DEMO-001\tmale\tDEMO-009\t\t\tyes\tyes\n"),
        own.replace("\tyes\n", "\tyes\tsister of DEMO-009\n"),
        own.replace("DEMO-001\tmale", "DEMO-001\tbrother of DEMO-009"),
        own.replace("\tyes\tyes\n", "\tsee DEMO-009\tyes\n"),
        with("DEMO-009"),
    ] {
        assert!(text.contains("DEMO-009"));
        if opens(&text) {
            wrong.push(text);
        }
    }
    assert_eq!(wrong, Vec::<String>::new());
    let text = own.replace("DEMO-003\tmale\tDEMO-001", "DEMO-003\tmale\tDEMO-009");
    assert_ne!(text, own);
    fs::write(&path, text).unwrap();
    assert!(members_of(&dir).is_err());
    let page = show(&family_state("DEMO-FAMILY", &dir).unwrap());
    assert!(!page.contains("DEMO-009"), "{page}");
    assert!(page.contains("the pedigree could not be read"), "{page}");
}

/// Why the pedigree could not be read is for the terminal: the reader's words
/// hold the folder's path and the names in the file.
#[test]
fn an_unreadable_pedigree_says_so_in_fixed_words() {
    let dir = tmp("unreadable-pedigree").join("trio");
    fs::create_dir_all(&dir).unwrap();
    let rows = "sample\tsex\tfather\tmother\tpartner\n\
                DEMO-009\tmale\t.\t.\t.\nDEMO-009\tfemale\t.\t.\t.\n";
    fs::write(dir.join("pedigree.tsv"), rows).unwrap();
    let why = members_of(&dir).unwrap_err();
    assert!(why.contains("DEMO-009"), "control: {why}");
    let page = show(&family_state("trio", &dir).unwrap());
    assert!(page.contains("the pedigree could not be read"), "{page}");
    assert!(!page.contains("DEMO-009"), "{page}");
    assert!(!page.contains(dir.to_str().unwrap()), "{page}");
}

fn status(t: &Trio) -> (Value, Value) {
    let p = family_page("trio", &t.dir).unwrap();
    (at(&p, &["trio_status"]).clone(), p)
}

const ASSESSED: [(&str, &str, Option<bool>, &str); 4] = [
    ("DEMO-003", "de_novo", None, "both parents"),
    (
        "DEMO-004",
        "de_novo",
        Some(false),
        "DEMO-005 (the mother) is not",
    ),
    (
        "DEMO-003",
        "compound_het",
        Some(false),
        "link out of the family folder",
    ),
    (
        "DEMO-004",
        "compound_het",
        Some(false),
        "link out of the family folder",
    ),
];

#[test]
fn each_childs_trio_status() {
    let t = trio();
    let (s, page) = status(&t);
    assert_eq!(trio_problems(&s, &ASSESSED), Vec::<String>::new());
    assert_eq!(
        *at(&page, &["trio_file_state"]),
        j(r#"{"de_novo.tsv": "here", "compound_het.tsv": "rejected"}"#)
    );
    assert!(
        !show(&page).contains("elsewhere-private-name"),
        "the link's target is not in family.json"
    );
    fs::write(&t.plan, &t.plan_text).unwrap();
    assert_eq!(
        trio_problems(
            &status(&t).0,
            &[(
                "DEMO-004",
                "de_novo",
                Some(false),
                "DEMO-004 is not in the joint call"
            )]
        ),
        Vec::<String>::new()
    );
    fs::remove_file(t.dir.join("de_novo.tsv")).unwrap();
    assert_eq!(
        trio_problems(
            &status(&t).0,
            &[(
                "DEMO-003",
                "de_novo",
                Some(false),
                "de_novo.tsv is not here"
            )]
        ),
        Vec::<String>::new(),
        "a missing de_novo.tsv, said apart from a refused one"
    );
    fs::remove_file(t.dir.join("compound_het.tsv")).unwrap();
    fs::copy(&t.secret, t.dir.join("compound_het.tsv")).unwrap();
    assert!(
        !trio_problems(&status(&t).0, &ASSESSED[2..]).is_empty(),
        "control: the link replaced by a plain file"
    );
    fs::copy(demo().join("de_novo.tsv"), t.dir.join("de_novo.tsv")).unwrap();
    fs::write(
        &t.plan,
        t.plan_text.replace(
            "DEMO-001,DEMO-002,DEMO-003\t",
            "DEMO-002,DEMO-003,DEMO-004\t",
        ),
    )
    .unwrap();
    let want = [
        (
            "DEMO-003",
            "de_novo",
            Some(false),
            "DEMO-001 (the father) is not",
        ),
        (
            "DEMO-003",
            "compound_het",
            Some(true),
            "a parent is sequenced",
        ),
        (
            "DEMO-004",
            "de_novo",
            Some(false),
            "DEMO-001 (the father) is not",
        ),
        (
            "DEMO-004",
            "compound_het",
            Some(false),
            "need a parent sequenced and in the joint call",
        ),
    ];
    assert_eq!(
        trio_problems(&status(&t).0, &want),
        Vec::<String>::new(),
        "a sequenced parent left out of the joint call"
    );
    fs::write(&t.plan, &t.plan_text).unwrap();
    assert!(
        !trio_problems(&status(&t).0, &want[..1]).is_empty(),
        "control: the parent back in the joint call"
    );
}

/// Both parents sequenced is not enough: a child whose de novo screen
/// compared no site (step 38's trio_sites.tsv) was not assessed, and a step
/// 38 older than the count leaves how many sites unknown.
#[test]
fn de_novo_status_by_the_sites_compared() {
    let t = trio();
    let de_novo = |assessed, words| [("DEMO-003", "de_novo", assessed, words)];
    let check = |want: &[(&str, &str, Option<bool>, &str)], what: &str| {
        assert_eq!(
            trio_problems(&status(&t).0, want),
            Vec::<String>::new(),
            "{what}"
        );
    };
    check(
        &de_novo(None, "how many sites were compared is not recorded"),
        "no trio_sites.tsv: an older step 38",
    );
    let sites = t.dir.join("trio_sites.tsv");
    fs::write(&sites, "child\tde_novo_sites\nDEMO-003\t0\n").unwrap();
    let not_known = "not shown to be of the same report";
    check(
        &de_novo(None, not_known),
        "a count beside a report that names none: an older step 38 ran after it",
    );
    seal(&t.dir);
    check(
        &de_novo(
            Some(false),
            "no eligible variant site of the child's could be screened",
        ),
        "no site compared: not assessed",
    );
    fs::write(&sites, "child\tde_novo_sites\nDEMO-003\t1234\n").unwrap();
    check(
        &de_novo(None, not_known),
        "the count of another report than the one here",
    );
    seal(&t.dir);
    check(
        &de_novo(Some(true), "1234 of the child's variants compared"),
        "assessed, with its scope",
    );
    fs::remove_file(&sites).unwrap();
    check(
        &de_novo(None, not_known),
        "the report names a count that is not here",
    );
}

fn left_out_of_the_joint_call() -> Value {
    let t = trio();
    fs::remove_file(t.dir.join("compound_het.tsv")).unwrap();
    fs::copy(&t.secret, t.dir.join("compound_het.tsv")).unwrap();
    fs::write(
        &t.plan,
        t.plan_text.replace(
            "DEMO-001,DEMO-002,DEMO-003\t",
            "DEMO-002,DEMO-003,DEMO-004\t",
        ),
    )
    .unwrap();
    status(&t).0
}

fn given(pairs: &[(&str, Option<Given>)]) -> HashMap<String, Option<Given>> {
    pairs.iter().map(|(k, v)| ((*k).to_owned(), *v)).collect()
}

#[test]
fn compound_het_pairs_by_the_childs_step_23_candidates() {
    let st9 = left_out_of_the_joint_call();
    let told = |g: &[(&str, Option<Given>)]| {
        let mut s = st9.clone();
        with_candidates(&mut s, &given(g));
        s
    };
    let mut bad = trio_problems(
        &told(&[
            ("DEMO-003", Some(Given::Absent)),
            ("DEMO-004", Some(Given::Here)),
        ]),
        &[
            (
                "DEMO-003",
                "compound_het",
                Some(false),
                "wrote no candidates for DEMO-003",
            ),
            ("DEMO-004", "compound_het", Some(false), "need a parent"),
        ],
    );
    bad.extend(trio_problems(
        &told(&[("DEMO-003", Some(Given::Here))]),
        &[(
            "DEMO-003",
            "compound_het",
            Some(true),
            "candidates (step 23) are here",
        )],
    ));
    for (g, words) in [
        (Some(Given::Newer), "newer than compound_het.tsv"),
        (None, "run is not on this site"),
    ] {
        bad.extend(trio_problems(
            &told(&[("DEMO-003", g)]),
            &[("DEMO-003", "compound_het", None, words)],
        ));
    }
    assert_eq!(bad, Vec::<String>::new());
    assert!(
        !trio_problems(
            &told(&[("DEMO-003", None)]),
            &[(
                "DEMO-003",
                "compound_het",
                Some(false),
                "wrote no candidates"
            )]
        )
        .is_empty(),
        "control: the candidates not known read as absent"
    );

    let root = tmp("candidates");
    let run3 = root.join("DEMO-003");
    fs::create_dir_all(run3.join("clinical")).unwrap();
    let vcf = run3.join("clinical/DEMO-003_clinical.vcf.gz");
    let none_yet = candidates_given(&root, Some(&run3), "DEMO-003", None);
    fs::write(&vcf, "").unwrap();
    let t = |s: u64| SystemTime::UNIX_EPOCH + Duration::from_secs(s);
    fs::File::options()
        .write(true)
        .open(&vcf)
        .unwrap()
        .set_modified(t(1000))
        .unwrap();
    let here = candidates_given(&root, Some(&run3), "DEMO-003", Some(t(2000)));
    let newer = candidates_given(&root, Some(&run3), "DEMO-003", Some(t(500)));
    let outside = root
        .parent()
        .unwrap()
        .join(format!("outside-{}.vcf.gz", std::process::id()));
    fs::write(&outside, "").unwrap();
    fs::remove_file(&vcf).unwrap();
    std::os::unix::fs::symlink(&outside, &vcf).unwrap();
    let linked = candidates_given(&root, Some(&run3), "DEMO-003", None);
    let got = [
        none_yet,
        here,
        newer,
        linked,
        candidates_given(&root, None, "DEMO-003", None),
    ];
    fs::remove_file(&outside).unwrap();
    assert_eq!(
        got,
        [
            Some(Given::Absent),
            Some(Given::Here),
            Some(Given::Newer),
            Some(Given::Absent),
            None
        ]
    );
}

#[test]
fn the_site_page_adds_runs_candidates_and_summaries() {
    let t = trio();
    let root = t.dir.parent().unwrap().to_path_buf();
    for n in ["DEMO-001", "DEMO-002", "DEMO-003"] {
        fs::create_dir_all(root.join(n).join("clinical")).unwrap();
    }
    fs::write(
        root.join("DEMO-001/summary.json"),
        show(abc()["A"].as_ref().unwrap()),
    )
    .unwrap();
    fs::write(
        root.join("DEMO-002/summary.json"),
        r#"{"sections": ["not", "a", "mapping"]}"#,
    )
    .unwrap();
    fs::remove_file(t.dir.join("compound_het.tsv")).unwrap();
    fs::copy(&t.secret, t.dir.join("compound_het.tsv")).unwrap();
    let dir = |n: &str| Value::Str(root.join(n).to_string_lossy().into_owned());
    let mut input = j(r#"{"runs": {"DEMO-001": {"url": "/runs/DEMO-001/", "child": false}}}"#);
    set(&mut input, &["candidates", "DEMO-003"], dir("DEMO-003"));
    for n in ["DEMO-001", "DEMO-002", "DEMO-003"] {
        set(&mut input, &["summaries", n], dir(n));
    }
    let page = site_page(family_page("trio", &t.dir).unwrap(), &t.dir, &root, &input);
    assert_eq!(
        *at(&page, &["runs"]),
        *at(&input, &["runs"]),
        "the member runs as the site gave them"
    );
    let keys: Vec<&str> = match &page {
        Value::Object(o) => o.keys().map(String::as_str).collect(),
        _ => Vec::new(),
    };
    assert_eq!(keys.last(), Some(&"runs"));
    assert_eq!(
        trio_problems(
            at(&page, &["trio_status"]),
            &[
                (
                    "DEMO-003",
                    "compound_het",
                    Some(false),
                    "wrote no candidates for DEMO-003"
                ),
                (
                    "DEMO-004",
                    "compound_het",
                    None,
                    "DEMO-004's run is not on this site"
                ),
            ]
        ),
        Vec::<String>::new(),
        "candidates told only for the children the site named"
    );
    let sb = at(&page, &["side_by_side"]);
    assert_eq!(
        *at(sb, &["members"]),
        j(r#"["DEMO-001", "DEMO-002", "DEMO-003", "DEMO-004"]"#)
    );
    assert_eq!(
        values(sb, "Blood groups", "ABO"),
        [
            "A1",
            "summary not readable",
            "no summary yet",
            "no summary yet"
        ]
    );
    // the command line reads the same input on stdin's stand-in, a file
    let f = root.join("input.json");
    fs::write(&f, show(&input)).unwrap();
    let args: Vec<String> = [
        "page",
        t.dir.to_str().unwrap(),
        "--name",
        "trio",
        "--root",
        root.to_str().unwrap(),
        "--input",
        f.to_str().unwrap(),
    ]
    .iter()
    .map(|a| (*a).to_owned())
    .collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(
        cli(&args, &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    assert_eq!(j(&String::from_utf8(out).unwrap()), page);
    // without the input: the page as family_page builds it, no runs, nobody side by side
    let plain = family_page("trio", &t.dir).unwrap();
    assert!(*at(&plain, &["runs"]) == Value::Null && *at(&plain, &["side_by_side"]) == Value::Null);
}

#[test]
fn ok_reads_in_words_on_the_page_and_as_written_in_the_state() {
    let page = family_page("DEMO-FAMILY", &demo()).unwrap();
    for rows in [
        at(&page, &["relationships"]),
        at(&page, &["state", "relationships"]),
    ] {
        assert!(
            list(rows)
                .iter()
                .all(|r| st(at(r, &["verdict"])) == "matches the declared relation"),
            "{}",
            show(rows)
        );
    }
    let s = family_state("DEMO-FAMILY", &demo()).unwrap();
    assert!(
        list(at(&s, &["relationships"]))
            .iter()
            .all(|r| st(at(r, &["verdict"])) == "ok")
    );
}

/// The family table's HLA cells say what the report says of each locus: a
/// quality-0 locus with many tied candidates is "no confident call", not
/// the three candidates collect kept shown as typed alleles; a low-quality
/// call is marked low confidence; conflicting T1K rows say so rather than
/// "not typed"; and HLA-HFE keeps its label.
#[test]
fn the_family_hla_cells_keep_the_reports_caveats() {
    let mut a = abc()["A"].clone().unwrap();
    set(
        &mut a,
        &["sections", "hla"],
        j(r#"{"state": "ok", "data": {"loci": [
            {"gene": "HLA-A", "alleles": ["A*01:01", "A*02:01"], "quality": ["40", "38"],
             "low_confidence": false, "candidates": [1, 1]},
            {"gene": "HLA-DRB5", "alleles": ["DRB5*01:01,DRB5*01:02,DRB5*01:03"], "quality": ["0"],
             "low_confidence": true, "candidates": [12]},
            {"gene": "HLA-DRB3", "alleles": ["DRB3*02:02"], "quality": ["0"],
             "low_confidence": true, "candidates": [1]},
            {"gene": "HLA-DQA1", "alleles": [], "quality": [], "low_confidence": false,
             "candidates": [], "conflicting_t1k_rows": true},
            {"gene": "HLA-HFE", "alleles": ["HFE*001"], "quality": ["30"], "low_confidence": false,
             "candidates": [1], "label": "T1K sequence allele, not the HFE C282Y/H63D genotype"},
            {"gene": "HLA-C", "alleles": [], "quality": [], "low_confidence": false, "candidates": []}
        ]}}"#),
    );
    let sb = side_by_side(&names(&["A"]), &sums(&[("A", Some(a))]));
    let cell = |gene: &str| values(&sb, "HLA", gene).join("|");
    assert_eq!(cell("HLA-A"), "A*01:01 (quality 40) / A*02:01 (quality 38)");
    let drb5 = cell("HLA-DRB5");
    assert!(
        drb5.starts_with("no confident call (12 candidates, quality 0)"),
        "{drb5}"
    );
    assert!(!drb5.contains("DRB5*01:01"), "{drb5}");
    assert_eq!(
        cell("HLA-DRB3"),
        "DRB3*02:02 (quality 0); low confidence (T1K quality 0 or below)"
    );
    let dqa1 = cell("HLA-DQA1");
    assert!(dqa1.contains("T1K reported conflicting rows"), "{dqa1}");
    assert_eq!(
        cell("HLA-HFE"),
        "HFE*001 (quality 30) [T1K sequence allele, not the HFE C282Y/H63D genotype]"
    );
    // A locus with no allele and no conflict is still "not typed".
    assert_eq!(cell("HLA-C"), "not typed");
}

#[test]
fn a_value_beside_an_older_file_says_so_in_its_own_cell() {
    let cells = |older: &str| -> Vec<String> {
        let mut s = source_summary("haplogroup", "ok");
        set(&mut s, &["sections", "haplogroup", "older_files"], j(older));
        let sb = side_by_side(&names(&["A"]), &sums(&[("A", Some(s))]));
        list(at(&sb, &["rows"]))
            .iter()
            .filter(|r| st(at(r, &["values", "0"])).ends_with(" (in part from an earlier run)"))
            .map(|r| st(at(r, &["label"])).to_owned())
            .collect()
    };
    assert_eq!(
        cells(r#"[{"file": "mito/A_haplocheck.txt"}]"#),
        ["Mitochondrial"]
    );
    assert!(cells("[]").is_empty());
}

#[test]
fn couple_screened_requires_valid_tsv_not_md_alone_and_validates_partners() {
    let root = genome();
    let fam = root.join("family_a");
    let tsv = fam.join("couple_father_a_mother_a.tsv");
    let orig = fs::read_to_string(&tsv).unwrap();

    // .md alone with missing .tsv must never mark screened=true.
    fs::remove_file(&tsv).unwrap();
    let s = family_state("family_a", &fam).unwrap();
    let couple = list(at(&s, &["couples"]))
        .iter()
        .find(|c| st(at(c, &["a"])) == "father_a" && st(at(c, &["b"])) == "mother_a")
        .unwrap();
    assert_eq!(
        at(couple, &["screened"]),
        &Value::Bool(false),
        "md alone must not be screened: {couple:?}"
    );

    // An invalid header in .tsv must not mark screened=true.
    fs::write(&tsv, "not_a_couple_table\nfoo\n").unwrap();
    let s = family_state("family_a", &fam).unwrap();
    let couple = list(at(&s, &["couples"]))
        .iter()
        .find(|c| st(at(c, &["a"])) == "father_a" && st(at(c, &["b"])) == "mother_a")
        .unwrap();
    assert_eq!(
        at(couple, &["screened"]),
        &Value::Bool(false),
        "invalid tsv must not be screened: {couple:?}"
    );

    // Misplaced partner names in couple_father_a_mother_a.tsv must be rejected.
    fs::write(
        &tsv,
        orig.replace("father_a", "other_a")
            .replace("mother_a", "other_b"),
    )
    .unwrap();
    let s = family_state("family_a", &fam).unwrap();
    let couple = list(at(&s, &["couples"]))
        .iter()
        .find(|c| st(at(c, &["a"])) == "father_a" && st(at(c, &["b"])) == "mother_a")
        .unwrap();
    assert_eq!(
        at(couple, &["screened"]),
        &Value::Bool(false),
        "wrong partners must not be screened: {couple:?}"
    );
    let d = family_page("family_a", &fam).unwrap();
    let rows = list(at(&d, &["couples", "father_a mother_a"]));
    assert!(
        rows.is_empty(),
        "wrong-partner rows must not be attributed: {rows:?}"
    );
}

/// An unresolved row is a row of a valid table: beside shared and one-partner
/// rows it keeps the couple screened, is counted apart and reaches the page.
/// A result the screen never writes still refuses the table.
#[test]
fn an_unresolved_row_keeps_the_couple_table_and_is_counted_apart() {
    let root = genome();
    let fam = root.join("family_a");
    let tsv = fam.join("couple_father_a_mother_a.tsv");
    let table = |third: &str| {
        let row = |gene: &str, result: &str, risk: &str, fb: &str| {
            format!(
                "{gene}\t{gene} disease\t{result}\t{risk}\tfather_a\tfound\tmother_a\t{fb}\twhy\n"
            )
        };
        format!(
            "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n{}{}{}",
            row("GJB2", "one_partner", "one partner with a finding", "."),
            row("FXN", third, "condition-specific review", "."),
            row("CFTR", "shared", "each child 1 in 4", "found"),
        )
    };
    let read = || {
        let state = family_state("family_a", &fam).unwrap();
        let couple = list(at(&state, &["couples"]))
            .iter()
            .find(|c| st(at(c, &["a"])) == "father_a" && st(at(c, &["b"])) == "mother_a")
            .unwrap()
            .clone();
        let page = family_page("family_a", &fam).unwrap();
        let rows: Vec<(String, String)> = list(at(&page, &["couples", "father_a mother_a"]))
            .iter()
            .map(|r| {
                (
                    st(at(r, &["gene"])).to_owned(),
                    st(at(r, &["result"])).to_owned(),
                )
            })
            .collect();
        (couple, rows)
    };
    fs::write(&tsv, table("unresolved")).unwrap();
    let (couple, rows) = read();
    assert_eq!(at(&couple, &["screened"]), &Value::Bool(true), "{couple:?}");
    for (key, n) in [("shared", 1), ("x_linked", 0), ("unresolved", 1)] {
        assert_eq!(at(&couple, &[key]), &Value::Int(n), "{key}: {couple:?}");
    }
    let row = |gene: &str, result: &str| (gene.to_owned(), result.to_owned());
    assert_eq!(
        rows,
        [
            row("CFTR", "shared"),
            row("FXN", "unresolved"),
            row("GJB2", "one_partner")
        ]
    );
    fs::write(&tsv, table("unheard_of")).unwrap();
    let (couple, rows) = read();
    assert_eq!(
        at(&couple, &["screened"]),
        &Value::Bool(false),
        "{couple:?}"
    );
    assert!(rows.is_empty(), "{rows:?}");
}

#[test]
fn trio_sites_missing_child_row_sets_assessed_null() {
    let t = trio();
    let sites = t.dir.join("trio_sites.tsv");
    // Present trio_sites.tsv sealed with the report, but lacking DEMO-003's row.
    fs::write(&sites, "child\tde_novo_sites\nOTHER\t500\n").unwrap();
    seal(&t.dir);
    let want = [("DEMO-003", "de_novo", None, "trio_sites.tsv")];
    assert_eq!(
        trio_problems(&status(&t).0, &want),
        Vec::<String>::new(),
        "missing child row in trio_sites.tsv must report assessed=null"
    );
}
