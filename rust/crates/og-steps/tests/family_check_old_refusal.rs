//! `og family check` on a folder where the report of an earlier check is still
//! there. Step 48 checks the family of step 38 again, with the same
//! `members.tsv`, so a refusal of the check before would stand beside the tables
//! of one that passed, and [`og_pedigree::gate`] takes that as not finished.

use std::fs;
use std::os::unix::fs::{PermissionsExt, symlink};
use std::path::{Path, PathBuf};

use og_pedigree::gate::{self, Answer};
use og_pedigree::run_mark;

/// The folder of a family of three.
fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-old-refusal-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    members(&d, "r1");
    d
}

/// `members.tsv` of the run `run`.
fn members(d: &Path, run: &str) {
    let mut t = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\n".to_owned();
    for row in [
        "dad\tmale\t\t\tmum",
        "mum\tfemale\t\t\tdad",
        "kid\tmale\tdad\tmum\t",
    ] {
        t += &format!("{row}\tyes\tyes\t{run}\n");
    }
    fs::write(d.join("members.tsv"), t).unwrap();
}

/// The exit code of the check, with the father measured as the child's or not.
fn check(d: &Path, father: bool, more: &[&str]) -> u8 {
    let (relatedness, ibs0) = if father { ("0.5", 0) } else { ("0.0", 1000) };
    fs::write(
        d.join("pairs.tsv"),
        format!(
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\ndad\tmum\t0.0\t1000\t5000\t14000\n\
             dad\tkid\t{relatedness}\t{ibs0}\t5000\t14000\nmum\tkid\t0.5\t0\t5000\t14000\n"
        ),
    )
    .unwrap();
    fs::write(
        d.join("samples.tsv"),
        "#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n\
         f\tkid\t30\t0.01\t350\t0\t200\t40\t15\nf\tdad\t30\t0.01\t350\t0\t200\t40\t15\n\
         f\tmum\t30\t0.01\t350\t150\t200\t40\t0.1\n",
    )
    .unwrap();
    let mut args = vec!["check".to_owned()];
    for (option, file) in [
        ("--members", "members.tsv"),
        ("--pairs", "pairs.tsv"),
        ("--samples", "samples.tsv"),
        ("--out", "relationships.tsv"),
        ("--sex-out", "sex_check.tsv"),
        ("--refused-report", "family_report.md"),
    ] {
        args.push(option.to_owned());
        args.push(d.join(file).to_str().unwrap().to_owned());
    }
    args.extend(more.iter().map(|&a| a.to_owned()));
    og_steps::family::cli(&args)
}

fn report(d: &Path) -> PathBuf {
    d.join("family_report.md")
}

fn answer(d: &Path) -> Answer {
    gate::check(d).answer
}

#[test]
fn a_check_that_passes_removes_the_refusal_of_the_one_before() {
    let d = folder("refused");
    assert_eq!(check(&d, false, &[]), 1);
    assert_eq!(answer(&d), Answer::Refused);
    assert!(report(&d).exists(), "control: the refusal is written");
    assert_eq!(check(&d, true, &[]), 0);
    assert_eq!(answer(&d), Answer::Passed);
    assert!(!report(&d).exists());
    // Nothing is there now: no error, and the same answer.
    assert_eq!(check(&d, true, &[]), 0);
    assert_eq!(answer(&d), Answer::Passed);
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_check_that_passes_removes_the_report_of_one_that_was_not_made() {
    let d = folder("not-checked");
    let pedigree = d.join("changed.tsv");
    fs::write(
        &pedigree,
        "sample\tsex\tfather\tmother\tpartner\ndad\tmale\t\t\tmum\nmum\tfemale\t\t\tdad\nkid\tmale\t\tmum\t\n",
    )
    .unwrap();
    let changed = ["--pedigree", pedigree.to_str().unwrap()];
    assert_eq!(check(&d, true, &changed), 1);
    let text = fs::read_to_string(report(&d)).unwrap();
    assert!(text.contains(run_mark::NOT_CHECKED), "{text}");
    assert_eq!(check(&d, true, &[]), 0);
    assert_eq!(answer(&d), Answer::Passed);
    assert!(!report(&d).exists());
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_refusal_of_another_run_goes_too() {
    let d = folder("other-run");
    assert_eq!(check(&d, false, &[]), 1);
    members(&d, "r2");
    assert_eq!(check(&d, true, &[]), 0);
    assert_eq!(answer(&d), Answer::Passed);
    assert!(!report(&d).exists());
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_report_that_is_no_refusal_of_a_check_stays() {
    let d = folder("kept");
    let mark = run_mark::of_members(d.join("members.tsv")).unwrap();
    let whole = format!(
        "# Family analysis\n\n## kid\n\nText.\n\n{}{}",
        run_mark::screen_line("a b"),
        run_mark::line(&mark)
    );
    // With results: as step 38 writes it, and with a line of the user that
    // looks like a refusal, in the text and between the last two lines.
    let note = "**Refused.** by the clinic";
    let noted = whole.replace("Text.", note);
    let last = run_mark::line(&mark);
    let between = whole.replace(&last, &format!("{note}\n{last}"));
    assert_ne!(between, whole);
    // An older report with results names no screen.
    let older = format!("# Family analysis\n\n## kid\n\nText.\n\n{note}\n\n{last}");
    // Without a mark a report decides nothing, whoever wrote it.
    let own = "# Notes\n\n**Refused.** Ask again.\n".to_owned();
    for (text, want) in [
        (&whole, Answer::Passed),
        (&noted, Answer::NotFinished),
        (&between, Answer::NotFinished),
        (&older, Answer::NotFinished),
        (&own, Answer::Passed),
    ] {
        fs::write(report(&d), text).unwrap();
        assert_eq!(check(&d, true, &[]), 0);
        assert_eq!(&fs::read_to_string(report(&d)).unwrap(), text);
        assert_eq!(answer(&d), want, "{text}");
    }
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_refusal_that_was_changed_stays() {
    let d = folder("changed");
    assert_eq!(check(&d, false, &[]), 1);
    let refusal = fs::read_to_string(report(&d)).unwrap();
    let mark = run_mark::of_report(&refusal).unwrap();
    let screen = run_mark::screen_line("a b");
    let last = run_mark::line(mark);
    for (what, text) in [
        ("a line at the end", format!("{refusal}\n")),
        (
            "a line in the list",
            refusal.replacen("\n- ", "\n- Ask the clinic.\n- ", 1),
        ),
        (
            "a line in the text",
            refusal.replacen("\n## ", "\nAsk the clinic.\n\n## ", 1),
        ),
        (
            "a section",
            refusal.replace(&last, &format!("## kid\n\n{last}")),
        ),
        (
            "a screen",
            refusal.replace(&last, &format!("{screen}{last}")),
        ),
        ("another mark", refusal.replace(mark, "abc")),
        ("a mark in capitals", refusal.replace(mark, &"A".repeat(64))),
        ("other line ends", refusal.replace('\n', "\r\n")),
        ("no first line", refusal.replacen("# Family", "Family", 1)),
    ] {
        assert_ne!(text, refusal, "{what}");
        fs::write(report(&d), &text).unwrap();
        assert_eq!(check(&d, true, &[]), 0, "{what}");
        let now = fs::read_to_string(report(&d)).unwrap_or_default();
        assert_eq!(now, text, "{what}");
    }
    // Control: the refusal itself goes.
    fs::write(report(&d), &refusal).unwrap();
    assert_eq!(check(&d, true, &[]), 0);
    assert!(!report(&d).exists());
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_link_to_a_refusal_goes_and_its_file_stays() {
    let d = folder("link");
    assert_eq!(check(&d, false, &[]), 1);
    let file = d.join("published.md");
    fs::rename(report(&d), &file).unwrap();
    symlink(&file, report(&d)).unwrap();
    assert_eq!(check(&d, true, &[]), 0);
    assert_eq!(answer(&d), Answer::Passed);
    assert!(fs::symlink_metadata(report(&d)).is_err() && file.exists());
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_report_that_cannot_be_read_or_removed_is_an_error() {
    let d = folder("error");
    fs::create_dir(report(&d)).unwrap();
    assert_eq!(check(&d, true, &[]), 2, "a folder has that name");
    fs::remove_dir(report(&d)).unwrap();
    // The two tables go elsewhere, so that only the refusal, as the check wrote
    // it, is in a folder that cannot be written to.
    assert_eq!(check(&d, false, &[]), 1);
    let closed = d.join("closed");
    fs::create_dir(&closed).unwrap();
    let old = closed.join("family_report.md");
    fs::rename(report(&d), &old).unwrap();
    fs::set_permissions(&closed, fs::Permissions::from_mode(0o500)).unwrap();
    let is_root = fs::write(closed.join("probe"), "x").is_ok();
    let code = check(&d, true, &["--refused-report", old.to_str().unwrap()]);
    fs::set_permissions(&closed, fs::Permissions::from_mode(0o700)).unwrap();
    if is_root {
        eprintln!("[SKIP] this user writes in a folder of mode 500");
    } else {
        assert_eq!(code, 2);
        assert!(old.exists());
    }
    fs::remove_dir_all(&d).unwrap();
}
