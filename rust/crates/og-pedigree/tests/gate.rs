//! [`og_pedigree::gate`]: a family's results show only while its folder holds
//! one whole check of one run that passed, or no trace of a check at all; and
//! whose results the other folders hold. No other code reads the check's
//! files to decide.
//!
//! The families are invented.

use og_pedigree::gate::{Answer, Gate, Why, check, couple_of_file};
use og_pedigree::run_mark;
use std::fs;
use std::os::unix::fs::{PermissionsExt, symlink};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

fn tmp() -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "gate-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

const HEAD: &str = "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0\tibs0_rate\tibs2\tsites\tverdict\treason";

/// The members: name, parents, partner and whether the person was sequenced.
type Members<'a> = &'a [(&'a str, &'a str, &'a str, &'a str, bool)];
const TRIO: Members<'static> = &[
    ("ANA1", "", "", "BRU2", true),
    ("BRU2", "", "", "ANA1", true),
    ("KID3", "BRU2", "ANA1", "", true),
];

fn members(d: &Path, people: Members<'_>, run: &str) -> String {
    let mut t = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\n".to_owned();
    for (s, f, m, p, seq) in people {
        let seq = if *seq { "yes" } else { "no" };
        t += &format!("{s}\tunknown\t{f}\t{m}\t{p}\tyes\t{seq}\t{run}\n");
    }
    fs::write(d.join("members.tsv"), t).unwrap();
    run_mark::of_members(d.join("members.tsv")).unwrap()
}

/// The check's files as step 38 writes them: `bad` is the pair or the member
/// that disagrees.
fn tables(d: &Path, people: Members<'_>, bad: &str, mark: &str) {
    let seq: Vec<&str> = people.iter().filter(|p| p.4).map(|p| p.0).collect();
    let word = |who: &str| if who == bad { "mismatch" } else { "ok" };
    let mut t = format!("{HEAD}\trun\n");
    for (i, a) in seq.iter().enumerate() {
        for b in &seq[i + 1..] {
            let v = word(&format!("{a} {b}"));
            t += &format!("{a}\t{b}\tx\t0.5\t0.5\t1\t0\t1\t9000\t{v}\tr\t{mark}\n");
        }
    }
    fs::write(d.join("relationships.tsv"), t).unwrap();
    let mut t = "sample\tverdict\treason\trun\n".to_owned();
    for s in &seq {
        t += &format!("{s}\t{}\tr\t{mark}\n", word(s));
    }
    fs::write(d.join("sex_check.tsv"), t).unwrap();
    let says = if bad.is_empty() {
        "Text."
    } else {
        run_mark::REFUSED
    };
    let report = format!("# Family\n\n{says}\n\n{}", run_mark::line(mark));
    fs::write(d.join("family_report.md"), report).unwrap();
}

const PAIR: &str = "ANA1 KID3";

fn family(bad: &str) -> PathBuf {
    let d = tmp().join("FAM");
    fs::create_dir(&d).unwrap();
    let mark = members(&d, TRIO, "r1");
    tables(&d, TRIO, bad, &mark);
    d
}

/// The answer as one word.
fn said(d: &Path) -> &'static str {
    match check(d).answer {
        Answer::NeverChecked => "never",
        Answer::Passed => "passed",
        Answer::PassedUnmarked => "unmarked",
        Answer::Refused => "refused",
        Answer::NotFinished => "not finished",
    }
}

fn gate_of(d: &Path) -> Gate {
    Gate::read(d.parent().unwrap())
}

fn edit(d: &Path, f: &str, change: impl Fn(&str) -> String) {
    let p = d.join(f);
    fs::write(&p, change(&fs::read_to_string(&p).unwrap())).unwrap();
}

fn without(d: &Path, f: &str, part: &str) {
    edit(d, f, |t| {
        t.lines()
            .filter(|l| !l.contains(part))
            .map(|l| format!("{l}\n"))
            .collect()
    });
}

/// Step 38 moves the files of the run before to `previous/`.
fn aside(d: &Path, files: &[&str], stamp: &str) -> PathBuf {
    let to = d.join("previous").join(stamp);
    fs::create_dir_all(&to).unwrap();
    for f in files {
        fs::rename(d.join(f), to.join(f)).unwrap();
    }
    to
}
const TABLES: [&str; 3] = ["relationships.tsv", "sex_check.tsv", "family_report.md"];
const ALL: [&str; 4] = [
    "members.tsv",
    "relationships.tsv",
    "sex_check.tsv",
    "family_report.md",
];

/// Takes every right from `p`; false when this user can read it all the same.
fn shut(p: &Path) -> bool {
    fs::set_permissions(p, fs::Permissions::from_mode(0o000)).unwrap();
    fs::read(p).is_err() && fs::read_dir(p).is_err()
}
fn open(p: &Path, mode: u32) {
    fs::set_permissions(p, fs::Permissions::from_mode(mode)).unwrap();
}

#[test]
fn a_whole_check_is_read_as_it_is() {
    assert_eq!(said(&family("")), "passed");
    assert_eq!(said(&family(PAIR)), "refused");
    assert_eq!(said(&family("ANA1")), "refused", "a sex");
    let d = family("");
    edit(&d, "relationships.tsv", |t| {
        t.replacen("\tok\t", "\twarn\t", 1)
            .replacen("\tok\t", "\tnot_checked\t", 1)
    });
    edit(&d, "sex_check.tsv", |t| {
        t.replacen("\tok\t", "\tnot_checked\t", 1)
    });
    assert_eq!(said(&d), "passed", "a warning is no refusal");
    // The report comes last: without it the check itself is whole.
    fs::remove_file(d.join("family_report.md")).unwrap();
    assert_eq!(said(&d), "passed", "before its report");
    // A user's own report is no file of the check.
    fs::write(d.join("family_report.md"), "# Notes\n").unwrap();
    assert_eq!(said(&d), "passed", "a report edited by hand");
    assert_eq!(
        check(&d).pairs,
        fs::read(d.join("relationships.tsv")).unwrap()
    );
}

/// A family is not held for how many people it has.
#[test]
fn a_family_of_any_size_passes() {
    let seven = ["ANA1", "b", "c", "d", "e", "f", "NA"].map(|n| (n, "", "", "", true));
    let cases: [(&str, Members<'_>); 3] = [
        ("two partners", &TRIO[..2]),
        (
            "members without reads",
            &[
                ("GRA1", "", "", "", false),
                ("ANA1", "GRA1", "", "BRU2", true),
                ("BRU2", "", "", "ANA1", false),
                ("KID3", "BRU2", "ANA1", "", true),
            ],
        ),
        ("seven people, one named NA", &seven),
    ];
    for (name, people) in cases {
        let d = tmp().join("FAM");
        fs::create_dir(&d).unwrap();
        let mark = members(&d, people, "r1");
        tables(&d, people, "", &mark);
        assert_eq!(said(&d), "passed", "{name}");
        assert!(!gate_of(&d).holds_any(), "{name}");
        without(&d, "sex_check.tsv", "ANA1\t");
        assert_eq!(said(&d), "not finished", "{name}: one row is missing");
    }
}

/// Every change that leaves less than one whole check of one run. `bad` is
/// what the check had found, and is said by no word here: what is left does
/// not prove it.
#[test]
fn files_that_are_not_one_whole_check() {
    type Change = fn(&Path);
    let cases: Vec<(&str, &str, Change)> = vec![
        ("pairs deleted", PAIR, |d| {
            fs::remove_file(d.join("relationships.tsv")).unwrap()
        }),
        ("pairs empty", PAIR, |d| {
            fs::write(d.join("relationships.tsv"), "").unwrap()
        }),
        ("pairs: only the header", PAIR, |d| {
            without(d, "relationships.tsv", "9000")
        }),
        ("pairs cut in the last row", "", |d| {
            edit(d, "relationships.tsv", |t| t[..t.len() - 40].into())
        }),
        ("pairs cut after the one that disagrees", PAIR, |d| {
            edit(d, "relationships.tsv", |t| t[..t.len() - 40].into())
        }),
        ("pairs cut in the header", PAIR, |d| {
            edit(d, "relationships.tsv", |t| t[..60].into())
        }),
        ("the refused pair is lost", PAIR, |d| {
            without(d, "relationships.tsv", "ANA1\tKID3")
        }),
        ("the refused pair and the report are lost", PAIR, |d| {
            without(d, "relationships.tsv", "ANA1\tKID3");
            fs::remove_file(d.join("family_report.md")).unwrap();
        }),
        ("a pair stands twice, another is lost", "", |d| {
            edit(d, "relationships.tsv", |t| {
                t.replace("ANA1\tKID3", "ANA1\tBRU2")
            });
        }),
        ("every line ends in a bare CR", "", |d| {
            edit(d, "relationships.tsv", |t| t.replace('\n', "\r"))
        }),
        ("the verdict column stands twice", PAIR, |d| {
            edit(d, "relationships.tsv", |t| {
                t.lines()
                    .enumerate()
                    .map(|(i, l)| format!("{l}\t{}\n", if i == 0 { "verdict" } else { "ok" }))
                    .collect()
            });
        }),
        ("the refused sex is lost", "ANA1", |d| {
            without(d, "sex_check.tsv", "ANA1")
        }),
        ("the sexes deleted", "ANA1", |d| {
            fs::remove_file(d.join("sex_check.tsv")).unwrap()
        }),
        ("the sexes deleted, a pair refused", PAIR, |d| {
            fs::remove_file(d.join("sex_check.tsv")).unwrap()
        }),
        ("the sexes empty", "ANA1", |d| {
            fs::write(d.join("sex_check.tsv"), "").unwrap()
        }),
        ("another word", "", |d| {
            edit(d, "relationships.tsv", |t| {
                t.replacen("\tok\t", "\tmism\t", 1)
            })
        }),
        ("no members", PAIR, |d| {
            fs::remove_file(d.join("members.tsv")).unwrap()
        }),
        ("no members, passed", "", |d| {
            fs::remove_file(d.join("members.tsv")).unwrap()
        }),
        ("no members but the header", "", |d| {
            edit(d, "members.tsv", |t| {
                format!("{}\n", t.lines().next().unwrap())
            })
        }),
        ("the members are not a table", "", |d| {
            fs::write(d.join("members.tsv"), "x\n").unwrap()
        }),
        ("members changed by hand", PAIR, |d| {
            edit(d, "members.tsv", |t| format!("{t}\n"))
        }),
        ("members changed, passed", "", |d| {
            edit(d, "members.tsv", |t| format!("{t}\n"))
        }),
        ("the tables of another run", PAIR, |d| {
            tables(d, TRIO, PAIR, "x")
        }),
        ("one pair of another run", "", |d| {
            edit(d, "relationships.tsv", |t| t.replacen("\tr\t", "\tr\tx", 1));
        }),
        ("the report of another run", "", |d| {
            let text = format!("# Family\n\n{}", run_mark::line("x"));
            fs::write(d.join("family_report.md"), text).unwrap()
        }),
        ("only the report is left", PAIR, |d| {
            fs::remove_file(d.join("relationships.tsv")).unwrap();
            fs::remove_file(d.join("sex_check.tsv")).unwrap();
        }),
        ("the report says refused, no row does", "", |d| {
            edit(d, "family_report.md", |t| {
                t.replace("Text.", run_mark::REFUSED)
            });
        }),
        ("the report says not checked", "", |d| {
            edit(d, "family_report.md", |t| {
                t.replace("Text.", run_mark::NOT_CHECKED)
            });
        }),
        ("pairs link to nothing", PAIR, |d| {
            fs::remove_file(d.join("relationships.tsv")).unwrap();
            symlink("none", d.join("relationships.tsv")).unwrap();
        }),
    ];
    for (name, bad, change) in cases {
        let d = family(bad);
        change(&d);
        assert_eq!(said(&d), "not finished", "{name}");
        let g = gate_of(&d);
        for p in ["ANA1", "BRU2", "KID3"] {
            assert_eq!(g.person(p), Some(Why::NotFinished), "{name}: {p}");
            assert_eq!(g.sample(p), Some(Why::NotFinished), "{name}: {p}");
        }
        for b in [Some("BRU2"), Some("XEN7"), None] {
            assert_eq!(g.couple("ANA1", b), Some(Why::NotFinished), "{name}: {b:?}");
        }
        // People of no family here, unless nothing says who is in this one.
        let unnamed = name.starts_with("no members") || name.contains("not a table");
        let want = unnamed.then_some(Why::NotFinished);
        assert_eq!(
            (g.sample("XEN7"), g.couple("XEN7", Some("YVO8"))),
            (want, want),
            "{name}"
        );
    }
}

/// Nextflow can publish links into its work folder: a file only decides.
#[test]
fn a_linked_file_counts_as_the_file() {
    let d = family(PAIR);
    let out = d.parent().unwrap().join("pairs.tsv");
    fs::rename(d.join("relationships.tsv"), &out).unwrap();
    symlink(&out, d.join("relationships.tsv")).unwrap();
    assert_eq!(said(&d), "refused");
}

#[test]
fn files_that_cannot_be_read() {
    let d = family(PAIR);
    if !shut(&d.join("relationships.tsv")) {
        eprintln!("[SKIP] chmod 0 does not stop this user reading");
        return;
    }
    assert_eq!(said(&d), "not finished", "the pairs");
    open(&d.join("relationships.tsv"), 0o644);
    assert_eq!(said(&d), "refused", "readable again");
    for f in ALL {
        let d = family("");
        shut(&d.join(f));
        assert_eq!(said(&d), "not finished", "{f}");
        let g = gate_of(&d);
        assert_eq!(g.sample("ANA1"), Some(Why::NotFinished), "{f}");
    }

    // No list of its people: it can hold anyone.
    let d = family("");
    shut(&d.join("members.tsv"));
    assert_eq!(gate_of(&d).person("XEN7"), Some(Why::NotFinished));
    fs::write(
        d.join("pedigree.tsv"),
        "sample\tsex\tfather\tmother\tpartner\nANA1\tfemale\t\t\t\n",
    )
    .unwrap();
    let g = gate_of(&d);
    assert_eq!(
        (g.person("XEN7"), g.person("KID3")),
        (None, Some(Why::NotFinished))
    );

    // A folder that is closed whole holds everyone; one of the disk's own does not.
    for (name, holds) in [("FAM", true), ("_fam", true), (".Trashes", false)] {
        let from = family("");
        let d = from.parent().unwrap().join(name);
        fs::rename(&from, &d).unwrap();
        for mode in [0o000, 0o111, 0o444] {
            open(&d, mode);
            let g = gate_of(&d);
            open(&d, 0o755);
            assert_eq!(g.holds_any(), holds, "{name} {mode:o}");
            assert_eq!(g.sample("XEN7").is_some(), holds, "{name} {mode:o}");
            assert_eq!(g.couple("XEN7", Some("YVO8")).is_some(), holds, "{name}");
        }
        assert!(!gate_of(&d).holds_any(), "{name}: readable again");
    }
    // The results folder itself.
    let d = family("");
    let root = d.parent().unwrap();
    shut(root);
    let g = Gate::read(root);
    open(root, 0o755);
    assert!(g.holds_any());
}

#[test]
fn a_folder_without_a_trace_of_a_check_was_never_checked() {
    let d = tmp().join("FAM");
    assert_eq!(said(&d), "never", "no folder");
    fs::create_dir(&d).unwrap();
    assert_eq!(said(&d), "never", "an empty folder");
    members(&d, TRIO, "r1");
    fs::write(d.join("pedigree.tsv"), "sample\tsex\nANA1\tfemale\n").unwrap();
    // Step 39 keeps earlier couple files there too.
    fs::create_dir_all(d.join("previous/20260101T000000Z-1")).unwrap();
    fs::write(d.join("previous/20260101T000000Z-1/couple_a_b.tsv"), "x").unwrap();
    assert_eq!(said(&d), "never");
    let g = gate_of(&d);
    assert!(!g.holds_any() && !g.passed("ANA1"));
}

/// `previous/` never answers. A file of a check in it only says that there
/// was one, whatever it says.
#[test]
fn earlier_files_only_say_that_there_was_a_check() {
    for bad in ["", PAIR, "ANA1"] {
        // Each file on its own: a run can be stopped between two moves.
        for n in 1..=ALL.len() {
            let d = family(bad);
            aside(&d, &ALL[..n], "20260101T000000Z-1");
            assert_eq!(said(&d), "not finished", "{bad:?}: {n} files moved");
            members(&d, TRIO, "r2");
            assert_eq!(said(&d), "not finished", "{bad:?}: {n}, new members");
            assert_eq!(gate_of(&d).person("ANA1"), Some(Why::NotFinished));
        }
        // The way out, and earlier files no longer matter.
        let d = family(bad);
        aside(&d, &ALL, "20260101T000000Z-1");
        let mark = members(&d, TRIO, "r2");
        tables(&d, TRIO, "", &mark);
        assert_eq!(said(&d), "passed", "{bad:?}: a new check");
        assert!(gate_of(&d).passed("ANA1"));
    }
    // One file is enough, also straight in previous/.
    for f in TABLES {
        for at in ["previous", "previous/20260101T000000Z"] {
            let d = tmp().join("FAM");
            fs::create_dir_all(d.join(at)).unwrap();
            fs::write(d.join(at).join(f), "").unwrap();
            assert_eq!(said(&d), "not finished", "{at}/{f}");
        }
    }
    // A folder that cannot be looked at can hold one.
    for mode in [0o000, 0o444] {
        let d = tmp().join("FAM");
        let previous = d.join("previous");
        fs::create_dir_all(previous.join("20260101T000000Z")).unwrap();
        assert_eq!(said(&d), "never", "control");
        open(&previous, mode);
        let blind = fs::metadata(previous.join("20260101T000000Z")).is_err();
        let word = said(&d);
        open(&previous, 0o755);
        if blind {
            assert_eq!(word, "not finished", "{mode:o}");
        } else {
            eprintln!("[SKIP] chmod {mode:o} does not stop this user");
        }
    }
}

/// Takes the last column, `run`, from a table.
fn unmark(d: &Path, f: &str) {
    edit(d, f, |t| {
        t.lines()
            .map(|l| format!("{}\n", l.rsplit_once('\t').unwrap().0))
            .collect()
    });
}

/// The folder of version 1.0.1, which did not mark its runs: it wrote no
/// table of the sexes, and no report when the check refused the family.
fn older(bad: &str) -> PathBuf {
    let d = family(bad);
    fs::remove_file(d.join("sex_check.tsv")).unwrap();
    for f in ["members.tsv", "relationships.tsv"] {
        unmark(&d, f);
    }
    edit(&d, "family_report.md", |t| {
        t.lines().next().unwrap().to_owned()
    });
    d
}

/// KID3's last cell becomes `cell`, and only the pair of the other two is left.
fn last_member(d: &Path, cell: &str) {
    edit(d, "members.tsv", |t| {
        format!("{}{cell}\n", t.strip_suffix("\tyes\n").unwrap())
    });
    without(d, "relationships.tsv", "KID3");
}

/// The report of a check of now that started from the members in `d`.
fn report_of(d: &Path, says: &str) {
    let mark = run_mark::of_members(d.join("members.tsv")).unwrap();
    let text = format!("# Family\n\n{says}\n\n{}", run_mark::line(&mark));
    fs::write(d.join("family_report.md"), text).unwrap();
}

#[test]
fn an_older_folder_shows_its_results_only_when_it_is_whole() {
    type Change = fn(&Path);
    let cases: Vec<(&str, &str, Change)> = vec![
        ("nothing changed", "unmarked", |_| {}),
        ("no report", "unmarked", |d| {
            fs::remove_file(d.join("family_report.md")).unwrap()
        }),
        ("no members", "not finished", |d| {
            fs::remove_file(d.join("members.tsv")).unwrap()
        }),
        ("only the header", "not finished", |d| {
            without(d, "relationships.tsv", "9000")
        }),
        ("a pair is lost", "not finished", |d| {
            without(d, "relationships.tsv", "ANA1\tKID3")
        }),
        ("a pair disagrees", "not finished", |d| {
            edit(d, "relationships.tsv", |t| {
                t.replacen("\tok\t", "\tmismatch\t", 1)
            })
        }),
        ("one is cut in the last cell", "not finished", |d| {
            last_member(d, "\tye")
        }),
        ("one has an empty last cell", "not finished", |d| {
            last_member(d, "\t")
        }),
        ("one was not sequenced", "unmarked", |d| {
            last_member(d, "\tno")
        }),
        ("the members have the run twice", "not finished", |d| {
            edit(d, "members.tsv", |t| {
                let lines = t.lines().enumerate();
                lines
                    .map(|(i, l)| format!("{l}{}\n", if i == 0 { "\trun\trun" } else { "\tx\tx" }))
                    .collect()
            })
        }),
        ("a column twice in other letters", "not finished", |d| {
            edit(d, "members.tsv", |t| {
                let lines = t.lines().enumerate();
                lines
                    .map(|(i, l)| format!("{l}\t{}\n", if i == 0 { "Father" } else { "" }))
                    .collect()
            })
        }),
        ("a member more", "not finished", |d| {
            edit(d, "members.tsv", |t| {
                format!("{t}NEW4\tunknown\t\t\t\tyes\tyes\n")
            })
        }),
        ("a newer sex check beside it", "not finished", |d| {
            fs::write(
                d.join("sex_check.tsv"),
                "sample\tverdict\treason\trun\nANA1\tok\tr\tx\nBRU2\tok\tr\tx\nKID3\tok\tr\tx\n",
            )
            .unwrap()
        }),
        ("a check of these members refused", "not finished", |d| {
            report_of(d, run_mark::REFUSED)
        }),
        (
            "a check of these members was not made",
            "not finished",
            |d| report_of(d, run_mark::NOT_CHECKED),
        ),
        ("the same without its report", "unmarked", |d| {
            report_of(d, run_mark::NOT_CHECKED);
            fs::remove_file(d.join("family_report.md")).unwrap()
        }),
        ("the same, edited: its mark is gone", "unmarked", |d| {
            report_of(d, run_mark::NOT_CHECKED);
            edit(d, "family_report.md", |t| format!("{t}\nMy note.\n"))
        }),
        ("a newer report beside it", "not finished", |d| {
            let text = format!("{}\n\n{}", run_mark::REFUSED, run_mark::line("x"));
            fs::write(d.join("family_report.md"), text).unwrap()
        }),
    ];
    for (name, want, change) in cases {
        let d = older("");
        change(&d);
        assert_eq!(said(&d), want, "{name}");
    }
}

/// Step 38 and the pipeline take `_fam` as a family's name, and earlier
/// versions took `.fam` too.
#[test]
fn a_family_folder_of_any_allowed_name_is_found() {
    for name in ["_fam", ".fam", "9", "a.b-c_d"] {
        let from = family(PAIR);
        let d = from.parent().unwrap().join(name);
        fs::rename(&from, &d).unwrap();
        assert_eq!(gate_of(&d).person("ANA1"), Some(Why::Refused), "{name}");
    }
}

/// A second family of the same results folder.
fn beside(d: &Path, name: &str, people: Members<'_>, bad: &str) -> PathBuf {
    let other = d.parent().unwrap().join(name);
    fs::create_dir_all(&other).unwrap();
    let mark = members(&other, people, name);
    tables(&other, people, bad, &mark);
    other
}

const TWO: Members<'static> = &[
    ("KID3", "", "", "XEN7", true),
    ("XEN7", "", "", "KID3", true),
];
const FAR: Members<'static> = &[("XEN7", "", "", "", true), ("YVO8", "", "", "", true)];

/// A held folder holds its people everywhere. A ranking does not always say
/// with whom it was made, so it is held with everyone who shares a folder
/// with one of them. A couple's table names its two people.
#[test]
fn the_people_of_a_held_folder_are_held_in_every_family() {
    let d = family(PAIR);
    beside(&d, "FAM2", TWO, "");
    beside(&d, "FAM3", FAR, "");
    let g = gate_of(&d);
    let held = Some(Why::Refused);
    assert_eq!(g.couple("KID3", Some("XEN7")), held, "one of the two");
    assert_eq!(g.couple("XEN7", Some("KID3")), held);
    assert_eq!((g.person("XEN7"), g.sample("XEN7")), (None, held));
    assert_eq!(g.couple("XEN7", Some("YVO8")), None, "both are not in it");
    assert_eq!(
        g.couple("XEN7", None),
        held,
        "a table with no partner's name"
    );
    assert_eq!(g.sample("YVO8"), None, "no folder with one of them");
    assert!(g.passed("XEN7") && !g.passed("BRU2"));
    // Refused is the surer word of the two.
    beside(&d, "FAM2", TWO, "");
    fs::remove_file(d.parent().unwrap().join("FAM2/sex_check.tsv")).unwrap();
    let g = gate_of(&d);
    assert_eq!(g.person("KID3"), held);
    assert_eq!(g.person("XEN7"), Some(Why::NotFinished));
    // The way out.
    beside(&d, "FAM2", TWO, "");
    let mark = members(&d, TRIO, "r9");
    tables(&d, TRIO, "", &mark);
    assert!(!gate_of(&d).holds_any());
}

/// Everyone whom a held folder names is held: a relative without a row, one
/// of the pedigree alone, one of a check's table, one of a couple's file.
#[test]
fn everyone_a_held_folder_names_is_held() {
    let d = family(PAIR);
    edit(&d, "members.tsv", |t| {
        t.replace("KID3\tunknown\tBRU2", "KID3\tunknown\tDAD5")
    });
    fs::write(
        d.join("pedigree.tsv"),
        "sample\tsex\tfather\tmother\tpartner\nPED6\tfemale\t\t\tPAR7\n",
    )
    .unwrap();
    edit(&d, "sex_check.tsv", |t| format!("{t}SEX8\tok\tr\tx\n"));
    fs::write(d.join("couple_OLD_9_ANA1.md"), "x").unwrap();
    let g = gate_of(&d);
    for p in ["ANA1", "DAD5", "PED6", "PAR7", "SEX8", "OLD_9"] {
        assert_eq!(g.person(p), Some(Why::NotFinished), "{p}");
    }
    assert_eq!(g.person("XEN7"), None);
    // `NA` is a name for a sample, and none for a relative.
    let d = tmp().join("FAM");
    fs::create_dir(&d).unwrap();
    let na = &[("NA", "", "", "B", true), ("B", "NA", "", "NA", true)];
    for bad in ["", "NA B", "NA"] {
        let mark = members(&d, na, "r1");
        tables(&d, na, bad, &mark);
        let want = (!bad.is_empty()).then_some(Why::Refused);
        let g = gate_of(&d);
        assert_eq!((g.person("NA"), g.couple("B", Some("NA"))), (want, want));
    }
    aside(&d, &TABLES, "20260101T000000Z");
    let other: Members<'_> = &[("C", "NA", ".", "", true), ("D", "", ".", "", true)];
    beside(&d, "FAM2", other, "");
    let g = gate_of(&d);
    assert_eq!(g.sample("NA"), Some(Why::NotFinished));
    assert_eq!(g.sample("C"), None, "its father is not known");
}

/// A trace of a check beside a list that names no one: it can be anyone's. So
/// a header alone holds as much as no file.
#[test]
fn a_list_without_people_holds_everybody() {
    let d = family("");
    let whole = fs::read_to_string(d.join("members.tsv")).unwrap();
    let header = format!("{}\n", whole.lines().next().unwrap());
    let asked = |g: &Gate| (g.person("XEN7"), g.sample("ANA1"));
    let held = Some(Why::NotFinished);
    for trace in ["report", "previous"] {
        for f in TABLES {
            let _ = fs::remove_file(d.join(f));
        }
        if trace == "report" {
            fs::write(d.join("family_report.md"), "# Family\n").unwrap();
        } else {
            tables(&d, TRIO, "", "r1");
            aside(&d, &TABLES, "20260101T000000Z");
        }
        fs::write(d.join("members.tsv"), &header).unwrap();
        assert_eq!(asked(&gate_of(&d)), (held, held), "{trace}: a header");
        fs::remove_file(d.join("members.tsv")).unwrap();
        assert_eq!(asked(&gate_of(&d)), (held, held), "{trace}: no file");
        fs::write(d.join("members.tsv"), &whole).unwrap();
        assert_eq!(asked(&gate_of(&d)), (None, held), "{trace}: the list");
    }
    let mark = members(&d, TRIO, "r2");
    tables(&d, TRIO, "", &mark);
    assert!(!gate_of(&d).holds_any(), "a new check");
    // Without a trace of a check, a header says nothing.
    let d = tmp().join("FAM");
    fs::create_dir(&d).unwrap();
    fs::write(d.join("members.tsv"), &header).unwrap();
    assert!(!gate_of(&d).holds_any());
}

/// `couple_A_B_C` is of A and B_C, or of A_B and C. The family of now has the
/// first two, and the file itself says whose it is.
#[test]
fn a_file_name_with_two_readings_shows_only_the_couple_it_is_of() {
    let d = tmp().join("FAM");
    fs::create_dir(&d).unwrap();
    let now: Members<'_> = &[("A", "", "", "B_C", true), ("B_C", "", "", "A", true)];
    let mark = members(&d, now, "r1");
    tables(&d, now, "", &mark);
    let table = |a: &str, b: &str| format!("partner_a\tpartner_b\tgene\n{a}\t{b}\tG1\n");
    let heading = |a: &str, b: &str| format!("# Couple carrier screen: {a} and {b}\n");
    let empty = "partner_a\tpartner_b\tgene\n";
    let (now, gone) = (("A", "B_C"), ("A_B", "C"));
    // The table, the report, and whom they are of.
    let cases = [
        (Some(table("A", "B_C")), None, Some(now)),
        (Some(table("A_B", "C")), None, Some(gone)),
        (Some(empty.into()), Some(heading("A", "B_C")), Some(now)),
        (Some(empty.into()), Some(heading("A_B", "C")), Some(gone)),
        (None, Some(heading("A", "B_C")), Some(now)),
        (None, Some(heading("A_B", "C")), Some(gone)),
        (
            Some(table("B_C", "A")),
            Some(heading("A", "B_C")),
            Some(now),
        ),
        // The two files are of two couples.
        (Some(table("A", "B_C")), Some(heading("A_B", "C")), None),
        (Some(table("A_B", "C")), Some(heading("A", "B_C")), None),
        // Nothing says it.
        (Some(empty.into()), None, None),
        (Some("x".into()), None, None),
        (None, Some("x".into()), None),
        (Some(table("A", "B_C") + "A_B\tC\tG1\n"), None, None),
    ];
    for (i, (tsv, md, of)) in cases.into_iter().enumerate() {
        for (end, text) in [("tsv", tsv), ("md", md)] {
            let f = d.join(format!("couple_A_B_C.{end}"));
            let _ = fs::remove_file(&f);
            if let Some(text) = text {
                fs::write(f, text).unwrap();
            }
        }
        let g = gate_of(&d);
        // Not known whose: the couple of now is in the check, the other one is held.
        let left = (of != Some(now)).then_some(Why::Left);
        for (a, b) in [gone, (gone.1, gone.0)] {
            assert_eq!(g.couple(a, Some(b)), left, "{i}: {a} {b}");
        }
        assert_eq!(g.couple("A", Some("B_C")), None, "{i}: the couple of now");
        let want = of.map(|(a, b)| (a.to_owned(), b.to_owned()));
        for f in ["couple_A_B_C.tsv", "couple_A_B_C.md"] {
            if d.join(f).exists() {
                assert_eq!(couple_of_file(&d, f), want, "{i}: {f}");
            }
        }
    }
}

/// A couple's file of two people who have left the family: no check says
/// anything about them. Both readings of a name with `_` count.
#[test]
fn a_couple_that_left_the_family_is_held() {
    let left = |pair: &str| {
        let d = family("");
        fs::write(d.join(format!("couple_{pair}.tsv")), "x").unwrap();
        gate_of(&d)
    };
    let g = left("ANA1_BRU2");
    assert!(!g.holds_any(), "control: both are in it");
    let g = left("ANA1_XEN7");
    assert_eq!(g.couple("ANA1", Some("XEN7")), Some(Why::Left));
    assert_eq!(g.couple("XEN7", Some("ANA1")), Some(Why::Left));
    assert_eq!(g.couple("XEN7", None), Some(Why::Left));
    assert_eq!(g.couple("ANA1", Some("BRU2")), None, "the couple of now");
    assert_eq!((g.person("ANA1"), g.sample("ANA1")), (None, None));
    let g = left("A_B_C");
    for (a, b) in [("A", "B_C"), ("A_B", "C")] {
        assert_eq!(g.couple(a, Some(b)), Some(Why::Left), "{a} {b}");
    }
    // In the pedigree of now, before its check: step 39 can have run first.
    let d = family("");
    fs::write(d.join("couple_ANA1_XEN7.tsv"), "x").unwrap();
    fs::write(
        d.join("pedigree.tsv"),
        "sample\tsex\tfather\tmother\tpartner\nANA1\tfemale\t\t\tXEN7\nXEN7\tmale\t\t\tANA1\n",
    )
    .unwrap();
    assert_eq!(gate_of(&d).couple("ANA1", Some("XEN7")), None);
}

#[test]
fn a_gate_sees_that_the_check_changed() {
    let d = family("");
    let g = gate_of(&d);
    assert!(g == g.again() && g == Gate::around(&d.parent().unwrap().join("ANA1")));
    let shut = g.shut();
    assert_eq!(shut.person("XEN7"), Some(Why::NotFinished));
    // Another run in its place, with the same people and the same answer.
    let mark = members(&d, TRIO, "r2");
    tables(&d, TRIO, "", &mark);
    let other = g.again();
    assert_eq!((said(&d), g.holds_any()), ("passed", other.holds_any()));
    assert!(g != other && other == other.again());
    // A couple's file, with the other couple that its name can be of.
    let couple = |a: &str, b: &str| {
        let text = format!("partner_a\tpartner_b\n{a}\t{b}\n");
        fs::write(d.join("couple_ANA1_BRU2.tsv"), text).unwrap();
        g.again()
    };
    let (one, two) = (couple("ANA1", "BRU2"), couple("BRU2", "ANA1"));
    assert!(one != other && one != two, "its bytes count");
    fs::remove_file(d.join("couple_ANA1_BRU2.tsv")).unwrap();
    // One value of the same run.
    edit(&d, "relationships.tsv", |t| {
        t.replacen("\t0.5\t", "\t0.4\t", 1)
    });
    let changed = other.again();
    assert!(changed != other);
    aside(&d, &TABLES, "20260101T000000Z");
    assert!(changed != changed.again());
}

/// No folder to look in is no word that there is no family.
#[test]
fn a_results_folder_that_cannot_be_listed_holds_everybody() {
    let root = tmp();
    assert!(!Gate::read(&root).holds_any(), "control: an empty folder");
    fs::write(root.join("file"), "x").unwrap();
    for not_there in ["none", "file"] {
        let g = Gate::read(&root.join(not_there));
        assert_eq!(g.person("ANA1"), Some(Why::NotFinished), "{not_there}");
        assert!(g == g.again());
    }
}

// --- one reader ----------------------------------------------------------------------

/// The code that names a file or a word of the check, and why each may.
const NAMES: [(&str, &str); 6] = [
    (
        "og-pedigree/src/run_mark.rs",
        "the words the report starts with",
    ),
    ("og-pedigree/src/gate.rs", "the one reader that decides"),
    ("og-steps/src/family/", "step 38 writes them"),
    (
        "og-live/src/family.rs",
        "shows their rows, after `gate::check`",
    ),
    (
        "og-couple/src/related.rs",
        "shows a pair's row, after `gate::check`",
    ),
    (
        "og-qc/src/",
        "another table of that name: step 16's sex of one sample",
    ),
];

/// Code where "mismatch" is the word of another check: the sex of one sample
/// (step 16) and the read count (step 01b). Every other name counts there too.
const ANOTHER_MISMATCH: [&str; 5] = [
    "og-live/src/results/qc.rs",
    "og-render/src/sections/qc.rs",
    "og-summary/src/collect/sections.rs",
    "og-summary/src/qc.rs",
    "og-summary/src/qc/tests.rs",
];

/// Files of `sources` that read the check's files without being listed.
fn other_readers(sources: &[(String, String)]) -> Vec<&str> {
    let words = [
        "relationships.tsv\"",
        "\"sex_check.tsv\"",
        "run_mark::REFUSED",
        "run_mark::COLUMN",
    ];
    sources
        .iter()
        .filter(|(path, _)| !NAMES.iter().any(|(p, _)| path.starts_with(p)))
        .filter(|(path, text)| {
            let another = ANOTHER_MISMATCH.contains(&path.as_str());
            let code = text.split("#[cfg(test)]").next().unwrap_or("");
            code.lines()
                .filter(|l| !l.trim_start().starts_with("//"))
                .any(|l| {
                    words.iter().any(|w| l.contains(w)) || (!another && l.contains("\"mismatch\""))
                })
        })
        .map(|(path, _)| path.as_str())
        .collect()
}

/// A listed file that shows the rows asks the gate first.
fn asks(text: &str) -> bool {
    text.contains("gate::check(")
}

#[test]
fn only_one_function_decides_whether_a_family_was_refused() {
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
        for e in fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()) {
            if e.is_dir() {
                walk(&e, out);
            } else if e.extension().is_some_and(|x| x == "rs") {
                out.push(e);
            }
        }
    }
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut files = Vec::new();
    for c in fs::read_dir(crates)
        .unwrap()
        .map(|e| e.unwrap().path().join("src"))
    {
        if c.is_dir() {
            walk(&c, &mut files);
        }
    }
    let program = crates.parent().unwrap().join("og/src");
    walk(&program, &mut files);
    let mut sources: Vec<(String, String)> = files
        .iter()
        .map(|p| {
            let name = p
                .strip_prefix(crates)
                .or_else(|_| p.strip_prefix(program.parent().unwrap()))
                .unwrap()
                .to_string_lossy()
                .into_owned();
            (name, fs::read_to_string(p).unwrap())
        })
        .collect();
    assert!(
        sources.len() > 300,
        "the crates are read: {}",
        sources.len()
    );
    assert!(sources.iter().any(|(p, _)| p == "src/main.rs"), "og's own");
    assert_eq!(other_readers(&sources), Vec::<&str>::new());
    for path in ["og-live/src/family.rs", "og-couple/src/related.rs"] {
        let text = &sources.iter().find(|(p, _)| p == path).unwrap().1;
        assert!(asks(text), "{path}");
        assert!(
            !asks(&text.replace("gate::check(", "own_check(")),
            "control: {path}"
        );
    }
    // control: a reader of its own is found
    sources.push((
        "og-summary/src/planted.rs".into(),
        "fn refused(t: &str) -> bool {\n    t.contains(\"mismatch\")\n}\n".into(),
    ));
    assert_eq!(other_readers(&sources), ["og-summary/src/planted.rs"]);
    sources.pop();
    for path in ANOTHER_MISMATCH {
        let text = &mut sources.iter_mut().find(|(p, _)| p == path).unwrap().1;
        text.insert_str(0, "const FILE: &str = \"relationships.tsv\";\n");
    }
    let mut found = other_readers(&sources);
    found.sort_unstable();
    assert_eq!(found, ANOTHER_MISMATCH);
}
