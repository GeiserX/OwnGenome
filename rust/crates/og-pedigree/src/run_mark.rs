//! Which run of the family step a file belongs to.
//!
//! The mark of a run is the SHA-256 of the `members.tsv` its pedigree
//! became. `og family prepare --run ID` puts the run's own id in that file,
//! so two runs with the same people have different marks. The relationship
//! check writes the mark into its two tables (column `run`), and the two
//! reports carry it as their last line. A reader takes a verdict only when
//! its mark is the mark of the `members.tsv` beside it.
//!
//! One run can write its family report more than once. The report is the
//! last file it writes, and the line above its mark holds the SHA-256 of the
//! `de_novo.tsv` and of the `trio_sites.tsv` it wrote ([`screen`]). A reader
//! uses the count of sites only when both files are still those.

use crate::layout::{self, People, header, record};
use std::io;
use std::path::{Path, PathBuf};

/// The column of `relationships.tsv` and `sex_check.tsv` with the mark.
pub const COLUMN: &str = "run";

/// How the family report starts when the check refused the family.
pub const REFUSED: &str = "**Refused.**";
/// How it starts when the check compared nothing, because the pedigree
/// changed since the joint call.
pub const NOT_CHECKED: &str = "**Not checked.**";

const OPEN: &str = "<!-- family run: ";
const OPEN_SCREEN: &str = "<!-- de novo screen: ";
const CLOSE: &str = " -->";

/// The mark of the run that wrote this `members.tsv`.
pub fn of_members(path: impl AsRef<Path>) -> io::Result<String> {
    og_io::sha256_file(path)
}

/// The last line of a report of the run `mark`.
pub fn line(mark: &str) -> String {
    format!("{OPEN}{mark}{CLOSE}\n")
}

/// The mark a report ends with; `None` for a report of an older version.
pub fn of_report(text: &str) -> Option<&str> {
    text.trim_end()
        .lines()
        .last()?
        .strip_prefix(OPEN)?
        .strip_suffix(CLOSE)
}

/// Which `de_novo.tsv` and `trio_sites.tsv` are in `dir`: their SHA-256.
pub fn screen(dir: &Path) -> io::Result<String> {
    Ok(format!(
        "{} {}",
        og_io::sha256_file(dir.join("de_novo.tsv"))?,
        og_io::sha256_file(dir.join("trio_sites.tsv"))?
    ))
}

/// The line of a family report, above its mark, that names its [`screen`].
pub fn screen_line(screen: &str) -> String {
    format!("{OPEN_SCREEN}{screen}{CLOSE}\n")
}

/// The [`screen`] a family report names; `None` for one of an older version.
pub fn screen_of_report(text: &str) -> Option<&str> {
    of_report(text)?;
    text.trim_end()
        .lines()
        .nth_back(1)?
        .strip_prefix(OPEN_SCREEN)?
        .strip_suffix(CLOSE)
}

/// Whether a family report gives no result: it says only that the check
/// refused the family, or that it was not made.
pub fn no_result(report: &str) -> bool {
    report
        .lines()
        .any(|l| l.starts_with(REFUSED) || l.starts_with(NOT_CHECKED))
}

/// Whether the check of the run `mark` refused the family, from the `run` and
/// `verdict` cells of its two tables. `None` when there is no row, or when one
/// is of another run.
pub fn refused_rows<'a>(
    mark: &str,
    rows: impl IntoIterator<Item = (Option<&'a str>, Option<&'a str>)>,
) -> Option<bool> {
    let mut refused = None;
    for (run, verdict) in rows {
        if run != Some(mark) {
            return None;
        }
        refused = Some(refused == Some(true) || verdict == Some("mismatch"));
    }
    refused
}

/// The people of the family in `dir` when the relationship check refused it,
/// as its files say now. A folder without a check of its own run is not
/// refused, and a file that links out of the folder is not read.
pub fn refused_people(dir: &Path) -> Option<People> {
    refused_with(dir, |d| layout::load(d).ok().map(|(people, _)| people))
}

/// [`refused_people`] with the reader of the people given. A run of step 38
/// that starts between the verdict and `read` writes another `members.tsv`:
/// the verdict is not of the people read then, so there is none.
fn refused_with(dir: &Path, read: impl FnOnce(&Path) -> Option<People>) -> Option<People> {
    let mark = refused_mark(dir)?;
    let people = read(dir)?;
    (own_mark(dir)? == mark).then_some(people)
}

/// `dir/f` when it is a file that does not link out of the folder.
fn own(dir: &Path, f: &str) -> Option<PathBuf> {
    let p = dir.join(f).canonicalize().ok()?;
    (p.is_file() && p.starts_with(dir.canonicalize().ok()?)).then_some(p)
}

/// The mark of the run whose `members.tsv` is in `dir`.
fn own_mark(dir: &Path) -> Option<String> {
    of_members(own(dir, "members.tsv")?).ok()
}

/// The mark of the run in `dir` when its check refused the family.
fn refused_mark(dir: &Path) -> Option<String> {
    let rows = |f: &str| -> io::Result<Vec<[Option<String>; 2]>> {
        let Some(p) = own(dir, f) else {
            return Ok(Vec::new());
        };
        let bytes = std::fs::read(p)?;
        let text = String::from_utf8_lossy(&bytes);
        let mut lines = text.lines();
        let head = header(lines.next().unwrap_or(""));
        Ok(lines
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
            .map(|l| {
                let r = record(&head, l);
                [COLUMN, "verdict"].map(|k| r.get(k).map(|v| (*v).to_owned()))
            })
            .collect())
    };
    let mark = own_mark(dir)?;
    let mut all = rows("relationships.tsv").ok()?;
    // A pair that disagrees is a refusal, also when the sexes cannot be read.
    all.extend(rows("sex_check.tsv").unwrap_or_default());
    let refused = refused_rows(&mark, all.iter().map(|[r, v]| (r.as_deref(), v.as_deref())));
    (refused == Some(true)).then_some(mark)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_family_is_refused_only_by_a_mismatch_of_its_own_run() {
        let d = std::env::temp_dir().join(format!("og-run-mark-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let put = |f: &str, text: &str| std::fs::write(d.join(f), text).unwrap();
        let check = |pair: &str, sex: &str, mark: &str| {
            put(
                "relationships.tsv",
                &format!("sample_a\tsample_b\tverdict\trun\nA\tB\t{pair}\t{mark}\n"),
            );
            put(
                "sex_check.tsv",
                &format!("sample\tverdict\trun\nA\t{sex}\t{mark}\n"),
            );
            refused_people(&d).is_some()
        };
        assert!(!check("mismatch", "ok", "x"), "no members.tsv");
        put(
            "members.tsv",
            "sample\tsequenced\trun\nA\tyes\tr1\nB\tyes\tr1\n",
        );
        let mark = of_members(d.join("members.tsv")).unwrap();
        assert!(!check("ok", "ok", &mark));
        assert!(check("mismatch", "ok", &mark), "a pair");
        assert!(check("ok", "mismatch", &mark), "a sex");
        assert!(!check("mismatch", "mismatch", "x"), "an earlier run");
        std::fs::remove_file(d.join("sex_check.tsv")).unwrap();
        put(
            "relationships.tsv",
            "sample_a\tsample_b\tverdict\nA\tB\tmismatch\n",
        );
        assert!(
            refused_people(&d).is_none(),
            "a table of an older version has no run"
        );
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// A successor run in the same folder names other people. Its members are
    /// not the ones the verdict of the run before was about.
    #[test]
    fn a_refusal_is_not_given_to_the_people_of_the_next_run() {
        let d = std::env::temp_dir().join(format!("og-run-mark-next-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let members = |other: &str| {
            let text = format!("sample\tsequenced\trun\nA\tyes\t{other}\n{other}\tyes\t{other}\n");
            std::fs::write(d.join("members.tsv"), text).unwrap();
        };
        members("B");
        let mark = of_members(d.join("members.tsv")).unwrap();
        std::fs::write(
            d.join("relationships.tsv"),
            format!("sample_a\tsample_b\tverdict\trun\nA\tB\tmismatch\t{mark}\n"),
        )
        .unwrap();
        let load = |d: &Path| layout::load(d).ok().map(|(people, _)| people);
        let names = |p: Option<People>| p.map(|p| p.into_keys().collect::<Vec<_>>());
        assert_eq!(
            names(refused_with(&d, load)),
            Some(vec!["A".into(), "B".into()])
        );
        let next = names(refused_with(&d, |d| {
            members("C");
            load(d)
        }));
        assert_eq!(
            next, None,
            "the next run started before the people were read"
        );
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_report_gives_back_its_mark_and_only_from_its_last_line() {
        let text = format!("# Family analysis\n\nText.\n\n{}", line("abc"));
        assert_eq!(of_report(&text), Some("abc"));
        assert_eq!(of_report(&format!("{text}More text.\n")), None);
        assert_eq!(of_report("# Family analysis\n"), None);
        assert_eq!(of_report(""), None);
        assert_eq!(screen_of_report(&text), None);
        let text = format!("# Family analysis\n\n{}{}", screen_line("d t"), line("abc"));
        assert_eq!(of_report(&text), Some("abc"));
        assert_eq!(screen_of_report(&text), Some("d t"));
        assert_eq!(screen_of_report(&screen_line("d t")), None);
    }
}
