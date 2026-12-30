//! Which run of the family step a file belongs to.
//!
//! The mark of a run is the SHA-256 of the `members.tsv` its pedigree
//! became. `og family prepare --run ID` puts the run's own id in that file,
//! so two runs with the same people have different marks. The relationship
//! check writes the mark into its two tables (column `run`), and the two
//! reports carry it as their last line. A reader takes a verdict only when
//! its mark is the mark of the `members.tsv` beside it ([`crate::gate`]).
//!
//! One run can write its family report more than once. The report is the
//! last file it writes, and the line above its mark holds the SHA-256 of the
//! `de_novo.tsv` and of the `trio_sites.tsv` it wrote ([`screen`]). A reader
//! uses the count of sites only when both files are still those.

use std::io;
use std::path::Path;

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

/// [`of_members`] of a file that is read already.
pub fn of_bytes(members: &[u8]) -> String {
    og_io::sha256(members)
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

#[cfg(test)]
mod tests {
    use super::*;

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
