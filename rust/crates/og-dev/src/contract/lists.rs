//! The two name lists of the code that several dev verbs compare with a
//! table: `def known_tools = [ ... ]` in `main.nf` (the `--tools` names) and
//! `SWITCHES=( ... )` in `scripts/run-all.sh` (the switches a rerun keeps).
//!
//! One reader for each, so `og dev contract --static`, `og dev steps-check`
//! and `og dev everything-check` cannot read the same file into different
//! lists. Each verb still decides what a missing list, an empty list or a
//! short list means for it, and words its own error.

use std::collections::BTreeSet;
use std::sync::LazyLock;

use regex::Regex;

/// Why a list could not be read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Missing {
    /// The opening `def known_tools = [` or `SWITCHES=(` is not there.
    Start,
    /// It is there, but the closing `]` or `)` is not.
    End,
}

const TOOLS_START: &str = "def known_tools = [";

static SWITCHES_START: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?m)^[ \t]*SWITCHES=\(").expect("a valid pattern"));

/// Every single-quoted name between `def known_tools = [` and the first `]`
/// after it. Outside a name, a `//` or `/* */` comment is skipped, so an
/// apostrophe in it does not open a name. Every name is kept, whatever its
/// characters, so a name a check does not expect is reported rather than
/// dropped. A quote that is never closed keeps the text after it as a name
/// too, so a typo there is reported, not lost.
pub fn known_tools(main_nf: &str) -> Result<BTreeSet<String>, Missing> {
    let start = main_nf.find(TOOLS_START).ok_or(Missing::Start)?;
    let rest = &main_nf[start + TOOLS_START.len()..];
    let end = rest.find(']').ok_or(Missing::End)?;
    let mut list = &rest[..end];
    let mut names = BTreeSet::new();
    loop {
        if let Some(after) = list.strip_prefix("//") {
            list = after.find('\n').map_or("", |i| &after[i..]);
        } else if let Some(after) = list.strip_prefix("/*") {
            list = after.find("*/").map_or("", |i| &after[i + 2..]);
        } else if let Some(after) = list.strip_prefix('\'') {
            let close = after.find('\'').unwrap_or(after.len());
            names.insert(after[..close].to_owned());
            list = after.get(close + 1..).unwrap_or("");
        } else if let Some(c) = list.chars().next() {
            list = &list[c.len_utf8()..];
        } else {
            return Ok(names);
        }
    }
}

/// The words between `SWITCHES=(` at the start of a line (after blanks,
/// as Bash allows) and the first `)` after it. A commented-out assignment
/// is not the list.
pub fn switches(run_all: &str) -> Result<BTreeSet<String>, Missing> {
    let start = SWITCHES_START.find(run_all).ok_or(Missing::Start)?;
    let rest = &run_all[start.end()..];
    let end = rest.find(')').ok_or(Missing::End)?;
    Ok(rest[..end].split_whitespace().map(str::to_owned).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(words: &[&str]) -> BTreeSet<String> {
        words.iter().map(|w| (*w).to_owned()).collect()
    }

    #[test]
    fn known_tools_reads_every_quoted_name() {
        let nf = "x\n    def known_tools = [\n        'vep', 'roh',\n        'New-Tool',\n    ]\n'after'";
        assert_eq!(known_tools(nf), Ok(set(&["vep", "roh", "New-Tool"])));
        assert_eq!(known_tools("def known_tools = []"), Ok(set(&[])));
        assert_eq!(known_tools("def tools = ['vep']"), Err(Missing::Start));
        assert_eq!(known_tools("def known_tools = ['vep'"), Err(Missing::End));
        let typo = "def known_tools = [\n    'vep',\n    'typo\n]";
        assert_eq!(known_tools(typo), Ok(set(&["vep", "typo\n"])));
    }

    /// An apostrophe in a Groovy comment is not a quote: the names after
    /// `// Don't ...` or `/* it's */` are still read, and a name keeps any
    /// slashes it holds.
    #[test]
    fn known_tools_skips_comments() {
        let nf = "def known_tools = [\n    // Don't remove this tool\n    'pharmcat', 'vep', /* it's */ 'roh',\n    'a//b', 'c/*d',\n]";
        assert_eq!(
            known_tools(nf),
            Ok(set(&["pharmcat", "vep", "roh", "a//b", "c/*d"]))
        );
        let typo = "def known_tools = [\n    // Don't\n    'typo\n]";
        assert_eq!(known_tools(typo), Ok(set(&["typo\n"])));
    }

    #[test]
    fn switches_reads_the_words_of_the_assignment() {
        let sh =
            "# SWITCHES=(COMMENT)\nSWITCHES=(A B\n  C)\nfor v in \"${SWITCHES[@]}\"; do :; done\n";
        assert_eq!(switches(sh), Ok(set(&["A", "B", "C"])));
        assert_eq!(switches("SWITCHES=()\n"), Ok(set(&[])));
        assert_eq!(switches("  SWITCHES=(A)\n"), Ok(set(&["A"])));
        assert_eq!(switches("# SWITCHES=(A)\n"), Err(Missing::Start));
        assert_eq!(switches("SWITCHES=(A B\n"), Err(Missing::End));
    }

    #[test]
    fn the_repository_lists_read() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let nf = std::fs::read_to_string(root.join("main.nf")).unwrap();
        let sh = std::fs::read_to_string(root.join("scripts/run-all.sh")).unwrap();
        assert!(known_tools(&nf).unwrap().contains("pharmcat"));
        assert!(switches(&sh).unwrap().contains("SKIP_TRIM"));
    }
}
