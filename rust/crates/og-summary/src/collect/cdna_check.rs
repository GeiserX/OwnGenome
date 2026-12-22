//! Step 06's cDNA read check of one ClinVar hit, read in one place: the
//! summary's rows and the couple screen give a hit the same state and words.

use og_io::{Lines, Utf8};
use std::collections::HashMap;

/// A variant of step 06's hits: chromosome, position, ref and alt.
pub type VariantKey = (String, i128, String, String);

/// Calls `f` with every line of `path`, without its ending.
fn each_line(path: &str, mut f: impl FnMut(&str)) -> std::io::Result<()> {
    let mut lines = Lines::new(og_io::open(path)?, Utf8::Replace);
    let mut line = String::new();
    while lines.read_line(&mut line)? {
        f(line.strip_suffix('\n').unwrap_or(&line));
    }
    Ok(())
}

/// What step 06's cDNA read check says of one hit. Only an explicit `clear`
/// row is a checked hit: every other state but `flagged` is not checked.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Cdna {
    Clear,
    /// Not checked, and why.
    NotChecked(String),
    Flagged,
}

impl Cdna {
    /// The word of the couple table's `cdna_check_a` and `cdna_check_b`.
    pub fn code(&self) -> &'static str {
        match self {
            Cdna::Clear => "clear",
            Cdna::NotChecked(_) => "not_checked",
            Cdna::Flagged => "flagged",
        }
    }

    /// Why the hit is not checked; `None` for a checked one.
    pub fn why(&self) -> Option<&str> {
        match self {
            Cdna::NotChecked(why) => Some(why),
            _ => None,
        }
    }

    /// The more doubtful state has the higher rank.
    pub fn rank(&self) -> u8 {
        match self {
            Cdna::Clear => 0,
            Cdna::NotChecked(_) => 1,
            Cdna::Flagged => 2,
        }
    }
}

/// Why a hit the table does not hold is not checked.
const NO_ROW: &str = "the hit is not in the read-check table";

/// `<sample>_clinvar_cdna_check.tsv`, step 06's cDNA read check, by hit.
pub struct CdnaCheck {
    rows: HashMap<VariantKey, Cdna>,
    /// Why a hit without a row is not checked.
    otherwise: &'static str,
}

impl CdnaCheck {
    /// No table was found.
    pub fn missing() -> CdnaCheck {
        CdnaCheck {
            rows: HashMap::new(),
            otherwise: "no read-check table: the check failed, or an older step 06 made the hits",
        }
    }

    /// Reads the table. One whose content cannot be used does not stop the
    /// screen: its hits are not checked. A path given with `--cdna` that does
    /// not exist stops it earlier, where the inputs are checked.
    pub fn read(path: &str) -> CdnaCheck {
        let mut header: Option<Vec<String>> = None;
        let mut rows: HashMap<VariantKey, Cdna> = HashMap::new();
        let read = each_line(path, |line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let Some(h) = &header else {
                header = Some(cells.iter().map(|c| (*c).to_owned()).collect());
                return;
            };
            let at = |k: &str| {
                h.iter()
                    .position(|c| c == k)
                    .and_then(|i| cells.get(i).copied())
            };
            let (Some(chrom), Some(pos), Some(r), Some(a)) = (
                at("chrom"),
                at("pos").and_then(|p| p.parse().ok()),
                at("ref"),
                at("alt"),
            ) else {
                return;
            };
            let state = match at("cdna_check") {
                Some("flagged") => Cdna::Flagged,
                _ if cells.len() != h.len() => {
                    Cdna::NotChecked("its row of the read-check table is cut short".to_owned())
                }
                Some("clear") => Cdna::Clear,
                Some("not_checked") => Cdna::NotChecked(not_checked_why(at("cdna_note"))),
                _ => Cdna::NotChecked("the read-check table gives an unknown result".to_owned()),
            };
            // Two rows of one hit: the more doubtful one counts.
            let key = (chrom.to_owned(), pos, r.to_owned(), a.to_owned());
            if rows.get(&key).is_none_or(|old| old.rank() < state.rank()) {
                rows.insert(key, state);
            }
        });
        let usable = |h: &[String]| {
            ["chrom", "pos", "ref", "alt", "cdna_check"]
                .iter()
                .all(|c| h.iter().any(|x| x == c))
        };
        let otherwise = match (read, header) {
            (Err(_), _) => {
                rows.retain(|_, c| *c == Cdna::Flagged);
                "the read-check table cannot be read"
            }
            (Ok(()), None) => "the read-check table is empty",
            (Ok(()), Some(h)) if usable(&h) => NO_ROW,
            (Ok(()), Some(_)) => "the read-check table has no usable header",
        };
        CdnaCheck { rows, otherwise }
    }

    /// Why no hit is checked, when the table cannot be used at all.
    pub fn unread(&self) -> Option<&'static str> {
        (self.otherwise != NO_ROW).then_some(self.otherwise)
    }

    /// The state of one hit.
    pub fn of(&self, key: &VariantKey) -> Cdna {
        self.rows
            .get(key)
            .cloned()
            .unwrap_or_else(|| Cdna::NotChecked(self.otherwise.to_owned()))
    }
}

/// Why step 06 did not check a hit, from the table's `cdna_note`.
/// `scripts/06-clinvar-screen.sh` and the Nextflow process word a missing
/// BAM or exon BED each in their own way; the couple report words it once.
fn not_checked_why(note: Option<&str>) -> String {
    match note.unwrap_or("").trim() {
        "" | "." => "the read-check table gives no reason".to_owned(),
        n if n.starts_with("no BAM") => "no BAM".to_owned(),
        n if n.starts_with("no GENCODE exons") => "no exon BED".to_owned(),
        n => n.to_owned(),
    }
}
