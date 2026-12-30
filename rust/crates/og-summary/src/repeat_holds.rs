//! Repeat loci whose count cannot be graded, and why.
//!
//! STRchive publishes its loci as an ExpansionHunter catalog. At some of
//! them the region is not a whole number of repeats, or takes in DNA beside
//! the repeat, and ExpansionHunter then counts wrong: healthy genomes reach
//! a disease threshold, or a longer allele is missed. `og str catalog`
//! corrects those regions ([`og_filters::repeat_regions`]), so a record is
//! held only when it was counted on the wrong one. RUNX2 and XYLT1 have no
//! correction and stay held (docs/09-str-expansions.md).
//!
//! The hold is a reading, so it works on what is already on the disk: the
//! collector holds the record of an old catalog and of a finished step 9b,
//! and [`hold_saved`] holds a summary.json of an older version.

use indexmap::IndexMap;
use og_filters::repeat_regions::{Counted, FIXES, counted};
use pycompat::json::Value;

const DOC: &str = "docs/09-str-expansions.md";
/// The data key that says the loci were counted on the corrected regions.
pub const CORRECTED: &str = "repeat_regions_corrected";
/// The data key that says the collector has decided on every record by its
/// own region, so a reader holds no locus by its name.
pub const APPLIED: &str = "repeat_holds_applied";

/// A locus that is not graded.
struct Hold {
    locus: &'static str,
    /// CHROM, POS and END of the record in STRchive's region, for a repeat
    /// that has no correction. None: held only on the wrong region.
    at: Option<[&'static str; 3]>,
    why: &'static str,
}

macro_rules! why {
    ($cause:literal) => {
        concat!(
            "The count of this repeat cannot be relied on, so it is neither shown nor graded. ",
            $cause,
            " This is not a normal result. With symptoms or a family history, ask for a clinical test of this repeat."
        )
    };
    ($cause:literal, again) => {
        concat!(
            "The count of this repeat cannot be relied on, so it is neither shown nor graded. ",
            $cause,
            " This is not a normal result. The repeat catalog is corrected now: run setup.sh --strchive-data, then steps 09 and 9b, and make the report again. With symptoms or a family history, ask for a clinical test of this repeat."
        )
    };
}

const TOO_WIDE: &str = why!(
    "The region that the old repeat catalog gives is a few bases too long, so the program counts too many.",
    again
);
const OTHER_DNA: &str = why!(
    "The region that the old repeat catalog gives also holds DNA that is not part of the repeat, so the program counts far too many.",
    again
);
const MISSES_LONGER: &str = why!(
    "The region that the old repeat catalog gives does not start and end with the repeat, so the longer of the two copies can be missed.",
    again
);
const UNSTABLE: &str = why!(
    "Two different repeats lie side by side here, and the count can come out far too high or too low."
);
const NOT_IN_REFERENCE: &str = why!(
    "Short reads cannot size this repeat here: the reference genome lacks most of it, and the program counts only the few bases that are left."
);
/// A usual count that no read supports, with an interval that reaches the
/// disease range: the row shows neither, since nothing there is a result.
pub const NOT_SIZED: &str = "Not sized from short reads: no read here shows how long this repeat is. This is not a normal result. With symptoms or a family history, ask for a clinical test of this repeat.";

const fn wrong_region(locus: &'static str, why: &'static str) -> Hold {
    Hold {
        locus,
        at: None,
        why,
    }
}

const fn always(locus: &'static str, at: [&'static str; 3], why: &'static str) -> Hold {
    Hold {
        locus,
        at: Some(at),
        why,
    }
}

const HELD: [Hold; 12] = [
    wrong_region("AFF2", OTHER_DNA),
    wrong_region("AR", OTHER_DNA),
    wrong_region("COMP", TOO_WIDE),
    wrong_region("FAM193B", MISSES_LONGER),
    wrong_region("FOXL2", TOO_WIDE),
    wrong_region("PABPN1", TOO_WIDE),
    wrong_region("PHOX2B", TOO_WIDE),
    wrong_region("PRDM12", MISSES_LONGER),
    wrong_region("ZIC2", TOO_WIDE),
    always("RUNX2", ["chr6", "45422750", "45422801"], UNSTABLE),
    always("XYLT1", ["chr16", "17470907", "17470922"], NOT_IN_REFERENCE),
    // The same repeat, which STRchive's export counts a second time.
    always(
        "XYLT1_GCC",
        ["chr16", "17470907", "17470907"],
        NOT_IN_REFERENCE,
    ),
];

/// The other loci whose STRchive region has the same fault. No genome was
/// graded wrong there, so a count on the wrong region keeps its grade, with
/// [`COUNT_NOTE`].
fn inexact(locus: &str) -> bool {
    FIXES.iter().any(|f| f.locus == locus) && !HELD.iter().any(|h| h.locus == locus)
}

/// What the reports say beside the results when such a locus was counted on
/// STRchive's own region.
pub const COUNT_NOTE: &str = "At ABCD3, AFF3, ATN1, ATXN1, ATXN2, ATXN7, ATXN8OS, C9ORF72, CACNA1A, CBL, CSNK1E, CSTB, DMPK, \
    FGF14, FMR1, GIPC1, GLS, JPH3, LRP12, NAXE, NOP56, NOTCH2NLC, NUTM2B-AS1, PPP2R2B, RILPL1, TBP, TCF4, THAP11, \
    ZFHX3 and ZNF713 the count can be a little too high, and in rare cases a longer allele can be missed. At C9ORF72 it \
    is about 8 repeats too high, and at JPH3 about 3. A normal result there does not rule out an expansion. The repeat \
    catalog is corrected now: run setup.sh --strchive-data, then steps 09 and 9b, and make the report again. With \
    symptoms or a family history, ask for a clinical test (docs/09-str-expansions.md).";

/// What they say on every catalog of STRchive, the corrected one too.
pub const SIZE_NOTE: &str = "\"Not sized\" at any repeat is not a normal result: the repeat can be longer than a short read. \
    This step does not find the FGF14 expansion (SCA27B): it found none of our simulated carriers. That repeat needs \
    a clinical or a long-read test (docs/09-str-expansions.md).";

/// A VCF record: where ExpansionHunter counted, and Stranger's `Source`.
#[derive(Debug, Clone, Copy)]
pub struct Record<'a> {
    pub locus: &'a str,
    pub source: Option<&'a str>,
    pub chrom: &'a str,
    pub pos: &'a str,
    pub end: Option<&'a str>,
    /// ExpansionHunter's `RU`, the unit that it counted.
    pub unit: Option<&'a str>,
}

impl Record<'_> {
    fn strchive(&self) -> bool {
        self.source == Some("STRchive")
    }

    /// Whether the locus has a correction and the record was not counted on
    /// it. A region of STRchive that nobody has checked counts as wrong.
    pub fn on_wrong_region(&self) -> bool {
        let at = counted(
            self.locus,
            self.chrom,
            self.pos,
            self.end.unwrap_or(""),
            self.unit.unwrap_or(""),
        );
        match at {
            Some(Counted::Wrong) => true,
            Some(Counted::Other) => self.strchive(),
            Some(Counted::Corrected) | None => false,
        }
    }

    /// Why the record is not graded.
    pub fn held(&self) -> Option<&'static str> {
        let h = HELD.iter().find(|h| h.locus == self.locus)?;
        let held = match h.at {
            None => self.on_wrong_region(),
            Some([chrom, pos, end]) => {
                self.strchive()
                    || (self.chrom.strip_prefix("chr").unwrap_or(self.chrom) == &chrom[3..]
                        && self.pos == pos
                        && self.end == Some(end))
            }
        };
        held.then_some(h.why)
    }
}

/// Whether the locus is held on every catalog of STRchive.
pub fn always_held(locus: &str) -> bool {
    HELD.iter().any(|h| h.locus == locus && h.at.is_some())
}

/// Whether `why` is a reason of this module, not a locus without thresholds.
pub fn is_hold(why: &str) -> bool {
    why == NOT_SIZED || HELD.iter().any(|h| h.why == why)
}

/// Takes the count and the grade off one locus of the section, and every
/// bound and read count that tells them. A held locus gives no finding, so
/// nothing closes its row on a page that keeps act results closed: a true
/// expansion must not stand there to be read. The step's VCF keeps the count.
/// A locus without a call stays a no call, which the reports count and name.
pub fn hold_item(item: &mut IndexMap<String, Value>, why: &str) {
    let sizing = match item.get("sizing") {
        Some(Value::Str(s)) if s == "no_call" => "no_call",
        _ => "unknown",
    };
    for k in [
        "status",
        "normal_max",
        "pathologic_min",
        "zone",
        "zone_label",
        "zone_citation",
    ] {
        item.insert(k.to_owned(), Value::Str(String::new()));
    }
    for (k, v) in [
        ("repeat_count", "."),
        ("support", "."),
        ("adsp", "."),
        ("ci", "."),
        ("sizing", sizing),
        ("allele_sizing", sizing),
    ] {
        item.insert(k.to_owned(), Value::Str(v.to_owned()));
    }
    for k in [
        "zone_note",
        "penetrance",
        "penetrance_label",
        "penetrance_citation",
        "clinical_allele_status",
    ] {
        item.shift_remove(k);
    }
    for (k, v) in [
        ("clinical_status", "not_graded"),
        ("clinical_note", why),
        ("clinical_citation", DOC),
        ("not_graded", why),
    ] {
        item.insert(k.to_owned(), Value::Str(v.to_owned()));
    }
}

fn locus_of(item: &Value) -> Option<&str> {
    match item {
        Value::Object(o) => match o.get("locus") {
            Some(Value::Str(l)) => Some(l),
            _ => None,
        },
        Value::Str(l) => Some(l),
        _ => None,
    }
}

fn names(data: &IndexMap<String, Value>) -> impl Iterator<Item = &str> {
    match data.get("loci") {
        Some(Value::Array(loci)) => loci.as_slice(),
        _ => &[],
    }
    .iter()
    .filter_map(locus_of)
}

/// The loci are STRchive's: its catalog alone has RUNX2, COMP and FOXL2.
fn strchive(data: &IndexMap<String, Value>) -> bool {
    names(data).any(from_strchive)
}

/// Whether ExpansionHunter's own catalog lacks this held or corrected locus.
pub fn from_strchive(locus: &str) -> bool {
    matches!(
        locus,
        "COMP" | "FAM193B" | "FOXL2" | "PRDM12" | "RUNX2" | "XYLT1" | "ZIC2"
    )
}

fn corrected(data: &IndexMap<String, Value>) -> bool {
    data.get(CORRECTED) == Some(&Value::Bool(true))
}

/// The notes beside the results of STRchive's catalog: [`COUNT_NOTE`] when
/// a locus it names was counted on STRchive's own region, and [`SIZE_NOTE`].
pub fn notes(data: &Value) -> Vec<&'static str> {
    let Value::Object(data) = data else {
        return Vec::new();
    };
    if !strchive(data) {
        return Vec::new();
    }
    let inexact = !corrected(data) && names(data).any(inexact);
    inexact
        .then_some(COUNT_NOTE)
        .into_iter()
        .chain([SIZE_NOTE])
        .collect()
}

/// Holds the loci in a saved summary.json, unless it says that they were
/// counted on the corrected regions. An older version saved the grades, and
/// not the regions, so there every held locus goes by its name. A summary
/// with [`APPLIED`] stays as the collector wrote it: a catalog can have the
/// corrected region at one record and the old one at another, and a held
/// record is in no list but `unsized`, when it has no call. Every reader of a
/// saved summary calls it.
pub fn hold_saved(summary: &mut Value) {
    crate::pgx_holds::hold_saved(summary);
    let Some(data) = ["sections", "expansions", "data"]
        .iter()
        .try_fold(summary, |v, k| match v {
            Value::Object(o) => o.get_mut(*k),
            _ => None,
        })
    else {
        return;
    };
    let Value::Object(data) = data else { return };
    let applied = data.get(APPLIED) == Some(&Value::Bool(true));
    if applied || corrected(data) || !strchive(data) {
        return;
    }
    let why = |l: &str| HELD.iter().find(|h| h.locus == l).map(|h| h.why);
    let mut held = Vec::new();
    if let Some(Value::Array(loci)) = data.get_mut("loci") {
        for l in loci {
            let Some((name, why)) = locus_of(l).and_then(|n| Some((n.to_owned(), why(n)?))) else {
                continue;
            };
            if let Value::Object(item) = l {
                hold_item(item, why);
                held.push((name, why));
            }
        }
    }
    for k in ["flagged", "intermediate", "unsized"] {
        if let Some(Value::Array(list)) = data.get_mut(k) {
            list.retain(|x| locus_of(x).and_then(why).is_none());
        }
    }
    if data.get("stranger") == Some(&Value::Bool(true)) {
        let list = data
            .entry("not_graded".to_owned())
            .or_insert_with(|| Value::Object(IndexMap::new()));
        if let Value::Object(list) = list {
            for (name, why) in held {
                list.insert(name, Value::Str(why.to_owned()));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_note_names_every_other_corrected_locus() {
        let mut named: Vec<&str> = FIXES
            .iter()
            .map(|f| f.locus)
            .filter(|l| inexact(l))
            .collect();
        named.sort_unstable();
        let (last, rest) = named.split_last().unwrap();
        let list = format!("At {} and {last} the count", rest.join(", "));
        assert!(COUNT_NOTE.starts_with(&list), "{list}");
    }

    #[test]
    fn a_locus_held_on_the_wrong_region_has_a_correction() {
        for h in &HELD {
            let fix = FIXES.iter().any(|f| f.locus == h.locus);
            assert_eq!(fix, h.at.is_none(), "{}", h.locus);
        }
    }
}
