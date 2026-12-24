//! Repeat loci whose count cannot be graded, and why.
//!
//! STRchive v2.28.0 publishes its loci as an ExpansionHunter catalog. At
//! some of them the region is not a whole number of repeats, or takes in
//! DNA beside the repeat, and ExpansionHunter then counts wrong: healthy
//! genomes reach a disease threshold, or a longer allele is missed. The
//! loci of `HELD` were counted wrong in public genomes or in simulated
//! carriers, against the reads themselves (docs/09-str-expansions.md).
//!
//! The hold is a reading, so it works on what is already on the disk: the
//! collector holds the record of an installed catalog and of a finished
//! step 9b, and [`hold_saved`] holds a summary.json of an older version.

use indexmap::IndexMap;
use pycompat::json::Value;

const DOC: &str = "docs/09-str-expansions.md";
/// The data key that says the collector applied these holds.
pub const CHECKED: &str = "repeat_counts_checked";

/// A locus that is not graded.
struct Hold {
    locus: &'static str,
    chrom: &'static str,
    /// POS and END of the record in STRchive's region.
    pos: &'static str,
    end: &'static str,
    /// ExpansionHunter's bundled catalog has the locus on a sound region.
    bundled: bool,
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
}

const TOO_WIDE: &str = why!(
    "The region that the repeat catalog gives is one or two bases too long, so the program counts one or two too many."
);
const OTHER_DNA: &str = why!(
    "The region that the repeat catalog gives also holds DNA that is not part of the repeat, so the program counts far too many."
);
const MISSES_LONGER: &str = why!(
    "The region that the repeat catalog gives does not start and end with the repeat, so the longer of the two copies can be missed."
);
const UNSTABLE: &str = why!(
    "Two different repeats lie side by side here, and the count can come out far too high or too low."
);
const NOT_IN_REFERENCE: &str = why!(
    "Short reads cannot size this repeat here: the reference genome lacks most of it, and the program counts only the few bases that are left."
);

const fn hold(
    locus: &'static str,
    chrom: &'static str,
    pos: &'static str,
    end: &'static str,
    bundled: bool,
    why: &'static str,
) -> Hold {
    Hold {
        locus,
        chrom,
        pos,
        end,
        bundled,
        why,
    }
}

const HELD: [Hold; 11] = [
    hold("AFF2", "chrX", "148500604", "148500753", true, OTHER_DNA),
    hold("AR", "chrX", "67545316", "67545419", true, OTHER_DNA),
    hold("COMP", "chr19", "18786034", "18786050", false, TOO_WIDE),
    hold(
        "FAM193B",
        "chr5",
        "177554489",
        "177554531",
        false,
        MISSES_LONGER,
    ),
    hold("FOXL2", "chr3", "138946019", "138946062", false, TOO_WIDE),
    hold("PABPN1", "chr14", "23321472", "23321503", true, TOO_WIDE),
    hold("PHOX2B", "chr4", "41745972", "41746032", true, TOO_WIDE),
    hold(
        "PRDM12",
        "chr9",
        "130681605",
        "130681641",
        false,
        MISSES_LONGER,
    ),
    hold("RUNX2", "chr6", "45422750", "45422801", false, UNSTABLE),
    hold(
        "XYLT1",
        "chr16",
        "17470907",
        "17470922",
        false,
        NOT_IN_REFERENCE,
    ),
    hold("ZIC2", "chr13", "99985448", "99985494", false, TOO_WIDE),
];

/// The graded loci whose STRchive region has the same fault. No genome was
/// graded wrong there, so they keep their grade, with [`COUNT_NOTE`].
const INEXACT: [&str; 30] = [
    "ABCD3",
    "AFF3",
    "ATN1",
    "ATXN1",
    "ATXN2",
    "ATXN7",
    "ATXN8OS",
    "C9ORF72",
    "CACNA1A",
    "CBL",
    "CSNK1E",
    "CSTB",
    "DMPK",
    "FGF14",
    "FMR1",
    "GIPC1",
    "GLS",
    "JPH3",
    "LRP12",
    "NAXE",
    "NOP56",
    "NOTCH2NLC",
    "NUTM2B-AS1",
    "PPP2R2B",
    "RILPL1",
    "TBP",
    "TCF4",
    "THAP11",
    "ZFHX3",
    "ZNF713",
];

/// What the reports say beside the results when a locus of `INEXACT` ran.
pub const COUNT_NOTE: &str = "At ABCD3, AFF3, ATN1, ATXN1, ATXN2, ATXN7, ATXN8OS, C9ORF72, CACNA1A, CBL, CSNK1E, CSTB, DMPK, \
    FGF14, FMR1, GIPC1, GLS, JPH3, LRP12, NAXE, NOP56, NOTCH2NLC, NUTM2B-AS1, PPP2R2B, RILPL1, TBP, TCF4, THAP11, \
    ZFHX3 and ZNF713 the count can be a little too high, and in rare cases a longer allele can be missed. At C9ORF72 it \
    is about 8 repeats too high, and at JPH3 about 3. A normal result there does not rule out an expansion. \
    \"Not sized\" at any repeat is not a normal result: the repeat can be longer than a short read. This step does not \
    find the FGF14 expansion (SCA27B): it found none of our 132 simulated carriers. That repeat needs a clinical or a \
    long-read test. With symptoms or a family history, ask for a clinical test (docs/09-str-expansions.md).";

/// Why the record of `locus` at `chrom`:`pos`-`end` is not graded: it comes
/// from STRchive's catalog, by its `Source` or by its region.
pub fn for_record(
    locus: &str,
    source: Option<&str>,
    chrom: &str,
    pos: &str,
    end: Option<&str>,
) -> Option<&'static str> {
    HELD.iter()
        .find(|h| {
            h.locus == locus
                && (source == Some("STRchive")
                    || (chrom.strip_prefix("chr").unwrap_or(chrom) == &h.chrom[3..]
                        && pos == h.pos
                        && end == Some(h.end)))
        })
        .map(|h| h.why)
}

/// Whether `why` is a reason of this module, not a locus without thresholds.
pub fn is_hold(why: &str) -> bool {
    HELD.iter().any(|h| h.why == why)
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

/// The loci are STRchive's: one of them is not in the bundled catalog.
fn strchive(data: &IndexMap<String, Value>) -> bool {
    names(data).any(|l| HELD.iter().any(|h| !h.bundled && h.locus == l))
}

/// Whether a section with these loci says that it was checked.
pub fn has_held_locus<'a>(mut loci: impl Iterator<Item = &'a str>) -> bool {
    loci.any(|l| HELD.iter().any(|h| h.locus == l))
}

/// [`COUNT_NOTE`] when the section's data has a locus it names, counted on
/// STRchive's catalog.
pub fn count_note(data: &Value) -> Option<&'static str> {
    let Value::Object(data) = data else {
        return None;
    };
    (strchive(data) && names(data).any(|l| INEXACT.contains(&l))).then_some(COUNT_NOTE)
}

/// Holds the loci in a summary.json that an older version wrote. Every
/// reader of a saved summary calls it, so nobody has to run a step again.
pub fn hold_saved(summary: &mut Value) {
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
    if data.get(CHECKED) == Some(&Value::Bool(true)) || !strchive(data) {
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
    fn the_note_names_every_inexact_locus() {
        let (last, rest) = INEXACT.split_last().unwrap();
        let list = format!("At {} and {last} the count", rest.join(", "));
        assert!(COUNT_NOTE.starts_with(&list), "{list}");
        for h in &HELD {
            assert!(!INEXACT.contains(&h.locus), "{} is held", h.locus);
        }
    }
}
