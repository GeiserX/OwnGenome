//! Step 35's copy-number intervals from read depth: ClinGen's recurrent CNV
//! regions, carrier deletion alleles and the AZF regions. One summary line,
//! then the rows with a deletion or a duplication.

use pycompat::json::Value;

use crate::model::{Cell, Inline, Layout, Line, Malformed, Table, get, need, py, truthy};

/// The label of the summary line.
pub const LABEL: &str =
    "Copy-number intervals (ClinGen recurrent regions, carrier deletions, AZF; from depth)";

const PATH: &str = "sections.parascopy.data.cn_intervals";

/// What a pooled-depth negative cannot exclude.
const POOLED: &str = "a change that covers only part of a region, such as a terminal 1p36 deletion of 2 to 2.5 Mb, can be missed";

/// `(iv.get(key) or default)` for a dict or a list.
fn or_empty<'a>(iv: &'a Value, key: &str) -> Result<Option<&'a Value>, Malformed> {
    Ok(get(iv, key, PATH)?.filter(|v| truthy(v)))
}

/// The rows with a change.
fn changes(iv: Option<&Value>) -> Result<&[Value], Malformed> {
    let Some(iv) = iv.filter(|v| truthy(v)) else {
        return Ok(&[]);
    };
    match or_empty(iv, "changes")? {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed(format!("{PATH}.changes is not a list"))),
    }
}

/// The interval table in one line: rows by status and how many changed.
pub fn summary(iv: Option<&Value>) -> Result<String, Malformed> {
    let Some(iv) = iv.filter(|v| !matches!(v, Value::Null)) else {
        return Ok(format!(
            "{LABEL}: not assessed (step 35's <id>_cn_intervals.tsv is not in this run's output)"
        ));
    };
    let by = or_empty(iv, "by_status")?;
    let mut counts: Vec<(String, String)> = Vec::new();
    if let Some(by) = by {
        let Value::Object(o) = by else {
            return Err(Malformed(format!("{PATH}.by_status is not an object")));
        };
        for (k, n) in o {
            counts.push((k.clone(), py(n)?));
        }
    }
    counts.sort();
    let mut counts: String = counts
        .iter()
        .map(|(k, n)| format!("{n} {k}"))
        .collect::<Vec<_>>()
        .join(", ");
    if counts.is_empty() {
        counts = "no row".to_owned();
    }
    let n = changes(Some(iv))?.len();
    let called = match by {
        Some(by) => get(by, "called", PATH)?,
        None => None,
    };
    let end = if n > 0 {
        format!("{n} with a deletion or a duplication")
    } else if let Some(k) = called.filter(|k| truthy(k)) {
        // Each row pools the depth of all its targets, so a change over part
        // of a row is diluted and can round to the usual count.
        format!(
            "no region-wide copy-number change detected at the screened targets of the {} called rows (pooled depth: {POOLED})",
            py(k)?
        )
    } else {
        "none called".to_owned()
    };
    let rows = get(iv, "rows", PATH)?.map_or(Ok("0".to_owned()), py)?;
    Ok(format!("{LABEL}: {rows} rows ({counts}); {end}"))
}

/// ClinGen's dosage scores of the catalog's ClinGen rows, from its region
/// curation list of [`CLINGEN_LIST_DATE`].
const CLINGEN_DOSAGE: &str = include_str!("../../../../../assets/clingen_region_dosage.tsv");
const CLINGEN_LIST_DATE: &str = "2026-12-07";

/// ClinGen's words for a dosage score.
fn score_words(score: &str) -> Option<&'static str> {
    Some(match score {
        "0" => "no evidence",
        "1" => "little evidence",
        "2" => "some evidence",
        "3" => "sufficient evidence",
        "30" => "gene associated with an autosomal recessive condition",
        "40" => "dosage sensitivity unlikely",
        _ => return None,
    })
}

/// ClinGen's score for a row's change, in the change's direction
/// (haploinsufficiency for a deletion, triplosensitivity for a
/// duplication), when the row is one of its curated regions.
pub fn clingen(locus: &str, change: &str) -> Option<String> {
    let c: Vec<&str> = CLINGEN_DOSAGE
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|c| c.len() >= 5 && c[0] == locus)?;
    let (kind, score) = match change {
        "deletion" => ("haploinsufficiency", c[2]),
        "duplication" => ("triplosensitivity", c[3]),
        _ => return None,
    };
    let words = score_words(score)?;
    Some(format!(
        "ClinGen {}: {kind} score {score}, {words} (evaluated {})",
        c[1], c[4]
    ))
}

/// Said once under rows that carry a ClinGen score.
fn clingen_note() -> String {
    format!(
        "ClinGen's scores (its region curation list of {CLINGEN_LIST_DATE}) are for its curated regions. Read depth gives a copy estimate over the catalog's interval, not the breakpoints, so a change may not match the curated region."
    )
}

/// What a DAZ count under four means: the AZFc row adds up the four DAZ
/// copies, so a complete AZFc deletion leaves none and the partial gr/gr
/// and b2/b3 deletions leave two (Krausz 2024, PMID 37674303).
pub fn azfc_reading(locus: &str, change: &str, copies: &str) -> Option<&'static str> {
    if locus != "AZFc_DAZ" || change != "deletion" {
        return None;
    }
    Some(if copies == "0" {
        "no DAZ copy: the pattern of a complete AZFc deletion, a known cause of azoospermia or severe oligozoospermia; read depth does not give the breakpoints; unconfirmed"
    } else {
        "a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3), which read depth cannot tell apart; such a partial deletion is a modest risk factor whose effect differs between populations and Y lineages, not a cause of infertility by itself, and DAZ copy number also varies between Y lineages"
    })
}

/// `chrom:start-end` (1-based) of an interval row of the table (BED).
pub fn place(r: &Value) -> Result<String, Malformed> {
    let at = |k: &str| get(r, k, "an interval row");
    let dot = |k: &str| at(k).and_then(|v| v.map_or(Ok(".".to_owned()), py));
    let b = dot("start")?;
    let start = if pycompat::text::isdigit(&b) {
        let n = pycompat::num::parse_int(&b)
            .map_err(|_| Malformed(format!("an interval row's start {b} is not a number")))?;
        (n + 1).to_string()
    } else {
        b
    };
    Ok(format!("{}:{start}-{}", dot("chrom")?, dot("end")?))
}

/// `str.capitalize()`: the first character upper case, the rest lower.
fn capitalize(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        Some(first) => {
            first.to_uppercase().collect::<String>() + &pycompat::text::lower(c.as_str())
        }
        None => String::new(),
    }
}

/// The text report's lines: the summary, then one line per row with a
/// change.
pub fn lines(iv: Option<&Value>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![summary(iv)?];
    let mut scored = false;
    for r in changes(iv)? {
        let f = |k: &str| need(r, k, "an interval row").and_then(py);
        let score = clingen(&f("locus")?, &f("change")?);
        scored |= score.is_some();
        let azfc = azfc_reading(&f("locus")?, &f("change")?, &f("copies")?);
        out.push(format!(
            "  {}: {} ({}, {}), {} of {} copies{}{}",
            capitalize(&f("change")?),
            f("name")?,
            f("locus")?,
            place(r)?,
            f("copies")?,
            f("expected")?,
            azfc.map_or_else(String::new, |a| format!("; {a}")),
            score.map_or_else(String::new, |s| format!("; {s}"))
        ));
    }
    if scored {
        out.push(format!("  {}", clingen_note()));
    }
    Ok(out)
}

/// The HTML card's lines: the summary as a stat, then a table of the rows
/// with a change.
pub fn html(iv: Option<&Value>) -> Result<Vec<Line>, Malformed> {
    let s = summary(iv)?;
    let (label, value) = s.split_once(": ").unwrap_or((&s, ""));
    let mut out = vec![Line::Stat(label.to_owned(), Inline::Text(value.to_owned()))];
    let rows = changes(iv)?;
    if !rows.is_empty() {
        let mut cells = Vec::new();
        let mut scored = false;
        for r in rows {
            let f = |k: &str| need(r, k, "an interval row").and_then(py);
            let change = f("change")?;
            let score = clingen(&f("locus")?, &change);
            scored |= score.is_some();
            cells.push(vec![
                Cell::Text(f("name")?),
                Cell::Text(f("locus")?),
                Cell::Text(place(r)?),
                Cell::Text(format!("{} of {}", f("copies")?, f("expected")?)),
                Cell::Text({
                    let mut text = change.clone();
                    if let Some(a) = azfc_reading(&f("locus")?, &change, &f("copies")?) {
                        text = format!("{text}; {a}");
                    }
                    if let Some(s) = score {
                        text = format!("{text}; {s}");
                    }
                    text
                }),
            ]);
        }
        out.push(Line::Table(Table {
            head: ["Region", "Row", "Place", "Copies", "Change"]
                .map(str::to_owned)
                .to_vec(),
            rows: cells,
            layout: Layout::OneLine,
            ..Table::default()
        }));
        if scored {
            out.push(Line::Note(clingen_note()));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every scored row is an interval row of the catalog, with scores
    /// ClinGen's scale has, and is one of ClinGen's rows.
    #[test]
    fn clingen_scores_are_catalog_rows_with_known_scores() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin/cn_loci.tsv");
        let catalog = std::fs::read_to_string(path).expect("bin/cn_loci.tsv");
        let rows: Vec<Vec<&str>> = CLINGEN_DOSAGE
            .lines()
            .filter(|l| !l.starts_with('#'))
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        assert!(rows.len() >= 60, "{}", rows.len());
        for c in &rows {
            assert_eq!(c.len(), 6, "{c:?}");
            let line = catalog
                .lines()
                .find(|l| l.starts_with(&format!("{}\tinterval\t", c[0])))
                .unwrap_or_else(|| panic!("{} is no interval row", c[0]));
            assert!(
                line.contains("recurrent") || line.contains("ClinGen ISCA-"),
                "{} is not a ClinGen row",
                c[0]
            );
            assert!(c[1].starts_with("ISCA-"), "{c:?}");
            assert!(
                score_words(c[2]).is_some() && score_words(c[3]).is_some(),
                "{c:?}"
            );
            assert!(matches!(c[5], "coordinates" | "name"), "{c:?}");
        }
        assert!(clingen("HBB_619bp_del", "deletion").is_none());
        assert!(clingen("15q11.2_BP1-BP2", "no change").is_none());
    }
}
