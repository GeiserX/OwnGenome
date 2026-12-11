//! Step 35's copy-number intervals from read depth: ClinGen's recurrent CNV
//! regions, carrier deletion alleles and the AZF regions. One summary line,
//! then the rows with a deletion or a duplication.

use pycompat::json::Value;

use crate::model::{Cell, Inline, Layout, Line, Malformed, Table, get, need, py, truthy};

/// The label of the summary line.
pub const LABEL: &str =
    "Copy-number intervals (ClinGen recurrent regions, carrier deletions, AZF; from depth)";

const PATH: &str = "sections.parascopy.data.cn_intervals";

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

/// The larger rows og cn did not report because a smaller row inside them
/// holds the change.
fn nested(iv: Option<&Value>) -> Result<&[Value], Malformed> {
    let Some(iv) = iv.filter(|v| truthy(v)) else {
        return Ok(&[]);
    };
    match or_empty(iv, "nested")? {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed(format!("{PATH}.nested is not a list"))),
    }
}

/// Why a nested row is not called, in words.
fn nested_why(r: &Value) -> Result<String, Malformed> {
    let f = |k: &str| need(r, k, "a nested interval row").and_then(py);
    let inner = f("inner")?;
    let why = f("why")?;
    Ok(match why.as_str() {
        "not_separable_from" => format!(
            "not called: it has almost no target outside {inner}, which holds the change, \
             so depth cannot tell the two apart"
        ),
        "explained_by" => format!(
            "not called: the change in its depth is that of {inner}, a smaller region inside it, \
             and the rest of it reads no change"
        ),
        // outside_<why>: the rest of it was read, but could not say.
        _ => {
            let rest = match why.strip_prefix("outside_").unwrap_or(&why) {
                "between_counts" => "falls between two copy numbers".to_owned(),
                "other_change" => "reads a change the other way".to_owned(),
                "not_measured" => {
                    "was not measured (an older bedcov table; run step 35 again)".to_owned()
                }
                other => format!("could not be assessed ({})", other.replace('_', " ")),
            };
            format!(
                "not called: {inner}, a smaller region inside it, has the same change, and the \
                 rest of it {rest}, so whether the larger region changed too is not known"
            )
        }
    })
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
        format!(
            "no deletion or duplication among the {} called rows",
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
        out.push(format!(
            "  {}: {} ({}, {}), {} of {} copies{}",
            capitalize(&f("change")?),
            f("name")?,
            f("locus")?,
            place(r)?,
            f("copies")?,
            f("expected")?,
            score.map_or_else(String::new, |s| format!("; {s}"))
        ));
    }
    if scored {
        out.push(format!("  {}", clingen_note()));
    }
    for r in nested(iv)? {
        let f = |k: &str| need(r, k, "a nested interval row").and_then(py);
        out.push(format!(
            "  {} ({}, {}): {}",
            f("name")?,
            f("locus")?,
            place(r)?,
            nested_why(r)?
        ));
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
                Cell::Text(score.map_or_else(|| change.clone(), |s| format!("{change}; {s}"))),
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
    let rows = nested(iv)?;
    if !rows.is_empty() {
        let mut cells = Vec::new();
        for r in rows {
            let f = |k: &str| need(r, k, "a nested interval row").and_then(py);
            cells.push(vec![
                Cell::Text(f("name")?),
                Cell::Text(f("locus")?),
                Cell::Text(place(r)?),
                Cell::Text(nested_why(r)?),
            ]);
        }
        out.push(Line::Table(Table {
            head: ["Larger region", "Row", "Place", "Why"]
                .map(str::to_owned)
                .to_vec(),
            rows: cells,
            layout: Layout::OneLine,
            ..Table::default()
        }));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Line;
    use pycompat::json::loads;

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

    #[test]
    fn a_larger_row_explained_by_a_smaller_one_says_why_it_is_not_called() {
        let iv = loads(
            r#"{"rows": 2, "by_status": {"called": 1, "not assessed": 1},
                "changes": [{"locus": "D-F", "name": "D-F region", "chrom": "chr22", "start": "99",
                             "end": "200", "copies": "1", "expected": "2", "change": "deletion"}],
                "nested": [{"locus": "D-G", "name": "D-G region (includes SMARCB1)", "chrom": "chr22",
                            "start": "99", "end": "300", "why": "explained_by", "inner": "D-F"}]}"#,
        )
        .unwrap();
        let text = lines(Some(&iv)).unwrap();
        assert_eq!(
            text[1],
            "  Deletion: D-F region (D-F, chr22:100-200), 1 of 2 copies"
        );
        assert_eq!(
            text[2],
            "  D-G region (includes SMARCB1) (D-G, chr22:100-300): not called: the change in its \
             depth is that of D-F, a smaller region inside it, and the rest of it reads no change"
        );
        assert!(
            !text.iter().any(|l| l.starts_with("  Deletion: D-G")),
            "{text:?}"
        );
        let page = html(Some(&iv)).unwrap();
        let tables: Vec<_> = page
            .iter()
            .filter_map(|l| match l {
                Line::Table(t) => Some(t),
                _ => None,
            })
            .collect();
        assert_eq!(tables.len(), 2);
        assert_eq!(tables[1].head[0], "Larger region");
    }

    #[test]
    fn a_larger_row_the_rest_of_which_could_not_say_names_that_reason() {
        let iv = loads(
            r#"{"rows": 2, "by_status": {"called": 1, "not assessed": 1},
                "changes": [{"locus": "D-F", "name": "D-F region", "chrom": "chr22", "start": "99",
                             "end": "200", "copies": "1", "expected": "2", "change": "deletion"}],
                "nested": [{"locus": "D-G", "name": "D-G region (includes SMARCB1)", "chrom": "chr22",
                            "start": "99", "end": "300", "why": "outside_between_counts", "inner": "D-F"},
                           {"locus": "D-H", "name": "D-H region", "chrom": "chr22",
                            "start": "99", "end": "400", "why": "outside_not_measured", "inner": "D-F"}]}"#,
        )
        .unwrap();
        let text = lines(Some(&iv)).unwrap();
        let between = "  D-G region (includes SMARCB1) (D-G, chr22:100-300): not called: D-F, a smaller \
             region inside it, has the same change, and the rest of it falls between two copy \
             numbers, so whether the larger region changed too is not known";
        assert_eq!(text[2], between);
        assert!(
            text[3].contains(
                "the rest of it was not measured (an older bedcov table; run step 35 again)"
            ),
            "{text:?}"
        );
        assert!(
            !text.iter().any(|l| l.contains("reads no change")),
            "{text:?}"
        );
        let page = html(Some(&iv)).unwrap();
        let why: Vec<String> = page
            .iter()
            .filter_map(|l| match l {
                Line::Table(t) if t.head[0] == "Larger region" => Some(
                    t.rows
                        .iter()
                        .map(|r| format!("{:?}", r[3]))
                        .collect::<Vec<_>>(),
                ),
                _ => None,
            })
            .flatten()
            .collect();
        assert_eq!(why.len(), 2);
        assert!(why[0].contains("falls between two copy numbers"), "{why:?}");
        assert!(why[1].contains("was not measured"), "{why:?}");
    }
}
