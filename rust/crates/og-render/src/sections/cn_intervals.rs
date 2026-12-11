//! Step 35's copy-number intervals from read depth: ClinGen's recurrent CNV
//! regions, carrier deletion alleles and the AZF regions. One summary line,
//! then the rows with a deletion or a duplication.
//!
//! The carrier deletion alleles stay with step 35 in the Carrier chapter. A
//! change of a ClinGen region or an AZF region may concern the person's own
//! health, so those rows are shown in the Clinical chapter, under Structural
//! variants, each with its reading; the Carrier chapter only points there.
//! A reading claims a health effect only where the locus and the direction
//! have curated evidence: an AZF loss (a Y-chromosome microdeletion; Krausz
//! 2024, PMID 37674303), a 1p36 loss (ClinGen ISCA-37434, haploinsufficiency
//! score 3) and an Xq28 MECP2 gain (ISCA-46304, triplosensitivity score 3).
//! ClinGen scores a region's loss and gain separately (Riggs 2020, PMID
//! 31690835) and the recurrent-region BED holds no score, so every other
//! change is a depth observation with a neutral reading. Every reading says
//! the call is from depth with unknown breakpoints and needs a clinical test.

use pycompat::json::Value;

use crate::html;
use crate::model::{
    Card, Cell, Inline, Layout, Line, Malformed, Summary, Table, get, need, py, truthy,
};

/// The carrier deletion alleles of `bin/cn_loci.tsv` (the rows the couple
/// screen reads): a change of one is a carrier result.
pub const CARRIER_ALLELES: [&str; 5] = [
    "GJB6_D13S1830",
    "CFTR_dele2_3",
    "HBB_exon3_del",
    "HBB_619bp_del",
    "HBD_HBB_Sicilian_del",
];

/// The title of the Clinical chapter's block.
pub const HEALTH_TITLE: &str = "Recurrent copy-number regions (step 35, from depth)";

/// A loss of an AZF region: a Y-chromosome microdeletion.
pub const AZF_LOSS_READING: &str = "a loss in an AZF region (a Y-chromosome microdeletion) can affect \
     sperm production; read from depth with unknown breakpoints: confirm with a clinical Y-chromosome \
     microdeletion test and see a clinical geneticist";

/// A gain of an AZF region: no curated reading.
pub const AZF_GAIN_READING: &str = "a depth observation: a gain in an AZF region is not an AZF \
     microdeletion, and no curated reading applies to it; read from depth with unknown breakpoints: \
     a clinical test tells whether it is there";

/// A 1p36 loss or an Xq28 MECP2 gain: ClinGen curates that direction as a
/// cause of disease.
pub const CURATED_READING: &str = "ClinGen curates this change of this region as a cause of disease \
     (dosage score 3); read from depth with unknown breakpoints: confirm with a clinical test \
     (chromosomal microarray or MLPA) and see a clinical geneticist";

/// Any other change of a ClinGen region: no curation in this report.
pub const DEPTH_READING: &str = "a depth observation, not a classified finding: ClinGen scores a \
     region's loss and gain separately, and this report holds no score for this change; read from \
     depth with unknown breakpoints: a clinical test (chromosomal microarray or MLPA) tells whether \
     it is there, and a clinical geneticist what it means";

/// Said under step 35's rows with a change: they come from depth alone.
pub const DEPTH_NOTE: &str = "Each change is read from depth alone, with unknown breakpoints: a \
     clinical test (chromosomal microarray or MLPA; for an AZF loss a Y-chromosome microdeletion \
     test) is needed to confirm it";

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

/// Whether a changed row is a carrier allele, not about the person's own
/// health.
fn is_carrier(r: &Value) -> Result<bool, Malformed> {
    let locus = need(r, "locus", "an interval row").and_then(py)?;
    Ok(CARRIER_ALLELES.contains(&locus.as_str()))
}

/// The changed rows that are about the person's own health.
fn health_rows(iv: Option<&Value>) -> Result<Vec<&Value>, Malformed> {
    let mut out = Vec::new();
    for r in changes(iv)? {
        if !is_carrier(r)? {
            out.push(r);
        }
    }
    Ok(out)
}

/// The reading of a row that is not a carrier allele, by its locus and the
/// direction of its change.
pub fn reading(r: &Value) -> Result<&'static str, Malformed> {
    let f = |k: &str| need(r, k, "an interval row").and_then(py);
    let (locus, change) = (f("locus")?, f("change")?);
    let loss = change == "deletion";
    // The AZF rows: AZFa, AZFb and AZFc_DAZ.
    let azf = locus.starts_with("AZF");
    Ok(match locus.as_str() {
        _ if azf && loss => AZF_LOSS_READING,
        _ if azf => AZF_GAIN_READING,
        "1p36_terminal" if loss => CURATED_READING,
        "Xq28_MECP2" if change == "duplication" => CURATED_READING,
        _ => DEPTH_READING,
    })
}

/// The line in the Carrier chapter that points to the rows the Clinical
/// chapter shows.
fn pointer(n: usize) -> String {
    format!(
        "{n} with a change of a ClinGen recurrent region or an AZF region: see Clinical, Structural variants, {HEALTH_TITLE}"
    )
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

/// One changed row as the text report prints it.
fn row_line(r: &Value) -> Result<String, Malformed> {
    let f = |k: &str| need(r, k, "an interval row").and_then(py);
    Ok(format!(
        "  {}: {} ({}, {}), {} of {} copies",
        capitalize(&f("change")?),
        f("name")?,
        f("locus")?,
        place(r)?,
        f("copies")?,
        f("expected")?
    ))
}

/// The text report's lines in the Carrier chapter: the summary, then one
/// line per carrier allele with a change, then a pointer to the rows the
/// Clinical chapter shows.
pub fn lines(iv: Option<&Value>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![summary(iv)?];
    for r in changes(iv)? {
        if is_carrier(r)? {
            out.push(row_line(r)?);
        }
    }
    let n = health_rows(iv)?.len();
    if n > 0 {
        out.push(format!("  {}", pointer(n)));
    }
    if !changes(iv)?.is_empty() {
        out.push(format!("  {DEPTH_NOTE}"));
    }
    Ok(out)
}

/// The live site's lines: it has no Clinical chapter, so the summary, then
/// every row with a change, each one that is not a carrier allele with its
/// reading, then [`DEPTH_NOTE`].
pub fn live_lines(iv: Option<&Value>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![summary(iv)?];
    for r in changes(iv)? {
        out.push(row_line(r)?);
        if !is_carrier(r)? {
            out.push(format!("    Reading: {}", reading(r)?));
        }
    }
    if !changes(iv)?.is_empty() {
        out.push(format!("  {DEPTH_NOTE}"));
    }
    Ok(out)
}

/// The Clinical chapter's text block: each changed row about the person's
/// own health, with its reading; nothing when there is none.
pub fn health_text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let d = s.section("parascopy");
    if !d.state.ran() {
        return Ok(Vec::new());
    }
    let rows = health_rows(d.get("cn_intervals")?)?;
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let mut w = vec![format!("## {HEALTH_TITLE}"), "---".to_owned()];
    for r in rows {
        w.push(row_line(r)?);
        w.push(format!("    Reading: {}", reading(r)?));
    }
    w.push(String::new());
    Ok(w)
}

/// The Clinical chapter's card: a table of the changed rows about the
/// person's own health, with their readings; none when there is none.
pub fn health_html(s: &Summary) -> Result<Vec<Card>, Malformed> {
    let d = s.section("parascopy");
    if !d.state.ran() {
        return Ok(Vec::new());
    }
    let rows = health_rows(d.get("cn_intervals")?)?;
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let mut cells = Vec::new();
    for r in rows {
        let f = |k: &str| need(r, k, "an interval row").and_then(py);
        cells.push(vec![
            Cell::Text(f("name")?),
            Cell::Text(f("locus")?),
            Cell::Text(place(r)?),
            Cell::Text(format!("{} of {}", f("copies")?, f("expected")?)),
            Cell::Text(f("change")?),
            Cell::Text(reading(r)?.to_owned()),
        ]);
    }
    let card = html::card(
        &d,
        Card {
            title: HEALTH_TITLE.to_owned(),
            body: vec![Line::Table(Table {
                head: ["Region", "Row", "Place", "Copies", "Change", "Reading"]
                    .map(str::to_owned)
                    .to_vec(),
                rows: cells,
                layout: Layout::OneLine,
                ..Table::default()
            })],
            ..Card::default()
        },
    )?;
    Ok(vec![card])
}

/// The HTML card's lines in the Carrier chapter: the summary as a stat, a
/// table of the carrier alleles with a change, and the pointer to the rows
/// the Clinical chapter shows.
pub fn html(iv: Option<&Value>) -> Result<Vec<Line>, Malformed> {
    let s = summary(iv)?;
    let (label, value) = s.split_once(": ").unwrap_or((&s, ""));
    let mut out = vec![Line::Stat(label.to_owned(), Inline::Text(value.to_owned()))];
    let mut rows = Vec::new();
    for r in changes(iv)? {
        if is_carrier(r)? {
            rows.push(r);
        }
    }
    if !rows.is_empty() {
        let mut cells = Vec::new();
        for r in rows {
            let f = |k: &str| need(r, k, "an interval row").and_then(py);
            cells.push(vec![
                Cell::Text(f("name")?),
                Cell::Text(f("locus")?),
                Cell::Text(place(r)?),
                Cell::Text(format!("{} of {}", f("copies")?, f("expected")?)),
                Cell::Text(f("change")?),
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
    }
    let n = health_rows(iv)?.len();
    if n > 0 {
        out.push(Line::Note(pointer(n)));
    }
    if !changes(iv)?.is_empty() {
        out.push(Line::Note(DEPTH_NOTE.to_owned()));
    }
    Ok(out)
}
