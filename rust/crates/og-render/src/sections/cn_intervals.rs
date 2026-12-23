//! Step 35's copy-number intervals from read depth: ClinGen's recurrent CNV
//! regions, carrier deletion alleles and the AZF regions. One summary line,
//! then the rows with a deletion or a duplication.
//!
//! The carrier deletion alleles stay with step 35 in the Carrier chapter. A
//! change of a ClinGen region or an AZF region is about the person's own
//! health (Riggs 2020, PMID 31690835), so those rows are shown in the
//! Clinical chapter, under Structural variants, each with its reading; the
//! Carrier chapter only points there.

use pycompat::json::Value;

use crate::html;
use crate::model::{
    Card, Cell, Inline, Layout, Line, Malformed, Summary, Table, get, need, py, truthy,
};
use crate::text;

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

/// What a change of a ClinGen recurrent region means.
pub const REGION_READING: &str = "a change of this region can affect your own health; it is a depth-based \
     screen with unknown breakpoints: confirm with a clinical test (chromosomal microarray or MLPA) and \
     see a clinical geneticist";

/// What a change of an AZF region means.
pub const AZF_READING: &str = "a change of this region can affect your own fertility (sperm \
     production); it is a depth-based screen with unknown breakpoints: confirm with a clinical \
     Y-chromosome microdeletion test and see a clinical geneticist";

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

/// Whether a changed row is a carrier allele, not about the person's own
/// health.
fn is_carrier(r: &Value) -> Result<bool, Malformed> {
    let locus = need(r, "locus", "an interval row").and_then(py)?;
    Ok(CARRIER_ALLELES.contains(&locus.as_str()))
}

/// The changed rows that are about the person's own health, each read on its
/// own: a row that does not say which region it is stands as an error in its
/// place. The whole is an error only when the rows are no list.
pub fn each_health_row(iv: Option<&Value>) -> Result<Vec<Result<&Value, Malformed>>, Malformed> {
    Ok(changes(iv)?
        .iter()
        .filter_map(|r| match is_carrier(r) {
            Ok(true) => None,
            Ok(false) => Some(Ok(r)),
            Err(err) => Some(Err(err)),
        })
        .collect())
}

/// The changed rows that are about the person's own health.
pub fn health_rows(iv: Option<&Value>) -> Result<Vec<&Value>, Malformed> {
    each_health_row(iv)?.into_iter().collect()
}

/// The reading of a row about the person's own health.
pub fn reading(r: &Value) -> Result<&'static str, Malformed> {
    let locus = need(r, "locus", "an interval row").and_then(py)?;
    Ok(if locus.starts_with("AZF") {
        AZF_READING
    } else {
        REGION_READING
    })
}

/// The line in the Carrier chapter that points to the rows the Clinical
/// chapter shows.
fn pointer(n: usize) -> String {
    format!(
        "{n} with a change that concerns your own health: see Clinical, Structural variants, {HEALTH_TITLE}"
    )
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

/// One nested row as the text report and the live page print it.
fn nested_line(r: &Value) -> Result<String, Malformed> {
    let f = |k: &str| need(r, k, "a nested interval row").and_then(py);
    Ok(format!(
        "  {} ({}, {}): {}",
        f("name")?,
        f("locus")?,
        place(r)?,
        nested_why(r)?
    ))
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

/// A row's change with what is known of it: the AZFc reading, then ClinGen's
/// dosage score.
fn change_words(locus: &str, change: &str, copies: &str, score: Option<String>) -> String {
    let mut text = change.to_owned();
    if let Some(a) = azfc_reading(locus, change, copies) {
        text = format!("{text}; {a}");
    }
    if let Some(s) = score {
        text = format!("{text}; {s}");
    }
    text
}

/// One changed row as the text report prints it, plus whether it carried a
/// ClinGen dosage score.
fn row_line(r: &Value) -> Result<(String, bool), Malformed> {
    let f = |k: &str| need(r, k, "an interval row").and_then(py);
    let score = clingen(&f("locus")?, &f("change")?);
    let scored = score.is_some();
    let azfc = azfc_reading(&f("locus")?, &f("change")?, &f("copies")?);
    Ok((
        format!(
            "  {}: {} ({}, {}), {} of {} copies{}{}",
            capitalize(&f("change")?),
            f("name")?,
            f("locus")?,
            place(r)?,
            f("copies")?,
            f("expected")?,
            azfc.map_or_else(String::new, |a| format!("; {a}")),
            score.map_or_else(String::new, |s| format!("; {s}"))
        ),
        scored,
    ))
}

/// The text report's lines in the Carrier chapter: the summary, then one
/// line per carrier allele with a change, then a pointer to the rows the
/// Clinical chapter shows.
pub fn lines(iv: Option<&Value>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![summary(iv)?];
    let mut scored = false;
    for r in changes(iv)? {
        if is_carrier(r)? {
            let (line, s) = row_line(r)?;
            scored |= s;
            out.push(line);
        }
    }
    if scored {
        out.push(format!("  {}", clingen_note()));
    }
    let n = health_rows(iv)?.len();
    if n > 0 {
        out.push(format!("  {}", pointer(n)));
    }
    for r in nested(iv)? {
        out.push(nested_line(r)?);
    }
    Ok(out)
}

/// The live page's lines on step 35's card. The page has no chapter to point
/// to, so the rows about the person's own health stand here in full, each on
/// one line with its reading, where [`lines`] has the pointer. The larger
/// rows a smaller row explains follow, as in [`lines`]. A row that cannot be
/// read costs that row only: one line at the end counts them.
pub fn page_lines(iv: Option<&Value>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![summary(iv)?];
    let (mut own, mut own_scored) = (Vec::new(), false);
    let (mut scored, mut unread) = (false, 0);
    for r in changes(iv)? {
        let read = is_carrier(r).and_then(|carrier| {
            let (line, s) = row_line(r)?;
            if carrier {
                scored |= s;
                out.push(line);
            } else {
                own.push(format!("{line}. Reading: {}", reading(r)?));
                own_scored |= s;
            }
            Ok(())
        });
        unread += usize::from(read.is_err());
    }
    let note = format!("  {}", clingen_note());
    if scored {
        out.push(note.clone());
    }
    out.append(&mut own);
    if own_scored && !scored {
        out.push(note);
    }
    for r in nested(iv)? {
        match nested_line(r) {
            Ok(line) => out.push(line),
            Err(_) => unread += 1,
        }
    }
    match unread {
        0 => {}
        1 => out.push(
            "  1 changed row could not be read and is not shown here: run step 35 again".to_owned(),
        ),
        n => out.push(format!(
            "  {n} changed rows could not be read and are not shown here: run step 35 again"
        )),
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
    let Some(head) = text::head(s, "parascopy", Some(HEALTH_TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    let mut scored = false;
    for r in rows {
        let (line, s) = row_line(r)?;
        scored |= s;
        w.push(line);
        w.push(format!("    Reading: {}", reading(r)?));
    }
    if scored {
        w.push(format!("  {}", clingen_note()));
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
    let mut scored = false;
    for r in rows {
        let f = |k: &str| need(r, k, "an interval row").and_then(py);
        let change = f("change")?;
        let score = clingen(&f("locus")?, &change);
        scored |= score.is_some();
        let change_cell = change_words(&f("locus")?, &change, &f("copies")?, score);
        cells.push(vec![
            Cell::Text(f("name")?),
            Cell::Text(f("locus")?),
            Cell::Text(place(r)?),
            Cell::Text(format!("{} of {}", f("copies")?, f("expected")?)),
            Cell::Text(change_cell),
            Cell::Text(reading(r)?.to_owned()),
        ]);
    }
    let mut body = vec![Line::Table(Table {
        head: ["Region", "Row", "Place", "Copies", "Change", "Reading"]
            .map(str::to_owned)
            .to_vec(),
        rows: cells,
        layout: Layout::OneLine,
        ..Table::default()
    })];
    if scored {
        body.push(Line::Note(clingen_note()));
    }
    let card = html::card(
        &d,
        Card {
            title: HEALTH_TITLE.to_owned(),
            body,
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
            let change = f("change")?;
            let score = clingen(&f("locus")?, &change);
            let change_cell = change_words(&f("locus")?, &change, &f("copies")?, score);
            cells.push(vec![
                Cell::Text(f("name")?),
                Cell::Text(f("locus")?),
                Cell::Text(place(r)?),
                Cell::Text(format!("{} of {}", f("copies")?, f("expected")?)),
                Cell::Text(change_cell),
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
    use pycompat::json::loads;

    const REGION: &str = r#"{"name":"22q11.2 region","locus":"22q11.2_DGS_proximal_A-D","change":"deletion","copies":"1","expected":"2","chrom":"chr22","start":"18900000","end":"21500000"}"#;
    const AZF: &str = r#"{"name":"AZFa","locus":"AZFa","change":"deletion","copies":"0","expected":"1","chrom":"chrY","start":"12300000","end":"13000000"}"#;
    const CARRIER: &str = r#"{"name":"GJB6","locus":"GJB6_D13S1830","change":"deletion","copies":"1","expected":"2","chrom":"chr13","start":"20200000","end":"20500000"}"#;

    fn table(rows: &[&str]) -> Value {
        let raw = format!(
            r#"{{"rows":"3","by_status":{{"called":"3"}},"changes":[{}]}}"#,
            rows.join(",")
        );
        pycompat::json::loads(&raw).unwrap()
    }

    fn line(row: &str) -> String {
        let row = pycompat::json::loads(row).unwrap();
        row_line(&row).unwrap().0
    }

    fn with_reading(row: &str, reading: &str) -> String {
        format!("{}. Reading: {reading}", line(row))
    }

    #[test]
    fn the_live_page_shows_readable_rows_in_full() {
        let iv = table(&[REGION, CARRIER, AZF]);
        assert_eq!(
            page_lines(Some(&iv)).unwrap(),
            [
                summary(Some(&iv)).unwrap(),
                line(CARRIER),
                with_reading(REGION, REGION_READING),
                with_reading(AZF, AZF_READING),
                format!("  {}", clingen_note()),
            ]
        );
        let iv = table(&[CARRIER]);
        assert_eq!(
            page_lines(Some(&iv)).unwrap(),
            [summary(Some(&iv)).unwrap(), line(CARRIER)]
        );
    }

    /// A row that cannot be read costs that row only: the others keep their
    /// lines, and one line counts what is missing. The report's own lines stay
    /// strict.
    #[test]
    fn an_unreadable_row_costs_the_live_page_that_row_only() {
        let no_name = r#"{"locus":"22q11.2_DGS_proximal_A-D","change":"deletion","copies":"1","expected":"2"}"#;
        let no_locus = r#"{"name":"22q11.2 region","change":"deletion"}"#;
        let carrier_no_name =
            r#"{"locus":"GJB6_D13S1830","change":"deletion","copies":"1","expected":"2"}"#;
        let one = "  1 changed row could not be read and is not shown here: run step 35 again";
        let two = "  2 changed rows could not be read and are not shown here: run step 35 again";
        for (bad, want) in [
            (vec![no_name], one),
            (vec![no_locus], one),
            (vec![carrier_no_name], one),
            (vec!["7"], one),
            (vec![no_locus, carrier_no_name], two),
            (vec![no_name, "null"], two),
        ] {
            let mut rows = vec![bad[0], CARRIER, REGION];
            rows.extend(&bad[1..]);
            let iv = table(&rows);
            let got = page_lines(Some(&iv));
            assert_eq!(
                got.unwrap_or_else(|e| panic!("{rows:?}: {e:?}")),
                [
                    summary(Some(&iv)).unwrap(),
                    line(CARRIER),
                    with_reading(REGION, REGION_READING),
                    format!("  {}", clingen_note()),
                    want.to_owned(),
                ],
                "{rows:?}"
            );
        }
        assert!(lines(Some(&table(&[no_locus, CARRIER]))).is_err());
        // Rows that are no list are not a row problem.
        let iv = pycompat::json::loads(r#"{"changes":{"a":1}}"#).unwrap();
        assert!(page_lines(Some(&iv)).is_err());
    }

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
        // The D-F deletion itself is in the Clinical chapter; this section
        // points to it, then says why the larger row is not called.
        assert_eq!(text[1], format!("  {}", pointer(1)));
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
        assert_eq!(tables.len(), 1);
        assert_eq!(tables[0].head[0], "Larger region");
    }

    /// The live page prints the larger row too, and one that cannot be read
    /// costs that row only.
    #[test]
    fn the_live_page_says_why_a_larger_row_is_not_called() {
        let row = r#"{"locus": "D-G", "name": "D-G region", "chrom": "chr22", "start": "99", "end": "300", "why": "explained_by", "inner": "D-F"}"#;
        let iv = |nested: &str| {
            loads(&format!(
                r#"{{"rows": 2, "by_status": {{"called": 1}}, "changes": [{REGION}], "nested": [{nested}]}}"#
            ))
            .unwrap()
        };
        let one = page_lines(Some(&iv(row))).unwrap();
        let want = nested_line(&loads(row).unwrap()).unwrap();
        assert_eq!(one.last(), Some(&want), "{one:?}");
        let two = page_lines(Some(&iv(&format!(r#"{{"locus": "D-H"}}, {row}"#)))).unwrap();
        assert!(two.contains(&want), "{two:?}");
        assert!(
            two.last()
                .unwrap()
                .contains("1 changed row could not be read"),
            "{two:?}"
        );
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
