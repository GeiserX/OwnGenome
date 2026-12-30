//! Step 31's variant prioritization (slivar): the prioritized and
//! compound-het counts, and the phase of each compound-het pair read from
//! the reads (trans, cis or unknown), with the pairs in trans; and the codons
//! that read differently when their SNVs are read together.

use pycompat::fmt::ljust;
use pycompat::json::Value;

use crate::model::{Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Summary, Table};
use crate::notes::{COMPHET_NOTE, SAME_CODON_NOTE};
use crate::sections::clinvar::{D, list_or_empty, locus_text, viewer_of};
use crate::{html, text};

const TITLE: &str = "Variant Prioritization (slivar)";

/// The caveat of compound-het candidates with no phase summary: a result
/// written before the pairs table existed.
const UNPHASED: &str = "Candidates only: unphased single-sample data. See docs/31-slivar.md";

/// `ph.get(key, 0)` as text.
fn count(ph: &D<'_>, key: &str) -> Result<String, Malformed> {
    ph.s_or(key, "0")
}

/// `ph.get("trans", 0) - len(trans)`, an int or a float as Python gives it.
fn more_in_trans(ph: &D<'_>, shown: usize) -> Result<Option<String>, Malformed> {
    let Some(t) = ph.get("trans")? else {
        return Ok(None);
    };
    let n = t.num()?;
    if n <= shown as f64 {
        return Ok(None);
    }
    Ok(Some(match t.v {
        Value::Int(i) => (i - shown as i128).to_string(),
        Value::Bool(_) => (n as i128 - shown as i128).to_string(),
        _ => pycompat::fmt::repr(n - shown as f64),
    }))
}

/// The phase lines of the text block.
pub fn phase_text(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let ph = d.at("compound_het_phase")?;
    let mut out = vec![format!(
        "  Phase from the reads: {} trans, {} cis, {} unknown of {} pairs",
        count(&ph, "trans")?,
        count(&ph, "cis")?,
        count(&ph, "unknown")?,
        d.s_or("compound_het_pairs", "0")?
    )];
    let trans = list_or_empty(d, "compound_het_trans")?;
    for x in &trans {
        out.push(format!(
            "    {} {}  in trans on {} reads or read pairs",
            ljust(&x.s("gene")?, 8),
            x.s("variants")?,
            x.s("reads")?
        ));
    }
    if let Some(more) = more_in_trans(&ph, trans.len())? {
        // The Python takes len() of the list here, which a missing or
        // null list cannot give.
        d.at("compound_het_trans")?.len()?;
        out.push(format!("    ... {more} more in the pairs table"));
    }
    out.push(format!("  ({COMPHET_NOTE})"));
    Ok(out)
}

/// Introductory framing printed above same-codon rows in reports and live page.
pub const SAME_CODON_INTRO: &str = "What the listed changes would spell together. These are calculations using the reference \
    transcript. They do not establish which protein the person makes. Other changes in the \
    codon or earlier in the transcript can alter the result.";

/// Shown when a step 31 result exists without a same-codon table.
pub const SAME_CODON_MISSING: &str = "Same-codon table not available for this result.";

/// Whether the summary has a readable same-codon table (not absent and not unavailable).
pub fn codons_read(d: &D<'_>) -> Result<bool, Malformed> {
    Ok(d.has("same_codon") && !d.at("same_codon")?.flag("unavailable")?)
}

/// The counts of the same-codon table, as (label, value), or why unavailable.
fn codon_counts(d: &D<'_>) -> Result<Vec<(&'static str, String)>, Malformed> {
    let c = d.at("same_codon")?;
    if c.flag("unavailable")? {
        return Ok(vec![(
            "Codons with two or more changes",
            format!("not available ({})", c.s("unavailable")?),
        )]);
    }
    Ok(vec![
        ("Codons with two or more changes", count(&c, "codons")?),
        ("Conditional readings shown", count(&c, "shown")?),
        (
            "Not read (unsupported codon or shared base)",
            count(&c, "not_read")?,
        ),
        (
            "Omitted because each change is common alone",
            d.s_or("same_codon_common", "0")?,
        ),
    ])
}

/// How many eligible rows the display cap left out, `None` for none.
fn more_codons(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let more = d.s_or("same_codon_more", "0")?;
    Ok((more != "0").then_some(more))
}

/// The codon lines of the text block and live card, without the caveat.
pub fn codon_text(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let mut out: Vec<String> = codon_counts(d)?
        .into_iter()
        .map(|(label, n)| format!("  {label}: {n}"))
        .collect();
    let shown = list_or_empty(d, "same_codon_shown")?;
    if !shown.is_empty() {
        out.push(format!("  {SAME_CODON_INTRO}"));
        for x in &shown {
            let excl = x.s_or("excluded", "")?;
            let excl_part = if excl.is_empty() {
                String::new()
            } else {
                format!(" Another change in this codon is not included here: {excl}.")
            };
            let note = x.s_or("in_file_note", "")?;
            let note_part = if note.is_empty() {
                String::new()
            } else {
                format!(" Note: {note}.")
            };
            out.push(format!(
                "    {} · {} · codon {}: {} {}{excl_part} Genotypes: {}. Fragments (both/first/second/neither): {}.{note_part} Changes: {}.",
                x.s("gene")?,
                x.s("transcript")?,
                x.s("codon_pos")?,
                x.s("reading")?,
                x.s("phase_words")?,
                x.s("genotypes")?,
                x.s("reads")?,
                x.s("variants")?,
            ));
        }
    }
    if let Some(more) = more_codons(d)? {
        out.push(format!("    ... {more} more in the codon table"));
    }
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "slivar", Some(TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = D::of(&s.section("slivar"));
    w.push(format!("  Prioritized variants: {}", d.s("prioritized")?));
    if d.has("frequency_unknown") {
        w.push(format!(
            "  Frequency unknown (prioritized, not counted as rare): {}",
            d.s("frequency_unknown")?
        ));
    }
    if d.has("compound_het_variants") {
        w.push(format!(
            "  Compound het candidates: {} variants across {} genes",
            d.s("compound_het_variants")?,
            d.s("compound_het_genes")?
        ));
    }
    if d.has("compound_het_phase") {
        w.extend(phase_text(&d)?);
    } else if d.has("compound_het_variants") {
        w.push(format!("  ({UNPHASED})"));
    }
    if d.has("same_codon") {
        w.extend(codon_text(&d)?);
        if codons_read(&d)? {
            w.push(format!("  ({SAME_CODON_NOTE})"));
        }
    } else {
        w.push(format!("  {SAME_CODON_MISSING}"));
    }
    w.push(String::new());
    Ok(w)
}

/// The phase lines of the card: the counts, then the pairs in trans.
fn phase_html(d: &D<'_>) -> Result<Vec<Line>, Malformed> {
    let ph = d.at("compound_het_phase")?;
    let mut out = vec![Line::Stat(
        "Pairs in trans / cis / unknown".to_owned(),
        Inline::Text(format!(
            "{} / {} / {}",
            count(&ph, "trans")?,
            count(&ph, "cis")?,
            count(&ph, "unknown")?
        )),
    )];
    let trans = list_or_empty(d, "compound_het_trans")?;
    if !trans.is_empty() {
        let mut rows = Vec::new();
        for x in &trans {
            let variants = x.at("variants")?;
            rows.push(vec![
                Cell::Text(x.s("gene")?),
                Cell::Text(variants.text()?),
                Cell::Text(x.s("reads")?),
                viewer_of(&locus_text(&variants)?)?,
            ]);
        }
        out.push(Line::Table(Table {
            head: ["Gene", "Pair in trans", "Reads"]
                .map(str::to_owned)
                .to_vec(),
            rows,
            viewer: true,
            layout: Layout::Indented,
        }));
        out.push(Line::ViewerNote);
    }
    Ok(out)
}

/// The codon lines of the card: the counts, intro, then the table.
fn codon_html(d: &D<'_>) -> Result<Vec<Line>, Malformed> {
    let mut out: Vec<Line> = codon_counts(d)?
        .into_iter()
        .map(|(label, n)| Line::Stat(label.to_owned(), Inline::Text(n)))
        .collect();
    let shown = list_or_empty(d, "same_codon_shown")?;
    let mut rows = Vec::new();
    for x in &shown {
        let variants = x.at("variants")?;
        let excl = x.s_or("excluded", "")?;
        let note = x.s_or("in_file_note", "")?;
        let mut calc = x.s("reading")?;
        if !excl.is_empty() {
            calc.push_str(&format!(
                " Another change in this codon is not included here: {excl}."
            ));
        }
        if !note.is_empty() {
            calc.push_str(&format!(" Note: {note}."));
        }
        rows.push(vec![
            Cell::Text(format!(
                "{} · {} · codon {}",
                x.s("gene")?,
                x.s("transcript")?,
                x.s("codon_pos")?,
            )),
            Cell::Text(calc),
            Cell::Text(format!("{} ({})", x.s("phase_words")?, x.s("genotypes")?)),
            Cell::Text(x.s("reads")?),
            Cell::Text(variants.text()?),
            viewer_of(&locus_text(&variants)?)?,
        ]);
    }
    if !rows.is_empty() {
        out.push(Line::Note(SAME_CODON_INTRO.to_owned()));
        out.push(Line::Table(Table {
            head: [
                "Gene and codon",
                "Reference calculation",
                "Genotypes and caller phase",
                "Fragments (both/1st/2nd/neither)",
                "Changes",
            ]
            .map(str::to_owned)
            .to_vec(),
            rows,
            viewer: true,
            layout: Layout::Indented,
        }));
        out.push(Line::ViewerNote);
    }
    if let Some(more) = more_codons(d)? {
        out.push(Line::Note(format!("{more} more in the codon table.")));
    }
    Ok(out)
}

/// The HTML report's card, always there.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("slivar");
    let d = D::of(&sec);
    let mut body = vec![Line::Stat(
        "Prioritized variants".to_owned(),
        Inline::Text(d.s_or_none("prioritized")?),
    )];
    if d.has("frequency_unknown") {
        body.push(Line::Stat(
            "No population frequency (may be very rare; not counted as rare)".to_owned(),
            Inline::Text(d.s("frequency_unknown")?),
        ));
    }
    if d.has("compound_het_variants") {
        body.push(Line::Stat(
            "Compound het candidates".to_owned(),
            Inline::Text(format!(
                "{} variants, {} genes",
                d.s("compound_het_variants")?,
                d.s("compound_het_genes")?
            )),
        ));
    }
    let mut caveats = Vec::new();
    if d.has("compound_het_phase") {
        body.extend(phase_html(&d)?);
        caveats.push(COMPHET_NOTE);
    } else if d.has("compound_het_variants") {
        caveats.push(UNPHASED);
    }
    if d.has("same_codon") {
        body.extend(codon_html(&d)?);
        if codons_read(&d)? {
            caveats.push(SAME_CODON_NOTE);
        }
    } else {
        body.push(Line::Note(SAME_CODON_MISSING.to_owned()));
    }
    let card = html::card(
        &sec,
        Card {
            title: TITLE.to_owned(),
            caveats,
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn candidates_with_no_phase_summary_carry_the_unphased_caveat_in_both_reports() {
        // A summary written before step 31 wrote the pairs table.
        let s = Summary::parse(
            r#"{"sections": {"slivar": {"state": "ok", "data": {
                "prioritized": 12, "compound_het_variants": 4, "compound_het_genes": 2}}}}"#,
        )
        .unwrap();
        let card = &html(&s).unwrap().cards[0];
        assert_eq!(card.caveats, [UNPHASED]);
        assert!(text(&s).unwrap().contains(&format!("  ({UNPHASED})")));
    }
}
