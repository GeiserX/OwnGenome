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

/// What an effect of `og comphet codons` means, against VEP's reading of each
/// change alone. A codon whose phase is unknown is only possible, so it is
/// worded as a condition: the copy has these changes, and no other one of the
/// codon.
fn effect_words(x: &D<'_>) -> Result<String, Malformed> {
    let effect = x.s("effect")?;
    if x.s("phase")? == "cis" {
        return Ok(match effect.as_str() {
            "stop_gained" => "new stop, which no change gives alone",
            "stop_lost" => "stop lost, which no change does alone",
            "stop_removed" => "no stop, though one change alone gives one",
            "stop_loss_removed" => "stop kept, though one change alone loses it",
            "other_amino_acid" => "an amino acid no change gives alone",
            "amino_acid_restored" => "amino acid unchanged, though one alone changes it",
            other => other,
        }
        .to_owned());
    }
    let what = match effect.as_str() {
        "stop_gained" => "would be a new stop",
        "stop_lost" => "would lose the stop",
        "stop_removed" => "would be no stop, though one change alone gives one,",
        "stop_loss_removed" => "would keep the stop, though one change alone loses it,",
        "other_amino_acid" => "would be an amino acid no change gives alone",
        "amino_acid_restored" => {
            "would leave the amino acid unchanged, though one alone changes it,"
        }
        other => other,
    };
    let more = x.get("other_changes")?.is_some_and(|v| v.truthy());
    let changes = match (x.s("variants")?.split(" + ").count(), more) {
        (2, false) => "both",
        (2, true) => "only these two changes",
        // Three fill the codon.
        _ => "all three",
    };
    Ok(format!("{what} if {changes} are on one copy"))
}

/// Whether the changes share a copy, and how sure that is.
fn copies_words(x: &D<'_>) -> Result<&'static str, Malformed> {
    let phase = x.s("phase")?;
    Ok(match (phase.as_str(), x.s("copies")?.as_str()) {
        ("cis", "every") => "every copy",
        ("cis", _) => "one copy",
        _ => "phase unknown",
    })
}

/// How common the changes are. The codon with all of them can be much rarer
/// than the rarest one.
fn frequency_words(x: &D<'_>) -> Result<&'static str, Malformed> {
    Ok(match x.s("frequency")?.as_str() {
        "rare" => "rare",
        "common" => "each change is common alone",
        _ => "frequency unknown",
    })
}

/// The gene, marked when the ACMG list holds it: that card reads each change
/// alone, so it does not show the codon.
fn codon_gene(x: &D<'_>) -> Result<String, Malformed> {
    let listed = x.get("acmg_sf")?.is_some_and(|v| v.truthy());
    let gene = x.s("gene")?;
    Ok(if listed {
        format!("{gene} (ACMG list)")
    } else {
        gene
    })
}

/// Whether the summary has the SNVs of the codons read together: not from a
/// run before the table, and not when the table says why there are none.
pub fn codons_read(d: &D<'_>) -> Result<bool, Malformed> {
    Ok(d.has("same_codon") && !d.at("same_codon")?.flag("unavailable")?)
}

/// The counts of the codons with several SNVs, as (label, value), or why there
/// are none.
fn codon_counts(d: &D<'_>) -> Result<Vec<(&'static str, String)>, Malformed> {
    let c = d.at("same_codon")?;
    if c.flag("unavailable")? {
        return Ok(vec![(
            "Codons with two or more changes",
            format!("not read together ({})", c.s("unavailable")?),
        )]);
    }
    Ok(vec![
        ("Codons with two or more changes", count(&c, "codons")?),
        (
            "Codons that read differently together",
            count(&c, "changed")?,
        ),
        (
            "Codons that may, as it is unknown which changes share a copy",
            count(&c, "changed_if_cis")?,
        ),
        (
            "Not listed, because each change is common alone",
            d.s_or("same_codon_common", "0")?,
        ),
    ])
}

/// How many rows the summary left out, `None` for none.
fn more_codons(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let more = d.s_or("same_codon_more", "0")?;
    Ok((more != "0").then_some(more))
}

/// The codon lines of the text block, without the caveat.
pub fn codon_text(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let mut out: Vec<String> = codon_counts(d)?
        .into_iter()
        .map(|(label, n)| format!("  {label}: {n}"))
        .collect();
    for x in &list_or_empty(d, "same_codon_shown")? {
        out.push(format!(
            "    {} {}: {} (alone: {}); {}, {}; {}",
            ljust(&codon_gene(x)?, 8),
            x.s("protein")?,
            effect_words(x)?,
            x.s("alone")?,
            copies_words(x)?,
            frequency_words(x)?,
            x.s("variants")?
        ));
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

/// The codon lines of the card: the counts, then the codons.
fn codon_html(d: &D<'_>) -> Result<Vec<Line>, Malformed> {
    let mut out: Vec<Line> = codon_counts(d)?
        .into_iter()
        .map(|(label, n)| Line::Stat(label.to_owned(), Inline::Text(n)))
        .collect();
    let mut rows = Vec::new();
    for x in &list_or_empty(d, "same_codon_shown")? {
        let variants = x.at("variants")?;
        rows.push(vec![
            Cell::Text(codon_gene(x)?),
            Cell::Text(format!("{}: {}", x.s("protein")?, effect_words(x)?)),
            Cell::Text(x.s("alone")?),
            Cell::Text(format!("{}, {}", copies_words(x)?, frequency_words(x)?)),
            Cell::Text(variants.text()?),
            viewer_of(&locus_text(&variants)?)?,
        ]);
    }
    if !rows.is_empty() {
        out.push(Line::Table(Table {
            head: [
                "Gene",
                "Read together",
                "Each alone",
                "Copies and rarity",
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
