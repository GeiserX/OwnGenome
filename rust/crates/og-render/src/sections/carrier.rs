//! The sample's own carrier list (no partner): the ClinVar P/LP hits in
//! the genes of `assets/carrier_genes.tsv`, the rows with no unchanged copy
//! (`hom_or_hemizygous`, never counted as carriers), the hypomorph and
//! pseudodeficiency alleles set aside, and the two-hit genes
//! ([`super::two_hits`]).

use crate::model::{Card, HtmlPart, Line, Malformed, State, Summary};
use crate::notes::CARRIER_NOTE;
use crate::sections::clinvar::D;
use crate::sections::two_hits;
use crate::{html, text};
use pycompat::json::Value;

const TITLE: &str = "Carrier List (this sample)";

/// A condition mismatch requires review independently of the genotype and phase.
pub fn interpretation(row: &Value) -> Option<(&'static str, Vec<&str>)> {
    if matches!(row, Value::Object(fields) if fields.get("carrier_condition_mismatch") == Some(&Value::Bool(true)))
    {
        return Some((
            "ClinVar's condition could not be matched to the carrier-list condition. Review the variant before interpreting it as a carrier finding",
            Vec::new(),
        ));
    }
    og_summary::collect::phase::interpretation(row)
}

/// The note on a row whose gene also has a hypomorph allele set aside in
/// this sample (`hypomorph_also`), with the read-backed phase between the
/// two, and whether the row needs more than a carrier reading: the
/// hypomorph is, or may be, on the other copy, so the pair can cause the
/// condition or a milder or partial form of it. A pair whose calls are not
/// both reliable (`held`) is not read; the note says why.
pub fn hypomorph_note(x: &D<'_>) -> Result<Option<(String, bool)>, Malformed> {
    let Some(found) = x.opt("hypomorph_also")? else {
        return Ok(None);
    };
    const PAIR: &str = "the two together can cause the condition or a milder or partial form of it";
    const ASK: &str = "Ask a genetics professional";
    let mut notes = Vec::new();
    let mut beyond_carrier = false;
    for h in found.items()? {
        let phase = h.s_or("phase", "unknown")?;
        let held = match h.opt("held")? {
            Some(reason) => Some(reason.text()?),
            None => None,
        };
        let said = match phase.as_str() {
            // An unconfirmed or low-confidence call: no reading of the pair.
            _ if held.is_some() => format!(
                "The two are not read together until both calls are reliable: {}. {ASK}",
                held.as_deref().unwrap_or_default()
            ),
            "cis" => "Read-backed phase puts it on the same copy, so the other copy does not \
                      carry it"
                .to_owned(),
            "trans" => format!(
                "Read-backed phase puts it on the other copy: {PAIR}, so this is not only a \
                 carrier result. {ASK}"
            ),
            "both" => format!(
                "It was called on both copies, so it is also on the other copy: {PAIR}, so this \
                 is not only a carrier result. {ASK}"
            ),
            _ => format!("Phase not determined: if it is on the other copy, {PAIR}. {ASK}"),
        };
        beyond_carrier |= phase != "cis";
        notes.push(format!(
            "A reduced-function (hypomorph) allele of this gene was also found, {} ({}). {said}",
            h.s("variant")?,
            h.s("name")?
        ));
    }
    Ok(Some((notes.join("; "), beyond_carrier)))
}

fn marks(x: &D<'_>) -> Result<String, Malformed> {
    let hypomorph = match hypomorph_note(x)? {
        Some((note, _)) => format!("; {note}"),
        None => String::new(),
    };
    if let Some(reason) = x.opt("call_evidence")? {
        let mut out = format!(" ({})", reason.text()?);
        // A held call keeps a condition mismatch visible: both need review.
        if let Some((meaning, _)) = interpretation(x.v) {
            out += &format!("; {meaning}");
        }
        return Ok(out + &hypomorph);
    }
    let mut out = String::new();
    if x.flag("low_confidence")? {
        out += "; low-confidence call: check the reads";
    }
    if let Some((meaning, witness)) = interpretation(x.v) {
        out += &format!("; {meaning}");
        if !witness.is_empty() {
            out += &format!(" ({})", witness.join(" and "));
        }
    }
    let evidence = two_hits::evidence_notes(x)?;
    if !evidence.is_empty() {
        out += &format!(" ({evidence})");
    }
    Ok(out + &hypomorph)
}

/// The list's lines, the same in both reports.
pub fn lines(c: &D<'_>) -> Result<Vec<String>, Malformed> {
    if c.flag("unavailable")? {
        return Ok(vec![format!(
            "Carrier list: not made, {}",
            c.s("unavailable")?
        )]);
    }
    let carriers = c.at("carriers")?.items()?;
    // Homozygous or hemizygous: no unchanged copy, so listed apart and never
    // counted as a carrier. A summary written before the list has none.
    let both = match c.opt("hom_or_hemizygous")? {
        Some(b) => b.items()?,
        None => Vec::new(),
    };
    let uncertain = match c.opt("uncertain")? {
        Some(rows) => rows.items()?,
        None => Vec::new(),
    };
    let set_aside = c.at("set_aside")?;
    let mut head = format!(
        "Carrier list ({} genes): {} finding(s)",
        c.s("genes_on_list")?,
        carriers.len()
    );
    if !both.is_empty() {
        head += &format!(", {} listed separately", both.len());
    }
    if !uncertain.is_empty() {
        head += &format!(", {} requiring confirmation", uncertain.len());
    }
    if set_aside.truthy() {
        head += &format!(", {} set aside", set_aside.len()?);
    }
    let mut out = vec![head];
    for x in carriers.iter().chain(&uncertain).chain(&both) {
        out.push(format!(
            "{} ({}; {}): {} {}, ClinVar {}{}",
            x.s("gene")?,
            x.s("condition")?,
            x.s("inheritance")?,
            x.s("variant")?,
            x.s("genotype")?,
            x.s("significance")?,
            marks(x)?
        ));
    }
    for x in set_aside.items()? {
        out.push(format!(
            "Set aside: {} {} {}: {} is a {} allele, shown separately{}",
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            x.s("name")?,
            x.s("kind")?,
            marks(&x)?
        ));
    }
    out.extend(two_hits::lines(c.get("two_hits")?.as_ref())?);
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "carrier", Some(TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let c = D::of(&s.section("carrier"));
        w.extend(lines(&c)?.iter().map(|l| format!("  {l}")));
        w.push(format!("  {CARRIER_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the list was made or its step failed.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("carrier");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let body = if sec.state.ran() {
        lines(&D::of(&sec))?.into_iter().map(Line::Para).collect()
    } else {
        Vec::new()
    };
    let card = html::card(
        &sec,
        Card {
            title: TITLE.to_owned(),
            full: true,
            caveats: vec![CARRIER_NOTE],
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
