//! The sample's own carrier list (no partner): the ClinVar P/LP hits in
//! the genes of `assets/carrier_genes.tsv`, the rows with no unchanged copy
//! (`hom_or_hemizygous`: homozygous, hemizygous or a pair in trans, never
//! counted as carriers), the hypomorph and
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

/// Step 06's note on a called variant a few bases away that may share the
/// hit's allele (the summary's `neighbour`), `""` without one.
pub fn neighbour(x: &D<'_>) -> Result<String, Malformed> {
    Ok(match x.opt("neighbour")? {
        Some(n) => format!("; {}", n.text()?),
        None => String::new(),
    })
}

fn marks(x: &D<'_>) -> Result<String, Malformed> {
    if let Some(reason) = x.opt("call_evidence")? {
        let mut out = format!(" ({})", reason.text()?);
        // A held call keeps a condition mismatch visible: both need review.
        if let Some((meaning, _)) = interpretation(x.v) {
            out += &format!("; {meaning}");
        }
        out += &neighbour(x)?;
        return Ok(out);
    }
    let mut out = String::new();
    if x.flag("low_confidence")? {
        out += "; low-confidence call: check the reads";
    }
    out += &neighbour(x)?;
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
    Ok(out)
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
    let listed_before = carriers.len() + uncertain.len();
    for (i, x) in carriers.iter().chain(&uncertain).chain(&both).enumerate() {
        // A row with no unchanged copy is a possible diagnosis, not carrier
        // status.
        let affected = if i >= listed_before {
            "; possibly affected: confirm with clinical testing"
        } else {
            ""
        };
        out.push(format!(
            "{} ({}; {}): {} {}, ClinVar {}{}{affected}",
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

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    #[test]
    fn a_row_with_no_unchanged_copy_asks_for_clinical_confirmation() {
        let row = |variant: &str, genotype: &str| {
            format!(
                r#"{{"gene":"GJB2","condition":"Deafness","inheritance":"AR","variant":"{variant}","genotype":"{genotype}","significance":"Pathogenic","clinical_assessment":{{"version":7,"outcome":"trans","witness":["chr13:20189400 A>T","chr13:20189500 G>A"]}}}}"#
            )
        };
        let card = loads(&format!(
            r#"{{"genes_on_list":3,"carriers":[{{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"chr7:117559590 A>G","genotype":"het","significance":"Pathogenic"}}],"hom_or_hemizygous":[{},{}],"set_aside":[]}}"#,
            row("chr13:20189400 A>T", "het"),
            row("chr13:20189500 G>A", "het"),
        ))
        .unwrap();
        let lines = lines(&D::new(&card, "carrier")).unwrap();
        assert!(
            lines[0].ends_with(": 1 finding(s), 2 listed separately"),
            "{lines:?}"
        );
        let gjb2: Vec<_> = lines.iter().filter(|l| l.starts_with("GJB2")).collect();
        assert_eq!(gjb2.len(), 2, "{lines:?}");
        for line in gjb2 {
            assert!(line.contains("two pathogenic alleles"), "{line}");
            assert!(
                line.contains("possibly affected: confirm with clinical testing"),
                "{line}"
            );
        }
        let cftr = lines.iter().find(|l| l.starts_with("CFTR")).unwrap();
        assert!(!cftr.contains("possibly affected"), "{cftr}");
    }
}
