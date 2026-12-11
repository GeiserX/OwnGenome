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

/// Said under the heterozygous calls in X-linked dominant genes, which are
/// not counted as carrier findings.
pub const X_DOMINANT_NOTE: &str = "X-linked dominant (XLD): one changed copy of an X-linked dominant gene \
    can cause the condition in a female, so these are not counted as carrier findings and what \
    the list says about carriers being usually healthy does not apply to them. How much depends \
    on the variant and the condition: review with a clinician.";

/// Whether `row` is a heterozygous call in a gene the list marks X-linked
/// dominant, by its inheritance or its dominant column. The collector files
/// such a call under `x_dominant_het`. A summary written before that group
/// holds it in `carriers`, so every reader takes it out with this test.
pub fn x_dominant_het(row: &Value) -> bool {
    let is = |key: &str, word: &str| matches!(row, Value::Object(f) if matches!(f.get(key), Some(Value::Str(v)) if v == word));
    (is("inheritance", "XLD") || is("dominant", "XLD")) && is("genotype", "het")
}

/// The list's carrier rows, then its heterozygous calls in X-linked dominant
/// genes: the `x_dominant_het` group, plus any such call a summary written
/// before that group still holds in `carriers`.
pub fn split<'a>(c: &D<'a>) -> Result<(Vec<D<'a>>, Vec<D<'a>>), Malformed> {
    let (old, carriers): (Vec<_>, Vec<_>) = c
        .at("carriers")?
        .items()?
        .into_iter()
        .partition(|x| x_dominant_het(x.v));
    let mut x_dominant = match c.opt("x_dominant_het")? {
        Some(rows) => rows.items()?,
        None => Vec::new(),
    };
    x_dominant.extend(old);
    Ok((carriers, x_dominant))
}

/// The row's inheritance, with the list's X-linked dominant mark when its
/// dominant column has one.
fn inheritance(x: &D<'_>) -> Result<String, Malformed> {
    let mut out = x.s("inheritance")?;
    if let Some(d) = x.opt("dominant")?
        && d.text()? == "XLD"
        && out != "XLD"
    {
        out += ", XLD";
    }
    Ok(out)
}

fn row(x: &D<'_>) -> Result<String, Malformed> {
    Ok(format!(
        "{} ({}; {}): {} {}, ClinVar {}{}",
        x.s("gene")?,
        x.s("condition")?,
        inheritance(x)?,
        x.s("variant")?,
        x.s("genotype")?,
        x.s("significance")?,
        marks(x)?
    ))
}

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

fn marks(x: &D<'_>) -> Result<String, Malformed> {
    if let Some(reason) = x.opt("call_evidence")? {
        let mut out = format!(" ({})", reason.text()?);
        // A held call keeps a condition mismatch visible: both need review.
        if let Some((meaning, _)) = interpretation(x.v) {
            out += &format!("; {meaning}");
        }
        return Ok(out);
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
    let (carriers, x_dominant) = split(c)?;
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
    if !x_dominant.is_empty() {
        head += &format!(", {} in an X-linked dominant gene", x_dominant.len());
    }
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
        let mut line = row(x)?;
        if i >= listed_before {
            line.push_str("; possibly affected: confirm with clinical testing");
        }
        out.push(line);
    }
    for x in &x_dominant {
        out.push(row(x)?);
    }
    if !x_dominant.is_empty() {
        out.push(X_DOMINANT_NOTE.to_owned());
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
