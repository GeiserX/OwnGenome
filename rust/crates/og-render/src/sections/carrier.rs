//! The sample's own carrier list (no partner): the ClinVar P/LP hits in
//! the genes of `assets/carrier_genes.tsv`, the rows with no unchanged copy
//! (`hom_or_hemizygous`: homozygous, hemizygous or a pair in trans, never
//! counted as carriers), the hypomorph and
//! pseudodeficiency alleles set aside, and the two-hit genes
//! ([`super::two_hits`]).

use crate::model::{Card, HtmlPart, Line, Malformed, State, Summary};
use crate::notes::CARRIER_NOTE;
use crate::sections::cdna::unchecked_mark;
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
        "{} ({}; {}): {} {}, ClinVar {}{}{}{}",
        x.s("gene")?,
        x.s("condition")?,
        inheritance(x)?,
        x.s("variant")?,
        x.s("genotype")?,
        x.s("significance")?,
        marks(x)?,
        unchecked_mark(x)?,
        x_linked(x)?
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

/// What an X-linked row means, which the partner rule of a recessive
/// carrier does not cover: a hemizygous call has no unchanged copy; one
/// changed copy of an X-linked dominant gene can cause the condition; a
/// woman with one changed copy of another X-linked gene passes it to each
/// son with a 1 in 2 chance, whatever the partner carries. The mode is the
/// row's `inheritance` (assets/carrier_genes.tsv): an XL gene whose
/// `dominant` cell is XLD has another, X-linked dominant, disorder, which
/// says nothing of the mode for this allele (the couple screen's guard
/// reads it the same way), so its row says the mode is not known. Empty for
/// an autosomal row.
fn x_linked(x: &D<'_>) -> Result<&'static str, Malformed> {
    let word = |key: &str| -> Result<String, Malformed> {
        Ok(match x.opt(key)? {
            Some(v) if !v.is_none() => v.text()?,
            _ => String::new(),
        })
    };
    let inheritance = word("inheritance")?;
    let x_dominant = inheritance == "XLD";
    if !(x_dominant || matches!(inheritance.as_str(), "XL" | "XLR")) {
        return Ok("");
    }
    let other_dominant = !x_dominant && word("dominant")? == "XLD";
    Ok(match word("genotype")?.as_str() {
        "hemi" | "hemizygous" => {
            "; one changed copy on the only X: this is not carrier status, ask a clinician"
        }
        "het" | "heterozygous" if x_dominant => {
            "; X-linked dominant: one changed copy can cause the condition, so this is not \
             carrier status, ask a clinician"
        }
        "het" | "heterozygous" if other_dominant => {
            "; X-linked: a woman with one changed copy gives each son a 1 in 2 chance of \
             inheriting it, and a son who inherits it can be affected whatever the partner \
             carries; another disorder of this gene is X-linked dominant, so whether one \
             changed copy can cause signs is not known for this change, ask a clinician"
        }
        "het" | "heterozygous" => {
            "; X-linked: a woman with one changed copy gives each son a 1 in 2 chance of \
             inheriting it, and a son who inherits it can be affected whatever the partner \
             carries; some women with one changed copy have signs, ask a clinician"
        }
        _ => "",
    })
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
    // A row with no unchanged copy is not a carrier result: it leads the
    // header and the list, and the carrier count is then named as such.
    let mut head = if both.is_empty() {
        format!(
            "Carrier list ({} genes): {} finding(s)",
            c.s("genes_on_list")?,
            carriers.len()
        )
    } else {
        format!(
            "Carrier list ({} genes): {} result(s) with no unchanged copy (not a carrier pattern), {} carrier finding(s)",
            c.s("genes_on_list")?,
            both.len(),
            carriers.len()
        )
    };
    if !x_dominant.is_empty() {
        head += &format!(", {} in an X-linked dominant gene", x_dominant.len());
    }
    if !uncertain.is_empty() {
        head += &format!(", {} requiring confirmation", uncertain.len());
    }
    if set_aside.truthy() {
        head += &format!(", {} set aside", set_aside.len()?);
    }
    let mut out = vec![head];
    if !both.is_empty() {
        out.push(
            "No unchanged copy (homozygous, hemizygous, or a pair in trans; not the pattern of a carrier, a doctor or genetic counsellor reads it):"
                .to_owned(),
        );
        for x in &both {
            // A row with no unchanged copy is a possible diagnosis, not carrier
            // status.
            out.push(row(x)? + "; possibly affected: confirm with clinical testing");
        }
        if !carriers.is_empty() {
            out.push("Carrier findings:".to_owned());
            for x in &carriers {
                out.push(row(x)?);
            }
        }
        if !uncertain.is_empty() {
            out.push("Requiring confirmation:".to_owned());
            for x in &uncertain {
                out.push(row(x)?);
            }
        }
    } else {
        for x in carriers.iter().chain(&uncertain) {
            out.push(row(x)?);
        }
    }
    if !x_dominant.is_empty() {
        // Under the headings of a list with no-unchanged-copy rows, these
        // rows need their own.
        if !both.is_empty() {
            out.push("In an X-linked dominant gene:".to_owned());
        }
        for x in &x_dominant {
            out.push(row(x)?);
        }
        out.push(X_DOMINANT_NOTE.to_owned());
    }
    for x in set_aside.items()? {
        out.push(format!(
            "Set aside: {} {} {}: {} is a {} allele, shown separately{}{}",
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            x.s("name")?,
            x.s("kind")?,
            marks(&x)?,
            unchecked_mark(&x)?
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
            lines[0].ends_with(
                ": 2 result(s) with no unchanged copy (not a carrier pattern), 1 carrier finding(s)"
            ),
            "{lines:?}"
        );
        assert!(
            lines[1].starts_with("No unchanged copy (homozygous, hemizygous, or a pair in trans;"),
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

    #[test]
    fn x_linked_rows_say_how_they_pass_on_not_the_partner_rule() {
        let c = pycompat::json::loads(
            r#"{"genes_on_list": 3292, "set_aside": [],
                "carriers": [
                  {"gene":"CFTR","condition":"cystic fibrosis","inheritance":"AR","variant":"chr7:117559590 A>G","genotype":"het","significance":"Pathogenic"},
                  {"gene":"DMD","condition":"Duchenne muscular dystrophy","inheritance":"XL","variant":"chrX:31500000 C>T","genotype":"het","significance":"Pathogenic"},
                  {"gene":"MECP2","condition":"Rett syndrome","inheritance":"XLD","variant":"chrX:154030000 C>T","genotype":"het","significance":"Pathogenic"}
                ],
                "hom_or_hemizygous": [
                  {"gene":"G6PD","condition":"G6PD deficiency","inheritance":"XL","variant":"chrX:154532000 C>T","genotype":"hemi","significance":"Pathogenic"}
                ]}"#,
        )
        .unwrap();
        let lines = lines(&D::new(&c, "carrier")).unwrap();
        let row = |gene: &str| {
            lines
                .iter()
                .find(|l| l.starts_with(&format!("{gene} (")))
                .unwrap()
                .clone()
        };
        assert!(!row("CFTR").contains("X-linked"), "{}", row("CFTR"));
        let dmd = row("DMD");
        assert!(dmd.contains("each son a 1 in 2 chance"), "{dmd}");
        assert!(dmd.contains("whatever the partner carries"), "{dmd}");
        let mecp2 = row("MECP2");
        assert!(
            mecp2.contains("one changed copy can cause the condition"),
            "{mecp2}"
        );
        let g6pd = row("G6PD");
        assert!(g6pd.contains("not carrier status"), "{g6pd}");
    }

    /// An XL gene with a separate X-linked dominant disorder (the `dominant`
    /// cell) keeps the XL clause: that flag names another disorder, not the
    /// mode of this allele, so the row says the mode is not known.
    #[test]
    fn a_dominant_flag_on_an_xl_gene_does_not_make_the_row_x_linked_dominant() {
        let c = pycompat::json::loads(
            r#"{"genes_on_list": 3292, "set_aside": [], "carriers": [
                  {"gene":"CLCN4","condition":"CLCN4-related X-linked intellectual disability syndrome","inheritance":"XL","dominant":"XLD","variant":"chrX:10200000 C>T","genotype":"het","significance":"Pathogenic"}
                ]}"#,
        )
        .unwrap();
        let lines = lines(&D::new(&c, "carrier")).unwrap();
        let row = lines.iter().find(|l| l.starts_with("CLCN4 (")).unwrap();
        assert!(!row.contains("X-linked dominant:"), "{row}");
        assert!(row.contains("each son a 1 in 2 chance"), "{row}");
        assert!(
            row.contains("whether one changed copy can cause signs is not known"),
            "{row}"
        );
    }

    /// The full card, in both reports: the X-linked row says how it passes
    /// on, and the card's caveat keeps the partner rule to autosomal
    /// recessive genes and the father in a daughter's risk.
    #[test]
    fn the_full_card_gives_no_blanket_partner_rule_under_an_x_linked_row() {
        let summary = Summary::parse(
            r#"{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
                "run": {"started_utc": null, "declared_sex": "female"},
                "databases": {"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null},
                "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
                "sections": {"carrier": {"state": "ok", "data": {"genes_on_list": 3292, "set_aside": [],
                  "carriers": [{"gene":"DMD","condition":"Duchenne muscular dystrophy","inheritance":"XL","variant":"chrX:31500000 C>T","genotype":"het","significance":"Pathogenic"}]}}}}"#,
        )
        .unwrap();
        for page in [
            crate::text::report(&summary).unwrap(),
            crate::html::report(&summary).unwrap(),
        ] {
            assert!(page.contains("each son a 1 in 2 chance"), "{page}");
            assert!(
                !page.contains("the result matters for a child when a partner carries a change in the same gene"),
                "{page}"
            );
            assert!(
                page.contains("a child is at risk when both partners carry a disease-causing change for the same condition"),
                "{page}"
            );
            assert!(
                page.contains(
                    "the risk for a daughter also depends on the X she gets from her father"
                ),
                "{page}"
            );
        }
    }
}
