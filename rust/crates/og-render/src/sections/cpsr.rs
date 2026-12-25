//! Step 17's cancer predisposition screen (CPSR): its classification
//! breakdown, the two ClinVar releases, CPSR's own benign calls among the
//! final P/LP rows, the rows where CPSR and ClinVar disagree, the rows below
//! the depth floor, the calls needing confirmation and the cDNA read check.

use crate::model::{Card, Colour, HtmlPart, Inline, Line, Malformed, Summary};
use crate::notes::CPSR_NOTE;
use crate::sections::cdna::{cdna_text, unchecked_rows};
use crate::sections::clinvar::{D, call_text};
use crate::{html, text};
use pycompat::json::Value;

/// One P/LP or disagreement row: variant, gene, the classes and codes.
pub fn row_text(x: &D<'_>) -> Result<String, Malformed> {
    let mut first = format!("final {}", x.s("final")?);
    if let Some(a) = x.opt("authority")? {
        first += &format!(" ({})", a.text()?);
    }
    let mut parts = vec![first];
    if let Some(c) = x.opt("clinvar")? {
        parts.push(format!("ClinVar {}", c.text()?));
    }
    if let Some(c) = x.opt("cpsr")? {
        let mut p = format!("CPSR's own {}", c.text()?);
        if let Some(codes) = x.opt("acmg_codes")? {
            p += &format!(" ({})", codes.text()?);
        }
        parts.push(p);
    }
    Ok(format!(
        "{} {}: {}",
        x.s("gene")?,
        x.s("variant")?,
        parts.join(", ")
    ))
}

/// `dbs.get(key) or 'unknown'`.
fn release(dbs: &D<'_>, key: &str) -> Result<String, Malformed> {
    match dbs.opt(key)? {
        Some(v) => v.text(),
        None => Ok("unknown".to_owned()),
    }
}

/// `x.get(key)` as text, or `None` when missing, empty, `.` or `NA`.
fn field(x: &D<'_>, key: &str) -> Result<Option<String>, Malformed> {
    Ok(x.opt(key)?
        .map(|v| v.text())
        .transpose()?
        .filter(|v| !matches!(v.as_str(), "" | "." | "NA")))
}

fn heterozygous(genotype: Option<&str>) -> bool {
    matches!(
        genotype.map(str::to_ascii_lowercase).as_deref(),
        Some("heterozygous" | "het" | "0/1" | "1/0" | "0|1" | "1|0")
    )
}

/// Each final P/LP row with its genotype and mode of inheritance. A P/LP
/// class describes the allele: one heterozygous P/LP variant in a recessive
/// gene is compatible with carrier status, not with the recessive condition,
/// so it says so, as the live report does. A row whose own class ClinVar and
/// CPSR disagree on says that the classification needs review, once its call
/// is certain. A gene in which one changed copy can matter by itself is never
/// read as carrier status (`og_summary::collect::genes`), and neither is an
/// allele step 06's `hits` speak against
/// (`og_summary::collect::cpsr::not_a_carrier_result`). MUTYH is one: whether
/// one copy raises the risk of bowel cancer is not settled, and any effect is
/// small: parents of patients had twice the usual
/// rate (SIR 2.12, 95% CI 1.30-3.28; Jones 2009,
/// doi:10.1053/j.gastro.2009.04.047), and so had carriers in families with
/// that cancer (SIR 2.04, 1.56-2.70; Win 2011, doi:10.1002/ijc.25870).
fn plp_rows(plp: &[D<'_>], disputed: &[D<'_>], hits: &[Value]) -> Result<Vec<String>, Malformed> {
    use og_summary::collect::cpsr::{
        is_pathogenic_class, is_recessive, is_recessive_only, not_a_carrier_result,
    };
    use og_summary::collect::genes::{one_copy, symbols};
    const CLASS_ONLY: &str = "a variant classification; personal cancer risk depends on the condition, the genotype and other clinical evidence";
    let one_copy_matters = |genes: &str| symbols(genes).any(|gene| one_copy(gene).is_some());
    let final_plp: Vec<&D<'_>> = plp
        .iter()
        .filter(|x| field(x, "final").is_ok_and(|f| f.is_some_and(|f| is_pathogenic_class(&f))))
        .collect();
    let mut out = vec![format!(
        "Final P/LP rows (gene, variant, genotype, inheritance): {}",
        final_plp.len()
    )];
    for x in &final_plp {
        let gene = x.s("gene")?;
        let variant = x.s("variant")?;
        let genotype = field(x, "genotype")?;
        let inheritance = field(x, "inheritance")?;
        let held = x.flag("call_evidence")?;
        let needs_check = held
            || x.flag("low_confidence")?
            || x.opt("cdna")?
                .map(|c| c.get("check"))
                .transpose()?
                .flatten()
                .is_some_and(|c| c.is("flagged"));
        let other = |o: &D<'_>| {
            o.s("gene").is_ok_and(|g| g == gene) && o.s("variant").is_ok_and(|v| v != variant)
        };
        let open = disputed.iter().any(|o| {
            o.s("gene").is_ok_and(|g| g == gene) && o.s("variant").is_ok_and(|v| v == variant)
        });
        let not_carrier;
        let meaning = if needs_check {
            "the call needs confirmation (below)"
        } else if open {
            "ClinVar and CPSR's own class disagree on it (below): review the classification"
        } else if is_recessive(&variant, inheritance.as_deref().unwrap_or("")) {
            let mut others = final_plp.iter().filter(|o| other(o));
            let held_partner = others
                .clone()
                .any(|o| o.flag("call_evidence").unwrap_or(false));
            let alone = others.next().is_none();
            if !heterozygous(genotype.as_deref()) || (alone && disputed.iter().any(other)) {
                "recessive gene: the genotype and phase need review"
            } else if alone
                && !is_recessive_only(&gene, &variant, inheritance.as_deref().unwrap_or(""))
            {
                if one_copy_matters(&gene) {
                    "one heterozygous variant in a gene where one changed copy can matter by itself; a variant classification; personal cancer risk depends on the condition, the genotype and other clinical evidence"
                } else {
                    CLASS_ONLY
                }
            } else if alone && let Some(why) = not_a_carrier_result(&gene, &variant, hits) {
                not_carrier = format!(
                    "one heterozygous variant, not read as a carrier result: {why}; ask a clinician"
                );
                not_carrier.as_str()
            } else if alone {
                "one heterozygous variant in a recessive gene, and no second P/LP row in it: compatible with carrier status, not with the recessive condition on its own; a family history of the cancer is still a reason to ask a clinician"
            } else if held_partner {
                "recessive gene: another variant of this class in the gene needs confirmation; review the combined genotype after confirmation"
            } else {
                "recessive gene: the genotype and phase need review"
            }
        } else {
            CLASS_ONLY
        };
        out.push(format!(
            "  {gene} {variant} ({}; inheritance {}): final {}; {meaning}",
            genotype.as_deref().unwrap_or("genotype not recorded"),
            inheritance.as_deref().unwrap_or("not recorded"),
            x.s("final")?,
        ));
    }
    Ok(out)
}

/// Step 06's hits in the summary: all of them, where the reports and the live
/// page list only the first.
pub fn clinvar_hits(s: &Summary) -> &[Value] {
    match s.section("clinvar").data {
        Value::Object(data) => match data.get("hits") {
            Some(Value::Array(hits)) => hits,
            _ => &[],
        },
        _ => &[],
    }
}

/// The lines both reports share beyond the breakdown. `hits`: [`clinvar_hits`].
pub fn lines(d: &D<'_>, dbs: &D<'_>, hits: &[Value]) -> Result<Vec<String>, Malformed> {
    let mut out = Vec::new();
    if !d.has("plp") {
        return Ok(out);
    }
    out.push(format!(
        "ClinVar release in CPSR's bundle: {}; step 6 used the ClinVar file of {}",
        release(dbs, "cpsr_clinvar_release")?,
        release(dbs, "clinvar_release")?
    ));
    let disputed = d.opt("disagreements")?.map(|x| x.items()).transpose()?;
    out.extend(plp_rows(
        &d.at("plp")?.items()?,
        &disputed.unwrap_or_default(),
        hits,
    )?);
    if d.flag("own_class_column")? {
        out.push(format!(
            "Final P/LP rows that CPSR's own rules class benign or likely benign: {}",
            d.s("final_plp_own_benign")?
        ));
        let dis = d.at("disagreements")?;
        out.push(format!(
            "Rows where ClinVar and CPSR's own class disagree on P/LP: {}",
            dis.len()?
        ));
        for x in dis.items()? {
            out.push(format!("  {}", row_text(&x)?));
        }
    } else {
        out.push(
            "The classification table has no CPSR_CLASSIFICATION column, so no disagreement can be shown."
                .to_owned(),
        );
    }
    let plp = d.at("plp")?.items()?;
    let mut held = 0;
    let mut doubted = 0;
    let mut below = 0;
    let mut review = Vec::new();
    for x in &plp {
        if x.flag("call_evidence")? {
            held += 1;
        } else if x.flag("low_confidence")? {
            // Only a row with step 06's doubt of the same call has its GQ.
            if x.has("gq") {
                doubted += 1;
            } else {
                below += 1;
            }
        } else {
            continue;
        }
        review.push(format!("  {}; {}", row_text(x)?, call_text(x)?));
    }
    if held > 0 {
        out.push(format!("P/LP rows needing clinical confirmation: {held}"));
    }
    if doubted > 0 {
        out.push(format!(
            "P/LP rows whose call step 06 marks low-confidence: {doubted}"
        ));
    }
    if held + doubted == 0 || below > 0 {
        let count = if held + doubted == 0 {
            d.s("low_confidence")?
        } else {
            below.to_string()
        };
        out.push(format!(
            "P/LP rows below the depth floor (DP below {}): {count}",
            d.s("call_floor_dp")?,
        ));
    }
    out.extend(review);
    if d.has("cdna_flagged") {
        out.push(format!(
            "cDNA read check of the P/LP rows (alt reads clipped at exon edges): {} flagged",
            d.s("cdna_flagged")?
        ));
        for x in &plp {
            if x.at("cdna")?.at("check")?.is("flagged") {
                out.push(format!("  {}; reads: {}", row_text(x)?, cdna_text(x)?));
            }
        }
    }
    out.extend(unchecked_rows(&plp)?);
    Ok(out)
}

fn databases(s: &Summary) -> Result<D<'_>, Malformed> {
    Ok(D::new(s.need("databases")?, "summary.databases"))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "cpsr", Some("Cancer Predisposition Screening (CPSR)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = D::of(&s.section("cpsr"));
    if d.flag("html_report")? {
        w.push("  HTML report in cpsr/ (open in a browser)".to_owned());
    }
    if let Some(cls) = d.opt("classification")? {
        w.push(format!(
            "  Variant rows by final class ({}):",
            d.s("classification_column")?
        ));
        for (k, v) in cls.pairs()? {
            w.push(format!("    {k}: {}", v.text()?));
        }
    } else if d.has("classification_column") {
        w.push("  Classification table has no CLASSIFICATION column.".to_owned());
    }
    for line in lines(&d, &databases(s)?, clinvar_hits(s))? {
        w.push(format!("  {line}"));
    }
    w.push(format!("  {CPSR_NOTE}"));
    w.push(String::new());
    Ok(w)
}

/// Python's `str.strip()`: whitespace as `str.isspace` counts it.
fn strip(s: &str) -> &str {
    pycompat::text::strip(s, None)
}

/// `os.path.dirname(p)`.
fn dirname(p: &str) -> &str {
    let Some(i) = p.rfind('/') else {
        return "";
    };
    let head = &p[..=i];
    if head.chars().all(|c| c == '/') {
        head
    } else {
        head.trim_end_matches('/')
    }
}

/// The HTML report's card, always there, with a link to CPSR's own report
/// beside this one.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("cpsr");
    let d = D::of(&sec);
    let report = if d.flag("html_report")? {
        sec.done()
    } else {
        Inline::Badge("No HTML".to_owned(), Colour::Gray)
    };
    let mut body = vec![Line::Stat("CPSR report".to_owned(), report)];
    if let Some(cls) = d.opt("classification")? {
        body.push(Line::Note("Variant rows by final class:".to_owned()));
        for (k, v) in cls.pairs()? {
            body.push(Line::Stat(k.to_owned(), Inline::Text(v.text()?)));
        }
    }
    for line in lines(&d, &databases(s)?, clinvar_hits(s))? {
        body.push(Line::Note(strip(&line).to_owned()));
    }
    let card = html::card(
        &sec,
        Card {
            title: "Cancer Predisposition".to_owned(),
            caveats: vec![CPSR_NOTE],
            body,
            ..Card::default()
        },
    )?;
    let mut files = Vec::new();
    let src = sec.source.filter(|v| crate::model::truthy(v));
    if sec.state.ran()
        && let Some(src) = src
        && d.flag("html_report")?
    {
        let src = D::new(src, "sections.cpsr.source");
        let src = src.string()?;
        files.push(if src.ends_with(".html") {
            (src.to_owned(), "CPSR HTML report".to_owned())
        } else {
            (
                format!("{}/", dirname(src)),
                "the cpsr folder, which holds the CPSR HTML report".to_owned(),
            )
        });
    }
    Ok(HtmlPart {
        cards: vec![card],
        files,
    })
}
