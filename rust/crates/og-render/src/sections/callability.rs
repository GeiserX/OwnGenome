//! Step 16b's gene callability: how many of the hard-to-read genes of
//! `assets/callability_genes.tsv` the reads covered, and which were not
//! read, apart from the ones a step of their own calls. A share prints at one
//! decimal, so 0.8988 reads 89.9%, never the 90% a gene needs; a gene whose
//! body passed names the coding exon that did not; an owned gene says when
//! its own step did not run.

use og_summary::callability::{OwnerCounts, OwnerStatus, format_cutoff, format_percent};

use crate::model::{Card, Colour, HtmlPart, Inline, Line, Malformed, State, Summary};
use crate::notes::CALLABILITY_NOTE;
use crate::sections::clinvar::D;
use crate::{html, text};

const TITLE: &str = "Genes This Genome Could Not Read Reliably";

/// `GENE (37.0%)`, `GENE (95.0%; exon GENE:exon3 not read, 41.0%)`, or
/// `GENE (not on this reference)`.
fn gene(g: &D<'_>, min: f64) -> Result<String, Malformed> {
    for word in ["not on this reference", "not assessed on an exome"] {
        if g.at("status")?.is(word) {
            return Ok(format!("{} ({word})", g.s("gene")?));
        }
    }
    let mut out = format!(
        "{} ({}%",
        g.s("gene")?,
        format_percent(g.at("share")?.num()?, min)
    );
    if let Some(w) = g.opt("worst_exon")? {
        out += &format!(
            "; exon {} not read, {}%",
            w.s("exon")?,
            format_percent(w.at("share")?.num()?, min)
        );
    }
    out.push(')');
    Ok(out)
}

/// An owned gene and its owner, with the run status if a current result is unconfirmed.
fn owned_gene(g: &D<'_>, min: f64, status: OwnerStatus) -> Result<String, Malformed> {
    let mut out = format!("{} by {}", gene(g, min)?, g.s("owner")?);
    if status != OwnerStatus::Ran {
        let status = status.word();
        if let Some(step) = g.opt("owner_step")? {
            out += &format!(", owner step {} {status}", step.text()?);
        } else {
            out += &format!(", owner status {status}");
        }
    }
    Ok(out)
}

/// An exon passes on the saved share: below 100%, the rest of its bases,
/// splice-site bases included where the exon table adds them, can have fewer
/// reads; at 100%, every base in the exon table must reach the threshold.
fn exon_caveat(d: &D<'_>) -> Result<String, Malformed> {
    let min = d.at("min_share")?.num()?;
    if min >= 1.0 {
        return Ok(format!(
            "An exon passes only when {}% of its bases have that many reads, splice-site bases \
             included where the exon table adds them (the default assets/callability_exons.tsv \
             adds two at each end).",
            format_cutoff(min)
        ));
    }
    Ok(format!(
        "An exon passes when {}% of its bases have that many reads, so the rest of its bases can \
         have fewer, splice-site bases included where the exon table adds them (the default \
         assets/callability_exons.tsv adds two at each end): a gene read here is not a check of \
         each base.",
        format_cutoff(min)
    ))
}

/// The share's caveat: it counts introns, so the exon check says what it
/// adds, or that this run had none.
fn introns_line(d: &D<'_>) -> Result<String, Malformed> {
    if d.get("on_exons")?.is_some() {
        return Ok(format!(
            "This is an exome, so each gene is judged on the {} coding exons of these genes in step \
             16b's exon table, not on its whole body: a capture leaves the introns unread. A gene \
             with no coding exon in that table is listed as not assessed on an exome. An exon \
             outside the capture kit's targets counts as not read. {}",
            d.at("exons_checked")?.text()?,
            exon_caveat(d)?
        ));
    }
    let head = "The share counts every base of a gene, introns included, so a gene can pass while a \
                coding exon was not read";
    Ok(match d.get("exons_checked")? {
        Some(n) if n.num()? == 0.0 => format!(
            "{head}: the exon table from step 16b holds no coding exon of these genes, so no exon \
             was checked."
        ),
        Some(n) => format!(
            "{head}: the {} coding exons checked must pass too, and a gene with one that did not \
             is listed as not read with that exon named. {}",
            n.text()?,
            exon_caveat(d)?
        ),
        None => {
            format!("{head}: this run has no exon table from step 16b, so no exon was checked.")
        }
    })
}

/// The chrY genes the summary left out of the count, for a sample whose
/// sex chromosomes show no Y.
fn no_y_line(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let genes = super::clinvar::list_or_empty(d, "no_y_chromosome")?;
    if genes.is_empty() {
        return Ok(None);
    }
    let names = genes.iter().map(D::text).collect::<Result<Vec<_>, _>>()?;
    Ok(Some(format!(
        "Not counted ({}): the genes of the male-specific part of chrY. This sample's chrY depth \
         shows no Y chromosome, so there is nothing there to read: {}",
        names.len(),
        names.join(", ")
    )))
}

/// The lines of the text block and the card.
pub fn lines(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let min = d.at("min_share")?.num()?;
    let bases = if d.get("on_exons")?.is_some() {
        "coding-exon bases"
    } else {
        "bases"
    };
    let mut out = vec![format!(
        "{} of the {} hard-to-read genes of assets/callability_genes.tsv were read: {}% or more of their \
         {bases} had {} or more reads of mapping quality {} or more.",
        d.s("read")?,
        d.s("catalog_genes")?,
        format_cutoff(min),
        d.s("min_depth")?,
        d.s("min_mapq")?
    )];
    if let Some(line) = no_y_line(d)? {
        out.push(line);
    }
    out.push(introns_line(d)?);
    let nr = d.at("not_read")?.items()?;
    let listed = if nr.is_empty() {
        "none".to_owned()
    } else {
        nr.iter()
            .map(|g| gene(g, min))
            .collect::<Result<Vec<_>, _>>()?
            .join(", ")
    };
    out.push(format!(
        "Not read, and no other step calls them ({}): {listed}",
        nr.len()
    ));
    if let Some(c) = d.get("read_collapsed")? {
        let c = c.items()?;
        if !c.is_empty() {
            let names = c.iter().map(|g| g.text()).collect::<Result<Vec<_>, _>>()?;
            out.push(format!(
                "Read, but in a duplication GRCh38 holds as one copy ({}): {}. Reads of the other \
                 copies map here with high mapping quality, so passing the depth test does not show \
                 these genes were read reliably: a variant called in one may be a difference between \
                 the copies, and a real one may be missed at a low allele fraction.",
                names.len(),
                names.join(", ")
            ));
        }
    }
    let (mut ran, mut not_ran, mut unknown) = (Vec::new(), Vec::new(), Vec::new());
    for g in d.at("not_read_owned")?.items()? {
        let status = OwnerStatus::from_row(g.v);
        let group = match status {
            OwnerStatus::Ran => &mut ran,
            OwnerStatus::NotRun | OwnerStatus::NoCall | OwnerStatus::Earlier => &mut not_ran,
            OwnerStatus::Unknown => &mut unknown,
        };
        group.push(owned_gene(&g, min, status)?);
    }
    if !not_ran.is_empty() {
        out.push(format!(
            "Not read here, and the step that calls them gave no result in this run ({}): {}",
            not_ran.len(),
            not_ran.join(", ")
        ));
    }
    if !unknown.is_empty() {
        out.push(format!(
            "Not read here, dedicated caller status unknown ({}): {}",
            unknown.len(),
            unknown.join(", ")
        ));
    }
    if !ran.is_empty() {
        out.push(format!(
            "Not read here, called by a step of their own ({}): {}",
            ran.len(),
            ran.join(", ")
        ));
    }
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "callability", Some(TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = D::of(&s.section("callability"));
        w.extend(lines(&d)?.iter().map(|l| format!("  {l}")));
        w.push(format!("  {CALLABILITY_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// Red for a gene not read; gray, never green, for none: a gene that passed
/// can still hold an unread stretch, and genes off the catalog are not measured.
fn count_badge(n: usize) -> Inline {
    Inline::Badge(
        n.to_string(),
        if n > 0 { Colour::Red } else { Colour::Gray },
    )
}

/// The HTML report's card, when the step ran or failed.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("callability");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let d = D::of(&sec);
    let mut body = Vec::new();
    if sec.state.ran() {
        let not_read = d.at("not_read")?.len()?;
        body.push(Line::Stat(
            "Genes read".to_owned(),
            Inline::Text(format!("{} of {}", d.s("read")?, d.s("catalog_genes")?)),
        ));
        body.push(Line::Stat(
            "Not read, no other caller".to_owned(),
            count_badge(not_read),
        ));
        let no_y = super::clinvar::list_or_empty(&d, "no_y_chromosome")?.len();
        if no_y > 0 {
            body.push(Line::Stat(
                "Not counted, no Y chromosome".to_owned(),
                Inline::Text(format!("{no_y} chrY genes")),
            ));
        }
        let owned = d.at("not_read_owned")?.items()?;
        let counts = OwnerCounts::from_rows(owned.iter().map(|g| g.v));
        if counts.ran + counts.no_result > 0 {
            body.push(Line::Stat(
                "Not read, their own step gave no result".to_owned(),
                count_badge(counts.no_result),
            ));
        }
        if counts.unknown > 0 {
            body.push(Line::Stat(
                "Not read here, dedicated caller status unknown".to_owned(),
                Inline::Badge(counts.unknown.to_string(), Colour::Gray),
            ));
        }
        body.extend(lines(&d)?.into_iter().map(Line::Note));
    }
    let card = html::card(
        &sec,
        Card {
            title: TITLE.to_owned(),
            caveats: vec![CALLABILITY_NOTE],
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
