//! Step 06's cDNA marks, shown in the ClinVar block of both reports: the
//! read check of each hit (alt reads clipped at an exon edge) and the hits at a
//! known lab-construct site. The scan of every exon for reads that jump from
//! one exon to the next is `sections::cdna_scan`.

use pycompat::json::Value;

use crate::model::Malformed;
use crate::sections::clinvar::D;

/// The caveats of the hits at a known lab-construct site, each once after the
/// hits it is about: a hit that the read check flagged has another one. Both
/// reports and the live page say these lines. Every hit counts, also one that
/// the table leaves out.
pub fn construct_lines<'a>(hits: impl IntoIterator<Item = &'a Value>) -> Vec<String> {
    let mut said: Vec<(String, Vec<String>)> = Vec::new();
    for h in hits {
        let ev = og_caveat::ClinvarHit::from_summary_row(h);
        let caveats = og_caveat::clinvar_hit_active_caveats(&ev, &og_caveat::Context::default());
        for caveat in caveats.into_texts() {
            let cell = |key| D::new(h, "hit").s(key).unwrap_or_default();
            let hit = format!(
                "{} {}:{} {}>{}",
                cell("gene"),
                cell("chrom"),
                cell("pos"),
                cell("ref"),
                cell("alt")
            );
            match said.iter_mut().find(|(text, _)| *text == caveat) {
                Some((_, named)) => named.push(hit),
                None => said.push((caveat, vec![hit])),
            }
        }
    }
    said.into_iter()
        .map(|(caveat, named)| format!("Known lab-construct site: {}. {caveat}", named.join("; ")))
        .collect()
}

/// Step 06's read check of one ClinVar (or CPSR) hit. A hit at a known
/// construct site always shows its read counts when they were measured.
pub fn cdna_text(h: &D<'_>) -> Result<String, Malformed> {
    let c = h.at("cdna")?;
    let counts = format!(
        "{} of {} alt reads and {} of {} ref reads clipped at an exon edge",
        c.s("alt_clipped")?,
        c.s("alt_reads")?,
        c.s("ref_clipped")?,
        c.s("ref_reads")?
    );
    let site = match c.opt("construct")? {
        Some(x) => format!("known lab-construct site ({}): ", x.text()?),
        None => String::new(),
    };
    let check = c.at("check")?;
    if check.is("flagged") {
        return Ok(format!("{site}{} ({counts})", c.s("note")?));
    }
    if check.is("clear") {
        return Ok(if site.is_empty() {
            "clear".to_owned()
        } else {
            format!(
                "{site}clear at the exon-edge clipping test, which does not rule out construct DNA ({counts})"
            )
        });
    }
    let note = c.at("note")?;
    let mut out = format!("{site}not checked");
    if note.truthy() {
        out += &format!(": {}", note.text()?);
    }
    let measured = c.get("alt_reads")?.is_some_and(|x| !x.is_none());
    if !site.is_empty() && measured {
        out += &format!(" ({counts})");
    }
    Ok(out)
}

/// Said of one hit whose reads the check did not look at. The ClinVar
/// section gives the reason.
pub const NOT_CHECKED: &str = "reads not checked for spliced cDNA";

/// [`NOT_CHECKED`] for a row of the ACMG or carrier card, else `""`. A row
/// from before the field says nothing: whether the check ran is then in the
/// ClinVar section only.
pub fn unchecked_mark(row: &D<'_>) -> Result<String, Malformed> {
    Ok(match row.opt("cdna_check")? {
        Some(state) if state.is("not_checked") => format!("; {NOT_CHECKED}"),
        _ => String::new(),
    })
}

/// A read-check table that is missing or cannot be used, said once for the
/// section, so neither looks like a check that flagged nothing. A summary
/// without the reason (an older one) has no `cdna_flagged` when the table was
/// missing.
pub fn table_note(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let why = d.opt("cdna_unread")?.map(|why| why.text()).transpose()?;
    if d.has("cdna_flagged") {
        return Ok(why.map(|why| {
            format!(
                "cDNA read check: {why}. A hit without a flag was not checked. Run step 06 again."
            )
        }));
    }
    if !d.flag("hits")? {
        return Ok(None);
    }
    let why = why.unwrap_or_else(|| "no read-check table".to_owned());
    Ok(Some(format!(
        "cDNA read check: {why}. No hit was checked. Run step 06 again."
    )))
}

/// How many of the CPSR rows were not checked against the reads, `None` when
/// each one was. Only `clear` and `flagged` say that a row was checked.
pub fn unchecked_rows(rows: &[D<'_>]) -> Result<Option<String>, Malformed> {
    let mut n = 0;
    for x in rows {
        let checked = match x.opt("cdna")? {
            Some(c) => c
                .opt("check")?
                .is_some_and(|c| c.is("clear") || c.is("flagged")),
            None => false,
        };
        n += usize::from(!checked);
    }
    Ok((n > 0).then(|| {
        format!(
            "{n} of {} P/LP rows were not checked against the reads for spliced cDNA",
            rows.len()
        )
    }))
}

/// The hits at a known lab-construct site below the first `shown`: both
/// reports print them too, so every hit the overview counts has a row.
pub fn construct_past_cap<'a>(hits: &[D<'a>], shown: usize) -> Result<Vec<D<'a>>, Malformed> {
    let mut out = Vec::new();
    for h in hits.iter().skip(shown) {
        let site = match h.opt("cdna")? {
            Some(c) => c.flag("construct")?,
            None => false,
        };
        if site {
            out.push(h.clone());
        }
    }
    Ok(out)
}

/// One such hit as a line.
pub fn construct_past_cap_text(h: &D<'_>) -> Result<String, Malformed> {
    Ok(format!(
        "{} {}:{} {}>{} {}: {}",
        h.s("gene")?,
        h.s("chrom")?,
        h.s("pos")?,
        h.s("ref")?,
        h.s("alt")?,
        h.s("genotype")?,
        cdna_text(h)?
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sections::{acmg_sf, carrier};
    use pycompat::json::loads;

    /// The ACMG and carrier rows of a hit no one checked say so. A checked hit
    /// and a row from before the field read as they did.
    #[test]
    fn the_acmg_and_carrier_rows_say_when_the_reads_were_not_checked() {
        let said = |check: &str| {
            let row = format!(
                r#"{{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"chr7:117559590 A>G","genotype":"het","significance":"Pathogenic"{check}}}"#
            );
            let sf = loads(&format!(r#"{{"clinvar_hits":[{row}],"high_impact":[]}}"#)).unwrap();
            let list = loads(&format!(
                r#"{{"genes_on_list":3,"carriers":[{row}],"set_aside":[]}}"#
            ))
            .unwrap();
            let why = acmg_sf::rows(&D::new(&sf, "acmg_sf"), false).unwrap()[0]
                .3
                .clone();
            [
                why,
                carrier::lines(&D::new(&list, "carrier"), &[]).unwrap()[1].clone(),
            ]
        };
        let old = said("");
        assert_eq!(said(r#","cdna_check":"clear""#), old);
        let unchecked = said(r#","cdna_check":"not_checked","cdna_note":"no BAM""#);
        for (now, before) in unchecked.iter().zip(&old) {
            assert!(!before.contains(NOT_CHECKED), "{before}");
            assert_eq!(now.replacen(&format!("; {NOT_CHECKED}"), "", 1), *before);
            assert!(now.contains(NOT_CHECKED), "{now}");
        }
    }

    /// A missing table is said once, only when there are hits. A summary from
    /// before the reason was written says it too.
    #[test]
    fn a_missing_table_is_said_when_there_are_hits() {
        let note = |section: &str| {
            let d = loads(section).unwrap();
            table_note(&D::new(&d, "clinvar")).unwrap()
        };
        assert_eq!(note(r#"{"hits":[]}"#), None);
        assert_eq!(note(r#"{"hits":[{}],"cdna_flagged":0}"#), None);
        assert_eq!(
            note(r#"{"hits":[{}]}"#).unwrap(),
            "cDNA read check: no read-check table. No hit was checked. Run step 06 again."
        );
        assert!(
            note(r#"{"hits":[],"cdna_flagged":0,"cdna_unread":"the read-check table is empty"}"#)
                .unwrap()
                .contains("the read-check table is empty")
        );
    }
}
