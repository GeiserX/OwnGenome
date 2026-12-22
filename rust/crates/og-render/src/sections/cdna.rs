//! Step 06's cDNA marks, shown in the ClinVar block of both reports: the
//! read check of each hit (alt reads clipped at an exon edge) and the hits at a
//! known lab-construct site. The scan of every exon for reads that jump from
//! one exon to the next is `sections::cdna_scan`.

use crate::model::Malformed;
use crate::sections::clinvar::D;

/// Said once beside the construct mark in both reports, as step 06's log
/// says it (`og-bam` cdna.rs): a real carrier of a founder allele such as
/// LRRK2 G2019S is far more common than a sample with construct DNA in it.
pub const CONSTRUCT_CAVEAT: &str = "Lab constructs carry these alleles, but so do real carriers, and in a person's own genome a real carrier is much more likely. The mark means check the reads, not doubt the call.";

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

/// A read-check table that is there but cannot be used: said once for the
/// section, so a damaged file does not look like a check that never ran
/// (no table) or like a check that flagged nothing.
pub fn damaged_table(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let why = match d.opt("cdna_unread")? {
        Some(why) if d.has("cdna_flagged") => why.text()?,
        _ => return Ok(None),
    };
    Ok(Some(format!(
        "cDNA read check: {why}. A hit without a flag was not checked. Run step 06 again."
    )))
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
