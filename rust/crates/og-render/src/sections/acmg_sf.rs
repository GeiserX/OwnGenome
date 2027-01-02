//! Step 23's clinical filter and the ACMG secondary-findings tier: the
//! counts of the filtered variants, then each SF gene's verdict by its
//! reporting rule (`assets/acmg_sf.tsv`): the ClinVar P/LP hits and class
//! 4/5 SVs it reports, predictions for review, and excluded variants with
//! their reasons. The evidence comes from the
//! summary as `og summary collect` wrote it.
//!
//! Each row also carries the marks the collector writes when they apply:
//! the condition ClinVar names for the hit, and whether it is another
//! disease than the one ACMG lists the gene for; the loss-of-function
//! mechanism note; the TTN and LMNA rule condition; a HIGH-impact call
//! with nothing to judge it by; and the pair word of a recessive gene with
//! its phase and note. A summary without those keys prints the rows as
//! before. A run whose step 23 wrote no readable clinical VCF has no
//! `clinical.acmg_sf`; its card is then `sections.acmg_sf`, built from
//! step 6 alone, and says the HIGH-impact source was not checked.

use og_summary::collect::acmg::saved_assessment_needs_review;
use og_summary::collect::group_c;
use pycompat::fmt::ljust;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, Summary, Table,
};
use crate::notes::{ACMG_NOTE, ACMG_SV_GENES};
use crate::sections::annotsv::unknown_reason;
use crate::sections::cdna::unchecked_mark;
use crate::sections::clinvar::{D, viewer_of};
use crate::{html, text};

/// One row of the SF table: gene, variant, genotype, evidence.
pub type Row = (String, String, String, String);

/// The HIGH-impact records counted as rare: neither a weak call nor of
/// unknown frequency (a summary written before those marks counts every
/// record).
pub fn high_rare(sf: &D<'_>) -> Result<String, Malformed> {
    let all = sf.at("high_impact")?.len()?;
    match sf.get("high_impact_rare")? {
        Some(n) => n.text(),
        None => Ok(all.to_string()),
    }
}

/// The HIGH-impact records listed but not counted as rare.
pub fn high_apart(sf: &D<'_>) -> Result<String, Malformed> {
    let mut parts = Vec::new();
    if let Some(n) = sf.opt("high_impact_weak")? {
        parts.push(format!("{} weak call(s)", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_frequency_unknown")? {
        parts.push(format!("{} of unknown frequency", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_unverified")? {
        let label = if let Some(apart) = sf.opt("not_reported")?
            && apart
                .items()?
                .iter()
                .any(|row| row.has("call_evidence") && row.has("call_unverified"))
        {
            "with neither genotype quality nor read depth"
        } else {
            "with no GQ, DP or AD to judge the call"
        };
        parts.push(format!("{} {label}", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_partial")? {
        parts.push(format!("{} with a partially called genotype", n.text()?));
    }
    Ok(if parts.is_empty() {
        String::new()
    } else {
        format!(" (listed apart: {})", parts.join(", "))
    })
}

/// The mark of a stop-gain or frameshift in the transcript's last exon.
const LAST_EXON: &str = "in the last exon: it may escape nonsense-mediated decay, so loss of \
    function is not certain";

/// The marks of one HIGH-impact record (unknown frequency, weak call), each
/// after `lead`; `""` for a rare record with a sound call.
pub fn high_marks(x: &D<'_>, lead: &str) -> Result<String, Malformed> {
    let mut marks = Vec::new();
    if let Some(id) = x.opt("transcript_id")? {
        marks.push(format!("{} ({})", id.text()?, x.s("transcript")?));
    }
    if x.flag("frequency_unknown")? {
        // VEP has no frequency for an allele gnomAD lacks: such a record
        // can be very rare or private, or an artefact.
        marks.push(
            "no population frequency from VEP (may be very rare or private, or an artefact), not counted as rare"
                .to_owned(),
        );
    }
    if x.flag("weak_call")? {
        marks.push(format!(
            "weak call ({}): check the reads",
            x.s_or_none("call_note")?
        ));
    }
    if x.flag("call_unverified")? {
        marks.push("no GQ, DP or AD to judge the call, not counted as rare".to_owned());
    }
    if x.flag("partial_genotype")? {
        marks.push("alternate allele observed with an unread copy".to_owned());
    }
    if x.flag("last_exon")? {
        marks.push(LAST_EXON.to_owned());
    }
    if marks.is_empty() {
        return Ok(String::new());
    }
    let close = if lead.ends_with('(') { ")" } else { "" };
    Ok(format!("{lead}{}{close}", marks.join("; ")))
}

/// What the collector says when an unclear phase or copy-number check sits
/// on a row whose gene rule counts one variant: the check does not decide
/// that finding.
pub const UNRESOLVED_NOT_NEEDED: &str = "phase and copy number here are not resolved, which \
    this gene's one-variant rule does not need";

/// Whether a row's "unclear" is the collector's own phase or copy-number
/// check (a saved `unclear` outcome) on a gene whose Table 1 rule counts
/// one variant, the rules `og_summary`'s `saved_assessment_needs_review`
/// treats as single-allele.
fn unclear_check_only(x: &D<'_>) -> Result<bool, Malformed> {
    let one_variant = x.get("rule")?.is_some_and(|r| {
        [
            "All P and LP",
            "All P and LP (See text)",
            "All hemi, het, homozygous P and LP",
        ]
        .iter()
        .any(|rule| r.is(rule))
    });
    let saved_unclear = x
        .get("clinical_assessment")?
        .and_then(|a| a.get("outcome").ok().flatten())
        .is_some_and(|o| o.is("unclear"));
    Ok(one_variant && saved_unclear)
}

/// Kept beside each allele and separate from its classification, quality and
/// count. Earlier summaries may have the gene but no read depths.
pub fn origin_detail(x: &D<'_>) -> Result<String, Malformed> {
    if !x.flag("origin_unresolved")?
        && !og_summary::collect::acmg::clonal_gene(&x.s_or("gene", "")?)
    {
        return Ok(String::new());
    }
    // `get`, not `opt`: a fraction of 0 is a reading.
    let fraction = x
        .get("allele_fraction")?
        .filter(|f| !matches!(f.v, pycompat::json::Value::Null));
    let measured = match (fraction, x.opt("fraction_source")?) {
        (Some(fraction), Some(source)) => Some((fraction.num()?, source.text()?)),
        _ => None,
    };
    Ok(og_summary::collect::acmg::origin_description(
        measured
            .as_ref()
            .map(|(value, source)| (*value, source.as_str())),
    ))
}

pub fn origin_note(x: &D<'_>) -> Result<String, Malformed> {
    let note = origin_detail(x)?;
    Ok(if note.is_empty() {
        note
    } else {
        format!("; {note}")
    })
}

/// The severity, rule, rule condition, mechanism, shared-gene and two-hit
/// notes of a row, then the pair word of a recessive gene with its phase and note.
/// The files the collector could not read are named apart as data gaps,
/// so they never read as evidence about the variant. `counted`: the gene's
/// rule counts the row, so an unclear phase or copy-number check is not
/// its result.
fn extra(x: &D<'_>, assessment: bool, counted: bool) -> Result<String, Malformed> {
    let mut out = String::new();
    for k in ["rule_note", "rule_condition", "mechanism_note", "gene_note"] {
        if let Some(v) = x.opt(k)? {
            out += &format!("; {}", v.text()?);
        }
    }
    if assessment && let Some((meaning, witness)) = og_summary::collect::phase::interpretation(x.v)
    {
        if counted && meaning == og_summary::collect::phase::UNCLEAR && unclear_check_only(x)? {
            out += &format!("; {UNRESOLVED_NOT_NEEDED}");
        } else {
            out += &format!("; {meaning}");
        }
        if !witness.is_empty() {
            out += &format!(" ({})", witness.join(" and "));
        }
    }
    let evidence = super::two_hits::evidence_notes(x)?;
    if !evidence.is_empty() {
        out += &format!(" (data gaps, not evidence about this variant: {evidence})");
    }
    Ok(out)
}

/// The disease ACMG lists a row's gene for, as [`row_conditions`] gives it.
fn listed_note(gene: &str, listed: Option<&str>) -> String {
    listed.map_or_else(String::new, |p| format!("; ACMG lists {gene} for {p}"))
}

/// The condition ClinVar names for a hit, then the disease ACMG lists the
/// gene for, or the mark when the two are different diseases.
fn condition(x: &D<'_>, listed: Option<&str>) -> Result<String, Malformed> {
    let gene = x.s("gene")?;
    let Some(c) = x.opt("clinvar_condition")? else {
        return Ok(listed_note(&gene, listed));
    };
    let mut out = format!("; ClinVar condition: {}", c.text()?);
    if !x.flag("condition_not_acmg")? {
        out += &listed_note(&gene, listed);
    } else {
        let listed = listed.map_or_else(String::new, |p| format!(" ({p})"));
        out += &format!(
            ", not the disease ACMG lists {gene} for{listed}: check which disease the variant was \
             reported for"
        );
    }
    Ok(out)
}

/// The disease ACMG lists `gene` for, from the first row of the gene that
/// carries it (`acmg_phenotype`, on every row the collector writes now),
/// else from `assets/acmg_sf.tsv` (the copy built into og): a summary
/// written before every row carried it, or a row without it, still names
/// the disease.
pub fn listed_condition(sf: &D<'_>, gene: &str) -> Result<Option<String>, Malformed> {
    for k in ["clinvar_hits", "high_impact", "structural"] {
        let Some(list) = sf.get(k)? else { continue };
        if !matches!(list.v, pycompat::json::Value::Array(_)) {
            continue;
        }
        for x in list.items()? {
            if x.get("gene")?.is_some_and(|g| g.is(gene))
                && let Some(p) = x.opt("acmg_phenotype")?
            {
                return Ok(Some(p.text()?));
            }
        }
    }
    Ok(og_summary::secondary_findings::listed_phenotype(gene).map(str::to_owned))
}

/// The disease one row is shown under: its own `acmg_phenotype`; else, for a
/// row of KCNH2 or KCNQ1 (long or short QT), what its own conditions say,
/// never another row's disease; else [`listed_condition`].
fn row_condition(sf: &D<'_>, x: &D<'_>) -> Result<Option<String>, Malformed> {
    if let Some(p) = x.opt("acmg_phenotype")? {
        return Ok(Some(p.text()?));
    }
    let gene = x.s("gene")?;
    let names = match x.opt("clinvar_condition")? {
        Some(c) => c.text()?,
        None => String::new(),
    };
    let ids = match x.opt("clinvar_condition_ids")? {
        Some(ids) => ids
            .items()?
            .iter()
            .map(|id| id.text())
            .collect::<Result<_, _>>()?,
        None => Vec::new(),
    };
    match og_summary::collect::acmg::saved_qt_phenotype(&gene, &names, ids) {
        Some(p) => Ok(Some(p)),
        None => listed_condition(sf, &gene),
    }
}

/// The disease each row of [`rows`] is shown under, in the same order. Two
/// hits in one gene can differ (short and long QT in KCNH2 or KCNQ1).
pub fn row_conditions(sf: &D<'_>) -> Result<Vec<Option<String>>, Malformed> {
    let mut out = Vec::new();
    for k in ["clinvar_hits", "high_impact"] {
        for x in sf.at(k)?.items()? {
            out.push(row_condition(sf, &x)?);
        }
    }
    if let Some(sv) = sf.get("structural")? {
        for x in sv.items()? {
            out.push(row_condition(sf, &x)?);
        }
    }
    Ok(out)
}

/// The opening sentence of a secondary finding, in plain words: what the
/// gene is, why it is reported, and what the result is not. `counted` is
/// false for a row whose call or frequency needs checking first (see
/// [`counted`]). The list's name,
/// its version and the ClinVar class stay in the evidence rows.
pub fn lede(gene: &str, condition: Option<&str>, counted: bool) -> String {
    let health = match condition {
        Some(c) => format!("a change there can matter for health ({c})"),
        None => "a change there can matter for health".to_owned(),
    };
    let found = if counted {
        "This genome has a change there that the gene's reporting rule counts. Such a change \
         raises the chance of the disease, but many people who have one never develop it: \
         how often they do depends on the gene, the variant and sometimes sex."
    } else {
        "This genome may have a change there that counts. The evidence needs checking first."
    };
    let caution = if og_summary::collect::acmg::clonal_gene(gene) {
        " The origin of this finding is unresolved. An inherited change and an acquired blood clone can look alike in this sample. A clinical laboratory can advise on confirmation before assessing family risk."
    } else {
        ""
    };
    format!(
        "{gene} is one of the genes doctors report even when nobody looked for it, because \
         {health}. {found}{caution} This is a research result, not a diagnosis: a certified laboratory \
         confirms it before anyone acts on it."
    )
}

fn clinvar_row_counted(row: &D<'_>) -> Result<bool, Malformed> {
    Ok(!row.flag("low_confidence")?
        && !row.flag("condition_not_acmg")?
        && !row.get("genotype")?.is_some_and(|gt| gt.is("unknown"))
        && row.opt("rule_condition")?.is_none()
        && !saved_assessment_needs_review(row.v))
}

/// Whether the gene's rule counts each row of [`rows`], in the same order.
/// Predictions, ClinVar hits with unresolved call or rule evidence and SVs
/// of a table in doubt ([`structural_doubt`]) go to review. Older summaries
/// may still store an open rule condition on a row in the ClinVar list.
pub fn counted(sf: &D<'_>) -> Result<Vec<bool>, Malformed> {
    let mut out = Vec::new();
    for x in sf.at("clinvar_hits")?.items()? {
        out.push(clinvar_row_counted(&x)?);
    }
    out.extend(std::iter::repeat_n(false, sf.at("high_impact")?.len()?));
    if let Some(sv) = sf.get("structural")? {
        out.extend(std::iter::repeat_n(
            structural_doubt(sf)?.is_none(),
            sv.len()?,
        ));
    }
    Ok(out)
}

/// Why the class 4 and 5 SVs of the card may be from an earlier run
/// (og-summary's `annotsv_screen`): each is then a finding to review.
pub fn structural_doubt(sf: &D<'_>) -> Result<Option<String>, Malformed> {
    let note = sf.opt("structural_note")?.map(|n| n.text()).transpose()?;
    Ok(note.filter(|n| n.ends_with(group_c::EARLIER_RUN)))
}

/// The card's label when step 23's HIGH-impact source was not read.
pub const CLINVAR_ONLY: &str = "ClinVar only, HIGH-impact not checked";

/// Whether the card holds the ClinVar hits and SVs only: step 23 left no
/// readable clinical VCF (`high_impact_checked: false`). A summary written
/// before the key reads as checked.
pub fn clinvar_only(sf: &D<'_>) -> Result<bool, Malformed> {
    Ok(sf
        .get("high_impact_checked")?
        .is_some_and(|c| matches!(c.v, pycompat::json::Value::Bool(false))))
}

/// Whether step 22's consensus ran, as the AnnotSV section says: then an
/// SV whose support is not known is one the consensus cannot tell.
pub fn consensus_ran(s: &Summary) -> Result<bool, Malformed> {
    let sec = s.section("annotsv");
    let d = D::of(&sec);
    if d.is_none() {
        return Ok(false);
    }
    d.flag("consensus")
}

/// The secondary findings as rows, the same in both reports: ClinVar hits,
/// rare HIGH-impact records, then class 4 and 5 SVs. `consensus` is
/// [`consensus_ran`].
pub fn rows(sf: &D<'_>, consensus: bool) -> Result<Vec<Row>, Malformed> {
    let mut out = Vec::new();
    let mut conditions = row_conditions(sf)?.into_iter();
    let mut listed = || conditions.next().flatten();
    for x in sf.at("clinvar_hits")?.items()? {
        let counted = clinvar_row_counted(&x)?;
        let low = if x.flag("low_confidence")? {
            "; low-confidence call: check the reads"
        } else {
            ""
        };
        out.push((
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            format!(
                "ClinVar {}{low}{}{}{}{}{}",
                x.at("significance")?.string()?,
                super::carrier::neighbour(&x)?,
                unchecked_mark(&x)?,
                condition(&x, listed().as_deref())?,
                extra(&x, true, counted)?,
                origin_note(&x)?
            ),
        ));
    }
    for x in sf.at("high_impact")?.items()? {
        out.push((
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            format!(
                "VEP prediction for review: {}{}{}{}{}",
                x.at("consequence")?.string()?,
                listed_note(&x.s("gene")?, listed().as_deref()),
                high_marks(&x, "; ")?,
                extra(&x, false, false)?,
                origin_note(&x)?
            ),
        ));
    }
    if let Some(sv) = sf.get("structural")? {
        let doubt = structural_doubt(sf)?;
        let review = doubt
            .as_ref()
            .map_or_else(String::new, |why| format!("; for review: {why}"));
        for x in sv.items()? {
            let support = x.at("support")?;
            let support = if support.is_none() {
                format!("caller support not known ({})", unknown_reason(consensus))
            } else if support.is_num(1) {
                format!("single caller ({})", x.s("caller")?)
            } else {
                format!("{} callers", support.text()?)
            };
            let via = match x.opt("via")? {
                Some(v) => format!("; through {}", v.text()?),
                None => String::new(),
            };
            out.push((
                x.s("gene")?,
                x.s("variant")?,
                ".".to_owned(),
                format!(
                    "AnnotSV class {}, {support}{via}{}{}{review}",
                    x.s("acmg_class")?,
                    listed_note(&x.s("gene")?, listed().as_deref()),
                    extra(&x, true, doubt.is_none())?
                ),
            ));
        }
    }
    Ok(out)
}

/// The variants in SF genes the gene's rule does not report, or why no
/// rule could be applied.
pub fn apart_lines(sf: &D<'_>) -> Result<Vec<String>, Malformed> {
    if sf.flag("unavailable")? {
        return Ok(vec![format!(
            "Secondary findings: not assessed, {}",
            sf.s("unavailable")?
        )]);
    }
    let mut out = Vec::new();
    if let Some(note) = sf.opt("structural_note")? {
        out.push(note.text()?);
    }
    if let Some(nr) = sf.get("not_reported")? {
        for x in nr.items()? {
            let gt = match x.opt("genotype")? {
                Some(g) => g.text()?,
                None => ".".to_owned(),
            };
            let held = match x.opt("call_evidence")? {
                Some(held) => Some(held.text()?),
                None => None,
            };
            let reason = if let Some(condition) = x.opt("rule_condition")? {
                let condition = condition.text()?;
                // A severity reason saved beside a rule condition stays visible.
                let saved = match x.opt("severity")? {
                    Some(_) => x.s("reason")?,
                    None => condition.clone(),
                };
                if saved == condition {
                    condition
                } else {
                    format!("{condition}; {saved}")
                }
            } else if held.is_some() {
                // A held call keeps the collector's reason, not a phase fallback.
                x.s("reason")?
            } else {
                og_summary::collect::phase::interpretation(x.v)
                    .map_or_else(|| x.s("reason"), |(meaning, _)| Ok(meaning.to_owned()))?
            };
            // Keep the confirmation hold beside a distinct interpretation reason.
            let reason = match held {
                Some(held) if held != reason => format!("{reason}; {held}"),
                _ => reason,
            };
            let mut reason = reason;
            for k in ["mechanism_note", "gene_note"] {
                if let Some(note) = x.opt(k)? {
                    reason += &format!("; {}", note.text()?);
                }
            }
            let reason = if x.flag("last_exon")? {
                format!("{reason}; {LAST_EXON}")
            } else {
                reason
            };
            let reason = format!("{reason}{}", super::carrier::neighbour(&x)?);
            let evidence = super::two_hits::evidence_notes(&x)?;
            let evidence = if evidence.is_empty() {
                String::new()
            } else {
                format!(" (data gaps, not evidence about this variant: {evidence})")
            };
            out.push(format!(
                "{} {} {gt} ({}): not reported, {}{evidence}{}",
                x.s("gene")?,
                x.s("variant")?,
                x.s("source")?,
                reason,
                if x.s("source")? == "AnnotSV" {
                    String::new()
                } else {
                    origin_note(&x)?
                }
            ));
        }
    }
    if let Some(n) = sf.opt("two_hit_note")? {
        out.push(n.text()?);
    }
    Ok(out)
}

/// The card of `sections.acmg_sf`, built from step 6 alone, when the
/// clinical section holds none (step 23 did not run, failed, or wrote no
/// readable clinical VCF). `None` when the clinical section holds the card
/// or the section did not run.
pub fn standalone(s: &Summary) -> Result<Option<Section<'_>>, Malformed> {
    let clinical = s.section("clinical");
    if clinical.state.ran() && D::of(&clinical).opt("acmg_sf")?.is_some() {
        return Ok(None);
    }
    let sec = s.section("acmg_sf");
    Ok((sec.state.ran() && D::of(&sec).truthy()).then_some(sec))
}

/// The clinical-filter card, with the same standalone fallback as reports.
pub fn selected(s: &Summary) -> Result<Option<D<'_>>, Malformed> {
    let clinical = s.section("clinical");
    if clinical.state.ran()
        && let Some(card) = D::of(&clinical).opt("acmg_sf")?
    {
        return Ok(Some(card));
    }
    Ok(standalone(s)?.as_ref().map(D::of))
}

/// The reportable ClinVar P/LP count and a suffix for findings under review.
pub fn clinvar_count(sf: &D<'_>) -> Result<(usize, String), Malformed> {
    let mut reported = 0;
    let mut saved = 0;
    let mut review = 0;
    for row in sf.at("clinvar_hits")?.items()? {
        if clinvar_row_counted(&row)? {
            reported += 1;
        } else if saved_assessment_needs_review(row.v) {
            saved += 1;
        } else {
            review += 1;
        }
    }
    let mut suffix = String::new();
    if saved > 0 {
        suffix.push_str(&format!(", {saved} saved findings need reassessment"));
    }
    if review > 0 {
        suffix.push_str(&format!(", {review} findings need review"));
    }
    Ok((reported, suffix))
}

/// The text lines of the SF tier, indented as the clinical block indents
/// them.
fn sf_text(sf: &D<'_>, s: &Summary) -> Result<Vec<String>, Malformed> {
    if sf.flag("unavailable")? {
        return Ok(vec![format!("  {}", apart_lines(sf)?[0])]);
    }
    let only = clinvar_only(sf)?;
    let label = if only {
        format!("; {CLINVAR_ONLY}")
    } else {
        String::new()
    };
    let (clinvar, suffix) = clinvar_count(sf)?;
    let mut line = format!(
        "  Secondary-findings genes ({}, {} genes{label}): {clinvar} ClinVar P/LP{suffix}",
        sf.s("version")?,
        sf.s_or("genes_on_list", "?")?,
    );
    if !only {
        line += &format!(
            ", {} rare HIGH-impact predictions for review{}",
            high_rare(sf)?,
            high_apart(sf)?
        );
    }
    if sf.flag("structural_checked")? {
        // A note beside a checked count is AnnotSV's incomplete
        // classification (the count is of the SVs it gave a class) or a
        // table that may be from an earlier run.
        let of = match sf.opt("structural_note")? {
            None => "",
            Some(_) if structural_doubt(sf)?.is_some() => {
                " in a table that may be from an earlier run"
            }
            Some(_) => " among the SVs AnnotSV gave a class",
        };
        line += &format!(
            ", {} class 4/5 SV(s){of} (screened only in {ACMG_SV_GENES})",
            sf.at("structural")?.len()?
        );
    }
    if let Some(nr) = sf.opt("not_reported")? {
        let label = if nr.items()?.iter().any(|row| row.has("call_evidence")) {
            "listed separately for review"
        } else {
            "not reported by the gene's rule"
        };
        line += &format!(", {} {label}", nr.len()?);
    }
    let mut w = vec![line];
    for (g, v, z, ev) in rows(sf, consensus_ran(s)?)? {
        w.push(format!("    {} {v}  {z}  {ev}", ljust(&g, 8)));
    }
    for line in apart_lines(sf)? {
        w.push(format!("    {line}"));
    }
    if let Some(n) = sf.opt("high_impact_note")? {
        w.push(format!("    {}", n.text()?));
    }
    w.push(format!("    {ACMG_NOTE}"));
    Ok(w)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "clinical", Some("Clinical Variant Filter"))? else {
        // No clinical section at all: the card from step 6 alone, under its
        // own heading.
        let Some(sec) = standalone(s)? else {
            return Ok(Vec::new());
        };
        let Some(head) = text::head(s, "acmg_sf", Some("Secondary-Findings Genes"))? else {
            return Ok(Vec::new());
        };
        let mut w = head.lines;
        w.extend(sf_text(&D::of(&sec), s)?);
        w.push(String::new());
        return Ok(w);
    };
    let mut w = head.lines;
    if !head.ran {
        if let Some(sec) = standalone(s)? {
            w.extend(sf_text(&D::of(&sec), s)?);
            w.push(String::new());
        }
        return Ok(w);
    }
    let d = D::of(&s.section("clinical"));
    let genes = if d.has("genes") {
        format!(" in {} genes", d.s("genes")?)
    } else {
        String::new()
    };
    w.push(format!("  Clinical variants: {}{genes}", d.s("variants")?));
    if let Some(by) = d.opt("by_impact")? {
        let mut pairs = by.pairs()?;
        pairs.sort_by(|a, b| a.0.cmp(b.0));
        let parts: Vec<String> = pairs
            .iter()
            .map(|(k, v)| Ok(format!("{k} {}", v.text()?)))
            .collect::<Result<_, Malformed>>()?;
        w.push(format!("  By impact: {}", parts.join(", ")));
    }
    if d.has("frequency_unknown") {
        w.push(format!(
            "  No population frequency (may be very rare; not counted as rare): {}",
            d.s("frequency_unknown")?
        ));
    }
    if d.has("weak_calls") {
        match call_check(&d)? {
            CallCheck::None => w.push(format!("  {NOT_CHECKED}")),
            CallCheck::Some(unverified) => {
                w.push(format!(
                    "  Weak genotype calls (check the reads): {}",
                    d.s("weak_calls")?
                ));
                if let Some(n) = unverified {
                    w.push(format!("  {UNVERIFIED}: {n}"));
                }
            }
        }
    }
    if let Some(sf) = d.opt("acmg_sf")? {
        w.extend(sf_text(&sf, s)?);
    } else if let Some(sec) = standalone(s)? {
        w.extend(sf_text(&D::of(&sec), s)?);
    }
    w.push(String::new());
    Ok(w)
}

/// Step 23 marks a call with no GQ, DP or AD (an array or a GT-only VCF), or
/// with a partial genotype (1/.),
/// `unknown`: it was never checked, so a weak count of 0 says nothing.
const NOT_CHECKED: &str = "Genotype quality not checked: no GQ, DP or AD, or a partial genotype";
const UNVERIFIED: &str = "Unverified genotype calls (no GQ, DP or AD, or a partial genotype)";

enum CallCheck {
    /// No call of the table could be checked.
    None,
    /// Some or all were; the count of the unverified ones, if any.
    Some(Option<String>),
}

fn call_check(d: &D<'_>) -> Result<CallCheck, Malformed> {
    let Some(unverified) = d.opt("unverified_calls")? else {
        return Ok(CallCheck::Some(None));
    };
    let unverified = unverified.text()?;
    if d.has("variants") && d.s("variants")? == unverified {
        return Ok(CallCheck::None);
    }
    Ok(CallCheck::Some(Some(unverified)))
}

/// The counts card, always there; a stat's missing count prints `None`.
fn counts_card(d: &D<'_>) -> Result<Card, Malformed> {
    let stat = |label: String, v: String| Line::Stat(label, Inline::Text(v));
    let mut body = vec![stat(
        "Total interesting variants".to_owned(),
        d.s_or_none("variants")?,
    )];
    if d.has("genes") {
        body.push(stat("Genes".to_owned(), d.s("genes")?));
    }
    if let Some(by) = d.opt("by_impact")? {
        let mut pairs = by.pairs()?;
        pairs.sort_by(|a, b| a.0.cmp(b.0));
        for (k, v) in pairs {
            body.push(stat(format!("{k} impact"), v.text()?));
        }
    }
    if d.has("frequency_unknown") {
        body.push(stat(
            "No population frequency (may be very rare; not counted as rare)".to_owned(),
            d.s("frequency_unknown")?,
        ));
    }
    if d.has("weak_calls") {
        match call_check(d)? {
            CallCheck::None => {
                let (label, value) = NOT_CHECKED.split_once(": ").unwrap_or((NOT_CHECKED, ""));
                body.push(stat(label.to_owned(), value.to_owned()));
            }
            CallCheck::Some(unverified) => {
                body.push(stat("Weak genotype calls".to_owned(), d.s("weak_calls")?));
                if let Some(n) = unverified {
                    body.push(stat(UNVERIFIED.to_owned(), n));
                }
            }
        }
    }
    Ok(Card {
        title: "Clinical Variant Filter".to_owned(),
        body,
        ..Card::default()
    })
}

/// What a checked tier with nothing to list looked at, so an empty card
/// reads as a scoped result, not as a clean bill of health.
fn empty_text(sf: &D<'_>) -> Result<String, Malformed> {
    let mut checked = vec!["ClinVar P/LP variants"];
    if sf.flag("high_impact_checked")? {
        checked.push("rare HIGH-impact predictions");
    }
    if sf.flag("structural_checked")? {
        checked.push("class 4/5 structural variants in the genes whose rule takes them");
    }
    Ok(format!(
        "No variant to report or review in the {} genes of the list, for what was checked: {}. \
         This does not rule out a disease-causing variant: the card's note says what can be missed.",
        sf.s_or("genes_on_list", "?")?,
        checked.join(", ")
    ))
}

/// The SF card, when the tier lists anything, says why it could not, or
/// was checked and found nothing. `opted_out`: the person chose not to see
/// secondary findings, so an empty tier says nothing.
fn sf_card(sf: &D<'_>, consensus: bool, opted_out: bool) -> Result<Option<Card>, Malformed> {
    let shown = sf.at("clinvar_hits")?.truthy()
        || sf.at("high_impact")?.truthy()
        || sf.flag("structural")?
        || sf.flag("not_reported")?
        || sf.flag("structural_note")?
        || sf.flag("unavailable")?
        || sf.flag("high_impact_note")?
        || clinvar_only(sf)?;
    if !shown {
        if opted_out || !sf.flag("clinvar_checked")? {
            return Ok(None);
        }
        return Ok(Some(Card {
            title: format!("Secondary-Findings Genes ({})", sf.s("version")?),
            full: true,
            caveats: vec![ACMG_NOTE],
            body: vec![Line::Para(empty_text(sf)?)],
            ..Card::default()
        }));
    }
    let mut cells = Vec::new();
    for (g, v, z, ev) in rows(sf, consensus)? {
        let at = viewer_of(&v)?;
        cells.push(vec![
            Cell::Text(g),
            Cell::Text(v),
            Cell::Text(z),
            Cell::Text(ev),
            at,
        ]);
    }
    let listed = !cells.is_empty();
    let mut body = vec![Line::Table(Table {
        head: ["Gene", "Variant", "Genotype", "Evidence"]
            .map(str::to_owned)
            .to_vec(),
        rows: cells,
        viewer: true,
        layout: Layout::RowLines,
    })];
    body.extend(apart_lines(sf)?.into_iter().map(Line::Para));
    if let Some(n) = sf.opt("high_impact_note")? {
        body.push(Line::Para(n.text()?));
    }
    if listed {
        body.push(Line::ViewerNote);
    }
    Ok(Some(Card {
        title: if clinvar_only(sf)? {
            format!(
                "Secondary-Findings Genes ({}; {CLINVAR_ONLY})",
                sf.s("version")?
            )
        } else {
            format!("Secondary-Findings Genes ({})", sf.s("version")?)
        },
        full: true,
        caveats: vec![ACMG_NOTE],
        body,
        ..Card::default()
    }))
}

/// The HTML report's cards: the counts, then the SF table.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("clinical");
    let d = D::of(&sec);
    let mut cards = vec![html::card(&sec, counts_card(&d)?)?];
    let opted_out = og_summary::secondary_findings::filtered(s.root());
    // The same card the text report shows: the clinical section's while it
    // ran and holds one, else the one built from step 6 alone.
    if let Some(alone) = standalone(s)? {
        if let Some(card) = sf_card(&D::of(&alone), consensus_ran(s)?, opted_out)? {
            cards.push(html::card(&alone, card)?);
        }
    } else if let Some(sf) = d.opt("acmg_sf")?
        && let Some(card) = sf_card(&sf, consensus_ran(s)?, opted_out)?
    {
        cards.push(html::card(&sec, card)?);
    }
    Ok(HtmlPart {
        cards,
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    #[test]
    fn tp53_opening_keeps_the_evidence_verdict_before_the_origin_caution() {
        let review = lede("TP53", None, false);
        let counted = lede("TP53", None, true);
        assert!(review.contains("may have a change there that counts. The evidence needs checking first. The origin of this finding is unresolved."), "{review}");
        assert!(
            counted.contains("has a change there that the gene's reporting rule counts."),
            "{counted}"
        );
        assert!(counted.contains("The origin of this finding is unresolved."));
        assert!(!counted.contains("needs checking first"));
    }

    #[test]
    fn high_impact_origin_is_independent_of_chip_and_a_negative_cpsr_result() {
        for chip in [
            "",
            r#""chip":{"state":"ok","data":{"calls":[]}},"#,
            r#""chip":{"state":"ok","data":{"calls":[{"gene":"TP53","vaf":"0.10"}]}},"#,
        ] {
            let s = Summary::parse(&format!(r#"{{"sections":{{
                {chip}"cpsr":{{"state":"ok","data":{{"variants":[]}}}},
                "clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[],"high_impact":[
                {{"gene":"TP53","genotype":"het","variant":"chr17:101 C>T","consequence":"stop_gained",
                  "transcript":"MANE_PLUS_CLINICAL","transcript_id":"ENST2","origin_unresolved":true,
                  "allele_fraction":0.5,"fraction_source":"FORMAT/AD"}}]}}}}}}
            }}}}"#)).unwrap();
            let card = selected(&s).unwrap().unwrap();
            let evidence = &rows(&card, false).unwrap()[0].3;
            for term in [
                "50.0%",
                "FORMAT/AD",
                "origin unresolved",
                "ENST2 (MANE_PLUS_CLINICAL)",
            ] {
                assert!(evidence.contains(term), "{evidence}");
            }
            assert_eq!(counted(&card).unwrap(), [false]);
        }
        assert!(lede("TP53", None, true).contains("origin of this finding is unresolved"));
    }

    #[test]
    fn clonal_gene_origin_is_separate_from_variant_class_and_count() {
        let value = loads(r#"{"high_impact":[],"clinvar_hits":[
            {"gene":"TP53","variant":"chr17:100 G>T","genotype":"het","significance":"Pathogenic",
             "origin_unresolved":true,"allele_fraction":0.225,"fraction_source":"FORMAT/AD"},
            {"gene":"TP53","variant":"chr17:101 G>A","genotype":"het","significance":"Likely pathogenic"},
            {"gene":"BRCA2","variant":"chr13:120 G>A","genotype":"het","significance":"Pathogenic"}
        ]}"#).unwrap();
        let card = D::new(&value, "test");
        let shown = rows(&card, false).unwrap();
        assert!(shown[0].3.starts_with("ClinVar Pathogenic"));
        assert!(
            shown[0].3.contains("22.5%") && shown[0].3.contains("FORMAT/AD"),
            "{shown:?}"
        );
        assert!(
            shown[0]
                .3
                .contains("origin unresolved (inherited vs acquired blood clone)")
        );
        assert!(
            shown[1].3.contains("fraction unavailable") && shown[1].3.contains("origin unresolved")
        );
        for (fraction, text) in [
            ("0.0", "allele fraction 0.0% (FORMAT/AD)"),
            ("null", "allele fraction unavailable"),
        ] {
            let row = loads(&format!(
                r#"{{"gene":"TP53","origin_unresolved":true,"allele_fraction":{fraction},"fraction_source":"FORMAT/AD"}}"#
            ))
            .unwrap();
            let note = origin_note(&D::new(&row, "test")).unwrap();
            assert!(note.contains(text), "{note}");
        }
        assert!(!shown[2].3.contains("origin unresolved"));
        assert_eq!(counted(&card).unwrap(), [true, true, true]);
    }

    /// A counted ClinVar SNV in a one-variant gene keeps its ClinVar class
    /// first; the structural-variant files the collector could not read are
    /// named as data gaps and do not turn the finding into "result unclear".
    /// A row under review keeps "result unclear".
    #[test]
    fn missing_sv_files_do_not_make_a_counted_snv_unclear() {
        let value = loads(
            r#"{"high_impact":[],"clinvar_hits":[
            {"gene":"KCNH2","variant":"chr7:150960000 C>T","genotype":"het","significance":"Pathogenic",
             "rule":"All P and LP","interpretation":"result unclear; confirm with clinical testing",
             "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]},
             "evidence_notes":["Manta SV calls (sv/S_manta.vcf.gz): file missing"]},
            {"gene":"KCNH2","variant":"chr7:150960100 G>A","genotype":"het","significance":"Pathogenic",
             "rule":"All P and LP","low_confidence":true,
             "interpretation":"result unclear; confirm with clinical testing",
             "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]},
             "evidence_notes":["Manta SV calls (sv/S_manta.vcf.gz): file missing"]}
        ]}"#,
        )
        .unwrap();
        let card = D::new(&value, "test");
        assert_eq!(counted(&card).unwrap(), [true, false]);
        let rows = rows(&card, false).unwrap();
        let act = &rows[0].3;
        assert!(act.starts_with("ClinVar Pathogenic; "), "{act}");
        assert!(!act.contains("result unclear"), "{act}");
        assert!(act.contains(UNRESOLVED_NOT_NEEDED), "{act}");
        assert!(
            act.contains(
                "(data gaps, not evidence about this variant: Manta SV calls (sv/S_manta.vcf.gz): file missing)"
            ),
            "{act}"
        );
        let review = &rows[1].3;
        assert!(review.contains("result unclear"), "{review}");
        assert!(
            review.contains("data gaps, not evidence about this variant"),
            "{review}"
        );
    }

    #[test]
    fn no_population_frequency_is_never_called_not_rare() {
        // VEP gives no frequency to an allele gnomAD lacks, so the tier
        // holds the rarest and private alleles too.
        let record = loads(r#"{"frequency_unknown": true}"#).unwrap();
        let mark = high_marks(&D::new(&record, "test"), "; ").unwrap();
        assert!(mark.contains("may be very rare"), "{mark}");
        let counts = loads(r#"{"variants": 3, "frequency_unknown": 2}"#).unwrap();
        let card = counts_card(&D::new(&counts, "test")).unwrap();
        let text = format!("{:?}", card.body);
        assert!(!text.contains("(not rare)"), "{text}");
        assert!(text.contains("may be very rare"), "{text}");
    }

    #[test]
    fn a_row_without_acmg_phenotype_still_names_the_listed_disease() {
        // A summary written before every row carried acmg_phenotype: a
        // KCNH2 HIGH-impact row and a ClinVar hit with no condition.
        let value = loads(
            r#"{"high_impact":[{"gene":"KCNH2","consequence":"stop_gained"}],
            "clinvar_hits":[{"gene":"KCNH2","genotype":"het"}],
            "structural":[]}"#,
        )
        .unwrap();
        let sf = D::new(&value, "test");
        assert_eq!(
            listed_condition(&sf, "KCNH2").unwrap().as_deref(),
            Some("long QT syndrome type 2")
        );
        assert!(
            lede(
                "KCNH2",
                listed_condition(&sf, "KCNH2").unwrap().as_deref(),
                true
            )
            .contains("can matter for health (long QT syndrome type 2)")
        );
        // A row's own acmg_phenotype still comes first.
        let value =
            loads(r#"{"clinvar_hits":[{"gene":"KCNH2","acmg_phenotype":"as stored"}]}"#).unwrap();
        let sf = D::new(&value, "test");
        assert_eq!(
            listed_condition(&sf, "KCNH2").unwrap().as_deref(),
            Some("as stored")
        );
        // A gene off the list names none.
        assert_eq!(listed_condition(&sf, "NOTAGENE").unwrap(), None);
    }

    #[test]
    fn headline_holds_the_same_clinvar_rows_as_the_report_table() {
        let value = loads(
            r#"{"high_impact":[],"clinvar_hits":[
            {"genotype":"het"},
            {"genotype":"het","low_confidence":true},
            {"genotype":"het","condition_not_acmg":true},
            {"genotype":"unknown"},
            {"genotype":"het","rule_condition":"unresolved"}
        ]}"#,
        )
        .unwrap();
        let card = D::new(&value, "test");
        assert_eq!(counted(&card).unwrap(), [true, false, false, false, false]);
        assert_eq!(
            clinvar_count(&card).unwrap(),
            (1, ", 4 findings need review".into())
        );
    }

    #[test]
    fn rejected_saved_witnesses_stay_visible_for_review() {
        let sf = loads(
            r#"{"high_impact":[],"clinvar_hits":[
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":5,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"unphased","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","clinical_assessment":{"version":5,"outcome":"hemi","witness":["chrX:153750000 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"hom","significance":"Pathogenic","clinical_assessment":{"version":5,"outcome":"hom","witness":["chr1:101 GCCAT>ACCATGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":8,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:200 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":6,"outcome":"unphased","witness":["chr1:101 GCCAT>ACCATGGG","chr1:200 C>T"]}},
                {"gene":"BRCA1","variant":"chr17:43057100 C>T","genotype":"het","significance":"Pathogenic","rule":"All P and LP","clinical_assessment":{"version":4,"outcome":"unphased","witness":["chr17:43057100 C>T","chr17:43057120 A>G"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","rule":"All hemi, homozygous or two het. P and/or LP","clinical_assessment":{"version":3,"outcome":"hemi","witness":["chrX:153750000 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"hom","significance":"Pathogenic","rule":"P and LP (2 variants)","clinical_assessment":{"version":3,"outcome":"hom","witness":["chr1:101 GCCAT>ACCATGGG"]}},
                {"gene":"BRCA1","variant":"chr17:43057100 C>T","genotype":"hom","significance":"Pathogenic","rule":"All P and LP","clinical_assessment":{"version":5,"outcome":"hom","witness":["chr17:43057120 A>G"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","rule":"All hemi, homozygous or two het. P and/or LP","clinical_assessment":{"version":5,"outcome":"hemi","witness":[]}}
            ]}"#,
        ).unwrap();
        let sf = D::new(&sf, "test");
        assert_eq!(
            counted(&sf).unwrap(),
            [
                false, false, false, true, true, true, true, true, false, false, false, false
            ]
        );
        let rows = rows(&sf, false).unwrap();
        assert_eq!(rows.len(), 12);
        assert_eq!(
            clinvar_count(&sf).unwrap(),
            (5, ", 7 saved findings need reassessment".to_owned())
        );
        for row in rows[..3].iter().chain(&rows[8..]) {
            assert!(row.3.contains("result unclear"), "{row:?}");
            assert!(!row.3.contains("two pathogenic alleles"), "{row:?}");
            assert!(
                !row.3.contains("one changed copy on the only X chromosome"),
                "{row:?}"
            );
        }
        assert!(
            rows[3]
                .3
                .contains("one changed copy on the only X chromosome")
        );
        assert!(rows[4].3.contains("two pathogenic alleles"));
        assert!(rows[5].3.contains("two pathogenic alleles"));
        assert!(
            rows[6]
                .3
                .contains("two variants found, phase not determined")
        );
    }
}
