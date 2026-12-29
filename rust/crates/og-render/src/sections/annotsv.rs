//! Step 05's AnnotSV class 4 and 5 SVs, with how many callers saw each
//! (step 22's consensus), the exon-edge and benign-set checks, and the
//! calls step 05's rules set aside, with AnnotSV's class and the reason.
//!
//! It is one block of the structural-variants section, beside the SV
//! callers' counts (`sv_callers`): `text` and `html` write the AnnotSV
//! block and card, and the section's writer puts them after the callers'.

use og_summary::collect::group_c;
use pycompat::fmt::{general, ljust};

use crate::model::{
    Card, Cell, Colour, HtmlPart, Inline, Layout, Line, Malformed, State, Summary, Table,
};
use crate::notes::ANNOTSV_NOTE;
use crate::sections::clinvar::{D, locus_text, viewer_of};
use crate::{html, text};

const TITLE: &str = "Structural Variants, Class 4 and 5 (AnnotSV)";

/// Why an SV's caller support is not known: step 22's consensus ran
/// (`consensus`, the section's flag) and cannot tell, or it did not run.
pub fn unknown_reason(consensus: bool) -> &'static str {
    if consensus {
        "step 22's consensus cannot tell"
    } else {
        "no step 22 consensus"
    }
}

/// How many callers saw the SV; `consensus` is the section's flag.
pub fn support_text(x: &D<'_>, consensus: bool) -> Result<String, Malformed> {
    let s = x.at("support")?;
    if s.is_none() {
        return Ok(format!("not known ({})", unknown_reason(consensus)));
    }
    if s.is_num(1) {
        return Ok(format!("single caller ({})", x.s("caller")?));
    }
    let callers = x.at("support_callers")?.items()?;
    let names: Vec<&str> = callers.iter().map(D::string).collect::<Result<_, _>>()?;
    let mut out = format!("{} callers ({})", s.text()?, names.join(", "));
    // The callers' calls overlap by half or more but differ at an end.
    if let Some(note) = x.opt("support_note")? {
        out += &format!("; {}", note.string()?);
    }
    Ok(out)
}

/// The first three genes, and how many more.
pub fn genes_text(x: &D<'_>) -> Result<String, Malformed> {
    let g = x.at("genes")?;
    if !g.truthy() {
        return Ok("no gene".to_owned());
    }
    let items = g.items()?;
    let first: Vec<&str> = items
        .iter()
        .take(3)
        .map(D::string)
        .collect::<Result<_, _>>()?;
    let mut out = first.join(", ");
    if items.len() > 3 {
        out += &format!(" and {} more", items.len() - 3);
    }
    Ok(out)
}

/// What step 05 writes in `Population_source` when AnnotSV gave no
/// benign-set AF: the frequency is unknown, which is not the same as rare.
pub const NO_FREQUENCY: &str = "no frequency data";

/// What the reports say of an SV whose benign-set AF AnnotSV left blank.
pub const NO_FREQUENCY_TEXT: &str =
    "benign-set AF: no frequency data (unknown, not the same as rare)";

/// Where the benign-set AF comes from, said beside it on a row that also
/// carries step 05's per-record evidence.
const AGGREGATE: &str =
    "the highest AF of the benign records listed, larger SVs around it included";

/// The caveat under the AnnotSV block when a row carries step 05's
/// per-record benign evidence or has no frequency data: the benign-set AF
/// (and "common", read from it) is AnnotSV's aggregate. The same-size check
/// describes per-record overlap. The live card shows these distinctions too.
pub const BENIGN_EVIDENCE_NOTE: &str = "The benign-set AF is AnnotSV's aggregate: the highest AF of \
    every benign record of the call's type it lists, larger SVs around the call included, so it \
    is not this SV's own frequency, and \"common\" is read from it. Step 05 also checks the records \
    one by one: a same-size record at 1% or more is a record of the same type that covers at \
    least half of the call, and the call at least half of it, with an AF of 1% or more \
    (unknown when the evidence cannot tell). The secondary-findings screen requires a common \
    record with identical boundaries to set aside a deletion or duplication. No frequency data \
    means AnnotSV gave no AF: the frequency is \
    unknown, which is not the same as rare (docs/05-annotsv.md).";

/// Step 05's `Benign_match` in words.
pub fn benign_match_text(v: &str) -> &str {
    match v {
        "same" => "one of about the same size",
        "contained" => "only larger SVs around it",
        "none" => "none listed",
        "." => "no benign set for this SV type",
        other => other,
    }
}

/// Whether the row carries step 05's per-record benign evidence
/// (`benign_match` or `clinical_common`, from tables that have the columns).
pub fn has_evidence(x: &D<'_>) -> Result<bool, Malformed> {
    Ok(x.opt("benign_match")?.is_some() || x.opt("clinical_common")?.is_some())
}

/// Whether AnnotSV gave the row no benign-set AF, as step 05 marks it.
pub fn no_frequency(x: &D<'_>) -> Result<bool, Malformed> {
    Ok(x.get("population_af")?.is_none_or(|v| v.is_none())
        && x.get("population_source")?
            .is_some_and(|v| v.is(NO_FREQUENCY)))
}

/// The exon-edge, benign-set and rule flags of one class 4-5 SV.
pub fn flags(x: &D<'_>) -> Result<Vec<String>, Malformed> {
    let mut out = Vec::new();
    let edge = x.at("exon_edge")?;
    if edge.is("yes") {
        out.push(format!(
            "on exon edges: {}",
            x.at("exon_edge_detail")?.string()?
        ));
    } else if edge.is("not checked") {
        out.push("exon edges not checked".to_owned());
    }
    let evidence = has_evidence(x)?;
    let af = x.at("population_af")?;
    if !af.is_none() {
        let mut f = format!("benign-set AF {}", general(af.num()?, 6));
        let src = x.at("population_source")?;
        match (src.truthy(), evidence) {
            (true, false) => f += &format!(" ({})", src.text()?),
            (true, true) => f += &format!(" ({}; {AGGREGATE})", src.text()?),
            (false, true) => f += &format!(" ({AGGREGATE})"),
            (false, false) => {}
        }
        if x.at("common")?.truthy() {
            f += ", common";
        }
        out.push(f);
    } else if no_frequency(x)? {
        out.push(NO_FREQUENCY_TEXT.to_owned());
    }
    let mut parts = Vec::new();
    if let Some(m) = x.opt("benign_match")? {
        parts.push(format!(
            "benign records: {}",
            benign_match_text(m.string()?)
        ));
    }
    if let Some(c) = x.opt("clinical_common")? {
        parts.push(format!("same-size record at 1% or more: {}", c.text()?));
    }
    if let Some(c) = x.opt("clinical_common_exact")? {
        parts.push(format!(
            "common record with identical boundaries: {}",
            c.text()?
        ));
    }
    if !parts.is_empty() {
        out.push(parts.join(", "));
    }
    if let Some(detail) = x.opt("rule_detail")? {
        let class = x.s("acmg_class")?;
        if class == "4" || class == "5" {
            out.push(format!("rule {}: {}", x.s("rule")?, detail.text()?));
        }
    }
    Ok(out)
}

/// `v or default`, as text.
fn or_text(x: &D<'_>, key: &str, default: &str) -> Result<String, Malformed> {
    let v = x.at(key)?;
    if v.truthy() {
        v.text()
    } else {
        Ok(default.to_owned())
    }
}

/// The caveat under the SV genotypes, in both reports.
pub const SV_GENOTYPE_NOTE: &str = "Genotype: the SV caller's call from short reads, which can \
    miss or misjudge one of the two copies; confirm it by another method before reading it as \
    one copy or both. The class does not depend on it.";

/// The short form of [`SV_GENOTYPE_NOTE`] beside a called SV genotype where
/// the note itself does not fit: the genome chart's hover title.
pub const SV_CALLER_CALL: &str = "the SV caller's call from short reads: confirm it";

/// Whether the summary declares the person male.
pub fn male(s: &Summary) -> bool {
    declared(s, "male")
}

/// The same for female. A person whose sex is not declared is neither.
pub fn female(s: &Summary) -> bool {
    declared(s, "female")
}

/// The declared sex as [`og_io::copies`] takes it: `Some(true)` for male,
/// `Some(false)` for female, `None` when the summary declares neither.
fn declared_male(s: &Summary) -> Option<bool> {
    if male(s) {
        Some(true)
    } else if female(s) {
        Some(false)
    } else {
        None
    }
}

fn declared(s: &Summary, sex: &str) -> bool {
    s.get("run")
        .and_then(|r| D::new(r, "run").get("declared_sex").ok().flatten())
        .is_some_and(|x| x.is(sex))
}

/// Whether any row of `rows` carries a genotype key (summary.json since
/// step 05 wrote it), so older summaries keep their lines.
fn any_genotype(rows: &[D<'_>]) -> bool {
    rows.iter().any(|x| x.has("gt"))
}

/// Show the raw caller GT beside the interpretation its span supports.
pub fn genotype_text(x: &D<'_>, male: Option<bool>) -> Result<String, Malformed> {
    use og_io::SvGenotype::*;
    let Some(gt) = x.opt("gt")? else {
        return Ok("not called".to_owned());
    };
    let gt = gt.text()?;
    let word = match og_io::sv_genotype(&gt, sv_copies(&x.s("sv")?, male)) {
        NotCalled => return Ok("not called".to_owned()),
        NoAlt => "no alt allele called",
        Single => "one allele called",
        Partial => "one alt allele, the other not called",
        Hemizygous => "hemizygous",
        Homozygous => "homozygous",
        Heterozygous => "heterozygous",
        DifferentAlts => "two different alt alleles",
        Unresolved => "alt allele called, copy number unresolved",
    };
    Ok(format!("{word} ({gt})"))
}

/// The copies a person carries over an SV's span, `SV_chrom:SV_start-SV_end`
/// as AnnotSV writes it ([`og_io::copies`]). SV_start is the VCF POS, the
/// base before the event, so the event spans SV_start + 1 to SV_end (one
/// base for an insertion). On chrX and chrY, `None` when the span cannot
/// be read.
pub fn sv_copies(sv: &str, male: Option<bool>) -> Option<u8> {
    let (chrom, span) = sv.split_once(':').unwrap_or((sv, ""));
    let num = |v: &str| v.trim().parse::<u64>().ok();
    let (lo, hi) = match span
        .split_once('-')
        .and_then(|(a, b)| Some((num(a)?, num(b)?)))
    {
        // an empty span (0, 0) when it cannot be read or ends before it starts
        Some((start, end)) if end >= start && start < u64::MAX => (start + 1, end.max(start + 1)),
        _ => (0, 0),
    };
    og_io::copies(chrom.as_bytes(), lo, hi, male)
}

/// One SV step 05's rules set aside: where, AnnotSV's class, and why. The
/// rules doubt the call or its region; they do not reclassify the variant,
/// so the table's `ACMG_class` of 3 is not shown as a class.
pub fn moved_text(x: &D<'_>) -> Result<String, Malformed> {
    Ok(format!(
        "{} {}  {}  AnnotSV class {}, set aside  ({}: {})",
        x.s("type")?,
        x.s("sv")?,
        genes_text(x)?,
        x.s("annotsv_class")?,
        or_text(x, "rule", "rule not named")?,
        or_text(x, "rule_detail", "no detail")?
    ))
}

/// What the count of the class 4 or 5 SVs step 05's rules set aside is
/// called, in both reports and on the live card.
pub const MOVED_LABEL: &str = "Set aside by step 05's rules, not counted above";

/// The line over the SVs set aside, one [`moved_text`] each, in the text
/// report and on the live card.
pub const MOVED_HEAD: &str = "Set aside by step 05's rules (AnnotSV's class, with the reason; a rule doubts \
    the call or its region and does not reclassify the variant):";

/// The HTML heading over the SVs set aside.
pub const MOVED_H3: &str = "Set aside by step 05's rules (not reclassified)";

/// What the count of step 05's `clinical_common` is called, in both
/// reports and on the live card.
pub const SAME_SIZE_LABEL: &str = "Calls with a confirmed same-size benign record at 1% or more";

/// The class 4-5 rows that carry step 05's `clinical_common`: how many read
/// yes (confirmed), then `, not assessed: N` for the rows the evidence
/// could not tell, so a 0 never reads as "none" when it is "not known".
/// `None` when no row carries the key (a table from before the column), so
/// older reports keep their lines.
pub fn same_size_common(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let Some(rows) = d.opt("rows")? else {
        return Ok(None);
    };
    let mut any = false;
    let (mut yes, mut unknown) = (0, 0);
    for x in rows.items()? {
        if let Some(c) = x.opt("clinical_common")? {
            any = true;
            if c.is("yes") {
                yes += 1;
            } else if !c.is("no") {
                unknown += 1;
            }
        }
    }
    Ok(any.then(|| {
        if unknown > 0 {
            format!("{yes}, not assessed: {unknown}")
        } else {
            yes.to_string()
        }
    }))
}

/// Whether the block shows [`BENIGN_EVIDENCE_NOTE`]: a class 4-5 row has
/// per-record evidence or no frequency data.
pub fn shows_evidence_note(d: &D<'_>) -> Result<bool, Malformed> {
    let Some(rows) = d.opt("rows")? else {
        return Ok(false);
    };
    for x in rows.items()? {
        if has_evidence(&x)? || no_frequency(&x)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Why step 05 has no class 4-5 count, when it has none
/// ([`group_c::annotsv_unavailable`]).
pub fn unavailable(d: &D<'_>) -> Result<Option<String>, Malformed> {
    // A reason that is no string is a malformed section, not a count.
    if let Some(why) = d.opt("unavailable")? {
        why.text()?;
    }
    Ok(group_c::annotsv_unavailable(d.v))
}

/// What the class 4-5 count does not cover: the SVs that have no class
/// ([`group_c::annotsv_unclassified`]). It stands in the sentence of the
/// count, because the live site's step list shows only the first one.
pub fn unclassified_line(d: &D<'_>) -> Option<String> {
    group_c::annotsv_unclassified(d.v).map(|text| format!("{text}: not in this count"))
}

/// What follows a class 4-5 count of 0, in the line the live site shows too:
/// in a large test cohort 9.8% of the people with a clinically significant
/// result had a CNV within a gene (Truty et al. 2019,
/// doi:10.1038/s41436-018-0033-5), and short reads miss some.
const ZERO_NOTE: &str = "This does not rule out a disease-causing deletion or duplication.";

/// Where the measured recall is. It counts SVs of every type, so it is no
/// figure for disease-causing deletions and duplications.
const ZERO_BENCHMARK: &str = "docs/accuracy.md shows how many structural variants of all types Manta found in \
    a reference sample.";

/// The class 4-5 lines, the same in both reports.
pub fn lines(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    if let Some(why) = unavailable(d)? {
        return Ok(vec![format!("Class 4-5 SVs: unavailable ({why})")]);
    }
    let count = d.at("count")?;
    let mut head = format!("Class 4-5 SVs: {}", count.text()?);
    let doubt = d.opt("table_note")?.map(|x| x.text()).transpose()?;
    if doubt.is_some() {
        head += &format!(", {}", group_c::EARLIER_RUN);
    }
    if count.truthy() {
        let consensus = d.at("consensus")?.truthy();
        let single = if consensus {
            // The consensus ran, but a row it cannot tell has no support:
            // count those apart, so "single caller: 0" never reads as
            // "every SV had two callers". A row without the key counts too.
            let mut unknown = 0;
            if let Some(rows) = d.opt("rows")? {
                for x in rows.items()? {
                    if x.get("support")?.is_none_or(|v| v.is_none()) {
                        unknown += 1;
                    }
                }
            }
            let single = d.s("single_caller")?;
            if unknown > 0 {
                format!("{single}, not known: {unknown}")
            } else {
                single
            }
        } else {
            "not known".to_owned()
        };
        let edge = if d.at("exon_edge_checked")?.truthy() {
            d.s("exon_edge")?
        } else {
            "not checked".to_owned()
        };
        head += &format!(
            " (single caller: {single}; deletions on exon edges: {edge}; common: {})",
            d.s("common")?
        );
    }
    // In the sentence of the count: the live site's step list shows only that
    // one, so the note on a zero comes after it.
    let without = unclassified_line(d);
    if let Some(line) = &without {
        head += &format!("; {line}");
    }
    if !count.truthy() {
        head += &format!(". {ZERO_NOTE}");
    }
    let mut out = vec![head];
    if let Some(doubt) = doubt {
        out.push(format!(
            "{doubt}: collect the results of one run, or run step 05 again."
        ));
    }
    if without.is_some() {
        out.push(format!("{}.", group_c::CLASS_SCOPE));
    }
    if let Some(n) = same_size_common(d)? {
        out.push(format!(
            "{SAME_SIZE_LABEL}: {n} (the common count above uses the benign-set AF, AnnotSV's \
             aggregate)"
        ));
    }
    if let Some(down) = d.opt("downgraded")? {
        out.push(format!("{MOVED_LABEL}: {}", down.len()?));
    }
    if count.truthy() && !d.at("consensus")?.truthy() {
        out.push(match d.opt("consensus_note")? {
            Some(n) => n.text()?,
            None => "Caller support: step 22's consensus did not run, so how many callers saw each SV is \
                     not known."
                .to_owned(),
        });
    }
    if !count.truthy() {
        out.push(ZERO_BENCHMARK.to_owned());
    }
    Ok(out)
}

/// The AnnotSV block of the text report.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "annotsv", Some(TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = D::of(&s.section("annotsv"));
    w.extend(lines(&d)?.iter().map(|l| format!("  {l}")));
    if unavailable(&d)?.is_some() {
        w.push(String::new());
        return Ok(w);
    }
    let consensus = d.at("consensus")?.truthy();
    let male = declared_male(s);
    let rows = d.at("rows")?.items()?;
    let down = d.opt("downgraded")?;
    let moved = down.as_ref().map_or(Ok(Vec::new()), |x| x.items())?;
    for x in &rows {
        let gt = if x.has("gt") {
            format!("genotype: {}  ", genotype_text(x, male)?)
        } else {
            String::new()
        };
        w.push(format!(
            "    {} {}  class {}  {gt}{}  support: {}",
            ljust(&x.s("type")?, 4),
            x.s("sv")?,
            x.s("acmg_class")?,
            genes_text(x)?,
            support_text(x, consensus)?
        ));
        for f in flags(x)? {
            w.push(format!("         {f}"));
        }
    }
    if down.is_some() {
        w.push(format!("  {MOVED_HEAD}"));
        for x in &moved {
            let gt = if x.has("gt") {
                format!("  genotype: {}", genotype_text(x, male)?)
            } else {
                String::new()
            };
            w.push(format!("    {}{gt}", moved_text(x)?));
        }
    }
    if d.at("count")?.truthy() || down.is_some() {
        w.push(format!("  {ANNOTSV_NOTE}"));
    }
    if any_genotype(&rows) || any_genotype(&moved) {
        w.push(format!("  {SV_GENOTYPE_NOTE}"));
    }
    if shows_evidence_note(&d)? {
        w.push(format!("  {BENIGN_EVIDENCE_NOTE}"));
    }
    w.push(String::new());
    Ok(w)
}

/// `type sv` of a row, as the tables show it.
fn sv_cell(x: &D<'_>) -> Result<String, Malformed> {
    Ok(format!(
        "{} {}",
        x.at("type")?.string()?,
        x.at("sv")?.string()?
    ))
}

/// The AnnotSV card of the HTML report, when the step ran or failed.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("annotsv");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let d = D::of(&sec);
    let none = d.truthy() && unavailable(&d)?.is_some();
    let done = if none && sec.state != State::Stale {
        Inline::Badge("Unavailable".to_owned(), Colour::Yellow)
    } else {
        sec.done()
    };
    let mut body = vec![Line::Stat("Status".to_owned(), done)];
    if d.truthy() {
        body.extend(lines(&d)?.into_iter().map(Line::Note));
    }
    let rows = if none { None } else { d.opt("rows")? };
    let male = declared_male(s);
    let mut genotypes = false;
    if let Some(rows) = &rows {
        let consensus = d.at("consensus")?.truthy();
        let items = rows.items()?;
        let with_gt = any_genotype(&items);
        genotypes |= with_gt;
        let mut cells = Vec::new();
        for x in items {
            let checks = flags(&x)?.join("; ");
            let mut row = vec![Cell::Text(sv_cell(&x)?), Cell::Text(x.s("acmg_class")?)];
            if with_gt {
                row.push(Cell::Text(genotype_text(&x, male)?));
            }
            row.extend([
                Cell::Text(genes_text(&x)?),
                Cell::Text(support_text(&x, consensus)?),
                Cell::Text(if checks.is_empty() {
                    "none".to_owned()
                } else {
                    checks
                }),
                viewer_of(&locus_text(&x.at("sv")?)?)?,
            ]);
            cells.push(row);
        }
        let mut head = vec!["SV", "Class"];
        if with_gt {
            head.push("Genotype");
        }
        head.extend(["Genes", "Callers", "Checks"]);
        body.push(Line::Table(Table {
            head: head.into_iter().map(str::to_owned).collect(),
            rows: cells,
            viewer: true,
            layout: Layout::OneLine,
        }));
    }
    let down = if none { None } else { d.opt("downgraded")? };
    if let Some(down) = &down {
        body.push(Line::Raw(format!("    <h3>{MOVED_H3}</h3>")));
        let items = down.items()?;
        let with_gt = any_genotype(&items);
        genotypes |= with_gt;
        let mut cells = Vec::new();
        for x in items {
            let mut row = vec![Cell::Text(sv_cell(&x)?), Cell::Text(x.s("annotsv_class")?)];
            if with_gt {
                row.push(Cell::Text(genotype_text(&x, male)?));
            }
            row.extend([
                Cell::Text(genes_text(&x)?),
                Cell::Text(or_text(&x, "rule", "not named")?),
                Cell::Text(or_text(&x, "rule_detail", "no detail")?),
                viewer_of(&locus_text(&x.at("sv")?)?)?,
            ]);
            cells.push(row);
        }
        let mut head = vec!["SV", "AnnotSV class"];
        if with_gt {
            head.push("Genotype");
        }
        head.extend(["Genes", "Rule", "Why"]);
        body.push(Line::Table(Table {
            head: head.into_iter().map(str::to_owned).collect(),
            rows: cells,
            viewer: true,
            layout: Layout::OneLine,
        }));
    }
    let mut caveats = Vec::new();
    if rows.is_some() || down.is_some() {
        body.push(Line::ViewerNote);
        caveats.push(ANNOTSV_NOTE);
    }
    if d.truthy() && shows_evidence_note(&d)? {
        caveats.push(BENIGN_EVIDENCE_NOTE);
    }
    if genotypes {
        caveats.push(SV_GENOTYPE_NOTE);
    }
    let card = html::card(
        &sec,
        Card {
            title: TITLE.to_owned(),
            full: true,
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
    use super::html;
    use crate::escape::e;
    use crate::model::Summary;
    use crate::notes::{ANNOTSV_NOTE, VIEWER_NOTE};

    /// The structural-variants writer is not wired yet, so no report case
    /// reaches this card: this renders it through the section frame.
    fn page(data: &str) -> String {
        let s = Summary::parse(&format!(
            r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {data}}}}}}}"#
        ))
        .unwrap();
        let part = html(&s).unwrap();
        crate::html::frame("structural-variants", &part, None, false).join("\n")
    }

    const ROWS: &str = r#""rows": [
        {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5", "genes": ["A<B", "C&D", "G1", "G2"],
         "support": 2, "support_callers": ["manta", "delly"], "exon_edge": "yes",
         "exon_edge_detail": "exon 2", "population_af": 0.001, "population_source": "gnomAD",
         "common": false, "rule": "R1", "rule_detail": "loss <of> function & more"},
        {"type": "INS", "sv": "chr3:7", "acmg_class": "4", "genes": [], "support": null,
         "exon_edge": "no", "population_af": null}]"#;

    const DOWN: &str = r#""downgraded": [
        {"type": "DUP", "sv": "chr2:10-90", "annotsv_class": "4", "acmg_class": "3", "genes": [],
         "rule": "", "rule_detail": ""},
        {"type": "DEL", "sv": "chr2:500-900", "annotsv_class": "5", "acmg_class": "3", "genes": ["X&Y"],
         "rule": "B2", "rule_detail": "common <AF> & benign"}]"#;

    const HEAD: &str = r#""count": 2, "consensus": true, "single_caller": 0, "exon_edge_checked": true,
        "exon_edge": 1, "common": 0"#;

    fn viewer(at: &str) -> String {
        format!(
            "<td><a class=\"locus\" href=\"http://127.0.0.1:8765/#{at}\" target=\"_blank\" \
             rel=\"noopener noreferrer\">{at}</a></td>"
        )
    }

    #[test]
    fn both_tables_escape_their_cells_and_the_viewer_line_follows_them_once() {
        let p = page(&format!("{{{HEAD}, {ROWS}, {DOWN}}}"));
        let rows = format!(
            "    <table><tr><th>SV</th><th>Class</th><th>Genes</th><th>Callers</th><th>Checks</th>\
             <th>Viewer</th></tr>\
             <tr><td>DEL chr1:1000-5000</td><td>5</td><td>A&lt;B, C&amp;D, G1 and 1 more</td>\
             <td>2 callers (manta, delly)</td><td>on exon edges: exon 2; benign-set AF 0.001 (gnomAD); \
             rule R1: loss &lt;of&gt; function &amp; more</td>{}</tr>\
             <tr><td>INS chr3:7</td><td>4</td><td>no gene</td><td>not known (step 22&#x27;s consensus cannot tell)</td>\
             <td>none</td>{}</tr></table>",
            viewer("chr1:1000-5000"),
            viewer("chr3:7")
        );
        let down = format!(
            "    <table><tr><th>SV</th><th>AnnotSV class</th><th>Genes</th><th>Rule</th>\
             <th>Why</th><th>Viewer</th></tr>\
             <tr><td>DUP chr2:10-90</td><td>4</td><td>no gene</td><td>not named</td>\
             <td>no detail</td>{}</tr>\
             <tr><td>DEL chr2:500-900</td><td>5</td><td>X&amp;Y</td><td>B2</td>\
             <td>common &lt;AF&gt; &amp; benign</td>{}</tr></table>",
            viewer("chr2:10-90"),
            viewer("chr2:500-900")
        );
        let lines: Vec<&str> = p.lines().collect();
        let at = |l: &str| lines.iter().position(|x| *x == l);
        let (r, h, d, v) = (
            at(&rows).expect(&p),
            at("    <h3>Set aside by step 05's rules (not reclassified)</h3>").expect(&p),
            at(&down).expect(&p),
            at(VIEWER_NOTE).expect(&p),
        );
        assert!(r < h && h + 1 == d && d + 1 == v, "{p}");
        assert_eq!(p.matches("<p class=\"viewer\">").count(), 1, "{p}");
        assert!(
            p.contains(&format!("    <p class=\"caveat\">{}</p>", e(ANNOTSV_NOTE))),
            "{p}"
        );
        // Red control: an unescaped gene would not match the row.
        assert!(!p.contains("A<B"));
    }

    #[test]
    fn every_benign_match_reads_in_words() {
        for (value, words) in [
            ("same", "one of about the same size"),
            ("contained", "only larger SVs around it"),
            ("none", "none listed"),
            (".", "no benign set for this SV type"),
            ("not checked", "not checked"),
        ] {
            assert_eq!(super::benign_match_text(value), words);
        }
    }

    #[test]
    fn one_table_alone_still_gets_the_viewer_line_and_none_gets_neither() {
        let p = page(&format!("{{{HEAD}, {DOWN}}}"));
        assert!(!p.contains("<th>Checks</th>"), "{p}");
        assert_eq!(p.matches("<p class=\"viewer\">").count(), 1, "{p}");
        let p = page(r#"{"count": 0}"#);
        assert!(!p.contains("<table"), "{p}");
        assert!(!p.contains("<p class=\"viewer\">"), "{p}");
        assert!(!p.contains("class=\"caveat\""), "{p}");
    }

    /// AnnotSV produced no classification: no "Complete" badge and no
    /// "Class 4-5 SVs: 0", in either report or the live headline.
    #[test]
    fn an_unavailable_classification_is_no_zero_and_no_complete() {
        let data = r#"{"count": null, "consensus": null, "rows": [], "downgraded": [],
            "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
            "annotsv_status": "unavailable", "input_svs": 12, "unannotated_svs": 12,
            "unavailable": "AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more"}"#;
        let p = page(data);
        let line = "Class 4-5 SVs: unavailable (AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more)";
        assert!(p.contains(line), "{p}");
        assert!(p.contains("Unavailable"), "{p}");
        assert!(!p.contains("Complete"), "{p}");
        assert!(!p.contains("Class 4-5 SVs: 0"), "{p}");
        assert!(!p.contains("<table>"), "no empty table: {p}");
        let s = Summary::parse(&format!(
            r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {data}}}}}}}"#
        ))
        .unwrap();
        let d = super::D::of(&s.section("annotsv"));
        assert_eq!(super::lines(&d).unwrap(), vec![line.to_owned()]);
        let text = super::text(&s).unwrap().join("\n");
        assert!(
            text.contains(line) && !text.contains("Class 4-5 SVs: 0"),
            "{text}"
        );
    }

    /// A summary saved before the collector kept AnnotSV's status: the
    /// AnnotSV data of origin/main's saved all-nf summary
    /// (tests/parity/golden/summary-collect/all-nf), where AnnotSV never
    /// classified the SVs, reads as unavailable in both reports, never as
    /// "Class 4-5 SVs: 0" or "Complete". A classified zero stays a 0.
    #[test]
    fn a_saved_zero_without_annotsvs_status_is_no_screen_in_both_reports() {
        let saved = r#"{"count": 0, "rows": [], "downgraded": [],
            "consensus": "sv_merged/S_sv_consensus.vcf.gz", "consensus_note": null,
            "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0}"#;
        let text_of = |data: &str| {
            let s = Summary::parse(&format!(
                r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {data}}}}}}}"#
            ))
            .unwrap();
            super::text(&s).unwrap().join("\n")
        };
        let line = format!(
            "Class 4-5 SVs: unavailable ({})",
            super::group_c::SAVED_WITHOUT_STATUS
        );
        let p = page(saved);
        assert!(p.contains(&crate::escape::e(&line).to_string()), "{p}");
        assert!(p.contains("Unavailable") && !p.contains("Complete"), "{p}");
        let t = text_of(saved);
        assert!(t.contains(&line) && !t.contains("Class 4-5 SVs: 0"), "{t}");
        // control: the same zero with AnnotSV's status says it classified
        // every SV, so the 0 is a screen.
        let classified = saved.replace(
            r#""common": 0}"#,
            r#""common": 0, "annotsv_status": "classified", "input_svs": 3,
            "unannotated_svs": 0, "classified_svs": 3}"#,
        );
        let p = page(&classified);
        assert!(
            p.contains("Class 4-5 SVs: 0") && p.contains("Complete"),
            "{p}"
        );
        assert!(text_of(&classified).contains("Class 4-5 SVs: 0"));
        // A saved count above 0 has its rows: a class was given, so it reads
        // as before.
        let counted = pycompat::json::loads(r#"{"count": 1, "rows": [{"sv": "x"}]}"#).unwrap();
        assert!(
            super::unavailable(&super::D::new(&counted, "data"))
                .unwrap()
                .is_none()
        );
        // A saved zero with an SV moved out of class 4 or 5: AnnotSV gave
        // classes, so the 0 is a screen.
        let moved = pycompat::json::loads(
            r#"{"count": 0, "rows": [], "downgraded": [{"sv": "x", "annotsv_class": "4"}]}"#,
        )
        .unwrap();
        assert!(
            super::unavailable(&super::D::new(&moved, "data"))
                .unwrap()
                .is_none()
        );
    }

    /// A classified run with SVs AnnotSV annotated without a class
    /// (ACMG_class NA) counts them apart from the class 4-5 count, in both
    /// reports; a run that classified every SV says nothing.
    #[test]
    fn unranked_svs_are_counted_apart_in_both_reports() {
        let data = |classified: u32| {
            format!(
                r#"{{"count": 0, "consensus": null, "rows": [], "downgraded": [],
                "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
                "annotsv_status": "classified", "input_svs": 5, "unannotated_svs": 1,
                "classified_svs": {classified}}}"#
            )
        };
        let text_of = |data: &str| {
            let s = Summary::parse(&format!(
                r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {data}}}}}}}"#
            ))
            .unwrap();
            super::text(&s).unwrap().join("\n")
        };
        let line = "AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 unannotated): \
                    not in this count";
        let mixed = data(2);
        for out in [page(&mixed), text_of(&mixed)] {
            // in the sentence of the count, which is all the live wire shows
            assert!(out.contains(&format!("Class 4-5 SVs: 0; {line}")), "{out}");
            assert!(out.contains(super::group_c::CLASS_SCOPE), "{out}");
        }
        // control: every SV has a class
        let all = data(5);
        for out in [page(&all), text_of(&all)] {
            assert!(!out.contains("gave no class"), "{out}");
        }
    }

    /// A classified run that left some input SVs unannotated says so.
    #[test]
    fn unannotated_input_svs_are_counted_apart() {
        let s = Summary::parse(&format!(
            r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {{{HEAD}, {ROWS},
            "annotsv_status": "classified", "input_svs": 40, "unannotated_svs": 3}}}}}}}}"#
        ))
        .unwrap();
        let d = super::D::of(&s.section("annotsv"));
        let lines = super::lines(&d).unwrap();
        assert!(
            lines[0].ends_with(
                "; AnnotSV left 3 of 40 SVs unannotated, with no class: not in this count"
            ),
            "{lines:?}"
        );
        assert_eq!(lines[1], format!("{}.", super::group_c::CLASS_SCOPE));
    }

    /// Rows whose table may be from an earlier run are shown, and the count,
    /// the card and the text report say so.
    #[test]
    fn rows_that_may_be_an_earlier_runs_are_shown_with_the_doubt() {
        let note = "AnnotSV's table is older than its input, so the class 4-5 table may be \
                    from an earlier run";
        let data = format!(
            r#"{{{HEAD}, {ROWS}, "annotsv_status": "unverified", "input_svs": null,
            "unannotated_svs": null, "classified_svs": null, "table_note": "{note}"}}"#
        );
        let s = Summary::parse(&format!(
            r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {data}}}}}}}"#
        ))
        .unwrap();
        let text = super::text(&s).unwrap().join("\n");
        let p = page(&data);
        for out in [&text, &p] {
            assert!(
                out.contains("Class 4-5 SVs: 2, may be from an earlier run"),
                "{out}"
            );
            assert!(out.contains("chr1:1000-5000"), "{out}");
        }
        assert!(text.contains(note), "{text}");
        assert!(p.contains(&e(note).to_string()), "{p}");
    }
}
