//! Mitochondrial variants (step 20): the Mutect2 chrM calls with the
//! D-loop length-variable tracts, ClinVar and gnomAD on each call, the confirmed disease
//! variants of assets/mito_confirmed.tsv, eKLIPse's large deletions and the
//! mtDNA copies per cell.

use og_summary::mito::UNRESOLVED_ALLELE_FILTER;
use pycompat::json::Value;

use crate::html;
use crate::model::{
    Card, Cell, Colour, HtmlPart, Inline, Layout, Line, Malformed, Section, Summary, Table, get,
    is_str, need, num, py, truthy,
};
use crate::notes::{MITO_COPIES_NOTE, MITO_DELETION_NOTE, MITO_NOTE, MITO_POLYC_NOTE};
use crate::sections::pgx::{items, or_none, or_text, text_of};
use crate::text;

const UNRESOLVED: &str = "origin unresolved (possible contamination)";
/// A named deletion below the list floor: a trace, not a disease load.
const MITO_DELETION_LOW_LEVEL: &str = "Low level: traces like this build up with age in healthy tissue and do not by themselves indicate the disease named here.";
const UNRESOLVED_FILTER_TEXT: &str = "unresolved allele filter";
pub const UNRESOLVED_PLP_LABEL: &str = "ClinVar P/LP observations with unresolved allele filters";
const CLINVAR_NOT_ASSESSED: &str = "not assessed (no ClinVar file)";

/// The ClinVar P/LP count of step 20's annotation, `None` when no ClinVar
/// file was given (`clinvar` is `not annotated: ...`): then no allele was
/// looked up, and a 0 would claim a search that did not happen. Older
/// summaries still carry a 0 there.
fn clinvar_plp(a: &Value, ap: &str) -> Result<Option<String>, Malformed> {
    if matches!(
        get(a, "clinvar", ap)?,
        Some(Value::Str(v)) if v.starts_with("not annotated")
    ) {
        return Ok(None);
    }
    get(a, "clinvar_plp", ap)?
        .map_or(Ok("0".into()), py)
        .map(Some)
}

/// Whether the catalog hit has usable evidence attributable to the sample.
pub fn confirmed_sample_call(v: &Value) -> bool {
    let Value::Object(row) = v else {
        return false;
    };
    !row.get("origin_unresolved").is_some_and(truthy)
        && !matches!(row.get("filter"), Some(Value::Str(filter)) if filter != "PASS")
}

/// `"."` for a value that is missing, empty or `.`, else its text.
fn val(x: Option<&Value>) -> Result<String, Malformed> {
    match x {
        None | Some(Value::Null) => Ok(".".into()),
        Some(Value::Str(s)) if s.is_empty() || s == "." => Ok(".".into()),
        Some(v) => py(v),
    }
}

/// gnomAD's site filter of a call's allele when the site failed it
/// (indel_stack, npg, artifact_prone_site...); `None` for PASS or none.
fn gnomad_filtered(v: &Value) -> Result<Option<String>, Malformed> {
    let f = val(get(
        v,
        "gnomad_filter",
        "sections.mito.data.annotation.variants[]",
    )?)?;
    Ok((!matches!(f.as_str(), "" | "." | "PASS")).then_some(f))
}

/// ClinVar's CLNSIG when the submitter gave no classification, and how a report writes it.
const CLINVAR_NO_CLASS: &str = "not_provided";
const NO_CLASS_TEXT: &str = "no classification provided";

/// The conditions of a CLNDN list, without the placeholders ClinVar puts beside
/// a named one, or in place of one; `None` when it names none.
fn named_conditions(list: &str) -> Option<String> {
    let named: Vec<&str> = list
        .split('|')
        .filter(|c| !matches!(*c, "" | "." | "not_provided" | "not_specified"))
        .collect();
    (!named.is_empty()).then(|| named.join("|"))
}

/// Why a ClinVar P/LP row is left out of the count (`og summary collect`:
/// a 0-star record, or a trait of cultured cells), when it is.
fn not_counted(v: &Value, p: &str) -> Result<Option<String>, Malformed> {
    get(v, "clinvar_not_counted", p)?
        .filter(|x| truthy(x))
        .map(py)
        .transpose()
}

/// One annotated chrM call as a line.
pub fn mito_variant_text(v: &Value) -> Result<String, Malformed> {
    let p = "sections.mito.data.annotation.variants[]";
    let g = |k: &str| get(v, k, p);
    let cv = val(g("clinvar_significance")?)?;
    let listed = val(g("clinvar_condition")?)?;
    let condition = named_conditions(&listed);
    let cv = if cv == "." {
        "not in ClinVar".to_owned()
    } else if cv == CLINVAR_NO_CLASS {
        condition.map_or_else(
            || format!("ClinVar {NO_CLASS_TEXT}"),
            |c| format!("ClinVar {NO_CLASS_TEXT} (condition: {c})"),
        )
    } else {
        let review = val(g("clinvar_review")?)?;
        // `.` says that the file gives no condition; a placeholder says nothing.
        let absent = listed == ".";
        condition.or(absent.then_some(listed)).map_or_else(
            || format!("ClinVar {cv} ({review})"),
            |c| format!("ClinVar {cv} ({review}; {c})"),
        )
    };
    let gn = if val(g("gnomad_af_hom")?)? == "." {
        "not in gnomAD".to_owned()
    } else {
        format!(
            "gnomAD{} AF hom {}, het {}",
            gnomad_filtered(v)?.map_or_else(String::new, |f| format!(" (filtered: {f})")),
            py(need(v, "gnomad_af_hom", p)?)?,
            val(g("gnomad_af_het")?)?
        )
    };
    let mut flags = Vec::new();
    if g("polyc")?.is_some_and(truthy) {
        flags.push("length-variable tract");
    }
    if g("origin_edge")?.is_some_and(truthy) {
        flags.push("origin edge");
    }
    if g("low_af")?.is_some_and(truthy) {
        flags.push("low AF (<10%)");
    }
    if g("artifact_prone")?.is_some_and(truthy) {
        flags.push(ARTIFACT_PRONE_TEXT);
    }
    if g("origin_unresolved")?.is_some_and(truthy) {
        flags.push(UNRESOLVED);
    }
    if is_str(g("filter")?, UNRESOLVED_ALLELE_FILTER) {
        flags.push(UNRESOLVED_FILTER_TEXT);
    }
    let not_counted = not_counted(v, p)?;
    flags.extend(not_counted.as_deref());
    let tail = if flags.is_empty() {
        String::new()
    } else {
        format!("  {}", flags.join("; "))
    };
    Ok(format!(
        "chrM:{} {}>{}  AF {}  {cv}  {gn}{tail}",
        py(need(v, "pos", p)?)?,
        py(need(v, "ref", p)?)?,
        py(need(v, "alt", p)?)?,
        val(g("af")?)?
    ))
}

/// The flag on a call at one of the artifact-prone chrM sites.
const ARTIFACT_PRONE_TEXT: &str = "artifact-prone site";

/// The line or stat label for heteroplasmic calls at artifact-prone sites,
/// which the summary counts apart from the heteroplasmic count.
fn artifact_label(d: &Section<'_>) -> Result<String, Malformed> {
    let sites = match d.get("artifact_prone_sites")?.filter(|v| truthy(v)) {
        Some(r) => items(Some(r), "sections.mito.data.artifact_prone_sites")?
            .iter()
            .map(|x| text_of(x, "an artifact-prone site"))
            .collect::<Result<Vec<_>, _>>()?
            .join(", "),
        None => "m.301, m.302, m.310, m.316, m.3107, m.16182".to_owned(),
    };
    Ok(format!(
        "Flagged at artifact-prone sites, not in the heteroplasmic count ({sites}; often \
         technical, confirm before acting)"
    ))
}

/// The annotation block, `{}` when the summary has none.
fn annotation<'a>(d: &Section<'a>) -> Result<Option<&'a Value>, Malformed> {
    Ok(d.get("annotation")?.filter(|v| truthy(v)))
}

/// Step 20's lines under the counts, the same in both reports.
pub fn mito_lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut lines = Vec::new();
    if let Some(note) = d.get("contamination_note")?.filter(|v| truthy(v)) {
        lines.push(py(note)?);
    }
    if let Some(n) = d.get("heteroplasmic_origin_edge")?.filter(|v| truthy(v)) {
        let regions = match d.get("origin_edge_regions")?.filter(|v| truthy(v)) {
            Some(r) => items(Some(r), "sections.mito.data.origin_edge_regions")?
                .iter()
                .map(|x| text_of(x, "an origin-edge region"))
                .collect::<Result<Vec<_>, _>>()?
                .join(", "),
            None => "m.1-500, m.16000-16569".to_owned(),
        };
        lines.push(format!(
            "Flagged near chrM origin ({regions}; circular-reference edge): {}",
            py(n)?
        ));
    }
    if let Some(n) = d.get("heteroplasmic_low_af")?.filter(|v| truthy(v)) {
        lines.push(format!(
            "Flagged low-AF heteroplasmy (AF < 10%): {}",
            py(n)?
        ));
    }
    if let Some(n) = d.get("heteroplasmic_artifact_prone")?.filter(|v| truthy(v)) {
        lines.push(format!("{}: {}", artifact_label(d)?, py(n)?));
    }
    if let Some(sp) = d.get("shifted_pass")?.filter(|v| truthy(v)) {
        lines.push(format!(
            "Shifted-reference pass: {} (control region re-called across the origin)",
            py(sp)?
        ));
    }
    let pc = items(
        d.get("polyc_heteroplasmic")?.filter(|v| truthy(v)),
        "sections.mito.data.polyc_heteroplasmic",
    )?;
    if d.get("polyc_heteroplasmic")?.is_some() {
        let tracts: Result<Vec<String>, Malformed> = items(
            d.get("polyc_tracts")?.filter(|v| truthy(v)),
            "sections.mito.data.polyc_tracts",
        )?
        .iter()
        .map(|t| text_of(t, "a length-variable tract"))
        .collect();
        lines.push(if has_substitution(pc)? {
            format!(
                "Calls in the D-loop length-variable tracts ({}; length variants and substitutions, common and artefact-prone): {}",
                tracts?.join(", "),
                pc.len()
            )
        } else {
            format!(
                "Length heteroplasmy in the D-loop length-variable tracts ({}; common, usually technical): {}",
                tracts?.join(", "),
                pc.len()
            )
        });
        for x in pc {
            lines.push(format!("  {}", polyc_text(x)?));
        }
    }
    if let Some(a) = annotation(d)? {
        let ap = "sections.mito.data.annotation";
        if let Some(src) = get(a, "source", ap)?.filter(|v| truthy(v)) {
            lines.push(format!(
                "Annotation ({}): ClinVar {}; gnomAD {}",
                py(src)?,
                or_text(get(a, "clinvar", ap)?, "unknown")?,
                or_text(get(a, "gnomad", ap)?, "unknown")?
            ));
            if let Some(n) = get(a, "numt", ap)?.filter(|v| truthy(v)) {
                lines.push(numt_text(n)?);
            }
            lines.push(format!(
                "ClinVar pathogenic or likely pathogenic: {}",
                clinvar_plp(a, ap)?.unwrap_or_else(|| CLINVAR_NOT_ASSESSED.to_owned())
            ));
            if let Some(n) = get(a, "clinvar_plp_unresolved_filter", ap)?.filter(|v| truthy(v)) {
                lines.push(format!("{UNRESOLVED_PLP_LABEL}: {}", py(n)?));
            }
            let vs = get(a, "variants", ap)?.filter(|v| truthy(v));
            if vs.is_some() {
                lines.push(
                    "Heteroplasmic, or in ClinVar with a class other than benign or with no class but a named condition:".to_owned(),
                );
                for v in items(vs, ap)? {
                    lines.push(format!("  {}", mito_variant_text(v)?));
                }
            }
        } else if let Some(n) = get(a, "note", ap)?.filter(|v| truthy(v)) {
            lines.push(format!("ClinVar and gnomAD: not annotated ({})", py(n)?));
        }
    }
    lines.extend(mito_extended_lines(d)?);
    Ok(lines)
}

/// The warning of an annotation whose NuMT filter marked nothing.
fn numt_text(n: &Value) -> Result<String, Malformed> {
    Ok(format!(
        "NuMT filter: {}. No call was checked against nuclear copies of mtDNA, so \
         low-level heteroplasmy here can come from nuclear copies of mtDNA.",
        py(n)?
    ))
}

/// One length heteroplasmy in a length-variable tract: `variant  AF af`.
fn polyc_text(x: &Value) -> Result<String, Malformed> {
    let p = "sections.mito.data.polyc_heteroplasmic[]";
    Ok(format!(
        "{}  AF {}{}",
        py(need(x, "variant", p)?)?,
        py(need(x, "af", p)?)?,
        if polyc_substitution(x)? {
            "  (substitution, not a length change; not counted as heteroplasmy)"
        } else {
            ""
        }
    ))
}

/// Whether a poly-C tract call is a base change rather than a length change.
pub fn polyc_substitution(x: &Value) -> Result<bool, Malformed> {
    Ok(get(
        x,
        "substitution",
        "sections.mito.data.polyc_heteroplasmic[]",
    )?
    .is_some_and(truthy))
}

fn has_substitution(pc: &[Value]) -> Result<bool, Malformed> {
    for x in pc {
        if polyc_substitution(x)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// One confirmed disease variant.
pub fn mito_confirmed_text(v: &Value) -> Result<String, Malformed> {
    let p = "sections.mito.data.confirmed[]";
    let pmids = text_of(need(v, "pmids", p)?, "a confirmed variant's PubMed ids")?;
    let uncertainty = if get(v, "origin_unresolved", p)?.is_some_and(truthy) {
        format!(" Call {UNRESOLVED}.")
    } else if is_str(get(v, "filter", p)?, UNRESOLVED_ALLELE_FILTER) {
        " Call has an unresolved allele filter status, so it is not counted.".to_owned()
    } else if !confirmed_sample_call(v) {
        " Call failed the allele filter.".to_owned()
    } else {
        String::new()
    };
    Ok(format!(
        "{} ({})  AF {}  filter {}  {}; ClinVar {}; PMID {}. {}{uncertainty}",
        py(need(v, "hgvs", p)?)?,
        py(need(v, "gene", p)?)?,
        or_text(get(v, "af", p)?, ".")?,
        or_text(get(v, "filter", p)?, ".")?,
        py(need(v, "disease", p)?)?,
        py(need(v, "clinvar_id", p)?)?,
        pmids.replace(';', ", "),
        py(need(v, "note", p)?)?
    ))
}

/// `x + d` as Python adds a number to an int or a float, or `None` when
/// an int breakpoint at the i128 limit has no base next to it.
fn plus(x: &Value, d: i128) -> Result<Option<String>, Malformed> {
    match x {
        Value::Int(i) => Ok(i.checked_add(d).map(|n| n.to_string())),
        Value::Bool(b) => Ok(Some((i128::from(*b) + d).to_string())),
        Value::Float(f) => py(&Value::Float(f + d as f64)).map(Some),
        _ => Err(Malformed("a deletion breakpoint is not a number".into())),
    }
}

/// One large deletion: its span (across the origin when the 3' breakpoint
/// comes first), its level, and the confirmed deletion it matches.
pub fn mito_deletion_text(r: &Value) -> Result<String, Malformed> {
    let p = "sections.mito.data.deletions.listed[]";
    let (b5, b3) = (need(r, "bkp5", p)?, need(r, "bkp3", p)?);
    let (n5, n3) = match (num(Some(b5)), num(Some(b3))) {
        (Some(a), Some(b)) => (a, b),
        _ => return Err(Malformed("a deletion breakpoint is not a number".into())),
    };
    let span = match (plus(b5, 1)?, plus(b3, -1)?) {
        (Some(s5), Some(s3)) if n3 > n5 => {
            format!("m.{s5}_{s3}del ({} bp)", py(need(r, "length", p)?)?)
        }
        (Some(s5), Some(s3)) => format!(
            "m.{s5} to m.{s3} across the origin ({} bp)",
            or_none(get(r, "length", p)?)?
        ),
        // No deleted base next to a breakpoint at the i128 limit: show the
        // breakpoints as written; same_deletion gives the row its mismatch text.
        _ => format!("breakpoints {} and {}, span not computed", py(b5)?, py(b3)?),
    };
    let mut out = format!("{span}  level {}%", py(need(r, "level_pct", p)?)?);
    let known = get(r, "known", p)?.filter(|v| truthy(v));
    if let Some(k) = known.filter(|k| !same_deletion(r, k)) {
        // A summary written before the junction test may name a deletion
        // that is not the listed one (5,077 bp, within 50 bp of both ends).
        let kp = "sections.mito.data.deletions.listed[].known";
        out += &format!(
            "  named {} by an older summary, but its reported breakpoints do not establish a match to it (another length or position): the catalog assigns it no ClinVar ID; collect the summary again, and confirm the breakpoints",
            py(need(k, "hgvs", kp)?)?
        );
    } else if let Some(k) = known {
        let kp = "sections.mito.data.deletions.listed[].known";
        let pmids = text_of(need(k, "pmids", kp)?, "a deletion's PubMed ids")?;
        if get(r, "low_level", p)?.is_some_and(truthy) {
            out += &format!("  {MITO_DELETION_LOW_LEVEL}");
        }
        out += &format!(
            "  {}; ClinVar {} ({}); PMID {}",
            py(need(k, "disease", kp)?)?,
            py(need(k, "clinvar_id", kp)?)?,
            py(need(k, "hgvs", kp)?)?,
            pmids.replace(';', ", ")
        );
    }
    if let Some(n) = get(r, "near_known", p)?.filter(|v| truthy(v)) {
        // Close to a listed deletion, but its breakpoints do not match it:
        // the catalog gives it no ClinVar ID. Breakpoints from short reads
        // can be imprecise, so the text asks to confirm them.
        out += &format!(
            "  near the listed deletion {}, but its reported breakpoints do not establish a match to it (another length or position): the catalog assigns it no ClinVar ID; confirm the breakpoints",
            py(n)?
        );
    }
    // A near row carries the flag as `near_origin_unresolved`, which
    // readers older than `near_known` ignore.
    if get(r, "origin_unresolved", p)?.is_some_and(truthy)
        || get(r, "near_origin_unresolved", p)?.is_some_and(truthy)
    {
        out += &format!("  {UNRESOLVED}");
    }
    Ok(out)
}

/// The copy-number line: the copies per cell, or why there are none.
pub fn mito_copies_text(c: &Value) -> Result<String, Malformed> {
    let p = "sections.mito.data.copies";
    if is_str(get(c, "status", p)?, "called") {
        return Ok(format!(
            "mtDNA copy number: {} per cell (chrM depth {} times the autosomal depth)",
            py(need(c, "mtdna_copies", p)?)?,
            py(need(c, "depth_ratio", p)?)?
        ));
    }
    let reason = get(c, "reason", p)?;
    let why = if is_str(reason, "low_autosomal_depth") {
        "too few autosomal reads: a sliced BAM, a panel or a shallow genome".to_owned()
    } else if is_str(reason, "no_chrM_reads") {
        "no chrM reads in the BAM".to_owned()
    } else {
        or_text(reason, "unknown")?
    };
    Ok(format!("mtDNA copy number: not assessed ({why})"))
}

/// The common deletion's left-aligned first deleted base: between its two
/// 13 bp direct repeats (Schon 1989, PMID 2711184) ClinVar 430680's
/// right-aligned m.8483_13459del can be written from 8470 to 8483. A known
/// row without its own `pos` (a summary written before it carried one) is
/// given this bound only for that allele.
const COMMON_DELETION: (&str, &str, i64) = ("430680", "m.8483_13459del", 8470);

/// Whether a listed deletion is the one its `known` names, by the test
/// `og summary collect` applies: the same length as the listed deletion
/// (`known.hgvs`, ClinVar's right-aligned `m.START_ENDdel`), with its first
/// deleted base from the allele's left-aligned start (`known.pos`) to START.
/// A row without `pos` gets the common deletion's bound for that allele and
/// START alone for any other, so only the exact HGVS coordinates match. A
/// summary written before that test may carry `known` for a deletion that
/// fails it.
pub fn same_deletion(r: &Value, k: &Value) -> bool {
    fn field<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
        match v {
            Value::Object(m) => m.get(key),
            _ => None,
        }
    }
    let n = |v: Option<&Value>| match v {
        Some(Value::Int(i)) => i64::try_from(*i).ok(),
        Some(Value::Float(f)) if f.fract() == 0.0 => Some(*f as i64),
        _ => None,
    };
    let (Some(b5), Some(b3)) = (n(field(r, "bkp5")), n(field(r, "bkp3"))) else {
        return false;
    };
    let Some(Value::Str(hgvs)) = field(k, "hgvs") else {
        return false;
    };
    let Some((start, end)) = hgvs
        .strip_prefix("m.")
        .and_then(|h| h.strip_suffix("del"))
        .and_then(|h| h.split_once('_'))
        .and_then(|(a, b)| Some((a.parse::<i64>().ok()?, b.parse::<i64>().ok()?)))
    else {
        return false;
    };
    let left = match n(field(k, "pos")) {
        Some(pos) if pos <= start => pos,
        Some(_) => return false,
        None => match field(k, "clinvar_id") {
            Some(Value::Str(id))
                if (id.as_str(), hgvs.as_str()) == (COMMON_DELETION.0, COMMON_DELETION.1) =>
            {
                COMMON_DELETION.2
            }
            _ => start,
        },
    };
    let (Some(ds), Some(de)) = (b5.checked_add(1), b3.checked_sub(1)) else {
        return false;
    };
    let (Some(len), Some(span)) = (de.checked_sub(ds), end.checked_sub(start)) else {
        return false;
    };
    len == span && (left..=start).contains(&ds)
}

/// The listed deletions and how many of them the confirmed list names
/// (only those that pass [`same_deletion`]).
fn listed(dl: &Value) -> Result<(&[Value], usize), Malformed> {
    let rows = items(
        Some(need(dl, "listed", "sections.mito.data.deletions")?),
        "sections.mito.data.deletions.listed",
    )?;
    let mut named = 0;
    for r in rows {
        if get(r, "known", "sections.mito.data.deletions.listed[]")?
            .filter(|k| truthy(k))
            .is_some_and(|k| same_deletion(r, k))
        {
            named += 1;
        }
    }
    Ok((rows, named))
}

/// The listed variants are a few common ones, so a zero says nothing of the rest.
const MITO_LISTED_SCOPE: &str = "Other disease-causing mtDNA variants show only in the ClinVar pathogenic or likely pathogenic count, when ClinVar is annotated.";

/// Step 20's confirmed variants, large deletions and copy number, the same
/// in both reports.
pub fn mito_extended_lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut lines = Vec::new();
    if let Some(conf) = d.get("confirmed")? {
        let conf = items(Some(conf), "sections.mito.data.confirmed")?;
        lines.push(format!(
            "Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): {}",
            conf.iter().filter(|v| confirmed_sample_call(v)).count()
        ));
        for v in conf {
            lines.push(format!("  {}", mito_confirmed_text(v)?));
        }
        lines.push(format!("  {MITO_LISTED_SCOPE}"));
    }
    if let Some(n) = d.get("confirmed_note")?.filter(|v| truthy(v)) {
        lines.push(format!(
            "Listed mtDNA disease variants: not checked ({})",
            py(n)?
        ));
    }
    if let Some(dl) = d.get("deletions")?.filter(|v| truthy(v)) {
        let (rows, named) = listed(dl)?;
        let dp = "sections.mito.data.deletions";
        lines.push(format!(
            "Large deletions (eKLIPse): {}, of them {named} named in assets/mito_confirmed.tsv; listed: named \
             ones, unnamed ones near a listed deletion (no ClinVar ID) and any at {}% or more",
            py(need(dl, "total", dp)?)?,
            py(need(dl, "list_floor_pct", dp)?)?
        ));
        for r in rows {
            lines.push(format!("  {}", mito_deletion_text(r)?));
        }
        lines.push(MITO_DELETION_NOTE.to_owned());
    } else if let Some(n) = d.get("deletions_note")?.filter(|v| truthy(v)) {
        lines.push(format!("Large deletions: not looked for ({})", py(n)?));
    }
    if let Some(c) = d.get("copies")?.filter(|v| truthy(v)) {
        lines.push(mito_copies_text(c)?);
        if is_str(get(c, "status", "sections.mito.data.copies")?, "called") {
            lines.push(MITO_COPIES_NOTE.to_owned());
        }
    } else if let Some(n) = d.get("copies_note")?.filter(|v| truthy(v)) {
        lines.push(format!("mtDNA copy number: not counted ({})", py(n)?));
    }
    Ok(lines)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "mito", Some("Mitochondrial Variants (Mutect2)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = s.section("mito");
        w.push(format!("  PASS variants: {}", py(d.need("pass")?)?));
        w.push(format!(
            "  Heteroplasmic (AF 0.05 to 0.95, outside the D-loop length-variable tracts): {}",
            py(d.need("heteroplasmic")?)?
        ));
        w.extend(mito_lines(&d)?.into_iter().map(|l| format!("  {l}")));
        if d.get("polyc_heteroplasmic")?.is_some_and(truthy) {
            w.push(format!("  {MITO_POLYC_NOTE}"));
        }
        w.push(format!("  {MITO_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

fn stat(label: &str, value: Inline) -> Line {
    Line::Stat(label.to_owned(), value)
}

fn count(n: String, any: bool) -> Inline {
    Inline::Badge(n, if any { Colour::Yellow } else { Colour::Gray })
}

/// The HTML report's card: full width when it holds the table of annotated
/// calls.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let mi = s.section("mito");
    let empty = Value::Object(Default::default());
    let ma = annotation(&mi)?.unwrap_or(&empty);
    let ap = "sections.mito.data.annotation";
    let pc = items(
        mi.get("polyc_heteroplasmic")?.filter(|v| truthy(v)),
        "sections.mito.data.polyc_heteroplasmic",
    )?;
    let mut caveats = Vec::new();
    let mut body = vec![
        stat(
            "chrM variants (PASS)",
            Inline::Text(or_none(mi.get("pass")?)?),
        ),
        stat(
            "Heteroplasmic (AF 0.05 to 0.95, outside the D-loop length-variable tracts)",
            Inline::Text(or_none(mi.get("heteroplasmic")?)?),
        ),
        stat(
            if has_substitution(pc)? {
                "Calls in the D-loop length-variable tracts (length variants and substitutions)"
            } else {
                "Length heteroplasmy in the D-loop length-variable tracts"
            },
            Inline::Text(pc.len().to_string()),
        ),
    ];
    if let Some(n) = mi.get("heteroplasmic_origin_edge")?.filter(|v| truthy(v)) {
        body.push(stat(
            "Flagged near chrM origin (origin edge)",
            count(py(n)?, true),
        ));
    }
    if let Some(n) = mi.get("heteroplasmic_low_af")?.filter(|v| truthy(v)) {
        body.push(stat(
            "Flagged low-AF heteroplasmy (low AF, <10%)",
            count(py(n)?, true),
        ));
    }
    if let Some(n) = mi
        .get("heteroplasmic_artifact_prone")?
        .filter(|v| truthy(v))
    {
        body.push(stat(&artifact_label(&mi)?, count(py(n)?, true)));
    }
    if let Some(sp) = mi.get("shifted_pass")?.filter(|v| truthy(v)) {
        body.push(stat("Shifted-reference pass", Inline::Text(py(sp)?)));
    }
    for x in pc {
        body.push(Line::Note(polyc_text(x)?));
    }
    if !pc.is_empty() {
        caveats.push(MITO_POLYC_NOTE);
    }
    if let Some(note) = mi.get("contamination_note")?.filter(|v| truthy(v)) {
        body.push(Line::Note(py(note)?));
    }
    let variants = get(ma, "variants", ap)?.filter(|v| truthy(v));
    if get(ma, "source", ap)?.is_some_and(truthy) {
        let plp = get(ma, "clinvar_plp", ap)?;
        body.push(stat(
            "ClinVar pathogenic or likely pathogenic",
            match clinvar_plp(ma, ap)? {
                Some(n) => count(n, plp.is_some_and(truthy)),
                None => Inline::Text(CLINVAR_NOT_ASSESSED.to_owned()),
            },
        ));
        if let Some(n) = get(ma, "clinvar_plp_unresolved_filter", ap)?.filter(|v| truthy(v)) {
            body.push(stat(UNRESOLVED_PLP_LABEL, count(py(n)?, true)));
        }
        if let Some(vs) = variants {
            let vp = "sections.mito.data.annotation.variants[]";
            let vs_items = items(Some(vs), ap)?;
            let has_flags = vs_items.iter().any(|v| {
                get(v, "origin_edge", vp).ok().flatten().is_some_and(truthy)
                    || get(v, "low_af", vp).ok().flatten().is_some_and(truthy)
                    || get(v, "artifact_prone", vp)
                        .ok()
                        .flatten()
                        .is_some_and(truthy)
                    || get(v, "origin_unresolved", vp)
                        .ok()
                        .flatten()
                        .is_some_and(truthy)
                    || is_str(
                        get(v, "filter", vp).ok().flatten(),
                        UNRESOLVED_ALLELE_FILTER,
                    )
                    || not_counted(v, vp).ok().flatten().is_some()
            });
            let mut rows = Vec::new();
            for v in vs_items {
                let g = |k: &str| -> Result<Cell, Malformed> {
                    Ok(Cell::Text(or_none(get(v, k, vp)?)?))
                };
                let pos = need(v, "pos", vp)?;
                let mut row = vec![
                    Cell::Text(format!(
                        "chrM:{} {}>{}",
                        py(pos)?,
                        py(need(v, "ref", vp)?)?,
                        py(need(v, "alt", vp)?)?
                    )),
                    g("af")?,
                    if is_str(get(v, "clinvar_significance", vp)?, CLINVAR_NO_CLASS) {
                        Cell::Text(NO_CLASS_TEXT.to_owned())
                    } else {
                        g("clinvar_significance")?
                    },
                    g("clinvar_review")?,
                    match g("clinvar_condition")? {
                        Cell::Text(list) => {
                            Cell::Text(named_conditions(&list).unwrap_or_else(|| ".".into()))
                        }
                        other => other,
                    },
                    match (gnomad_filtered(v)?, g("gnomad_af_hom")?) {
                        (Some(f), Cell::Text(hom)) => {
                            Cell::Text(format!("{hom} (gnomAD filtered: {f})"))
                        }
                        (_, hom) => hom,
                    },
                    g("gnomad_af_het")?,
                    Cell::Text(if get(v, "polyc", vp)?.is_some_and(truthy) {
                        "yes".into()
                    } else {
                        String::new()
                    }),
                ];
                if has_flags {
                    let mut flags = Vec::new();
                    if get(v, "origin_edge", vp)?.is_some_and(truthy) {
                        flags.push("origin edge");
                    }
                    if get(v, "low_af", vp)?.is_some_and(truthy) {
                        flags.push("low AF (<10%)");
                    }
                    if get(v, "artifact_prone", vp)?.is_some_and(truthy) {
                        flags.push(ARTIFACT_PRONE_TEXT);
                    }
                    if get(v, "origin_unresolved", vp)?.is_some_and(truthy) {
                        flags.push(UNRESOLVED);
                    }
                    if is_str(get(v, "filter", vp)?, UNRESOLVED_ALLELE_FILTER) {
                        flags.push(UNRESOLVED_FILTER_TEXT);
                    }
                    let not_counted = not_counted(v, vp)?;
                    flags.extend(not_counted.as_deref());
                    row.push(Cell::Text(flags.join("; ")));
                }
                row.push(Cell::Viewer(if truthy(pos) {
                    Some(format!("chrM:{}", py(pos)?))
                } else {
                    None
                }));
                rows.push(row);
            }
            let mut head: Vec<String> = [
                "Variant",
                "AF",
                "ClinVar",
                "Review",
                "Condition",
                "gnomAD AF hom",
                "gnomAD AF het",
                "Length-variable tract",
            ]
            .map(str::to_owned)
            .to_vec();
            if has_flags {
                head.push("Flags".to_owned());
            }
            body.push(Line::Table(Table {
                head,
                rows,
                viewer: true,
                layout: Layout::OneLine,
            }));
            body.push(Line::ViewerNote);
        }
        body.push(Line::Note(format!(
            "ClinVar {}; gnomAD {}",
            or_text(get(ma, "clinvar", ap)?, "unknown")?,
            or_text(get(ma, "gnomad", ap)?, "unknown")?
        )));
        if let Some(n) = get(ma, "numt", ap)?.filter(|v| truthy(v)) {
            body.push(Line::Note(numt_text(n)?));
        }
    } else if let Some(n) = get(ma, "note", ap)?.filter(|v| truthy(v)) {
        body.push(Line::Note(format!(
            "ClinVar and gnomAD: not annotated ({})",
            py(n)?
        )));
    }
    if let Some(conf) = mi.get("confirmed")? {
        let conf = items(Some(conf), "sections.mito.data.confirmed")?;
        let confirmed = conf.iter().filter(|v| confirmed_sample_call(v)).count();
        body.push(stat(
            "Listed mtDNA disease variants (short list; not a full screen)",
            count(confirmed.to_string(), confirmed > 0),
        ));
        for v in conf {
            body.push(Line::Note(mito_confirmed_text(v)?));
        }
        body.push(Line::Note(MITO_LISTED_SCOPE.to_owned()));
    }
    if let Some(dl) = mi.get("deletions")?.filter(|v| truthy(v)) {
        let (rows, named) = listed(dl)?;
        body.push(stat(
            "Large deletions (eKLIPse)",
            Inline::Text(py(need(dl, "total", "sections.mito.data.deletions")?)?),
        ));
        body.push(stat(
            "Named in the confirmed list",
            count(named.to_string(), named > 0),
        ));
        for r in rows {
            body.push(Line::Note(mito_deletion_text(r)?));
        }
        caveats.push(MITO_DELETION_NOTE);
    } else if let Some(n) = mi.get("deletions_note")?.filter(|v| truthy(v)) {
        body.push(Line::Note(format!(
            "Large deletions: not looked for ({})",
            py(n)?
        )));
    }
    if let Some(mc) = mi.get("copies")?.filter(|v| truthy(v)) {
        let called = is_str(get(mc, "status", "sections.mito.data.copies")?, "called");
        body.push(stat(
            "mtDNA copies per cell",
            Inline::Text(if called {
                py(need(mc, "mtdna_copies", "sections.mito.data.copies")?)?
            } else {
                "not assessed".into()
            }),
        ));
        body.push(Line::Note(mito_copies_text(mc)?));
        if called {
            caveats.push(MITO_COPIES_NOTE);
        }
    } else if let Some(n) = mi.get("copies_note")?.filter(|v| truthy(v)) {
        body.push(Line::Note(format!(
            "mtDNA copy number: not counted ({})",
            py(n)?
        )));
    }
    caveats.push(MITO_NOTE);
    let card = html::card(
        &mi,
        Card {
            title: "Mitochondrial Analysis".into(),
            full: variants.is_some(),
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
    use super::*;

    #[test]
    fn breakpoint_or_span_arithmetic_that_overflows_is_not_the_same_deletion() {
        let row = |b5: i64, b3: i64| {
            pycompat::json::loads(&format!(r#"{{"bkp5": {b5}, "bkp3": {b3}}}"#)).unwrap()
        };
        let known = |hgvs: &str, pos: i64| {
            pycompat::json::loads(&format!(r#"{{"hgvs": "{hgvs}", "pos": {pos}}}"#)).unwrap()
        };
        // Wrapped b5 + 1 and b3 - 1 would give a 10 bp span at i64::MIN.
        assert!(!same_deletion(
            &row(i64::MAX, i64::MIN + 11),
            &known("m.0_10del", i64::MIN)
        ));
        assert!(!same_deletion(&row(0, i64::MIN), &known("m.1_2del", 0)));
        // end - start overflows.
        assert!(!same_deletion(
            &row(0, 2),
            &known(&format!("m.{}_{}del", i64::MIN, i64::MAX), i64::MIN)
        ));
        // A real match still matches.
        assert!(same_deletion(
            &row(8469, 13447),
            &known("m.8470_13446del", 8470)
        ));
    }

    /// A breakpoint at the i128 limit has no base next to it: the row
    /// shows its raw breakpoints, keeps its mismatch text, and does not
    /// fail the section.
    #[test]
    fn a_breakpoint_at_the_integer_limit_shows_the_raw_breakpoints() {
        let row = |b5: i128, b3: i128| {
            pycompat::json::loads(&format!(
                r#"{{"bkp5": {b5}, "bkp3": {b3}, "length": 10, "level_pct": 5.0, "known": {{"hgvs": "m.8483_13459del", "pos": 8470}}}}"#
            ))
            .unwrap()
        };
        for (b5, b3) in [(0, i128::MIN), (i128::MAX, 0), (i128::MAX, i128::MIN)] {
            let text = mito_deletion_text(&row(b5, b3)).expect("the row renders");
            assert!(
                text.starts_with(&format!(
                    "breakpoints {b5} and {b3}, span not computed  level 5.0%"
                )),
                "{text}"
            );
            assert!(
                text.contains("named m.8483_13459del by an older summary, but its reported breakpoints do not establish a match"),
                "{text}"
            );
        }
        // Control: ordinary breakpoints keep the span.
        let plain = pycompat::json::loads(
            r#"{"bkp5": 8469, "bkp3": 13447, "length": 10, "level_pct": 5.0}"#,
        )
        .unwrap();
        let text = mito_deletion_text(&plain).unwrap();
        assert!(
            text.starts_with("m.8470_13446del (10 bp)  level 5.0%"),
            "{text}"
        );
    }

    fn confirmed(filter: &str) -> Value {
        pycompat::json::loads(&format!(
            r#"{{"hgvs": "m.3243A>G", "gene": "MT-TL1", "disease": "MELAS", "clinvar_id": "9589", "pmids": "1", "note": "Synthetic.", "af": "0.6", "filter": "{filter}"}}"#
        ))
        .unwrap()
    }

    #[test]
    fn an_unresolved_allele_status_is_not_read_as_a_failure() {
        let unresolved = confirmed(UNRESOLVED_ALLELE_FILTER);
        assert!(!confirmed_sample_call(&unresolved));
        let line = mito_confirmed_text(&unresolved).unwrap();
        assert!(
            line.ends_with(" Call has an unresolved allele filter status, so it is not counted."),
            "{line}"
        );
        assert!(!line.contains("failed"), "{line}");

        let failed = confirmed("base_qual");
        assert!(!confirmed_sample_call(&failed));
        assert!(
            mito_confirmed_text(&failed)
                .unwrap()
                .ends_with(" Call failed the allele filter.")
        );

        let passed = confirmed("PASS");
        assert!(confirmed_sample_call(&passed));
        assert!(
            mito_confirmed_text(&passed)
                .unwrap()
                .ends_with("Synthetic.")
        );
    }

    /// A gnomAD site that failed gnomAD's own filters keeps its numbers,
    /// and the line names the filter.
    #[test]
    fn a_filtered_gnomad_site_is_named_as_filtered() {
        let variant = |filter: &str| {
            pycompat::json::loads(&format!(
                r#"{{"pos": "65", "ref": "T", "alt": "TG", "af": "0.3", "clinvar_significance": ".",
                    "gnomad_af_hom": "5.31623e-05", "gnomad_af_het": "1.77208e-05"{filter}}}"#
            ))
            .unwrap()
        };
        let line = mito_variant_text(&variant(r#", "gnomad_filter": "indel_stack""#)).unwrap();
        assert!(
            line.contains("gnomAD (filtered: indel_stack) AF hom 5.31623e-05, het 1.77208e-05"),
            "{line}"
        );
        for passing in [r#", "gnomad_filter": "PASS""#, ""] {
            let line = mito_variant_text(&variant(passing)).unwrap();
            assert!(line.contains("gnomAD AF hom 5.31623e-05"), "{line}");
            assert!(!line.contains("filtered"), "{line}");
        }
    }
}
