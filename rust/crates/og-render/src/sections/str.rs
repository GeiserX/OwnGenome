//! Step 09's repeat expansions (ExpansionHunter) with Stranger's status
//! (step 9b): the loci outside the normal range, the loci it does not
//! grade, the readings of the repeats STRchive leaves out, and every locus
//! with its count, status and notes, the key loci first.

use pycompat::fmt::ljust;
use pycompat::json::Value;

use crate::html;
use crate::model::{
    Card, Cell, Colour, HtmlPart, Inline, Layout, Line, Malformed, Summary, Table, get, is_str,
    need, py, truthy,
};
use crate::notes::{EH_NOTE, NOT_GRADED_NOTE, RFC1_NOTE};
use crate::sections::paralogs::{done_badge, shows_body};
use crate::sections::rfc1::{motif_text, rfc1_text};
use crate::text;

const PATH: &str = "sections.expansions.data";

/// What the report says of an allele that was not sized from spanning
/// reads.
fn sizing_text(sizing: &str) -> Option<&'static str> {
    Some(match sizing {
        "flanking_only" => "size not determined (flanking reads only)",
        "in_repeat" => {
            "longer than a read (in-repeat reads only): shown as at least the interval's lower end"
        }
        "low_confidence" => {
            "low confidence (fewer than 2 spanning reads, or the interval reaches the disease range)"
        }
        "no_call" => "no call",
        _ => return None,
    })
}

/// `l.get(key)`.
fn at<'a>(l: &'a Value, key: &str) -> Result<Option<&'a Value>, Malformed> {
    get(l, key, &format!("{PATH}.loci[]"))
}

/// `(l.get(key) or "")` as text.
fn text_or_empty(l: &Value, key: &str) -> Result<String, Malformed> {
    match at(l, key)?.filter(|v| truthy(v)) {
        Some(v) => py(v),
        None => Ok(String::new()),
    }
}

/// `d.get(key) or []`.
fn list<'a>(d: &'a Value, key: &str) -> Result<&'a [Value], Malformed> {
    match get(d, key, PATH)?.filter(|v| truthy(v)) {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed(format!("{PATH}.{key} is not a list"))),
    }
}

/// The repeat count of a locus: an in-repeat allele as at least the lower
/// end of its interval, or `not sized` without one.
pub fn count(l: &Value) -> Result<String, Malformed> {
    let counts = py(need(l, "repeat_count", &format!("{PATH}.loci[]"))?)?;
    let counts: Vec<&str> = counts.split('/').collect();
    let sizing = text_or_empty(l, "allele_sizing")?;
    let sizing: Vec<&str> = sizing.split('/').collect();
    let cis = text_or_empty(l, "ci")?;
    let cis: Vec<&str> = cis.split('/').collect();
    let mut out = Vec::new();
    for (i, c) in counts.iter().enumerate() {
        let z = sizing.get(i).copied().unwrap_or("");
        let ci = if cis.len() == counts.len() {
            cis[i]
        } else if cis.len() == 1 {
            cis[0]
        } else {
            ""
        };
        let lo = ci.split('-').next().unwrap_or("");
        out.push(if z == "in_repeat" {
            if pycompat::text::isdigit(lo) {
                format!(">={lo}")
            } else {
                "not sized".to_owned()
            }
        } else {
            (*c).to_owned()
        });
    }
    Ok(out.join("/"))
}

/// The sizing outcome takes precedence over Stranger's status for a no-call.
pub fn status(l: &Value) -> Result<String, Malformed> {
    if is_str(at(l, "sizing")?, "no_call") {
        return Ok("no call".to_owned());
    }
    let st = at(l, "status")?.filter(|v| truthy(v));
    if st.is_none() && at(l, "not_graded")?.is_some_and(truthy) {
        return Ok("not graded".to_owned());
    }
    if is_str(st, "normal")
        && !is_str(at(l, "sizing")?, "sized")
        && !is_str(at(l, "sizing")?, "unknown")
    {
        return Ok("not sized".to_owned());
    }
    st.map_or(Ok(String::new()), py)
}

/// The TAF1 reference repeat is outside the insertion associated with XDP.
pub fn taf1_reference_repeat(l: &Value) -> Result<bool, Malformed> {
    Ok(matches!(
        text_or_empty(l, "locus")?.as_str(),
        "TAF1" | "XDP_TAF1"
    ))
}

/// The TAF1 reference repeat and isolated SCA8 tract are withheld.
/// Older summaries also lack STRchive source decisions for several loci.
pub fn withheld_in_saved_summary(d: &Value, l: &Value) -> Result<bool, Malformed> {
    let locus = text_or_empty(l, "locus")?;
    Ok(taf1_reference_repeat(l)?
        || locus == "ATXN8OS_CTA"
        || (!matches!(get(d, "withheld_by_source", PATH)?, Some(Value::Bool(true)))
            && matches!(locus.as_str(), "DMD" | "DIP2B" | "NIPA1" | "GOLGA8A")))
}

/// Saved summaries can contain a catalog flag without the locus-specific
/// reading or the original VCF evidence needed to reconstruct it.
fn recollection_note(l: &Value) -> Result<Option<&'static str>, Malformed> {
    if is_str(at(l, "sizing")?, "no_call")
        || !text_or_empty(l, "clinical_status")?.is_empty()
        || !text_or_empty(l, "status")?
            .split(',')
            .any(|status| matches!(status, "pre_mutation" | "full_mutation"))
    {
        return Ok(None);
    }
    Ok(match text_or_empty(l, "locus")?.as_str() {
        "LRP12" => Some(
            "LRP12 CGG expansions from 50 repeats have been reported in people with neuromuscular disease (Hobara et al., PMID 39013564, and Naruse et al., PMID 42788121). Refresh this summary from the original repeat calls to assess the evidence. A clinical laboratory can confirm a suspected expansion.",
        ),
        "ATXN8OS" => Some(
            "SCA8 interpretation needs the combined CTA and CTG size on each allele. Refresh the repeat section to apply the current interpretation.",
        ),
        "C9ORF72" => Some(
            "Smaller C9ORF72 expansions have uncertain clinical significance. There is no validated diagnostic cutoff. Refresh the repeat section to apply the current interpretation.",
        ),
        "PRNP" => Some(
            "The reference tract has four octapeptides and is measured separately from the adjacent nonapeptide. One to four extra octapeptides have uncertain clinical significance. Refresh this summary from the original repeat calls to assess the evidence. A targeted clinical PRNP test can confirm the repeat sequence and size.",
        ),
        "ZFHX3" => Some(
            "Short-read estimates of 42 or more GGC repeats have been reported in people with SCA4. Refresh this summary from the original repeat calls to assess the sizing evidence. Clinical testing can confirm repeat length and check for interruptions.",
        ),
        _ => None,
    })
}

pub fn clinical_status(l: &Value) -> Result<String, Malformed> {
    if taf1_reference_repeat(l)? {
        return Ok("not_graded".to_owned());
    }
    let stored = text_or_empty(l, "clinical_status")?;
    if stored.is_empty() && recollection_note(l)?.is_some() {
        Ok("uncertain".to_owned())
    } else {
        Ok(stored)
    }
}

/// The interpretation of a locus, with raw Stranger flags shown separately.
pub fn reading_status(d: &Value, l: &Value) -> Result<String, Malformed> {
    if is_str(at(l, "sizing")?, "no_call") {
        return status(l);
    }
    if taf1_reference_repeat(l)? {
        return Ok("reference repeat only".to_owned());
    }
    let stored = clinical_status(l)?;
    let clinical = if withheld_in_saved_summary(d, l)? {
        "not clinically graded"
    } else {
        match stored.as_str() {
            "normal" if is_str(at(l, "locus")?, "ATXN8OS") => {
                "within the usual combined size range"
            }
            "normal" => "within the usual size range",
            "review" => "clinical follow-up",
            "uncertain" => "clinical significance uncertain",
            "intermediate" => "intermediate range",
            "not_graded" => "not clinically graded",
            "action" => "expanded repeat for clinical confirmation",
            _ => return status(l),
        }
    };
    let raw = text_or_empty(l, "status")?;
    if raw.is_empty() {
        Ok(clinical.to_owned())
    } else {
        Ok(format!("{clinical} (Stranger: {raw})"))
    }
}

pub fn clinical_text(l: &Value) -> Result<Option<String>, Malformed> {
    if taf1_reference_repeat(l)? {
        return Ok(Some("This reference repeat is outside the disease-associated TAF1 SVA insertion. XDP is not assessed by this repeat count. See the step 50 insertion screen if available. A nearby SVA call needs targeted clinical confirmation of the insertion. (https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/)".to_owned()));
    }
    let note = text_or_empty(l, "clinical_note")?;
    if note.is_empty() {
        return Ok(recollection_note(l)?.map(str::to_owned));
    }
    let citation = text_or_empty(l, "clinical_citation")?;
    Ok(Some(if citation.is_empty() {
        note
    } else {
        format!("{note} ({citation})")
    }))
}

/// How a locus's alleles sit against its range of reduced penetrance: the
/// sized counts inside it, and whether another allele may be more severe
/// (a sized count above the range, or an allele that was not sized).
/// `None` without the range or without a sized count inside it.
pub fn penetrance_alleles(l: &Value) -> Result<Option<(Vec<String>, bool)>, Malformed> {
    let Some(p) = at(l, "penetrance")?.filter(|v| truthy(v)) else {
        return Ok(None);
    };
    let range = py(p)?;
    let bound = |s: &str| s.trim().parse::<i64>().ok();
    let Some((min, max)) = range
        .split_once('-')
        .and_then(|(a, b)| Some((bound(a)?, bound(b)?)))
    else {
        return Ok(None);
    };
    let sizing = text_or_empty(l, "allele_sizing")?;
    let sizing: Vec<&str> = sizing.split('/').collect();
    let counts = text_or_empty(l, "repeat_count")?;
    let (mut inside, mut above) = (Vec::new(), false);
    for (i, c) in counts.split('/').enumerate() {
        let sized = matches!(sizing.get(i), Some(&("sized" | "unknown")));
        match bound(c).filter(|_| sized) {
            Some(n) if n < min => {}
            Some(n) if n <= max => inside.push(c.trim().to_owned()),
            _ => above = true,
        }
    }
    Ok((!inside.is_empty()).then_some((inside, above)))
}

/// A locus's range of reduced penetrance, when a sized allele falls in it
/// (`og summary collect`, `assets/str_penetrance_ranges.tsv`), naming that
/// allele: `38 repeats in 36-39: reduced penetrance (...)`, so the other
/// allele of a pair keeps Stranger's reading. Stranger reads such a count
/// as a plain full mutation; `None` without the key.
pub fn penetrance_text(l: &Value) -> Result<Option<String>, Malformed> {
    let Some(p) = at(l, "penetrance")?.filter(|v| truthy(v)) else {
        return Ok(None);
    };
    let path = format!("{PATH}.loci[]");
    let label = py(need(l, "penetrance_label", &path)?)?;
    Ok(Some(match penetrance_alleles(l)? {
        Some((inside, _)) => format!("{} repeats in {}: {label}", inside.join(" and "), py(p)?),
        None => format!("{}: {label}", py(p)?),
    }))
}

/// Stranger grades a locus by its longest allele, so one expanded allele of
/// a recessive locus reads as a full mutation. A locus the catalog marks
/// autosomal recessive ([`recessive`]) says what the allele evidence supports, unless a clinical reading
/// already speaks for it. Only a sized allele counts as evidence: one
/// supported expansion beside a sized allele of normal size is consistent
/// with carrier status, two are both expanded, and anything else is
/// unresolved. A motif-defined locus (RFC1) needs a pathogenic motif
/// verdict for either reading. Stranger's raw grade is named apart.
/// Why the motif count does not support a size reading at a locus whose
/// disease association rests on the repeat motif (RFC1's AAGGG): anything
/// but a `pathogenic_motif` verdict, a missing motif count included, or
/// `None` when the motif supports it or the locus is not read by motif.
pub fn motif_unresolved(l: &Value) -> Result<Option<&'static str>, Malformed> {
    let verdict = match at(l, "rfc1_motif")?.or(at(l, "motif")?) {
        Some(m) => text_or_empty(m, "verdict")?,
        None if is_str(at(l, "locus")?, "RFC1") => String::new(),
        None => return Ok(None),
    };
    Ok(match verdict.as_str() {
        "pathogenic_motif" => None,
        "benign_motif" => Some("the motif count reads it as a benign motif"),
        _ => Some("the motif evidence is not resolved"),
    })
}

/// Whether a recessive locus's `pathogenic_motif` verdict rests on reads
/// pooled from both alleles. The motif count never splits reads by allele:
/// 4 reads of the pathogenic motif beside 3 of a benign one read as
/// `pathogenic_motif`. It shows that some reads carry the pathogenic motif,
/// not that both copies do.
pub fn motif_pooled(l: &Value) -> Result<bool, Malformed> {
    let Some(m) = at(l, "rfc1_motif")?.or(at(l, "motif")?) else {
        return Ok(false);
    };
    Ok(text_or_empty(m, "verdict")? == "pathogenic_motif")
}

/// An allele's own interval (`lo-hi`) when both bounds parse, are in order
/// and hold the estimate `n`; `None` for a missing, open, reversed or
/// non-holding interval.
pub fn holding_interval(ci: &str, n: i64) -> Option<(i64, i64)> {
    let (lo, hi) = ci.split_once('-')?;
    let (lo, hi) = (
        lo.trim().parse::<i64>().ok()?,
        hi.trim().parse::<i64>().ok()?,
    );
    (lo <= n && n <= hi).then_some((lo, hi))
}

/// The smallest FXN GAA repeat that causes Friedreich ataxia (GeneReviews,
/// https://www.ncbi.nlm.nih.gov/books/NBK1281/): 44-65 is borderline.
pub const FXN_EXPANDED_MIN: i64 = 66;

/// The loci the pipeline's repeat catalogs mark autosomal recessive only:
/// Stranger 0.10.2's bundled GRCh38 catalog, STRchive v2.28.0 (named by
/// gene, as `og str catalog` names them) and `assets/str_extra_loci.json`.
/// A saved summary collected before `inheritance` was stored is read
/// against this list.
pub const RECESSIVE_LOCI: [&str; 11] = [
    "CFTR", "CSTB", "EIF4A3", "FXN", "GLS", "NAXE", "PRDM12", "RFC1", "TYMS", "VWA1", "XYLT1",
];

/// Whether a locus is autosomal recessive: the catalog's `inheritance`
/// when the summary stored it (every mode AR), else [`RECESSIVE_LOCI`].
pub fn recessive(l: &Value) -> Result<bool, Malformed> {
    let inheritance = text_or_empty(l, "inheritance")?;
    Ok(if inheritance.is_empty() {
        RECESSIVE_LOCI.contains(&text_or_empty(l, "locus")?.as_str())
    } else {
        inheritance.split('/').all(|m| m.trim() == "AR")
    })
}

/// Each allele of a recessive repeat, from its whole interval against
/// both catalog boundaries: `Some(true)` a sized allele whose interval
/// starts at the pathologic minimum or above, `Some(false)` one whose
/// interval ends at the normal maximum or below, `None` anything else (not
/// sized from spanning reads, such as an allele longer than a read; a call
/// that did not pass the caller's filter; no interval of its own; or an
/// interval that is intermediate or crosses a boundary). The reports and
/// the live page read the same alleles with this one rule.
pub fn allele_evidence(l: &Value) -> Result<Vec<Option<bool>>, Malformed> {
    let raw_counts = text_or_empty(l, "repeat_count")?;
    let counts: Vec<&str> = raw_counts.split('/').map(str::trim).collect();
    let sizing = text_or_empty(l, "allele_sizing")?;
    let sizing: Vec<&str> = sizing.split('/').collect();
    let cis = text_or_empty(l, "ci")?;
    let cis: Vec<&str> = cis.split('/').collect();
    let bound = |k: &str| -> Result<Option<i64>, Malformed> {
        Ok(text_or_empty(l, k)?.trim().parse::<i64>().ok())
    };
    let (normal_max, mut path_min) = (bound("normal_max")?, bound("pathologic_min")?);
    // FXN: the catalogs' expanded band starts at 51 or 56, but 44-65 GAA
    // repeats are borderline and an allele causes Friedreich ataxia from 66
    // (GeneReviews, NBK1281), the bound the summary's clinical reading uses.
    // A saved summary without that reading is held to it too.
    if is_str(at(l, "locus")?, "FXN") {
        path_min = Some(path_min.map_or(FXN_EXPANDED_MIN, |m| m.max(FXN_EXPANDED_MIN)));
    }
    // A record the caller did not pass (or never filtered) sizes nothing.
    let filtered = !text_or_empty(l, "filter")?.is_empty();
    Ok(counts
        .iter()
        .enumerate()
        .map(|(i, c)| {
            if filtered || sizing.get(i).copied() != Some("sized") {
                return None;
            }
            let n = c.parse::<i64>().ok()?;
            // ExpansionHunter writes one interval per allele; one that
            // does not match the alleles one to one supports none of them.
            let ci = if cis.len() == counts.len() {
                cis[i]
            } else {
                return None;
            };
            let (lo, hi) = holding_interval(ci, n)?;
            if path_min.is_some_and(|m| lo >= m) {
                Some(true)
            } else if normal_max.is_some_and(|m| hi <= m) {
                Some(false)
            } else {
                None
            }
        })
        .collect())
}

/// The alleles [`allele_evidence`] supports as expanded.
pub fn supported_expansions(l: &Value) -> Result<usize, Malformed> {
    Ok(allele_evidence(l)?
        .iter()
        .filter(|a| **a == Some(true))
        .count())
}

pub fn recessive_text(l: &Value) -> Result<Option<String>, Malformed> {
    let raw = text_or_empty(l, "status")?;
    if !clinical_status(l)?.is_empty() || !raw.split(',').any(|s| s == "full_mutation") {
        return Ok(None);
    }
    if !recessive(l)? {
        return Ok(None);
    }
    let alleles = allele_evidence(l)?;
    let expanded = alleles.iter().filter(|a| **a == Some(true)).count();
    let normal = alleles.iter().filter(|a| **a == Some(false)).count();
    let line = if let Some(why) = motif_unresolved(l)? {
        format!(
            "Autosomal recessive: the disease association depends on the repeat motif, not its size alone, and {why}, so the size does not show a disease-associated allele or carrier status. (Stranger grade: {raw})"
        )
    } else if alleles.len() == 2 && expanded == 1 && normal == 1 && motif_pooled(l)? {
        format!(
            "Autosomal recessive: one supported expanded allele and a second allele of normal size. The motif count found the pathogenic motif, but it pools reads from both alleles, so it does not show that the expanded allele carries it, and without that this is not shown to be carrier status. Confirm with an allele-aware clinical test. Short reads cannot rule out another disease-causing change on the second copy. (Stranger grade: {raw})"
        )
    } else if alleles.len() == 2 && expanded == 1 && normal == 1 {
        format!(
            "Autosomal recessive: one supported expanded allele and a second allele of normal size are consistent with carrier status. Short reads cannot rule out another disease-causing change on the second copy. (Stranger grade: {raw})"
        )
    } else if alleles.len() == 2 && expanded == 2 && motif_pooled(l)? {
        format!(
            "Autosomal recessive: both alleles are sized in the expanded range, and the motif count found the pathogenic motif, but it pools reads from both alleles, so it does not show that both copies carry a disease-associated expansion. Confirm with an allele-aware clinical test. (Stranger grade: {raw})"
        )
    } else if alleles.len() == 2 && expanded == 2 {
        format!(
            "Autosomal recessive: both alleles are sized in the expanded range. Confirm with a clinical test. (Stranger grade: {raw})"
        )
    } else {
        format!(
            "Autosomal recessive: the allele evidence is unresolved (an allele is not sized, its call did not pass the caller's filter, or its interval is not clearly in the normal or the expanded range), so it is not known whether one or both copies are expanded. Confirm with a clinical test. (Stranger grade: {raw})"
        )
    };
    Ok(Some(line))
}

fn shown_flags(d: &Value) -> Result<Vec<&Value>, Malformed> {
    let mut shown = Vec::new();
    for row in list(d, "flagged")? {
        if !taf1_reference_repeat(row)? {
            shown.push(row);
        }
    }
    Ok(shown)
}

fn flagged_label(flagged: &[&Value]) -> &'static str {
    if flagged
        .iter()
        .any(|l| clinical_status(l).is_ok_and(|status| !status.is_empty()))
    {
        "Repeat results to review"
    } else {
        "Outside the normal range (Stranger)"
    }
}

/// What the report says beside a locus: sizing, the catalog's normal
/// maximum, an intermediate range, a range of reduced penetrance, no
/// thresholds, the motif count.
pub fn notes(d: &Value, l: &Value) -> Result<String, Malformed> {
    let mut out = Vec::new();
    if let Some(Value::Str(z)) = at(l, "sizing")?
        && let Some(t) = sizing_text(z)
    {
        let ci = at(l, "ci")?;
        let shown = match ci {
            None | Some(Value::Null) => false,
            Some(v) => !is_str(Some(v), "") && !is_str(Some(v), "."),
        };
        out.push(if shown {
            format!("{t}, interval {}", py(ci.expect("checked above"))?)
        } else {
            t.to_owned()
        });
    }
    if !taf1_reference_repeat(l)?
        && let Some(m) = at(l, "normal_max")?.filter(|v| truthy(v))
    {
        let source = if !clinical_status(l)?.is_empty() {
            "Stranger normal max"
        } else {
            "normal max"
        };
        out.push(format!("{source} {}", py(m)?));
    }
    if let Some(z) = at(l, "zone")?.filter(|v| truthy(v)) {
        let path = format!("{PATH}.loci[]");
        out.push(format!(
            "{}: {}; {}",
            py(z)?,
            py(need(l, "zone_label", &path)?)?,
            py(need(l, "zone_citation", &path)?)?
        ));
    }
    if let Some(p) = penetrance_text(l)? {
        let path = format!("{PATH}.loci[]");
        out.push(format!(
            "{p}; {}",
            py(need(l, "penetrance_citation", &path)?)?
        ));
    }
    let clinical = if taf1_reference_repeat(l)? || !withheld_in_saved_summary(d, l)? {
        clinical_text(l)?
    } else {
        None
    };
    if let Some(note) = clinical {
        out.push(note);
    } else if let Some(n) = at(l, "not_graded")?.filter(|v| truthy(v)) {
        out.push(format!("no thresholds in the catalog ({})", py(n)?));
    }
    if let Some(r) = recessive_text(l)? {
        out.push(r);
    }
    if let Some(m) = at(l, "motif")?.filter(|v| truthy(v)) {
        let locus = py(need(l, "locus", &format!("{PATH}.loci[]"))?)?;
        out.push(motif_text(&locus, m)?);
    }
    Ok(out.join("; "))
}

/// `(locus, count, status, notes)` for every locus, the key loci first; a
/// key locus missing from the output says so.
pub fn rows(d: &Value) -> Result<Vec<[String; 4]>, Malformed> {
    let mut rows = Vec::new();
    for l in list(d, "loci")? {
        rows.push([
            py(need(l, "locus", &format!("{PATH}.loci[]"))?)?,
            count(l)?,
            reading_status(d, l)?,
            notes(d, l)?,
        ]);
    }
    let mut out = Vec::new();
    for k in list(d, "key_loci")? {
        let locus = need(k, "locus", &format!("{PATH}.key_loci[]"))?;
        let name = py(locus)?;
        // `k["locus"] not in have`: compared by value, as Python compares.
        let have = list(d, "loci")?.iter().any(|l| {
            get(l, "locus", PATH)
                .ok()
                .flatten()
                .is_some_and(|x| crate::model::py_eq(x, locus))
        });
        if !have {
            out.push([
                name,
                "not in output".to_owned(),
                String::new(),
                String::new(),
            ]);
        }
    }
    out.extend(rows);
    Ok(out)
}

/// `by.get(l["locus"], l)`: the full locus row of a flagged one when there
/// is one; the last row of a locus listed twice, as a dict keeps it.
fn full_row<'a>(loci: &'a [Value], l: &'a Value, locus: &Value) -> &'a Value {
    loci.iter()
        .rev()
        .find(|x| {
            get(x, "locus", PATH)
                .ok()
                .flatten()
                .is_some_and(|y| crate::model::py_eq(y, locus))
        })
        .unwrap_or(l)
}

/// The first line of one reading of the repeats STRchive leaves out (CFTR,
/// UGT1A1, 5-HTTLPR).
fn reading_head(r: &Value) -> Result<String, Malformed> {
    let path = format!("{PATH}.readings[]");
    let f = |k: &str| need(r, k, &path).and_then(py);
    Ok(format!(
        "{} {}: {}",
        f("locus")?,
        f("repeat")?,
        reading_what(r)?
    ))
}

/// A reading's genotype when it was read, else its status in words.
fn reading_what(r: &Value) -> Result<String, Malformed> {
    let path = format!("{PATH}.readings[]");
    let st = need(r, "status", &path)?;
    if is_str(Some(st), "read") {
        py(need(r, "genotype", &path)?)
    } else {
        Ok(py(st)?.replace('_', " "))
    }
}

/// The joined items of a list or the keys of a dict, as `", ".join(x)`.
fn joined(v: &Value, key: &str) -> Result<String, Malformed> {
    match v {
        Value::Array(a) => Ok(a.iter().map(py).collect::<Result<Vec<_>, _>>()?.join(", ")),
        Value::Object(o) => Ok(o.keys().cloned().collect::<Vec<_>>().join(", ")),
        Value::Str(s) => Ok(s.chars().map(String::from).collect::<Vec<_>>().join(", ")),
        _ => Err(Malformed(format!("{PATH}.{key} is not a list"))),
    }
}

/// `len(x)` of a list, a dict or a string.
fn len(v: &Value, key: &str) -> Result<usize, Malformed> {
    match v {
        Value::Array(a) => Ok(a.len()),
        Value::Object(o) => Ok(o.len()),
        Value::Str(s) => Ok(s.chars().count()),
        _ => Err(Malformed(format!("{PATH}.{key} has no length"))),
    }
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "expansions", Some("Repeat Expansions (ExpansionHunter)"))?
    else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let sec = s.section("expansions");
    let d = sec.data;
    let g = |k: &str| get(d, k, PATH);
    w.push(format!("  Loci in output: {}", py(sec.need("records")?)?));
    let flagged = shown_flags(d)?;
    let stranger_outdated = g("stranger_outdated")?.is_some_and(truthy);
    let stranger = g("stranger")?.is_some_and(truthy);
    if stranger_outdated {
        w.push(
            "  Stranger's result is older than ExpansionHunter's. Stranger grades are omitted. \
             Rerun step 9b."
                .to_owned(),
        );
    } else if !stranger {
        w.push("  Stranger (step 9b) did not run. No Stranger grades are available.".to_owned());
    } else if !flagged.is_empty() {
        w.push(format!("  {}: {}", flagged_label(&flagged), flagged.len()));
        let loci = list(d, "loci")?;
        for &l in &flagged {
            let path = format!("{PATH}.flagged[]");
            let locus = need(l, "locus", &path)?;
            let full = full_row(loci, l, locus);
            w.push(format!(
                "    {} {}  {}",
                ljust(&py(locus)?, 8),
                count(full)?,
                if clinical_status(full)?.is_empty() && !withheld_in_saved_summary(d, full)? {
                    py(need(l, "status", &path)?)?
                } else {
                    reading_status(d, full)?
                }
            ));
            if !withheld_in_saved_summary(d, full)?
                && let Some(note) = clinical_text(full)?
            {
                w.push(format!("      {note}"));
            }
            if let Some(p) = penetrance_text(full)? {
                w.push(format!("      {p}"));
            }
            if let Some(r) = recessive_text(full)? {
                w.push(format!("      {r}"));
            }
            if let Some(m) = get(l, "rfc1_motif", &path)?.filter(|v| truthy(v)) {
                w.push(format!("      {}", rfc1_text(m)?));
            }
            if let Some(m) = get(l, "motif", &path)?.filter(|v| truthy(v)) {
                w.push(format!("      {}", motif_text(&py(locus)?, m)?));
            }
        }
    } else {
        w.push("  Outside the normal range (Stranger): none".to_owned());
    }
    if let Some(ng) = g("not_graded")?.filter(|v| truthy(v)) {
        let Value::Object(o) = ng else {
            return Err(Malformed(format!("{PATH}.not_graded is not an object")));
        };
        let items: Vec<String> = o
            .iter()
            .map(|(k, v)| py(v).map(|v| format!("{k}: {v}")))
            .collect::<Result<_, _>>()?;
        w.push(format!(
            "  Not graded (no thresholds in the catalog): {} ({})",
            o.len(),
            items.join("; ")
        ));
        w.push(format!("  {NOT_GRADED_NOTE}"));
    }
    for r in list(d, "readings")? {
        let path = format!("{PATH}.readings[]");
        w.push(format!("  {}", reading_head(r)?));
        w.push(format!(
            "    {} ({})",
            py(need(r, "reading", &path)?)?,
            py(need(r, "source", &path)?)?
        ));
    }
    if stranger && let Some(n) = g("no_status")?.filter(|v| truthy(v)) {
        w.push(format!(
            "  Loci without a Stranger status (not in its catalog): {}",
            py(n)?
        ));
    }
    if let Some(u) = g("unsized")?.filter(|v| truthy(v)) {
        w.push(format!(
            "  Not sized from short reads, so not counted as normal: {} ({})",
            len(u, "unsized")?,
            joined(u, "unsized")?
        ));
    }
    if let Some(i) = g("intermediate")?.filter(|v| truthy(v)) {
        w.push(format!(
            "  In an intermediate range (bin/str_intermediate_ranges.tsv): {}",
            joined(i, "intermediate")?
        ));
    }
    let rows = rows(d)?;
    if !rows.is_empty() {
        let status_heading = if stranger && !stranger_outdated {
            "Stranger status"
        } else {
            "interpretation"
        };
        w.push(format!(
            "  Every locus (key loci first): repeat count, {status_heading}, notes"
        ));
        for [locus, count, status, notes] in &rows {
            let status = if status.is_empty() { "-" } else { status };
            let tail = if notes.is_empty() {
                String::new()
            } else {
                format!("  {notes}")
            };
            w.push(format!(
                "    {} {} {status}{tail}",
                ljust(locus, 8),
                ljust(count, 10)
            ));
        }
    }
    if flagged.iter().any(|l| {
        get(l, "rfc1_motif", PATH)
            .ok()
            .flatten()
            .is_some_and(truthy)
    }) {
        w.push(format!("  {RFC1_NOTE}"));
    }
    w.push(format!("  {EH_NOTE}"));
    w.push(String::new());
    Ok(w)
}

/// The HTML report's card, shown on every report: "Not run" when step 09
/// is not in the summary.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("expansions");
    let mut body = vec![Line::Stat("Status".to_owned(), done_badge(&sec))];
    let mut caveats = Vec::new();
    if shows_body(&sec) {
        let d = sec.data;
        let g = |k: &str| get(d, k, PATH);
        let flagged = shown_flags(d)?;
        let stranger_outdated = g("stranger_outdated")?.is_some_and(truthy);
        let stranger = g("stranger")?.is_some_and(truthy);
        body.push(if stranger_outdated {
            Line::Stat(
                "Stranger grades".to_owned(),
                Inline::Badge(
                    "older than ExpansionHunter's result: rerun step 9b".to_owned(),
                    Colour::Yellow,
                ),
            )
        } else if !stranger {
            Line::Stat(
                "Stranger grades".to_owned(),
                Inline::Badge("not run".to_owned(), Colour::Gray),
            )
        } else {
            let colour = if flagged.is_empty() {
                Colour::Gray
            } else {
                Colour::Yellow
            };
            Line::Stat(
                flagged_label(&flagged).to_owned(),
                Inline::Badge(flagged.len().to_string(), colour),
            )
        });
        if let Some(u) = g("unsized")?.filter(|v| truthy(v)) {
            body.push(Line::Stat(
                "Not sized from short reads (not counted as normal)".to_owned(),
                Inline::Badge(len(u, "unsized")?.to_string(), Colour::Yellow),
            ));
        }
        if let Some(i) = g("intermediate")?.filter(|v| truthy(v)) {
            body.push(Line::Stat(
                "In an intermediate range".to_owned(),
                Inline::Badge(joined(i, "intermediate")?, Colour::Yellow),
            ));
        }
        if let Some(n) = g("not_graded")?.filter(|v| truthy(v)) {
            body.push(Line::Stat(
                "Not graded (no thresholds in the catalog)".to_owned(),
                Inline::Badge(joined(n, "not_graded")?, Colour::Gray),
            ));
            caveats.push(NOT_GRADED_NOTE);
        }
        for r in list(d, "readings")? {
            let path = format!("{PATH}.readings[]");
            let colour = if get(r, "five_t", &path)?.is_some_and(truthy)
                || is_str(get(r, "agreement", &path)?, "differs")
            {
                Colour::Yellow
            } else {
                Colour::Gray
            };
            body.push(Line::Stat(
                format!(
                    "{} {}",
                    py(need(r, "locus", &path)?)?,
                    py(need(r, "repeat", &path)?)?
                ),
                Inline::Badge(reading_what(r)?, colour),
            ));
            body.push(Line::Note(format!(
                "{} ({})",
                py(need(r, "reading", &path)?)?,
                py(need(r, "source", &path)?)?
            )));
        }
        let loci = list(d, "loci")?;
        for l in flagged {
            let path = format!("{PATH}.flagged[]");
            let locus = need(l, "locus", &path)?;
            let full = full_row(loci, l, locus);
            if let Some(p) = penetrance_text(full)? {
                body.push(Line::Note(format!("{} {p}", py(locus)?)));
            }
            if let Some(r) = recessive_text(full)? {
                body.push(Line::Note(format!("{} {r}", py(locus)?)));
            }
            if let Some(m) = get(l, "rfc1_motif", &path)?.filter(|v| truthy(v)) {
                body.push(Line::Note(rfc1_text(m)?));
                caveats.push(RFC1_NOTE);
            }
            if let Some(m) = get(l, "motif", &path)?.filter(|v| truthy(v)) {
                body.push(Line::Note(motif_text(&py(need(l, "locus", &path)?)?, m)?));
            }
        }
        let rows = rows(d)?;
        if !rows.is_empty() {
            let status_heading = if stranger && !stranger_outdated {
                "Stranger"
            } else {
                "Interpretation"
            };
            body.push(Line::Table(Table {
                head: ["Locus", "Repeat Count", status_heading, "Notes"]
                    .map(str::to_owned)
                    .to_vec(),
                rows: rows
                    .into_iter()
                    .map(|r| r.map(Cell::Text).to_vec())
                    .collect(),
                layout: Layout::OneLine,
                ..Table::default()
            }));
        }
        caveats.push(EH_NOTE);
    }
    let card = html::card(
        &sec,
        Card {
            title: "Repeat Expansions".to_owned(),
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
