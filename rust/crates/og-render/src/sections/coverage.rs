//! Step 16b's coverage: the mean depth over the genome, the first number of
//! the quality-control card in both reports.

use og_summary::callability::CLINICAL_PANEL;
use og_summary::qc::depth_text;
use pycompat::fmt::general;
use pycompat::json::Value;

use crate::model::{Malformed, Section, Summary, num};
use crate::sections::callability::Panel;
use crate::sections::clinvar::D;

/// The label of the mean depth: an exome's mean (`on_target`) is over the
/// capture targets only, not the genome.
pub fn depth_label(s: &Summary) -> Result<&'static str, Malformed> {
    Ok(depth_label_of(s.section("coverage").get("on_target")?))
}

/// The label of the mean depth for the coverage section's `on_target` flag.
pub fn depth_label_of(on_target: Option<&Value>) -> &'static str {
    match on_target {
        Some(Value::Bool(true)) => "Mean on-target depth (exome capture)",
        _ => "Mean depth",
    }
}

/// The caveat of the mean depth, by its `on_target` flag.
pub fn depth_note(s: &Summary) -> Result<&'static str, Malformed> {
    // Data of another shape is the callability section's error to show: it must
    // not take the quality card with it.
    let callability = s.section("callability");
    let panel =
        matches!(callability.data, Value::Object(_)) && callability.get(CLINICAL_PANEL)?.is_some();
    let key = crate::notes::coverage_note_key(s.section("coverage").get("on_target")?, panel);
    Ok(crate::notes::text(key).unwrap_or(crate::notes::COVERAGE_NOTE))
}

/// The mean depth as both reports print it (`30.1x`), or `None` when the
/// summary has no number for it.
pub fn mean_depth(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    Ok(num(md).map(|x| format!("{}x", depth_text(x))))
}

/// The low-depth warning (og-summary's `LOW_DEPTH_WARN`) when the mean
/// depth is under it, with the callable coverage the run measured, else
/// `None`. It is about small-variant calls only: copy-number, repeat, typing
/// and other results have their own read checks.
pub fn low_depth_warning(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    let Some(depth) = og_summary::qc::low_depth(num(md)) else {
        return Ok(None);
    };
    Ok(Some(format!(
        "{} {}x is under {}x: small-variant calls (SNVs and small indels) are less accurate, so a \
         negative small-variant result is weaker. {}",
        depth_label(s)?,
        depth_text(depth),
        general(og_summary::qc::LOW_DEPTH_WARN, 6),
        callable_coverage(s)?
    )))
}

/// The callable coverage the run measured, said beside the low-depth
/// warning: step 16b's share of the hard-to-read gene catalogue it read, and
/// of the other ACMG SF and CPIC genes when it measured them.
/// The summary holds no genome-wide callable share.
pub fn callable_coverage(s: &Summary) -> Result<String, Malformed> {
    let sec = s.section("callability");
    if sec.state.ran() {
        let d = D::of(&sec);
        if let (Some(read), Some(all)) = (d.get("read")?, d.get("catalog_genes")?)
            && !read.is_none()
            && !all.is_none()
        {
            let panel = Panel::of(&d)?.map_or_else(String::new, |p| {
                format!(
                    ", and {} of the {} other ACMG SF and CPIC genes",
                    p.read,
                    p.genes()
                )
            });
            return Ok(format!(
                "Callable coverage: {} of the {} hard-to-read genes of the callability catalogue were read (step 16b){panel}",
                read.text()?,
                all.text()?
            ));
        }
    }
    Ok("Callable coverage was not measured: gene callability (step 16b) gave no result".to_owned())
}

/// The recorded scope of a result that was read.
pub(crate) fn partial_mark<'a>(s: &'a Summary, sec: &Section<'_>) -> Option<&'a str> {
    if !sec.state.ran() {
        return None;
    }
    let Value::Object(fields) = s.need2("sections", sec.key).ok()? else {
        return None;
    };
    match fields.get("partial") {
        Some(Value::Str(mark)) if !mark.is_empty() => Some(mark),
        _ => None,
    }
}

/// The scope marks of the results that carry one, in summary order.
pub(super) fn partial_lines(s: &Summary) -> Vec<String> {
    let Some(Value::Object(sections)) = s.get("sections") else {
        return Vec::new();
    };
    sections
        .iter()
        .filter_map(|(key, section)| {
            let Value::Object(fields) = section else {
                return None;
            };
            let Some(Value::Str(title)) = fields.get("title") else {
                return None;
            };
            partial_mark(s, &s.section(key)).map(|mark| format!("{title}: {mark}"))
        })
        .collect()
}
