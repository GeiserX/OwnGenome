//! Step 16b's coverage: the mean depth over the genome, the first number of
//! the quality-control card in both reports.

use pycompat::fmt::fixed;
use pycompat::json::Value;

use crate::model::{Malformed, Section, Summary, num};
use crate::sections::clinvar::D;

/// The mean depth as both reports print it (`30.1x`), or `None` when the
/// summary has no number for it.
pub fn mean_depth(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    Ok(num(md).map(|x| format!("{}x", fixed(x, 1))))
}

/// Whether the mean depth is the exome's mean over its capture regions.
pub fn on_target(s: &Summary) -> Result<bool, Malformed> {
    Ok(matches!(
        s.section("coverage").get("on_target")?,
        Some(Value::Bool(true))
    ))
}

/// The low-depth warning (og-summary's `LOW_DEPTH_WARN`) when the mean
/// depth is under it, with the callable coverage the run measured, else
/// `None`.
pub fn low_depth_warning(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    let Some(depth) = og_summary::qc::low_depth(num(md)) else {
        return Ok(None);
    };
    Ok(Some(format!(
        "{}. {}",
        og_summary::qc::low_depth_warning(depth, on_target(s)?),
        callable_coverage(s)?
    )))
}

/// The callable coverage the run measured, said beside the low-depth
/// warning: step 16b's share of the hard-to-read gene catalogue it read.
/// The summary holds no genome-wide callable share.
pub fn callable_coverage(s: &Summary) -> Result<String, Malformed> {
    let sec = s.section("callability");
    if sec.state.ran() {
        let d = D::of(&sec);
        if let (Some(read), Some(all)) = (d.get("read")?, d.get("catalog_genes")?)
            && !read.is_none()
            && !all.is_none()
        {
            return Ok(format!(
                "Callable coverage: {} of the {} hard-to-read genes of the callability catalogue were read (step 16b)",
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
