//! Step 16b's coverage: the mean depth over the genome, the first number of
//! the quality-control card in both reports.

use pycompat::fmt::fixed;
use pycompat::json::Value;

use crate::model::{Malformed, Section, Summary, num};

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
    let key = crate::notes::coverage_note_key(s.section("coverage").get("on_target")?);
    Ok(crate::notes::text(key).unwrap_or(crate::notes::COVERAGE_NOTE))
}

/// The mean depth as both reports print it (`30.1x`), or `None` when the
/// summary has no number for it.
pub fn mean_depth(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    Ok(num(md).map(|x| format!("{}x", fixed(x, 1))))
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
