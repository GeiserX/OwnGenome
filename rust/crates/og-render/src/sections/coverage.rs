//! Step 16b's coverage: the mean depth over the genome, the first number of
//! the quality-control card in both reports.

use pycompat::fmt::fixed;
use pycompat::json::Value;

use crate::model::{Malformed, Section, Summary, num};

/// The mean depth as both reports print it (`30.1x`), or `None` when the
/// summary has no number for it.
pub fn mean_depth(s: &Summary) -> Result<Option<String>, Malformed> {
    let md = s.section("coverage").get("mean_depth")?;
    Ok(num(md).map(|x| format!("{}x", fixed(x, 1))))
}

/// An exome whose mean depth over its capture regions is under this is
/// flagged in both reports and on the live page. An exome reads 50x or more
/// there; og facts holds 10 reads as the depth a gene needs.
pub const THIN_EXOME_DEPTH: f64 = 10.0;

/// What the reports say of such an exome.
pub const THIN_EXOME_NOTE: &str = "The mean depth over the capture regions is under 10x, where an exome \
usually reads 50x or more. Near zero, the capture BED is most likely from another build than the reads \
(a GRCh37/hg19 BED on this GRCh38 run): DeepVariant then called regions that are not the kit's targets, \
and a variant this report does not list may never have been read. Check the build of the BED and call \
the exome again with the kit's GRCh38 BED (docs/wes-guide.md).";

/// The run is an exome (og summary marked its coverage `on_target`) whose
/// mean depth over the capture regions is under [`THIN_EXOME_DEPTH`].
pub fn thin_exome(s: &Summary) -> Result<bool, Malformed> {
    let cov = s.section("coverage");
    let on_target = matches!(cov.get("on_target")?, Some(Value::Bool(true)));
    Ok(on_target && num(cov.get("mean_depth")?).is_some_and(|d| d < THIN_EXOME_DEPTH))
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
