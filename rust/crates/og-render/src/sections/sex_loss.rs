//! Step 33's mosaic loss of chromosome Y or X: the call, why, and the
//! estimates from depth and from chrX allele fractions.

use pycompat::fmt::fixed;
use pycompat::json::Value;

use crate::model::{Card, Colour, HtmlPart, Inline, Line, Malformed, Section, Summary, num, py};
use crate::notes::MOSAIC_NOTE;
use crate::{html, text};

const KEY: &str = "mosaic_sex_loss";

/// The words and badge colour of each call; a call not listed reads as it
/// is, in grey.
fn call_label(call: &str) -> Option<(&'static str, Colour)> {
    match call {
        "detected" => Some(("detected", Colour::Yellow)),
        "not_detected" => Some(("not detected above 10%", Colour::Gray)),
        "gain" => Some(("an extra copy, not a loss", Colour::Yellow)),
        "imbalance" => Some((
            "chrX allele fractions shifted, copy state unresolved",
            Colour::Yellow,
        )),
        "inconclusive" => Some((INCONCLUSIVE_LABEL, Colour::Gray)),
        "regional" => Some((
            "regional shift in chrX (does not show a whole-X loss)",
            Colour::Yellow,
        )),
        "extent_unresolved" => Some(("a chrX change whose extent is not known", Colour::Yellow)),
        "not_estimated" => Some(("not estimated", Colour::Gray)),
        _ => None,
    }
}

/// The badge of an `inconclusive` chrX call.
pub const INCONCLUSIVE_LABEL: &str =
    "inconclusive: depth reads a small loss, allele fractions do not";

/// The badge of a `not_detected` chrX call that rests on depth alone: depth
/// sees a lost X, not one lost and the other copied (copy-neutral), which
/// only the chrX allele fractions show.
pub const DEPTH_ONLY_LABEL: &str = "no copy loss seen in depth; copy-neutral loss not assessed";

/// Whether a `not_detected` call is on chrX with no allele-fraction
/// estimate, so it rests on depth alone.
pub fn depth_only(d: &Section<'_>) -> Result<bool, Malformed> {
    Ok(crate::model::is_str(d.get("chrom")?, "chrX")
        && crate::model::is_str(d.get("call")?, "not_detected")
        && num(d.get("loss_af")?).is_none())
}

/// The badge words and colour of the call in `d`, or None for a call not
/// listed.
fn badge(d: &Section<'_>) -> Result<Option<(&'static str, Colour)>, Malformed> {
    if depth_only(d)? {
        return Ok(Some((DEPTH_ONLY_LABEL, Colour::Gray)));
    }
    Ok(match d.get("call")? {
        Some(Value::Str(c)) => call_label(c),
        _ => None,
    })
}

/// `str(d.get(key))`.
fn get_str(d: &Section<'_>, key: &str) -> Result<String, Malformed> {
    d.get(key)?.map_or(Ok("None".to_owned()), py)
}

/// A share as a percentage with one decimal, or `?` when it is no number.
fn pct(v: Option<&Value>) -> String {
    num(v).map_or_else(|| "?".to_owned(), |x| format!("{}%", fixed(x * 100.0, 1)))
}

/// The allele-fraction share read as one X lost (`f = 4d / (1 + 2d)`) read
/// instead as one X lost and the other copied (`f = 2d`): `f / (2 - f)`.
fn pct_neutral(v: Option<&Value>) -> String {
    num(v).filter(|x| *x < 2.0).map_or_else(
        || "?".to_owned(),
        |x| format!("{}%", fixed(x / (2.0 - x) * 100.0, 1)),
    )
}

/// The estimate from depth and the one from chrX allele fractions, one line
/// each, as both reports print them.
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let chrom = d.get("chrom")?;
    let what = if crate::model::is_str(chrom, "chrY") {
        "the Y"
    } else {
        "one X"
    };
    // A `not_estimated` call that keeps its numbers was withheld (possible
    // contamination), and `extent_unresolved` could not tell whole-X from
    // regional: they are shifts, not an estimate of a whole-X loss.
    let (depth_head, af_if) = if crate::model::is_str(d.get("call")?, "not_estimated") {
        (
            format!("From depth, if it is a loss of {what}: share of the cells"),
            ", if the shift is a loss",
        )
    } else if crate::model::is_str(d.get("call")?, "extent_unresolved") {
        (
            format!("From depth, if it is a loss of {what}: share of the cells"),
            ", if it is a loss of one X",
        )
    } else {
        (
            format!("From depth: estimated share of the cells that lost {what}"),
            "",
        )
    };
    let mut out = Vec::new();
    if num(d.get("loss_depth")?).is_some() {
        let ratio = num(d.get("depth_ratio")?).map_or_else(|| "?".to_owned(), |x| fixed(x, 3));
        // The range holds the spread within this sample only. A depth bias
        // between the sex chromosome's and the autosomes' regions in one
        // library is not in it: the detection floor allows for that.
        let bias = match num(d.get("floor")?) {
            Some(_) => format!(
                "; the {} floor allows for depth bias between libraries",
                pct(d.get("floor")?)
            ),
            None => String::new(),
        };
        out.push(format!(
            "{depth_head} {} (95% range {} to {} from the spread within this sample{bias}); {} to \
             autosome depth ratio {ratio}, {} expected",
            pct(d.get("loss_depth")?),
            pct(d.get("loss_depth_low")?),
            pct(d.get("loss_depth_high")?),
            get_str(d, "chrom")?,
            get_str(d, "depth_ratio_expected")?
        ));
    }
    if num(d.get("loss_af")?).is_some() {
        // Allele fractions alone do not tell the copy state, and each reads
        // the same shift as a different share: both readings, each named.
        out.push(format!(
            "From chrX allele fractions at {} heterozygous sites{af_if}: {} if one X was lost (95% range \
             {} to {}); {} if one X was lost and the other copied, copy-neutral (95% range {} to {})",
            get_str(d, "x_het_sites")?,
            pct(d.get("loss_af")?),
            pct(d.get("loss_af_low")?),
            pct(d.get("loss_af_high")?),
            pct_neutral(d.get("loss_af")?),
            pct_neutral(d.get("loss_af_low")?),
            pct_neutral(d.get("loss_af_high")?)
        ));
    }
    Ok(out)
}

/// `q.get(key) or default` as text.
fn or(d: &Section<'_>, key: &str, default: &str) -> Result<String, Malformed> {
    match d.get(key)? {
        Some(v) if crate::model::truthy(v) => py(v),
        _ => Ok(default.to_owned()),
    }
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, KEY, None)? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = s.section(KEY);
        let call = d.get("call")?;
        let label = match badge(&d)? {
            Some((l, _)) => l.to_owned(),
            None => call.map_or(Ok("None".to_owned()), py)?,
        };
        w.push(format!(
            "  {}: {label} ({})",
            or(&d, "chrom", "chrY or chrX")?,
            get_str(&d, "reason")?
        ));
        w.extend(lines(&d)?.into_iter().map(|l| format!("  {l}")));
        w.push(format!("  {MOSAIC_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, shown whether or not the step ran.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section(KEY);
    let (label, colour) = match badge(&d)? {
        Some((l, c)) => (l.to_owned(), c),
        None => (or(&d, "call", "?")?, Colour::Gray),
    };
    let mut body = vec![
        Line::Stat(
            or(&d, "chrom", "chrY or chrX")?,
            Inline::Badge(label, colour),
        ),
        Line::Stat("Why".to_owned(), Inline::Quiet(or(&d, "reason", "")?)),
    ];
    body.extend(lines(&d)?.into_iter().map(Line::Note));
    let card = html::card(
        &d,
        Card {
            title: "Mosaic Loss of Chromosome Y or X".to_owned(),
            caveats: vec![MOSAIC_NOTE],
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
