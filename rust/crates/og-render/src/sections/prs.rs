//! Polygenic risk scores (step 25, pgsc_calc): each score with the variants
//! it matched, its percentile among the most similar reference group when
//! the ancestry panel is installed, the effect a published evaluation
//! measured in that group, and the line that says what the numbers can be
//! compared with: the ancestry caveat, the chrX rows left out and the
//! sex-specific scores when no sex was declared.
//!
//! The scores are shown as the summary lists them.

use pycompat::json::Value;

use crate::model::{
    Card, Cell, HtmlPart, Layout, Line, Malformed, Summary, Table, get, is_str, need, py, truthy,
};
use crate::notes::PRS_ANCESTRY_NOTE;
use crate::sections::ancestry::{Align, items, need_align, need_text, py_or};
use crate::{html, text};

const PATH: &str = "sections.prs.data";
const ROW: &str = "sections.prs.data.scores[]";

/// What a score of the other sex says in place of a percentile.
pub const NOT_APPLICABLE: &str = "not applicable to the declared sex";

/// Part of the line under the scores, so not a caveat of its own.
pub const EFFECT_TEXT: &str = "Effect: the odds ratio (OR) or hazard ratio (HR) a published \
    evaluation of the score measured in people of the same reference group. Beside it, when \
    available: what the ratio compares (per standard deviation of the score, or a top group of \
    scores against a middle one), its 95% confidence interval, and the outcome the evaluation \
    measured, which can be narrower than the condition's name. The evaluation's PGS Catalog PPM \
    page says which unit the ratio is in. An interval that reaches 1 is also compatible with no \
    association. It describes the score in that group, not your own risk, and is shown only for \
    a group the score was evaluated in.";

/// The start of the line under the scores when every percentile was
/// withheld for an input that lists variants only (og summary collect's
/// `percentile_note`): the panel ran, so the no-panel line would be false.
pub const WITHHELD_TEXT: &str = "Percentile withheld: the input lists variants only, so each \
    scoring site it leaves out adds nothing to the sum, and the raw sum cannot be compared with \
    the reference panel's samples, whose genotypes are complete. Genotypes with a reference call \
    (0/0) at one genotyped position in five or more keep the percentile; a gVCF from step 3 or a \
    chip VCF usually has them.";

/// The start of the line under the scores when pgsc_calc computed no score:
/// there is no sum, so neither "raw score only" nor the missing panel is
/// the reason there is no percentile.
pub const NOT_COMPUTED_TEXT: &str = "No score was computed: pgsc_calc gives no sum for a score \
    when under 75% of its variants match the genotypes, so there is no sum and no percentile. \
    Chip and exome data often fall under it.";

/// What a score, matched or total cell says when the summary has none: og
/// summary collect writes null for a short row of pgsc_calc's table.
pub const NOT_AVAILABLE: &str = "not available";

/// `str(r[key])`, or [`NOT_AVAILABLE`] for null.
fn count(r: &Value, key: &str) -> Result<String, Malformed> {
    match need(r, key, ROW)? {
        Value::Null => Ok(NOT_AVAILABLE.to_owned()),
        v => py(v),
    }
}

fn field<'a>(r: &'a Value, key: &str) -> Result<Option<&'a Value>, Malformed> {
    get(r, key, ROW)
}

/// `r.get(key)` is true.
fn on<'a>(r: &'a Value, key: &str) -> Result<Option<&'a Value>, Malformed> {
    Ok(field(r, key)?.filter(|v| truthy(v)))
}

fn other_sex(r: &Value) -> Result<bool, Malformed> {
    Ok(is_str(field(r, "sex_check")?, NOT_APPLICABLE))
}

/// The scores of the summary.
fn scores(d: &Value) -> Result<Vec<Value>, Malformed> {
    items(need(d, "scores", PATH)?, &format!("{PATH}.scores"))
}

/// A percentile as the reports show it: a whole number from 1 to 99, `>99`
/// above 99 and `<1` below 1. pgsc_calc ranks the score among a few hundred
/// reference samples, so a decimal would be false precision, and 100 or 0
/// would read as a limit the score cannot have. A text that is not a number
/// is shown as it is.
pub fn whole(p: &str) -> String {
    match p.trim().parse::<f64>() {
        Ok(x) if x.is_finite() => {
            if x > 99.0 {
                ">99".to_owned()
            } else if x < 1.0 {
                "<1".to_owned()
            } else {
                format!("{}", x.round() as i64)
            }
        }
        _ => p.to_owned(),
    }
}

/// The percentile cell: the percentile with its group, the note for a score
/// of the other sex, or "" when there is none.
pub fn percentile(r: &Value) -> Result<String, Malformed> {
    if other_sex(r)? {
        let sex = py_or(on(r, "applies_to")?, "sex")?;
        return Ok(format!("{NOT_APPLICABLE} ({sex}-specific score)"));
    }
    match on(r, "percentile")? {
        Some(p) => Ok(format!(
            "{} ({})",
            whole(&py(p)?),
            py_or(on(r, "group")?, "group unknown")?
        )),
        None => Ok(String::new()),
    }
}

/// Read optional numeric fields without losing zeroes to truthiness.
fn finite(r: &Value, key: &str) -> Option<f64> {
    let v = pycompat::value::get(r, key).ok()??;
    py(v).ok()?.parse::<f64>().ok().filter(|v| v.is_finite())
}

pub(crate) fn pca(r: &Value) -> Option<(f64, String)> {
    let rank = finite(r, "percentile_norm2")?;
    let z = finite(r, "z_norm2")?;
    if !(0.0..=100.0).contains(&rank) || finite(r, "percentile").is_none() || other_sex(r).ok()? {
        return None;
    }
    Some((
        rank,
        format!(
            "{} (PCA-adjusted, Z_norm2 {z:.2})",
            whole(&rank.to_string())
        ),
    ))
}

pub(crate) fn pca_first(d: &Value) -> bool {
    let Ok(Some(anc)) = pycompat::value::get(d, "ancestry") else {
        return false;
    };
    ["mixed", "low_confidence"]
        .iter()
        .any(|key| is_str(pycompat::value::get(anc, key).ok().flatten(), "True"))
}

/// The two ranks together in text and live results.
pub fn ranks(d: &Value, r: &Value) -> Result<String, Malformed> {
    let group = percentile(r)?;
    Ok(match pca(r) {
        Some((_, adjusted)) if pca_first(d) => format!("{adjusted} / {group}"),
        Some((_, adjusted)) => format!("{group} / {adjusted}"),
        None => group,
    })
}

pub fn weight(r: &Value) -> String {
    finite(r, "weight_matched_pct")
        .filter(|w| (0.0..=100.0).contains(w))
        .map(|w| format!(", {}", og_summary::prs::weight_note(w)))
        .unwrap_or_default()
}

/// `", ".join(v)`: the items of a list of texts, or a text's characters.
fn join(v: &Value, at: &str) -> Result<String, Malformed> {
    let parts = items(v, at)?
        .into_iter()
        .map(|x| match x {
            Value::Str(s) => Ok(s),
            _ => Err(Malformed(format!("{at} holds an item that is not a text"))),
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(parts.join(", "))
}

/// The effect cell: the odds or hazard ratio the PGS Catalog records for
/// the score in the sample's group, a line saying the report's list has
/// none for that group, or "" when the sample has no group, the score does not apply
/// to the declared sex, or the table names no evaluations. The bool says
/// whether the cell is the ratio itself.
pub fn effect(r: &Value) -> Result<(String, bool), Malformed> {
    let evaluated = match field(r, "evaluated_in")? {
        None | Some(Value::Null) => return Ok((String::new(), false)),
        Some(v) => v,
    };
    if on(r, "percentile")?.is_some() && on(r, "group")?.is_some() && !other_sex(r)? {
        if let Some(x) = on(r, "effect")? {
            return Ok((py(x)?, true));
        }
        let group = py(need(r, "group", ROW)?)?;
        // The list holds a selection of the published evaluations, so a
        // group missing from it is not a group no study measured.
        let place = if truthy(evaluated) {
            format!(
                "; listed for {}",
                join(evaluated, &format!("{ROW}.evaluated_in"))?
            )
        } else {
            String::new()
        };
        return Ok((
            format!("no OR or HR selected for {group} in this report's list{place}"),
            false,
        ));
    }
    Ok((String::new(), false))
}

/// The chrX rows left out of the scores: because no sex was given, or
/// because a panel run matched none of them (or not all) in the panel.
fn chrx_note(rs: &[Value]) -> Result<String, Malformed> {
    const PANEL: &str = " (not matched in the panel run)";
    let (mut left, mut panel) = (Vec::new(), Vec::new());
    for r in rs {
        let Some(c) = on(r, "chrx")? else { continue };
        let Value::Str(c) = c else {
            return Err(Malformed(format!("{ROW}.chrx is not a text")));
        };
        if let Some(counts) = c.strip_suffix(PANEL)
            && counts.ends_with("left out")
        {
            panel.push(format!("{} ({counts})", need_text(r, "pgs_id", ROW)?));
        } else if c.ends_with("left out") {
            let first = pycompat::text::split(c.as_str(), None, None)
                .first()
                .copied()
                .unwrap_or_default()
                .to_owned();
            left.push(format!("{} ({first})", need_text(r, "pgs_id", ROW)?));
        }
    }
    let mut out = String::new();
    if !left.is_empty() {
        out.push_str(&format!(
            " Rows on chrX were left out, because the sample's sex was not given: {}. Give the sex \
             to score them (docs/25-prs.md).",
            left.join(", ")
        ));
    }
    if !panel.is_empty() {
        out.push_str(&format!(
            " Rows on chrX were not matched in the panel run (usually because the reference panel \
             lacks the site), so the sum and the percentile omit them: {} (docs/25-prs.md).",
            panel.join(", ")
        ));
    }
    Ok(out)
}

/// The sex-specific scores shown for any sex, when no sex was declared.
fn sex_note(rs: &[Value]) -> Result<String, Malformed> {
    let mut named = Vec::new();
    for r in rs {
        if is_str(field(r, "sex_check")?, "no sex declared")
            && let Some(a) = on(r, "applies_to")?
        {
            named.push(format!("{} ({})", need_text(r, "pgs_id", ROW)?, py(a)?));
        }
    }
    if named.is_empty() {
        return Ok(String::new());
    }
    Ok(format!(
        " No sex was declared, so these sex-specific scores are shown for any sex: {}. Give the \
         sex to mark a score of the other sex not applicable (docs/25-prs.md).",
        named.join(", ")
    ))
}

/// The scores of a measured level (`kind` measurement): which way they point.
fn measurement_note(rs: &[Value]) -> Result<String, Malformed> {
    let mut named = Vec::new();
    for r in rs {
        if is_str(field(r, "kind")?, "measurement") {
            named.push(format!(
                "{} ({})",
                need_text(r, "pgs_id", ROW)?,
                need_text(r, "condition", ROW)?
            ));
        }
    }
    if named.is_empty() {
        return Ok(String::new());
    }
    Ok(format!(
        " These scores predict a measured level, not a disease risk: a higher score means a higher \
         level of that measurement: {}.",
        named.join(", ")
    ))
}

/// Whether a score's percentile was withheld (its `percentile_note`).
fn withheld(rs: &[Value]) -> Result<bool, Malformed> {
    for r in rs {
        if on(r, "percentile_note")?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Why a score has no sum, or `None` when it has one: og prs table writes
/// `Score_SUM` NA for a score pgsc_calc did not compute, which happens
/// under its minimum overlap of 75% of a score's variants. og summary
/// collect keeps that row's `Matched_Pct` as `matched_pct`.
pub fn not_computed(r: &Value) -> Result<Option<String>, Malformed> {
    if !is_str(Some(need(r, "score", ROW)?), "NA") {
        return Ok(None);
    }
    let total = count(r, "total")?;
    let pct = match field(r, "matched_pct")? {
        Some(Value::Str(p)) => p
            .parse::<f64>()
            .ok()
            .filter(|p| p.is_finite())
            .map(|x| (p, x)),
        _ => None,
    };
    Ok(Some(match pct {
        Some((p, x)) if x < 75.0 => format!(
            "not computed: {p}% of {total} variants matched, under pgsc_calc's minimum of 75%"
        ),
        Some((p, _)) => format!("not computed by pgsc_calc ({p}% of {total} variants matched)"),
        None => "not computed: pgsc_calc gave no sum for this score".to_owned(),
    }))
}

/// Whether no score has a sum: pgsc_calc computed none of them.
fn none_computed(rs: &[Value]) -> Result<bool, Malformed> {
    for r in rs {
        if not_computed(r)?.is_none() {
            return Ok(false);
        }
    }
    Ok(!rs.is_empty())
}

/// Whether the summary's table names evaluations (its Evaluated_In column).
fn names_evaluations(rs: &[Value]) -> Result<bool, Malformed> {
    for r in rs {
        if !matches!(field(r, "evaluated_in")?, None | Some(Value::Null)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The line under the scores, in both reports: what the numbers can be
/// compared with.
pub fn note(d: &Value) -> Result<String, Malformed> {
    let rs = scores(d)?;
    let mut tail = measurement_note(&rs)? + &chrx_note(&rs)? + &sex_note(&rs)?;
    let has_pca = rs.iter().any(|r| pca(r).is_some());
    if has_pca {
        tail += " The PCA-adjusted percentile estimates rank from Z_norm2 under a normal distribution. It adjusts for ancestry without selecting one group. It cannot establish personal risk or how well a score predicts across groups.";
    }
    if rs.iter().any(|r| !weight(r).is_empty()) {
        tail += " Squared effect weight (Σβ²) shows how much weight matched. A missing large weight can shift a score even when nearly all variants matched. This share does not measure accuracy or variance explained.";
    }
    if let Some(skipped) = get(d, "skipped", PATH)? {
        const SKIPPED: &str = "sections.prs.data.skipped";
        for row in items(skipped, SKIPPED)? {
            let condition = need_text(&row, "condition", SKIPPED)?;
            let id = need_text(&row, "pgs_id", SKIPPED)?;
            let reason = need_text(&row, "reason", SKIPPED)?;
            tail.push_str(&format!(" {condition} ({id}) skipped: {reason}."));
        }
    }
    if !get(d, "adjusted", PATH)?.is_some_and(truthy) {
        if withheld(&rs)? {
            return Ok(format!(
                "{WITHHELD_TEXT} {PRS_ANCESTRY_NOTE} See docs/25-prs.md.{tail}"
            ));
        }
        if none_computed(&rs)? {
            return Ok(format!(
                "{NOT_COMPUTED_TEXT} {PRS_ANCESTRY_NOTE} See docs/25-prs.md.{tail}"
            ));
        }
        return Ok(format!(
            "Raw score only: no ancestry reference panel was installed, so there is no percentile \
             and the sum cannot be compared with anyone (scripts/setup.sh --ancestry-panel adds \
             it). {PRS_ANCESTRY_NOTE} See docs/25-prs.md.{tail}"
        ));
    }
    let empty = Value::Object(indexmap::IndexMap::new());
    let anc = get(d, "ancestry", PATH)?
        .filter(|v| truthy(v))
        .unwrap_or(&empty);
    let at = format!("{PATH}.ancestry");
    let mut group = match get(anc, "population", &at)?.filter(|v| truthy(v)) {
        Some(p) => py(p)?,
        None => {
            let mut g = String::new();
            for r in &rs {
                if let Some(x) = on(r, "group")? {
                    g = py(x)?;
                    break;
                }
            }
            g
        }
    };
    if group.is_empty() {
        group = "most similar".to_owned();
    }
    let panel = match get(anc, "panel", &at)?.filter(|v| truthy(v)) {
        Some(p) => format!(" of the {} reference panel", py(p)?),
        None => " of the reference panel".to_owned(),
    };
    // A split classifier vote (`mixed`, from og summary collect) ranks the
    // sample among the first group only: name both, as step 25's note does.
    // The vote does not say the sample lies between them.
    let second = match get(anc, "second_population", &at)?.filter(|v| truthy(v)) {
        Some(p) if is_str(get(anc, "mixed", &at)?, "True") => Some(py(p)?),
        _ => None,
    };
    let low = match second {
        Some(second) => format!(
            " The ancestry match is low-confidence: the ancestry classifier gave both {group} \
             and {second} a probability of 0.2 or more, which can mean the genetic ancestry lies \
             between them or that no reference group matches it well, and the percentile ranks \
             it among {group} samples only. Read the percentile with care."
        ),
        None if is_str(get(anc, "low_confidence", &at)?, "True") => {
            " The ancestry match is low-confidence: read the percentile with care.".to_owned()
        }
        None => String::new(),
    };
    let heading = if has_pca {
        "Group percentile"
    } else {
        "Percentile"
    };
    let eff = if names_evaluations(&rs)? {
        format!(" {EFFECT_TEXT}")
    } else {
        String::new()
    };
    // The reference samples the rank comes from (og prs table counts them
    // when pgsc_calc's file says which they are).
    let size = match get(anc, "group_size", &at)?.filter(|v| truthy(v)) {
        Some(n) => Some(py(n)?),
        None => None,
    };
    let (counted, few) = match &size {
        Some(n) => (format!("{n} "), format!("The rank comes from {n} people")),
        None => (
            String::new(),
            "The rank comes from the group's reference samples (their number is not available)"
                .to_owned(),
        ),
    };
    Ok(format!(
        "{heading}: where the score falls among the {counted}{group} samples{panel}, the group \
         whose genetic ancestry is most similar to this sample's (pgsc_calc). {few}, so it is \
         coarse and shown as a whole number: it is least certain near 0 and 100, and >99 or <1 \
         says only that the score lies beyond nearly all of them.{low} A percentile is not a \
         risk.{eff} {PRS_ANCESTRY_NOTE} See docs/25-prs.md.{tail}"
    ))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "prs", Some("Polygenic Risk Scores"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = s.section("prs").data;
    for r in scores(d)? {
        let condition = need_align(&r, "condition", 35, Align::Left, ROW)?;
        let n = |k: &str| count(&r, k);
        let line = match not_computed(&r)? {
            Some(why) => format!("  {condition} {why} {}", need_text(&r, "pgs_id", ROW)?),
            None => format!(
                "  {condition} {} ({}/{} variants matched) {}",
                n("score")?,
                n("matched")?,
                n("total")?,
                need_text(&r, "pgs_id", ROW)?
            ),
        };
        let pct = ranks(d, &r)?;
        let pct = if other_sex(&r)? {
            format!("  {pct}")
        } else if pct.is_empty() {
            String::new()
        } else {
            format!("  percentile {pct}")
        };
        let (e, is_ratio) = effect(&r)?;
        let eff = if e.is_empty() {
            String::new()
        } else if is_ratio {
            format!("  effect {e}")
        } else {
            format!("  {e}")
        };
        w.push(format!("{line}{}{pct}{eff}", weight(&r)));
    }
    w.push(format!("  {}", note(d)?));
    w.push(String::new());
    Ok(w)
}

/// The HTML report's card, when step 25 has a result: one row per score,
/// with the effect column when the table names evaluations.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("prs");
    if !sec.state.ran() {
        return Ok(HtmlPart::default());
    }
    let d = sec.data;
    let rs = scores(d)?;
    let adjusted = get(d, "adjusted", PATH)?.is_some_and(truthy);
    let show_effect = adjusted && names_evaluations(&rs)?;
    let pca_column = rs
        .iter()
        .any(|r| pca(r).is_some())
        .then(|| if pca_first(d) { 4 } else { 5 });
    let mut rows = Vec::new();
    for x in &rs {
        let pct = percentile(x)?;
        let mut row = vec![
            Cell::Text(need_text(x, "condition", ROW)?),
            Cell::Text(need_text(x, "pgs_id", ROW)?),
            Cell::Text(count(x, "score")?),
            Cell::Text(format!(
                "{}/{}{}",
                count(x, "matched")?,
                count(x, "total")?,
                weight(x)
            )),
            Cell::Text(if !pct.is_empty() {
                pct
            } else if let Some(why) = not_computed(x)? {
                why
            } else if matches!(need(x, "score", ROW)?, Value::Null) {
                NOT_AVAILABLE.to_owned()
            } else {
                "raw score only".to_owned()
            }),
        ];
        if let Some(at) = pca_column {
            row.insert(
                at,
                Cell::Text(pca(x).map_or_else(|| NOT_AVAILABLE.to_owned(), |(_, s)| s)),
            );
        }
        if show_effect {
            row.push(Cell::Text(effect(x)?.0));
        }
        rows.push(row);
    }
    let mut head = [
        "Condition",
        "PGS",
        "Score",
        "Variants matched",
        "Percentile",
    ]
    .map(str::to_owned)
    .to_vec();
    if let Some(at) = pca_column {
        head[4] = "Group percentile".to_owned();
        head.insert(at, "PCA-adjusted percentile".to_owned());
    }
    if show_effect {
        head.push("Effect in your group".to_owned());
    }
    // With no sum at all there is no raw score either: the title says so,
    // as the note under the table does.
    let card = Card {
        title: format!(
            "Polygenic Risk Scores{}",
            if adjusted {
                ""
            } else if none_computed(&rs)? {
                " (not computed)"
            } else {
                " (raw, not percentiles)"
            }
        ),
        full: true,
        body: vec![
            Line::Table(Table {
                head,
                rows,
                layout: Layout::RowLines,
                ..Table::default()
            }),
            Line::Para(note(d)?),
        ],
        ..Card::default()
    };
    Ok(HtmlPart {
        cards: vec![html::card(&sec, card)?],
        files: Vec::new(),
    })
}
