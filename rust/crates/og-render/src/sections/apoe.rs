//! APOE, the Alzheimer's risk factor: the report keeps its lines apart and
//! last, behind a warning, because many people choose not to learn them.
//! The text report prints them after the warning; the HTML report folds
//! them away until opened.

use std::borrow::Cow;

use pycompat::json::Value;

use crate::model::{Cell, Layout, Line, Malformed, Table, need, py};

/// The warning before the APOE lines.
pub const APOE_WARNING: &str = "APOE and Alzheimer's disease: a risk factor, not a diagnosis. Many \
    people choose not to learn their APOE result; docs/42-traits.md explains it.";

/// The limit of the APOE genotype line's odds ratios. Summaries saved before
/// 2026-11-21 hold the older built-in note, which names the studies but not
/// this limit, so the reports and the live results add it to a note that
/// lacks it.
pub const ODDS_RATIO_LIMIT: &str =
    "These odds ratios come from case-control studies: they are not a lifetime risk.";

/// The text report's APOE lines, the warning first; none without APOE rows.
pub fn text_lines(rows: &[Value]) -> Result<Vec<String>, Malformed> {
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = vec![format!("  {APOE_WARNING}")];
    for r in rows {
        let f = |k: &str| need(r, k, APOE_ROWS).and_then(py);
        let rsid = f("rsid")?;
        // A low-quality call has no reliable genotype. Keep the reading and
        // its explanation while hiding that unusable genotype.
        if field(r, "status") == "low_gq" {
            out.push(format!("    {} ({rsid}): {}", f("trait")?, f("reading")?));
            continue;
        }
        let mark = if field(r, "ancestry") == "yes" {
            " [ancestry]"
        } else {
            ""
        };
        let pmids = field(r, "pmids");
        let source = if pmids.is_empty() {
            String::new()
        } else {
            format!(" (PMID {pmids})")
        };
        let mut line = format!(
            "    {} ({rsid}): {}{mark}. {}",
            f("trait")?,
            f("genotype")?,
            f("reading")?
        );
        // The genotype rule's line (both sites read together) reads odds
        // ratios: its note, which the HTML table shows under the reading,
        // says whose studies they come from and that they are no lifetime risk.
        if rsid.contains('+')
            && let Some(note) = shown_note(r)
        {
            line.push(' ');
            line.push_str(&note);
        }
        line.push_str(&source);
        out.push(line);
    }
    Ok(out)
}

const APOE_ROWS: &str = "sections.traits.data.apoe[]";

/// A row's text field, "" when it has none.
fn field<'a>(r: &'a Value, key: &str) -> &'a str {
    match r {
        Value::Object(o) => match o.get(key) {
            Some(Value::Str(text)) => text.trim(),
            _ => "",
        },
        _ => "",
    }
}

/// The note to show for an APOE row; None when there is none. The genotype
/// line (both sites read together, an `rsid` with a `+`) whose reading or
/// note gives odds ratios always says they are not a lifetime risk: a note
/// saved without that limit gets [`ODDS_RATIO_LIMIT`]. Other rows keep
/// their saved note.
pub fn shown_note(r: &Value) -> Option<String> {
    let saved = field(r, "note");
    let odds = |text: &str| text.to_lowercase().contains("odds");
    if field(r, "rsid").contains('+')
        && (odds(field(r, "reading")) || odds(saved))
        && !saved.contains("not a lifetime risk")
    {
        return Some(if saved.is_empty() {
            ODDS_RATIO_LIMIT.to_owned()
        } else {
            format!("{saved} {ODDS_RATIO_LIMIT}")
        });
    }
    (!saved.is_empty()).then(|| saved.to_owned())
}

/// The row with the note [`shown_note`] gives, for the HTML table.
fn with_shown_note(r: &Value) -> Cow<'_, Value> {
    match (r, shown_note(r)) {
        (Value::Object(o), Some(note)) if note != field(r, "note") => {
            let mut o = o.clone();
            o.insert("note".to_owned(), Value::Str(note));
            Cow::Owned(Value::Object(o))
        }
        _ => Cow::Borrowed(r),
    }
}

/// The HTML report's APOE table, folded away behind the warning: `head` is
/// the traits table's column titles, `row` builds one row as the traits
/// table does. None without APOE rows.
pub fn html_line(
    rows: &[Value],
    head: Vec<String>,
    row: impl Fn(&Value) -> Result<Vec<Cell>, Malformed>,
) -> Result<Option<Line>, Malformed> {
    if rows.is_empty() {
        return Ok(None);
    }
    Ok(Some(Line::Folded(
        format!("{APOE_WARNING} Open to show it."),
        Table {
            head,
            rows: rows
                .iter()
                .map(|r| row(&with_shown_note(r)))
                .collect::<Result<_, _>>()?,
            layout: Layout::Indented,
            ..Table::default()
        },
    )))
}
