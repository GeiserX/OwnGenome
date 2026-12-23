//! APOE, the Alzheimer's risk factor: the report keeps its lines apart and
//! last, behind a warning, because many people choose not to learn them.
//! The text report prints them after the warning; the HTML report folds
//! them away until opened.

use pycompat::json::Value;

use crate::model::{Cell, Layout, Line, Malformed, Table, need, py};

/// The warning before the APOE lines and the limit of their odds ratios,
/// shared with `og lookup`.
pub use og_lookup::names::{APOE_WARNING, ODDS_RATIO_LIMIT, shown_note};
use og_lookup::names::{text_field as field, with_shown_note};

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
