//! APOE, the Alzheimer's risk factor: the report keeps its lines apart and
//! last, behind a warning, because many people choose not to learn them.
//! The text report prints them after the warning; the HTML report folds
//! them away until opened.

use pycompat::json::Value;

use crate::model::{Cell, Layout, Line, Malformed, Table, is_str, need, py};

/// The warning before the APOE lines.
pub const APOE_WARNING: &str = "APOE and Alzheimer's disease: a risk factor, not a diagnosis. Many \
    people choose not to learn their APOE result; docs/42-traits.md explains it.";

/// The text report's APOE lines, the warning first; none without APOE rows.
pub fn text_lines(rows: &[Value]) -> Result<Vec<String>, Malformed> {
    if rows.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = vec![format!("  {APOE_WARNING}")];
    let mut notes = Vec::new();
    for r in rows {
        let f = |k: &str| need(r, k, APOE_ROWS).and_then(py);
        // As the other traits' text rows: a low-quality call shows no
        // genotype, only the reading that says it was not read.
        if is_str(Some(need(r, "status", APOE_ROWS)?), "low_gq") {
            out.push(format!(
                "    {} ({}): {}",
                f("trait")?,
                f("rsid")?,
                f("reading")?
            ));
            continue;
        }
        let mark = if is_str(Some(need(r, "ancestry", APOE_ROWS)?), "yes") {
            " [ancestry]"
        } else {
            ""
        };
        let pmids = f("pmids")?;
        let source = if pmids.is_empty() {
            String::new()
        } else {
            format!(" (PMID {pmids})")
        };
        out.push(format!(
            "    {} ({}): {}{mark}. {}{source}",
            f("trait")?,
            f("rsid")?,
            f("genotype")?,
            f("reading")?
        ));
        // The rule's row (rs429358+rs7412) carries the note on whom its odds
        // ratios were measured in; the HTML report shows it beside the row.
        let note = f("note")?;
        if f("rsid")?.contains('+') && !matches!(note.as_str(), "" | ".") {
            notes.push(format!("    {note}"));
        }
    }
    out.extend(notes);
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
            rows: rows.iter().map(row).collect::<Result<_, _>>()?,
            layout: Layout::Indented,
            ..Table::default()
        },
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    fn rows(json: &str) -> Vec<Value> {
        match loads(json).unwrap() {
            Value::Array(v) => v,
            _ => unreachable!(),
        }
    }

    #[test]
    fn a_low_quality_call_shows_no_genotype_and_the_odds_ratios_say_whom_they_describe() {
        let lines = text_lines(&rows(
            r#"[
            {"rsid":"rs429358","gene":"APOE","trait":"APOE allele (rs429358, Cys112Arg)","genotype":"C/C","status":"low_gq","reading":"A low-quality call at this position (GQ 5): not read; check the reads.","ancestry":"no","note":"","pmids":"8346443"},
            {"rsid":"rs7412","gene":"APOE","trait":"APOE allele (rs7412, Arg158Cys)","genotype":"C/C","status":"called","reading":"Arg158 on both copies: no e2 change.","ancestry":"no","note":"","pmids":"8346443"},
            {"rsid":"rs429358+rs7412","gene":"APOE","trait":"APOE alleles (e2, e3, e4, and the rare e1)","genotype":"e4/e4","status":"called","reading":"Two e4: odds of late-onset Alzheimer's disease about 14.9 times those of e3/e3, the highest. Still a risk factor, not a diagnosis.","ancestry":"yes","note":"Odds ratios of Alzheimer's disease against e3/e3 from a meta-analysis of clinic and autopsy studies of people of European descent (Farrer 1997).","pmids":"8346443,9343467"}
        ]"#,
        ))
        .unwrap();
        let text = lines.join("\n");
        assert!(
            !text.contains("(rs429358): C/C"),
            "a low-quality genotype was printed: {text}"
        );
        assert!(text.contains(
            "    APOE allele (rs429358, Cys112Arg) (rs429358): A low-quality call at this position (GQ 5): not read; check the reads."
        ));
        assert!(text.contains(
            "    APOE alleles (e2, e3, e4, and the rare e1) (rs429358+rs7412): e4/e4 [ancestry]. Two e4: "
        ));
        assert!(text.contains("(PMID 8346443,9343467)"));
        assert!(text.contains("people of European descent (Farrer 1997)"));
        assert_eq!(
            lines.last().unwrap(),
            "    Odds ratios of Alzheimer's disease against e3/e3 from a meta-analysis of clinic and autopsy studies of people of European descent (Farrer 1997)."
        );
    }
}
