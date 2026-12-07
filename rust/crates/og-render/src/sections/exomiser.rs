//! Step 48's symptom-driven ranking (Exomiser): the terms searched, then
//! each ranked gene with the variants that put it there.

use pycompat::json::Value;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, State, Summary, Table, get,
    is_str, list, need, py, truthy,
};
use crate::notes::EXOMISER_NOTE;
use crate::sections::clinvar::viewer_of;
use crate::{html, text};

const PATH: &str = "sections.exomiser.data";

/// The terms searched, each with its label when it has one; `.` for none.
pub fn terms(d: &Section<'_>) -> Result<String, Malformed> {
    let p = format!("{PATH}.terms[]");
    let mut out = Vec::new();
    for t in list(d.get("terms")?, &format!("{PATH}.terms"))? {
        let id = py(need(t, "id", &p)?)?;
        out.push(match get(t, "label", &p)?.filter(|v| truthy(v)) {
            Some(l) => format!("{} ({id})", py(l)?),
            None => id,
        });
    }
    Ok(if out.is_empty() {
        ".".to_owned()
    } else {
        out.join(", ")
    })
}

fn genes<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    list(Some(d.need("genes")?), &format!("{PATH}.genes"))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(
        s,
        "exomiser",
        Some("Symptom-Driven Ranking (Exomiser, step 48)"),
    )?
    else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = s.section("exomiser");
        let sample = py(s.need("sample")?)?;
        w.push(format!("  Symptoms searched: {}", terms(&d)?));
        let genes = genes(&d)?;
        if genes.is_empty() {
            w.push(
                "  No gene passed Exomiser's filters with a variant that fits a mode of inheritance."
                    .to_owned(),
            );
        }
        let gp = format!("{PATH}.genes[]");
        let vp = format!("{gp}.variants[]");
        for g in genes {
            let f = |k: &str| need(g, k, &gp).and_then(py);
            w.push(format!(
                "  {}. {} ({}) score {} (symptom match {})",
                f("rank")?,
                f("gene")?,
                f("moi")?,
                f("exomiser_score")?,
                f("phenotype_score")?
            ));
            for v in list(Some(need(g, "variants", &gp)?), &vp)? {
                let f = |k: &str| need(v, k, &vp).and_then(py);
                let disease = need(v, "disease", &vp)?;
                let disease = if is_str(Some(disease), ".") {
                    String::new()
                } else {
                    format!("; {}", py(disease)?)
                };
                w.push(format!(
                    "       {} {} {} {} ACMG {}{disease}",
                    f("variant")?,
                    f("genotype")?,
                    f("consequence")?,
                    f("hgvs")?,
                    f("acmg")?
                ));
            }
        }
        w.push(format!(
            "  {EXOMISER_NOTE} In words: exomiser/{sample}_exomiser.txt"
        ));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the step ran or was meant to, with a link
/// to the ranking table beside the report.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("exomiser");
    if d.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut part = HtmlPart::default();
    let mut card = Card {
        title: "Symptom-Driven Ranking (Exomiser)".to_owned(),
        full: true,
        ..Card::default()
    };
    if d.state.ran() {
        let sample = py(s.need("sample")?)?;
        let gp = format!("{PATH}.genes[]");
        let vp = format!("{gp}.variants[]");
        let mut rows = Vec::new();
        for g in genes(&d)? {
            for (i, v) in list(Some(need(g, "variants", &gp)?), &vp)?
                .iter()
                .enumerate()
            {
                let f = |k: &str| need(v, k, &vp).and_then(py);
                let mut row = if i == 0 {
                    ["rank", "gene", "moi", "exomiser_score", "phenotype_score"]
                        .iter()
                        .map(|k| need(g, k, &gp).and_then(py).map(Cell::Text))
                        .collect::<Result<Vec<_>, _>>()?
                } else {
                    vec![Cell::Text(String::new()); 5]
                };
                let variant = f("variant")?;
                row.push(Cell::Sub(
                    format!("{variant} {}", f("genotype")?),
                    format!("{} {}", f("consequence")?, f("hgvs")?),
                ));
                row.push(Cell::Text(f("acmg")?));
                row.push(Cell::Text(f("disease")?));
                row.push(viewer_of(&variant)?);
                rows.push(row);
            }
        }
        card.body.push(Line::Stat(
            "Symptoms searched".to_owned(),
            Inline::Text(terms(&d)?),
        ));
        if rows.is_empty() {
            card.body.push(Line::Stat(
                "Ranked genes".to_owned(),
                Inline::Fixed("none passed Exomiser's filters"),
            ));
        } else {
            card.body.push(Line::Table(Table {
                head: [
                    "Rank",
                    "Gene",
                    "Inheritance",
                    "Score",
                    "Symptom match",
                    "Variant",
                    "ACMG (Exomiser)",
                    "Linked disease",
                ]
                .map(str::to_owned)
                .to_vec(),
                rows,
                viewer: true,
                layout: Layout::Indented,
            }));
            card.body.push(Line::ViewerNote);
        }
        card.caveats.push(EXOMISER_NOTE);
        card.body.push(Line::Note(format!(
            "Exomiser's own report: exomiser/{sample}_exomiser.html"
        )));
        if let Some(src) = d.source.filter(|v| truthy(v)) {
            part.files
                .push((py(src)?, "Exomiser ranking table".to_owned()));
        }
    }
    part.cards.push(html::card(&d, card)?);
    Ok(part)
}

#[cfg(test)]
mod tests {
    use super::{Cell, viewer_of};

    #[test]
    fn the_viewer_cell_spans_every_position_on_the_first_chromosome() {
        let at = |t: &str| match viewer_of(t).expect("a cell") {
            Cell::Viewer(at) => at,
            _ => panic!("not a Viewer cell"),
        };
        assert_eq!(
            at("chr10:123256215 T>G").as_deref(),
            Some("chr10:123256215")
        );
        assert_eq!(
            at("chr1:50 A>G + chr1:90 C>T + chr2:5").as_deref(),
            Some("chr1:50-90")
        );
        assert_eq!(at("DEL chr1:5-90").as_deref(), Some("chr1:5-90"));
        assert_eq!(at("chr1-1-A-G"), None);
        assert_eq!(at("no locus: here"), None);
    }
}
