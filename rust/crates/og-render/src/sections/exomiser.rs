//! Step 48's symptom-driven ranking (Exomiser): the terms searched, then
//! each ranked gene with the variants that put it there.

use pycompat::json::Value;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, State, Summary, Table, get,
    is_str, list, need, py, truthy,
};
use crate::notes::EXOMISER_NOTE;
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

/// The loci written in `text` (`chr1:100`, `chr1:5-90`): the span of
/// every position on the first one's chromosome, as the Viewer cell opens
/// it; `None` when the text names no locus.
pub fn locus_span(text: &str) -> Option<(String, u128, u128)> {
    let b = text.as_bytes();
    let word = |c: u8| c.is_ascii_alphanumeric() || c == b'_' || c == b'.';
    let digits = |i: usize| b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    let mut found: Vec<(&str, u128, Option<u128>)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let w = b[i..].iter().take_while(|c| word(**c)).count();
        let colon = i + w;
        let n = if w > 0 && colon < b.len() && b[colon] == b':' {
            digits(colon + 1)
        } else {
            0
        };
        if n == 0 {
            i += 1;
            continue;
        }
        let a = colon + 1;
        let mut end = a + n;
        let mut second = None;
        if end < b.len() && b[end] == b'-' {
            let m = digits(end + 1);
            if m > 0 {
                second = text[end + 1..end + 1 + m].parse().ok();
                end += 1 + m;
            }
        }
        found.push((&text[i..colon], text[a..a + n].parse().ok()?, second));
        i = end;
    }
    let chrom = found.first()?.0;
    let pos: Vec<u128> = found
        .iter()
        .filter(|f| f.0 == chrom)
        .flat_map(|f| std::iter::once(f.1).chain(f.2))
        .collect();
    Some((chrom.to_owned(), *pos.iter().min()?, *pos.iter().max()?))
}

/// The Viewer cell of a row whose locus is written in its variant text.
fn viewer_of(text: &str) -> Cell {
    match locus_span(text) {
        Some((chrom, start, end)) if start != 0 && !chrom.is_empty() => {
            Cell::Viewer(Some(if end != start {
                format!("{chrom}:{start}-{end}")
            } else {
                format!("{chrom}:{start}")
            }))
        }
        _ => Cell::Viewer(None),
    }
}

/// A member of a family run, in the order of the genotypes of the ranking.
struct Member {
    id: String,
    status: String,
}

/// The members of a family run, from the PED the step kept beside the
/// ranking; none for a run on one person's VCF.
fn members(d: &Section<'_>) -> Result<Vec<Member>, Malformed> {
    let Some(f) = d.get("family")?.filter(|v| truthy(v)) else {
        return Ok(Vec::new());
    };
    let fp = format!("{PATH}.family");
    let p = format!("{fp}.members[]");
    let mut out = Vec::new();
    for m in list(get(f, "members", &fp)?, &format!("{fp}.members"))? {
        out.push(Member {
            id: py(need(m, "id", &p)?)?,
            status: py(need(m, "status", &p)?)?,
        });
    }
    Ok(out)
}

/// The sentence that says the ranking used the family: who was taken as
/// affected, who as unaffected, and who was left unknown.
fn family_line(d: &Section<'_>, members: &[Member]) -> Result<String, Malformed> {
    let proband = match d
        .get("family")?
        .map(|f| get(f, "proband", &format!("{PATH}.family")))
    {
        Some(r) => r?.map(py).transpose()?,
        None => None,
    };
    let of = |status: &str| {
        members
            .iter()
            .filter(|m| m.status == status)
            .map(|m| m.id.as_str())
            .collect::<Vec<_>>()
    };
    let mut parts = Vec::new();
    for (word, status) in [
        ("affected", "affected"),
        ("unaffected", "unaffected"),
        ("status not given", "unknown"),
    ] {
        let ids = of(status);
        if !ids.is_empty() {
            parts.push(format!("{word}: {}", ids.join(", ")));
        }
    }
    Ok(format!(
        "ranked on the family's joint call{}; {}; each genotype lists the members in this order: {}",
        proband.map_or(String::new(), |p| format!(", proband {p}")),
        parts.join("; "),
        members
            .iter()
            .map(|m| m.id.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    ))
}

/// A variant's genotype with each member named when the run was a family's
/// (`S1 0/0, SIB 0/1, DAD 0/1`); as Exomiser wrote it otherwise, or when
/// the number of genotypes is not the number of members.
fn named_genotype(genotype: &str, members: &[Member]) -> String {
    let each: Vec<&str> = genotype.split(':').collect();
    if members.len() < 2 || each.len() != members.len() {
        return genotype.to_owned();
    }
    each.iter()
        .zip(members)
        .map(|(g, m)| format!("{} {g}", m.id))
        .collect::<Vec<_>>()
        .join(", ")
}

/// The name both reports and the live page give Exomiser's class.
pub const ACMG_COLUMN: &str = "Exomiser automated ACMG-style class (includes your symptom match)";

/// Exomiser's class with the criteria it applied (`acmg_evidence`, as
/// `PM2,PP4`) in brackets, so a class raised by PP4 (the symptom terms) or
/// PP5 (ClinVar) shows it; the class alone when the summary has no
/// criteria (a table written before the column existed, or `.`).
pub fn class_with_criteria(class: String, v: &Value) -> String {
    let criteria = match v {
        Value::Object(m) => match m.get("acmg_evidence") {
            Some(Value::Str(c)) => c
                .split(',')
                .map(str::trim)
                .filter(|c| !c.is_empty() && *c != ".")
                .collect::<Vec<_>>(),
            _ => Vec::new(),
        },
        _ => Vec::new(),
    };
    if criteria.is_empty() {
        class
    } else {
        format!("{class} ({})", criteria.join(", "))
    }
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
        let members = members(&d)?;
        if !members.is_empty() {
            w.push(format!("  Family: {}", family_line(&d, &members)?));
        }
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
                    "       {} {} {} {} Exomiser ACMG-style class {}{disease}",
                    f("variant")?,
                    named_genotype(&f("genotype")?, &members),
                    f("consequence")?,
                    f("hgvs")?,
                    class_with_criteria(f("acmg")?, v)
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
        let members = members(&d)?;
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
                    format!("{variant} {}", named_genotype(&f("genotype")?, &members)),
                    format!("{} {}", f("consequence")?, f("hgvs")?),
                ));
                row.push(Cell::Text(class_with_criteria(f("acmg")?, v)));
                row.push(Cell::Text(f("disease")?));
                row.push(viewer_of(&variant));
                rows.push(row);
            }
        }
        card.body.push(Line::Stat(
            "Symptoms searched".to_owned(),
            Inline::Text(terms(&d)?),
        ));
        if !members.is_empty() {
            card.body.push(Line::Stat(
                "Family".to_owned(),
                Inline::Text(family_line(&d, &members)?),
            ));
        }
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
                    ACMG_COLUMN,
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
    use super::locus_span;

    #[test]
    fn the_locus_span_reads_every_position_on_the_first_chromosome() {
        assert_eq!(
            locus_span("chr10:123256215 T>G"),
            Some(("chr10".to_owned(), 123_256_215, 123_256_215))
        );
        assert_eq!(
            locus_span("chr1:50 A>G + chr1:90 C>T + chr2:5"),
            Some(("chr1".to_owned(), 50, 90))
        );
        assert_eq!(
            locus_span("DEL chr1:5-90"),
            Some(("chr1".to_owned(), 5, 90))
        );
        assert_eq!(locus_span("chr1-1-A-G"), None);
        assert_eq!(locus_span("no locus: here"), None);
    }
}
