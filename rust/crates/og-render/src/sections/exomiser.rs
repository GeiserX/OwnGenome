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

/// The caveat of a run on genotyping-array calls, whose variants each carry
/// a `call_evidence` label. The live page says the same.
pub const ARRAY_NOTE: &str = "These variants come from a genotyping array (a consumer chip), not from \
    sequencing reads. Exomiser has no read evidence to check them against, and a rare variant \
    called on a chip is often a false positive: confirm any variant here with clinical testing \
    before acting on it.";

/// A variant's array label (`call_evidence`), when it has one.
fn call_evidence(v: &Value, path: &str) -> Result<Option<String>, Malformed> {
    get(v, "call_evidence", path)?
        .filter(|e| truthy(e))
        .map(py)
        .transpose()
}

/// What a recessive rank on two or more heterozygous variants says: Exomiser
/// counts any two as compound heterozygous and reads no phase (`og exomiser
/// report` writes the same words).
pub const PHASE_NOT_READ: &str = "Two heterozygous variants: they explain a recessive condition only if they are on different copies of the gene (in trans). Exomiser reads no phase from the reads; both parents' genotypes or long reads can show it.";

/// The card's caveat when a rank in its table is marked "phase not read".
const PHASE_CAVEAT: &str = "\"Phase not read\" marks a recessive rank on two heterozygous variants: they explain a recessive condition only if they are on different copies of the gene (in trans). Exomiser reads no phase from the reads; both parents' genotypes or long reads can show it.";

/// Whether a gene's rank is a recessive mode (AR, XR) resting on two or more
/// variants that `sample` carries heterozygous. In a family's run the genotype
/// is the one at the sample's place among `members`, which stand in the order
/// of the genotypes. When that place is not known, any heterozygous genotype
/// of the variant counts: a warning too many is better than one missing.
fn unphased_pair(
    g: &Value,
    gp: &str,
    vp: &str,
    members: &[Member],
    sample: &str,
) -> Result<bool, Malformed> {
    let moi = py(need(g, "moi", gp)?)?;
    if moi != "AR" && moi != "XR" {
        return Ok(false);
    }
    let place = members.iter().position(|m| m.id == sample);
    let mut het = 0;
    for v in list(Some(need(g, "variants", gp)?), vp)? {
        let gt = py(need(v, "genotype", vp)?)?;
        let each: Vec<&str> = gt.split(':').collect();
        let own = match place {
            Some(i) if each.len() == members.len() => &each[i..=i],
            _ => &each[..],
        };
        if own
            .iter()
            .any(|x| matches!(x.replace('|', "/").as_str(), "0/1" | "1/0"))
        {
            het += 1;
        }
    }
    Ok(het >= 2)
}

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
/// criteria (a table written before the column existed, or `.`). A variant
/// with no class (`.`) reads as `not given`.
pub fn class_with_criteria(class: String, v: &Value) -> String {
    let class = if class == "." {
        "not given".to_owned()
    } else {
        class
    };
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
        let mut array = false;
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
            let unphased = unphased_pair(g, &gp, &vp, &members, &sample)?;
            for v in list(Some(need(g, "variants", &gp)?), &vp)? {
                let f = |k: &str| need(v, k, &vp).and_then(py);
                let disease = need(v, "disease", &vp)?;
                let disease = if is_str(Some(disease), ".") {
                    String::new()
                } else {
                    format!("; {}", py(disease)?)
                };
                let held = match call_evidence(v, &vp)? {
                    Some(e) => {
                        array = true;
                        format!(" ({e})")
                    }
                    None => String::new(),
                };
                w.push(format!(
                    "       {} {}{held} {} {} Exomiser ACMG-style class {}{disease}",
                    f("variant")?,
                    named_genotype(&f("genotype")?, &members),
                    f("consequence")?,
                    f("hgvs")?,
                    class_with_criteria(f("acmg")?, v)
                ));
            }
            if unphased {
                w.push(format!("       {PHASE_NOT_READ}"));
            }
        }
        if array {
            w.push(format!("  {ARRAY_NOTE}"));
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
        let mut array = false;
        let mut any_unphased = false;
        for g in genes(&d)? {
            let unphased = unphased_pair(g, &gp, &vp, &members, &sample)?;
            any_unphased |= unphased;
            for (i, v) in list(Some(need(g, "variants", &gp)?), &vp)?
                .iter()
                .enumerate()
            {
                let f = |k: &str| need(v, k, &vp).and_then(py);
                let mut row = if i == 0 {
                    let mut r = ["rank", "gene", "moi", "exomiser_score", "phenotype_score"]
                        .iter()
                        .map(|k| need(g, k, &gp).and_then(py).map(Cell::Text))
                        .collect::<Result<Vec<_>, _>>()?;
                    if unphased {
                        r[2] =
                            Cell::Text(format!("{} (phase not read)", py(need(g, "moi", &gp)?)?));
                    }
                    r
                } else {
                    vec![Cell::Text(String::new()); 5]
                };
                let variant = f("variant")?;
                let mut sub = format!("{} {}", f("consequence")?, f("hgvs")?);
                if let Some(e) = call_evidence(v, &vp)? {
                    array = true;
                    sub += &format!("; {e}");
                }
                row.push(Cell::Sub(
                    format!("{variant} {}", named_genotype(&f("genotype")?, &members)),
                    sub,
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
            if any_unphased {
                card.caveats.push(PHASE_CAVEAT);
            }
        }
        if array {
            card.caveats.push(ARRAY_NOTE);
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
    use super::{PHASE_NOT_READ, html, locus_span, text};
    use crate::model::Summary;

    /// A recessive rank is marked only when the person of the report carries
    /// two of its variants heterozygous. The genotypes list the family's
    /// members in the order of the section's own list.
    #[test]
    fn only_the_persons_own_genotypes_make_a_pair_unphased() {
        let marked = |sample: &str, members: &[&str], gts: [&str; 2]| {
            let ids: Vec<String> = members
                .iter()
                .map(|m| format!(r#"{{"id":"{m}","status":"unknown"}}"#))
                .collect();
            let family = if members.is_empty() {
                String::new()
            } else {
                format!(
                    r#""family":{{"proband":"{}","members":[{}]}},"#,
                    members[0],
                    ids.join(",")
                )
            };
            let v = |gt: &str| {
                format!(
                    r#"{{"variant":"chr1:5 A>G","genotype":"{gt}","consequence":"missense","hgvs":"c.1A>G","acmg":"VUS","disease":"."}}"#
                )
            };
            let summary = Summary::parse(&format!(
                r#"{{"sample":"{sample}","sections":{{"exomiser":{{"state":"ok","data":{{{family}"terms":[],"genes":[
                  {{"rank":1,"gene":"G","moi":"AR","exomiser_score":"0.9","phenotype_score":"0.8","variants":[{},{}]}}]}}}}}}}}"#,
                v(gts[0]),
                v(gts[1])
            ))
            .unwrap();
            let words = text(&summary).unwrap().join("\n").contains(PHASE_NOT_READ);
            let page = format!("{:?}", html(&summary).unwrap());
            assert_eq!(words, page.contains("(phase not read)"), "{page}");
            assert_eq!(words, page.contains("marks a recessive rank"), "{page}");
            words
        };
        let trio = ["child", "dad", "mum"];
        // The parents carry one each, or both: the child's own calls decide.
        assert!(marked("child", &trio, ["0/1:0/1:0/0", "0|1:0/0:0/1"]));
        assert!(!marked("child", &trio, ["1/1:0/1:0/1", "0/0:0/1:0/1"]));
        assert!(!marked("child", &trio, ["0/1:0/1:0/0", "0/0:0/1:0/0"]));
        // The same calls read for another member of the list.
        assert!(marked("dad", &trio, ["1/1:0/1:0/1", "0/0:0/1:0/1"]));
        assert!(!marked("mum", &trio, ["0/1:0/1:0/0", "0/1:0/1:0/1"]));
        // One person's run.
        assert!(marked("child", &[], ["0/1", "1|0"]));
        assert!(!marked("child", &[], ["0/1", "1/1"]));
        // Which genotype is the person's is not known: any heterozygous one counts,
        // because a warning too many is better than one missing.
        assert!(marked("else", &trio, ["0/1:0/0:0/0", "0/0:0/0:0/1"]));
        assert!(marked("child", &trio[..2], ["0/1:0/0:0/0", "0/0:0|1:0/0"]));
        assert!(!marked("else", &trio, ["0/1:0/0:0/0", "1/1:0/0:0/0"]));
    }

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
