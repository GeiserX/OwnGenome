//! Step 50's mobile element insertions (MEGAnE): the calls per element,
//! then the status of the search near each known disease insertion.

use pycompat::json::Value;
use std::sync::LazyLock;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, State, Summary, Table, is_str,
    need, py, truthy,
};
use crate::notes::MEI_NOTE;
use crate::{html, text};

const PATH: &str = "sections.mei.data.sites[]";
pub const TAF1_CANDIDATE: &str = "nearby SVA candidate (insertion identity needs confirmation)";

/// The site screen identifies the element class and proximity, not the
/// sequence of the disease-associated TAF1 insertion.
pub fn taf1_candidate(site: &Value) -> bool {
    let Value::Object(site) = site else {
        return false;
    };
    let status = site.get("status");
    is_str(site.get("gene"), "TAF1")
        && is_str(site.get("element"), "SVA")
        && (is_str(status, "seen") || is_str(status, "nearby call (unconfirmed)"))
}

fn site_cell(site: &Value, key: &str) -> Result<String, Malformed> {
    if key == "status" && taf1_candidate(site) {
        Ok(TAF1_CANDIDATE.to_owned())
    } else {
        py(need(site, key, PATH)?)
    }
}

/// One copy at a recessive site. Many people with Fukuyama dystrophy have the insertion on one copy of FKTN and
/// another change on the other (GeneReviews NBK1206), so one copy alone does not rule the condition out.
pub const RECESSIVE_ONE_COPY: &str = "One copy: a carrier state if confirmed, unless the other copy of the gene also has a disease-causing change. This check does not look for one.";
/// Two copies at a recessive site.
pub const RECESSIVE_TWO_COPIES: &str = "Two copies: the insertion may be on both copies of the gene. Confirm in a clinical laboratory.";
/// MEGAnE's CN 1.5 at a recessive site.
pub const RECESSIVE_UNCLEAR: &str = "Copy number unclear: one copy would be a carrier state, two copies would put it on both copies of the gene. Confirm in a clinical laboratory.";
/// One copy at an X-linked site. MEGAnE gives every chrX call of a male sample one copy, also when it estimated
/// the sex itself (scripts/output_genotyped_vcf.py), so a man's TAF1 call gets this reading.
pub const X_LINKED_ONE_COPY: &str = "One copy, if confirmed: in a woman, a carrier state (a few carriers have symptoms); in a man, it is on his only X chromosome and can cause the condition.";

/// What the dosage of the call in a catalog window means for the site's
/// inheritance, so a one-copy call at a recessive or X-linked site is not
/// read as the condition itself. None for a dominant site, and for a site
/// with no passing call (a filtered-out call is not a finding).
pub fn reading(site: &Value) -> Option<&'static str> {
    let Value::Object(site) = site else {
        return None;
    };
    let text = |k: &str| match site.get(k) {
        Some(Value::Str(s)) => s.as_str(),
        _ => "",
    };
    if !matches!(text("status"), "seen" | "nearby call (unconfirmed)") {
        return None;
    }
    // The dosage `og mei report` writes inside the call cell.
    let call = text("call");
    let (one, two, unclear) = (
        call.contains(" 1 copy "),
        call.contains(" 2 copies "),
        call.contains(" copy number unclear (1 or 2) "),
    );
    let inheritance = text("inheritance").to_ascii_lowercase();
    match inheritance.as_str() {
        "autosomal recessive" if one => Some(RECESSIVE_ONE_COPY),
        "autosomal recessive" if two => Some(RECESSIVE_TWO_COPIES),
        "autosomal recessive" if unclear => Some(RECESSIVE_UNCLEAR),
        "x-linked" if one => Some(X_LINKED_ONE_COPY),
        _ => None,
    }
}

/// The catalog caveat with the same status wording as the site table.
pub fn note() -> &'static str {
    static NOTE: LazyLock<String> =
        LazyLock::new(|| MEI_NOTE.replace("Not callable:", "Not assessed:"));
    &NOTE
}

fn sites<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    match d.get("sites")? {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed("sections.mei.data.sites is not a list".into())),
    }
}

/// `"2 (Alu 1, SVA 1)"`: the calls and their count per element.
fn counts(d: &Section<'_>) -> Result<String, Malformed> {
    let by = match d.get("by_element")?.filter(|v| truthy(v)) {
        None => String::new(),
        Some(Value::Object(o)) => o
            .iter()
            .map(|(k, v)| py(v).map(|v| format!("{k} {v}")))
            .collect::<Result<Vec<_>, _>>()?
            .join(", "),
        Some(_) => {
            return Err(Malformed(
                "sections.mei.data.by_element is not an object".into(),
            ));
        }
    };
    let by = if by.is_empty() { "none".to_owned() } else { by };
    Ok(format!(
        "{} ({by})",
        d.get("calls")?.map_or(Ok("0".to_owned()), py)?
    ))
}

/// Step 50's lines, the same in both reports: the calls per element, then
/// each catalog row, then the caveat.
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![format!("Insertions called: {}", counts(d)?)];
    for x in sites(d)? {
        let f = |k: &str| site_cell(x, k);
        let call = need(x, "call", PATH)?;
        let call = if is_str(Some(call), ".") {
            String::new()
        } else {
            format!(", {}", py(call)?)
        };
        let reading = reading(x).map_or(String::new(), |r| format!(". {r}"));
        out.push(format!(
            "{} {} ({}; {}): {} (depth {}{call}){reading}",
            f("gene")?,
            f("element")?,
            f("condition")?,
            f("inheritance")?,
            f("status")?,
            f("mean_depth")?
        ));
    }
    out.push(note().to_owned());
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "mei", Some("Mobile Element Insertions (step 50)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        w.extend(
            lines(&s.section("mei"))?
                .into_iter()
                .map(|l| format!("  {l}")),
        );
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the step ran or was meant to.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("mei");
    if d.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut card = Card {
        title: "Mobile Element Insertions".to_owned(),
        full: true,
        caveats: vec![note()],
        ..Card::default()
    };
    if d.state.ran() || d.state == State::Other {
        // A Reading column only when a row has one.
        let read = sites(&d)?.iter().any(|x| reading(x).is_some());
        let mut rows = Vec::new();
        for x in sites(&d)? {
            let mut row = Vec::new();
            for k in [
                "gene",
                "element",
                "condition",
                "inheritance",
                "status",
                "mean_depth",
                "call",
            ] {
                row.push(Cell::Text(site_cell(x, k)?));
            }
            if read {
                row.push(Cell::Text(reading(x).unwrap_or_default().to_owned()));
            }
            rows.push(row);
        }
        let mut head = [
            "Gene",
            "Element",
            "Condition",
            "Inheritance",
            "Status",
            "Depth",
            "Call",
        ]
        .map(str::to_owned)
        .to_vec();
        if read {
            head.push("Reading".to_owned());
        }
        card.body = vec![
            Line::Stat("Insertions called".to_owned(), Inline::Text(counts(&d)?)),
            Line::Table(Table {
                head,
                rows,
                viewer: false,
                layout: Layout::OneLine,
            }),
        ];
    }
    Ok(HtmlPart {
        cards: vec![html::card(&d, card)?],
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn taf1_site_renders_raw_and_normalized_calls_as_candidates() {
        for status in ["seen", "nearby call (unconfirmed)"] {
            let site = pycompat::json::loads(&format!(
                r#"{{"gene":"TAF1","element":"SVA","status":"{status}"}}"#
            ))
            .unwrap();
            assert_eq!(site_cell(&site, "status").unwrap(), TAF1_CANDIDATE);
        }

        let filtered = pycompat::json::loads(
            r#"{"gene":"TAF1","element":"SVA","status":"call filtered out"}"#,
        )
        .unwrap();
        assert_eq!(site_cell(&filtered, "status").unwrap(), "call filtered out");
    }

    /// Red first: a one-copy call at a recessive or X-linked site said
    /// nothing about what one copy means.
    #[test]
    fn red_first_the_dosage_is_read_for_the_inheritance() {
        let site = |inheritance: &str, call: &str| {
            pycompat::json::loads(&format!(
                r#"{{"gene":"G","element":"SVA","inheritance":"{inheritance}","status":"nearby call (unconfirmed)","call":"{call}"}}"#
            ))
            .unwrap()
        };
        let one = "chr9:105639660–. SVA_F 1 copy PASS";
        let two = "chr9:105639660–. SVA_F 2 copies PASS";
        let unclear = "chr9:105639660–. SVA_F copy number unclear (1 or 2) PASS";
        for (inheritance, call, want) in [
            ("autosomal recessive", one, Some(RECESSIVE_ONE_COPY)),
            ("autosomal recessive", two, Some(RECESSIVE_TWO_COPIES)),
            ("autosomal recessive", unclear, Some(RECESSIVE_UNCLEAR)),
            ("X-linked", one, Some(X_LINKED_ONE_COPY)),
            ("X-linked", two, None),
            ("autosomal dominant", one, None),
            ("autosomal recessive", ".", None),
        ] {
            assert_eq!(
                reading(&site(inheritance, call)),
                want,
                "{inheritance} {call}"
            );
        }
        let filtered = pycompat::json::loads(
            r#"{"inheritance":"autosomal recessive","status":"call filtered out (LC)","call":"chr9:1–. SVA_F 1 copy LC"}"#,
        )
        .unwrap();
        assert_eq!(reading(&filtered), None);
    }
}
