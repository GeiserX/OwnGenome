//! Step 35 (Parascopy, short reads): SMN1 and SMN2 with the SMN1 marker,
//! the other loci of its catalog, and the depth counts it writes beside them
//! (HBA, CYP21A2, the dosage loci, the copy-number intervals).

use pycompat::json::Value;

use crate::model::{Cell, Layout, Line, Malformed, Section, Table, get, is_str, need, py, truthy};
use crate::notes::PARASCOPY_LOCI_NOTE;
use crate::sections::smn1::{SMN1_MARKER_CAVEAT, marker_state};
use crate::sections::{cn_intervals, cyp21a2::cyp21a2_line, dosage::dosage_lines, hba::hba_line};

const PATH: &str = "sections.parascopy.data";

/// `(d.get(key) or {})`.
fn dict_or_empty<'a>(d: &Section<'a>, key: &str, empty: &'a Value) -> Result<&'a Value, Malformed> {
    Ok(d.get(key)?.filter(|v| truthy(v)).unwrap_or(empty))
}

/// `d.get(key, ".")` as text.
fn dot(v: &Value, key: &str, path: &str) -> Result<String, Malformed> {
    get(v, key, path)?.map_or(Ok(".".to_owned()), py)
}

/// Words of an SMN1 marker message that an older step 35 wrote: they gave
/// this person a risk direction from reads that pool SMN1 and SMN2.
const LEGACY_SMN1_DIRECTION: [&str; 2] = [
    "this marker goes with a higher chance",
    "and no marker, the chance of 2+0 is lower",
];

/// The SMN1 marker's message. A summary written before the message stopped
/// reading a risk direction from the pooled reads is read again from its
/// stored counts, with today's wording.
fn marker_message(
    mk: &Value,
    smn1: &Value,
    d: &Section<'_>,
    path: &str,
) -> Result<String, Malformed> {
    let msg = dot(mk, "message", path)?;
    if !LEGACY_SMN1_DIRECTION.iter().any(|w| msg.contains(w)) {
        return Ok(msg);
    }
    let text = |v: Option<&Value>| -> Result<String, Malformed> {
        match v {
            None | Some(Value::Null) => Ok(String::new()),
            Some(v) => py(v),
        }
    };
    let field = |k: &str| get(mk, k, path).and_then(text);
    let rebuilt = og_summary::collect::group_c::smn1_marker_message(
        &field("status")?,
        &field("alt_reads")?,
        &field("depth")?,
        &field("copies")?,
        &text(d.get("agcn")?)?,
        &text(get(smn1, "text", &format!("{PATH}.smn1"))?)?,
    );
    Ok(rebuilt.unwrap_or_else(|| {
        "not assessed: an older step 35 wrote this reading with a risk direction that reads pooling SMN1 and SMN2 cannot give; run step 35 again.".to_owned()
    }))
}

/// Words of the SMN1 copy-number reading an older step 35 wrote for two or
/// more copies: a non-carrier result that copy number cannot give.
const LEGACY_SMN_READING: &str = "not a carrier by copy number";

/// The SMN1 copy-number reading. A summary written while the reading for two
/// or more copies said "not a carrier by copy number" is read again from its
/// SMN1 exon 7 count, with today's wording; with no such count, the old
/// words are not shown.
fn smn_reading(d: &Section<'_>, smn1: &Value) -> Result<String, Malformed> {
    let reading = d.get("reading")?.map_or(Ok(".".to_owned()), py)?;
    if !reading.contains(LEGACY_SMN_READING) {
        return Ok(reading);
    }
    Ok(match get(smn1, "cn", &format!("{PATH}.smn1"))? {
        Some(Value::Int(n)) if *n >= 2 => og_summary::collect::group_c::smn_reading(Some(*n)),
        _ => "not assessed: an older step 35 wrote this reading as a non-carrier result, which copy number cannot give, and the SMN1 count is not recorded with it; run step 35 again.".to_owned(),
    })
}

/// Step 35's lines, the same in both reports (the HTML card splits each at
/// its first `": "` into a label and a value).
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let empty = Value::Object(Default::default());
    let smn1 = dict_or_empty(d, "smn1", &empty)?;
    let smn2 = dict_or_empty(d, "smn2", &empty)?;
    let mut out = vec![format!(
        "SMN1 copies: {}",
        dot(smn1, "text", &format!("{PATH}.smn1"))?
    )];
    if let Some(mk) = d.get("smn1_marker")?.filter(|v| truthy(v)) {
        let path = format!("{PATH}.smn1_marker");
        let rsid = match get(mk, "rsid", &path)?.filter(|v| truthy(v)) {
            Some(v) => py(v)?,
            None => ".".to_owned(),
        };
        out.push(format!(
            "SMN1 g.27134T>G silent-carrier marker ({rsid}): {}",
            marker_state(mk)?
        ));
        out.push(format!(
            "SMN1 marker reading: {}",
            marker_message(mk, smn1, d, &path)?
        ));
        out.push(format!("SMN1 marker caveat: {SMN1_MARKER_CAVEAT}"));
    }
    out.push(format!(
        "SMN2 copies: {}",
        dot(smn2, "text", &format!("{PATH}.smn2"))?
    ));
    let f = |k: &str| d.get(k).and_then(|v| v.map_or(Ok(".".to_owned()), py));
    out.push(format!(
        "SMN1 and SMN2 together (agCN) at exon 7: {} (quality {}, filter {})",
        f("agcn")?,
        f("agcn_qual")?,
        f("agcn_filter")?
    ));
    out.push(format!("Reading: {}", smn_reading(d, smn1)?));
    if let Some(h) = d.get("hba")?.filter(|v| truthy(v)) {
        out.push(hba_line(h)?);
    }
    out.push(cyp21a2_line(d.get("cyp21a2")?)?);
    out.extend(dosage_lines(d.get("dosage")?)?);
    Ok(out)
}

/// The other loci of the catalog (`d.get("loci") or []`).
fn loci<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    match d.get("loci")?.filter(|v| truthy(v)) {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed(format!("{PATH}.loci is not a list"))),
    }
}

/// `genes` with a space after each comma.
fn genes(x: &Value) -> Result<String, Malformed> {
    Ok(py(need(x, "genes", &format!("{PATH}.loci[]"))?)?.replace(',', ", "))
}

/// One line per catalog locus other than SMN1, the same in both reports.
pub fn locus_lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let path = format!("{PATH}.loci[]");
    let mut out = Vec::new();
    for x in loci(d)? {
        let mut line = format!("{} (agCN): {}", genes(x)?, py(need(x, "text", &path)?)?);
        if is_str(get(x, "status", &path)?, "called")
            && let Some(r) = get(x, "reading", &path)?.filter(|r| !is_str(Some(r), "."))
        {
            line += &format!(". Reading: {}", py(r)?);
        }
        out.push(line);
    }
    Ok(out)
}

/// The text report's block, after its head.
pub fn text_lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut out = lines(d)?;
    out.extend(locus_lines(d)?);
    out.extend(cn_intervals::lines(d.get("cn_intervals")?)?);
    Ok(out)
}

/// The live page's lines: [`text_lines`] with the interval rows about the
/// person's own health in full, not the pointer to the Clinical chapter.
pub fn page_lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut out = lines(d)?;
    out.extend(locus_lines(d)?);
    out.extend(cn_intervals::page_lines(d.get("cn_intervals")?)?);
    Ok(out)
}

/// The HTML card's lines after its status: the step's lines as label and
/// value, the table of the other loci with its caveat, the intervals.
pub fn html_lines(d: &Section<'_>) -> Result<(Vec<Line>, Vec<&'static str>), Malformed> {
    let mut body = Vec::new();
    let mut caveats = Vec::new();
    for line in lines(d)? {
        let (label, value) = line.split_once(": ").unwrap_or((&line, ""));
        body.push(Line::Stat(
            label.to_owned(),
            crate::model::Inline::Text(value.to_owned()),
        ));
    }
    let loci = loci(d)?;
    if !loci.is_empty() {
        let path = format!("{PATH}.loci[]");
        let mut rows = Vec::new();
        for x in loci {
            let reading = if is_str(get(x, "status", &path)?, "called") {
                py(need(x, "reading", &path)?)?
            } else {
                ".".to_owned()
            };
            rows.push(vec![
                Cell::Text(genes(x)?),
                Cell::Text(py(need(x, "text", &path)?)?),
                Cell::Text(reading),
            ]);
        }
        body.push(Line::Table(Table {
            head: ["Genes", "Copies together (agCN)", "Reading"]
                .map(str::to_owned)
                .to_vec(),
            rows,
            layout: Layout::OneLine,
            ..Table::default()
        }));
        caveats.push(PARASCOPY_LOCI_NOTE);
    }
    body.extend(cn_intervals::html(d.get("cn_intervals")?)?);
    Ok((body, caveats))
}
