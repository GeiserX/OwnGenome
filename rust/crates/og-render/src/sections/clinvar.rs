//! Step 06's ClinVar screen: the count of P/LP hits with the call floor and
//! the gnomAD frequency, the hits best-reviewed first (up to 50, then any
//! hit at a known lab-construct site), the cDNA read check and the cDNA
//! scan ([`super::cdna`]) and the known deep intronic sites
//! ([`super::deep_intronic`]). The conflicting records some labs call P/LP
//! (`conflicting`) get a review list of their own, apart from every count.
//!
//! It also holds the Viewer cell of a findings table, which the clinical
//! sections share. [`D`], a dict of summary.json read with Python's rules,
//! lives in [`crate::model`]; this module re-exports it and
//! [`list_or_empty`] for the callers that name them here.

use pycompat::fmt::{general, ljust, percent};
use pycompat::json::Value;

use crate::model::{
    Card, Cell, Colour, HtmlPart, Inline, Layout, Line, Malformed, Section, Summary, Table, py,
    truthy,
};
use crate::notes::{CLINVAR_FREQ_NOTE, CLINVAR_SCOPE_NOTE, DEEP_INTRONIC_NOTE};
use crate::sections::{cdna, cdna_scan, deep_intronic};
use crate::{html, text};

pub use crate::model::{D, list_or_empty};

/// The hits the report lists, and the anchor of their table (the charts
/// link a listed hit there).
pub const HITS_SHOWN: usize = 50;
pub const HITS_ANCHOR: &str = "clinvar-hits";

/// `f"{v:<width}"`: a string, a number or a bool padded to `width`.
pub fn lj(v: &D<'_>, width: usize) -> Result<String, Malformed> {
    let t = match v.v {
        Value::Str(s) => s.clone(),
        Value::Bool(b) => u8::from(*b).to_string(),
        Value::Int(_) | Value::Float(_) => v.text()?,
        _ => return Err(Malformed(format!("{} cannot be padded", v.path))),
    };
    Ok(ljust(&t, width))
}

// --- the Viewer column ----------------------------------------------------------------

fn name_char(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_' || c == b'.'
}

/// Every `name:start` or `name:start-end` in `text`, left to right, as the
/// Python's `([A-Za-z0-9_.]+):([0-9]+)(?:-([0-9]+))?(?![0-9])` finds them.
pub fn loci_in(text: &str) -> Vec<(&str, &str, Option<&str>)> {
    let b = text.as_bytes();
    let digits = |from: usize| {
        let mut j = from;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        j
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !name_char(b[i]) {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && name_char(b[j]) {
            j += 1;
        }
        // Every start inside the run ends the name where the run ends.
        if j < b.len() && b[j] == b':' && j + 1 < b.len() && b[j + 1].is_ascii_digit() {
            let k = digits(j + 1);
            let mut end = None;
            let mut next = k;
            if k + 1 < b.len() && b[k] == b'-' && b[k + 1].is_ascii_digit() {
                let m = digits(k + 1);
                end = Some(&text[k + 1..m]);
                next = m;
            }
            out.push((&text[i..j], &text[j + 1..k], end));
            i = next;
        } else {
            i = j.max(i + 1);
        }
    }
    out
}

/// The Viewer cell of a row whose locus is written in its text: the span of
/// every position on the first locus's chromosome.
pub fn viewer_of(text: &str) -> Result<Cell, Malformed> {
    let found = loci_in(text);
    let Some((chrom, _, _)) = found.first().copied() else {
        return Ok(Cell::Viewer(None));
    };
    let pos: Vec<i128> = found
        .iter()
        .filter(|(c, _, _)| *c == chrom)
        .flat_map(|(_, a, b)| [Some(*a), *b])
        .flatten()
        .map(|x| x.parse::<i128>().unwrap_or(i128::MAX))
        .collect();
    let lo = pos.iter().min().copied().unwrap_or_default();
    let hi = pos.iter().max().copied().unwrap_or_default();
    Cell::viewer(
        &Value::Str(chrom.to_owned()),
        &Value::Int(lo),
        Some(&Value::Int(hi)),
    )
}

/// `str(text or "")` for [`viewer_of`].
pub fn locus_text(v: &D<'_>) -> Result<String, Malformed> {
    if v.truthy() {
        v.text()
    } else {
        Ok(String::new())
    }
}

// --- the hits -------------------------------------------------------------------------

/// A hit's combined-allele and nearby-call notes (step 06), `""` when it has
/// neither. Joins both once so joined and part hits keep a third nearby call
/// without embedding it inside `combined_allele`.
pub fn combined_cell(h: &D<'_>) -> Result<String, Malformed> {
    let field = |k| -> Result<String, Malformed> {
        match h.get(k)? {
            None => Ok(String::new()),
            Some(n) if n.is(".") || n.is("") => Ok(String::new()),
            Some(n) => n.text(),
        }
    };
    let combined = field("combined_allele")?;
    let neighbour = field("neighbour")?;
    Ok(match (combined.is_empty(), neighbour.is_empty()) {
        (true, true) => String::new(),
        (false, true) => combined,
        (true, false) => neighbour,
        (false, false) if combined.contains(&neighbour) => combined,
        (false, false) => format!("{combined}; {neighbour}"),
    })
}

/// The line under a hit list cut at [`HITS_SHOWN`]: how many hits it left
/// out and where they all are.
pub fn hits_past_cap(total: usize) -> String {
    format!(
        "... and {} more in clinvar/<sample>_clinvar_hits.tsv",
        total.saturating_sub(HITS_SHOWN)
    )
}

/// A hit's allele note (the CFTR 5T caveat), `""` when it has none.
pub fn allele_note(h: &D<'_>) -> Result<String, Malformed> {
    match h.opt("allele_note")? {
        Some(n) => n.text(),
        None => Ok(String::new()),
    }
}

/// A hit's gnomAD allele frequency, `""` for a summary written before the
/// field.
pub fn af_text(h: &D<'_>) -> Result<String, Malformed> {
    let Some(af) = h.get("af")? else {
        return Ok(String::new());
    };
    if af.is_none() {
        return Ok("gnomAD AF unknown".to_owned());
    }
    let mut t = format!("gnomAD AF {}", general(af.num()?, 3));
    if h.flag("common")? {
        t += "; common: unlikely to be a high-penetrance finding";
    }
    // The highest continental group AF, beside the pooled one: a pooled AF
    // can hide an allele common in one group (Manrai 2016). It is shown, not
    // judged: a raw group AF is no filtering AF, and some P/LP alleles are
    // common in one group.
    if let (Some(g), Some(pop)) = (h.opt("group_af")?, h.opt("group_af_pop")?) {
        let g = g.num()?;
        t += &format!("; highest group AF {} ({})", general(g, 3), pop.text()?);
        if g > og_summary::collect::clinvar::COMMON_AF && !h.flag("common")? {
            t += &format!(
                "; above 1% in {}: ClinVar's classification may need a second look with a clinician",
                pop.text()?
            );
        }
    }
    Ok(t)
}

/// The low-confidence mark of a ClinVar or CPSR row, `""` for a confident
/// one. A failed genotype filter or reads that do not fit the genotype
/// (`call_doubt`) come first: GQ and DP can both be over the floor then.
pub fn call_text(h: &D<'_>) -> Result<String, Malformed> {
    if let Some(reason) = h.opt("call_evidence")? {
        return reason.text();
    }
    if !h.flag("low_confidence")? {
        return Ok(String::new());
    }
    let mut vals = Vec::new();
    for (k, key) in [("GQ", "gq"), ("DP", "dp")] {
        if let Some(v) = h.get(key)?.filter(|v| !v.is_none()) {
            vals.push(format!("{k} {}", v.text()?));
        }
    }
    let mut why = vec![vals.join(", ")];
    if let Some(doubt) = h.opt("call_doubt")? {
        why.insert(0, doubt.text()?);
    }
    why.retain(|part| !part.is_empty());
    Ok(format!(
        "low-confidence call ({}): check the reads",
        why.join("; ")
    ))
}

pub const CONFIRMATION_COUNT_LABEL: &str =
    "Calls needing confirmation, omitted from the confident count";

pub const DOUBT_COUNT_LABEL: &str = "Calls with a failed genotype filter or reads that do not fit \
    the genotype, omitted from the confident count";

/// The hits left out of the confident count, each under one reason.
pub struct CallCounts {
    /// Held for confirmation (`call_evidence`).
    pub held: usize,
    /// A failed genotype filter, or reads that do not fit the genotype
    /// (`call_doubt`), whatever the GQ and the DP are.
    pub doubted: usize,
    /// Below the call floor: the saved count when no hit has one of the
    /// other reasons, as in an older summary; `None` for no such hit.
    pub below: Option<Value>,
}

/// Counts the hits left out of the confident count by their reason.
pub fn call_quality_counts(d: &D<'_>) -> Result<CallCounts, Malformed> {
    let mut counts = CallCounts {
        held: 0,
        doubted: 0,
        below: None,
    };
    let Some(total) = d.get("low_confidence")? else {
        return Ok(counts);
    };
    let mut below = 0;
    for hit in list_or_empty(d, "hits")? {
        if hit.flag("call_evidence")? {
            counts.held += 1;
        } else if hit.flag("low_confidence")? {
            if hit.flag("call_doubt")? {
                counts.doubted += 1;
            } else {
                below += 1;
            }
        }
    }
    counts.below = if counts.held == 0 && counts.doubted == 0 {
        Some(total.v.clone())
    } else {
        (below > 0).then_some(Value::Int(below))
    };
    Ok(counts)
}

fn floor_lines(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let CallCounts {
        held,
        doubted,
        below,
    } = call_quality_counts(d)?;
    let mut out = Vec::new();
    if held > 0 {
        out.push(format!(
            "Calls needing confirmation, listed separately: {held}"
        ));
    }
    if doubted > 0 {
        out.push(format!("{DOUBT_COUNT_LABEL}: {doubted}"));
    }
    if let Some(below) = below {
        let (gq, dp) = floor(d)?;
        let count = D::new(&below, "low_confidence").text()?;
        out.push(format!(
            "Low-confidence calls (GQ below {gq} or DP below {dp}), listed but not counted above: {count}"
        ));
    }
    Ok(out)
}

/// The call floor's GQ and DP, `None` when the summary has none.
fn floor(d: &D<'_>) -> Result<(String, String), Malformed> {
    match d.opt("call_floor")? {
        Some(f) => Ok((f.s_or_none("GQ")?, f.s_or_none("DP")?)),
        None => Ok(("None".to_owned(), "None".to_owned())),
    }
}

/// Where the hits' gnomAD frequencies came from, or why there are none.
pub fn freq_line(d: &D<'_>) -> Result<Option<String>, Malformed> {
    let Some(fr) = d.opt("frequency")? else {
        return Ok(None);
    };
    if let Some(note) = fr.opt("note")? {
        return Ok(Some(format!(
            "gnomAD AF: unknown for every hit ({})",
            note.text()?
        )));
    }
    let mut common = 0;
    if let Some(hits) = d.get("hits")? {
        for h in hits.items()? {
            if h.flag("common")? {
                common += 1;
            }
        }
    }
    Ok(Some(format!(
        "gnomAD AF from {}: {common} hit(s) above {}",
        fr.s("source")?,
        percent(fr.at("common_af")?.num()?, 0)
    )))
}

// --- the conflicting records: a review list, never counted ----------------------------

/// The title of the conflicting records' list in both reports.
pub const CONFLICTING_TITLE: &str =
    "Conflicting classifications with a P/LP submission: review, not counted";

/// What the list is, under it in both reports.
pub const CONFLICTING_NOTE: &str = "ClinVar calls these records conflicting: at least one \
    submission classed the variant pathogenic or likely pathogenic, and another did not. The counts \
    are ClinVar submissions, not labs: one lab can submit more than once, for example for different \
    conditions, and the ClinVar record names each submitter and its condition. ClinVar gives such a \
    record 1 star when the submissions gave assertion criteria, 0 when they did not or when the \
    review status is missing or unrecognized, and 3 when \
    expert panels reviewed it. A practice guideline has 4 stars. Panels can assess different conditions. Read each \
    submission and its condition in ClinVar. Seek clinical confirmation before acting on these records. They are not in \
    the P/LP count, the secondary findings, the carrier list or the couple screen. A clinician or \
    genetic counsellor reviews each one (docs/06-clinvar-screen.md). The list puts calls not flagged \
    low-confidence first, then records with a larger share of P/LP submissions, then more of them; this \
    order only decides which rows come before the row limit and is not a clinical ranking.";

/// The list's size, or the note that it was not checked.
pub fn conflicting_count(c: &D<'_>) -> Result<String, Malformed> {
    if c.flag("checked")? {
        return c.s("count");
    }
    match c.opt("note")? {
        Some(n) => n.text(),
        None => Ok("not checked".to_owned()),
    }
}

/// Which of the named genes the variant does not change, and why.
fn gene_note(h: &D<'_>) -> Result<String, Malformed> {
    match h.opt("gene_note")? {
        Some(note) => note.text(),
        None => Ok(String::new()),
    }
}

/// The gene column: every gene ClinVar names, then [`gene_note`].
fn gene_cell(h: &D<'_>) -> Result<Cell, Malformed> {
    let (gene, note) = (h.at("gene")?.string()?.to_owned(), gene_note(h)?);
    Ok(Cell::Text(if note.is_empty() {
        gene
    } else {
        format!("{gene} ({note})")
    }))
}

/// `1 star`, `2 stars`.
fn stars_text(h: &D<'_>) -> Result<String, Malformed> {
    let n = h.s_or("stars", "0")?;
    Ok(format!("{n} star{}", if n == "1" { "" } else { "s" }))
}

/// What a conflicting record's review status says about its conflict: the
/// submissions gave no criteria, or the record has expert or guideline review.
fn conflict_kind(h: &D<'_>) -> Result<Option<&'static str>, Malformed> {
    Ok(match h.s_or("stars", "")?.parse::<u8>() {
        Ok(0) => {
            let status = h.s_or("review_status", "")?;
            if status.eq_ignore_ascii_case("no assertion criteria provided")
                || status.eq_ignore_ascii_case("no_assertion_criteria_provided")
            {
                Some("submissions without assertion criteria disagree")
            } else {
                None
            }
        }
        Ok(4) => Some("practice guideline: read each submission and its condition in ClinVar"),
        Ok(n) if n >= 3 => {
            Some("expert-panel review: read each submission and its condition in ClinVar")
        }
        _ => None,
    })
}

/// One record as a line: gene, variant, genotype, the submissions' split,
/// stars (with what they say about the conflict) and condition.
pub fn conflicting_line(h: &D<'_>) -> Result<String, Malformed> {
    let mut out = format!(
        "{} {}:{} {}>{} {}: {}; {}",
        h.s("gene")?,
        h.s("chrom")?,
        h.s("pos")?,
        h.s("ref")?,
        h.s("alt")?,
        h.s("genotype")?,
        h.s("submissions")?,
        stars_text(h)?
    );
    if let Some(k) = conflict_kind(h)? {
        out += &format!(" ({k})");
    }
    if let Some(c) = h.opt("clinvar_condition")? {
        out += &format!("; {}", c.text()?);
    }
    let combined = combined_cell(h)?;
    if !combined.is_empty() {
        out += &format!("; {combined}");
    }
    let call = call_text(h)?;
    if !call.is_empty() {
        out += &format!("; {call}");
    }
    Ok(out)
}

/// The text report's lines, when step 06 wrote the list.
fn conflicting_text(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let Some(c) = d.get("conflicting")? else {
        return Ok(Vec::new());
    };
    let mut w = vec![format!("  {CONFLICTING_TITLE}: {}", conflicting_count(&c)?)];
    let hits = c.at("hits")?.items()?;
    for h in hits.iter().take(HITS_SHOWN) {
        w.push(format!("    {}", conflicting_line(h)?));
    }
    if hits.len() > HITS_SHOWN {
        w.push(format!(
            "    ... and {} more in clinvar/<sample>_clinvar_conflicting.tsv",
            hits.len() - HITS_SHOWN
        ));
    }
    w.push(format!("  {CONFLICTING_NOTE}"));
    Ok(w)
}

/// The HTML card of the list.
fn conflicting_card(c: &D<'_>) -> Result<Card, Malformed> {
    let hits = c.at("hits")?.items()?;
    let checked = c.flag("checked")?;
    let mut body = vec![Line::Stat(
        "Records to review".to_owned(),
        Inline::Badge(
            conflicting_count(c)?,
            if checked && hits.is_empty() {
                Colour::Gray
            } else {
                Colour::Yellow
            },
        ),
    )];
    let mut rows = Vec::new();
    for h in hits.iter().take(HITS_SHOWN) {
        let st =
            |k: &str| -> Result<Cell, Malformed> { Ok(Cell::Text(h.at(k)?.string()?.to_owned())) };
        rows.push(vec![
            st("chrom")?,
            Cell::Text(h.s("pos")?),
            st("ref")?,
            st("alt")?,
            Cell::Text(match combined_cell(h)? {
                c if c.is_empty() => h.at("genotype")?.string()?.to_owned(),
                c => format!("{} ({c})", h.at("genotype")?.string()?),
            }),
            st("gene")?,
            st("submissions")?,
            Cell::Text(match conflict_kind(h)? {
                Some(k) => format!("{}; {k}", h.at("review_status")?.string()?),
                None => h.at("review_status")?.string()?.to_owned(),
            }),
            Cell::Text(h.s_or("stars", "0")?),
            Cell::Text(match h.opt("clinvar_condition")? {
                Some(x) => x.text()?,
                None => String::new(),
            }),
            Cell::Text(call_text(h)?),
            Cell::viewer(h.at("chrom")?.v, h.at("pos")?.v, None)?,
        ]);
    }
    if !rows.is_empty() {
        body.push(Line::Table(Table {
            head: [
                "Chr",
                "Position",
                "Ref",
                "Alt",
                "Genotype",
                "Gene",
                "ClinVar submissions by class",
                "Review status",
                "Stars",
                "Condition",
                "Call quality",
            ]
            .map(str::to_owned)
            .to_vec(),
            rows,
            viewer: true,
            layout: Layout::Indented,
        }));
        if hits.len() > HITS_SHOWN {
            body.push(Line::Note(format!(
                "{} more in clinvar/<sample>_clinvar_conflicting.tsv",
                hits.len() - HITS_SHOWN
            )));
        }
        body.push(Line::ViewerNote);
    }
    // An unchecked list has no size: its badge says why, and the title
    // never reads "(0 of 0)".
    let title = if checked {
        format!(
            "{CONFLICTING_TITLE} ({} of {})",
            hits.len().min(HITS_SHOWN),
            hits.len()
        )
    } else {
        CONFLICTING_TITLE.to_owned()
    };
    Ok(Card {
        title,
        full: true,
        caveats: vec![CONFLICTING_NOTE],
        body,
        ..Card::default()
    })
}

// --- the text report ------------------------------------------------------------------

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "clinvar", Some("ClinVar Pathogenic Screen"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = D::of(&s.section("clinvar"));
    w.push(format!(
        "  Pathogenic/Likely Pathogenic hits: {}",
        d.s("count")?
    ));
    w.extend(floor_lines(&d)?.into_iter().map(|line| format!("  {line}")));
    w.push(format!("  ClinVar file date: {}", clinvar_release(s)?));
    if let Some(note) = cdna::table_note(&d)? {
        w.push(format!("  {note}"));
    }
    let hits = d.at("hits")?;
    if hits.truthy() {
        let hits = hits.items()?;
        let by = d.at("by_stars")?;
        let mut parts = Vec::new();
        for k in ["4", "3", "2", "1", "0"] {
            let plural = if k == "1" { "" } else { "s" };
            parts.push(format!("{k} star{plural} {}", by.s(k)?));
        }
        w.push(format!("  By review status: {}", parts.join(", ")));
        if d.has("cdna_flagged") {
            w.push(format!(
                "  cDNA read check (alt reads clipped at exon edges): {} flagged",
                d.s("cdna_flagged")?
            ));
        }
        if let Some(freq) = freq_line(&d)? {
            w.push(format!("  {freq}"));
        }
        w.push(String::new());
        w.push(
            "  Hits (best-reviewed first, up to 50): gene, position, genotype, significance [review status] stars"
                .to_owned(),
        );
        for h in hits.iter().take(HITS_SHOWN) {
            let note = combined_cell(h)?;
            let mut line = format!(
                "    {} {}:{} {}>{}  {}  {} [{}] {}*",
                lj(&h.at("gene")?, 10)?,
                h.s("chrom")?,
                h.s("pos")?,
                h.s("ref")?,
                h.s("alt")?,
                h.s("genotype")?,
                h.s("significance")?,
                h.s("review_status")?,
                h.s("stars")?
            );
            if !note.is_empty() {
                line += &format!("  ({note})");
            }
            line += &super::acmg_sf::origin_note(h)?;
            w.push(line);
            let af = af_text(h)?;
            if !af.is_empty() {
                w.push(format!("               frequency: {af}"));
            }
            let call = call_text(h)?;
            if !call.is_empty() {
                w.push(format!("               call: {call}"));
            }
            let genes = gene_note(h)?;
            if !genes.is_empty() {
                w.push(format!("               gene: {genes}"));
            }
            if h.has("cdna") {
                w.push(format!("               reads: {}", cdna::cdna_text(h)?));
            }
            let allele = allele_note(h)?;
            if !allele.is_empty() {
                w.push(format!("               note: {allele}"));
            }
        }
        if hits.len() > HITS_SHOWN {
            w.push(format!("    {}", hits_past_cap(hits.len())));
        }
        let extra = cdna::construct_past_cap(&hits, HITS_SHOWN)?;
        if !extra.is_empty() {
            w.push("  Hits at a known lab-construct site past the first 50:".to_owned());
            for h in &extra {
                w.push(format!("    {}", cdna::construct_past_cap_text(h)?));
            }
        }
        for line in cdna::construct_lines(hits.iter().map(|h| h.v)) {
            w.push(format!("  {line}"));
        }
    }
    w.extend(conflicting_text(&d)?);
    w.extend(cdna_scan::text_lines(&s.section("clinvar"))?);
    if d.has("deep_intronic") {
        w.push("  Known deep intronic sites (always reported): gene, variant, call".to_owned());
        for x in d.at("deep_intronic")?.items()? {
            w.push(format!(
                "    {} {} {}:{} {}>{}  {}",
                lj(&x.at("gene")?, 10)?,
                x.s("hgvs")?,
                x.s("chrom")?,
                x.s("pos")?,
                x.s("ref")?,
                x.s("alt")?,
                deep_intronic::call(&x)?
            ));
        }
        w.push(format!("  {DEEP_INTRONIC_NOTE}"));
    }
    w.push(format!("  {CLINVAR_FREQ_NOTE}"));
    w.push(format!("  {CLINVAR_SCOPE_NOTE}"));
    w.push(String::new());
    Ok(w)
}

/// `s['databases'][key] or 'unknown'`.
pub fn database(s: &Summary, key: &str) -> Result<String, Malformed> {
    let v = crate::model::need(s.need("databases")?, key, "summary.databases")?;
    if truthy(v) {
        py(v)
    } else {
        Ok("unknown".to_owned())
    }
}

fn clinvar_release(s: &Summary) -> Result<String, Malformed> {
    database(s, "clinvar_release")
}

// --- the HTML report ------------------------------------------------------------------

fn badge(n: &D<'_>, on: Colour) -> Result<Inline, Malformed> {
    let colour = if n.truthy() { on } else { Colour::Gray };
    Ok(Inline::Badge(n.text()?, colour))
}

/// The screen's card: the counts, never green (no hit is not an
/// all-clear).
fn screen_card(s: &Summary, d: &D<'_>) -> Result<Card, Malformed> {
    let count = d.get("count")?;
    let n = count.clone().map_or(Ok("0".to_owned()), |x| x.text())?;
    let n_on = count.as_ref().is_some_and(D::truthy);
    let mut stars = Vec::new();
    let by = d.get("by_stars")?;
    for k in ["4", "3", "2", "1", "0"] {
        stars.push(match &by {
            Some(by) => by.s_or(k, "0")?,
            None => "0".to_owned(),
        });
    }
    let mut body = vec![
        Line::Stat(
            "ClinVar matches".to_owned(),
            Inline::Badge(n, if n_on { Colour::Yellow } else { Colour::Gray }),
        ),
        Line::Stat(
            "By stars (4/3/2/1/0)".to_owned(),
            Inline::Text(stars.join(" / ")),
        ),
        Line::Stat(
            "ClinVar file date".to_owned(),
            Inline::Text(clinvar_release(s)?),
        ),
    ];
    if d.has("cdna_flagged") {
        body.insert(
            2,
            Line::Stat(
                "Flagged by the cDNA read check".to_owned(),
                badge(&d.at("cdna_flagged")?, Colour::Red)?,
            ),
        );
    }
    if let Some(note) = cdna::table_note(d)? {
        body.insert(3, Line::Note(note));
    }
    if let Some(sites) = d.opt("construct_sites")? {
        body.insert(
            2,
            Line::Stat(
                "Hits at a known lab-construct site (check the reads)".to_owned(),
                Inline::Badge(sites.text()?, Colour::Yellow),
            ),
        );
        let hits = list_or_empty(d, "hits")?;
        let lines = cdna::construct_lines(hits.iter().map(|h| h.v));
        body.splice(3..3, lines.into_iter().map(Line::Note));
    }
    if let Some(stat) = cdna_scan::stat(&s.section("clinvar"))? {
        body.insert(2, stat);
    }
    let CallCounts {
        held,
        doubted,
        below,
    } = call_quality_counts(d)?;
    if let Some(below) = below {
        let (gq, dp) = floor(d)?;
        body.insert(
            1,
            Line::Stat(
                format!("Low-confidence calls (GQ below {gq} or DP below {dp}), not counted"),
                badge(&D::new(&below, "low_confidence"), Colour::Yellow)?,
            ),
        );
    }
    if doubted > 0 {
        body.insert(
            1,
            Line::Stat(
                DOUBT_COUNT_LABEL.to_owned(),
                Inline::Badge(doubted.to_string(), Colour::Yellow),
            ),
        );
    }
    if held > 0 {
        body.insert(
            1,
            Line::Stat(
                CONFIRMATION_COUNT_LABEL.to_owned(),
                Inline::Badge(held.to_string(), Colour::Yellow),
            ),
        );
    }
    if let Some(freq) = freq_line(d)? {
        body.push(Line::Note(freq));
    }
    Ok(Card {
        title: "ClinVar Screening".to_owned(),
        caveats: vec![CLINVAR_FREQ_NOTE, CLINVAR_SCOPE_NOTE],
        body,
        ..Card::default()
    })
}

/// The table of the first 50 hits, with the columns the summary carries.
fn hits_card(d: &D<'_>) -> Result<Card, Malformed> {
    let reads = d.has("cdna_flagged");
    let freq = d.has("frequency");
    let call = d.has("low_confidence");
    let hits = d.at("hits")?.items()?;
    let nh = hits.len();
    let mut head: Vec<String> = [
        "Chr",
        "Position",
        "Ref",
        "Alt",
        "Genotype",
        "Gene",
        "Significance",
        "Review status",
        "Stars",
        "Combined allele",
    ]
    .map(str::to_owned)
    .to_vec();
    if freq {
        head.push("gnomAD frequency".to_owned());
    }
    if call {
        head.push("Call quality".to_owned());
    }
    if reads {
        head.push("cDNA read check".to_owned());
    }
    let mut rows = Vec::new();
    for h in hits.iter().take(HITS_SHOWN) {
        let st =
            |k: &str| -> Result<Cell, Malformed> { Ok(Cell::Text(h.at(k)?.string()?.to_owned())) };
        let mut row = vec![
            st("chrom")?,
            Cell::Text(h.s("pos")?),
            st("ref")?,
            st("alt")?,
            st("genotype")?,
            gene_cell(h)?,
            Cell::Text(format!(
                "{}{}",
                h.at("significance")?.string()?,
                super::acmg_sf::origin_note(h)?
            )),
            st("review_status")?,
            Cell::Text(h.s("stars")?),
            Cell::Text(combined_cell(h)?),
        ];
        if freq {
            row.push(Cell::Text(af_text(h)?));
        }
        if call {
            row.push(Cell::Text(call_text(h)?));
        }
        if reads {
            row.push(Cell::Text(cdna::cdna_text(h)?));
        }
        row.push(Cell::viewer(h.at("chrom")?.v, h.at("pos")?.v, None)?);
        rows.push(row);
    }
    let mut body = vec![
        Line::Raw(format!("    <a id=\"{HITS_ANCHOR}\"></a>")),
        Line::Table(Table {
            head,
            rows,
            viewer: true,
            layout: Layout::Indented,
        }),
    ];
    for h in hits.iter().take(HITS_SHOWN) {
        let note = allele_note(h)?;
        if !note.is_empty() {
            body.push(Line::Note(format!(
                "{} {}:{}: {note}",
                h.s("gene")?,
                h.s("chrom")?,
                h.s("pos")?
            )));
        }
    }
    for h in cdna::construct_past_cap(&hits, HITS_SHOWN)? {
        body.push(Line::Note(format!(
            "Hit at a known lab-construct site past the first 50: {}",
            cdna::construct_past_cap_text(&h)?
        )));
    }
    if nh > 0 {
        body.push(Line::ViewerNote);
    }
    Ok(Card {
        title: format!(
            "ClinVar Hits (best-reviewed first, {} of {nh})",
            nh.min(HITS_SHOWN)
        ),
        full: true,
        body,
        ..Card::default()
    })
}

/// The known deep intronic sites and the cDNA scan's loci.
fn sites_card(sec: &Section<'_>, d: &D<'_>) -> Result<Card, Malformed> {
    let mut body = Vec::new();
    let mut caveats = Vec::new();
    if d.has("deep_intronic") {
        body.extend(deep_intronic::table(&d.at("deep_intronic")?)?);
        caveats.push(DEEP_INTRONIC_NOTE);
    }
    let (scan, caveat) = cdna_scan::html_lines(sec)?;
    body.extend(scan);
    caveats.extend(caveat);
    Ok(Card {
        title: "Known Deep Intronic Sites and the cDNA Scan".to_owned(),
        full: true,
        caveats,
        body,
        ..Card::default()
    })
}

/// The HTML report's cards: the screen always, the hits table when there
/// are hits, the conflicting records to review when step 06 listed them,
/// and the deep intronic sites and the cDNA scan when step 06 wrote them.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("clinvar");
    let d = D::of(&sec);
    let mut cards = vec![html::card(&sec, screen_card(s, &d)?)?];
    if sec.state.ran() && d.opt("hits")?.is_some() {
        cards.push(html::card(&sec, hits_card(&d)?)?);
    }
    if sec.state.ran()
        && let Some(c) = d.get("conflicting")?
    {
        cards.push(html::card(&sec, conflicting_card(&c)?)?);
    }
    if sec.state.ran() && (d.has("deep_intronic") || d.opt("cdna_scan")?.is_some()) {
        cards.push(html::card(&sec, sites_card(&sec, &d)?)?);
    }
    Ok(HtmlPart {
        cards,
        files: Vec::new(),
    })
}

#[test]
fn standalone_clinvar_reports_origin_in_text_and_html_even_for_older_summaries() {
    let summary = Summary::parse(
        r#"{"databases":{"clinvar_release":"2026-09-28"},"sections":{
      "clinvar":{"state":"ok","data":{"count":2,"by_stars":{"4":0,"3":0,"2":2,"1":0,"0":0},
        "hits":[{"gene":"TP53","chrom":"chr17","pos":7670000,"ref":"C","alt":"T","genotype":"het",
                 "significance":"Pathogenic","review_status":"reviewed","stars":2},
                {"gene":"TP53BP1","chrom":"chr15","pos":200,"ref":"C","alt":"T","genotype":"het",
                 "significance":"Pathogenic","review_status":"reviewed","stars":2}]}}}}"#,
    )
    .unwrap();
    let notice = "allele fraction unavailable, origin unresolved";
    let lines = text(&summary).unwrap().join("\n");
    assert_eq!(lines.matches(notice).count(), 1, "{lines}");
    let card = hits_card(&D::of(&summary.section("clinvar"))).unwrap();
    let Line::Table(table) = &card.body[1] else {
        panic!()
    };
    let has_note = |row: &Vec<Cell>| {
        row.iter()
            .any(|cell| matches!(cell,Cell::Text(s) if s.contains(notice)))
    };
    assert!(has_note(&table.rows[0]));
    assert!(!has_note(&table.rows[1]));
}
