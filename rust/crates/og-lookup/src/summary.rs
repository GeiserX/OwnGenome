//! What the reports (`summary.json`) say about a gene or an rsID. The
//! search index (`og report index`, `og_render::index`) is built with this
//! same names rule ([`names_of`], [`flat`], [`is_rsid`]), so a lookup and
//! the search find the same mentions.

use crate::Error;
use og_summary::collect::no_result;
use og_summary::secondary_findings::{GENE_KEYS, filtered, shown_data};
use pycompat::json::{JsonError, Value};
use pycompat::text;
use pycompat::value::{py_str, truthy};
use std::borrow::Cow;
use std::collections::BTreeSet;

/// The warning before the APOE lines, in the reports and in a lookup.
pub const APOE_WARNING: &str = "APOE and Alzheimer's disease: a risk factor, not a diagnosis. Many \
    people choose not to learn their APOE result; docs/42-traits.md explains it.";

/// A loaded `summary.json`, or why it could not be read.
pub type Summary = Result<Value, Error>;

/// Reads `path` as Python's `json.load(open(path))` does (UTF-8, strict),
/// without the family results that step 38 holds of a sample in its folder.
pub fn load(path: &str) -> Summary {
    let bytes = std::fs::read(path).map_err(|e| Error::io(&e, path))?;
    let text =
        String::from_utf8(bytes).map_err(|_| Error::value(format!("{path}: not UTF-8 text")))?;
    let mut summary = pycompat::json::loads(&text).map_err(|e| match e {
        JsonError::Decode(msg, at) => Error::value(decode_error(&text, msg, at)),
        other => Error::value(other.to_string()),
    })?;
    og_summary::repeat_holds::hold_saved(&mut summary);
    og_summary::collect::family_hold::hold_file(path.as_ref(), &mut summary);
    Ok(summary)
}

/// A JSONDecodeError as Python words it: `MSG: line L column C (char N)`,
/// counted in characters.
fn decode_error(doc: &str, msg: &str, byte: usize) -> String {
    let before = &doc[..doc.floor_char_boundary(byte)];
    let pos = before.chars().count();
    let line = before.matches('\n').count() + 1;
    let col = match before.rfind('\n') {
        Some(nl) => before[nl + 1..].chars().count() + 1,
        None => pos + 1,
    };
    format!("{msg}: line {line} column {col} (char {pos})")
}

/// `^rs\d+$` in any case, `$` also before a final `\n` (Python's `re`).
pub fn is_rsid(s: &str) -> bool {
    let s = s.strip_suffix('\n').unwrap_or(s);
    let mut cs = s.chars();
    matches!((cs.next(), cs.next()), (Some('r' | 'R'), Some('s' | 'S')))
        && s.chars().count() > 2
        && s.chars().skip(2).all(text::is_decimal)
}

/// The genes (upper-cased) and rsIDs (lower-cased) a dict names itself: a
/// gene key's string is split on `, ; & / ( )` and spaces and keeps the
/// words with an upper-case letter ("VDBP (GC)" gives VDBP and GC, "SMN
/// exon 7-8 deletion" gives SMN); a list gives its strings, a dict its keys.
pub fn names_of(obj: &Value) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut genes = BTreeSet::new();
    let mut rsids = BTreeSet::new();
    let Value::Object(o) = obj else {
        return (genes, rsids);
    };
    for k in GENE_KEYS {
        let names: Vec<&str> = match o.get(k) {
            Some(Value::Str(v)) => v
                .split([',', ';', '&', '/', ' ', '(', ')'])
                .filter(|n| *n != text::lower(n))
                .collect(),
            Some(Value::Array(a)) => a
                .iter()
                .filter_map(|x| match x {
                    Value::Str(s) => Some(s.as_str()),
                    _ => None,
                })
                .collect(),
            Some(Value::Object(d)) => d.keys().map(String::as_str).collect(),
            _ => continue,
        };
        genes.extend(
            names
                .into_iter()
                .filter(|n| !n.is_empty() && *n != ".")
                .map(text::upper),
        );
    }
    for k in ["rsid", "rsids"] {
        let vals: Vec<&Value> = match o.get(k) {
            Some(v @ Value::Str(_)) => vec![v],
            Some(Value::Array(a)) => a.iter().collect(),
            _ => Vec::new(),
        };
        for v in vals {
            if let Value::Str(s) = v
                && is_rsid(s)
            {
                rsids.insert(text::lower(s));
            }
        }
    }
    (genes, rsids)
}

/// The APOE line of step 42 (its `rsid` is `rs429358+rs7412`): the pair
/// that both sites make together.
fn apoe_pair(obj: &Value) -> Option<Vec<&str>> {
    let Value::Object(o) = obj else {
        return None;
    };
    match (o.get("gene"), o.get("rsid")) {
        (Some(Value::Str(g)), Some(Value::Str(r))) if g == "APOE" && r.contains('+') => {
            Some(r.split('+').collect())
        }
        _ => None,
    }
}

/// The limit of the APOE genotype line's odds ratios. Summaries saved before
/// 2026-11-21 hold the older built-in note, which names the studies but not
/// this limit, so the reports and the live results add it to a note that
/// lacks it.
pub const ODDS_RATIO_LIMIT: &str =
    "These odds ratios come from case-control studies: they are not a lifetime risk.";

/// A row's text field, "" when it has none.
pub fn text_field<'a>(r: &'a Value, key: &str) -> &'a str {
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
    let saved = text_field(r, "note");
    let odds = |text: &str| text.to_lowercase().contains("odds");
    if text_field(r, "rsid").contains('+')
        && (odds(text_field(r, "reading")) || odds(saved))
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

/// The row with the note [`shown_note`] gives.
pub fn with_shown_note(r: &Value) -> Cow<'_, Value> {
    match (r, shown_note(r)) {
        (Value::Object(o), Some(note)) if note != text_field(r, "note") => {
            let mut o = o.clone();
            o.insert("note".to_owned(), Value::Str(note));
            Cow::Owned(Value::Object(o))
        }
        _ => Cow::Borrowed(r),
    }
}

/// The note on called variants near a ClinVar hit.
const NEIGHBOUR: &str = "neighbour";

/// The row without its [`NEIGHBOUR`] note, which has a line of its own.
fn without_neighbour(r: &Value) -> Cow<'_, Value> {
    match r {
        Value::Object(o) if o.contains_key(NEIGHBOUR) => {
            let mut o = o.clone();
            o.shift_remove(NEIGHBOUR);
            Cow::Owned(Value::Object(o))
        }
        _ => Cow::Borrowed(r),
    }
}

/// Every dict in `obj` that names one of `genes` or `rsids`: the first dict
/// on each branch that names it, not the dicts inside it. An APOE site also
/// brings the APOE line, which its own row tells the reader to read.
fn walk<'a>(obj: &'a Value, genes: &BTreeSet<String>, rsids: &[String], out: &mut Vec<&'a Value>) {
    match obj {
        Value::Object(o) => {
            let (g, r) = names_of(obj);
            let pair =
                || apoe_pair(obj).is_some_and(|p| rsids.iter().any(|x| p.contains(&x.as_str())));
            if !g.is_disjoint(genes) || rsids.iter().any(|x| r.contains(x)) || pair() {
                out.push(obj);
                return;
            }
            for v in o.values() {
                walk(v, genes, rsids, out);
            }
        }
        Value::Array(a) => {
            for v in a {
                walk(v, genes, rsids, out);
            }
        }
        _ => {}
    }
}

/// A scalar Python's `isinstance(v, (str, int, float))` takes (bool is an int).
fn scalar(v: &Value) -> bool {
    matches!(
        v,
        Value::Str(_) | Value::Int(_) | Value::Float(_) | Value::Bool(_)
    )
}

/// `str(v)` of a scalar.
fn s(v: &Value) -> String {
    py_str(v).unwrap_or_default()
}

/// The keys that lead an entry, so the cut at `limit` never removes them:
/// the short flag that a call may not be what it looks like, then the
/// locus, then the longer flag texts (why the call is unverified, step 06's
/// cDNA read check). The locus comes before the long texts, so a hit never
/// loses its position and alleles to them.
const LEAD_KEYS: [&str; 7] = [
    "low_confidence",
    "chrom",
    "pos",
    "ref",
    "alt",
    "call_evidence",
    "cdna",
];

/// One entry as `key=value` pairs, cut at `limit` characters: the
/// `LEAD_KEYS` first, then the rest in order. A nested object of scalars
/// is written without its null and empty members. The genotype of a
/// low-quality call (`status` low_gq) is not shown, as in the reports.
pub fn flat(d: &Value, limit: usize) -> String {
    let Value::Object(o) = d else {
        return String::new();
    };
    let flags = LEAD_KEYS.iter().filter_map(|k| o.get_key_value(*k));
    let rest = o.iter().filter(|(k, _)| !LEAD_KEYS.contains(&k.as_str()));
    let low_gq = matches!(o.get("status"), Some(Value::Str(x)) if x == "low_gq");
    let mut parts = Vec::new();
    for (k, v) in flags.chain(rest) {
        match v {
            Value::Str(x) if low_gq && k == "genotype" && !x.is_empty() => {
                parts.push("genotype=not shown (low-quality call)".to_owned());
            }
            Value::Str(x) if x.is_empty() => {}
            v if scalar(v) => parts.push(format!("{k}={}", s(v))),
            Value::Array(a) if !a.is_empty() && a.iter().all(scalar) => {
                parts.push(format!(
                    "{k}={}",
                    a.iter().map(s).collect::<Vec<_>>().join(",")
                ));
            }
            Value::Object(m) if m.values().all(|b| scalar(b) || matches!(b, Value::Null)) => {
                let items: Vec<String> = m
                    .iter()
                    .filter(|(_, b)| scalar(b) && !matches!(b, Value::Str(x) if x.is_empty()))
                    .map(|(a, b)| format!("{a}: {}", s(b)))
                    .collect();
                if !items.is_empty() {
                    parts.push(format!("{k}={}", items.join("; ")));
                }
            }
            _ => {}
        }
    }
    let all = parts.join(", ");
    if all.chars().count() <= limit {
        all
    } else {
        let mut cut: String = all.chars().take(limit - 3).collect();
        cut.push_str("...");
        cut
    }
}

/// Step 06's cDNA/transgene read check of an entry, in words, when it
/// flagged the variant (its alt reads are clipped at exon edges, the mark
/// of spliced cDNA or a vector, not of a germline variant) or did not check
/// it. The ACMG and carrier rows hold the check's word in `cdna_check`.
fn cdna_line(h: &Value) -> Option<String> {
    let Value::Object(o) = h else {
        return None;
    };
    let is = |v: Option<&Value>, word: &str| matches!(v, Some(Value::Str(x)) if x == word);
    let unchecked = |note: Option<&Value>| {
        let mut line = "cDNA/transgene read check: not checked".to_owned();
        if let Some(Value::Str(note)) = note.filter(|v| truthy(v)) {
            line += &format!(" - {note}");
        }
        Some(line)
    };
    if is(o.get("cdna_check"), "not_checked") {
        return unchecked(o.get("cdna_note"));
    }
    let Some(Value::Object(c)) = o.get("cdna") else {
        return None;
    };
    let construct = match c.get("construct").filter(|v| truthy(v)) {
        Some(Value::Str(construct)) => Some(construct.as_str()),
        _ => None,
    };
    let caveats = og_caveat::clinvar_hit_active_caveats(
        &og_caveat::ClinvarHit::from_summary_row(h),
        &og_caveat::Context::default(),
    );
    let mut line = if is(c.get("check"), "not_checked") {
        unchecked(c.get("note"))?
    } else if is(c.get("check"), "flagged") {
        let mut line = "cDNA/transgene read check: flagged".to_owned();
        if let Some(Value::Str(note)) = c.get("note").filter(|v| truthy(v)) {
            line += &format!(" - {note}");
        }
        line
    } else if caveats.is_empty() {
        return None;
    } else {
        String::new()
    };
    match construct {
        Some(site) if line.is_empty() => line = format!("known lab-construct site ({site})"),
        Some(site) => line += &format!(" (construct: {site})"),
        None if line.is_empty() => line = "known lab-construct site".to_owned(),
        None => {}
    }
    for caveat in caveats.iter() {
        line += &format!(" - {}", caveat.text);
    }
    Some(line)
}

/// The sample's inferred sex from `summary.json` (`sex_check` or `sample_qc`),
/// when a passing or stale section records `"male"` or `"female"`. An
/// `"unknown"` step 16 assessed on a whole genome (45,X, 47,XXY) ends the
/// search: step 33's word does not replace it. One it did not assess, or an
/// older summary without `assessed`, leaves the word to step 33.
pub fn inferred_sex(summary: Option<&Summary>) -> Option<&'static str> {
    let Ok(Value::Object(top)) = summary? else {
        return None;
    };
    let Some(Value::Object(sections)) = top.get("sections") else {
        return None;
    };
    for key in ["sex_check", "sample_qc"] {
        let Some(Value::Object(sec)) = sections.get(key) else {
            continue;
        };
        let ok_or_stale = matches!(
            sec.get("state"),
            Some(Value::Str(x)) if x == "ok" || x == "stale"
        );
        if !ok_or_stale {
            continue;
        }
        let Some(Value::Object(data)) = sec.get("data") else {
            continue;
        };
        if let Some(Value::Str(sex)) = data.get("inferred_sex") {
            if sex.eq_ignore_ascii_case("male") {
                return Some("male");
            }
            if sex.eq_ignore_ascii_case("female") {
                return Some("female");
            }
            if sex.eq_ignore_ascii_case("unknown")
                && matches!(data.get("assessed"), Some(Value::Bool(true)))
            {
                return None;
            }
        }
    }
    None
}

/// The sections that classify variants: a list of the sections not read
/// names them first, in this order.
const CLASSIFY: [&str; 5] = ["clinvar", "acmg_sf", "carrier", "cpsr", "clinical"];

/// The "in the reports" lines for `genes` and `rsids`.
pub fn lines(
    summary: Option<&Summary>,
    genes: &BTreeSet<String>,
    rsids: &[String],
) -> Result<Vec<String>, Error> {
    let Some(summary) = summary else {
        return Ok(vec![
            "  no summary.json for this sample: run scripts/generate-report.sh <sample> (on Nextflow output, \
             GENOME_DIR=<outdir>) to add what the reports say"
                .to_owned(),
        ]);
    };
    let summary = summary.as_ref().map_err(Clone::clone)?;
    let want: BTreeSet<String> = genes
        .iter()
        .filter(|g| !g.is_empty())
        .map(|g| text::upper(g))
        .collect();
    let mut out = Vec::new();
    let not_dict = || Error::other("summary.json: a section is not an object");
    let Value::Object(top) = summary else {
        return Err(not_dict());
    };
    let sections: Vec<(&String, &Value)> = match top.get("sections") {
        Some(v) if !truthy(v) => Vec::new(),
        None => Vec::new(),
        Some(Value::Object(m)) => m.iter().collect(),
        Some(_) => return Err(not_dict()),
    };
    // The sections with no result to read: every answer names them, so "not
    // looked at" never reads as "nothing found", also when another section
    // mentions the gene. A state says nothing about a result.
    let mut unread = Vec::new();
    let mut notes = Vec::new();
    for (key, sec) in sections {
        let Value::Object(sec_o) = sec else {
            return Err(not_dict());
        };
        let title = match sec_o.get("title") {
            Some(v) if truthy(v) => s(v),
            _ => key.clone(),
        };
        let step = sec_o.get("step").map_or_else(|| "None".to_owned(), s);
        let state = sec_o.get("state");
        let stale = matches!(state, Some(Value::Str(x)) if x == "stale");
        let rank = CLASSIFY
            .iter()
            .position(|k| k == key)
            .unwrap_or(CLASSIFY.len());
        if !(stale || matches!(state, Some(Value::Str(x)) if x == "ok")) {
            let state = state
                .filter(|v| truthy(v))
                .map_or_else(|| "no state".to_owned(), s);
            unread.push((rank, format!("{title} (step {step}, {state})")));
            continue;
        }
        let data = sec_o
            .get("data")
            .filter(|v| truthy(v))
            .map(|d| shown_data(filtered(summary), key, d));
        let data = data.as_deref();
        // Its rows may be from an earlier run: said with a match and without.
        if key == "annotsv"
            && let Some(Value::Object(d)) = data
            && let Some(Value::Str(note)) = d.get("table_note")
        {
            notes.push(format!("  {title} (step {step}): {note}"));
        }
        let mut hits = Vec::new();
        if let Some(d) = data {
            walk(d, &want, rsids, &mut hits);
        }
        if hits.is_empty() {
            // It ran, and its data say it has no result: not read either.
            if let Some(why) = data.and_then(|d| no_result(key, d)) {
                unread.push((rank, format!("{title} (step {step}, {why})")));
            }
            continue;
        }
        let stale = if stale {
            " (stale: from an earlier run)".to_owned()
        } else if sec_o.get("older_files").is_some_and(truthy) {
            format!(" ({})", sec_o.get("note").map_or_else(String::new, s))
        } else {
            String::new()
        };
        out.push(format!("  {title} (step {step}){stale}:"));
        // Without a read-check table the ClinVar hits say nothing of it. An
        // older summary gives no reason either, as in the reports' table_note.
        if key == "clinvar"
            && let Some(Value::Object(d)) = data
            && !d.contains_key("cdna_flagged")
        {
            let why = match d.get("cdna_unread") {
                Some(Value::Str(why)) => why.as_str(),
                _ => "no read-check table",
            };
            out.push(format!(
                "    cDNA/transgene read check: no hit was checked - {why}"
            ));
        }
        for h in hits.iter().take(20) {
            if let Some(check) = cdna_line(h) {
                out.push(format!("    - {check}"));
                out.push(format!("      {}", flat(&without_neighbour(h), 300)));
            } else {
                // The APOE line whole: its limits stand after its numbers.
                let limit = if apoe_pair(h).is_some() {
                    usize::MAX
                } else {
                    300
                };
                let row = with_shown_note(h);
                out.push(format!("    - {}", flat(&without_neighbour(&row), limit)));
            }
            // Whole, on its own line: a cut would take the sentence that says
            // what the nearby calls mean.
            let near = text_field(h, NEIGHBOUR);
            if !near.is_empty() {
                out.push(format!("      {NEIGHBOUR}={near}"));
            }
        }
        if hits.len() > 20 {
            let source = match sec_o.get("source") {
                Some(v) if truthy(v) => s(v),
                _ => "the section".to_owned(),
            };
            out.push(format!(
                "    - ... and {} more in {source}",
                hits.len() - 20
            ));
        }
    }
    unread.sort_by_key(|(rank, _)| *rank);
    let unread: Vec<String> = unread.into_iter().map(|(_, text)| text).collect();
    let not_read = format!("not read: {}", unread.join(", "));
    if out.is_empty() {
        let mut names: BTreeSet<String> = want;
        names.extend(rsids.iter().cloned());
        let what = names.into_iter().collect::<Vec<_>>().join(", ");
        if what.is_empty() {
            // With no gene and no rsID there is no name to look for: the
            // reports index sites by rsID or gene, never by position alone,
            // so finding nothing would not mean that no report covers the site.
            out.push(
                "  no report section is indexed by this position alone; ask by rsID or gene to find what the \
                 reports say"
                    .to_owned(),
            );
        } else if unread.is_empty() {
            out.push(format!("  none of the reports mentions {what}"));
        } else {
            out.push(format!(
                "  none of the reports mentions {what} in the sections that ran; {not_read}"
            ));
            out.append(&mut notes);
            return Ok(out);
        }
    }
    out.append(&mut notes);
    if !unread.is_empty() {
        out.push(format!("  {not_read}"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(t: &str) -> Value {
        pycompat::json::loads(t).unwrap()
    }

    /// Step 33's sex stands in for step 16's only when step 16 read none: not
    /// when its whole genome fits neither sex (45,X, 47,XXY, chrX 1.5).
    #[test]
    fn an_assessed_unknown_sex_is_not_replaced_by_step_33() {
        let sex = |data: &str| {
            inferred_sex(Some(&Ok(v(&format!(
                r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{{data}}}}},
                    "sample_qc":{{"state":"ok","data":{{"inferred_sex":"male"}}}}}}}}"#
            )))))
        };
        assert_eq!(sex(r#""inferred_sex":"unknown","assessed":true"#), None);
        assert_eq!(
            sex(r#""inferred_sex":"unknown","assessed":false"#),
            Some("male")
        );
        assert_eq!(sex(r#""inferred_sex":"unknown""#), Some("male"));
        assert_eq!(
            sex(r#""inferred_sex":"male","assessed":true"#),
            Some("male")
        );
        assert_eq!(
            sex(r#""inferred_sex":"female","assessed":true"#),
            Some("female")
        );
    }

    /// A lookup reads summary.json itself: a repeat whose count is known to
    /// be wrong loses the grade an older version saved.
    #[test]
    fn a_saved_repeat_grade_at_a_held_locus_is_not_read() {
        let p = std::env::temp_dir().join(format!("og-lookup-held-{}.json", std::process::id()));
        std::fs::write(
            &p,
            r#"{"sections": {"expansions": {"data": {"stranger": true, "loci": [
                {"locus": "COMP", "repeat_count": "6/6", "status": "full_mutation", "pathologic_min": "6"},
                {"locus": "HTT", "repeat_count": "47", "status": "full_mutation", "pathologic_min": "36"}]}}}}"#,
        )
        .unwrap();
        let read = load(p.to_str().unwrap()).unwrap();
        std::fs::remove_file(&p).unwrap();
        let text = pycompat::json::dumps(&read, &pycompat::json::Dump::default()).unwrap();
        assert_eq!(text.matches("full_mutation").count(), 1, "{text}");
        assert!(!text.contains("6/6"), "{text}");
        assert!(text.contains("neither shown nor graded."), "{text}");
    }

    #[test]
    fn names_read_like_python() {
        let (g, r) = names_of(&v(
            r#"{"gene": "VDBP (GC)", "genes": ["a", "."], "locus": {"HTT": 1}, "rsids": ["RS12", "x", 3], "rsid": "rs5\n"}"#,
        ));
        assert_eq!(
            g.into_iter().collect::<Vec<_>>(),
            ["A", "GC", "HTT", "VDBP"]
        );
        assert_eq!(r.into_iter().collect::<Vec<_>>(), ["rs12", "rs5\n"]);
        let (g, _) = names_of(&v(r#"{"gene": "SMN exon 7-8 deletion"}"#));
        assert_eq!(g.into_iter().collect::<Vec<_>>(), ["SMN"]);
    }

    #[test]
    fn a_decode_error_reads_as_python_words_it() {
        assert_eq!(
            decode_error("{\n  \"é\": x", "Expecting value", 9),
            "Expecting value: line 2 column 7 (char 8)"
        );
    }

    #[test]
    fn flat_writes_python_str() {
        let d = v(
            r#"{"a": "", "b": true, "c": 1.0, "d": [1, "x", false], "e": {"k": null}, "f": {"k": 2}, "g": [], "h": null}"#,
        );
        assert_eq!(flat(&d, 300), "b=True, c=1.0, d=1,x,False, f=k: 2");
        assert_eq!(flat(&v(r#"{"a": "ééééé"}"#), 6), "a=é...");
    }

    /// A summary whose ClinVar section has one hit in GENEA with `cdna`.
    fn clinvar_hit(cdna: &str, extra: &str) -> Summary {
        Ok(v(&format!(
            r#"{{"sections": {{"clinvar": {{"title": "ClinVar", "state": "ok", "step": "06",
            "data": {{"cdna_flagged": 0, "hits": [{{"gene": "GENEA", "variant": "chr7:250 C>T", "genotype": "0/1",
            "significance": "Pathogenic"{extra}, "cdna": {cdna}}}]}}}}}}}}"#
        )))
    }

    fn genea(s: &Summary) -> Vec<String> {
        let genes = BTreeSet::from(["GENEA".to_owned()]);
        lines(Some(s), &genes, &[]).unwrap()
    }

    #[test]
    fn a_section_with_an_older_file_names_it() {
        let s = clinvar_hit(r#"{"check": "clear"}"#, "");
        assert_eq!(genea(&s)[0], "  ClinVar (step 06):");
        let Ok(Value::Object(mut top)) = s else {
            panic!("an object")
        };
        if let Some(Value::Object(sections)) = top.get_mut("sections")
            && let Some(Value::Object(clinvar)) = sections.get_mut("clinvar")
        {
            clinvar.insert(
                "older_files".into(),
                v(r#"[{"file": "clinvar/S_clinvar_cdna_check.tsv"}]"#),
            );
            clinvar.insert(
                "note".into(),
                Value::Str("In part from an earlier run: F (D), step 06 was failed".into()),
            );
        }
        assert_eq!(
            genea(&Ok(Value::Object(top)))[0],
            "  ClinVar (step 06) (In part from an earlier run: F (D), step 06 was failed):"
        );
    }

    /// A hit with many called neighbours: the end of the note says what they
    /// mean, so the note is shown whole, with and without a flagged check.
    #[test]
    fn a_long_neighbour_note_is_shown_whole() {
        let tag: Vec<String> = (1..=9)
            .map(|i| format!("chr7:{}:C:T:{i}:unknown:same_gene", 250 + i))
            .collect();
        let note =
            og_summary::collect::clinvar::neighbour_note_for_gene(tag.join("|").as_bytes(), None)
                .unwrap();
        assert!(note.len() > 700);
        for cdna in [
            r#"{"check": "clear"}"#,
            r#"{"check": "flagged", "note": "", "construct": "a vector"}"#,
        ] {
            let out = genea(&clinvar_hit(cdna, &format!(r#", "neighbour": "{note}""#)));
            assert_eq!(
                out.iter().filter(|l| l.contains(&note)).collect::<Vec<_>>(),
                [&format!("      neighbour={note}")],
                "{out:?}"
            );
            assert_eq!(out.join("\n").matches("neighbour").count(), 1, "{out:?}");
        }
    }

    #[test]
    fn a_flagged_cdna_check_gets_its_own_line() {
        let s = clinvar_hit(
            r#"{"check": "flagged", "note": "possible cDNA/transgene contamination: check the reads",
            "alt_reads": 9, "alt_clipped": 8, "ref_reads": 10, "ref_clipped": 0, "construct": null}"#,
            "",
        );
        let out = genea(&s);
        assert_eq!(
            out[1],
            "    - cDNA/transgene read check: flagged - possible cDNA/transgene contamination: check the reads"
        );
        assert!(
            out[2].starts_with(
                "      cdna=check: flagged; note: possible cDNA/transgene contamination: check the reads; \
                 alt_reads: 9; alt_clipped: 8; ref_reads: 10; ref_clipped: 0, gene=GENEA"
            ),
            "{out:?}"
        );
        let s = clinvar_hit(
            r#"{"check": "flagged", "note": "", "construct": "a vector"}"#,
            "",
        );
        assert_eq!(
            genea(&s)[1],
            format!(
                "    - cDNA/transgene read check: flagged (construct: a vector) - {}",
                og_caveat::CONSTRUCT_FLAGGED_CAVEAT
            )
        );
        let clear_construct = clinvar_hit(
            r#"{"check": "clear", "note": "", "construct": "CFTR test site"}"#,
            "",
        );
        assert_eq!(
            genea(&clear_construct)[1],
            format!(
                "    - known lab-construct site (CFTR test site) - {}",
                og_caveat::CONSTRUCT_CAVEAT
            )
        );
    }

    #[test]
    fn a_hit_no_one_checked_says_so() {
        let s = clinvar_hit(r#"{"check": "not_checked", "note": "no BAM"}"#, "");
        let line = "    - cDNA/transgene read check: not checked - no BAM";
        assert_eq!(genea(&s)[1], line);
        // At a known construct site it says that too.
        let s = clinvar_hit(
            r#"{"check": "not_checked", "note": "no BAM", "construct": "a vector"}"#,
            "",
        );
        assert_eq!(
            genea(&s)[1],
            format!(
                "{line} (construct: a vector) - {}",
                og_caveat::CONSTRUCT_CAVEAT
            )
        );
        // A row of the ACMG or carrier card, and a section without a table.
        let s: Summary = Ok(v(
            r#"{"sections": {"carrier": {"title": "Carriers", "state": "ok", "step": "06",
            "data": {"carriers": [{"gene": "GENEA", "cdna_check": "not_checked", "cdna_note": "no BAM"}]}},
            "clinvar": {"title": "ClinVar", "state": "ok", "step": "06",
            "data": {"cdna_unread": "no read-check table", "hits": [{"gene": "GENEA"}]}}}}"#,
        ));
        let out = genea(&s);
        assert_eq!(out[1], line);
        assert_eq!(
            out[4],
            "    cDNA/transgene read check: no hit was checked - no read-check table"
        );
        assert_eq!(out.len(), 6, "{out:?}");
        // An older summary has no word on a missing table.
        let s: Summary = Ok(v(
            r#"{"sections": {"clinvar": {"title": "ClinVar", "state": "ok", "step": "06",
            "data": {"hits": [{"gene": "GENEA"}]}},
            "cpsr": {"title": "CPSR", "state": "ok", "step": "17",
            "data": {"plp": [{"gene": "GENEA"}]}}}}"#,
        ));
        let out = genea(&s);
        assert_eq!(
            out[1],
            "    cDNA/transgene read check: no hit was checked - no read-check table"
        );
        assert_eq!(out.len(), 5, "{out:?}");
    }

    #[test]
    fn a_clear_cdna_check_adds_no_line_and_flags_survive_the_cut() {
        let s = clinvar_hit(
            r#"{"check": "clear", "note": "", "alt_reads": 9, "construct": null}"#,
            &format!(
                r#", "comment": "{}", "low_confidence": true"#,
                "x".repeat(400)
            ),
        );
        let out = genea(&s);
        assert_eq!(out.len(), 2, "{out:?}");
        assert!(
            out[1].starts_with(
                "    - low_confidence=True, cdna=check: clear; alt_reads: 9, gene=GENEA"
            ),
            "{out:?}"
        );
        assert!(out[1].ends_with("..."), "{out:?}");
    }

    #[test]
    fn the_locus_survives_the_cut_before_long_flag_texts() {
        // A call with no DP or GQ and a flagged cDNA check that names its
        // construct: the flag texts alone pass 250 characters.
        let s: Summary = Ok(v(
            r#"{"sections": {"clinvar": {"title": "ClinVar", "state": "ok", "step": "06",
            "data": {"cdna_flagged": 0, "hits": [{"stars": 2, "chrom": "chr21", "pos": 25891796, "ref": "C", "alt": "A",
            "genotype": "0/1", "gene": "APP", "significance": "Pathogenic",
            "review_status": "criteria_provided,_multiple_submitters,_no_conflicts",
            "combined_allele": "", "dp": null, "gq": null, "low_confidence": true,
            "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
            "cdna": {"check": "flagged", "note": "possible cDNA/transgene contamination: check the reads",
            "alt_reads": 9, "alt_clipped": 8, "ref_reads": 10, "ref_clipped": 0,
            "construct": "pcDNA3.1(+) mammalian expression vector"}}]}}}}"#,
        ));
        let genes = BTreeSet::from(["APP".to_owned()]);
        let out = lines(Some(&s), &genes, &[]).unwrap();
        assert!(
            out[2].starts_with(
                "      low_confidence=True, chrom=chr21, pos=25891796, ref=C, alt=A, call_evidence="
            ),
            "{out:?}"
        );
        assert!(out[2].ends_with("..."), "{out:?}");
    }

    /// ClinVar cannot be read and CPSR is missing, while CPIC lists CFTR: the
    /// answer names both, the screens that classify variants first.
    #[test]
    fn a_hit_in_one_section_does_not_hide_the_sections_not_read() {
        let summary = |clinvar: &str, cpsr: &str, coverage: &str| -> Summary {
            Ok(v(&format!(
                r#"{{"sections": {{
                "coverage": {{"title": "Coverage (mosdepth)", "state": "{coverage}", "step": "16b", "data": {{}}}},
                "clinvar": {{"title": "ClinVar screen", "state": "{clinvar}", "step": "06", "data": {{}}}},
                "cpic": {{"title": "CPIC", "state": "ok", "step": "27", "data": {{"genes": [{{"gene": "CFTR"}}]}}}},
                "cpsr": {{"title": "Cancer predisposition (CPSR)", "state": "{cpsr}", "step": "17", "data": {{}}}}}}}}"#
            )))
        };
        let cftr = BTreeSet::from(["CFTR".to_owned()]);
        let out = |s: &Summary| lines(Some(s), &cftr, &[]).unwrap();
        let hit = ["  CPIC (step 27):", "    - gene=CFTR"];
        let unread = out(&summary("unreadable", "missing", "failed"));
        assert_eq!(unread[..2], hit);
        assert_eq!(
            unread[2..],
            [
                "  not read: ClinVar screen (step 06, unreadable), Cancer predisposition (CPSR) \
              (step 17, missing), Coverage (mosdepth) (step 16b, failed)"
            ]
        );
        // Every section read, one from an earlier run: no such line.
        assert_eq!(out(&summary("ok", "stale", "ok")), hit);
    }

    /// A section that ran without a result (state `ok`, its data say why)
    /// is not read: "no report mentions the gene" would be a negative
    /// result nobody has.
    #[test]
    fn a_section_that_ran_without_a_result_is_not_read() {
        let look = |sections: &str| {
            let summary = pycompat::json::loads(&format!(r#"{{"sections": {{{sections}}}}}"#));
            let genes = BTreeSet::from(["BRCA1".to_owned()]);
            super::lines(Some(&Ok(summary.unwrap())), &genes, &[]).unwrap()
        };
        let sv = |data: &str| {
            format!(r#""annotsv": {{"title": "SVs", "step": "05", "state": "ok", "data": {data}}}"#)
        };
        assert_eq!(
            look(&sv(
                r#"{"count": null, "rows": [], "downgraded": [], "annotsv_status": "unavailable",
                "unavailable": "AnnotSV gave a class to 0 of 3 SVs"}"#
            )),
            [
                "  none of the reports mentions BRCA1 in the sections that ran; not read: SVs (step \
              05, AnnotSV gave a class to 0 of 3 SVs)"
            ]
        );
        let other = |key: &str, data: &str| {
            look(&format!(
                r#""{key}": {{"title": "T", "step": "9", "state": "ok", "data": {data}}}"#
            ))
        };
        for (key, data, why) in [
            ("vntyper", r#"{"status": "not assessed"}"#, "not assessed"),
            (
                "telomere",
                r#"{"status": "too little depth"}"#,
                "too little depth",
            ),
            ("carrier", r#"{"unavailable": "no list"}"#, "no list"),
        ] {
            assert_eq!(
                other(key, data),
                [format!(
                    "  none of the reports mentions BRCA1 in the sections that ran; not read: T \
                     (step 9, {why})"
                )]
            );
        }
        // control: a classified zero and a negative reading are read
        assert_eq!(
            look(&sv(
                r#"{"count": 0, "rows": [], "downgraded": [], "annotsv_status": "classified"}"#
            )),
            ["  none of the reports mentions BRCA1"]
        );
        assert_eq!(
            other("vntyper", r#"{"status": "negative"}"#),
            ["  none of the reports mentions BRCA1"]
        );
    }

    /// A class 4 and 5 table that may be from an earlier run: the lookup
    /// says so beside a matching SV, and when no SV matches. Without the
    /// note, neither line.
    #[test]
    fn an_annotsv_table_in_doubt_is_said_with_and_without_a_match() {
        let look = |gene: &str, note: &str| {
            let summary = pycompat::json::loads(&format!(
                r#"{{"sections": {{"annotsv": {{"title": "SVs", "step": "05", "state": "ok",
                "data": {{"count": 1, "rows": [{{"sv": "chr1:1-2", "genes": ["{gene}"]}}],
                "downgraded": []{note}}}}}}}}}"#
            ));
            let genes = BTreeSet::from(["BRCA1".to_owned()]);
            super::lines(Some(&Ok(summary.unwrap())), &genes, &[]).unwrap()
        };
        let note = r#", "table_note": "AnnotSV's table is older than its input""#;
        let said = "  SVs (step 05): AnnotSV's table is older than its input";
        let hit = look("BRCA1", note);
        assert!(
            hit[0] == "  SVs (step 05):" && hit[1].contains("chr1:1-2"),
            "{hit:?}"
        );
        assert_eq!(hit[2..], [said]);
        assert_eq!(
            look("BRCA2", note),
            ["  none of the reports mentions BRCA1", said]
        );
        // a section that was not read does not push the note out
        let unread = r#"}}, "clinvar": {"title": "ClinVar", "step": "06", "state": "unreadable", "data": {"a": 1"#;
        assert_eq!(
            look("BRCA2", &format!("{note}{unread}")),
            [
                "  none of the reports mentions BRCA1 in the sections that ran; not read: ClinVar \
                 (step 06, unreadable)",
                said
            ]
        );
        assert_eq!(look("BRCA1", ""), hit[..2]);
        assert_eq!(look("BRCA2", ""), ["  none of the reports mentions BRCA1"]);
    }
    /// Every lookup reads its summary here: what step 38 holds of the sample
    /// in whose folder the file lies is not in it. A copy anywhere else is a
    /// record of its own.
    #[test]
    fn a_ranking_that_step_38_holds_is_not_looked_up() {
        let root = std::env::temp_dir().join(format!("og-lookup-family-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let put = |name: &str, text: &str| {
            let p = root.join(name);
            std::fs::create_dir_all(p.parent().unwrap()).unwrap();
            std::fs::write(&p, text).unwrap();
            p.to_str().unwrap().to_owned()
        };
        let members = "sample\tsequenced\trun\nS1\tyes\tr\nS2\tyes\tr\n";
        put("fam/members.tsv", members);
        let mark = og_io::sha256(members.as_bytes());
        put(
            "fam/sex_check.tsv",
            &format!("sample\tverdict\treason\trun\nS1\tok\tr\t{mark}\nS2\tok\tr\t{mark}\n"),
        );
        let pairs = |verdict: &str| {
            let head = "sample_a\tsample_b\tverdict\treason\trun";
            let text = format!("{head}\nS1\tS2\t{verdict}\tr\t{mark}\n");
            put("fam/relationships.tsv", &text)
        };
        let saved = r#"{"sample": "S1", "sections": {"exomiser": {"title": "Ranking", "step": "48",
            "state": "ok", "source": "exomiser/x", "data": {"genes": [{"gene": "BRCA1"}]}}}}"#;
        let (own, copy) = (put("S1/summary.json", saved), put("copy/a.json", saved));
        let look = |path: &str| {
            let genes = BTreeSet::from(["BRCA1".to_owned()]);
            super::lines(Some(&super::load(path)), &genes, &[])
                .unwrap()
                .join("\n")
        };
        pairs("ok");
        assert!(look(&own).contains("Ranking (step 48):"), "{}", look(&own));
        pairs("mismatch");
        let held = look(&own);
        assert!(
            !held.contains("Ranking (step 48):") && held.contains("not read: Ranking"),
            "{held}"
        );
        assert!(look(&copy).contains("Ranking (step 48):"));
        let _ = std::fs::remove_dir_all(&root);
    }
}
