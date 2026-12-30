//! Shared PharmCAT undocumented-variation hold rules, HTML/sidecar markers,
//! and legacy saved-summary sanitization across `og-summary`, `og-render`,
//! `og-live`, `og-lookup`, `og-mcp`, and `og-facts`.

use indexmap::IndexMap;
pub use og_pgx::origin::format_cpic_proof;
use og_pgx::report::{CYP2C19_REVIEW, CYP2C19_REVIEW_WARNING, UNDOCUMENTED_HOLD_PREFIX};
use og_pgx::sections::disagreed_gene;
use og_steps::pgx_rules::same_diplotype;
use pycompat::json::Value;

/// Emitted by `og-render` on every HTML report with PGx presence (including
/// freshly sanitized or failed PGx pages) so `og-live` can distinguish a newly
/// guarded page from an unguarded legacy page.
pub const PGX_REPORT_MARKER: &str =
    r#"<meta name="owngenome-pgx-undocumented-guarded" content="true">"#;

/// Emitted by `og-render` alongside [`PGX_REPORT_MARKER`] only when every
/// active PGx result in the summary is clinically verified.
pub const PGX_VERIFIED_MARKER: &str =
    r#"<meta name="owngenome-pgx-undocumented-checked" content="true">"#;

/// JSON field stamped into generated `_search_index.json` sidecars after
/// [`hold_saved`] has run.
pub const PGX_SIDECAR_FIELD: &str = "pgx_undocumented_guarded";

/// HTML regeneration message returned with HTTP 409 when a published or disk
/// HTML report predates the PharmCAT undocumented-variation guard.
pub const PGX_REPORT_PENDING: &str = "This report was written before the pharmacogenomics undocumented-variation check. Run step 27 and regenerate the report.";

/// Replacement phenotype written onto unverified legacy CPIC rows by [`hold_saved`].
pub const LEGACY_UNCHECKED_HOLD: &str =
    "Indeterminate (PharmCAT undocumented variation not checked; re-run step 27)";

const UGT1A1_PREFIX: &str = " PharmCAT (step 7) called ";
const UGT1A1_REPLACED: &str =
    " Not compared with PharmCAT (re-run step 27 for undocumented-variation check).";

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |cur, k| match cur {
        Value::Object(o) => o.get(*k),
        _ => None,
    })
}

fn str_at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    match get(v, path) {
        Some(Value::Str(s)) => Some(s.as_str()),
        _ => None,
    }
}

fn bool_at(v: &Value, path: &[&str]) -> Option<bool> {
    match get(v, path) {
        Some(Value::Bool(b)) => Some(*b),
        _ => None,
    }
}

fn is_sha256_hex(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

fn section_ran(summary: &Value, name: &str) -> bool {
    matches!(
        str_at(summary, &["sections", name, "state"]),
        Some("ok" | "stale")
    )
}

fn section_present(summary: &Value, name: &str) -> bool {
    matches!(
        str_at(summary, &["sections", name, "state"]),
        Some(s) if !s.is_empty() && s != "missing"
    )
}

/// True when `sections.cpic.data.undocumented_checked` is explicitly `true`.
pub fn cpic_undocumented_checked(summary: &Value) -> bool {
    bool_at(
        summary,
        &["sections", "cpic", "data", "undocumented_checked"],
    ) == Some(true)
}

/// True when raw PharmCAT HTML may be linked or served: requires explicit
/// `undocumented_checked == true`, explicit `undocumented_held == false`, AND
/// a valid step-07 paired `html_report_sha256` digest.
pub fn pharmcat_html_allowed(summary: &Value) -> bool {
    bool_at(
        summary,
        &["sections", "pharmcat", "data", "undocumented_checked"],
    ) == Some(true)
        && bool_at(
            summary,
            &["sections", "pharmcat", "data", "undocumented_held"],
        ) == Some(false)
        && str_at(
            summary,
            &["sections", "pharmcat", "data", "html_report_sha256"],
        )
        .is_some_and(is_sha256_hex)
}

/// Verified SHA-256 digest of `cpic/{sample}_cpic_recommendations.txt` bound to
/// a checked CPIC section.
pub fn cpic_recommendations_sha256(summary: &Value) -> Option<&str> {
    if !cpic_undocumented_checked(summary) {
        return None;
    }
    str_at(
        summary,
        &["sections", "cpic", "data", "recommendations_sha256"],
    )
    .filter(|s| is_sha256_hex(s))
}

/// Verified SHA-256 digest of the paired PharmCAT HTML report when allowed.
pub fn pharmcat_html_sha256(summary: &Value) -> Option<&str> {
    if !pharmcat_html_allowed(summary) {
        return None;
    }
    str_at(
        summary,
        &["sections", "pharmcat", "data", "html_report_sha256"],
    )
    .filter(|s| is_sha256_hex(s))
}

/// Shared step-36 outside-call provenance check for legacy `CYP2D6` copies
/// across both `sections.cpic.data.genes` and `cyp2d6.calls.PharmCAT`.
pub fn cyp2d6_step36_verified(summary: &Value, diplotype: &str) -> bool {
    if diplotype.is_empty() {
        return false;
    }
    bool_at(summary, &["cyp2d6", "consensus", "passed_to_pharmcat"]) == Some(true)
        && str_at(summary, &["cyp2d6", "consensus", "result"])
            .is_some_and(|res| !res.is_empty() && same_diplotype(res, diplotype))
}

fn ugt1a1_has_pharmcat_comparison(summary: &Value) -> bool {
    let Some(Value::Array(readings)) =
        get(summary, &["sections", "expansions", "data", "readings"])
    else {
        return false;
    };
    readings.iter().any(|r| {
        str_at(r, &["locus"]) == Some("UGT1A1")
            && (matches!(str_at(r, &["agreement"]), Some("agrees" | "differs"))
                || str_at(r, &["pharmcat"]).is_some_and(|p| !p.is_empty() && p != ".")
                || str_at(r, &["reading"]).is_some_and(|t| t.contains(UGT1A1_PREFIX)))
    })
}

fn ugt1a1_was_sanitized(summary: &Value) -> bool {
    let Some(Value::Array(readings)) =
        get(summary, &["sections", "expansions", "data", "readings"])
    else {
        return false;
    };
    readings.iter().any(|r| {
        str_at(r, &["locus"]) == Some("UGT1A1")
            && (bool_at(r, &["pgx_sanitized"]) == Some(true)
                || str_at(r, &["reading"]).is_some_and(|t| t.contains(UGT1A1_REPLACED)))
    })
}

/// True when `summary` carries or previously carried any PGx content
/// (including failed/unreadable/sanitized sections, repeat-only UGT1A1, or
/// caller-only CYP2D6 PharmCAT entries). Preserved across [`hold_saved`].
pub fn summary_mentions_pgx(summary: &Value) -> bool {
    section_present(summary, "pharmcat")
        || section_present(summary, "cpic")
        || get(summary, &["sections", "pypgx", "data", "comparison"]).is_some()
        || bool_at(summary, &["sections", "pypgx", "data", "pgx_sanitized"]) == Some(true)
        || bool_at(summary, &["sections", "cpic", "data", "pgx_sanitized"]) == Some(true)
        || bool_at(summary, &["cyp2d6", "pgx_sanitized"]) == Some(true)
        || str_at(summary, &["cyp2d6", "calls", "PharmCAT"]).is_some_and(|s| !s.is_empty())
        || ugt1a1_has_pharmcat_comparison(summary)
        || ugt1a1_was_sanitized(summary)
}

fn row_is_held_legacy(row: &Value) -> bool {
    let status = str_at(row, &["status"]).unwrap_or_default();
    let dip = str_at(row, &["diplotype"]).unwrap_or_default();
    let phen = str_at(row, &["phenotype"]).unwrap_or_default();
    if status != "not called" {
        return false;
    }
    (dip == "Unknown/Unknown"
        && (phen == LEGACY_UNCHECKED_HOLD || phen.starts_with(UNDOCUMENTED_HOLD_PREFIX)))
        || (str_at(row, &["gene"]) == Some("CYP2C19")
            && matches!(dip, "Unknown/Unknown" | "Indeterminate")
            && phen == CYP2C19_REVIEW)
}

fn warning_should_be_stripped(w: &str, held_genes: &[String]) -> bool {
    if w == CYP2C19_REVIEW_WARNING {
        return false;
    }
    if disagreed_gene(w).is_some() {
        return true;
    }
    if w.starts_with("PharmCAT has ")
        || w.starts_with("PharmCAT calls ")
        || w.contains("Single-position fallback")
        || w.contains("Warfarin (CPIC)")
    {
        return true;
    }
    held_genes.iter().any(|g| {
        !g.is_empty()
            && w.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-'))
                .any(|tok| tok.eq_ignore_ascii_case(g))
    })
}

/// True when `summary` still exposes any unheld, unverified PGx result (rows,
/// warnings, comparisons, CYP2D6 PharmCAT copy, UGT1A1 comparison, or unpaired
/// PharmCAT HTML digest). Distinguishes visible unheld data from section state.
pub fn summary_has_unheld_unverified_pgx(summary: &Value) -> bool {
    let checked = cpic_undocumented_checked(summary);
    if !checked {
        if let Some(Value::Array(genes)) = get(summary, &["sections", "cpic", "data", "genes"]) {
            for row in genes {
                let gene = str_at(row, &["gene"]).unwrap_or_default();
                let dip = str_at(row, &["diplotype"]).unwrap_or_default();
                if gene.eq_ignore_ascii_case("CYP2D6") && cyp2d6_step36_verified(summary, dip) {
                    continue;
                }
                if !row_is_held_legacy(row) {
                    return true;
                }
            }
        }
        if let Some(Value::Array(warns)) = get(summary, &["sections", "cpic", "data", "warnings"]) {
            let held: Vec<String> = get(summary, &["sections", "cpic", "data", "genes"])
                .and_then(|v| match v {
                    Value::Array(rows) => Some(
                        rows.iter()
                            .filter_map(|r| str_at(r, &["gene"]).map(str::to_owned))
                            .collect(),
                    ),
                    _ => None,
                })
                .unwrap_or_default();
            if warns
                .iter()
                .any(|w| matches!(w, Value::Str(s) if warning_should_be_stripped(s, &held)))
            {
                return true;
            }
        }
        if get(summary, &["sections", "pypgx", "data", "comparison"]).is_some() {
            return true;
        }
        if let Some(pc) = str_at(summary, &["cyp2d6", "calls", "PharmCAT"])
            && !pc.is_empty()
            && !cyp2d6_step36_verified(summary, pc)
        {
            return true;
        }
        if ugt1a1_has_pharmcat_comparison(summary) {
            return true;
        }
    }
    if str_at(
        summary,
        &["sections", "pharmcat", "data", "html_report_sha256"],
    )
    .is_some()
        && !pharmcat_html_allowed(summary)
    {
        return true;
    }
    false
}

/// True when every active PGx section in `summary` is clinically verified
/// (used to emit [`PGX_VERIFIED_MARKER`]).
pub fn can_mark_pgx_undocumented_checked(summary: &Value) -> bool {
    if !summary_mentions_pgx(summary) || summary_has_unheld_unverified_pgx(summary) {
        return false;
    }
    if section_ran(summary, "pharmcat")
        && bool_at(
            summary,
            &["sections", "pharmcat", "data", "undocumented_checked"],
        ) != Some(true)
    {
        return false;
    }
    let needs_cpic = section_ran(summary, "cpic")
        || get(summary, &["sections", "pypgx", "data", "comparison"]).is_some()
        || ugt1a1_has_pharmcat_comparison(summary);
    if needs_cpic && !cpic_undocumented_checked(summary) {
        return false;
    }
    if let Some(pc) = str_at(summary, &["cyp2d6", "calls", "PharmCAT"])
        && !pc.is_empty()
        && !cpic_undocumented_checked(summary)
        && !cyp2d6_step36_verified(summary, pc)
    {
        return false;
    }
    true
}

/// True when an unmarked HTML page itself contains rendered PGx output (CPIC
/// cards, PharmCAT cards, UGT1A1 PharmCAT repeat text, or CYP2D6 PharmCAT
/// caller rows), closing the standalone old-HTML hole when companion files
/// were deleted.
pub fn html_page_has_pgx_output(page: &str) -> bool {
    const MARKERS: &[&str] = &[
        "PharmCAT (step 7) called ",
        "Genes With a Non-Normal or Unresolved Phenotype (CPIC)",
        "Drug Warnings (CPIC)",
        "Genes called with positions PharmCAT never read",
        "PharmCAT vs pypgx conflicts",
        "PharmCAT HTML report",
        "<span class=\"label\">PharmCAT version</span>",
        "_cpic_recommendations.txt",
        ".report.html",
        "_pharmcat.html",
    ];
    if MARKERS.iter().any(|m| page.contains(m)) {
        return true;
    }
    // Rendered CPIC or PharmCAT section cards that actually ran (not "Not run").
    for sec_id in [
        "<section class=\"sec\" id=\"cpic\">",
        "<section class=\"sec\" id=\"pharmcat\">",
    ] {
        if let Some((_, rest)) = page.split_once(sec_id) {
            let block = rest.split_once("</section>").map_or(rest, |(b, _)| b);
            if !block.contains("<span class=\"badge badge-gray\">Not run</span>") {
                return true;
            }
        }
    }
    // Rendered CYP2D6 PharmCAT caller row that has a call (not "not run").
    for label in [
        "PharmCAT (step 36's call)</span><span class=\"value\">",
        "PharmCAT (step 36&#x27;s call)</span><span class=\"value\">",
        "PharmCAT (step 36&#39;s call)</span><span class=\"value\">",
    ] {
        if let Some((_, rest)) = page.split_once(label) {
            let val = rest.split_once("</span>").map_or(rest, |(v, _)| v).trim();
            if !val.is_empty() && !val.eq_ignore_ascii_case("not run") {
                return true;
            }
        }
    }
    false
}

/// True when `page` carries [`PGX_REPORT_MARKER`] in its header (first 16 lines).
pub fn has_pgx_report_marker(page: &[u8]) -> bool {
    page.split(|&b| b == b'\n')
        .take(16)
        .any(|line| line.strip_suffix(b"\r").unwrap_or(line) == PGX_REPORT_MARKER.as_bytes())
}

/// Stamps [`PGX_SIDECAR_FIELD`] onto a newly generated `_search_index.json`.
pub fn mark_guarded_sidecar(fields: &mut IndexMap<String, Value>) {
    fields.insert(PGX_SIDECAR_FIELD.into(), Value::Bool(true));
}

fn value_contains_pgx_search_hit(v: &Value) -> bool {
    match v {
        Value::Str(s) => {
            s.contains("PharmCAT")
                || s.contains("CPIC")
                || matches!(s.as_str(), "pharmcat" | "cpic" | "pypgx" | "cyp2d6" | "pgx")
        }
        Value::Array(xs) => xs.iter().any(value_contains_pgx_search_hit),
        Value::Object(o) => {
            for (k, val) in o {
                if matches!(k.as_str(), "pharmcat" | "cpic" | "pypgx" | "cyp2d6") {
                    return true;
                }
                if value_contains_pgx_search_hit(val) {
                    return true;
                }
            }
            false
        }
        _ => false,
    }
}

/// Content-based gate applied uniformly to every served `*_search_index.json`
/// (canonical and noncanonical, published and disk, under both `show_secondary`
/// settings): accepts guarded sidecars OR legacy sidecars positively proven to
/// contain zero PGx records/mentions.
pub fn search_index_allowed(sidecar: &Value) -> bool {
    let Value::Object(fields) = sidecar else {
        return false;
    };
    if fields.get(PGX_SIDECAR_FIELD) == Some(&Value::Bool(true)) {
        return true;
    }
    !value_contains_pgx_search_hit(sidecar)
}

/// Idempotently strips `" PharmCAT (step 7) called ..."` from a saved UGT1A1
/// repeat reading while preserving the independent repeat interpretation.
fn sanitize_ugt1a1_reading(text: &str) -> Option<String> {
    if let Some((head, _)) = text.split_once(UGT1A1_PREFIX) {
        let mut out = head.to_owned();
        if !out.ends_with(UGT1A1_REPLACED) {
            out.push_str(UGT1A1_REPLACED);
        }
        Some(out)
    } else {
        None
    }
}

/// Sanitizes an unverified legacy `summary.json` in place on every read path.
/// Invoked at the very top of [`crate::repeat_holds::hold_saved`] before any
/// early returns so summaries without `expansions` or already marked for
/// repeats are always guarded.
pub fn hold_saved(summary: &mut Value) {
    if cpic_undocumented_checked(summary) {
        return;
    }

    let cyp2d6_consensus_ok = |dip: &str| cyp2d6_step36_verified(summary, dip);

    // 1. Hold unverified CPIC rows (retaining only verified step-36 CYP2D6)
    //    and recompute all status counts, dropping `incomplete` at 0.
    let mut held_genes: Vec<String> = Vec::new();
    let mut cpic_sanitized = false;
    if let Some(Value::Array(genes)) = get(summary, &["sections", "cpic", "data", "genes"]) {
        for row in genes {
            let gene = str_at(row, &["gene"]).unwrap_or_default();
            let dip = str_at(row, &["diplotype"]).unwrap_or_default();
            if !(gene.eq_ignore_ascii_case("CYP2D6") && cyp2d6_consensus_ok(dip)) {
                held_genes.push(gene.to_owned());
            }
        }
    }

    let cyp2d6_allowed: Vec<bool> = get(summary, &["sections", "cpic", "data", "genes"])
        .and_then(|v| match v {
            Value::Array(rows) => Some(
                rows.iter()
                    .map(|row| {
                        let gene = str_at(row, &["gene"]).unwrap_or_default();
                        let dip = str_at(row, &["diplotype"]).unwrap_or_default();
                        gene.eq_ignore_ascii_case("CYP2D6") && cyp2d6_consensus_ok(dip)
                    })
                    .collect(),
            ),
            _ => None,
        })
        .unwrap_or_default();

    if let Some(Value::Object(cpic_data)) =
        ["sections", "cpic", "data"]
            .iter()
            .try_fold(&mut *summary, |v, k| match v {
                Value::Object(o) => o.get_mut(*k),
                _ => None,
            })
    {
        if let Some(Value::Array(genes)) = cpic_data.get_mut("genes") {
            for (idx, row) in genes.iter_mut().enumerate() {
                if cyp2d6_allowed.get(idx).copied().unwrap_or(false) {
                    continue;
                }
                if let Value::Object(obj) = row {
                    let is_cyp2c19_review = matches!(obj.get("gene"), Some(Value::Str(g)) if g.eq_ignore_ascii_case("CYP2C19"))
                        && matches!(obj.get("status"), Some(Value::Str(s)) if s == "not called")
                        && matches!(obj.get("phenotype"), Some(Value::Str(p)) if p == CYP2C19_REVIEW);
                    if !is_cyp2c19_review {
                        obj.insert("diplotype".into(), Value::Str("Unknown/Unknown".into()));
                        obj.insert("phenotype".into(), Value::Str(LEGACY_UNCHECKED_HOLD.into()));
                        obj.insert("status".into(), Value::Str("not called".into()));
                    } else if !matches!(
                        obj.get("diplotype"),
                        Some(Value::Str(d)) if d == "Unknown/Unknown" || d == "Indeterminate"
                    ) {
                        obj.insert("diplotype".into(), Value::Str("Unknown/Unknown".into()));
                    }
                    cpic_sanitized = true;
                }
            }
            // Recompute status totals from the updated rows, dropping incomplete at 0.
            let count = |want: &str| -> i128 {
                genes
                    .iter()
                    .filter(|r| matches!(r, Value::Object(o) if o.get("status") == Some(&Value::Str(want.into()))))
                    .count() as i128
            };
            let counts = (
                count("non-normal"),
                count("ambiguous"),
                count("not called"),
                count("unclassified"),
                count("incomplete"),
            );
            let (non_normal, ambiguous, not_called, unclassified, inc) = counts;
            cpic_data.insert("non_normal".into(), Value::Int(non_normal));
            cpic_data.insert("ambiguous".into(), Value::Int(ambiguous));
            cpic_data.insert("not_called".into(), Value::Int(not_called));
            cpic_data.insert("unclassified".into(), Value::Int(unclassified));
            if inc > 0 {
                cpic_data.insert("incomplete".into(), Value::Int(inc));
            } else {
                cpic_data.shift_remove("incomplete");
            }
        }
        if let Some(Value::Array(warnings)) = cpic_data.get_mut("warnings") {
            let before = warnings.len();
            warnings.retain(|w| match w {
                Value::Str(s) => !warning_should_be_stripped(s, &held_genes),
                _ => false,
            });
            if warnings.len() != before {
                cpic_sanitized = true;
            }
        }
        if cpic_sanitized {
            cpic_data.insert("pgx_sanitized".into(), Value::Bool(true));
        }
    }

    // 2. Drop unverified PyPGx comparison unconditionally (even when CPIC is absent/failed).
    if let Some(Value::Object(pypgx_data)) =
        ["sections", "pypgx", "data"]
            .iter()
            .try_fold(&mut *summary, |v, k| match v {
                Value::Object(o) => o.get_mut(*k),
                _ => None,
            })
    {
        let removed_comp = pypgx_data.shift_remove("comparison").is_some();
        let removed_conf = pypgx_data.shift_remove("conflict_genes").is_some();
        let removed_unres = pypgx_data.shift_remove("unresolved_comparisons").is_some();
        if removed_comp || removed_conf || removed_unres {
            pypgx_data.insert("pgx_sanitized".into(), Value::Bool(true));
        }
    }

    // 3. Clear unverified cyp2d6.calls.PharmCAT unless verified by step 36 consensus.
    let clear_cyp2d6_pc = str_at(summary, &["cyp2d6", "calls", "PharmCAT"])
        .is_some_and(|pc| !pc.is_empty() && !cyp2d6_step36_verified(summary, pc));
    if clear_cyp2d6_pc
        && let Some(Value::Object(cyp)) =
            ["cyp2d6"].iter().try_fold(&mut *summary, |v, k| match v {
                Value::Object(o) => o.get_mut(*k),
                _ => None,
            })
    {
        if let Some(Value::Object(calls)) = cyp.get_mut("calls") {
            calls.insert("PharmCAT".into(), Value::Null);
        }
        cyp.insert("pgx_sanitized".into(), Value::Bool(true));
    }

    // 4. Sanitize saved UGT1A1 repeat agreement and reading text idempotently.
    if let Some(Value::Array(readings)) = ["sections", "expansions", "data", "readings"]
        .iter()
        .try_fold(&mut *summary, |v, k| match v {
            Value::Object(o) => o.get_mut(*k),
            _ => None,
        })
    {
        for r in readings {
            let Value::Object(obj) = r else { continue };
            if obj.get("locus") != Some(&Value::Str("UGT1A1".into())) {
                continue;
            }
            let had_pharmcat = matches!(
                obj.get("pharmcat"),
                Some(Value::Str(p)) if !p.is_empty() && p != "."
            );
            let had_comp = matches!(
                obj.get("agreement"),
                Some(Value::Str(a)) if matches!(a.as_str(), "agrees" | "differs")
            );
            let new_reading = match obj.get("reading") {
                Some(Value::Str(t)) => sanitize_ugt1a1_reading(t),
                _ => None,
            };
            if had_pharmcat || had_comp || new_reading.is_some() {
                obj.insert("pharmcat".into(), Value::Str(".".into()));
                obj.insert("agreement".into(), Value::Str("not_compared".into()));
                if let Some(clean) = new_reading {
                    obj.insert("reading".into(), Value::Str(clean));
                }
                obj.insert("pgx_sanitized".into(), Value::Bool(true));
            }
        }
    }
}
