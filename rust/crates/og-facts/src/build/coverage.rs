use std::collections::{BTreeMap, HashSet};

use og_summary::callability::{CALLABLE_SHARE, OwnerStatus, format_percent, has_callable_bases};
use pycompat::json::Value;

use super::{ACMG_SF, Ctx, get, list, number, obj, put, s, section, text};
use crate::rules::{MAX_TEXT, clean_text};
use og_summary::secondary_findings;

/// One coverage row.
fn cov(
    id: &str,
    panel: &str,
    state: &str,
    reason: Option<&str>,
    fraction: Option<f64>,
    note: Option<String>,
) -> Value {
    let mut o = obj([
        ("scope", s("gene")),
        ("id", s(id)),
        ("panel", s(panel)),
        ("state", s(state)),
    ]);
    if let Some(r) = reason {
        put(&mut o, "reason", s(r));
    }
    if let Some(f) = fraction {
        put(&mut o, "fraction_callable", Value::Float(f));
    }
    if let Some(n) = note {
        put(&mut o, "note", s(&clean_text(&n)));
    }
    o
}

fn unread_exon_note(e: &Value, min_share: f64, limit: usize) -> Option<String> {
    let exon = text(e, &["worst_exon", "exon"])?;
    let share = number(get(e, &["worst_exon", "share"]))?;
    let percent = format_percent(share, min_share);
    let suffix = format!(" was not read ({percent}% callable)");
    let max_name = limit.saturating_sub("Exon ".len() + suffix.chars().count());
    let name: String = exon.chars().take(max_name).collect();
    Some(format!("Exon {name}{suffix}"))
}

/// Whether this file holds the result of the dedicated caller that owns an
/// unread gene, read from the facts built: a PGx fact of the gene that
/// names PyPGx among its tools, or the LPA fact with its KIV-2 count. A
/// PyPGx call of another gene, a held CYP2D6 call, and the copy numbers of
/// Parascopy and the other step 35 loci (SMN1, HBA1/HBA2, CYP21A2, STRC,
/// ...) have no fact here: they stay in the HTML report.
fn owner_result_exported(facts: &[Value], e: &Value) -> bool {
    let (Some(owner), Some(gene)) = (text(e, &["owner"]), text(e, &["gene"])) else {
        return false;
    };
    facts.iter().any(|f| {
        text(f, &["gene"]) == Some(gene)
            && match owner {
                "pypgx" => {
                    text(f, &["category"]) == Some("pgx")
                        && list(f, &["evidence", "tools"])
                            .iter()
                            .any(|t| matches!(t, Value::Str(x) if x == "pypgx"))
                }
                "cn_loci:LPA_KIV2" => number(get(f, &["value", "kiv2_copies"])).is_some(),
                _ => false,
            }
    })
}

fn dedicated_caller_note(e: &Value, exported: bool) -> Option<String> {
    let owner = text(e, &["owner"])?;
    let caller = match text(e, &["owner_step"]) {
        Some(step) => format!("{owner}, step {step}"),
        None => owner.to_owned(),
    };
    // A caller that ran is no finding: say when its result is not here.
    let (prefix, suffix) = match OwnerStatus::from_row(e) {
        OwnerStatus::Ran if exported => ("the dedicated caller (", ") ran"),
        OwnerStatus::Ran => (
            "the dedicated caller (",
            ") ran, but its result is not part of this file: read the HTML report or ask for a clinical test",
        ),
        OwnerStatus::NotRun => ("the dedicated caller (", ") did not run"),
        OwnerStatus::Earlier if exported => (
            "the dedicated caller (",
            ") has a result from an earlier run",
        ),
        OwnerStatus::Earlier => (
            "the dedicated caller (",
            ") has a result from an earlier run, which is not part of this file: read the HTML report or ask for a clinical test",
        ),
        OwnerStatus::Unknown => ("run status of the dedicated caller (", ") is unknown"),
    };
    // Bound a saved caller label so both the status and an exon can fit.
    let max_caller = MAX_TEXT / 2 - prefix.len() - suffix.len();
    let caller: String = caller.chars().take(max_caller).collect();
    Some(format!("{prefix}{caller}{suffix}"))
}

/// True when a callability entry's reasons name a near-identical copy
/// elsewhere in the genome (the coverage map's `paralog`).
fn paralog_reasons(e: &Value) -> bool {
    list(e, &["reasons"]).iter().any(|r| {
        matches!(r, Value::Str(t) if matches!(t.as_str(), "segdup" | "collapsed" | "false_duplication"))
    })
}

/// The genes the coverage map marks `paralog`: step 16b could not read them
/// and their callability entry names a near-identical copy.
pub(super) fn paralog_genes(summary: &Value) -> std::collections::HashSet<String> {
    let Some(c) = section(summary, "callability") else {
        return std::collections::HashSet::new();
    };
    list(c, &["not_read"])
        .iter()
        .chain(list(c, &["not_read_owned"]))
        .filter(|e| number(get(e, &["share"])).is_some() && paralog_reasons(e))
        .filter_map(|e| text(e, &["gene"]).map(str::to_owned))
        .collect()
}

/// The callability catalogue's verdict on a gene short reads did not read.
/// `on_exons`: an exome, whose genes step 16b judged on their coding exons.
/// `exported` says this file holds the result of the gene's dedicated
/// caller (`owner_result_exported`).
fn callability_row(
    id: &str,
    panel: &str,
    e: &Value,
    min_share: f64,
    on_exons: bool,
    exported: bool,
) -> Value {
    let share = number(get(e, &["share"]));
    let reasons: Vec<&str> = list(e, &["reasons"])
        .iter()
        .filter_map(|r| match r {
            Value::Str(t) => Some(t.as_str()),
            _ => None,
        })
        .collect();
    // Sequence read, or a current result of its caller that this file
    // holds. A caller that ran with no result here adds no evidence: its
    // note says the result is elsewhere.
    let current_owner_result =
        exported && text(e, &["owner"]).is_some() && OwnerStatus::from_row(e) == OwnerStatus::Ran;
    let state = if share.is_some_and(has_callable_bases) || current_owner_result {
        "partial"
    } else {
        "not_assessed"
    };
    let Some(share) = share else {
        let note = if text(e, &["status"]) == Some("not assessed on an exome") {
            "not assessed on an exome: step 16b's exon table has no coding exon of this gene"
        } else {
            "not on the reference this run used"
        };
        return cov(id, panel, state, Some("other"), None, Some(note.to_owned()));
    };
    let reason = if paralog_reasons(e) {
        "paralog"
    } else if reasons.contains(&"ALT-only") {
        "other"
    } else if reasons.is_empty() && text(e, &["owner"]).is_some() {
        // A dedicated caller owns only genes in a near copy (segdup or
        // collapsed in the catalogue); an assets folder without the
        // catalogue gives the row no reasons, which is no sign of depth.
        "paralog"
    } else {
        "low_depth"
    };
    let percent = format_percent(share, min_share);
    let part = if on_exons {
        "the gene's coding exons"
    } else {
        "the gene"
    };
    let mut note =
        format!("{percent}% of {part} had 10 or more reads of mapping quality 20 or more");
    if !reasons.is_empty() {
        note.push_str(&format!(" ({})", reasons.join(", ")));
    }
    cov(id, panel, state, Some(reason), Some(share), Some(note))
}

/// Every gene of the fixed panels once (ACMG SF, then CPIC, then carrier),
/// then every catalogue gene the run could not read.
pub(super) fn coverage(ctx: &Ctx<'_>, summary: &Value) -> Vec<Value> {
    let call = section(summary, "callability");
    // The summary gives no reasons for a gene a dedicated caller owns; the
    // catalogue's own reasons say a paralog is why reads miss it, not depth.
    let owned: Vec<Value> = call
        .map(|c| list(c, &["not_read_owned"]))
        .unwrap_or_default()
        .iter()
        .map(|e| {
            let mut e = e.clone();
            if get(&e, &["reasons"]).is_none()
                && let Some(reasons) =
                    text(&e, &["gene"]).and_then(|g| ctx.panels.callability_reasons.get(g))
            {
                let reasons = reasons.iter().map(|r| s(r)).collect();
                put(&mut e, "reasons", Value::Array(reasons));
            }
            e
        })
        .collect();
    let mut unread: BTreeMap<String, &Value> = BTreeMap::new();
    if let Some(c) = call {
        for e in list(c, &["not_read"]).iter().chain(&owned) {
            if let Some(g) = text(e, &["gene"]) {
                unread.insert(g.to_owned(), e);
            }
        }
    }
    let exported = |e: &Value| owner_result_exported(&ctx.facts, e);
    let min_share = call
        .and_then(|c| number(get(c, &["min_share"])))
        .unwrap_or(CALLABLE_SHARE);
    let on_exons = call.is_some_and(|c| matches!(get(c, &["on_exons"]), Some(Value::Bool(true))));
    let clinvar = section(summary, "clinvar").is_some();
    let cpic = section(summary, "cpic");
    let hla = section(summary, "hla");
    // A gene counts as assessed by the ClinVar screen only with evidence
    // that its reads were there: the callability catalogue ran, and the
    // genome's mean depth reached its depth floor.
    let min_depth = call
        .and_then(|c| number(get(c, &["min_depth"])))
        .unwrap_or(10.0);
    let depth = section(summary, "coverage").and_then(|c| number(get(c, &["mean_depth"])));
    let unproven: Option<(&str, String)> = match (call, depth) {
        (None, _) => Some((
            "not_run",
            "gene callability (step 16b) did not run, so whether this gene was read is not known"
                .to_owned(),
        )),
        (_, None) => Some((
            "not_run",
            "the coverage step (16) did not report a mean depth, so whether this gene was read is not known"
                .to_owned(),
        )),
        (_, Some(d)) if d < min_depth => Some((
            "low_depth",
            format!("the genome's mean depth is {d}, below the {min_depth} reads a gene needs"),
        )),
        _ => None,
    };
    let mut rows = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    let screen = |gene: &str, panel: &str| -> Value {
        if !clinvar {
            return cov(
                gene,
                panel,
                "not_assessed",
                Some("not_run"),
                None,
                Some("the ClinVar screen (step 06) did not run".to_owned()),
            );
        }
        match (unread.get(gene), &unproven) {
            (Some(e), _) => callability_row(gene, panel, e, min_share, on_exons, exported(e)),
            (None, Some((reason, note))) => cov(
                gene,
                panel,
                "not_assessed",
                Some(reason),
                None,
                Some(note.clone()),
            ),
            (None, None) => cov(gene, panel, "assessed", None, None, None),
        }
    };
    let hide = secondary_findings::filtered(summary);
    for (gene, _) in &ctx.panels.acmg {
        if hide && secondary_findings::hides(gene) {
            // Only CPIC can report coverage for an opted-out gene.
            if !ctx.panels.cpic.contains(gene) {
                seen.insert(gene.clone());
            }
        } else if seen.insert(gene.clone()) {
            rows.push(screen(gene, if hide { "other" } else { ACMG_SF }));
        }
    }
    for gene in &ctx.panels.cpic {
        if !seen.insert(gene.clone()) {
            continue;
        }
        let row = if gene.starts_with("HLA-") {
            let typed = hla.is_some_and(|h| {
                list(h, &["loci"]).iter().any(|l| {
                    text(l, &["gene"]) == Some(gene.as_str()) && !list(l, &["alleles"]).is_empty()
                })
            });
            if typed {
                cov(gene, "cpic", "assessed", None, None, None)
            } else {
                cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("not_run"),
                    None,
                    Some("HLA typing (step 08) did not type this gene".to_owned()),
                )
            }
        } else if let Some(c) = cpic {
            let r = list(c, &["genes"])
                .iter()
                .find(|r| text(r, &["gene"]) == Some(gene.as_str()));
            // A call PharmCAT's table does not hold (CYP2D6 from step 36):
            // the agreed call of two read-level callers, or a probable one.
            let own = ctx.facts.iter().find(|f| {
                text(f, &["category"]) == Some("pgx") && text(f, &["gene"]) == Some(gene.as_str())
            });
            let agreed = own.is_some_and(|f| {
                list(f, &["evidence", "tools"])
                    .iter()
                    .any(|t| matches!(t, Value::Str(x) if x == "Cyrius"))
            });
            match r.and_then(|r| text(r, &["status"])) {
                None => cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("not_run"),
                    None,
                    Some("PharmCAT does not call this gene".to_owned()),
                ),
                Some("not called") if agreed => cov(gene, "cpic", "assessed", None, None, None),
                Some("not called") if own.is_some() => cov(
                    gene,
                    "cpic",
                    "partial",
                    Some("other"),
                    None,
                    Some("a probable call from one caller; PharmCAT made none".to_owned()),
                ),
                Some("not called") => cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("required_positions_missing"),
                    None,
                    Some("PharmCAT made no call".to_owned()),
                ),
                Some(_) => cov(gene, "cpic", "assessed", None, None, None),
            }
        } else {
            cov(
                gene,
                "cpic",
                "not_assessed",
                Some("not_run"),
                None,
                Some("the PGx steps (07, 27) did not run".to_owned()),
            )
        };
        // A call stands on the sites that define it. The rest of a carrier
        // gene is the ClinVar screen's, and a gene step 16b could not read
        // keeps that verdict: neither reads "assessed" on the call alone.
        let rest = if gene.starts_with("HLA-") || (hide && secondary_findings::hides(gene)) {
            None
        } else if ctx.panels.carrier_gene(gene).is_some() {
            Some(screen(gene, "carrier"))
        } else {
            unread
                .get(gene)
                .map(|e| callability_row(gene, "cpic", e, min_share, on_exons, exported(e)))
        };
        let rest = rest.filter(|r| text(r, &["state"]) != Some("assessed"));
        let mut row = row;
        if let Some(rest) = rest
            && let Some(why) = text(&rest, &["note"])
        {
            // An assessed call takes the rest's reason and callable share
            // (step 16b's paralog and 41%, say); a row already partial for
            // its own reason keeps "other", as it has two.
            let (note, from) = match (text(&row, &["state"]), text(&row, &["note"])) {
                (Some("assessed"), _) => (
                    Some(format!(
                        "the PGx call stands on the sites that define it; for the rest of the gene, {why}"
                    )),
                    Some(&rest),
                ),
                (Some("partial"), Some(old)) => (
                    Some(format!("{old}; for the rest of the gene, {why}")),
                    None,
                ),
                _ => (None, None),
            };
            if let Some(note) = note {
                put(&mut row, "state", s("partial"));
                put(
                    &mut row,
                    "reason",
                    s(from.and_then(|r| text(r, &["reason"])).unwrap_or("other")),
                );
                if let Some(f) = from.and_then(|r| get(r, &["fraction_callable"])) {
                    put(&mut row, "fraction_callable", f.clone());
                }
                put(&mut row, "note", s(&clean_text(&note)));
            }
        }
        rows.push(row);
    }
    for c in &ctx.panels.carrier {
        if seen.insert(c.span.gene.clone()) {
            rows.push(screen(&c.span.gene, "carrier"));
        }
    }
    if call.is_none() {
        rows.push(obj([
            ("scope", s("panel")),
            ("id", s("callability")),
            ("panel", s("callability")),
            ("state", s("not_assessed")),
            ("reason", s("not_run")),
            ("note", s("gene callability (step 16b) did not run, so hard genes the run could not read are not listed")),
        ]));
    }
    for (gene, e) in &unread {
        if seen.insert(gene.clone()) {
            rows.push(callability_row(
                gene,
                "callability",
                e,
                min_share,
                on_exons,
                exported(e),
            ));
        }
    }
    // A gene with a PGx or HLA call that no panel names (CYP3A4 has DPWG
    // guidance only) gets a row; a low-confidence call is partial. A gene
    // with a call never reads "not assessed" beside it (the ClinVar screen
    // could not show CACNA1S was read, but PharmCAT called its sites), nor
    // "assessed" when PharmCAT could not call one allele.
    for f in &ctx.facts {
        let (Some(gene), Some(cat @ ("pgx" | "hla"))) =
            (text(f, &["gene"]), text(f, &["category"]))
        else {
            continue;
        };
        if seen.insert(gene.to_owned()) {
            rows.push(match text(f, &["confidence", "level"]) {
                Some("low") => cov(
                    gene,
                    "other",
                    "partial",
                    Some("other"),
                    None,
                    text(f, &["confidence", "basis"]).map(str::to_owned),
                ),
                _ => cov(gene, "other", "assessed", None, None, None),
            });
        }
        let Some(r) = rows.iter_mut().find(|r| text(r, &["id"]) == Some(gene)) else {
            continue;
        };
        let old = text(r, &["note"]).map(str::to_owned);
        let note = match text(r, &["state"]) {
            Some("not_assessed") => {
                let what = if cat == "pgx" {
                    "PGx call"
                } else {
                    "HLA typing"
                };
                format!(
                    "the {what} stands on the sites that define it; for the rest of the gene, {}",
                    old.as_deref().unwrap_or("not assessed")
                )
            }
            Some("assessed") if text(f, &["value", "call_state"]) == Some("no_call") => {
                "PharmCAT could not call one allele".to_owned()
            }
            _ => continue,
        };
        put(r, "state", s("partial"));
        put(r, "reason", s("other"));
        put(r, "note", s(&clean_text(&note)));
    }
    // A call the file leaves out makes its gene partial, never "assessed,
    // no finding"; a gene or locus no panel names gets a row of its own.
    for (id, note) in &ctx.left_out {
        let row = rows
            .iter_mut()
            .find(|r| text(r, &["id"]) == Some(id.as_str()));
        match row {
            Some(r) => {
                // A gene with a call the file left out is partial, never
                // "assessed" nor "not assessed": the call was made.
                if text(r, &["state"]) != Some("partial") {
                    put(r, "state", s("partial"));
                    put(r, "reason", s("other"));
                }
                let n = match text(r, &["note"]) {
                    Some(old) => format!("{old}; {note}"),
                    None => note.clone(),
                };
                put(r, "note", s(&clean_text(&n)));
            }
            None => {
                let mut r = cov(
                    id,
                    "other",
                    "partial",
                    Some("other"),
                    None,
                    Some(note.clone()),
                );
                if id.contains(':') {
                    put(&mut r, "scope", s("locus"));
                }
                rows.push(r);
            }
        }
    }
    // Keep the panel's state and reason. Add the independent coverage facts
    // after the row is built so every panel keeps the same evidence.
    for row in &mut rows {
        let Some(e) = text(row, &["id"]).and_then(|gene| unread.get(gene)) else {
            continue;
        };
        let caller = dedicated_caller_note(e, exported(e));
        let caller_len = caller.as_ref().map_or(0, |note| note.chars().count() + 2);
        let exon = unread_exon_note(e, min_share, MAX_TEXT - caller_len);
        let evidence = [caller, exon]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join(". ");
        if evidence.is_empty() {
            continue;
        }
        let room = MAX_TEXT.saturating_sub(evidence.chars().count() + 2);
        let prefix: String = text(row, &["note"])
            .unwrap_or_default()
            .chars()
            .take(room)
            .collect();
        let prefix = prefix.trim_end_matches(|c: char| c == '.' || c.is_whitespace());
        let note = if prefix.is_empty() {
            evidence
        } else {
            format!("{prefix}. {evidence}")
        };
        put(row, "note", s(&clean_text(&note)));
    }
    rows
}
