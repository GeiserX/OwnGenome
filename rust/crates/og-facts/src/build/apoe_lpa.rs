use pycompat::json::Value;

use super::{Ctx, get, has_older, list, number, obj, origin, put, s, section, site_variant, text};
use crate::rules::{clean_text, fact_id, term_ok};

/// APOE from step 42's rule (traits section): the e2/e3/e4 pair.
pub(super) fn apoe_fact(ctx: &mut Ctx<'_>, summary: &Value) -> bool {
    let Some(traits) = section(summary, "traits") else {
        return false;
    };
    let rows = list(traits, &["apoe"]);
    let rule = rows
        .iter()
        .find(|r| text(r, &["rsid"]).is_some_and(|x| x.contains('+')));
    let Some(pair) = rule
        .filter(|r| text(r, &["status"]) == Some("called"))
        .and_then(|r| text(r, &["genotype"]))
        .filter(|g| term_ok(g, Some("APOE")))
        .map(str::to_owned)
    else {
        return false;
    };
    let mut variants = Vec::new();
    for site in ctx.panels.apoe.clone() {
        let row = rows
            .iter()
            .find(|r| text(r, &["rsid"]) == Some(site.rsid.as_str()));
        let status = row
            .and_then(|r| text(r, &["status"]))
            .unwrap_or("not_covered");
        let genotype = row.and_then(|r| text(r, &["genotype"])).unwrap_or_default();
        match site_variant(ctx, &site, status, genotype) {
            Ok(v) => variants.push(v),
            Err(e) => {
                ctx.warn(format!(
                    "APOE: left out, no VRS identifier for {} ({e})",
                    site.rsid
                ));
                return false;
            }
        }
    }
    let reading = rule.and_then(|r| text(r, &["reading"])).unwrap_or_default();
    // The rule note's first sentence names the studies and says the numbers
    // are their odds ratios, not a lifetime risk: it stays beside an odds
    // ratio, and the whole note goes in the limitations, as in the report.
    let note = ctx.panels.apoe_note.as_str();
    let context = if reading.contains("odds") {
        note.split_once(". ")
            .map_or_else(|| format!(" {note}"), |(first, _)| format!(" {first}."))
    } else {
        String::new()
    };
    // Farrer 1997 estimates the Alzheimer's odds of the e2, e3 and e4
    // pairs only; a pair with the rare e3r haplotype keeps its genotype and
    // says that its risk is not known. Summaries saved before the rule named
    // that haplotype e3r call it e1.
    let evaluated = !pair.split('/').any(|h| matches!(h, "e3r" | "e1"));
    let mut value = obj([("haplotype", s(&pair))]);
    let evidence = if evaluated {
        obj([
            ("level", s("E2")),
            ("native", s("replicated association with effect size")),
            (
                "pmids",
                Value::Array(vec![Value::Int(8346443), Value::Int(9343467)]),
            ),
        ])
    } else {
        put(
            &mut value,
            "alzheimer_risk",
            s("not known: Farrer 1997 did not measure it"),
        );
        obj([
            ("level", s("E4")),
            (
                "native",
                s(
                    "genotype only: Farrer 1997 did not measure the Alzheimer's risk of a pair with the rare e3r haplotype",
                ),
            ),
        ])
    };
    // The readings with an odds ratio say it themselves; the others do not.
    let closing = if reading.contains("not a diagnosis") {
        ""
    } else {
        " It is not a diagnosis."
    };
    let mut fact = obj([
        ("id", s(&fact_id("risk_marker", "APOE", "APOE"))),
        ("category", s("risk_marker")),
        ("gene", s("APOE")),
        ("variants", Value::Array(variants)),
        ("value", value),
        (
            "summary",
            s(&clean_text(&format!(
                "APOE {pair}. {reading}{context}{closing}"
            ))),
        ),
        ("evidence", evidence),
        (
            "confidence",
            obj([
                ("level", s(if ctx.vcf_only { "medium" } else { "high" })),
                ("basis", s("both sites read from the gVCF")),
            ]),
        ),
        // Every APOE result is adult-onset with the same reason, e4 or
        // not: a lock, or a lock reason, that differs with e4 would itself
        // say e4 is there.
        (
            "sensitivity",
            obj([("level", s("adult_onset")), ("reason", s("APOE result"))]),
        ),
        ("origin", origin(summary, "traits", "42")),
    ]);
    put(
        &mut fact,
        "limitations",
        Value::Array(vec![s(&clean_text(note))]),
    );
    ctx.push(fact);
    true
}

/// What a short-read reading of the KIV-2 4925G>A splice variant cannot say.
const LPA_SPLICE_CAVEAT: &str = "The KIV-2 4925G>A splice variant lowers the Lp(a) made from the copy that carries it, mostly on copies with few KIV-2 repeats. Short reads cannot tell which copy or which repeat carries it, so it does not correct or cancel the other LPA results. It is a research reading from a share of the reads; a blood test measures Lp(a).";
/// The limit of a reported rs10455872 G count: a marker studied in people
/// of European descent (Clarke 2009), rare in many other populations.
const LPA_G_MARKER_LIMIT: &str = "rs10455872 marks a higher Lp(a) mainly in people of \
    European ancestry and is rare in many other populations: having no G copy does not rule \
    out a high Lp(a).";
/// The limit of a read-depth KIV-2 count: one total for both chromosomes.
const LPA_KIV2_SUM_LIMIT: &str = "The KIV-2 count is the total of both chromosomes: it \
    cannot show whether one of them carries a short allele, which often goes with a \
    higher Lp(a).";

/// Why step 46 has no KIV-2 count: its message, which starts with the
/// status, or the status alone.
pub(super) fn no_count_reason(lpa: &Value) -> Option<&str> {
    let status = text(lpa, &["status"]).filter(|s| *s != "estimated")?;
    Some(
        text(lpa, &["message"])
            .filter(|m| m.starts_with(status))
            .unwrap_or(status),
    )
}

/// Lp(a) from step 46 (the KIV-2 count) and step 42's two LPA sites. Only
/// what was read goes in: a site with no step 42 row is not cited, the rs10455872
/// G count needs a called genotype, and with neither a KIV-2 count nor a
/// called site nor a KIV-2 4925G>A splice variant read as present or
/// uncertain there is no fact. `None` when written, else why not.
pub(super) fn lpa_fact(ctx: &mut Ctx<'_>, summary: &Value) -> Option<&'static str> {
    let Some(lpa) = section(summary, "lpa") else {
        return Some("the Lp(a) step (46) did not run");
    };
    let mut variants = Vec::new();
    let mut called = Vec::new();
    // Step 42's genotypes and step 46's splice variant come from files of
    // their own: one of an earlier run gives no value here.
    let old_sites = has_older(summary, "lpa", "_traits.tsv");
    let sites = if old_sites {
        Vec::new()
    } else {
        ctx.panels.lpa.clone()
    };
    for site in sites {
        let Some(row) = list(lpa, &["variants"])
            .iter()
            .find(|r| text(r, &["rsid"]) == Some(site.rsid.as_str()))
        else {
            continue;
        };
        let status = text(row, &["status"]).unwrap_or_default();
        let genotype = text(row, &["genotype"]).unwrap_or_default();
        if status == "called" {
            called.push(site.rsid.clone());
        }
        match site_variant(ctx, &site, status, genotype) {
            Ok(v) => variants.push(v),
            Err(e) => ctx.leave_out(
                "LPA",
                &format!("LPA {}", site.rsid),
                &format!("no VRS identifier ({e})"),
            ),
        }
    }
    let copies = (text(lpa, &["status"]) == Some("estimated"))
        .then(|| number(get(lpa, &["kiv2_copies"])))
        .flatten();
    // Step 46's KIV-2 4925G>A splice variant, read apart from the count:
    // present or uncertain goes in, with its reads and the copies that
    // carry it; not seen, too little depth and not assessed do not.
    let splice = get(lpa, &["null_allele"])
        .filter(|m| matches!(text(m, &["status"]), Some("present" | "uncertain")))
        .filter(|_| !has_older(summary, "lpa", "_lpa_kiv2_4925.tsv"));
    if copies.is_none() && called.is_empty() && splice.is_none() {
        if old_sites {
            return Some(
                "the KIV-2 count (step 46) could not be read, and the two LPA sites (step 42) are from an earlier run",
            );
        }
        return Some(
            "neither the KIV-2 count (step 46) nor the two LPA sites (step 42) could be read",
        );
    }
    if copies.is_none() && called.is_empty() {
        ctx.left_out.push((
            "LPA".to_owned(),
            "only the KIV-2 4925G>A splice variant was read: neither the KIV-2 count (step 46) nor the two LPA sites (step 42) could be read".to_owned(),
        ));
    }
    let mut value = obj([]);
    let mut parts = Vec::new();
    let g_copies = (!old_sites)
        .then(|| og_summary::lpa::evidence(lpa).g_copies)
        .flatten();
    if let Some(n) = g_copies {
        put(&mut value, "risk_alleles", Value::Int(n));
        parts.push(format!(
            "{n} G {} at {}",
            if n == 1 { "copy" } else { "copies" },
            og_summary::lpa::G_MARKER
        ));
    }
    let c_called = called.iter().any(|rsid| rsid == og_summary::lpa::C_MARKER);
    if c_called {
        parts.push(
            "rs3798220 genotype observed; association varies across study populations".to_owned(),
        );
    }
    if let Some(c) = copies {
        put(&mut value, "kiv2_copies", Value::Float(c));
        let (lo, hi) = (
            number(get(lpa, &["ci95_low"])),
            number(get(lpa, &["ci95_high"])),
        );
        let mut kiv2 = format!("KIV-2 about {c} copies");
        if let (Some(lo), Some(hi)) = (lo, hi) {
            put(&mut value, "kiv2_ci95_low", Value::Float(lo));
            put(&mut value, "kiv2_ci95_high", Value::Float(hi));
            kiv2.push_str(&format!(" (95% interval {lo} to {hi})"));
        }
        if text(lpa, &["class"]) == Some("low") {
            kiv2.push_str(", a low total count associated with higher Lp(a) on average");
        }
        parts.push(kiv2);
    } else {
        parts.push(match no_count_reason(lpa) {
            Some(why) => format!("KIV-2 count not estimated ({why})"),
            None => "KIV-2 count not estimated".to_owned(),
        });
    }
    if let Some(m) = splice {
        let status = text(m, &["status"]).unwrap_or_default();
        put(&mut value, "kiv2_4925_status", s(status));
        let reads = [text(m, &["alt_reads"]), text(m, &["depth"])];
        let mut line = format!("KIV-2 4925G>A splice variant {status}");
        if let [Some(alt), Some(depth)] = reads
            && [alt, depth]
                .iter()
                .all(|n| n.bytes().all(|b| b.is_ascii_digit()))
        {
            line.push_str(&format!(", {alt} of {depth} reads carry it"));
        }
        if let Some(c) = number(get(m, &["copies"])) {
            put(&mut value, "kiv2_4925_copies", Value::Float(c));
            line.push_str(&format!(", about {c} copies"));
        }
        line.push_str(", a variant that lowers the Lp(a) made from the copy that carries it");
        parts.push(line);
    }
    // genomics.md 2.1: a finding that cites one site is keyed by its VRS
    // identifier, so when one LPA site is left out the other one keys it.
    let key = match variants.as_slice() {
        [one] => text(one, &["vrs_id"]).unwrap_or("LPA").to_owned(),
        _ => "LPA".to_owned(),
    };
    let mut fact = obj([
        ("id", s(&fact_id("risk_marker", "LPA", &key))),
        ("category", s("risk_marker")),
        ("gene", s("LPA")),
    ]);
    if !variants.is_empty() {
        put(&mut fact, "variants", Value::Array(variants));
    }
    put(&mut fact, "value", value);
    put(
        &mut fact,
        "summary",
        s(&clean_text(&format!("LPA: {}.", parts.join("; ")))),
    );
    put(
        &mut fact,
        "evidence",
        obj([
            ("level", s("E2")),
            ("native", s("replicated association with effect size")),
            (
                "pmids",
                Value::Array(
                    [20032323, 27831500]
                        .into_iter()
                        .chain(splice.map(|_| 28444229))
                        .map(Value::Int)
                        .collect(),
                ),
            ),
        ]),
    );
    let basis = if copies.is_some() {
        "KIV-2 count is a read-depth estimate with an interval"
    } else if called.is_empty() {
        "the KIV-2 4925G>A splice variant only, a share of the reads over the repeat"
    } else {
        "observed LPA marker genotypes only"
    };
    put(
        &mut fact,
        "confidence",
        obj([("level", s("medium")), ("basis", s(basis))]),
    );
    let mut limitations = vec![s("A blood test measures Lp(a).")];
    if g_copies.is_some() {
        limitations.push(s(LPA_G_MARKER_LIMIT));
    }
    if c_called {
        limitations.push(s(og_summary::lpa::C_MARKER_CAVEAT));
    }
    if copies.is_some() {
        limitations.push(s(LPA_KIV2_SUM_LIMIT));
    }
    if splice.is_some() {
        limitations.push(s(LPA_SPLICE_CAVEAT));
    }
    put(&mut fact, "limitations", Value::Array(limitations));
    put(&mut fact, "sensitivity", obj([("level", s("normal"))]));
    put(&mut fact, "origin", origin(summary, "lpa", "46"));
    ctx.push(fact);
    None
}
