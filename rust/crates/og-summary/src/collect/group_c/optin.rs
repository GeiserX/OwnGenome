//! The step tables of the opt-in steps: VNtyper, Locityper, viral DNA,
//! CHIP, Exomiser, mobile elements and MoChA.

use super::super::model::State;
use super::util::{
    Obj, Table, base, count, dots, dots_strict, get_default, isdigit, kv_dot, kv_get, metric_map,
    opt_s, or_dot, ragged, s, table,
};
use super::{Ctx, Others, Out};
use crate::collect::sections::py_error;
use indexmap::IndexMap;
use pycompat::json::Value;

fn float_err(x: &str) -> String {
    py_error(
        "ValueError",
        &format!("could not convert string to float: {}", crate::repr(x)),
    )
}

/// `{k: r[k] or "."}` over the header's own first line, read as text.
fn first_line(path: &str) -> Result<Vec<String>, String> {
    let l = super::util::lines(path)?;
    let h = l.first().map_or("", String::as_str);
    Ok(h.trim_end_matches('\r')
        .split('\t')
        .map(str::to_owned)
        .collect())
}

// --- step 52 --------------------------------------------------------------------

const VNTYPER_STATUSES: [&str; 4] = ["positive", "possible", "negative", "not assessed"];

pub fn vntyper(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("vntyper/{}_vntyper.tsv", c.s())) else {
        return Ok(None);
    };
    let kv = metric_map(&table(&p.path, false)?, "metric", "value");
    if !kv_get(&kv, "status").is_some_and(|st| VNTYPER_STATUSES.contains(&st)) {
        return Err(format!(
            "{} has no status row ({})",
            base(&p.path),
            VNTYPER_STATUSES.join(", ")
        ));
    }
    let mut v = [
        "status",
        "confidence",
        "variant",
        "flag",
        "alt_depth",
        "vntr_mean_depth",
        "coverage_qc",
        "sensitivity",
        "message",
        "advice",
    ]
    .iter()
    .fold(Obj::new(), |o, k| o.set(k, s(&kv_dot(&kv, k))));
    // The naming tier of VNtyper 2.0.50, when the table carries it.
    for k in ["naming_tier", "naming_flags", "ambiguity_interval"] {
        if kv_get(&kv, k).is_some() {
            v.put(k, s(&kv_dot(&kv, k)));
        }
    }
    Ok(Some((p, v.val())))
}

// --- step 53 --------------------------------------------------------------------

const LOCITYPER_COLUMNS: [&str; 13] = [
    "locus",
    "region",
    "status",
    "genotype",
    "haplotype_1",
    "haplotype_2",
    "quality",
    "total_reads",
    "unexplained_reads",
    "weighted_distance",
    "warnings",
    "filter",
    "reason",
];

pub fn locityper(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("locityper/{}_locityper.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    if !t.first_has(&LOCITYPER_COLUMNS) {
        return Err(format!(
            "{} lacks a row or one of the columns {}",
            base(&p.path),
            LOCITYPER_COLUMNS.join(", ")
        ));
    }
    let loci: Vec<Value> = t.rows.iter().map(|r| dots(r, &LOCITYPER_COLUMNS)).collect();
    let n = |k: &str, want: &str| t.rows.iter().filter(|r| or_dot(r, k) == want).count();
    let v = Obj::new()
        .set("called", count(n("status", "called")))
        .set("passed", count(n("filter", "pass")))
        .val();
    let mut out = Obj::new().set("loci", Value::Array(loci));
    if let Value::Object(m) = v {
        out.0.extend(m);
    }
    Ok(Some((p, out.val())))
}

pub(super) fn text_at<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(k),
        _ => None,
    }
}

/// Each Locityper locus's primary call (`locityper_primary`), as text.
pub fn locityper_post(v: &mut Value, hla_state: State, hla: Option<&Value>, others: &Others) {
    let old = |st: State| {
        if st == State::Stale {
            " (stale: from an earlier run)"
        } else {
            ""
        }
    };
    let hla = hla.filter(|_| matches!(hla_state, State::Ok | State::Stale));
    let mut by_gene: IndexMap<String, &Value> = IndexMap::new();
    if let Some(Value::Array(loci)) = hla.and_then(|h| text_at(h, "loci")) {
        for x in loci {
            if let Some(Value::Str(g)) = text_at(x, "gene") {
                by_gene.insert(g.clone(), x);
            }
        }
    }
    let mut primary: IndexMap<&str, String> = IndexMap::new();
    for g in ["HLA-DRB1", "HLA-DQB1"] {
        let x = by_gene
            .get(g)
            .or_else(|| by_gene.get(&g.replace("HLA-", "")));
        primary.insert(
            g,
            match x {
                None => "T1K (step 08) did not run".to_owned(),
                Some(x) => {
                    let alleles = match text_at(x, "alleles") {
                        Some(Value::Array(a)) => a
                            .iter()
                            .map(|a| pycompat::value::py_str(a).unwrap_or_default())
                            .collect::<Vec<_>>()
                            .join("/"),
                        _ => String::new(),
                    };
                    let low = text_at(x, "low_confidence").is_some_and(pycompat::value::truthy);
                    format!(
                        "T1K (step 08): {}{}{}",
                        if alleles.is_empty() {
                            "no allele"
                        } else {
                            &alleles
                        },
                        if low { " (low confidence)" } else { "" },
                        old(hla_state)
                    )
                }
            },
        );
    }
    let typed = hla
        .and_then(|h| text_at(h, "kir"))
        .and_then(|k| text_at(k, "typed"))
        .filter(|t| pycompat::value::truthy(t));
    primary.insert(
        "KIR",
        match typed {
            Some(Value::Array(t)) => format!(
                "T1K KIR pass (step 08): {} genes typed{}",
                t.len(),
                old(hla_state)
            ),
            Some(Value::Object(t)) => format!(
                "T1K KIR pass (step 08): {} genes typed{}",
                t.len(),
                old(hla_state)
            ),
            _ => "T1K's KIR pass (step 08, KIR=true) gave no call".to_owned(),
        },
    );
    let mut cyp = Vec::new();
    if let Some((st, call)) = &others.pypgx {
        cyp.push(format!("pypgx (step 32): {call}{}", old(*st)));
    }
    if let Some((st, genotype, filter)) = &others.cyrius {
        let usable = if filter.as_deref() == Some("PASS") {
            String::new()
        } else {
            format!(
                " (not usable: Filter {})",
                filter
                    .as_deref()
                    .filter(|f| !f.is_empty())
                    .unwrap_or("missing")
            )
        };
        cyp.push(format!(
            "Cyrius (step 21): {}{usable}{}",
            genotype.as_deref().unwrap_or("none"),
            old(*st)
        ));
    }
    primary.insert(
        "CYP2D6",
        if cyp.is_empty() {
            "pypgx (step 32) and Cyrius (step 21) did not run".to_owned()
        } else {
            cyp.join("; ")
        },
    );
    primary.insert("FCGR", "no other step calls FCGR".to_owned());
    let Value::Object(m) = v else { return };
    let Some(Value::Array(loci)) = m.get_mut("loci") else {
        return;
    };
    for x in loci {
        let Value::Object(x) = x else { continue };
        let locus = match x.get("locus") {
            Some(Value::Str(l)) => l.clone(),
            _ => String::new(),
        };
        let p = primary
            .get(locus.as_str())
            .cloned()
            .unwrap_or_else(|| "no other step calls this locus".to_owned());
        x.insert("primary".into(), s(&p));
    }
}

// --- step 47 --------------------------------------------------------------------

const HHV6_INHERITED: &str = "inherited integrated HHV-6 likely";
const HHV6_ABOVE: &str = "HHV-6 DNA above the inherited level";
/// The calls og viral report (og-reports) gives an HHV-6 genome.
const HHV6_CALLS: [&str; 7] = [
    HHV6_INHERITED,
    HHV6_ABOVE,
    "viral DNA found",
    "a few reads",
    "below threshold",
    "not found",
    "not assessed",
];
/// og viral report's name for the `call` column of a table with a
/// [`HHV6_ABOVE`] row.
const CALL_V2: &str = "call_v2";
/// The highest relative depth og viral report calls inherited.
const HHV6_INHERITED_MAX: f64 = 1.30;

/// The HHV-6 species of a genome, by the accession og viral report knows it by.
fn hhv6_species(accession: &str) -> Option<&'static str> {
    match accession.split('.').next() {
        Some("NC_001664") => Some("HHV-6A"),
        Some("NC_000898") => Some("HHV-6B"),
        _ => None,
    }
}

pub fn viral(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("viral/{}_viral.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let call = if t.has(CALL_V2) { CALL_V2 } else { "call" };
    let need = [
        "virus",
        "accession",
        "reads",
        "breadth",
        "relative_depth",
        "copies_per_cell",
        call,
    ];
    if !t.first_has(&need) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    let all: Vec<&str> = need
        .iter()
        .copied()
        .chain(["human_depth", "note"])
        .collect();
    let keep = t
        .rows
        .iter()
        .map(|r| {
            let Value::Object(row) = dots_strict(r, &all)? else {
                return Err(format!("{}: not a row", base(&p.path)));
            };
            // The summary names the column `call` under either name.
            Ok(Value::Object(
                row.into_iter()
                    .map(|(k, v)| (if k == call { "call".into() } else { k }, v))
                    .collect(),
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let get = |v: &Value, k: &str| match text_at(v, k) {
        Some(Value::Str(x)) => x.clone(),
        _ => String::new(),
    };
    for r in &keep {
        let (virus, call) = (get(r, "virus"), get(r, "call"));
        // A call this release does not know must not read as a negative.
        if hhv6_species(&get(r, "accession")).is_some() && !HHV6_CALLS.contains(&call.as_str()) {
            return Err(format!(
                "{}: unknown call {call:?} for {virus}: the table is from another release, run step 47 again",
                base(&p.path)
            ));
        }
        // Releases before the above-level call named any depth from 0.30 up
        // inherited.
        let depth = get(r, "relative_depth");
        if call == HHV6_INHERITED && depth.parse::<f64>().is_ok_and(|d| d > HHV6_INHERITED_MAX) {
            return Err(format!(
                "{}: {virus} is called inherited at {depth} of the human depth, above the {HHV6_INHERITED_MAX:.2} an inherited copy explains: the table is from an older release, run step 47 again",
                base(&p.path)
            ));
        }
    }
    // Every species called: og viral report calls both when both pass.
    let ici: Vec<String> = keep
        .iter()
        .filter(|r| get(r, "call") == HHV6_INHERITED)
        .map(|r| get(r, "virus"))
        .collect();
    // HHV-6 DNA above what an integration gives: inheritance not assessed.
    let above: Vec<String> = keep
        .iter()
        .filter(|r| get(r, "call") == HHV6_ABOVE)
        .map(|r| get(r, "virus"))
        .collect();
    let human = get(&keep[0], "human_depth");
    // The HHV-6 species the viral panel holds, by accession (og viral
    // report knows them by these two): a custom panel can lack one or both,
    // and a species not in it was never tested.
    let species: Vec<&str> = ["HHV-6A", "HHV-6B"]
        .into_iter()
        .filter(|name| {
            keep.iter()
                .any(|r| hhv6_species(&get(r, "accession")) == Some(name))
        })
        .collect();
    // og viral report gives this call only when the BAM has no unplaced
    // unmapped read: nothing was looked in, for any genome of the panel.
    let no_unplaced_reads = keep.iter().any(|r| get(r, "call") == "not assessed");
    let hhv6 = if !ici.is_empty() || !above.is_empty() {
        let mut parts = Vec::new();
        if !ici.is_empty() {
            parts.push(format!("inherited integrated {} likely", ici.join(" and ")));
        }
        if !above.is_empty() {
            parts.push(format!(
                "{} DNA above the inherited level (inheritance not assessed)",
                above.join(" and ")
            ));
        }
        parts.join("; ")
    } else if species.is_empty() && no_unplaced_reads {
        "not assessed (HHV-6 is not in the viral panel; the BAM has no unplaced unmapped reads)"
            .to_owned()
    } else if species.is_empty() {
        "not assessed (HHV-6 is not in the viral panel)".to_owned()
    } else if no_unplaced_reads {
        "not assessed (the BAM has no unplaced unmapped reads)".to_owned()
    } else if human == "." {
        "not assessed (no human depth)".to_owned()
    } else if let [one] = species[..] {
        let other = if one == "HHV-6A" { "HHV-6B" } else { "HHV-6A" };
        format!("no integrated HHV-6 ({one} only: {other} is not in the viral panel)")
    } else {
        "no integrated HHV-6".to_owned()
    };
    // The genomes with counted reads, and an HHV-6 call that stands on depth:
    // that depth is of every primary alignment, so none of its reads may count
    // (mapping quality under 20, as where HHV-6A and HHV-6B are alike).
    let found: Vec<Value> = keep
        .iter()
        .filter(|r| {
            let n = get(r, "reads");
            matches!(get(r, "call").as_str(), HHV6_INHERITED | HHV6_ABOVE)
                || (isdigit(&n) && crate::int(&n).is_ok_and(|n| n > 0))
        })
        .cloned()
        .collect();
    let mut v = Obj::new()
        .set("hhv6", s(&hhv6))
        .set("human_depth", s(&human))
        .set("found", Value::Array(found))
        .set("genomes", count(keep.len()));
    // Written only when it holds, so every other summary reads as before.
    if no_unplaced_reads {
        v.put("no_unplaced_reads", Value::Bool(true));
    }
    Ok(Some((p, v.val())))
}

// --- step 49 --------------------------------------------------------------------

pub fn chip(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let (Some(p), Some(dp)) = (
        c.find1(format!("chip/{s_}_chip.tsv")),
        c.find1(format!("chip/{s_}_chip_depth.tsv")),
    ) else {
        return Ok(None);
    };
    let calls = table(&p.path, false)?;
    let depth = table(&dp.path, false)?;
    let need = [
        "gene",
        "protein_change",
        "vaf",
        "alt_reads",
        "depth",
        "status",
        "note",
    ];
    let head = first_line(&p.path)?;
    if need.iter().any(|k| !head.iter().any(|h| h == k)) {
        return Err(format!(
            "{} lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    let dneed = ["gene", "mean_depth", "detection_limit_vaf", "status"];
    if !depth.first_has(&dneed) {
        return Err(format!(
            "{} has no gene, mean_depth, detection_limit_vaf and status columns, or no row",
            base(&dp.path)
        ));
    }
    let chip: Vec<Value> = calls
        .rows
        .iter()
        .filter(|r| r.get("status").flatten() == Some("chip"))
        .map(|r| dots(r, &need))
        .collect();
    let mut high_keys = need.to_vec();
    high_keys.extend(["chrom", "pos", "ref", "alt", "filter"]);
    let hotspots: Vec<Value> = calls
        .rows
        .iter()
        .filter(|r| r.get("status").flatten() == Some(og_chip::report::HIGH_FRACTION_HOTSPOT))
        .map(|r| dots(r, &high_keys))
        .collect();
    let other = calls.rows.len() - chip.len() - hotspots.len();
    let mut covered = Vec::new();
    let mut limits = Vec::new();
    for r in &depth.rows {
        if r.get("status").flatten() == Some("covered") {
            // A covered gene's own limit, from each coding base's depth
            // (og chip report); a cell that is not a finite number adds none.
            if let Some(l) = r
                .get("detection_limit_vaf")
                .flatten()
                .and_then(|x| pycompat::num::parse_float(x).ok())
                .filter(|l| l.is_finite())
            {
                limits.push(l);
            }
            let x = r.get("mean_depth").flatten().ok_or_else(|| {
                py_error(
                    "TypeError",
                    "float() argument must be a string or a real number, not 'NoneType'",
                )
            })?;
            covered.push(pycompat::num::parse_float(x).map_err(|_| float_err(x))?);
        }
    }
    let med = if covered.is_empty() {
        None
    } else {
        // NaN has no ordering. Never let sorting move an invalid depth
        // away from the median and produce a usable sensitivity estimate.
        Some(
            pycompat::stats::median(covered)
                .map_err(|e| py_error(e.exception(), "cannot convert float NaN to integer"))?,
        )
    };
    // The stated limit is the median of the covered genes' own limits, as
    // og chip report states it, not the limit at the median depth: a gene
    // with an unread exon has a higher limit, or none, at the same mean.
    // A median depth that is not finite stays an unreadable table.
    if let Some(m) = med {
        og_chip::binom::finite_mean(m).map_err(|e| py_error("ValueError", &e.to_string()))?;
    }
    let limit = og_chip::report::stated_limit(limits).map_or(Value::Null, Value::Float);
    // The two share columns came after the first seven: a table without
    // them still reads, and the genes then lack them.
    let gene_keys: Vec<&str> = dneed
        .iter()
        .copied()
        .chain(
            ["callable_fraction", "assessable_fraction", "hotspot_depth"]
                .into_iter()
                .filter(|k| depth.has(k)),
        )
        .collect();
    let mut v = Obj::new()
        .set("calls", Value::Array(chip))
        .set("other", count(other))
        .set(
            "genes",
            Value::Array(depth.rows.iter().map(|r| dots(r, &gene_keys)).collect()),
        )
        .set("median_depth", med.map_or(Value::Null, Value::Float))
        .set("median_limit", limit)
        .set(
            "not_covered",
            Value::Array(
                depth
                    .rows
                    .iter()
                    .filter(|r| r.get("status").flatten() != Some("covered"))
                    .map(|r| opt_s(r.get("gene").flatten()))
                    .collect(),
            ),
        );
    if !hotspots.is_empty() {
        v.put("high_fraction_hotspots", Value::Array(hotspots));
    }
    // Which filters Mutect2 had, when the runner said (the same on every
    // row); an older table does not say, and the summary then has none.
    if depth.has(og_chip::report::FILTERS_COLUMN) {
        v = v.set(
            "filters",
            opt_s(
                depth
                    .rows
                    .first()
                    .and_then(|r| r.get(og_chip::report::FILTERS_COLUMN).flatten()),
            ),
        );
    }
    Ok(Some((p, v.val())))
}

// --- step 50 --------------------------------------------------------------------

/// Put older step 50 statuses in the current report's terms.
pub fn normalize_mei_site_status(site: &mut Value) {
    if let Value::Object(fields) = site
        && let Some(Value::Str(status)) = fields.get_mut("status")
    {
        match status.as_str() {
            "not callable" => *status = "not assessed".into(),
            "seen" => *status = "nearby call (unconfirmed)".into(),
            _ => {}
        }
    }
}

pub fn mei(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("mei/{}_mei_sites.tsv", c.s())) else {
        return Ok(None);
    };
    let sites = table(&p.path, false)?;
    let need = [
        "gene",
        "element",
        "condition",
        "inheritance",
        "status",
        "mean_depth",
        "call",
    ];
    if !sites.first_has(&need) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    let dir = p.path.rsplit_once('/').map_or("", |x| x.0);
    let cp = crate::join(dir, &format!("{}_mei.tsv", c.sample));
    if !c.index.is_file(&cp) {
        return Err(format!("{} is missing beside {}", base(&cp), base(&p.path)));
    }
    let calls = table(&cp, false)?;
    if ["chrom", "pos", "element", "copies"]
        .iter()
        .any(|k| !calls.has(k))
    {
        return Err(format!(
            "{} lacks a column of chrom, pos, element, copies",
            base(&cp)
        ));
    }
    let mut counts: std::collections::BTreeMap<String, usize> = Default::default();
    for r in &calls.rows {
        let e = r.get("element").flatten().unwrap_or("null").to_owned();
        *counts.entry(e).or_default() += 1;
    }
    let v = Obj::new()
        .set("calls", count(calls.rows.len()))
        .set(
            "by_element",
            Value::Object(counts.into_iter().map(|(k, n)| (k, count(n))).collect()),
        )
        .set(
            "sites",
            Value::Array(
                sites
                    .rows
                    .iter()
                    .map(|r| {
                        let mut site = dots(r, &need);
                        normalize_mei_site_status(&mut site);
                        site
                    })
                    .collect(),
            ),
        )
        .val();
    Ok(Some((p, v)))
}

// --- step 51 --------------------------------------------------------------------

const MOCHA_SUMMARY_KEYS: [&str; 12] = [
    "status",
    "message",
    "depth",
    "het_sites",
    "het_per_10mb",
    "chromosomes",
    "floor_read",
    "floor_min",
    "floor",
    "calls_mocha",
    "calls_reported",
    "phasing",
];
const MOCHA_CALL_KEYS: [&str; 11] = [
    "chrom",
    "start",
    "end",
    "length_mb",
    "arms",
    "type",
    "cell_fraction",
    "n_hets",
    "lod_baf_phase",
    "reported",
    "reason",
];

pub fn mosaic(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("mosaic/{s_}_mocha_summary.tsv")) else {
        return Ok(None);
    };
    let kv = metric_map(&table(&p.path, false)?, "metric", "value");
    if !matches!(kv_get(&kv, "status"), Some("assessed" | "not assessed")) {
        return Err(format!(
            "{} has no status row (assessed or not assessed)",
            base(&p.path)
        ));
    }
    let mut data = MOCHA_SUMMARY_KEYS
        .iter()
        .fold(Obj::new(), |o, k| o.set(k, s(&kv_dot(&kv, k))));
    let Some(cf) = c.find1(format!("mosaic/{s_}_mocha.tsv")) else {
        return Err(format!(
            "{} has no {}_mocha.tsv beside it",
            base(&p.path),
            c.sample
        ));
    };
    let head = first_line(&cf.path)?;
    if MOCHA_CALL_KEYS.iter().any(|k| !head.iter().any(|h| h == k)) {
        return Err(format!(
            "{} lacks a column of {}",
            base(&cf.path),
            MOCHA_CALL_KEYS.join(", ")
        ));
    }
    let rows: Table = table(&cf.path, false)?;
    let reported = |r: &pycompat::csv::DictRow| r.get("reported").flatten() == Some("yes");
    let calls: Vec<Value> = rows
        .rows
        .iter()
        .filter(|r| reported(r))
        .map(|r| dots(r, &MOCHA_CALL_KEYS))
        .collect();
    let n = calls.len();
    data.put("calls", Value::Array(calls));
    data.put(
        "not_reported",
        count(rows.rows.iter().filter(|r| !reported(r)).count()),
    );
    let said = kv_dot(&kv, "calls_reported");
    if said != "." && said != n.to_string() {
        return Err(format!(
            "{} has {n} reported calls, {} says {said}",
            base(&cf.path),
            base(&p.path)
        ));
    }
    Ok(Some((p, data.val())))
}

// --- step 48 --------------------------------------------------------------------

pub fn exomiser(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("exomiser/{}_exomiser_top.tsv", c.s())) else {
        return c.refused_family("exomiser", &format!("{}_exomiser_top.tsv", c.s()));
    };
    let t = table(&p.path, true)?;
    let header = first_line(&p.path)?;
    let need = [
        "rank",
        "gene",
        "moi",
        "exomiser_score",
        "phenotype_score",
        "variant",
        "genotype",
        "consequence",
        "hgvs",
        "acmg",
        "disease",
    ];
    if need.iter().any(|k| !header.iter().any(|h| h == k)) {
        return Err(format!(
            "{} lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    if t.rows.iter().any(|r| ragged(r, &need)) {
        return Err(format!(
            "{} has a line that does not have one field per column",
            base(&p.path)
        ));
    }
    let dir = p.path.rsplit_once('/').map_or("", |x| x.0);
    let tp = crate::join(dir, &format!("{}_exomiser_terms.tsv", c.sample));
    let mut terms = Vec::new();
    if c.index.is_file(&tp) {
        for r in table(&tp, true)?.rows {
            terms.push(
                Obj::new()
                    .set("id", get_default(&r, "hpo_id", ""))
                    .set("label", get_default(&r, "label", ""))
                    .val(),
            );
        }
    }
    // A family run (`--exomiser_family`, or EXOMISER_FAMILY of the bash step) leaves the
    // PED of its members beside the ranking: the genotype of each variant lists
    // them in that order, and it says who was taken as affected.
    let pp = crate::join(dir, &format!("{}_exomiser.ped", c.sample));
    let family = if c.index.is_file(&pp) {
        exomiser_family(&pp, c)?
    } else {
        None
    };
    let cell = |r: &pycompat::csv::DictRow, k: &str| s(r.get(k).flatten().unwrap_or(""));
    // The criteria Exomiser applied to each class (PP4 from the terms, PP5
    // from ClinVar among them). Optional: a table written before the column
    // existed gives no key.
    let evidence = header.iter().any(|h| h == "acmg_evidence");
    let mut genes: Vec<(String, Obj, Vec<Value>)> = Vec::new();
    for r in &t.rows {
        let rank = r.get("rank").flatten().unwrap_or("").to_owned();
        if genes.last().is_none_or(|g| g.0 != rank) {
            let o = ["rank", "gene", "moi", "exomiser_score", "phenotype_score"]
                .iter()
                .fold(Obj::new(), |o, k| o.set(k, cell(r, k)));
            genes.push((rank, o, Vec::new()));
        }
        let mut v = [
            "variant",
            "genotype",
            "consequence",
            "hgvs",
            "acmg",
            "disease",
        ]
        .iter()
        .fold(Obj::new(), |o, k| o.set(k, cell(r, k)));
        // Optional: `og exomiser report` labels each variant of a
        // genotyping-array run; older tables lack the column.
        if let Some(e) = r
            .get("call_evidence")
            .flatten()
            .filter(|e| !e.is_empty() && *e != ".")
        {
            v = v.set("call_evidence", s(e));
        }
        if evidence {
            v = v.set("acmg_evidence", cell(r, "acmg_evidence"));
        }
        let v = v.val();
        if let Some(g) = genes.last_mut() {
            g.2.push(v);
        }
    }
    let v = Obj::new().set("terms", Value::Array(terms)).set(
        "genes",
        Value::Array(
            genes
                .into_iter()
                .map(|(_, o, vs)| o.set("variants", Value::Array(vs)).val())
                .collect(),
        ),
    );
    let v = match family {
        Some(f) => v.set("family", f),
        None => v,
    };
    Ok(Some((p, v.val())))
}

/// The members of the PED `og exomiser prepare` wrote (family, id, father,
/// mother, sex, status; status 2 affected, 1 unaffected, anything else not
/// known), in its line order, which is the order of the genotypes in the
/// ranking. The proband is the sample the terms describe. An empty PED is what
/// a run on one person's VCF leaves, to replace the PED of an earlier family run
/// in the same folder: it is no family.
fn exomiser_family(path: &str, c: &Ctx<'_>) -> Result<Option<Value>, String> {
    let (mut members, mut people) = (Vec::new(), Vec::new());
    for line in super::util::lines(path)? {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 6 {
            return Err(format!(
                "{} has a line that does not have six fields",
                base(path)
            ));
        }
        let status = match f[5] {
            "2" => "affected",
            "1" => "unaffected",
            _ => "unknown",
        };
        members.push(Obj::new().set("id", s(f[1])).set("status", s(status)).val());
        people.push(f[1].to_owned());
    }
    if members.is_empty() {
        return Ok(None);
    }
    c.not_refused(&people)?;
    Ok(Some(
        Obj::new()
            .set("proband", s(c.sample))
            .set("members", Value::Array(members))
            .val(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn high_fraction_hotspots_are_named_outside_chip_and_other_counts() {
        let d = crate::testutil::Dir::new("chip-high");
        d.put("S/chip/S_chip.tsv",concat!(
            "gene\tchrom\tpos\tref\talt\tprotein_change\tvaf\talt_reads\tdepth\tfilter\tstatus\tnote\n",
            "DNMT3A\tchr2\t25234373\tC\tT\tR882H\t0.480\t19\t39\tPASS\thigh_fraction_hotspot\thotspot R882, origin unresolved\n",
            "JAK2\tchr9\t150\tG\tT\tV617F\t0.500\t20\t40\tgermline\thigh_fraction_hotspot\tV617F, origin unresolved\n",
            "JAK2\tchr9\t151\tC\tT\tV617L\t0.500\t20\t40\tPASS\tlikely_germline\tother\n",
            "JAK2\tchr9\t152\tG\tT\tV617F\t0.500\t20\t40\tfail\tfiltered\tfiltered\n",
        ));
        d.put(
            "S/chip/S_chip_depth.tsv",
            "gene\tmean_depth\tdetection_limit_vaf\tstatus\nJAK2\t40\t0.10\tcovered\nDNMT3A\t39\t0.11\tcovered\n",
        );
        std::fs::create_dir_all(d.0.join("assets")).unwrap();
        let v = crate::collect::collect(&crate::collect::Input {
            sample: "S".into(),
            sample_dir: d.0.join("S").to_string_lossy().into_owned(),
            declared_sex: None,
            assets: d.0.join("assets").to_string_lossy().into_owned(),
            group: crate::collect::Group::C,
            tables: String::new(),
        })
        .unwrap()
        .to_json();
        let data = ["sections", "chip", "data"]
            .into_iter()
            .fold(&v, |v, k| text_at(v, k).unwrap());
        assert_eq!(text_at(data, "calls"), Some(&Value::Array(vec![])));
        let Some(Value::Array(high)) = text_at(data, "high_fraction_hotspots") else {
            panic!("{data:?}")
        };
        assert_eq!(high.len(), 2);
        for (key, value) in [
            ("gene", "DNMT3A"),
            ("filter", "PASS"),
            ("protein_change", "R882H"),
            ("vaf", "0.480"),
            ("alt_reads", "19"),
            ("depth", "39"),
        ] {
            assert_eq!(text_at(&high[0], key), Some(&s(value)));
        }
        for (key, value) in [
            ("filter", "germline"),
            ("gene", "JAK2"),
            ("protein_change", "V617F"),
            ("depth", "40"),
            ("alt_reads", "20"),
            ("vaf", "0.500"),
            ("pos", "150"),
        ] {
            assert_eq!(text_at(&high[1], key), Some(&s(value)));
        }
        assert_eq!(text_at(data, "other"), Some(&count(2)));
    }

    /// The summary's viral data from `og viral report`'s table.
    fn viral_data(rows: &str) -> Value {
        let d = crate::testutil::Dir::new("viral-hhv6");
        d.put(
            "S/viral/S_viral.tsv",
            format!(
                "virus\taccession\tlength\treads\tbreadth\tmean_depth\tmode_depth\thuman_depth\trelative_depth\tcopies_per_cell\tcall\tnote\n{rows}"
            ),
        );
        std::fs::create_dir_all(d.0.join("assets")).unwrap();
        let input = crate::collect::Input {
            sample: "S".into(),
            sample_dir: d.0.join("S").to_string_lossy().into_owned(),
            declared_sex: None,
            assets: d.0.join("assets").to_string_lossy().into_owned(),
            group: crate::collect::Group::C,
            tables: String::new(),
        };
        let v = crate::collect::collect(&input).unwrap().to_json();
        let at = |v: &Value, k: &str| match v {
            Value::Object(m) => m[k].clone(),
            _ => panic!("{k}"),
        };
        at(&at(&at(&v, "sections"), "viral"), "data")
    }

    fn hhv6_line(rows: &str) -> Value {
        match viral_data(rows) {
            Value::Object(m) => m["hhv6"].clone(),
            v => panic!("{v:?}"),
        }
    }

    /// Red first (#411 trait-56, trait-53): both species called are both
    /// named, and a table og could not assess says so.
    #[test]
    fn the_hhv6_line_names_both_species_and_not_assessed() {
        let row = |v: &str, call: &str| {
            let acc = match v {
                "HHV-6A" => "NC_001664.4",
                "HHV-6B" => "NC_000898.1",
                _ => "NC_007605.1",
            };
            format!("{v}\t{acc}\t2000\t400\t1.0000\t15.000\t15\t30.00\t0.500\t1.0000\t{call}\t\n")
        };
        let ici = "inherited integrated HHV-6 likely";
        assert_eq!(
            hhv6_line(&(row("HHV-6A", ici) + &row("HHV-6B", ici))),
            Value::Str("inherited integrated HHV-6A and HHV-6B likely".into())
        );
        assert_eq!(
            hhv6_line(&row("HHV-6B", ici)),
            Value::Str("inherited integrated HHV-6B likely".into())
        );
        assert_eq!(
            hhv6_line(&row("HHV-6B", "not assessed")),
            Value::Str("not assessed (the BAM has no unplaced unmapped reads)".into())
        );
        assert_eq!(
            hhv6_line(&(row("HHV-6A", "not found") + &row("HHV-6B", "not found"))),
            Value::Str("no integrated HHV-6".into())
        );
    }

    /// A custom viral panel can lack HHV-6: a species not in it was never
    /// tested, so the negative names only the species the table holds, and
    /// a panel with neither says HHV-6 was not assessed.
    #[test]
    fn the_hhv6_negative_names_only_the_species_in_the_panel() {
        let row = |v: &str, acc: &str| {
            format!("{v}\t{acc}\t2000\t0\t0.0000\t0.000\t0\t30.00\t0.000\t.\tnot found\t\n")
        };
        assert_eq!(
            hhv6_line(&row("HHV-6B", "NC_000898.1")),
            Value::Str(
                "no integrated HHV-6 (HHV-6B only: HHV-6A is not in the viral panel)".into()
            )
        );
        assert_eq!(
            hhv6_line(&row("HHV-6A", "NC_001664.4")),
            Value::Str(
                "no integrated HHV-6 (HHV-6A only: HHV-6B is not in the viral panel)".into()
            )
        );
        assert_eq!(
            hhv6_line(&row("EBV", "NC_007605.1")),
            Value::Str("not assessed (HHV-6 is not in the viral panel)".into())
        );
    }

    /// The two reasons a virus was not assessed are kept apart: HHV-6 not in
    /// the panel, and a BAM with no unplaced unmapped read. With both, the
    /// HHV-6 line names both, and the BAM's reason is on the whole section.
    #[test]
    fn each_reason_hhv6_was_not_assessed_is_named() {
        let row = |v: &str, acc: &str, call: &str| {
            format!("{v}\t{acc}\t2000\t0\t0.0000\t0.000\t0\t30.00\t0.000\t.\t{call}\t\n")
        };
        let ebv = |call: &str| row("EBV", "NC_007605.1", call);
        let full = |call: &str| {
            row("HHV-6A", "NC_001664.4", call) + &row("HHV-6B", "NC_000898.1", call) + &ebv(call)
        };
        for (rows, line, no_reads) in [
            (full("not found"), "no integrated HHV-6", false),
            (
                full("not assessed"),
                "not assessed (the BAM has no unplaced unmapped reads)",
                true,
            ),
            (
                ebv("not found"),
                "not assessed (HHV-6 is not in the viral panel)",
                false,
            ),
            (
                ebv("not assessed"),
                "not assessed (HHV-6 is not in the viral panel; the BAM has no unplaced unmapped reads)",
                true,
            ),
        ] {
            let Value::Object(data) = viral_data(&rows) else {
                panic!("viral data")
            };
            assert_eq!(data["hhv6"], Value::Str(line.into()));
            assert_eq!(
                data.get("no_unplaced_reads"),
                no_reads.then_some(&Value::Bool(true)),
                "{line}"
            );
        }
    }

    #[test]
    fn an_exomiser_family_run_keeps_its_members_in_the_order_of_the_genotypes() {
        let d = crate::testutil::Dir::new("exomiser-family");
        let top = "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease\n\
                   1\tG\tAD\t0.9\t0.8\tchr1:5 A>G\t0/0:0/1:0/1\tmissense_variant\tp.X\tPATHOGENIC\t.\n";
        d.put("sample/exomiser/S_exomiser_top.tsv", top);
        d.put(
            "sample/exomiser/S_exomiser.ped",
            "family\tS\tF\tM\t1\t2\nfamily\tF\t0\t0\t1\t1\nfamily\tM\t0\t0\t2\t0\n",
        );
        let root = d.path("sample");
        let collect = || {
            let index = crate::collect::scan::FolderIndex::walk_within(std::path::Path::new(&root))
                .unwrap();
            let c = Ctx {
                sample: "S",
                dir: &root,
                assets: "",
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            exomiser(&c).map(|x| x.unwrap().1)
        };
        // A ranking still in its place, of a family whose check refused it.
        let m = d.put(
            "fam/members.tsv",
            "sample\tsequenced\trun\nS\tyes\tr\nF\tyes\tr\nM\tyes\tr\n",
        );
        let mark = og_pedigree::run_mark::of_members(m).unwrap();
        let check = |verdict: &str| {
            let text = format!("sample_a\tsample_b\tverdict\trun\nS\tF\t{verdict}\t{mark}\n");
            d.put("fam/relationships.tsv", text);
        };
        check("mismatch");
        assert_eq!(collect().unwrap_err(), crate::collect::REFUSED_FAMILY);
        check("ok");
        let data = collect().unwrap();
        let family = text_at(&data, "family").expect("a PED beside the ranking is a family run");
        assert_eq!(text_at(family, "proband"), Some(&Value::Str("S".into())));
        let Some(Value::Array(members)) = text_at(family, "members") else {
            panic!("no members");
        };
        let got: Vec<(&Value, &Value)> = members
            .iter()
            .map(|m| (text_at(m, "id").unwrap(), text_at(m, "status").unwrap()))
            .collect();
        let want: Vec<(Value, Value)> = [("S", "affected"), ("F", "unaffected"), ("M", "unknown")]
            .iter()
            .map(|(a, b)| (Value::Str((*a).into()), Value::Str((*b).into())))
            .collect();
        assert_eq!(got, want.iter().map(|(a, b)| (a, b)).collect::<Vec<_>>());
        // The ranking of a refused family is moved beside this folder: the
        // section does not show it, and says why.
        std::fs::rename(
            d.path("sample/exomiser"),
            d.path("sample/exomiser.refused-family"),
        )
        .unwrap();
        let index =
            crate::collect::scan::FolderIndex::walk_within(std::path::Path::new(&root)).unwrap();
        let moved = Ctx {
            sample: "S",
            dir: &root,
            assets: "",
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        assert_eq!(
            exomiser(&moved).unwrap_err(),
            crate::collect::REFUSED_FAMILY
        );
        std::fs::rename(
            d.path("sample/exomiser.refused-family"),
            d.path("sample/exomiser"),
        )
        .unwrap();
        // The control: with no PED, the section has no family key.
        std::fs::remove_file(d.path("sample/exomiser/S_exomiser.ped")).unwrap();
        assert!(text_at(&collect().unwrap(), "family").is_none());
        // A run on one person's VCF leaves an empty PED over the one of an
        // earlier family run in the same folder: that is no family either.
        d.put("sample/exomiser/S_exomiser.ped", "");
        assert!(text_at(&collect().unwrap(), "family").is_none());
    }

    /// The criteria Exomiser applied (`acmg_evidence`) reach each variant,
    /// so the reports can show whether PP4 (the symptom terms) or PP5
    /// (ClinVar) raised the class; a table written before the column
    /// existed gives no key.
    #[test]
    fn exomiser_variants_keep_the_acmg_criteria_when_the_table_has_them() {
        let d = crate::testutil::Dir::new("exomiser-evidence");
        let root = d.path("sample");
        let variant = |top: &str| {
            d.put("sample/exomiser/S_exomiser_top.tsv", top);
            let index = crate::collect::scan::FolderIndex::walk(std::path::Path::new(&root));
            let c = Ctx {
                sample: "S",
                dir: &root,
                assets: "",
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            let (_, data) = exomiser(&c).unwrap().unwrap();
            let Some(Value::Array(genes)) = text_at(&data, "genes") else {
                panic!("missing genes");
            };
            let Value::Object(g) = &genes[0] else {
                panic!()
            };
            let Some(Value::Array(vs)) = g.get("variants") else {
                panic!("missing variants");
            };
            let Value::Object(v) = &vs[0] else { panic!() };
            v.clone()
        };
        let with = variant(
            "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tacmg_evidence\tdisease\n\
             1\tA\tAD\t0.9\t0.8\tchr1:10 A>G\t0/1\tmissense_variant\tc.1A>G\tLIKELY_PATHOGENIC\tPM2,PP4\tA disease\n",
        );
        assert_eq!(with.get("acmg_evidence"), Some(&s("PM2,PP4")));
        let without = variant(
            "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease\n\
             1\tA\tAD\t0.9\t0.8\tchr1:10 A>G\t0/1\tmissense_variant\tc.1A>G\tLIKELY_PATHOGENIC\tA disease\n",
        );
        assert!(!without.contains_key("acmg_evidence"), "{without:?}");
        assert_eq!(without.get("acmg"), Some(&s("LIKELY_PATHOGENIC")));
    }

    #[test]
    fn exomiser_terms_follow_the_collectors_sample_path_policy() {
        let d = crate::testutil::Dir::new("exomiser-companion");
        d.put(
            "sample/exomiser/S_exomiser_top.tsv",
            "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease\n",
        );
        d.put("sample/staged.tsv", "hpo_id\tlabel\nFIXTURE\tStaged term\n");
        d.put(
            "external.tsv",
            "hpo_id\tlabel\nEXTERNAL\tExternal fixture\n",
        );
        let sidecar = d.path("sample/exomiser/S_exomiser_terms.tsv");
        let root = d.path("sample");
        let count_terms = |index: &crate::collect::scan::FolderIndex| {
            let c = Ctx {
                sample: "S",
                dir: &root,
                assets: "",
                tables: "",
                index,
                secondary_findings: true,
            };
            let (_, data) = exomiser(&c).unwrap().unwrap();
            let Some(Value::Array(terms)) = text_at(&data, "terms") else {
                panic!("missing terms array");
            };
            terms.len()
        };
        let path = std::path::Path::new(&root);
        std::os::unix::fs::symlink("../staged.tsv", &sidecar).unwrap();
        assert_eq!(
            count_terms(&crate::collect::scan::FolderIndex::walk_within(path).unwrap()),
            1
        );

        std::fs::remove_file(&sidecar).unwrap();
        std::os::unix::fs::symlink("../../external.tsv", &sidecar).unwrap();
        assert_eq!(
            count_terms(&crate::collect::scan::FolderIndex::walk_within(path).unwrap()),
            0
        );
        assert_eq!(
            count_terms(&crate::collect::scan::FolderIndex::walk(path)),
            1
        );
    }

    /// Red first: HHV-6 far above one copy per cell is never "no integrated
    /// HHV-6" nor inherited; the line says inheritance was not assessed.
    #[test]
    fn red_first_hhv6_above_the_inherited_level_is_not_no_integration() {
        let row = |v: &str, call: &str| {
            let (mode, depth, copies) = if call == HHV6_ABOVE {
                ("90", "3.000", "6.0000")
            } else {
                ("15", "0.500", "1.0000")
            };
            format!(
                "{v}\tNC\t2000\t4000\t1.0000\t{mode}.000\t{mode}\t30.00\t{depth}\t{copies}\t{call}\t\n"
            )
        };
        let above = "HHV-6 DNA above the inherited level";
        assert_eq!(
            hhv6_line(&row("HHV-6B", above)),
            Value::Str("HHV-6B DNA above the inherited level (inheritance not assessed)".into())
        );
        assert_eq!(
            hhv6_line(&(row("HHV-6A", "inherited integrated HHV-6 likely") + &row("HHV-6B", above))),
            Value::Str(
                "inherited integrated HHV-6A likely; HHV-6B DNA above the inherited level (inheritance not assessed)"
                    .into()
            )
        );
    }

    /// Red first (#2153): a call that stands on depth keeps its row when none
    /// of its reads counted; a negative without reads stays out.
    #[test]
    fn red_first_a_depth_call_without_counted_reads_keeps_its_row() {
        let rows = "HHV-6A\tNC_001664.4\t2000\t0\t0.0000\t15.000\t15\t30.00\t0.500\t1.0000\tinherited integrated HHV-6 likely\tnote A\n\
            HHV-6B\tNC_000898.1\t2000\t0\t0.0000\t90.000\t90\t30.00\t3.000\t6.0000\tHHV-6 DNA above the inherited level\tnote B\n\
            EBV\tNC_007605.1\t2000\t0\t0.0000\t0.000\t0\t30.00\t0.000\t.\tnot found\t\n";
        let Value::Object(data) = viral_data(rows) else {
            panic!()
        };
        let Value::Array(found) = &data["found"] else {
            panic!()
        };
        let cells = |k: &str| -> Vec<Value> {
            found
                .iter()
                .map(|r| text_at(r, k).unwrap().clone())
                .collect()
        };
        assert_eq!(cells("virus"), ["HHV-6A", "HHV-6B"].map(s));
        assert_eq!(cells("relative_depth"), ["0.500", "3.000"].map(s));
        assert_eq!(cells("note"), ["note A", "note B"].map(s));
        assert_eq!(data["genomes"], count(3));
    }

    /// The error of a table og cannot read rightly, or its HHV-6 line.
    fn viral_state(head_call: &str, acc: &str, depth: &str, call: &str) -> String {
        let d = crate::testutil::Dir::new("viral-release");
        d.put(
            "sample/viral/S_viral.tsv",
            format!(
                "virus\taccession\treads\tbreadth\trelative_depth\tcopies_per_cell\t{head_call}\thuman_depth\tnote\n\
                 HHV-6B\t{acc}\t400\t1.0000\t{depth}\t1.0000\t{call}\t30.00\t\n"
            ),
        );
        let root = d.path("sample");
        let index = crate::collect::scan::FolderIndex::walk(std::path::Path::new(&root));
        let c = Ctx {
            sample: "S",
            dir: &root,
            assets: "",
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        match viral(&c) {
            Err(e) => e,
            Ok(Some((_, Value::Object(m)))) => {
                let Value::Array(found) = &m["found"] else {
                    panic!()
                };
                // Under either column name the summary says `call`.
                assert!(found.iter().all(|r| text_at(r, "call") == Some(&s(call))));
                match &m["hhv6"] {
                    Value::Str(x) => x.clone(),
                    v => panic!("{v:?}"),
                }
            }
            _ => panic!("no viral section"),
        }
    }

    /// Red first (#2153): a table of another release is read rightly or
    /// refused, never turned into a wrong HHV-6 line.
    #[test]
    fn red_first_a_viral_table_of_another_release_is_read_rightly_or_refused() {
        const B: &str = "NC_000898.1";
        let above = "HHV-6B DNA above the inherited level (inheritance not assessed)";
        assert_eq!(viral_state("call_v2", B, "3.000", HHV6_ABOVE), above);
        assert_eq!(viral_state("call", B, "3.000", HHV6_ABOVE), above);
        // An older table that calls 3x the human depth inherited.
        let old = viral_state("call", B, "3.000", HHV6_INHERITED);
        assert!(old.contains("run step 47 again"), "{old}");
        // Controls: up to 1.300, an older table reads as before.
        for depth in ["0.500", "1.300"] {
            assert_eq!(
                viral_state("call", B, depth, HHV6_INHERITED),
                "inherited integrated HHV-6B likely"
            );
        }
        // A call of a later release, on HHV-6 and (control) on another virus.
        let new = viral_state("call", B, "3.000", "a later call");
        assert!(new.contains("unknown call"), "{new}");
        assert_eq!(
            viral_state("call", "NC_007605.1", "3.000", "a later call"),
            "not assessed (HHV-6 is not in the viral panel)"
        );
    }

    #[test]
    fn exomiser_keeps_the_array_label_of_each_variant() {
        let d = crate::testutil::Dir::new("exomiser-array");
        let head = "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease";
        let row =
            "1\tGENEA\tAD\t0.950\t0.800\t1:100 A>G\t0/1\tstop_gained\tGENEA:c.1A>G\tPATHOGENIC\t.";
        let root = d.path("sample");
        let read = |top: &str| {
            d.put("sample/exomiser/S_exomiser_top.tsv", top);
            let index = crate::collect::scan::FolderIndex::walk(std::path::Path::new(&root));
            let c = Ctx {
                sample: "S",
                dir: &root,
                assets: "",
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            let (_, data) = exomiser(&c).unwrap().unwrap();
            let Value::Object(top) = data else { panic!() };
            let Some(Value::Array(genes)) = top.get("genes") else {
                panic!()
            };
            let Value::Object(g) = &genes[0] else {
                panic!()
            };
            let Some(Value::Array(vs)) = g.get("variants") else {
                panic!()
            };
            let Value::Object(v) = &vs[0] else { panic!() };
            v.get("call_evidence").cloned()
        };
        let label = og_clinvar::ARRAY_REVIEW;
        assert_eq!(
            read(&format!("{head}\tcall_evidence\n{row}\t{label}\n")),
            Some(Value::Str(label.into()))
        );
        assert_eq!(read(&format!("{head}\n{row}\n")), None);
    }
}
