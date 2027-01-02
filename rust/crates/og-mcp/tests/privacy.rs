//! The privacy rules of `og mcp`, as pairs: two genome folders that differ
//! only in a result the server keeps closed must give the same bytes. Each
//! pair also has its control, the same pair with the result opened, which
//! must differ, so a pair that cannot tell the two apart fails.
//!
//! The summaries use the public synthetic fixture
//! `tests/parity/golden/summary-collect/all/all.json` and case-specific
//! synthetic rows. The gene lists come from the checkout's `assets/`.
//!
//! The red control (Guard's rust job): built with `planted-count-closed`,
//! og_findings counts one closed result, and `a_closed_act_result_leaves_no_trace`
//! must fail.

use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use og_mcp::tools::findings::NOT_COVERED;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

const HASH: &str = "0123456789abcdef0123456789abcdef01234567";
const SHOWN: &str = "cd /d && /x/scripts/run-all.sh S1 male";
const OPTED_OUT: &str = "cd /d && CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S1 male";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn fixture() -> Value {
    let p = repo().join("tests/parity/golden/summary-collect/all/all.json");
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The fixture with only `sections` kept, its ClinVar hits limited to
/// `genes`, and its CPSR rows (results to act on) limited to `cpsr`.
fn summary(genes: &[&str], cpsr: &[&str]) -> Value {
    let mut v = fixture();
    let all = v["sections"].as_object().unwrap().clone();
    let mut kept = serde_json::Map::new();
    let mut clinvar = all["clinvar"].clone();
    let hits: Vec<Value> = clinvar["data"]["hits"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|h| genes.contains(&h["gene"].as_str().unwrap()))
        .cloned()
        .collect();
    assert_eq!(
        hits.len(),
        genes.len(),
        "the fixture has a hit in each of {genes:?}"
    );
    clinvar["data"]["count"] = json!(hits.len());
    clinvar["data"]["hits"] = Value::Array(hits);
    kept.insert("clinvar".into(), clinvar);
    if !cpsr.is_empty() {
        let mut c = all["cpsr"].clone();
        let plp: Vec<Value> = c["data"]["plp"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| cpsr.contains(&r["gene"].as_str().unwrap()))
            .cloned()
            .collect();
        c["data"]["plp"] = Value::Array(plp);
        kept.insert("cpsr".into(), c);
    }
    v["sections"] = Value::Object(kept);
    v
}

struct Genome {
    dir: PathBuf,
}

impl Drop for Genome {
    fn drop(&mut self) {
        let _ = std::fs::set_permissions(&self.dir, std::fs::Permissions::from_mode(0o700));
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The `logs/run_status.tsv` of a run started with `command`, with every
/// switch named on its `switches` line (`None`: no such line) and `extra`
/// meta lines.
fn status(command: &str, switches: Option<&str>, extra: &str) -> String {
    let switches = switches.map_or_else(String::new, |s| format!("meta\tswitches\t{s}\n"));
    format!(
        "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcommand\t{command}\n{switches}{extra}meta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\n"
    )
}

fn all_switches() -> String {
    og_recheck::rerun::SWITCHES.join(" ")
}

/// A genome folder with folder `S1` holding `summary` and a run started
/// with `command`.
fn genome(name: &str, summary: &Value, command: &str) -> Genome {
    genome_status(
        name,
        summary,
        &status(command, Some(&all_switches()), ""),
        None,
    )
}

/// A genome folder with folder `S1` holding `summary`, `run_status` as its
/// `logs/run_status.tsv`, and `saved` as its saved secondary-findings
/// preference.
fn genome_status(name: &str, summary: &Value, run_status: &str, saved: Option<&str>) -> Genome {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-mcp-privacy-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let s1 = dir.join("genomes/S1");
    std::fs::create_dir_all(s1.join("logs")).unwrap();
    std::fs::write(s1.join("summary.json"), summary.to_string()).unwrap();
    std::fs::write(s1.join("logs/run_status.tsv"), run_status).unwrap();
    if let Some(saved) = saved {
        std::fs::write(s1.join(".owngenome-secondary-findings"), saved).unwrap();
    }
    std::fs::create_dir_all(dir.join("state")).unwrap();
    Genome { dir }
}

fn server(g: &Genome, open: &[Kind]) -> Server {
    let settings = Settings {
        genome_dir: std::fs::canonicalize(g.dir.join("genomes")).unwrap(),
        state_dir: std::fs::canonicalize(g.dir.join("state")).unwrap(),
        assets: Some(repo().join("assets")),
        share: Share::Findings,
        samples: BTreeMap::from([("me".to_owned(), "S1".to_owned())]),
        open: BTreeMap::from([(
            "me".to_owned(),
            open.iter().copied().collect::<BTreeSet<_>>(),
        )]),
    };
    Server::new(og_mcp::env(settings, HASH).map_err(|e| e.0).unwrap())
}

/// The answer as the client gets it, and whether it is an error.
fn call(s: &Server, tool: &str, args: Value) -> (String, bool) {
    let Value::Object(a) = args else {
        panic!("arguments are an object")
    };
    let (r, _, _) = s.call(tool, Some(a)).expect("a listed tool");
    (serde_json::to_string(&r).unwrap(), r.is_error == Some(true))
}

fn structured(s: &Server, tool: &str, args: Value) -> Value {
    let Value::Object(a) = args else {
        panic!("arguments are an object")
    };
    let (r, _, _) = s.call(tool, Some(a)).expect("a listed tool");
    assert_ne!(r.is_error, Some(true), "{r:?}");
    r.structured_content.unwrap()
}

/// Every answer both tools give on the first pages.
fn answers(s: &Server) -> Vec<String> {
    let mut out = vec![call(s, "og_status", json!({})).0];
    for args in [
        json!({}),
        json!({"limit": 50}),
        json!({"level": "act"}),
        json!({"level": "review", "limit": 50}),
        json!({"limit": 1, "offset": 1}),
    ] {
        out.push(call(s, "og_findings", args).0);
    }
    out
}

fn ids(v: &Value) -> Vec<String> {
    v["items"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["id"].as_str().unwrap().to_owned())
        .collect()
}

fn synthetic_hit(gene: &str, chrom: &str, pos: u64, alleles: [&str; 2], genotype: &str) -> Value {
    json!({
        "gene": gene, "chrom": chrom, "pos": pos, "ref": alleles[0], "alt": alleles[1],
        "genotype": genotype, "significance": "Pathogenic", "stars": 3, "dp": 30, "gq": 90
    })
}

fn add_secondary_finding(summary: &mut Value, gene: &str, variant: &str, genotype: &str) {
    summary["sections"]["clinical"] = json!({
        "title": "Clinical filter", "step": "23", "state": "ok",
        "data": {"acmg_sf": {
            "version": "ACMG SF", "clinvar_hits": [{
                "gene": gene, "variant": variant, "genotype": genotype, "significance": "Pathogenic"
            }], "high_impact": [], "structural": [], "not_reported": []
        }}
    });
}

#[test]
fn dominant_ret_allele_stays_in_review_without_an_open_secondary_finding() {
    let mut v = summary(&[], &[]);
    let mut hit = synthetic_hit("RET", "chr10", 43610000, ["C", "T"], "het");
    hit["clinvar_condition"] = json!("Multiple endocrine neoplasia type 2");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    v["sections"]["carrier"] = json!({
        "title": "Carrier list", "step": "06", "state": "ok",
        "data": {"carriers": [{
            "gene": "RET", "variant": "chr10:43610000 C>T", "genotype": "het",
            "inheritance": "AR", "dominant": "AD", "condition": "Hirschsprung disease; and 1 other",
            "significance": "Pathogenic", "stars": 3
        }]}
    });
    let both = [Kind::Act, Kind::Sensitive];
    let no_sf = genome("ret-review", &v, SHOWN);
    let ret = |g: &Genome, open: &[Kind], level: &str| {
        structured(
            &server(g, open),
            "og_findings",
            json!({"gene": "RET", "level": level}),
        )
    };
    let review = ret(&no_sf, &both, "review");
    assert_eq!(ids(&review), ["clinvar-ret-chr10-43610000-c-t"], "{review}");
    assert_eq!(review["total"], 1);
    assert_eq!(ret(&no_sf, &both, "carrier")["total"], 0);

    add_secondary_finding(&mut v, "RET", "chr10:43610000 C>T", "het");
    let with_sf = genome("ret-act", &v, SHOWN);
    let act = ret(&with_sf, &both, "act");
    assert_eq!(ids(&act), ["sf-ret-chr10-43610000-c-t"], "{act}");
    assert_eq!(ret(&with_sf, &both, "review")["total"], 0);
    assert_eq!(ret(&with_sf, &both, "carrier")["total"], 0);
    let with_optout = genome("ret-optout", &v, OPTED_OUT);
    assert_eq!(ret(&with_optout, &both, "review")["total"], 0);
    assert_eq!(ret(&with_optout, &both, "carrier")["total"], 0);
    assert_eq!(ret(&with_optout, &both, "act")["total"], 0);
    let baseline = genome("ret-closed-baseline", &summary(&[], &[]), SHOWN);
    assert_eq!(
        answers(&server(&with_sf, &[Kind::Sensitive])),
        answers(&server(&baseline, &[Kind::Sensitive]))
    );
}

#[test]
fn a_grouped_finding_keeps_clinvar_evidence_after_cpsr_evidence() {
    let mut v = summary(&[], &["APC"]);
    let mut hit = synthetic_hit("APC", "chr5", 112000000, ["A", "G"], "het");
    hit["clinvar_condition"] = json!("Synthetic test condition");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    v["sections"]["cpsr"]["data"]["plp"][0] = json!({
        "gene": "APC", "variant": "chr5:112000000 A>G", "genotype": "het",
        "final": "Pathogenic", "authority": "CPSR", "clinvar": "Pathogenic",
        "cpsr": "Likely pathogenic", "inheritance": "AD"
    });
    let g = genome("merged-evidence", &v, SHOWN);
    let result = structured(
        &server(&g, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"gene": "APC"}),
    );
    assert_eq!(result["total"], 1, "{result}");
    let item = &result["items"][0];
    let evidence = item["evidence"].as_array().unwrap();
    assert!(
        evidence
            .iter()
            .any(|e| e["value"] == "Synthetic test condition"),
        "{item}"
    );
    assert!(item.get("evidence_omitted").is_none(), "{item}");
}

#[test]
fn same_allele_keeps_visible_source_genes() {
    let mut v = summary(&[], &[]);
    let hit = synthetic_hit("BRCA1,NBR2", "chr17", 1234567, ["A", "G"], "het");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    let both = [Kind::Act, Kind::Sensitive];
    let before = genome("multi-gene-clinvar", &v, SHOWN);
    let for_gene = |g: &Genome, can_open: &[Kind], gene: &str| {
        structured(&server(g, can_open), "og_findings", json!({"gene": gene}))
    };
    assert_eq!(for_gene(&before, &both, "NBR2")["total"], 1);

    add_secondary_finding(&mut v, "BRCA1", "chr17:1234567 A>G", "het");
    let after = genome("multi-gene-grouped", &v, SHOWN);
    let act = for_gene(&after, &both, "BRCA1");
    assert_eq!(act["total"], 1, "{act}");
    assert_eq!(ids(&act), ["sf-brca1-chr17-1234567-a-g"], "{act}");
    let via_other_gene = for_gene(&after, &both, "NBR2");
    assert_eq!(ids(&via_other_gene), ids(&act), "{via_other_gene}");
    assert_eq!(for_gene(&after, &[Kind::Sensitive], "NBR2")["total"], 0);
}

#[test]
fn same_position_hfe_alleles_keep_separate_dispositions() {
    let mut v = summary(&[], &[]);
    let a = synthetic_hit("HFE", "chr6", 26092913, ["G", "A"], "hom");
    let t = synthetic_hit("HFE", "chr6", 26092913, ["G", "T"], "het");
    v["sections"]["clinvar"]["data"]["hits"] = json!([a, t]);
    v["sections"]["clinvar"]["data"]["count"] = json!(2);
    add_secondary_finding(&mut v, "HFE", "chr6:26092913 G>A", "hom");
    let g = genome("hfe-distinct-alleles", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let out = structured(&s, "og_findings", json!({"gene": "HFE"}));
    assert_eq!(out["total"], 2, "{out}");
    assert_eq!(out["counts"]["act"], 1);
    assert_eq!(out["counts"]["review"], 1);
    assert_eq!(
        ids(&out),
        ["sf-hfe-chr6-26092913-g-a", "clinvar-hfe-chr6-26092913-g-t"]
    );
    let review = structured(&s, "og_findings", json!({"gene": "HFE", "level": "review"}));
    assert_eq!(ids(&review), ["clinvar-hfe-chr6-26092913-g-t"], "{review}");
}

#[test]
fn secondary_findings_opted_out_leave_no_trace() {
    // BTD is an ACMG SF gene outside the sensitive list: only the run's
    // opt-out closes it, and it must close it although sensitive is open.
    let both = [Kind::Act, Kind::Sensitive];
    let a = genome("sf-a", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let b = genome("sf-b", &summary(&["CFTR", "GJB2", "BTD"], &[]), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
    let shown = genome("sf-shown", &summary(&["CFTR", "GJB2", "BTD"], &[]), SHOWN);
    let v = structured(&server(&shown, &both), "og_findings", json!({"limit": 50}));
    assert!(ids(&v).iter().any(|i| i.contains("btd")), "control: {v}");
    // An unknown setting (no command recorded) closes it too.
    let unknown = genome("sf-unknown", &summary(&["CFTR", "GJB2", "BTD"], &[]), "");
    assert_eq!(
        answers(&server(&a, &both))[1..],
        answers(&server(&unknown, &both))[1..]
    );
}

/// A closed hit at a known lab-construct site has a caveat of its own, and the
/// ClinVar card a line that names the hit. Neither tells of it.
#[test]
fn a_closed_hit_at_a_construct_site_leaves_no_trace() {
    let with = |gene: Option<&str>, check: &str| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        if let Some(gene) = gene {
            let (chrom, pos) = match gene {
                "PAH" => ("chr12", 102840000),
                _ => ("chr3", 15645186),
            };
            let mut hit = synthetic_hit(gene, chrom, pos, ["G", "C"], "het");
            hit["cdna"] = json!({"check": check, "note": "", "alt_reads": 12, "alt_clipped": 0,
                "ref_reads": 30, "ref_clipped": 0, "construct": "a test vector"});
            let data = &mut v["sections"]["clinvar"]["data"];
            data["hits"].as_array_mut().unwrap().push(hit);
        }
        v
    };
    let both = [Kind::Act, Kind::Sensitive];
    let none = genome("construct-none", &with(None, "clear"), OPTED_OUT);
    let none = answers(&server(&none, &both));
    for check in ["clear", "flagged", "not_checked"] {
        let g = genome("construct-btd", &with(Some("BTD"), check), OPTED_OUT);
        assert_eq!(answers(&server(&g, &both)), none, "{check}");
    }
    // The same hit in an open gene has its caveat, and so has the hit in the
    // closed gene once it is open.
    for (name, gene, command) in [
        ("construct-pah", "PAH", OPTED_OUT),
        ("construct-open", "BTD", SHOWN),
    ] {
        let g = genome(name, &with(Some(gene), "flagged"), command);
        let out = structured(&server(&g, &both), "og_findings", json!({"gene": gene}));
        assert_eq!(out["total"], 1, "{out}");
        assert_eq!(
            out["items"][0]["caveats"],
            json!([og_caveat::CONSTRUCT_FLAGGED_CAVEAT])
        );
    }
}

#[test]
fn a_closed_act_result_leaves_no_trace() {
    // APC: a result to act on (CPSR), in a gene no other row names.
    let sensitive = [Kind::Sensitive];
    let a = genome("act-a", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    let mut with_cpsr = summary(&["CFTR", "GJB2"], &["APC"]);
    let apc = &mut with_cpsr["sections"]["cpsr"]["data"]["plp"][0];
    apc["final"] = json!("Pathogenic");
    apc["clinvar"] = json!("Pathogenic");
    let b = genome("act-b", &with_cpsr, SHOWN);
    assert_eq!(
        answers(&server(&a, &sensitive)),
        answers(&server(&b, &sensitive))
    );
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({}),
    );
    assert!(
        v["items"].as_array().unwrap().iter().any(|item| {
            // A CPSR-only P/LP row names no condition, so its level is
            // "review" while `close_with_act` still gates it behind Kind::Act.
            item["level"] == "review"
                && item["id"]
                    .as_str()
                    .is_some_and(|id| id.starts_with("cpsr-apc"))
        }),
        "control: {v}"
    );
    // A ClinVar hit of the variant of a closed result to act on is closed
    // with it (rule 4), and another hit in its gene is not. Give MUTYH a
    // confirmed synthetic secondary finding so the fixture tests the act
    // gate independently.
    let own = summary(&["CFTR", "GJB2", "MUTYH"], &[]);
    let mut with_sf = own.clone();
    let mut same = synthetic_hit("MUTYH", "chr1", 45_332_000, ["G", "A"], "hom");
    same["rsids"] = json!(["rs900000009"]);
    let data = &mut with_sf["sections"]["clinvar"]["data"];
    data["hits"].as_array_mut().unwrap().push(same);
    data["count"] = json!(4);
    let variant = "chr1:45332000 G>A";
    with_sf["sections"]["clinical"] = json!({
        "state": "ok",
        "data": { "acmg_sf": {
            "clinvar_hits": [{
                "gene": "MUTYH",
                "variant": variant,
                "genotype": "hom",
                "significance": "Pathogenic",
                "low_confidence": false,
                "clinical_assessment": {
                    "version": 5,
                    "outcome": "hom",
                    "witness": [variant]
                }
            }],
            "high_impact": []
        }}
    });
    let c = genome("act-c", &with_sf, SHOWN);
    let v = structured(
        &server(&c, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"limit": 50}),
    );
    assert!(
        v["items"].as_array().unwrap().iter().any(|item| {
            item["level"] == "act"
                && item["id"]
                    .as_str()
                    .is_some_and(|id| id.starts_with("sf-mutyh"))
        }),
        "control: {v}"
    );
    let own = genome("act-own", &own, SHOWN);
    assert_eq!(
        answers(&server(&own, &sensitive)),
        answers(&server(&c, &sensitive))
    );
    let v = structured(&server(&c, &sensitive), "og_findings", json!({}));
    assert_eq!(v["total"], 3, "the other MUTYH hit stays: {v}");
    // The shown rows still come back.
    let v = structured(&server(&b, &sensitive), "og_findings", json!({}));
    assert_eq!(v["total"], 2, "{v}");
    assert_eq!(v["closed"], json!(["act"]));
}

#[test]
fn conflicting_carrier_rows_still_hide_a_closed_act_result() {
    // This malformed summary gives the same allele two conflicting genotypes.
    let variant = "chr7:1000 C>T";
    let carrier = |genotype| {
        json!({
            "gene": "CFTR",
            "variant": variant,
            "genotype": genotype,
            "inheritance": "AR",
            "significance": "Pathogenic",
            "stars": 2
        })
    };
    let mut homozygous = carrier("hom");
    homozygous["clinical_assessment"] = json!({
        "version": 5,
        "outcome": "hom",
        "witness": [variant]
    });
    let baseline = summary(&["GJB2"], &[]);
    let mut conflicting = baseline.clone();
    conflicting["sections"]["carrier"] = json!({
        "title": "Carrier list",
        "step": "06",
        "state": "ok",
        "data": {
            "carriers": [carrier("het")],
            "hom_or_hemizygous": [homozygous]
        }
    });
    let a = genome("duplicate-carrier-a", &baseline, SHOWN);
    let b = genome("duplicate-carrier-b", &conflicting, SHOWN);
    let result = |g: &Genome, open: &[Kind]| {
        structured(&server(g, open), "og_findings", json!({"limit": 50}))
    };
    let sensitive = [Kind::Sensitive];
    assert_eq!(result(&a, &sensitive), result(&b, &sensitive));
    let opened = result(&b, &[Kind::Act, Kind::Sensitive]);
    assert_eq!(
        ids(&opened).iter().filter(|id| id.contains("cftr")).count(),
        1
    );
}

#[test]
fn an_unlisted_sample_is_refused_the_same_way() {
    let g = genome("unlisted", &summary(&["CFTR"], &[]), SHOWN);
    std::fs::create_dir_all(g.dir.join("genomes/S2")).unwrap();
    std::fs::copy(
        g.dir.join("genomes/S1/summary.json"),
        g.dir.join("genomes/S2/summary.json"),
    )
    .unwrap();
    let s = server(&g, &[]);
    for tool in ["og_status", "og_findings"] {
        let (none, e1) = call(&s, tool, json!({"sample": "nobody"}));
        let (folder, e2) = call(&s, tool, json!({"sample": "S2"}));
        let (real_folder, e3) = call(&s, tool, json!({"sample": "S1"}));
        assert!(
            e1 && e2 && e3,
            "{tool}: every name but the alias is refused"
        );
        assert_eq!(none, folder);
        assert_eq!(none, real_folder);
        assert!(none.contains("unknown_sample"));
        let (ok, e) = call(&s, tool, json!({"sample": "me"}));
        assert!(!e, "control: {ok}");
    }
}

#[test]
fn counts_pages_and_related_come_from_shown_rows_only() {
    // The whole fixture, sensitive closed: many rows hidden, among them
    // rows whose section or gene shown rows share.
    let g = genome("related", &fixture(), SHOWN);
    for open in [vec![Kind::Act], vec![Kind::Act, Kind::Sensitive]] {
        let s = server(&g, &open);
        let mut all_pages = Vec::new();
        let mut all_ids = Vec::new();
        let mut all_items = Vec::new();
        let mut all_offset = 0;
        loop {
            let page = structured(
                &s,
                "og_findings",
                json!({"limit": 50, "offset": all_offset}),
            );
            all_ids.extend(ids(&page));
            all_items.extend(page["items"].as_array().unwrap().iter().cloned());
            let next = page.get("next_offset").and_then(Value::as_u64);
            all_pages.push(page);
            match next {
                Some(n) => all_offset = n,
                None => break,
            }
        }
        let all = &all_pages[0];
        let shown: BTreeSet<String> = all_ids.iter().cloned().collect();
        assert_eq!(all["total"].as_u64().unwrap() as usize, shown.len());
        let counted: u64 = all["counts"]
            .as_object()
            .unwrap()
            .values()
            .map(|n| n.as_u64().unwrap())
            .sum();
        assert_eq!(
            counted as usize,
            shown.len(),
            "counts sum to the shown rows"
        );
        // Pages of 3 give the same rows, once each, in the same order.
        let mut paged = Vec::new();
        let mut offset = 0;
        loop {
            let p = structured(&s, "og_findings", json!({"limit": 3, "offset": offset}));
            if offset > 0 {
                assert!(p.get("counts").is_none(), "counts on the first page only");
                assert_eq!(p["assessment"], all["assessment"]);
            }
            paged.extend(ids(&p));
            match p.get("next_offset").and_then(Value::as_u64) {
                Some(n) => offset = n,
                None => break,
            }
        }
        assert_eq!(paged, all_ids);
        for item in &all_items {
            let related = item["related"].as_array().unwrap();
            assert!(related.len() <= 6);
            for r in related {
                assert!(
                    shown.contains(r.as_str().unwrap()),
                    "{r} is not a shown row"
                );
            }
        }
        // No synthetic card rows (P3), and no ClinVar hit listed twice
        // beside a shown clinical or carrier row of the same allele.
        assert!(shown.iter().all(|i| !i.starts_with("card-")));
        if open.contains(&Kind::Sensitive) {
            assert!(shown.contains("sf-apart-mutyh-chr1-45331556-c-t"));
            assert!(!shown.contains("clinvar-mutyh-chr1-45331556-c-t"));
            assert!(shown.contains("sf-brca1-chr17-43057100-c-t"));
            assert!(!shown.contains("clinvar-brca1-chr17-43057100-c-t"));
            assert!(shown.contains("carrier-cftr-chr7-117559590-atct-a"));
            assert!(!shown.contains("clinvar-cftr-chr7-117559590-atct-a"));
        } else {
            for hidden in ["BRCA1", "MUTYH", "MSH2"] {
                for page in &all_pages {
                    let text = page.to_string();
                    assert!(!text.contains(hidden), "{hidden} is in the answer");
                }
            }
        }
    }
}

#[test]
fn levels_are_the_five_finding_levels() {
    let g = genome("levels", &fixture(), SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let all = structured(&s, "og_findings", json!({"limit": 50}));
    let keys: Vec<&String> = all["counts"].as_object().unwrap().keys().collect();
    assert_eq!(keys, ["act", "carrier", "medicine", "review", "trust"]);
    for level in ["info", "chapter", "pgx", ""] {
        let (text, err) = call(&s, "og_findings", json!({"level": level}));
        assert!(err && text.contains("invalid_argument"), "{level}: {text}");
    }
    for args in [
        json!({"limit": 0}),
        json!({"limit": 51}),
        json!({"gene": "brca1"}),
        json!({"extra": 1}),
    ] {
        let (text, err) = call(&s, "og_findings", args.clone());
        assert!(err && text.contains("invalid_argument"), "{args}: {text}");
    }
    let v = structured(&s, "og_findings", json!({"gene": "CFTR", "limit": 50}));
    assert!(ids(&v).iter().all(|i| i.contains("cftr")), "{v}");
}

#[test]
fn a_child_or_an_unreadable_family_keeps_everything_closed() {
    let both = [Kind::Act, Kind::Sensitive];
    let g = genome("child", &summary(&["CFTR"], &["APC"]), SHOWN);
    let closed = |s: &Server| {
        structured(s, "og_status", json!({}))["samples"][0]["settings"]["closed"].clone()
    };
    assert_eq!(
        closed(&server(&g, &both)),
        json!([]),
        "an adult with no family"
    );
    // A family that lists S1 with parents: S1 is a child.
    let fam = g.dir.join("genomes/fam");
    std::fs::create_dir_all(&fam).unwrap();
    std::fs::write(
        fam.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nS1\tfemale\tdad\tmum\t\tyes\tyes\ndad\tmale\t\t\tmum\tyes\tno\nmum\tfemale\t\t\tdad\tyes\tno\n",
    )
    .unwrap();
    assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
    let v = structured(&server(&g, &both), "og_findings", json!({}));
    assert!(!v.to_string().contains("APC"), "{v}");
    // An earlier pedigree that steps 38 and 39 keep in previous/ decides
    // nothing: not that this child is an adult, nor that an adult is a child.
    let old = fam.join("previous/20261222T180000Z-1");
    std::fs::create_dir_all(&old).unwrap();
    std::fs::write(old.join("pedigree.tsv"), "sample\tsex\nS1\tfemale\n").unwrap();
    assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
    std::fs::rename(fam.join("members.tsv"), old.join("members.tsv")).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    std::fs::remove_dir_all(&fam).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    // A family of earlier versions can have a dot name. It decides for the
    // people it lists, and for nobody else.
    let hidden = g.dir.join("genomes/.fam");
    std::fs::create_dir_all(&hidden).unwrap();
    let finds = |s: &Server| structured(s, "og_findings", json!({})).to_string();
    for (kid, want) in [("S1", json!(["act", "sensitive"])), ("S7", json!([]))] {
        std::fs::write(
            hidden.join("members.tsv"),
            format!("sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n{kid}\tfemale\tdad\tmum\t\tyes\tyes\ndad\tmale\t\t\tmum\tyes\tno\nmum\tfemale\t\t\tdad\tyes\tno\n"),
        )
        .unwrap();
        assert_eq!(closed(&server(&g, &both)), want, "{kid}");
        let shown = finds(&server(&g, &both)).contains("APC");
        assert_eq!(shown, kid != "S1", "{kid}");
    }
    std::fs::remove_dir_all(&hidden).unwrap();
    // A pedigree with a column twice does not say who is a child.
    let twice = g.dir.join("genomes/twice");
    std::fs::create_dir_all(&twice).unwrap();
    for (name, text) in [
        (
            "pedigree.tsv",
            "sample\tfather\tFather\nS1\tdad\t.\ndad\t.\t.\n",
        ),
        (
            "members.tsv",
            "sample\tsex\tFather\tfather\tmother\tpartner\tin_pedigree\tsequenced\n\
             S1\tmale\tdad\t\t\t\tyes\tyes\ndad\tmale\t\t\t\t\tyes\tyes\n",
        ),
    ] {
        std::fs::write(twice.join(name), text).unwrap();
        assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
        assert!(!finds(&server(&g, &both)).contains("APC"), "{name}");
        std::fs::remove_file(twice.join(name)).unwrap();
    }
    std::fs::remove_dir_all(&twice).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    // A link at the top: the scan cannot see what it points at.
    std::os::unix::fs::symlink("/", g.dir.join("genomes/link")).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
    std::fs::remove_file(g.dir.join("genomes/link")).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    // A folder the scan cannot open (only when not root, who opens all).
    if rustix::process::geteuid().is_root() {
        return;
    }
    let locked = g.dir.join("genomes/locked");
    std::fs::create_dir_all(&locked).unwrap();
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o000)).unwrap();
    let c = closed(&server(&g, &both));
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o700)).unwrap();
    assert_eq!(c, json!(["act", "sensitive"]));
}

#[test]
fn a_match_with_another_sample_leaves_no_trace() {
    // sample_qc names the other sample by its folder, which is outside the
    // one-sample alias boundary of this version.
    let both = [Kind::Act, Kind::Sensitive];
    let with_qc = |data: Value| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut q = fixture()["sections"]["sample_qc"].clone();
        for (k, x) in data.as_object().unwrap() {
            q["data"][k] = x.clone();
        }
        v["sections"]["sample_qc"] = q;
        v
    };
    let a = genome("qc-a", &with_qc(json!({})), SHOWN);
    for (name, data) in [
        ("qc-firm", json!({"same_person_as": "S2 (0.99)"})),
        (
            "qc-thin",
            json!({"same_person_as": "S2 (0.99)", "possible_same_person_as": "S2 (0.99)"}),
        ),
    ] {
        let s = with_qc(data);
        // Control: the report lists the match, under the other folder's name.
        let rows =
            og_live::results::findings(&pycompat::json::loads(&s.to_string()).unwrap()).unwrap();
        assert!(
            rows.iter().any(|r| r.title.contains("S2")),
            "control {name}: no row names S2"
        );
        let b = genome(name, &s, SHOWN);
        assert_eq!(
            answers(&server(&a, &both)),
            answers(&server(&b, &both)),
            "{name}"
        );
    }
}

#[test]
fn a_run_that_does_not_record_its_secondary_findings_setting_counts_as_unknown() {
    // BTD is an ACMG SF gene outside the sensitive list. The answers of a
    // run that opted out are the reference; og_status is left out, because
    // it names the setting (off or unknown).
    let both = [Kind::Act, Kind::Sensitive];
    let off = genome("sfr-off", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let expect = answers(&server(&off, &both))[1..].to_vec();
    let s = summary(&["CFTR", "GJB2", "BTD"], &[]);
    let all = all_switches();
    let without = |drop: &str| {
        all.split(' ')
            .filter(|n| *n != drop)
            .collect::<Vec<_>>()
            .join(" ")
    };
    let shown = status(SHOWN, Some(&all), "");
    let cases = [
        // An unset switch cannot be told from one the run did not record.
        ("sfr-no-switches", status(SHOWN, None, ""), None),
        (
            "sfr-no-sf-switch",
            status(SHOWN, Some(&without("CPSR_SECONDARY_FINDINGS")), ""),
            None,
        ),
        (
            "sfr-no-tools-switch",
            status(SHOWN, Some(&without("TOOLS")), ""),
            None,
        ),
        // run-all.sh passes its own arguments on to Nextflow.
        (
            "sfr-arg",
            status(
                &format!("{SHOWN} --cpsr_secondary_findings false"),
                Some(&all),
                "",
            ),
            None,
        ),
        (
            "sfr-arg-eq",
            status(
                &format!("{SHOWN} --cpsr_secondary_findings=false"),
                Some(&all),
                "",
            ),
            None,
        ),
        // The pipeline's saved preference, and its recorded setting.
        ("sfr-saved", shown.clone(), Some("false\n")),
        ("sfr-saved-bad", shown.clone(), Some("maybe\n")),
        (
            "sfr-meta",
            status(SHOWN, Some(&all), "meta\tcpsr_secondary_findings\tfalse\n"),
            None,
        ),
    ];
    for (name, run_status, saved) in cases {
        let g = genome_status(name, &s, &run_status, saved);
        assert_eq!(answers(&server(&g, &both))[1..], expect[..], "{name}");
    }
    // Controls: an explicit choice to show them shows BTD.
    for (name, run_status, saved) in [
        (
            "sfr-saved-true",
            status(OPTED_OUT, Some(&all), ""),
            Some("true\n"),
        ),
        (
            "sfr-meta-true",
            status(
                OPTED_OUT,
                Some(&all),
                "meta\tcpsr_secondary_findings\ttrue\n",
            ),
            None,
        ),
        ("sfr-recorded", shown, None),
    ] {
        let g = genome_status(name, &s, &run_status, saved);
        let v = structured(&server(&g, &both), "og_findings", json!({"limit": 50}));
        assert!(
            ids(&v).iter().any(|i| i.contains("btd")),
            "control {name}: {v}"
        );
    }
}

#[test]
fn a_closed_structural_variant_takes_no_finding_of_its_genes() {
    // A class 5 deletion (a result to act on) over GENE1 and GJB2. A
    // ClinVar hit in GJB2 is a finding of its own: it stays, or its absence
    // would tell of the deletion.
    let sensitive = [Kind::Sensitive];
    let with_sv = |genes: &[&str]| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut a = fixture()["sections"]["annotsv"].clone();
        let mut row = a["data"]["rows"][0].clone();
        row["genes"] = json!(genes);
        a["data"]["rows"] = json!([row]);
        a["data"]["count"] = json!(1);
        a["data"]["downgraded"] = json!([]);
        v["sections"]["annotsv"] = a;
        v
    };
    let b = genome("sv-b", &with_sv(&["GENE1", "GJB2"]), SHOWN);
    let c = genome("sv-c", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    assert_eq!(
        answers(&server(&b, &sensitive)),
        answers(&server(&c, &sensitive))
    );
    let v = structured(
        &server(&b, &sensitive),
        "og_findings",
        json!({"gene": "GJB2"}),
    );
    assert_eq!(v["total"], 1, "{v}");
    assert!(!v.to_string().contains("GENE1"), "{v}");
    // Control: with act open, both the deletion and the GJB2 row show.
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"limit": 50}),
    );
    let got = ids(&v);
    assert!(got.iter().any(|i| i.starts_with("sv-")), "control: {v}");
    assert!(got.iter().any(|i| i.contains("gjb2")), "control: {v}");
    // The gene filter reads every gene of the deletion too.
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"gene": "GJB2", "limit": 50}),
    );
    assert!(
        ids(&v).iter().any(|i| i.starts_with("sv-")),
        "gene filter: {v}"
    );
}

/// og_findings says that a class 5 deletion's table may be from an earlier
/// run, and gives it for review; the row stays closed with the act results.
/// The same holds when the deletion is a secondary finding too. Control: the
/// same row without the note is an act result.
#[test]
fn a_structural_variant_of_a_table_in_doubt_says_so() {
    let with_note = |note: Option<&str>, secondary: bool| {
        let mut v = summary(&["CFTR"], &[]);
        let mut a = fixture()["sections"]["annotsv"].clone();
        let mut row = a["data"]["rows"][0].clone();
        row["genes"] = json!(["GENE1"]);
        row["acmg_class"] = json!("5");
        row["caller"] = json!("manta");
        row["support"] = json!(2);
        let row_of = row.clone();
        a["data"]["rows"] = json!([row]);
        a["data"]["count"] = json!(1);
        a["data"]["downgraded"] = json!([]);
        if let Some(note) = note {
            a["data"]["table_note"] = json!(note);
        }
        if secondary {
            let (kind, sv) = (&row_of["type"], row_of["sv"].as_str().unwrap());
            v["sections"]["clinical"] = json!({
                "title": "Clinical filter", "step": "23", "state": "ok",
                "data": {"acmg_sf": {
                    "version": "ACMG SF", "clinvar_hits": [], "high_impact": [],
                    "structural": [{
                        "gene": "GENE1", "acmg_class": "5", "caller": "manta", "support": 2,
                        "variant": format!("{} chr{}", kind.as_str().unwrap(),
                            sv.trim_start_matches("chr"))
                    }],
                    "structural_checked": true, "structural_note": note, "not_reported": []
                }}
            });
        }
        v["sections"]["annotsv"] = a;
        v
    };
    let sv = |g: &Genome, open: &[Kind]| {
        let v = structured(&server(g, open), "og_findings", json!({"limit": 50}));
        let mut rows = v["items"].as_array().unwrap().clone();
        rows.retain(|f| f.to_string().contains("GENE1"));
        assert!(rows.len() < 2, "one finding for the deletion: {v}");
        rows.pop()
    };
    let open = [Kind::Act, Kind::Sensitive];
    let note = "The class 4-5 table may be from an earlier run";
    for secondary in [false, true] {
        let name = |x: &str| format!("sv-{x}-{secondary}");
        let doubted = genome(&name("doubt"), &with_note(Some(note), secondary), SHOWN);
        let f = sv(&doubted, &open).expect("the deletion shows with act open");
        assert_eq!(f["level"], "review", "{f}");
        assert!(f.to_string().contains(note), "{f}");
        assert!(sv(&doubted, &[Kind::Sensitive]).is_none());
        let plain = genome(&name("plain"), &with_note(None, secondary), SHOWN);
        let f = sv(&plain, &open).expect("control");
        assert_eq!(f["level"], "act", "{f}");
        assert!(!f.to_string().contains("earlier run"), "{f}");
    }
}

#[test]
fn the_audit_names_the_sample_a_call_defaults_to() {
    let g = genome("audit-default", &summary(&["CFTR"], &[]), SHOWN);
    let s = server(&g, &[]);
    let alias = |args: Value| {
        let Value::Object(a) = args else {
            panic!("arguments are an object")
        };
        s.call("og_findings", Some(a)).expect("a listed tool").2
    };
    assert_eq!(alias(json!({})).as_deref(), Some("me"));
    assert_eq!(alias(json!({"sample": "me"})).as_deref(), Some("me"));
    // A name the config does not list is never written down.
    assert_eq!(alias(json!({"sample": "S1"})), None);
}

#[test]
fn the_saved_preference_wins_and_a_link_or_an_odd_command_is_unknown() {
    let both = [Kind::Act, Kind::Sensitive];
    let off = genome("sfp-off", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let expect = answers(&server(&off, &both))[1..].to_vec();
    let s = summary(&["CFTR", "GJB2", "BTD"], &[]);
    let all = all_switches();
    // A saved preference that is a link, even to a file that says false.
    let g = genome_status("sfp-link", &s, &status(SHOWN, Some(&all), ""), None);
    std::fs::write(g.dir.join("elsewhere"), "false\n").unwrap();
    std::os::unix::fs::symlink(
        g.dir.join("elsewhere"),
        g.dir.join("genomes/S1/.owngenome-secondary-findings"),
    )
    .unwrap();
    assert_eq!(answers(&server(&g, &both))[1..], expect[..], "link");
    // The switch given twice, and a launcher with no sample or sex.
    for (name, command) in [
        (
            "sfp-twice",
            "cd /d && CPSR_SECONDARY_FINDINGS=false CPSR_SECONDARY_FINDINGS=true /x/scripts/run-all.sh S1 male",
        ),
        // The shell keeps the last one, which is false here.
        (
            "sfp-twice-last",
            "cd /d && CPSR_SECONDARY_FINDINGS=true CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S1 male",
        ),
        ("sfp-bare", "cd /d && /x/scripts/run-all.sh"),
    ] {
        let g = genome_status(name, &s, &status(command, Some(&all), ""), None);
        assert_eq!(answers(&server(&g, &both))[1..], expect[..], "{name}");
    }
    // The saved preference is read first: a log the server cannot read
    // does not turn a saved "false" into "unknown".
    let big = format!("meta\tnote\t{}\n", "x".repeat(5 * 1024 * 1024));
    let g = genome_status(
        "sfp-big-log",
        &s,
        &status(SHOWN, Some(&all), &big),
        Some("false\n"),
    );
    let v = structured(&server(&g, &both), "og_status", json!({}));
    assert_eq!(
        v["samples"][0]["settings"]["secondary_findings"], "off",
        "{v}"
    );
}

/// Where each section of the report stands: its words in [`NOT_COVERED`], or
/// nothing when og_findings lists its rows.
const SECTIONS: [(&str, &str); 37] = [
    ("qc", ""),
    ("callability", "genes that could not be read"),
    ("variants", "variant counts"),
    ("clinvar", ""),
    ("clinical-filter", ""),
    ("cpsr", ""),
    ("slivar", "prioritized variants"),
    ("exomiser", ""),
    ("structural-variants", ""),
    ("mei", "mobile element insertions"),
    ("expansions", ""),
    ("vntyper", ""),
    ("mito", "mitochondrial variants"),
    ("lpa", ""),
    ("chip", ""),
    (
        "mosaic",
        "mosaic loss, gain or imbalance of chromosome Y or X",
    ),
    ("mosaic-mca", ""),
    ("carrier-list", ""),
    ("couple", "the couple screen"),
    ("paralogs", ""),
    ("pharmcat", "PharmCAT's own report"),
    ("cpic", ""),
    ("cyp2d6", "CYP2D6 callers that disagree"),
    ("hla", "HLA types"),
    ("locityper", "the Locityper second opinion"),
    ("ancestry-fine", "ancestry"),
    ("mt-haplogroup", "haplogroups"),
    ("y-chromosome", "haplogroups"),
    ("archaic", "ancestry"),
    ("ancient", "ancestry"),
    ("roh", "runs of homozygosity and uniparental disomy"),
    ("traits-panel", "traits"),
    ("prs", "polygenic scores"),
    ("bloodtype", "blood groups"),
    ("telomere", "telomere content"),
    ("viral", "viral DNA"),
    ("consumer-export", "raw-data export"),
];

/// A section added to the report must be listed above, and so in the answers.
#[test]
fn the_answers_name_every_section_that_gives_no_finding() {
    let ids: Vec<&str> = og_render::chapters::CHAPTERS
        .iter()
        .flat_map(|c| c.sections.iter().map(|s| s.id))
        .collect();
    assert_eq!(ids, SECTIONS.map(|(id, _)| id));
    for (id, words) in SECTIONS {
        assert!(NOT_COVERED.contains(words), "{id}: {words}");
    }
    let all = pycompat::json::loads(&fixture().to_string()).unwrap();
    for row in og_live::results::findings(&all).unwrap() {
        let covered = SECTIONS.contains(&(row.section, ""));
        assert!(covered || row.section == "couple", "{}", row.id);
    }
    let page = og_live::results::build("S1", &all, None).unwrap();
    let page: Value = serde_json::from_str(
        &pycompat::json::dumps(&page, &pycompat::json::Dump::default()).unwrap(),
    )
    .unwrap();
    let cards: Vec<&str> = page["findings"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|f| f["id"].as_str()?.strip_prefix("card-"))
        .collect();
    assert!(cards.contains(&"mito"), "control: {cards:?}");
    for card in cards {
        assert!(!SECTIONS.contains(&(card, "")), "{card}");
    }
}

/// "0" never stands alone: the same words are in every answer, whatever the
/// data are, whatever is closed and whatever was asked.
#[test]
fn a_total_of_0_never_stands_alone() {
    let mut mito = summary(&[], &[]);
    mito["sections"]["mito"] = fixture()["sections"]["mito"].clone();
    let act = summary(&["CFTR"], &["BRCA1"]);
    let mut said = BTreeSet::new();
    for (label, data) in [("empty", summary(&[], &[])), ("mito", mito), ("act", act)] {
        let g = genome(&format!("not-covered-{label}"), &data, SHOWN);
        for open in [&[][..], &[Kind::Act, Kind::Sensitive]] {
            let s = server(&g, open);
            for args in [
                json!({}),
                json!({"gene": "MT-TL1"}),
                json!({"level": "act"}),
                json!({"limit": 1, "offset": 1}),
            ] {
                let v = structured(&s, "og_findings", args);
                if label != "act" {
                    assert_eq!(v["total"], 0, "{label}: {v}");
                }
                let notice = v["notice"].as_str().unwrap();
                assert!(notice.contains(NOT_COVERED), "{label}: {notice}");
                said.insert(notice.to_owned());
            }
            let status = structured(&s, "og_status", json!({}))["next_steps"].to_string();
            assert!(status.contains(NOT_COVERED), "{label}: {status}");
        }
    }
    assert_eq!(said.len(), 1, "{said:?}");
    let tools = og_mcp::server::tools(Share::Findings);
    let about = tools.iter().find(|t| t.name == "og_findings").unwrap();
    assert!(about.description.as_deref().unwrap().contains(NOT_COVERED));
    let doc = std::fs::read_to_string(repo().join("docs/mcp.md")).unwrap();
    assert!(doc.contains(NOT_COVERED), "docs/mcp.md");
}

#[test]
fn a_couple_screen_naming_the_partner_leaves_no_trace() {
    let both = [Kind::Act, Kind::Sensitive];
    let a = genome("couple-a", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    let mut s = summary(&["CFTR", "GJB2"], &[]);
    let mut c = fixture()["sections"]["couple"].clone();
    c["data"]["partner"] = json!("S2");
    s["sections"]["couple"] = c;
    // Control: the report names the partner.
    let rows = og_live::results::findings(&pycompat::json::loads(&s.to_string()).unwrap()).unwrap();
    assert!(
        rows.iter()
            .any(|r| r.evidence.iter().any(|(_, v)| v == "S2")),
        "control: no row names S2"
    );
    let b = genome("couple-b", &s, SHOWN);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
}

#[test]
fn a_hidden_row_takes_no_place_from_a_shown_one() {
    // ClinVar: as many shown hits as the page shows, with and without a
    // hidden BTD hit (secondary findings off) ahead of them.
    let both = [Kind::Act, Kind::Sensitive];
    let with_hits = |hidden: bool| {
        let mut v = summary(&["CFTR"], &[]);
        let base = v["sections"]["clinvar"]["data"]["hits"][0].clone();
        let mut hits: Vec<Value> = Vec::new();
        if hidden {
            let mut h = base.clone();
            h["gene"] = json!("BTD");
            hits.push(h);
        }
        for i in 0..og_render::sections::clinvar::HITS_SHOWN {
            let mut h = base.clone();
            h["gene"] = json!(format!("GENE{i:03}"));
            h["pos"] = json!(1000 + i);
            hits.push(h);
        }
        v["sections"]["clinvar"]["data"]["count"] = json!(hits.len());
        v["sections"]["clinvar"]["data"]["hits"] = Value::Array(hits);
        v
    };
    let a = genome("cap-a", &with_hits(false), OPTED_OUT);
    let b = genome("cap-b", &with_hits(true), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
    // Exomiser: the page lists three genes by rank. A hidden first gene
    // (BRCA1, sensitive) must not drop the third shown one or leave a gap
    // in the ranks.
    let sensitive_closed = [Kind::Act];
    let with_ranks = |genes: &[&str]| {
        let mut v = summary(&["CFTR"], &[]);
        let mut e = fixture()["sections"]["exomiser"].clone();
        let first = e["data"]["genes"][0].clone();
        let rows: Vec<Value> = genes
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let mut r = first.clone();
                r["gene"] = json!(g);
                r["rank"] = json!((i + 1).to_string());
                r
            })
            .collect();
        e["data"]["genes"] = Value::Array(rows);
        v["sections"]["exomiser"] = e;
        v
    };
    let a = genome("rank-a", &with_ranks(&["GENE2", "GENE3", "GENE4"]), SHOWN);
    let b = genome(
        "rank-b",
        &with_ranks(&["BRCA1", "GENE2", "GENE3", "GENE4"]),
        SHOWN,
    );
    assert_eq!(
        answers(&server(&a, &sensitive_closed)),
        answers(&server(&b, &sensitive_closed))
    );
}

#[test]
fn an_unreadable_row_leaves_no_trace() {
    // A structural variant whose gene list holds a value that cannot be
    // read: the page shows a placeholder, which may stand for a closed row.
    let both = [Kind::Act, Kind::Sensitive];
    let with_sv = |genes: Value| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut a = fixture()["sections"]["annotsv"].clone();
        let mut row = a["data"]["rows"][0].clone();
        row["genes"] = genes;
        a["data"]["rows"] = json!([row]);
        a["data"]["count"] = json!(1);
        a["data"]["downgraded"] = json!([]);
        v["sections"]["annotsv"] = a;
        v
    };
    let a = genome("unreadable-a", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let b = genome("unreadable-b", &with_sv(json!(["BRCA1", null])), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
}

#[test]
fn a_demoted_cpsr_finding_stays_closed_with_act() {
    let before = genome("cpsr-without", &summary(&["CFTR"], &[]), SHOWN);
    let mut with_cpsr = summary(&["CFTR"], &["APC"]);
    let row = &mut with_cpsr["sections"]["cpsr"]["data"]["plp"][0];
    row["gene"] = json!("TESTCPSR");
    row["variant"] = json!("chr5:100 A>G");
    row["final"] = json!("Pathogenic");
    row["clinvar"] = json!("Uncertain significance");
    let after = genome("cpsr-with-review", &with_cpsr, SHOWN);
    assert_eq!(
        answers(&server(&before, &[Kind::Sensitive])),
        answers(&server(&after, &[Kind::Sensitive]))
    );
    let open = structured(
        &server(&after, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({ "level": "review" }),
    );
    assert!(
        open["items"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| { item["level"] == "review" && item["gene"] == "TESTCPSR" }),
        "{open}"
    );
}

/// The CPSR card of the reports names gene, variant and genotype. No answer
/// carries those lines, and a carrier row, an X-linked row and a row in a
/// gene with a one-copy risk are each closed with `act`. MUTYH is also closed
/// with `sensitive`, and the two ACMG SF genes (MUTYH, GLA) while secondary
/// findings are off or unknown.
#[test]
fn a_cpsr_row_the_card_names_leaves_no_trace_while_closed() {
    let both = [Kind::Act, Kind::Sensitive];
    let without = summary(&["CFTR"], &[]);
    for (gene, variant) in [
        ("MUTYH", "1:45331556 C>T"),
        ("GLA", "X:101398034 C>T"),
        ("NBN", "8:89971213 T>C"),
    ] {
        let mut with = summary(&["CFTR"], &["APC"]);
        let row = &mut with["sections"]["cpsr"]["data"]["plp"][0];
        for (key, value) in [
            ("gene", gene),
            ("variant", variant),
            ("final", "Pathogenic"),
            ("clinvar", "Pathogenic"),
            ("cpsr", "Pathogenic"),
            ("genotype", "het"),
            ("inheritance", "AR"),
        ] {
            row[key] = json!(value);
        }
        let pair = |tag: &str, command: &str, open: &[Kind]| {
            let a = genome(&format!("cpsr-card-{gene}-{tag}-a"), &without, command);
            let b = genome(&format!("cpsr-card-{gene}-{tag}-b"), &with, command);
            (answers(&server(&a, open)), answers(&server(&b, open)))
        };
        let (a, b) = pair("act", SHOWN, &[Kind::Sensitive]);
        assert_eq!(a, b, "{gene}: act closed");
        let (a, b) = pair("none", SHOWN, &[]);
        assert_eq!(a, b, "{gene}: act and sensitive closed");
        if gene == "MUTYH" {
            let (a, b) = pair("sensitive", SHOWN, &[Kind::Act]);
            assert_eq!(a, b, "{gene}: sensitive closed");
        }
        if gene != "NBN" {
            let (a, b) = pair("sf-off", OPTED_OUT, &both);
            assert_eq!(a, b, "{gene}: secondary findings off");
            let (a, b) = pair("sf-unknown", "", &both);
            assert_eq!(a, b, "{gene}: secondary findings unknown");
        }
        // Control: opened, the finding is there, and still no card line.
        let (a, b) = pair("open", SHOWN, &both);
        assert_ne!(a, b, "{gene}: control");
        let open = b.join("\n");
        assert!(open.contains(gene), "{gene}: control: {open}");
        assert!(!open.contains("Final P/LP rows"), "{gene}: {open}");
    }
}

#[test]
fn a_filtered_repeat_flag_stays_closed_with_act() {
    // A DMPK full-mutation flag on a call ExpansionHunter did not pass
    // (LowDepth) reads Review, but it is as private as the act result the
    // same call passed would be: closed until act results are opened.
    let with_dmpk = |filter: &str| {
        let mut v = summary(&["CFTR"], &[]);
        v["sections"]["expansions"] = json!({
            "state": "ok",
            "data": {
                "records": 1, "stranger": true,
                "loci": [{
                    "locus": "DMPK", "repeat_count": "5/80", "status": "normal,full_mutation",
                    "normal_max": "34", "pathologic_min": "50", "ci": "5-5/78-82",
                    "sizing": "low_confidence", "allele_sizing": "sized/low_confidence",
                    "zone": "", "filter": filter
                }],
                "unsized": [], "intermediate": []
            }
        });
        v
    };
    let before = genome("repeat-without", &summary(&["CFTR"], &[]), SHOWN);
    let sensitive = [Kind::Sensitive];
    for filter in ["LowDepth", "."] {
        let after = genome(
            &format!(
                "repeat-filtered-{}",
                if filter == "." { "dot" } else { filter }
            ),
            &with_dmpk(filter),
            SHOWN,
        );
        assert_eq!(
            answers(&server(&before, &sensitive)),
            answers(&server(&after, &sensitive)),
            "{filter}"
        );
        // Control: with act open, the flag shows at the review level.
        let open = structured(
            &server(&after, &[Kind::Act, Kind::Sensitive]),
            "og_findings",
            json!({ "level": "review", "limit": 50 }),
        );
        assert!(
            open["items"]
                .as_array()
                .unwrap()
                .iter()
                .any(|item| item["level"] == "review" && item["gene"] == "DMPK"),
            "control {filter}: {open}"
        );
    }
}

#[test]
fn an_unclear_mt_rnr1_result_is_shown_as_the_called_one_is_also_for_a_child() {
    let with = |diplotype: &str, phenotype: &str, status: &str| {
        let mut v = summary(&[], &[]);
        v["sections"]["cpic"] = json!({
            "title": "CPIC Drug-Gene Recommendations", "step": "27", "state": "ok",
            "data": {"undocumented_checked": true, "genes": [{"gene": "MT-RNR1", "diplotype": diplotype,
                "phenotype": phenotype, "status": status}], "warnings": [], "parse_failed": false}
        });
        v
    };
    let sentence = "Result unclear. m.1555A>G was called and passed the checks, but another change at the same position was filtered out. This variant raises the risk of hearing loss from aminoglycoside antibiotics. See the mitochondrial report, and have it confirmed before such an antibiotic is used.";
    for (name, v, text) in [
        (
            "mtrnr1-called",
            with(
                "m.1555A>G",
                "increased risk of aminoglycoside-induced hearing loss",
                "non-normal",
            ),
            "increased risk of aminoglycoside-induced hearing loss",
        ),
        (
            "mtrnr1-unclear",
            with("Unknown", sentence, "unclear"),
            sentence,
        ),
    ] {
        let g = genome(name, &v, SHOWN);
        let ask = || structured(&server(&g, &[]), "og_findings", json!({"gene": "MT-RNR1"}));
        let adult = ask();
        assert_eq!(adult["total"], 1, "{name}: {adult}");
        assert_eq!(adult["items"][0]["level"], "medicine", "{name}: {adult}");
        assert!(
            adult["items"][0]["text"].as_str().unwrap().contains(text),
            "{adult}"
        );
        let fam = g.dir.join("genomes/fam");
        std::fs::create_dir_all(&fam).unwrap();
        std::fs::write(
            fam.join("members.tsv"),
            "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nS1\tfemale\tdad\tmum\t\tyes\tyes\ndad\tmale\t\t\tmum\tyes\tno\nmum\tfemale\t\t\tdad\tyes\tno\n",
        )
        .unwrap();
        let status = structured(&server(&g, &[Kind::Act]), "og_status", json!({}));
        assert_eq!(
            status["samples"][0]["settings"]["closed"],
            json!(["act", "sensitive"]),
            "control {name}: read as a child"
        );
        assert_eq!(ask()["items"], adult["items"], "{name}");
    }
}

/// A family folder `fam` of S1 and S2 whose check has `verdict`.
fn family_of_two(g: &Genome, verdict: &str) {
    let fam = g.dir.join("genomes/fam");
    std::fs::create_dir_all(&fam).unwrap();
    std::fs::write(
        fam.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\nS1\tfemale\t\t\tS2\tyes\tyes\tr1\nS2\tmale\t\t\tS1\tyes\tyes\tr1\n",
    )
    .unwrap();
    let mark = og_pedigree::run_mark::of_members(fam.join("members.tsv")).unwrap();
    std::fs::write(
        fam.join("relationships.tsv"),
        format!("sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0\tibs0_rate\tibs2\tsites\tverdict\treason\trun\nS1\tS2\tpartners\t0.0\t0.0\t900\t0.09\t5000\t10000\t{verdict}\tr\t{mark}\n"),
    )
    .unwrap();
    std::fs::write(
        fam.join("sex_check.tsv"),
        format!("sample\tverdict\treason\trun\nS1\tok\tfemale, as declared\t{mark}\nS2\tok\tmale, as declared\t{mark}\n"),
    )
    .unwrap();
}

#[test]
fn a_refused_family_hides_its_ranking_and_says_why() {
    let both = [Kind::Act, Kind::Sensitive];
    let mut v = summary(&["CFTR"], &[]);
    let mut e = fixture()["sections"]["exomiser"].clone();
    e["data"]["family"]["members"] = json!([{"id": "S1"}, {"id": "S2"}]);
    let title = e["title"].as_str().unwrap().to_owned();
    v["sections"]["exomiser"] = e;
    let mut c = fixture()["sections"]["couple"].clone();
    c["data"]["partner"] = json!("S2");
    v["sections"]["couple"] = c;
    let g = genome("refused-family", &v, SHOWN);
    let ranked = |v: &Value| ids(v).iter().any(|i| i.contains("exomiser"));
    let all = || structured(&server(&g, &both), "og_findings", json!({"limit": 50}));
    // Controls: no family folder, and a family the check accepted.
    assert!(ranked(&all()), "{}", all());
    family_of_two(&g, "ok");
    let ok = all();
    assert!(ranked(&ok), "{ok}");
    assert!(!ok.to_string().contains("refused the family"), "{ok}");
    family_of_two(&g, "mismatch");
    let refused = all();
    assert!(!ranked(&refused), "{refused}");
    let text = refused.to_string();
    assert!(
        text.contains(&format!("{title}: not shown: the relationship check")),
        "{text}"
    );
    assert!(!text.contains("S2"), "the partner is named: {text}");
}

/// A finding of a section with a file of an earlier run names the file, with
/// the sample's alias in place of its folder's name.
#[test]
fn a_finding_names_an_older_file_under_the_alias() {
    let mut v = summary(&[], &[]);
    v["sections"]["clinvar"]["data"]["hits"] = json!([synthetic_hit(
        "GENEA",
        "chr10",
        43_610_000,
        ["C", "T"],
        "het"
    )]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    let ask = |v: &Value, name: &str| {
        call(
            &server(&genome(name, v, SHOWN), &[Kind::Act, Kind::Sensitive]),
            "og_findings",
            json!({}),
        )
        .0
    };
    assert!(!ask(&v, "older-none").contains("earlier run"));
    v["sections"]["clinvar"]["older_files"] = json!([{"file": "clinvar/S1_clinvar_cdna_check.tsv", "date": "2023-11-14 21:13 UTC", "step": "06", "result": "failed"}]);
    v["sections"]["clinvar"]["note"] = json!(
        "In part from an earlier run: clinvar/S1_clinvar_cdna_check.tsv (2023-11-14 21:13 UTC), step 06 was failed"
    );
    let got = ask(&v, "older-one");
    assert!(got.contains("In part from an earlier run"), "{got}");
    assert!(
        got.contains(
            "clinvar/me_clinvar_cdna_check.tsv (2023-11-14 21:13 UTC), step 06 was failed"
        ),
        "{got}"
    );
    assert!(!got.contains("S1_"), "{got}");
    // After the folder was renamed, the files keep the sample's first name.
    v["sample"] = json!("Given-Name");
    for key in ["note", "older_files"] {
        let text = v["sections"]["clinvar"][key].to_string();
        let text = text.replace("clinvar/S1_", "clinvar/Given-Name_");
        v["sections"]["clinvar"][key] = serde_json::from_str(&text).unwrap();
    }
    let got = ask(&v, "older-renamed");
    assert!(got.contains("clinvar/me_clinvar_cdna_check.tsv"), "{got}");
    assert!(!got.contains("Given-Name"), "{got}");
}

/// The files of an earlier run can hold any name the sample had, also one
/// that no field of the summary tells: in any place of the file name, in a
/// folder, in the words of a step. No tool's answer holds a part of it.
#[test]
fn no_answer_holds_an_earlier_name_of_the_sample() {
    let mut v = summary(&[], &[]);
    v["sections"]["clinvar"]["data"]["hits"] = json!([synthetic_hit(
        "GENEA",
        "chr10",
        43_610_000,
        ["C", "T"],
        "het"
    )]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    let result = "failed (exit 1)";
    for (n, (name, file, step, result, want)) in [
        (
            "Given",
            "indexcov/Given-indexcov.ped",
            "16",
            result,
            "indexcov/*-indexcov.ped",
        ),
        (
            "Given",
            "cpsr/Given.cpsr.grch38.html",
            "17",
            result,
            "cpsr/*.cpsr.*.html",
        ),
        (
            "Given",
            "vcf/Given.report.json",
            "07",
            result,
            "vcf/*.report.json",
        ),
        (
            "Given",
            "pharmcat/Given_pharmcat.html",
            "07",
            result,
            "pharmcat/*_pharmcat.html",
        ),
        (
            "Given",
            "clinvar/S1_Given_clinvar_hits.tsv",
            "06",
            result,
            "a file of an earlier run in clinvar/",
        ),
        (
            "Given",
            "paralogs/S1_Given_copy_number.tsv",
            "35",
            result,
            "paralogs/me_*_copy_number.tsv",
        ),
        (
            "Given",
            "clinvar/Given/S1_clinvar_hits.tsv",
            "06",
            result,
            "a file of an earlier run in clinvar/",
        ),
        (
            "Given",
            "Given/S1_clinvar_hits.tsv",
            "06",
            result,
            "a file of an earlier run (",
        ),
        (
            "Zoë Núñez",
            "indexcov/Zoë Núñez-indexcov.ped",
            "16",
            result,
            "indexcov/*-indexcov.ped",
        ),
        (
            "Zoë",
            "clinvar/Zoë_clinvar_hits.tsv",
            "06",
            result,
            "a file of an earlier run in clinvar/",
        ),
        (
            "Given",
            "clinvar/S1_clinvar_hits.tsv",
            "06",
            "failed: no Given.vcf",
            "clinvar/me_clinvar_hits.tsv",
        ),
        (
            "Given",
            "clinvar/S1_clinvar_hits.tsv",
            "Given",
            result,
            "step not known was failed (exit 1)",
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let date = "2023-11-14 21:13 UTC";
        let clinvar = &mut v["sections"]["clinvar"];
        clinvar["older_files"] =
            json!([{"file": file, "date": date, "step": step, "result": result}]);
        clinvar["note"] = json!(format!(
            "In part from an earlier run: {file} ({date}), step {step} was {result}"
        ));
        let g = genome(&format!("earlier-name-{n}"), &v, SHOWN);
        let s = server(&g, &[Kind::Act, Kind::Sensitive]);
        let got = call(&s, "og_findings", json!({})).0;
        assert!(got.contains("In part from an earlier run"), "{file}: {got}");
        assert!(got.contains(want), "{file}: {got}");
        for answer in [got, call(&s, "og_status", json!({})).0] {
            for part in name.split(' ') {
                assert!(!answer.contains(part), "{file}: {answer}");
            }
        }
    }
    // A note without a list this server can read names no file at all.
    v["sections"]["clinvar"]["older_files"] = json!("clinvar/Given_clinvar_hits.tsv");
    let g = genome("earlier-name-malformed", &v, SHOWN);
    let got = call(
        &server(&g, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({}),
    )
    .0;
    assert!(got.contains("a file of an earlier run"), "{got}");
    assert!(!got.contains("Given"), "{got}");
}

/// "Evidence gaps" of a row names the file a source could not use, and the
/// file holds the sample's name, or an earlier one where step 16's table is
/// found by its ending. The answer keeps the source and the reason, and no
/// file. A section's own file (`source`) is in no answer.
#[test]
fn an_evidence_gap_names_no_file_of_the_sample() {
    let mut v = summary(&[], &[]);
    add_secondary_finding(&mut v, "TRDN", "chr6:123500000 C>T", "het");
    let notes = [
        "HBA copy number (Given_hba_copy_number.tsv): the target was not assessed",
        "Step 35 copy number (paralogs/Given_cn_dosage.tsv): expected output is missing",
        "Measured X copy number (indexcov/Given-indexcov.ped): Given-indexcov.ped has no row for S1",
        "Measured X copy number (indexcov/Given-indexcov.ped): the X copies were not measured: the BAM is not a whole genome (Given)",
        "Measured X copy number (indexcov/Given-indexcov.ped): no usable X measurement for the sample",
        "Manta (manta/Given (old).vcf.gz): 2 malformed row(s) (Given). result unclear",
        "SV/CN producer step 35 (logs/run_status.tsv): failed: no Given.bam",
        "Given.vcf.gz is not indexed",
    ];
    let sf = &mut v["sections"]["clinical"]["data"]["acmg_sf"];
    sf["clinvar_hits"] = json!([]);
    sf["not_reported"] = json!([{
        "gene": "TRDN", "variant": "chr6:123500000 C>T", "genotype": "het",
        "clinical_assessment": {"version": 4, "outcome": "unclear", "witness": []},
        "evidence_notes": notes
    }]);
    for section in v["sections"].as_object_mut().unwrap().values_mut() {
        section["source"] = json!("pharmcat/Given_pharmcat.json");
    }
    let g = genome("evidence-gap", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let got = call(&s, "og_findings", json!({})).0;
    for want in [
        "HBA copy number: the target was not assessed",
        "Step 35 copy number: expected output is missing",
        "Measured X copy number: its file could not be read in full",
        "Measured X copy number: the X copies were not measured",
        "Measured X copy number: no usable X measurement for the sample",
        "Manta: its file could not be read in full",
        "SV/CN producer step 35: failed",
        "an evidence file could not be used",
    ] {
        assert!(got.contains(want), "{want}: {got}");
    }
    for answer in [got, call(&s, "og_status", json!({})).0] {
        assert!(!answer.contains("Given"), "{answer}");
    }
}

#[test]
fn status_and_findings_report_unreadable_and_scope_on_all_pages() {
    let mut v = summary(&[], &[]);
    v["sections"]["clinvar"]["state"] = json!("unreadable");
    v["not_run"] = json!([]);
    v["scope"] =
        json!({"autosomes":["chr20"],"chrx":false,"partial":true,"intervals":"chr20:1-20"});
    let g = genome("unreadable-section", &v, SHOWN);
    let s = server(&g, &[]);
    let report = &structured(&s, "og_status", json!({}))["samples"][0]["report"];
    assert_eq!(report["state"], "unreadable");
    assert_eq!(report["unreadable_sections"], 1);
    for offset in [0, 1] {
        let a = &structured(&s, "og_findings", json!({"offset":offset}))["assessment"];
        assert_eq!(a["status"], "partly_assessed");
        assert_eq!(a["scope"]["partial"], true);
        assert_eq!(a["scope"]["autosomes"], json!(["chr20"]));
        assert_eq!(a["scope"], report["scope"]);
        assert!(a["not_run"].to_string().contains("unreadable"));
    }
}

#[test]
fn report_version_and_generation_guard() {
    let mut v = summary(&[], &[]);
    v["manifest"] = json!([["run", "pipeline_version", "1.2.3"]]);
    let g = genome("generation", &v, SHOWN);
    let s = server(&g, &[]);
    let result = structured(&s, "og_findings", json!({}));
    assert_eq!(result["basis"]["og_version"], "1.2.3");
    assert_eq!(result["basis"]["server_version"], og_mcp::version(HASH));
    let same = structured(
        &s,
        "og_findings",
        json!({"expected_generated_utc":v["generated_utc"]}),
    );
    assert_eq!(same, result);
    let (err, failed) = call(
        &s,
        "og_findings",
        json!({"expected_generated_utc":"earlier"}),
    );
    assert!(failed && err.contains("report_changed"), "{err}");
}

#[test]
fn pipeline_wide_limits_are_preserved_without_downrating_every_run() {
    let mut v = summary(&[], &[]);
    v["not_assessed"] = json!([
        "Mosaic and low-fraction small variants (only chrM heteroplasmy is reported, and with step 49 the CHIP genes)",
        "Methylation and imprinting",
        "Repeat expansions outside the ExpansionHunter catalog",
        "Phase: step 31 places two variants in one gene in trans or cis only when at least 2 reads or read pairs cover both positions and 80% of them agree; other pairs stay unknown, and any pair needs a clinical test to confirm",
        "Variants of uncertain significance (not interpreted)"
    ]);
    v["not_run"] = json!([]);
    v.as_object_mut().unwrap().remove("scope");
    v["sections"]["clinvar"]
        .as_object_mut()
        .unwrap()
        .remove("partial");
    let g = genome("limits", &v, SHOWN);
    let result = structured(&server(&g, &[]), "og_findings", json!({}));
    assert_eq!(result["assessment"]["status"], "assessed");
    assert_eq!(result["assessment"]["not_assessed"], v["not_assessed"]);
    v["not_assessed"]
        .as_array_mut()
        .unwrap()
        .push(json!("An extra limitation"));
    let g = genome("extra-limit", &v, SHOWN);
    assert_eq!(
        structured(&server(&g, &[]), "og_findings", json!({}))["assessment"]["status"],
        "partly_assessed"
    );
}

/// The hard-to-read genes step 16b measures in this version, as its summary
/// counts them.
fn catalog_genes() -> usize {
    include_str!("../../../../assets/callability_genes.tsv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.contains("\tclinical_panel\t"))
        .count()
        - 1
}

#[test]
fn a_gene_is_assessed_only_with_the_scope_and_the_catalogue_of_its_run() {
    let autosomes: Vec<_> = (1..=22).map(|i| format!("chr{i}")).collect();
    let mut v = summary(&[], &[]);
    v["scope"] = json!({"autosomes":autosomes,"chrx":true,"partial":false,"intervals":null});
    v["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    v["sections"]["callability"] =
        json!({"state":"ok","data":{"catalog_genes":catalog_genes(),"not_read":[]}});
    v["sections"]["clinvar"]
        .as_object_mut()
        .unwrap()
        .remove("partial");
    let status = |name: &str, v: &Value| {
        let g = genome(name, v, SHOWN);
        structured(
            &server(&g, &[Kind::Act, Kind::Sensitive]),
            "og_findings",
            json!({"gene":"BRCA1"}),
        )["assessment"]["gene_status"]
            .clone()
    };
    assert_eq!(status("own-catalogue", &v), "assessed");
    // A sample with no Y counts its Y genes apart.
    let mut no_y = v.clone();
    no_y["sections"]["callability"]["data"]["catalog_genes"] = json!(catalog_genes() - 2);
    no_y["sections"]["callability"]["data"]["no_y_chromosome"] = json!(["SRY", "HSFY1"]);
    assert_eq!(status("no-y", &no_y), "assessed");
    // An earlier version measured fewer genes and did not name them.
    let mut older = v.clone();
    older["sections"]["callability"]["data"]["catalog_genes"] = json!(1572);
    assert_eq!(status("older-catalogue", &older), "not_measured");
    older["sections"]["callability"]["data"]
        .as_object_mut()
        .unwrap()
        .remove("catalog_genes");
    assert_eq!(status("no-catalogue", &older), "not_measured");
    // A gene of the clinical panel needs its own coding exons read.
    let tp53 = |name: &str, panel: Option<Value>| {
        let mut v = v.clone();
        if let Some(panel) = panel {
            v["sections"]["callability"]["data"]["clinical_panel"] = panel;
        }
        structured(
            &server(&genome(name, &v, SHOWN), &[Kind::Act, Kind::Sensitive]),
            "og_findings",
            json!({"gene":"TP53"}),
        )["assessment"]
            .clone()
    };
    let unread = |exon: &str| {
        json!({"read":[],"not_read":[{"gene":"TP53","share":0.97,"status":"exon not read",
            "worst_exon":{"exon":exon,"share":0.125}}]})
    };
    // Its answer names the unread exon and its share, and no other text of
    // the summary.
    for (name, panel, want, exon) in [
        ("panel-before", None, "not_measured", Value::Null),
        (
            "panel-read",
            Some(json!({"read":[{"gene":"TP53","exons":10}],"not_read":[]})),
            "assessed",
            Value::Null,
        ),
        (
            "panel-nine-exons",
            Some(json!({"read":[{"gene":"TP53","exons":9}],"not_read":[]})),
            "not_measured",
            Value::Null,
        ),
        (
            "panel-unread",
            Some(unread("TP53:exon5")),
            "not_read",
            json!({"exon":"TP53:exon5","callable_share":0.125}),
        ),
        (
            "panel-other-gene",
            Some(unread("BRCA1:exon5")),
            "not_read",
            Value::Null,
        ),
        (
            "panel-other-text",
            Some(unread("TP53:exon5 /data/someone")),
            "not_read",
            Value::Null,
        ),
        (
            "panel-absent",
            Some(json!({"read":[],"not_read":[]})),
            "not_measured",
            Value::Null,
        ),
    ] {
        let got = tp53(name, panel);
        assert_eq!(got["gene_status"], want, "{name}");
        assert_eq!(got["unread_exon"], exon, "{name}");
    }
    // An exon's name has at most 5 digits and no leading zero, so a saved
    // summary cannot make the answer long.
    for (i, digits) in ["9".repeat(70_000), "123456".into(), "05".into(), "0".into()]
        .iter()
        .enumerate()
    {
        let got = tp53(
            &format!("panel-digits-{i}"),
            Some(unread(&format!("TP53:exon{digits}"))),
        );
        assert_eq!(got["gene_status"], "not_read", "{i}");
        assert_eq!(got["unread_exon"], Value::Null, "{i}");
    }
    // Without called chromosomes or intervals the scope is not known.
    v.as_object_mut().unwrap().remove("scope");
    assert_eq!(status("no-scope", &v), "partial");
}

#[test]
fn gene_callability_runs_after_the_visibility_rule() {
    let mut a = summary(&[], &[]);
    a["scope"] = json!({"autosomes":["chr7","chr17"],"chrx":false,"partial":true,"intervals":null});
    a["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    a["sections"]["callability"] = json!({"state":"ok","data":{"catalog_genes":catalog_genes(),"not_read":[],"not_read_owned":[]}});
    let mut b = a.clone();
    b["sections"]["callability"]["data"]["not_read"] = json!([{"gene":"BRCA1","share":0.4,"worst_exon":{"exon":"BRCA1:exon10","share":0.25}},
            {"gene":"CFTR","share":0.12}]);
    b["sections"]["callability"]["data"]["not_read_owned"] = json!([{"gene":"PMS2","share":0.1}]);
    let ask = |g: &Genome, open: &[Kind], gene: &str| {
        structured(&server(g, open), "og_findings", json!({"gene":gene}))
    };
    let both = &[Kind::Act, Kind::Sensitive];
    for (name, command, open) in [
        ("act-closed", SHOWN, &[Kind::Sensitive][..]),
        ("sensitive", SHOWN, &[Kind::Act][..]),
        ("optout", OPTED_OUT, &both[..]),
    ] {
        let one = genome(&format!("no-gap-{name}"), &a, command);
        let two = genome(&format!("gap-{name}"), &b, command);
        let before = ask(&one, open, "BRCA1");
        assert_eq!(before, ask(&two, open, "BRCA1"));
        assert_eq!(before["assessment"]["gene_status"], "closed");
        let closed = ask(&two, open, "BRCA1").to_string();
        assert!(!closed.contains("exon"), "{closed}");
    }
    let g = genome("callability", &b, SHOWN);
    assert_eq!(
        ask(&g, both, "BRCA1")["assessment"]["unread_exon"],
        json!({"exon":"BRCA1:exon10","callable_share":0.25})
    );
    for (gene, status) in [
        ("CFTR", "not_read"),
        ("PMS2", "not_read"),
        ("BRCA2", "outside_scope"),
    ] {
        assert_eq!(
            ask(&g, both, gene)["assessment"]["gene_status"],
            status,
            "{gene}"
        );
    }
    let mut malformed = a.clone();
    malformed["sections"]["callability"]["data"] = json!({});
    let missing = genome("bad-callability", &malformed, SHOWN);
    assert_eq!(
        ask(&missing, both, "BRCA1")["assessment"]["gene_status"],
        "not_assessed"
    );
    let g = genome("read", &a, SHOWN);
    assert_eq!(
        ask(&g, both, "BRCA1")["assessment"]["gene_status"],
        "assessed"
    );
}

/// Why a gene or an rsID has no finding: while any result is closed, one
/// answer for every name, whether or not the sample has a pathogenic variant
/// there. Opened, the same two samples differ.
#[test]
fn why_there_is_no_finding_is_one_answer_while_any_result_is_closed() {
    let none = summary(&["CFTR"], &[]);
    let mut hit = none.clone();
    let mut row = synthetic_hit("MYH7", "chr14", 23_429_279, ["C", "T"], "het");
    row["rsid"] = json!("rs900000003");
    let hits = &mut hit["sections"]["clinvar"]["data"];
    hits["hits"].as_array_mut().unwrap().push(row);
    hits["count"] = json!(2);
    add_secondary_finding(&mut hit, "MYH7", "chr14:23429279 C>T", "het");
    let both = &[Kind::Act, Kind::Sensitive][..];
    let child = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nS1\tfemale\tdad\tmum\t\tyes\tyes\ndad\tmale\t\t\tmum\tyes\tno\nmum\tfemale\t\t\tdad\tyes\tno\n";
    let asked = [
        json!({"gene": "MYH7"}),
        json!({"rsid": "rs900000003"}),
        json!({"gene": "MYH7", "rsid": "rs900000003"}),
        json!({"gene": "CFTR"}),
        json!({"rsid": "rs1"}),
    ];
    for (name, command, open, family) in [
        ("why-act", SHOWN, &[Kind::Sensitive][..], false),
        ("why-sensitive", SHOWN, &[Kind::Act][..], false),
        ("why-none-open", SHOWN, &[][..], false),
        ("why-off", OPTED_OUT, both, false),
        ("why-unknown", "", both, false),
        ("why-child", SHOWN, both, true),
    ] {
        let a = genome(&format!("{name}-a"), &none, command);
        let b = genome(&format!("{name}-b"), &hit, command);
        for g in [&a, &b] {
            if family {
                std::fs::create_dir_all(g.dir.join("genomes/fam")).unwrap();
                std::fs::write(g.dir.join("genomes/fam/members.tsv"), child).unwrap();
            }
        }
        for args in &asked {
            let say = |g: &Genome| structured(&server(g, open), "og_findings", args.clone());
            let (without, with) = (say(&a), say(&b));
            assert_eq!(without.to_string(), with.to_string(), "{name} {args}");
            assert_eq!(
                with["assessment"]["why"],
                json!([og_lookup::why::CLOSED]),
                "{name} {args}"
            );
        }
    }
    let a = genome("why-open-a", &none, SHOWN);
    let b = genome("why-open-b", &hit, SHOWN);
    for args in &asked[..3] {
        let say = |g: &Genome| {
            structured(&server(g, both), "og_findings", args.clone())["assessment"]["why"].clone()
        };
        assert_ne!(say(&a), say(&b), "control: {args}");
    }
    // Nothing asked, nothing said; and no other text than an rsID.
    let v = structured(&server(&a, both), "og_findings", json!({}));
    assert!(v["assessment"].get("why").is_none(), "{v}");
    for bad in ["rs", "1234", "rs12a", "RS12", "rs1234567890123"] {
        let (text, error) = call(&server(&a, both), "og_findings", json!({"rsid": bad}));
        assert!(error && text.contains("invalid_argument"), "{bad}: {text}");
    }
}

/// A step 16b that left no usable result of this run, and a gene it lists as
/// not read, each get their own reason, and no text of the summary itself.
#[test]
fn why_follows_the_state_of_the_callability_step() {
    let mut v = summary(&[], &[]);
    v["scope"] = json!({"autosomes":["chr17"],"chrx":false,"partial":true,"intervals":null});
    v["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    let row = |row: Value| {
        json!({"state":"ok","data":{"catalog_genes":catalog_genes(),"not_read":[],"not_read_owned":[],
            "clinical_panel":{"read":[],"not_read":[row]}}})
    };
    let ok = |exon: &str| {
        row(json!({"gene":"TP53","share":0.97,"status":"exon not read",
            "worst_exon":{"exon":exon,"share":0.125}}))
    };
    let old = " is from an earlier run, so whether this gene was read is not known.";
    for (name, section, want) in [
        ("stale", json!({"state":"stale","data":{"not_read":[]}}), format!("Not assessed: the result of gene callability (step 16b){old}")),
        ("failed", json!({"state":"failed","data":null}), "Not assessed: gene callability (step 16b) failed, so whether this gene was read is not known.".to_owned()),
        ("empty", json!({"state":"ok","data":null}), "Not assessed: the result of gene callability (step 16b) is empty, so whether this gene was read is not known.".to_owned()),
        ("exon", ok("TP53:exon5"), "Not read well enough to call: exon TP53:exon5 is 12.5% callable (bases with 10 or more reads of mapping quality 20 or more); a call needs 90.0%.".to_owned()),
        ("unmeasured", row(json!({"gene":"TP53","share":1.0,"status":"coding exons not measured"})), "Not shown to be read: step 16b did not measure each of its coding exons.".to_owned()),
        ("free-text", row(json!({"gene":"TP53","share":1.0,"status":"/data/me/S1.bam"})), "Not read well enough to call: step 16b lists it as not read.".to_owned()),
        ("free-exon", ok("/data/me/S1.bam:exon5"), "Not read well enough to call: step 16b lists it as not read.".to_owned()),
        ("long-exon", ok(&format!("TP53:exon{}", "9".repeat(70_000))), "Not read well enough to call: step 16b lists it as not read.".to_owned()),
    ] {
        v["sections"]["callability"] = section;
        let g = genome(&format!("why-step-{name}"), &v, SHOWN);
        let both = &[Kind::Act, Kind::Sensitive];
        let got = structured(&server(&g, both), "og_findings", json!({"gene":"TP53"}));
        assert_eq!(got["assessment"]["why"][1], want, "{name}: {got}");
        assert_ne!(got["assessment"]["gene_status"], "assessed", "{name}");
    }
}

#[test]
fn section_states_for_steps_and_derived_sections_across_tools() {
    for key in ["clinvar", "acmg_sf", "coverage"] {
        for (state, expected) in [
            ("ok", "ready"),
            ("missing", "ready"),
            ("failed", "ready"),
            ("stale", "stale"),
            ("unreadable", "unreadable"),
        ] {
            let mut v = summary(&[], &[]);
            v["sections"] = json!({(key):{"state":state,"title":"Test section","data":{}}});
            v.as_object_mut().unwrap().remove("scope");
            v["not_run"] = json!([]);
            v["not_assessed"] = json!([]);
            let g = genome(&format!("state-{key}-{state}"), &v, SHOWN);
            let s = server(&g, &[]);
            let status = structured(&s, "og_status", json!({}));
            let findings = structured(&s, "og_findings", json!({}));
            assert_eq!(
                status["samples"][0]["report"]["state"], expected,
                "{key} {state}"
            );
            let a = &findings["assessment"];
            assert_eq!(a["status"] == "assessed", state == "ok", "{key} {state}");
            assert_eq!(
                a["not_run"].to_string().contains("unreadable"),
                state == "unreadable"
            );
        }
    }
}

#[test]
fn unparseable_interval_never_echoes_the_path_or_attests_to_full_scope() {
    let mut v = summary(&[], &[]);
    v["scope"] = json!({"intervals":"private-targets.bed"});
    let g = genome("unknown-intervals", &v, SHOWN);
    let s = server(&g, &[Kind::Sensitive, Kind::Act]);
    for method in ["og_status", "og_findings"] {
        let response = structured(&s, method, json!({}));
        assert!(!response.to_string().contains("private-targets"));
        let scope = if method == "og_status" {
            &response["samples"][0]["report"]["scope"]
        } else {
            &response["assessment"]["scope"]
        };
        assert_eq!(scope["partial"], true);
        assert_eq!(scope["unknown"], true);
        assert_eq!(scope["intervals"], true);
    }
}

#[test]
fn review_neighbour_query_is_identical_with_or_without_a_hidden_multi_gene_hit() {
    let mut baseline = summary(&[], &[]);
    baseline["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    baseline["sections"]["callability"] =
        json!({"state":"ok","data":{"not_read":[],"not_read_owned":[]}});
    baseline["scope"] = json!({"autosomes":["chr17"],"chrx":false,"partial":true});
    let mut hidden = baseline.clone();
    let hit = synthetic_hit("BRCA1,NBR2", "chr17", 1234567, ["A", "G"], "het");
    hidden["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    hidden["sections"]["clinvar"]["data"]["count"] = json!(1);
    for (name, command, open) in [
        ("sensitive", SHOWN, &[Kind::Act][..]),
        ("optout", OPTED_OUT, &[Kind::Act, Kind::Sensitive][..]),
    ] {
        let before = genome(&format!("neighbour-before-{name}"), &baseline, command);
        let after = genome(&format!("neighbour-after-{name}"), &hidden, command);
        let query = |g: &Genome| call(&server(g, open), "og_findings", json!({"gene":"NBR2"}));
        let (plain, failed) = query(&before);
        let (with_hit, hidden_failed) = query(&after);
        assert!(!failed && !hidden_failed);
        assert!(
            plain.as_bytes() == with_hit.as_bytes(),
            "hidden row affected {name}"
        );
        let result = structured(
            &server(&before, open),
            "og_findings",
            json!({"gene":"NBR2"}),
        );
        assert_eq!(result["assessment"]["gene_status"], "closed", "{name}");
    }
}

/// APOE starts at chr19:44905791, and 2,000 bases beside it count as it. A call
/// that a note names by its first base can reach in there: the answer is then the
/// one of a sample without that call.
#[test]
fn a_long_call_beside_an_open_hit_tells_of_no_closed_place() {
    let with = |key: &str, note: &str| {
        let mut v = summary(&[], &[]);
        let mut hit = synthetic_hit("TOMM40", "chr19", 44_903_787, ["A", "G"], "het");
        if !key.is_empty() {
            hit[key] = json!(note);
        }
        v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
        v["sections"]["clinvar"]["data"]["count"] = json!(1);
        v
    };
    let neighbour = |calls: &[(u64, usize)]| {
        let entries: Vec<String> = calls
            .iter()
            .map(|(pos, length)| {
                let reference = "C".to_owned() + &"T".repeat(length - 1);
                format!("chr19:{pos}:{reference}:C:3:unknown:gene_unchecked")
            })
            .collect();
        og_summary::collect::clinvar::neighbour_note_for_gene(entries.join("|").as_bytes(), None)
            .unwrap()
    };
    let ask = |name: &str, v: &Value, open: &[Kind]| {
        let g = genome(&format!("long-call-{name}"), v, SHOWN);
        let (text, failed) = call(&server(&g, open), "og_findings", json!({}));
        assert!(!failed, "{text}");
        text
    };
    let act = &[Kind::Act][..];
    let plain = ask("none", &with("", ""), act);
    assert!(plain.contains("44903787"), "{plain}");
    let before = (44_903_788, 3);
    let kept = ask("before", &with("neighbour", &neighbour(&[before])), act);
    assert!(kept.contains("chr19:44903788 CTT>C"), "{kept}");
    for (name, closed) in [
        // Its last base is the first one of the padded place.
        ("edge", (44_903_789, 3)),
        ("into-the-gene", (44_903_790, 2_003)),
    ] {
        let note = neighbour(&[closed]);
        let one = ask(name, &with("neighbour", &note), act);
        assert_eq!(one, plain, "{name}");
        // The words of the call that stays are those it has alone.
        let two = neighbour(&[before, closed]);
        let both = ask(&format!("{name}-two"), &with("neighbour", &two), act);
        assert_eq!(both, kept, "{name}");
        let opened = ask(
            &format!("{name}-open"),
            &with("neighbour", &note),
            &[Kind::Act, Kind::Sensitive],
        );
        assert!(opened.contains(&format!("chr19:{}", closed.0)), "{opened}");
    }
    let part = format!(
        "part of a combined allele: chr19:44903787 A{}>G",
        "T".repeat(4)
    );
    assert_eq!(
        ask("part", &with("combined_allele", &part), act),
        ask("no-part", &with("combined_allele", "."), act)
    );
}

/// A closed result to act on can lie beside an open hit, and the note of the
/// open hit names it. The answers are then those of a sample without the closed
/// call, and the open finding stays with its other notes.
#[test]
fn a_closed_act_result_beside_an_open_hit_leaves_no_trace() {
    let sensitive = [Kind::Sensitive];
    let neighbour = |calls: &[&str]| {
        let entries: Vec<String> = calls
            .iter()
            .map(|call| format!("chr1:{call}:3:unknown:gene_unchecked"))
            .collect();
        og_summary::collect::clinvar::neighbour_note_for_gene(entries.join("|").as_bytes(), None)
            .unwrap()
    };
    let possible = |key: &str, calls: &[&str]| {
        let named: Vec<String> = calls
            .iter()
            .map(|call| {
                let f: Vec<&str> = call.split(':').collect();
                format!("chr1:{} {}>{}", f[0], f[1], f[2])
            })
            .collect();
        let named = named.join(", ");
        if key == "possibly" {
            format!("possibly one allele with {named}: check ClinVar for a combined record")
        } else {
            format!(
                "unphased: may be one allele with {named} (check ClinVar for a combined record), or on the other copy of the gene (both copies hit); phasing from reads or parents settles it"
            )
        }
    };
    // An open hit in TOE1 whose note of the kind `key` names these calls, and
    // with `closed` a MUTYH result to act on.
    let sample = |key: &str, calls: &[&str], closed: Option<[&str; 2]>| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut open = synthetic_hit("TOE1", "chr1", 45_332_003, ["C", "T"], "het");
        if !calls.is_empty() {
            if key == "neighbour" {
                open["neighbour"] = json!(neighbour(calls));
            } else {
                open["combined_allele"] = json!(possible(key, calls));
            }
        }
        let mut hits = vec![open];
        if let Some(alleles) = closed {
            let mut hit = synthetic_hit("MUTYH", "chr1", 45_332_000, alleles, "hom");
            hit["neighbour"] = json!(neighbour(&["45332003:C:T"]));
            hits.push(hit);
            let variant = format!("chr1:45332000 {}>{}", alleles[0], alleles[1]);
            v["sections"]["clinical"] = json!({"state": "ok", "data": {"acmg_sf": {
                "clinvar_hits": [{
                    "gene": "MUTYH", "variant": variant, "genotype": "hom",
                    "significance": "Pathogenic", "low_confidence": false,
                    "clinical_assessment": {"version": 5, "outcome": "hom", "witness": [variant]}
                }],
                "high_impact": []
            }}});
        }
        let data = &mut v["sections"]["clinvar"]["data"];
        data["hits"].as_array_mut().unwrap().extend(hits);
        data["count"] = json!(data["hits"].as_array().unwrap().len());
        v
    };
    let long = "G".to_owned() + &"A".repeat(60);
    for (name, key, closed, others) in [
        // Another allele of the closed base and a deletion over it are other
        // variants: they stay.
        (
            "small",
            "neighbour",
            ["G", "A"],
            &["45332006:G:C", "45332000:G:T", "45331998:ATGC:A"][..],
        ),
        // The note shortens the long allele, in REF or in ALT.
        ("long", "neighbour", [&long[..], "G"], &["45332006:G:C"][..]),
        (
            "longer",
            "neighbour",
            ["G", &long[..]],
            &["45332006:G:C"][..],
        ),
        (
            "link",
            "possibly",
            ["G", "A"],
            &["45332006:G:C", "45332000:G:T"][..],
        ),
        (
            "unphased",
            "may be",
            ["G", "A"],
            &["45332006:G:C", "45332000:G:T"][..],
        ),
    ] {
        let call = format!("45332000:{}:{}", closed[0], closed[1]);
        let mut cases = vec![Vec::new()];
        cases.extend(others.iter().map(|other| vec![*other]));
        for (i, left) in cases.iter().enumerate() {
            let name = format!("{name}-{i}");
            let calls: Vec<&str> = [&call[..]]
                .into_iter()
                .chain(left.iter().copied())
                .collect();
            let without = genome(
                &format!("near-act-no-{name}"),
                &sample(key, left, None),
                SHOWN,
            );
            let with = genome(
                &format!("near-act-{name}"),
                &sample(key, &calls, Some(closed)),
                SHOWN,
            );
            let want = answers(&server(&without, &sensitive));
            assert!(want[2].contains("45332003"), "{name}: {}", want[2]);
            for other in left {
                let f: Vec<&str> = other.split(':').collect();
                let written = format!("chr1:{} {}>{}", f[0], f[1], f[2]);
                assert!(want[2].contains(&written), "{name}: {}", want[2]);
            }
            assert_eq!(answers(&server(&with, &sensitive)), want, "{name}");
            // The control: with act open the note names the call.
            let (opened, _) = call_findings(&server(&with, &[Kind::Act, Kind::Sensitive]));
            let lead = if key == "neighbour" {
                "a called variant".to_owned()
            } else {
                format!("{key} one allele with")
            };
            let named = format!("{lead} chr1:45332000");
            assert!(opened.contains(&named), "{named}: {opened}");
            assert!(opened.contains("sf-mutyh"), "{opened}");
        }
    }
}

fn call_findings(s: &Server) -> (String, bool) {
    call(s, "og_findings", json!({"limit": 50}))
}

/// A finding of an open gene stays when a hidden row names that gene beside
/// a closed one: taking it away would tell of the hidden row. The hidden row
/// is a small variant, or a deletion that spans the open finding.
#[test]
fn a_hidden_multi_gene_row_takes_no_finding_of_an_open_gene() {
    let mut baseline = summary(&["CFTR"], &[]);
    let hits = |v: &mut Value, hit: Value| {
        let data = &mut v["sections"]["clinvar"]["data"];
        data["hits"].as_array_mut().unwrap().push(hit);
        data["count"] = json!(data["hits"].as_array().unwrap().len());
    };
    let mut own = synthetic_hit("NBR2", "chr17", 1_234_000, ["C", "T"], "het");
    own["rsids"] = json!(["rs900000006"]);
    hits(&mut baseline, own);
    let sv = |genes: Value| {
        let mut section = fixture()["sections"]["annotsv"].clone();
        let mut row = section["data"]["rows"][0].clone();
        row["sv"] = json!("17:1230000-1240000");
        row["acmg_class"] = json!("4");
        row["genes"] = genes;
        section["data"]["rows"] = json!([row]);
        section["data"]["count"] = json!(1);
        section["data"]["downgraded"] = json!([]);
        section
    };
    let mut small = baseline.clone();
    let hidden = synthetic_hit("BRCA1,NBR2", "chr17", 1_234_567, ["A", "G"], "het");
    hits(&mut small, hidden);
    let (mut before_sv, mut long) = (baseline.clone(), baseline.clone());
    before_sv["sections"]["annotsv"] = sv(json!([]));
    before_sv["sections"]["annotsv"]["data"]["rows"] = json!([]);
    before_sv["sections"]["annotsv"]["data"]["count"] = json!(0);
    long["sections"]["annotsv"] = sv(json!(["BRCA1", "NBR2"]));
    let both = &[Kind::Act, Kind::Sensitive][..];
    let queries = [
        json!({"limit": 50}),
        json!({"gene": "NBR2"}),
        json!({"gene": "BRCA1"}),
        json!({"rsid": "rs900000006"}),
        json!({"rsid": "rs1"}),
        json!({"limit": 1, "offset": 1}),
    ];
    for (kind, before, after) in [("small", &baseline, &small), ("long", &before_sv, &long)] {
        for (name, command, open) in [
            ("sensitive", SHOWN, &[Kind::Act][..]),
            ("none-open", SHOWN, &[][..]),
            ("optout", OPTED_OUT, both),
            ("unknown", "", both),
        ] {
            let a = genome(&format!("own-{kind}-{name}-a"), before, command);
            let b = genome(&format!("own-{kind}-{name}-b"), after, command);
            for args in &queries {
                let (plain, failed) = call(&server(&a, open), "og_findings", args.clone());
                let (with, with_failed) = call(&server(&b, open), "og_findings", args.clone());
                assert!(!failed && !with_failed);
                assert_eq!(plain, with, "{kind} {name} {args}");
            }
            assert_eq!(answers(&server(&a, open)), answers(&server(&b, open)));
            let own = structured(&server(&b, open), "og_findings", json!({"gene": "NBR2"}));
            assert_eq!(own["total"], 1, "{kind} {name}: {own}");
        }
        // Control: opened, the row is there beside the other finding.
        let open = genome(&format!("own-{kind}-open"), after, SHOWN);
        let own = structured(&server(&open, both), "og_findings", json!({"gene": "NBR2"}));
        assert_eq!(own["total"], 2, "{kind}: {own}");
    }
}

/// The same while only the results to act on are closed: a class 5 deletion
/// over an open finding, confirmed or not, and a CPSR variant of two genes.
#[test]
fn a_closed_act_row_of_many_genes_takes_no_finding_of_one() {
    let mut baseline = summary(&["CFTR"], &["APC"]);
    let mut cpsr = baseline["sections"]["cpsr"]["data"]["plp"][0].clone();
    baseline["sections"]["cpsr"]["data"]["plp"] = json!([]);
    let mut own = synthetic_hit("GJB2", "chr13", 20_189_546, ["C", "T"], "het");
    own["rsids"] = json!(["rs900000010"]);
    let data = &mut baseline["sections"]["clinvar"]["data"];
    data["hits"].as_array_mut().unwrap().push(own);
    data["count"] = json!(2);
    let mut section = fixture()["sections"]["annotsv"].clone();
    let mut row = section["data"]["rows"][0].clone();
    section["data"]["downgraded"] = json!([]);
    section["data"]["rows"] = json!([]);
    section["data"]["count"] = json!(0);
    baseline["sections"]["annotsv"] = section;
    row["sv"] = json!("13:20180000-20200000");
    row["acmg_class"] = json!("5");
    row["caller"] = json!("manta");
    row["genes"] = json!(["GENE1", "GJB2"]);
    let deletion = |support: u8| {
        let mut v = baseline.clone();
        let mut row = row.clone();
        row["support"] = json!(support);
        v["sections"]["annotsv"]["data"]["rows"] = json!([row]);
        v["sections"]["annotsv"]["data"]["count"] = json!(1);
        v
    };
    for (key, value) in [
        ("gene", "GENE1,GJB2"),
        ("variant", "chr13:20190000 A>G"),
        ("final", "Pathogenic"),
        ("clinvar", "Pathogenic"),
    ] {
        cpsr[key] = json!(value);
    }
    let mut small = baseline.clone();
    small["sections"]["cpsr"]["data"]["plp"] = json!([cpsr]);
    let before = genome("many-before", &baseline, SHOWN);
    let act_open = [Kind::Act, Kind::Sensitive];
    for (kind, level, after) in [
        ("confirmed", "act", deletion(2)),
        ("possible", "review", deletion(1)),
        ("cpsr", "review", small),
    ] {
        let after = genome(&format!("many-{kind}"), &after, SHOWN);
        for open in [&[Kind::Sensitive][..], &[]] {
            let (a, b) = (server(&before, open), server(&after, open));
            for args in [
                json!({"limit": 50}),
                json!({"level": "review"}),
                json!({"gene": "GJB2"}),
                json!({"gene": "GENE1"}),
                json!({"rsid": "rs900000010"}),
                json!({"rsid": "rs1"}),
                json!({"gene": "GJB2", "rsid": "rs1"}),
                json!({"limit": 1, "offset": 1}),
            ] {
                let (plain, failed) = call(&a, "og_findings", args.clone());
                let (with, with_failed) = call(&b, "og_findings", args.clone());
                assert!(!failed && !with_failed);
                assert_eq!(plain, with, "{kind} {open:?} {args}");
            }
            assert_eq!(answers(&a), answers(&b), "{kind} {open:?}");
            let own = structured(&b, "og_findings", json!({"gene": "GJB2"}));
            assert_eq!(own["total"], 1, "{kind} {open:?}: {own}");
        }
        // Control: opened, the row is there beside the other finding.
        let own = structured(
            &server(&after, &act_open),
            "og_findings",
            json!({"gene": "GJB2"}),
        );
        assert_eq!(own["total"], 2, "{kind}: {own}");
        assert!(
            own["items"]
                .as_array()
                .unwrap()
                .iter()
                .any(|i| i["level"] == level && i.to_string().contains("GENE1")),
            "{kind}: {own}"
        );
    }
}

/// Two changes at one position with different alleles are two variants. The
/// one that shows by itself stays while the other is closed with the results
/// to act on. The closed one stays closed in every row and spelling of it.
#[test]
fn a_closed_allele_takes_no_other_allele_of_its_position() {
    let mut baseline = summary(&["CFTR"], &["APC"]);
    let plp = baseline["sections"]["cpsr"]["data"]["plp"][0].clone();
    baseline["sections"]["cpsr"]["data"]["plp"] = json!([]);
    let hit = |alleles: [&str; 2], rsid: &str| {
        let mut hit = synthetic_hit("GJB2", "chr13", 20_189_546, alleles, "het");
        hit["rsids"] = json!([rsid]);
        hit
    };
    let push = |v: &mut Value, hit: Value| {
        let data = &mut v["sections"]["clinvar"]["data"];
        data["hits"].as_array_mut().unwrap().push(hit);
        data["count"] = json!(data["hits"].as_array().unwrap().len());
    };
    push(&mut baseline, hit(["C", "T"], "rs900000011"));
    let closed = |variant: &str| {
        let (mut v, mut row) = (baseline.clone(), plp.clone());
        for (key, value) in [
            ("gene", "GJB2"),
            ("variant", variant),
            ("final", "Pathogenic"),
            ("clinvar", "Pathogenic"),
        ] {
            row[key] = json!(value);
        }
        v["sections"]["cpsr"]["data"]["plp"] = json!([row]);
        v
    };
    let point = closed("chr13:20189546 C>G");
    let mut twice = point.clone();
    push(&mut twice, hit(["CA", "GA"], "rs900000012"));
    let before = genome("allele-before", &baseline, SHOWN);
    for (kind, after) in [
        ("point", point),
        ("twice", twice),
        ("padded", closed("13:20189545 GC>GG")),
        ("deletion", closed("chr13:20189546 CAG>C")),
    ] {
        let after = genome(&format!("allele-{kind}"), &after, SHOWN);
        for open in [&[Kind::Sensitive][..], &[]] {
            let (a, b) = (server(&before, open), server(&after, open));
            for args in [
                json!({"limit": 50}),
                json!({"level": "review"}),
                json!({"gene": "GJB2"}),
                json!({"rsid": "rs900000011"}),
                json!({"rsid": "rs900000012"}),
                json!({"rsid": "rs1"}),
                json!({"gene": "GJB2", "rsid": "rs1"}),
                json!({"limit": 1, "offset": 1}),
            ] {
                let (plain, failed) = call(&a, "og_findings", args.clone());
                let (with, with_failed) = call(&b, "og_findings", args.clone());
                assert!(!failed && !with_failed);
                assert_eq!(plain, with, "{kind} {open:?} {args}");
            }
            assert_eq!(answers(&a), answers(&b), "{kind} {open:?}");
            let own = structured(&b, "og_findings", json!({"gene": "GJB2"}));
            assert_eq!(own["total"], 1, "{kind} {open:?}: {own}");
            assert_eq!(ids(&own), ["clinvar-gjb2-chr13-20189546-c-t"], "{own}");
        }
        // Control: opened, both alleles are there.
        let open = server(&after, &[Kind::Act, Kind::Sensitive]);
        let own = structured(&open, "og_findings", json!({"gene": "GJB2"}));
        assert_eq!(own["total"], 2, "{kind}: {own}");
    }
    // Control: the closed allele itself, also in another spelling, takes its
    // ClinVar row with it.
    let mut without = baseline.clone();
    let data = &mut without["sections"]["clinvar"]["data"];
    data["hits"].as_array_mut().unwrap().pop();
    data["count"] = json!(1);
    let without = genome("allele-without", &without, SHOWN);
    // A call that needs confirmation gives its variant in its text alone.
    let held = |variant: &str| {
        let mut v = closed(variant);
        v["sections"]["cpsr"]["data"]["plp"][0]["call_evidence"] =
            json!("Confirm the synthetic call");
        v
    };
    for (kind, after) in [
        ("same", closed("chr13:20189546 C>T")),
        ("pad", closed("chr13:20189545 GC>GT")),
        ("held", held("chr13:20189546 C>T")),
        ("held-pad", held("chr13:20189545 GC>GT")),
        ("held-colons", held("13:20189546:C:T")),
    ] {
        let after = genome(&format!("allele-{kind}"), &after, SHOWN);
        for open in [&[Kind::Sensitive][..], &[]] {
            let (a, b) = (server(&without, open), server(&after, open));
            let own = structured(&b, "og_findings", json!({"gene": "GJB2"}));
            assert_eq!(own["total"], 0, "{kind}: {own}");
            for args in [json!({"gene": "GJB2"}), json!({"rsid": "rs900000011"})] {
                assert_eq!(
                    call(&a, "og_findings", args.clone()),
                    call(&b, "og_findings", args.clone()),
                    "{kind} {open:?} {args}"
                );
            }
            assert_eq!(answers(&a), answers(&b), "{kind} {open:?}");
        }
        let open = server(&after, &[Kind::Act, Kind::Sensitive]);
        let own = structured(&open, "og_findings", json!({"gene": "GJB2"}));
        assert_eq!(own["total"], 1, "control {kind}: {own}");
        assert!(!own.to_string().contains("variant_key"), "{own}");
    }
    // The held call hides no other allele of its position.
    let held = genome("allele-held-other", &held("chr13:20189546 C>G"), SHOWN);
    for open in [&[Kind::Sensitive][..], &[]] {
        assert_eq!(
            answers(&server(&before, open)),
            answers(&server(&held, open))
        );
    }
}

/// An older summary has a row for a deletion and a small variant in one
/// gene. It tells of the deletion, so it closes with the results to act on,
/// and the small variant reads as it does without the deletion.
#[test]
fn a_row_made_from_a_deletion_closes_with_act() {
    let mut plain = summary(&["GJB2"], &[]);
    let hit = plain["sections"]["clinvar"]["data"]["hits"][0].clone();
    plain["sections"]["carrier"] = json!({"title": "Carrier list", "step": "06", "state": "ok",
        "data": {"hom_or_hemizygous": [], "two_hits": {"genes": []}, "carriers": [{
            "gene": "GJB2", "genotype": "het", "inheritance": "AR", "stars": 3,
            "condition": "Hearing loss", "significance": "Pathogenic",
            "variant": format!("{}:{} {}>{}", hit["chrom"].as_str().unwrap(), hit["pos"],
                hit["ref"].as_str().unwrap(), hit["alt"].as_str().unwrap())}]}});
    let mut both = plain.clone();
    both["sections"]["carrier"]["data"]["two_hits"]["genes"] =
        json!([{"gene": "GJB2", "condition": "Hearing loss"}]);
    let a = genome("two-hits-a", &plain, SHOWN);
    let b = genome("two-hits-b", &both, SHOWN);
    for open in [&[Kind::Sensitive][..], &[]] {
        assert_eq!(answers(&server(&a, open)), answers(&server(&b, open)));
    }
    let of = |g: &Genome, open: &[Kind]| {
        structured(&server(g, open), "og_findings", json!({"limit": 50}))["items"].to_string()
    };
    assert!(of(&b, &[]).contains("GJB2"), "{}", of(&b, &[]));
    assert!(of(&b, &[Kind::Act]).contains("two-hits-gjb2"));
}

/// A variant inside a closed gene is closed when its row names no gene, also
/// in a summary whose collector did not filter it.
#[test]
fn a_row_without_a_gene_is_closed_by_its_place() {
    let without = summary(&["CFTR"], &[]);
    // BTD is not a sensitive gene, LDLR is.
    for (gene, chrom, pos) in [("BTD", "chr3", 15_645_186), ("LDLR", "chr19", 11_105_600)] {
        let mut with = without.clone();
        let mut hit = synthetic_hit("", chrom, pos, ["G", "C"], "het");
        hit["rsids"] = json!(["rs900000007"]);
        let data = &mut with["sections"]["clinvar"]["data"];
        data["hits"].as_array_mut().unwrap().push(hit);
        data["count"] = json!(2);
        let both = &[Kind::Act, Kind::Sensitive][..];
        for (name, command) in [("off", OPTED_OUT), ("unknown", "")] {
            let a = genome(&format!("place-{gene}-{name}-a"), &without, command);
            let b = genome(&format!("place-{gene}-{name}-b"), &with, command);
            assert_eq!(
                answers(&server(&a, both)),
                answers(&server(&b, both)),
                "{gene} {name}"
            );
        }
        let open = genome(&format!("place-{gene}-open"), &with, SHOWN);
        let v = structured(&server(&open, both), "og_findings", json!({}));
        assert_eq!(v["total"], 2, "control {gene}: {v}");
    }
}

/// A saved note, reason or status is free text that can hold a file's name.
/// None of it is in the server's answer to why, whatever row holds it.
#[test]
fn no_text_of_the_summary_is_in_the_answer_to_why() {
    const SECRET: &str = "/data/secret/S1.bam";
    let row = |gene: &str, extra: Value| {
        let mut row = json!({"gene": gene, "variant": format!("chr7:100 {SECRET}"),
            "significance": "Pathogenic", "genotype": SECRET});
        row.as_object_mut()
            .unwrap()
            .extend(extra.as_object().unwrap().clone());
        row
    };
    let section =
        |data: Value| json!({"title": SECRET, "step": SECRET, "state": "ok", "data": data});
    let mut v = summary(&[], &[]);
    v["sections"]["bloodtype"] = section(json!({"systems": [
        {"system": "RhD", "phenotype": "D+", "confidence": "low", "note": SECRET},
        {"system": "ABO", "phenotype": "not determined", "note": SECRET}]}));
    v["sections"]["clinvar"] = section(json!({"count": 1, "hits": [
        row("GENEA", json!({"low_confidence": true, "call_evidence": SECRET, "gq": SECRET, "dp": SECRET}))]}));
    v["sections"]["acmg_sf"] = section(json!({
        "clinvar_hits": [], "structural": [],
        "high_impact": [row("GENEB", json!({"weak_call": true, "call_note": SECRET}))],
        "not_reported": [row("GENEC", json!({"reason": SECRET})),
            row("GENED", json!({"reason": format!("GENED is reported for {SECRET}")}))]}));
    v["sections"]["carrier"] = section(json!({"carriers": [], "hom_or_hemizygous": [],
        "set_aside": [row("GENEE", json!({"kind": SECRET, "name": SECRET}))],
        "uncertain": [row("GENEF", json!({"interpretation": SECRET}))]}));
    v["sections"]["annotsv"] = section(json!({"rows": [], "downgraded": [
        {"genes": ["GENEG"], "sv": SECRET, "type": SECRET, "acmg_class": SECRET, "rule_detail": SECRET},
        {"genes": ["GENEH"], "sv": "7:1-100", "type": "DEL", "acmg_class": "3", "rule_detail": SECRET}]}));
    v["sections"]["cpic"] = section(json!({"genes": [
        {"gene": "GENEI", "status": SECRET, "diplotype": SECRET},
        {"gene": "GENEJ", "status": "ambiguous", "diplotype": SECRET}]}));
    v["sections"]["expansions"] = section(json!({"flagged": [], "unsized": ["GENEK"], "loci": [
        {"locus": "GENEK", "repeat_count": SECRET},
        {"locus": "GENEL", "repeat_count": "10/20", "zone_label": SECRET},
        {"locus": "GENEM", "repeat_count": "10/20", "clinical_note": SECRET},
        {"locus": "GENEN", "repeat_count": SECRET, "status": SECRET, "pathologic_min": SECRET}]}));
    v["sections"]["chip"] = section(json!({"calls": [], "other": SECRET, "genes": [
        {"gene": "GENEO", "status": SECRET, "mean_depth": SECRET},
        {"gene": "GENEP", "status": "covered", "mean_depth": SECRET, "detection_limit_vaf": SECRET}]}));
    v["sections"]["traits"] = section(json!({"rows": [
        {"gene": "GENEQ", "trait": SECRET, "status": SECRET, "rsid": "rs900000008"}]}));
    v["sections"]["parascopy"] = section(json!({"smn1": {"cn": SECRET}}));
    let g = genome("why-free-text", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let saved = pycompat::json::loads(&v.to_string()).unwrap();
    let (own, sent) = (
        og_lookup::why::Why::new(&saved),
        og_lookup::why::Why::without_paths(&saved),
    );
    let genes: Vec<String> = ["ABO", "RHD", "SMN1"]
        .map(str::to_owned)
        .into_iter()
        .chain(('A'..='Q').map(|c| format!("GENE{c}")))
        .collect();
    let mut quoted = 0;
    for gene in &genes {
        let lines = sent.gene(gene);
        assert!(!lines.join(" ").contains("secret"), "{gene}: {lines:#?}");
        // Each row is read: the answer is not that of an unknown gene.
        assert_ne!(lines, sent.gene("GENEZ"), "{gene}");
        quoted += usize::from(own.gene(gene).join(" ").contains(SECRET));
        let v = structured(&s, "og_findings", json!({"gene": gene}));
        assert!(
            !v["assessment"].to_string().contains("secret"),
            "{gene}: {v}"
        );
    }
    // Control: the owner's own answer quotes them, all but a number's.
    assert!(quoted >= 17, "control: {quoted}");
    let by_rsid = structured(&s, "og_findings", json!({"rsid": "rs900000008"}));
    assert!(
        !by_rsid["assessment"].to_string().contains("secret"),
        "{by_rsid}"
    );
    // The whole answer on a blood group holds no note, beside a finding of
    // its gene.
    let mut hits = Vec::new();
    for (gene, chrom, pos) in [("RHD", "chr1", 25_300_000), ("ABO", "chr9", 133_250_000)] {
        hits.push(synthetic_hit(gene, chrom, pos, ["C", "T"], "het"));
    }
    v["sections"]["clinvar"]["data"] = json!({"count": 2, "hits": hits});
    let g = genome("why-free-text-blood", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    for gene in ["RHD", "ABO"] {
        let (text, failed) = call(&s, "og_findings", json!({"gene": gene}));
        assert!(!failed && !text.contains("secret"), "{text}");
        let answer: Value = serde_json::from_str(&text).unwrap();
        let items = answer["structuredContent"]["items"].as_array().unwrap();
        assert_eq!(items.len(), 1, "{text}");
        assert_eq!(items[0]["gene"], gene, "{text}");
    }
}

#[test]
fn review_missing_x_limits_site_screens_but_keeps_autosomes_known() {
    let mut v = summary(&[], &[]);
    let autosomes: Vec<_> = (1..=22).map(|i| format!("chr{i}")).collect();
    v["scope"] = json!({"autosomes":autosomes,"chrx":false,"partial":false,"intervals":null});
    v["not_run"] = json!([]);
    v["not_assessed"] = json!([]);
    v["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    v["sections"]["callability"] =
        json!({"state":"ok","data":{"catalog_genes":catalog_genes(),"not_read":[]}});
    v["sections"]["clinvar"]
        .as_object_mut()
        .unwrap()
        .remove("partial");
    for (i, marked) in [true, false].into_iter().enumerate() {
        if marked {
            v["sections"]["clinvar"]["partial"] = json!("partial: no calls on chrX");
        } else {
            v["sections"]["clinvar"]
                .as_object_mut()
                .unwrap()
                .remove("partial");
        }
        let g = genome(&format!("no-x-{i}"), &v, SHOWN);
        let s = server(&g, &[Kind::Act, Kind::Sensitive]);
        let report = &structured(&s, "og_status", json!({}))["samples"][0]["report"];
        let a = &structured(&s, "og_findings", json!({}))["assessment"];
        assert_eq!(a["scope"], report["scope"]);
        assert_eq!(a["scope"]["unknown"], false);
        assert_eq!(a["scope"]["partial"], true);
        assert_eq!(a["status"], "partly_assessed");
        for (gene, want) in [
            ("GLA", "outside_scope"),
            ("BRCA1", "assessed"),
            ("PCDH11Y", "partial"),
        ] {
            let answer = structured(&s, "og_findings", json!({"gene":gene}));
            assert_eq!(answer["assessment"]["gene_status"], want, "{gene}");
        }
    }
}

#[test]
fn review_slice_cannot_attest_to_y_and_callability_ignores_symbol_case() {
    let mut v = summary(&[], &[]);
    v["scope"] = json!({"autosomes":["chr20"],"chrx":false,"partial":true,"intervals":null});
    v["sections"]["coverage"] = json!({"state":"ok","data":{"mean_depth":35}});
    v["sections"]["callability"] =
        json!({"state":"ok","data":{"not_read":[{"gene":"C2orf78","share":0.0}]}});
    let g = genome("y-slice", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    for gene in ["PCDH11Y", "HSFY1"] {
        assert_eq!(
            structured(&s, "og_findings", json!({"gene":gene}))["assessment"]["gene_status"],
            "partial"
        );
    }
    v["scope"]["autosomes"] = json!(["chr2"]);
    let g = genome("mixed-symbol", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    assert_eq!(
        structured(&s, "og_findings", json!({"gene":"C2ORF78"}))["assessment"]["gene_status"],
        "not_read"
    );
}

#[test]
fn review_notice_distinguishes_the_unread_list_from_a_query() {
    assert!(NOT_COVERED.contains("the full list of genes that could not be read"));
}

#[test]
fn additional_score_measurements_stay_out_of_findings() {
    let mut before = summary(&["CFTR"], &[]);
    before["sections"]["prs"] = json!({"state":"ok","data":{"adjusted":true,"scores":[
        {"pgs_id":"PGS000334","condition":"Trait","percentile":"94","group":"EUR",
        "matched":"99","total":"100","score":"1.25"}
    ]}});
    let mut after = before.clone();
    let score = &mut after["sections"]["prs"]["data"]["scores"][0];
    score["percentile_norm2"] = json!(50);
    score["z_norm2"] = json!(0);
    score["weight_matched_pct"] = json!(40);
    let a = genome("score-a", &before, SHOWN);
    let b = genome("score-b", &after, SHOWN);
    let open = [Kind::Act, Kind::Sensitive];
    assert_eq!(answers(&server(&a, &open)), answers(&server(&b, &open)));
    assert!(NOT_COVERED.contains("PCA-adjusted percentiles and weight coverage"));
}

/// The list of steps not run gives a skipped step's reason from a fixed list,
/// in the summary, both reports and og_findings.
#[test]
fn a_skipped_steps_reason_is_one_of_a_few_fixed_sentences() {
    use og_summary::collect::{Group, Input, post};
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("og-mcp-privacy-skip-reasons-in");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("logs")).unwrap();
    std::fs::write(
        dir.join("logs/run_status.tsv"),
        "meta\tstarted_epoch\t1577836800\nstep\t08\tskipped (no BAM)\n\
         step\t16b\tskipped (data not installed: /srv/planted-folder/panel.bed)\n\
         step\t07\tskipped (no gVCF: Planted-Sample/vcf/Planted-Sample.g.vcf.gz)\n\
         step\t25\tskipped (waiting: Planted-Partner has no ClinVar hits)\n\
         step\t41\tskipped (Planted-Aunt is not in the family file)\n",
    )
    .unwrap();
    let collected = post::collect(&Input {
        sample: "S1".into(),
        sample_dir: dir.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: Group::All,
        tables: repo().join("bin").display().to_string(),
    })
    .unwrap();
    let text = pycompat::json::dumps(&collected, &pycompat::json::Dump::default()).unwrap();
    let rendered = og_render::model::Summary::parse(&text).unwrap();
    let g = genome("skip-reasons", &serde_json::from_str(&text).unwrap(), SHOWN);
    let shown = [
        text,
        og_render::text::report(&rendered).unwrap(),
        og_render::html::report(&rendered).unwrap(),
        call(&server(&g, &[]), "og_findings", json!({})).0,
    ];
    for x in &shown {
        for word in [
            "HLA typing (T1K) (skipped: no BAM)",
            "Coverage (mosdepth) (skipped: data not installed)",
            "(skipped: no gVCF)",
            "Polygenic risk scores (skipped: waiting for results from the family)",
            "Blood groups (predicted) (skipped)",
        ] {
            assert!(x.contains(word), "{word}: {x}");
        }
        assert!(!x.to_lowercase().contains("planted-"), "{x}");
    }
}

/// The note on a result of an earlier run and the note on what the ACMG card
/// could not read give a skipped step's reason from the same fixed list.
#[test]
fn a_skipped_step_beside_an_old_result_gives_its_reason_from_the_fixed_list() {
    use og_summary::collect::{Group, Input, post};
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("og-mcp-privacy-skip-notes-in");
    let _ = std::fs::remove_dir_all(&dir);
    let put = |rel: &str, text: &str, old: bool| {
        let path = dir.join(rel);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, text).unwrap();
        if old {
            let at = std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_546_300_800);
            let file = std::fs::File::options().write(true).open(&path).unwrap();
            file.set_modified(at).unwrap();
        }
    };
    put(
        "coverage/S1.mosdepth.summary.txt",
        "chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t1000000\t3000000\t3.00\t0\t90\n",
        true,
    );
    put(
        "couple/S1_couple_carrier.tsv",
        "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n\
         GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tnone shared\tS1\ta-only\tB\t.\tx\n",
        true,
    );
    put(
        "clinvar/S1_clinvar_hits.vcf",
        "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=20,DP=8\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr13\t32340300\t1\tC\tT\t.\tPASS\tGENEINFO=BRCA2:675;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD\t0/1:60:35:17,18\n",
        false,
    );
    put(
        "logs/run_status.tsv",
        "meta\tstarted_epoch\t1577836800\nstep\t06\tok\n\
         step\t16b\tskipped (data not installed: /srv/planted-folder/panel.bed)\n\
         step\t23\tskipped (needs VEP, data not installed: /srv/planted-folder/info.txt)\n\
         step\t39\tskipped (waiting: Planted-Partner has no ClinVar hits yet)\n",
        false,
    );
    let collected = post::collect(&Input {
        sample: "S1".into(),
        sample_dir: dir.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: Group::All,
        tables: repo().join("bin").display().to_string(),
    })
    .unwrap();
    let text = pycompat::json::dumps(&collected, &pycompat::json::Dump::default()).unwrap();
    let rendered = og_render::model::Summary::parse(&text).unwrap();
    let g = genome("skip-notes", &serde_json::from_str(&text).unwrap(), SHOWN);
    let reports = [
        text,
        og_render::text::report(&rendered).unwrap(),
        og_render::html::report(&rendered).unwrap(),
    ];
    for x in &reports {
        for word in [
            "step 16b was skipped (data not installed)",
            "step 23 (clinical filter) was skipped (needs VEP)",
            "step 39 was skipped (waiting for results from the family)",
        ] {
            assert!(x.contains(word), "{word}: {x}");
        }
    }
    let summary: Value = serde_json::from_str(&reports[0]).unwrap();
    let couple = &summary["sections"]["couple"];
    assert_eq!(couple["state"], "stale", "{couple}");
    let note = couple["note"].as_str().unwrap();
    assert!(note.contains("step 39 was skipped (waiting for"), "{note}");
    let answer = call(&server(&g, &[]), "og_findings", json!({})).0;
    for x in reports.iter().chain([&answer]) {
        assert!(!x.to_lowercase().contains("planted-"), "{x}");
    }
}
