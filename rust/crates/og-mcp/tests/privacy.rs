//! The privacy rules of `og mcp`, as pairs: two genome folders that differ
//! only in a result the server keeps closed must give the same bytes. Each
//! pair also has its control, the same pair with the result opened, which
//! must differ, so a pair that cannot tell the two apart fails.
//!
//! Every summary here is cut from the public synthetic fixture
//! `tests/parity/golden/summary-collect/all/all.json`; no real genome is
//! read. The gene lists are the checkout's `assets/`.
//!
//! The red control (Guard's rust job): built with `planted-count-closed`,
//! og_findings counts one closed result, and `a_closed_act_result_leaves_no_trace`
//! must fail.

use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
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
    summary_with(genes, cpsr, false)
}

/// [`summary`], with the clinical card (its secondary findings are results
/// to act on) when `clinical`.
fn summary_with(genes: &[&str], cpsr: &[&str], clinical: bool) -> Value {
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
    if clinical {
        kept.insert("clinical".into(), all["clinical"].clone());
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

/// A genome folder with folder `S1` holding `summary` and a run started
/// with `command`.
fn genome(name: &str, summary: &Value, command: &str) -> Genome {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-mcp-privacy-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let s1 = dir.join("genomes/S1");
    std::fs::create_dir_all(s1.join("logs")).unwrap();
    std::fs::write(s1.join("summary.json"), summary.to_string()).unwrap();
    std::fs::write(
        s1.join("logs/run_status.tsv"),
        format!(
            "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcommand\t{command}\nmeta\tswitches\t{}\nmeta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\n",
            og_recheck::rerun::SWITCHES.join(" ")
        ),
    )
    .unwrap();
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

#[test]
fn a_closed_act_result_leaves_no_trace() {
    // APC: a result to act on (CPSR), in a gene no other row names.
    let sensitive = [Kind::Sensitive];
    let a = genome("act-a", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    let b = genome("act-b", &summary(&["CFTR", "GJB2"], &["APC"]), SHOWN);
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
        ids(&v).iter().any(|i| i.starts_with("cpsr-apc")),
        "control: {v}"
    );
    // A ClinVar hit in the gene of a closed result to act on is closed
    // with it (rule 4): MUTYH, reported on the clinical card.
    let c = genome(
        "act-c",
        &summary_with(&["CFTR", "GJB2", "MUTYH"], &[], true),
        SHOWN,
    );
    let v = structured(
        &server(&c, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"limit": 50}),
    );
    assert!(
        ids(&v).iter().any(|i| i.starts_with("sf-mutyh")),
        "control: {}",
        ids(&v).join(" ")
    );
    assert_eq!(
        answers(&server(&a, &sensitive)),
        answers(&server(&c, &sensitive))
    );
    // The shown rows still come back.
    let v = structured(&server(&b, &sensitive), "og_findings", json!({}));
    assert_eq!(v["total"], 2, "{v}");
    assert_eq!(v["closed"], json!(["act"]));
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
        let all = structured(&s, "og_findings", json!({"limit": 50}));
        let shown: BTreeSet<String> = ids(&all).into_iter().collect();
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
                assert!(p["assessment"].get("not_assessed").is_none());
            }
            paged.extend(ids(&p));
            match p.get("next_offset").and_then(Value::as_u64) {
                Some(n) => offset = n,
                None => break,
            }
        }
        assert_eq!(paged, ids(&all));
        for item in all["items"].as_array().unwrap() {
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
        // beside a shown clinical or carrier row of its gene.
        assert!(shown.iter().all(|i| !i.starts_with("card-")));
        if open.contains(&Kind::Sensitive) {
            assert!(shown.contains("sf-mutyh-chr1-45331556-c-t"));
            assert!(!shown.contains("clinvar-mutyh-chr1-45331556-c-t"));
            assert!(shown.contains("carrier-cftr-chr7-117559590-atct-a"));
            assert!(!shown.contains("clinvar-cftr-chr7-117559590-atct-a"));
        } else {
            for hidden in ["BRCA1", "MUTYH", "MSH2"] {
                let text = all.to_string();
                assert!(!text.contains(hidden), "{hidden} is in the answer");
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
    std::fs::remove_dir_all(&fam).unwrap();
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
