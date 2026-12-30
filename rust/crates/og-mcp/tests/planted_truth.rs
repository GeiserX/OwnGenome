//! Planted truths, end to end. Each locus has three twins that differ in one
//! step's input: a true hit, a near miss (a weak, filtered, uncertain or
//! uncovered one) and a twin whose input is unreadable, missing or out of
//! scope. Each twin's step files go through `og summary collect`, the
//! reports, the live results and their search index, `og facts` and
//! `og_findings`, and each layer must tell the three apart. All rows are
//! invented.

use og_facts::build::{Genome, build as facts, state};
use og_facts::panels::Panels;
use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// A scratch genome folder with sample `S`, removed when dropped.
struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("planted-{tag}"));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("genomes/S")).unwrap();
        std::fs::create_dir_all(d.join("state")).unwrap();
        Dir(d)
    }

    fn sample(&self) -> PathBuf {
        self.0.join("genomes/S")
    }

    /// Writes one step file, compressed when its name ends in `.gz`. An
    /// empty text takes the file away.
    fn put(&self, name: &str, text: &str) {
        let p = self.sample().join(name);
        if text.is_empty() {
            let _ = std::fs::remove_file(p);
            return;
        }
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        let bytes = if name.ends_with(".gz") {
            let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            gz.write_all(text.as_bytes()).unwrap();
            let mut bytes = gz.finish().unwrap();
            // A file cut short, as a run that stopped leaves it.
            if text == BAD {
                bytes.truncate(bytes.len() / 2);
            }
            bytes
        } else {
            text.as_bytes().to_vec()
        };
        std::fs::write(p, bytes).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const CLINVAR: &str = "clinvar/S_clinvar_hits.vcf";
const CLINICAL: &str = "clinical/S_clinical.vcf.gz";
const EXONS: &str = "mosdepth/S_callability_exons.bed.gz";
const GENES: &str = "mosdepth/S_callability.bed.gz";
const CHIP: &str = "chip/S_chip.tsv";
const CHIP_DEPTH: &str = "chip/S_chip_depth.tsv";
const CPIC: &str = "cpic/S_phenotypes.tsv";
const SV: &str = "annotsv/S_sv_class4_5_checked.tsv";
const SV_STATUS: &str = "annotsv/S_annotsv_status.tsv";
const SMN: &str = "paralogs/S_smn_copy_number.tsv";
const BLOOD: &str = "bloodtype/S_bloodtype.tsv";

/// Step 6's hits with one P/LP row, or none.
fn clinvar(rows: &[(&str, u64, &str, &str)]) -> String {
    let mut out = format!("##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=20,DP=8\n{COLUMNS}");
    for (chrom, pos, gene, call) in rows {
        out += &format!(
            "{chrom}\t{pos}\t.\tC\tT\t.\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;\
             CLNREVSTAT=reviewed_by_expert_panel\tGT:GQ:DP:AD\t{call}\n"
        );
    }
    out
}

/// Step 23's VCF with one CSQ entry list, or none.
fn clinical(row: Option<(&str, u64, &str, &str)>) -> String {
    let mut out = format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence \
         annotations from Ensembl VEP. Format: Consequence|IMPACT|SYMBOL|Feature|MANE_SELECT|\
         MANE_PLUS_CLINICAL|MAX_AF\">\n{COLUMNS}"
    );
    if let Some((chrom, pos, csq, call)) = row {
        out += &format!("{chrom}\t{pos}\t.\tC\tT\t50\tPASS\tCSQ={csq}\tGT:GQ:DP:AD\t{call}\n");
    }
    out
}

fn asset_rows(name: &str) -> Vec<Vec<String>> {
    std::fs::read_to_string(repo().join("assets").join(name))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

/// Step 16b's table over the rows of `asset`: every region at full 10x but
/// `gap`, which has no read.
fn callable(asset: &str, name: usize, chrom: usize, gap: &str) -> String {
    let mut out = "#chrom\tstart\tend\tregion\t10X\n".to_owned();
    for r in asset_rows(asset) {
        let (Ok(start), Ok(end)) = (r[chrom + 1].parse::<i64>(), r[chrom + 2].parse::<i64>())
        else {
            continue;
        };
        let bases = if r[name] == gap { 0 } else { end - start };
        out += &format!("{}\t{start}\t{end}\t{}\t{bases}\n", r[chrom], r[name]);
    }
    out
}

static GENE_TABLE: LazyLock<String> =
    LazyLock::new(|| callable("callability_genes.tsv", 0, 2, "none"));
static EXON_TABLE: LazyLock<String> =
    LazyLock::new(|| callable("callability_exons.tsv", 0, 3, "none"));

/// One twin's files: the ones of a whole genome with nothing to report, then
/// the planted ones over them.
fn folder(tag: &str, planted: &[(&str, String)]) -> Dir {
    let d = Dir::new(tag);
    let mut calls = format!("##fileformat=VCFv4.2\n{COLUMNS}");
    for c in (1..=22).map(|n| n.to_string()).chain(["X".to_owned()]) {
        calls += &format!("chr{c}\t1000000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n");
    }
    d.put("vcf/S.vcf.gz", &calls);
    d.put(CLINVAR, &clinvar(&[]));
    d.put(CLINICAL, &clinical(None));
    d.put(GENES, &GENE_TABLE);
    d.put(EXONS, &EXON_TABLE);
    d.put(
        "mosdepth/S.mosdepth.summary.txt",
        "chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t1000\t35000\t35.00\t0\t90\ntotal\t1000\t35000\t35.00\t0\t90\n",
    );
    d.put(
        "logs/run_status.tsv",
        "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcpsr_secondary_findings\ttrue\n",
    );
    for (name, text) in planted {
        if *name == CPIC {
            let report = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
            let rec = "Synthetic CPIC recommendations.\n";
            let proof = og_summary::pgx_holds::format_cpic_proof(
                report.as_bytes(),
                text.as_bytes(),
                rec.as_bytes(),
                None,
                false,
            );
            d.put("pharmcat/S.report.json", report);
            d.put(name, text);
            d.put("cpic/S_cpic_recommendations.txt", rec);
            d.put("cpic/S_cpic.proof", &proof);
        } else {
            d.put(name, text);
        }
    }
    d
}

/// A made-up genome that holds the reference base of every planted SNV.
struct Reference;

impl Genome for Reference {
    fn get(&mut self, _: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok(vec![b'C'; (end - beg) as usize])
    }
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(o) => o.get(*k),
        _ => None,
    })
}

fn text(v: &Value) -> String {
    dumps(v, &Dump::default()).unwrap()
}

/// What each layer says of one gene in one twin.
struct Said {
    summary: Value,
    report: String,
    html: String,
    /// The titles and texts of the live findings of the gene.
    live: Vec<String>,
    /// The search box's answer for the gene.
    search: Vec<String>,
    /// The gene's state in the OwnHealth file, when it lists the gene.
    facts: Option<String>,
    /// The findings og_findings gives for the gene.
    findings: Vec<String>,
    status: String,
    /// The coding exon og_findings names for a gene that was not read.
    unread_exon: serde_json::Value,
    why: Vec<String>,
}

/// `og summary collect` over the folder, saved with a fixed time.
fn collect(d: &Dir) -> Value {
    let mut summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.sample().to_str().unwrap().into(),
        declared_sex: None,
        assets: repo().join("assets").to_str().unwrap().into(),
        group: Group::All,
        tables: repo().join("bin").to_str().unwrap().into(),
    })
    .unwrap();
    if let Value::Object(top) = &mut summary {
        let time = Value::Str("2020-01-02 00:00 UTC".into());
        assert!(top.insert("generated_utc".into(), time).is_some());
    }
    std::fs::write(d.sample().join("summary.json"), text(&summary)).unwrap();
    summary
}

fn index(d: &Dir, summary: &Value) -> Value {
    og_render::index::build(
        summary,
        d.sample().to_str(),
        &og_live::results::closable_of(summary),
        &mut std::io::sink(),
    )
    .unwrap()
}

/// The server, with every kind of result open.
fn server(d: &Dir) -> Server {
    let settings = Settings {
        genome_dir: std::fs::canonicalize(d.0.join("genomes")).unwrap(),
        state_dir: std::fs::canonicalize(d.0.join("state")).unwrap(),
        assets: Some(repo().join("assets")),
        share: Share::Findings,
        samples: BTreeMap::from([("me".into(), "S".into())]),
        open: BTreeMap::from([("me".into(), BTreeSet::from([Kind::Act, Kind::Sensitive]))]),
    };
    Server::new(og_mcp::env(settings, "").map_err(|e| e.0).unwrap())
}

fn run(tag: &str, gene: &str, planted: &[(&str, String)]) -> Said {
    let d = folder(tag, planted);
    let assets = repo().join("assets");
    let summary = collect(&d);
    let saved = d.sample().join("summary.json");

    let (text_out, html_out) = (d.0.join("report.txt"), d.0.join("report.html"));
    let args = [
        "--summary",
        saved.to_str().unwrap(),
        "--sample-dir",
        d.sample().to_str().unwrap(),
        "-o",
        text_out.to_str().unwrap(),
        "-o",
        html_out.to_str().unwrap(),
    ]
    .map(str::to_owned);
    let mut err = Vec::new();
    let rc = og_render::render::cli(&args, &mut std::io::sink(), &mut err);
    assert_eq!(rc, 0, "{tag}: {}", String::from_utf8_lossy(&err));
    let (report, html) = (
        std::fs::read_to_string(text_out).unwrap(),
        std::fs::read_to_string(html_out).unwrap(),
    );

    let live = og_live::results::findings(&summary)
        .unwrap()
        .into_iter()
        .filter(|f| f.genes.iter().any(|g| g == gene) || f.gene.as_deref() == Some(gene))
        .map(|f| format!("{}: {} | {}", f.level, f.title, f.text))
        .collect();
    let search = og_render::index::query(&index(&d, &summary), gene).why;

    let built = facts(
        "S",
        &d.sample(),
        &Panels::load(&assets).unwrap(),
        &mut Reference,
    )
    .unwrap();
    let facts = match get(&built.doc, &["coverage"]) {
        Some(Value::Array(rows)) => rows
            .iter()
            .find(|r| get(r, &["id"]) == Some(&Value::Str(gene.into())))
            .and_then(|r| get(r, &["state"]))
            .map(|s| text(s).trim_matches('"').to_owned()),
        _ => None,
    };

    let args = serde_json::json!({"gene": gene, "limit": 50});
    let (answer, _, _) = server(&d)
        .call("og_findings", args.as_object().cloned())
        .unwrap();
    let answer = answer.structured_content.unwrap();
    let strings = |v: &serde_json::Value| -> Vec<String> {
        v.as_array()
            .into_iter()
            .flatten()
            .map(|x| x.as_str().unwrap().to_owned())
            .collect()
    };
    Said {
        summary,
        report,
        html,
        live,
        search,
        facts,
        findings: answer["items"]
            .as_array()
            .unwrap()
            .iter()
            .map(|i| {
                let part = |key: &str| i[key].as_str().unwrap().to_owned();
                format!("{}: {} | {}", part("level"), part("title"), part("text"))
            })
            .collect(),
        status: answer["assessment"]["gene_status"]
            .as_str()
            .unwrap()
            .to_owned(),
        unread_exon: answer["assessment"]["unread_exon"].clone(),
        why: strings(&answer["assessment"]["why"]),
    }
}

/// What every layer must say of one twin.
struct Want<'a> {
    /// The section that holds the call, and a text of its state and data.
    saved: (&'a str, &'a str),
    /// A text of the report, and one of the HTML report.
    report: &'a str,
    html: &'a str,
    /// The start of each live finding of the gene (`level: title`).
    live: &'a [&'a str],
    facts: Option<&'a str>,
    status: &'a str,
    /// The first sentences of the answer, whole.
    why: &'a [&'a str],
}

const NONE: &str = "No step of this run reports a finding for it.";
const HELD: &str = "No step of this run reports a confirmed finding for it.";
const LIMITS: &str = "This is not a negative clinical test. The reports do not list variants of \
    uncertain significance, likely benign variants or benign variants.";
const UNMEASURED: &str = "Not shown to be read: step 16b has no complete result for this gene. Only \
    the mean depth of the whole genome (35.0) is known, and it does not show a gap in one gene.";
const WHOLE_GENE: &str = "Its reads were there: step 16b measured the gene, and at least 90.0% of \
    the bases it counts have 10 or more reads of mapping quality 20 or more. The mean depth of the \
    genome is 35.0.";

fn exons(n: usize) -> String {
    format!(
        "Its reads were there: step 16b measured its {n} coding exon(s), and each has 10 or more \
         reads of mapping quality 20 or more on at least 90.0% of its bases. The mean depth of the \
         genome is 35.0."
    )
}

fn check(tag: &str, gene: &str, planted: &[(&str, String)], want: &Want) {
    check_own(tag, gene, planted, want, None);
}

/// [`check`] for an answer whose second sentence quotes a step's own text.
/// `own` is that sentence as the owner reads it. The server, whose answers
/// leave the computer, gives the one of `want` in its place.
fn check_own(
    tag: &str,
    gene: &str,
    planted: &[(&str, String)],
    want: &Want,
    own_text: Option<&str>,
) {
    let said = run(tag, gene, planted);
    let (key, held) = want.saved;
    let data = get(&said.summary, &["sections", key, "data"]).map_or_else(String::new, text);
    let saved = format!("{} {data}", state(&said.summary, key).word());
    assert!(
        saved.contains(held),
        "{tag}: {key} holds no {held}: {saved}"
    );
    let lines: Vec<&str> = said.report.lines().filter(|l| l.contains(gene)).collect();
    assert!(
        said.report.contains(want.report),
        "{tag}: report: {lines:#?}"
    );
    let near: Vec<&str> = said
        .html
        .split(gene)
        .skip(1)
        .map(|t| t.get(..200).unwrap_or(t))
        .collect();
    assert!(said.html.contains(want.html), "{tag}: html: {near:#?}");

    let starts: Vec<&str> = said
        .live
        .iter()
        .map(|f| f.split(" | ").next().unwrap())
        .collect();
    assert_eq!(starts, want.live, "{tag}: live");
    // The MCP server gives the findings of the live results, word for word.
    let one_line = |f: &String| f.split_whitespace().collect::<Vec<_>>().join(" ");
    for finding in &said.findings {
        // The server cuts a long text and marks the cut.
        let start = finding.trim_end_matches('…');
        assert!(
            said.live.iter().any(|f| one_line(f).starts_with(start)),
            "{tag}: mcp: {finding}"
        );
    }
    assert!(
        !said.findings.is_empty() || said.live.is_empty(),
        "{tag}: mcp gives no finding"
    );
    assert_eq!(said.facts.as_deref(), want.facts, "{tag}: facts");
    assert_eq!(said.status, want.status, "{tag}: gene_status");

    // The exon the answer names is the one og_findings gives as a field.
    let exon = said.unread_exon["exon"].as_str();
    assert_eq!(
        exon.is_some(),
        want.status == "not_read",
        "{tag}: unread_exon"
    );
    if let Some(exon) = exon {
        assert!(
            said.why[1].contains(&format!("exon {exon} is ")),
            "{tag}: {exon}"
        );
    }

    let first: Vec<&str> = said
        .why
        .iter()
        .take(want.why.len())
        .map(String::as_str)
        .collect();
    assert_eq!(first, want.why, "{tag}: why {:#?}", said.why);
    assert_eq!(said.why.last().map(String::as_str), Some(LIMITS), "{tag}");
    // Between them there are only the steps with no result.
    for line in &said.why[want.why.len()..said.why.len() - 1] {
        assert!(
            line.starts_with("Steps with no result of this run: "),
            "{tag}: {line}"
        );
    }
    assert!(
        said.why.iter().all(|l| !l.ends_with('…')),
        "{tag}: a cut line"
    );
    // No answer denies a finding that a card shows.
    assert!(
        said.live.is_empty() || said.why[0] != NONE,
        "{tag}: {:#?}",
        said.live
    );
    // The search box gives the same sentences. It can name the owner's own
    // regions and files, and it says nothing more of a gene with a finding
    // and nothing held back.
    if want.why[0].starts_with("The reports have") && said.search.is_empty() {
        return;
    }
    let own = |line: &&String| {
        !line.starts_with("Steps with no result") && !line.contains("This run called only")
    };
    let mut why = said.why.clone();
    if let Some(text) = own_text {
        assert_ne!(why[1], text, "{tag}: the step's own text left the computer");
        text.clone_into(&mut why[1]);
    }
    assert_eq!(
        said.search.iter().filter(own).collect::<Vec<_>>(),
        why.iter().filter(own).collect::<Vec<_>>(),
        "{tag}: search"
    );
}

const G60: &str = "0/1:60:35:17,18";
const G12: &str = "0/1:12:35:30,5";
const BAD: &str = "not a table\n";

fn hit(chrom: &str, pos: u64, gene: &str, call: &str) -> (&'static str, String) {
    (CLINVAR, clinvar(&[(chrom, pos, gene, call)]))
}

#[test]
fn brca2_snv_of_clinvar() {
    let read = exons(26);
    check(
        "brca2-true",
        "BRCA2",
        &[hit("chr13", 32_340_300, "BRCA2", G60)],
        &Want {
            saved: ("clinvar", "\"gene\": \"BRCA2\""),
            report: "BRCA2    chr13:32340300 C>T  het  ClinVar Pathogenic",
            html: "BRCA2",
            live: &[
                "act: Secondary finding in BRCA2",
                "review: Pathogenic change in BRCA2",
                "review: Fanconi anemia; and 1 other: one changed copy",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06); ACMG secondary findings (step 06); Clinical variant filter (step 23).",
                &read,
            ],
        },
    );
    check(
        "brca2-near",
        "BRCA2",
        &[hit("chr13", 32_340_300, "BRCA2", G12)],
        &Want {
            saved: ("clinvar", "\"low_confidence\": true"),
            report: "BRCA2",
            html: "BRCA2",
            live: &[
                "review: Variant to review in BRCA2",
                "review: Low-confidence ClinVar match in BRCA2",
                "review: BRCA2: result unclear; confirm with clinical testing",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: chr13:32340300 C>T, low-confidence call with genotype quality 12 and read depth 35. Source: ClinVar screen (step 06).",
                &read,
            ],
        },
    );
    check(
        "brca2-missing",
        "BRCA2",
        &[(CLINVAR, BAD.into())],
        &Want {
            saved: ("clinvar", "unreadable"),
            report: "[could not be read: S_clinvar_hits.vcf: missing or invalid ##fileformat]",
            html: "could not be read",
            live: &[],
            facts: Some("not_assessed"),
            status: "unreadable",
            why: &[
                NONE,
                "Not assessed: the result of ClinVar screen (step 06) cannot be read.",
            ],
        },
    );
}

#[test]
fn ldlr_snv_at_a_low_depth() {
    let read = exons(18);
    check(
        "ldlr-true",
        "LDLR",
        &[hit("chr19", 11_105_500, "LDLR", G60)],
        &Want {
            saved: ("clinvar", "\"gene\": \"LDLR\""),
            report: "LDLR",
            html: "LDLR",
            live: &[
                "act: Secondary finding in LDLR",
                "review: Pathogenic change in LDLR",
                "review: Homozygous familial hypercholesterolemia: one changed copy",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06); ACMG secondary findings (step 06); Clinical variant filter (step 23).",
                &read,
            ],
        },
    );
    check(
        "ldlr-near",
        "LDLR",
        &[hit("chr19", 11_105_500, "LDLR", "0/1:60:5:2,3")],
        &Want {
            saved: ("clinvar", "\"low_confidence\": true"),
            report: "LDLR",
            html: "LDLR",
            live: &[
                "review: Variant to review in LDLR",
                "review: Low-confidence ClinVar match in LDLR",
                "review: LDLR: result unclear; confirm with clinical testing",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: chr19:11105500 C>T, low-confidence call with genotype quality 60 and read depth 5. Source: ClinVar screen (step 06).",
                &read,
            ],
        },
    );
    check(
        "ldlr-missing",
        "LDLR",
        &[(CLINVAR, String::new())],
        &Want {
            saved: ("clinvar", "missing"),
            report: "- ClinVar screen\n",
            html: "ClinVar screen",
            live: &[],
            facts: Some("not_assessed"),
            status: "not_assessed",
            why: &[NONE, "Not assessed: ClinVar screen (step 06) did not run."],
        },
    );
}

#[test]
fn cftr_carrier() {
    let read = exons(27);
    check(
        "cftr-true",
        "CFTR",
        &[hit("chr7", 117_559_600, "CFTR", G60)],
        &Want {
            saved: ("carrier", "\"gene\": \"CFTR\""),
            report: "CFTR",
            html: "CFTR",
            live: &[
                "review: Pathogenic change in CFTR",
                "carrier: Cystic fibrosis (one changed copy)",
            ],
            facts: Some("not_assessed"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06); Carrier list (step 06).",
                &read,
            ],
        },
    );
    check(
        "cftr-near",
        "CFTR",
        &[hit("chr7", 117_559_600, "CFTR", "1/.:60:35:17,18")],
        &Want {
            saved: ("carrier", "\"uncertain\": [{"),
            report: "CFTR",
            html: "CFTR",
            live: &[
                "review: Pathogenic change in CFTR",
                "review: CFTR: result unclear; confirm with clinical testing",
            ],
            facts: Some("not_assessed"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06).",
                "Held back, not a confirmed finding: chr7:117559600 C>T, result unclear; confirm with clinical testing. Source: Carrier list (step 06).",
                &read,
            ],
        },
    );
    check(
        "cftr-missing",
        "CFTR",
        &[("run_manifest.tsv", "run\tintervals\tchr1 chr17\n".into())],
        &Want {
            saved: ("clinvar", "ok"),
            report: "chr1 chr17",
            html: "chr1 chr17",
            live: &[],
            facts: Some("not_assessed"),
            status: "outside_scope",
            why: &[
                NONE,
                "Not read: it is outside what this run called. This run called only the regions it was given.",
            ],
        },
    );
}

#[test]
fn mutyh_zygosity() {
    let read = exons(15);
    let site = |call| hit("chr1", 45_331_556, "MUTYH", call);
    check(
        "mutyh-true",
        "MUTYH",
        &[site("1/1:60:35:0,35")],
        &Want {
            saved: ("clinvar", "\"gene\": \"MUTYH\""),
            report: "MUTYH",
            html: "MUTYH",
            live: &[
                "review: MUTYH: result unclear; confirm with clinical testing",
                "review: Pathogenic change in MUTYH",
                "review: MUTYH: result unclear; confirm with clinical testing",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06).",
                "Held back, not a confirmed finding: chr1:45331556 C>T, result unclear; confirm with clinical testing. Source: ACMG secondary findings (step 06).",
                &read,
            ],
        },
    );
    check_own(
        "mutyh-near",
        "MUTYH",
        &[site(G60)],
        &Want {
            saved: ("acmg_sf", "MUTYH is reported for P and LP (2 variants)"),
            report: "MUTYH chr1:45331556 C>T het (ClinVar): not reported, MUTYH is reported for P and LP (2 variants)",
            html: "MUTYH is reported for P and LP (2 variants)",
            live: &[
                "review: Pathogenic change in MUTYH",
                "review: MUTYH-related polyposis: one changed copy",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06).",
                "Held back, not a confirmed finding: chr1:45331556 C>T, the reporting rule of its gene is not met. Source: ACMG secondary findings (step 06).",
                &read,
            ],
        },
        Some(
            "Held back, not a confirmed finding: chr1:45331556 C>T, MUTYH is reported for P and LP (2 variants). Source: ACMG secondary findings (step 06).",
        ),
    );
    check(
        "mutyh-missing",
        "MUTYH",
        &[(GENES, String::new()), (EXONS, String::new())],
        &Want {
            saved: ("callability", "missing"),
            report: "- Gene callability (mosdepth)\n",
            html: "Gene callability (mosdepth)",
            live: &[],
            facts: Some("not_assessed"),
            status: "not_assessed",
            why: &[
                NONE,
                "Not assessed: gene callability (step 16b) did not run, so whether this gene was read is not known.",
            ],
        },
    );
}

#[test]
fn tp53_exon_with_no_reads() {
    check(
        "tp53-true",
        "TP53",
        &[hit("chr17", 7_675_100, "TP53", G60)],
        &Want {
            saved: ("acmg_sf", "\"gene\": \"TP53\""),
            report: "TP53     chr17:7675100 C>T  het  ClinVar Pathogenic",
            html: "TP53",
            live: &[
                "act: Secondary finding in TP53",
                "review: Pathogenic change in TP53",
            ],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ClinVar screen (step 06); ACMG secondary findings (step 06); Clinical variant filter (step 23).",
                &exons(10),
            ],
        },
    );
    check(
        "tp53-near",
        "TP53",
        &[(EXONS, callable("callability_exons.tsv", 0, 3, "TP53:exon5"))],
        &Want {
            saved: ("callability", "TP53:exon5"),
            report: "TP53 (100.0%; exon TP53:exon5 not read, 0.0%)",
            html: "TP53:exon5",
            live: &[],
            facts: Some("partial"),
            status: "not_read",
            why: &[
                NONE,
                "Not read well enough to call: exon TP53:exon5 is 0.0% callable (bases with 10 or more reads of mapping quality 20 or more); a call needs 90.0%.",
            ],
        },
    );
    check(
        "tp53-missing",
        "TP53",
        &[(GENES, BAD.into())],
        &Want {
            saved: ("callability", "unreadable"),
            report: "- Gene callability (mosdepth) (unreadable)",
            html: "Gene callability (mosdepth)",
            live: &[],
            facts: Some("not_assessed"),
            status: "unreadable",
            why: &[
                NONE,
                "Not assessed: the result of Gene callability (mosdepth) (step 16b) cannot be read.",
            ],
        },
    );
}

#[test]
fn scn5a_on_the_mane_plus_clinical_transcript() {
    let read = exons(27);
    // The MANE Select transcript has an intron there, the other one a stop.
    let stop = |call| {
        let csq = "intron_variant|MODIFIER|SCN5A|ENST1|NM_1||0.0001,stop_gained|HIGH|SCN5A|ENST2||NM_2|0.0001";
        (CLINICAL, clinical(Some(("chr3", 38_600_000, csq, call))))
    };
    check(
        "scn5a-true",
        "SCN5A",
        &[stop(G60)],
        &Want {
            saved: ("acmg_sf", "MANE_PLUS_CLINICAL"),
            report: "stop_gained; ACMG lists SCN5A for long QT syndrome type 3, Brugada syndrome; ENST2 (MANE_PLUS_CLINICAL)\n",
            html: "MANE_PLUS_CLINICAL",
            live: &["review: Variant to review in SCN5A"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: ACMG secondary findings (step 06); Clinical variant filter (step 23).",
                &read,
            ],
        },
    );
    check_own(
        "scn5a-near",
        "SCN5A",
        &[stop(G12)],
        &Want {
            saved: ("acmg_sf", "\"weak_call\": true"),
            report: "ENST2 (MANE_PLUS_CLINICAL); weak call (GQ 12 < 30; alt reads 0.14 of the depth on a heterozygote): check the reads",
            html: "weak call",
            live: &["review: Variant to review in SCN5A"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: chr3:38600000 C>T, weak call. Source: ACMG secondary findings (step 06).",
                &read,
            ],
        },
        Some(
            "Held back, not a confirmed finding: chr3:38600000 C>T, GQ 12 < 30; alt reads 0.14 of the depth on a heterozygote. Source: ACMG secondary findings (step 06).",
        ),
    );
    check(
        "scn5a-missing",
        "SCN5A",
        &[(CLINICAL, BAD.into())],
        &Want {
            saved: ("clinical", "unreadable"),
            report: "- Clinical variant filter (unreadable)",
            html: "Clinical variant filter",
            live: &[],
            facts: Some("partial"),
            status: "assessed",
            why: &[NONE, &read],
        },
    );
}

#[test]
fn dnmt3a_clone_in_blood() {
    let calls = |row: &str| {
        (
            CHIP,
            format!(
                "gene\tchrom\tpos\tref\talt\tprotein_change\tvaf\talt_reads\tdepth\tfilter\tstatus\tnote\n{row}"
            ),
        )
    };
    let depth = |row: &str| {
        (
            CHIP_DEPTH,
            format!("gene\tmean_depth\tdetection_limit_vaf\tstatus\nDNMT3A\t{row}\n"),
        )
    };
    let r882h = "DNMT3A\tchr2\t25234373\tC\tT\tR882H";
    check(
        "dnmt3a-true",
        "DNMT3A",
        &[
            calls(&format!("{r882h}\t0.050\t5\t100\tPASS\tchip\t.\n")),
            depth("100\t0.03\tcovered"),
        ],
        &Want {
            saved: ("chip", "\"protein_change\": \"R882H\""),
            report: "DNMT3A R882H: VAF 0.050 (5 of 100 reads)",
            html: "R882H",
            live: &["review: Possible CHIP finding in DNMT3A"],
            facts: None,
            status: "not_measured",
            why: &[
                "The reports have a result for it: Clonal haematopoiesis (CHIP) (step 49).",
                UNMEASURED,
            ],
        },
    );
    check(
        "dnmt3a-near",
        "DNMT3A",
        &[
            calls(&format!(
                "{r882h}\t0.010\t1\t100\tPASS\tfiltered\ttoo few reads\n"
            )),
            depth("100\t0.03\tcovered"),
        ],
        &Want {
            saved: ("chip", "\"calls\": []"),
            report: "DNMT3A",
            html: "DNMT3A",
            live: &[],
            facts: None,
            status: "not_measured",
            why: &[
                NONE,
                "The screen for blood-cell variants read it at a mean depth of 100, which can show a variant in a share of 0.03 of the reads or more. Over all genes of that screen, 1 candidate(s) did not pass its rules. Source: Clonal haematopoiesis (CHIP) (step 49).",
                UNMEASURED,
            ],
        },
    );
    check(
        "dnmt3a-missing",
        "DNMT3A",
        &[calls(""), depth("4\t.\tlow depth")],
        &Want {
            saved: ("chip", "low depth"),
            report: "Too shallow or not on the reference: DNMT3A.",
            html: "Too shallow or not on the reference: DNMT3A.",
            live: &[],
            facts: None,
            status: "not_measured",
            why: &[
                HELD,
                "Held back, not a confirmed finding: the screen for blood-cell variants could not read it (low depth, mean depth 4). Source: Clonal haematopoiesis (CHIP) (step 49).",
                UNMEASURED,
            ],
        },
    );
}

fn medicine(gene: &str, row: &str) -> (&'static str, String) {
    (
        CPIC,
        format!("Gene\tDiplotype\tPhenotype\tStatus\n{gene}\t{row}\n"),
    )
}

#[test]
fn cyp2c19_with_positions_not_read() {
    let read = exons(9);
    check(
        "cyp2c19-true",
        "CYP2C19",
        &[medicine("CYP2C19", "*2/*2\tPoor Metabolizer\tnon-normal")],
        &Want {
            saved: ("cpic", "\"diplotype\": \"*2/*2\""),
            report: "CYP2C19    *2/*2                        Poor Metabolizer",
            html: "Poor Metabolizer",
            live: &["medicine: CYP2C19: Poor Metabolizer"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: CPIC drug-gene recommendations (step 27).",
                &read,
            ],
        },
    );
    let partial = "*1/*2 [incomplete: positions not read: rs12248560]";
    check_own(
        "cyp2c19-near",
        "CYP2C19",
        &[medicine(
            "CYP2C19",
            &format!("{partial}\tIntermediate Metabolizer\tincomplete"),
        )],
        &Want {
            saved: ("cpic", "\"status\": \"incomplete\""),
            report: partial,
            html: partial,
            live: &["review: CYP2C19: positions not read"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its medicine genotype is incomplete. Source: CPIC drug-gene recommendations (step 27).",
                &read,
            ],
        },
        Some(
            "Held back, not a confirmed finding: its medicine genotype is incomplete (*1/*2 [incomplete: positions not read: rs12248560]). Source: CPIC drug-gene recommendations (step 27).",
        ),
    );
    check(
        "cyp2c19-missing",
        "CYP2C19",
        &[medicine("CYP2C19", ".\t.\tnot called")],
        &Want {
            saved: ("cpic", "\"status\": \"not called\""),
            report: "CPIC",
            html: "CPIC",
            live: &[],
            facts: Some("not_assessed"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its medicine genotype is not called. Source: CPIC drug-gene recommendations (step 27).",
                &read,
            ],
        },
    );
}

#[test]
fn dpyd_with_two_possible_results() {
    let read = exons(23);
    check(
        "dpyd-true",
        "DPYD",
        &[medicine(
            "DPYD",
            "Reference/c.1905+1G>A (*2A)\tIntermediate Metabolizer\tnon-normal",
        )],
        &Want {
            saved: ("cpic", "c.1905+1G>A"),
            report: "DPYD       Reference/c.1905+1G>A (*2A)  Intermediate Metabolizer",
            html: "c.1905+1G&gt;A",
            live: &["medicine: DPYD: Intermediate Metabolizer"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: CPIC drug-gene recommendations (step 27).",
                &read,
            ],
        },
    );
    let two = "Reference/Reference or Reference/c.2846A>T";
    check_own(
        "dpyd-near",
        "DPYD",
        &[medicine("DPYD", &format!("{two}\t.\tambiguous"))],
        &Want {
            saved: ("cpic", "\"status\": \"ambiguous\""),
            report: two,
            html: "Reference/c.2846A&gt;T",
            live: &["medicine: DPYD: more than one possible result"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its medicine genotype is ambiguous. Source: CPIC drug-gene recommendations (step 27).",
                &read,
            ],
        },
        Some(
            "Held back, not a confirmed finding: its medicine genotype is ambiguous (Reference/Reference or Reference/c.2846A>T). Source: CPIC drug-gene recommendations (step 27).",
        ),
    );
    check(
        "dpyd-missing",
        "DPYD",
        &[],
        &Want {
            saved: ("cpic", "missing"),
            report: "- CPIC drug-gene recommendations\n",
            html: "CPIC drug-gene recommendations",
            live: &[],
            facts: Some("not_assessed"),
            status: "assessed",
            why: &[NONE, &read],
        },
    );
}

#[test]
fn htt_repeat() {
    let calls = |gt: &str, count: &str, status: &str| {
        let (support, reads, range) = if count == "." {
            (".", ".:.:.", ".".to_owned())
        } else {
            let range: Vec<String> = count.split('/').map(|n| format!("{n}-{n}")).collect();
            ("SPANNING/SPANNING", "12/12:0/0:0/0", range.join("/"))
        };
        let vcf = format!(
            "##fileformat=VCFv4.2\n{COLUMNS}chr4\t3074877\t.\tC\t<STR40>\t.\tPASS\tEND=3074940;\
             REPID=HTT;VARID=HTT;STR_STATUS={status};STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\t\
             GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC\t{gt}:{support}:{count}:{range}:{reads}:30.0\n"
        );
        [
            ("expansion_hunter/S_eh.vcf", vcf.clone()),
            ("expansion_hunter/S_eh_stranger.vcf", vcf),
        ]
    };
    check(
        "htt-true",
        "HTT",
        &calls("0/1", "19/45", "full_mutation"),
        &Want {
            saved: ("expansions", "\"repeat_count\": \"19/45\""),
            report: "  19/45  full_mutation",
            html: "19/45",
            live: &["act: HTT repeat in the full-mutation range"],
            facts: Some("partial"),
            status: "not_measured",
            why: &[
                "The reports have a result for it: Repeat expansions (ExpansionHunter) (step 09).",
                UNMEASURED,
            ],
        },
    );
    check_own(
        "htt-near",
        "HTT",
        &calls("0/1", "19/30", "normal"),
        &Want {
            saved: ("expansions", "\"zone\": \"27-35\""),
            report: "In an intermediate range (bin/str_intermediate_ranges.tsv): HTT",
            html: "19/30",
            live: &[
                "review: HTT repeat in the intermediate for the usual CAA-interrupted sequence range",
            ],
            facts: Some("partial"),
            status: "not_measured",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its repeat was read as 19/30, between the normal and the pathogenic range. Source: Repeat expansions (ExpansionHunter) (step 09).",
                UNMEASURED,
            ],
        },
        Some(
            "Held back, not a confirmed finding: its repeat was read as 19/30, intermediate for the usual CAA-interrupted sequence (not disease-causing; can expand into the HD range in children, mostly when passed on by the father). Source: Repeat expansions (ExpansionHunter) (step 09).",
        ),
    );
    check(
        "htt-missing",
        "HTT",
        &calls("./.", ".", "normal"),
        &Want {
            saved: ("expansions", "\"unsized\": [\"HTT\"]"),
            report: "Not sized from short reads, so not counted as normal: 1 (HTT)",
            html: "HTT",
            live: &[],
            facts: Some("partial"),
            status: "not_measured",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its repeat was not sized (no count). Source: Repeat expansions (ExpansionHunter) (step 09).",
                UNMEASURED,
            ],
        },
    );
}

#[test]
fn brca1_structural_variant() {
    let rows = |row: &str| {
        (
            SV,
            format!(
                "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n{row}"
            ),
        )
    };
    let status = |row: &str| {
        (
            SV_STATUS,
            format!("status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\n{row}\n"),
        )
    };
    let del = "V1\t17\t43044295\t43050000\t-5705\tDEL\tBRCA1";
    check(
        "brca1-true",
        "BRCA1",
        &[
            rows(&format!("{del}\t5\tmanta\tno\t\tno\n")),
            status("classified\t10\t10\t0\t1"),
        ],
        &Want {
            saved: ("annotsv", "17:43044295-43050000"),
            report: "DEL  17:43044295-43050000  class 5",
            html: "43044295",
            live: &["review: Possible DEL over BRCA1 (5,705 bp)"],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                "The reports have a result for it: Structural variants, class 4 and 5 (AnnotSV) (step 05).",
                WHOLE_GENE,
            ],
        },
    );
    check(
        "brca1-near",
        "BRCA1",
        &[
            rows(&format!("{del}\t3\tmanta\tno\t0.2\tyes\n")),
            status("classified\t10\t10\t0\t0"),
        ],
        &Want {
            saved: ("annotsv", "\"downgraded\": [{"),
            report: "DEL 17:43044295-43050000  BRCA1  AnnotSV class 3, set aside",
            html: "set aside",
            live: &[],
            facts: Some("assessed"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: structural variant 17:43044295-43050000 DEL, counted as class 3. Source: Structural variants, class 4 and 5 (AnnotSV) (step 05).",
                WHOLE_GENE,
            ],
        },
    );
    check(
        "brca1-missing",
        "BRCA1",
        &[rows(""), status("unavailable\t10\t0\t10\t0")],
        &Want {
            saved: ("annotsv", "unavailable"),
            report: "Class 4-5 SVs: unavailable (AnnotSV gave a class to 0 of 10 SVs",
            html: "AnnotSV gave a class to 0 of 10 SVs",
            live: &[],
            facts: Some("assessed"),
            status: "assessed",
            why: &[NONE, WHOLE_GENE],
        },
    );
}

#[test]
fn smn1_copies() {
    let copies = |filter: &str, count: &str| {
        (
            SMN,
            format!(
                "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\n\
             chr5\t70925000\t70953000\tSMN1\tPASS\t4\t40\t{filter}\t{count}\t33,30\tchr5:70049000-70077000:-\n"
            ),
        )
    };
    check(
        "smn1-true",
        "SMN1",
        &[copies("PASS", "1,2")],
        &Want {
            saved: ("parascopy", "\"smn1\": {\"cn\": 1"),
            report: "SMN1 copies: 1 (quality 33, filter PASS)",
            html: "SMN1 copies",
            live: &["review: Spinal muscular atrophy: one copy of SMN1"],
            facts: Some("assessed"),
            status: "assessed",
            why: &[
                "The reports have a result for it: SMN1/SMN2 copy number (Parascopy, short reads) (step 35).",
                WHOLE_GENE,
            ],
        },
    );
    check(
        "smn1-near",
        "SMN1",
        &[copies("PASS", "2,2")],
        &Want {
            saved: ("parascopy", "\"smn1\": {\"cn\": 2"),
            report: "SMN1 copies: 2 (quality 33, filter PASS)",
            html: "SMN1 copies",
            live: &[],
            facts: Some("assessed"),
            status: "assessed",
            why: &[
                NONE,
                "Its copies were counted: 2. Source: SMN1/SMN2 copy number (Parascopy, short reads) (step 35).",
                WHOLE_GENE,
            ],
        },
    );
    check(
        "smn1-missing",
        "SMN1",
        &[copies("LowQual", "1,2")],
        &Want {
            saved: ("parascopy", "\"smn1\": {\"cn\": null"),
            report: "SMN1 copies: 1 (quality 33, filter LowQual), not resolved",
            html: "not resolved",
            live: &[],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its copies could not be counted. Source: SMN1/SMN2 copy number (Parascopy, short reads) (step 35).",
                WHOLE_GENE,
            ],
        },
    );
}

#[test]
fn rhd_blood_type() {
    let typed = |row: &str| {
        (
            BLOOD,
            format!(
                "system\tphenotype\tgenotype\tconfidence\tnote\nABO\tA\tA/O\thigh\t.\nRhD\t{row}\n"
            ),
        )
    };
    let result = "The reports have a result for it: Blood groups (predicted) (step 41).";
    check(
        "rhd-true",
        "RHD",
        &[typed("D-\t.\thigh\t.")],
        &Want {
            saved: ("bloodtype", "\"phenotype\": \"D-\""),
            report: "RhD       D-",
            html: "D-",
            live: &[],
            facts: Some("partial"),
            status: "assessed",
            why: &[result, WHOLE_GENE],
        },
    );
    check_own(
        "rhd-near",
        "RHD",
        &[typed("D+\t.\tlow\tone site read")],
        &Want {
            saved: ("bloodtype", "\"confidence\": \"low\""),
            report: "RhD       D+",
            html: "low confidence",
            live: &[],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                result,
                "Its blood type was read with low confidence. Source: Blood groups (predicted) (step 41).",
                WHOLE_GENE,
            ],
        },
        Some(
            "Its blood type was read with low confidence (one site read). Source: Blood groups (predicted) (step 41).",
        ),
    );
    check_own(
        "rhd-missing",
        "RHD",
        &[typed("not determined\t.\t.\tno read")],
        &Want {
            saved: ("bloodtype", "\"phenotype\": \"not determined\""),
            report: "RhD       not determined",
            html: "not determined",
            live: &[],
            facts: Some("partial"),
            status: "assessed",
            why: &[
                HELD,
                "Held back, not a confirmed finding: its blood type was not read. Source: Blood groups (predicted) (step 41).",
                WHOLE_GENE,
            ],
        },
        Some(
            "Held back, not a confirmed finding: its blood type was not read (no read). Source: Blood groups (predicted) (step 41).",
        ),
    );
}

/// Runs `match()` and `whyLines()` of the live page's search.js for each
/// query, on a page that shows its results and on one that keeps them closed,
/// and counts the terms that each of the two pages shows. `None` without
/// node, which CI must have.
fn page(d: &Dir, index: &Value, queries: &[&str]) -> Option<String> {
    let saved = d.0.join("index.json");
    std::fs::write(&saved, text(index)).unwrap();
    let program = "const s=require(process.argv[1]);\
        const i=JSON.parse(require('fs').readFileSync(process.argv[2]));\
        console.log(JSON.stringify({terms:[false,true].map(c=>s.visibleTerms(i,()=>c)),\
        rows:process.argv.slice(3).map(q=>{const r=s.match(i,q);\
        return [q,s.whyLines(i,r,false),s.whyLines(i,r,true)]})}))";
    let out = std::process::Command::new("node")
        .args(["-e", program])
        .arg(repo().join("assets/live/plugins/search.js"))
        .arg(saved)
        .args(queries)
        .output();
    match out {
        Ok(out) if out.status.success() => Some(String::from_utf8(out.stdout).unwrap()),
        Ok(out) => panic!("{}", String::from_utf8_lossy(&out.stderr)),
        Err(e) => {
            assert!(std::env::var_os("CI").is_none(), "CI needs node: {e}");
            None
        }
    }
}

const CLOSED: &str = og_lookup::why::CLOSED;

/// What each surface answers for one sample: `og lookup why` (exit code,
/// stdout, stderr), the whole live index, the page's lines and its number of
/// terms, and the whole answers of the MCP server.
#[derive(Debug, PartialEq)]
struct Surfaces {
    lookup: Vec<(u8, String, String)>,
    index: String,
    page: Option<String>,
    mcp: Vec<String>,
}

/// A gene of the closed list, an rsID that only this sample's annotated VCF
/// places, one the site table places in the gene, the position itself, and an
/// rsID that only the annotated VCF places, outside every closed gene. The
/// last one is on a variant of step 31 that names no gene.
const LDLR: [&str; 6] = [
    "LDLR",
    "rs900000001",
    "rs900000002",
    "chr19:11105500",
    "rs900000004",
    "rs900000005",
];

/// Rows at LDLR that name no gene, or one no table places there: ClinVar can
/// leave GENEINFO out, and an annotation can have no symbol.
fn nameless(hit: bool) -> [(&'static str, String); 5] {
    let row = |text: &str| if hit { text } else { "" }.to_owned();
    let call = "GT:GQ:DP:AD\t0/1:60:35:17,18\n";
    let mut hits = clinvar(if hit {
        &[("chr19", 11_105_500, "LDLR", G60)]
    } else {
        &[]
    });
    for (pos, genes) in [(11_105_600, ""), (11_105_700, "GENEINFO=LOC1:1;")] {
        hits += &row(&format!(
            "chr19\t{pos}\t.\tC\tT\t.\tPASS\t{genes}CLNSIG=Pathogenic;\
             CLNREVSTAT=reviewed_by_expert_panel\t{call}"
        ));
    }
    let records = clinical(hit.then_some(("chr19", 11_105_600, "stop_gained|HIGH||||", G60)));
    [
        (CLINVAR, hits),
        (CLINICAL, records),
        (
            "slivar/S_slivar_summary.tsv",
            format!(
                "CHROM\tPOS\tREF\tALT\tIMPACT\tSYMBOL\tConsequence\tExisting_variation\tGT\tMAX_AF\n{}",
                row("chr19\t11105600\tC\tT\tHIGH\t.\tstop_gained\trs900000005\t0/1\t0.0001\n")
            ),
        ),
        (
            "clinvar/S_clinvar_deep_intronic.tsv",
            format!(
                "chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\tcall\tdetail\n{}",
                row("chr19\t11105600\tC\tT\t.\t\t1\tvariant\t0/1\n")
            ),
        ),
        (
            "clinvar/S_clinvar_conflicting.tsv",
            format!(
                "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\tcall_evidence\tcombined_allele\n{}",
                row(
                    "chr19\t11105600\tC\tT\t0/1\t.\t1\t1\tcriteria provided\tPathogenic(2)\t2\t.\t.\t35\t60\tno\t.\t.\n"
                )
            ),
        ),
    ]
}

/// `hit`: whether the sample has a pathogenic variant in LDLR.
fn surfaces(tag: &str, secondary: bool, hit: bool) -> Surfaces {
    let site = "chr19\t11105500\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP:AD\t0/1:60:35:17,18\n";
    let calls = |planted: &str| {
        format!(
            "##fileformat=VCFv4.2\n{COLUMNS}{}{planted}{}",
            (1..=19)
                .map(|c| format!("chr{c}\t1000000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n"))
                .collect::<String>(),
            ["20", "21", "22", "X"]
                .map(|c| format!("chr{c}\t1000000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n"))
                .concat()
        )
    };
    let csq = "Allele|Consequence|IMPACT|SYMBOL|Existing_variation|ClinVar_CLNSIG";
    let annotated = format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence \
         annotations from Ensembl VEP. Format: {csq}\">\n{COLUMNS}{}",
        if hit {
            // VEP names the variants the sample has, here one outside LDLR too.
            format!(
                "chr1\t1000000\t.\tA\tG\t50\tPASS\tCSQ=G|intron_variant|MODIFIER|AGRN|rs900000004|\tGT:GQ:DP\t0/1:60:35\n{}",
                site.replace(
                    "PASS\t.",
                    "PASS\tCSQ=T|stop_gained|HIGH|LDLR|rs900000001|Pathogenic"
                )
            )
        } else {
            String::new()
        }
    );
    let mut planted = nameless(hit).to_vec();
    planted.extend(
        [
            ("vcf/S.vcf.gz", calls(if hit { site } else { "" })),
            ("vep/S_vep.vcf", annotated),
            (
                "logs/run_status.tsv",
                format!("meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcpsr_secondary_findings\t{secondary}\n"),
            ),
            (
                "genes.gtf",
                "chr19\tX\tgene\t11089431\t11133820\t.\t+\t.\tgene_name \"LDLR\";\n\
                 chr7\tX\tgene\t117480025\t117668665\t.\t+\t.\tgene_name \"CFTR\";\n"
                    .into(),
            ),
            (
                "sites.tsv",
                "#rsid\tchrom\tpos37\tref37\tpos38\tref38\tstrand\nrs900000002\t19\t.\t.\t11105500\tC\t+\n"
                    .into(),
            ),
        ],
    );
    let d = folder(tag, &planted);
    let summary = collect(&d);
    let path = |name: &str| d.sample().join(name).to_str().unwrap().to_owned();
    let lookup = |query: &str| {
        let args = [
            "why".to_owned(),
            "--gvcf".into(),
            path("vcf/S.vcf.gz"),
            "--annotated".into(),
            path("vep/S_vep.vcf"),
            "--summary".into(),
            path("summary.json"),
            "--sites".into(),
            path("sites.tsv"),
            "--genes".into(),
            path("genes.gtf"),
            "--exons".into(),
            repo()
                .join("assets/callability_exons.tsv")
                .to_str()
                .unwrap()
                .into(),
            query.into(),
        ];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let rc = og_lookup::cli(&args, &mut out, &mut err);
        // Each scratch folder has its own name.
        let clean = |b| {
            String::from_utf8(b)
                .unwrap()
                .replace(d.0.to_str().unwrap(), "DIR")
        };
        (rc, clean(out), clean(err))
    };
    let index = index(&d, &summary);
    let asked = [
        serde_json::json!({"gene": "LDLR"}),
        serde_json::json!({"rsid": "rs900000001"}),
        serde_json::json!({"gene": "LDLR", "rsid": "rs900000002", "limit": 50}),
        serde_json::json!({"rsid": "rs900000005"}),
        serde_json::json!({"limit": 50}),
    ];
    let server = server(&d);
    Surfaces {
        lookup: LDLR.map(lookup).to_vec(),
        index: text(&index),
        page: page(&d, &index, &LDLR),
        mcp: asked
            .iter()
            .map(|args| {
                let (answer, _, _) = server
                    .call("og_findings", args.as_object().cloned())
                    .unwrap();
                serde_json::to_string(&answer).unwrap()
            })
            .collect(),
    }
}

/// With secondary findings off, no byte of any answer about a closed gene
/// tells whether the sample has a pathogenic variant in it. With them on,
/// the same pair of samples differs in every answer.
#[test]
fn a_closed_gene_gives_the_same_bytes_with_and_without_a_pathogenic_variant() {
    let with = surfaces("closed-with", false, true);
    assert_eq!(with, surfaces("closed-without", false, false));
    for (query, (rc, out, err)) in LDLR.iter().zip(&with.lookup) {
        assert_eq!(
            (*rc, out.as_str(), err.as_str()),
            (0, format!("== {query}\n  {CLOSED}\n\n").as_str(), "")
        );
    }
    let closed = serde_json::json!([CLOSED]);
    // The index names no place, rsID or count of the closed gene.
    for trace in ["11105", "rs90000000", "LOC1:", "\"LOC1\""] {
        assert!(!with.index.contains(trace), "{trace}: {}", with.index);
    }
    if let Some(page) = &with.page {
        let page: serde_json::Value = serde_json::from_str(page).unwrap();
        // Both samples show the genes of the callability table and no other
        // term, and none on a page that keeps results closed.
        assert!(page["terms"][0].as_u64() > Some(0));
        assert_eq!(page["terms"][1], 0);
        for (query, row) in LDLR.iter().zip(page["rows"].as_array().unwrap()) {
            // The page sends a position to the lookup, whatever is there.
            let why = match query.starts_with("chr") {
                true => serde_json::json!([]),
                false => closed.clone(),
            };
            assert_eq!(*row, serde_json::json!([query, why, why]));
        }
    }
    for answer in &with.mcp[..4] {
        let answer: serde_json::Value = serde_json::from_str(answer).unwrap();
        assert_eq!(answer["structuredContent"]["assessment"]["why"], closed);
    }

    let (with, without) = (
        surfaces("open-with", true, true),
        surfaces("open-without", true, false),
    );
    for (query, (a, b)) in LDLR.iter().zip(with.lookup.iter().zip(&without.lookup)) {
        // No file of a lookup places the last one, in either sample.
        if *query != "rs900000005" {
            assert_ne!(a, b, "{query}: a lookup that cannot tell the two apart");
        }
        assert!(!a.1.contains(CLOSED) && !b.1.contains(CLOSED), "{query}");
    }
    assert_ne!(with.index, without.index);
    assert!(with.index.contains("rs900000005"), "{}", with.index);
    for (with, without) in with.mcp.iter().zip(&without.mcp) {
        assert_ne!(with, without);
    }
    // A page that keeps results closed gives the closed answer to every
    // query and counts no term, in both samples. The page that shows them
    // counts the ones the sample has.
    let shown: Vec<_> = [with.page, without.page]
        .into_iter()
        .flatten()
        .map(|page| serde_json::from_str::<serde_json::Value>(&page).unwrap())
        .collect();
    if let [with, without] = &shown[..] {
        assert!(with["terms"][0].as_u64() > without["terms"][0].as_u64());
    }
    for page in shown {
        assert_eq!(page["terms"][1], 0);
        for (query, row) in LDLR.iter().zip(page["rows"].as_array().unwrap()) {
            assert_ne!(row[1], closed);
            assert!(query.starts_with("chr") || row[2] == closed, "{row}");
        }
    }
}
