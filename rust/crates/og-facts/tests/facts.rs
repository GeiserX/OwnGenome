//! `og facts` on an invented sample folder: one test per rule OwnHealth's
//! importer and genomics.md hold the file to. Nothing here is a real person:
//! the genome is a made-up repeating sequence, the calls are invented, and
//! the PharmCAT report is PharmCAT's own example
//! (tests/fixtures/pharmcat/pharmcat-docs-example.json).

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use og_facts::build::{Built, Genome, build};
use og_facts::panels::Panels;
use og_facts::rules::{fact_id, sha256_hex, term_ok};
use pycompat::json::{self, Value};

const SAMPLE: &str = "SYN-01";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn panels() -> Panels {
    Panels::load(&repo().join("assets")).expect("assets load")
}

/// A made-up genome: `ACGT` repeated, with a few bases set.
struct Synth(HashMap<(String, u64), u8>);

fn base(p0: u64) -> u8 {
    b"ACGT"[(p0 % 4) as usize]
}

impl Genome for Synth {
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end)
            .map(|p| *self.0.get(&(chrom.to_owned(), p)).unwrap_or(&base(p)))
            .collect())
    }
}

/// `pos` (1-based): its reference base and another one.
fn snv(pos: u64) -> (String, String) {
    let r = base(pos - 1);
    let a = base(pos);
    (char::from(r).to_string(), char::from(a).to_string())
}

fn hit(
    chrom: &str,
    pos: u64,
    gene: &str,
    zyg: &str,
    sig: &str,
    stars: u8,
    ref_: Option<&str>,
) -> String {
    let (r, a) = snv(pos);
    let condition = match gene {
        "CFTR" | "NBR2,CFTR" => "Cystic fibrosis",
        "RBM8A" => "Thrombocytopenia-absent radius syndrome",
        "MYH7" => "Autosomal recessive myosin storage myopathy",
        _ => "",
    };
    format!(
        r#"{{"stars":{stars},"chrom":"{chrom}","pos":{pos},"ref":"{}","alt":"{a}","genotype":"{zyg}","gene":"{gene}",
        "significance":"{sig}","dp":35,"gq":60,"low_confidence":false,"rsids":["rs999{pos}"],"clinvar_condition":"{condition}"}}"#,
        ref_.unwrap_or(&r)
    )
}

/// step 36's CYP2D6 block: PharmCAT made no call, pypgx a probable one.
const CYP2D6_PROBABLE: &str = r#"{"calls":{"PharmCAT":"not called","pypgx":"*3/*4"},"agree":null,"consensus":null,
    "probable":{"diplotype":"*3/*4","phenotype":"Poor Metabolizer","label":"probable (one caller: pypgx)"}}"#;

/// Writes the invented sample folder and returns it.
fn folder(name: &str, sections: &str) -> PathBuf {
    folder_with(name, sections, CYP2D6_PROBABLE)
}

/// Makes CYP2D6 in the folder's PharmCAT report PharmCAT's own call from the
/// VCF. The shared report holds it as an outside call of step 36, and a fact
/// that rests on an outside call is checked against step 36's table.
fn cyp2d6_own_call(dir: &Path) {
    let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
    let report = std::fs::read_to_string(&path).unwrap();
    let outside = r#""geneSymbol":"CYP2D6","chr":null,"phased":false,"callSource":"OUTSIDE""#;
    assert_eq!(report.matches(outside).count(), 1);
    std::fs::write(
        path,
        report.replace(outside, &outside.replace("OUTSIDE", "MATCHER")),
    )
    .unwrap();
}

/// Makes `pair` the CYP2D6 call of the folder's PharmCAT report, and the
/// diplotype its recommendations are for. The shared report holds `*1/*3`.
fn cyp2d6_report_pair(dir: &Path, pair: &str) {
    let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
    let report = std::fs::read_to_string(&path).unwrap();
    let old = r#""gene":"CYP2D6","label":"*1/*3""#;
    assert!(report.contains(old));
    let mut report = report.replace(old, &format!(r#""gene":"CYP2D6","label":"{pair}""#));
    // The allele names say what the label says, as PharmCAT writes them.
    if let Some((first, second)) = pair.split_once('/') {
        for (key, was, name) in [("allele1", "*1", first), ("allele2", "*3", second)] {
            let old = format!(r#""{key}":{{"gene":"CYP2D6","name":"{was}","#);
            assert!(report.contains(&old));
            report = report.replace(
                &old,
                &format!(r#""{key}":{{"gene":"CYP2D6","name":"{name}","#),
            );
        }
    }
    std::fs::write(path, report).unwrap();
}

/// Leaves the folder as a run does when step 36 hands `pair` to PharmCAT:
/// the report holds it as CYP2D6's outside call, and step 36's table passes
/// it on.
fn cyp2d6_handed_over(dir: &Path, pair: &str) {
    cyp2d6_report_pair(dir, pair);
    std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        format!(
            "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t{pair}\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\n"
        ),
    )
    .unwrap();
}

/// Rewrites the folder's PharmCAT report.
fn edit_report(dir: &Path, change: impl Fn(&str) -> String) {
    let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
    let report = std::fs::read_to_string(&path).unwrap();
    std::fs::write(path, change(&report)).unwrap();
}

/// Where `gene`'s diplotype list starts and ends in `report` (the text
/// between the brackets of its `sourceDiplotypes`).
fn diplotype_list(report: &str, gene: &str) -> (usize, usize) {
    let entry = format!(r#""{gene}":{{"geneSymbol":"{gene}""#);
    let at = report.find(&entry).expect("the report holds the gene");
    let key = r#""sourceDiplotypes":["#;
    let open = at + report[at..].find(key).expect("its diplotypes") + key.len();
    let close = open
        + report[open..]
            .find("]}")
            .expect("the end of its diplotypes");
    (open, close)
}

/// One diplotype of a PharmCAT report: `label` with its two alleles and
/// `phenotype`.
fn report_diplotype(gene: &str, label: &str, phenotype: &str) -> String {
    let (a, b) = label.split_once('/').unwrap_or((label, ""));
    let allele = |name: &str| {
        if name.is_empty() {
            "null".to_owned()
        } else {
            format!(r#"{{"gene":"{gene}","name":"{name}","function":null}}"#)
        }
    };
    format!(
        r#"{{"gene":"{gene}","label":"{label}","phenotypes":["{phenotype}"],"activityScore":null,"outsidePhenotype":false,"allele1":{},"allele2":{}}}"#,
        allele(a),
        allele(b)
    )
}

/// Makes `diplotypes` (JSON objects, see [`report_diplotype`]) the call of
/// `gene` in the folder's PharmCAT report. The saved summary and the report
/// are two copies of one run: a test that changes a saved row changes the
/// report with it, unless it tests what happens when they differ.
fn report_call(dir: &Path, gene: &str, diplotypes: &[String]) {
    edit_report(dir, |report| {
        let (open, close) = diplotype_list(report, gene);
        format!(
            "{}{}{}",
            &report[..open],
            diplotypes.join(","),
            &report[close..]
        )
    });
}

/// Marks `rsid` as a position of `gene` that PharmCAT did not read, in the
/// folder's PharmCAT report.
fn report_unread(dir: &Path, gene: &str, rsid: &str) {
    edit_report(dir, |report| {
        let (_, close) = diplotype_list(report, gene);
        format!(
            r#"{}],"variants":[{{"dbSnpId":"{rsid}","call":null,"alleles":["*99"]}}{}"#,
            &report[..close],
            &report[close..]
        )
    });
}

/// [`run`], with the folder's PharmCAT report changed by `report` first.
fn run_with(name: &str, sections: &str, report: impl Fn(&Path)) -> (Built, PathBuf) {
    let dir = folder(name, sections);
    report(&dir);
    let built = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    (built, dir)
}

/// Writes step 36's consensus table of the folder: its header and `rows`.
fn step36_rows(dir: &Path, rows: &[&str]) {
    std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
    let mut text = "Gene\tResult\tOutside_call\tReason\tEvidence\n".to_owned();
    for row in rows {
        text.push_str(row);
        text.push('\n');
    }
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        text,
    )
    .unwrap();
}

fn folder_with(name: &str, sections: &str, cyp2d6: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("og-facts-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for d in ["vcf", "pharmcat", "clinvar", "annotsv"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    std::fs::copy(
        repo().join("tests/fixtures/pharmcat/pharmcat-docs-example.json"),
        dir.join(format!("pharmcat/{SAMPLE}.report.json")),
    )
    .unwrap();
    // The saved rows of `full_sections` are the report's calls. The docs
    // example holds MT-RNR1 as m.1555A>G, and the saved row as the
    // reference, so the folder's report gets the reference too.
    report_call(
        &dir,
        "MT-RNR1",
        &[report_diplotype(
            "MT-RNR1",
            "Reference",
            "normal risk of aminoglycoside-induced hearing loss",
        )],
    );
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), b"calls").unwrap();
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz.tbi")), b"calls index").unwrap();
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.g.vcf.gz")), b"gvcf").unwrap();
    std::fs::write(
        dir.join(format!("annotsv/{SAMPLE}_sv_class4_5_checked.tsv")),
        "",
    )
    .unwrap();
    let (r, a) = snv(117_300_000);
    std::fs::write(
        dir.join(format!("clinvar/{SAMPLE}_clinvar_hits.tsv")),
        format!("chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\nchr7\t117300000\t{r}\t{a}\t0/1\t7105\tCFTR:1080\tPathogenic\t.\n"),
    )
    .unwrap();
    let summary = format!(
        r#"{{"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",
        "run":{{"declared_sex":"female"}},
        "manifest":[["run","pipeline_version","1.4.2"],["run","git_commit","abc1234"],
                    ["data","clinvar_file_date","2026-09-28 (clinvar/clinvar.vcf.gz)"],["image","x","y"]],
        "cyp2d6":{cyp2d6},
        "sections":{{{sections}}}}}"#
    );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    // The saved proof of `full_sections` is of pypgx's probable call
    // (`CYP2D6_PROBABLE`). It is a copy of step 32's files, which a run
    // leaves beside it: the export reads them as they are now.
    pypgx_now(&dir, &pypgx_row("*3/*4", "called", "Normal"), "ok");
    dir
}

/// The header of step 32's summary in the folders of these tests.
const PYPGX_HEAD: &str =
    "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_filter\tQuality\n";

/// A CYP2D6 row of step 32's summary with verified evidence: `pair` with
/// `status` and the copy-number call `cnv`.
fn pypgx_row(pair: &str, status: &str, cnv: &str) -> String {
    format!(
        "CYP2D6\t{pair}\tPoor Metabolizer\t{cnv}\tBAM\t{status}\tPASS\tok (defining ALT copies, phase and sites verified)\n"
    )
}

/// Writes step 32's files of the folder as they are now: its summary with
/// `rows` under [`PYPGX_HEAD`], and the CYP2D6 depth check with `depth`.
fn pypgx_now(dir: &Path, rows: &str, depth: &str) {
    std::fs::create_dir_all(dir.join("pypgx")).unwrap();
    std::fs::write(
        dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv")),
        format!("{PYPGX_HEAD}{rows}"),
    )
    .unwrap();
    std::fs::write(
        dir.join(format!("pypgx/{SAMPLE}_cyp2d6_depth_check.tsv")),
        format!("status\t{depth}\n"),
    )
    .unwrap();
}

/// The hard-to-read genes of step 16b's catalogue, as a summary counts them.
fn hard_genes() -> usize {
    og_summary::collect::sections::read_catalog(repo().join("assets").to_str().unwrap())
        .unwrap()
        .iter()
        .filter(|r| r.reasons != "clinical_panel")
        .count()
}

fn full_sections() -> String {
    let p = panels();
    let catalog_genes = hard_genes();
    let lpa: Vec<String> = p
        .lpa
        .iter()
        .map(|s| {
            format!(
                r#"{{"rsid":"{}","genotype":"{}/{}","status":"called"}}"#,
                s.rsid, s.ref_, s.ref_
            )
        })
        .collect();
    format!(
        r#"
        "read_count":{{"state":"ok","data":{{}}}},
        "annotsv":{{"state":"ok","source":"annotsv/{SAMPLE}_sv_class4_5_checked.tsv","data":{{"count":0,"rows":[],"downgraded":[],"consensus":null}}}},
        "coverage":{{"state":"ok","data":{{"mean_depth":31.5}}}},
        "pypgx":{{"state":"ok","data":{{
            "cyp2d6":"*3/*4","cnv_call":{{"CYP2D6":"Normal"}},
            "cyp2d6_evidence":{{"defining_filter":"PASS","quality":"ok (defining ALT copies, phase and sites verified)","status":"called"}},
            "depth_check":{{"status":"ok"}}
        }}}},
        "clinvar":{{"state":"ok","source":"clinvar/{SAMPLE}_clinvar_hits.vcf","data":{{"call_floor":{{"GQ":30,"DP":10}},"hits":[
            {},{},{},{},{},{},{}]}}}},
        "clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[{{"gene":"BRCA2","variant":"chr13:32320000 {}>{}"}}]}}}}}},
        "pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
        "cpic":{{"state":"ok","source":"cpic/{SAMPLE}_phenotypes.tsv","data":{{"undocumented_checked":true,"genes":[
            {{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}},
            {{"gene":"ABCG2","diplotype":"rs2231142 reference (G)/rs2231142 reference (G)","phenotype":"Normal Function","status":"normal"}},
            {{"gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 reference (C)","phenotype":"-1639 GG","status":"normal"}},
            {{"gene":"DPYD","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}},
            {{"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}},
            {{"gene":"MT-RNR1","diplotype":"Reference","phenotype":"normal risk of aminoglycoside-induced hearing loss","status":"normal"}},
            {{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}},
            {{"gene":"IFNL3","diplotype":"rs12979860 reference (C)/rs12979860 reference (C)","phenotype":"n/a","status":"normal"}},
            {{"gene":"CYP3A4","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}},
            {{"gene":"HLA-B","diplotype":"*57:01/*58:01","phenotype":"HLA-B*58:01 positive","status":"non-normal"}}]}}}},
        "hla":{{"state":"ok","source":"hla_t1k/{SAMPLE}_hla_genotype.tsv","data":{{"loci":[
            {{"gene":"HLA-A","alleles":["HLA-A*02:01:01","HLA-A*24:02:01"],"low_confidence":false}},
            {{"gene":"HLA-B","alleles":["HLA-B*07:02:01","HLA-B*58:01:01"],"low_confidence":false}}],
            "derived":{{"alleles":[
            {{"allele":"B*57:01","kind":"drug","association":"abacavir hypersensitivity","pmids":"18256392","citation":"Mallal 2008","state":"absent"}},
            {{"allele":"B*58:01","kind":"drug","association":"allopurinol severe skin reactions","pmids":"15743917","citation":"Hung 2005","state":"present"}},
            {{"allele":"A*31:01","kind":"drug","association":"carbamazepine","pmids":"21428769","citation":"McCormack 2011","state":"not_determined"}},
            {{"allele":"DRB1*15:01","kind":"disease","association":"multiple sclerosis","pmids":"12557126","citation":"x","state":"present"}}]}}}}}},
        "prs":{{"state":"ok","source":"prs/{SAMPLE}_prs_summary.tsv","data":{{"scores":[
            {{"condition":"Coronary artery disease","pgs_id":"PGS000018","matched":"1900","total":"2000","percentile":"86.0","group":"EUR","evaluated_in":["EUR"]}},
            {{"condition":"Alzheimer's disease","pgs_id":"PGS000334","matched":"80","total":"100","percentile":"40.2","group":"EUR","evaluated_in":["EUR"]}},
            {{"condition":"Height","pgs_id":"PGS000999","matched":"1","total":"2","percentile":"NA","group":"EUR","evaluated_in":[]}}]}}}},
        "traits":{{"state":"ok","source":"traits/{SAMPLE}_traits.tsv","data":{{"apoe":[
            {{"rsid":"rs429358","genotype":"T/C","status":"called"}},
            {{"rsid":"rs7412","genotype":"C/C","status":"called"}},
            {{"rsid":"rs429358+rs7412","genotype":"e3/e4","status":"called","reading":"One e4."}}]}}}},
        "lpa":{{"state":"ok","source":"lpa/{SAMPLE}_lpa_kiv2.tsv","data":{{"status":"estimated","kiv2_copies":"37.0","ci95_low":"36.3","ci95_high":"37.8",
            "risk_alleles":0,"message":"about 37 KIV-2 repeats","flag_text":"No genetic sign of a high Lp(a).","variants":[{}]}}}},
        "callability":{{"state":"ok","data":{{"catalog_genes":{catalog_genes},"not_read":[
            {{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"}},
            {{"gene":"OR4F5","reasons":["segdup"],"share":0.0,"status":"not read"}},
            {{"gene":"GSTT1","reasons":["ALT-only"],"share":null,"status":"not on this reference"}}],"not_read_owned":[]}}}}
        "#,
        hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None),
        hit(
            "chr7",
            117_300_004,
            "CFTR",
            "hom",
            "Likely pathogenic",
            1,
            None
        ),
        hit("chr13", 32_320_000, "BRCA2", "het", "Pathogenic", 2, None),
        hit(
            "chr7",
            117_300_008,
            "CFTR",
            "het",
            "Pathogenic",
            2,
            Some("NN")
        ),
        hit(
            "chr7",
            117_300_012,
            "CFTR",
            "het",
            "Conflicting classifications of pathogenicity",
            1,
            None
        ),
        hit("chr13", 1_000_000, "BRCA2", "het", "Pathogenic", 2, None),
        hit("chr2", 1_000, "", "het", "Pathogenic", 2, None),
        snv(32_320_000).0,
        snv(32_320_000).1,
        lpa.join(","),
    )
}

fn genome() -> Synth {
    let p = panels();
    let mut m = HashMap::new();
    for s in p
        .apoe
        .iter()
        .chain(&p.lpa)
        .chain(p.pgx_sites.iter().map(|(_, s)| s))
    {
        m.insert((s.chrom.clone(), s.pos - 1), s.ref_.as_bytes()[0]);
    }
    Synth(m)
}

fn run(name: &str, sections: &str) -> (Built, PathBuf) {
    let dir = folder(name, sections);
    let built = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    (built, dir)
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

fn st<'a>(v: &'a Value, path: &[&str]) -> &'a str {
    match get(v, path) {
        Some(Value::Str(t)) => t,
        _ => "",
    }
}

fn arr<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match get(v, &[key]) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

fn facts(b: &Built) -> &[Value] {
    arr(&b.doc, "facts")
}

fn fact<'a>(b: &'a Built, category: &str, gene: &str) -> Vec<&'a Value> {
    facts(b)
        .iter()
        .filter(|f| st(f, &["category"]) == category && st(f, &["gene"]) == gene)
        .collect()
}

fn coverage<'a>(b: &'a Built, gene: &str) -> Vec<&'a Value> {
    arr(&b.doc, "coverage")
        .iter()
        .filter(|c| st(c, &["id"]) == gene)
        .collect()
}

#[test]
fn ids_are_the_contract_hash_of_category_gene_and_key() {
    let (b, _) = run("ids", &full_sections());
    assert!(facts(&b).len() >= 10, "{}", facts(&b).len());
    for f in facts(&b) {
        let (cat, gene) = (st(f, &["category"]), st(f, &["gene"]));
        let key = match cat {
            "pgx" => gene.to_owned(),
            "hla" => st(f, &["value", "marker"]).to_owned(),
            "prs" => st(f, &["value", "pgs_id"]).to_owned(),
            "risk_marker" => gene.to_owned(),
            _ => st(&arr(f, "variants")[0], &["vrs_id"]).to_owned(),
        };
        assert_eq!(st(f, &["id"]), fact_id(cat, gene, &key), "{cat} {gene}");
    }
}

#[test]
fn every_variant_has_a_vrs_id_and_a_call_state() {
    let (b, _) = run("variants", &full_sections());
    let mut n = 0;
    for f in facts(&b) {
        for v in arr(f, "variants") {
            n += 1;
            assert!(st(v, &["vrs_id"]).starts_with("ga4gh:VA."), "{v:?}");
            assert!(!st(v, &["genotype", "call_state"]).is_empty(), "{v:?}");
        }
    }
    assert_eq!(
        n,
        3 + 2 + 2 + 3,
        "three ClinVar hits, APOE's two sites, LPA's two, the sites of ABCG2, VKORC1 and IFNL3"
    );
    let apoe = fact(&b, "risk_marker", "APOE");
    let states: Vec<&str> = arr(apoe[0], "variants")
        .iter()
        .map(|v| st(v, &["genotype", "call_state"]))
        .collect();
    assert_eq!(states, ["alt", "ref"]);
}

fn cftr_at(b: &Built, pos: i128) -> &Value {
    facts(b)
        .iter()
        .find(|row| {
            st(row, &["gene"]) == "CFTR"
                && get(&arr(row, "variants")[0], &["pos"]) == Some(&Value::Int(pos))
        })
        .expect("CFTR variant")
}

#[test]
fn clinvar_hits_are_carrier_acmg_sf_or_monogenic() {
    let first = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None);
    let (single, _) = run("clinvar-single", &swap("clinvar", &clinvar(&first)));
    let carrier = cftr_at(&single, 117_300_000);
    assert_eq!(st(carrier, &["category"]), "carrier");
    assert_eq!(st(carrier, &["condition", "inheritance"]), "AR");
    assert_eq!(
        get(&arr(carrier, "variants")[0], &["clinvar_variation_id"]),
        Some(&Value::Int(7105))
    );
    assert_eq!(st(carrier, &["evidence", "level"]), "E1", "3 stars");
    assert_eq!(st(carrier, &["confidence", "level"]), "high");

    // The mixed sample also contains a second, homozygous CFTR hit.
    let (b, _) = run("clinvar", &full_sections());
    assert!(fact(&b, "carrier", "CFTR").is_empty());
    let het = cftr_at(&b, 117_300_000);
    assert_eq!(st(het, &["category"]), "monogenic_pathogenic");
    assert_unassessed_pair(st(het, &["summary"]), "CFTR");
    let hom = cftr_at(&b, 117_300_004);
    assert_eq!(st(hom, &["category"]), "monogenic_pathogenic");
    assert_eq!(st(hom, &["evidence", "level"]), "E2", "1 star");
    assert_eq!(
        fact(&b, "acmg_sf", "BRCA2").len(),
        1,
        "on step 23's ACMG SF list"
    );
    // The wrong-reference hit and the conflicting one are left out, the first with a reason.
    assert_eq!(fact(&b, "monogenic_pathogenic", "CFTR").len(), 2);
    assert!(
        b.warnings
            .iter()
            .any(|w| w.contains("117300008") && w.contains("no VRS identifier"))
    );
}

/// Step 06's cDNA read check flags a hit whose reads may come from spliced
/// cDNA or a lab construct. Such a hit is low confidence, says why, and is
/// never a carrier fact. A known construct site alone is only a note.
#[test]
fn a_hit_the_cdna_check_flags_is_low_and_never_a_carrier_fact() {
    let clean = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None);
    let with_cdna = |cdna: &str| {
        let h = clean.replacen(
            "\"clinvar_condition\"",
            &format!("\"cdna\":{cdna},\"clinvar_condition\""),
            1,
        );
        swap("clinvar", &clinvar(&h))
    };
    let flagged = with_cdna(
        r#"{"check":"flagged","note":"possible cDNA/transgene contamination: check the reads","construct":null}"#,
    );
    let (b, _) = run("cdna-flagged", &flagged);
    let f = cftr_at(&b, 117_300_000);
    assert_eq!(
        st(f, &["category"]),
        "monogenic_pathogenic",
        "never a carrier fact"
    );
    assert!(fact(&b, "carrier", "CFTR").is_empty());
    assert_eq!(st(f, &["confidence", "level"]), "low");
    assert!(
        st(f, &["confidence", "basis"])
            .contains("the cDNA read check flagged it: possible cDNA/transgene contamination"),
        "{}",
        st(f, &["confidence", "basis"])
    );
    assert!(st(f, &["summary"]).contains("The cDNA read check flagged it"));

    // A clear check at a known construct site stays a carrier, with a note.
    let construct = with_cdna(r#"{"check":"clear","note":"","construct":"CFTR test site"}"#);
    let (b, _) = run("cdna-construct", &construct);
    let f = cftr_at(&b, 117_300_000);
    assert_eq!(st(f, &["category"]), "carrier");
    assert_eq!(st(f, &["confidence", "level"]), "high");
    assert!(
        st(f, &["confidence", "basis"]).contains("a known lab-construct site (CFTR test site)"),
        "{}",
        st(f, &["confidence", "basis"])
    );
}

/// Every ClinVar fact says whether step 06 checked its reads. Only an explicit
/// `clear` is a checked hit, and the state changes nothing else of the fact.
#[test]
fn a_clinvar_fact_says_whether_its_reads_were_checked() {
    let clean = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None);
    let clear = r#""cdna":{"check":"clear","note":"","construct":null},"#;
    let no_bam = r#""cdna":{"check":"not_checked","note":"no BAM","construct":null},"#;
    let unknown = r#""cdna":{"check":"checked","note":"","construct":null},"#;
    let flagged = r#""cdna":{"check":"flagged","note":"check the reads","construct":null},"#;
    let none = "the summary holds no read check of this hit";
    let unread = "the read-check table cannot be read";
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let mut facts_without = Vec::new();
    for (index, (cdna, section, status, reason)) in [
        (clear, "", "clear", None),
        (no_bam, "", "not_checked", Some("no BAM")),
        (unknown, "", "not_checked", Some(none)),
        ("", "", "not_checked", Some(none)),
        ("", unread, "not_checked", Some(unread)),
        (flagged, "", "flagged", Some("check the reads")),
    ]
    .into_iter()
    .enumerate()
    {
        let h = clean.replacen(
            "\"clinvar_condition\"",
            &format!("{cdna}\"clinvar_condition\""),
            1,
        );
        let mut sections = full_sections().replacen(&clean, &h, 1);
        if !section.is_empty() {
            let with = sections.replacen(
                "\"hits\":[",
                &format!("\"cdna_unread\":\"{section}\",\"hits\":["),
                1,
            );
            assert_ne!(with, sections);
            sections = with;
        }
        let (b, _) = run(&format!("read-check-{index}"), &sections);
        // OwnHealth's own schema takes the file in every state, under the
        // same version: v1 lets a producer add an optional field.
        assert_eq!(st(&b.doc, &["schema"]), "ownhealth.genome-facts/v1");
        assert_eq!(
            og_dev::schema::validate(&schema, &b.doc).unwrap(),
            Vec::<String>::new()
        );
        let mut f = facts(&b)
            .iter()
            .find(|f| {
                st(f, &["gene"]) == "CFTR"
                    && get(&arr(f, "variants")[0], &["pos"]) == Some(&Value::Int(117_300_000))
            })
            .cloned()
            .expect("the CFTR het fact");
        assert_eq!(st(&f, &["read_check", "status"]), status, "{index}");
        let given = get(&f, &["read_check", "reason"]).map(|_| st(&f, &["read_check", "reason"]));
        assert_eq!(given, reason, "{index}");
        if status != "flagged" {
            let Value::Object(m) = &mut f else {
                panic!("{f:?}")
            };
            m.shift_remove("read_check");
            facts_without.push(f);
        }
    }
    assert!(facts_without.windows(2).all(|w| w[0] == w[1]));
}

/// The evidence levels docs/ownhealth.md names: a ClinVar hit with 0
/// review stars (no assertion criteria) is E3, and a PharmCAT call in a
/// gene with no CPIC guideline (CYP3A4) is E2.
#[test]
fn a_zero_star_hit_is_e3_and_a_non_cpic_pgx_call_is_e2() {
    let one_star = hit(
        "chr7",
        117_300_004,
        "CFTR",
        "hom",
        "Likely pathogenic",
        1,
        None,
    );
    let zero_star = hit(
        "chr7",
        117_300_004,
        "CFTR",
        "hom",
        "Likely pathogenic",
        0,
        None,
    );
    let raw = full_sections().replacen(&one_star, &zero_star, 1);
    assert_ne!(raw, full_sections());
    let (b, _) = run("levels", &raw);
    let hom = cftr_at(&b, 117_300_004);
    assert_eq!(st(hom, &["category"]), "monogenic_pathogenic");
    assert_eq!(st(hom, &["evidence", "level"]), "E3", "0 stars");
    let cyp3a4 = fact(&b, "pgx", "CYP3A4");
    assert_eq!(cyp3a4.len(), 1);
    assert_eq!(
        st(cyp3a4[0], &["evidence", "level"]),
        "E2",
        "no CPIC guideline"
    );
    let doc = std::fs::read_to_string(repo().join("docs/ownhealth.md")).unwrap();
    assert!(
        doc.contains("E3 is a ClinVar hit with 0 review stars")
            && doc.contains("E2 also covers a PharmCAT call in a gene without a CPIC guideline"),
        "docs/ownhealth.md names both cases"
    );
}

#[test]
fn clinvar_condition_mismatches_are_held_with_a_review_reason() {
    let het = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None);
    let raw = full_sections().replacen(
        &het,
        &format!("{{\"condition_not_acmg\":true,{}", &het[1..]),
        1,
    );
    let (r, a) = snv(117_300_004);
    let apart = format!(
        r#""acmg_sf":{{"not_reported":[{{"gene":"CFTR","variant":"chr7:117300004 {r}>{a}","condition_not_acmg":true}}],"clinvar_hits":["#,
    );
    let sections = raw.replacen(r#""acmg_sf":{"clinvar_hits":["#, &apart, 1);
    let (b, _) = run("clinvar-condition-review", &sections);
    assert!(fact(&b, "carrier", "CFTR").is_empty());
    assert!(fact(&b, "monogenic_pathogenic", "CFTR").is_empty());
    for pos in ["117300000", "117300004"] {
        assert!(
            b.warnings.iter().any(|w| {
                w.contains(pos) && w.contains("review") && w.contains("ClinVar condition")
            }),
            "{pos}: {:?}",
            b.warnings
        );
    }
    assert_eq!(st(coverage(&b, "CFTR")[0], &["state"]), "partial");
    assert_eq!(fact(&b, "acmg_sf", "BRCA2").len(), 1);
}

/// The lock of an APOE result says nothing about it: an e3/e3 and an
/// e3/e4 result carry the same id and the same sensitivity, level and
/// reason, so a reader who sees only the lock cannot tell e4 is there.
#[test]
fn the_apoe_lock_is_the_same_with_or_without_e4() {
    let (e4, _) = run("apoe-e4", &full_sections());
    let no_e4 = full_sections()
        .replace(
            r#"{"rsid":"rs429358","genotype":"T/C","status":"called"}"#,
            r#"{"rsid":"rs429358","genotype":"T/T","status":"called"}"#,
        )
        .replace(
            r#""genotype":"e3/e4","status":"called","reading":"One e4.""#,
            r#""genotype":"e3/e3","status":"called","reading":"No e4.""#,
        );
    let (e3, _) = run("apoe-e3", &no_e4);
    let (a, b) = (
        fact(&e4, "risk_marker", "APOE")[0],
        fact(&e3, "risk_marker", "APOE")[0],
    );
    assert_eq!(st(a, &["value", "haplotype"]), "e3/e4");
    assert_eq!(st(b, &["value", "haplotype"]), "e3/e3");
    assert_eq!(get(a, &["id"]), get(b, &["id"]));
    assert_eq!(get(a, &["sensitivity"]), get(b, &["sensitivity"]));
    assert_eq!(st(a, &["sensitivity", "reason"]), "APOE result");
}

#[test]
fn sensitive_and_adult_onset_follow_ownhealth_and_stay_in_its_spans() {
    let (b, _) = run("sensitivity", &full_sections());
    let p = panels();
    let brca2 = fact(&b, "acmg_sf", "BRCA2")[0];
    assert_eq!(st(brca2, &["sensitivity", "level"]), "sensitive");
    assert_eq!(st(brca2, &["sensitivity", "reason"]), "acmg_sf_cancer");
    assert_eq!(
        st(
            fact(&b, "risk_marker", "APOE")[0],
            &["sensitivity", "level"]
        ),
        "adult_onset"
    );
    let alz = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000334")
        .unwrap();
    assert_eq!(st(alz, &["sensitivity", "level"]), "adult_onset");
    assert_eq!(
        st(fact(&b, "pgx", "CYP2C19")[0], &["sensitivity", "level"]),
        "normal"
    );
    // Importer rule 9: what a sensitive or carrier fact cites lies in OwnHealth's spans.
    for f in facts(&b) {
        let sensitive = st(f, &["sensitivity", "level"]) != "normal";
        for v in arr(f, "variants") {
            let pos = match get(v, &["pos"]) {
                Some(Value::Int(n)) => *n as u64,
                _ => 0,
            };
            if sensitive {
                assert!(p.in_sensitive_span(st(v, &["chrom"]), pos), "{f:?}");
            }
            if st(f, &["category"]) == "carrier" {
                assert!(p.in_carrier_span(st(v, &["chrom"]), pos), "{f:?}");
            }
        }
    }
}

#[test]
fn pgx_calls_carry_terms_and_guidance_and_cyp2d6_its_caller() {
    let (b, _) = run("pgx", &full_sections());
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*38/*38");
    let drugs: Vec<(&str, &str)> = arr(c19, "drug_guidance")
        .iter()
        .map(|g| (st(g, &["drug"]), st(g, &["source"])))
        .collect();
    assert!(drugs.contains(&("clopidogrel", "CPIC")), "{drugs:?}");
    // One-site genes: PharmCAT's label becomes a term; a phenotype that is not one is left out.
    assert_eq!(
        st(fact(&b, "pgx", "ABCG2")[0], &["value", "diplotype"]),
        "rs2231142 G/G"
    );
    let vk = fact(&b, "pgx", "VKORC1")[0];
    assert_eq!(st(vk, &["value", "diplotype"]), "rs9923231 C/C");
    // "-1639 GG" is spelled as the term the importer reads.
    assert_eq!(st(vk, &["value", "phenotype"]), "-1639 G/G");
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*3/*4");
    assert_eq!(st(d6, &["confidence", "level"]), "medium", "one caller");
    assert!(fact(&b, "pgx", "DPYD").is_empty(), "not called: no fact");
    assert!(fact(&b, "pgx", "HLA-B").is_empty(), "HLA comes from T1K");
    for f in facts(&b).iter().filter(|f| st(f, &["category"]) == "pgx") {
        let gene = st(f, &["gene"]);
        for k in ["diplotype", "phenotype"] {
            if let Some(Value::Str(t)) = get(f, &["value", k]) {
                assert!(term_ok(t, Some(gene)), "{gene} {k} {t}");
            }
        }
    }
}

/// A PGx call step 27 marked as genotyping array data (or of unknown
/// source) is exported at low confidence with the array note as its basis
/// and first limitation, beside its drug guidance; the file still
/// validates, and the same call without the mark keeps high confidence.
#[test]
fn pgx_calls_from_array_data_are_low_confidence_with_the_array_note() {
    let plain_row = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let review = "Genotyping array call. Confirm with clinical testing";
    for (name, source, note) in [
        ("pgx-array", "genotyping array", review),
        (
            "pgx-unknown",
            "unknown",
            og_summary::collect::pgx::UNKNOWN_SOURCE_REVIEW,
        ),
    ] {
        let all = full_sections();
        assert!(all.contains(plain_row), "the fixture has the CYP2C19 row");
        let marked = all.replace(
            plain_row,
            &plain_row.replace(
                r#""status":"normal"}"#,
                &format!(r#""status":"normal","call_source":"{source}"}}"#),
            ),
        );
        let (b, _) = run(name, &marked);
        let c19 = fact(&b, "pgx", "CYP2C19")[0];
        assert_eq!(st(c19, &["confidence", "level"]), "low", "{name}");
        assert!(
            st(c19, &["confidence", "basis"]).starts_with(&format!("{note}; ")),
            "{name}: basis keeps note and underlying basis: {}",
            st(c19, &["confidence", "basis"])
        );
        assert_eq!(
            arr(c19, "limitations").first(),
            Some(&Value::Str(format!("{note}."))),
            "{name}: the first limitation is the note"
        );
        assert!(
            !arr(c19, "drug_guidance").is_empty(),
            "{name}: the guidance stays, with the note beside it"
        );
        let schema_text =
            std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
        let schema = json::loads(&schema_text).unwrap();
        let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
        assert!(errors.is_empty(), "{name}: {errors:?}");
    }
    // Control: the unmarked call.
    let (b, _) = run("pgx-unmarked", &full_sections());
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["confidence", "level"]), "high");
    assert!(
        !arr(c19, "limitations")
            .iter()
            .any(|l| matches!(l, Value::Str(t) if t.contains(review))),
        "control: no array note without the mark"
    );
}

#[test]
fn hla_prs_and_lpa() {
    let (b, _) = run("other", &full_sections());
    let hla = fact(&b, "hla", "HLA-B");
    let present: Vec<(&str, Option<&Value>)> = hla
        .iter()
        .map(|f| (st(f, &["value", "marker"]), get(f, &["value", "present"])))
        .collect();
    assert_eq!(
        present,
        [
            ("HLA-B*57:01", Some(&Value::Bool(false))),
            ("HLA-B*58:01", Some(&Value::Bool(true)))
        ],
        "drug alleles typed; not determined and disease alleles left out"
    );
    assert!(
        fact(&b, "hla", "HLA-A").is_empty(),
        "A*31:01 was not determined"
    );
    let prs: Vec<&str> = facts(&b)
        .iter()
        .filter(|f| st(f, &["category"]) == "prs")
        .map(|f| st(f, &["value", "pgs_id"]))
        .collect();
    assert_eq!(
        prs,
        ["PGS000018", "PGS000334"],
        "a score without a percentile is left out"
    );
    let cad = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000018")
        .unwrap();
    assert_eq!(
        get(cad, &["value", "matched_pct"]),
        Some(&Value::Float(95.0))
    );
    assert_eq!(st(cad, &["confidence", "level"]), "medium");
    assert!(
        !st(cad, &["confidence", "basis"]).contains("low confidence"),
        "{cad:?}"
    );
    assert_eq!(
        st(cad, &["confidence", "basis"]),
        "matched 95% of the score's variants; EUR: a published OR/HR for this group is shown"
    );
    assert_eq!(
        get(cad, &["value", "effect_evaluated_in"]),
        get(cad, &["value", "evaluated_in"])
    );
    assert_eq!(
        st(fact(&b, "risk_marker", "LPA")[0], &["evidence", "level"]),
        "E2"
    );
}

/// Step 25's `evaluated_in` lists only the groups with a published OR/HR
/// the report prints. A score with none for the person's group (one the
/// PGS Catalog evaluated by R2 or AUC alone) is no score that was never
/// evaluated there: the basis says what was tested.
#[test]
fn a_score_with_no_published_or_hr_is_not_called_unevaluated() {
    let row = r#""percentile":"40.2","group":"EUR","evaluated_in":["EUR"]"#;
    let sections = full_sections();
    assert_eq!(sections.matches(row).count(), 1);
    let (b, _) = run(
        "prs-effect",
        &sections.replace(
            row,
            r#""percentile":"40.2","group":"EUR","evaluated_in":[]"#,
        ),
    );
    let ad = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000334")
        .unwrap();
    let basis = st(ad, &["confidence", "basis"]);
    assert_eq!(
        basis,
        "matched 80% of the score's variants; EUR: a published OR/HR for this group is not shown"
    );
    assert!(!basis.contains("evaluated in"), "{basis}");
    assert_eq!(st(ad, &["confidence", "level"]), "low");
    assert_eq!(
        get(ad, &["value", "effect_evaluated_in"]),
        Some(&Value::Array(Vec::new()))
    );
}

/// A low-confidence match to the reference group (pgsc_calc's flag, or a
/// sample between two groups) makes every percentile low confidence, with
/// the reason in the basis and the limitations, however many of the
/// score's variants matched.
#[test]
fn a_low_confidence_reference_group_makes_the_percentile_low() {
    let low = full_sections().replace(
        r#"_prs_summary.tsv","data":{"scores":["#,
        r#"_prs_summary.tsv","data":{"ancestry":{"population":"EUR","panel":"HGDP+1kGP","low_confidence":"True"},"scores":["#,
    );
    assert_ne!(
        low,
        full_sections(),
        "the fixture gained the ancestry block"
    );
    let (b, _) = run("prs-low-match", &low);
    let cad = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000018")
        .unwrap();
    assert_eq!(
        get(cad, &["value", "matched_pct"]),
        Some(&Value::Float(95.0))
    );
    assert_eq!(st(cad, &["confidence", "level"]), "low", "{cad:?}");
    assert!(
        st(cad, &["confidence", "basis"])
            .ends_with("the reference-group assignment is low confidence"),
        "{cad:?}"
    );
    assert!(
        arr(cad, "limitations")
            .iter()
            .any(|l| l == &Value::Str("The match to the EUR reference group is low confidence, so the percentile may rank you among the wrong group.".into())),
        "{cad:?}"
    );
}

#[test]
fn coverage_names_every_panel_gene_once_with_its_state() {
    let (b, _) = run("coverage", &full_sections());
    let p = panels();
    let ids: Vec<&str> = arr(&b.doc, "coverage")
        .iter()
        .map(|c| st(c, &["id"]))
        .collect();
    let mut want: Vec<&str> = p.acmg.iter().map(|(g, _)| g.as_str()).collect();
    want.extend(p.cpic.iter().map(String::as_str));
    want.extend(p.carrier.iter().map(|c| c.span.gene.as_str()));
    for g in &want {
        assert_eq!(ids.iter().filter(|i| *i == g).count(), 1, "{g}");
    }
    let one = |g: &str| coverage(&b, g)[0];
    let pms2 = one("PMS2");
    assert_eq!(
        (
            st(pms2, &["panel"]),
            st(pms2, &["state"]),
            st(pms2, &["reason"])
        ),
        ("acmg_sf_v3.3", "partial", "paralog")
    );
    assert_eq!(get(pms2, &["fraction_callable"]), Some(&Value::Float(0.81)));
    assert_eq!(st(one("DPYD"), &["reason"]), "required_positions_missing");
    assert_eq!(st(one("CYP2D6"), &["state"]), "partial");
    assert_eq!(
        st(one("COMT"), &["reason"]),
        "not_run",
        "PharmCAT does not call COMT"
    );
    // A call the file leaves out makes its gene partial, never "assessed".
    let hla_a = one("HLA-A");
    assert_eq!(
        (st(hla_a, &["state"]), st(hla_a, &["reason"])),
        ("partial", "other")
    );
    assert!(st(hla_a, &["note"]).contains("HLA-A*31:01"), "{hla_a:?}");
    let brca2 = one("BRCA2");
    assert_eq!(st(brca2, &["state"]), "partial");
    assert!(st(brca2, &["note"]).contains("chr13:1000000"), "{brca2:?}");
    assert!(st(one("CFTR"), &["note"]).contains("117300008"));
    let nameless = one("chr2:1000");
    assert_eq!(
        (st(nameless, &["scope"]), st(nameless, &["state"])),
        ("locus", "partial")
    );
    assert_eq!(st(one("BRCA1"), &["state"]), "assessed");
    assert_eq!(st(one("MT-RNR1"), &["state"]), "assessed");
    assert_eq!(
        (st(one("OR4F5"), &["panel"]), st(one("OR4F5"), &["state"])),
        ("callability", "not_assessed")
    );
    assert_eq!(st(one("GSTT1"), &["reason"]), "other");
    // Every gene with a PGx or HLA call has a row, never "not assessed"
    // beside its call: CYP3A4 is on no panel.
    for f in facts(&b) {
        if matches!(st(f, &["category"]), "pgx" | "hla") {
            let g = st(f, &["gene"]);
            assert_eq!(coverage(&b, g).len(), 1, "{g}");
            assert_ne!(st(one(g), &["state"]), "not_assessed", "{g}");
        }
    }
    let cyp3a4 = one("CYP3A4");
    assert_eq!(
        (st(cyp3a4, &["panel"]), st(cyp3a4, &["state"])),
        ("other", "assessed")
    );
}

#[test]
fn a_section_the_run_did_not_do_is_not_assessed_never_negative() {
    let (b, _) = run(
        "missing",
        r#""read_count":{"state":"ok","data":{}},"clinvar":{"state":"missing","data":{}},"prs":{"state":"missing","data":{}}"#,
    );
    assert!(facts(&b).is_empty(), "{:?}", facts(&b));
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    assert_eq!(st(coverage(&b, "CYP2C19")[0], &["reason"]), "not_run");
    for id in ["APOE", "LPA", "prs", "callability"] {
        assert_eq!(st(coverage(&b, id)[0], &["state"]), "not_assessed", "{id}");
    }
}

#[test]
fn files_and_provenance() {
    let (b, _) = run("files", &full_sections());
    let files = arr(&b.doc, "files");
    assert_eq!(
        files.len(),
        1,
        "the gVCF has no index here, so it is not listed"
    );
    assert_eq!(st(&files[0], &["role"]), "calls_vcf");
    assert_eq!(st(&files[0], &["sha256"]), sha256_hex(b"calls"));
    assert_eq!(st(&files[0], &["index_sha256"]), sha256_hex(b"calls index"));
    assert_eq!(
        st(&b.doc, &["provenance", "generated_utc"]),
        "2026-10-01T09:15:00Z"
    );
    assert_eq!(st(&b.doc, &["provenance", "version"]), "1.4.2");
    assert_eq!(
        st(&b.doc, &["provenance", "db_versions", "clinvar"]),
        "2026-09-28"
    );
    assert_eq!(st(&b.doc, &["subject", "declared_sex"]), "female");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn the_file_validates_against_ownhealths_schema() {
    let (b, _) = run("schema", &full_sections());
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // A positive control: the same document with one fact id broken.
    let mut bad = b.doc.clone();
    if let Value::Object(m) = &mut bad
        && let Some(Value::Array(f)) = m.get_mut("facts")
        && let Value::Object(first) = &mut f[0]
    {
        first.insert("id".into(), Value::Str("f_nothex".into()));
    }
    assert_eq!(og_dev::schema::validate(&schema, &bad).unwrap().len(), 1);
}

#[test]
fn the_vendored_files_are_ownhealths_byte_for_byte() {
    let dir = repo().join("assets/ownhealth");
    let table = std::fs::read_to_string(dir.join("VENDORED.tsv")).unwrap();
    let mut n = 0;
    for line in table.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        let bytes = std::fs::read(dir.join(c[0])).unwrap();
        assert_eq!(sha256_hex(&bytes), c[3], "{}", c[0]);
        n += 1;
    }
    assert_eq!(n, 2);
}

#[test]
fn pgx_and_hla_facts_carry_their_call_state() {
    let (b, _) = run("call-state", &full_sections());
    let state = |gene: &str| -> String {
        let f = fact(&b, "pgx", gene);
        assert_eq!(f.len(), 1, "{gene}");
        st(f[0], &["value", "call_state"]).to_owned()
    };
    // PharmCAT's reference alleles: Reference, *38 for CYP2C19, rsN reference (X).
    assert_eq!(state("CACNA1S"), "ref");
    assert_eq!(state("CYP2C19"), "ref");
    assert_eq!(state("ABCG2"), "ref");
    assert_eq!(state("VKORC1"), "ref");
    assert_eq!(state("CYP2D6"), "alt", "*3/*4");
    // A call whose words OwnHealth does not read is kept with its call_state.
    assert_eq!(state("MT-RNR1"), "ref");
    let mt = fact(&b, "pgx", "MT-RNR1")[0];
    assert!(
        get(mt, &["value", "diplotype"]).is_none() && get(mt, &["value", "phenotype"]).is_none()
    );
    // A one-site gene cites its site, which OwnHealth reads the call from.
    let vk = arr(fact(&b, "pgx", "VKORC1")[0], "variants");
    assert_eq!(vk.len(), 1);
    assert_eq!(
        (
            st(&vk[0], &["rsid"]),
            st(&vk[0], &["genotype", "call_state"]),
            st(&vk[0], &["genotype", "gt"])
        ),
        ("rs9923231", "ref", "0/0")
    );
    assert!(st(&vk[0], &["vrs_id"]).starts_with("ga4gh:VA."));
    assert!(arr(fact(&b, "pgx", "CYP2C19")[0], "variants").is_empty());
    // PharmCAT's placeholder phenotype is no phenotype: the call keeps its
    // call_state, and the summary does not show the word.
    let ifnl3 = fact(&b, "pgx", "IFNL3")[0];
    assert_eq!(state("IFNL3"), "ref");
    assert!(get(ifnl3, &["value", "phenotype"]).is_none());
    assert!(
        !st(ifnl3, &["summary"]).contains("n/a"),
        "{}",
        st(ifnl3, &["summary"])
    );
    let hla: Vec<(&str, &str)> = fact(&b, "hla", "HLA-B")
        .iter()
        .map(|f| (st(f, &["value", "marker"]), st(f, &["value", "call_state"])))
        .collect();
    assert_eq!(hla, [("HLA-B*57:01", "ref"), ("HLA-B*58:01", "alt")]);
    // PharmCAT 3.4.0: NAT2's reference is *1; *4 carries rs1208 A.
    assert_eq!(og_facts::build::pgx_call_state("NAT2", "*4/*4"), "alt");
    assert_eq!(og_facts::build::pgx_call_state("NAT2", "*1/*1"), "ref");
    assert_eq!(og_facts::build::pgx_call_state("TPMT", "*1/*3A"), "alt");
    assert_eq!(
        og_facts::build::pgx_call_state("TPMT", "*1/Unknown"),
        "no_call"
    );
}

/// The sections of `full_sections` with `name`'s replaced by `with`, or
/// dropped when `with` is empty.
fn swap(name: &str, with: &str) -> String {
    let all = full_sections();
    let key = format!("\"{name}\":{{\"state\"");
    let at = all.find(&key).unwrap_or_else(|| panic!("{name}"));
    // The section runs to the comma before the next top-level key, or the end.
    let rest = &all[at..];
    let mut depth = 0i32;
    let mut end = rest.len();
    for (i, c) in rest.char_indices() {
        match c {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    end = i + 1;
                    break;
                }
            }
            _ => {}
        }
    }
    let tail = rest[end..]
        .trim_start()
        .strip_prefix(',')
        .unwrap_or(&rest[end..]);
    let head = all[..at].trim_end();
    match (with.is_empty(), tail.trim().is_empty()) {
        (true, true) => head.trim_end_matches(',').to_owned(),
        (true, false) => format!("{head}{tail}"),
        (false, true) => format!("{head}{with}"),
        (false, false) => format!("{head}{with},{tail}"),
    }
}

#[test]
fn a_gene_is_assessed_only_with_evidence_that_it_was_read() {
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":0.11}}"#,
    );
    let (b, _) = run("low-depth", &low);
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "low_depth")
    );
    assert!(st(brca1, &["note"]).contains("0.11"), "{brca1:?}");
    let (b, _) = run("no-callability", &swap("callability", ""));
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    // Callability ran but the coverage step gave no mean depth: not proven either.
    let (b, _) = run(
        "no-depth",
        &swap("coverage", r#""coverage":{"state":"ok","data":{}}"#),
    );
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    assert!(st(brca1, &["note"]).contains("mean depth"), "{brca1:?}");
    let (b, _) = run("read", &full_sections());
    assert_eq!(st(coverage(&b, "BRCA1")[0], &["state"]), "assessed");
    // This summary is from before step 16b measured TP53: only the mean depth
    // stands for it, and its row says so.
    let tp53 = coverage(&b, "TP53")[0];
    assert_eq!(st(tp53, &["state"]), "assessed");
    let limit = "not necessarily read well";
    assert!(st(tp53, &["note"]).contains(limit), "{tp53:?}");
    // A gene with a PGx side keeps the limit: on both lists with its call
    // (CACNA1S) or without one (RYR1).
    for gene in ["CACNA1S", "RYR1"] {
        let row = coverage(&b, gene)[0];
        assert!(st(row, &["note"]).contains(limit), "{gene}: {row:?}");
    }
    // PTEN is in the catalogue and step 16b did not list it as unread.
    let pten = coverage(&b, "PTEN")[0];
    assert_eq!(
        (st(pten, &["state"]), st(pten, &["note"])),
        ("assessed", "")
    );
}

/// The report's QC caveat (og-render's COVERAGE_NOTE), as its source holds it.
fn coverage_note() -> String {
    let src = std::fs::read_to_string(repo().join("rust/crates/og-render/src/notes.rs")).unwrap();
    let start = src.find("pub const COVERAGE_NOTE: &str = \"").unwrap();
    let body = &src[start..];
    let body = &body[body.find('"').unwrap() + 1..];
    let body = &body[..body.find("\";").unwrap()];
    // A backslash at a line end drops the newline and the next line's indent.
    body.split("\\\n")
        .map(str::trim_start)
        .collect::<Vec<_>>()
        .concat()
}

#[test]
fn a_gene_off_the_callability_catalogue_carries_the_reports_coverage_scope() {
    let (b, _) = run("read-scope", &full_sections());
    let note = st(coverage(&b, "TP53")[0], &["note"]).to_owned();
    let report = coverage_note();
    for part in [
        "checks only a catalog of hard-to-read genes (assets/callability_genes.tsv); other genes are not checked one by one",
        "not necessarily read well",
    ] {
        assert!(
            report.contains(part),
            "COVERAGE_NOTE lost {part:?}: {report}"
        );
        assert!(note.contains(part), "the TP53 row lost {part:?}: {note}");
    }
}

/// Step 16b's callability section as the collector writes it, for a run whose
/// tables hold the genes `measured` keeps, with the share of each gene's body
/// and of each coding exon at 10x.
fn step_16b(dir: &Path, measured: impl Fn(&str) -> bool, share: impl Fn(&str) -> f64) -> String {
    use og_summary::collect::sections::{Callability, Data, read_catalog, read_exon_catalog};
    let assets = repo().join("assets");
    let assets = assets.to_str().unwrap();
    let catalog = read_catalog(assets).unwrap();
    let mut genes = String::from("#chrom\tstart\tend\tregion\t10X\n");
    let mut exons = genes.clone();
    for r in catalog
        .iter()
        .filter(|r| r.start != "." && measured(&r.gene))
    {
        let bases = (share(&r.gene) * 10_000.0) as i64;
        genes += &format!("{}\t0\t10000\t{}\t{bases}\n", r.chrom, r.gene);
    }
    for x in read_exon_catalog(assets).unwrap().unwrap() {
        if measured(&x.gene) {
            let bases = (share(&x.exon) * (x.end - x.start) as f64) as i128;
            exons += &format!("{}\t{}\t{}\t{}\t{bases}\n", x.chrom, x.start, x.end, x.exon);
        }
    }
    let table = dir.join("S_callability.bed.gz");
    std::fs::write(&table, genes).unwrap();
    std::fs::write(dir.join("S_callability_exons.bed.gz"), exons).unwrap();
    let call = Callability::read(&catalog, table.to_str().unwrap()).unwrap();
    json::dumps(&Data::Callability(call).to_json(), &json::Dump::default()).unwrap()
}

/// A 30x genome whose reads miss coding exons of TP53, BRCA2 and MLH1. Until
/// step 16b measured them, the mean depth alone made all three "assessed";
/// now each states its measured gap, and LDLR, read in full, stays assessed
/// with nothing to add.
#[test]
fn an_unread_clinical_gene_is_not_assessed_on_the_mean_depth() {
    use og_facts::build::{Basis, GapReason, GeneAssessment, gene_assessment};
    let panel: Vec<String> =
        og_summary::collect::sections::read_catalog(repo().join("assets").to_str().unwrap())
            .unwrap()
            .into_iter()
            .filter(|r| r.reasons == "clinical_panel")
            .map(|r| r.gene)
            .collect();
    let share = |name: &str| match name {
        "TP53" => 0.97,
        "TP53:exon5" => 0.0,
        "BRCA2" => 0.42,
        "BRCA2:exon11" => 0.08,
        x if x == "MLH1" || x.starts_with("MLH1:") => 0.0,
        _ => 1.0,
    };
    let run = |name: &str, call: &dyn Fn(&Path) -> String| {
        let dir = folder(name, "");
        let sections = format!(
            r#""coverage":{{"state":"ok","data":{{"mean_depth":30.0}}}},
               "clinvar":{{"state":"ok","data":{{"hits":[]}}}},
               "annotsv":{{"state":"ok","source":"annotsv/{SAMPLE}_sv_class4_5_checked.tsv","data":{{"count":0,"rows":[],"downgraded":[],"consensus":null}}}},
               "callability":{{"state":"ok","data":{}}}"#,
            call(&dir)
        );
        let autosomes: Vec<String> = (1..=22).map(|n| format!("\"chr{n}\"")).collect();
        let summary = format!(
            r#"{{"scope":{{"autosomes":[{}],"chrx":true,"intervals":null,"partial":false}},"sections":{{{sections}}}}}"#,
            autosomes.join(",")
        );
        let summary = json::loads(&summary).unwrap();
        let dir = folder(name, &sections);
        (
            build(SAMPLE, &dir, &panels(), &mut genome()).unwrap(),
            summary,
        )
    };

    // The same reads, in the tables of a step 16b that did not measure them.
    let (before, saved) = run("panel-before", &|dir| {
        step_16b(dir, |g| !panel.iter().any(|p| p == g), share)
    });
    for gene in ["TP53", "BRCA2", "MLH1", "LDLR"] {
        let row = coverage(&before, gene)[0];
        assert_eq!(st(row, &["state"]), "assessed", "{gene}: {row:?}");
        assert!(
            st(row, &["note"]).contains("assessed on mean depth only"),
            "{gene}: {row:?}"
        );
        assert!(
            matches!(
                gene_assessment(&saved, gene),
                GeneAssessment::Partial(GapReason::NotMeasured)
            ),
            "{gene}"
        );
    }

    let (now, saved) = run("panel-now", &|dir| step_16b(dir, |_| true, share));
    for (gene, state, fraction, gap) in [
        (
            "TP53",
            "partial",
            0.97,
            "97.0% of the gene had 10 or more reads of mapping quality 20 or more. \
             Exon TP53:exon5 was not read (0.0% callable)",
        ),
        (
            "BRCA2",
            "partial",
            0.42,
            "42.0% of the gene had 10 or more reads of mapping quality 20 or more. \
             Exon BRCA2:exon11 was not read (8.0% callable)",
        ),
        (
            "MLH1",
            "not_assessed",
            0.0,
            "0.0% of the gene had 10 or more reads of mapping quality 20 or more. \
             Exon MLH1:exon1 was not read (0.0% callable)",
        ),
    ] {
        let row = coverage(&now, gene)[0];
        assert_eq!(
            (
                st(row, &["panel"]),
                st(row, &["state"]),
                st(row, &["reason"]),
                st(row, &["note"])
            ),
            ("acmg_sf_v3.3", state, "low_depth", gap),
            "{gene}"
        );
        assert_eq!(
            get(row, &["fraction_callable"]),
            Some(&Value::Float(fraction)),
            "{gene}"
        );
        assert!(
            matches!(
                gene_assessment(&saved, gene),
                GeneAssessment::NotAssessed(GapReason::NotRead)
            ),
            "{gene}"
        );
    }
    let ldlr = coverage(&now, "LDLR")[0];
    assert_eq!(
        (st(ldlr, &["state"]), st(ldlr, &["note"])),
        ("assessed", "")
    );
    assert!(matches!(
        gene_assessment(&saved, "LDLR"),
        GeneAssessment::Assessed(w) if w.basis() == Basis::Measured
    ));
    // A carrier gene that no step 16b table holds keeps the mean-depth limit,
    // which now names what is measured.
    let other = panels()
        .carrier
        .iter()
        .map(|c| c.span.gene.clone())
        .find(|g| st(coverage(&now, g)[0], &["note"]).contains("mean depth only"))
        .unwrap();
    assert!(
        st(coverage(&now, &other)[0], &["note"]).contains("hard-to-read, ACMG SF and CPIC genes"),
        "{other}"
    );
    let ids = |b: &Built| -> Vec<String> {
        arr(&b.doc, "coverage")
            .iter()
            .map(|c| st(c, &["id"]).to_owned())
            .collect()
    };
    assert_eq!(ids(&before), ids(&now), "the map names the same genes");

    // A run that measured the panel and has no result for a gene of it, or no
    // coding exon, cannot call it assessed.
    for (name, from, to, note) in [
        (
            "panel-hole",
            r#"{"gene": "LDLR", "exons": 18}"#,
            r#"{"gene": "LDLR", "exons": 0}"#,
            "has no result for this gene",
        ),
        (
            "panel-exon-gone",
            r#"{"gene": "LDLR", "exons": 18}"#,
            r#"{"gene": "LDLR", "exons": 17}"#,
            "has no result for this gene",
        ),
        (
            "panel-malformed",
            r#""clinical_panel": {"read": ["#,
            r#""clinical_panel": {"was": ["#,
            "could not be verified",
        ),
    ] {
        let (b, _) = run(name, &|dir| {
            let data = step_16b(dir, |_| true, share);
            assert!(data.contains(from), "{from}");
            data.replacen(from, to, 1)
        });
        let ldlr = coverage(&b, "LDLR")[0];
        assert_ne!(st(ldlr, &["state"]), "assessed", "{name}");
        assert!(st(ldlr, &["note"]).contains(note), "{name}: {ldlr:?}");
    }
}

/// Step 16b's result shows that a gene was read only when it is this run's and
/// holds that gene. TP53 with 9 of its 10 coding exons measured, an exon table
/// from an earlier run, a result that could not be read and a list without
/// CYP2C19 each leave a gap, on a genome as on an exome. PharmCAT's call of
/// CYP2C19 stands on its sites and hides none of them, and the answer for the
/// gene alone agrees.
#[test]
fn a_gap_in_the_gene_callability_result_is_never_assessed() {
    use og_facts::build::{GapReason, GeneAssessment, gene_assessment};
    let run = |name: &str, edit: &dyn Fn(&str) -> String, older: bool| {
        let data = step_16b(&folder(name, ""), |_| true, |_| 1.0);
        let mut sections = format!(
            r#""coverage":{{"state":"ok","data":{{"mean_depth":30.0}}}},
               "clinvar":{{"state":"ok","data":{{"hits":[]}}}},
               "pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
               "cpic":{{"state":"ok","source":"cpic/{SAMPLE}_phenotypes.tsv","data":{{"undocumented_checked":true,"genes":[
                   {{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}}]}}}},
               "annotsv":{{"state":"ok","source":"annotsv/{SAMPLE}_sv_class4_5_checked.tsv","data":{{"count":0,"rows":[],"downgraded":[],"consensus":null}}}},
               "callability":{}"#,
            edit(&format!(r#"{{"state":"ok","data":{data}}}"#))
        );
        if older {
            sections = with_older(
                &sections,
                "callability",
                &format!("mosdepth/{SAMPLE}_callability_exons.bed.gz"),
            );
        }
        let autosomes: Vec<String> = (1..=22).map(|n| format!("\"chr{n}\"")).collect();
        let summary = format!(
            r#"{{"scope":{{"autosomes":[{}],"chrx":true,"intervals":null,"partial":false}},"sections":{{{sections}}}}}"#,
            autosomes.join(",")
        );
        (
            build(SAMPLE, &folder(name, &sections), &panels(), &mut genome()).unwrap(),
            json::loads(&summary).unwrap(),
        )
    };
    let cut = |from: &'static str, to: &'static str| {
        move |s: &str| {
            assert_eq!(s.matches(from).count(), 1, "{from}");
            s.replace(from, to)
        }
    };
    let state = |b: &Built, gene: &str| {
        let row = coverage(b, gene)[0];
        (
            st(row, &["state"]).to_owned(),
            st(row, &["note"]).to_owned(),
        )
    };
    let same = |s: &str| s.to_owned();

    // The control: this run's own table, each exon read.
    let (b, saved) = run("gap-none", &same, false);
    for gene in ["TP53", "PMS2", "CYP2C19"] {
        assert_eq!(
            state(&b, gene),
            ("assessed".into(), String::new()),
            "{gene}"
        );
        let verdict = gene_assessment(&saved, gene);
        assert!(matches!(verdict, GeneAssessment::Assessed(_)), "{gene}");
    }

    let nine = cut(
        r#"{"gene": "TP53", "exons": 10}"#,
        r#"{"gene": "TP53", "exons": 9}"#,
    );
    let (b, saved) = run("gap-nine-exons", &nine, false);
    let (tp53, note) = state(&b, "TP53");
    assert_eq!(tp53, "partial");
    assert!(note.contains("has no result for this gene"), "{note}");
    assert!(matches!(
        gene_assessment(&saved, "TP53"),
        GeneAssessment::Partial(GapReason::NotMeasured)
    ));

    // An exon table an earlier run left beside this run's gene table.
    let (b, saved) = run("gap-older", &same, true);
    for (gene, want) in [
        ("TP53", "not_assessed"),
        ("PMS2", "not_assessed"),
        ("CYP2C19", "partial"),
    ] {
        let (got, note) = state(&b, gene);
        assert_eq!(got, want, "{gene}");
        assert!(note.contains("is from an earlier run"), "{gene}: {note}");
        assert!(
            matches!(
                gene_assessment(&saved, gene),
                GeneAssessment::NotAssessed(GapReason::NotMeasured)
            ),
            "{gene}"
        );
    }

    let no_cyp2c19 = |s: &str| {
        let at = s.find(r#"{"gene": "CYP2C19", "exons": "#).unwrap();
        let end = at + s[at..].find("}, ").unwrap() + 3;
        format!("{}{}", &s[..at], &s[end..])
    };
    let (b, saved) = run("gap-cyp2c19", &no_cyp2c19, false);
    let (got, note) = state(&b, "CYP2C19");
    assert_eq!(got, "partial");
    assert!(
        note.contains("the PGx call stands on the sites that define it")
            && note.contains("has no result for this gene"),
        "{note}"
    );
    assert!(matches!(
        gene_assessment(&saved, "CYP2C19"),
        GeneAssessment::Partial(GapReason::NotMeasured)
    ));
    assert_eq!(state(&b, "TP53").0, "assessed");

    // No result of this run: it is from an earlier one, the step failed, or the
    // section holds no data.
    for (name, section, why) in [
        (
            "gap-stale",
            r#"{"state":"stale","data":{"catalog_genes":2553,"not_read":[]}}"#,
            "is from an earlier run",
        ),
        ("gap-failed", r#"{"state":"failed","data":null}"#, "failed"),
        ("gap-null", r#"{"state":"ok","data":null}"#, "is empty"),
        ("gap-no-data", r#"{"state":"ok"}"#, "is empty"),
    ] {
        let (b, saved) = run(name, &|_| section.to_owned(), false);
        for (gene, want) in [("TP53", "not_assessed"), ("CYP2C19", "partial")] {
            let (got, note) = state(&b, gene);
            assert_eq!(got, want, "{name} {gene}");
            assert!(note.contains(why), "{name} {gene}: {note}");
            assert!(
                matches!(
                    gene_assessment(&saved, gene),
                    GeneAssessment::NotAssessed(GapReason::NotMeasured)
                ),
                "{name} {gene}"
            );
        }
    }

    let unreadable = |_: &str| {
        r#"{"state":"unreadable","note":"S_callability.bed.gz has no row for TP53"}"#.to_owned()
    };
    let (b, saved) = run("gap-unreadable", &unreadable, false);
    assert_eq!(state(&b, "TP53").0, "not_assessed");
    assert_eq!(state(&b, "CYP2C19").0, "partial");
    for gene in ["TP53", "CYP2C19"] {
        assert!(
            matches!(
                gene_assessment(&saved, gene),
                GeneAssessment::NotAssessed(GapReason::Unreadable("callability"))
            ),
            "{gene}"
        );
    }
}

/// Under 15x small-variant calls are less accurate, as both reports and
/// the live site warn. The depth floor of 10 is unchanged: 8x is not
/// assessed, 12x is assessed with the caveat on the row, and an exome's
/// on-target mean is named as such. 31.5x and a 60x exome carry no caveat.
#[test]
fn a_shallow_genome_s_assessed_genes_carry_the_small_variant_caveat() {
    let at = |name: &str, data: &str| {
        let (b, _) = run(
            name,
            &swap(
                "coverage",
                &format!(r#""coverage":{{"state":"ok","data":{data}}}"#),
            ),
        );
        coverage(&b, "BRCA1")[0].clone()
    };
    let row = at("depth-8", r#"{"mean_depth":8.0}"#);
    assert_eq!(
        (st(&row, &["state"]), st(&row, &["reason"])),
        ("not_assessed", "low_depth"),
        "{row:?}"
    );
    let row = at("depth-12", r#"{"mean_depth":12.0}"#);
    assert_eq!(st(&row, &["state"]), "assessed", "{row:?}");
    assert_eq!(
        st(&row, &["note"]),
        "assessed at a mean depth of 12.0x, under 15x, where small-variant calls (SNVs and small indels) are less accurate, so a negative result in this gene is weaker"
    );
    // Under the floor of a gene, the note gives the depth as measured.
    let row = at("depth-9-96", r#"{"mean_depth":9.96}"#);
    assert_eq!(st(&row, &["reason"]), "low_depth", "{row:?}");
    assert!(
        st(&row, &["note"]).contains("mean depth is 9.96, below the 10 reads"),
        "{row:?}"
    );
    // A mean just under the limit reads under it.
    let row = at("depth-14-96", r#"{"mean_depth":14.96}"#);
    assert!(
        st(&row, &["note"]).starts_with("assessed at a mean depth of 14.9x, under 15x"),
        "{row:?}"
    );
    // An exome's gene is partial for its structural variants, at any depth.
    let exome = ("partial", "sv_not_callable");
    let row = at("exome-12", r#"{"mean_depth":12.0,"on_target":true}"#);
    assert_eq!(
        (st(&row, &["state"]), st(&row, &["reason"])),
        exome,
        "{row:?}"
    );
    assert!(
        st(&row, &["note"]).contains("assessed at a mean on-target depth of 12.0x, under 15x"),
        "{row:?}"
    );
    for (name, data) in [
        ("depth-31", r#"{"mean_depth":31.5}"#),
        ("depth-15", r#"{"mean_depth":15.0}"#),
    ] {
        let row = at(name, data);
        assert_eq!(st(&row, &["state"]), "assessed", "{name}: {row:?}");
        assert!(get(&row, &["note"]).is_none(), "{name}: {row:?}");
    }
    let row = at("exome-60", r#"{"mean_depth":60.0,"on_target":true}"#);
    assert_eq!(
        (st(&row, &["state"]), st(&row, &["reason"])),
        exome,
        "{row:?}"
    );
    assert!(!st(&row, &["note"]).contains("small-variant"), "{row:?}");
}

#[test]
fn a_call_never_sits_beside_not_assessed_nor_assessed_with_an_allele_missing() {
    // Without step 16b, CACNA1S and RYR1 (on both the ACMG SF and CPIC
    // lists) take the screen's "not proven read" row; their PGx call makes
    // them partial, and the note keeps both parts.
    let (b, _) = run("call-no-callability", &swap("callability", ""));
    for f in facts(&b) {
        if matches!(st(f, &["category"]), "pgx" | "hla") {
            let g = st(f, &["gene"]);
            let row = coverage(&b, g)[0];
            assert!(
                matches!(st(row, &["state"]), "assessed" | "partial"),
                "{g}: {row:?}"
            );
        }
    }
    let cacna1s = coverage(&b, "CACNA1S")[0];
    assert_eq!(
        (st(cacna1s, &["state"]), st(cacna1s, &["reason"])),
        ("partial", "other")
    );
    let note = st(cacna1s, &["note"]);
    assert!(
        note.contains("PGx call") && note.contains("step 16b"),
        "{note}"
    );
    // PharmCAT could not call one allele: partial, on a panel gene and on a
    // gene no panel names.
    let one_unknown = full_sections()
        .replace(
            r#""gene":"CYP2C19","diplotype":"*38/*38""#,
            r#""gene":"CYP2C19","diplotype":"*38/Unknown""#,
        )
        .replace(
            r#""gene":"CYP3A4","diplotype":"*1/*1""#,
            r#""gene":"CYP3A4","diplotype":"*1/Unknown""#,
        );
    let (b, _) = run_with("call-one-unknown", &one_unknown, |dir| {
        for (gene, pair) in [("CYP2C19", "*38/Unknown"), ("CYP3A4", "*1/Unknown")] {
            report_call(
                dir,
                gene,
                &[report_diplotype(gene, pair, "Normal Metabolizer")],
            );
        }
    });
    for g in ["CYP2C19", "CYP3A4"] {
        assert_eq!(
            st(fact(&b, "pgx", g)[0], &["value", "call_state"]),
            "no_call"
        );
        let row = coverage(&b, g)[0];
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "other"),
            "{g}"
        );
        assert!(st(row, &["note"]).contains("one allele"), "{row:?}");
    }
}

#[test]
fn a_run_from_a_bam_has_reads_and_a_vcf_only_run_is_capped() {
    // No read count (alignment was skipped), but mosdepth and callability ran.
    let (b, _) = run("from-bam", &swap("read_count", ""));
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
    assert_eq!(
        st(cftr_at(&b, 117_300_000), &["confidence", "level"]),
        "high"
    );
    let vcf_only = swap("callability", "");
    let vcf_only = vcf_only
        .replace(r#""read_count":{"state":"ok","data":{}},"#, "")
        .replace(
            r#""coverage":{"state":"ok","data":{"mean_depth":31.5}},"#,
            "",
        );
    let (b, _) = run("vcf-only", &vcf_only);
    assert_eq!(st(&b.doc, &["assay", "type"]), "vcf_only");
    let cftr = cftr_at(&b, 117_300_000);
    assert_eq!(st(cftr, &["confidence", "level"]), "medium");
    assert!(st(cftr, &["confidence", "basis"]).contains("VCF given as input"));
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "low"
    );
    // Every other PharmCAT call is capped at medium too: no reads checked
    // the depth or quality at its defining sites.
    for gene in ["CYP2C19", "VKORC1"] {
        let p = fact(&b, "pgx", gene)[0];
        assert_eq!(st(p, &["confidence", "level"]), "medium", "{gene}: {p:?}");
        assert!(
            st(p, &["confidence", "basis"]).contains("VCF given as input"),
            "{gene}: {p:?}"
        );
    }
    assert_eq!(st(coverage(&b, "BRCA1")[0], &["state"]), "not_assessed");
}

#[test]
fn lpa_states_only_what_was_read() {
    let (b, _) = run("lpa", &full_sections());
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert_eq!(get(lpa, &["value", "risk_alleles"]), Some(&Value::Int(0)));
    assert!(!st(lpa, &["summary"]).contains("Measure"), "{lpa:?}");
    assert!(
        st(lpa, &["summary"]).contains("KIV-2 about 37 copies (95% interval 36.3 to 37.8)"),
        "{lpa:?}"
    );
    // Step 46 ran but read neither the KIV-2 count nor the sites (no traits table).
    let unread = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"not assessed","kiv2_copies":".","risk_alleles":0,"variants":[]}}"#,
    );
    let (b, _) = run("lpa-unread", &unread);
    assert!(fact(&b, "risk_marker", "LPA").is_empty());
    let row = coverage(&b, "LPA")[0];
    assert_eq!(
        (st(row, &["state"]), st(row, &["reason"])),
        ("not_assessed", "other")
    );
    // A saved summary may still count the C allele. Read the observed genotype.
    let c_only = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"not assessed","risk_alleles":2,"variants":[{"rsid":"rs3798220","genotype":"C/C","status":"called"}]}}"#,
    );
    let (b, _) = run("lpa-c-only", &c_only);
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(get(lpa, &["value", "risk_alleles"]).is_none(), "{lpa:?}");
    assert!(st(lpa, &["summary"]).contains("rs3798220 genotype observed"));
    assert!(!st(lpa, &["summary"]).contains("risk allele"));

    // The KIV-2 count without the traits table: no sites, no risk allele count.
    let kiv2 = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"estimated","kiv2_copies":"37.0","risk_alleles":0,"variants":[]}}"#,
    );
    let (b, _) = run("lpa-kiv2", &kiv2);
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(get(lpa, &["value", "risk_alleles"]).is_none(), "{lpa:?}");
    assert!(get(lpa, &["variants"]).is_none(), "{lpa:?}");
    // A site with no VRS identifier is not cited, and the coverage map says so.
    let mut p = panels();
    let rsid = p.lpa[0].rsid.clone();
    p.lpa[0].chrom = "chrUn".to_owned();
    let dir = folder("lpa-no-vrs", &full_sections());
    let b = build(SAMPLE, &dir, &p, &mut genome()).unwrap();
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(!format!("{:?}", get(lpa, &["variants"])).contains(&rsid));
    // The one site left keys the fact, as OwnHealth's importer recomputes it.
    let cited = arr(lpa, "variants");
    assert_eq!(cited.len(), 1, "{lpa:?}");
    assert_eq!(
        st(lpa, &["id"]),
        fact_id("risk_marker", "LPA", st(&cited[0], &["vrs_id"]))
    );
    let row = coverage(&b, "LPA")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains(&rsid), "{row:?}");
}

#[test]
fn cyp2d6_is_high_only_when_two_callers_agree() {
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let disagree = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*4","Cyrius":"*1/*1"},"agree":false,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"x","source":null},"probable":null}"#;
    // Cyrius and PyPGx disagree: PharmCAT's call and its guidance stay out,
    // and the gene is partial with a note that says why.
    let dir = folder_with("d6-disagree", &called, disagree);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    let row = coverage(&b, "CYP2D6")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains("Cyrius and PyPGx disagree"),
        "{row:?}"
    );
    // Two callers agree, but step 36 withheld the call (its depth check failed): no fact.
    let withheld = r#"{"calls":{"PharmCAT":"not called","pypgx":"*1/*1","Cyrius":"*1/*1"},"agree":true,
        "consensus":{"result":"indeterminate","passed_to_pharmcat":false,"reason":"the depth check failed","source":null},"probable":null}"#;
    let dir = folder_with("d6-withheld", &full_sections(), withheld);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    // The two read-level callers agree on another call than PharmCAT's (step
    // 07 read an older outside call): PharmCAT's call and its guidance stay
    // out, and the note says to rerun step 07.
    let other = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*2x2","Cyrius":"*1/*2x2"},"agree":true,
        "consensus":{"result":"*1/*2x2","passed_to_pharmcat":true,"reason":"x","source":null},"probable":null}"#;
    let dir = folder_with("d6-other", &called, other);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    let row = coverage(&b, "CYP2D6")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains("agree on *1/*2x2 instead"),
        "{row:?}"
    );
    assert!(st(row, &["note"]).contains("Rerun step 07"), "{row:?}");
    // Step 36 withheld its consensus (indeterminate): PharmCAT's own call
    // from the VCF stays, unconfirmed, as before.
    let unsure = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*1","Cyrius":"*1/*1"},"agree":true,
        "consensus":{"result":"indeterminate","passed_to_pharmcat":false,"reason":"the depth check failed","source":null},"probable":null}"#;
    let dir = folder_with("d6-unsure", &called, unsure);
    cyp2d6_report_pair(&dir, "*1/*4");
    cyp2d6_own_call(&dir);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["confidence", "level"]), "medium");
    assert_eq!(st(d6, &["value", "diplotype"]), "*1/*4");
    // The same call as an outside call of step 36, which the table no longer
    // stands behind: nothing verifies it, so it is left out, not kept at medium.
    let dir = folder_with("d6-unsure-outside", &called, unsure);
    cyp2d6_report_pair(&dir, "*1/*4");
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    assert!(
        st(coverage(&b, "CYP2D6")[0], &["note"]).contains("its outside call cannot be checked"),
        "{:?}",
        coverage(&b, "CYP2D6")
    );
    // PharmCAT's own call from the VCF is the pair the two callers agree on
    // (in the other order), and step 36's table passes that pair on now:
    // confirmed.
    let same = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*1","Cyrius":"*4/*1"},"agree":true,
        "consensus":{"result":"*4/*1","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let passed_on = "CYP2D6\t*4/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let not_passed = "CYP2D6\t*4/*1\tno\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let dir = folder_with("d6-same", &called, same);
    cyp2d6_report_pair(&dir, "*1/*4");
    cyp2d6_own_call(&dir);
    step36_rows(&dir, &[passed_on]);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "high"
    );
    // The saved agreement is a copy of step 36's table. Without the table,
    // or with a table that says something else now or does not pass the
    // pair on, PharmCAT's own call stays, and the copy gives it no `high`.
    let another = "CYP2D6\t*1/*1\tno\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let no_row = "HLA-A\t*01:01/*02:01\tyes\tT1K (step 08)\tT1K";
    for (name, rows, why) in [
        (
            "no-table",
            None,
            "cannot be checked: step 36's consensus table is missing or unreadable",
        ),
        (
            "held-back",
            Some(vec![not_passed]),
            "is no longer passed on by step 36",
        ),
        (
            "other-table",
            Some(vec![another]),
            "is not what step 36's consensus table holds now (*1/*1)",
        ),
        (
            "no-row",
            Some(vec![no_row]),
            "is not in step 36's consensus table now",
        ),
        (
            "rows-disagree",
            Some(vec![not_passed, another]),
            "cannot be checked: step 36's consensus table holds CYP2D6 rows that disagree",
        ),
        (
            "rows-disagree-reversed",
            Some(vec![another, not_passed]),
            "cannot be checked: step 36's consensus table holds CYP2D6 rows that disagree",
        ),
    ] {
        let dir = folder_with(&format!("d6-same-{name}"), &called, same);
        cyp2d6_report_pair(&dir, "*1/*4");
        cyp2d6_own_call(&dir);
        if let Some(rows) = rows {
            step36_rows(&dir, &rows);
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6")[0];
        assert_eq!(st(d6, &["confidence", "level"]), "medium", "{name}: {d6:?}");
        assert_eq!(st(d6, &["value", "diplotype"]), "*1/*4", "{name}");
        assert!(
            !format!("{:?}", get(d6, &["evidence", "tools"])).contains("Cyrius"),
            "{name}: {d6:?}"
        );
        assert!(
            b.warnings.iter().any(|w| w.contains(&format!(
                "CYP2D6: the agreement of the two callers in the saved summary {why}"
            ))),
            "{name}: {:?}",
            b.warnings
        );
    }
    // Handed over: the report holds the agreed pair as an outside call, and
    // step 36's table still passes it on.
    let agree = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*4","Cyrius":"*1/*4"},"agree":true,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-agree", &called, agree);
    cyp2d6_handed_over(&dir, "*1/*4");
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "high"
    );
    // The same saved agreement without step 36's table: the outside call
    // cannot be checked, so it is not exported at high, or at all.
    let dir = folder_with("d6-agree-no-table", &called, agree);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    // Rows of the gene that disagree confirm nothing, in either order: a
    // passing row beside a withheld one, or beside another passing pair.
    let passed = "CYP2D6\t*1/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let withheld = "CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius";
    let other_pair = "CYP2D6\t*1/*5\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    // A row that names the gene with a space after it is a row of the gene.
    let spaced = withheld.replacen("CYP2D6", "CYP2D6 ", 1);
    let spaced = spaced.as_str();
    for (name, rows) in [
        ("passed-withheld", [passed, withheld]),
        ("withheld-passed", [withheld, passed]),
        ("passed-other", [passed, other_pair]),
        ("other-passed", [other_pair, passed]),
        ("passed-withheld-spaced", [passed, spaced]),
        ("withheld-spaced-passed", [spaced, passed]),
    ] {
        let dir = folder_with(&format!("d6-agree-{name}"), &called, agree);
        cyp2d6_handed_over(&dir, "*1/*4");
        step36_rows(&dir, &rows);
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        assert!(fact(&b, "pgx", "CYP2D6").is_empty(), "{name}");
        assert!(
            st(coverage(&b, "CYP2D6")[0], &["note"])
                .contains("its outside call is not the one step 36 now passes on"),
            "{name}: {:?}",
            coverage(&b, "CYP2D6")
        );
    }
    // PharmCAT's report gives two possible outside diplotypes. One
    // diplotype must be in all three places: the first of the report (the
    // one exported), the saved agreement and the table as it is now.
    let two_labels = |dir: &Path, first: &str, second: &str| {
        let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
        let report = std::fs::read_to_string(&path).unwrap();
        let one = r#"{"gene":"CYP2D6","label":"*1/*4","phenotypes":["Intermediate Metabolizer"]"#;
        let at = report
            .find(one)
            .expect("the outside diplotype of the report");
        let end = at + report[at..].find("}}").unwrap() + 2;
        let diplotype = &report[at..end];
        // Each diplotype with its own allele names, as PharmCAT writes it.
        let with = |label: &str| {
            let second = label.split_once('/').map_or("", |(_, second)| second);
            diplotype
                .replace("*1/*4", label)
                .replace(r#""name":"*4""#, &format!(r#""name":"{second}""#))
        };
        let both = format!("{},{}", with(first), with(second));
        std::fs::write(path, format!("{}{both}{}", &report[..at], &report[end..])).unwrap();
    };
    for (name, labels, table, high) in [
        // The control: the first label is the agreed pair the table passes on.
        ("first-label", ["*1/*4", "*1/*5"], passed, true),
        // The table passes the other label on: it is not the saved agreement.
        ("table-second-label", ["*1/*4", "*1/*5"], other_pair, false),
        // The saved agreement is the second label, not the one exported.
        ("saved-second-label", ["*1/*5", "*1/*4"], passed, false),
    ] {
        let dir = folder_with(&format!("d6-two-labels-{name}"), &called, agree);
        cyp2d6_handed_over(&dir, "*1/*4");
        two_labels(&dir, labels[0], labels[1]);
        step36_rows(&dir, &[table]);
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6");
        if high {
            assert_eq!(st(d6[0], &["confidence", "level"]), "high", "{name}");
            assert_eq!(st(d6[0], &["value", "diplotype"]), "*1/*4", "{name}");
        } else {
            assert!(d6.is_empty(), "{name}: {d6:?}");
        }
    }
    // PharmCAT's report is gone, is not JSON, or does not hold the gene:
    // where the saved row's call came from cannot be checked. It may be the
    // outside call of an earlier step 36 run, so the saved agreement gives
    // it nothing without the table, or with a table that withholds the gene.
    for (state, report) in [
        ("missing", None),
        ("not-json", Some("{")),
        ("no-genes", Some(r#"{"genes":{}}"#)),
        (
            "other-gene",
            Some(
                r#"{"genes":{"CYP2C19":{"sourceDiplotypes":[{"label":"*38/*38","phenotypes":["Normal Metabolizer"]}]}}}"#,
            ),
        ),
    ] {
        for (table, rows) in [
            ("no-table", None),
            ("withheld", Some([withheld])),
            ("other-pair", Some([other_pair])),
        ] {
            let name = format!("d6-report-{state}-{table}");
            let dir = folder_with(&name, &called, agree);
            let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
            match report {
                Some(text) => std::fs::write(&path, text).unwrap(),
                None => std::fs::remove_file(&path).unwrap(),
            }
            if let Some(rows) = rows {
                step36_rows(&dir, &rows);
            }
            let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
            let d6 = fact(&b, "pgx", "CYP2D6");
            assert!(d6.is_empty(), "{name}: {d6:?}");
            assert_eq!(
                st(coverage(&b, "CYP2D6")[0], &["state"]),
                "partial",
                "{name}"
            );
        }
    }
    // A report that gives the gene without a diplotype list (the listed
    // and the older layouts) still says where the call came from.
    for (layout, source, exported) in [
        ("genes", "OUTSIDE", false),
        ("geneResults", "OUTSIDE", false),
        ("genes", "MATCHER", true),
        ("geneResults", "MATCHER", true),
    ] {
        let name = format!("d6-scalar-{layout}-{source}");
        let dir = folder_with(&name, &called, agree);
        std::fs::write(
            dir.join(format!("pharmcat/{SAMPLE}.report.json")),
            format!(
                r#"{{"{layout}":[{{"gene":"CYP2D6","diplotype":"*1/*4",
                "phenotype":"Intermediate Metabolizer","callSource":"{source}"}}]}}"#
            ),
        )
        .unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6");
        assert_eq!(!d6.is_empty(), exported, "{name}: {d6:?}");
        if exported {
            // PharmCAT's own call, with no table behind the agreement.
            assert_eq!(st(d6[0], &["confidence", "level"]), "medium", "{name}");
        } else {
            assert!(
                st(coverage(&b, "CYP2D6")[0], &["note"])
                    .contains("its outside call cannot be checked"),
                "{name}: {:?}",
                coverage(&b, "CYP2D6")
            );
        }
    }
    // And with a table that now passes another pair on.
    let dir = folder_with("d6-agree-other-table", &called, agree);
    cyp2d6_handed_over(&dir, "*1/*4");
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t*1/*5\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\n",
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    assert!(
        st(coverage(&b, "CYP2D6")[0], &["note"])
            .contains("its outside call is not the one step 36 now passes on"),
        "{:?}",
        coverage(&b, "CYP2D6")
    );
    // PharmCAT's table says "not called", but step 36 handed it the agreed
    // call: the fact is the agreed call, and its gene is assessed, never
    // "not assessed" beside the call.
    let handed = r#"{"calls":{"PharmCAT":"not called","pypgx":"*1/*4","Cyrius":"*1/*4"},"agree":true,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    // Without the table that hands it over, the saved copy is no call.
    let dir = folder_with("d6-handed-no-table", &full_sections(), handed);
    cyp2d6_own_call(&dir);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "partial");
    // The table passes the pair on, but PharmCAT's report holds its own
    // call of another pair (*1/*3): the report is not of the agreed call,
    // so the saved agreement and the table give no fact.
    let dir = folder_with("d6-handed-other-report", &full_sections(), handed);
    cyp2d6_own_call(&dir);
    step36_rows(&dir, &[passed]);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    let row = coverage(&b, "CYP2D6")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains(
            "PharmCAT's report does not give the call the two callers agree on (*1/*4) now. Rerun step 07"
        ),
        "{row:?}"
    );
    // The report holds the agreed pair as the outside call, and the table
    // passes it on: the fact is the agreed call.
    let dir = folder_with("d6-handed", &full_sections(), handed);
    cyp2d6_handed_over(&dir, "*1/*4");
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*1/*4");
    assert_eq!(st(d6, &["confidence", "level"]), "high");
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "assessed");
    // A probable call from one caller stays partial.
    let (b, _) = run("d6-probable", &full_sections());
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "partial");
}

/// A saved CYP2D6 row that no agreement of the two callers stands behind is
/// PharmCAT's own call only when its report says so. With the report gone,
/// not JSON or without the gene, the row may be the outside call of an
/// earlier step 36 run: it is no fact.
#[test]
fn a_saved_cyp2d6_row_is_no_fact_when_the_report_cannot_say_where_its_call_came_from() {
    let not_called = r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#;
    assert_eq!(full_sections().matches(not_called).count(), 1);
    let called = full_sections().replace(
        not_called,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    // Cyrius gave no call: step 36 has no verdict on PharmCAT's call.
    let one_caller = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*4","Cyrius":"not called"},"agree":null,
        "consensus":null,"probable":null}"#;
    let own = r#"{"genes":[{"gene":"CYP2D6","diplotype":"*1/*4",
        "phenotype":"Intermediate Metabolizer","callSource":"MATCHER"}]}"#;
    for (state, report, exported) in [
        ("missing", None, false),
        ("not-json", Some("{"), false),
        ("no-genes", Some(r#"{"genes":{}}"#), false),
        // The control: the report holds the call as PharmCAT's own.
        ("own-call", Some(own), true),
    ] {
        let name = format!("d6-source-{state}");
        let dir = folder_with(&name, &called, one_caller);
        let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
        match report {
            Some(text) => std::fs::write(&path, text).unwrap(),
            None => std::fs::remove_file(&path).unwrap(),
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6");
        if exported {
            assert_eq!(st(d6[0], &["value", "diplotype"]), "*1/*4", "{name}");
            continue;
        }
        assert!(d6.is_empty(), "{name}: {d6:?}");
        let row = coverage(&b, "CYP2D6")[0];
        assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
        assert!(
            st(row, &["note"]).contains("where PharmCAT's call came from cannot be checked"),
            "{name}: {row:?}"
        );
    }
}

/// The saved summary holds a called CYP2D6 row and the agreement of the two
/// callers on its diplotype, passed on to PharmCAT. Both are copies. The
/// row is a fact only when PharmCAT's report gives that call now, and says
/// where it came from: its own call (`MATCHER`), or an outside call that
/// step 36's table passes on now. `high` needs the table to pass the pair
/// on, whoever made the call.
#[test]
fn a_saved_cyp2d6_agreement_needs_the_call_and_its_source_in_the_report() {
    let not_called = r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#;
    let called = full_sections().replace(
        not_called,
        r#"{"gene":"CYP2D6","diplotype":"*4/*4","phenotype":"Poor Metabolizer","status":"non-normal"}"#,
    );
    assert_ne!(called, full_sections());
    let agreed = r#"{"calls":{"PharmCAT":"*4/*4","pypgx":"*4/*4","Cyrius":"*4/*4"},"agree":true,
        "consensus":{"result":"*4/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let report = |source: Option<&str>, label: &str, phenotype: &str| {
        let source = source.map_or(String::new(), |s| format!(r#""callSource":"{s}","#));
        let phenotypes = if phenotype.is_empty() {
            String::new()
        } else {
            format!(r#""{phenotype}""#)
        };
        format!(
            r#"{{"genes":{{"CYP2D6":{{{source}"sourceDiplotypes":[{{"label":"{label}","phenotypes":[{phenotypes}]}}]}}}}}}"#
        )
    };
    let no_call = report(Some("NONE"), "Unknown/Unknown", "");
    let own = |source: Option<&str>| report(source, "*4/*4", "Poor Metabolizer");
    let passed = "CYP2D6\t*4/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let held_back = "CYP2D6\t*4/*4\tno\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let withdrawn = "CYP2D6\tindeterminate\tno\tthe depth check failed\t-";
    // (name, the report, step 36's table, the confidence of the fact)
    type Scenario<'a> = (&'a str, Option<String>, Option<&'a str>, Option<&'a str>);
    let cases: Vec<Scenario> = vec![
        // The controls: the report gives the call, with a source.
        (
            "own-passed",
            Some(own(Some("MATCHER"))),
            Some(passed),
            Some("high"),
        ),
        (
            "outside-passed",
            Some(own(Some("OUTSIDE"))),
            Some(passed),
            Some("high"),
        ),
        (
            "outside-spaced-passed",
            Some(own(Some("OUTSIDE "))),
            Some(passed),
            Some("high"),
        ),
        (
            "outside-lower-passed",
            Some(own(Some("outside"))),
            Some(passed),
            Some("high"),
        ),
        // PharmCAT's own call stays without `high` when the table does not
        // pass the pair on now.
        (
            "own-held-back",
            Some(own(Some("MATCHER"))),
            Some(held_back),
            Some("medium"),
        ),
        (
            "own-withdrawn",
            Some(own(Some("MATCHER"))),
            Some(withdrawn),
            Some("medium"),
        ),
        (
            "own-no-table",
            Some(own(Some("MATCHER"))),
            None,
            Some("medium"),
        ),
        // No report, or a report without the call: the saved row is no fact.
        ("no-report-held-back", None, Some(held_back), None),
        ("no-report-passed", None, Some(passed), None),
        (
            "no-call-held-back",
            Some(no_call.clone()),
            Some(held_back),
            None,
        ),
        ("no-call-passed", Some(no_call.clone()), Some(passed), None),
        ("no-call-no-table", Some(no_call), None, None),
        (
            "another-pair-passed",
            Some(report(Some("MATCHER"), "*1/*4", "Intermediate Metabolizer")),
            Some(passed),
            None,
        ),
        // An outside call the table does not pass on now, however spelled.
        (
            "outside-held-back",
            Some(own(Some("OUTSIDE"))),
            Some(held_back),
            None,
        ),
        (
            "outside-spaced-withdrawn",
            Some(own(Some("OUTSIDE "))),
            Some(withdrawn),
            None,
        ),
        (
            "outside-lower-withdrawn",
            Some(own(Some("outside"))),
            Some(withdrawn),
            None,
        ),
        (
            "outside-lower-no-table",
            Some(own(Some("outside"))),
            None,
            None,
        ),
        // A call with no known source is never read as PharmCAT's own.
        (
            "source-none-passed",
            Some(own(Some("NONE"))),
            Some(passed),
            None,
        ),
        (
            "source-none-withdrawn",
            Some(own(Some("NONE"))),
            Some(withdrawn),
            None,
        ),
        ("source-absent-passed", Some(own(None)), Some(passed), None),
        (
            "source-absent-withdrawn",
            Some(own(None)),
            Some(withdrawn),
            None,
        ),
        ("source-absent-no-table", Some(own(None)), None, None),
        (
            "source-other-passed",
            Some(own(Some("INFERRED"))),
            Some(passed),
            None,
        ),
    ];
    for (name, report, table, confidence) in cases {
        let dir = folder_with(&format!("d6-agreement-{name}"), &called, agreed);
        let path = dir.join(format!("pharmcat/{SAMPLE}.report.json"));
        match report {
            Some(text) => std::fs::write(&path, text).unwrap(),
            None => std::fs::remove_file(&path).unwrap(),
        }
        if let Some(row) = table {
            step36_rows(&dir, &[row]);
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6");
        match confidence {
            Some(level) => {
                assert_eq!(d6.len(), 1, "{name}");
                assert_eq!(
                    st(d6[0], &["confidence", "level"]),
                    level,
                    "{name}: {:?}",
                    d6[0]
                );
                assert_eq!(st(d6[0], &["value", "diplotype"]), "*4/*4", "{name}");
            }
            None => {
                assert!(d6.is_empty(), "{name}: {d6:?}");
                let row = coverage(&b, "CYP2D6")[0];
                assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
            }
        }
    }
}

#[test]
fn probable_cyp2d6_requires_verified_saved_evidence() {
    // The proof step 32 writes when the ALT copy number of every defining
    // variant fits the call, and the one an earlier caller wrote when it
    // had only seen that each variant was there.
    let ok = "ok (defining ALT copies, phase and sites verified)";
    let dosage_only = "ok (defining ALT copies verified)";
    let presence_only = "ok (defining ALT genotypes verified)";
    let depth_ok = r#","depth_check":{"status":"ok"}"#;
    // The CYP2D6 row of pypgx's saved section: its diplotype and its
    // copy-number call.
    let row =
        |call: &str, cnv: &str| format!(r#""cyp2d6":"{call}","cnv_call":{{"CYP2D6":"{cnv}"}},"#);
    // The status step 32 gave the row is part of the saved proof.
    let sections_with = |evidence: &str, depth: &str, row: &str, status: &str| {
        format!(
            r#""cpic":{{"state":"ok","data":{{"undocumented_checked":true,"genes":[
                {{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}}
            ]}}}},
            "pypgx":{{"state":"ok","data":{{
                {row}"cyp2d6_evidence":{{"defining_filter":"PASS","quality":"{evidence}"{status}}}{depth}
            }}}}"#
        )
    };
    let sections = |evidence: &str, depth: &str, row: &str| {
        sections_with(evidence, depth, row, r#","status":"called""#)
    };
    // Step 32 writes `called` beside every call. The proof beside another
    // status, or beside none, is not its proof of a call: no fact. The
    // control is `verified-depth` below, the same folder with `called`.
    for (name, status) in [
        ("status-failed", r#","status":"failed""#),
        ("status-no-call", r#","status":"no call""#),
        ("status-blank", r#","status":"""#),
        ("status-missing", ""),
    ] {
        let (b, _) = run(
            name,
            &sections_with(ok, depth_ok, &row("*3/*4", "Normal"), status),
        );
        let calls = fact(&b, "pgx", "CYP2D6");
        assert!(calls.is_empty(), "{name}: {calls:?}");
        assert_eq!(
            st(coverage(&b, "CYP2D6")[0], &["state"]),
            "partial",
            "{name}"
        );
    }
    for (name, evidence, depth, expected) in [
        ("legacy-missing-depth", "ok", "", false),
        ("verified-missing-depth", ok, "", false),
        ("legacy-quality", "ok", depth_ok, false),
        // Prior proofs (dosage-only and presence-only) do not verify phase or other sites.
        ("dosage-only-proof", dosage_only, depth_ok, false),
        ("presence-only-proof", presence_only, depth_ok, false),
        (
            "failed-depth",
            ok,
            r#","depth_check":{"status":"unreliable"}"#,
            false,
        ),
        ("verified-depth", ok, depth_ok, true),
    ] {
        let (b, _) = run(name, &sections(evidence, depth, &row("*3/*4", "Normal")));
        let calls = fact(&b, "pgx", "CYP2D6");
        assert_eq!(!calls.is_empty(), expected, "{name}: {calls:?}");
        if expected {
            assert_eq!(st(calls[0], &["value", "diplotype"]), "*3/*4");
        }
    }
    // A call with a deletion, a duplication or a hybrid is no plain two-copy
    // call: the count of ALT copies cannot prove it, whatever the saved
    // proof says. Neither is one with an allele pypgx marks structural
    // (`*13`, `*36`) or with `*1`, which no variant defines. The proof is
    // also of one row: that row's copy-number call must be an explicit
    // Normal, and its diplotype the probable one. The control is the same
    // folder with a plain call, a Normal copy number and the same row.
    for (name, call, phenotype, saved_row, expected) in [
        (
            "deletion",
            "*4/*5",
            "Poor Metabolizer",
            row("*4/*5", "Normal"),
            false,
        ),
        (
            "duplication",
            "*2x2/*4",
            "Normal Metabolizer",
            row("*2x2/*4", "Normal"),
            false,
        ),
        (
            "tandem",
            "*36+*10/*4",
            "Intermediate Metabolizer",
            row("*36+*10/*4", "Normal"),
            false,
        ),
        (
            "hybrid",
            "*68+*4/*4",
            "Poor Metabolizer",
            row("*68+*4/*4", "Normal"),
            false,
        ),
        (
            "structural-allele-13",
            "*4/*13",
            "Poor Metabolizer",
            row("*4/*13", "Normal"),
            false,
        ),
        (
            "structural-allele-36",
            "*4/*36",
            "Poor Metabolizer",
            row("*4/*36", "Normal"),
            false,
        ),
        (
            "reference-allele",
            "*4/*1",
            "Intermediate Metabolizer",
            row("*4/*1", "Normal"),
            false,
        ),
        (
            "copy-number-duplication",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", "WholeDup1"),
            false,
        ),
        (
            "copy-number-not-called",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", "not called: pypgx gave no copy-number call"),
            false,
        ),
        (
            "copy-number-na",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", "N/A"),
            false,
        ),
        (
            "copy-number-dot",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", "."),
            false,
        ),
        (
            "copy-number-empty",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", ""),
            false,
        ),
        (
            "copy-number-absent",
            "*4/*4",
            "Poor Metabolizer",
            r#""cyp2d6":"*4/*4","#.to_owned(),
            false,
        ),
        (
            "another-row",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*10", "Normal"),
            false,
        ),
        (
            "no-row",
            "*4/*4",
            "Poor Metabolizer",
            r#""cnv_call":{"CYP2D6":"Normal"},"#.to_owned(),
            false,
        ),
        (
            "plain",
            "*4/*4",
            "Poor Metabolizer",
            row("*4/*4", "Normal"),
            true,
        ),
    ] {
        let probable = format!(
            r#"{{"calls":{{"PharmCAT":"not called","pypgx":"{call}"}},"agree":null,"consensus":null,
            "probable":{{"diplotype":"{call}","phenotype":"{phenotype}","label":"probable (one caller: pypgx)"}}}}"#
        );
        let dir = folder_with(
            &format!("probable-{name}"),
            &sections(ok, depth_ok, &saved_row),
            &probable,
        );
        // pypgx's table, as it is now, holds the probable call with its
        // proof: only the saved copy of the proof is at fault here.
        pypgx_now(&dir, &pypgx_row(call, "called", "Normal"), "ok");
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let calls = fact(&b, "pgx", "CYP2D6");
        assert_eq!(!calls.is_empty(), expected, "{name}: {calls:?}");
        if !expected {
            assert!(
                b.warnings
                    .iter()
                    .any(|w| w.contains("lacks verified CYP2D6 evidence")),
                "{name}: {:?}",
                b.warnings
            );
        }
    }
}

/// The saved proof of a probable CYP2D6 call is a copy of step 32's row.
/// The fact goes out only while pypgx's table and the depth check, as they
/// are on disk now, give the same call with the same proof. A table that
/// fails the gene, calls another pair or copy number, lists the gene in
/// rows that differ, names its status column twice or is gone is another
/// run than the saved one: no fact, so none of PharmCAT's guidance. The
/// control is the same folder with the table of the saved run.
#[test]
fn a_saved_probable_cyp2d6_call_needs_the_same_proof_in_the_pypgx_table_now() {
    // The saved summary of a whole run: PharmCAT made no CYP2D6 call, and
    // pypgx's saved row holds the pair with its proof.
    let row = r#""cyp2d6":"*3/*4""#;
    let saved = full_sections();
    assert_eq!(saved.matches(row).count(), 1);
    let saved = saved.replace(row, r#""cyp2d6":"*4/*4""#);
    let probable = r#"{"calls":{"PharmCAT":"not called","pypgx":"*4/*4"},"agree":null,"consensus":null,
        "probable":{"diplotype":"*4/*4","phenotype":"Poor Metabolizer","label":"probable (one caller: pypgx)"}}"#;
    let same = pypgx_row("*4/*4", "called", "Normal");
    let other = pypgx_row("*10/*10", "called", "Normal");
    let export = |name: &str, now: &dyn Fn(&Path)| {
        let dir = folder_with(&format!("probable-now-{name}"), &saved, probable);
        // PharmCAT's report holds the pair as its own call, with guidance.
        cyp2d6_report_pair(&dir, "*4/*4");
        cyp2d6_own_call(&dir);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", "*4/*4", "Poor Metabolizer")],
        );
        now(&dir);
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let table = |dir: &Path| dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv"));
    type Now<'a> = Box<dyn Fn(&Path) + 'a>;
    let rows = |rows: String, depth: &'static str| -> Now<'_> {
        Box::new(move |dir: &Path| pypgx_now(dir, &rows, depth))
    };
    let cases: Vec<(&str, Now<'_>)> = vec![
        ("failed", rows(pypgx_row("*4/*4", "failed", "Normal"), "ok")),
        (
            "no-call",
            rows(pypgx_row("*4/*4", "no call", "Normal"), "ok"),
        ),
        ("another-pair", rows(other.clone(), "ok")),
        (
            "duplication",
            rows(pypgx_row("*4/*4", "called", "WholeDup1"), "ok"),
        ),
        ("rows-differ", rows(format!("{same}{other}"), "ok")),
        ("rows-differ-reversed", rows(format!("{other}{same}"), "ok")),
        ("depth", rows(same.clone(), "unreliable")),
        (
            "earlier-proof",
            rows(
                same.replace("ok (defining ALT copies, phase and sites verified)", "ok"),
                "ok",
            ),
        ),
        (
            "dosage-only-source",
            rows(
                same.replace(
                    "ok (defining ALT copies, phase and sites verified)",
                    "ok (defining ALT copies verified)",
                ),
                "ok",
            ),
        ),
        (
            "status-twice",
            Box::new(|dir: &Path| {
                std::fs::write(
                    table(dir),
                    format!(
                        "{}{}",
                        PYPGX_HEAD.replace("Status", "Status\tStatus"),
                        same.replace("called", "failed\tcalled")
                    ),
                )
                .unwrap();
            }),
        ),
        (
            "gone",
            Box::new(|dir: &Path| std::fs::remove_file(table(dir)).unwrap()),
        ),
    ];
    for (name, now) in &cases {
        let b = export(name, now);
        let calls = fact(&b, "pgx", "CYP2D6");
        assert!(calls.is_empty(), "{name}: {calls:?}");
        let cover = coverage(&b, "CYP2D6")[0];
        assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
        assert!(
            b.warnings.iter().any(|w| w.contains(
                "PyPGx's summary, as it is now, does not give the saved probable call with verified CYP2D6 evidence"
            )),
            "{name}: {:?}",
            b.warnings
        );
    }
    let b = export("same", &|dir| pypgx_now(dir, &same, "ok"));
    let calls = fact(&b, "pgx", "CYP2D6");
    assert_eq!(calls.len(), 1, "{:?}", coverage(&b, "CYP2D6"));
    assert_eq!(st(calls[0], &["value", "diplotype"]), "*4/*4");
    assert_eq!(st(calls[0], &["confidence", "level"]), "medium");
    assert!(!arr(calls[0], "drug_guidance").is_empty(), "{:?}", calls[0]);
}

/// The table and the depth check, as they are on disk now, are read by
/// the rules of the summary and of step 36. A depth check that gives two
/// statuses is not `ok`, whichever comes last. A table whose status
/// column has lost its name, or has another name, is no table of an
/// earlier step 32, so its `failed` row is no call. No fact in any of
/// these, and so none of PharmCAT's guidance. The control is the table of
/// the saved run with one depth status.
#[test]
fn a_saved_probable_cyp2d6_call_needs_one_depth_status_and_a_status_column_now() {
    let row = r#""cyp2d6":"*3/*4""#;
    let saved = full_sections();
    assert_eq!(saved.matches(row).count(), 1);
    let saved = saved.replace(row, r#""cyp2d6":"*4/*4""#);
    let probable = r#"{"calls":{"PharmCAT":"not called","pypgx":"*4/*4"},"agree":null,"consensus":null,
        "probable":{"diplotype":"*4/*4","phenotype":"Poor Metabolizer","label":"probable (one caller: pypgx)"}}"#;
    let same = pypgx_row("*4/*4", "called", "Normal");
    let export = |name: &str, now: &dyn Fn(&Path)| {
        let dir = folder_with(&format!("probable-rules-{name}"), &saved, probable);
        cyp2d6_report_pair(&dir, "*4/*4");
        cyp2d6_own_call(&dir);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", "*4/*4", "Poor Metabolizer")],
        );
        now(&dir);
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let depth = |dir: &Path, text: &str| {
        pypgx_now(dir, &same, "ok");
        std::fs::write(
            dir.join(format!("pypgx/{SAMPLE}_cyp2d6_depth_check.tsv")),
            text,
        )
        .unwrap();
    };
    let table = |dir: &Path, status_head: &str| {
        pypgx_now(dir, &same, "ok");
        std::fs::write(
            dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv")),
            format!(
                "{}{}",
                PYPGX_HEAD.replace("Status", status_head),
                same.replace("called", "failed")
            ),
        )
        .unwrap();
    };
    type Now<'a> = Box<dyn Fn(&Path) + 'a>;
    let cases: Vec<(&str, Now<'_>)> = vec![
        (
            "depth-unreliable-ok",
            Box::new(|dir: &Path| depth(dir, "status\tunreliable\nstatus\tok\n")),
        ),
        (
            "depth-ok-unreliable",
            Box::new(|dir: &Path| depth(dir, "status\tok\nstatus\tunreliable\n")),
        ),
        (
            "depth-spaced-ok",
            Box::new(|dir: &Path| depth(dir, "status\tok \nstatus\tok\n")),
        ),
        (
            "status-misspelled",
            Box::new(|dir: &Path| table(dir, "Statu")),
        ),
        ("status-blank", Box::new(|dir: &Path| table(dir, ""))),
        // A status row with no value, and a status key with a space after
        // it, beside an `ok` row.
        (
            "depth-bare-ok",
            Box::new(|dir: &Path| depth(dir, "status\nstatus\tok\n")),
        ),
        (
            "depth-ok-bare",
            Box::new(|dir: &Path| depth(dir, "status\tok\nstatus\n")),
        ),
        (
            "depth-padded-unreliable-ok",
            Box::new(|dir: &Path| depth(dir, "status \tunreliable\nstatus\tok\n")),
        ),
        (
            "depth-ok-padded-unreliable",
            Box::new(|dir: &Path| depth(dir, "status\tok\nstatus \tunreliable\n")),
        ),
        // A status key in quotes is the status key, beside an `ok` row, and
        // a key with a damaged quote leaves no status to trust.
        (
            "depth-quoted-unreliable-ok",
            Box::new(|dir: &Path| depth(dir, "\"status\"\tunreliable\nstatus\tok\n")),
        ),
        (
            "depth-ok-quoted-unreliable",
            Box::new(|dir: &Path| depth(dir, "status\tok\n\"status\"\tunreliable\n")),
        ),
        (
            "depth-open-quote-unreliable-ok",
            Box::new(|dir: &Path| depth(dir, "\"status\tunreliable\nstatus\tok\n")),
        ),
    ];
    // Every case runs, so a failure names all the cases that gave a fact.
    let mut exported = Vec::new();
    for (name, now) in &cases {
        let b = export(name, now);
        if !fact(&b, "pgx", "CYP2D6").is_empty() {
            exported.push(*name);
            continue;
        }
        let cover = coverage(&b, "CYP2D6")[0];
        assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
    }
    assert!(
        exported.is_empty(),
        "a CYP2D6 fact went out for: {exported:?}"
    );
    for (name, text) in [
        ("depth-one", "status\tok\n"),
        ("depth-twice", "status\tok\nstatus\tok\n"),
        ("depth-padded", "status \tok\n"),
        ("depth-quoted", "\"status\"\tok\n"),
    ] {
        let b = export(name, &|dir| depth(dir, text));
        let calls = fact(&b, "pgx", "CYP2D6");
        assert_eq!(calls.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
        assert_eq!(st(calls[0], &["value", "diplotype"]), "*4/*4", "{name}");
        assert!(
            !arr(calls[0], "drug_guidance").is_empty(),
            "{name}: {:?}",
            calls[0]
        );
    }
}

#[test]
fn absent_saved_pypgx_evidence_only_needs_a_summary_refresh_when_the_source_is_current() {
    let sections = r#""cpic":{"state":"ok","data":{"undocumented_checked":true,"genes":[
        {"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}
    ]}}"#;
    for (name, quality, needs_rerun) in [
        ("legacy-source", "ok", true),
        // Prior proofs before phase and site verification require rerunning step 32.
        (
            "presence-only-source",
            "ok (defining ALT genotypes verified)",
            true,
        ),
        (
            "dosage-only-source",
            "ok (defining ALT copies verified)",
            true,
        ),
        (
            "current-source",
            "ok (defining ALT copies, phase and sites verified)",
            false,
        ),
    ] {
        let dir = folder(name, sections);
        std::fs::create_dir_all(dir.join("pypgx")).unwrap();
        std::fs::write(
            dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv")),
            format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_filter\tQuality\nCYP2D6\t*3/*4\tPoor Metabolizer\tNormal\tBAM\tcalled\tPASS\t{quality}\n"),
        )
        .unwrap();
        std::fs::write(
            dir.join(format!("pypgx/{SAMPLE}_cyp2d6_depth_check.tsv")),
            "status\tok\n",
        )
        .unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        assert!(fact(&b, "pgx", "CYP2D6").is_empty());
        let recovery = b
            .warnings
            .iter()
            .find(|w| w.to_lowercase().contains("regenerate the summary"));
        assert!(recovery.is_some(), "{name}: {:?}", b.warnings);
        assert_eq!(
            recovery.unwrap().contains("Rerun step 32"),
            needs_rerun,
            "{name}"
        );
    }
    // Two legacy dosage-only copies (saved summary AND on-disk TSV) are both rejected.
    let legacy_sections = r#""cpic":{"state":"ok","data":{"undocumented_checked":true,"genes":[
        {"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}
    ]}},
    "pypgx":{"state":"ok","data":{
        "cyp2d6":"*3/*4","cnv_call":{"CYP2D6":"Normal"},
        "cyp2d6_evidence":{"defining_filter":"PASS","quality":"ok (defining ALT copies verified)","status":"called"},
        "depth_check":{"status":"ok"}
    }}"#;
    let dir = folder("both-dosage-only", legacy_sections);
    std::fs::create_dir_all(dir.join("pypgx")).unwrap();
    std::fs::write(
        dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv")),
        "Gene	Diplotype	Phenotype	CNV_call	Source	Status	Defining_filter	Quality
CYP2D6	*3/*4	Poor Metabolizer	Normal	BAM	called	PASS	ok (defining ALT copies verified)
",
    )
    .unwrap();
    std::fs::write(
        dir.join(format!("pypgx/{SAMPLE}_cyp2d6_depth_check.tsv")),
        "status	ok
",
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    assert!(
        b.warnings
            .iter()
            .any(|w| w.contains("Rerun step 32 with the updated caller")),
        "{:?}",
        b.warnings
    );
}

#[test]
fn a_reference_without_grch38_names_is_refused() {
    let dir = std::env::temp_dir().join(format!("og-facts-{}-b37", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, b">1\nACGT\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), b"1\t4\t3\t4\t5\n").unwrap();
    let mut idx = og_intervals::fasta::Indexed::open(&fa).unwrap();
    let e = og_facts::check_build(&mut idx, &panels()).unwrap_err();
    assert!(e.contains("none of GRCh38's chromosomes"), "{e}");
    std::fs::write(&fa, b">chrM\nACGT\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), b"chrM\t4\t6\t4\t5\n").unwrap();
    let mut idx = og_intervals::fasta::Indexed::open(&fa).unwrap();
    assert!(
        og_facts::check_build(&mut idx, &panels())
            .unwrap_err()
            .contains("16569")
    );
}

#[test]
fn only_a_known_copy_of_a_chromosome_is_grch38() {
    let dir = std::env::temp_dir().join(format!("og-facts-{}-copies", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("ref.fa");
    let check = |bases: &str, p: &Panels| {
        std::fs::write(&fa, format!(">chrM\n{bases}\n")).unwrap();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("chrM\t{0}\t6\t{0}\t{1}\n", bases.len(), bases.len() + 1),
        )
        .unwrap();
        og_facts::check_build(&mut og_intervals::fasta::Indexed::open(&fa).unwrap(), p)
    };
    let bases = "ACGT".repeat(16_569 / 4) + "N";
    let id = og_facts::vrs::sequence_id(bases.len() as u64, |b, e| {
        Ok(bases.as_bytes()[b as usize..e as usize].to_vec())
    })
    .unwrap();
    // GRCh38's name and length with other bases: refused, whatever the calls.
    let e = check(&bases, &panels()).unwrap_err();
    assert!(
        e.contains("chrM has GRCh38's length but not its bases"),
        "{e}"
    );
    assert!(e.contains(&id), "{e}");
    // The same bases pass as any of the three listed copies, in either case.
    for k in 0..3 {
        let mut p = panels();
        p.known_copies.get_mut("chrM").unwrap()[k] = id.clone();
        assert!(check(&bases, &p).is_ok());
        assert!(check(&bases.to_lowercase(), &p).is_ok());
        // One changed base is another sequence.
        let e = check(&bases.replacen('A', "G", 1), &p).unwrap_err();
        assert!(e.contains("not its bases"), "{e}");
        // A chromosome with no listed copy is never taken on its length.
        p.known_copies.remove("chrM");
        assert!(check(&bases, &p).is_err());
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_known_copies_are_ncbis_and_differ_only_where_masked() {
    let p = panels();
    assert_eq!(p.known_copies.len(), 25);
    let differ = |k: usize, from: usize| {
        let mut v: Vec<&str> = p
            .known_copies
            .iter()
            .filter(|(_, c)| c[k] != c[from])
            .map(|(n, _)| n.as_str())
            .collect();
        v.sort_unstable();
        v
    };
    assert_eq!(
        differ(1, 0),
        ["chr14", "chr19", "chr21", "chr22", "chr5", "chrY"]
    );
    assert_eq!(differ(2, 1), ["chr13", "chr16", "chr21", "chr9", "chrX"]);
    for (chrom, c) in &p.known_copies {
        assert_eq!(c[0], p.refget[chrom].0, "{chrom}");
    }
}

#[test]
fn a_hit_naming_several_genes_is_filed_under_the_gene_step_23_names() {
    // ClinVar names two genes, both on the carrier list (an invented pair);
    // step 23 reports the hit under the second, BRCA1, its ACMG SF gene.
    let (r, a) = snv(43_050_000);
    let sections = full_sections()
        .replace(
            &format!(
                r#"{{"gene":"BRCA2","variant":"chr13:32320000 {}>{}"}}"#,
                snv(32_320_000).0,
                snv(32_320_000).1
            ),
            &format!(r#"{{"gene":"BRCA1","variant":"chr17:43050000 {r}>{a}"}}"#),
        )
        .replacen(
            "\"hits\":[",
            &format!(
                "\"hits\":[{},",
                hit(
                    "chr17",
                    43_050_000,
                    "G6PC1,BRCA1",
                    "het",
                    "Pathogenic",
                    2,
                    None
                )
            ),
            1,
        );
    let (b, _) = run("several-genes-sf", &sections);
    assert_eq!(fact(&b, "acmg_sf", "BRCA1").len(), 1, "{:?}", facts(&b));
    assert!(facts(&b).iter().all(|f| st(f, &["gene"]) != "G6PC1"));
    // The variant alone is not enough: BRCA2's hit, off step 23's list here, is not ACMG SF.
    assert_eq!(fact(&b, "acmg_sf", "BRCA2").len(), 0);
}

#[test]
fn a_hit_naming_several_genes_is_filed_under_the_one_on_the_carrier_list() {
    // ClinVar names NBR2, on no list, before CFTR, on the carrier list.
    let pos = 117_300_100;
    let sections = clinvar(&hit("chr7", pos, "NBR2,CFTR", "het", "Pathogenic", 2, None));
    let (b, _) = run("several-genes-carrier", &sections);
    let at = format!("rs999{pos}");
    assert!(
        fact(&b, "carrier", "CFTR")
            .iter()
            .any(|f| format!("{f:?}").contains(&at)),
        "{:?}",
        facts(&b)
    );
    assert!(facts(&b).iter().all(|f| st(f, &["gene"]) != "NBR2"));
}

#[test]
fn array_and_untyped_clinvar_matches_do_not_become_health_facts() {
    let source = hit("chr17", 43_000_101, "BRCA1", "hom", "Pathogenic", 3, None);
    let array = source.replace(
        "\"low_confidence\":false",
        "\"low_confidence\":true,\"call_evidence\":\"Genotyping array call. Confirm with clinical testing\"",
    );
    let missing = hit("chr17", 43_000_102, "BRCA1", "hom", "Pathogenic", 3, None)
        .replace("\"dp\":35,\"gq\":60,", "");
    let sections = |hits: &str| {
        format!(
            r#""coverage":{{"state":"ok","data":{{"mean_depth":31.5}}}},
            "annotsv":{{"state":"ok","source":"annotsv/{SAMPLE}_sv_class4_5_checked.tsv","data":{{"rows":[]}}}},
            "callability":{{"state":"ok","data":{{"not_read":[]}}}},
            "clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}}"#
        )
    };
    let (control, _) = run("unverified-clinvar-control", &sections(""));
    assert_eq!(st(coverage(&control, "BRCA1")[0], &["state"]), "assessed");

    let (bundle, _) = run(
        "unverified-clinvar",
        &sections(&format!("{array},{missing}")),
    );
    let row = coverage(&bundle, "BRCA1")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    for reason in ["Genotyping array call", "No genotype quality or read depth"] {
        assert!(st(row, &["note"]).contains(reason), "{row:?}");
    }

    for position in [43_000_101, 43_000_102] {
        let rsid = format!("rs999{position}");
        assert!(
            facts(&bundle)
                .iter()
                .all(|f| !format!("{f:?}").contains(&rsid))
        );
    }
}

#[test]
fn a_hypomorph_on_the_carrier_list_is_never_a_carrier_finding_on_its_own() {
    // carrier_genes.tsv: RBM8A chr1:145927447:C:T is a hypomorph (TAR syndrome).
    let hypomorph = r#"{"stars":2,"chrom":"chr1","pos":145927447,"ref":"C","alt":"T","genotype":"het","gene":"RBM8A",
        "significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false,"rsids":["rs139428292"]}"#;
    let sections = full_sections().replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{hypomorph},{},",
            hit("chr1", 145_927_000, "RBM8A", "het", "Pathogenic", 2, None)
        ),
        1,
    );
    let dir = folder("hypomorph", &sections);
    let mut g = genome();
    g.0.insert(("chr1".to_owned(), 145_927_446), b'C');
    let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
    let carrier = fact(&b, "carrier", "RBM8A");
    assert_eq!(carrier.len(), 1, "the other allele is a carrier finding");
    assert!(
        facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "RBM8A")
            .all(|f| !format!("{f:?}").contains("145927447")),
        "{:?}",
        fact(&b, "carrier", "RBM8A")
    );
    let row = coverage(&b, "RBM8A")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("hypomorph"), "{row:?}");
}

#[test]
fn a_homozygous_hypomorph_or_pseudodeficiency_allele_is_set_aside_too() {
    // carrier_genes.tsv: RBM8A chr1:145927447:C:T is a hypomorph (TAR
    // syndrome needs a null allele on the other copy); HEXA
    // chr15:72350584:G:A (p.Arg247Trp) a pseudodeficiency allele.
    // Synthetic genotypes.
    for (name, gene, chrom, pos, r, a, why) in [
        (
            "hom-hypomorph",
            "RBM8A",
            "chr1",
            145_927_447_u64,
            "C",
            "T",
            "hypomorph",
        ),
        (
            "hom-pseudo",
            "HEXA",
            "chr15",
            72_350_584,
            "G",
            "A",
            "pseudodeficiency",
        ),
    ] {
        let row = format!(
            r#"{{"stars":2,"chrom":"{chrom}","pos":{pos},"ref":"{r}","alt":"{a}","genotype":"hom","gene":"{gene}",
            "significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false}}"#
        );
        let sections = full_sections().replacen("\"hits\":[", &format!("\"hits\":[{row},"), 1);
        let dir = folder(name, &sections);
        let mut g = genome();
        g.0.insert((chrom.to_owned(), pos - 1), r.as_bytes()[0]);
        let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
        let at = pos.to_string();
        assert!(
            facts(&b).iter().all(|f| !format!("{f:?}").contains(&at)),
            "{name}: {:?}",
            facts(&b)
                .iter()
                .filter(|f| st(f, &["gene"]) == gene)
                .collect::<Vec<_>>()
        );
        let cover = coverage(&b, gene)[0];
        assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
        assert!(st(cover, &["note"]).contains(why), "{name}: {cover:?}");
    }
}

#[test]
fn gjb2_r75w_review_does_not_inherit_the_recessive_panel_condition() {
    // ClinVar VCV000017011, GJB2 c.223C>T (p.Arg75Trp), with a synthetic genotype.
    let dominant = r#"{"stars":2,"chrom":"chr13","pos":20189359,"ref":"C","alt":"T",
        "genotype":"het","gene":"GJB2","significance":"Pathogenic","dp":35,"gq":60,
        "clinvar_condition":"Autosomal dominant GJB2-related disorders / Palmoplantar keratoderma-deafness syndrome"}"#;
    let recessive = hit("chr13", 20_189_400, "GJB2", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Deafness, autosomal recessive 1A""#,
    );
    let mixed = dominant.replace(
        "Autosomal dominant GJB2-related disorders",
        "Deafness, autosomal recessive 1A / Autosomal dominant GJB2-related disorders",
    );
    let cases = [
        ("dom-gjb2", dominant, false),
        ("mixed-dom-gjb2", mixed.as_str(), false),
        ("ar-gjb2", recessive.as_str(), true),
    ];
    for (case, record, recessive_name) in cases {
        let dir = folder(
            case,
            &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#),
        );
        let mut g = genome();
        g.0.insert(("chr13".to_owned(), 20_189_358), b'C');
        let b = build(SAMPLE, &dir, &panels(), &mut g).unwrap();
        let carriers = fact(&b, "carrier", "GJB2");
        let reviews = fact(&b, "monogenic_pathogenic", "GJB2");
        // GJB2 has dominant conditions: no single copy is a carrier fact.
        assert!(carriers.is_empty(), "{:?}", facts(&b));
        assert_eq!(reviews.len(), 1, "{:?}", facts(&b));
        if recessive_name {
            assert_eq!(st(reviews[0], &["condition", "inheritance"]), "AR");
        } else {
            assert!(st(reviews[0], &["condition", "name"]).contains("keratoderma"));
            assert!(get(reviews[0], &["condition", "inheritance"]).is_none());
        }
    }
}

#[test]
fn cftr_and_hbb_known_recessive_conditions_match_beside_other_labels() {
    // Public CFTR F508del (VCV7105) and HBB HbS (VCV15333), with synthetic
    // heterozygous calls and representative ClinVar condition labels.
    let cftr = r#"{"stars":3,"chrom":"chr7","pos":117559590,"ref":"ATCT","alt":"A",
        "genotype":"het","gene":"CFTR","significance":"Pathogenic","dp":35,"gq":60,
        "clinvar_condition":"Congenital bilateral absence of vas deferens / Cystic fibrosis / CFTR-related disorder"}"#;
    let hbb = r#"{"stars":3,"chrom":"chr11","pos":5227002,"ref":"T","alt":"A",
        "genotype":"het","gene":"HBB","significance":"Pathogenic","dp":35,"gq":60,
        "clinvar_condition":"Hemoglobinopathy / HBB-related disorder / Hb SS disease"}"#;
    let records = format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{cftr},{hbb}]}}}}"#);
    let dir = folder("mixed-recessive-labels", &records);
    let mut g = genome();
    for (i, base) in b"ATCT".iter().enumerate() {
        g.0.insert(("chr7".into(), 117_559_589 + i as u64), *base);
    }
    g.0.insert(("chr11".into(), 5_227_001), b'T');
    let b = build(SAMPLE, &dir, &panels(), &mut g).unwrap();
    // HBB also has dominant conditions, so its hit is a review and not a
    // carrier fact. Its condition keeps the name that matched.
    for (gene, category, other, name) in [
        ("CFTR", "carrier", "monogenic_pathogenic", "Cystic fibrosis"),
        ("HBB", "monogenic_pathogenic", "carrier", "Hb SS disease"),
    ] {
        let found = fact(&b, category, gene);
        assert_eq!(found.len(), 1, "{gene}: {:?}", facts(&b));
        assert!(fact(&b, other, gene).is_empty());
        assert_eq!(st(found[0], &["condition", "name"]), name);
    }
    let cftr = fact(&b, "carrier", "CFTR")[0];
    assert_eq!(st(cftr, &["condition", "inheritance"]), "AR");
    let hbb = fact(&b, "monogenic_pathogenic", "HBB")[0];
    assert!(get(hbb, &["condition", "inheritance"]).is_none());
    assert!(
        st(hbb, &["summary"]).contains("testing a partner"),
        "{hbb:?}"
    );
}

#[test]
fn each_explicit_carrier_panel_condition_can_match() {
    // SLC26A4 is listed for two recessive conditions and has a dominant one.
    // On a list without that mark, a name that matches makes a carrier fact.
    let unmarked = panels_with("slc26a4", |l| match l.strip_prefix("SLC26A4\t") {
        Some(_) => format!("{}\t.", l.rsplit_once('\t').unwrap().0),
        None => l.to_owned(),
    });
    for (label, expected) in [
        ("Pendred syndrome", true),
        ("Hearing loss, recessive 4", true),
        ("A different hearing phenotype", false),
    ] {
        let record = hit("chr7", 107_680_004, "SLC26A4", "het", "Pathogenic", 2, None).replace(
            r#""clinvar_condition":"""#,
            &format!(r#""clinvar_condition":"{label}""#),
        );
        let dir = folder(label, &clinvar(&record));
        let b = build(SAMPLE, &dir, &unmarked, &mut genome()).unwrap();
        let category = if expected {
            "carrier"
        } else {
            "monogenic_pathogenic"
        };
        let found = fact(&b, category, "SLC26A4");
        assert_eq!(found.len(), 1, "{label}: {:?}", facts(&b));
        assert_eq!(st(found[0], &["condition", "name"]), label);
        assert_eq!(
            st(found[0], &["condition", "inheritance"]),
            if expected { "AR" } else { "" },
            "{label}"
        );
        // On the shipped list none is, and only a name that says so has the
        // recessive mode of the list.
        let (b, _) = run(label, &clinvar(&record));
        assert!(fact(&b, "carrier", "SLC26A4").is_empty(), "{label}");
        let found = fact(&b, "monogenic_pathogenic", "SLC26A4");
        assert_eq!(st(found[0], &["condition", "name"]), label);
        assert_eq!(
            st(found[0], &["condition", "inheritance"]),
            if label.contains("recessive") {
                "AR"
            } else {
                ""
            },
            "{label}"
        );
    }
}

#[test]
fn saved_carrier_mismatch_remains_for_review_for_a_supported_alias() {
    let pos = 20_189_400;
    let (reference, alternate) = snv(pos);
    let record = hit("chr13", pos, "GJB2", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Deafness, autosomal recessive 1A""#,
    );
    let sections = format!(
        r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}},
        "carrier":{{"state":"ok","data":{{"uncertain":[
            {{"gene":"GJB2","variant":"chr13:{pos} {reference}>{alternate}","genotype":"het",
              "inheritance":"AR","carrier_condition_mismatch":true}}
        ]}}}}"#
    );
    let (b, _) = run("saved-carrier-mismatch", &sections);
    assert!(fact(&b, "carrier", "GJB2").is_empty(), "{:?}", facts(&b));
    let reviews = fact(&b, "monogenic_pathogenic", "GJB2");
    assert_eq!(reviews.len(), 1);
    assert!(st(reviews[0], &["summary"]).contains("condition"));
    assert!(get(reviews[0], &["condition", "inheritance"]).is_none());
}

#[test]
fn a_saved_mismatch_does_not_prove_a_different_condition() {
    let pos = 26_092_004;
    let (r, a) = snv(pos);
    let hit = named(
        &hit("chr6", pos, "HFE", "het", "Pathogenic", 2, None),
        "Hemochromatosis type 4",
    );
    let sections = format!(
        r#"{},"carrier":{{"state":"ok","data":{{"uncertain":[
            {{"gene":"HFE","variant":"chr6:{pos} {r}>{a}","inheritance":"AR",
             "genotype":"het","zygosity":"het","carrier_condition_mismatch":true}}
        ]}}}},"read_count":{{"state":"ok","data":{{}}}}"#,
        clinvar(&hit)
    );
    let (b, _) = run("unmatched-hfe", &sections);
    let f = fact(&b, "monogenic_pathogenic", "HFE")[0];
    assert_eq!(st(f, &["confidence", "level"]), "high");
    let summary = st(f, &["summary"]);
    assert!(summary.contains("ClinVar's condition could not be matched to the recessive condition on the carrier panel, so this is not exported as a carrier finding."), "{summary}");
    assert_eq!(
        summary.matches("not exported as a carrier finding").count(),
        1,
        "{summary}"
    );
    for wrong in [
        "different condition",
        "held this variant for condition review",
        "one changed copy alone",
        "uncertain",
        "If the variants",
    ] {
        assert!(!summary.contains(wrong), "{summary}");
    }
}

fn assert_unresolved_phase_summary(summary: &str) {
    assert!(!summary.contains("whether one or both copies"), "{summary}");
    assert!(
        !summary.contains("one changed copy alone usually does not cause it"),
        "{summary}"
    );
    assert!(summary.contains("If the variants are on different copies of the gene, both copies are changed and this can matter for your own health."), "{summary}");
    assert!(
        summary.contains("If they are on the same copy, one unchanged copy usually remains."),
        "{summary}"
    );
    assert_eq!(
        summary
            .matches("A clinical test can tell which one it is.")
            .count(),
        1,
        "{summary}"
    );
}

fn assert_unclear_genotype_summary(summary: &str) {
    assert!(
        !summary.contains("If the variants are on different copies"),
        "{summary}"
    );
    assert!(!summary.contains("one changed copy alone"), "{summary}");
    assert!(summary.contains("This is not exported as a carrier finding. The condition on the panel is recessive. A clinical test has to show whether one or both copies of the gene are changed."), "{summary}");
    for sentence in [
        "This is not exported as a carrier finding.",
        "A clinical test",
    ] {
        assert_eq!(summary.matches(sentence).count(), 1, "{summary}");
    }
}

#[test]
fn standalone_clinvar_explains_origin_even_for_an_older_summary() {
    let record = hit("chr17", 7_670_004, "TP53", "het", "Pathogenic", 2, None);
    for (case, fields, expected) in [
        ("legacy", "", "allele fraction unavailable"),
        (
            "known",
            r#""origin_unresolved":true,"allele_fraction":0.225,"fraction_source":"FORMAT/AD","#,
            "allele fraction 22.5% (FORMAT/AD)",
        ),
    ] {
        let record = record.replacen('{', &format!("{{{fields}"), 1);
        let (b, _) = run(&format!("origin-{case}"), &clinvar(&record));
        let summary = st(fact(&b, "monogenic_pathogenic", "TP53")[0], &["summary"]);
        assert!(summary.contains(expected), "{summary}");
        assert!(
            summary.contains("origin unresolved (inherited vs acquired blood clone)"),
            "{summary}"
        );
    }
}

#[test]
fn standalone_clinvar_explains_a_single_mutyh_allele_without_counting_it() {
    let pos = 45_331_604;
    let (r, a) = snv(pos);
    let record = named(
        &hit("chr1", pos, "MUTYH", "het", "Pathogenic", 2, None),
        "Familial adenomatous polyposis 2",
    );
    let other = format!(
        r#""acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[],"not_reported":[
        {{"gene":"MUTYH","variant":"chr1:{pos} {r}>{a}","genotype":"het","source":"ClinVar"}}
    ]}}}}"#
    );
    for (case, sections) in [
        ("alone", clinvar(&record)),
        ("held", format!("{},{other}", clinvar(&record))),
    ] {
        let (b, _) = run(&format!("one-mut-{case}"), &sections);
        assert!(fact(&b, "acmg_sf", "MUTYH").is_empty());
        let summary = st(fact(&b, "monogenic_pathogenic", "MUTYH")[0], &["summary"]);
        assert!(
            summary.contains("ACMG")
                && summary.contains("both copies")
                && summary.contains("carrier")
                && summary.contains("not counted"),
            "{summary}"
        );
        assert!(
            !summary.contains("can cause a dominant condition"),
            "{summary}"
        );
    }
}

fn assert_unassessed_pair(summary: &str, gene: &str) {
    let found = format!("More than one {gene} variant was found");
    for words in [
        found.as_str(),
        "same copy",
        "different copies",
        "both copies can cause",
        "A clinical test",
    ] {
        assert!(summary.contains(words), "{words}: {summary}");
    }
    for wrong in [
        "can indicate carrier status",
        "one changed copy alone",
        "whether one or both copies",
        "One changed copy of MUTYH can cause",
    ] {
        assert!(!summary.contains(wrong), "{summary}");
    }
}

#[test]
fn mutyh_pair_without_a_carrier_card() {
    assert_missing_mutyh_phase("absent", "", None);
}

#[test]
fn mutyh_pair_without_a_carrier_row() {
    assert_missing_mutyh_phase(
        "no-row",
        r#","carrier":{"state":"ok","data":{"carriers":[]}}"#,
        None,
    );
}

#[test]
fn mutyh_pair_with_a_failed_carrier_card() {
    assert_missing_mutyh_phase("failed", r#","carrier":{"state":"failed"}"#, None);
}

#[test]
fn mutyh_pair_with_a_shallow_second_call() {
    assert_missing_mutyh_phase("weak", "", Some(r#""dp":4"#));
}

#[test]
fn mutyh_pair_with_a_failed_second_call() {
    assert_missing_mutyh_phase(
        "filter",
        "",
        Some(r#""dp":35,"call_doubt":"FORMAT/FT LowGQ""#),
    );
}

fn assert_missing_mutyh_phase(case: &str, carrier: &str, change: Option<&str>) {
    let first = hit("chr1", 45_331_600, "MUTYH", "het", "Pathogenic", 2, None);
    let mut partner = hit(
        "chr1",
        45_331_604,
        "MUTYH",
        "het",
        "Likely pathogenic",
        2,
        None,
    );
    if let Some(mark) = change {
        partner = partner.replace(r#""dp":35"#, mark);
    }
    let sections = format!("{}{carrier}", clinvar(&format!("{first},{partner}")));
    let (b, _) = run(&format!("mutyh-pair-{case}"), &sections);
    let found = fact(&b, "monogenic_pathogenic", "MUTYH");
    assert_eq!(found.len(), 2, "{case}: {:?}", facts(&b));
    for row in &found {
        assert_unassessed_pair(st(row, &["summary"]), "MUTYH");
    }
    if case == "filter" {
        assert!(
            found
                .iter()
                .any(|row| st(row, &["summary"]).contains("FORMAT/FT LowGQ"))
        );
    }
}

#[test]
fn mutyh_pair_in_another_card_is_distinct_from_a_duplicate_hit() {
    let pos = 45_331_604;
    let (r, a) = snv(pos);
    let record = hit("chr1", pos, "MUTYH", "het", "Pathogenic", 2, None);
    let same = format!("1:{pos} {r}>{a}");
    let other = "chr1:45331600 C>T";
    let allele = format!("chr1:{pos} {r}>G");
    assert_ne!(a, "G");
    let row = |key: &str, sig: &str| {
        format!(
            r#"{{"gene":"MUTYH","variant":"{key}","genotype":"het","low_confidence":true,"significance":"{sig}"}}"#
        )
    };
    for (case, partner, expect_pair) in [
        ("duplicate", row(&same, "Pathogenic"), false),
        (
            "padded",
            row(&format!("chr1:{} G{r}>G{a}", pos - 1), "Pathogenic"),
            false,
        ),
        ("benign", row(other, "Benign"), false),
        (
            "conflicting",
            row(other, "Conflicting classifications of pathogenicity"),
            false,
        ),
        ("distinct", row(other, "Likely pathogenic"), true),
        ("other-alt", row(&allele, "Pathogenic"), true),
    ] {
        let card = format!(r#"{{"clinvar_hits":[{partner}]}}"#);
        for (kind, section) in [
            (
                "standalone",
                format!(r#""acmg_sf":{{"state":"ok","data":{card}}}"#),
            ),
            (
                "clinical",
                format!(r#""clinical":{{"state":"ok","data":{{"acmg_sf":{card}}}}}"#),
            ),
            (
                "carrier",
                format!(r#""carrier":{{"state":"ok","data":{{"uncertain":[{partner}]}}}}"#),
            ),
        ] {
            let (b, _) = run(
                &format!("mutyh-{kind}-{case}"),
                &format!("{},{section}", clinvar(&record)),
            );
            let summary = st(fact(&b, "monogenic_pathogenic", "MUTYH")[0], &["summary"]);
            if expect_pair {
                assert_unassessed_pair(summary, "MUTYH");
            } else {
                assert!(
                    summary.contains("can indicate carrier status"),
                    "{kind} {case}: {summary}"
                );
            }
        }
    }
}

fn cftr_pair_with_condition(case: &str, condition: &str, mismatch: Option<bool>) -> Built {
    let first = hit("chr7", 117_300_004, "CFTR", "het", "Pathogenic", 2, None);
    let pos = 117_300_008;
    let second = named(
        &hit("chr7", pos, "CFTR", "het", "Likely pathogenic", 2, None),
        condition,
    );
    let (r, a) = snv(pos);
    let mut sections = clinvar(&format!("{first},{second}"));
    if let Some(mismatch) = mismatch {
        sections.push_str(&format!(r#","carrier":{{"state":"ok","data":{{"uncertain":[
            {{"gene":"CFTR","variant":"chr7:{pos} {r}>{a}","genotype":"het","carrier_condition_mismatch":{mismatch}}}
        ]}}}}"#));
    }
    run(case, &sections).0
}

#[test]
fn another_condition_does_not_hold_a_matching_carrier_finding() {
    for (case, condition, mismatch) in [
        ("different-nocard", "Other disease", None),
        ("different-card", "Other disease", Some(true)),
        ("saved-mismatch", "", Some(true)),
    ] {
        let b = cftr_pair_with_condition(case, condition, mismatch);
        assert_eq!(fact(&b, "carrier", "CFTR").len(), 1, "{case}");
        let held = fact(&b, "monogenic_pathogenic", "CFTR");
        assert_eq!(held.len(), 1, "{case}");
        let summary = st(held[0], &["summary"]);
        assert!(
            summary.contains("condition") && !summary.contains("More than one"),
            "{summary}"
        );
    }
}

#[test]
fn recessive_pair_with_an_unspecified_condition_still_needs_phase() {
    for (case, mismatch) in [
        ("unspecified-nocard", None),
        ("unspecified-card", Some(false)),
    ] {
        let b = cftr_pair_with_condition(case, "", mismatch);
        assert!(fact(&b, "carrier", "CFTR").is_empty(), "{case}");
        let held = fact(&b, "monogenic_pathogenic", "CFTR");
        assert_eq!(held.len(), 2);
        for row in held {
            assert_unassessed_pair(st(row, &["summary"]), "CFTR");
        }
    }
}

#[test]
fn tet2_keeps_its_export_category_and_origin_caveat() {
    let hits = [105_150_004, 105_150_008]
        .map(|pos| hit("chr4", pos, "TET2", "het", "Pathogenic", 2, None));
    let (b, _) = run("tet2-pair", &clinvar(&hits.join(",")));
    let rows = fact(&b, "carrier", "TET2");
    assert_eq!(rows.len(), 2);
    for row in rows {
        let summary = st(row, &["summary"]);
        assert!(summary.contains("blood"), "{summary}");
    }
}

fn check_joined_allele(phased: bool, case: &str, parts: &[usize], expect_pair: bool) {
    let suffix = if phased {
        ""
    } else {
        "; unphased, so the parts may sit on different haplotypes"
    };
    let snv = |pos| hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None);
    let marked = |record: String, note: &str| {
        record.replace(
            r#""dp":35"#,
            &format!(r#""dp":35,"combined_allele":"{note}{suffix}""#),
        )
    };
    let whole = marked(
        snv(117_300_004).replace(r#""ref":"T","alt":"A""#, r#""ref":"TA","alt":"AC""#),
        "combined allele of chr7:117300004 T>A + chr7:117300005 A>C",
    );
    let part_note = "part of a combined allele: chr7:117300004 TA>AC";
    let other = [
        marked(snv(117_300_004), part_note),
        marked(snv(117_300_005), part_note),
        snv(117_300_008),
    ];
    let mut hits = vec![whole.as_str()];
    hits.extend(parts.iter().map(|&index| other[index].as_str()));
    let (b, _) = run(
        &format!("joined-{case}-{phased}"),
        &clinvar(&hits.join(",")),
    );
    let carriers = fact(&b, "carrier", "CFTR");
    let held = fact(&b, "monogenic_pathogenic", "CFTR");
    assert_eq!(held.len() + carriers.len(), hits.len(), "{case}");
    if expect_pair {
        assert!(carriers.is_empty(), "{case}");
        for row in held {
            assert_unassessed_pair(st(row, &["summary"]), "CFTR");
        }
    } else {
        assert_eq!(carriers.len(), 1, "{case}");
        assert_eq!(st(&arr(carriers[0], "variants")[0], &["alt"]), "A");
        assert_eq!(st(&arr(held[0], "variants")[0], &["alt"]), "AC");
        for row in carriers.iter().chain(&held) {
            assert!(!st(row, &["summary"]).contains("More than one CFTR variant"));
        }
        let note = st(held[0], &["summary"]);
        assert!(
            note.contains(if phased {
                "no read count"
            } else {
                "not been phased"
            }),
            "{note}"
        );
    }
}

#[test]
fn joined_allele_and_one_part_keep_the_carrier_when_phased() {
    check_joined_allele(true, "one", &[0], false);
}

#[test]
fn joined_allele_and_one_part_keep_the_carrier_when_unphased() {
    check_joined_allele(false, "one", &[0], false);
}

#[test]
fn joined_allele_does_not_hide_two_independent_hits() {
    for phased in [true, false] {
        check_joined_allele(phased, "both", &[0, 1], true);
        check_joined_allele(phased, "independent", &[2], true);
        check_joined_allele(phased, "part-and-independent", &[0, 2], true);
    }
}

#[test]
fn recessive_pair_needs_a_phase_assessment_before_exporting_carrier_status() {
    for (gene, chrom, pos) in [
        ("CFTR", "chr7", 117_300_004),
        ("PAH", "chr12", 102_840_004),
        ("ATP7B", "chr13", 51_936_100),
    ] {
        let first = hit(chrom, pos, gene, "het", "Pathogenic", 2, None);
        let second = hit(chrom, pos + 4, gene, "het", "Likely pathogenic", 2, None);
        let (b, _) = run(&format!("pair-single-{gene}"), &clinvar(&first));
        assert_eq!(fact(&b, "carrier", gene).len(), 1, "{gene}");
        let (b, _) = run(
            &format!("pair-double-{gene}"),
            &clinvar(&format!("{first},{second}")),
        );
        assert!(fact(&b, "carrier", gene).is_empty(), "{gene}");
        let rows = fact(&b, "monogenic_pathogenic", gene);
        assert_eq!(rows.len(), 2, "{gene}");
        for row in rows {
            assert_unassessed_pair(st(row, &["summary"]), gene);
        }
    }
}

#[test]
fn recessive_pair_with_carrier_rows_without_phase_keeps_call_warnings() {
    let sites = [117_300_004, 117_300_008];
    let first = hit("chr7", sites[0], "CFTR", "het", "Pathogenic", 2, None);
    let second = hit(
        "chr7",
        sites[1],
        "CFTR",
        "het",
        "Likely pathogenic",
        2,
        None,
    );
    let rows = sites.map(|pos| {
        let (r, a) = snv(pos);
        format!(r#"{{"gene":"CFTR","variant":"chr7:{pos} {r}>{a}","genotype":"het","inheritance":"AR"}}"#)
    }).join(",");
    for (name, mark, warning) in [
        ("joined", r#""joined":true"#, "separate calls"),
        (
            "failed",
            r#""call_doubt":"FORMAT/FT LowGQ""#,
            "FORMAT/FT LowGQ",
        ),
        ("shallow", r#""dp":3"#, "read depth"),
        ("weak", r#""low_confidence":true"#, "low-confidence"),
        ("sound", r#""dp":35"#, ""),
    ] {
        let partner = match name {
            "weak" => second.replace(r#""low_confidence":false"#, mark),
            "shallow" | "sound" => second.replace(r#""dp":35"#, mark),
            _ => second.replace(r#""dp":35"#, &format!(r#""dp":35,{mark}"#)),
        };
        let sections = format!(
            r#"{},"carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#,
            clinvar(&format!("{first},{partner}"))
        );
        let (b, _) = run(&format!("pair-carrier-{name}"), &sections);
        let found = fact(&b, "monogenic_pathogenic", "CFTR");
        assert!(
            found.iter().any(|f| st(f, &["summary"]).contains(warning)),
            "{name}"
        );
        for row in &found {
            assert_unassessed_pair(st(row, &["summary"]), "CFTR");
        }
        assert_eq!(found.len(), 2, "{name}");
        assert!(fact(&b, "carrier", "CFTR").is_empty());
    }
}

#[test]
fn missing_carrier_assessment_with_a_weak_recessive_pair_explains_phase() {
    let strong = hit("chr7", 117_300_004, "CFTR", "het", "Pathogenic", 2, None);
    let weak = hit(
        "chr7",
        117_300_008,
        "CFTR",
        "het",
        "Likely pathogenic",
        2,
        None,
    )
    .replace(r#""dp":35"#, r#""dp":4"#);
    for (case, carrier) in [
        ("missing", ""),
        ("failed", r#","carrier":{"state":"failed"}"#),
    ] {
        let sections = format!("{}{carrier}", clinvar(&format!("{strong},{weak}")));
        let (b, _) = run(&format!("weak-pair-{case}"), &sections);
        let found: Vec<_> = facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "CFTR")
            .collect();
        assert_eq!(found.len(), 2);
        for f in found {
            assert_unassessed_pair(st(f, &["summary"]), "CFTR");
        }
    }
}

#[test]
fn standalone_clinvar_requires_confirmation_for_a_doubtful_mutyh_call() {
    let pos = 45_331_604;
    let (r, a) = snv(pos);
    let card = format!(
        r#"{{"gene":"MUTYH","variant":"chr1:{pos} {r}>{a}","genotype":"het","low_confidence":true}}"#
    );
    let record = hit("chr1", pos, "MUTYH", "het", "Pathogenic", 2, None);
    for (case, mark) in [
        ("weak", r#""low_confidence":true"#),
        ("failed", r#""call_doubt":"FORMAT/FT LowGQ""#),
        ("flagged", r#""cdna":{"check":"flagged"}"#),
        ("joined", r#""joined":true"#),
    ] {
        let hit = record.replace(r#""low_confidence":false"#, mark);
        for b in [
            listed_run(&format!("listed-mut-{case}"), &hit, &card),
            run(&format!("standalone-mut-{case}"), &clinvar(&hit)).0,
        ] {
            assert!(fact(&b, "acmg_sf", "MUTYH").is_empty());
            let summary = st(fact(&b, "monogenic_pathogenic", "MUTYH")[0], &["summary"]);
            assert!(
                summary.contains("this call needs to be confirmed first"),
                "{case}: {summary}"
            );
            assert!(
                !summary.contains("can indicate carrier status"),
                "{case}: {summary}"
            );
        }
    }
}

#[test]
fn standalone_clinvar_keeps_an_overlapping_genes_one_copy_warning() {
    // Synthetic shared annotation without a condition resolving the gene.
    let hit = hit(
        "chr1",
        45_331_604,
        "MUTYH,HBB",
        "het",
        "Pathogenic",
        2,
        None,
    );
    let (b, _) = run("mut-overlap", &clinvar(&hit));
    let summary = st(fact(&b, "monogenic_pathogenic", "MUTYH")[0], &["summary"]);
    assert!(summary.contains("MUTYH-associated polyposis"), "{summary}");
    assert!(
        summary.contains("one changed copy of HBB can cause a dominant condition"),
        "{summary}"
    );
    assert!(
        !summary.contains("one changed copy of MUTYH can cause"),
        "{summary}"
    );
}

#[test]
fn standalone_clinvar_does_not_assume_dosage_without_a_carrier_card() {
    for (case, gt, depth) in [("weak", "het", 4), ("unknown", "unknown", 35)] {
        let record = hit("chr7", 117_300_004, "CFTR", gt, "Pathogenic", 2, None)
            .replace(r#""dp":35"#, &format!(r#""dp":{depth}"#));
        let (b, _) = run(&format!("no-card-{case}"), &clinvar(&record));
        let summary = st(fact(&b, "monogenic_pathogenic", "CFTR")[0], &["summary"]);
        assert_unclear_genotype_summary(summary);
    }
    // With a matching, resolved carrier row the dosage is known even
    // though the site still needs confirmation for low depth.
    let pos = 117_300_004;
    let (r, a) = snv(pos);
    let record =
        hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None).replace(r#""dp":35"#, r#""dp":4"#);
    let sections = format!(
        r#"{},"carrier":{{"state":"ok","data":{{"carriers":[
            {{"gene":"CFTR","variant":"chr7:{pos} {r}>{a}","genotype":"het","inheritance":"AR"}}
        ]}}}}"#,
        clinvar(&record)
    );
    let (b, _) = run("resolved-carrier-dosage", &sections);
    let summary = st(fact(&b, "monogenic_pathogenic", "CFTR")[0], &["summary"]);
    assert!(summary.contains("one changed copy alone"), "{summary}");
    assert!(!summary.contains("whether one or both copies"), "{summary}");
}

#[test]
fn single_weak_call_with_an_unknown_carrier_genotype() {
    let pos = 117_300_004;
    let (reference, alternate) = snv(pos);
    let hit = hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None);
    for (name, dp, doubt, reason) in [
        (
            "filter",
            35,
            r#","call_doubt":"the caller failed this genotype (FORMAT/FT LowGQ)""#,
            "the caller failed this genotype (FORMAT/FT LowGQ)",
        ),
        (
            "depth",
            4,
            "",
            "the read depth (DP 4) is below the minimum of 10",
        ),
    ] {
        let quality = format!(r#""dp":{dp},"gq":60,"low_confidence":true{doubt}"#);
        let record = hit.replace(r#""dp":35,"gq":60,"low_confidence":false"#, &quality);
        let sections = format!(
            r#"{},"carrier":{{"state":"ok","data":{{"uncertain":[
                {{"gene":"CFTR","variant":"chr7:{pos} {reference}>{alternate}","inheritance":"AR",
                 "genotype":"unknown","zygosity":"unknown",{quality},
                 "interpretation":"result unclear; confirm with clinical testing",
                 "clinical_assessment":{{"version":4,"outcome":"unclear","witness":[]}}}}
            ]}}}},"read_count":{{"state":"ok","data":{{}}}}"#,
            clinvar(&record)
        );
        let (b, _) = run(&format!("weak-carrier-{name}"), &sections);
        let rows = fact(&b, "monogenic_pathogenic", "CFTR");
        assert_eq!(rows.len(), 1, "{name}");
        assert_eq!(arr(rows[0], "variants").len(), 1);
        let basis = st(rows[0], &["confidence", "basis"]);
        assert!(!basis.contains(".;"), "{basis}");
        let summary = st(rows[0], &["summary"]);
        assert_eq!(summary.matches(reason).count(), 1, "{summary}");
        assert_unclear_genotype_summary(summary);
    }
}

#[test]
fn unresolved_carrier_genotype_does_not_export_a_resolved_site_call() {
    let pos = 117_300_004;
    let (reference, alternate) = snv(pos);
    let record = hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None);
    let (built, _) = run(
        "carrier-call-conflict",
        &format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}},
        "carrier":{{"state":"ok","data":{{"uncertain":[
          {{"gene":"CFTR","variant":"chr7:{pos} {reference}>{alternate}","genotype":"unknown",
           "clinical_assessment":{{"version":4,"outcome":"unclear","witness":[]}}}}
        ]}}}}"#,
        ),
    );
    let rows = fact(&built, "monogenic_pathogenic", "CFTR");
    assert_eq!(rows.len(), 1, "{rows:?}");
    let variant = &arr(rows[0], "variants")[0];
    assert_eq!(st(variant, &["genotype", "zygosity"]), "unknown");
    assert!(get(variant, &["genotype", "gt"]).is_none());
    assert_eq!(st(rows[0], &["confidence", "level"]), "medium");
    assert!(st(rows[0], &["confidence", "basis"]).contains("observed site call was het"));
    assert!(st(rows[0], &["summary"]).contains("could not resolve the genotype"));
    assert_unclear_genotype_summary(st(rows[0], &["summary"]));
}

#[test]
fn an_x_linked_secondary_finding_keeps_the_health_guidance() {
    let pos = 38_340_000;
    let (reference, alternate) = snv(pos);
    let record = hit("chrX", pos, "OTC", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Ornithine transcarbamylase deficiency""#,
    );
    let sections = format!(
        r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}},
        "clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[
          {{"gene":"OTC","variant":"chrX:{pos} {reference}>{alternate}"}}
        ]}}}}}}"#,
    );
    let (built, _) = run("xl-acmg", &sections);
    let rows = fact(&built, "acmg_sf", "OTC");
    assert_eq!(rows.len(), 1, "{rows:?}");
    let summary = st(rows[0], &["summary"]);
    assert!(
        summary.contains("can have signs") && summary.contains("passed on"),
        "{summary}"
    );
}

#[test]
fn a_named_hit_outside_the_panel_does_not_inherit_the_panel_mode() {
    let record = hit("chr13", 20_200_000, "GJB2", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Deafness, autosomal recessive 1A""#,
    );
    let (built, _) = run(
        "outside-carrier-span",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#),
    );
    let rows = fact(&built, "monogenic_pathogenic", "GJB2");
    assert_eq!(rows.len(), 1, "{rows:?}");
    assert_eq!(
        st(rows[0], &["condition", "name"]),
        "Deafness, autosomal recessive 1A"
    );
    assert!(get(rows[0], &["condition", "inheritance"]).is_none());
}

#[test]
fn legacy_no_condition_keeps_a_possible_carrier_fact_without_a_disease_label() {
    let cftr = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None)
        .replace(r#","clinvar_condition":"Cystic fibrosis""#, "");
    let (b, _) = run(
        "legacy-carrier",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{cftr}]}}}}"#,),
    );
    let carriers = fact(&b, "carrier", "CFTR");
    assert_eq!(carriers.len(), 1, "{:?}", facts(&b));
    assert!(get(carriers[0], &["condition"]).is_none());
    assert!(st(carriers[0], &["summary"]).contains("possible carrier"));
    assert!(fact(&b, "monogenic_pathogenic", "CFTR").is_empty());
}

#[test]
fn a_generic_clinvar_label_keeps_the_condition_unspecified() {
    let record = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"Cystic fibrosis""#,
        r#""clinvar_condition":"See cases""#,
    );
    let (built, _) = run(
        "generic-carrier-label",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#),
    );
    let carriers = fact(&built, "carrier", "CFTR");
    assert_eq!(carriers.len(), 1, "{:?}", facts(&built));
    assert!(get(carriers[0], &["condition"]).is_none());
    assert!(st(carriers[0], &["summary"]).contains("condition is unspecified"));
    assert!(fact(&built, "monogenic_pathogenic", "CFTR").is_empty());
}

#[test]
fn an_exact_dominant_x_linked_condition_keeps_its_inheritance() {
    let record = hit("chrX", 48_801_373, "HDAC6", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"X-linked dominant chondrodysplasia, Chassaing-Lacombe type""#,
    );
    let (built, _) = run(
        "xld-hdac6",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#),
    );
    let personal = fact(&built, "monogenic_pathogenic", "HDAC6");
    assert_eq!(personal.len(), 1, "{:?}", facts(&built));
    assert_eq!(st(personal[0], &["condition", "inheritance"]), "XL");
    assert!(fact(&built, "carrier", "HDAC6").is_empty());
}

#[test]
fn x_linked_dmd_heterozygote_has_a_personal_health_fact() {
    let dmd = hit("chrX", 32_000_001, "DMD", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Duchenne muscular dystrophy""#,
    );
    let (b, _) = run(
        "xl-dmd",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{dmd}]}}}}"#),
    );
    assert!(fact(&b, "carrier", "DMD").is_empty(), "{:?}", facts(&b));
    let reviews = fact(&b, "monogenic_pathogenic", "DMD");
    assert_eq!(reviews.len(), 1, "{:?}", facts(&b));
    assert_eq!(st(reviews[0], &["condition", "inheritance"]), "XL");
    let summary = st(reviews[0], &["summary"]);
    assert!(
        summary.contains("can have signs") && summary.contains("passed on"),
        "{summary}"
    );
    assert!(
        !summary.contains("partner") && !summary.contains("not affected"),
        "{summary}"
    );
}

#[test]
fn proven_hbb_trans_with_disagreeing_labels_does_not_assign_a_condition() {
    let sites = [5_227_100, 5_227_104];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr11:{pos} {reference}>{alternate}")
    });
    for (first_label, second_label, same) in [
        ("Hb SS disease", "Beta thalassemia", false),
        ("Hb SS disease", "Hb SS disease", true),
        ("Sickle cell anemia", "Sickle cell anaemia", true),
    ] {
        let hits = sites
            .into_iter()
            .zip([first_label, second_label])
            .map(|(pos, label)| {
                hit("chr11", pos, "HBB", "het", "Pathogenic", 2, None).replace(
                    r#""clinvar_condition":"""#,
                    &format!(r#""clinvar_condition":"{label}""#),
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let rows = keys
            .iter()
            .map(|key| {
                format!(
                    r#"{{"gene":"HBB","variant":"{key}","genotype":"het",
                    "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                    keys[0], keys[1]
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let (b, _) = run(
            second_label,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let facts = fact(&b, "monogenic_pathogenic", "HBB");
        assert_eq!(facts.len(), 1, "{facts:?}");
        assert_eq!(arr(facts[0], "variants").len(), 2);
        assert!(st(facts[0], &["summary"]).contains("separate copies"));
        assert_eq!(get(facts[0], &["condition"]).is_some(), same, "{facts:?}");
        // Two P/LP variants in trans: the pattern of the condition itself,
        // which concerns the person's own health, not carrier status.
        let summary = st(facts[0], &["summary"]);
        assert!(
            summary.contains("pattern seen in people who have")
                && summary.contains("your own health")
                && !summary.contains("carrier"),
            "{summary}"
        );
        let named = if same {
            st(facts[0], &["condition", "name"])
        } else {
            "the recessive condition"
        };
        assert!(summary.contains(named), "{summary}");
        assert!(!st(facts[0], &["confidence", "basis"]).contains("carrier"));
    }
}

/// A clear cDNA check at a known construct site still adds its note when the
/// hit joins a supported phase pair: the combined finding keeps the note of
/// each hit, its medium confidence and its phase explanation.
#[test]
fn a_trans_pair_keeps_the_construct_site_note_of_its_hits() {
    let sites = [5_227_100, 5_227_104];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr11:{pos} {reference}>{alternate}")
    });
    let hits = sites
        .into_iter()
        .zip(["HBB test site", ""])
        .map(|(pos, construct)| {
            let cdna = if construct.is_empty() {
                r#"{"check":"not_checked","note":"no BAM","construct":null}"#.to_owned()
            } else {
                format!(r#"{{"check":"clear","note":"","construct":"{construct}"}}"#)
            };
            hit("chr11", pos, "HBB", "het", "Pathogenic", 2, None).replacen(
                "\"clinvar_condition\"",
                &format!("\"cdna\":{cdna},\"clinvar_condition\""),
                1,
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let rows = keys
        .iter()
        .map(|key| {
            format!(
                r#"{{"gene":"HBB","variant":"{key}","genotype":"het",
                "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (b, _) = run(
        "trans-construct",
        &format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
            "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
        ),
    );
    let facts = fact(&b, "monogenic_pathogenic", "HBB");
    assert_eq!(facts.len(), 1, "{facts:?}");
    assert_eq!(arr(facts[0], "variants").len(), 2);
    assert_eq!(st(facts[0], &["confidence", "level"]), "medium");
    let basis = st(facts[0], &["confidence", "basis"]);
    assert!(
        basis.contains("The phase assessment supports the phase."),
        "{basis}"
    );
    assert!(
        basis.contains("a known lab-construct site (HBB test site)"),
        "{basis}"
    );
    // One variant is clear and the other not checked: the pair is not checked.
    assert_eq!(st(facts[0], &["read_check", "status"]), "not_checked");
    assert_eq!(st(facts[0], &["read_check", "reason"]), "no BAM");
}

/// A hit at a known lab-construct site says so in its fact's limitations, once,
/// in the wording for what the read check found, and a pair says it for its
/// hits. A hit that the read check flagged joins no pair: the two hits stay two
/// facts, each with its own text only.
#[test]
fn a_construct_site_caveat_reaches_each_fact_and_its_pair() {
    use og_caveat::{CONSTRUCT_CAVEAT, CONSTRUCT_FLAGGED_CAVEAT};
    let sites = [5_227_100, 5_227_104];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr11:{pos} {reference}>{alternate}")
    });
    let clear = r#"{"check":"clear","note":"","construct":"HBB test site"}"#;
    let flagged = r#"{"check":"flagged","note":"check the reads","construct":"HBB test site"}"#;
    let elsewhere = r#"{"check":"clear","note":"","construct":null}"#;
    let limits = |name: &str, checks: [&str; 2]| -> Vec<Vec<String>> {
        let hits = sites
            .iter()
            .zip(checks)
            .map(|(pos, cdna)| {
                hit("chr11", *pos, "HBB", "het", "Pathogenic", 2, None).replacen(
                    "\"clinvar_condition\"",
                    &format!("\"cdna\":{cdna},\"clinvar_condition\""),
                    1,
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let rows = keys
            .iter()
            .map(|key| {
                format!(
                    r#"{{"gene":"HBB","variant":"{key}","genotype":"het",
                    "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                    keys[0], keys[1]
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let (b, _) = run(
            name,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let facts = fact(&b, "monogenic_pathogenic", "HBB");
        let pair = usize::from(!checks.contains(&flagged));
        assert_eq!(facts.len(), 2 - pair, "{name}: {facts:?}");
        let mut out: Vec<Vec<String>> = facts
            .iter()
            .map(|f| {
                assert_eq!(arr(f, "variants").len(), 1 + pair, "{name}");
                match get(f, &["limitations"]) {
                    Some(_) => arr(f, "limitations")
                        .iter()
                        .map(|l| st(l, &[]).to_owned())
                        .collect(),
                    None => Vec::new(),
                }
            })
            .collect();
        out.sort();
        out
    };
    let (plain, doubt) = (
        CONSTRUCT_CAVEAT.to_owned(),
        CONSTRUCT_FLAGGED_CAVEAT.to_owned(),
    );
    assert_eq!(limits("site-none", [elsewhere; 2]), [Vec::<String>::new()]);
    assert_eq!(limits("site-one", [clear, elsewhere]), [[plain.clone()]]);
    assert_eq!(limits("site-both", [clear; 2]), [[plain.clone()]]);
    assert_eq!(
        limits("site-one-flagged", [flagged, clear]),
        [[plain], [doubt.clone()]]
    );
    assert_eq!(
        limits("site-both-flagged", [flagged; 2]),
        [[doubt.clone()], [doubt]]
    );
}

#[test]
fn proven_gjb2_trans_keeps_equivalent_dfnb1a_names() {
    let sites = [20_189_400, 20_189_404];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr13:{pos} {reference}>{alternate}")
    });
    for (second_label, same) in [
        ("Autosomal recessive GJB2-related disorders", false),
        ("DFNB1A", true),
    ] {
        let hits = sites
            .into_iter()
            .zip(["Deafness, autosomal recessive 1A", second_label])
            .map(|(pos, label)| {
                hit("chr13", pos, "GJB2", "het", "Pathogenic", 2, None).replace(
                    r#""clinvar_condition":"""#,
                    &format!(r#""clinvar_condition":"{label}""#),
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let rows = keys
            .iter()
            .map(|key| {
                format!(
                    r#"{{"gene":"GJB2","variant":"{key}","genotype":"het",
                    "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                    keys[0], keys[1]
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let (b, _) = run(
            second_label,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let facts = fact(&b, "monogenic_pathogenic", "GJB2");
        assert_eq!(facts.len(), 1, "{facts:?}");
        assert_eq!(arr(facts[0], "variants").len(), 2);
        assert!(st(facts[0], &["summary"]).contains("separate copies"));
        assert_eq!(get(facts[0], &["condition"]).is_some(), same, "{facts:?}");
    }
}

#[test]
fn equivalent_first_alleles_do_not_hide_a_distinct_witness_endpoint() {
    // The invented reference has TA here. TA>TG represents the same
    // change as A>G one base later, but their saved raw keys differ.
    let first = (117_300_000, "TA", "TG");
    let equivalent_first = (117_300_001, "A", "G");
    let second = (117_300_004, "T", "A");
    let make_hit = |(pos, r, a)| {
        format!(
            r#"{{"stars":2,"chrom":"chr7","pos":{pos},"ref":"{r}","alt":"{a}",
            "genotype":"het","gene":"CFTR","significance":"Pathogenic","dp":35,"gq":60,
            "clinvar_condition":"Cystic fibrosis"}}"#
        )
    };
    let vrs_ids = [first, equivalent_first].map(|allele| {
        let (built, _) = run(
            &format!("equivalent-witness-allele-{}", allele.0),
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{}]}}}}"#,
                make_hit(allele)
            ),
        );
        let calls = fact(&built, "carrier", "CFTR");
        assert_eq!(calls.len(), 1, "{calls:?}");
        let id = st(&arr(calls[0], "variants")[0], &["vrs_id"]);
        assert!(id.starts_with("ga4gh:VA."), "{id}");
        id.to_owned()
    });
    assert_eq!(vrs_ids[0], vrs_ids[1]);

    for (name, other, distinct) in [
        ("different-endpoint", (117_300_008, "T", "A"), true),
        ("equivalent-endpoint", (117_300_004, "TA", "AA"), false),
    ] {
        let alleles = [first, equivalent_first, second, other];
        let keys = alleles.map(|(pos, r, a)| format!("chr7:{pos} {r}>{a}"));
        let rows = [(0, 0, 2), (2, 0, 2), (1, 1, 3), (3, 1, 3)]
            .map(|(index, left, right)| {
                format!(
                    r#"{{"gene":"CFTR","variant":"{}","genotype":"het",
                    "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                    keys[index], keys[left], keys[right]
                )
            })
            .join(",");
        let hits = alleles.map(make_hit).join(",");
        let (built, _) = run(
            name,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let calls = fact(&built, "monogenic_pathogenic", "CFTR");
        let positions: Vec<_> = calls
            .iter()
            .map(|call| {
                arr(call, "variants")
                    .iter()
                    .map(|variant| get(variant, &["pos"]).unwrap().clone())
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut expected = vec![vec![
            Value::Int(i128::from(first.0)),
            Value::Int(i128::from(second.0)),
        ]];
        if distinct {
            expected.push(vec![
                Value::Int(i128::from(equivalent_first.0)),
                Value::Int(i128::from(other.0)),
            ]);
        }
        assert_eq!(
            positions, expected,
            "{name}: distinct normalized pairs survive"
        );
    }
}

#[test]
fn each_proven_trans_pair_uses_the_surviving_facts_for_its_gene() {
    let sites = [117_300_000, 117_300_004, 117_300_008];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr7:{pos} {reference}>{alternate}")
    });
    let rows = [(0, 1), (1, 1), (2, 2)]
        .map(|(index, partner)| {
            format!(
                r#"{{"gene":"CFTR","variant":"{}","genotype":"het",
                "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[index], keys[0], keys[partner]
            )
        })
        .join(",");
    for count in [3, 2] {
        let hits = sites[..count]
            .iter()
            .map(|&pos| hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None))
            .collect::<Vec<_>>()
            .join(",");
        let (b, _) = run(
            &format!("trans-allele-index-{count}"),
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let calls = fact(&b, "monogenic_pathogenic", "CFTR");
        let pairs: Vec<_> = calls
            .iter()
            .map(|call| {
                arr(call, "variants")
                    .iter()
                    .map(|variant| get(variant, &["pos"]).unwrap().clone())
                    .collect::<Vec<_>>()
            })
            .collect();
        let expected = sites[1..count]
            .iter()
            .map(|&pos| {
                vec![
                    Value::Int(i128::from(sites[0])),
                    Value::Int(i128::from(pos)),
                ]
            })
            .collect::<Vec<_>>();
        assert_eq!(pairs, expected, "{calls:?}");
        for call in &calls {
            assert!(
                arr(call, "variants").iter().any(|variant| {
                    let id = og_facts::rules::fact_id(
                        "monogenic_pathogenic",
                        "CFTR",
                        st(variant, &["vrs_id"]),
                    );
                    st(call, &["id"]) == id
                }),
                "OwnHealth requires an ID derived from a cited VRS allele: {call:?}"
            );
        }
        if calls.len() == 2 {
            assert_ne!(st(calls[0], &["id"]), st(calls[1], &["id"]));
        }
    }
}

#[test]
fn cftr_export_uses_the_shared_clinical_assessment() {
    let [left, right] = [117_300_000, 117_300_004];
    let hits = [(left, 3), (right, 1)]
        .map(|(pos, stars)| hit("chr7", pos, "CFTR", "het", "Pathogenic", stars, None));
    let keys = [left, right].map(|pos| {
        let (r, a) = snv(pos);
        format!("chr7:{pos} {r}>{a}")
    });
    let trans = format!(
        r#","clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}"#,
        keys[0], keys[1]
    );
    let unphased = format!(
        r#","clinical_assessment":{{"version":6,"outcome":"unphased","witness":["{}","{}"]}}"#,
        keys[0], keys[1]
    );
    let unclear = r#","clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}"#;
    for (case, hit_count, assessment, expected_carriers, expected_review) in [
        ("single", 1, "", 1, 0),
        ("trans", 2, trans.as_str(), 0, 1),
        ("trans-one-unnamed", 2, trans.as_str(), 0, 1),
        ("unphased", 2, unphased.as_str(), 0, 2),
        ("cis-unclear", 2, unclear, 0, 2),
        ("one-trans-hit", 1, trans.as_str(), 0, 1),
    ] {
        let carrier_rows = keys[..hit_count].iter().map(|key| {
            format!(r#"{{"gene":"CFTR","variant":"{key}","genotype":"het","inheritance":"AR"{assessment}}}"#)
        }).collect::<Vec<_>>().join(",");
        let mut case_hits = hits[..hit_count].to_vec();
        if case == "trans-one-unnamed" {
            case_hits[1] = case_hits[1].replace(
                r#""clinvar_condition":"Cystic fibrosis""#,
                r#""clinvar_condition":"""#,
            );
        }
        let hits = case_hits.join(",");
        let (b, _) = run(
            case,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{carrier_rows}]}}}}"#,
            ),
        );
        assert_eq!(
            fact(&b, "carrier", "CFTR").len(),
            expected_carriers,
            "{case}: {:?}",
            facts(&b)
        );
        let reviews = fact(&b, "monogenic_pathogenic", "CFTR");
        assert_eq!(reviews.len(), expected_review, "{case}: {:?}", facts(&b));
        for review in reviews {
            let combined = matches!(case, "trans" | "trans-one-unnamed");
            assert_eq!(
                arr(review, "variants").len(),
                if combined { 2 } else { 1 },
                "{case}: {review:?}"
            );
            assert_eq!(
                st(review, &["summary"]).contains("separate copies"),
                combined,
                "{case}: {review:?}"
            );
            if case == "trans-one-unnamed" {
                assert!(get(review, &["condition"]).is_none());
            }
            if matches!(case, "unphased" | "cis-unclear") {
                assert_unresolved_phase_summary(st(review, &["summary"]));
            } else {
                assert!(
                    !st(review, &["summary"]).contains("If the variants are on different copies")
                );
            }
            if case == "cis-unclear" {
                let variant = &arr(review, "variants")[0];
                assert_eq!(st(variant, &["genotype", "gt"]), "0/1");
                assert!(st(review, &["summary"]).contains("could not resolve which copies"));
            }
            if case == "trans" {
                assert_eq!(st(review, &["evidence", "level"]), "E2");
                let native = st(review, &["evidence", "native"]);
                assert!(native.contains("variant 1: 3 stars"), "{native}");
                assert!(native.contains("variant 2: 1 star"), "{native}");
            }
            assert_eq!(
                get(review, &["confirm_clinically"]),
                Some(&Value::Bool(true))
            );
        }
    }
}

#[test]
fn acmg_condition_aliases_keep_carrier_facts_and_verified_trans() {
    let gaa = hit("chr17", 80_108_000, "GAA", "het", "Pathogenic", 2, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Pompe disease""#,
    );
    let (b, _) = run(
        "pompe-carrier",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{gaa}]}}}}"#),
    );
    let carriers = fact(&b, "carrier", "GAA");
    assert_eq!(carriers.len(), 1, "{:?}", facts(&b));
    assert_eq!(st(carriers[0], &["condition", "name"]), "Pompe disease");

    let sites = [51_936_100, 51_936_104];
    let keys = sites.map(|pos| {
        let (r, a) = snv(pos);
        format!("chr13:{pos} {r}>{a}")
    });
    let hits = sites
        .map(|pos| {
            hit("chr13", pos, "ATP7B", "het", "Pathogenic", 2, None).replace(
                r#""clinvar_condition":"""#,
                r#""clinvar_condition":"Wilson disease""#,
            )
        })
        .join(",");
    let rows = keys
        .iter()
        .map(|key| {
            format!(
                r#"{{"gene":"ATP7B","variant":"{key}","genotype":"het","inheritance":"AR",
                    "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (b, _) = run(
        "atp7b-acmg-trans",
        &format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
            "clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[{rows}]}}}}}},
            "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#,
        ),
    );
    let secondary = fact(&b, "acmg_sf", "ATP7B");
    assert_eq!(secondary.len(), 1, "{:?}", facts(&b));
    assert_eq!(arr(secondary[0], "variants").len(), 2);
    assert_eq!(st(secondary[0], &["condition", "inheritance"]), "AR");
    assert!(st(secondary[0], &["summary"]).contains("separate copies"));
}

#[test]
fn a_sample_name_other_than_the_folders_is_refused() {
    let dir = folder("other-sample", &full_sections());
    let e = build("SYN-02", &dir, &panels(), &mut genome())
        .err()
        .expect("refused");
    assert!(e.contains("SYN-01") && e.contains("SYN-02"), "{e}");
}

#[test]
fn a_one_site_gene_whose_site_cannot_be_cited_is_partly_assessed() {
    // The reference disagrees with ABCG2's site (rs2231142, chr4:88131171 G),
    // so the site has no VRS identifier: the call stays, its gene is partial.
    let dir = folder("uncited-site", &full_sections());
    let mut g = genome();
    g.0.insert(("chr4".to_owned(), 88_131_170), b'A');
    let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
    let f = fact(&b, "pgx", "ABCG2");
    assert_eq!(f.len(), 1);
    assert!(arr(f[0], "variants").is_empty(), "{:?}", f[0]);
    assert_eq!(st(f[0], &["value", "call_state"]), "ref");
    let row = coverage(&b, "ABCG2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("rs2231142"), "{row:?}");
    // With the right base the site is cited and the gene assessed.
    let (b, _) = run("cited-site", &full_sections());
    assert_eq!(arr(fact(&b, "pgx", "ABCG2")[0], "variants").len(), 1);
    assert_eq!(st(coverage(&b, "ABCG2")[0], &["state"]), "assessed");
}

#[test]
fn coverage_note_keeps_the_unread_exon_when_present() {
    let sections = full_sections();
    let (before, _) = run("without-worst-exon", &sections);
    let baseline = coverage(&before, "PMS2")[0];
    let note = st(baseline, &["note"]);
    assert_eq!(
        note,
        "81.0% of the gene had 10 or more reads of mapping quality 20 or more (segdup)"
    );

    let sections = sections.replace(
        r#""share":0.81,"status":"not read""#,
        r#""share":0.81,"status":"exon not read","worst_exon":{"exon":"PMS2:exon3","share":0.412}"#,
    );
    let (after, _) = run("with-worst-exon", &sections);
    let row = coverage(&after, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    assert_eq!(
        st(row, &["note"]),
        format!("{note}. Exon PMS2:exon3 was not read (41.2% callable)")
    );
}

/// On an exome step 16b judges genes on their coding exons: the note says
/// so, and a gene the exon table lacks is not assessed, not off the
/// reference.
#[test]
fn coverage_note_on_an_exome_names_the_coding_exons() {
    let sections = full_sections()
        .replace(
            r#"{"gene":"OR4F5","reasons":["segdup"],"share":0.0,"status":"not read"}"#,
            r#"{"gene":"OR4F5","reasons":["segdup"],"share":null,"status":"not assessed on an exome"}"#,
        )
        .replace(r#""not_read_owned":[]"#, r#""not_read_owned":[],"on_exons":true"#);
    let (b, _) = run("exome-coding-exons", &sections);
    assert_eq!(
        st(coverage(&b, "PMS2")[0], &["note"]),
        "81.0% of the gene's coding exons had 10 or more reads of mapping quality 20 or more (segdup)"
    );
    let or4f5 = coverage(&b, "OR4F5")[0];
    assert_eq!(st(or4f5, &["state"]), "not_assessed");
    assert_eq!(
        st(or4f5, &["note"]),
        "not assessed on an exome: step 16b's exon table has no coding exon of this gene"
    );
}

#[test]
fn coverage_note_keeps_unread_exons_without_clinvar() {
    let sections = swap("clinvar", r#""clinvar":{"state":"missing"}"#)
        .replace(
            r#""not_read":["#,
            r#""not_read":[
            {"gene":"PMS2","reasons":[],"share":0.95,"status":"exon not read",
             "worst_exon":{"exon":"PMS2:exon3","share":0.412}},
            {"gene":"GJB2","reasons":[],"share":0.95,"status":"exon not read",
             "worst_exon":{"exon":"GJB2:exon2","share":0.7}},"#,
        )
        .replace(
            r#"{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"},"#,
            "",
        );
    let (bundle, _) = run("unread-exons-without-clinvar", &sections);

    for (gene, panel, exon, share) in [
        ("PMS2", "acmg_sf_v3.3", "PMS2:exon3", "41.2"),
        ("GJB2", "carrier", "GJB2:exon2", "70.0"),
    ] {
        let row = coverage(&bundle, gene)[0];
        assert_eq!(st(row, &["panel"]), panel);
        assert_eq!(st(row, &["state"]), "not_assessed");
        assert_eq!(st(row, &["reason"]), "not_run");
        assert_eq!(
            st(row, &["note"]),
            format!(
                "the ClinVar screen (step 06) did not run. Exon {exon} was not read ({share}% callable)"
            )
        );
    }
}

#[test]
fn coverage_note_does_not_round_an_unread_exon_up_to_the_cutoff() {
    let sections = full_sections().replace(
        r#""share":0.81,"status":"not read""#,
        r#""share":0.95,"status":"exon not read","worst_exon":{"exon":"PMS2:exon3","share":0.8999}"#,
    );
    let (bundle, _) = run("unread-exon-below-cutoff", &sections);
    let row = coverage(&bundle, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    let note = st(row, &["note"]);
    assert!(
        note.contains("PMS2:exon3 was not read (89.9% callable)"),
        "{note}"
    );
}

#[test]
fn a_carrier_or_unread_gene_with_a_pgx_call_is_partly_assessed() {
    // CFTR and VKORC1 are on the CPIC and carrier lists. At mean depth 4.2
    // the carrier screen cannot show their reads were there, so the PGx call
    // makes them partial, never assessed; CYP2C19, on no carrier list, stays
    // assessed on its call.
    let cftr = r#"{"gene":"CFTR","diplotype":"No CPIC variants found/No CPIC variants found","phenotype":"n/a","status":"normal"},"#;
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":4.2}}"#,
    )
    .replacen("\"genes\":[", &format!("\"genes\":[{cftr}"), 1);
    let (b, _) = run("carrier-pgx-low-depth", &low);
    for g in ["VKORC1", "CFTR"] {
        let row = coverage(&b, g)[0];
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "low_depth"),
            "{g}: {row:?}"
        );
        let note = st(row, &["note"]);
        assert!(note.contains("PGx call") && note.contains("4.2"), "{note}");
    }
    assert_eq!(st(coverage(&b, "CYP2C19")[0], &["state"]), "assessed");
    // Step 16b could not read CYP2B6: its PGx call does not make it assessed.
    let cyp2b6 = r#"{"gene":"CYP2B6","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"},"#;
    let unread = full_sections()
        .replacen("\"genes\":[", &format!("\"genes\":[{cyp2b6}"), 1)
        .replacen(
            "\"not_read\":[",
            r#""not_read":[{"gene":"CYP2B6","reasons":["segdup"],"share":0.41,"status":"not read"},"#,
            1,
        );
    let (b, _) = run("unread-pgx", &unread);
    let row = coverage(&b, "CYP2B6")[0];
    // Step 16b's own reason and callable share stay on the row.
    assert_eq!(
        (st(row, &["state"]), st(row, &["reason"])),
        ("partial", "paralog"),
        "{row:?}"
    );
    assert_eq!(get(row, &["fraction_callable"]), Some(&Value::Float(0.41)));
    let note = st(row, &["note"]);
    assert!(
        note.contains("PGx call") && note.contains("41.0%"),
        "{note}"
    );
    // Read at full depth, VKORC1 is assessed. CFTR's row names the hit the
    // file left out, and that only its PGx sites were checked one by one.
    let (b, _) = run(
        "carrier-pgx-read",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{cftr}"), 1),
    );
    assert_eq!(st(coverage(&b, "VKORC1")[0], &["state"]), "assessed");
    let note = st(coverage(&b, "CFTR")[0], &["note"]);
    assert!(
        note.contains("was left out of this file")
            && note.contains("the rest of the gene is assessed on mean depth only")
            && !note.contains("PGx call only"),
        "{note}"
    );
}

#[test]
fn an_x_linked_dominant_gene_is_never_a_carrier_finding() {
    // MECP2 is XLD in carrier_genes.tsv: a woman with one pathogenic change
    // can be affected, so the finding is monogenic, never "carrier".
    let pos = 154_030_000;
    let sections = full_sections().replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{},",
            hit("chrX", pos, "MECP2", "het", "Pathogenic", 2, None)
        ),
        1,
    );
    let (b, _) = run("xld", &sections);
    assert!(fact(&b, "carrier", "MECP2").is_empty(), "{:?}", facts(&b));
    assert_eq!(fact(&b, "monogenic_pathogenic", "MECP2").len(), 1);
}

#[test]
fn an_ambiguous_pgx_call_is_left_out_and_its_gene_partial() {
    let ambiguous = r#"{"gene":"CYP2C9","diplotype":"*1/*2 (1 of 2 possible)","phenotype":"ambiguous: one of Normal Metabolizer, Intermediate Metabolizer","status":"ambiguous"},"#;
    let (b, _) = run_with(
        "pgx-ambiguous",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{ambiguous}"), 1),
        |dir| {
            report_call(
                dir,
                "CYP2C9",
                &[
                    report_diplotype("CYP2C9", "*1/*2", "Normal Metabolizer"),
                    report_diplotype("CYP2C9", "*1/*3", "Intermediate Metabolizer"),
                ],
            );
        },
    );
    assert!(fact(&b, "pgx", "CYP2C9").is_empty(), "{:?}", facts(&b));
    let row = coverage(&b, "CYP2C9")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains("possible diplotypes"),
        "{row:?}"
    );
}

#[test]
fn an_incomplete_pgx_call_is_left_out_and_its_gene_partial() {
    // Issue #411, plat-49: step 27 marks CYP2C19 *38/*38 `incomplete` when
    // PharmCAT never read rs4244285 (the *2 site). That call is not proven
    // normal, so it brings no reference call and no standard-dose guidance:
    // it is left out like an ambiguous call, and its gene is partial.
    let normal = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let sections = full_sections();
    assert!(sections.contains(normal));
    let (b, _) = run_with(
        "pgx-incomplete",
        &sections.replace(
            normal,
            r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer [incomplete: positions not read: rs4244285]","status":"incomplete"}"#,
        ),
        |dir| report_unread(dir, "CYP2C19", "rs4244285"),
    );
    assert!(fact(&b, "pgx", "CYP2C19").is_empty(), "{:?}", facts(&b));
    let row = coverage(&b, "CYP2C19")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("never read"), "{row:?}");
}

#[test]
fn a_non_normal_pgx_call_with_unread_positions_keeps_its_phenotype_at_medium_confidence() {
    // Issue #411, plat-49: a non-normal call stays non-normal with the mark
    // `[incomplete: positions not read: ...]` on its phenotype. The fact
    // keeps the phenotype without the mark, on the fact and on its
    // guidance; its confidence is medium and its gene partial.
    let nat2 = r#"{"gene":"NAT2","diplotype":"*1/*1","phenotype":"Rapid Metabolizer [incomplete: positions not read: rs200893121]","status":"non-normal"},"#;
    let (b, _) = run_with(
        "pgx-unread-non-normal",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{nat2}"), 1),
        |dir| report_unread(dir, "NAT2", "rs200893121"),
    );
    let found = fact(&b, "pgx", "NAT2");
    assert_eq!(found.len(), 1, "{:?}", facts(&b));
    let f = found[0];
    assert_eq!(st(f, &["value", "phenotype"]), "Rapid Metabolizer", "{f:?}");
    assert_eq!(st(f, &["confidence", "level"]), "medium", "{f:?}");
    assert!(
        st(f, &["confidence", "basis"]).contains("rs200893121"),
        "{f:?}"
    );
    let guidance = arr(f, "drug_guidance");
    assert!(!guidance.is_empty(), "{f:?}");
    for g in guidance {
        assert_eq!(st(g, &["phenotype"]), "Rapid Metabolizer", "{g:?}");
    }
    assert!(
        !b.warnings.iter().any(|w| w.starts_with("NAT2: phenotype")),
        "{:?}",
        b.warnings
    );
    let row = coverage(&b, "NAT2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("rs200893121"), "{row:?}");
    // The call is in the file: the note names the unread position, never a
    // call that was left out.
    assert!(!st(row, &["note"]).contains("left out"), "{row:?}");
}

#[test]
fn a_phenotype_from_pharmcats_drug_annotations_keeps_its_term_at_medium_confidence() {
    // Step 27 gives a gene PharmCAT left Indeterminate at gene level the
    // phenotype its drug annotations agree on, with a note. The fact keeps
    // the phenotype, on the fact and its guidance, at medium confidence,
    // with the note in the basis; also beside an unread-position mark.
    let note = og_pgx::guidance::INDETERMINATE_NOTE;
    for (name, extra) in [
        ("pgx-drug-level", ""),
        (
            "pgx-drug-level-unread",
            " [incomplete: positions not read: rs200893121]",
        ),
    ] {
        let nat2 = format!(
            r#"{{"gene":"NAT2","diplotype":"*1/*1","phenotype":"Rapid Metabolizer [{note}]{extra}","status":"non-normal"}},"#
        );
        let (b, _) = run_with(
            name,
            &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{nat2}"), 1),
            |dir| {
                if !extra.is_empty() {
                    report_unread(dir, "NAT2", "rs200893121");
                }
            },
        );
        let found = fact(&b, "pgx", "NAT2");
        assert_eq!(found.len(), 1, "{name}: {:?}", facts(&b));
        let f = found[0];
        assert_eq!(st(f, &["value", "phenotype"]), "Rapid Metabolizer", "{f:?}");
        assert_eq!(st(f, &["confidence", "level"]), "medium", "{f:?}");
        assert!(st(f, &["confidence", "basis"]).contains(note), "{f:?}");
        for g in arr(f, "drug_guidance") {
            assert_eq!(st(g, &["phenotype"]), "Rapid Metabolizer", "{g:?}");
        }
        assert!(
            !b.warnings.iter().any(|w| w.starts_with("NAT2: phenotype")),
            "{name}: {:?}",
            b.warnings
        );
    }
}

/// The mark of a saved row names the positions PharmCAT never read. A row
/// that marks other positions than the report does now is a copy of
/// another report: no fact. The control is the row with the report's own
/// position.
#[test]
fn a_saved_mark_of_other_positions_than_the_reports_is_no_fact() {
    let note = og_pgx::guidance::INDETERMINATE_NOTE;
    let built = |name: &str, saved: &str| {
        let nat2 = format!(
            r#"{{"gene":"NAT2","diplotype":"*1/*1","phenotype":"Rapid Metabolizer [{note}] [incomplete: positions not read: {saved}]","status":"non-normal"}},"#
        );
        run_with(
            name,
            &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{nat2}"), 1),
            |dir| report_unread(dir, "NAT2", "rs200893121"),
        )
        .0
    };
    let b = built("unread-same", "rs200893121");
    let found = fact(&b, "pgx", "NAT2");
    assert_eq!(found.len(), 1, "{:?}", coverage(&b, "NAT2"));
    assert_eq!(st(found[0], &["confidence", "level"]), "medium");
    for (name, saved) in [
        ("unread-other", "rs456"),
        ("unread-more", "rs200893121, rs456"),
        ("unread-fewer", ""),
        ("unread-case", "RS200893121"),
    ] {
        let b = built(name, saved);
        let found = fact(&b, "pgx", "NAT2");
        assert!(found.is_empty(), "{name}: {found:?}");
        let row = coverage(&b, "NAT2")[0];
        assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
        assert!(
            st(row, &["note"]).contains(&format!(
                "PharmCAT's report has positions of the gene that it did not read (rs200893121), and the saved summary names others ({saved})"
            )),
            "{name}: {row:?}"
        );
    }
}

/// A saved row is a copy of the gene's result in PharmCAT's report. Without
/// a result of the gene in the report as it is now, nothing shows that the
/// row is the current result: no fact, and the gene is partial. The report
/// may be missing or unreadable, may not name the gene, or may name it with
/// no diplotype (an empty list, `null`, or `null` in place of the entry).
/// The control is the same folder with the report as the run left it.
#[test]
fn a_saved_row_without_a_result_in_the_report_is_no_fact() {
    let entry = r#""CYP2C19":{"geneSymbol":"CYP2C19""#;
    let renamed = r#""CYP2C19_gone":{"geneSymbol":"CYP2C19_gone""#;
    let rename = |report: &str, with: &str| {
        assert_eq!(report.matches(entry).count(), 1);
        report.replace(entry, &format!("{with}{renamed}"))
    };
    let omitted = |dir: &Path| edit_report(dir, |report| rename(report, ""));
    let named_null = |dir: &Path| edit_report(dir, |report| rename(report, r#""CYP2C19":null,"#));
    let named_text =
        |dir: &Path| edit_report(dir, |report| rename(report, r#""CYP2C19":"no result","#));
    let empty_list = |dir: &Path| report_call(dir, "CYP2C19", &[]);
    let null_list = |dir: &Path| {
        edit_report(dir, |report| {
            let (open, close) = diplotype_list(report, "CYP2C19");
            format!("{}null{}", &report[..open - 1], &report[close + 1..])
        });
    };
    let missing = |dir: &Path| {
        std::fs::remove_file(dir.join(format!("pharmcat/{SAMPLE}.report.json"))).unwrap();
    };
    let unreadable = |dir: &Path| edit_report(dir, |_| "not a report".to_owned());
    let no_genes = |dir: &Path| edit_report(dir, |_| r#"{"genes":{}}"#.to_owned());
    type State<'a> = (&'a str, &'a dyn Fn(&Path));
    let states: [State; 8] = [
        ("omitted", &omitted),
        ("named-null", &named_null),
        ("named-text", &named_text),
        ("empty-list", &empty_list),
        ("null-list", &null_list),
        ("missing", &missing),
        ("unreadable", &unreadable),
        ("no-genes", &no_genes),
    ];
    for (name, change) in states {
        let (b, _) = run_with(&format!("no-entry-{name}"), &full_sections(), change);
        let found = fact(&b, "pgx", "CYP2C19");
        assert!(found.is_empty(), "{name}: {found:?}");
        let row = coverage(&b, "CYP2C19")[0];
        assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
        assert!(
            st(row, &["note"]).contains("PharmCAT's report gives no result of the gene now"),
            "{name}: {row:?}"
        );
        // The other genes keep their own rows while the report holds them.
        let others = !fact(&b, "pgx", "VKORC1").is_empty();
        let whole_report_gone = matches!(name, "missing" | "unreadable" | "no-genes");
        assert_eq!(others, !whole_report_gone, "{name}");
    }
    let (b, _) = run("no-entry-control", &full_sections());
    let found = fact(&b, "pgx", "CYP2C19");
    assert_eq!(found.len(), 1);
    assert_eq!(st(found[0], &["confidence", "level"]), "high");
    assert_eq!(st(coverage(&b, "CYP2C19")[0], &["state"]), "assessed");
}

/// pypgx's probable CYP2D6 call is supported without PharmCAT, so the fact
/// stays. The guidance is PharmCAT's: it goes with the fact only from a
/// call of the report that has a source to trust and the fact's phenotype.
/// A call whose source the report does not give (`NONE`, or no
/// `callSource`), and a call with another phenotype, bring none. The
/// control is PharmCAT's own call with the same phenotype.
#[test]
fn a_probable_cyp2d6_fact_takes_guidance_only_from_a_trusted_call_of_its_phenotype() {
    let source = r#""geneSymbol":"CYP2D6","chr":null,"phased":false,"callSource":"OUTSIDE""#;
    let with_source = |dir: &Path, to: &str| {
        edit_report(dir, |report| {
            assert_eq!(report.matches(source).count(), 1);
            report.replace(source, to)
        });
    };
    let cases: [(&str, String, &str, Option<&str>); 5] = [
        (
            "none",
            source.replace("OUTSIDE", "NONE"),
            "Poor Metabolizer",
            Some("PharmCAT's report does not say where it came from"),
        ),
        (
            "no-source",
            source.replace(r#","callSource":"OUTSIDE""#, ""),
            "Poor Metabolizer",
            Some("PharmCAT's report does not say where it came from"),
        ),
        (
            "other-phenotype",
            source.replace("OUTSIDE", "MATCHER"),
            "Intermediate Metabolizer",
            Some(
                "PharmCAT's report gives this call the phenotype Intermediate Metabolizer, and the call exported here has the phenotype Poor Metabolizer",
            ),
        ),
        (
            "none-other-phenotype",
            source.replace("OUTSIDE", "NONE"),
            "Normal Metabolizer",
            Some("PharmCAT's report does not say where it came from"),
        ),
        (
            "trusted",
            source.replace("OUTSIDE", "MATCHER"),
            "Poor Metabolizer",
            None,
        ),
    ];
    for (name, to, phenotype, why) in cases {
        let (b, _) = run_with(
            &format!("probable-guidance-{name}"),
            &full_sections(),
            |dir| {
                // The report gives the probable pair, and its recommendations
                // are for that pair. Step 36 passes nothing on.
                cyp2d6_report_pair(dir, "*3/*4");
                report_call(
                    dir,
                    "CYP2D6",
                    &[report_diplotype("CYP2D6", "*3/*4", phenotype)],
                );
                with_source(dir, &to);
                step36_rows(
                    dir,
                    &["CYP2D6\tindeterminate\tno\tonly one caller made a call\tpypgx"],
                );
            },
        );
        let found = fact(&b, "pgx", "CYP2D6");
        assert_eq!(found.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
        let d6 = found[0];
        assert_eq!(st(d6, &["value", "diplotype"]), "*3/*4", "{name}");
        assert_eq!(
            st(d6, &["value", "phenotype"]),
            "Poor Metabolizer",
            "{name}"
        );
        assert_eq!(st(d6, &["confidence", "level"]), "medium", "{name}");
        let limits = format!("{:?}", arr(d6, "limitations"));
        match why {
            Some(why) => {
                assert!(get(d6, &["drug_guidance"]).is_none(), "{name}: {d6:?}");
                assert!(
                    limits.contains("PharmCAT's drug guidance for CYP2D6 is left out")
                        && limits.contains(why),
                    "{name}: {limits}"
                );
            }
            None => {
                assert!(!arr(d6, "drug_guidance").is_empty(), "{name}: {d6:?}");
                assert!(!limits.contains("is left out"), "{name}: {limits}");
            }
        }
    }
}

/// The agreed pair that stands in for a saved row with no single call is
/// supported by the two read-level callers. Its guidance is PharmCAT's, and
/// goes with the fact only when the report's call of the pair has the
/// phenotype CPIC's table gives the pair. The pair *4/*5 has no function:
/// a report that calls it an Intermediate Metabolizer brings no guidance.
#[test]
fn an_agreed_pair_that_stands_in_takes_no_guidance_of_another_phenotype() {
    let agreed = r#"{"calls":{"PharmCAT":"not called","pypgx":"*4/*5","Cyrius":"*4/*5"},"agree":true,
        "consensus":{"result":"*4/*5","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    for (name, phenotype, guided) in [
        ("same", "Poor Metabolizer", true),
        ("other", "Intermediate Metabolizer", false),
        ("normal", "Normal Metabolizer", false),
    ] {
        let dir = folder_with(&format!("handed-guidance-{name}"), &full_sections(), agreed);
        cyp2d6_handed_over(&dir, "*4/*5");
        // The report's call of the pair is PharmCAT's own: an outside call
        // of a row that says not called brings no guidance at all.
        cyp2d6_own_call(&dir);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", "*4/*5", phenotype)],
        );
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let found = fact(&b, "pgx", "CYP2D6");
        assert_eq!(found.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
        let d6 = found[0];
        assert_eq!(st(d6, &["value", "diplotype"]), "*4/*5", "{name}");
        assert_eq!(st(d6, &["confidence", "level"]), "high", "{name}");
        let limits = format!("{:?}", arr(d6, "limitations"));
        if guided {
            assert!(!arr(d6, "drug_guidance").is_empty(), "{name}: {d6:?}");
            assert!(!limits.contains("is left out"), "{name}: {limits}");
        } else {
            assert!(get(d6, &["drug_guidance"]).is_none(), "{name}: {d6:?}");
            assert!(
                limits.contains(&format!(
                    "PharmCAT's drug guidance for CYP2D6 is left out: PharmCAT's report gives this call the phenotype {phenotype}, and the call exported here has the phenotype Poor Metabolizer"
                )),
                "{name}: {limits}"
            );
        }
    }
}

/// CPIC's table gives some pairs no phenotype (a copy count it does not
/// list). The agreed pair that stands in for the saved row is still the
/// genome's call, so the fact stays. Nothing shows that the phenotype of
/// PharmCAT's report, which chose the guidance, is the pair's: the guidance
/// is left out, whatever phenotype the report names.
#[test]
fn an_agreed_pair_with_no_phenotype_in_cpic_table_takes_no_guidance() {
    let pair = "*1/*10x3";
    let agreed = format!(
        r#"{{"calls":{{"PharmCAT":"not called","pypgx":"{pair}","Cyrius":"{pair}"}},"agree":true,
        "consensus":{{"result":"{pair}","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null}},"probable":null}}"#
    );
    for (name, phenotype) in [
        ("poor", "Poor Metabolizer"),
        ("normal", "Normal Metabolizer"),
        ("indeterminate", "Indeterminate"),
        ("no-result", "No Result"),
    ] {
        let dir = folder_with(
            &format!("handed-no-phenotype-{name}"),
            &full_sections(),
            &agreed,
        );
        cyp2d6_handed_over(&dir, pair);
        cyp2d6_own_call(&dir);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", pair, phenotype)],
        );
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let found = fact(&b, "pgx", "CYP2D6");
        assert_eq!(found.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
        let d6 = found[0];
        assert_eq!(st(d6, &["value", "diplotype"]), pair, "{name}");
        assert!(get(d6, &["value", "phenotype"]).is_none(), "{name}: {d6:?}");
        assert!(get(d6, &["drug_guidance"]).is_none(), "{name}: {d6:?}");
        let limits = format!("{:?}", arr(d6, "limitations"));
        assert!(
            limits.contains(&format!(
                "PharmCAT's drug guidance for CYP2D6 is left out: PharmCAT's report gives this call the phenotype {phenotype}, and CPIC's table gives {pair} none to check it against"
            )),
            "{name}: {limits}"
        );
    }
}

/// The agreed pair that stands in for a saved row can be PharmCAT's own
/// call in the report (`MATCHER`), on positions PharmCAT never read. The
/// agreement does not read those positions for PharmCAT: the fact gets what
/// a saved row with that mark gets. A phenotype that names no changed
/// function is not proven, so no fact. Another phenotype keeps the fact, at
/// medium confidence, with the positions named. The control is the same
/// call with every position read.
#[test]
fn an_agreed_pair_that_stands_in_keeps_the_positions_pharmcat_never_read() {
    let agreed = |pair: &str| {
        format!(
            r#"{{"calls":{{"PharmCAT":"not called","pypgx":"{pair}","Cyrius":"{pair}"}},"agree":true,
        "consensus":{{"result":"{pair}","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null}},"probable":null}}"#
        )
    };
    for (name, pair, phenotype, unread, want) in [
        ("read", "*4/*5", "Poor Metabolizer", false, Some("high")),
        ("unread", "*4/*5", "Poor Metabolizer", true, Some("medium")),
        (
            "normal-read",
            "*2/*35",
            "Normal Metabolizer",
            false,
            Some("high"),
        ),
        ("normal-unread", "*2/*35", "Normal Metabolizer", true, None),
    ] {
        let dir = folder_with(
            &format!("handed-unread-{name}"),
            &full_sections(),
            &agreed(pair),
        );
        cyp2d6_handed_over(&dir, pair);
        cyp2d6_own_call(&dir);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", pair, phenotype)],
        );
        if unread {
            report_unread(&dir, "CYP2D6", "rs16947");
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let found = fact(&b, "pgx", "CYP2D6");
        let row = coverage(&b, "CYP2D6")[0];
        match want {
            Some(level) => {
                assert_eq!(found.len(), 1, "{name}: {row:?}");
                let d6 = found[0];
                assert_eq!(st(d6, &["value", "diplotype"]), pair, "{name}");
                assert_eq!(st(d6, &["confidence", "level"]), level, "{name}: {d6:?}");
                assert_eq!(
                    st(d6, &["confidence", "basis"])
                        .contains("PharmCAT never read a defining position: rs16947"),
                    unread,
                    "{name}: {d6:?}"
                );
                assert_eq!(
                    st(row, &["state"]),
                    if unread { "partial" } else { "assessed" },
                    "{name}: {row:?}"
                );
            }
            None => {
                assert!(found.is_empty(), "{name}: {found:?}");
                assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
                assert!(
                    st(row, &["note"]).contains("PharmCAT never read a position that defines one of its alleles, so its call is not proven"),
                    "{name}: {row:?}"
                );
            }
        }
    }
}

#[test]
fn guidance_belongs_to_the_call_the_fact_holds() {
    // PharmCAT's report holds an outside CYP2D6 call (*1/*3) that step 27
    // did not confirm; the fact holds pypgx's probable *3/*4, so none of
    // the *1/*3 guidance goes with it.
    let (b, _) = run("guidance-stale-outside", &full_sections());
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*3/*4");
    assert!(get(d6, &["drug_guidance"]).is_none(), "{d6:?}");
    // PharmCAT's own call keeps its guidance.
    assert!(!arr(fact(&b, "pgx", "CYP2C19")[0], "drug_guidance").is_empty());
}

fn voriconazole_export(name: &str, annotations: &str) -> Built {
    let sections = full_sections().replace(
        r#""gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal""#,
        r#""gene":"CYP2C19","diplotype":"*1/*17","phenotype":"Rapid Metabolizer","status":"non-normal""#,
    );
    let dir = folder(name, &sections);
    let dpwg = r#"{"classification":"Actionable",
        "drugRecommendation":"Synthetic DPWG recommendation.",
        "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
    let report = format!(
        r#"{{"genes":{{"CYP2C19":{{"sourceDiplotypes":[
            {{"label":"*1/*17","phenotypes":["Rapid Metabolizer"]}}
        ]}}}},"drugs":{{
            "CPIC Guideline Annotation":{{"voriconazole":{{
                "guidelines":[{{"annotations":[{annotations}]}}]
            }}}},
            "DPWG Guideline Annotation":{{"voriconazole":{{
                "guidelines":[{{"annotations":[{dpwg},{dpwg}]}}]
            }}}}
        }}}}"#
    );
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

/// When joint drug guidance (amitriptyline) rests on an outside-call CYP2D6
/// (unmarked) and a genotyping-array CYP2C19, the exported CYP2D6 fact carries
/// the array limitation for CYP2C19 and drops to low confidence.
#[test]
fn joint_guidance_carries_array_limitation_from_co_gene() {
    let sections = full_sections()
        .replace(
            r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
            r#"{"gene":"CYP2D6","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}"#,
        )
        .replace(
            r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#,
            r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal","call_source":"genotyping array"}"#,
        );
    let dir = folder_with("pgx-joint-array-cogene", &sections, &cyp2d6_agreed(true));
    std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        "Gene	Result	Outside_call	Reason	Evidence
CYP2D6	*1/*1	yes	confirmed	cyrius=*1/*1; pypgx=*1/*1
",
    )
    .unwrap();
    let report = r#"{"genes":{
        "CYP2C19":{"sourceDiplotypes":[{"label":"*38/*38","phenotypes":["Normal Metabolizer"]}]},
        "CYP2D6":{"callSource":"OUTSIDE","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}
    },"drugs":{"CPIC Guideline Annotation":{"amitriptyline":{
        "guidelines":[{"annotations":[{"classification":"Strong",
            "drugRecommendation":"Synthetic joint recommendation for CYP2C19 normal and CYP2D6 normal.",
            "phenotypes":{"CYP2C19":"Normal Metabolizer","CYP2D6":"Normal Metabolizer"},
            "genotypes":[{"diplotypes":[
                {"gene":"CYP2C19","label":"*38/*38"},{"gene":"CYP2D6","label":"*1/*1"}]}]}]}]
    }}}}"#;
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6_all = fact(&b, "pgx", "CYP2D6");
    assert_eq!(d6_all.len(), 1, "expected one CYP2D6 fact: {d6_all:?}");
    let d6 = d6_all[0];
    let dg = match get(d6, &["drug_guidance"]) {
        Some(Value::Array(a)) => a.as_slice(),
        other => panic!("missing value.drug_guidance: {other:?}"),
    };
    assert!(
        dg.iter().any(|v| {
            get(v, &["drug"]).is_some_and(
                |d| matches!(d, Value::Str(n) if n.eq_ignore_ascii_case("amitriptyline")),
            )
        }),
        "joint amitriptyline recommendation must be exported: {dg:?}"
    );
    assert_eq!(st(d6, &["confidence", "level"]), "low");
    assert!(
        st(d6, &["confidence", "basis"]).contains("CYP2C19")
            && st(d6, &["confidence", "basis"]).contains("Genotyping array call"),
        "CYP2D6 basis names co-gene array source: {}",
        st(d6, &["confidence", "basis"])
    );
    assert!(
        arr(d6, "limitations").iter().any(|v| {
            matches!(v, Value::Str(t) if t.contains("CYP2C19") && t.contains("Genotyping array call"))
        }),
        "CYP2D6 limitations carry co-gene array limitation: {:?}",
        arr(d6, "limitations")
    );
}

/// When PharmCAT left CYP2D6 `not called` with an array `call_source` and a
/// verified PyPGx BAM call replaces it (`from_row == false`), the exported
/// CYP2D6 fact does not inherit the array limitation or drop to low confidence.
#[test]
fn pypgx_replacement_for_uncalled_cyp2d6_does_not_inherit_array_source() {
    let sections = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called","call_source":"genotyping array"}"#,
    );
    let dir = folder("pgx-pypgx-replaces-array-nocall", &sections);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6");
    assert_eq!(d6.len(), 1, "expected exactly one CYP2D6 fact, got {d6:?}");
    let f = d6[0];
    assert_eq!(st(f, &["value", "diplotype"]), "*3/*4");
    assert_eq!(st(f, &["confidence", "level"]), "medium");
    assert!(
        !st(f, &["confidence", "basis"]).contains("Genotyping array call"),
        "PyPGx replacement must not inherit array basis: {}",
        st(f, &["confidence", "basis"])
    );
    assert!(
        !arr(f, "limitations")
            .iter()
            .any(|v| matches!(v, Value::Str(t) if t.contains("Genotyping array call"))),
        "PyPGx replacement must not inherit array limitation: {:?}",
        arr(f, "limitations")
    );
}

#[test]
fn a_pharmcat_report_of_unknown_origin_says_so_on_its_facts() {
    let note = og_pgx::origin::NOT_RECORDED;
    let sections = full_sections().replace(
        r#""data":{"version":"3.4.0"}"#,
        &format!(r#""data":{{"version":"3.4.0","origin":"{note}"}}"#),
    );
    assert!(sections.contains(note));
    let limits = |sections: &str, name: &str| {
        let built = build(SAMPLE, &folder(name, sections), &panels(), &mut genome()).unwrap();
        let c19 = fact(&built, "pgx", "CYP2C19")[0];
        let said = matches!(get(c19, &["limitations"]), Some(Value::Array(l)) if l.contains(&Value::Str(note.to_owned())));
        (said, built.warnings.iter().any(|w| w == note))
    };
    assert_eq!(limits(&sections, "origin-unknown"), (true, true));
    assert_eq!(limits(&full_sections(), "origin-known"), (false, false));
}

#[test]
fn export_keeps_distinct_cpic_populations_and_the_dpwg_row() {
    let adult = r#"{"population":"adults","classification":"Moderate",
        "drugRecommendation":"Consider an alternative.",
        "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
    let child = adult.replace("adults", "pediatrics").replace(
        "Consider an alternative.",
        "Start with standard dosing and monitor levels.",
    );
    let exported = voriconazole_export("voriconazole-scoped", &format!("{child},{adult},{child}"));
    let c19 = fact(&exported, "pgx", "CYP2C19")[0];
    let guidance: Vec<_> = arr(c19, "drug_guidance")
        .iter()
        .map(|g| (st(g, &["source"]), st(g, &["recommendation"])))
        .collect();
    assert_eq!(
        guidance,
        [
            (
                "CPIC",
                "children [pediatrics]: Start with standard dosing and monitor levels."
            ),
            ("CPIC", "adults: Consider an alternative."),
            ("DPWG", "Synthetic DPWG recommendation."),
        ]
    );
    assert!(get(c19, &["limitations"]).is_none());
}

#[test]
fn export_keeps_only_guidance_shared_by_all_possible_diplotypes() {
    let sections = full_sections().replace(
        r#""gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal""#,
        r#""gene":"CYP2C19","diplotype":"*1/*17 (1 of 2 possible)","phenotype":"Rapid Metabolizer","status":"non-normal""#,
    );
    let dir = folder("voriconazole-possible", &sections);
    let row = |scope: &str, recommendation: &str, label: &str| {
        format!(
            r#"{{"population":"{scope}","classification":"Moderate",
            "drugRecommendation":"{recommendation}",
            "genotypes":[{{"diplotypes":[{{"gene":"CYP2C19","label":"{label}"}}]}}]}}"#
        )
    };
    let adult_one = row("adults", "Shared adult recommendation.", "*1/*17");
    let adult_two = row("adults", "Shared adult recommendation.", "*2/*17");
    let child_one = row("pediatrics", "First pediatric recommendation.", "*1/*17");
    let child_two = row("pediatrics", "Second pediatric recommendation.", "*2/*17");
    let report = format!(
        r#"{{"genes":{{"CYP2C19":{{"sourceDiplotypes":[
            {{"label":"*1/*17","phenotypes":["Rapid Metabolizer"]}},
            {{"label":"*2/*17","phenotypes":["Rapid Metabolizer"]}}
        ]}}}},"drugs":{{"CPIC Guideline Annotation":{{"voriconazole":{{
            "guidelines":[{{"annotations":[{adult_one},{adult_two},{child_one},{child_two}]}}]
        }}}}}}}}"#
    );
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    let exported = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let c19 = fact(&exported, "pgx", "CYP2C19")[0];
    let rows = arr(c19, "drug_guidance");
    assert_eq!(rows.len(), 1, "{rows:?}");
    assert_eq!(
        st(&rows[0], &["recommendation"]),
        "adults: Shared adult recommendation."
    );
    assert!(
        arr(c19, "limitations")
            .iter()
            .any(|note| matches!(note, Value::Str(note) if note.contains("possible diplotypes"))),
        "{c19:?}"
    );
}

#[test]
fn export_deduplicates_whitespace_in_matching_cpic_classifications() {
    let row = r#"{"classification":"Moderate",
        "drugRecommendation":"Synthetic recommendation.",
        "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
    let spaced = row.replace("Moderate", " Moderate ");
    let b = voriconazole_export("voriconazole-whitespace", &format!("{row},{spaced}"));
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    let rows = arr(c19, "drug_guidance");
    let cpic: Vec<_> = rows
        .iter()
        .filter(|g| st(g, &["source"]) == "CPIC")
        .collect();
    assert_eq!(cpic.len(), 1, "{rows:?}");
    assert_eq!(st(cpic[0], &["level"]), "Moderate");
    assert!(get(c19, &["limitations"]).is_none());
}

#[test]
fn export_withholds_conflicting_cpic_rows_without_scope() {
    let first = r#"{"classification":"Moderate",
        "drugRecommendation":"Consider an alternative.",
        "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
    let second = first.replace(
        "Consider an alternative.",
        "Start with standard dosing and monitor levels.",
    );
    let exported = voriconazole_export("voriconazole-unscoped", &format!("{first},{second}"));
    let c19 = fact(&exported, "pgx", "CYP2C19")[0];
    let guidance = arr(c19, "drug_guidance");
    assert_eq!(guidance.len(), 1);
    assert_eq!(st(&guidance[0], &["source"]), "DPWG");
    let limitations = arr(c19, "limitations");
    assert!(
        matches!(limitations, [Value::Str(note)] if note.contains("CPIC guidance for voriconazole")),
        "{limitations:?}"
    );
    assert!(
        exported.warnings.iter().any(
            |w| w.contains("conflicting recommendations without full population or indication")
        )
    );
}

#[test]
fn an_outside_call_step_27_did_not_confirm_brings_no_guidance_even_on_the_same_pair() {
    // The report's outside CYP2D6 call is *4/*3, step 27 did not confirm it,
    // and pypgx's probable call is the same pair, *3/*4: the diplotypes
    // match, so only the outside rule keeps PharmCAT's guidance off the fact.
    let dir = folder("guidance-outside-same", &full_sections());
    cyp2d6_report_pair(&dir, "*4/*3");
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*3/*4");
    assert!(get(d6, &["drug_guidance"]).is_none(), "{d6:?}");
}

#[test]
fn a_saved_row_that_is_not_the_reports_result_is_no_fact() {
    // The saved row is a copy of the gene's call in PharmCAT's report. A
    // row with another pair, another phenotype or another state than the
    // report gives now is of another run: no fact, and the gene is partial.
    let saved = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    assert!(full_sections().contains(saved));
    let row = |diplotype: &str, phenotype: &str, status: &str| {
        full_sections().replace(
            saved,
            &format!(
                r#"{{"gene":"CYP2C19","diplotype":"{diplotype}","phenotype":"{phenotype}","status":"{status}"}}"#
            ),
        )
    };
    let c19 = |pair: &str, phenotype: &str| report_diplotype("CYP2C19", pair, phenotype);
    let poor = [c19("*2/*2", "Poor Metabolizer")];
    let two = [
        c19("*1/*2", "Intermediate Metabolizer"),
        c19("*2/*2", "Poor Metabolizer"),
    ];
    let none = [c19("Unknown/Unknown", "No Result")];
    // (name, the saved row, the report's call, the reason)
    let cases: [(&str, String, &[String], &str); 6] = [
        (
            "another-pair",
            row("*1/*2", "Intermediate Metabolizer", "non-normal"),
            &[],
            "which the saved summary holds as *1/*2, another call than PharmCAT's report gives",
        ),
        (
            "another-phenotype",
            row("*2/*2", "Normal Metabolizer", "normal"),
            &poor,
            "which the saved summary holds as Normal Metabolizer, another phenotype than PharmCAT's report gives (Poor Metabolizer)",
        ),
        (
            "report-ambiguous",
            row("*2/*2", "Poor Metabolizer", "non-normal"),
            &two,
            "PharmCAT's report holds the gene as ambiguous now, and the saved summary holds it as non-normal",
        ),
        (
            "report-not-called",
            row("*2/*2", "Poor Metabolizer", "non-normal"),
            &none,
            "PharmCAT's report holds the gene as not called now, and the saved summary holds it as non-normal",
        ),
        (
            "saved-ambiguous",
            row(
                "*1/*2 (1 of 2 possible)",
                "ambiguous: one of Intermediate Metabolizer, Poor Metabolizer",
                "ambiguous",
            ),
            &poor,
            "which the saved summary holds with more than one possible result",
        ),
        (
            "report-unread",
            row("*2/*2", "Poor Metabolizer", "non-normal"),
            &poor,
            "and the saved summary does not say so",
        ),
    ];
    for (name, sections, call, why) in cases {
        let (b, _) = run_with(&format!("row-gap-{name}"), &sections, |dir| {
            if !call.is_empty() {
                report_call(dir, "CYP2C19", call);
            }
            if name == "report-unread" {
                report_unread(dir, "CYP2C19", "rs12248560");
            }
        });
        assert!(
            fact(&b, "pgx", "CYP2C19").is_empty(),
            "{name}: {:?}",
            facts(&b)
        );
        let cover = coverage(&b, "CYP2C19")[0];
        assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
        let note = st(cover, &["note"]);
        assert!(note.contains(why), "{name}: {note}");
        assert!(note.ends_with("Regenerate the summary"), "{name}: {note}");
    }
    // The controls: each saved row beside the report it is a copy of.
    for (name, sections, call) in [
        (
            "poor",
            row("*2/*2", "Poor Metabolizer", "non-normal"),
            &poor[..],
        ),
        ("normal", full_sections(), &[][..]),
    ] {
        let (b, _) = run_with(&format!("row-same-{name}"), &sections, |dir| {
            if !call.is_empty() {
                report_call(dir, "CYP2C19", call);
            }
        });
        let found = fact(&b, "pgx", "CYP2C19");
        assert_eq!(found.len(), 1, "{name}: {:?}", coverage(&b, "CYP2C19"));
        assert_eq!(st(found[0], &["confidence", "level"]), "high", "{name}");
        assert_eq!(
            st(coverage(&b, "CYP2C19")[0], &["state"]),
            "assessed",
            "{name}"
        );
    }
}

/// A report that lists a gene in two entries that differ gives the gene no
/// result (step 27 writes `not called`). A saved row with a call is then
/// not a copy of that report: no fact at any confidence, in either order
/// of the entries. An entry with no diplotype beside a called one is such
/// a second entry.
#[test]
fn a_gene_the_report_lists_twice_with_entries_that_differ_is_no_fact() {
    let saved = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let sections = full_sections().replace(
        saved,
        r#"{"gene":"CYP2C19","diplotype":"*2/*2","phenotype":"Poor Metabolizer","status":"non-normal"}"#,
    );
    assert!(sections.contains(r#""diplotype":"*2/*2""#));
    let entry = |list: &str| {
        format!(r#"{{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":{list}}}"#)
    };
    let called = entry(&format!(
        "[{}]",
        report_diplotype("CYP2C19", "*2/*2", "Poor Metabolizer")
    ));
    let another = entry(&format!(
        "[{}]",
        report_diplotype("CYP2C19", "*1/*2", "Intermediate Metabolizer")
    ));
    let empty = r#"{"geneSymbol":"CYP2C19","callSource":"NONE","sourceDiplotypes":[]}"#;
    let null = r#"{"geneSymbol":"CYP2C19","callSource":"NONE","sourceDiplotypes":null}"#;
    let report = |first: &str, second: &str| {
        format!(r#"{{"genes":{{"CPIC":{{"CYP2C19":{first}}},"DPWG":{{"CYP2C19":{second}}}}}}}"#)
    };
    for (name, second) in [
        ("another", another.as_str()),
        ("empty", empty),
        ("null", null),
    ] {
        for (order, text) in [
            ("", report(&called, second)),
            ("-reversed", report(second, &called)),
        ] {
            let name = format!("two-entries-{name}{order}");
            let (b, _) = run_with(&name, &sections, |dir| edit_report(dir, |_| text.clone()));
            let found = fact(&b, "pgx", "CYP2C19");
            assert!(found.is_empty(), "{name}: {found:?}");
            let cover = coverage(&b, "CYP2C19")[0];
            assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
            let note = st(cover, &["note"]);
            assert!(
                note.contains(
                    "PharmCAT's report holds the gene as not called now, and the saved summary holds it as non-normal"
                ) && note.ends_with("Regenerate the summary"),
                "{name}: {note}"
            );
        }
    }
    // The control: the same entry twice is one call, and the fact stands.
    let (b, _) = run_with("two-entries-same", &sections, |dir| {
        edit_report(dir, |_| report(&called, &called))
    });
    let found = fact(&b, "pgx", "CYP2C19");
    assert_eq!(found.len(), 1, "{:?}", coverage(&b, "CYP2C19"));
    assert_eq!(st(found[0], &["confidence", "level"]), "high");
    assert_eq!(st(found[0], &["value", "diplotype"]), "*2/*2");
}

/// CYP2D6 at `high` rests on the two callers that agree and on the outside
/// call in PharmCAT's report. The saved row's phenotype is still a copy of
/// the report's: a saved `Normal Metabolizer` beside a reported `Poor
/// Metabolizer` is no fact. An empty second entry of the gene takes the
/// call away in the same way.
#[test]
fn a_confirmed_cyp2d6_row_is_no_fact_with_another_phenotype_than_the_reports() {
    let row = |phenotype: &str, status: &str| {
        full_sections().replace(
            r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
            &format!(
                r#"{{"gene":"CYP2D6","diplotype":"*4/*4","phenotype":"{phenotype}","status":"{status}"}}"#
            ),
        )
    };
    let agreed = r#"{"calls":{"PharmCAT":"*4/*4","pypgx":"*4/*4","Cyrius":"*4/*4"},"agree":true,
        "consensus":{"result":"*4/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let poor = |dir: &Path| {
        cyp2d6_handed_over(dir, "*4/*4");
        report_call(
            dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", "*4/*4", "Poor Metabolizer")],
        );
    };
    // The control: the saved row is the report's result.
    let dir = folder_with(
        "d6-phenotype-same",
        &row("Poor Metabolizer", "non-normal"),
        agreed,
    );
    poor(&dir);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6");
    assert_eq!(d6.len(), 1, "{:?}", coverage(&b, "CYP2D6"));
    assert_eq!(st(d6[0], &["confidence", "level"]), "high");
    assert_eq!(st(d6[0], &["value", "phenotype"]), "Poor Metabolizer");

    let dir = folder_with(
        "d6-phenotype-other",
        &row("Normal Metabolizer", "normal"),
        agreed,
    );
    poor(&dir);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6");
    assert!(d6.is_empty(), "{d6:?}");
    let cover = coverage(&b, "CYP2D6")[0];
    assert_eq!(st(cover, &["state"]), "partial", "{cover:?}");
    let note = st(cover, &["note"]);
    assert!(
        note.contains(
            "which the saved summary holds as Normal Metabolizer, another phenotype than PharmCAT's report gives (Poor Metabolizer)"
        ) && note.ends_with("Regenerate the summary"),
        "{note}"
    );

    // PharmCAT's own call of the agreed pair, and a second entry of the
    // gene that holds no diplotype, in either order.
    let called = format!(
        r#"{{"geneSymbol":"CYP2D6","callSource":"MATCHER","sourceDiplotypes":[{}]}}"#,
        report_diplotype("CYP2D6", "*4/*4", "Poor Metabolizer")
    );
    let report = |first: &str, second: &str| {
        format!(r#"{{"genes":{{"CPIC":{{"CYP2D6":{first}}},"DPWG":{{"CYP2D6":{second}}}}}}}"#)
    };
    let passed = "CYP2D6\t*4/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    for (name, list) in [("empty", "[]"), ("null", "null")] {
        let empty =
            format!(r#"{{"geneSymbol":"CYP2D6","callSource":"NONE","sourceDiplotypes":{list}}}"#);
        for (order, text) in [
            ("", report(&called, &empty)),
            ("-reversed", report(&empty, &called)),
        ] {
            let name = format!("d6-entry-{name}{order}");
            let dir = folder_with(&name, &row("Poor Metabolizer", "non-normal"), agreed);
            step36_rows(&dir, &[passed]);
            edit_report(&dir, |_| text.clone());
            let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
            let d6 = fact(&b, "pgx", "CYP2D6");
            assert!(d6.is_empty(), "{name}: {d6:?}");
            let cover = coverage(&b, "CYP2D6")[0];
            assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
        }
    }
    // The control: the called entry alone, with the table behind it.
    let dir = folder_with(
        "d6-entry-one",
        &row("Poor Metabolizer", "non-normal"),
        agreed,
    );
    step36_rows(&dir, &[passed]);
    edit_report(&dir, |_| {
        format!(r#"{{"genes":{{"CPIC":{{"CYP2D6":{called}}}}}}}"#)
    });
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6");
    assert_eq!(d6.len(), 1, "{:?}", coverage(&b, "CYP2D6"));
    assert_eq!(st(d6[0], &["confidence", "level"]), "high");
}

/// A state of PharmCAT's report: its name, the change that makes it, and
/// the reason the export gives for leaving the fact out.
type ReportState<'a> = (&'a str, &'a dyn Fn(&Path), &'a str);

#[test]
fn a_consensus_handed_over_replaces_an_ambiguous_cyp2d6_row() {
    // Step 27 marks CYP2D6 ambiguous, but the two read-level callers agree
    // on *4/*5, step 36 handed it to PharmCAT and PharmCAT's report gives it
    // now: the fact is *4/*5 at high confidence, without the ambiguous
    // row's diplotype or phenotype.
    let ambiguous = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4 (1 of 2 possible)","phenotype":"ambiguous: one of Normal Metabolizer, Intermediate Metabolizer","status":"ambiguous"}"#,
    );
    let agreed = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*5","Cyrius":"*4/*5"},"agree":true,
        "consensus":{"result":"*4/*5","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let passed = "CYP2D6\t*4/*5\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    // The saved row is ambiguous or not called, the two callers agree, and
    // PharmCAT's report gives the agreed call now: as the outside call step
    // 36 handed over, or as PharmCAT's own call of the same pair.
    let not_called = full_sections();
    for (saved, sections) in [("ambiguous", &ambiguous), ("not-called", &not_called)] {
        for own in [false, true] {
            let name = format!("d6-handed-{saved}-{own}");
            let dir = folder_with(&name, sections, agreed);
            cyp2d6_handed_over(&dir, "*4/*5");
            if own {
                cyp2d6_own_call(&dir);
            }
            let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
            let d6 = fact(&b, "pgx", "CYP2D6");
            assert_eq!(d6.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
            let d6 = d6[0];
            assert_eq!(st(d6, &["value", "diplotype"]), "*4/*5", "{name}: {d6:?}");
            assert!(get(d6, &["value", "phenotype"]).is_none(), "{name}: {d6:?}");
            assert_eq!(st(d6, &["confidence", "level"]), "high", "{name}: {d6:?}");
            assert!(format!("{:?}", get(d6, &["evidence", "tools"])).contains("Cyrius"));
            assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "assessed");
        }
    }
    // The table says what step 36 handed to PharmCAT, not that PharmCAT's
    // report holds it. A report that is missing, does not call the gene,
    // lists it twice with entries that differ, or gives another pair is
    // not of that call: no fact, whatever the table passes on.
    let no_call = |dir: &Path| {
        edit_report(dir, |report| {
            let outside =
                r#""geneSymbol":"CYP2D6","chr":null,"phased":false,"callSource":"OUTSIDE""#;
            assert_eq!(report.matches(outside).count(), 1);
            report.replace(outside, &outside.replace("OUTSIDE", "NONE"))
        });
        report_call(
            dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", "Unknown/Unknown", "No Result")],
        );
    };
    let two_entries = |dir: &Path| {
        let entry = |pair: &str| {
            format!(
                r#"{{"CYP2D6":{{"geneSymbol":"CYP2D6","callSource":"MATCHER","sourceDiplotypes":[{}]}}}}"#,
                report_diplotype("CYP2D6", pair, "Poor Metabolizer")
            )
        };
        edit_report(dir, |_| {
            format!(
                r#"{{"genes":{{"CPIC":{},"DPWG":{}}}}}"#,
                entry("*4/*5"),
                entry("*4/*4")
            )
        });
    };
    let another_pair = |dir: &Path| {
        cyp2d6_own_call(dir);
        cyp2d6_report_pair(dir, "*1/*4");
    };
    let missing = |dir: &Path| {
        std::fs::remove_file(dir.join(format!("pharmcat/{SAMPLE}.report.json"))).unwrap();
    };
    let not_given = "PharmCAT's report does not give the call the two callers agree on (*4/*5) now. Rerun step 07, then regenerate the summary";
    let reports: [ReportState<'_>; 4] = [
        (
            "missing",
            &missing,
            "where PharmCAT's call came from cannot be checked",
        ),
        ("no-call", &no_call, not_given),
        ("two-entries", &two_entries, not_given),
        ("another-pair", &another_pair, not_given),
    ];
    for (saved, sections) in [("ambiguous", &ambiguous), ("not-called", &not_called)] {
        for (name, change, why) in &reports {
            let name = format!("d6-handed-{saved}-report-{name}");
            let dir = folder_with(&name, sections, agreed);
            step36_rows(&dir, &[passed]);
            change(&dir);
            let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
            let d6 = fact(&b, "pgx", "CYP2D6");
            assert!(d6.is_empty(), "{name}: {d6:?}");
            let row = coverage(&b, "CYP2D6")[0];
            assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
            assert!(st(row, &["note"]).contains(why), "{name}: {row:?}");
        }
    }
    // The saved agreement stands in for the saved row's call here, so it
    // also needs the table as it is now. PharmCAT's own call of the agreed
    // pair needs no table to stand, so only the table decides: with none,
    // with the gene withheld, with another pair, or with rows that
    // disagree, there is no call to export.
    let withheld = "CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius";
    let other = "CYP2D6\t*4/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let not_passed = "CYP2D6\t*4/*5\tno\tpypgx and Cyrius agree\tpypgx, Cyrius";
    for (name, rows, why) in [
        (
            "no-table",
            vec![],
            "cannot be checked: step 36's consensus table is missing or unreadable",
        ),
        (
            "withheld",
            vec![withheld],
            "is not what step 36's consensus table holds now (indeterminate)",
        ),
        (
            "other",
            vec![other],
            "is not what step 36's consensus table holds now (*4/*4)",
        ),
        (
            "not-passed",
            vec![not_passed],
            "is no longer passed on by step 36",
        ),
        (
            "disagree",
            vec![passed, withheld],
            "cannot be checked: step 36's consensus table holds CYP2D6 rows that disagree",
        ),
        (
            "disagree-reversed",
            vec![withheld, passed],
            "cannot be checked: step 36's consensus table holds CYP2D6 rows that disagree",
        ),
    ] {
        let dir = folder_with(&format!("d6-ambiguous-handed-{name}"), &ambiguous, agreed);
        cyp2d6_own_call(&dir);
        cyp2d6_report_pair(&dir, "*4/*5");
        if !rows.is_empty() {
            step36_rows(&dir, &rows);
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let d6 = fact(&b, "pgx", "CYP2D6");
        assert!(d6.is_empty(), "{name}: {d6:?}");
        let row = coverage(&b, "CYP2D6")[0];
        assert_eq!(st(row, &["state"]), "partial", "{name}: {row:?}");
        assert!(
            st(row, &["note"]).contains(&format!(
                "the agreement of the two callers in the saved summary {why}"
            )),
            "{name}: {row:?}"
        );
    }
}

#[test]
fn cftrs_no_cpic_variants_label_is_a_reference_call() {
    // PharmCAT 3.4.0 names the CFTR reference allele this way.
    assert_eq!(
        og_facts::build::pgx_call_state(
            "CFTR",
            "ivacaftor non-responsive CFTR sequence/ivacaftor non-responsive CFTR sequence"
        ),
        "ref"
    );
    assert_eq!(
        og_facts::build::pgx_call_state("CFTR", "ivacaftor non-responsive CFTR sequence/G551D"),
        "alt"
    );
    // Older PharmCAT wrote this label for the same call.
    assert_eq!(
        og_facts::build::pgx_call_state("CFTR", "No CPIC variants found/No CPIC variants found"),
        "ref"
    );
    assert_eq!(
        og_facts::build::pgx_call_state("CFTR", "No CPIC variants found/G551D"),
        "alt"
    );
}

#[test]
fn cyp2c19s_reference_is_star_38_not_star_1() {
    // PharmCAT 3.4.0: CYP2C19's reference is *38; *1 carries c.991A>G.
    assert_eq!(og_facts::build::pgx_call_state("CYP2C19", "*38/*38"), "ref");
    assert_eq!(og_facts::build::pgx_call_state("CYP2C19", "*1/*1"), "alt");
    assert_eq!(og_facts::build::pgx_call_state("CYP2C19", "*1/*38"), "alt");
}

#[test]
fn a_left_out_hit_makes_a_not_assessed_gene_partial() {
    // At mean depth 4.2 GJB2 is not assessed; a GJB2 hit whose REF is not
    // the reference's is left out, so a call was made: the gene is partial.
    let pos = 20_190_000;
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":4.2}}"#,
    )
    .replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{},",
            hit("chr13", pos, "GJB2", "het", "Pathogenic", 2, Some("N"))
        ),
        1,
    );
    let (b, _) = run("left-out-not-assessed", &low);
    let row = coverage(&b, "GJB2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    let note = st(row, &["note"]);
    assert!(note.contains("4.2") && note.contains("left out"), "{note}");
}

/// CYP21A2 Q318X (c.955C>T, chr6:32040421 C>T) often sits on a chromosome
/// with a duplicated, working CYP21A2 copy, and short reads cannot place it
/// on one copy. The export leaves it out with the reason and marks the gene
/// partial, as og couple sets it aside; another CYP21A2 hit is unchanged.
#[test]
fn cyp21a2_q318x_is_left_out_until_copy_assignment() {
    let pos = 32_040_421;
    let q318x = format!(
        r#"{{"stars":2,"chrom":"chr6","pos":{pos},"ref":"C","alt":"T","genotype":"het","gene":"CYP21A2",
        "significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false,"rsids":["rs7755898"],
        "clinvar_condition":"Congenital adrenal hyperplasia due to 21-hydroxylase deficiency"}}"#
    );
    let other = hit("chr6", 32_040_001, "CYP21A2", "het", "Pathogenic", 2, None);
    let sections =
        full_sections().replacen("\"hits\":[", &format!("\"hits\":[{q318x},{other},"), 1);
    let dir = folder("cyp21a2-q318x", &sections);
    let mut g = genome();
    g.0.insert(("chr6".to_owned(), pos - 1), b'C');
    let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
    let at_q318x =
        |f: &&Value| get(&arr(f, "variants")[0], &["pos"]) == Some(&Value::Int(pos.into()));
    let cyp: Vec<&Value> = facts(&b)
        .iter()
        .filter(|f| st(f, &["gene"]) == "CYP21A2")
        .collect();
    assert!(!cyp.iter().any(at_q318x), "Q318X is never a fact: {cyp:?}");
    assert_eq!(cyp.len(), 1, "the other CYP21A2 hit stays: {cyp:?}");
    assert!(
        b.warnings
            .iter()
            .any(|w| w.contains("32040421") && w.contains("CYP21A2 copy assignment")),
        "{:?}",
        b.warnings
    );
    let row = coverage(&b, "CYP21A2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("copy assignment"), "{row:?}");
}

/// The CYP21A2 hit beside a left-out Q318X stays held for review, and its text
/// names the variant the export does not list, whatever the order of the hits
/// and with or without a phase assessment. Without a Q318X call the text says
/// nothing of it.
#[test]
fn a_cyp21a2_fact_names_the_q318x_that_is_left_out() {
    const CAH: &str = "Congenital adrenal hyperplasia due to 21-hydroxylase deficiency";
    const NOT_LISTED: &str = "Another CYP21A2 variant, Q318X (c.955C>T), was also found. It is not listed as a finding, because short reads cannot place it on one copy of the gene.";
    let cah = |record: String| {
        record.replace(
            r#""clinvar_condition":"""#,
            &format!(r#""clinvar_condition":"{CAH}""#),
        )
    };
    let other_pos = 32_040_001;
    let other = cah(hit(
        "chr6",
        other_pos,
        "CYP21A2",
        "het",
        "Pathogenic",
        2,
        None,
    ));
    let q318x = |genotype: &str, class: &str| {
        cah(hit(
            "chr6",
            32_040_421,
            "CYP21A2",
            genotype,
            class,
            2,
            Some("C"),
        ))
        .replace(&format!(r#""alt":"{}""#, snv(32_040_421).1), r#""alt":"T""#)
    };
    let found = q318x("het", "Pathogenic");
    let (r, a) = snv(other_pos);
    let unphased = format!(
        r#","carrier":{{"state":"ok","data":{{"carriers":[{{"gene":"CYP21A2","variant":"chr6:{other_pos} {r}>{a}",
        "genotype":"het","clinical_assessment":{{"version":8,"outcome":"unphased",
        "witness":["chr6:{other_pos} {r}>{a}","chr6:32040421 C>T"]}}}}]}}}}"#
    );
    let with_genotype = |genotype: &str| format!("{},{other}", q318x(genotype, "Pathogenic"));
    let more_than_one = "More than one CYP21A2 variant was found.";
    for (name, hits, carrier, category, pair, named) in [
        (
            "q318x-first",
            format!("{found},{other}"),
            "",
            "monogenic_pathogenic",
            true,
            true,
        ),
        (
            "q318x-last",
            format!("{other},{found}"),
            "",
            "monogenic_pathogenic",
            true,
            true,
        ),
        (
            "q318x-unphased",
            format!("{found},{other}"),
            unphased.as_str(),
            "monogenic_pathogenic",
            false,
            true,
        ),
        ("q318x-none", other.clone(), "", "carrier", false, false),
        (
            "q318x-benign",
            format!("{},{other}", q318x("het", "Benign")),
            "",
            "carrier",
            false,
            false,
        ),
        (
            "q318x-empty",
            with_genotype(""),
            "",
            "monogenic_pathogenic",
            true,
            true,
        ),
        (
            "q318x-unknown",
            with_genotype("unknown"),
            "",
            "monogenic_pathogenic",
            true,
            true,
        ),
        (
            "q318x-missing",
            with_genotype("."),
            "",
            "monogenic_pathogenic",
            true,
            true,
        ),
        (
            "q318x-haploid-ref",
            with_genotype("0"),
            "",
            "carrier",
            false,
            false,
        ),
        (
            "q318x-ref-call",
            with_genotype("0/0"),
            "",
            "carrier",
            false,
            false,
        ),
        (
            "q318x-no-call",
            with_genotype("./."),
            "",
            "carrier",
            false,
            false,
        ),
        (
            "q318x-no-alt-copy",
            format!(
                "{},{other}",
                found.replacen('{', r#"{"reason":"no alt copy called (GT 0/0)","#, 1)
            ),
            "",
            "carrier",
            false,
            false,
        ),
    ] {
        let mut g = genome();
        g.0.insert(("chr6".to_owned(), 32_040_420), b'C');
        let dir = folder(
            name,
            &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}}{carrier}"#),
        );
        let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
        let rows: Vec<&Value> = facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "CYP21A2")
            .collect();
        assert_eq!(rows.len(), 1, "{name}: {rows:?}");
        assert_eq!(st(rows[0], &["category"]), category, "{name}: {rows:?}");
        let summary = st(rows[0], &["summary"]);
        assert_eq!(summary.contains(more_than_one), pair, "{name}: {summary}");
        assert_eq!(summary.contains(NOT_LISTED), named, "{name}: {summary}");
        assert_eq!(summary.contains("Q318X"), named, "{name}: {summary}");
    }
}

/// Two other CYP21A2 variants on separate copies become one finding with a text
/// of its own. It names the Q318X that is left out too.
#[test]
fn a_combined_cyp21a2_fact_names_the_q318x_that_is_left_out() {
    const NOT_LISTED: &str = "Another CYP21A2 variant, Q318X (c.955C>T), was also found. It is not listed as a finding, because short reads cannot place it on one copy of the gene.";
    let sites = [32_040_001, 32_040_005];
    let keys = sites.map(|pos| {
        let (r, a) = snv(pos);
        format!("chr6:{pos} {r}>{a}")
    });
    let pair = sites
        .map(|pos| hit("chr6", pos, "CYP21A2", "het", "Pathogenic", 2, None))
        .join(",");
    let rows = keys
        .each_ref()
        .map(|key| {
            format!(
                r#"{{"gene":"CYP21A2","variant":"{key}","genotype":"het",
                "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .join(",");
    let q318x = hit(
        "chr6",
        32_040_421,
        "CYP21A2",
        "het",
        "Pathogenic",
        2,
        Some("C"),
    )
    .replace(&format!(r#""alt":"{}""#, snv(32_040_421).1), r#""alt":"T""#);
    let summary_of = |name: &str, hits: &str| {
        let mut g = genome();
        g.0.insert(("chr6".to_owned(), 32_040_420), b'C');
        let dir = folder(
            name,
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
                "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ),
        );
        let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
        let found: Vec<&Value> = facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "CYP21A2")
            .collect();
        assert_eq!(found.len(), 1, "{name}: {found:?}");
        assert_eq!(arr(found[0], "variants").len(), 2, "{name}: {found:?}");
        st(found[0], &["summary"]).to_owned()
    };
    let alone = summary_of("cyp-trans", &pair);
    assert!(alone.contains("separate copies"), "{alone}");
    assert!(!alone.contains("Q318X"), "{alone}");
    for (name, hits) in [
        ("cyp-trans-q318x-first", format!("{q318x},{pair}")),
        ("cyp-trans-q318x-last", format!("{pair},{q318x}")),
    ] {
        assert_eq!(
            summary_of(name, &hits),
            format!("{alone} {NOT_LISTED}"),
            "{name}"
        );
    }
}

#[test]
fn a_sample_name_longer_than_ownhealth_holds_is_refused() {
    let long = "S".repeat(65);
    let dir = folder("long-sample", &full_sections().replace(SAMPLE, &long));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(SAMPLE, &long);
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let e = build(&long, &dir, &panels(), &mut genome())
        .err()
        .expect("refused");
    assert!(e.contains("65 characters"), "{e}");
}

#[test]
fn the_consensus_confirms_only_the_cyp2d6_call_it_agrees_with() {
    // PharmCAT's table holds *1/*4, while the two read-level callers agreed
    // on *4/*5 and step 36 handed theirs over (step 07 read an older call):
    // neither call goes in, so the consensus's high confidence and callers
    // never go with PharmCAT's call or its guidance.
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let other = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*5","Cyrius":"*4/*5"},"agree":true,
        "consensus":{"result":"*4/*5","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-passed-other", &called, other);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    let row = coverage(&b, "CYP2D6")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains("agree on *4/*5 instead"),
        "{row:?}"
    );
}

/// The sections of a run from a VCF alone: no read count, depth or callability.
fn vcf_only_sections() -> String {
    swap("callability", "")
        .replace(r#""read_count":{"state":"ok","data":{}},"#, "")
        .replace(
            r#""coverage":{"state":"ok","data":{"mean_depth":31.5}},"#,
            "",
        )
}

/// What OwnHealth asks of a fact from assay type `chip` beyond its JSON schema,
/// or it refuses the whole file: rules 2 and 6 of its docs/design/genomics.md
/// 2.2 for genome-facts/v1, as release 1.0.6 checks them. The other rules for a
/// chip there are for `chip_imputed`, which og facts never writes.
fn chip_rule_errors(doc: &Value) -> Vec<String> {
    let rank = |level: &str| {
        ["unconfirmed", "low", "medium", "high"]
            .iter()
            .position(|l| *l == level)
            .expect("a level of the schema")
    };
    if st(doc, &["assay", "type"]) != "chip" {
        return Vec::new();
    }
    arr(doc, "facts")
        .iter()
        .filter_map(|f| {
            let (cat, level) = (st(f, &["category"]), st(f, &["confidence", "level"]));
            let gene = match get(f, &["gene"]) {
                Some(Value::Str(g)) => g.as_str(),
                _ => "",
            };
            let cap = match cat {
                "monogenic_pathogenic" | "acmg_sf" | "carrier" => "unconfirmed",
                _ if cat == "hla" || gene.starts_with("HLA-") => "low",
                "pgx" if gene == "CYP2D6" => "low",
                "pgx" => "medium",
                _ => "high",
            };
            (rank(level) > rank(cap)).then(|| format!("{cat} {gene}: {level}, at most {cap}"))
        })
        .collect()
}

#[test]
fn a_chip_vcf_is_assay_type_chip() {
    // chip-to-vcf.sh marks its VCF `##source=OwnGenome-chip-to-vcf`, the header
    // og summary reads as an array: OwnHealth's schema has `chip` for it.
    const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    // Exercise the chip caps for a carrier and a separate homozygous
    // finding. Two CFTR variants would put both under clinical review.
    let separate_hits = |sections: String| {
        let hom = |chrom, pos, gene| hit(chrom, pos, gene, "hom", "Likely pathogenic", 1, None);
        sections.replacen(
            &hom("chr7", 117_300_004, "CFTR"),
            &hom("chr12", 102_840_004, "PAH"),
            1,
        )
    };
    let sections = separate_hits(vcf_only_sections());
    let dir = folder("chip", &sections);
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), CHIP).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "chip");
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // Every finding stays, at a level OwnHealth takes from a chip.
    assert_eq!(chip_rule_errors(&b.doc), Vec::<String>::new());
    let cftr = fact(&b, "carrier", "CFTR")[0];
    assert_eq!(st(cftr, &["confidence", "level"]), "unconfirmed");
    assert!(
        st(cftr, &["confidence", "basis"]).ends_with(
            "; a genotyping chip is often wrong about rare variants, so a clinical test must confirm the finding"
        ),
        "{cftr:?}"
    );
    for (cat, level) in [
        ("hla", "low"),
        ("pgx", "medium"),
        ("acmg_sf", "unconfirmed"),
    ] {
        assert!(
            facts(&b)
                .iter()
                .any(|f| st(f, &["category"]) == cat && st(f, &["confidence", "level"]) == level),
            "no {cat} fact at {level}"
        );
    }
    // The check itself refuses the level a VCF-only run gives.
    let text = json::dumps(&b.doc, &json::Dump::default()).unwrap();
    let medium =
        json::loads(&text.replacen("\"level\": \"unconfirmed\"", "\"level\": \"medium\"", 1))
            .unwrap();
    assert_eq!(
        chip_rule_errors(&medium),
        ["carrier CFTR: medium, at most unconfirmed"]
    );
    let chip = b;
    // A Nextflow results folder has no input VCF; step 06's hits VCF keeps its header.
    let dir = folder("chip-hits", &sections);
    std::fs::remove_file(dir.join(format!("vcf/{SAMPLE}.vcf.gz"))).unwrap();
    std::fs::write(dir.join(format!("clinvar/{SAMPLE}_clinvar_hits.vcf")), CHIP).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "chip");
    assert_eq!(chip_rule_errors(&b.doc), Vec::<String>::new());
    // A sequencing VCF given alone stays vcf_only, with that run's levels. The
    // chip run holds the same findings.
    let dir = folder("seq-vcf", &sections);
    std::fs::write(
        dir.join(format!("vcf/{SAMPLE}.vcf.gz")),
        CHIP.replace("OwnGenome-chip-to-vcf", "DeepVariant"),
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "vcf_only");
    assert_eq!(
        st(fact(&b, "carrier", "CFTR")[0], &["confidence", "level"]),
        "medium"
    );
    let ids =
        |b: &Built| -> Vec<String> { facts(b).iter().map(|f| st(f, &["id"]).to_owned()).collect() };
    assert_eq!(ids(&chip), ids(&b));
    for f in facts(&chip) {
        if let ("monogenic_pathogenic" | "acmg_sf" | "carrier", Some(Value::Str(gene))) =
            (st(f, &["category"]), get(f, &["gene"]))
        {
            let rows = coverage(&chip, gene);
            assert!(!rows.is_empty(), "{gene}: no coverage row");
            assert!(
                rows.iter().all(|r| st(r, &["state"]) != "assessed"),
                "{gene}: {rows:?}"
            );
        }
    }
    // Reads make it a sequenced run whatever the VCF header says, and the
    // levels follow that type.
    let dir = folder("chip-header-reads", &separate_hits(full_sections()));
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), CHIP).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
    assert_eq!(
        st(fact(&b, "carrier", "CFTR")[0], &["confidence", "level"]),
        "high"
    );
}

#[test]
fn a_chip_run_lists_its_probed_sites() {
    const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
        ##OwnGenome_chip_conversion=a1B2c3 raw/SYN-01_raw.txt\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    const SITES: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-sites\n\
        ##OwnGenome_chip_conversion=a1B2c3 raw/SYN-01_raw.txt\n#CHROM\n";
    let sites = format!("vcf/{SAMPLE}_chip_sites.vcf.gz");
    let with_sites = |name: &str, sections: &str, vcf: &str| {
        let dir = folder(name, sections);
        std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), vcf).unwrap();
        std::fs::write(dir.join(&sites), SITES).unwrap();
        std::fs::write(dir.join(format!("{sites}.tbi")), b"sites index").unwrap();
        dir
    };
    let roles = |b: &Built| -> Vec<String> {
        arr(&b.doc, "files")
            .iter()
            .map(|f| st(f, &["role"]).to_owned())
            .collect()
    };
    let dir = with_sites("chip-sites", &vcf_only_sections(), CHIP);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(roles(&b), ["calls_vcf", "chip_sites"]);
    assert_eq!(chip_rule_errors(&b.doc), Vec::<String>::new());
    let f = &arr(&b.doc, "files")[1];
    assert_eq!(st(f, &["path"]), sites);
    assert_eq!(st(f, &["sha256"]), sha256_hex(SITES.as_bytes()));
    assert_eq!(st(f, &["index_path"]), format!("{sites}.tbi"));
    assert_eq!(st(f, &["index_sha256"]), sha256_hex(b"sites index"));
    assert_eq!(get(f, &["bytes"]), Some(&Value::Int(SITES.len() as i128)));
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // A list of another conversion than the calls, or calls or a list without
    // the converter's record: nothing shows that the two belong together.
    let record = "##OwnGenome_chip_conversion=a1B2c3 raw/SYN-01_raw.txt\n";
    for (calls, list) in [
        (CHIP.to_owned(), SITES.replace("a1B2c3", "d4E5f6")),
        (CHIP.replace(record, ""), SITES.to_owned()),
        (CHIP.to_owned(), SITES.replace(record, "")),
        (CHIP.replace(record, ""), SITES.replace(record, "")),
    ] {
        std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), calls).unwrap();
        std::fs::write(dir.join(&sites), list).unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
        assert_eq!(roles(&b), ["calls_vcf"]);
        assert!(
            b.warnings.iter().any(|w| w.contains("same conversion")),
            "{:?}",
            b.warnings
        );
    }
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), CHIP).unwrap();
    std::fs::write(dir.join(&sites), SITES).unwrap();
    // OwnHealth refuses a site list without its index, so it is not listed.
    std::fs::remove_file(dir.join(format!("{sites}.tbi"))).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(roles(&b), ["calls_vcf"]);
    // A list an earlier chip left says nothing about calls that are not a chip's.
    let dir = with_sites(
        "chip-sites-stale",
        &vcf_only_sections(),
        &CHIP.replace("OwnGenome-chip-to-vcf", "DeepVariant"),
    );
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(roles(&b), ["calls_vcf"]);
    let dir = with_sites("chip-sites-reads", &full_sections(), CHIP);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(roles(&b), ["calls_vcf"]);
}

/// The converter replaces the calls and the site list while the export runs:
/// the findings are of the first calls, so no file may pair them with the new ones.
#[test]
fn a_conversion_during_the_export_stops_it() {
    struct Converts(Synth, PathBuf, &'static str);
    impl Genome for Converts {
        fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
            write_conversion(&self.1, self.2);
            self.0.get(chrom, beg, end)
        }
    }
    fn write_conversion(dir: &Path, id: &str) {
        for (file, source) in [("", "chip-to-vcf"), ("_chip_sites", "chip-sites")] {
            let vcf = dir.join(format!("vcf/{SAMPLE}{file}.vcf.gz"));
            let text = format!(
                "##fileformat=VCFv4.2\n##source=OwnGenome-{source}\n\
                 ##OwnGenome_chip_conversion={id} raw/SYN-01_raw.txt\n#CHROM\n"
            );
            std::fs::write(&vcf, text).unwrap();
            std::fs::write(vcf.with_extension("gz.tbi"), id).unwrap();
        }
    }
    let dir = folder("chip-converted-twice", &vcf_only_sections());
    let during = |id| {
        write_conversion(&dir, "a1B2c3");
        build(
            SAMPLE,
            &dir,
            &panels(),
            &mut Converts(genome(), dir.clone(), id),
        )
    };
    let same = during("a1B2c3").expect("the same conversion builds");
    assert_eq!(arr(&same.doc, "files").len(), 2);
    let err = during("d4E5f6").err().expect("another conversion stops it");
    assert!(err.contains("converted again"), "{err}");
}

#[test]
fn an_exome_is_assay_type_wes() {
    // og summary marks an exome's coverage section `on_target` (the run
    // manifest says WES, or mosdepth's regions are a capture), so the mean
    // depth is the on-target one and the assay is an exome.
    let wes = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":99.0,"on_target":true}}"#,
    );
    let (b, _) = run("wes", &wes);
    assert_eq!(st(&b.doc, &["assay", "type"]), "wes");
    assert_eq!(
        get(&b.doc, &["assay", "mean_depth"]),
        Some(&Value::Float(99.0))
    );
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // A whole genome's section has no `on_target` key; a false one is not an exome either.
    let wgs = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":31.5,"on_target":false}}"#,
    );
    let (b, _) = run("wes-false", &wgs);
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn a_wes_manifest_is_an_exome_without_coverage() {
    // The run manifest says WES but no coverage section is ok (mosdepth was
    // not in --tools): the reads still make it a sequenced run, and the
    // manifest makes it an exome, as for og summary's Coverage::read.
    let dir = folder("wes-no-coverage", &swap("coverage", ""));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(
            r#"["run","git_commit","abc1234"]"#,
            r#"["run","git_commit","abc1234"],["run","model_type","WES"]"#,
        );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wes");
    // A WGS row is not an exome.
    let dir = folder("wgs-no-coverage", &swap("coverage", ""));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(
            r#"["run","git_commit","abc1234"]"#,
            r#"["run","git_commit","abc1234"],["run","model_type","WGS"]"#,
        );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn secondary_findings_opt_out_refuses_a_previous_summary() {
    let panels = panels();
    let (myh7, _) = panels
        .sensitive
        .iter()
        .find(|(span, _)| span.gene == "MYH7")
        .unwrap();
    let cardiac = hit(
        &myh7.chrom,
        myh7.start + 1,
        "MYH7",
        "het",
        "Pathogenic",
        2,
        None,
    );
    let sections = format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{cardiac}]}}}}"#);
    let cardiac_dir = folder("sf-opt-out-cardiac", &sections);
    let result = build(SAMPLE, &cardiac_dir, &panels, &mut genome()).unwrap();
    assert_eq!(fact(&result, "monogenic_pathogenic", "MYH7").len(), 1);

    let (r, a) = snv(32_320_000);
    let sections = format!(
        "{},\"cpsr\":{{\"state\":\"ok\",\"data\":{{\"plp\":[{{\"gene\":\"BRCA2\",\"variant\":\"chr13:32320000 {r}>{a}\"}}]}}}}",
        full_sections(),
    );
    let d = folder("sf-opt-out", &sections);
    let result = build(SAMPLE, &d, &panels, &mut genome()).unwrap();
    assert_eq!(fact(&result, "acmg_sf", "BRCA2").len(), 1);
    std::fs::write(d.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let result = build(SAMPLE, &d, &panels, &mut genome());
    assert!(matches!(result, Err(e) if e.contains("filtered summary")));

    for dir in [&d, &cardiac_dir] {
        let path = dir.join("summary.json");
        let mut body = std::fs::read_to_string(&path).unwrap();
        body.insert_str(1, "\"secondary_findings\":false,");
        std::fs::write(path, body).unwrap();
    }
    let tgf = panels
        .sensitive
        .iter()
        .find(|(span, group)| span.gene == "TGFBR1" && group == "acmg_sf_cardiovascular")
        .unwrap()
        .0
        .clone();
    let pos = tgf.start + 1;
    let hit = hit(&tgf.chrom, pos, "TGFBR1", "het", "Pathogenic", 2, None);
    let (r, a) = snv(pos);
    let vascular_dir = folder(
        "sf-opt-out-tgfbr1",
        &format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{hit}]}}}},
            "cpsr":{{"state":"ok","data":{{"plp":[{{"gene":"TGFBR1","variant":"{}:{pos} {r}>{a}"}}]}}}}"#,
            tgf.chrom
        ),
    );
    let path = vascular_dir.join("summary.json");
    let mut body = std::fs::read_to_string(&path).unwrap();
    body.insert_str(1, "\"secondary_findings\":false,");
    std::fs::write(path, body).unwrap();
    let vascular = build(SAMPLE, &vascular_dir, &panels, &mut genome()).unwrap();
    let primary = fact(&vascular, "monogenic_pathogenic", "TGFBR1");
    assert_eq!(primary.len(), 1);
    assert_eq!(
        st(primary[0], &["sensitivity", "reason"]),
        "cancer_predisposition"
    );
    std::fs::remove_dir_all(vascular_dir).unwrap();

    let cancer = build(SAMPLE, &d, &panels, &mut genome()).unwrap();
    assert!(fact(&cancer, "acmg_sf", "BRCA2").is_empty());
    assert_eq!(fact(&cancer, "monogenic_pathogenic", "BRCA2").len(), 1);
    assert!(arr(&cancer.doc, "files").is_empty());
    let cardiac = build(SAMPLE, &cardiac_dir, &panels, &mut genome()).unwrap();
    assert!(facts(&cardiac).iter().all(|f| st(f, &["gene"]) != "MYH7"));
    std::fs::remove_dir_all(d).unwrap();
    std::fs::remove_dir_all(cardiac_dir).unwrap();
}

#[test]
fn secondary_findings_opt_out_preserves_cpic_coverage() {
    // A saved row is a fact only beside the same result in PharmCAT's
    // report, so the folder names its report and the report holds the rows.
    let dir = folder(
        "sf-opt-out-pgx",
        &format!(
            r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
            "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"genes":[
            {{"gene":"RYR1","diplotype":"*1/*2","phenotype":"Malignant Hyperthermia Susceptibility","status":"non-normal"}},
            {{"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}}
        ]}}}}"#
        ),
    );
    report_call(
        &dir,
        "RYR1",
        &[report_diplotype(
            "RYR1",
            "*1/*2",
            "Malignant Hyperthermia Susceptibility",
        )],
    );
    std::fs::write(
        dir.join(og_summary::secondary_findings::PREFERENCE),
        "false\n",
    )
    .unwrap();
    let path = dir.join("summary.json");
    let mut summary = std::fs::read_to_string(&path).unwrap();
    summary.insert_str(1, "\"secondary_findings\":false,");
    std::fs::write(path, summary).unwrap();

    let built = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    for (gene, state) in [("RYR1", "alt"), ("CACNA1S", "ref")] {
        let rows = fact(&built, "pgx", gene);
        assert_eq!(rows.len(), 1, "{gene} PGx fact");
        assert_eq!(st(rows[0], &["value", "call_state"]), state, "{gene}");
        let covered = coverage(&built, gene);
        assert_eq!(covered.len(), 1, "{gene} coverage");
        assert_eq!(st(covered[0], &["panel"]), "cpic", "{gene}");
        assert_eq!(st(covered[0], &["state"]), "assessed", "{gene}");
    }
    assert!(coverage(&built, "MYH7").is_empty());
    std::fs::remove_dir_all(dir).unwrap();
}

const CALLABILITY_PERCENT_CASES: [(&str, f64, &str); 11] = [
    ("below", 0.8999, "89.9"),
    ("rounds-up", 0.89995, "89.9"),
    ("equal", 0.9, "90.0"),
    ("above", 0.90004, "90.0"),
    ("empty", 0.0, "0.0"),
    ("one-base", 1.0, "100.0"),
    ("ordinary", 0.4286, "42.9"),
    ("above-rounds", 0.9009, "90.1"),
    ("tiny", 5e-20, "<0.1"),
    ("under-precision", 0.0009, "<0.1"),
    ("at-precision", 0.001, "0.1"),
];

#[test]
fn coverage_keeps_unread_exons_for_each_hla_and_cpic_route() {
    let mut failures = Vec::new();
    for (tag, call_state, hla_state) in [
        ("present", "ok", "partial"),
        ("typed", "ok", "assessed"),
        ("missing", "missing", "not_assessed"),
    ] {
        let mut sections = full_sections()
            .replacen(
                "\"hla\":{\"state\":\"ok\"",
                &format!("\"hla\":{{\"state\":\"{call_state}\""),
                1,
            )
            .replacen(
                "\"cpic\":{\"state\":\"ok\"",
                &format!("\"cpic\":{{\"state\":\"{call_state}\""),
                1,
            );
        if tag == "typed" {
            sections = sections.replacen(r#""state":"not_determined""#, r#""state":"absent""#, 1);
        }
        for (edge, share, display) in CALLABILITY_PERCENT_CASES {
            let rows = ["HLA-A", "CYP2B6", "VKORC1", "GJB2", "OR4F5"].map(|gene| {
                format!(
                    r#"{{"gene":"{gene}","reasons":[],"share":0.95,"status":"exon not read","worst_exon":{{"exon":"{gene}:exon2","share":{share}}}}}"#
                )
            });
            let owned = format!(
                r#""not_read_owned":[{{"gene":"CYP2D6","owner":"pypgx","share":0.95,"status":"exon not read",
                    "worst_exon":{{"exon":"CYP2D6:exon2","share":{share}}}}}]"#
            );
            let sections = sections
                .replace(
                    r#"{"gene":"OR4F5","reasons":["segdup"],"share":0.0,"status":"not read"},"#,
                    "",
                )
                .replacen(
                    r#""not_read":["#,
                    &format!(r#""not_read":[{},"#, rows.join(",")),
                    1,
                )
                .replacen(r#""not_read_owned":[]"#, &owned, 1);
            let (bundle, _) = run(&format!("coverage-exon-path-{tag}-{edge}"), &sections);
            let pgx_state = if call_state == "ok" {
                "partial"
            } else {
                "not_assessed"
            };
            for (gene, state) in [
                ("HLA-A", hla_state),
                ("CYP2B6", "not_assessed"),
                ("VKORC1", pgx_state),
                ("CYP2D6", pgx_state),
                ("GJB2", "partial"),
                ("OR4F5", "partial"),
            ] {
                let row = coverage(&bundle, gene)[0];
                let exon = format!("{gene}:exon2 was not read ({display}% callable)");
                if st(row, &["state"]) != state
                    || get(row, &["note"]).is_none()
                    || st(row, &["note"]).matches(&exon).count() != 1
                {
                    failures.push(format!(
                        "{tag} {edge} {gene}: expected {state} with the exon once, got {row:?}"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn coverage_percentages_respect_the_cutoff_and_round_to_the_nearest_when_possible() {
    let mut failures = Vec::new();
    for (tag, share, display) in CALLABILITY_PERCENT_CASES {
        let sections = full_sections().replace(
            r#""share":0.81,"status":"not read""#,
            &format!(
                r#""share":{share},"status":"not read","worst_exon":{{"exon":"PMS2:exon3","share":{share}}}"#
            ),
        );
        let (bundle, _) = run(&format!("coverage-percent-{tag}"), &sections);
        let note = st(coverage(&bundle, "PMS2")[0], &["note"]);
        if !note.starts_with(&format!("{display}% of the gene"))
            || !note.ends_with(&format!("PMS2:exon3 was not read ({display}% callable)"))
        {
            failures.push(format!(
                "{tag}: expected {display}% for the body and exon, got {note}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn ownhealth_keeps_the_unread_exon_at_the_note_limit() {
    let reasons = "é".repeat(2500);
    let sections = full_sections().replace(
        r#"{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"}"#,
        &format!(
            r#"{{"gene":"PMS2","reasons":["segdup","{reasons}"],"share":0.81,"status":"not read",
                "worst_exon":{{"exon":"PMS2:exon3","share":0.89995}}}}"#
        ),
    );
    let (bundle, _) = run("unread-exon-with-long-note", &sections);
    let row = coverage(&bundle, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    assert_eq!(st(row, &["reason"]), "paralog");
    let note = st(row, &["note"]);
    assert!(note.chars().count() <= 2000);
    assert!(note.starts_with("81.0% of the gene had"));
    assert!(
        note.ends_with("Exon PMS2:exon3 was not read (89.9% callable)"),
        "the full exon must survive the note limit"
    );
}

#[test]
fn ownhealth_uses_nonzero_coverage_from_the_raw_body_counts() {
    use og_summary::collect::sections::{Callability, CatalogRow, Data};

    let catalog = [CatalogRow {
        gene: "PMS2".into(),
        hgnc_id: ".".into(),
        chrom: "chr7".into(),
        start: "0".into(),
        reasons: "segdup".into(),
        owner: ".".into(),
        table: None,
    }];
    let mut observed = Vec::new();
    for count in [0, 1] {
        let dir = folder(&format!("body-counts-{count}"), &full_sections());
        let table = dir.join("callability.tsv");
        std::fs::write(
            &table,
            format!("#chrom\tstart\tend\tregion\t10X\nchr7\t0\t50000\tPMS2\t{count}\n"),
        )
        .unwrap();
        let collected = Callability::read(&catalog, table.to_str().unwrap()).unwrap();
        let data = pycompat::json::dumps(
            &Data::Callability(collected).to_json(),
            &pycompat::json::Dump::default(),
        )
        .unwrap();
        let sections = swap(
            "callability",
            &format!(r#""callability":{{"state":"ok","data":{data}}}"#),
        );
        let (bundle, _) = run(&format!("fact-from-body-counts-{count}"), &sections);
        observed.push(st(coverage(&bundle, "PMS2")[0], &["state"]).to_owned());
    }
    assert_eq!(observed, ["not_assessed", "partial"]);
}

#[test]
fn ownhealth_distinguishes_dedicated_caller_run_states() {
    let mut failures = Vec::new();
    for (tag, status, expected_note) in [
        (
            "ran",
            r#","owner_status":"ran""#,
            "the dedicated caller (pypgx, step 32) ran",
        ),
        (
            "absent",
            r#","owner_status":"not run""#,
            "the dedicated caller (pypgx, step 32) did not run",
        ),
        (
            "stale",
            r#","owner_status":"from an earlier run""#,
            "the dedicated caller (pypgx, step 32) has a result from an earlier run",
        ),
        (
            "legacy",
            "",
            "run status of the dedicated caller (pypgx, step 32) is unknown",
        ),
        (
            "null",
            r#","owner_status":null"#,
            "run status of the dedicated caller (pypgx, step 32) is unknown",
        ),
    ] {
        for (share, positive) in [(0.0, false), (0.4286, true)] {
            let owned = format!(
                r#""not_read_owned":[{{"gene":"TESTGENE","owner":"pypgx","owner_step":"32"{status},"share":{share},"status":"not read"}}]"#
            );
            let sections = full_sections().replacen(r#""not_read_owned":[]"#, &owned, 1);
            let (bundle, _) = run(&format!("owner-{tag}-{positive}"), &sections);
            let row = coverage(&bundle, "TESTGENE")[0];
            let state = if positive || tag == "ran" {
                "partial"
            } else {
                "not_assessed"
            };
            if st(row, &["state"]) != state || !st(row, &["note"]).contains(expected_note) {
                failures.push(format!(
                    "{tag}, {share}: expected {state} and {expected_note}, got {row:?}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The note on a gene whose own step ran says what the step found, or why it
/// found nothing. A summary of an older version says `ran` for both.
#[test]
fn a_gene_with_a_caller_of_its_own_says_what_the_caller_found() {
    let pypgx = r#""pypgx":{"state":"ok","data":{
        "cnv_call":{"GSTM1":"WholeDel1","SULT1A1":"not called: pypgx gave no copy-number call",
            "CYP2A6":"not called: pypgx failed","CYP2B6":"not called: its depth check failed",
            "UGT2B15":"Indeterminate","CYP2D6":"Normal"},
        "not_callable":["UGT1A4"]}}"#;
    let ran = "the dedicated caller (pypgx, step 32) ran";
    let none = "the dedicated caller (pypgx, step 32) gave no call for this gene";
    let table = "star alleles it called are not part of this file: see step 32's table";
    let mut failures = Vec::new();
    for (gene, saved, want, state) in [
        (
            "GSTM1",
            "ran",
            format!("{ran}: copy-number call WholeDel1; {table}"),
            "partial",
        ),
        (
            "SULT1A1",
            "ran",
            format!("{ran}: no copy-number call; {table}"),
            "partial",
        ),
        (
            "SULT1A1",
            "gave no call",
            format!("{none}: neither a copy number nor two star alleles"),
            "not_assessed",
        ),
        (
            "UGT2B15",
            "gave no call",
            format!("{none}: copy-number call Indeterminate, no two star alleles"),
            "not_assessed",
        ),
        (
            "UGT2B17",
            "gave no call",
            format!("{none}: its table holds no result for this gene"),
            "not_assessed",
        ),
        (
            "CYP2A6",
            "gave no call",
            format!("{none}: pypgx failed"),
            "not_assessed",
        ),
        (
            "CYP2A6",
            "ran",
            format!("{none}: pypgx failed"),
            "not_assessed",
        ),
        (
            "CYP2B6",
            "ran",
            format!("{none}: its depth check failed"),
            "not_assessed",
        ),
        (
            "UGT1A4",
            "ran",
            format!("{none}: it cannot call this gene on this reference"),
            "not_assessed",
        ),
    ] {
        let owned = format!(
            r#""not_read_owned":[{{"gene":"{gene}","owner":"pypgx","owner_step":"32","owner_status":"{saved}","share":0.0,"status":"not read"}}]"#
        );
        let sections = swap("pypgx", pypgx).replacen(r#""not_read_owned":[]"#, &owned, 1);
        let (bundle, _) = run(&format!("found-{gene}-{}", saved.len()), &sections);
        let row = coverage(&bundle, gene)[0];
        if !st(row, &["note"]).ends_with(&want) || st(row, &["state"]) != state {
            failures.push(format!(
                "{gene}, {saved}: expected {state}, {want}, got {row:?}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// LPA's note names the missing KIV-2 count, and so does the fact its two
/// sites still give.
#[test]
fn lpa_says_why_it_has_no_kiv2_count() {
    let why = "too little depth: 6.1x over the single-copy LPA exons, under the 8x the count needs";
    for (name, data, note, state) in [
        (
            "counted",
            r#""status":"estimated","kiv2_copies":"35.0","message":"about 35""#.to_owned(),
            "the dedicated caller (cn_loci:LPA_KIV2, step 46) ran: KIV-2 repeats counted"
                .to_owned(),
            "partial",
        ),
        (
            "shallow",
            format!(r#""status":"too little depth","kiv2_copies":".","message":"{why}""#),
            format!(
                "the dedicated caller (cn_loci:LPA_KIV2, step 46) gave no call for this gene: no KIV-2 count ({why})"
            ),
            "not_assessed",
        ),
    ] {
        let owned = r#""not_read_owned":[{"gene":"LPA","owner":"cn_loci:LPA_KIV2","owner_step":"46","owner_status":"ran","share":0.0,"status":"not read"}]"#;
        let full = full_sections();
        let from = full.find(r#""status":"estimated","kiv2_copies""#).unwrap();
        let to = from + full[from..].find(r#","variants""#).unwrap();
        let sections = format!("{}{data}{}", &full[..from], &full[to..]).replacen(
            r#""not_read_owned":[]"#,
            owned,
            1,
        );
        let (bundle, _) = run(&format!("kiv2-{name}"), &sections);
        let row = coverage(&bundle, "LPA")[0];
        assert!(st(row, &["note"]).ends_with(&note), "{name}: {row:?}");
        assert_eq!(st(row, &["state"]), state, "{name}: {row:?}");
        let summary = st(fact(&bundle, "risk_marker", "LPA")[0], &["summary"]);
        assert_eq!(
            summary.contains(&format!("KIV-2 count not estimated ({why})")),
            name == "shallow",
            "{summary}"
        );
    }
}

/// The other owners write their file also without a result. The note says so
/// with the reason the owner gave, also for a summary that saved `ran`.
#[test]
fn an_owner_without_a_result_says_why() {
    let parascopy = r#""parascopy":{"state":"ok","data":{
        "smn1":{"cn":null,"text":"1 (quality 12, filter PASS), not resolved"},
        "smn2":{"cn":2,"text":"2 (quality 30, filter PASS)"},"agcn_filter":"PASS",
        "hba":{"status":"not assessed","message":"not assessed: flank depth under 8x (7.1x and 7.4x), too low to compare"},
        "cyp21a2":{"status":"called","finding":"none","cyp21a2_copies":"2"},
        "dosage":[{"locus":"HP","status":"not assessed","reason":"low_control_depth"},
            {"locus":"CCL3L1","status":"called","reason":"."}],
        "loci":[{"genes":"GBA1,GBAP1","status":"not assessed","text":"not assessed: no read over chr1:1-2"},
            {"genes":"PMS2,PMS2CL","status":"called","partly_called":true,"text":"4"},
            {"genes":"NCF1,NCF1B","status":"called","text":"6"},
            {"genes":"CFH","status":"not resolved","text":"."},
            {"genes":"STRC,STRCP1","status":"unreadable","text":"unreadable"}]}}"#;
    let blood = r#""bloodtype":{"state":"ok","data":{"systems":[
        {"system":"RhD","phenotype":"not determined","note":"no read depth over RHD"}]}}"#;
    let hla = r#""hla":{"state":"ok","data":{"loci":[
        {"gene":"HLA-DRB3","alleles":["DRB3*01:01,DRB3*02:02"],"quality":["0"]}]}}"#;
    let absent = "the gene may be absent in this person, which is common";
    let mut failures = Vec::new();
    for (gene, owner, step, want, state) in [
        (
            "SMN2",
            "parascopy",
            "35",
            ") ran".to_owned(),
            "partial",
        ),
        (
            "SMN1",
            "parascopy",
            "35",
            ") gave no call for this gene: no copy number of its own at exon 7: 1 (quality 12, filter PASS), not resolved".to_owned(),
            "not_assessed",
        ),
        (
            "GBA1",
            "parascopy",
            "35",
            ") gave no call for this gene: no read over chr1:1-2".to_owned(),
            "not_assessed",
        ),
        (
            "PMS2",
            "parascopy",
            "35",
            ") ran: only a part of the gene's regions was called".to_owned(),
            "partial",
        ),
        ("NCF1", "parascopy", "35", ") ran".to_owned(), "partial"),
        (
            "CFH",
            "parascopy",
            "35",
            ") gave no call for this gene: no region with a whole copy number, filter PASS and quality 20 or more".to_owned(),
            "not_assessed",
        ),
        (
            "STRC",
            "parascopy",
            "35",
            "run status of the dedicated caller (parascopy, step 35) is unknown".to_owned(),
            "not_assessed",
        ),
        (
            "HBA1",
            "cn_loci:HBA",
            "35",
            ") gave no call for this gene: flank depth under 8x (7.1x and 7.4x), too low to compare".to_owned(),
            "not_assessed",
        ),
        ("CYP21A2", "cn_loci:CYP21A2", "35", ") ran".to_owned(), "partial"),
        (
            "HP",
            "cn_loci:HP",
            "35",
            ") gave no call for this gene: low control depth".to_owned(),
            "not_assessed",
        ),
        ("CCL3L3", "cn_loci:CCL3L1", "35", ") ran".to_owned(), "partial"),
        (
            "RHD",
            "cn_loci:RHD",
            "41",
            ") gave no call for this gene: RhD not determined (no read depth over RHD)".to_owned(),
            "not_assessed",
        ),
        (
            "HLA-DRB3",
            "hla",
            "08",
            format!(") gave no call for this gene: T1K has only candidates of quality 0; {absent}"),
            "not_assessed",
        ),
        (
            "HLA-DRB4",
            "hla",
            "08",
            format!(") gave no call for this gene: T1K typed no allele; {absent}"),
            "not_assessed",
        ),
    ] {
        let entry = format!(
            r#""not_read_owned":[{{"gene":"{gene}","owner":"{owner}","owner_step":"{step}","owner_status":"ran","share":0.0,"status":"not read"}}]"#
        );
        let sections = format!(
            "{},{parascopy},{blood}",
            swap("hla", hla).replacen(r#""not_read_owned":[]"#, &entry, 1)
        );
        let (bundle, _) = run(&format!("owner-{gene}"), &sections);
        let row = coverage(&bundle, gene)[0];
        let note = st(row, &["note"]);
        // Later parts of the note speak of other things: this one stands whole.
        if !(note.ends_with(&want) || note.contains(&format!("{want}; "))) || st(row, &["state"]) != state {
            failures.push(format!("{gene}: expected {state}, {want}, got {row:?}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// CYP2D6 has a step that accepts or withholds the call: without a fact,
/// the note gives that step's reason.
#[test]
fn cyp2d6_without_a_fact_says_why_step_36_withheld_it() {
    let dir = folder("cyp2d6-withheld", &{
        let owned = r#""not_read_owned":[{"gene":"CYP2D6","owner":"pypgx","owner_step":"32","owner_status":"ran","share":0.0,"status":"not read"}]"#;
        swap(
            "pypgx",
            r#""pypgx":{"state":"ok","data":{"cnv_call":{"CYP2D6":"Normal"}}}"#,
        )
        .replacen(r#""not_read_owned":[]"#, owned, 1)
    });
    let path = dir.join("summary.json");
    let text = std::fs::read_to_string(&path).unwrap();
    let mut doc = pycompat::json::loads(&text).unwrap();
    if let Value::Object(m) = &mut doc {
        m.insert(
            "cyp2d6".into(),
            pycompat::json::loads(
                r#"{"calls":{"pypgx":"*1/*2","Cyrius":"*1/*4"},"agree":false,
                    "consensus":{"result":"indeterminate","passed_to_pharmcat":false,"reason":"pypgx and Cyrius disagree"}}"#,
            )
            .unwrap(),
        );
    }
    std::fs::write(
        &path,
        pycompat::json::dumps(&doc, &pycompat::json::Dump::default()).unwrap(),
    )
    .unwrap();
    let built = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    let row = coverage(&built, "CYP2D6")[0];
    assert!(
        st(row, &["note"]).ends_with(
            "the dedicated caller (pypgx, step 32) ran: copy-number call Normal; step 36 passed on no CYP2D6 result (pypgx and Cyrius disagree)"
        ),
        "{row:?}"
    );
}

#[test]
fn hla_facts_follow_the_second_caller_and_the_step36_decision() {
    for (name, alleles, state, optitype, step36, expect) in [
        (
            "agree-negative",
            r#""HLA-B*07:02:01","HLA-B*08:01:01""#,
            "absent",
            "yes",
            Some("*07:02/*08:01\tyes\tT1K and OptiType (step 08), which agree at two fields"),
            Some("ref"),
        ),
        (
            "agree-positive",
            r#""HLA-B*57:01:01","HLA-B*08:01:01""#,
            "present",
            "yes",
            Some("*57:01/*08:01\tyes\tT1K and OptiType (step 08), which agree at two fields"),
            Some("alt"),
        ),
        (
            "disagree",
            r#""HLA-B*07:02:01","HLA-B*08:01:01""#,
            "absent",
            "no",
            None,
            None,
        ),
        (
            "withheld",
            r#""HLA-B*57:01:01","HLA-B*08:01:01""#,
            "present",
            "yes",
            Some("indeterminate\tno\tT1K and OptiType disagree at two fields"),
            None,
        ),
        (
            "two-allele-other-run",
            r#""HLA-B*07:02:01","HLA-B*08:01:01""#,
            "absent",
            "",
            Some("*57:01/*08:01\tyes\tT1K (step 08)"),
            None,
        ),
        (
            "two-allele-reversed",
            r#""HLA-B*07:02:01","HLA-B*08:01:01""#,
            "absent",
            "",
            Some("*08:01/*07:02\tyes\tT1K (step 08)"),
            Some("ref"),
        ),
        (
            "legacy-single",
            r#""HLA-B*07:02:01""#,
            "absent",
            "",
            Some("*07:02/*07:02\tyes\tT1K (step 08): one allele, read as homozygous"),
            None,
        ),
        (
            "corroborated-single-other-run",
            r#""HLA-B*57:01:01""#,
            "present",
            "yes:*57:01/*57:01",
            Some(
                "*07:02/*07:02\tyes\tT1K and OptiType (step 08), which agree at two fields; OptiType called two copies of T1K's one reported allele",
            ),
            None,
        ),
        (
            "corroborated-single-other-caller",
            r#""HLA-B*57:01:01""#,
            "present",
            "yes:*07:02/*07:02",
            Some(
                "*57:01/*57:01\tyes\tT1K and OptiType (step 08), which agree at two fields; OptiType called two copies of T1K's one reported allele",
            ),
            None,
        ),
        (
            "corroborated-single-legacy-summary",
            r#""HLA-B*07:02:01""#,
            "uncertain",
            "yes",
            Some(
                "*07:02/*07:02\tyes\tT1K and OptiType (step 08), which agree at two fields; OptiType called two copies of T1K's one reported allele",
            ),
            None,
        ),
        (
            "corroborated-single",
            r#""HLA-B*07:02:01""#,
            "uncertain",
            "yes",
            Some(
                "*07:02/*07:02\tyes\tT1K and OptiType (step 08), which agree at two fields; OptiType called two copies of T1K's one reported allele",
            ),
            Some("ref"),
        ),
        (
            "legacy-duplicated-agreement",
            r#""HLA-B*07:02:01""#,
            "uncertain",
            "yes",
            Some("*07:02/*07:02\tyes\tT1K and OptiType (step 08), which agree at two fields"),
            None,
        ),
    ] {
        let table =
            |row| format!("Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t{row}\tT1K\n");
        let live = step36.map(table);
        let saved = match name {
            "corroborated-single"
            | "corroborated-single-other-caller"
            | "legacy-duplicated-agreement"
            | "two-allele-other-run"
            | "two-allele-reversed" => live.clone(),
            "corroborated-single-other-run" => Some(table(
                "*57:01/*57:01\tyes\tT1K and OptiType (step 08), which agree at two fields; OptiType called two copies of T1K's one reported allele",
            )),
            _ => None,
        };
        let snapshot = saved.map_or(String::new(), |contents| {
            format!(r#","step36_sha256":"{}""#, sha256_hex(contents.as_bytes()))
        });
        let comparison = if optitype.is_empty() {
            String::new()
        } else {
            let pair = step36
                .and_then(|r| r.split_once('\t'))
                .map_or("", |(result, _)| result);
            let (optitype, pair) = optitype.split_once(':').unwrap_or((optitype, pair));
            format!(
                r#","optitype":{{"genes":[{{"gene":"HLA-B","agree":"{optitype}","optitype":"{pair}"}}]}}"#
            )
        };
        let sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":[{alleles}],"low_confidence":false}}],
                "derived":{{"alleles":[{{"allele":"B*57:01","kind":"drug","state":"{state}"}}]}}
                {comparison}{snapshot}
            }}}}"#
        );
        let dir = folder(name, &sections);
        if let Some(contents) = live {
            std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
            std::fs::write(
                dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
                contents,
            )
            .unwrap();
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let hla = fact(&b, "hla", "HLA-B");
        assert_eq!(
            hla.first().map(|f| st(f, &["value", "call_state"])),
            expect,
            "{name}"
        );
        // A WGS negative is never a clinical one: every drug fact names its
        // limit, and a negative only T1K made is low.
        let want = match name {
            "agree-negative" | "corroborated-single" => {
                Some(("not found in the WGS typing", "medium"))
            }
            "agree-positive" => Some(("detected", "medium")),
            "two-allele-reversed" => Some(("not found in the WGS typing", "low")),
            _ => None,
        };
        if let Some((words, level)) = want {
            let f = hla[0];
            assert!(st(f, &["summary"]).contains(words), "{name}: {f:?}");
            assert_eq!(st(f, &["confidence", "level"]), level, "{name}");
            assert!(
                arr(f, "limitations").iter().any(|l| {
                    matches!(l, Value::Str(t) if t.contains("a negative does not rule the allele out")
                        && t.contains("clinical HLA test"))
                }),
                "{name}: {f:?}"
            );
            assert_eq!(
                st(coverage(&b, "HLA-B")[0], &["state"]),
                "assessed",
                "{name}"
            );
        }
        if name == "corroborated-single" {
            let tools = get(hla[0], &["evidence", "tools"]).unwrap();
            assert_eq!(
                tools,
                &Value::Array(vec![
                    Value::Str("T1K".into()),
                    Value::Str("OptiType".into())
                ])
            );
        }
        if name == "corroborated-single-other-run" {
            assert!(
                b.warnings
                    .iter()
                    .any(|w| w.contains("step 36 differs from the saved HLA summary"))
            );
        }
        if matches!(
            name,
            "corroborated-single-legacy-summary" | "corroborated-single-other-caller"
        ) {
            assert!(
                b.warnings
                    .iter()
                    .any(|w| w.contains("step 36 cannot corroborate the saved HLA typing"))
            );
        }
        if name == "withheld" {
            assert!(
                b.warnings
                    .iter()
                    .any(|w| w.contains("T1K observed this marker"))
            );
        }
    }
}

#[test]
fn hla_facts_keep_the_saved_marker_when_only_the_other_alleles_suffix_differs() {
    for (name, other, optitype, saved, expected) in [
        ("suffix-only", "*08:67", "*57:01/*08:67", true, Some("alt")),
        ("different-optitype", "*08:67", "*57:01/*08:68", true, None),
        ("no-saved-consensus", "*08:67", "*57:01/*08:67", false, None),
        ("different-step36", "*08:68", "*57:01/*08:67", true, None),
        ("stale-step36", "*08:67", "*57:01/*08:67", true, None),
        ("held", "*08:67", "*57:01/*08:67", true, None),
        ("suffix-on-marker", "*08:67", "*57:01/*08:67", true, None),
    ] {
        let table = format!(
            "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t*57:01/{other}\tyes\tT1K and OptiType (step 08), which agree at two fields; T1K's *08:67N passed as *08:67: PharmCAT acts on neither\tT1K, OptiType\n"
        );
        let snapshot = if name == "stale-step36" {
            format!(r#","step36_sha256":"{}""#, sha256_hex(b"an older decision"))
        } else if saved {
            format!(r#","step36_sha256":"{}""#, sha256_hex(table.as_bytes()))
        } else {
            String::new()
        };
        let marker = if name == "suffix-on-marker" {
            "HLA-B*57:01:01N"
        } else {
            "HLA-B*57:01:01"
        };
        let held = name == "held";
        let sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":["{marker}","HLA-B*08:67:01N"],
                    "quality":["1","1"],"low_confidence":false,"withheld_from_pharmcat":{held}}}],
                "derived":{{"alleles":[{{"allele":"B*57:01","kind":"drug","state":"present"}}]}},
                "optitype":{{"genes":[{{"gene":"HLA-B","agree":"no","optitype":"{optitype}"}}]}}
                {snapshot}
            }}}}"#
        );
        let dir = folder(name, &sections);
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            table,
        )
        .unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let hla = fact(&b, "hla", "HLA-B");
        assert_eq!(
            hla.first().map(|f| st(f, &["value", "call_state"])),
            expected,
            "{name}"
        );
    }
}

#[test]
fn hla_facts_keep_an_observed_lone_positive_without_inferring_absence() {
    let unresolved =
        "indeterminate\tno\tT1K reports one allele: homozygous or a missing second copy";
    let legacy = "*57:01/*57:01\tyes\tT1K (step 08): one allele, read as homozygous";
    for (name, quality, comparison, step36, keep) in [
        ("lone-positive", "60", "", Some(unresolved), true),
        ("positive-without-consensus", "60", "", None, true),
        ("legacy-t1k-only-positive", "60", "", Some(legacy), true),
        (
            "legacy-t1k-only-different-observation",
            "60",
            "",
            Some(legacy),
            false,
        ),
        (
            "legacy-t1k-only-null-observation",
            "60",
            "",
            Some(legacy),
            false,
        ),
        ("legacy-t1k-only-zero-quality", "0", "", Some(legacy), false),
        (
            "legacy-t1k-only-discordant",
            "60",
            "no",
            Some(legacy),
            false,
        ),
        (
            "legacy-t1k-only-different-allele",
            "60",
            "",
            Some("*07:02/*07:02\tyes\tT1K (step 08): one allele, read as homozygous"),
            false,
        ),
        ("discordant-positive", "60", "no", Some(unresolved), false),
        ("second-caller-no-call", "60", "not compared", None, false),
        (
            "withheld-lone-positive",
            "60",
            "",
            Some("indeterminate\tno\tT1K and OptiType disagree at two fields"),
            false,
        ),
        ("lone-positive-quality-0", "0", "", Some(unresolved), false),
    ] {
        let optitype = if comparison.is_empty() {
            String::new()
        } else {
            format!(r#", "optitype":{{"genes":[{{"gene":"HLA-B","agree":"{comparison}"}}]}}"#)
        };
        let contents = step36.map(|row| {
            format!("Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t{row}\tT1K\n")
        });
        let snapshot = contents.as_ref().map_or(String::new(), |text| {
            format!(r#","step36_sha256":"{}""#, sha256_hex(text.as_bytes()))
        });
        let observed = match name {
            "legacy-t1k-only-different-observation" => "HLA-B*07:02:01",
            "legacy-t1k-only-null-observation" => "HLA-B*57:01:01N",
            _ => "HLA-B*57:01:01",
        };
        let sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":["{observed}"],"quality":["{quality}"],"low_confidence":false}}],
                "derived":{{"alleles":[
                    {{"allele":"B*57:01","kind":"drug","state":"present"}},
                    {{"allele":"B*58:01","kind":"drug","state":"absent"}}
                ]}}
                {optitype}{snapshot}
            }}}}"#
        );
        let dir = folder(name, &sections);
        if let Some(contents) = contents {
            std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
            std::fs::write(
                dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
                contents,
            )
            .unwrap();
        }
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let hla = fact(&b, "hla", "HLA-B");
        assert_eq!(hla.len(), if keep { 1 } else { 0 }, "{name}");
        if let Some(f) = hla.first() {
            assert_eq!(st(f, &["value", "marker"]), "HLA-B*57:01", "{name}");
            assert_eq!(st(f, &["value", "call_state"]), "alt", "{name}");
            assert!(st(f, &["summary"]).contains("second allele is unresolved"));
            assert!(arr(f, "drug_guidance").is_empty(), "{name}");
            assert!(
                coverage(&b, "HLA-B")
                    .iter()
                    .any(|c| st(c, &["state"]) == "partial")
            );
        }
    }
}

#[test]
fn hla_facts_withhold_conflicting_rows_even_with_legacy_passed_consensus() {
    let loci = [
        r#"{"gene":"HLA-B","alleles":["HLA-B*07:02:01","HLA-B*08:01:01"],"quality":["60","60"]}"#,
        r#"{"gene":"HLA-B","alleles":["HLA-B*57:01:01","HLA-B*08:01:01"],"quality":["60","60"]}"#,
    ];
    let consensus = "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t*07:02/*08:01\tyes\tT1K (step 08)\tT1K\n";
    let sections = format!(
        r#""hla":{{"state":"ok","data":{{"loci":[{},{}],
        "derived":{{"alleles":[{{"allele":"B*57:01","kind":"drug","state":"absent"}}]}},
        "step36_sha256":"{}"}}}}"#,
        loci[0],
        loci[1],
        sha256_hex(consensus.as_bytes()),
    );
    let dir = folder("hla-conflicting-legacy-rows", &sections);
    std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        consensus,
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let rows = fact(&b, "hla", "HLA-B");
    assert!(
        rows.is_empty(),
        "conflicting T1K rows produced a marker claim: {rows:?}"
    );
    assert_eq!(st(coverage(&b, "HLA-B")[0], &["state"]), "partial");
}

/// Step 36 writes one row for a gene. Rows of an HLA gene that differ are
/// no result, in either order, also when one names the gene with a space
/// after it: the first row must not stand for the gene.
#[test]
fn hla_rows_of_step36_that_disagree_are_no_fact_in_either_order() {
    let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
    let passed =
        "HLA-B\t*57:01/*08:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K\n";
    let export = |name: &str, rows: &[&str]| {
        let sections = r#""hla":{"state":"ok","data":{
            "loci":[{"gene":"HLA-B","alleles":["HLA-B*57:01:01","HLA-B*08:01:01"],"low_confidence":false}],
            "derived":{"alleles":[{"allele":"B*57:01","kind":"drug","state":"present"}]},
            "optitype":{"genes":[{"gene":"HLA-B","agree":"yes","optitype":"*57:01/*08:01"}]}
        }}"#;
        let dir = folder(name, sections);
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            format!("{head}{}", rows.concat()),
        )
        .unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    // The control: the one passing row.
    let b = export("hla-rows-one", &[passed]);
    let hla = fact(&b, "hla", "HLA-B");
    assert_eq!(hla.len(), 1, "{:?}", coverage(&b, "HLA-B"));
    assert_eq!(st(hla[0], &["value", "call_state"]), "alt");
    for (n, gene) in ["HLA-B", "HLA-B "].into_iter().enumerate() {
        let withheld =
            format!("{gene}\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K\n");
        let other = format!("{gene}\t*07:02/*08:01\tyes\tT1K (step 08)\tT1K\n");
        for (k, rows) in [
            [passed, withheld.as_str()],
            [withheld.as_str(), passed],
            [passed, other.as_str()],
            [other.as_str(), passed],
        ]
        .iter()
        .enumerate()
        {
            let name = format!("hla-rows-{n}-{k}");
            let b = export(&name, rows);
            let hla = fact(&b, "hla", "HLA-B");
            assert!(hla.is_empty(), "{name}: {hla:?}");
            let cover = coverage(&b, "HLA-B")[0];
            assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
            assert!(
                st(cover, &["note"])
                    .contains("step 36's consensus table holds rows for the gene that disagree"),
                "{name}: {cover:?}"
            );
        }
    }
}

/// Two rows of an HLA gene that both withhold it, for other reasons, are
/// two results too: the first one must not decide what T1K's call alone
/// says of a marker. A row that names the gene in quotes is a row of the
/// gene, and a row cut short says nothing of it: neither can hide beside
/// the passing row. No fact, in either order. The control is the passing
/// row alone.
#[test]
fn hla_rows_of_step36_with_other_reasons_or_damage_are_no_fact_in_either_order() {
    let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
    let one_allele = "HLA-B\tindeterminate\tno\tOptiType reported only one allele\tT1K, OptiType\n";
    let disagree =
        "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType\n";
    let quoted = disagree.replacen("HLA-B", "\"HLA-B\"", 1);
    let cut = "HLA-B\tindeterminate\tno\n";
    let export = |name: &str, rows: &str| {
        let sections = r#""hla":{"state":"ok","data":{
            "loci":[{"gene":"HLA-B","alleles":["HLA-B*57:01:01","HLA-B*08:01:01"],"low_confidence":false}],
            "derived":{"alleles":[{"allele":"B*57:01","kind":"drug","state":"present"}]},
            "optitype":{"genes":[{"gene":"HLA-B","agree":"yes","optitype":"*57:01/*08:01"}]}
        }}"#;
        let dir = folder(name, sections);
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            format!("{head}{rows}"),
        )
        .unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let passed =
        "HLA-B\t*57:01/*08:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K\n";
    let b = export("hla-withheld-passed", passed);
    let hla = fact(&b, "hla", "HLA-B");
    assert_eq!(hla.len(), 1, "{:?}", coverage(&b, "HLA-B"));
    assert_eq!(st(hla[0], &["value", "call_state"]), "alt");
    for (name, rows) in [
        ("reasons", format!("{one_allele}{disagree}")),
        ("reasons-reversed", format!("{disagree}{one_allele}")),
        ("quoted", format!("{passed}{quoted}")),
        ("quoted-reversed", format!("{quoted}{passed}")),
        ("cut", format!("{passed}{cut}")),
        ("cut-reversed", format!("{cut}{passed}")),
    ] {
        let b = export(&format!("hla-withheld-{name}"), &rows);
        let hla = fact(&b, "hla", "HLA-B");
        assert!(hla.is_empty(), "{name}: {hla:?}");
        let cover = coverage(&b, "HLA-B")[0];
        assert_eq!(st(cover, &["state"]), "partial", "{name}: {cover:?}");
        assert!(
            st(cover, &["note"])
                .contains("step 36's consensus table holds rows for the gene that disagree"),
            "{name}: {cover:?}"
        );
    }
}

#[test]
fn unread_step36_leaves_an_untyped_hla_locus_not_assessed() {
    let sections = r#""hla":{"state":"ok","data":{
        "loci":[{"gene":"HLA-B","alleles":["HLA-B*57:01:01","HLA-B*08:01:01"]}],
        "derived":{"alleles":[
            {"allele":"A*31:01","kind":"drug","state":"not_determined"},
            {"allele":"B*57:01","kind":"drug","state":"present"}
        ]}
    }}"#;
    let dir = folder("hla-unread-consensus", sections);
    std::fs::create_dir_all(dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv"))).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(b.warnings.iter().any(|w| w.contains("cannot read step 36")));
    assert_eq!(st(coverage(&b, "HLA-A")[0], &["state"]), "not_assessed");
    assert_eq!(st(coverage(&b, "HLA-B")[0], &["state"]), "partial");
    assert!(fact(&b, "hla", "HLA-B").is_empty());
}

/// GQ and DP do not say whether reads came from the gene or from a
/// near-identical copy. A hit in a gene the coverage map marks paralog
/// (PMS2 here: step 16b could not read it, reasons segdup) stays at medium
/// confidence and says why; a hit in a gene without one stays high.
#[test]
fn a_hit_in_a_paralog_gene_is_never_high_confidence() {
    use og_summary::collect::sections::{Callability, CatalogRow, Data};

    // PMS2 is owned by parascopy in assets/callability_genes.tsv, so the
    // summary producer places it in callability.not_read_owned.
    let catalog = [CatalogRow {
        gene: "PMS2".into(),
        hgnc_id: "HGNC:9122".into(),
        chrom: "chr7".into(),
        start: "5970924".into(),
        reasons: "segdup".into(),
        owner: "parascopy".into(),
        table: None,
    }];
    let dir = folder("paralog-confidence-table", &full_sections());
    let table = dir.join("callability.tsv");
    std::fs::write(
        &table,
        "#chrom\tstart\tend\tregion\t10X\nchr7\t5970924\t6009130\tPMS2\t30947\n",
    )
    .unwrap();
    let collected = Callability::read(&catalog, table.to_str().unwrap()).unwrap();
    let callability = Data::Callability(collected).to_json();
    assert!(arr(&callability, "not_read").is_empty());
    assert_eq!(arr(&callability, "not_read_owned").len(), 1);
    let data = pycompat::json::dumps(&callability, &pycompat::json::Dump::default()).unwrap();

    let brca2 = hit("chr13", 32_320_000, "BRCA2", "het", "Pathogenic", 2, None);
    let pms2 = hit("chr7", 5_990_000, "PMS2", "het", "Pathogenic", 2, None);
    let sections = swap(
        "callability",
        &format!(r#""callability":{{"state":"ok","data":{data}}}"#),
    )
    .replacen(&brca2, &format!("{brca2},{pms2}"), 1);
    let (b, _) = run("paralog-confidence", &sections);
    let f = facts(&b)
        .iter()
        .find(|f| st(f, &["gene"]) == "PMS2")
        .expect("a PMS2 fact");
    assert_eq!(st(f, &["confidence", "level"]), "medium");
    let basis = st(f, &["confidence", "basis"]);
    assert!(
        basis.starts_with("GQ 60, DP 35; PMS2 has a near-identical copy elsewhere"),
        "{basis}"
    );
    assert!(
        st(f, &["summary"]).contains("PMS2 has a near-identical copy elsewhere in the genome"),
        "{}",
        st(f, &["summary"])
    );
    let control = facts(&b)
        .iter()
        .find(|f| st(f, &["gene"]) == "BRCA2")
        .expect("a BRCA2 fact");
    assert_eq!(st(control, &["confidence", "level"]), "high");
    assert_eq!(st(control, &["confidence", "basis"]), "GQ 60, DP 35");
}

#[test]
fn a_sex_specific_prs_says_who_it_was_built_for_and_what_chrx_lost() {
    // No sex declared: og prs table keeps both one-sex scores' percentiles
    // and leaves the prostate score's 8 chrX rows out.
    let scores = r#""prs":{"state":"ok","source":"prs/x.tsv","data":{"scores":[
        {"condition":"Breast cancer","pgs_id":"PGS000004","matched":"300","total":"313","percentile":"70.0","group":"EUR","evaluated_in":["EUR"],
         "applies_to":"female","sex_check":"no sex declared","chrx":"0"},
        {"condition":"Prostate cancer","pgs_id":"PGS000662","matched":"260","total":"269","percentile":"55.0","group":"EUR","evaluated_in":["EUR"],
         "applies_to":"male","sex_check":"no sex declared","chrx":"8 left out"},
        {"condition":"Coronary artery disease","pgs_id":"PGS000018","matched":"1900","total":"2000","percentile":"86.0","group":"EUR","evaluated_in":["EUR"],
         "applies_to":"","sex_check":"","chrx":"0"}]}}"#;
    let (b, _) = run("prs-sex", &swap("prs", scores));
    let by_id = |id: &str| {
        *facts(&b)
            .iter()
            .filter(|f| st(f, &["category"]) == "prs")
            .collect::<Vec<_>>()
            .iter()
            .find(|f| st(f, &["value", "pgs_id"]) == id)
            .unwrap_or_else(|| panic!("{id}: {:?}", facts(&b)))
    };
    let limits = |f: &Value| -> Vec<String> {
        arr(f, "limitations")
            .iter()
            .map(|l| match l {
                Value::Str(t) => t.clone(),
                _ => String::new(),
            })
            .collect()
    };
    let breast = by_id("PGS000004");
    assert_eq!(st(breast, &["value", "applies_to"]), "female");
    assert_eq!(st(breast, &["value", "sex_check"]), "no sex declared");
    assert!(
        limits(breast)
            .iter()
            .any(|l| l.contains("built for women only")),
        "{breast:?}"
    );
    let prostate = by_id("PGS000662");
    assert_eq!(st(prostate, &["value", "applies_to"]), "male");
    let l = limits(prostate);
    assert!(l.iter().any(|l| l.contains("built for men only")), "{l:?}");
    assert!(
        l.iter()
            .any(|l| l.contains("chrX were not scored (8 left out)")),
        "{l:?}"
    );
    // A score for both sexes says neither.
    let cad = by_id("PGS000018");
    assert!(get(cad, &["value", "applies_to"]).is_none(), "{cad:?}");
    assert_eq!(limits(cad).len(), 1, "{cad:?}");
}

#[test]
fn a_rare_apoe_e3r_pair_keeps_its_genotype_without_an_effect_size_claim() {
    let common =
        r#"{"rsid":"rs429358+rs7412","genotype":"e3/e4","status":"called","reading":"One e4."}"#;
    let sections = full_sections();
    assert!(sections.contains(common));
    // The pair's reading as step 42 writes it.
    let rules = std::fs::read_to_string(repo().join("assets/genotype_rules.tsv")).unwrap();
    let reading = rules
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|c| c.len() >= 5 && c[0] == "combination" && c[1] == "APOE" && c[2] == "e3r/e4")
        .map(|c| c[4].to_owned())
        .expect("the e3r/e4 reading");
    // e3r is Arg112 with Cys158; summaries saved before the rename call it e1.
    for pair in ["e3r/e4", "e3r/e2", "e3r/e3r", "e1/e4"] {
        let rare = sections.replace(
            common,
            &format!(
                r#"{{"rsid":"rs429358+rs7412","genotype":"{pair}","status":"called","reading":"{reading}"}}"#
            ),
        );
        let (b, _) = run(&format!("apoe-{}", pair.replace('/', "-")), &rare);
        let apoe = fact(&b, "risk_marker", "APOE");
        assert_eq!(apoe.len(), 1, "{pair}: {:?}", facts(&b));
        let apoe = apoe[0];
        assert_eq!(st(apoe, &["value", "haplotype"]), pair);
        assert_eq!(
            st(apoe, &["value", "alzheimer_risk"]),
            "not known: Farrer 1997 did not measure it"
        );
        assert!(
            st(apoe, &["summary"]).contains("the risk is not known here"),
            "{apoe:?}"
        );
        // Nothing in the fact reads as an all-clear; the same words as in
        // rust/og/tests/genome_traits_report.rs.
        let all = format!("{apoe:?}").to_lowercase();
        for bad in ["no risk", "no alzheimer's risk", "not at risk"] {
            assert!(!all.contains(bad), "{pair}: {bad:?} in {all}");
        }
        assert_eq!(st(apoe, &["evidence", "level"]), "E4", "{apoe:?}");
        assert!(get(apoe, &["evidence", "pmids"]).is_none(), "{apoe:?}");
        assert!(!st(apoe, &["evidence", "native"]).contains("effect size"));
    }

    // A pair the studies evaluated keeps its cited evidence.
    let (b, _) = run("apoe-e3e4", &sections);
    let apoe = fact(&b, "risk_marker", "APOE")[0];
    assert_eq!(st(apoe, &["evidence", "level"]), "E2");
    assert_eq!(
        get(apoe, &["evidence", "pmids"]),
        Some(&Value::Array(vec![
            Value::Int(8346443),
            Value::Int(9343467)
        ]))
    );
    assert!(get(apoe, &["value", "alzheimer_risk"]).is_none());
}

/// The zygosity and GT each hit at `positions` exports with, for a sample
/// whose declared sex is `sex` and whose sections add `extra`.
fn x_calls(
    name: &str,
    sex: &str,
    extra: &str,
    hits: &[(u64, &str, &str)],
) -> Vec<(String, String)> {
    let records: Vec<String> = hits
        .iter()
        .map(|(pos, gene, zyg)| hit("chrX", *pos, gene, zyg, "Pathogenic", 2, None))
        .collect();
    let sections = format!(
        r#""clinvar":{{"state":"ok","data":{{"hits":[{}]}}}}{extra}"#,
        records.join(",")
    );
    let dir = folder(name, &sections);
    let path = dir.join("summary.json");
    let text = std::fs::read_to_string(&path).unwrap().replace(
        r#""declared_sex":"female""#,
        &format!(r#""declared_sex":"{sex}""#),
    );
    std::fs::write(&path, text).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    hits.iter()
        .map(|(pos, gene, _)| {
            let f = facts(&b)
                .iter()
                .find(|f| {
                    st(f, &["gene"]) == *gene
                        && get(&arr(f, "variants")[0], &["pos"])
                            == Some(&Value::Int(i128::from(*pos)))
                })
                .unwrap_or_else(|| panic!("no fact for {gene} {pos}: {:?}", facts(&b)));
            let g = &arr(f, "variants")[0];
            (
                st(g, &["genotype", "zygosity"]).to_owned(),
                st(g, &["genotype", "gt"]).to_owned(),
            )
        })
        .collect()
}

/// A male has one copy of chrX outside the PARs. DeepVariant's haploid call
/// there is GT 1/1, which reads "hom"; the export says hemizygous, GT 1. A
/// PAR1 call stays hom, a het call is never recoded, and a female's call, a
/// sex the sources dispute or an XXY reading keep the caller's genotype.
#[test]
fn a_male_s_haploid_x_call_exports_as_hemizygous() {
    let hits = [
        (32_000_001, "DMD", "hom"),
        (32_000_005, "DMD", "het"),
        (640_000, "SHOX", "hom"),
    ];
    let hemi = ("hemi".to_owned(), "1".to_owned());
    let hom = ("hom".to_owned(), "1/1".to_owned());
    let het = ("het".to_owned(), "0/1".to_owned());
    assert_eq!(
        x_calls("hemi-male", "male", "", &hits),
        [hemi.clone(), het.clone(), hom.clone()]
    );
    assert_eq!(
        x_calls(
            "hemi-male-checked",
            "male",
            r#","sex_check":{"state":"ok","data":{"inferred_sex":"male","cn_chrX":"1","cn_chrY":"1","karyotype":null}}"#,
            &hits
        ),
        [hemi, het.clone(), hom.clone()]
    );
    assert_eq!(
        x_calls("hemi-female", "female", "", &hits),
        [hom.clone(), het.clone(), hom.clone()]
    );
    assert_eq!(
        x_calls(
            "hemi-disputed",
            "male",
            r#","sex_check":{"state":"ok","data":{"inferred_sex":"female","cn_chrX":"2","cn_chrY":"0","karyotype":null}}"#,
            &hits
        ),
        [hom.clone(), het.clone(), hom.clone()]
    );
    assert_eq!(
        x_calls(
            "hemi-xxy",
            "male",
            r#","sex_check":{"state":"ok","data":{"inferred_sex":"male","cn_chrX":"2","cn_chrY":"1","karyotype":"47,XXY"}}"#,
            &hits
        ),
        [hom.clone(), het.clone(), hom.clone()]
    );
    // Step 16 on a whole genome that fits neither sex blocks it, also where no
    // karyotype has a name (chrX 1.5). A slice says nothing, nor does an
    // `unknown` of a summary from before `assessed`. 47,XYY stays blocked by
    // its karyotype, and a low chrY is a man's.
    let hemi = ("hemi".to_owned(), "1".to_owned());
    for (name, data, first) in [
        (
            "x15",
            r#""inferred_sex":"unknown","assessed":true,"karyotype":null"#,
            &hom,
        ),
        (
            "x0",
            r#""inferred_sex":"unknown","assessed":true,"karyotype":"45,X""#,
            &hom,
        ),
        (
            "xxy",
            r#""inferred_sex":"unknown","assessed":true,"karyotype":"47,XXY""#,
            &hom,
        ),
        (
            "xyy",
            r#""inferred_sex":"male","assessed":true,"karyotype":"47,XYY""#,
            &hom,
        ),
        (
            "less-y",
            r#""inferred_sex":"male","assessed":true,"karyotype":null"#,
            &hemi,
        ),
        (
            "two-x-no-y-number",
            r#""inferred_sex":"unknown","assessed":false,"cn_chrX":"2.0","cn_chrY":"","karyotype":null"#,
            &hom,
        ),
        (
            "slice-one-x",
            r#""inferred_sex":"unknown","assessed":false,"cn_chrX":"1.0","cn_chrY":"1.0","karyotype":null"#,
            &hemi,
        ),
        (
            "slice-no-number",
            r#""inferred_sex":"unknown","assessed":false,"cn_chrX":"","cn_chrY":"","karyotype":null"#,
            &hemi,
        ),
        (
            "older-two-x",
            r#""inferred_sex":"unknown","cn_chrX":"2.0","karyotype":null"#,
            &hemi,
        ),
        (
            "slice",
            r#""inferred_sex":"unknown","assessed":false,"karyotype":null"#,
            &hemi,
        ),
        (
            "older",
            r#""inferred_sex":"unknown","karyotype":null"#,
            &hemi,
        ),
    ] {
        let extra = format!(r#","sex_check":{{"state":"ok","data":{{{data}}}}}"#);
        assert_eq!(
            x_calls(&format!("hemi-call-{name}"), "male", &extra, &hits),
            [first.clone(), het.clone(), hom.clone()],
            "{name}"
        );
    }
}

/// Some callers write that one copy as a bare GT 1, which og-clinvar keeps as
/// it is. Anywhere else a bare 1 does not say how many copies have the change.
#[test]
fn a_bare_haploid_call_is_hemizygous_only_on_a_male_s_one_copy() {
    let hits = [
        (32_000_001, "DMD", "1"),
        (32_000_005, "DMD", "hom"),
        (640_000, "SHOX", "1"),
    ];
    let pair = |zygosity: &str, gt: &str| (zygosity.to_owned(), gt.to_owned());
    let (hemi, hom, open) = (pair("hemi", "1"), pair("hom", "1/1"), pair("unknown", ""));
    let sexes = |sex: &str, karyotype: &str| {
        format!(
            r#","sex_check":{{"state":"ok","data":{{"inferred_sex":"{sex}","karyotype":{karyotype}}}}}"#
        )
    };
    for (name, declared, extra, want) in [
        ("male", "male", String::new(), [&hemi, &hemi, &open]),
        (
            "checked",
            "male",
            sexes("male", "null"),
            [&hemi, &hemi, &open],
        ),
        ("female", "female", String::new(), [&open, &hom, &open]),
        (
            "disputed",
            "male",
            sexes("female", "null"),
            [&open, &hom, &open],
        ),
        (
            "xxy",
            "male",
            sexes("male", r#""47,XXY""#),
            [&open, &hom, &open],
        ),
    ] {
        assert_eq!(
            x_calls(&format!("bare-{name}"), declared, &extra, &hits),
            want.map(Clone::clone),
            "{name}"
        );
    }
}

#[test]
fn a_bare_vcf_call_keeps_both_the_copy_and_read_limits() {
    let records = [
        hit("chrX", 640_000, "SHOX", "1", "Pathogenic", 2, None),
        hit("chrX", 32_000_001, "DMD", "1", "Pathogenic", 2, None),
    ];
    let (b, _) = run("bare-vcf", &clinvar(&records.join(",")));
    for gene in ["SHOX", "DMD"] {
        let f = fact(&b, "monogenic_pathogenic", gene)[0];
        let basis = st(f, &["confidence", "basis"]);
        assert!(
            basis.contains("does not say how many copies"),
            "{gene}: {basis}"
        );
        assert!(
            basis.contains("the reads were not checked here"),
            "{gene}: {basis}"
        );
    }
}

/// A listed gene's bare GT 1 in a male counts as the ACMG card counts it.
#[test]
fn a_male_s_bare_haploid_gla_call_stays_a_counted_finding() {
    let pos = 101_400_004;
    let (r, a) = snv(pos);
    let sections = format!(
        r#"{},"acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[{{"gene":"GLA","variant":"chrX:{pos} {r}>{a}","genotype":"hemi"}}]}}}},"read_count":{{"state":"ok","data":{{}}}}"#,
        clinvar(&named(
            &hit("chrX", pos, "GLA", "1", "Pathogenic", 2, None),
            "Fabry disease"
        ))
    );
    for (sex, category, zygosity) in [
        ("male", "acmg_sf", "hemi"),
        ("female", "monogenic_pathogenic", "unknown"),
    ] {
        let dir = folder(&format!("bare-gla-{sex}"), &sections);
        let path = dir.join("summary.json");
        let text = std::fs::read_to_string(&path).unwrap().replace(
            r#""declared_sex":"female""#,
            &format!(r#""declared_sex":"{sex}""#),
        );
        std::fs::write(&path, text).unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
        let found = fact(&b, category, "GLA");
        assert_eq!(found.len(), 1, "{sex}: {:?}", facts(&b));
        assert_eq!(
            st(&arr(found[0], "variants")[0], &["genotype", "zygosity"]),
            zygosity,
            "{sex}"
        );
    }
}

#[test]
fn lpa_keeps_a_4925_splice_variant_read_without_the_count() {
    let marker = |status: &str| {
        format!(
            r#"{{"marker":"LPA KIV-2 4925G>A","rsid":"rs1484919544","status":"{status}","alt_reads":"9",
            "depth":"640","fraction":"0.014","copies":".","kiv2_copies":".","message":"."}}"#
        )
    };
    let section = |count: &str, status: &str| {
        swap(
            "lpa",
            &format!(
                r#""lpa":{{"state":"ok","source":"lpa/x.tsv","data":{{{count},"risk_alleles":0,"variants":[],"null_allele":{}}}}}"#,
                marker(status)
            ),
        )
    };
    let shallow = r#""status":"too little depth","kiv2_copies":".""#;

    // Too little depth for the count, no step 42 sites, the splice variant
    // present: a fact with the reading, and LPA partial, not unassessed.
    let (b, _) = run("lpa-4925-only", &section(shallow, "present"));
    let lpa = fact(&b, "risk_marker", "LPA");
    assert_eq!(lpa.len(), 1, "{:?}", facts(&b));
    let lpa = lpa[0];
    assert_eq!(st(lpa, &["value", "kiv2_4925_status"]), "present");
    let summary = st(lpa, &["summary"]);
    assert!(
        summary.contains("KIV-2 4925G>A splice variant present, 9 of 640 reads carry it"),
        "{summary}"
    );
    assert!(summary.contains("KIV-2 count not estimated"), "{summary}");
    assert!(
        arr(lpa, "limitations")
            .iter()
            .any(|l| matches!(l, Value::Str(t) if t.contains("cannot tell which copy"))),
        "{lpa:?}"
    );
    assert!(
        arr(get(lpa, &["evidence"]).unwrap(), "pmids").contains(&Value::Int(28444229)),
        "{lpa:?}"
    );
    let row = coverage(&b, "LPA")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("4925G>A"), "{row:?}");

    // With the count, the reading sits beside it.
    let low = r#""status":"estimated","kiv2_copies":"15.0","class":"low""#;
    let (b, _) = run("lpa-4925-low", &section(low, "uncertain"));
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    let summary = st(lpa, &["summary"]);
    assert!(
        summary.contains("KIV-2 about 15 copies") && summary.contains("splice variant uncertain"),
        "{summary}"
    );

    // Not seen is no finding: without the count it stays unassessed.
    let (b, _) = run("lpa-4925-not-seen", &section(shallow, "not seen"));
    assert!(fact(&b, "risk_marker", "LPA").is_empty());
    assert_eq!(st(coverage(&b, "LPA")[0], &["state"]), "not_assessed");
}

#[test]
fn ryr1_and_cacna1s_are_assessed_only_when_their_pgx_call_is_there() {
    // Both genes are on the ACMG SF and CPIC lists and get one row. The
    // ClinVar screen read them (step 16b ran, mean depth 30).
    let pgx_missing = |row: &Value, why: &str| {
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "other"),
            "{row:?}"
        );
        let note = st(row, &["note"]);
        assert!(
            note.contains("ClinVar screen read this gene") && note.contains(why),
            "{note}"
        );
    };
    // PharmCAT's table holds CACNA1S but no RYR1 row.
    let (b, _) = run("dual-panel", &full_sections());
    assert_eq!(st(coverage(&b, "CACNA1S")[0], &["state"]), "assessed");
    pgx_missing(coverage(&b, "RYR1")[0], "PharmCAT does not call this gene");
    // PharmCAT made no call.
    let sections = full_sections().replace(
        r#"{"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}"#,
        r#"{"gene":"CACNA1S","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
    );
    let (b, _) = run("dual-panel-no-call", &sections);
    pgx_missing(coverage(&b, "CACNA1S")[0], "PharmCAT made no call");
    // The PGx steps did not run.
    let (b, _) = run("dual-panel-no-pgx", &swap("cpic", ""));
    for gene in ["RYR1", "CACNA1S"] {
        pgx_missing(coverage(&b, gene)[0], "the PGx steps (07, 27) did not run");
    }
}

#[test]
fn an_unconfirmed_outside_call_withdraws_joint_guidance_from_the_other_gene() {
    // The report's phenytoin recommendation names CYP2C9 and its outside
    // HLA-B call together. When step 27 did not confirm that HLA-B call, the
    // CYP2C9 fact must not carry it. (DPWG's phenytoin row names CYP2C9
    // alone and may stay.)
    let cyp2c9 = r#"{"gene":"CYP2C9","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"},"#;
    let with = |hla_b: &str| {
        full_sections()
            .replace(
                r#"{"gene":"CYP3A4","#,
                &format!(r#"{cyp2c9}{{"gene":"CYP3A4","#),
            )
            .replace(
                r#"{"gene":"HLA-B","diplotype":"*57:01/*58:01","phenotype":"HLA-B*58:01 positive","status":"non-normal"}"#,
                hla_b,
            )
    };
    // CPIC's phenytoin rows reach the fact as guidance, or as the note that
    // they conflict without population labels; either way they are there.
    let drugs = |b: &Built| -> Vec<String> {
        let f = fact(b, "pgx", "CYP2C9")[0];
        arr(f, "drug_guidance")
            .iter()
            .filter(|g| st(g, &["source"]) == "CPIC")
            .map(|g| st(g, &["drug"]).to_owned())
            .chain(arr(f, "limitations").iter().filter_map(|l| match l {
                Value::Str(t) if t.starts_with("CPIC guidance for phenytoin") => {
                    Some("phenytoin".to_owned())
                }
                _ => None,
            }))
            .collect()
    };
    let (ok, _) = run(
        "joint-confirmed",
        &with(
            r#"{"gene":"HLA-B","diplotype":"*15:02/*57:01","phenotype":"HLA-B*15:02 positive","status":"non-normal"}"#,
        ),
    );
    assert!(
        drugs(&ok).iter().any(|d| d == "phenytoin"),
        "control: a confirmed HLA-B keeps the joint guidance: {:?}",
        drugs(&ok)
    );
    let (stale, _) = run(
        "joint-stale",
        &with(
            r#"{"gene":"HLA-B","diplotype":"*15:02/*57:01","phenotype":"outside call not confirmed by step 36","status":"not called"}"#,
        ),
    );
    assert!(
        !drugs(&stale).iter().any(|d| d == "phenytoin"),
        "a stale HLA-B withdraws phenytoin from CYP2C9: {:?}",
        drugs(&stale)
    );
}

/// The limitations of a fact, as text.
fn limits(f: &Value) -> Vec<&str> {
    arr(f, "limitations").iter().map(|v| st(v, &[])).collect()
}

#[test]
fn apoe_keeps_its_studies_and_their_limits_beside_the_odds_ratio() {
    let rules = std::fs::read_to_string(repo().join("assets/genotype_rules.tsv")).unwrap();
    let note = rules
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|c| c.len() >= 7 && c[0] == "rule" && c[1] == "APOE")
        .map(|c| c[6].to_owned())
        .expect("the APOE rule");
    assert!(note.contains("people of European descent"), "{note}");
    // A reading that quotes an odds ratio, as step 42 writes it for e3/e4.
    let odds = full_sections().replace(
        r#""reading":"One e4.""#,
        r#""reading":"One e4: odds of Alzheimer's disease about 3.2 times those of e3/e3. A risk factor, not a diagnosis.""#,
    );
    let (b, _) = run("apoe-odds", &odds);
    let apoe = fact(&b, "risk_marker", "APOE")[0];
    assert_eq!(limits(apoe), [note.as_str()], "{apoe:?}");
    let summary = st(apoe, &["summary"]);
    assert!(summary.contains("about 3.2 times"), "{summary}");
    assert!(
        summary.contains("studies of people of European descent (Farrer 1997)"),
        "{summary}"
    );
    assert!(summary.contains("not a lifetime risk"), "{summary}");
    assert_eq!(summary.matches("not a diagnosis").count(), 1, "{summary}");
    // A reading with no odds ratio carries the note in its limitations only.
    let (b, _) = run("apoe-plain", &full_sections());
    let apoe = fact(&b, "risk_marker", "APOE")[0];
    assert_eq!(limits(apoe), [note.as_str()], "{apoe:?}");
    assert_eq!(
        st(apoe, &["summary"]),
        "APOE e3/e4. One e4. It is not a diagnosis."
    );
}

/// Two eligible GBA1 variants with a supported trans assessment: the combined
/// finding keeps medium confidence and normal publication, and carries the
/// paralog (wrong-copy) warning and copy-specific confirmation advice into
/// both `summary` and `confidence.basis`.
#[test]
fn a_trans_pair_in_a_paralog_gene_keeps_the_wrong_copy_warning() {
    let sites = [155_235_700, 155_235_800];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr1:{pos} {reference}>{alternate}")
    });
    let hits = sites
        .into_iter()
        .map(|pos| hit("chr1", pos, "GBA1", "het", "Pathogenic", 2, None))
        .collect::<Vec<_>>()
        .join(",");
    let rows = keys
        .iter()
        .map(|key| {
            format!(
                r#"{{"gene":"GBA1","variant":"{key}","genotype":"het",
                "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (b, _) = run(
        "trans-paralog-gba1",
        &format!(
            r#""callability":{{"state":"ok","data":{{"not_read":[
                {{"gene":"GBA1","reasons":["segdup"],"share":0.72,"status":"not read"}}
            ],"not_read_owned":[]}}}},
            "clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
            "carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
        ),
    );
    let facts = fact(&b, "monogenic_pathogenic", "GBA1");
    assert_eq!(facts.len(), 1, "{facts:?}");
    let combined = facts[0];
    assert_eq!(arr(combined, "variants").len(), 2);
    assert_eq!(st(combined, &["confidence", "level"]), "medium");
    assert_eq!(
        get(combined, &["confirm_clinically"]),
        Some(&Value::Bool(true))
    );
    let summary = st(combined, &["summary"]);
    assert!(
        summary.contains("GBA1 has a near-identical copy elsewhere in the genome"),
        "{summary}"
    );
    assert!(
        summary.contains("wrong copy") && summary.contains("tells the copies apart"),
        "{summary}"
    );
    let basis = st(combined, &["confidence", "basis"]);
    assert!(
        basis.contains("The phase assessment supports the phase."),
        "{basis}"
    );
    assert!(
        basis.contains("GBA1 has a near-identical copy elsewhere in the genome")
            && basis.contains("wrong copy"),
        "{basis}"
    );
    assert!(
        basis.contains("Confirm both variants with a clinical test that tells the copies apart."),
        "{basis}"
    );
}

/// Partial chrX omission ("3 scored, 5 left out ...") says the omitted chrX
/// variants did not contribute; complete omission ("8 left out ...") keeps the
/// complete-omission text.
#[test]
fn prs_chrx_limitation_distinguishes_partial_from_complete_omission() {
    let scores = r#""prs":{"state":"ok","source":"prs/x.tsv","data":{"scores":[
        {"condition":"Partial X trait","pgs_id":"PGS000901","matched":"250","total":"260","percentile":"62.0","group":"EUR","evaluated_in":["EUR"],
         "applies_to":"","sex_check":"","chrx":"3 scored, 5 left out (not matched in the panel run)"},
        {"condition":"Complete X trait","pgs_id":"PGS000902","matched":"250","total":"260","percentile":"58.0","group":"EUR","evaluated_in":["EUR"],
         "applies_to":"","sex_check":"","chrx":"8 left out (not matched in the panel run)"}]}}"#;
    let (b, _) = run("prs-chrx-partial", &swap("prs", scores));
    let by_id = |id: &str| {
        facts(&b)
            .iter()
            .find(|f| st(f, &["category"]) == "prs" && st(f, &["value", "pgs_id"]) == id)
            .unwrap_or_else(|| panic!("{id}"))
    };
    let partial = by_id("PGS000901");
    let partial_limits = limits(partial);
    assert!(
        partial_limits.iter().any(|l| {
            l.contains("3 scored, 5 left out (not matched in the panel run)")
                && l.contains("omitted chrX variants did not contribute")
                && !l.contains("rests on the other variants only")
        }),
        "{partial_limits:?}"
    );
    let complete = by_id("PGS000902");
    let complete_limits = limits(complete);
    assert!(
        complete_limits.iter().any(|l| {
            l.contains("8 left out (not matched in the panel run)")
                && l.contains("Variants of this score on chrX were not scored")
                && l.contains("rests on the other variants only")
        }),
        "{complete_limits:?}"
    );
}

#[test]
fn a_named_carrier_finding_keeps_its_call_stars_and_the_confirm_sentence() {
    // A 0-star heterozygous call reads no plainer than any other ClinVar fact.
    let record = hit("chr12", 102_840_004, "PAH", "het", "Pathogenic", 0, None).replace(
        r#""clinvar_condition":"""#,
        r#""clinvar_condition":"Phenylketonuria""#,
    );
    let (b, _) = run(
        "carrier-zero-stars",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#),
    );
    let carriers = fact(&b, "carrier", "PAH");
    assert_eq!(carriers.len(), 1, "{:?}", facts(&b));
    assert_eq!(st(carriers[0], &["condition", "name"]), "Phenylketonuria");
    let summary = st(carriers[0], &["summary"]);
    for words in [
        "(het)",
        "reviewed at 0 stars",
        "Confirm the research result with clinical testing.",
        "It is listed for Phenylketonuria.",
        "Ask a genetic counsellor about reproductive risk",
    ] {
        assert!(summary.contains(words), "{words}: {summary}");
    }
}

#[test]
fn a_contradicted_cyp2d6_call_withdraws_joint_guidance_from_cyp2c19() {
    // The report's amitriptyline recommendation names CYP2C19 and CYP2D6
    // (*1/*3) together. When step 36 contradicts PharmCAT's CYP2D6 call,
    // that call is left out, and the CYP2C19 fact must not carry the
    // guidance PharmCAT chose with it either.
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let drugs = |b: &Built| -> Vec<String> {
        let f = fact(b, "pgx", "CYP2C19")[0];
        arr(f, "drug_guidance")
            .iter()
            .filter(|g| st(g, &["source"]) == "CPIC")
            .map(|g| st(g, &["drug"]).to_owned())
            .chain(arr(f, "limitations").iter().filter_map(|l| match l {
                Value::Str(t) if t.starts_with("CPIC guidance for amitriptyline") => {
                    Some("amitriptyline".to_owned())
                }
                _ => None,
            }))
            .collect()
    };
    let agreed = r#"{"calls":{"PharmCAT":"*1/*3","pypgx":"*1/*3","Cyrius":"*1/*3"},"agree":true,
        "consensus":{"result":"*1/*3","passed_to_pharmcat":true,"reason":"x","source":null},"probable":null}"#;
    let dir = folder_with("d6-joint-agreed", &called, agreed);
    let ok = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(
        drugs(&ok).iter().any(|d| d == "amitriptyline"),
        "control: a confirmed CYP2D6 keeps the joint guidance: {:?}",
        drugs(&ok)
    );
    for (name, block) in [
        (
            "d6-joint-disagree",
            r#"{"calls":{"PharmCAT":"*1/*3","pypgx":"*1/*3","Cyrius":"*1/*1"},"agree":false,
            "consensus":{"result":"indeterminate","passed_to_pharmcat":false,"reason":"x","source":null},"probable":null}"#,
        ),
        (
            "d6-joint-other",
            r#"{"calls":{"PharmCAT":"*1/*3","pypgx":"*1/*4","Cyrius":"*1/*4"},"agree":true,
            "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"x","source":null},"probable":null}"#,
        ),
    ] {
        let dir = folder_with(name, &called, block);
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        assert!(fact(&b, "pgx", "CYP2D6").is_empty(), "{name}");
        assert!(
            !drugs(&b).iter().any(|d| d == "amitriptyline"),
            "{name}: a contradicted CYP2D6 withdraws amitriptyline from CYP2C19: {:?}",
            drugs(&b)
        );
        // Guidance that names CYP2C19 alone stays.
        assert!(!fact(&b, "pgx", "CYP2C19").is_empty(), "{name}");
    }
}

#[test]
fn the_consensus_confirms_a_cyp2d6_call_spelled_with_tandem_copies() {
    // PharmCAT's row writes the tandem copies one by one, step 36 (pypgx)
    // writes them with a count: the same call, so it is confirmed, not left
    // out as a conflict.
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*36+*36+*10","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let same = r#"{"calls":{"PharmCAT":"*1/*36+*36+*10","pypgx":"*1/*36x2+*10","Cyrius":"*1/*36+*36+*10"},"agree":true,
        "consensus":{"result":"*1/*36x2+*10","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-tandem", &called, same);
    // The report holds the outside call copy by copy; step 36's table
    // writes it with a count, as the saved consensus does.
    cyp2d6_handed_over(&dir, "*1/*36+*36+*10");
    std::fs::write(
        dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
        "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t*1/*36x2+*10\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\n",
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6");
    assert_eq!(d6.len(), 1, "{:?}", coverage(&b, "CYP2D6"));
    assert_eq!(st(d6[0], &["confidence", "level"]), "high", "{:?}", d6[0]);
}

/// A gene in the catalog for a coding exon in a segmental duplication
/// (`segdup_exon`) that step 16b could not read is a paralog problem, like
/// one listed for its body (`segdup`), not low depth.
#[test]
fn an_unread_segdup_exon_gene_reads_as_paralog() {
    let sections = full_sections().replace(
        r#"{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"}"#,
        r#"{"gene":"PMS2","reasons":["segdup_exon"],"share":0.81,"status":"not read"}"#,
    );
    let (bundle, _) = run("unread-segdup-exon", &sections);
    let row = coverage(&bundle, "PMS2")[0];
    assert_eq!(
        (st(row, &["state"]), st(row, &["reason"])),
        ("partial", "paralog"),
        "{row:?}"
    );
}

#[test]
fn lpa_limits_name_what_each_number_cannot_show() {
    const BLOOD: &str = "A blood test measures Lp(a).";
    let g = |l: &str| {
        l.starts_with("rs10455872 marks a higher Lp(a) mainly in people of European ancestry")
    };
    let sum = |l: &str| l.starts_with("The KIV-2 count is the total of both chromosomes");
    let c = |l: &str| l.starts_with("The association of rs3798220 C");
    let kinds = |f: &Value| -> Vec<&'static str> {
        arr(f, "limitations")
            .iter()
            .map(|v| st(v, &[]))
            .map(|l| match l {
                BLOOD => "blood",
                l if g(l) => "g",
                l if c(l) => "c",
                l if sum(l) => "sum",
                _ => "other",
            })
            .collect()
    };
    // Both: the G count, the rs3798220 genotype and the KIV-2 count.
    let (b, _) = run("lpa-limits-both", &full_sections());
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert_eq!(kinds(lpa), ["blood", "g", "c", "sum"], "{lpa:?}");
    // The G marker only.
    let marker = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"not assessed","variants":[{"rsid":"rs10455872","genotype":"A/G","status":"called"}]}}"#,
    );
    let (b, _) = run("lpa-limits-marker", &marker);
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert_eq!(get(lpa, &["value", "risk_alleles"]), Some(&Value::Int(1)));
    assert_eq!(kinds(lpa), ["blood", "g"], "{lpa:?}");
    // The KIV-2 count only.
    let kiv2 = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"estimated","kiv2_copies":"37.0","risk_alleles":0,"variants":[]}}"#,
    );
    let (b, _) = run("lpa-limits-kiv2", &kiv2);
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert_eq!(kinds(lpa), ["blood", "sum"], "{lpa:?}");
}

/// HGNC writes open reading frame genes with a lower-case "orf", and
/// OwnHealth accepts them. A symbol it does not accept makes it refuse the
/// whole file, so such a hit is left out by name and the rest stays.
#[test]
fn an_orf_gene_is_exported_and_a_wrong_name_is_left_out() {
    let p = |chrom, pos, gene| hit(chrom, pos, gene, "hom", "Pathogenic", 2, None);
    let hits = [
        p("chr19", 29_700_000, "C19orf12"),
        p("chr9", 27_550_000, "C9orf72"),
        p("chr7", 117_300_000, "CFTR"),
        p("chr7", 117_300_100, "Abcx1"),
        p("chr7", 117_300_200, ""),
    ]
    .join(",");
    let (b, _) = run(
        "orf-symbol",
        &format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}}"#),
    );
    let genes: Vec<&str> = facts(&b).iter().map(|f| st(f, &["gene"])).collect();
    for want in ["C19orf12", "C9orf72", "CFTR"] {
        assert!(genes.contains(&want), "{want}: {genes:?}: {:?}", b.warnings);
    }
    // OwnHealth lists C9orf72 as sensitive, so our file must say so too.
    let c9 = facts(&b).iter().find(|f| st(f, &["gene"]) == "C9orf72");
    assert_ne!(st(c9.unwrap(), &["sensitivity", "level"]), "normal");
    assert!(!genes.contains(&"Abcx1"), "{genes:?}");
    for why in [
        r#"OwnHealth does not accept the gene name "Abcx1""#,
        "ClinVar names no gene here",
    ] {
        assert!(
            b.warnings
                .iter()
                .any(|w| w.contains("left out") && w.contains(why)),
            "{why}: {:?}",
            b.warnings
        );
    }
}

#[test]
fn an_unclear_mt_rnr1_result_is_an_unconfirmed_no_call_never_no_finding() {
    let why = "Result unclear. m.1555A>G was called and passed the checks, but another change at the same position was filtered out. This variant raises the risk of hearing loss from aminoglycoside antibiotics. See the mitochondrial report, and have it confirmed before such an antibiotic is used.";
    let old = r#"{"gene":"MT-RNR1","#;
    let sections = full_sections();
    let at = sections.find(old).expect("the fixture has MT-RNR1");
    let end = at + sections[at..].find('}').unwrap() + 1;
    let row = format!(
        r#"{{"gene":"MT-RNR1","diplotype":"Unknown","phenotype":"{why}","status":"unclear"}}"#
    );
    // The report holds what step 07 handed PharmCAT: the sentence as an
    // outside phenotype, with no allele.
    let (b, _) = run_with(
        "pgx-unclear",
        &format!("{}{row}{}", &sections[..at], &sections[end..]),
        |dir| {
            report_call(
                dir,
                "MT-RNR1",
                &[format!(
                    r#"{{"gene":"MT-RNR1","label":"{why}","phenotypes":["{why}"],"activityScore":null,"outsidePhenotype":true,"allele1":null,"allele2":null}}"#
                )],
            );
        },
    );
    // A reader that asks for the facts of a drug's gene gets one, with the
    // whole sentence, and no call, phenotype or guidance.
    let found = fact(&b, "pgx", "MT-RNR1");
    assert_eq!(found.len(), 1, "{:?}", facts(&b));
    let f = found[0];
    assert_eq!(st(f, &["value", "call_state"]), "no_call", "{f:?}");
    assert_eq!(st(f, &["confidence", "level"]), "unconfirmed", "{f:?}");
    assert_eq!(st(f, &["confidence", "basis"]), why, "{f:?}");
    assert_eq!(st(f, &["summary"]), format!("MT-RNR1: {why}"), "{f:?}");
    for key in ["diplotype", "phenotype"] {
        assert!(get(f, &["value", key]).is_none(), "{key}: {f:?}");
    }
    assert!(arr(f, "drug_guidance").is_empty(), "{f:?}");
    // The coverage map says partial, with the same sentence, never assessed.
    let row = coverage(&b, "MT-RNR1")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert_eq!(st(row, &["note"]), why, "{row:?}");
}

/// PharmCAT 3.4.0 names no VKORC1 phenotype, so step 27 derives the -1639
/// genotype from the called rs9923231 alleles and marks it. The export
/// keeps the genotype as a term the importer reads, and its derivation as
/// a limitation, never as part of the term.
#[test]
fn a_derived_vkorc1_genotype_is_exported_with_its_derivation() {
    let shown = format!("-1639 GA [{}]", og_pgx::report::VKORC1_DERIVED_NOTE);
    let sections = full_sections().replace(
        r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 reference (C)","phenotype":"-1639 GG","status":"normal""#,
        &format!(
            r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 variant (T)","phenotype":"{shown}","status":"non-normal""#
        ),
    );
    assert!(sections.contains(&shown), "the VKORC1 row was replaced");
    let dir = folder("vkorc1-derived", &sections);
    std::fs::copy(
        repo().join("tests/fixtures/pharmcat/pharmcat-3.4.0-vkorc1-cyp4f2.json"),
        dir.join(format!("pharmcat/{SAMPLE}.report.json")),
    )
    .unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    let vk = fact(&b, "pgx", "VKORC1")[0];
    assert_eq!(
        st(vk, &["value", "diplotype"]),
        format!("{} C/T", "rs9923231")
    );
    assert_eq!(st(vk, &["value", "phenotype"]), "-1639 G/A");
    assert!(term_ok("-1639 G/A", Some("VKORC1")));
    let limits: Vec<&str> = arr(vk, "limitations")
        .iter()
        .map(|l| match l {
            Value::Str(t) => t.as_str(),
            _ => "",
        })
        .collect();
    assert!(
        limits
            .iter()
            .any(|l| l.contains("Step 27 derived the -1639 genotype")),
        "{limits:?}"
    );
    // The warfarin guidance names the same term. PharmCAT wrote no
    // recommendation (CYP2C9 is not called in the fixture), so none is
    // made up.
    let warfarin: Vec<_> = arr(vk, "drug_guidance")
        .iter()
        .filter(|g| st(g, &["drug"]) == "warfarin")
        .collect();
    assert_eq!(warfarin.len(), 1, "{vk:?}");
    assert_eq!(st(warfarin[0], &["source"]), "CPIC");
    assert_eq!(st(warfarin[0], &["phenotype"]), "-1639 G/A");
    assert!(get(warfarin[0], &["recommendation"]).is_none());
    assert!(
        !b.warnings.iter().any(|w| w.starts_with("VKORC1")),
        "{:?}",
        b.warnings
    );
}

/// The guidance PharmCAT's report gives a gene is for the report's phenotype
/// of it. A saved row with another phenotype is not a copy of that report,
/// so it is no fact: neither the phenotype nor any drug guidance goes out.
#[test]
fn a_saved_phenotype_that_is_not_the_reports_brings_no_fact_and_no_guidance() {
    let export = |name: &str, saved: &str| {
        let sections = full_sections().replace(
            r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 reference (C)","phenotype":"-1639 GG","status":"normal""#,
            &format!(
                r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 variant (T)","phenotype":"{saved}","status":"non-normal""#
            ),
        );
        assert!(sections.contains(saved), "the VKORC1 row was replaced");
        let dir = folder(name, &sections);
        std::fs::copy(
            repo().join("tests/fixtures/pharmcat/pharmcat-3.2.0-vkorc1-het.json"),
            dir.join(format!("pharmcat/{SAMPLE}.report.json")),
        )
        .unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds")
    };
    let same = export("own-pheno-same", "-1639 GA");
    let vk = fact(&same, "pgx", "VKORC1")[0];
    assert!(!arr(vk, "drug_guidance").is_empty(), "{vk:?}");
    assert_eq!(st(coverage(&same, "VKORC1")[0], &["state"]), "assessed");

    let other = export("own-pheno-other", "-1639 AA");
    let vk = fact(&other, "pgx", "VKORC1");
    assert!(vk.is_empty(), "{vk:?}");
    let row = coverage(&other, "VKORC1")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    let note = st(row, &["note"]);
    assert!(
        note.contains("PharmCAT's report gives a result of VKORC1, ")
            && note.contains("-1639 AA")
            && note.ends_with("Regenerate the summary"),
        "{row:?}"
    );
    let warfarin = facts(&other)
        .iter()
        .filter(|f| format!("{f:?}").contains("warfarin"))
        .count();
    assert_eq!(warfarin, 0, "no fact carries warfarin guidance");
}

/// PharmCAT 3.1 and 3.2 spell a heterozygous VKORC1 -1639 genotype `AG`,
/// step 27 spells it `GA`. The export writes one term for the one genotype.
#[test]
fn a_heterozygous_vkorc1_is_one_term_in_either_spelling() {
    for spelling in ["-1639 AG", "-1639 GA"] {
        let sections = full_sections().replace(
            r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 reference (C)","phenotype":"-1639 GG","status":"normal""#,
            &format!(
                r#""gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 variant (T)","phenotype":"{spelling}","status":"non-normal""#
            ),
        );
        assert!(sections.contains(spelling), "the VKORC1 row was replaced");
        let dir = folder(&format!("vkorc1{}", &spelling[6..]), &sections);
        std::fs::copy(
            repo().join("tests/fixtures/pharmcat/pharmcat-3.2.0-vkorc1-het.json"),
            dir.join(format!("pharmcat/{SAMPLE}.report.json")),
        )
        .unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
        let vk = fact(&b, "pgx", "VKORC1")[0];
        assert_eq!(st(vk, &["value", "phenotype"]), "-1639 G/A", "{spelling}");
        let warfarin: Vec<_> = arr(vk, "drug_guidance")
            .iter()
            .filter(|g| st(g, &["drug"]) == "warfarin")
            .collect();
        assert!(!warfarin.is_empty(), "{spelling}: {vk:?}");
        for g in warfarin {
            assert_eq!(st(g, &["phenotype"]), "-1639 G/A", "{spelling}");
        }
    }
}

/// PharmCAT's drug-level note on phenytoin and fosphenytoin (the CYP2C9 dose
/// holds only without HLA-B*15:02) goes with each exported recommendation of
/// those drugs; a recommendation too long to carry it keeps it as a
/// limitation; a note PharmCAT ties to another gene stays out.
#[test]
fn the_phenytoin_hla_b_note_goes_with_its_exported_recommendation() {
    let hla = "The displayed recommendation for CYP2C9 and phenytoin is ONLY valid for non-carriers of the HLA-B*15:02 high-risk allele.";
    let hemi = "Some VCF files do not specify hemizygous (one X chromosome).";
    let export = |name: &str, fos_rec: &str| {
        let row = r#"{"gene":"CYP2C9","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"},"#;
        let sections = full_sections().replacen("\"genes\":[", &format!("\"genes\":[{row}"), 1);
        let dir = folder(name, &sections);
        let drug = |rec: &str| {
            format!(
                r#"{{"messages":[
                    {{"rule_name":"Phenytoin_HLA-B warning","exception_type":"note","matches":{{"gene":null}},"message":"{hla}"}},
                    {{"rule_name":"G6PD hemizygous samples","exception_type":"note","matches":{{"gene":"G6PD"}},"message":"{hemi}"}}],
                  "guidelines":[{{"annotations":[{{"classification":"Moderate","drugRecommendation":"{rec}",
                    "genotypes":[{{"diplotypes":[{{"gene":"CYP2C9","label":"*1/*3"}}]}}]}}]}}]}}"#
            )
        };
        let report = format!(
            r#"{{"genes":{{"CYP2C9":{{"sourceDiplotypes":[
                {{"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}]}}}},
              "drugs":{{"CPIC Guideline Annotation":{{
                "phenytoin":{},"fosphenytoin":{}}}}}}}"#,
            drug("Use approximately 25% less than typical maintenance dose."),
            drug(fos_rec)
        );
        std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let b = export(
        "pgx-drug-note",
        "Use approximately 25% less than typical maintenance dose.",
    );
    let c9 = fact(&b, "pgx", "CYP2C9")[0];
    let rows: Vec<(&str, &str)> = arr(c9, "drug_guidance")
        .iter()
        .map(|g| (st(g, &["drug"]), st(g, &["recommendation"])))
        .collect();
    let want =
        format!("Use approximately 25% less than typical maintenance dose. PharmCAT note: {hla}");
    assert_eq!(
        rows,
        [
            ("fosphenytoin", want.as_str()),
            ("phenytoin", want.as_str())
        ],
        "{c9:?}"
    );
    assert!(!format!("{c9:?}").contains("hemizygous"), "{c9:?}");
    // A recommendation that fills the text limit keeps the note as a limitation.
    let long = "x ".repeat(990);
    let b = export("pgx-drug-note-long", long.trim());
    let c9 = fact(&b, "pgx", "CYP2C9")[0];
    let fos = arr(c9, "drug_guidance")
        .iter()
        .find(|g| st(g, &["drug"]) == "fosphenytoin")
        .expect("fosphenytoin exported");
    assert!(!st(fos, &["recommendation"]).contains("HLA-B"), "{fos:?}");
    let limits = arr(c9, "limitations");
    assert!(
        limits.iter().any(
            |l| matches!(l, Value::Str(t) if *t == format!("fosphenytoin: PharmCAT note: {hla}"))
        ),
        "{limits:?}"
    );
}

/// A CYP2C9 fact whose PharmCAT report calls `labels`, with one phenytoin
/// recommendation per label and `note` on the drug.
fn phenytoin_limits(
    name: &str,
    labels: &[&str],
    recs: &[&str],
    note: &str,
) -> (Value, Vec<String>) {
    let shown = match labels.len() {
        1 => labels[0].to_owned(),
        n => format!("{} (1 of {n} possible)", labels[0]),
    };
    let row = format!(
        r#"{{"gene":"CYP2C9","diplotype":"{shown}","phenotype":"Intermediate Metabolizer","status":"non-normal"}},"#
    );
    let sections = full_sections().replacen("\"genes\":[", &format!("\"genes\":[{row}"), 1);
    let dir = folder(name, &sections);
    let called: Vec<String> = labels
        .iter()
        .map(|l| format!(r#"{{"label":"{l}","phenotypes":["Intermediate Metabolizer"]}}"#))
        .collect();
    let rows: Vec<String> = labels
        .iter()
        .zip(recs)
        .map(|(l, rec)| {
            format!(
                r#"{{"classification":"Moderate","drugRecommendation":"{rec}",
                    "genotypes":[{{"diplotypes":[{{"gene":"CYP2C9","label":"{l}"}}]}}]}}"#
            )
        })
        .collect();
    let report = format!(
        r#"{{"genes":{{"CYP2C9":{{"sourceDiplotypes":[{}]}}}},
          "drugs":{{"CPIC Guideline Annotation":{{"phenytoin":{{
            "messages":[{{"rule_name":"n","exception_type":"note","matches":{{"gene":null}},"message":"{note}"}}],
            "guidelines":[{{"annotations":[{}]}}]}}}}}}}}"#,
        called.join(","),
        rows.join(",")
    );
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let c9 = fact(&b, "pgx", "CYP2C9")[0].clone();
    let limits = arr(&c9, "limitations")
        .iter()
        .filter_map(|l| match l {
            Value::Str(t) => Some(t.clone()),
            _ => None,
        })
        .collect();
    (c9, limits)
}

/// The importer takes 2,000 characters per limitation: a note that does not
/// fit with its drug's name goes into numbered parts, and no word of it is lost.
#[test]
fn a_long_drug_note_is_split_and_kept_whole() {
    let words: Vec<String> = (0..900).map(|i| format!("w{i}")).collect();
    // 2,000 characters fit alone, but not after "phenytoin: PharmCAT note: ".
    let just = format!("{}ab", "x ".repeat(999));
    assert_eq!(just.chars().count(), 2000);
    for (name, note, parts) in [
        ("pgx-note-2000", just, 2),
        ("pgx-note-parts", words.join(" "), 3),
        ("pgx-note-one-word", "y".repeat(4500), 3),
    ] {
        let (_, limits) = phenytoin_limits(name, &["*1/*3"], &["Lower the dose."], &note);
        let mut whole = String::new();
        for i in 1..=parts {
            let label = format!("phenytoin: PharmCAT note (part {i} of {parts}): ");
            let part = limits
                .iter()
                .find_map(|l| l.strip_prefix(&label))
                .unwrap_or_else(|| panic!("{name}: no part {i} of {parts}"));
            whole += part;
        }
        assert!(limits.iter().all(|l| l.chars().count() <= 2000), "{name}");
        assert_eq!(whole.replace(' ', ""), note.replace(' ', ""), "{name}");
    }
}

/// Two possible diplotypes of one phenotype whose recommendations differ:
/// the recommendations stay out, the drug's note does not.
#[test]
fn guidance_that_differs_between_diplotypes_keeps_the_drug_note() {
    let note = "ONLY valid for non-carriers of HLA-B*15:02.";
    let (c9, limits) = phenytoin_limits(
        "pgx-varying-note",
        &["*1/*3", "*2/*2"],
        &["Lower the dose.", "Halve the dose."],
        note,
    );
    assert!(
        limits
            .iter()
            .any(|l| l.contains("differs among the possible diplotypes")),
        "{limits:?}"
    );
    let want = format!("phenytoin: PharmCAT note: {note}");
    assert_eq!(
        limits.iter().filter(|l| **l == want).count(),
        1,
        "{limits:?}"
    );
    let all = format!("{c9:?}");
    assert!(
        !all.contains("Lower the dose") && !all.contains("Halve the dose"),
        "{all}"
    );
}

#[test]
fn a_clinvar_screen_of_array_calls_leaves_its_genes_partly_assessed() {
    let mark = og_summary::collect::post::ARRAY_MARK;
    let all = full_sections();
    let key = "\"clinvar\":{\"state\":\"ok\",";
    assert!(all.contains(key));
    let chip = all.replacen(
        key,
        &format!("\"clinvar\":{{\"state\":\"ok\",\"partial\":\"{mark}\","),
        1,
    );
    let (b, _) = run("array-screen", &chip);
    // BRCA1 (ACMG SF) and a carrier gene the screen read: callability ran and
    // the mean depth passed, yet only the array's sites were typed.
    for g in ["BRCA1", "HBB"] {
        let row = coverage(&b, g)[0];
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "not_on_array"),
            "{g}: {row:?}"
        );
        assert!(st(row, &["note"]).contains("genotyping array"), "{row:?}");
    }
    // The document still validates: not_on_array is one of OwnHealth's reasons.
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // Control: the same sections without the mark read the genes assessed.
    let (b, _) = run("array-screen-control", &all);
    for g in ["BRCA1", "HBB"] {
        assert_eq!(st(coverage(&b, g)[0], &["state"]), "assessed", "{g}");
    }
}

#[test]
fn hla_facts_keep_a_risk_allele_typed_beside_a_quality_0_partner() {
    // T1K types B*57:01 with quality 60 and its partner with quality 0,
    // which T1K says to ignore. The summary reads B*57:01 present; step 36
    // withholds HLA-B from PharmCAT for the weak partner. The export keeps
    // the observed copy with its partner unresolved, never as absent.
    let weak = "indeterminate\tno\tT1K gives an allele quality 0 or below (T1K says to ignore it)";
    for (name, quality, optitype, step36, keep) in [
        ("weak-partner-positive", ["60", "0"], None, Some(weak), true),
        (
            "weak-partner-without-consensus",
            ["60", "0"],
            None,
            None,
            true,
        ),
        (
            "weak-partner-optitype-calls-marker",
            ["60", "0"],
            Some("*57:01/*07:02"),
            Some(weak),
            true,
        ),
        (
            "weak-partner-optitype-calls-other",
            ["60", "0"],
            Some("*07:02/*08:01"),
            Some(weak),
            false,
        ),
        (
            "marker-on-the-weak-allele",
            ["0", "60"],
            None,
            Some(weak),
            false,
        ),
        ("both-alleles-weak", ["0", "0"], None, Some(weak), false),
        (
            "weak-partner-withheld-for-another-reason",
            ["60", "0"],
            None,
            Some("indeterminate\tno\tT1K and OptiType disagree at two fields"),
            false,
        ),
    ] {
        let optitype = optitype.map_or(String::new(), |pair| {
            format!(
                r#", "optitype":{{"genes":[{{"gene":"HLA-B","agree":"not compared","optitype":"{pair}"}}]}}"#
            )
        });
        let contents = step36.map(|row| {
            format!("Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t{row}\tT1K\n")
        });
        let snapshot = contents.as_ref().map_or(String::new(), |text| {
            format!(r#","step36_sha256":"{}""#, sha256_hex(text.as_bytes()))
        });
        let [q1, q2] = quality;
        let sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":["HLA-B*57:01:01","HLA-B*07:02:01"],"quality":["{q1}","{q2}"],
                    "low_confidence":true,"withheld_from_pharmcat":true}}],
                "derived":{{"alleles":[
                    {{"allele":"B*57:01","kind":"drug","state":"present"}},
                    {{"allele":"B*58:01","kind":"drug","state":"uncertain"}}
                ]}}
                {optitype}{snapshot}
            }}}}"#
        );
        // An OptiType result of an earlier run changes none of it: it can
        // still speak against the marker.
        let file = format!("hla_optitype/{SAMPLE}_hla_concordance.tsv");
        let dirs = [
            folder(name, &sections),
            folder(&format!("{name}-old"), &with_older(&sections, "hla", &file)),
        ];
        for dir in dirs {
            if let Some(contents) = &contents {
                std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
                std::fs::write(
                    dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
                    contents,
                )
                .unwrap();
            }
            let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
            let hla = fact(&b, "hla", "HLA-B");
            assert_eq!(hla.len(), if keep { 1 } else { 0 }, "{name}: {hla:?}");
            // The partner is unresolved either way: HLA-B is never assessed.
            assert!(
                coverage(&b, "HLA-B")
                    .iter()
                    .all(|c| st(c, &["state"]) != "assessed"),
                "{name}"
            );
            if let Some(f) = hla.first() {
                assert_eq!(st(f, &["value", "marker"]), "HLA-B*57:01", "{name}");
                assert_eq!(st(f, &["value", "call_state"]), "alt", "{name}");
                assert_eq!(
                    get(f, &["value", "alleles"]),
                    Some(&Value::Array(vec![Value::Str("HLA-B*57:01:01".into())])),
                    "{name}"
                );
                assert!(st(f, &["summary"]).contains("second allele is unresolved"));
                assert!(
                    st(f, &["confidence", "basis"]).contains("quality 0 or below"),
                    "{name}"
                );
                assert!(arr(f, "drug_guidance").is_empty(), "{name}");
                assert!(
                    coverage(&b, "HLA-B")
                        .iter()
                        .any(|c| st(c, &["state"]) == "partial"
                            && st(c, &["note"]).contains("quality 0 or below")),
                    "{name}: {:?}",
                    coverage(&b, "HLA-B")
                );
            }
        }
    }
}

/// The export of a TPMT and NUDT15 sample whose PharmCAT
/// report gives CPIC's azathioprine recommendation for the two together, in
/// one annotation. NUDT15's *3 position is read or not.
fn thiopurine_export(name: &str, nudt15_read: bool) -> Built {
    let normal = ("*1/*1", "Normal");
    thiopurine_export_of(name, nudt15_read, normal, normal)
}

/// As [`thiopurine_export`], with the TPMT and NUDT15 diplotype and function
/// given; the recommendation is the one for the two.
fn thiopurine_export_of(
    name: &str,
    nudt15_read: bool,
    (tpmt, tpmt_function): (&str, &str),
    (nudt15, nudt15_function): (&str, &str),
) -> Built {
    let nudt15_phenotype = format!("{nudt15_function} Metabolizer");
    let row = thiopurine_annotation(
        &format!(
            "Synthetic joint recommendation for TPMT {} and NUDT15 {}.",
            tpmt_function.to_lowercase(),
            nudt15_function.to_lowercase()
        ),
        (tpmt, tpmt_function),
        (nudt15, nudt15_function),
    );
    thiopurine_export_with(
        name,
        nudt15_read,
        (tpmt, tpmt_function),
        (nudt15, nudt15_function),
        &nudt15_phenotype,
        &row,
    )
}

/// One CPIC azathioprine annotation for the two genes together.
fn thiopurine_annotation(
    text: &str,
    (tpmt, tpmt_function): (&str, &str),
    (nudt15, nudt15_function): (&str, &str),
) -> String {
    format!(
        r#"{{"classification":"Strong","drugRecommendation":"{text}",
            "phenotypes":{{"NUDT15":"{nudt15_function} Metabolizer","TPMT":"{tpmt_function} Metabolizer"}},
            "genotypes":[{{"diplotypes":[
                {{"gene":"NUDT15","label":"{nudt15}"}},{{"gene":"TPMT","label":"{tpmt}"}}]}}]}}"#
    )
}

/// As [`thiopurine_export_of`], with NUDT15's phenotype in PharmCAT's gene
/// table and the azathioprine annotations given.
fn thiopurine_export_with(
    name: &str,
    nudt15_read: bool,
    (tpmt, tpmt_function): (&str, &str),
    (nudt15, nudt15_function): (&str, &str),
    nudt15_phenotype: &str,
    annotations: &str,
) -> Built {
    let dir = thiopurine_folder(
        name,
        nudt15_read,
        (tpmt, tpmt_function),
        (nudt15, nudt15_function),
        nudt15_phenotype,
        annotations,
        |sections| sections,
    );
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

/// The sample folder of [`thiopurine_export_with`], its sections changed by
/// `change`.
fn thiopurine_folder(
    name: &str,
    nudt15_read: bool,
    (tpmt, tpmt_function): (&str, &str),
    (nudt15, nudt15_function): (&str, &str),
    nudt15_phenotype: &str,
    annotations: &str,
    change: impl Fn(String) -> String,
) -> PathBuf {
    let status = |function: &str, read: bool| match (function, read) {
        ("Normal", true) => "normal",
        ("Normal", false) => "incomplete",
        _ => "non-normal",
    };
    let unread = if nudt15_read {
        ""
    } else {
        " [incomplete: positions not read: rs116855232]"
    };
    let nudt15_row = format!(
        r#"{{"gene":"NUDT15","diplotype":"{nudt15}","phenotype":"{nudt15_function} Metabolizer{unread}","status":"{}"}}"#,
        status(nudt15_function, nudt15_read)
    );
    let normal = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let sections = full_sections().replace(
        normal,
        &format!(
            r#"{normal},{{"gene":"TPMT","diplotype":"{tpmt}","phenotype":"{tpmt_function} Metabolizer","status":"{}"}},{nudt15_row}"#,
            status(tpmt_function, true)
        ),
    );
    let dir = folder(name, &change(sections));
    let call = if nudt15_read { r#""C/C""# } else { "null" };
    let report = format!(
        r#"{{"genes":{{
            "TPMT":{{"sourceDiplotypes":[{{"label":"{tpmt}","phenotypes":["{tpmt_function} Metabolizer"]}}]}},
            "NUDT15":{{"sourceDiplotypes":[{{"label":"{nudt15}","phenotypes":["{nudt15_phenotype}"]}}],
                "variants":[{{"position":1,"dbSnpId":"rs116855232","call":{call},"alleles":["*3"]}}]}}
        }},"drugs":{{"CPIC Guideline Annotation":{{"azathioprine":{{
            "guidelines":[{{"annotations":[{annotations}]}}]
        }}}}}}}}"#
    );
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    dir
}

#[test]
fn a_combined_recommendation_is_exported_when_any_row_with_its_text_fits() {
    // CPIC can give two TPMT and NUDT15 combinations the same words. The
    // row for a NUDT15 genotype this sample does not have must not hide the
    // row for the one it has, whichever PharmCAT lists first.
    let normal = ("*1/*1", "Normal");
    let export = |name: &str, rows: [&str; 2]| {
        let rows = rows.map(|nudt15| {
            thiopurine_annotation("Synthetic shared text.", normal, (nudt15, "Normal"))
        });
        let all = rows.join(",");
        thiopurine_export_with(name, true, normal, normal, "Normal Metabolizer", &all)
    };
    for (name, rows) in [
        ("thiopurine-fits-last", ["*1/*2", "*1/*1"]),
        ("thiopurine-fits-first", ["*1/*1", "*1/*2"]),
    ] {
        let b = export(name, rows);
        let tpmt = fact(&b, "pgx", "TPMT")[0];
        assert!(get(tpmt, &["drug_guidance"]).is_some(), "{name}: {tpmt:?}");
        let rows = arr(tpmt, "drug_guidance");
        assert_eq!(rows.len(), 1, "{name}: {tpmt:?}");
        assert_eq!(st(&rows[0], &["recommendation"]), "Synthetic shared text.");
        assert!(get(tpmt, &["limitations"]).is_none(), "{name}: {tpmt:?}");
    }
    // The control: no row fits, so the export names the drug and holds it.
    let b = export("thiopurine-fits-none", ["*1/*2", "*1/*3"]);
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    assert!(get(tpmt, &["drug_guidance"]).is_none(), "{tpmt:?}");
    assert_eq!(arr(tpmt, "limitations").len(), 1, "{tpmt:?}");
}

#[test]
fn a_combined_recommendation_reads_the_other_gene_as_the_report_does() {
    // PharmCAT's gene table can leave NUDT15 Indeterminate while its drug
    // annotations give it a phenotype. Step 27 takes that phenotype, so a
    // row that names NUDT15 by phenotype only shows there, and the export
    // keeps it too.
    let normal = ("*1/*1", "Normal");
    let row = |function: &str| {
        let row = thiopurine_annotation("Synthetic joint text.", normal, ("*1/*1", function));
        let named = r#"{"gene":"NUDT15","label":"*1/*1"},"#;
        assert!(row.contains(named), "{row}");
        row.replace(named, "")
    };
    let export = |name: &str, rows: &str| {
        thiopurine_export_with(name, true, normal, normal, "Indeterminate", rows)
    };
    let b = export("thiopurine-indet", &row("Normal"));
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    assert!(get(tpmt, &["drug_guidance"]).is_some(), "{tpmt:?}");
    let rows = arr(tpmt, "drug_guidance");
    assert_eq!(st(&rows[0], &["recommendation"]), "Synthetic joint text.");
    // The control: the annotations disagree on NUDT15, so it stays
    // Indeterminate and the recommendation is held.
    let both = format!("{},{}", row("Normal"), row("Poor"));
    let b = export("thiopurine-indet-held", &both);
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    assert!(get(tpmt, &["drug_guidance"]).is_none(), "{tpmt:?}");
}

#[test]
fn a_combined_recommendation_is_left_out_while_the_other_gene_is_incomplete() {
    // CPIC's thiopurine recommendations are for the TPMT and the NUDT15
    // phenotype together. NUDT15's *3 position was not read, so the TPMT
    // fact must not carry the recommendation made for NUDT15 normal.
    let b = thiopurine_export("thiopurine-unread", false);
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    assert!(get(tpmt, &["drug_guidance"]).is_none(), "{tpmt:?}");
    assert!(
        arr(tpmt, "limitations").iter().any(|note| matches!(note,
            Value::Str(note) if note.contains("azathioprine is for a combined genotype and also depends on NUDT15, which is incomplete here (positions not read: rs116855232)"))),
        "{tpmt:?}"
    );
    // The control: NUDT15's position read, the fact keeps it.
    let b = thiopurine_export("thiopurine-read", true);
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    let rows = arr(tpmt, "drug_guidance");
    assert_eq!(rows.len(), 1, "{tpmt:?}");
    assert_eq!(
        st(&rows[0], &["recommendation"]),
        "Synthetic joint recommendation for TPMT normal and NUDT15 normal."
    );
    assert!(get(tpmt, &["limitations"]).is_none(), "{tpmt:?}");
}

/// PharmCAT calls TPMT and NUDT15 normal, and pypgx calls NUDT15 *1/*3. The
/// azathioprine recommendation under TPMT is for both genes, so it is not
/// confirmed and names NUDT15. TPMT's own call and confidence stay, and so
/// does a TPMT recommendation that does not depend on NUDT15.
#[test]
fn a_combined_recommendation_names_the_other_gene_the_callers_disagree_on() {
    let normal = ("*1/*1", "Normal");
    let joint = thiopurine_annotation("Synthetic joint text.", normal, normal);
    // NUDT15 is listed, and the annotation gives it no implication: the
    // recommendation does not apply to it.
    let alone = r#"{"classification":"Strong","drugRecommendation":"Synthetic TPMT text.",
        "implications":["TPMT: synthetic"],"phenotypes":{"TPMT":"Normal Metabolizer","NUDT15":"No Result"},
        "genotypes":[{"diplotypes":[{"gene":"TPMT","label":"*1/*1"},{"gene":"NUDT15","label":"Unknown/Unknown"}]}]}"#;
    let warning = "PharmCAT and pypgx (step 32) disagree on NUDT15: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*3 (Intermediate Metabolizer).";
    let conflict = r#""depth_check":{"status":"ok"},"comparison":{"conflicts":1,"one_tool_only":0,"concordant":0,
        "conflict_genes":[{"gene":"NUDT15","pharmcat":"*1/*1","pypgx":"*1/*3"}]}"#;
    let depth = r#""depth_check":{"status":"ok"}"#;
    let export_of = |name: &str, rows: &str, change: &dyn Fn(String) -> String| {
        let dir = thiopurine_folder(
            name,
            true,
            normal,
            normal,
            "Normal Metabolizer",
            rows,
            change,
        );
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let export = |name: &str, change: &dyn Fn(String) -> String| export_of(name, &joint, change);
    let agreed = export("co-gene-agreed", &|s| s);
    let before = fact(&agreed, "pgx", "TPMT")[0].clone();
    let now = export("co-gene-now", &|s| s.replacen(depth, conflict, 1));
    let earlier = export("co-gene-earlier", &|s| {
        s.replacen(
            r#""data":{"undocumented_checked":true,"genes":["#,
            &format!(r#""data":{{"undocumented_checked":true,"warnings":["{warning}"],"genes":["#),
            1,
        )
    });
    for (what, b, said) in [
        (
            "now",
            &now,
            "Not confirmed: pypgx (step 32) called NUDT15 *1/*3, not PharmCAT's diplotype; confirm NUDT15 with a clinical test first. ",
        ),
        (
            "earlier",
            &earlier,
            "Not confirmed: step 27 compared an earlier pypgx (step 32) call of NUDT15, which was not PharmCAT's diplotype; run step 27 again, and confirm NUDT15 with a clinical test first. ",
        ),
    ] {
        let tpmt = fact(b, "pgx", "TPMT")[0];
        let texts: Vec<&str> = arr(tpmt, "drug_guidance")
            .iter()
            .map(|g| st(g, &["recommendation"]))
            .collect();
        assert_eq!(texts, [format!("{said}Synthetic joint text.")], "{what}");
        for key in ["value", "confidence", "summary"] {
            assert_eq!(
                get(tpmt, &[key]),
                get(&before, &[key]),
                "{what}: TPMT's own {key}"
            );
        }
        let nudt15 = fact(b, "pgx", "NUDT15")[0];
        assert_eq!(st(nudt15, &["confidence", "level"]), "medium", "{what}");
        for g in arr(nudt15, "drug_guidance") {
            assert!(
                st(g, &["recommendation"]).starts_with(said),
                "{what}: {g:?}"
            );
        }
    }
    let alone = export_of("co-gene-alone", alone, &|s| s.replacen(depth, conflict, 1));
    let tpmt = fact(&alone, "pgx", "TPMT")[0];
    let guidance = arr(tpmt, "drug_guidance");
    assert_eq!(
        st(&guidance[0], &["recommendation"]),
        "Synthetic TPMT text."
    );
    assert!(!format!("{before:?}").contains("Not confirmed"), "control");
    assert!(
        !format!("{:?}", earlier.doc).contains("*1/*3"),
        "an old diplotype is exported"
    );
}

#[test]
fn a_combined_recommendation_is_left_out_while_a_changed_other_gene_has_an_unread_position() {
    // TPMT *1/*3A with NUDT15 *1/*2, whose *3 position was not read. NUDT15
    // names a changed function, so its status is non-normal, but it may be
    // *2/*3: the row made for *1/*2 is held, and the note names the drug.
    let changed = |name: &str, read: bool| {
        let (tpmt, nudt15) = (("*1/*3A", "Intermediate"), ("*1/*2", "Intermediate"));
        thiopurine_export_of(name, read, tpmt, nudt15)
    };
    let b = changed("thiopurine-changed-unread", false);
    let tpmt = fact(&b, "pgx", "TPMT")[0];
    assert!(get(tpmt, &["drug_guidance"]).is_none(), "{tpmt:?}");
    assert!(
        arr(tpmt, "limitations").iter().any(|note| matches!(note,
            Value::Str(note) if note.contains("azathioprine is for a combined genotype and also depends on NUDT15, which is incomplete here (positions not read: rs116855232). Confirm with clinical testing."))),
        "{tpmt:?}"
    );
    // NUDT15's own fact holds the same recommendation: it is the row for
    // the pair, and its own call is the unsettled half.
    let nudt15 = fact(&b, "pgx", "NUDT15")[0];
    assert!(get(nudt15, &["drug_guidance"]).is_none(), "{nudt15:?}");
    assert!(
        arr(nudt15, "limitations").iter().any(|note| matches!(note,
            Value::Str(note) if note.contains("azathioprine is for a combined genotype and also depends on NUDT15's own call, which is incomplete here (positions not read: rs116855232). Confirm with clinical testing."))),
        "{nudt15:?}"
    );
    // The control: the position read, both facts keep the recommendation.
    let b = changed("thiopurine-changed-read", true);
    for gene in ["TPMT", "NUDT15"] {
        let rows = arr(fact(&b, "pgx", gene)[0], "drug_guidance");
        assert_eq!(rows.len(), 1, "{gene}");
        assert_eq!(
            st(&rows[0], &["recommendation"]),
            "Synthetic joint recommendation for TPMT intermediate and NUDT15 intermediate.",
            "{gene}"
        );
    }
}

/// The export of a CYP2C19 sample whose PharmCAT report gives a
/// CPIC amitriptyline recommendation for CYP2C19 and CYP2D6 together, in one
/// annotation. CYP2D6 *1/*1 is an outside call from step 36, which step 27
/// confirmed when it ran. `cyp2d6` is the saved summary's CYP2D6 block and
/// `consensus` the CYP2D6 row of step 36's table as it is now (no table
/// when `None`).
fn amitriptyline_export(name: &str, cyp2d6: &str, consensus: Option<&str>) -> Built {
    let annotation = r#"{"classification":"Strong",
                "drugRecommendation":"Synthetic joint recommendation for CYP2C19 normal and CYP2D6 normal.",
                "phenotypes":{"CYP2C19":"Normal Metabolizer","CYP2D6":"Normal Metabolizer"},
                "genotypes":[{"diplotypes":[
                    {"gene":"CYP2C19","label":"*38/*38"},{"gene":"CYP2D6","label":"*1/*1"}]}]}"#;
    amitriptyline_export_with(name, cyp2d6, consensus, annotation)
}

/// As [`amitriptyline_export`], with the report's one amitriptyline
/// annotation given.
fn amitriptyline_export_with(
    name: &str,
    cyp2d6: &str,
    consensus: Option<&str>,
    annotation: &str,
) -> Built {
    let sections = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}"#,
    );
    let dir = folder_with(name, &sections, cyp2d6);
    if let Some(row) = consensus {
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            format!("Gene\tResult\tOutside_call\tReason\tEvidence\n{row}\n"),
        )
        .unwrap();
    }
    let report = format!(
        r#"{{"genes":{{
            "CYP2C19":{{"sourceDiplotypes":[{{"label":"*38/*38","phenotypes":["Normal Metabolizer"]}}]}},
            "CYP2D6":{{"callSource":"OUTSIDE","sourceDiplotypes":[{{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}}]}}
        }},"drugs":{{"CPIC Guideline Annotation":{{"amitriptyline":{{
            "guidelines":[{{"annotations":[{annotation}]}}]
        }}}}}}}}"#
    );
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

/// An implication names its gene before the colon, in any case. The
/// amitriptyline recommendation here names CYP2C19 and has an implication
/// for CYP2D6, whose outside call step 36 now withholds: it rests on a
/// result nothing stands behind, so the CYP2C19 fact carries no guidance,
/// under `cyp2d6` and `CyP2D6` as under `CYP2D6`. A word of ordinary text
/// before the colon is no gene, and the recommendation stays.
#[test]
fn an_implication_for_a_withheld_gene_in_another_case_brings_no_guidance() {
    let withheld = "CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius";
    let guided = |name: &str, implication: &str| {
        let annotation = format!(
            r#"{{"classification":"Strong",
                "drugRecommendation":"Synthetic recommendation that rests on another gene too.",
                "implications":["{implication}: Synthetic implication."],
                "phenotypes":{{"CYP2C19":"Normal Metabolizer"}},
                "genotypes":[{{"diplotypes":[{{"gene":"CYP2C19","label":"*38/*38"}}]}}]}}"#
        );
        let b = amitriptyline_export_with(name, &cyp2d6_agreed(true), Some(withheld), &annotation);
        let c19 = fact(&b, "pgx", "CYP2C19")[0];
        get(c19, &["drug_guidance"]).is_some()
    };
    assert!(guided("implied-case-words", "Note"));
    let mut released = Vec::new();
    for (n, gene) in ["CYP2D6", "cyp2d6", "CyP2D6", "hla-b"].iter().enumerate() {
        if guided(&format!("implied-case-{n}"), gene) {
            released.push(*gene);
        }
    }
    assert!(
        released.is_empty(),
        "guidance released beside: {released:?}"
    );
}

#[test]
fn a_partial_call_with_several_diplotypes_never_reports_a_candidate_as_observed() {
    let gene = "CYP2C19";
    let phenotype = "Intermediate Metabolizer";
    let mut observations = Vec::new();
    for (first, second) in [("*1/*2", "*1/Unknown"), ("*1/Unknown", "*1/*2")] {
        let candidates = [first, second].map(|label| report_diplotype(gene, label, phenotype));
        // Even a saved row without the count must respect the report's full list.
        for suffix in [" (1 of 2 possible)", ""] {
            let row = format!(
                r#"{{"gene":"{gene}","diplotype":"{first}{suffix}","phenotype":"{phenotype}","status":"non-normal"}}"#
            );
            let (b, _) = run_with(
                &format!("partial-candidates-{}", observations.len()),
                &with_cpic_rows(&full_sections(), &row),
                |dir| report_call(dir, gene, &candidates),
            );
            let f = fact(&b, "pgx", gene)[0];
            assert!(get(f, &["value", "phenotype"]).is_none(), "{f:?}");
            assert_eq!(st(f, &["value", "call_state"]), "no_call");
            assert!(get(f, &["drug_guidance"]).is_none(), "{f:?}");
            assert_eq!(st(f, &["confidence", "level"]), "low");
            assert_eq!(
                st(f, &["confidence", "basis"]),
                og_pgx::report::ONE_ALLELE_UNNAMED
            );
            let coverage = coverage(&b, gene)[0];
            assert_eq!(st(coverage, &["state"]), "partial");
            assert_eq!(st(coverage, &["reason"]), "other");
            observations.push((
                get(f, &["value", "diplotype"]).cloned(),
                st(f, &["summary"]).to_owned(),
            ));
        }
    }
    assert_eq!(
        observations,
        vec![
            (
                None,
                "CYP2C19: PharmCAT could not call one allele.".to_owned()
            );
            4
        ]
    );
}

#[test]
fn a_partial_call_exports_only_the_observed_allele_and_no_phenotype() {
    let why = og_pgx::report::ONE_ALLELE_UNNAMED;
    for (i, (gene, label, observed, keep)) in [
        ("TPMT", "*1/Unknown", "*1", false),
        ("NUDT15", "*1/Unknown", "*1", false),
        ("CYP3A4", "*1/Unknown", "*1", false),
        ("CYP2C19", "*38/Unknown", "*38", false),
        ("TPMT", "Unknown/*1", "*1", false),
        ("NUDT15", "?/*1", "*1", false),
        ("CYP3A4", "*1/?", "*1", false),
        (
            "ABCG2",
            "rs2231142 reference (G)/Unknown",
            "rs2231142 reference (G)",
            false,
        ),
        ("CYP2C19", "*2/Unknown", "*2", true),
        ("CYP2C19", "*1/Unknown", "*1", true),
        (
            "DPYD",
            "c.1905+1G>A (*2A)/Unknown",
            "c.1905+1G>A (*2A)",
            true,
        ),
        ("CYP2C19", "Unknown/*2", "*2", true),
        ("CYP2C19", "?/*2", "*2", true),
        ("CYP2C19", "*2/?", "*2", true),
    ]
    .into_iter()
    .enumerate()
    {
        let (phenotype, status) = if keep {
            ("Intermediate Metabolizer", "non-normal")
        } else {
            ("Normal Metabolizer", "normal")
        };
        let row = format!(
            r#"{{"gene":"{gene}","diplotype":"{label}","phenotype":"{phenotype}","status":"{status}"}}"#
        );
        let dip = report_diplotype(gene, label, phenotype);
        let report = format!(
            r#"{{"genes":{{"{gene}":{{"sourceDiplotypes":[{dip}]}}}},
            "drugs":{{"CPIC Guideline Annotation":{{"azathioprine":{{"guidelines":[{{"annotations":[{{
                "classification":"Strong","drugRecommendation":"Synthetic recommendation.",
                "phenotypes":{{"{gene}":"{phenotype}"}},
                "genotypes":[{{"diplotypes":[{{"gene":"{gene}","label":"{label}"}}]}}]
            }}]}}]}}}}}}}}"#
        );
        let (b, _) = run_with(
            &format!("partial-export-{i}"),
            &with_cpic_rows(&full_sections(), &row),
            |dir| {
                std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), &report).unwrap()
            },
        );
        let facts = fact(&b, "pgx", gene);
        assert_eq!(facts.len(), 1, "{gene} {label}: {:?}", b.warnings);
        let f = facts[0];
        assert!(get(f, &["value", "phenotype"]).is_none(), "{f:?}");
        assert_eq!(
            get(f, &["value", "diplotype"]),
            keep.then(|| Value::Str(label.replace('?', "Unknown")))
                .as_ref(),
            "{f:?}"
        );
        assert_eq!(st(f, &["value", "call_state"]), "no_call");
        assert_eq!(
            st(f, &["summary"]),
            format!("{gene}: {observed} observed; {why}.")
        );
        assert_eq!(st(f, &["confidence", "level"]), "low");
        assert_eq!(st(f, &["confidence", "basis"]), why);
        assert!(
            arr(f, "limitations").iter().any(
                |v| matches!(v, Value::Str(s) if s.contains("drug guidance") && s.contains(why))
            ),
            "{f:?}"
        );
        assert!(get(f, &["drug_guidance"]).is_none(), "{f:?}");
        let row = coverage(&b, gene)[0];
        assert_eq!(st(row, &["state"]), "partial", "{row:?}");
        assert_eq!(st(row, &["reason"]), "other", "{row:?}");
        assert!(st(row, &["note"]).contains(why), "{row:?}");
    }
}

/// PharmCAT could not name one allele of a call (`*1/Unknown`, `*1/?`,
/// `*1/.`), or gives three haplotypes (`*1/*1/*1`). The genotype is then
/// not known. What was observed may stay as a fact with the call state
/// `no_call`, never at high confidence, and no recommendation goes out:
/// none under the gene, and none for the two genes together under the
/// other one. The control is the pair with two named alleles.
#[test]
fn a_call_with_an_allele_pharmcat_could_not_name_is_not_high_and_brings_no_guidance() {
    let normal = ("*1/*1", "Normal");
    let b = thiopurine_export_of("partial-control", true, normal, normal);
    let genes: Vec<String> = pgx_guidance(&b).into_iter().map(|g| g.0).collect();
    assert_eq!(genes, ["NUDT15", "TPMT"]);
    let mut wrong = Vec::new();
    for (n, label) in ["*1/Unknown", "Unknown/*1", "*1/?", "*1/.", "*1/*1/*1"]
        .iter()
        .enumerate()
    {
        for (gene, tpmt, nudt15) in [
            ("TPMT", (*label, "Normal"), normal),
            ("NUDT15", normal, (*label, "Normal")),
        ] {
            let b = thiopurine_export_of(&format!("partial-{n}-{gene}"), true, tpmt, nudt15);
            let guidance = pgx_guidance(&b);
            if !guidance.is_empty() {
                wrong.push(format!("{gene} {label}: guidance {guidance:?}"));
            }
            for f in fact(&b, "pgx", gene) {
                let level = st(f, &["confidence", "level"]);
                let state = st(f, &["value", "call_state"]);
                if level == "high" || state != "no_call" {
                    wrong.push(format!("{gene} {label}: {level}, {state}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The saved CYP2D6 block of a sample whose two read-level callers agree on
/// *1/*1, with step 36's hand-over to PharmCAT `passed` or not.
fn cyp2d6_agreed(passed: bool) -> String {
    format!(
        r#"{{"calls":{{"PharmCAT":"*1/*1","pypgx":"*1/*1","Cyrius":"*1/*1"}},"agree":true,
        "consensus":{{"result":"*1/*1","passed_to_pharmcat":{passed},"reason":"pypgx and Cyrius agree"}}}}"#
    )
}

#[test]
fn a_combined_recommendation_is_left_out_while_the_other_genes_outside_call_is_stale() {
    let passed = "CYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let guidance_note = |b: &Built| {
        let c19 = fact(b, "pgx", "CYP2C19")[0];
        assert!(get(c19, &["drug_guidance"]).is_none(), "{c19:?}");
        arr(c19, "limitations")
            .iter()
            .find_map(|note| match note {
                Value::Str(n) if n.contains("amitriptyline is for a combined genotype") => {
                    Some(n.clone())
                }
                _ => None,
            })
            .unwrap_or_else(|| panic!("no combined-genotype note: {c19:?}"))
    };
    // CYP2D6's own fact rests on the same outside call: it is left out with
    // the reason, never exported at high confidence with the recommendation
    // that is held under CYP2C19.
    let own_fact_left_out = |b: &Built, why: &str| {
        let own = fact(b, "pgx", "CYP2D6");
        assert!(own.is_empty(), "{own:?}");
        let row = coverage(b, "CYP2D6")[0];
        assert_eq!(st(row, &["state"]), "partial", "{row:?}");
        assert!(
            st(row, &["note"]).contains(&format!(
                "CYP2D6 *1/*1 was left out of this file: its outside call {why}"
            )),
            "{row:?}"
        );
    };
    // Step 36 ran again and now withholds CYP2D6; PharmCAT's report and the
    // saved step 27 row still hold the old outside call.
    let b = amitriptyline_export(
        "amitriptyline-withheld-now",
        &cyp2d6_agreed(true),
        Some("CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius"),
    );
    assert!(
        guidance_note(&b)
            .contains("depends on CYP2D6, whose outside call is not the one step 36 now passes on"),
        "{:?}",
        guidance_note(&b)
    );
    own_fact_left_out(&b, "is not the one step 36 now passes on");
    // The saved summary has step 36 withholding CYP2D6, so nothing stands
    // behind the outside call PharmCAT's report holds.
    let b = amitriptyline_export(
        "amitriptyline-withheld-saved",
        &cyp2d6_agreed(false),
        Some(passed),
    );
    assert!(
        guidance_note(&b).contains(
            "depends on CYP2D6, whose outside call is not the agreed, passed-on call the saved summary holds"
        ),
        "{:?}",
        guidance_note(&b)
    );
    own_fact_left_out(
        &b,
        "is not the agreed, passed-on call the saved summary holds",
    );
    // No step 36 table at all: the outside call cannot be checked.
    let b = amitriptyline_export("amitriptyline-no-table", &cyp2d6_agreed(true), None);
    assert!(
        guidance_note(&b).contains(
            "depends on CYP2D6, whose outside call cannot be checked: step 36's consensus table is missing or unreadable"
        ),
        "{:?}",
        guidance_note(&b)
    );
    own_fact_left_out(
        &b,
        "cannot be checked: step 36's consensus table is missing or unreadable",
    );
    // The control: step 36 passes *1/*1 on and the saved summary agrees.
    let b = amitriptyline_export("amitriptyline-verified", &cyp2d6_agreed(true), Some(passed));
    for gene in ["CYP2C19", "CYP2D6"] {
        let own = fact(&b, "pgx", gene)[0];
        let rows = arr(own, "drug_guidance");
        assert_eq!(rows.len(), 1, "{own:?}");
        assert_eq!(
            st(&rows[0], &["recommendation"]),
            "Synthetic joint recommendation for CYP2C19 normal and CYP2D6 normal."
        );
        assert_eq!(st(own, &["confidence", "level"]), "high", "{own:?}");
    }
}

/// Every drug recommendation of an export's PGx facts: the gene whose fact
/// carries it, the drug and the words.
fn pgx_guidance(b: &Built) -> std::collections::BTreeSet<(String, String, String)> {
    facts(b)
        .iter()
        .filter(|f| st(f, &["category"]) == "pgx")
        .flat_map(|f| {
            arr(f, "drug_guidance").iter().map(|g| {
                (
                    st(f, &["gene"]).to_owned(),
                    st(g, &["drug"]).to_owned(),
                    st(g, &["recommendation"]).to_owned(),
                )
            })
        })
        .collect()
}

/// The confidence of each PGx fact, as a rank.
fn pgx_confidence(b: &Built) -> HashMap<String, u8> {
    facts(b)
        .iter()
        .filter(|f| st(f, &["category"]) == "pgx")
        .map(|f| {
            let rank = match st(f, &["confidence", "level"]) {
                "high" => 3,
                "medium" => 2,
                "low" => 1,
                other => panic!("confidence {other:?}: {f:?}"),
            };
            (st(f, &["gene"]).to_owned(), rank)
        })
        .collect()
}

/// The property of a degraded export against the complete one: it gives a
/// subset of the recommendations, none of `joint` (the words of the
/// recommendation made for the degraded gene together with another), and no
/// PGx fact at a higher confidence.
fn assert_degraded_export(what: &str, complete: &Built, degraded: &Built, joint: &str) {
    let (before, after) = (pgx_guidance(complete), pgx_guidance(degraded));
    assert!(
        before
            .iter()
            .filter(|(_, _, rec)| rec.ends_with(joint))
            .count()
            >= 2,
        "{what}: the complete export gives the combined recommendation under both genes: {before:?}"
    );
    assert!(
        after.is_subset(&before),
        "{what}: the degraded export gives a recommendation the complete one does not: {:?}",
        after.difference(&before).collect::<Vec<_>>()
    );
    let still: Vec<_> = after
        .iter()
        .filter(|(_, _, rec)| rec.ends_with(joint))
        .collect();
    assert!(
        still.is_empty(),
        "{what}: the combined recommendation is still given: {still:?}"
    );
    let before = pgx_confidence(complete);
    for (gene, rank) in pgx_confidence(degraded) {
        assert!(
            before.get(&gene).is_some_and(|b| rank <= *b),
            "{what}: {gene} has confidence rank {rank}, {:?} in the complete export",
            before.get(&gene)
        );
    }
}

#[test]
fn a_degraded_export_gives_no_combined_recommendation_and_no_higher_confidence() {
    // TPMT and NUDT15, both intermediate; NUDT15's *3 position read or not.
    let im = |name: &str, read: bool| {
        let (tpmt, nudt15) = (("*1/*3A", "Intermediate"), ("*1/*2", "Intermediate"));
        thiopurine_export_of(name, read, tpmt, nudt15)
    };
    let joint = "Synthetic joint recommendation for TPMT intermediate and NUDT15 intermediate.";
    assert_degraded_export(
        "NUDT15 position not read",
        &im("mono-thiopurine", true),
        &im("mono-thiopurine-unread", false),
        joint,
    );
    // CYP2C19 with CYP2D6 as a step 36 outside call.
    let passed = "CYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius";
    let complete = amitriptyline_export("mono-amitriptyline", &cyp2d6_agreed(true), Some(passed));
    let joint = "Synthetic joint recommendation for CYP2C19 normal and CYP2D6 normal.";
    for (what, saved, table) in [
        (
            "withheld",
            true,
            Some("CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius"),
        ),
        (
            "another-call",
            true,
            Some("CYP2D6\t*1/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius"),
        ),
        (
            "no-row",
            true,
            Some("HLA-A\t*01:01/*02:01\tyes\tT1K (step 08)\tT1K"),
        ),
        ("no-table", true, None),
        ("saved-withheld", false, Some(passed)),
        // Rows of the gene that disagree confirm nothing, in either order.
        (
            "passed-withheld",
            true,
            Some(
                "CYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\nCYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius",
            ),
        ),
        (
            "withheld-passed",
            true,
            Some(
                "CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\tpypgx, Cyrius\nCYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius",
            ),
        ),
        (
            "passed-other",
            true,
            Some(
                "CYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\nCYP2D6\t*1/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius",
            ),
        ),
        (
            "other-passed",
            true,
            Some(
                "CYP2D6\t*1/*4\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius\nCYP2D6\t*1/*1\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius",
            ),
        ),
    ] {
        let degraded = amitriptyline_export(
            &format!("mono-amitriptyline-{what}"),
            &cyp2d6_agreed(saved),
            table,
        );
        assert_degraded_export(&format!("CYP2D6 {what}"), &complete, &degraded, joint);
    }
    // CYP2C9 with HLA-B as a step 36 outside call.
    let now = "HLA-B\t*07:02/*58:01\tyes\tT1K (step 08)\tT1K";
    let before = "HLA-B\t*07:02/*58:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K, OptiType";
    let complete = phenytoin_export("mono-phenytoin", now, now, HLA_PAIR, None);
    let joint = "Synthetic joint recommendation for CYP2C9 normal and HLA-B*15:02 negative.";
    assert_eq!(
        pgx_guidance(&complete)
            .iter()
            .filter(|(_, _, rec)| rec.ends_with(joint))
            .map(|(gene, _, _)| gene.as_str())
            .collect::<Vec<_>>(),
        ["CYP2C9"],
        "HLA genes have no PGx fact of their own (hla_facts)"
    );
    for (what, saved, alleles, comparison) in [
        ("other-run", before, HLA_PAIR, None),
        ("one-allele", now, r#""HLA-B*07:02:01""#, None),
        (
            "another-pair",
            now,
            r#""HLA-B*07:02:01","HLA-B*15:02:01""#,
            None,
        ),
        ("callers-disagree", now, HLA_PAIR, Some("no")),
    ] {
        let degraded = phenytoin_export(
            &format!("mono-phenytoin-{what}"),
            saved,
            now,
            alleles,
            comparison,
        );
        let (was, is) = (pgx_guidance(&complete), pgx_guidance(&degraded));
        assert!(is.is_subset(&was), "HLA-B {what}: {is:?}");
        assert!(
            !is.iter().any(|(_, _, rec)| rec.ends_with(joint)),
            "HLA-B {what}: {is:?}"
        );
        let was = pgx_confidence(&complete);
        for (gene, rank) in pgx_confidence(&degraded) {
            assert!(
                was.get(&gene).is_some_and(|b| rank <= *b),
                "HLA-B {what}: {gene}"
            );
        }
    }
}

const HLA_PAIR: &str = r#""HLA-B*07:02:01","HLA-B*58:01:01""#;

/// The joint CYP2C9 and HLA-B recommendation. The HLA summary read
/// `saved`, while `live` is the current step 36 table.
fn phenytoin_export(
    name: &str,
    saved: &str,
    live: &str,
    alleles: &str,
    comparison: Option<&str>,
) -> Built {
    phenytoin_export_of(name, saved, Some(live), alleles, comparison, &|r| r, &|s| s)
}

/// As [`phenytoin_export`], with no step 36 table when `live` is `None`,
/// and with PharmCAT's report and the summary's sections changed by
/// `change_report` and `change_sections`.
fn phenytoin_export_of(
    name: &str,
    saved: &str,
    live: Option<&str>,
    alleles: &str,
    comparison: Option<&str>,
    change_report: &dyn Fn(String) -> String,
    change_sections: &dyn Fn(String) -> String,
) -> Built {
    let table = |row: &str| format!("Gene\tResult\tOutside_call\tReason\tEvidence\n{row}\n");
    let comparison = comparison.map_or(String::new(), |agree| {
        format!(r#""optitype":{{"genes":[{{"gene":"HLA-B","agree":"{agree}","optitype":"*07:02/*58:01"}}]}},"#)
    });
    let sections = full_sections()
        .replace(HLA_PAIR, alleles)
        .replace(
            r#"{"gene":"CYP2C19","diplotype":"*38/*38""#,
            r#"{"gene":"CYP2C9","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"},{"gene":"CYP2C19","diplotype":"*38/*38""#,
        )
        // The saved row is a copy of the report's call below: its diplotype
        // and its phenotype.
        .replace(
            r#"{"gene":"HLA-B","diplotype":"*57:01/*58:01","phenotype":"HLA-B*58:01 positive""#,
            r#"{"gene":"HLA-B","diplotype":"*07:02/*58:01","phenotype":"HLA-B*15:02 negative""#,
        )
        .replace(
            r#""data":{"loci":["#,
            &format!(
                r#""data":{{"step36_sha256":"{}",{comparison}"loci":["#,
                sha256_hex(table(saved).as_bytes())
            ),
        );
    let dir = folder(name, &change_sections(sections));
    if let Some(live) = live {
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            table(live),
        )
        .unwrap();
    }
    let report = r#"{"genes":{
            "CYP2C9":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]},
            "HLA-B":{"callSource":"OUTSIDE","sourceDiplotypes":[{"label":"*07:02/*58:01","phenotypes":["HLA-B*15:02 negative"]}]}
        },"drugs":{"CPIC Guideline Annotation":{"phenytoin":{
            "guidelines":[{"annotations":[{"classification":"Strong",
                "drugRecommendation":"Synthetic joint recommendation for CYP2C9 normal and HLA-B*15:02 negative.",
                "phenotypes":{"CYP2C9":"Normal Metabolizer","HLA-B":"HLA-B*15:02 negative"},
                "genotypes":[{"diplotypes":[
                    {"gene":"CYP2C9","label":"*1/*1"},{"gene":"HLA-B","label":"*07:02/*58:01"}]}]}]}]
        }}}}"#;
    let report = change_report(report.to_owned());
    json::loads(&report).unwrap_or_else(|e| panic!("{e:?}: {report}"));
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

/// The pair of [`phenytoin_export`], CYP2C9 with HLA-B from step 36, with
/// each gene degraded in each input: CYP2C9 in PharmCAT's report and in its
/// saved row, HLA-B in the report and in step 36's table (its saved side is
/// the HLA summary, in the test above).
#[test]
fn the_phenytoin_pair_is_left_out_when_either_gene_is_degraded_in_either_input() {
    let now = "HLA-B\t*07:02/*58:01\tyes\tT1K (step 08)\tT1K";
    let withheld = "HLA-B\tnot typed\tno\tHLA typing (step 08) did not run\t-";
    let another = "HLA-B\t*07:02/*44:02\tyes\tT1K (step 08)\tT1K";
    let joint = "Synthetic joint recommendation for CYP2C9 normal and HLA-B*15:02 negative.";
    let complete = phenytoin_export("pair-phenytoin", now, now, HLA_PAIR, None);
    assert!(
        pgx_guidance(&complete)
            .iter()
            .any(|(gene, _, rec)| gene == "CYP2C9" && rec == joint),
        "the complete export gives the joint recommendation under CYP2C9"
    );
    let c9 =
        r#""CYP2C9":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]},"#;
    let c9_row = r#"{"gene":"CYP2C9","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let hla = r#""HLA-B":{"callSource":"OUTSIDE","sourceDiplotypes":[{"label":"*07:02/*58:01","phenotypes":["HLA-B*15:02 negative"]}]}"#;
    let tuple = r#"{"gene":"CYP2C9","label":"*1/*1"},{"gene":"HLA-B","label":"*07:02/*58:01"}"#;
    let report = |old: &'static str, new: &'static str| {
        move |r: String| {
            assert_eq!(r.matches(old).count(), 1, "{old}");
            r.replace(old, new)
        }
    };
    type Change = Box<dyn Fn(String) -> String>;
    let same: fn() -> Change = || Box::new(|x| x);
    let cases: Vec<(&str, Change, Change, Option<String>)> = vec![
        // CYP2C9 in PharmCAT's report.
        (
            "c9-dropped",
            Box::new(report(c9, "")),
            same(),
            Some(now.to_owned()),
        ),
        (
            "c9-no-result",
            Box::new(report(
                c9,
                r#""CYP2C9":{"sourceDiplotypes":[{"label":"Unknown/Unknown","phenotypes":[]}]},"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        (
            "c9-unread",
            Box::new(report(
                c9,
                r#""CYP2C9":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}],
                    "variants":[{"position":7,"dbSnpId":"rs1057910","call":null,"alleles":["*3"]}]},"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        (
            "c9-two-results",
            Box::new(report(
                c9,
                r#""CYP2C9":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]},
                    {"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}]},"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        (
            "c9-another-genotype",
            Box::new(report(
                c9,
                r#""CYP2C9":{"sourceDiplotypes":[{"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}]},"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        // The joint annotation's genotype.
        (
            "c9-unknown-genotype",
            Box::new(report(
                tuple,
                r#"{"gene":"CYP2C9","label":"Unknown/Unknown"},{"gene":"HLA-B","label":"*07:02/*58:01"}"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        (
            "hla-unknown-genotype",
            Box::new(report(
                tuple,
                r#"{"gene":"CYP2C9","label":"*1/*1"},{"gene":"HLA-B","label":"Unknown/Unknown"}"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        // CYP2C9's row in the saved summary.
        (
            "c9-row-absent",
            same(),
            Box::new(report(
                c9_row,
                r#"{"gene":"NAT2","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
            )),
            Some(now.to_owned()),
        ),
        (
            "c9-row-not-called",
            same(),
            Box::new(report(
                c9_row,
                r#"{"gene":"CYP2C9","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
            )),
            Some(now.to_owned()),
        ),
        (
            "c9-row-unread-mark",
            same(),
            Box::new(report(
                c9_row,
                r#"{"gene":"CYP2C9","diplotype":"*1/*1","phenotype":"Normal Metabolizer [incomplete: positions not read: rs1057910]","status":"incomplete"}"#,
            )),
            Some(now.to_owned()),
        ),
        (
            "c9-row-another-diplotype",
            same(),
            Box::new(report(
                c9_row,
                r#"{"gene":"CYP2C9","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
            )),
            Some(now.to_owned()),
        ),
        // HLA-B in PharmCAT's report.
        (
            "hla-dropped",
            Box::new(report(
                hla,
                r#""NAT2":{"sourceDiplotypes":[{"label":"*4/*4","phenotypes":["Rapid Metabolizer"]}]}"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        (
            "hla-another-genotype",
            Box::new(report(
                hla,
                r#""HLA-B":{"callSource":"OUTSIDE","sourceDiplotypes":[{"label":"*07:02/*44:02","phenotypes":["HLA-B*15:02 negative"]}]}"#,
            )),
            same(),
            Some(now.to_owned()),
        ),
        // Step 36's table as it is now. The saved HLA summary read the same
        // table in each case, so only what the table says holds the pair.
        (
            "hla-table-withheld",
            same(),
            same(),
            Some(withheld.to_owned()),
        ),
        (
            "hla-table-another",
            same(),
            same(),
            Some(another.to_owned()),
        ),
        (
            "hla-table-no-row",
            same(),
            same(),
            Some("HLA-A\t*01:01/*02:01\tyes\tT1K (step 08)\tT1K".to_owned()),
        ),
        ("hla-table-missing", same(), same(), None),
        (
            "hla-table-passed-withheld",
            same(),
            same(),
            Some(format!("{now}\n{withheld}")),
        ),
        (
            "hla-table-withheld-passed",
            same(),
            same(),
            Some(format!("{withheld}\n{now}")),
        ),
        (
            "hla-table-two-passed",
            same(),
            same(),
            Some(format!("{now}\n{another}")),
        ),
        (
            "hla-table-two-passed-reversed",
            same(),
            same(),
            Some(format!("{another}\n{now}")),
        ),
    ];
    for (what, change_report, change_sections, live) in &cases {
        let degraded = phenytoin_export_of(
            &format!("pair-phenytoin-{what}"),
            live.as_deref().unwrap_or(now),
            live.as_deref(),
            HLA_PAIR,
            None,
            change_report,
            change_sections,
        );
        let (was, is) = (pgx_guidance(&complete), pgx_guidance(&degraded));
        assert!(is.is_subset(&was), "{what}: {is:?}");
        assert!(
            !is.iter().any(|(_, _, rec)| rec.ends_with(joint)),
            "{what}: the joint recommendation is still given: {is:?}"
        );
        let was = pgx_confidence(&complete);
        for (gene, rank) in pgx_confidence(&degraded) {
            assert!(
                was.get(&gene).is_some_and(|b| rank <= *b),
                "{what}: {gene} has a higher confidence"
            );
        }
    }
}

#[test]
fn a_combined_recommendation_is_left_out_while_the_saved_hla_summary_read_another_step36_run() {
    let now = "HLA-B\t*07:02/*58:01\tyes\tT1K (step 08)\tT1K";
    let before = "HLA-B\t*07:02/*58:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K, OptiType";
    // Step 36 passes the same pair on, but from another run than the one
    // the saved HLA summary read: the primary HLA fact would be left out,
    // so the co-gene must not stand behind CYP2C9's recommendation either.
    let b = phenytoin_export("phenytoin-other-run", before, now, HLA_PAIR, None);
    let c9 = fact(&b, "pgx", "CYP2C9")[0];
    assert!(get(c9, &["drug_guidance"]).is_none(), "{c9:?}");
    assert!(
        arr(c9, "limitations").iter().any(|note| matches!(note,
            Value::Str(n) if n.contains("phenytoin is for a combined genotype and also depends on HLA-B, whose outside call comes from a step 36 run other than the one the saved HLA summary read"))),
        "{c9:?}"
    );
    // The control: the saved summary read the table step 36 holds now.
    let b = phenytoin_export("phenytoin-same-run", now, now, HLA_PAIR, None);
    let c9 = fact(&b, "pgx", "CYP2C9")[0];
    let rows = arr(c9, "drug_guidance");
    assert_eq!(rows.len(), 1, "{c9:?}");
    assert_eq!(
        st(&rows[0], &["recommendation"]),
        "Synthetic joint recommendation for CYP2C9 normal and HLA-B*15:02 negative."
    );
}

#[test]
fn combined_guidance_needs_a_complete_matching_hla_diplotype() {
    let now = "HLA-B\t*07:02/*58:01\tyes\tT1K (step 08)\tT1K";
    for (case, alleles, reason) in [
        (
            "hla-single-cogene",
            r#""HLA-B*07:02:01""#,
            "T1K did not resolve two alleles",
        ),
        ("empty", "", "T1K did not resolve two alleles"),
        (
            "mismatch",
            r#""HLA-B*07:02:01","HLA-B*15:02:01""#,
            "step 36 disagrees with the saved T1K alleles",
        ),
    ] {
        let b = phenytoin_export(case, now, now, alleles, None);
        let c9 = fact(&b, "pgx", "CYP2C9")[0];
        assert!(get(c9, &["drug_guidance"]).is_none());
        assert!(arr(c9, "limitations").iter().any(|note| matches!(note,
            Value::Str(n) if n.contains("phenytoin is for a combined genotype and also depends on HLA-B") && n.contains(reason))));
    }
    let b = phenytoin_export("disagreement", now, now, HLA_PAIR, Some("no"));
    let c9 = fact(&b, "pgx", "CYP2C9")[0];
    assert!(get(c9, &["drug_guidance"]).is_none());
    assert!(arr(c9, "limitations").iter().any(|note| matches!(note,
        Value::Str(n) if n.contains("T1K and OptiType disagree"))));
    let b = phenytoin_export("pair", now, now, HLA_PAIR, None);
    assert_eq!(arr(fact(&b, "pgx", "CYP2C9")[0], "drug_guidance").len(), 1);
}

#[test]
fn non_applicable_unverified_outside_cogene_does_not_hold_guidance() {
    // An annotation under CYP2C9 that lists an undetermined HLA-B outside call
    // with no applicable implication ("HLA-B: n/a") is NOT held even when
    // step 36 withholds HLA-B. When HLA-B has an applicable implication, the
    // unverified outside call DOES hold CYP2C9's guidance.
    let run_case = |name: &str, hla_b_impl: &str| {
        let sections = full_sections().replace(
            r#"{"gene":"CYP3A4","#,
            r#"{"gene":"CYP2C9","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"},{"gene":"CYP3A4","#,
        );
        let dir = folder(name, &sections);
        let report = format!(
            r#"{{"pharmcatVersion":"3.4.0","genes":{{
                "CYP2C9":{{"callSource":"MATCHER","sourceDiplotypes":[{{
                    "allele1":{{"name":"*1"}},"allele2":{{"name":"*3"}},
                    "label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}]}},
                "HLA-B":{{"callSource":"OUTSIDE","sourceDiplotypes":[{{
                    "allele1":{{"name":"*07:02"}},"allele2":{{"name":"*58:01"}},
                    "label":"*07:02/*58:01","phenotypes":["HLA-B*58:01 positive"]}}]}}
            }},"drugs":{{"CPIC Guideline Annotation":{{"phenytoin":{{"name":"phenytoin",
                "guidelines":[{{"annotations":[{{"classification":"Strong",
                    "drugRecommendation":"Reduce phenytoin maintenance dose.",
                    "implications":["CYP2C9: Decreased function","{hla_b_impl}"],
                    "phenotypes":{{"CYP2C9":"Intermediate Metabolizer"}},
                    "genotypes":[{{"diplotypes":[
                        {{"gene":"CYP2C9","label":"*1/*3"}},
                        {{"gene":"HLA-B","label":"Unknown/Unknown"}}]}}]}}]}}]}}}}}}}}"#
        );
        std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), &report).unwrap();
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            "Gene	Result	Outside_call	Reason	Evidence
HLA-B	indeterminate	no	withheld	T1K
",
        )
        .unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };

    let non_app = run_case("non-app-outside", "HLA-B: n/a");
    let f = fact(&non_app, "pgx", "CYP2C9")[0];
    assert!(
        arr(f, "drug_guidance")
            .iter()
            .any(|g| st(g, &["drug"]) == "phenytoin"),
        "non-applicable unverified HLA-B should not hold phenytoin: {f:?}"
    );

    let app = run_case("app-outside", "HLA-B: Increased risk");
    let f = fact(&app, "pgx", "CYP2C9")[0];
    assert!(
        get(f, &["drug_guidance"]).is_none(),
        "applicable unverified HLA-B must hold phenytoin: {f:?}"
    );
    assert!(
        arr(f, "limitations").iter().any(|l| matches!(
            l,
            Value::Str(s) if s.contains("HLA-B") && s.contains("outside call")
        )),
        "expected limitation naming HLA-B outside call: {f:?}"
    );
}

#[test]
fn an_exome_clinvar_screen_keeps_its_capture_limit_in_coverage_and_facts() {
    // An exome: mean depth 31.5x, callability ran and read BRCA1, and the
    // calls reach every autosome. The screen still read only the capture
    // targets, so no gene is "assessed" in full and its findings say so.
    let mark = "partial: exome, limited to the capture targets";
    let plain = full_sections();
    let at = r#""clinvar":{"state":"ok","#;
    assert_eq!(plain.matches(at).count(), 1);
    let exome = plain.replace(
        at,
        &format!(r#""clinvar":{{"state":"ok","partial":"{mark}","#),
    );
    let (b, _) = run("exome-clinvar-scope", &exome);
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("partial", "assay_cannot_detect"),
        "{brca1:?}"
    );
    assert!(st(brca1, &["note"]).contains(mark), "{brca1:?}");
    // RYR1 is on the CPIC list too: its missing PGx call stays in the note.
    let ryr1 = st(coverage(&b, "RYR1")[0], &["note"]);
    assert!(
        ryr1.contains(mark) && ryr1.contains("PharmCAT does not call this gene"),
        "{ryr1}"
    );
    let brca2 = fact(&b, "acmg_sf", "BRCA2")[0];
    assert!(
        arr(brca2, "limitations")
            .iter()
            .any(|n| matches!(n, Value::Str(n) if n.contains(mark))),
        "{brca2:?}"
    );
    // The control: the same run as a whole genome.
    let (b, _) = run("genome-clinvar-scope", &plain);
    assert_eq!(st(coverage(&b, "BRCA1")[0], &["state"]), "assessed");
    let brca2 = fact(&b, "acmg_sf", "BRCA2")[0];
    assert!(!format!("{brca2:?}").contains(mark), "{brca2:?}");
}

/// PharmCAT called CYP2C19 *38/*38 and pypgx (step 32) *1/*2 with a
/// duplication: the export's CYP2C19 fact and every drug guidance it carries
/// say the call is not confirmed, at medium confidence.
#[test]
fn a_gene_the_two_pgx_callers_disagree_on_is_exported_as_not_confirmed() {
    let (plain, _) = run("pgx-agree", &full_sections());
    let c19 = fact(&plain, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["confidence", "level"]), "high", "{c19:?}");
    let conflict = full_sections().replacen(
        r#""depth_check":{"status":"ok"}"#,
        r#""depth_check":{"status":"ok"},
            "comparison":{"conflicts":1,"one_tool_only":0,"concordant":0,
                "conflict_genes":[{"gene":"CYP2C19","pharmcat":"*38/*38","pypgx":"*1/*2"}]},
            "cnv_call":{"CYP2C19":"WholeDup1"}"#,
        1,
    );
    assert_ne!(conflict, full_sections(), "the pypgx section changed");
    let (b, _) = run("pgx-disagree", &conflict);
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*38/*38");
    assert_eq!(st(c19, &["confidence", "level"]), "medium", "{c19:?}");
    let said = "pypgx (step 32) called CYP2C19 *1/*2 (copy-number call WholeDup1)";
    assert!(st(c19, &["confidence", "basis"]).contains(said), "{c19:?}");
    let limits = arr(c19, "limitations");
    assert!(
        limits.first().is_some_and(
            |l| matches!(l, Value::Str(t) if t.contains(said) && t.contains("not confirmed"))
        ),
        "{limits:?}"
    );
    let guidance = arr(c19, "drug_guidance");
    assert!(!guidance.is_empty(), "{c19:?}");
    for g in guidance {
        assert!(
            st(g, &["recommendation"]).starts_with(&format!("Not confirmed: {said}")),
            "{g:?}"
        );
    }
    // Both phenotypes normal, no copy-number change: the basis names the
    // other diplotype, and the guidance reads as it does without a conflict.
    let calm = conflict
        .replacen(
            r#""pypgx":"*1/*2"}"#,
            r#""pypgx":"*1/*2","both_normal":true}"#,
            1,
        )
        .replacen("WholeDup1", "Normal", 1);
    let (n, _) = run("pgx-both-normal", &calm);
    let c19n = fact(&n, "pgx", "CYP2C19")[0];
    let basis = st(c19n, &["confidence", "basis"]);
    assert!(
        basis.contains(
            "pypgx (step 32) called CYP2C19 *1/*2, a different diplotype; both phenotypes are normal"
        ),
        "{basis}"
    );
    let shown = format!("{c19n:?}");
    let guidance_and_conf = format!(
        "{:?} {:?}",
        get(c19n, &["drug_guidance"]),
        get(c19n, &["confidence"])
    );
    assert!(
        !shown.contains("ot confirmed") && !guidance_and_conf.contains("clinical test"),
        "{shown}"
    );
    let agreed = fact(&plain, "pgx", "CYP2C19")[0];
    for (now, before) in arr(c19n, "drug_guidance")
        .iter()
        .zip(arr(agreed, "drug_guidance"))
    {
        assert_eq!(
            st(now, &["recommendation"]),
            st(before, &["recommendation"])
        );
    }
    // Another gene keeps its confidence.
    assert_eq!(
        st(fact(&b, "pgx", "CYP3A4")[0], &["confidence", "level"]),
        st(fact(&plain, "pgx", "CYP3A4")[0], &["confidence", "level"])
    );
}

/// CPIC's thiopurine recommendations rest on TPMT and NUDT15 together. When
/// PharmCAT and pypgx disagree on one of them, the joint row under the other
/// is marked too: it stays, and the other gene's own call is not in doubt.
#[test]
fn a_joint_recommendation_is_not_confirmed_when_the_callers_disagree_on_the_other_gene() {
    let normal = ("*1/*1", "Normal");
    let text = "Synthetic joint recommendation for TPMT normal and NUDT15 normal.";
    let export = |name: &str, conflicts: &str| {
        thiopurine_export(name, true);
        let dir = std::env::temp_dir().join(format!("og-facts-{}-{name}", std::process::id()));
        let summary = std::fs::read_to_string(dir.join("summary.json")).unwrap();
        let ok = r#""depth_check":{"status":"ok"}"#;
        assert_eq!(summary.matches(ok).count(), 1);
        let comparison = format!(
            r#"{ok},"comparison":{{"conflicts":1,"one_tool_only":0,"concordant":0,"conflict_genes":[{conflicts}]}}"#
        );
        std::fs::write(dir.join("summary.json"), summary.replace(ok, &comparison)).unwrap();
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let conflict = |gene: &str| {
        format!(
            r#"{{"gene":"{gene}","pharmcat":"{}","pypgx":"*1/*3"}}"#,
            normal.0
        )
    };
    let mark = |gene: &str| {
        format!(
            "Not confirmed: pypgx (step 32) called {gene} *1/*3, not PharmCAT's diplotype; confirm {gene} with a clinical test first. "
        )
    };
    let shown = |b: &Built, gene: &str| {
        let f = fact(b, "pgx", gene)[0];
        assert!(get(f, &["drug_guidance"]).is_some(), "{gene}: {f:?}");
        let rows = arr(f, "drug_guidance");
        assert_eq!(rows.len(), 1, "{gene}: {f:?}");
        st(&rows[0], &["recommendation"]).to_owned()
    };
    for (name, gene, other) in [
        ("thiopurine-nudt15-differs", "NUDT15", "TPMT"),
        ("thiopurine-tpmt-differs", "TPMT", "NUDT15"),
    ] {
        let b = export(name, &conflict(gene));
        let marked = format!("{}{text}", mark(gene));
        assert_eq!(shown(&b, gene), marked, "{name}");
        assert_eq!(shown(&b, other), marked, "{name}");
        let f = fact(&b, "pgx", other)[0];
        assert_eq!(st(f, &["confidence", "level"]), "high", "{name}: {f:?}");
        assert!(get(f, &["limitations"]).is_none(), "{name}: {f:?}");
    }
    // Both genes differ: each fact names its own gene first.
    let both = format!("{},{}", conflict("NUDT15"), conflict("TPMT"));
    let b = export("thiopurine-both-differ", &both);
    for (gene, other) in [("TPMT", "NUDT15"), ("NUDT15", "TPMT")] {
        assert_eq!(
            shown(&b, gene),
            format!("{}{}{text}", mark(gene), mark(other))
        );
    }
    // Controls: two normal phenotypes, or a gene the row does not rest on.
    let calm = conflict("NUDT15").replace('}', r#","both_normal":true}"#);
    for (name, conflicts) in [
        ("thiopurine-both-normal", calm),
        ("thiopurine-other-gene", conflict("CYP2C19")),
    ] {
        assert_eq!(shown(&export(name, &conflicts), "TPMT"), text, "{name}");
    }
}

/// `sections` with `file` of an earlier run beside the main file of `name`.
fn with_older(sections: &str, name: &str, file: &str) -> String {
    let start = format!(r#""{name}":{{"state":"ok","#);
    assert_eq!(sections.matches(&start).count(), 1, "{name}");
    sections.replace(
        &start,
        &format!(
            r#"{start}"note":"{}","older_files":[{{"file":"{file}"}}],"#,
            older_note(file)
        ),
    )
}

fn older_note(file: &str) -> String {
    format!("In part from an earlier run: {file} (2023-11-14 21:13 UTC), step 1 was failed")
}

/// The facts whose limitations name `file`.
fn limited<'a>(b: &'a Built, file: &str) -> Vec<&'a Value> {
    let note = Value::Str(older_note(file) + ".");
    facts(b)
        .iter()
        .filter(|f| arr(f, "limitations").contains(&note))
        .collect()
}

/// A new ClinVar hit beside the cDNA read check of an earlier run: the hit is
/// in the facts and names the file. An old `clear` is no check of this hit; an
/// old flag keeps its warning.
#[test]
fn a_new_clinvar_hit_beside_an_old_read_check_is_kept_and_limited() {
    let file = format!("clinvar/{SAMPLE}_clinvar_cdna_check.tsv");
    let clean = hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None);
    for (check, status, level) in [
        ("clear", "not_checked", "high"),
        ("flagged", "flagged", "low"),
    ] {
        let h = clean.replacen(
            "\"clinvar_condition\"",
            &format!(r#""cdna":{{"check":"{check}","note":""}},"clinvar_condition""#),
            1,
        );
        let now = full_sections().replacen(&clean, &h, 1);
        let (b, _) = run(&format!("older-now-{check}"), &now);
        assert!(limited(&b, &file).is_empty(), "every file is new: no mark");
        let n = facts(&b).len();
        let (b, _) = run(
            &format!("older-cdna-{check}"),
            &with_older(&now, "clinvar", &file),
        );
        assert_eq!(facts(&b).len(), n, "no fact is lost");
        let hits: Vec<&Value> = facts(&b)
            .iter()
            .filter(|f| st(f, &["origin", "step"]) == "06")
            .collect();
        assert_eq!(limited(&b, &file), hits, "each ClinVar fact, and no other");
        let f = hits
            .iter()
            .find(|f| get(&arr(f, "variants")[0], &["pos"]) == Some(&Value::Int(117_300_000)))
            .unwrap();
        assert_eq!(st(f, &["read_check", "status"]), status);
        assert_eq!(st(f, &["confidence", "level"]), level);
        if check == "clear" {
            assert_eq!(
                st(f, &["read_check", "reason"]),
                "the read check is from an earlier run"
            );
        }
    }
}

/// The VariationIDs come from the hits table alone.
#[test]
fn no_variation_id_comes_from_an_old_hits_table() {
    let file = format!("clinvar/{SAMPLE}_clinvar_hits.tsv");
    let ids = |b: &Built| {
        facts(b)
            .iter()
            .flat_map(|f| arr(f, "variants"))
            .filter(|v| get(v, &["clinvar_variation_id"]).is_some())
            .count()
    };
    let (now, _) = run("hits-now", &full_sections());
    assert!(ids(&now) > 0, "control");
    let (old, _) = run("hits-old", &with_older(&full_sections(), "clinvar", &file));
    assert_eq!(ids(&old), 0);
    assert_eq!(facts(&old).len(), facts(&now).len(), "no fact is lost");
}

/// The carrier list and the ACMG card read more files than the hits.
#[test]
fn a_fact_names_the_old_file_behind_its_carrier_or_acmg_row() {
    let file = format!("annotsv/{SAMPLE}_sv_class4_5_checked.tsv");
    let (b, _) = run(
        "older-clinical",
        &with_older(&full_sections(), "clinical", &file),
    );
    let got = limited(&b, &file);
    assert_eq!(got.len(), 1);
    assert_eq!(st(got[0], &["category"]), "acmg_sf");
    let sections = full_sections() + r#","carrier":{"state":"ok","data":{}}"#;
    let (b, _) = run("older-carrier", &with_older(&sections, "carrier", &file));
    assert!(!limited(&b, &file).is_empty());
    assert!(
        limited(&b, &file)
            .iter()
            .all(|f| st(f, &["category"]) != "acmg_sf")
    );
}

/// A number that comes from the old file alone is never exported as current,
/// and the coverage rows that rested on it say why.
#[test]
fn a_value_of_an_old_file_alone_is_not_exported() {
    let wes = full_sections().replace(
        r#""data":{"mean_depth":31.5}"#,
        r#""data":{"mean_depth":31.5,"on_target":true}"#,
    );
    let mlh1 = |b: &Built| {
        let row = coverage(b, "MLH1")[0];
        (
            st(row, &["state"]).to_owned(),
            st(row, &["note"]).to_owned(),
        )
    };
    let (b, _) = run("older-depth-now", &wes);
    assert_eq!(
        get(&b.doc, &["assay", "mean_depth"]),
        Some(&Value::Float(31.5))
    );
    // Read well, but an exome sees few structural variants.
    let (state, note) = mlh1(&b);
    assert_eq!(state, "partial");
    assert!(
        note.contains("breakpoints of a structural variant"),
        "{note}"
    );
    assert!(!note.contains("earlier run"), "{note}");
    let file = format!("coverage/{SAMPLE}.regions.bed.gz");
    let (b, _) = run("older-depth", &with_older(&wes, "coverage", &file));
    assert_eq!(get(&b.doc, &["assay", "mean_depth"]), None);
    assert_eq!(st(&b.doc, &["assay", "type"]), "wes");
    let (state, note) = mlh1(&b);
    assert_eq!(state, "not_assessed");
    assert!(
        note.contains("mean depth (step 16b) rests on a file from an earlier run"),
        "{note}"
    );

    // An exome's genes are judged on the exon table.
    let exons = wes.replace(
        r#""callability":{"state":"ok","data":{"#,
        r#""callability":{"state":"ok","data":{"on_exons":true,"#,
    );
    assert_ne!(exons, wes);
    let file = format!("callability/{SAMPLE}_callability_exons.bed.gz");
    let (b, _) = run("older-exons", &with_older(&exons, "callability", &file));
    let (state, note) = mlh1(&b);
    assert_eq!(state, "not_assessed");
    assert!(
        note.contains("the exon table of gene callability (step 16b) is from an earlier run"),
        "{note}"
    );

    // The two LPA genotypes are step 42's; the count is step 46's own.
    let file = format!("traits/{SAMPLE}_traits.tsv");
    let (b, _) = run("older-lpa", &with_older(&full_sections(), "lpa", &file));
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(arr(lpa, "variants").is_empty());
    assert_eq!(get(lpa, &["value", "risk_alleles"]), None);
    assert_eq!(
        get(lpa, &["value", "kiv2_copies"]),
        Some(&Value::Float(37.0))
    );
    assert_eq!(limited(&b, &file), [lpa]);
}

/// An old file raises no confidence: the reference-group check behind a
/// percentile, and OptiType's agreement with T1K.
#[test]
fn an_old_file_raises_no_confidence() {
    let file = format!("ancestry/{SAMPLE}_ancestry.tsv");
    let (b, _) = run("older-prs", &with_older(&full_sections(), "prs", &file));
    let got = limited(&b, &file);
    assert_eq!(got.len(), 2);
    for f in got {
        assert_eq!(st(f, &["confidence", "level"]), "low");
        assert!(st(f, &["confidence", "basis"]).contains("is from an earlier run"));
    }
    let file = format!("hla_optitype/{SAMPLE}_hla_concordance.tsv");
    let step36 = "Gene\tResult\tOutside_call\tReason\nHLA-B\t*07:02/*08:01\tyes\tT1K and OptiType (step 08), which agree at two fields\n";
    for (name, agree, old, want) in [
        ("older-hla-now", "yes", false, Some(true)),
        ("older-hla", "yes", true, Some(false)),
        ("older-hla-no", "no", true, None),
    ] {
        let mut sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":["HLA-B*07:02:01","HLA-B*08:01:01"],"low_confidence":false}}],
                "derived":{{"alleles":[{{"allele":"B*57:01","kind":"drug","state":"absent"}}]}},
                "optitype":{{"genes":[{{"gene":"HLA-B","agree":"{agree}","optitype":"*07:02/*08:01"}}]}},
                "step36_sha256":"{}"}}}}"#,
            sha256_hex(step36.as_bytes())
        );
        if old {
            sections = with_older(&sections, "hla", &file);
        }
        let dir = folder(name, &sections);
        std::fs::create_dir_all(dir.join("pgx_consensus")).unwrap();
        std::fs::write(
            dir.join(format!("pgx_consensus/{SAMPLE}_pgx_consensus.tsv")),
            step36,
        )
        .unwrap();
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let hla = fact(&b, "hla", "HLA-B");
        let optitype = hla.first().map(|f| {
            arr(get(f, &["evidence"]).unwrap(), "tools").contains(&Value::Str("OptiType".into()))
        });
        assert_eq!(optitype, want, "{name}");
        assert_eq!(
            limited(&b, &file).len(),
            usize::from(old && want.is_some()),
            "{name}"
        );
    }
}

/// The sections with a pypgx call of CYP2C19 that is not PharmCAT's.
fn with_disagreement() -> String {
    let sections = full_sections();
    let got = sections.replacen(
        r#""depth_check":{"status":"ok"}"#,
        r#""depth_check":{"status":"ok"},"comparison":{"conflicts":1,"one_tool_only":0,"concordant":0,
            "conflict_genes":[{"gene":"CYP2C19","pharmcat":"*38/*38","pypgx":"*1/*2"}]}"#,
        1,
    );
    assert_ne!(got, sections);
    got
}

/// pypgx's call comes from an earlier run, PharmCAT's from this one: the
/// disagreement is a warning, so it stays, and the fact names the old file.
#[test]
fn a_disagreement_with_an_old_pypgx_call_still_lowers_the_fact() {
    let file = format!("pypgx/{SAMPLE}_pypgx_summary.tsv");
    let now = with_disagreement();
    let old = with_older(&now, "cpic", &file).replacen(
        r#""pypgx":{"state":"ok""#,
        r#""pypgx":{"state":"stale""#,
        1,
    );
    let said = "pypgx (step 32) called CYP2C19 *1/*2";
    for (name, sections, limits) in [("disagree-now", &now, 0), ("disagree-old", &old, 1)] {
        let (b, _) = run(name, sections);
        let c19 = fact(&b, "pgx", "CYP2C19")[0];
        assert_eq!(st(c19, &["confidence", "level"]), "medium", "{name}");
        assert!(st(c19, &["confidence", "basis"]).contains(said), "{name}");
        for g in arr(c19, "drug_guidance") {
            assert!(
                st(g, &["recommendation"]).starts_with("Not confirmed: "),
                "{name}"
            );
        }
        let named = limited(&b, &file).iter().filter(|f| **f == c19).count();
        assert_eq!(named, limits, "{name}");
    }
}

/// Step 32 alone ran again after step 27: the comparison is gone, step 27's
/// warning is not. The fact and its guidance stay not confirmed, and no pypgx
/// diplotype of the earlier call is exported.
#[test]
fn a_disagreement_of_an_earlier_comparison_still_lowers_the_fact() {
    let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *38/*38 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer).";
    let sections = full_sections().replacen(
        r#""data":{"undocumented_checked":true,"genes":["#,
        &format!(r#""data":{{"undocumented_checked":true,"warnings":["{warning}"],"genes":["#),
        1,
    );
    assert!(sections.contains(warning));
    let (b, _) = run("disagree-earlier", &sections);
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*38/*38");
    assert_eq!(st(c19, &["confidence", "level"]), "medium", "{c19:?}");
    let said = "step 27 compared an earlier pypgx (step 32) call of CYP2C19";
    assert!(st(c19, &["confidence", "basis"]).contains(said), "{c19:?}");
    let first = arr(c19, "limitations").first();
    assert!(
        matches!(first, Some(Value::Str(t)) if t.contains(said) && t.contains("not confirmed") && t.contains("Run step 27 again")),
        "{first:?}"
    );
    let guidance = arr(c19, "drug_guidance");
    assert!(!guidance.is_empty(), "{c19:?}");
    for g in guidance {
        assert!(
            st(g, &["recommendation"]).starts_with(&format!("Not confirmed: {said}")),
            "{g:?}"
        );
    }
    assert!(!format!("{c19:?}").contains("*1/*2"), "{c19:?}");
}

const OLD_REPORT: &str = "the PharmCAT report (step 07) is from an earlier run";

/// An old PharmCAT report and a pypgx call that disagrees with it: neither
/// the call, nor the comparison, nor a word of the disagreement is exported.
#[test]
fn an_old_pharmcat_report_exports_no_disagreement_with_pypgx() {
    let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *38/*38 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer). PharmCAT's guidance for clopidogrel is not confirmed by pypgx";
    let now = with_disagreement().replacen(
        r#""data":{"undocumented_checked":true,"genes":["#,
        &format!(r#""data":{{"undocumented_checked":true,"warnings":["{warning}"],"genes":["#),
        1,
    );
    assert!(now.contains(warning));
    let old = now.replacen(
        r#""pharmcat":{"state":"ok""#,
        r#""pharmcat":{"state":"stale""#,
        1,
    );
    assert_ne!(old, now);
    let words = ["disagree", "not confirmed", "Not confirmed", "*38/*38"];
    let shown = |b: &Built| format!("{:?} {:?}", b.doc, b.warnings);
    let (b, _) = run("disagree-report-now", &now);
    for w in words {
        assert!(shown(&b).contains(w), "control: {w}");
    }
    let (o, _) = run("disagree-report-old", &old);
    for w in words {
        assert!(!shown(&o).contains(w), "{w}");
    }
    assert!(fact(&o, "pgx", "CYP2C19").is_empty());
    let note = st(coverage(&o, "CYP2C19")[0], &["note"]);
    assert!(note.contains(OLD_REPORT), "{note}");
}

/// Nothing of PharmCAT's old report is exported, although step 27's table is
/// new. The HLA facts are step 08's and stay.
#[test]
fn an_old_pharmcat_report_exports_no_call_and_no_guidance() {
    let now = full_sections();
    let (b, _) = run("pharmcat-now", &now);
    let old = now.replacen(
        r#""pharmcat":{"state":"ok""#,
        r#""pharmcat":{"state":"stale""#,
        1,
    );
    assert_ne!(old, now);
    let (o, _) = run("pharmcat-old", &old);
    let of = |b: &Built, category: &str| -> Vec<Value> {
        facts(b)
            .iter()
            .filter(|f| st(f, &["category"]) == category)
            .cloned()
            .collect()
    };
    assert!(!of(&b, "pgx").is_empty(), "control");
    assert!(of(&o, "pgx").is_empty());
    assert!(!of(&b, "hla").is_empty(), "control");
    assert_eq!(of(&o, "hla"), of(&b, "hla"));
    for f in facts(&o) {
        assert!(get(f, &["drug_guidance"]).is_none(), "{f:?}");
    }
    let versions = |b: &Built| {
        ["pharmcat", "pharmcat_data", "cpic"]
            .map(|k| get(&b.doc, &["provenance", "db_versions", k]).is_some())
    };
    assert_eq!(versions(&b), [true; 3]);
    assert_eq!(versions(&o), [false; 3]);
    // Each gene with a call says why it is not here. CYP2D6 has a probable
    // call of step 32: the reason is the old report, not a missing call.
    for f in of(&b, "pgx") {
        let gene = st(&f, &["gene"]);
        let rows = coverage(&o, gene);
        assert_eq!(rows.len(), 1, "{gene}");
        assert_ne!(st(rows[0], &["state"]), "assessed", "{gene}");
        let note = st(rows[0], &["note"]);
        assert_eq!(note.matches(OLD_REPORT).count(), 1, "{gene}: {note}");
    }
    assert_eq!(
        of(&b, "pgx")
            .iter()
            .filter(|f| st(f, &["gene"]) == "CYP2D6")
            .count(),
        1
    );
    assert!(o.warnings.iter().any(|w| w.starts_with(OLD_REPORT)));
}

/// From the files of the steps to the export: step 27 made again on a report
/// of an earlier run. A report of the same age that step 07 took from the
/// cache is current, and everything in it is exported.
#[test]
fn a_cached_pharmcat_report_is_exported_and_an_old_one_is_not() {
    let export = |name: &str, step07: &str| {
        let dir = folder(name, "");
        for d in ["cpic", "logs", "pypgx"] {
            std::fs::create_dir_all(dir.join(d)).unwrap();
        }
        std::fs::write(
            dir.join("logs/run_status.tsv"),
            format!(
                "meta\tstarted_epoch\t1577836800\nmeta\tdeclared_sex\tfemale\nstep\t07\t{step07}\n"
            ),
        )
        .unwrap();
        let phen =
            "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*38/*38\tNormal Metabolizer\tnormal\n";
        let rec = "Synthetic CPIC recommendations.\n";
        let report_bytes =
            std::fs::read(dir.join(format!("pharmcat/{SAMPLE}.report.json"))).unwrap();
        let proof = og_summary::pgx_holds::format_cpic_proof(
            &report_bytes,
            phen.as_bytes(),
            rec.as_bytes(),
            None,
            false,
        );
        std::fs::write(dir.join(format!("cpic/{SAMPLE}_phenotypes.tsv")), phen).unwrap();
        std::fs::write(
            dir.join(format!("cpic/{SAMPLE}_cpic_recommendations.txt")),
            rec,
        )
        .unwrap();
        std::fs::write(dir.join(format!("cpic/{SAMPLE}_cpic.proof")), proof).unwrap();
        std::fs::write(
            dir.join(format!("pypgx/{SAMPLE}_pypgx_summary.tsv")),
            "Gene\tDiplotype\tPhenotype\tStatus\nCYP2D6\t*1/*4\tIntermediate Metabolizer\tcalled\n",
        )
        .unwrap();
        std::fs::File::options()
            .write(true)
            .open(dir.join(format!("pharmcat/{SAMPLE}.report.json")))
            .unwrap()
            .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_559_347_200))
            .unwrap();
        let summary = og_summary::collect::post::collect(&og_summary::collect::Input {
            sample: SAMPLE.into(),
            sample_dir: dir.display().to_string(),
            declared_sex: None,
            assets: repo().join("assets").display().to_string(),
            group: og_summary::collect::Group::All,
            tables: String::new(),
        })
        .unwrap();
        let text = pycompat::json::dumps(&summary, &pycompat::json::Dump::default()).unwrap();
        std::fs::write(dir.join("summary.json"), text).unwrap();
        (
            summary,
            build(SAMPLE, &dir, &panels(), &mut genome()).unwrap(),
        )
    };
    let older = |v: &Value| !arr(get(v, &["sections", "cpic"]).unwrap(), "older_files").is_empty();
    let (summary, b) = export("pharmcat-cached", "ok");
    assert!(!older(&summary));
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*38/*38");
    assert!(!arr(c19, "drug_guidance").is_empty());
    assert!(!format!("{c19:?}").contains("earlier run"), "{c19:?}");
    assert!(get(&b.doc, &["provenance", "db_versions", "pharmcat_data"]).is_some());
    let (summary, b) = export("pharmcat-failed", "failed (exit 1)");
    assert!(older(&summary));
    assert!(facts(&b).iter().all(|f| st(f, &["category"]) != "pgx"));
    assert!(st(coverage(&b, "CYP2C19")[0], &["note"]).starts_with(OLD_REPORT));
    // The CYP2D6 call of step 32 stays in the summary, which the reports show.
    assert_eq!(st(&summary, &["cyp2d6", "calls", "pypgx"]), "*1/*4");
}

// ---- structural_facts: structural variants and copy numbers (#2300) ----

const SV_HEAD: &str = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\tAnnotSV_class\tReview_status\tSource_filter\tDisrupted_genes\tIntragenic_genes\tClinical_common\tClinical_common_exact\tOG_Projected_deletion\tFORMAT\tS1\tAnnotation_mode\n";

/// One row of step 05's checked table.
#[derive(Clone)]
struct Sv {
    at: (&'static str, u64, u64),
    kind: &'static str,
    class: &'static str,
    gene: &'static str,
    gt: &'static str,
    filter: &'static str,
    common: &'static str,
    exact: &'static str,
    projected: &'static str,
    aside: &'static str,
    /// What step 05 names in `Disrupted_genes`.
    disrupted: &'static str,
}

/// A class 5 heterozygous deletion that the report's rule accepts.
fn del(gene: &'static str, chrom: &'static str, start: u64, end: u64) -> Sv {
    Sv {
        at: (chrom, start, end),
        kind: "DEL",
        class: "5",
        gene,
        gt: "0/1",
        filter: "PASS",
        common: "no",
        exact: "no",
        projected: "no",
        aside: "",
        disrupted: gene,
    }
}

fn pah() -> Sv {
    del("PAH", "12", 102_840_000, 102_850_000)
}

fn sv_table(rows: &[Sv]) -> String {
    rows.iter().enumerate().fold(SV_HEAD.to_owned(), |t, (i, r)| {
        let (c, a, b) = r.at;
        t + &format!(
            "V{i}\t{c}\t{a}\t{b}\t{}\t{}\tmanta\t{g}\tno\t\tno\t{}\t{}\t{}\t{}\t\t{}\t{}\t{}\tGT\t{}\tfull\n",
            r.kind, r.class, r.class, r.aside, r.filter, r.disrupted, r.common, r.exact, r.projected, r.gt,
            g = r.gene,
        )
    })
}

fn smn_table(cn: &str, filter: &str) -> String {
    format!(
        "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\nchr5\t70925000\t70953000\tSMN1\tPASS\t4\t40\t{filter}\t{cn},2\t33,30\tchr5:70049000-70077000:-\n"
    )
}

fn paraphase(smn1: &str) -> String {
    format!(
        "region\tgene\tcopy_number\tstatus\tdetail\ttotal_cn\tregion_depth\tgenome_depth\nsmn1\tSMN1\t{smn1}\tcalled\t.\t4\t120\t31\n"
    )
}

const CYP_NONE: &str = "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t2\nfinding\tnone\n";
const HBA_4: &str = "metric\tvalue\nstatus\tcalled\nalpha_globin_genes\t4\n";

fn intervals(rows: &[&str]) -> String {
    format!(
        "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\n{}",
        rows.concat()
    )
}

/// The files of a run whose structural steps all ran and found nothing.
fn quiet() -> Vec<(&'static str, String)> {
    vec![
        ("annotsv/SYN-01_sv_class4_5_checked.tsv", sv_table(&[])),
        (
            "paralogs/SYN-01_smn_copy_number.tsv",
            smn_table("2", "PASS"),
        ),
        ("paralogs/SYN-01_cyp21a2_psv.tsv", CYP_NONE.to_owned()),
        ("paralogs/SYN-01_hba_copy_number.tsv", HBA_4.to_owned()),
    ]
}

/// [`quiet`] with some files replaced or added; an empty text takes one out.
fn but(changes: &[(&'static str, String)]) -> Vec<(&'static str, String)> {
    let mut files = quiet();
    for (path, body) in changes {
        files.retain(|(p, _)| p != path);
        if !body.is_empty() {
            files.push((*path, body.clone()));
        }
    }
    files
}

const ANNOTSV: &str = "annotsv/SYN-01_sv_class4_5_checked.tsv";
const SMN: &str = "paralogs/SYN-01_smn_copy_number.tsv";
const PARAPHASE: &str = "paralogs/SYN-01_paraphase_copy_number.tsv";
const CYP: &str = "paralogs/SYN-01_cyp21a2_psv.tsv";
const HBA: &str = "paralogs/SYN-01_hba_copy_number.tsv";
const INTERVALS: &str = "paralogs/SYN-01_cn_intervals.tsv";

/// A sample folder whose structural sections og summary itself reads from
/// `files`. `edit` changes the finished summary.
fn sv_folder(
    name: &str,
    sections: &str,
    files: &[(&str, String)],
    edit: impl Fn(String) -> String,
) -> PathBuf {
    use og_summary::collect::{Group, Input, collect};
    let dir = folder(name, sections);
    std::fs::remove_dir_all(dir.join("annotsv")).unwrap();
    for (path, body) in files {
        let p = dir.join(path);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(p, body).unwrap();
    }
    let group_c = collect(&Input {
        sample: SAMPLE.into(),
        sample_dir: dir.to_string_lossy().into_owned(),
        declared_sex: None,
        assets: repo().join("assets").to_string_lossy().into_owned(),
        group: Group::C,
        tables: repo().join("bin").to_string_lossy().into_owned(),
    })
    .unwrap()
    .to_json();
    let path = dir.join("summary.json");
    let mut summary = json::loads(&std::fs::read_to_string(&path).unwrap()).unwrap();
    if let Value::Object(top) = &mut summary
        && let Some(Value::Object(sections)) = top.get_mut("sections")
    {
        for key in ["annotsv", "parascopy", "paralogs"] {
            sections.insert(
                key.to_owned(),
                get(&group_c, &["sections", key]).unwrap().clone(),
            );
        }
    }
    let body = json::dumps(&summary, &json::Dump::default()).unwrap();
    std::fs::write(&path, edit(body)).unwrap();
    dir
}

fn sv_run_with(
    name: &str,
    sections: &str,
    files: &[(&str, String)],
    edit: impl Fn(String) -> String,
) -> Built {
    let dir = sv_folder(name, sections, files, edit);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    conforms(name, &b.doc);
    std::fs::remove_dir_all(dir).unwrap();
    b
}

fn sv_run(name: &str, files: &[(&str, String)]) -> Built {
    sv_run_with(name, &full_sections(), files, |s| s)
}

fn male(summary: String) -> String {
    let out = summary.replace(r#""declared_sex": "female""#, r#""declared_sex": "male""#);
    assert_ne!(out, summary);
    out
}

fn structural(b: &Built) -> &[Value] {
    arr(&b.doc, "structural_facts")
}

fn only(b: &Built) -> &Value {
    let f = structural(b);
    assert_eq!(f.len(), 1, "{f:#?}\n{:?}", b.warnings);
    &f[0]
}

fn num(v: &Value, path: &[&str]) -> i128 {
    match get(v, path) {
        Some(Value::Int(n)) => *n,
        other => panic!("{path:?}: {other:?}"),
    }
}

/// state, reason and note of a gene's coverage row.
fn covered<'a>(b: &'a Built, gene: &str) -> (&'a str, &'a str, &'a str) {
    let rows = coverage(b, gene);
    assert_eq!(rows.len(), 1, "{gene}");
    (
        st(rows[0], &["state"]),
        st(rows[0], &["reason"]),
        st(rows[0], &["note"]),
    )
}

/// OwnHealth's rules 9 and 10 for `structural_facts`, and the id rules, as
/// its `schema.rs` states them: every way it would refuse the file.
fn refusals(doc: &Value) -> Vec<String> {
    let p = panels();
    let mut out = Vec::new();
    let mut ids = std::collections::HashSet::new();
    for key in ["facts", "structural_facts"] {
        for f in arr(doc, key) {
            let id = st(f, &["id"]);
            if !ids.insert(id.to_owned()) {
                out.push(format!("{id}: twice"));
            }
        }
    }
    for f in arr(doc, "facts") {
        for v in arr(f, "variants") {
            if st(v, &["alt"]).contains('<') || !st(v, &["vrs_id"]).starts_with("ga4gh:VA.") {
                out.push(format!("{}: structural in facts", st(f, &["id"])));
            }
        }
    }
    for f in arr(doc, "structural_facts") {
        let (id, cat, gene) = (st(f, &["id"]), st(f, &["category"]), st(f, &["gene"]));
        let mut no = |why: &str| out.push(format!("{id} {gene}: {why}"));
        if st(doc, &["assay", "type"]) == "chip" {
            no("on a chip");
        }
        if arr(f, "variants").is_empty() {
            no("no variant");
        }
        for v in arr(f, "variants") {
            let (chrom, alt, vrs) = (st(v, &["chrom"]), st(v, &["alt"]), st(v, &["vrs_id"]));
            let (pos, end) = (num(v, &["pos"]) as u64, num(v, &["end"]) as u64);
            let copies = num(v, &["copy_number"]);
            if fact_id(cat, gene, vrs) != id {
                no("id");
            }
            if !vrs.starts_with("ga4gh:CN.") || vrs.len() != 41 {
                no("vrs_id");
            }
            if st(v, &["sv_type"]) != "DEL" || copies >= 2 {
                no("sv_type and copy_number");
            }
            if alt != "<DEL>" && alt != format!("<CN{copies}>") {
                no("alt");
            }
            if pos < 1 || end < pos || end > 248_956_422 {
                no("extent");
            }
            let reaches = |s: &og_facts::panels::Span| s.overlaps(chrom, pos, end);
            if p.sensitive_group(gene).is_some() && !p.sensitive.iter().any(|(s, _)| reaches(s)) {
                no("outside the sensitive span");
            }
            if cat == "carrier" && !p.carrier.iter().any(|c| reaches(&c.span)) {
                no("outside the carrier span");
            }
        }
    }
    out
}

/// The file meets OwnHealth's schema and [`refusals`]' rules.
fn conforms(name: &str, doc: &Value) {
    let text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&text).unwrap();
    let errors = og_dev::schema::validate(&schema, doc).unwrap();
    assert!(errors.is_empty(), "{name}: {errors:?}");
    assert_eq!(refusals(doc), Vec::<String>::new(), "{name}");
}

/// Sets a field of the first structural fact's variant.
fn break_variant(doc: &Value, key: &str, v: Value) -> Value {
    let mut doc = doc.clone();
    if let Value::Object(m) = &mut doc
        && let Some(Value::Array(f)) = m.get_mut("structural_facts")
        && let Value::Object(f) = &mut f[0]
        && let Some(Value::Array(vs)) = f.get_mut("variants")
        && let Value::Object(x) = &mut vs[0]
    {
        x.insert(key.to_owned(), v);
    }
    doc
}

#[test]
fn a_heterozygous_deletion_of_a_recessive_gene_is_a_carrier_finding() {
    let b = sv_run("sv-carrier", &but(&[(ANNOTSV, sv_table(&[pah()]))]));
    let f = only(&b);
    assert_eq!(st(f, &["category"]), "carrier");
    assert_eq!(st(f, &["gene"]), "PAH");
    assert_eq!(st(f, &["condition", "name"]), "Phenylketonuria");
    assert_eq!(st(f, &["condition", "inheritance"]), "AR");
    let v = &arr(f, "variants")[0];
    assert_eq!(st(v, &["chrom"]), "chr12");
    assert_eq!(
        num(v, &["pos"]),
        102_840_000,
        "the base before the deletion"
    );
    assert_eq!(num(v, &["end"]), 102_850_000);
    assert_eq!((st(v, &["ref"]), st(v, &["alt"])), ("N", "<DEL>"));
    assert_eq!(st(v, &["sv_type"]), "DEL");
    assert_eq!(num(v, &["copy_number"]), 1);
    assert_eq!(st(v, &["genotype", "call_state"]), "alt");
    assert_eq!(st(v, &["genotype", "zygosity"]), "het");
    assert_eq!(st(v, &["genotype", "gt"]), "0/1");
    let (refget, _) = &panels().refget["chr12"];
    assert_eq!(
        st(v, &["vrs_id"]),
        og_facts::vrs::copy_number_id(refget, 102_840_000, 102_850_000, 1)
    );
    assert_eq!(st(f, &["confidence", "level"]), "low", "one caller");
    assert_eq!(st(f, &["origin", "step"]), "05");
    assert_eq!(get(f, &["confirm_clinically"]), Some(&Value::Bool(true)));
    assert!(st(f, &["summary"]).contains("A deletion of 10000 bases"));
    // It stays out of `facts`, and the gene was read.
    assert!(facts(&b).iter().all(|f| st(f, &["gene"]) != "PAH"));
    assert_eq!(covered(&b, "PAH").0, "assessed");
}

/// One deleted copy of a gene in which one changed copy can matter by itself
/// is left for review, and the text claims no second change.
#[test]
fn a_heterozygous_deletion_of_a_gene_where_one_copy_matters_is_no_carrier_finding() {
    for (row, why) in [
        (
            del("SOD1", "21", 31_660_000, 31_664_000),
            "can cause a dominant condition",
        ),
        (
            del("NBN", "8", 89_930_000, 89_940_000),
            "has been linked to a health risk of its own",
        ),
    ] {
        let gene = row.gene;
        let b = sv_run(
            &format!("sv-one-copy-{gene}"),
            &but(&[(ANNOTSV, sv_table(&[row]))]),
        );
        let f = only(&b);
        assert_eq!(
            (st(f, &["gene"]), st(f, &["category"])),
            (gene, "monogenic_pathogenic")
        );
        assert_eq!(st(&arr(f, "variants")[0], &["genotype", "zygosity"]), "het");
        let said = st(f, &["summary"]);
        assert!(
            said.contains(&format!(
                "One changed copy of {gene} {why}, so this is not exported as a carrier finding"
            )),
            "{said}"
        );
        assert!(!said.contains("another disease-causing change"), "{said}");
        assert!(!said.contains("makes a carrier"), "{said}");
    }
}

/// A control for [`conforms`]: each broken field is refused.
#[test]
fn the_conformance_check_can_fail() {
    let b = sv_run("sv-control", &but(&[(ANNOTSV, sv_table(&[pah()]))]));
    for (key, v) in [
        ("alt", Value::Str("<CN3>".into())),
        ("sv_type", Value::Str("DUP".into())),
        ("copy_number", Value::Int(2)),
        ("vrs_id", Value::Str("ga4gh:VA.x".into())),
        ("chrom", Value::Str("chr1".into())),
        ("end", Value::Int(5)),
    ] {
        assert!(
            !refusals(&break_variant(&b.doc, key, v)).is_empty(),
            "{key}"
        );
    }
    let schema = json::loads(
        &std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap(),
    )
    .unwrap();
    for (key, v) in [
        ("sv_type", Value::Str("LOSS".into())),
        ("end", Value::Int(0)),
        ("vrs_id", Value::Str("CN.x".into())),
    ] {
        let bad = break_variant(&b.doc, key, v);
        assert_eq!(
            og_dev::schema::validate(&schema, &bad).unwrap().len(),
            1,
            "{key}"
        );
    }
}

#[test]
fn a_run_with_no_structural_finding_has_no_structural_facts() {
    let b = sv_run("sv-quiet", &quiet());
    assert!(get(&b.doc, &["structural_facts"]).is_none());
    assert_eq!(covered(&b, "BRCA1").0, "assessed");
    assert_eq!(covered(&b, "PAH").0, "assessed");
    assert_eq!(covered(&b, "SMN1").0, "assessed");
    assert!(
        arr(&b.doc, "coverage")
            .iter()
            .all(|c| st(c, &["reason"]) != "sv_not_callable")
    );
}

#[test]
fn both_copies_deleted_is_a_personal_finding() {
    let hom = Sv {
        gt: "1/1",
        class: "4",
        ..pah()
    };
    let b = sv_run("sv-hom", &but(&[(ANNOTSV, sv_table(&[hom]))]));
    let f = only(&b);
    assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
    assert_eq!(st(f, &["evidence", "level"]), "E3", "class 4");
    let v = &arr(f, "variants")[0];
    assert_eq!(num(v, &["copy_number"]), 0);
    assert_eq!(st(v, &["genotype", "zygosity"]), "hom");
    assert!(st(f, &["summary"]).contains("your own health"));
}

/// Step 05 marks a call too short for Duphold's thresholds with the rule
/// `duphold_small`, alone or beside other rules.
#[test]
fn a_deletion_too_short_for_duphold_says_so_in_its_limitations() {
    let small = del("PAH", "12", 102_840_000, 102_840_250);
    let table = sv_table(&[small]);
    for (i, (rules, limited)) in [
        ("duphold_small", true),
        ("tandem_repeat;duphold_small", true),
        ("tandem_repeat", false),
        ("", false),
    ]
    .into_iter()
    .enumerate()
    {
        let (head, row) = table.trim_end().split_once('\n').unwrap();
        let ruled = format!("{head}\tRule\n{row}\t{rules}\n");
        let b = sv_run(&format!("sv-duphold-{i}"), &but(&[(ANNOTSV, ruled)]));
        let said = arr(only(&b), "limitations").iter().any(|l| {
            st(l, &[]) == "Duphold depth is uncalibrated up to 300 bp and cannot confirm this call."
        });
        assert_eq!(said, limited, "rules {rules:?}");
    }
}

/// On a row step 05 projected, SV_start is the first deleted base.
#[test]
fn a_projected_deletion_starts_one_base_later() {
    let row = Sv {
        projected: "yes",
        ..pah()
    };
    let b = sv_run("sv-projected", &but(&[(ANNOTSV, sv_table(&[row]))]));
    let v = &arr(only(&b), "variants")[0];
    assert_eq!(num(v, &["pos"]), 102_839_999);
    assert!(st(only(&b), &["summary"]).contains("A deletion of 10001 bases"));
}

#[test]
fn a_deletion_the_acmg_list_counts_is_acmg_sf_and_sensitive() {
    let row = del("BRCA2", "13", 32_330_000, 32_340_000);
    let b = sv_run("sv-acmg", &but(&[(ANNOTSV, sv_table(&[row]))]));
    let f = only(&b);
    assert_eq!(st(f, &["category"]), "acmg_sf");
    assert_eq!(st(f, &["condition", "inheritance"]), "AD");
    assert_eq!(st(f, &["sensitivity", "level"]), "sensitive");
    assert_eq!(st(f, &["sensitivity", "reason"]), "acmg_sf_cancer");
}

/// The list's rule counts no deletion of TP53 on its own: left out by name.
/// PALB2 is the same, but a recessive condition puts it on the carrier list.
/// One changed copy of it can cause a dominant condition too, so the deletion
/// is not a carrier finding.
#[test]
fn an_acmg_gene_without_a_deletion_rule_is_left_out_unless_a_carrier_gene() {
    let rows = [
        del("TP53", "17", 7_670_000, 7_675_000),
        del("PALB2", "16", 23_610_000, 23_620_000),
    ];
    let b = sv_run("sv-acmg-no-rule", &but(&[(ANNOTSV, sv_table(&rows))]));
    let f = only(&b);
    assert_eq!(
        (st(f, &["gene"]), st(f, &["category"])),
        ("PALB2", "monogenic_pathogenic")
    );
    assert_eq!(st(f, &["sensitivity", "level"]), "sensitive");
    assert!(
        arr(f, "limitations")
            .iter()
            .any(|l| matches!(l, Value::Str(t) if t.contains("ACMG secondary-findings list"))),
        "{f:?}"
    );
    let (state, reason, note) = covered(&b, "TP53");
    assert_eq!((state, reason), ("partial", "sv_not_callable"));
    assert!(
        note.contains("a deletion of TP53 (chr17:7670001-7675000)"),
        "{note}"
    );
}

#[test]
fn an_x_linked_deletion_is_het_in_a_female_and_hemizygous_in_a_male() {
    let row = |gt| Sv {
        gt,
        ..del("OTC", "X", 38_350_000, 38_360_000)
    };
    let b = sv_run("sv-x-het", &but(&[(ANNOTSV, sv_table(&[row("0/1")]))]));
    let f = only(&b);
    assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
    assert_eq!(st(f, &["condition", "inheritance"]), "XL");
    assert_eq!(st(&arr(f, "variants")[0], &["genotype", "zygosity"]), "het");
    for (name, gt) in [("sv-x-hom", "1/1"), ("sv-x-hap", "1")] {
        let files = but(&[(ANNOTSV, sv_table(&[row(gt)]))]);
        let b = sv_run_with(name, &full_sections(), &files, male);
        let v = &arr(only(&b), "variants")[0];
        assert_eq!(st(v, &["genotype", "zygosity"]), "hemi", "{name}");
        assert_eq!(st(v, &["genotype", "gt"]), "1", "{name}");
        assert_eq!(num(v, &["copy_number"]), 0, "{name}");
    }
    // One of two copies cannot be where a male has one.
    let files = but(&[(ANNOTSV, sv_table(&[row("0/1")]))]);
    let b = sv_run_with("sv-x-male-het", &full_sections(), &files, male);
    assert!(structural(&b).is_empty());
    assert_eq!(covered(&b, "OTC").1, "sv_not_callable");
}

/// A call that is there but is no finding: the gene is partial and the note
/// names the call. The first row of the table is the control.
#[test]
fn a_call_that_is_no_finding_is_left_out_by_name() {
    for (name, row, why) in [
        (
            "dup",
            Sv {
                kind: "DUP",
                ..pah()
            },
            "not established",
        ),
        (
            "inv",
            Sv {
                kind: "INV",
                ..pah()
            },
            "not established",
        ),
        (
            "common",
            Sv {
                common: "yes",
                ..pah()
            },
            "common in the population",
        ),
        (
            "unknown",
            Sv {
                common: "unknown",
                ..pah()
            },
            "incomplete",
        ),
        ("partial", Sv { gt: "./1", ..pah() }, "missing or partial"),
        (
            "filter",
            Sv {
                filter: "LowQual",
                ..pah()
            },
            "own filter",
        ),
    ] {
        let b = sv_run(
            &format!("sv-out-{name}"),
            &but(&[(ANNOTSV, sv_table(&[row]))]),
        );
        assert!(structural(&b).is_empty(), "{name}");
        let (state, reason, note) = covered(&b, "PAH");
        assert_eq!((state, reason), ("partial", "sv_not_callable"), "{name}");
        assert!(
            note.contains("PAH 12:102840000-102850000"),
            "{name}: {note}"
        );
        assert!(note.contains(why), "{name}: {note}");
        assert!(b.warnings.iter().any(|w| w.contains(why)), "{name}");
        assert_eq!(
            covered(&b, "BRCA1").0,
            "assessed",
            "{name}: only its own gene"
        );
    }
}

/// Step 05 names no disrupted gene when both ends lie outside the gene. A
/// call that is no deletion is left out by name there too; a deletion that
/// takes no coding base of the gene still says nothing.
#[test]
fn a_call_around_a_whole_gene_is_left_out_by_name() {
    let around = |kind| Sv {
        kind,
        disrupted: "",
        ..del("PMP22;SMN1;NOT_LISTED", "17", 14_190_000, 15_520_000)
    };
    for kind in ["DUP", "INV", "INS", "BND", "DEL"] {
        let b = sv_run(
            &format!("sv-whole-{kind}"),
            &but(&[(ANNOTSV, sv_table(&[around(kind)]))]),
        );
        assert!(structural(&b).is_empty(), "{kind}");
        let (state, reason, note) = covered(&b, "PMP22");
        if kind == "DEL" {
            assert_eq!(state, "assessed", "{note}");
            continue;
        }
        assert_eq!((state, reason), ("partial", "sv_not_callable"), "{kind}");
        assert!(
            note.contains(&format!("class 5 {kind} PMP22 17:14190000-15520000"))
                && note.contains("not established"),
            "{kind}: {note}"
        );
        assert_eq!(covered(&b, "SMN1").0, "assessed", "{kind}: counted apart");
        assert_eq!(b.warnings.iter().filter(|w| w.contains(kind)).count(), 1);
    }
}

/// No copy has it, it is common at the same breakpoints, or step 05 set it
/// aside: nothing to say of the gene.
#[test]
fn a_call_the_report_drops_says_nothing() {
    for (name, row) in [
        ("ref", Sv { gt: "0/0", ..pah() }),
        (
            "exact",
            Sv {
                exact: "yes",
                common: "yes",
                ..pah()
            },
        ),
        (
            "aside",
            Sv {
                aside: "set aside: benign",
                ..pah()
            },
        ),
    ] {
        let b = sv_run(
            &format!("sv-drop-{name}"),
            &but(&[(ANNOTSV, sv_table(&[row]))]),
        );
        assert!(structural(&b).is_empty(), "{name}");
        assert_eq!(covered(&b, "PAH").0, "assessed", "{name}");
    }
}

#[test]
fn smn1_copies_decide_carrier_affected_or_nothing() {
    for (cn, want) in [
        ("0", Some(("monogenic_pathogenic", "hom", "<CN0>"))),
        ("1", Some(("carrier", "het", "<CN1>"))),
        ("2", None),
        ("3", None),
    ] {
        let b = sv_run(
            &format!("sv-smn-{cn}"),
            &but(&[(SMN, smn_table(cn, "PASS"))]),
        );
        let Some((category, zygosity, alt)) = want else {
            assert!(structural(&b).is_empty(), "{cn}");
            let (state, _, note) = covered(&b, "SMN1");
            assert_eq!(state, "assessed", "{cn}");
            assert!(note.contains("(2+0)"), "{cn}: {note}");
            continue;
        };
        let f = only(&b);
        assert_eq!((st(f, &["gene"]), st(f, &["category"])), ("SMN1", category));
        assert_eq!(st(f, &["condition", "name"]), "Spinal muscular atrophy");
        assert_eq!(st(f, &["confidence", "level"]), "medium");
        let v = &arr(f, "variants")[0];
        assert_eq!(st(v, &["alt"]), alt);
        assert_eq!(st(v, &["genotype", "zygosity"]), zygosity);
        assert_eq!(
            (num(v, &["pos"]), num(v, &["end"])),
            (70_951_940, 70_951_994)
        );
        // With one copy left, a small variant in it can still matter.
        let left = "Small variants in the SMN1 copy that remains are not assessed here";
        assert_eq!(
            arr(f, "limitations")
                .iter()
                .any(|l| matches!(l, Value::Str(t) if t.contains(left))),
            cn == "1",
            "{cn}: {f:?}"
        );
    }
}

#[test]
fn two_smn1_counts_must_agree() {
    let files = |long: &str| but(&[(SMN, smn_table("1", "PASS")), (PARAPHASE, paraphase(long))]);
    let b = sv_run("sv-smn-agree", &files("1"));
    assert_eq!(st(only(&b), &["confidence", "level"]), "high");
    let b = sv_run("sv-smn-disagree", &files("2"));
    assert!(structural(&b).is_empty());
    let (state, reason, note) = covered(&b, "SMN1");
    assert_eq!((state, reason), ("partial", "sv_not_callable"));
    assert!(
        note.contains("Parascopy counts 1 and Paraphase 2"),
        "{note}"
    );
    // Long reads alone count too.
    let alone = but(&[(SMN, String::new()), (PARAPHASE, paraphase("1"))]);
    let b = sv_run("sv-smn-long", &alone);
    assert_eq!(st(only(&b), &["origin", "step"]), "35b");
}

/// SMN1, CYP21A2 and the alpha-globin genes have counts of their own: when
/// one is missing, its gene is partial, whatever the SV callers did.
#[test]
fn an_uncounted_gene_is_sv_not_callable() {
    let unsure = but(&[(SMN, smn_table("1", "LowQual"))]);
    let missing = but(&[
        (SMN, String::new()),
        (CYP, String::new()),
        (HBA, String::new()),
    ]);
    for (name, files, genes) in [
        ("unsure", unsure, &["SMN1"][..]),
        ("missing", missing, &["SMN1", "CYP21A2", "HBA1", "HBA2"][..]),
    ] {
        let b = sv_run(&format!("sv-count-{name}"), &files);
        assert!(structural(&b).is_empty(), "{name}");
        for gene in genes {
            let (state, reason, note) = covered(&b, gene);
            assert_eq!(
                (state, reason),
                ("partial", "sv_not_callable"),
                "{name} {gene}"
            );
            assert!(note.contains("not ruled out"), "{name} {gene}: {note}");
        }
        assert_eq!(covered(&b, "PAH").0, "assessed", "{name}");
    }
}

/// `not_read_owned` with these genes, each saved as `ran` with no base read.
fn owned_unread(genes: &[(&str, &str)]) -> String {
    let rows: Vec<String> = genes
        .iter()
        .map(|(gene, owner)| {
            format!(
                r#"{{"gene":"{gene}","owner":"{owner}","owner_step":"35","owner_status":"ran","reasons":["segdup"],"share":0.0,"status":"not read"}}"#
            )
        })
        .collect();
    full_sections().replacen(
        r#""not_read_owned":[]"#,
        &format!(r#""not_read_owned":[{}]"#, rows.join(",")),
        1,
    )
}

/// The note of a gene that step 16b could not read and step 35 counts says
/// one thing in both of its parts, the caller's and the structural one.
#[test]
fn the_caller_s_note_and_the_structural_note_agree() {
    let genes = [
        ("SMN1", "parascopy"),
        ("CYP21A2", "cn_loci:CYP21A2"),
        ("HBA1", "cn_loci:HBA"),
        ("HBA2", "cn_loci:HBA"),
    ];
    let na = "metric\tvalue\nstatus\tnot assessed\nmessage\tnot assessed: too few reads\n";
    let sections = owned_unread(&genes);
    // No count: the caller gave none, and the deletion is not ruled out.
    let files = but(&[
        (SMN, smn_table("1", "LowQual")),
        (CYP, na.to_owned()),
        (HBA, na.to_owned()),
    ]);
    let b = sv_run_with("both-none", &sections, &files, |s| s);
    assert!(structural(&b).is_empty());
    for (gene, owner) in genes {
        let (state, _, note) = covered(&b, gene);
        assert_eq!(state, "not_assessed", "{gene}: {note}");
        assert!(
            note.contains(&format!("({owner}, step 35) gave no call for this gene")),
            "{gene}: {note}"
        );
        assert!(note.contains("not ruled out"), "{gene}: {note}");
        assert!(!note.contains("Paraphase"), "{gene}: {note}");
    }
    // A count of each: the caller ran, and nothing says there is no count.
    let b = sv_run_with("both-counted", &sections, &quiet(), |s| s);
    for (gene, owner) in genes {
        let (state, _, note) = covered(&b, gene);
        assert_eq!(state, "partial", "{gene}: {note}");
        assert!(
            note.contains(&format!("({owner}, step 35) ran")),
            "{gene}: {note}"
        );
        assert!(
            !note.contains("gave no call") && !note.contains("not counted"),
            "{gene}: {note}"
        );
    }
}

/// Paraphase can count a gene that step 35 did not: the note names the caller
/// without a call, and says that the other one has a count.
#[test]
fn a_count_of_paraphase_stands_beside_step_35_s_missing_call() {
    let genes = [
        ("SMN1", "parascopy"),
        ("HBA1", "cn_loci:HBA"),
        ("HBA2", "cn_loci:HBA"),
    ];
    let na = "metric\tvalue\nstatus\tnot assessed\nmessage\tnot assessed: too few reads\n";
    let long = |smn1: &str| {
        format!(
            "{}hba\tHBA1\t2\tcalled\t.\t4\t120\t31\nhba\tHBA2\t2\tcalled\t.\t4\t120\t31\n",
            paraphase(smn1)
        )
    };
    for (copies, findings) in [("1", 1), ("2", 0)] {
        let files = but(&[
            (SMN, smn_table("1", "LowQual")),
            (HBA, na.to_owned()),
            (PARAPHASE, long(copies)),
        ]);
        let b = sv_run_with("both-long", &owned_unread(&genes), &files, |s| s);
        assert_eq!(structural(&b).len(), findings, "{copies}");
        for (gene, owner) in genes {
            let (state, _, note) = covered(&b, gene);
            assert_eq!(state, "partial", "{gene}: {note}");
            assert!(
                note.contains(&format!("({owner}, step 35) gave no call for this gene"))
                    && note.contains("Paraphase (step 35b) has a count of its own"),
                "{gene}: {note}"
            );
            assert!(!note.contains("not counted"), "{gene}: {note}");
        }
    }
}

/// An SV call in SMN1 or CYP21A2 can belong to the near-identical copy.
#[test]
fn an_sv_call_in_a_counted_gene_is_not_read() {
    let rows = [
        del("SMN1", "5", 70_930_000, 70_950_000),
        del("CYP21A2", "6", 32_038_500, 32_041_000),
    ];
    let b = sv_run("sv-counted", &but(&[(ANNOTSV, sv_table(&rows))]));
    assert!(structural(&b).is_empty());
}

#[test]
fn cyp21a2_deletion_is_unconfirmed_and_a_conversion_is_left_out() {
    let table = |n: &str, finding: &str| {
        format!("metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t{n}\nfinding\t{finding}\n")
    };
    let b = sv_run("sv-cyp-del", &but(&[(CYP, table("1", "deletion"))]));
    let f = only(&b);
    assert_eq!(
        (st(f, &["gene"]), st(f, &["category"])),
        ("CYP21A2", "carrier")
    );
    assert_eq!(st(f, &["confidence", "level"]), "unconfirmed");
    assert_eq!(st(&arr(f, "variants")[0], &["alt"]), "<CN1>");
    let b = sv_run("sv-cyp-conv", &but(&[(CYP, table("1", "conversion"))]));
    assert!(structural(&b).is_empty());
    assert_eq!(covered(&b, "CYP21A2").1, "sv_not_callable");
    let b = sv_run(
        "sv-cyp-pseudo",
        &but(&[(CYP, table("2", "pseudogene_deletion"))]),
    );
    assert!(structural(&b).is_empty());
    assert_eq!(covered(&b, "CYP21A2").0, "assessed");
}

/// Q318X can sit on a duplicated, working copy, so it is no second change of
/// the gene yet, and the deleted copy beside it is no carrier finding either.
#[test]
fn cyp21a2_q318x_beside_a_deletion_needs_review_first() {
    let table = "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t1\nfinding\tdeletion\n";
    let q318x = r#"{"stars":2,"chrom":"chr6","pos":32040421,"ref":"C","alt":"T","genotype":"het",
        "gene":"CYP21A2","significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false,
        "rsids":["rs7755898"],
        "clinvar_condition":"Congenital adrenal hyperplasia due to 21-hydroxylase deficiency"}"#;
    for (name, hits, category) in [
        ("alone", "", "carrier"),
        ("q318x", q318x, "monogenic_pathogenic"),
    ] {
        let b = sv_run_with(
            &format!("sv-cyp-{name}"),
            &swap("clinvar", &clinvar(hits)),
            &but(&[(CYP, table.to_owned())]),
            |s| s,
        );
        let f = only(&b);
        let said = st(f, &["summary"]);
        assert_eq!(st(f, &["gene"]), "CYP21A2");
        assert_eq!(st(f, &["category"]), category, "{name}: {said}");
        let held = category != "carrier";
        for words in [
            "a ClinVar match in CYP21A2 that needs review first",
            "the gene copy it sits on, has to be confirmed",
            "not exported as a carrier finding",
        ] {
            assert_eq!(said.contains(words), held, "{name}: {said}");
        }
        assert!(
            !said.contains("another disease-causing change"),
            "{name}: {said}"
        );
    }
}

/// A saved CYP21A2 result is a copy of step 35's table. One made before
/// step 35 refused such a result can hold the finding none beside fewer
/// than two copies, or beside no count: neither rules a deletion out, so
/// the gene is partial. Two copies beside the finding clear it, and three
/// are left out as before.
#[test]
fn a_saved_cyp21a2_result_that_contradicts_itself_does_not_clear_the_gene() {
    let two = r#""cyp21a2_copies": "2", "#;
    let saved = |name: &str, copies: Option<&str>| {
        sv_run_with(
            &format!("sv-cyp-saved-{name}"),
            &full_sections(),
            &quiet(),
            |summary| {
                assert_eq!(summary.matches(two).count(), 1, "{summary}");
                let cell = copies.map_or(String::new(), |n| {
                    two.replace(r#""2""#, &format!(r#""{n}""#))
                });
                summary.replace(two, &cell)
            },
        )
    };
    let b = saved("two", Some("2"));
    assert!(structural(&b).is_empty());
    assert_eq!(covered(&b, "CYP21A2").0, "assessed");
    for (name, copies, why) in [
        (
            "one",
            Some("1"),
            "the saved result gives 1 CYP21A2 copy beside the finding none",
        ),
        (
            "zero",
            Some("0"),
            "the saved result gives 0 CYP21A2 copies beside the finding none",
        ),
        (
            "missing",
            None,
            "the saved result of step 35 gives no count of CYP21A2 copies beside its finding",
        ),
        (
            "no-number",
            Some("two"),
            "the saved result of step 35 gives no count of CYP21A2 copies beside its finding",
        ),
        ("three", Some("3"), "a count of 3 CYP21A2 copies"),
    ] {
        let b = saved(name, copies);
        assert!(structural(&b).is_empty(), "{name}");
        let (state, _, note) = covered(&b, "CYP21A2");
        assert_eq!(state, "partial", "{name}: {note}");
        assert!(note.contains(why), "{name}: {note}");
    }
}

/// The alpha-globin count is one number for two genes, so it names neither.
#[test]
fn a_lost_alpha_globin_gene_marks_both_genes() {
    let b = sv_run("sv-hba", &but(&[(HBA, HBA_4.replace('4', "3"))]));
    assert!(structural(&b).is_empty());
    for gene in ["HBA1", "HBA2"] {
        let (state, reason, note) = covered(&b, gene);
        assert_eq!((state, reason), ("partial", "sv_not_callable"));
        assert!(note.contains("a count of 3 alpha-globin genes"), "{note}");
    }
}

#[test]
fn depth_over_a_named_deletion_is_an_unconfirmed_finding_to_review() {
    let rows = intervals(&[
        "GJB6_D13S1830\tGJB6-CRYL1 deletion\tchr13\t20223037\t20531806\tcalled\t1\t2\tdeletion\t1.02\t.\n",
        "CFTR_dele2_3\tCFTRdele2,3\tchr7\t117498312\t117519392\tcalled\t2\t2\tno change\t1.97\t.\n",
        "HBB_exon3_del\tHBB deletion of exon 3\tchr11\t5225254\t5225875\tcalled\t1\t2\tdeletion\t1.02\t.\n",
        "HBD_HBB_Sicilian_del\tSicilian deletion\tchr11\t5219877\t5233280\tcalled\t1\t2\tdeletion\t1.02\t.\n",
        "1q21.1_distal_BP3-BP4\t1q21.1 region\tchr1\t147105904\t147917509\tcalled\t3\t2\tduplication\t3.0\t.\n",
    ]);
    let b = sv_run("sv-named", &but(&[(INTERVALS, rows)]));
    let genes: Vec<&str> = structural(&b).iter().map(|f| st(f, &["gene"])).collect();
    assert_eq!(
        genes,
        ["GJB6", "HBB"],
        "overlapping HBB rows are one signal"
    );
    for f in structural(&b) {
        // One changed copy of GJB6 or HBB can cause a dominant condition too.
        assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
        assert!(st(f, &["summary"]).contains("not exported as a carrier finding"));
        assert_eq!(st(f, &["confidence", "level"]), "unconfirmed");
        assert_eq!(st(&arr(f, "variants")[0], &["alt"]), "<CN1>");
    }
    let hbb = &structural(&b)[1];
    assert_eq!(
        num(&arr(hbb, "variants")[0], &["pos"]),
        5_219_877,
        "the widest row"
    );
    assert!(
        arr(hbb, "limitations")
            .iter()
            .any(|l| matches!(l, Value::Str(t) if t.contains("HBB deletion of exon 3")))
    );
}

/// A recurrent region counts for the genes whole inside it, and a call with
/// breakpoints states the gene better than depth does.
#[test]
fn a_region_deletion_names_the_genes_inside_and_yields_to_breakpoints() {
    let row = "16p12.2p11.2\t16p12.2p11.2 region\tchr16\t21558792\t29000000\tcalled\t1\t2\tdeletion\t1.02\t.\n";
    let files = but(&[
        (INTERVALS, intervals(&[row])),
        (
            ANNOTSV,
            sv_table(&[del("PALB2", "16", 23_610_000, 23_620_000)]),
        ),
    ]);
    let b = sv_run("sv-region", &files);
    let of = |gene: &str| -> Vec<&Value> {
        structural(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == gene)
            .collect()
    };
    assert!(structural(&b).len() > 1, "other genes of the region");
    assert_eq!(of("PALB2").len(), 1);
    assert_eq!(st(&arr(of("PALB2")[0], "variants")[0], &["alt"]), "<DEL>");
    assert!(
        structural(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) != "PALB2")
            .all(|f| st(f, &["confidence", "level"]) == "unconfirmed")
    );
}

/// One changed copy beside another disease-causing change in the gene is
/// not a plain carrier.
#[test]
fn a_deletion_beside_another_change_is_not_a_plain_carrier() {
    // The sample's CFTR ClinVar hits are the other change.
    let cftr = del("CFTR", "7", 117_498_000, 117_519_000);
    let b = sv_run("sv-second-snv", &but(&[(ANNOTSV, sv_table(&[cftr]))]));
    let f = only(&b);
    assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
    assert!(st(f, &["summary"]).contains("another disease-causing change in CFTR"));
    let two = [pah(), del("PAH", "12", 102_900_000, 102_910_000)];
    let b = sv_run("sv-second-sv", &but(&[(ANNOTSV, sv_table(&two))]));
    assert_eq!(structural(&b).len(), 2);
    for f in structural(&b) {
        assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
    }
}

/// A ClinVar call that has to be reviewed first is no second change of the
/// gene yet, and the deletion beside it is no carrier finding either.
#[test]
fn a_call_to_review_first_is_no_second_change_beside_a_deletion() {
    let record = named(
        &hit("chr12", 102_900_004, "PAH", "het", "Pathogenic", 2, None),
        "Phenylketonuria",
    );
    let with = |fields: &str| record.replacen(r#""gq":60"#, &format!(r#""gq":60,{fields}"#), 1);
    let parts = "combined allele of chr12:102900004 T>A + chr12:102900005 A>C";
    for (name, records, category, says) in [
        // Controls: no other call, and a call that stands.
        ("none", String::new(), "carrier", "makes a carrier"),
        (
            "sound",
            record.clone(),
            "monogenic_pathogenic",
            "another disease-causing change in PAH",
        ),
        (
            "failed",
            with(r#""call_doubt":"the caller failed this genotype (FORMAT/FT LowGQ)""#),
            "monogenic_pathogenic",
            "",
        ),
        (
            "low",
            record.replace(r#""gq":60"#, r#""gq":12"#),
            "monogenic_pathogenic",
            "",
        ),
        (
            "unphased",
            with(&format!(
                r#""phase_unresolved":true,"combined_allele":"{parts}""#
            )),
            "monogenic_pathogenic",
            "",
        ),
        (
            "joined",
            with(&format!(r#""combined_allele":"{parts}""#)),
            "monogenic_pathogenic",
            "",
        ),
        (
            "half",
            record.replace(
                r#""genotype":"het""#,
                r#""genotype":"one copy, other copy not called ref (1/.)""#,
            ),
            "monogenic_pathogenic",
            "",
        ),
        (
            "cdna",
            with(r#""cdna":{"check":"flagged","note":"reads clipped at exon edges"}"#),
            "monogenic_pathogenic",
            "",
        ),
        (
            "other-condition",
            named(&record, "A dominant condition of another name"),
            "monogenic_pathogenic",
            "",
        ),
        (
            "held",
            with(r#""call_evidence":"Genotyping array call. Confirm with clinical testing""#),
            "monogenic_pathogenic",
            "",
        ),
        (
            "failed-and-sound",
            format!(
                "{},{}",
                with(r#""call_doubt":"the caller failed this genotype (FORMAT/FT LowGQ)""#),
                named(
                    &hit("chr12", 102_900_104, "PAH", "het", "Pathogenic", 2, None),
                    "Phenylketonuria"
                )
            ),
            "monogenic_pathogenic",
            "another disease-causing change in PAH",
        ),
    ] {
        let b = sv_run_with(
            &format!("sv-review-{name}"),
            &swap("clinvar", &clinvar(&records)),
            &but(&[(ANNOTSV, sv_table(&[pah()]))]),
            |s| s,
        );
        let f = only(&b);
        let said = st(f, &["summary"]);
        assert_eq!(st(f, &["category"]), category, "{name}: {said}");
        let says = if says.is_empty() {
            "The run also has a ClinVar match in PAH that needs review first"
        } else {
            says
        };
        assert!(said.contains(says), "{name}: {said}");
        assert_eq!(
            said.contains("another disease-causing change"),
            says.starts_with("another"),
            "{name}: {said}"
        );
    }
}

/// Nothing read the structural variants: no gene is "assessed, no finding".
#[test]
fn unread_structural_variants_make_the_panel_genes_partial() {
    let old = sv_table(&[pah()]).replace("Source_filter", "Other_filter");
    for (name, table) in [
        ("missing", String::new()),
        ("columns", "ID\tSV_chrom\nV0\t12\n".to_owned()),
        ("old", old),
    ] {
        let b = sv_run(&format!("sv-unread-{name}"), &but(&[(ANNOTSV, table)]));
        assert!(structural(&b).is_empty(), "{name}");
        for gene in ["BRCA1", "PAH", "OTC"] {
            let (state, reason, note) = covered(&b, gene);
            assert_eq!(
                (state, reason),
                ("partial", "sv_not_callable"),
                "{name} {gene}"
            );
            assert!(
                note.contains("structural variants were not"),
                "{name}: {note}"
            );
            assert!(
                !note.contains(std::env::temp_dir().to_str().unwrap()),
                "{note}"
            );
        }
        // Counted on its own; a PGx-only gene has no such claim.
        assert_eq!(covered(&b, "SMN1").0, "assessed", "{name}");
        assert_eq!(covered(&b, "CYP2C19").0, "assessed", "{name}");
        let (state, reason, note) = covered(&b, "PMS2");
        assert_eq!(
            (state, reason),
            ("partial", "paralog"),
            "{name}: its own reason"
        );
        assert!(
            note.contains("structural variants were not"),
            "{name}: {note}"
        );
    }
}

/// The table on disk is not the one the summary was made from.
#[test]
fn a_table_newer_than_the_summary_is_not_read() {
    let dir = sv_folder("sv-newer", &full_sections(), &quiet(), |s| s);
    std::fs::write(dir.join(ANNOTSV), sv_table(&[pah()])).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(structural(&b).is_empty());
    assert!(covered(&b, "PAH").2.contains("rerun step 24"));
}

#[test]
fn an_exome_says_its_structural_variants_are_incomplete() {
    let sections = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":99.0,"on_target":true}}"#,
    );
    let files = but(&[(ANNOTSV, sv_table(&[pah()]))]);
    let b = sv_run_with("sv-exome", &sections, &files, |s| s);
    assert_eq!(st(only(&b), &["gene"]), "PAH");
    let (state, reason, note) = covered(&b, "BRCA1");
    assert_eq!((state, reason), ("partial", "sv_not_callable"));
    assert!(note.contains("an exome"), "{note}");
}

/// OwnHealth refuses a structural finding in a chip's file.
#[test]
fn a_chip_has_no_structural_facts() {
    let files = but(&[
        (ANNOTSV, sv_table(&[pah()])),
        (SMN, smn_table("1", "PASS")),
        (
            "vcf/SYN-01.vcf",
            "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n#CHROM\n".to_owned(),
        ),
    ]);
    let dir = sv_folder("sv-chip", &vcf_only_sections(), &files, |s| s);
    std::fs::remove_file(dir.join("vcf/SYN-01.vcf.gz")).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(st(&b.doc, &["assay", "type"]), "chip");
    assert!(get(&b.doc, &["structural_facts"]).is_none());
}

/// With secondary findings off, a secondary-only gene has no finding, note
/// or coverage row; a carrier gene keeps its finding.
#[test]
fn the_secondary_findings_opt_out_holds_for_structural_findings() {
    let rows = [
        del("LDLR", "19", 11_100_000, 11_110_000),
        Sv {
            kind: "DUP",
            ..del("LDLR", "19", 11_112_000, 11_120_000)
        },
        pah(),
    ];
    let files = but(&[
        (ANNOTSV, sv_table(&rows)),
        ("secondary_findings.txt", "false\n".to_owned()),
    ]);
    let files: Vec<(&str, String)> = files
        .into_iter()
        .map(|(p, b)| {
            if p == "secondary_findings.txt" {
                (og_summary::secondary_findings::PREFERENCE, b)
            } else {
                (p, b)
            }
        })
        .collect();
    let b = sv_run_with("sv-opt-out", &full_sections(), &files, |mut s| {
        s.insert_str(1, "\"secondary_findings\":false,");
        s
    });
    assert_eq!(st(only(&b), &["gene"]), "PAH");
    assert!(!format!("{:?}{:?}", b.doc, b.warnings).contains("LDLR "));
    assert!(coverage(&b, "LDLR").is_empty());
}

/// A gain is no finding of the file, so its genes are left out by name.
#[test]
fn a_gain_of_copies_is_left_out_by_name() {
    let rows = intervals(&[
        "CFTR_dele2_3\tCFTRdele2,3\tchr7\t117498312\t117519392\tcalled\t3\t2\tduplication\t3.02\t.\n",
        "17p12\t17p12 region\tchr17\t14194598\t15567589\tcalled\t3\t2\tduplication\t2.98\t.\n",
        "HBB_exon3_del\tHBB deletion of exon 3\tchr11\t5225254\t5225875\tcalled\t2\t2\tno change\t1.99\t.\n",
    ]);
    let cyp = CYP_NONE.replace("copies\t2", "copies\t3");
    let hba = HBA_4.replace('4', "5");
    let b = sv_run(
        "sv-gain",
        &but(&[(INTERVALS, rows), (CYP, cyp), (HBA, hba)]),
    );
    assert!(structural(&b).is_empty());
    for (gene, call) in [
        ("CFTR", "a gain of read depth over CFTRdele2,3"),
        ("PMP22", "a gain of read depth over 17p12 region"),
        ("CYP21A2", "a count of 3 CYP21A2 copies"),
        ("HBA1", "a count of 5 alpha-globin genes"),
        ("HBA2", "a count of 5 alpha-globin genes"),
    ] {
        let (state, reason, note) = covered(&b, gene);
        assert_eq!(
            (state, reason),
            ("partial", "sv_not_callable"),
            "{gene}: {note}"
        );
        assert!(note.contains(call), "{gene}: {note}");
        assert!(b.warnings.iter().any(|w| w.contains(call)), "{gene}");
    }
    assert_eq!(covered(&b, "HBB").0, "assessed", "no change");
}

/// The whole `summary` with `file` of `section` marked as an earlier run's.
fn with_earlier_file(summary: String, section: &str, file: &str) -> String {
    let mut v = json::loads(&summary).unwrap();
    if let Value::Object(top) = &mut v
        && let Some(Value::Object(sections)) = top.get_mut("sections")
        && let Some(Value::Object(sec)) = sections.get_mut(section)
    {
        sec.insert(
            "older_files".into(),
            json::loads(&format!(r#"[{{"file":"{file}"}}]"#)).unwrap(),
        );
        sec.insert(
            "note".into(),
            Value::Str("rests on files of an earlier run".into()),
        );
    }
    json::dumps(&v, &json::Dump::default()).unwrap()
}

/// A result of an earlier run keeps its finding with a limitation, and its
/// silence about a gene is not "assessed, no finding".
#[test]
fn structural_results_of_an_earlier_run_do_not_clear_a_gene() {
    let old_note = |f: &Value| {
        arr(f, "limitations")
            .iter()
            .any(|l| matches!(l, Value::Str(t) if t.contains("earlier run")))
    };
    let files = but(&[(ANNOTSV, sv_table(&[pah()])), (SMN, smn_table("1", "PASS"))]);
    for (name, section, file, finding, unknown, current) in [
        ("sv", "annotsv", ANNOTSV, "PAH", "BRCA1", "SMN1"),
        ("smn", "parascopy", SMN, "SMN1", "SMN1", "BRCA1"),
        ("cyp", "parascopy", CYP, "SMN1", "CYP21A2", "BRCA1"),
        ("hba", "parascopy", HBA, "SMN1", "HBA2", "BRCA1"),
    ] {
        let b = sv_run_with(&format!("sv-older-{name}"), &full_sections(), &files, |s| {
            with_earlier_file(s, section, file)
        });
        for f in structural(&b) {
            assert_eq!(old_note(f), st(f, &["gene"]) == finding, "{name}: {f:#?}");
        }
        let (state, reason, note) = covered(&b, unknown);
        assert_eq!(
            (state, reason),
            ("partial", "sv_not_callable"),
            "{name}: {note}"
        );
        assert!(note.contains("earlier run"), "{name}: {note}");
        assert_eq!(covered(&b, current).0, "assessed", "{name}: control");
    }
}

/// A count of an earlier run neither confirms nor contradicts this run's.
#[test]
fn an_older_smn1_count_is_not_matched_with_a_current_one() {
    let run = |name: &str, long: &str, old: &[(&str, &str)]| {
        let files = but(&[(SMN, smn_table("1", "PASS")), (PARAPHASE, paraphase(long))]);
        sv_run_with(name, &full_sections(), &files, |s| {
            old.iter()
                .fold(s, |s, (sec, f)| with_earlier_file(s, sec, f))
        })
    };
    let (short, long) = (("parascopy", SMN), ("paralogs", PARAPHASE));
    for (name, other, old, step, unused) in [
        ("long-old", "1", long, "35", "Paraphase's count"),
        ("long-old-differs", "2", long, "35", "Paraphase's count"),
        ("short-old", "1", short, "35b", "Parascopy's count"),
    ] {
        let b = run(&format!("sv-smn-{name}"), other, &[old]);
        let f = only(&b);
        assert_eq!(st(f, &["confidence", "level"]), "medium", "{name}");
        assert_eq!(st(f, &["origin", "step"]), step, "{name}");
        let (state, _, note) = covered(&b, "SMN1");
        assert_eq!(state, "assessed", "{name}: {note}");
        assert!(note.contains(unused), "{name}: {note}");
        assert_eq!(note.matches("earlier run").count(), 1, "{name}: {note}");
    }
    let b = run("sv-smn-both-old", "1", &[short, long]);
    let (state, reason, note) = covered(&b, "SMN1");
    assert_eq!((state, reason), ("partial", "sv_not_callable"));
    assert_eq!(note.matches("earlier run").count(), 1, "{note}");
}

/// An OwnHealth older than `structural_facts` skips the list, so the gene's
/// coverage row says there is a finding.
#[test]
fn the_coverage_row_names_a_structural_finding() {
    let b = sv_run("sv-row", &but(&[(SMN, smn_table("1", "PASS"))]));
    assert!(covered(&b, "SMN1").2.contains("copy loss was found"));
    assert!(!covered(&b, "PAH").2.contains("copy loss was found"));
}

/// Parascopy counts GBA1 and STRC with their near copies, and the file does
/// not hold that count: a caller that ran must not read as evidence. PMS2 is
/// the control, whose row does not change.
#[test]
fn gba1_and_strc_say_the_caller_result_is_not_in_the_file() {
    let row = |gene: &str, status: &str, reasons: &str, share: f64| {
        let owned = format!(
            r#""not_read_owned":[{{"gene":"{gene}","owner":"parascopy","owner_step":"35","owner_status":"{status}",{reasons}"share":{share},"status":"not read"}}]"#
        );
        let sections = full_sections().replacen(r#""not_read_owned":[]"#, &owned, 1);
        let (b, _) = run(&format!("left-out-{gene}"), &sections);
        let row = coverage(&b, gene)[0];
        (
            st(row, &["state"]).to_owned(),
            st(row, &["reason"]).to_owned(),
            st(row, &["note"]).to_owned(),
        )
    };
    let near_copy = r#""reasons":["segdup","segdup_exon"],"#;
    for gene in ["GBA1", "STRC"] {
        for reasons in ["", near_copy] {
            for status in ["ran", "from an earlier run"] {
                let (state, reason, note) = row(gene, status, reasons, 0.0);
                assert_eq!(
                    (state.as_str(), reason.as_str()),
                    ("not_assessed", "paralog"),
                    "{gene}, {status}: {note}"
                );
                assert!(
                    note.contains("not part of this file: see the HTML report"),
                    "{gene}, {status}: {note}"
                );
            }
        }
        // Reads of its own still count, and a caller that did not run has no
        // result to look for.
        assert_eq!(row(gene, "ran", near_copy, 0.4).0, "partial", "{gene}");
        let (state, _, note) = row(gene, "not run", near_copy, 0.0);
        assert_eq!(state, "not_assessed", "{gene}");
        assert!(note.ends_with("(parascopy, step 35) did not run"), "{note}");
    }
    let (_, _, note) = row("PMS2", "ran", near_copy, 0.0);
    assert!(note.ends_with("(parascopy, step 35) ran"), "{note}");
}

/// The assets with `edit` made to each row of the carrier list.
fn panels_with(name: &str, edit: impl Fn(&str) -> String) -> Panels {
    let dir = std::env::temp_dir().join(format!("og-facts-assets-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for entry in std::fs::read_dir(repo().join("assets")).unwrap() {
        let entry = entry.unwrap();
        let to = dir.join(entry.file_name());
        if entry.file_name() == "carrier_genes.tsv" {
            let text = std::fs::read_to_string(entry.path()).unwrap();
            std::fs::write(to, text.lines().map(|l| edit(l) + "\n").collect::<String>()).unwrap();
        } else {
            std::os::unix::fs::symlink(entry.path().canonicalize().unwrap(), to).unwrap();
        }
    }
    let panels = Panels::load(&dir).expect("assets load");
    let _ = std::fs::remove_dir_all(&dir);
    panels
}

fn clinvar(records: &str) -> String {
    format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{records}]}}}}"#)
}

fn named(record: &str, condition: &str) -> String {
    let (head, _) = record.split_once(r#""clinvar_condition":""#).unwrap();
    format!(r#"{head}"clinvar_condition":"{condition}"}}"#)
}

#[test]
fn one_changed_copy_of_a_dominant_gene_is_no_carrier_fact() {
    // Each is listed for the condition its name gives here, on an AR row.
    for (gene, chrom, pos, condition) in [
        ("PTPN11", "chr12", 112_450_004, "Noonan syndrome"),
        ("SOD1", "chr21", 31_662_004, "Amyotrophic lateral sclerosis"),
        ("RHO", "chr3", 129_530_004, "Retinitis pigmentosa"),
        ("FH", "chr1", 241_500_004, "Fumaric aciduria"),
        ("LDLR", "chr19", 11_100_004, ""),
        ("BRCA2", "chr13", 32_330_004, "Fanconi anemia"),
    ] {
        for zygosity in ["het", "hom"] {
            let record = named(
                &hit(chrom, pos, gene, zygosity, "Pathogenic", 2, None),
                condition,
            );
            let (b, _) = run(&format!("dominant-{gene}-{zygosity}"), &clinvar(&record));
            assert!(fact(&b, "carrier", gene).is_empty(), "{:?}", facts(&b));
            let found = fact(&b, "monogenic_pathogenic", gene);
            assert_eq!(found.len(), 1, "{gene}: {:?}", facts(&b));
            assert_eq!(st(found[0], &["condition", "name"]), condition);
            assert!(
                get(found[0], &["condition", "inheritance"]).is_none(),
                "{gene}: the list's AR is not the mode of {condition}"
            );
            assert_eq!(
                st(found[0], &["summary"]).contains("not exported as a carrier finding"),
                zygosity == "het",
                "{gene}"
            );
        }
    }
}

#[test]
fn an_acmg_disease_never_makes_a_carrier_fact() {
    // Without the list's own mark, only the condition is left to say that
    // these are not the recessive disorder the gene is listed for.
    let unmarked = panels_with("unmarked", |l| {
        l.strip_suffix("\tAD")
            .or(l.strip_suffix("\tSD"))
            .map_or_else(|| l.to_owned(), |l| format!("{l}\t."))
    });
    for (gene, chrom, pos, condition) in [
        ("MLH1", "chr3", 37_020_004, "Lynch syndrome"),
        (
            "BRCA2",
            "chr13",
            32_330_004,
            "Hereditary breast ovarian cancer syndrome",
        ),
        ("LDLR", "chr19", 11_100_004, "Familial hypercholesterolemia"),
    ] {
        let record = named(
            &hit(chrom, pos, gene, "het", "Pathogenic", 2, None),
            condition,
        );
        let dir = folder(&format!("acmg-{gene}"), &clinvar(&record));
        let b = build(SAMPLE, &dir, &unmarked, &mut genome()).unwrap();
        assert!(fact(&b, "carrier", gene).is_empty(), "{:?}", facts(&b));
        assert_eq!(fact(&b, "monogenic_pathogenic", gene).len(), 1, "{gene}");
    }
    // The recessive ACMG genes keep their carriers under ClinVar's names.
    for (gene, chrom, pos, condition) in [
        (
            "GAA",
            "chr17",
            80_108_000,
            "Glycogen storage disease, type II",
        ),
        (
            "GAA",
            "chr17",
            80_108_000,
            "Glycogen storage disease due to acid maltase deficiency, late-onset",
        ),
        ("ATP7B", "chr13", 51_936_100, "Wilson disease"),
        ("HFE", "chr6", 26_092_004, "Hemochromatosis type 1"),
    ] {
        let record = named(
            &hit(chrom, pos, gene, "het", "Pathogenic", 2, None),
            condition,
        );
        let (b, _) = run(&format!("recessive-{gene}"), &clinvar(&record));
        let found = fact(&b, "carrier", gene);
        assert_eq!(found.len(), 1, "{gene}: {:?}", facts(&b));
        assert_eq!(st(found[0], &["condition", "inheritance"]), "AR");
    }
    // Not under the name of another gene's dominant type.
    for (gene, chrom, pos, condition) in [
        (
            "CASQ2",
            "chr1",
            115_710_004,
            "Catecholaminergic polymorphic ventricular tachycardia 1",
        ),
        ("HFE", "chr6", 26_092_004, "Hemochromatosis type 4"),
    ] {
        let record = named(
            &hit(chrom, pos, gene, "het", "Pathogenic", 2, None),
            condition,
        );
        let (b, _) = run(&format!("other-type-{gene}"), &clinvar(&record));
        assert!(fact(&b, "carrier", gene).is_empty(), "{:?}", facts(&b));
        assert_eq!(fact(&b, "monogenic_pathogenic", gene).len(), 1, "{gene}");
        if gene == "HFE" {
            let summary = st(fact(&b, "monogenic_pathogenic", gene)[0], &["summary"]);
            assert!(summary.contains("different condition"), "{summary}");
            assert!(
                summary.contains("not exported as a carrier finding"),
                "{summary}"
            );
            assert!(!summary.contains("one changed copy alone"), "{summary}");
            assert!(!summary.contains("uncertain"), "{summary}");
        }
    }
}

#[test]
fn an_x_linked_acmg_gene_keeps_its_mode_under_clinvars_names() {
    for (gene, pos, condition) in [
        ("ABCD1", 153_730_004, "Adrenoleukodystrophy"),
        (
            "OTC",
            38_330_004,
            "Ornithine carbamoyltransferase deficiency",
        ),
    ] {
        let record = named(
            &hit("chrX", pos, gene, "het", "Pathogenic", 2, None),
            condition,
        );
        let (b, _) = run(&format!("x-name-{gene}"), &clinvar(&record));
        let found = fact(&b, "monogenic_pathogenic", gene);
        assert_eq!(found.len(), 1, "{gene}: {:?}", facts(&b));
        assert_eq!(st(found[0], &["condition", "inheritance"]), "XL", "{gene}");
    }
}

/// Two changes on separate copies stay one fact under a name that only the
/// ACMG list gives the gene.
#[test]
fn a_proven_pair_of_a_recessive_acmg_gene_stays_one_fact() {
    let sites = [45_331_600, 45_331_604];
    let keys = sites.map(|pos| {
        let (r, a) = snv(pos);
        format!("chr1:{pos} {r}>{a}")
    });
    let hits = sites
        .map(|pos| {
            named(
                &hit("chr1", pos, "MUTYH", "het", "Pathogenic", 2, None),
                "Familial adenomatous polyposis 2",
            )
        })
        .join(",");
    let rows = keys
        .each_ref()
        .map(|key| {
            format!(
                r#"{{"gene":"MUTYH","variant":"{key}","genotype":"het","inheritance":"AR","dominant":"AD",
                "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .join(",");
    let (b, _) = run(
        "mutyh-trans",
        &format!(
            r#"{},"carrier":{{"state":"ok","data":{{"carriers":[],"hom_or_hemizygous":[{rows}]}}}}"#,
            clinvar(&hits)
        ),
    );
    let found = fact(&b, "monogenic_pathogenic", "MUTYH");
    assert_eq!(found.len(), 1, "{:?}", facts(&b));
    assert_eq!(arr(found[0], "variants").len(), 2);
    assert!(st(found[0], &["summary"]).contains("separate copies"));
}

/// TREX1 lies inside ATRIP, so ClinVar names both genes for its variants.
#[test]
fn a_recessive_gene_that_overlaps_a_dominant_one_has_no_carrier_fact() {
    let record = hit(
        "chr3",
        48_466_700,
        "ATRIP,TREX1",
        "het",
        "Pathogenic",
        2,
        None,
    );
    for (condition, category) in [
        ("", "monogenic_pathogenic"),
        ("ATRIP-related disorder", "monogenic_pathogenic"),
        ("Seckel syndrome", "carrier"),
        (
            "Seckel syndrome / Familial chilblain lupus",
            "monogenic_pathogenic",
        ),
    ] {
        let (b, _) = run("overlap", &clinvar(&named(&record, condition)));
        let found = fact(&b, category, "ATRIP");
        assert_eq!(found.len(), 1, "{condition}: {:?}", facts(&b));
        assert_eq!(
            st(found[0], &["summary"]).contains("one changed copy of TREX1"),
            category != "carrier",
            "{condition}"
        );
    }
    let alone = hit("chr3", 48_466_700, "ATRIP", "het", "Pathogenic", 2, None);
    let (b, _) = run("no-overlap", &clinvar(&alone));
    assert_eq!(fact(&b, "carrier", "ATRIP").len(), 1, "{:?}", facts(&b));
}

/// A gene with only a dominant condition is not on the carrier list.
#[test]
fn a_dominant_gene_off_the_list_leaves_no_carrier_fact_either() {
    for (chrom, pos, other, gene, own) in [
        (
            "chr17",
            68_540_000,
            "PRKAR1A",
            "FAM20A",
            "Enamel-renal syndrome",
        ),
        ("chr12", 102_958_000, "ASCL1", "PAH", "Phenylketonuria"),
    ] {
        for (condition, category) in [
            ("Inborn genetic diseases", "monogenic_pathogenic"),
            (own, "carrier"),
        ] {
            let genes = format!("{other},{gene}");
            let record = hit(chrom, pos, &genes, "het", "Pathogenic", 2, None);
            let (b, _) = run(
                &format!("off-list-{gene}"),
                &clinvar(&named(&record, condition)),
            );
            let found = fact(&b, category, gene);
            assert_eq!(found.len(), 1, "{condition}: {:?}", facts(&b));
            assert_eq!(
                st(found[0], &["summary"]).contains(&format!("one changed copy of {other}")),
                category != "carrier",
                "{condition}"
            );
        }
    }
}

/// ClinVar lists the genes of a record in no useful order: the fact is about
/// the gene whose condition it names.
#[test]
fn the_named_condition_picks_the_gene_of_an_overlap() {
    let tsfm =
        "Fatal mitochondrial disease due to combined oxidative phosphorylation defect type 3";
    for genes in ["AVIL,TSFM", "TSFM,AVIL"] {
        let record = hit("chr12", 57_800_000, genes, "het", "Pathogenic", 2, None);
        let (b, _) = run("overlap-order", &clinvar(&named(&record, tsfm)));
        assert_eq!(fact(&b, "carrier", "TSFM").len(), 1, "{:?}", facts(&b));
        assert!(fact(&b, "monogenic_pathogenic", "AVIL").is_empty());
    }
}

#[test]
fn gjb2_arg75trp_is_no_carrier_fact_on_a_list_without_the_mark() {
    let unmarked = panels_with("gjb2", |l| match l.strip_prefix("GJB2\t") {
        Some(_) => format!("{}\t.", l.rsplit_once('\t').unwrap().0),
        None => l.to_owned(),
    });
    let recessive = "Autosomal recessive nonsyndromic hearing loss 1A";
    let arg75trp = hit(
        "chr13",
        20_189_359,
        "GJB2",
        "het",
        "Pathogenic",
        2,
        Some("G"),
    )
    .replace(&format!(r#""alt":"{}""#, snv(20_189_359).1), r#""alt":"A""#);
    let other = hit("chr13", 20_189_400, "GJB2", "het", "Pathogenic", 2, None);
    for (record, carrier) in [(arg75trp, false), (other, true)] {
        let dir = folder(
            &format!("gjb2-unmarked-{carrier}"),
            &clinvar(&named(&record, recessive)),
        );
        let mut g = genome();
        g.0.insert(("chr13".to_owned(), 20_189_358), b'G');
        let b = build(SAMPLE, &dir, &unmarked, &mut g).unwrap();
        assert_eq!(
            !fact(&b, "carrier", "GJB2").is_empty(),
            carrier,
            "{record}: {:?}",
            facts(&b)
        );
        let reviews = fact(&b, "monogenic_pathogenic", "GJB2");
        assert_eq!(reviews.len(), usize::from(!carrier));
        for review in reviews {
            assert!(get(review, &["condition", "inheritance"]).is_none());
        }
    }
}

#[test]
fn the_acmg_card_of_step_06_counts_when_step_23_has_none() {
    let (r, a) = snv(32_330_004);
    let record = named(
        &hit("chr13", 32_330_004, "BRCA2", "het", "Pathogenic", 2, None),
        "Hereditary breast ovarian cancer syndrome",
    );
    let row = format!(r#"{{"gene":"BRCA2","variant":"chr13:32330004 {r}>{a}","genotype":"het"}}"#);
    let alone = format!(r#""acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[{row}]}}}}"#);
    for (name, sections, listed) in [
        ("sf-alone", alone.clone(), true),
        (
            "sf-step-23-failed",
            format!(r#""clinical":{{"state":"failed","data":{{}}}},{alone}"#),
            true,
        ),
        (
            "sf-step-23-without-a-card",
            format!(r#""clinical":{{"state":"ok","data":{{"acmg_sf":null}}}},{alone}"#),
            true,
        ),
        // Step 23's own card decides when there is one.
        (
            "sf-step-23",
            format!(
                r#""clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[]}}}}}},{alone}"#
            ),
            false,
        ),
        (
            "sf-missing",
            alone.replace(r#""state":"ok""#, r#""state":"missing""#),
            false,
        ),
    ] {
        let (b, _) = run(name, &format!("{},{sections}", clinvar(&record)));
        let (want, other) = if listed {
            ("acmg_sf", "monogenic_pathogenic")
        } else {
            ("monogenic_pathogenic", "acmg_sf")
        };
        assert_eq!(fact(&b, want, "BRCA2").len(), 1, "{name}: {:?}", facts(&b));
        assert!(fact(&b, other, "BRCA2").is_empty(), "{name}");
        assert!(fact(&b, "carrier", "BRCA2").is_empty(), "{name}");
    }
}

#[test]
fn a_doubted_or_unphased_call_is_never_exported_at_high_confidence() {
    let sound = hit("chr7", 117_300_004, "CFTR", "het", "Pathogenic", 2, None);
    let with = |fields: &str| sound.replacen(r#""gq":60"#, &format!(r#""gq":60,{fields}"#), 1);
    let failed = "the caller failed this genotype (FORMAT/FT LowGQ)";
    let skewed =
        "15.0% of the reads have the change, and a call of one changed copy needs 20% to 80%";
    let apart = "combined allele of chr7:117300004 T>A + chr7:117300005 A>C; unphased, so the parts may sit on different haplotypes";
    let together = "combined allele of chr7:117300004 T>A + chr7:117300005 A>C";
    for (name, record, level, why) in [
        ("sound", sound.clone(), "high", "GQ 60, DP 35"),
        (
            "failed",
            with(&format!(r#""call_doubt":"{failed}""#))
                .replace(r#""low_confidence":false"#, r#""low_confidence":true"#),
            "medium",
            failed,
        ),
        (
            "skewed",
            with(&format!(r#""call_doubt":"{skewed}""#))
                .replace(r#""low_confidence":false"#, r#""low_confidence":true"#),
            "medium",
            skewed,
        ),
        (
            "apart",
            with(&format!(r#""combined_allele":"{apart}""#)),
            "medium",
            "different haplotypes",
        ),
        // Phased, so one copy holds both parts, but no read count is its own.
        (
            "together",
            with(&format!(r#""combined_allele":"{together}""#)),
            "medium",
            "no read count of its own supports it",
        ),
        (
            "joined",
            with(r#""joined":true"#),
            "medium",
            "no read count of its own supports it",
        ),
        // A part that is a hit of its own has its own reads.
        (
            "part",
            with(r#""combined_allele":"part of a combined allele: chr7:117300004 TA>AC""#),
            "high",
            "GQ 60, DP 35",
        ),
    ] {
        let sections = format!(
            r#"{},"read_count":{{"state":"ok","data":{{}}}}"#,
            clinvar(&record)
        );
        let (b, _) = run(&format!("doubt-{name}"), &sections);
        let found: Vec<_> = facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "CFTR")
            .collect();
        assert_eq!(found.len(), 1, "{name}: {:?}", facts(&b));
        assert_eq!(st(found[0], &["confidence", "level"]), level, "{name}");
        let category = if level == "high" {
            "carrier"
        } else {
            "monogenic_pathogenic"
        };
        assert_eq!(st(found[0], &["category"]), category, "{name}");
        let basis = st(found[0], &["confidence", "basis"]);
        assert!(basis.contains(why), "{name}: {basis}");
        // GQ 60 and DP 35 are over the floor, so the basis blames neither.
        assert!(!basis.contains("below the call floor"), "{name}: {basis}");
        let summary = st(found[0], &["summary"]);
        let held = category == "monogenic_pathogenic";
        assert_eq!(
            summary.contains("different copies of the gene"),
            name == "apart",
            "{summary}"
        );
        assert_eq!(
            summary.matches("not exported as a carrier finding").count(),
            usize::from(held),
            "{summary}"
        );
        if name == "apart" {
            assert_unresolved_phase_summary(summary);
        } else if matches!(name, "failed" | "skewed") {
            assert_unclear_genotype_summary(summary);
        } else {
            assert_eq!(
                summary.contains("one changed copy alone"),
                held,
                "{summary}"
            );
            assert!(
                !summary.contains("If the variants are on different copies"),
                "{summary}"
            );
        }
        if held && name != "apart" {
            assert_eq!(summary.matches(why).count(), 1, "{name}: {summary}");
            assert!(!summary.contains("low-confidence"), "{summary}");
        }
    }
}

/// `hit` and the ACMG card's row of it, in a run that has its reads.
fn listed_run(name: &str, record: &str, card: &str) -> Built {
    let sections = format!(
        r#"{},"acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[{card}]}}}},"read_count":{{"state":"ok","data":{{}}}}"#,
        clinvar(record)
    );
    run(name, &sections).0
}

/// A call that has to be confirmed first is exported as neither a carrier
/// finding nor a counted secondary finding, whatever puts it in doubt.
#[test]
fn a_call_to_confirm_first_is_no_carrier_and_no_counted_finding() {
    let sound = r#""low_confidence":false"#;
    let low = r#""low_confidence":true"#;
    let parts = "combined allele of chr7:117300004 T>A + chr7:117300005 A>C";
    let (doubted, flagged, prose) = (
        format!(r#"{low},"call_doubt":"the caller failed this genotype (FORMAT/FT LowGQ)""#),
        format!(r#"{sound},"phase_unresolved":true,"combined_allele":"{parts}""#),
        format!(
            r#"{sound},"combined_allele":"{parts}; unphased, so the parts may sit on different haplotypes""#
        ),
    );
    for (name, from, to, why) in [
        ("sound", sound, sound, "GQ 60, DP 35"),
        ("low-gq", r#""gq":60"#, r#""gq":12"#, "below the call floor"),
        ("low-dp", r#""dp":35"#, r#""dp":4"#, "below the call floor"),
        ("marked", sound, low, "step 06 marks low-confidence"),
        ("doubted", sound, &doubted, "FORMAT/FT LowGQ"),
        ("flagged", sound, &flagged, "combined allele of"),
        ("prose", sound, &prose, "different haplotypes"),
        (
            "half",
            r#""genotype":"het""#,
            r#""genotype":"unknown""#,
            "does not say how many copies",
        ),
    ] {
        for (gene, chrom, pos, condition, sure) in [
            ("CFTR", "chr7", 117_300_004, "Cystic fibrosis", "carrier"),
            (
                "BRCA2",
                "chr13",
                32_330_004,
                "Hereditary breast ovarian cancer syndrome",
                "acmg_sf",
            ),
        ] {
            let record = named(
                &hit(chrom, pos, gene, "het", "Pathogenic", 2, None),
                condition,
            );
            assert!(record.contains(from), "{record}");
            let (r, a) = snv(pos);
            // The card's own row is sound: the hit alone has to settle it.
            let card = format!(
                r#"{{"gene":"BRCA2","variant":"chr13:32330004 {r}>{a}","genotype":"het"}}"#
            );
            let b = listed_run(
                &format!("confirm-{name}-{gene}"),
                &record.replacen(from, to, 1),
                &card,
            );
            let found: Vec<_> = facts(&b)
                .iter()
                .filter(|f| st(f, &["gene"]) == gene)
                .collect();
            let [f] = found[..] else {
                panic!("{name} {gene}: {:?}", facts(&b))
            };
            let want = if name == "sound" {
                (sure, "high")
            } else {
                ("monogenic_pathogenic", "medium")
            };
            assert_eq!(
                (st(f, &["category"]), st(f, &["confidence", "level"])),
                want,
                "{name} {gene}"
            );
            let basis = st(f, &["confidence", "basis"]);
            assert!(basis.contains(why), "{name} {gene}: {basis}");
            assert_eq!(
                st(f, &["summary"]).contains("not counted as a secondary finding"),
                name != "sound" && gene == "BRCA2",
                "{name} {gene}"
            );
            let summary = st(f, &["summary"]);
            let reason = match name {
                "sound" => {
                    let original = if gene == "CFTR" {
                        "ClinVar lists a pathogenic CFTR variant (het), reviewed at 2 stars. Confirm the research result with clinical testing. It is listed for Cystic fibrosis. Ask a genetic counsellor about reproductive risk and whether testing a partner would help."
                    } else {
                        "Pathogenic BRCA2 variant (het), a gene on the ACMG secondary-findings list v3.3. ClinVar review: 2 stars. A result from research-grade sequencing: a clinical test confirms it."
                    };
                    assert_eq!(summary, original);
                    continue;
                }
                "low-gq" => "genotype quality (GQ 12)",
                "low-dp" => "read depth (DP 4)",
                "marked" => "low-confidence",
                "flagged" | "prose" => "different copies of the gene",
                _ => why,
            };
            assert_eq!(
                summary.matches(reason).count(),
                1,
                "{name} {gene}: {summary}"
            );
            let recessive = gene == "CFTR";
            if recessive && matches!(name, "flagged" | "prose") {
                assert_unresolved_phase_summary(summary);
            } else if recessive {
                assert_unclear_genotype_summary(summary);
            } else {
                assert!(
                    !summary.contains("one changed copy alone"),
                    "{name} {gene}: {summary}"
                );
                assert!(
                    !summary.contains("whether one or both copies"),
                    "{name} {gene}: {summary}"
                );
                assert!(
                    !summary.contains("If the variants are on different copies"),
                    "{name} {gene}: {summary}"
                );
            }
            if recessive {
                assert!(summary.contains("recessive"), "{summary}");
                assert!(
                    summary.contains("not exported as a carrier finding"),
                    "{summary}"
                );
            }
        }
    }
}

#[test]
fn failed_filters_explain_recessive_calls_without_dismissing_dominant_risk() {
    for (gene, chrom, pos, condition) in [
        ("PAH", "chr12", 102_840_004, "Phenylketonuria"),
        ("HBB", "chr11", 5_227_004, "Hb SS disease"),
    ] {
        let record = named(&hit(chrom, pos, gene, "het", "Pathogenic", 2, None), condition)
            .replace(r#""low_confidence":false"#, r#""low_confidence":true,"call_doubt":"the caller failed this genotype (FORMAT/FT LowGQ)""#);
        let (b, _) = run(&format!("filtered-{gene}"), &clinvar(&record));
        let f = fact(&b, "monogenic_pathogenic", gene)[0];
        let summary = st(f, &["summary"]);
        assert_eq!(summary.matches("FORMAT/FT LowGQ").count(), 1, "{summary}");
        assert_eq!(
            summary.matches("not exported as a carrier finding").count(),
            1,
            "{summary}"
        );
        if gene == "PAH" {
            assert_unclear_genotype_summary(summary);
        } else {
            assert!(!summary.contains("whether one or both copies"), "{summary}");
        }
        assert_eq!(
            summary.contains("One changed copy of HBB"),
            gene == "HBB",
            "{summary}"
        );
    }
}

/// The export counts the rows of the ACMG card that the report counts.
#[test]
fn a_row_the_acmg_card_does_not_count_is_no_counted_fact() {
    let (r, a) = snv(32_330_004);
    let record = named(
        &hit("chr13", 32_330_004, "BRCA2", "het", "Pathogenic", 2, None),
        "Hereditary breast ovarian cancer syndrome",
    );
    for (name, fields, counted) in [
        (
            "counted",
            r#""genotype":"het","low_confidence":false"#,
            true,
        ),
        ("low", r#""genotype":"het","low_confidence":true"#, false),
        ("unknown", r#""genotype":"unknown""#, false),
        (
            "rule",
            r#""genotype":"het","rule_condition":"two variants are needed""#,
            false,
        ),
    ] {
        let card = format!(r#"{{"gene":"BRCA2","variant":"chr13:32330004 {r}>{a}",{fields}}}"#);
        let b = listed_run(&format!("card-{name}"), &record, &card);
        let of = |category| fact(&b, category, "BRCA2").len();
        assert_eq!(
            (of("acmg_sf"), of("monogenic_pathogenic")),
            if counted { (1, 0) } else { (0, 1) },
            "{name}: {:?}",
            facts(&b)
        );
    }
}

/// BRIP1 and PROS1 have a dominant or semidominant condition, and one changed
/// copy of the others has a reported risk of its own.
#[test]
fn one_copy_of_a_gene_with_a_known_risk_is_no_carrier_fact() {
    let (dominant, risk) = (
        "can cause a dominant condition",
        "has been linked to a health risk of its own",
    );
    for (gene, chrom, pos, condition, why) in [
        ("BRIP1", "chr17", 61_716_052, "Fanconi anemia", dominant),
        ("PROS1", "chr3", 93_900_004, "", dominant),
        ("MBD4", "chr3", 129_435_004, "", risk),
        (
            "NBN",
            "chr8",
            89_950_004,
            "Nijmegen breakage syndrome",
            risk,
        ),
        (
            "CASQ2",
            "chr1",
            115_710_004,
            "Catecholaminergic polymorphic ventricular tachycardia 2",
            risk,
        ),
    ] {
        for spelled in [gene.to_owned(), format!(" {} ", gene.to_lowercase())] {
            let record = named(
                &hit(chrom, pos, &spelled, "het", "Pathogenic", 2, None),
                condition,
            );
            let (b, _) = run(&format!("one-copy-{gene}"), &clinvar(&record));
            assert!(fact(&b, "carrier", gene).is_empty(), "{:?}", facts(&b));
            let found = fact(&b, "monogenic_pathogenic", gene);
            assert_eq!(found.len(), 1, "{spelled:?}: {:?}", facts(&b));
            let said = st(found[0], &["summary"]);
            assert!(
                said.contains(&format!(
                    "One changed copy of {gene} {why}, so this is not exported as a carrier finding"
                )),
                "{said}"
            );
        }
    }
}

/// An overlap counts in any spelling, and for an X-linked gene too.
#[test]
fn an_overlapping_gene_counts_however_it_is_spelled() {
    for (chrom, pos, genes, gene, other) in [
        ("chr17", 68_540_000, "prkar1a,FAM20A", "FAM20A", "PRKAR1A"),
        ("chr3", 48_466_700, "ATRIP|trex1", "ATRIP", "TREX1"),
        ("chrX", 154_543_000, "G6PD,IKBKG", "G6PD", "IKBKG"),
        ("chrX", 154_543_000, "g6pd|ikbkg", "G6PD", "IKBKG"),
    ] {
        let record = hit(chrom, pos, genes, "het", "Pathogenic", 2, None);
        let (b, _) = run("overlap-spelling", &clinvar(&record));
        assert!(fact(&b, "carrier", gene).is_empty(), "{:?}", facts(&b));
        let found = fact(&b, "monogenic_pathogenic", gene);
        assert_eq!(found.len(), 1, "{genes}: {:?}", facts(&b));
        let said = st(found[0], &["summary"]);
        assert!(
            said.contains(&format!("one changed copy of {other} can cause")),
            "{genes}: {said}"
        );
    }
}

/// p.Arg75Trp by its rsID, at a site that is not its own, beside a recessive
/// name and beside both names.
#[test]
fn gjb2_arg75trp_by_its_rsid_is_no_carrier_fact() {
    let recessive = "Autosomal recessive nonsyndromic hearing loss 1A";
    let mixed = format!("Palmoplantar keratoderma-deafness syndrome / {recessive}");
    let unmarked = panels_with("gjb2-rsid", |l| match l.strip_prefix("GJB2\t") {
        Some(_) => format!("{}\t.", l.rsplit_once('\t').unwrap().0),
        None => l.to_owned(),
    });
    let other = hit("chr13", 20_189_400, "GJB2", "het", "Pathogenic", 2, None);
    let named_by_rsid = other.replace("rs99920189400", "rs104894402");
    assert_ne!(other, named_by_rsid);
    for (record, category) in [(named_by_rsid, "monogenic_pathogenic"), (other, "carrier")] {
        for condition in [recessive, &mixed] {
            let dir = folder("gjb2-rsid", &clinvar(&named(&record, condition)));
            let b = build(SAMPLE, &dir, &unmarked, &mut genome()).unwrap();
            assert_eq!(
                fact(&b, category, "GJB2").len(),
                1,
                "{condition}: {:?}",
                facts(&b)
            );
        }
    }
}

fn with_scope(name: &str, scope: &str) -> Built {
    scoped_screen(
        name,
        scope,
        r#""clinvar":{"state":"ok","data":{"count":0,"hits":[]}}"#,
    )
}

fn scoped_screen(name: &str, scope: &str, screen: &str) -> Built {
    let dir = folder(name, &swap("clinvar", screen));
    let path = dir.join("summary.json");
    let data =
        std::fs::read_to_string(&path)
            .unwrap()
            .replacen('{', &format!(r#"{{"scope":{scope},"#), 1);
    std::fs::write(path, data).unwrap();
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

#[test]
fn saved_catalogue_controls_gene_assessment_and_mean_depth_note() {
    use og_facts::build::{GapReason, GeneAssessment, gene_assessment};
    use og_summary::collect::sections::{Callability, Data, read_catalog};

    let assets = repo().join("assets");
    let mut catalog = read_catalog(assets.to_str().unwrap()).unwrap();
    let total = hard_genes();
    let dir = folder("saved-catalogue", &full_sections());
    let table = dir.join("depth.tsv");
    // Generate the saved IDs via the real collector, including genes on
    // chromosomes absent from this table. Order does not change membership.
    let collect = |rows: &[og_summary::collect::sections::CatalogRow]| {
        let mut data = String::from("#chrom\tstart\tend\tregion\t10X\n");
        for row in rows.iter().filter(|r| r.chrom == "chr10" && r.start != ".") {
            data.push_str(&format!("chr10\t0\t100\t{}\t100\n", row.gene));
        }
        std::fs::write(&table, data).unwrap();
        let call = Callability::read(rows, table.to_str().unwrap()).unwrap();
        st(&Data::Callability(call).to_json(), &["catalog_id"]).to_owned()
    };
    let current = collect(&catalog);
    assert!(!current.is_empty());
    catalog.reverse();
    assert_eq!(current, collect(&catalog));
    catalog.iter_mut().find(|r| r.gene == "PTEN").unwrap().gene = "OTHER".into();
    let other = collect(&catalog);
    assert_ne!(current, other);

    for (case, fields, measured) in [
        (
            "match",
            format!(r#""catalog_genes":{total},"catalog_id":"{current}""#),
            true,
        ),
        (
            "replacement",
            format!(r#""catalog_genes":{total},"catalog_id":"{other}""#),
            false,
        ),
        (
            "malformed",
            format!(r#""catalog_genes":{total},"catalog_id":null"#),
            false,
        ),
        ("legacy", format!(r#""catalog_genes":{total}"#), true),
        ("older", format!(r#""catalog_genes":{}"#, total - 1), false),
        (
            "no-y",
            format!(
                r#""catalog_genes":{},"no_y_chromosome":["SRY"],"catalog_id":"{current}""#,
                total - 1
            ),
            true,
        ),
    ] {
        let section =
            format!(r#""callability":{{"state":"ok","data":{{{fields},"not_read":[]}}}}"#);
        let dir = folder(&format!("catalogue-{case}"), &swap("callability", &section));
        let path = dir.join("summary.json");
        let data = std::fs::read_to_string(&path).unwrap().replacen(
            '{',
            r#"{"scope":{"autosomes":["chr10"],"chrx":false,"intervals":null,"partial":true},"#,
            1,
        );
        let verdict = gene_assessment(&json::loads(&data).unwrap(), "PTEN");
        if measured {
            assert!(matches!(verdict, GeneAssessment::Assessed(_)), "{case}");
        } else {
            assert!(
                matches!(verdict, GeneAssessment::Partial(GapReason::NotMeasured)),
                "{case}"
            );
        }
        std::fs::write(path, data).unwrap();
        let built = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        let row = coverage(&built, "PTEN")[0];
        assert_eq!(st(row, &["state"]), "assessed", "{case}");
        assert_eq!(
            st(row, &["note"]).contains("assessed on mean depth only"),
            !measured,
            "{case}: {row:?}"
        );
    }
}

#[test]
fn empty_scope_only_excludes_a_gene_if_the_clinvar_screen_ran() {
    let scope = r#"{"autosomes":[],"chrx":false,"partial":true,"intervals":null}"#;
    let missing = scoped_screen("empty-missing", scope, "");
    let unreadable = scoped_screen(
        "empty-unreadable",
        scope,
        r#""clinvar":{"state":"unreadable"}"#,
    );
    let ran = with_scope("empty-ran", scope);
    assert_eq!(
        covered(&missing, "BRCA2"),
        (
            "not_assessed",
            "not_run",
            "the ClinVar screen (step 06) did not run"
        )
    );
    assert!(covered(&unreadable, "BRCA2").2.contains("unreadable"));
    assert!(covered(&ran, "BRCA2").2.contains("outside_scope"));
}

#[test]
fn scope_intersects_called_chromosomes_and_gene_spans() {
    let b = with_scope(
        "slice",
        r#"{"autosomes":["chr20"],"chrx":false,"intervals":null,"partial":true}"#,
    );
    for gene in ["BRCA2", "MLH1", "GJB2", "ABCD1", "ACVRL1"] {
        let row = coverage(&b, gene)[0];
        assert_eq!(st(row, &["state"]), "not_assessed", "{gene} {row:?}");
        assert!(st(row, &["note"]).contains("outside"), "{row:?}");
    }
    let p = panels();
    let span = &p.carrier_gene("BRCA2").unwrap().span;
    let (start, end) = (span.start, span.end);
    for (i, (range, want)) in [
        (format!("chr13:{start}-{end}"), "assessed"),
        (format!("13:{start}-{start}"), "partial"),
        (format!("chr13:1-{}", start - 1), "not_assessed"),
        (
            format!("chr13:1-{start} chr13:{}-{end}", start + 1),
            "assessed",
        ),
        (
            format!("chr13:1-{start} chr13:{}-{end}", start + 2),
            "partial",
        ),
        ("regions.bed".to_owned(), "partial"),
        ("chr13:10-1".to_owned(), "partial"),
        ("chr13:1-10 junk".to_owned(), "partial"),
    ]
    .into_iter()
    .enumerate()
    {
        let b = with_scope(
            &format!("range-{i}"),
            &format!(
                r#"{{"autosomes":["chr13"],"chrx":false,"intervals":"{range}","partial":true}}"#
            ),
        );
        let row = coverage(&b, "BRCA2")[0];
        assert_eq!(st(row, &["state"]), want, "{range} {row:?}");
    }
}

#[test]
fn unreadable_is_distinct_from_not_run_in_ownhealth_v1() {
    let schema = json::loads(
        &std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap(),
    )
    .unwrap();
    for (key, gene) in [
        ("clinvar", "BRCA1"),
        ("coverage", "BRCA1"),
        ("callability", "BRCA1"),
        ("prs", "prs"),
        ("cpic", "CYP2C19"),
        ("hla", "HLA-A"),
    ] {
        let (b, _) = run(
            &format!("unreadable-{key}"),
            &swap(key, &format!(r#""{key}":{{"state":"unreadable"}}"#)),
        );
        let row = coverage(&b, gene)[0];
        assert_ne!(st(row, &["reason"]), "not_run", "{key}: {row:?}");
        assert_eq!(st(row, &["reason"]), "other", "{key}: {row:?}");
        assert!(st(row, &["note"]).contains("unreadable"), "{key}: {row:?}");
        assert!(
            b.warnings
                .iter()
                .any(|w| w.contains(key) && w.contains("unreadable"))
        );
        assert!(
            og_dev::schema::validate(&schema, &b.doc)
                .unwrap()
                .is_empty()
        );
    }
}

#[test]
fn only_the_checked_gene_verdict_can_write_assessed() {
    let source = include_str!("../src/build/coverage.rs");
    let writes: Vec<_> = source
        .lines()
        .map(str::trim)
        .filter(|line| !line.starts_with("//") && line.contains(r#""assessed""#))
        // Existing rows may be compared to the wire value when combining panels.
        .filter(|line| !line.contains(r#"Some("assessed""#))
        .collect();
    assert_eq!(writes, [r#"Self::Assessed(_) => "assessed","#]);
}

#[test]
fn review_export_keeps_the_catalogues_mixed_case_gene_symbol() {
    let (b, _) = run(
        "mixed-case",
        &swap(
            "callability",
            r#""callability":{"state":"ok","data":{"not_read":[{"gene":"C2orf78","share":0.0,"status":"not read"}]}}"#,
        ),
    );
    assert_eq!(coverage(&b, "C2orf78").len(), 1);
    assert!(coverage(&b, "C2ORF78").is_empty());
}

#[test]
fn review_called_autosomes_without_x_preserve_autosomal_evidence() {
    let names = (1..=22)
        .map(|n| format!(r#""chr{n}""#))
        .collect::<Vec<_>>()
        .join(",");
    let scope =
        format!(r#"{{"autosomes":[{names}],"chrx":false,"partial":false,"intervals":null}}"#);
    let b = with_scope("no-x", &scope);
    for gene in ["GLA", "OTC", "ABCD1"] {
        let row = coverage(&b, gene)[0];
        assert_eq!(st(row, &["state"]), "not_assessed", "{gene}");
        assert!(st(row, &["note"]).contains("outside_scope"));
    }
    assert_eq!(st(coverage(&b, "BRCA2")[0], &["state"]), "assessed");
}

#[test]
fn withheld_percentiles_explain_the_gap_in_panel_coverage() {
    let scores = r#""prs":{"state":"ok","source":"prs/x.tsv","data":{"scores":[
        {"pgs_id":"PGS000018","condition":"Coronary artery disease","percentile":"NA",
         "group":"EUR","matched":9500,"total":10000,"evaluated_in":["EUR"],
         "percentile_note":"percentile withheld: genotypes list variants only"}
    ]}}"#;
    let (b, _) = run("prs-withheld", &swap("prs", scores));
    assert!(!facts(&b).iter().any(|f| st(f, &["category"]) == "prs"));
    let rows = coverage(&b, "prs");
    assert_eq!(rows.len(), 1);
    let row = rows[0];
    assert_eq!(st(row, &["scope"]), "panel");
    assert_eq!(st(row, &["state"]), "not_assessed");
    assert_eq!(st(row, &["reason"]), "other");
    assert!(st(row, &["note"]).contains("percentile withheld: genotypes list variants only"));
}

#[test]
fn prs_confidence_tests_90_before_rounding_and_formats_percentile_like_render() {
    let scores = r#""prs":{"state":"ok","source":"prs/x.tsv","data":{"scores":[
        {"pgs_id":"PGS000018","condition":"Coronary artery disease","percentile":99.97,"group":"EUR","matched":8996,"total":10000,"evaluated_in":["EUR"]},
        {"pgs_id":"PGS000019","condition":"Type 2 diabetes","percentile":0.4,"group":"EUR","matched":9000,"total":10000,"evaluated_in":["EUR"]},
        {"pgs_id":"PGS000020","condition":"Breast cancer","percentile":74.6,"group":"EUR","matched":9500,"total":10000,"evaluated_in":["EUR"]}
    ]}}"#;
    let (b, _) = run("prs-rounding-fmt", &swap("prs", scores));
    assert!(coverage(&b, "prs").is_empty());
    let by_id = |id: &str| {
        facts(&b)
            .iter()
            .find(|f| st(f, &["category"]) == "prs" && st(f, &["value", "pgs_id"]) == id)
            .unwrap()
    };
    let f18 = by_id("PGS000018");
    // 8996/10000 = 89.96% < 90% => must stay low, never promoted to medium by rounding to 90.0%!
    assert_eq!(st(f18, &["confidence", "level"]), "low", "{f18:?}");
    assert!(
        st(f18, &["summary"]).contains("in the top 1% of"),
        "99.97 must read as in the top 1%: {:?}",
        st(f18, &["summary"])
    );
    assert!(
        !st(f18, &["summary"]).contains("99.97%"),
        "{:?}",
        st(f18, &["summary"])
    );

    let f19 = by_id("PGS000019");
    assert_eq!(st(f19, &["confidence", "level"]), "medium");
    assert!(
        st(f19, &["summary"]).contains("in the lowest 1% of"),
        "0.4 must read as in the lowest 1%: {:?}",
        st(f19, &["summary"])
    );

    let f20 = by_id("PGS000020");
    assert!(
        st(f20, &["summary"]).contains("75%"),
        "74.6 must format as 75%: {:?}",
        st(f20, &["summary"])
    );
}

/// `sections` with the rows of step 27's gene table replaced by `rows`.
fn with_cpic_rows(sections: &str, rows: &str) -> String {
    let start = sections.find(r#""cpic":{"#).expect("the cpic section");
    let key = r#""genes":["#;
    let open = start + sections[start..].find(key).expect("its gene rows") + key.len();
    let close = open + sections[open..].find("]}}").expect("the end of the rows");
    format!("{}{rows}{}", &sections[..open], &sections[close..])
}

/// One gene of a joint recommendation, as PharmCAT reports it and step 27
/// saves it.
#[derive(Clone, Copy)]
struct PairGene {
    gene: &'static str,
    label: &'static str,
    phenotype: &'static str,
    /// Another diplotype of the gene, with another phenotype.
    other: (&'static str, &'static str),
    /// A call step 36 hands to PharmCAT. CYP2D6 here: the HLA genes have no
    /// PGx fact of their own, and their checks have their own tests.
    outside: bool,
}

const fn pair_gene(
    gene: &'static str,
    label: &'static str,
    phenotype: &'static str,
    other: (&'static str, &'static str),
) -> PairGene {
    PairGene {
        gene,
        label,
        phenotype,
        other,
        outside: false,
    }
}

const NM: &str = "Normal Metabolizer";
const IM: &str = "Intermediate Metabolizer";
const PAIR_CYP2C9: PairGene = pair_gene("CYP2C9", "*1/*1", NM, ("*1/*3", IM));
const PAIR_CYP2C19: PairGene = pair_gene("CYP2C19", "*38/*38", NM, ("*1/*2", IM));
const PAIR_SLCO1B1: PairGene = pair_gene(
    "SLCO1B1",
    "*1/*1",
    "Normal Function",
    ("*1/*5", "Decreased Function"),
);
const CPIC_SOURCE: &str = "CPIC Guideline Annotation";
const FDA_SOURCE: &str = "FDA Label Annotation";

/// The pairs of genes the checked-in PharmCAT reports give a joint
/// recommendation for, with a drug of each and the source that has it,
/// less CYP2C9 with HLA-B (`phenytoin_export`: an HLA gene's call is checked
/// against the HLA summary). The og-pgx test
/// `the_pairs_are_those_of_the_checked_in_reports` keeps the list of pairs
/// whole.
const EXPORT_PAIRS: [(&str, &str, PairGene, PairGene); 7] = [
    (
        "amitriptyline",
        CPIC_SOURCE,
        PAIR_CYP2C19,
        PairGene {
            outside: true,
            ..pair_gene("CYP2D6", "*1/*1", NM, ("*1/*4", IM))
        },
    ),
    (
        "azathioprine",
        CPIC_SOURCE,
        pair_gene("NUDT15", "*1/*1", NM, ("*1/*2", IM)),
        pair_gene("TPMT", "*1/*1", NM, ("*1/*3A", IM)),
    ),
    (
        "desflurane",
        CPIC_SOURCE,
        pair_gene(
            "CACNA1S",
            "Reference/Reference",
            "Uncertain Susceptibility",
            (
                "Reference/c.520C>T",
                "Malignant Hyperthermia Susceptibility",
            ),
        ),
        pair_gene(
            "RYR1",
            "Reference/Reference",
            "Uncertain Susceptibility",
            (
                "Reference/c.1840C>T",
                "Malignant Hyperthermia Susceptibility",
            ),
        ),
    ),
    ("fluvastatin", CPIC_SOURCE, PAIR_CYP2C9, PAIR_SLCO1B1),
    (
        "rosuvastatin",
        CPIC_SOURCE,
        pair_gene(
            "ABCG2",
            "rs2231142 reference (G)/rs2231142 reference (G)",
            "Normal Function",
            (
                "rs2231142 reference (G)/rs2231142 variant (T)",
                "Decreased Function",
            ),
        ),
        PAIR_SLCO1B1,
    ),
    (
        "sertraline",
        CPIC_SOURCE,
        pair_gene("CYP2B6", "*1/*1", NM, ("*1/*6", IM)),
        PAIR_CYP2C19,
    ),
    (
        "warfarin",
        FDA_SOURCE,
        PAIR_CYP2C9,
        pair_gene(
            "VKORC1",
            "rs9923231 reference (C)/rs9923231 reference (C)",
            "-1639 GG",
            ("rs9923231 reference (C)/rs9923231 variant (T)", "-1639 AG"),
        ),
    ),
];

/// What is wrong with one gene of a pair, and in which input.
#[derive(Clone, Copy, PartialEq, Debug)]
enum PairFault {
    // PharmCAT's report (step 07).
    Dropped,
    NoResult,
    Unread,
    TwoResults,
    AnotherGenotype,
    /// The joint annotation lists the gene's diplotype with another
    /// diplotype of the other gene, and the other gene's diplotype in a
    /// genotype that leaves the gene out.
    PartialGenotype,
    /// The joint annotation's genotype names the gene with no result.
    UnknownGenotype,
    /// The report holds a second entry of the gene that differs from the
    /// first: PharmCAT's own call beside the outside call of a gene handed
    /// over, another diplotype for any other gene.
    TwoEntries,
    /// The same two entries, the second one first.
    TwoEntriesReversed,
    /// The joint annotation depends on the gene (it has an implication for
    /// it) and gives no genotype and no phenotype of it.
    UncheckableDependency,
    /// The joint annotation has an implication for the gene, and names it
    /// in no genotype and in no phenotype (the key is not there).
    OmittedDependency,
    /// The same annotation, and PharmCAT gives the gene no result.
    OmittedDependencyNoResult,
    /// The report holds a second entry of the gene with an empty diplotype
    /// list: the gene has no call there.
    EmptyEntry,
    /// The same two entries, the empty one first.
    EmptyEntryReversed,
    /// The same, with `null` for the empty entry's diplotype list.
    NullEntry,
    /// The same two entries, the `null` one first.
    NullEntryReversed,
    /// The report names the gene a second time with `null` in place of an
    /// entry: the gene is named there with no result.
    NamedNull,
    /// The same, the `null` first.
    NamedNullReversed,
    /// The second entry, with an empty diplotype list, names the gene with
    /// spaces around it.
    SpacedEmptyEntry,
    /// The same two entries, the empty one first.
    SpacedEmptyEntryReversed,
    /// The second entry names the gene with spaces around it and holds no
    /// diplotype list, but another object (`metadata`), as a guidance
    /// source of the 2.x layout does.
    NestedEmptyEntry,
    /// The same two entries, the one with no result first.
    NestedEmptyEntryReversed,
    /// Not a fault: no genotype of the joint annotation names the gene, so
    /// only the annotation's phenotype speaks for it.
    PhenotypeOnly,
    // The gene's row in the saved summary (step 27's table).
    RowAbsent,
    RowNotCalled,
    RowAmbiguous,
    RowIncomplete,
    RowUnreadMark,
    RowAnotherDiplotype,
    /// The row holds the report's diplotype with another phenotype.
    RowAnotherPhenotype,
    /// The same row, under a joint annotation that names the gene by its
    /// phenotype alone ([`PairFault::PhenotypeOnly`]).
    RowAnotherPhenotypeOnly,
    /// A complete row and then an incomplete one of the gene.
    RowTwoRows,
    /// The incomplete row and then the complete one.
    RowTwoRowsReversed,
    // The source PharmCAT's report gives for the call of a gene handed over.
    /// `NONE` beside a called diplotype.
    SourceNone,
    /// No `callSource` at all.
    SourceMissing,
    /// A value that is not `MATCHER` or `OUTSIDE`.
    SourceUnknown,
    /// Not a fault: `OUTSIDE` with a space after it.
    OutsideSpaced,
    /// Not a fault: `outside` in lower case.
    OutsideLower,
    /// `OUTSIDE ` while step 36's table withholds the gene.
    OutsideSpacedTableWithheld,
    /// `outside` while step 36's table withholds the gene.
    OutsideLowerTableWithheld,
    // Step 36's table as it is now, for a gene handed to PharmCAT.
    TableWithheld,
    TableAnotherCall,
    TableNoRow,
    TableMissing,
    TablePassedThenWithheld,
    TableWithheldThenPassed,
    /// The withheld row names the gene with a space after it.
    TablePassedThenWithheldSpaced,
    TableWithheldSpacedThenPassed,
    TableTwoPassed,
    TableTwoPassedReversed,
    /// The saved summary has step 36 withholding the gene.
    SavedWithheld,
}

impl PairFault {
    /// PharmCAT gives the gene no result.
    fn no_result(self) -> bool {
        matches!(self, Self::NoResult | Self::OmittedDependencyNoResult)
    }

    /// The joint annotation has an implication for the gene and nothing to
    /// check the gene's call against.
    fn implied_only(self) -> bool {
        matches!(
            self,
            Self::UncheckableDependency | Self::OmittedDependency | Self::OmittedDependencyNoResult
        )
    }
}

const REPORT_FAULTS: [PairFault; 22] = [
    PairFault::Dropped,
    PairFault::NoResult,
    PairFault::Unread,
    PairFault::TwoResults,
    PairFault::AnotherGenotype,
    PairFault::PartialGenotype,
    PairFault::UnknownGenotype,
    PairFault::TwoEntries,
    PairFault::TwoEntriesReversed,
    PairFault::UncheckableDependency,
    PairFault::OmittedDependency,
    PairFault::OmittedDependencyNoResult,
    PairFault::EmptyEntry,
    PairFault::EmptyEntryReversed,
    PairFault::NullEntry,
    PairFault::NullEntryReversed,
    PairFault::NamedNull,
    PairFault::NamedNullReversed,
    PairFault::SpacedEmptyEntry,
    PairFault::SpacedEmptyEntryReversed,
    PairFault::NestedEmptyEntry,
    PairFault::NestedEmptyEntryReversed,
];
const SAVED_FAULTS: [PairFault; 10] = [
    PairFault::RowAbsent,
    PairFault::RowNotCalled,
    PairFault::RowAmbiguous,
    PairFault::RowIncomplete,
    PairFault::RowUnreadMark,
    PairFault::RowAnotherDiplotype,
    PairFault::RowAnotherPhenotype,
    PairFault::RowAnotherPhenotypeOnly,
    PairFault::RowTwoRows,
    PairFault::RowTwoRowsReversed,
];
const TABLE_FAULTS: [PairFault; 16] = [
    PairFault::SourceNone,
    PairFault::SourceMissing,
    PairFault::SourceUnknown,
    PairFault::OutsideSpacedTableWithheld,
    PairFault::OutsideLowerTableWithheld,
    PairFault::TableWithheld,
    PairFault::TableAnotherCall,
    PairFault::TableNoRow,
    PairFault::TableMissing,
    PairFault::TablePassedThenWithheld,
    PairFault::TableWithheldThenPassed,
    PairFault::TablePassedThenWithheldSpaced,
    PairFault::TableWithheldSpacedThenPassed,
    PairFault::TableTwoPassed,
    PairFault::TableTwoPassedReversed,
    PairFault::SavedWithheld,
];

fn pair_joint_words(sides: &[PairGene; 2]) -> String {
    format!(
        "Synthetic joint recommendation for {} and {}.",
        sides[0].gene, sides[1].gene
    )
}

fn pair_alone(g: &PairGene) -> (String, String, String) {
    (
        g.gene.to_owned(),
        format!("only{}", g.gene.to_lowercase()),
        format!("Synthetic recommendation for {} alone.", g.gene),
    )
}

/// The export of a sample whose PharmCAT report holds the two genes, the
/// joint recommendation of `drug` under `source`, and a CPIC recommendation
/// for each gene alone; `fault` is what is wrong with one gene, and
/// `swapped` puts the second gene first in every input.
fn pair_export(
    name: &str,
    drug: &str,
    source: &str,
    sides: [PairGene; 2],
    fault: Option<(usize, PairFault)>,
    swapped: bool,
) -> Built {
    use PairFault as F;
    let fault_of = |i: usize| fault.filter(|(at, _)| *at == i).map(|(_, f)| f);
    let order: [usize; 2] = if swapped { [1, 0] } else { [0, 1] };
    let rows: Vec<String> = order
        .iter()
        .filter_map(|i| {
            let g = &sides[*i];
            let row = |diplotype: &str, phenotype: &str, status: &str| {
                format!(
                    r#"{{"gene":"{}","diplotype":"{diplotype}","phenotype":"{phenotype}","status":"{status}"}}"#,
                    g.gene
                )
            };
            let mark = format!("{} [incomplete: positions not read: rs7]", g.phenotype);
            Some(match fault_of(*i) {
                Some(F::RowAbsent) => return None,
                Some(F::RowNotCalled) => row("Unknown/Unknown", "No Result", "not called"),
                Some(F::RowAmbiguous) => row(
                    &format!("{} (1 of 2 possible)", g.label),
                    &format!("ambiguous: one of {}, {}", g.phenotype, g.other.1),
                    "ambiguous",
                ),
                Some(F::RowIncomplete) => row(g.label, &mark, "incomplete"),
                Some(F::RowUnreadMark) => row(g.label, &mark, "non-normal"),
                Some(F::RowAnotherDiplotype) => row(g.other.0, g.other.1, "non-normal"),
                Some(F::RowAnotherPhenotype | F::RowAnotherPhenotypeOnly) => {
                    row(g.label, g.other.1, "non-normal")
                }
                Some(F::RowTwoRows) => format!(
                    "{},{}",
                    row(g.label, g.phenotype, "normal"),
                    row(g.label, &mark, "incomplete")
                ),
                Some(F::RowTwoRowsReversed) => format!(
                    "{},{}",
                    row(g.label, &mark, "incomplete"),
                    row(g.label, g.phenotype, "normal")
                ),
                _ => row(g.label, g.phenotype, "normal"),
            })
        })
        .collect();
    let sections = with_cpic_rows(&full_sections(), &rows.join(","));
    // CYP2D6 handed to PharmCAT: the saved agreement and step 36's table.
    let handed = sides.iter().position(|g| g.outside);
    let handed_fault = handed.and_then(fault_of);
    let cyp2d6 = match handed {
        Some(i) => {
            assert_eq!((sides[i].gene, sides[i].label), ("CYP2D6", "*1/*1"));
            cyp2d6_agreed(handed_fault != Some(F::SavedWithheld))
        }
        None => CYP2D6_PROBABLE.to_owned(),
    };
    let dir = folder_with(name, &sections, &cyp2d6);
    if let Some(i) = handed {
        let g = &sides[i];
        let row = |result: &str, passed: &str| {
            format!(
                "{}\t{result}\t{passed}\tpypgx and Cyrius\tpypgx, Cyrius",
                g.gene
            )
        };
        let passed = row(g.label, "yes");
        let withheld = row("indeterminate", "no");
        let withheld_spaced = withheld.replacen(g.gene, &format!("{} ", g.gene), 1);
        let another = row(g.other.0, "yes");
        let rows: Option<Vec<String>> = match handed_fault {
            Some(
                F::TableWithheld | F::OutsideSpacedTableWithheld | F::OutsideLowerTableWithheld,
            ) => Some(vec![withheld]),
            Some(F::TableAnotherCall) => Some(vec![another]),
            Some(F::TableNoRow) => Some(vec![
                "HLA-A\t*01:01/*02:01\tyes\tT1K (step 08)\tT1K".to_owned(),
            ]),
            Some(F::TableMissing) => None,
            Some(F::TablePassedThenWithheld) => Some(vec![passed, withheld]),
            Some(F::TableWithheldThenPassed) => Some(vec![withheld, passed]),
            Some(F::TablePassedThenWithheldSpaced) => Some(vec![passed, withheld_spaced]),
            Some(F::TableWithheldSpacedThenPassed) => Some(vec![withheld_spaced, passed]),
            Some(F::TableTwoPassed) => Some(vec![passed, another]),
            Some(F::TableTwoPassedReversed) => Some(vec![another, passed]),
            _ => Some(vec![passed]),
        };
        if let Some(rows) = rows {
            let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
            step36_rows(&dir, &rows);
        }
    }
    let dip = |label: &str, phenotype: &str| {
        format!(r#"{{"label":"{label}","phenotypes":["{phenotype}"]}}"#)
    };
    let gene_json = |i: usize| -> Option<String> {
        let g = &sides[i];
        let f = fault_of(i);
        if f == Some(F::Dropped) {
            return None;
        }
        let dips = match f {
            Some(f) if f.no_result() => r#"{"label":"Unknown/Unknown","phenotypes":[]}"#.to_owned(),
            Some(F::TwoResults) => format!(
                "{},{}",
                dip(g.label, g.phenotype),
                dip(g.other.0, g.other.1)
            ),
            Some(F::AnotherGenotype) => dip(g.other.0, g.other.1),
            _ => dip(g.label, g.phenotype),
        };
        let call_source = match (f, g.outside) {
            (Some(F::NoResult | F::OmittedDependencyNoResult | F::SourceNone), _) => "NONE",
            (Some(F::SourceUnknown), _) => "INFERRED",
            (Some(F::OutsideSpaced | F::OutsideSpacedTableWithheld), _) => "OUTSIDE ",
            (Some(F::OutsideLower | F::OutsideLowerTableWithheld), _) => "outside",
            (_, true) => "OUTSIDE",
            (_, false) => "MATCHER",
        };
        let call_source = if f == Some(F::SourceMissing) {
            String::new()
        } else {
            format!(r#""callSource":"{call_source}","#)
        };
        let variants = if f == Some(F::Unread) {
            r#","variants":[{"position":7,"dbSnpId":"rs7","call":null,"alleles":["*99"]}]"#
        } else {
            ""
        };
        Some(format!(
            r#""{}":{{{call_source}"sourceDiplotypes":[{dips}]{variants}}}"#,
            g.gene
        ))
    };
    let mut genes: Vec<String> = order.iter().filter_map(|i| gene_json(*i)).collect();
    // A second entry of the gene, in a section of its own (the layout that
    // lists the genes of each guidance source), after the first entry or
    // before it.
    if let Some((x, at @ (F::TwoEntries | F::TwoEntriesReversed))) = fault {
        let g = &sides[x];
        let second = if g.outside {
            dip(g.label, g.phenotype)
        } else {
            dip(g.other.0, g.other.1)
        };
        let section = format!(
            r#""DPWG":{{"{}":{{"callSource":"MATCHER","sourceDiplotypes":[{second}]}}}}"#,
            g.gene
        );
        if at == F::TwoEntries {
            genes.push(section);
        } else {
            genes.insert(0, section);
        }
    }
    // A second entry that holds no diplotype: the gene has no call there.
    // So does the gene's name with `null` in place of an entry, and an
    // empty entry under the gene's name with spaces around it.
    if let Some((
        x,
        at @ (F::EmptyEntry
        | F::EmptyEntryReversed
        | F::NullEntry
        | F::NullEntryReversed
        | F::NamedNull
        | F::NamedNullReversed
        | F::SpacedEmptyEntry
        | F::SpacedEmptyEntryReversed
        | F::NestedEmptyEntry
        | F::NestedEmptyEntryReversed),
    )) = fault
    {
        let gene = sides[x].gene;
        let nested = format!(r#"{{"geneSymbol":"{gene}","callSource":"NONE","metadata":{{}}}}"#);
        let (name, value) = match at {
            F::EmptyEntry | F::EmptyEntryReversed => (
                gene.to_owned(),
                r#"{"callSource":"NONE","sourceDiplotypes":[]}"#,
            ),
            F::NullEntry | F::NullEntryReversed => (
                gene.to_owned(),
                r#"{"callSource":"NONE","sourceDiplotypes":null}"#,
            ),
            F::NamedNull | F::NamedNullReversed => (gene.to_owned(), "null"),
            F::NestedEmptyEntry | F::NestedEmptyEntryReversed => {
                (format!(" {gene} "), nested.as_str())
            }
            _ => (
                format!(" {gene} "),
                r#"{"callSource":"NONE","sourceDiplotypes":[]}"#,
            ),
        };
        let section = format!(r#""DPWG":{{"{name}":{value}}}"#);
        if matches!(
            at,
            F::EmptyEntry | F::NullEntry | F::NamedNull | F::SpacedEmptyEntry | F::NestedEmptyEntry
        ) {
            genes.push(section);
        } else {
            genes.insert(0, section);
        }
    }
    let uncheckable = match fault {
        Some((x, f)) if f.implied_only() => Some(x),
        _ => None,
    };
    // The annotation leaves the gene's phenotype key out.
    let omitted = match fault {
        Some((x, F::OmittedDependency | F::OmittedDependencyNoResult)) => Some(x),
        _ => None,
    };
    let phenotypes: Vec<String> = order
        .iter()
        .filter(|i| omitted != Some(**i))
        .map(|i| {
            let phenotype = if uncheckable == Some(*i) {
                "N/A"
            } else {
                sides[*i].phenotype
            };
            format!(r#""{}":"{phenotype}""#, sides[*i].gene)
        })
        .collect();
    let implications = uncheckable.map_or(String::new(), |x| {
        format!(
            r#""implications":["{}: Synthetic implication."],"#,
            sides[x].gene
        )
    });
    let genotype = |labels: [Option<&str>; 2]| {
        let diplotypes: Vec<String> = order
            .iter()
            .filter_map(|i| {
                let gene = sides[*i].gene;
                labels[*i].map(|l| format!(r#"{{"gene":"{gene}","label":"{l}"}}"#))
            })
            .collect();
        format!(r#"{{"diplotypes":[{}]}}"#, diplotypes.join(","))
    };
    let own = [Some(sides[0].label), Some(sides[1].label)];
    let genotypes: Vec<String> = match fault {
        Some((x, F::PartialGenotype)) => {
            let (mut first, mut second) = (own, own);
            first[1 - x] = Some(sides[1 - x].other.0);
            second[x] = None;
            vec![genotype(first), genotype(second)]
        }
        Some((x, F::UnknownGenotype)) => {
            let mut one = own;
            one[x] = Some("Unknown/Unknown");
            vec![genotype(one)]
        }
        Some((x, f))
            if matches!(f, F::PhenotypeOnly | F::RowAnotherPhenotypeOnly) || f.implied_only() =>
        {
            let mut one = own;
            one[x] = None;
            vec![genotype(one)]
        }
        _ => vec![genotype(own)],
    };
    let alone = |g: &PairGene| {
        let (_, drug, words) = pair_alone(g);
        format!(
            r#""{drug}":{{"guidelines":[{{"annotations":[{{"classification":"Strong",
                "drugRecommendation":"{words}","phenotypes":{{"{gene}":"{}"}},
                "genotypes":[{{"diplotypes":[{{"gene":"{gene}","label":"{}"}}]}}]}}]}}]}}"#,
            g.phenotype,
            g.label,
            gene = g.gene,
        )
    };
    let joint = format!(
        r#""{drug}":{{"guidelines":[{{"annotations":[{{"classification":"Strong",{implications}
            "drugRecommendation":"{}","phenotypes":{{{}}},"genotypes":[{}]}}]}}]}}"#,
        pair_joint_words(&sides),
        phenotypes.join(","),
        genotypes.join(","),
    );
    let drugs = if source == CPIC_SOURCE {
        format!(
            r#""{CPIC_SOURCE}":{{{joint},{},{}}}"#,
            alone(&sides[0]),
            alone(&sides[1])
        )
    } else {
        format!(
            r#""{CPIC_SOURCE}":{{{},{}}},"{source}":{{{joint}}}"#,
            alone(&sides[0]),
            alone(&sides[1])
        )
    };
    let report = format!(r#"{{"genes":{{{}}},"drugs":{{{drugs}}}}}"#, genes.join(","));
    json::loads(&report).unwrap_or_else(|e| panic!("{e:?}: {report}"));
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
}

/// The property of [`assert_degraded_export`] for every pair of
/// [`EXPORT_PAIRS`], each gene of it, every fault of PharmCAT's report and
/// of the saved summary (and of step 36's table for a gene handed over),
/// and both orders of the genes. The recommendation for the other gene
/// alone stays in every case, and both stay when only the joint annotation
/// is at fault.
#[test]
fn every_joint_pair_is_left_out_when_either_gene_is_degraded_in_either_input() {
    use PairFault as F;
    let mut builds = 0;
    let mut controls_built = 0;
    // The cases where the other gene's fact does not say why the pair is
    // not given.
    let mut silent: Vec<String> = Vec::new();
    for (n, (drug, _, a, b)) in EXPORT_PAIRS.iter().enumerate() {
        let sides = [*a, *b];
        let joint = pair_joint_words(&sides);
        // CPIC's rows are exported: the pair is checked as one of them,
        // whatever source has it in the checked-in reports.
        let export = |name: &str, fault: Option<(usize, PairFault)>, swapped: bool| {
            pair_export(
                &format!("pair{n}-{name}"),
                drug,
                CPIC_SOURCE,
                sides,
                fault,
                swapped,
            )
        };
        let complete = export("complete", None, false);
        let given = pgx_guidance(&complete);
        let mut expected = std::collections::BTreeSet::from([pair_alone(a), pair_alone(b)]);
        for g in &sides {
            expected.insert((g.gene.to_owned(), (*drug).to_owned(), joint.clone()));
        }
        assert_eq!(given, expected, "{drug}: the complete export");
        assert_eq!(
            pgx_guidance(&export("complete-swapped", None, true)),
            given,
            "{drug}: the order of the genes changes nothing"
        );
        for i in [0, 1] {
            let (x, y) = (&sides[i], &sides[1 - i]);
            // The controls: a gene the joint annotation names by phenotype
            // alone, whose call has that phenotype in both inputs, and an
            // outside call whose source is spelled another way, hold
            // nothing back.
            let controls = [F::PhenotypeOnly, F::OutsideSpaced, F::OutsideLower];
            for control in controls
                .iter()
                .filter(|c| x.outside || **c == F::PhenotypeOnly)
            {
                for swapped in [false, true] {
                    let name = format!("g{i}-{control:?}-{swapped}").to_lowercase();
                    assert_eq!(
                        pgx_guidance(&export(&name, Some((i, *control)), swapped)),
                        given,
                        "{drug}, {} {control:?}: a control",
                        x.gene
                    );
                    controls_built += 1;
                }
            }
            let faults = REPORT_FAULTS
                .iter()
                .chain(&SAVED_FAULTS)
                .chain(TABLE_FAULTS.iter().filter(|_| x.outside))
                // An outside call reads no position, so none can be unread.
                .filter(|f| !(x.outside && **f == F::Unread));
            for fault in faults {
                for swapped in [false, true] {
                    let order = if swapped { "-swapped" } else { "" };
                    let name = format!("g{i}-{fault:?}{order}").to_lowercase();
                    let what = format!("{drug}, {} {fault:?}{order}", x.gene);
                    let degraded = export(&name, Some((i, *fault)), swapped);
                    builds += 1;
                    assert_degraded_export(&what, &complete, &degraded, &joint);
                    let after = pgx_guidance(&degraded);
                    assert!(
                        after.contains(&pair_alone(y)),
                        "{what}: the recommendation for {} alone is gone: {after:?}",
                        y.gene
                    );
                    if matches!(
                        fault,
                        F::PartialGenotype
                            | F::UnknownGenotype
                            | F::UncheckableDependency
                            | F::OmittedDependency
                    ) {
                        assert!(
                            after.contains(&pair_alone(x)),
                            "{what}: the recommendation for {} alone is gone: {after:?}",
                            x.gene
                        );
                    }
                    // The other gene's fact says why the pair is not given.
                    let other = fact(&degraded, "pgx", y.gene);
                    assert_eq!(other.len(), 1, "{what}: {other:?}");
                    if !arr(other[0], "limitations").iter().any(|note| matches!(note,
                            Value::Str(n) if n.contains(&format!("{drug} is for a combined genotype"))))
                    {
                        silent.push(what);
                    }
                }
            }
        }
    }
    // 32 faults at each gene of each pair, less the unread position of the
    // one outside call, and the 16 states of its source and its table, in
    // both orders.
    assert_eq!(builds, 2 * (EXPORT_PAIRS.len() * 2 * 32 - 1 + 16));
    // One control at each gene, and two more at the one outside call.
    assert_eq!(controls_built, 2 * (EXPORT_PAIRS.len() * 2 + 2));
    // An outside call the saved summary itself withdrew (its row says not
    // called, or holds another call than the two callers agree on) takes
    // the pair's rows with it before they are matched. The other gene's
    // fact then has no note of the pair. Every other case has the note.
    assert_eq!(
        silent,
        [
            "amitriptyline, CYP2D6 RowNotCalled",
            "amitriptyline, CYP2D6 RowNotCalled-swapped",
            "amitriptyline, CYP2D6 RowAnotherDiplotype",
            "amitriptyline, CYP2D6 RowAnotherDiplotype-swapped",
        ]
    );
}

/// A pair under a source the export does not take recommendations from (the
/// FDA's warfarin row for CYP2C9 with VKORC1) is never exported.
#[test]
fn a_joint_recommendation_of_a_source_that_is_not_exported_is_left_out() {
    let mut seen = 0;
    for (n, (drug, source, a, b)) in EXPORT_PAIRS.iter().enumerate() {
        if *source == CPIC_SOURCE {
            continue;
        }
        seen += 1;
        let sides = [*a, *b];
        let joint = pair_joint_words(&sides);
        for (k, fault) in [
            None,
            Some((0, PairFault::Unread)),
            Some((1, PairFault::RowAbsent)),
        ]
        .into_iter()
        .enumerate()
        {
            let b = pair_export(
                &format!("other-source{n}-{k}"),
                drug,
                source,
                sides,
                fault,
                false,
            );
            let given = pgx_guidance(&b);
            assert!(
                !given.iter().any(|(_, _, rec)| rec.ends_with(&joint)),
                "{drug} {fault:?}: {given:?}"
            );
            if fault.is_none() {
                // The control: the recommendations for each gene alone.
                assert_eq!(
                    given,
                    std::collections::BTreeSet::from([
                        pair_alone(&sides[0]),
                        pair_alone(&sides[1])
                    ]),
                    "{drug}"
                );
            }
        }
    }
    assert_eq!(seen, 1, "the pairs of another source than CPIC");
}

/// The export checks every saved row against PharmCAT's report as it is
/// now. That check must never fire on a run's own data: for each checked-in
/// PharmCAT report, the rows step 27 writes from it are the report's own
/// result, so no fact is left out for differing from the report.
#[test]
fn a_runs_own_rows_are_never_left_out_for_differing_from_its_report() {
    let cell = |c: &str| c.replace('\\', "\\\\").replace('"', "\\\"");
    let mut reports: Vec<PathBuf> = Vec::new();
    for folder in ["tests/fixtures/pharmcat", "tests/parity/inputs/pgx-parse"] {
        for entry in std::fs::read_dir(repo().join(folder)).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_some_and(|e| e == "json") {
                reports.push(path);
            }
        }
    }
    reports.sort();
    let (mut swept, mut rows_seen, mut facts_seen) = (0, 0, 0);
    for (n, report) in reports.iter().enumerate() {
        let out =
            std::env::temp_dir().join(format!("og-facts-{}-own-rows-{n}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        std::fs::create_dir_all(&out).unwrap();
        let rc = og_pgx::main(&[
            "cpic-report".to_owned(),
            "--sample".to_owned(),
            SAMPLE.to_owned(),
            "--report".to_owned(),
            report.to_str().unwrap().to_owned(),
            "--outdir".to_owned(),
            out.to_str().unwrap().to_owned(),
        ]);
        let table = std::fs::read_to_string(out.join(format!("{SAMPLE}_phenotypes.tsv")));
        let _ = std::fs::remove_dir_all(&out);
        // A file step 27 does not read as a report has no rows to check.
        let (0, Ok(table)) = (rc, table) else {
            continue;
        };
        let rows: Vec<String> = table
            .lines()
            .skip(1)
            .filter_map(|line| {
                let cells: Vec<&str> = line.split('\t').collect();
                let [gene, diplotype, phenotype, status] = cells[..] else {
                    return None;
                };
                Some(format!(
                    r#"{{"gene":"{}","diplotype":"{}","phenotype":"{}","status":"{}"}}"#,
                    cell(gene),
                    cell(diplotype),
                    cell(phenotype),
                    cell(status)
                ))
            })
            .collect();
        if rows.is_empty() {
            continue;
        }
        swept += 1;
        rows_seen += rows.len();
        let name = report.file_name().unwrap().to_str().unwrap().to_owned();
        let dir = folder(
            &format!("own-rows-{n}"),
            &with_cpic_rows(&full_sections(), &rows.join(",")),
        );
        std::fs::copy(report, dir.join(format!("pharmcat/{SAMPLE}.report.json"))).unwrap();
        let b =
            build(SAMPLE, &dir, &panels(), &mut genome()).unwrap_or_else(|e| panic!("{name}: {e}"));
        facts_seen += facts(&b)
            .iter()
            .filter(|f| st(f, &["category"]) == "pgx")
            .count();
        for w in &b.warnings {
            assert!(
                !w.contains("PharmCAT's report gives a result of")
                    && !w.contains("PharmCAT's report holds the gene as")
                    && !w.contains("and the saved summary does not say so")
                    && !w.contains("and the saved summary names others")
                    && !w.contains("PharmCAT's report gives no result of the gene now"),
                "{name}: {w}"
            );
        }
    }
    // The sweep read real reports and exported real facts.
    assert!(swept >= 50, "{swept} reports");
    assert!(rows_seen >= 160, "{rows_seen} rows");
    assert!(facts_seen >= 100, "{facts_seen} facts");
}

/// The agreed pair that stands in for a saved row with no single call is
/// a call: two resolved haplotypes. A saved agreement on a text of three
/// parts, or on a pair with a no-call in the place of an allele, is no
/// agreement on a call, also when step 36's table passes the same text on
/// and PharmCAT's report holds it as the outside call. No fact goes out,
/// and so none of PharmCAT's guidance. The control is a pair.
#[test]
fn a_saved_agreement_on_a_text_that_is_no_diplotype_is_no_fact() {
    let agreed = |pair: &str| {
        format!(
            r#"{{"calls":{{"PharmCAT":"not called","pypgx":"{pair}","Cyrius":"{pair}"}},"agree":true,
        "consensus":{{"result":"{pair}","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null}},"probable":null}}"#
        )
    };
    let export = |name: &str, pair: &str| {
        let dir = folder_with(
            &format!("agreed-text-{name}"),
            &full_sections(),
            &agreed(pair),
        );
        cyp2d6_handed_over(&dir, pair);
        report_call(
            &dir,
            "CYP2D6",
            &[report_diplotype("CYP2D6", pair, "Poor Metabolizer")],
        );
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let b = export("control", "*4/*5");
    let found = fact(&b, "pgx", "CYP2D6");
    assert_eq!(found.len(), 1, "{:?}", coverage(&b, "CYP2D6"));
    assert_eq!(st(found[0], &["value", "diplotype"]), "*4/*5");
    assert_eq!(st(found[0], &["confidence", "level"]), "high");
    // Every case runs, so a failure names all the texts that gave a fact.
    let mut exported = Vec::new();
    for (name, pair) in [
        ("three", "*4/*4/*4"),
        ("na", "*4/N/A"),
        ("na-first", "N/A/*4"),
        ("indeterminate", "*4/Indeterminate"),
        ("question", "*4/?"),
        ("missing", "*4/missing"),
        ("uncalled", "*4/uncalled"),
        ("tandem", "*4/*36+?"),
    ] {
        let b = export(name, pair);
        if !fact(&b, "pgx", "CYP2D6").is_empty() {
            exported.push(pair);
            continue;
        }
        let cover = coverage(&b, "CYP2D6")[0];
        assert_ne!(st(cover, &["state"]), "assessed", "{name}: {cover:?}");
    }
    assert!(
        exported.is_empty(),
        "a CYP2D6 fact went out for: {exported:?}"
    );
}

/// A CYP2D6 fact needs a resolved call in PharmCAT's report, also when
/// the report says the call is PharmCAT's own (`MATCHER`), and also under
/// another spelling of the gene's name. A saved row and a report that hold
/// the same text that names no resolved pair (`indeterminate`, `.`,
/// `*4/Indeterminate`, `*4/N/A`, `*4/*4/*4`, `*4/*?`, `4/4`) give no fact,
/// with or without step 36's table, and an outside call of `cyp2d6` with
/// no table that passes it on gives none either. The controls are the
/// call `*4/*4` from each source, under the gene's name in upper case and
/// in lower case.
#[test]
fn a_cyp2d6_text_that_is_no_resolved_call_is_no_fact_from_any_source() {
    let not_called = r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#;
    let saved = |pair: &str| {
        let called = full_sections().replace(
            not_called,
            &format!(
                r#"{{"gene":"CYP2D6","diplotype":"{pair}","phenotype":"Poor Metabolizer","status":"non-normal"}}"#
            ),
        );
        assert_ne!(called, full_sections());
        let agreed = format!(
            r#"{{"calls":{{"PharmCAT":"{pair}","pypgx":"{pair}","Cyrius":"{pair}"}},"agree":true,
        "consensus":{{"result":"{pair}","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null}},"probable":null}}"#
        );
        (called, agreed)
    };
    let report = |gene: &str, source: &str, label: &str| {
        format!(
            r#"{{"genes":{{"{gene}":{{"callSource":"{source}","sourceDiplotypes":[{{"label":"{label}","phenotypes":["Poor Metabolizer"]}}]}}}}}}"#
        )
    };
    let export = |name: &str, gene: &str, source: &str, pair: &str, table: bool| {
        let (called, agreed) = saved(pair);
        let dir = folder_with(&format!("d6-resolved-{name}"), &called, &agreed);
        std::fs::write(
            dir.join(format!("pharmcat/{SAMPLE}.report.json")),
            report(gene, source, pair),
        )
        .unwrap();
        if table {
            step36_rows(
                &dir,
                &[&format!(
                    "CYP2D6\t{pair}\tyes\tpypgx and Cyrius agree\tpypgx, Cyrius"
                )],
            );
        }
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    // Every case runs, so a failure names all the cases that gave a fact.
    let mut exported = Vec::new();
    for (n, pair) in [
        "indeterminate",
        ".",
        "*4/Indeterminate",
        "*4/N/A",
        "*4/*4/*4",
        "*4/*?",
        "*4/*Unknown",
        "*4/*4|*5",
        "4/4",
    ]
    .iter()
    .enumerate()
    {
        for (source, table) in [("MATCHER", false), ("MATCHER", true), ("OUTSIDE", true)] {
            let name = format!("text-{n}-{source}-{table}");
            let b = export(&name, "CYP2D6", source, pair, table);
            if !fact(&b, "pgx", "CYP2D6").is_empty() {
                exported.push(format!("{pair} ({source}, table {table})"));
            }
        }
    }
    for (name, gene) in [
        ("lower", "cyp2d6"),
        ("mixed", "Cyp2D6"),
        ("padded", " cyp2d6 "),
    ] {
        let b = export(&format!("spelling-{name}"), gene, "OUTSIDE", "*4/*4", false);
        if !fact(&b, "pgx", "CYP2D6").is_empty() {
            exported.push(format!("an outside call of {gene:?} with no table"));
        }
    }
    assert!(
        exported.is_empty(),
        "a CYP2D6 fact went out for: {exported:#?}"
    );
    for (name, gene, source, table, level) in [
        ("own", "CYP2D6", "MATCHER", false, "medium"),
        ("own-lower", "cyp2d6", "MATCHER", false, "medium"),
        ("own-passed", "CYP2D6", "MATCHER", true, "high"),
        ("outside-passed", "CYP2D6", "OUTSIDE", true, "high"),
        ("outside-lower-passed", "cyp2d6", "OUTSIDE", true, "high"),
    ] {
        let b = export(&format!("control-{name}"), gene, source, "*4/*4", table);
        let d6 = fact(&b, "pgx", "CYP2D6");
        assert_eq!(d6.len(), 1, "{name}: {:?}", coverage(&b, "CYP2D6"));
        assert_eq!(st(d6[0], &["confidence", "level"]), level, "{name}");
    }
}

/// A saved HLA summary is a copy of what an earlier summary read, and an
/// earlier version called a marker absent beside a text that is no allele
/// name. The export reads the saved alleles again, by the one rule step
/// 36 and the summary read an allele with, before it writes a negative:
/// a text that is no name of the gene, a name of one field, an allele of
/// another gene and an allele of the marker's group with an expression
/// suffix all leave the marker out, never `present: false`. This holds
/// for a summary with no step 36 table and no saved digest too. The
/// control is a pair of whole names of other alleles.
#[test]
fn a_saved_hla_negative_is_exported_only_beside_alleles_that_rule_the_marker_out() {
    let export = |name: &str, alleles: &str, state: &str| {
        let sections = format!(
            r#""hla":{{"state":"ok","data":{{
                "loci":[{{"gene":"HLA-B","alleles":[{alleles}],"low_confidence":false}}],
                "derived":{{"alleles":[{{"allele":"B*57:01","kind":"drug","state":"{state}"}}]}}
            }}}}"#
        );
        let dir = folder(name, &sections);
        let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
        fact(&b, "hla", "HLA-B")
            .first()
            .map(|f| st(f, &["value", "call_state"]).to_owned())
    };
    assert_eq!(
        export(
            "hla-saved-control",
            r#""HLA-B*07:02:01","HLA-B*08:01:01""#,
            "absent"
        )
        .as_deref(),
        Some("ref")
    );
    assert_eq!(
        export(
            "hla-saved-present",
            r#""HLA-B*57:01:01","HLA-B*08:01:01""#,
            "present"
        )
        .as_deref(),
        Some("alt")
    );
    let mut wrong = Vec::new();
    for (n, text) in [
        "HLA-B*?",
        "HLA-B*57:xx",
        "HLA-B*57",
        "HLA-B*57:1",
        "HLA-B*57:01:",
        "HLA-B*57:01N",
        "HLA-B*57:01:01Q",
        "HLA-C*07:01:01",
        "HLA-B*07:02:01,HLA-B*?",
    ]
    .iter()
    .enumerate()
    {
        for (place, alleles) in [
            ("first", format!(r#""{text}","HLA-B*08:01:01""#)),
            ("last", format!(r#""HLA-B*08:01:01","{text}""#)),
        ] {
            let got = export(&format!("hla-saved-{n}-{place}"), &alleles, "absent");
            if got.is_some() {
                wrong.push(format!("{text}, {place}: {got:?}"));
            }
        }
    }
    // A saved `present` beside a text that only starts as the marker.
    let got = export(
        "hla-saved-present-text",
        r#""HLA-B*57:01:xx","HLA-B*08:01:01""#,
        "present",
    );
    if got.is_some() {
        wrong.push(format!("present beside HLA-B*57:01:xx: {got:?}"));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// An allele PharmCAT could not name is none in any spelling, with any
/// space around it and after either separator of a pair. Such a call is
/// never exported at high confidence, keeps the call state `no_call` when
/// it is exported, and brings no recommendation under either gene.
#[test]
fn an_unnamed_allele_in_any_spelling_is_never_high_and_brings_no_guidance() {
    let normal = ("*1/*1", "Normal");
    let b = thiopurine_export_of("spelled-control", true, normal, normal);
    let genes: Vec<String> = pgx_guidance(&b).into_iter().map(|g| g.0).collect();
    assert_eq!(genes, ["NUDT15", "TPMT"]);
    let mut wrong = Vec::new();
    for (n, label) in [
        "*1/ N/A",
        "N/A /*1",
        "*1|?",
        "*1/No Result",
        "*1/Not Called",
        "*1 / Unknown",
    ]
    .iter()
    .enumerate()
    {
        for (gene, tpmt, nudt15) in [
            ("TPMT", (*label, "Normal"), normal),
            ("NUDT15", normal, (*label, "Normal")),
        ] {
            let b = thiopurine_export_of(&format!("spelled-{n}-{gene}"), true, tpmt, nudt15);
            let guidance = pgx_guidance(&b);
            if !guidance.is_empty() {
                wrong.push(format!("{gene} {label:?}: guidance {guidance:?}"));
            }
            for f in fact(&b, "pgx", gene) {
                let level = st(f, &["confidence", "level"]);
                let state = st(f, &["value", "call_state"]);
                if level == "high" || state != "no_call" {
                    wrong.push(format!("{gene} {label:?}: {level}, {state}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The export reads the report's own call of a gene, made over every
/// possible diplotype the report lists, and never the first label alone.
/// A second diplotype with an allele PharmCAT could not name, a second
/// one that is no call, and allele names that speak against the label
/// each leave the gene with no genotype: nothing at high confidence, no
/// call state but `no_call`, and no recommendation under either gene, in
/// either order of the list. The control is the complete pair.
#[test]
fn the_export_reads_every_possible_diplotype_and_the_allele_names_of_a_call() {
    let normal = ("*1/*1", "Normal");
    let whole =
        r#""TPMT":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}"#;
    let export = |name: &str, diplotypes: &str, shown: &str| {
        let row = thiopurine_annotation(
            "Synthetic joint recommendation for TPMT normal and NUDT15 normal.",
            normal,
            normal,
        );
        let dir = thiopurine_folder(
            name,
            true,
            normal,
            normal,
            "Normal Metabolizer",
            &row,
            |sections| {
                let saved = r#"{"gene":"TPMT","diplotype":"*1/*1","#;
                assert!(sections.contains(saved));
                sections.replace(saved, &format!(r#"{{"gene":"TPMT","diplotype":"{shown}","#))
            },
        );
        edit_report(&dir, |report| {
            assert!(report.contains(whole));
            report.replace(
                whole,
                &format!(r#""TPMT":{{"sourceDiplotypes":[{diplotypes}]}}"#),
            )
        });
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let dip = |label: &str| format!(r#"{{"label":"{label}","phenotypes":["Normal Metabolizer"]}}"#);
    let b = export("candidates-control", &dip("*1/*1"), "*1/*1");
    let genes: Vec<String> = pgx_guidance(&b).into_iter().map(|g| g.0).collect();
    assert_eq!(genes, ["NUDT15", "TPMT"]);
    assert_eq!(
        st(fact(&b, "pgx", "TPMT")[0], &["confidence", "level"]),
        "high"
    );
    let mut wrong = Vec::new();
    let mut judge = |what: &str, b: &Built| {
        let guidance = pgx_guidance(b);
        if !guidance.is_empty() {
            wrong.push(format!("{what}: guidance {guidance:?}"));
        }
        for f in fact(b, "pgx", "TPMT") {
            let level = st(f, &["confidence", "level"]);
            let state = st(f, &["value", "call_state"]);
            if level == "high" || state != "no_call" {
                wrong.push(format!("{what}: {level}, {state}"));
            }
        }
    };
    for (n, pair) in [["*1/*1", "*1/Unknown"], ["*1/*1", "Unknown/Unknown"]]
        .iter()
        .enumerate()
    {
        for (way, first, second) in [
            ("forward", pair[0], pair[1]),
            ("backward", pair[1], pair[0]),
        ] {
            let b = export(
                &format!("candidates-{n}-{way}"),
                &format!("{},{}", dip(first), dip(second)),
                &format!("{first} (1 of 2 possible)"),
            );
            judge(&format!("{pair:?} {way}"), &b);
        }
    }
    for (n, names) in [
        ["*1", "Unknown"],
        ["*1", "?"],
        ["*1", "N/A"],
        ["*3A", "*3A"],
    ]
    .iter()
    .enumerate()
    {
        let named = format!(
            r#"{{"label":"*1/*1","phenotypes":["Normal Metabolizer"],"allele1":{{"name":"{}"}},"allele2":{{"name":"{}"}}}}"#,
            names[0], names[1]
        );
        let b = export(&format!("names-{n}"), &named, "*1/*1");
        judge(&format!("*1/*1 over {names:?}"), &b);
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A defining position whose genotype has a no-call text in the place of
/// a base (`./.`, `.|.`, `C/.`, `N/A`, `No Result`) was not read. The
/// normal call that rests on it is not proven, so the recommendation for
/// the two genes together goes out under neither gene. The control is
/// the position read as `C/C`.
#[test]
fn a_defining_position_with_a_no_call_genotype_holds_the_joint_recommendation() {
    let normal = ("*1/*1", "Normal");
    let export = |name: &str, call: &str| {
        let row = thiopurine_annotation(
            "Synthetic joint recommendation for TPMT normal and NUDT15 normal.",
            normal,
            normal,
        );
        let dir = thiopurine_folder(
            name,
            true,
            normal,
            normal,
            "Normal Metabolizer",
            &row,
            |sections| sections,
        );
        edit_report(&dir, |report| {
            let read = r#""call":"C/C""#;
            assert!(report.contains(read));
            report.replace(read, &format!(r#""call":"{call}""#))
        });
        build(SAMPLE, &dir, &panels(), &mut genome()).unwrap()
    };
    let b = export("unread-control", "C/C");
    let genes: Vec<String> = pgx_guidance(&b).into_iter().map(|g| g.0).collect();
    assert_eq!(genes, ["NUDT15", "TPMT"]);
    let mut wrong = Vec::new();
    for (n, call) in ["./.", ".|.", "C/.", "N/A", "No Result", " ./. ", "?/?"]
        .iter()
        .enumerate()
    {
        let b = export(&format!("unread-{n}"), call);
        let guidance = pgx_guidance(&b);
        if !guidance.is_empty() {
            wrong.push(format!("{call:?}: guidance {guidance:?}"));
        }
        for f in fact(&b, "pgx", "NUDT15") {
            if st(f, &["confidence", "level"]) == "high" {
                wrong.push(format!("{call:?}: NUDT15 at high"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

// PharmCAT undocumented variation holds in facts export:
// - Separate coverage expectations: all-held -> not_assessed; one held (RYR1)
//   + one called (CACNA1S) -> RYR1 not_assessed, CACNA1S assessed; forged
//   saved row disagreeing with undocumented report -> partial + gene-only
//   omission wording (no diplotype/phenotype leaked in omission).
// - Joint co-gene (TPMT undocumented + NUDT15 called): held combined guidance
//   emits zero guidance and zero note_limits on NUDT15.
#[test]
fn pharmcat_undocumented_variation_coverage_omission_and_zero_cogene_note_limits() {
    // 1. Separate coverage: RYR1 held (undocumented), CACNA1S called cleanly.
    let call_dir = folder("undoc-separate-coverage-16b", "");
    let call_data = step_16b(&call_dir, |_| true, |_| 1.0);
    std::fs::remove_dir_all(&call_dir).unwrap();
    let dir = folder(
        "undoc-separate-coverage",
        &format!(
            r#""coverage":{{"state":"ok","data":{{"mean_depth":30.0}}}},
            "clinvar":{{"state":"ok","data":{{"hits":[]}}}},
            "annotsv":{{"state":"ok","source":"annotsv/{SAMPLE}_sv_class4_5_checked.tsv","data":{{"count":0,"rows":[],"downgraded":[],"consensus":null}}}},
            "callability":{{"state":"ok","data":{call_data}}},
            "pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
            "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":true,"genes":[
              {{"gene":"TPMT","diplotype":"Unknown/Unknown","phenotype":"Indeterminate (PharmCAT undocumented variation)","status":"not called"}},
              {{"gene":"NUDT15","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}},
              {{"gene":"RYR1","diplotype":"Unknown/Unknown","phenotype":"Indeterminate (PharmCAT undocumented variation)","status":"not called"}},
              {{"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}}
            ]}}}}"#
        ),
    );
    std::fs::write(
        dir.join(format!("pharmcat/{SAMPLE}.report.json")),
        r#"{"pharmcatVersion":"3.4.0","genes":{
          "TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]},
          "NUDT15":{"geneSymbol":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]},
          "RYR1":{"geneSymbol":"RYR1","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*2","phenotypes":["Malignant Hyperthermia Susceptibility"]}]},
          "CACNA1S":{"geneSymbol":"CACNA1S","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"Reference/Reference","phenotypes":["Uncertain Susceptibility"]}]}
        }}"#,
    )
    .unwrap();
    let built = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&built, "pgx", "TPMT").is_empty());
    assert_eq!(st(coverage(&built, "TPMT")[0], &["state"]), "not_assessed");
    assert_eq!(fact(&built, "pgx", "NUDT15").len(), 1);
    assert_eq!(st(coverage(&built, "NUDT15")[0], &["state"]), "assessed");
    assert!(fact(&built, "pgx", "RYR1").is_empty());
    assert_eq!(st(coverage(&built, "RYR1")[0], &["state"]), "partial");
    assert_eq!(fact(&built, "pgx", "CACNA1S").len(), 1);
    assert_eq!(st(coverage(&built, "CACNA1S")[0], &["state"]), "assessed");
    std::fs::remove_dir_all(&dir).unwrap();

    // 2. Forged saved row (claims RYR1 *1/*2 non-normal while PharmCAT report flags undocumented):
    //    rejected by row_gap, gene-only omission (no diplotype/phenotype leaked), RYR1 partial.
    let forged = folder(
        "undoc-forged-row-gap",
        &format!(
            r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
            "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":false,"genes":[
              {{"gene":"RYR1","diplotype":"*1/*2","phenotype":"Malignant Hyperthermia Susceptibility","status":"non-normal"}}
            ]}}}}"#
        ),
    );
    std::fs::write(
        forged.join(format!("pharmcat/{SAMPLE}.report.json")),
        r#"{"pharmcatVersion":"3.4.0","genes":{
          "RYR1":{"geneSymbol":"RYR1","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*2","phenotypes":["Malignant Hyperthermia Susceptibility"]}]}
        }}"#,
    )
    .unwrap();
    let b_forged = build(SAMPLE, &forged, &panels(), &mut genome()).unwrap();
    assert!(fact(&b_forged, "pgx", "RYR1").is_empty());
    assert_eq!(st(coverage(&b_forged, "RYR1")[0], &["state"]), "partial");
    assert!(
        b_forged.warnings.iter().any(|w| w.contains("RYR1")
            && !w.contains("*1/*2")
            && !w.contains("Malignant Hyperthermia")),
        "{:?}",
        b_forged.warnings
    );
    std::fs::remove_dir_all(&forged).unwrap();

    // 3. Separate annotations on the same CPIC drug with drug-level messages:
    //    baseline emits the shared drug note; holding TPMT keeps the NUDT15 fact,
    //    separate NUDT15 recommendation, and NUDT15-scoped note while stripping
    //    the shared drug note.
    let make_shared_msg_dir = |tag: &str, tpmt_undoc: bool| {
        let tpmt_row = if tpmt_undoc {
            r#"{"gene":"TPMT","diplotype":"Unknown/Unknown","phenotype":"Indeterminate (PharmCAT undocumented variation)","status":"not called"}"#
        } else {
            r#"{"gene":"TPMT","diplotype":"*1/*3A","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#
        };
        let d = folder(
            tag,
            &format!(
                r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
                "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":{tpmt_undoc},"genes":[
                  {tpmt_row},
                  {{"gene":"NUDT15","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"}}
                ]}}}}"#
            ),
        );
        std::fs::write(
            d.join(format!("pharmcat/{SAMPLE}.report.json")),
            format!(
                r#"{{
                  "pharmcatVersion":"3.4.0",
                  "genes":{{
                    "TPMT":{{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":{tpmt_undoc},"sourceDiplotypes":[{{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}}]}},
                    "NUDT15":{{"geneSymbol":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{{"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}]}}
                  }},
                  "drugs":{{
                    "CPIC Guideline Annotation":{{
                      "azathioprine":{{
                        "messages":[
                          {{"ruleName":"shared-note","message":"Synthetic shared TPMT *1/*3A drug note."}},
                          {{"ruleName":"nudt-note","message":"Synthetic clean NUDT15-scoped note.","matches":{{"gene":"NUDT15"}}}}
                        ],
                        "guidelines":[{{
                          "annotations":[
                            {{"drugRecommendation":"Synthetic TPMT azathioprine advice.","classification":"Strong","implications":{{"TPMT":"Intermediate Metabolizer"}},"genotypes":[{{"diplotypes":[{{"gene":"TPMT","label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}}]}}]}},
                            {{"drugRecommendation":"Synthetic NUDT15 azathioprine advice.","classification":"Strong","implications":{{"NUDT15":"Intermediate Metabolizer"}},"genotypes":[{{"diplotypes":[{{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}]}}]}}
                          ]
                        }}]
                      }}
                    }}
                  }}
                }}"#
            ),
        )
        .unwrap();
        d
    };
    let base_dir = make_shared_msg_dir("undoc-shared-msg-base", false);
    let b_base = build(SAMPLE, &base_dir, &panels(), &mut genome()).unwrap();
    let base_nudt_dump = format!("{:?}", fact(&b_base, "pgx", "NUDT15"));
    assert!(
        base_nudt_dump.contains("Synthetic shared TPMT *1/*3A drug note."),
        "baseline must emit shared drug note: {base_nudt_dump}"
    );
    assert!(
        base_nudt_dump.contains("Synthetic clean NUDT15-scoped note."),
        "baseline must emit NUDT15-scoped note: {base_nudt_dump}"
    );
    std::fs::remove_dir_all(&base_dir).unwrap();

    let held_dir = make_shared_msg_dir("undoc-shared-msg-held", true);
    let b_held = build(SAMPLE, &held_dir, &panels(), &mut genome()).unwrap();
    let held_nudt = fact(&b_held, "pgx", "NUDT15");
    assert_eq!(held_nudt.len(), 1, "NUDT15 fact must survive");
    let held_nudt_dump = format!("{held_nudt:?}");
    assert!(
        held_nudt_dump.contains("Synthetic NUDT15 azathioprine advice."),
        "separate NUDT15 advice must survive: {held_nudt_dump}"
    );
    assert!(
        held_nudt_dump.contains("Synthetic clean NUDT15-scoped note."),
        "clean NUDT15-scoped note must survive: {held_nudt_dump}"
    );
    assert!(
        !held_nudt_dump.contains("Synthetic shared TPMT *1/*3A drug note."),
        "shared drug note must not leak into NUDT15 fact: {held_nudt_dump}"
    );
    std::fs::remove_dir_all(&held_dir).unwrap();

    // 3b. Implication-only withdrawal of the TPMT annotation (via an unconfirmed
    //     OUTSIDE CYP2D6 dependency present only in `implications`) must still
    //     block the shared unscoped drug note from reaching the clean NUDT15 fact,
    //     while NUDT15 advice and NUDT15-scoped notes survive.
    let impl_dir = folder(
        "undoc-withdraw-implication-note",
        &format!(
            r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
            "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":true,"genes":[
              {{"gene":"TPMT","diplotype":"Unknown/Unknown","phenotype":"Indeterminate (PharmCAT undocumented variation)","status":"not called"}},
              {{"gene":"NUDT15","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"}},
              {{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"Unconfirmed outside call","status":"not called"}}
            ]}}}}"#
        ),
    );
    std::fs::write(
        impl_dir.join(format!("pharmcat/{SAMPLE}.report.json")),
        r#"{
          "pharmcatVersion":"3.4.0",
          "genes":{
            "TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]},
            "NUDT15":{"geneSymbol":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}]},
            "CYP2D6":{"geneSymbol":"CYP2D6","callSource":"OUTSIDE","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]}
          },
          "drugs":{
            "CPIC Guideline Annotation":{
              "thioguanine":{
                "messages":[
                  {"ruleName":"shared-note","message":"Synthetic shared TPMT *1/*3A drug note."},
                  {"ruleName":"nudt15-note","message":"Synthetic clean NUDT15-scoped note.","matches":{"gene":"NUDT15"}}
                ],
                "guidelines":[{
                  "annotations":[
                    {
                      "drugRecommendation":"Synthetic TPMT thioguanine advice.",
                      "classification":"Strong",
                      "implications":["CYP2D6: Synthetic dependency"],
                      "genotypes":[{"diplotypes":[{"gene":"TPMT","label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]}]
                    },
                    {
                      "drugRecommendation":"Synthetic separate NUDT15 advice.",
                      "classification":"Strong",
                      "implications":{"NUDT15":"Intermediate Metabolizer"},
                      "genotypes":[{"diplotypes":[{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}]}]
                    }
                  ]
                }]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let b_impl = build(SAMPLE, &impl_dir, &panels(), &mut genome()).unwrap();
    let impl_nudt = fact(&b_impl, "pgx", "NUDT15");
    assert_eq!(impl_nudt.len(), 1);
    let impl_nudt_dump = format!("{:?}", impl_nudt[0]);
    assert!(
        impl_nudt_dump.contains("Synthetic separate NUDT15 advice."),
        "clean NUDT15 advice must survive implication-only withdrawal: {impl_nudt_dump}"
    );
    assert!(
        impl_nudt_dump.contains("Synthetic clean NUDT15-scoped note."),
        "clean NUDT15-scoped note must survive implication-only withdrawal: {impl_nudt_dump}"
    );
    assert!(
        !impl_nudt_dump.contains("Synthetic shared TPMT *1/*3A drug note."),
        "shared drug note leaked after implication-only withdrawal: {impl_nudt_dump}"
    );
    std::fs::remove_dir_all(&impl_dir).unwrap();

    // 4. Joint drug-level phenotype inference (from top-level `phenotypes` on the
    //    joint annotation) must run when TPMT is clean and must NOT run once TPMT
    //    is held for undocumented variations:
    //    - clean TPMT control infers NUDT15 "Intermediate Metabolizer" (accepts
    //      saved Intermediate Metabolizer, rejects saved Indeterminate)
    //    - toggling only TPMT undocumented=true leaves NUDT15 "Indeterminate"
    //      (accepts freshly held Indeterminate, rejects pre-hold Intermediate Metabolizer)
    let make_infer_dir = |tag: &str,
                          tpmt_undoc: bool,
                          saved_nudt_pheno: &str,
                          saved_nudt_status: &str| {
        let tpmt_row = if tpmt_undoc {
            r#"{"gene":"TPMT","diplotype":"Unknown/Unknown","phenotype":"Indeterminate (PharmCAT undocumented variation)","status":"not called"}"#
        } else {
            r#"{"gene":"TPMT","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}"#
        };
        let d = folder(
            tag,
            &format!(
                r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
                "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":{tpmt_undoc},"genes":[
                  {tpmt_row},
                  {{"gene":"NUDT15","diplotype":"*1/*3","phenotype":"{saved_nudt_pheno}","status":"{saved_nudt_status}"}}
                ]}}}}"#
            ),
        );
        std::fs::write(
            d.join(format!("pharmcat/{SAMPLE}.report.json")),
            format!(
                r#"{{
              "pharmcatVersion":"3.4.0",
              "genes":{{
                "TPMT":{{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":{tpmt_undoc},"sourceDiplotypes":[{{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}}]}},
                "NUDT15":{{"geneSymbol":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{{"label":"*1/*3","phenotypes":["Indeterminate"]}}]}}
              }},
              "drugs":{{
                "CPIC Guideline Annotation":{{
                  "azathioprine":{{
                    "guidelines":[{{
                      "annotations":[{{
                        "drugRecommendation":"Synthetic joint azathioprine advice.",
                        "classification":"Strong",
                        "phenotypes":{{"TPMT":"Normal Metabolizer","NUDT15":"Intermediate Metabolizer"}},
                        "implications":{{"TPMT":"Normal Metabolizer","NUDT15":"Intermediate Metabolizer"}},
                        "genotypes":[{{
                          "diplotypes":[
                            {{"gene":"TPMT","label":"*1/*1","phenotypes":["Normal Metabolizer"]}},
                            {{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}
                          ]
                        }}]
                      }}]
                    }}]
                  }}
                }}
              }}
            }}"#
            ),
        )
        .unwrap();
        d
    };
    let clean_inferred = make_infer_dir(
        "undoc-infer-clean-control",
        false,
        "Intermediate Metabolizer",
        "non-normal",
    );
    let b_clean_inferred = build(SAMPLE, &clean_inferred, &panels(), &mut genome()).unwrap();
    assert_eq!(
        fact(&b_clean_inferred, "pgx", "NUDT15").len(),
        1,
        "clean TPMT control must infer NUDT15 Intermediate Metabolizer from joint annotation: {:?}",
        b_clean_inferred.warnings
    );
    std::fs::remove_dir_all(&clean_inferred).unwrap();

    let clean_indet = make_infer_dir(
        "undoc-infer-clean-indet",
        false,
        "Indeterminate",
        "unclassified",
    );
    let b_clean_indet = build(SAMPLE, &clean_indet, &panels(), &mut genome()).unwrap();
    assert!(
        fact(&b_clean_indet, "pgx", "NUDT15").is_empty(),
        "clean TPMT control must reject saved Indeterminate when joint annotation infers Intermediate Metabolizer"
    );
    std::fs::remove_dir_all(&clean_indet).unwrap();

    let fresh_infer = make_infer_dir("undoc-infer-fresh", true, "Indeterminate", "unclassified");
    let b_fresh = build(SAMPLE, &fresh_infer, &panels(), &mut genome()).unwrap();
    assert_eq!(
        fact(&b_fresh, "pgx", "NUDT15").len(),
        1,
        "freshly held NUDT15 Indeterminate must not be rejected as mismatch: {:?}",
        b_fresh.warnings
    );
    std::fs::remove_dir_all(&fresh_infer).unwrap();

    let stale_infer = make_infer_dir(
        "undoc-infer-prehold",
        true,
        "Intermediate Metabolizer",
        "non-normal",
    );
    let b_stale = build(SAMPLE, &stale_infer, &panels(), &mut genome()).unwrap();
    assert!(
        fact(&b_stale, "pgx", "NUDT15").is_empty(),
        "saved pre-hold inferred phenotype must be rejected when TPMT is now held"
    );
    std::fs::remove_dir_all(&stale_infer).unwrap();

    // 5. CYP2D6 omission warnings must never leak a held saved diplotype when the current
    //    PharmCAT report flags CYP2D6 undocumented (no consensus, no probable call).
    let cyp_held = folder(
        "undoc-cyp2d6-gene-only-omit",
        &format!(
            r#""pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
            "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":false,"genes":[
              {{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}}
            ]}}}}"#
        ),
    );
    std::fs::write(
        cyp_held.join(format!("pharmcat/{SAMPLE}.report.json")),
        r#"{"pharmcatVersion":"3.4.0","genes":{
          "CYP2D6":{"geneSymbol":"CYP2D6","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]}
        }}"#,
    )
    .unwrap();
    let b_cyp = build(SAMPLE, &cyp_held, &panels(), &mut genome()).unwrap();
    assert!(fact(&b_cyp, "pgx", "CYP2D6").is_empty());
    assert!(
        b_cyp.warnings.iter().any(|w| w.contains("CYP2D6")),
        "expected CYP2D6 omission warning: {:?}",
        b_cyp.warnings
    );
    for w in &b_cyp.warnings {
        assert!(
            !w.contains("*1/*4") && !w.contains("Intermediate Metabolizer"),
            "held CYP2D6 result leaked into warning: {w}"
        );
    }
    std::fs::remove_dir_all(&cyp_held).unwrap();
}

/// An FBXO11 variant that ClinVar also lists under MSH6 is no fact of MSH6:
/// the gene keeps it as a call left out, with the reason. When step 23
/// reports it under MSH6 (its condition is Lynch syndrome), it is an MSH6
/// secondary finding.
#[test]
fn a_variant_of_an_overlapping_gene_is_a_fact_of_the_gene_it_is_in() {
    let pos = 47_808_144;
    let (r, a) = snv(pos);
    let note = "the variant lies in a coding exon or splice site of FBXO11 and in none of MSH6";
    let record = hit("chr2", pos, "MSH6,FBXO11", "het", "Pathogenic", 1, None).replace(
        r#""gene":"MSH6,FBXO11","#,
        &format!(r#""gene":"MSH6,FBXO11","genes_elsewhere":["MSH6"],"gene_note":"{note}","#),
    );
    let clinvar = format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{record}]}}}}"#);
    let held = format!(
        r#"{{"gene":"MSH6","variant":"chr2:{pos} {r}>{a}","genotype":"het","inheritance":"AR",
            "carrier_gene_elsewhere":true,"gene_note":"{note}"}}"#
    );
    // With the carrier list, and with a summary that has none.
    for (name, more) in [
        (
            "gene-elsewhere",
            format!(r#","carrier":{{"state":"ok","data":{{"carriers":[],"uncertain":[{held}]}}}}"#),
        ),
        ("gene-elsewhere-no-list", String::new()),
    ] {
        let (b, _) = run(name, &format!("{clinvar}{more}"));
        let of = |gene: &str| {
            facts(&b)
                .iter()
                .filter(|f| st(f, &["gene"]) == gene)
                .count()
        };
        assert_eq!(of("MSH6"), 0, "{name}: {:?}", facts(&b));
        assert_eq!(of("FBXO11"), 1, "{name}: {:?}", facts(&b));
        let rows = coverage(&b, "MSH6");
        assert!(
            rows.iter().any(|c| st(c, &["note"]).contains(note)),
            "{name}: {rows:?}"
        );
    }

    let reported = format!(
        r#"{clinvar},"clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[
            {{"gene":"MSH6","variant":"chr2:{pos} {r}>{a}","genotype":"het"}}]}}}}}}"#
    );
    let (b, _) = run("gene-elsewhere-reported", &reported);
    assert_eq!(fact(&b, "acmg_sf", "MSH6").len(), 1, "{:?}", facts(&b));
}

/// The genes a variant is not in change nothing for the gene it is in: a
/// dominant one leaves a recessive carrier a carrier, and one changed copy of
/// each is no pair. No carrier list says so here: only the ClinVar rows do.
#[test]
fn a_gene_the_variant_is_not_in_takes_no_part_in_the_fact() {
    let held = |record: String, genes: &str, gene: &str| {
        record.replace(
            &format!(r#""gene":"{genes}","#),
            &format!(
                r#""gene":"{genes}","genes_elsewhere":["{gene}"],"gene_note":"not in {gene}","#
            ),
        )
    };
    let of = |b: &Built, gene: &str| -> Vec<String> {
        facts(b)
            .iter()
            .filter(|f| st(f, &["gene"]) == gene)
            .map(|f| st(f, &["category"]).to_owned())
            .collect()
    };
    let genes = "MUTYH,TOE1";
    let toe1 = hit("chr1", 45_340_280, genes, "het", "Pathogenic", 1, None);
    let (b, _) = run(
        "held-dominant",
        &clinvar(&held(toe1.clone(), genes, "MUTYH")),
    );
    assert_eq!(of(&b, "TOE1"), ["carrier"], "{:?}", facts(&b));
    assert!(of(&b, "MUTYH").is_empty());
    // Control: without the mark ClinVar's other gene can matter.
    let (b, _) = run("shared-dominant", &clinvar(&toe1));
    assert_ne!(of(&b, "TOE1"), ["carrier"], "{:?}", facts(&b));

    let real = hit("chr2", 26_254_300, "HADHB", "het", "Pathogenic", 1, None);
    let genes = "HADHA,HADHB";
    let other = hit("chr2", 26_244_572, genes, "het", "Pathogenic", 1, None);
    let marked = held(other.clone(), genes, "HADHB");
    let (b, _) = run("held-pair", &clinvar(&format!("{real},{marked}")));
    assert_eq!(of(&b, "HADHB"), ["carrier"], "{:?}", facts(&b));
    assert_eq!(of(&b, "HADHA"), ["carrier"], "{:?}", facts(&b));
    let (b, _) = run("shared-pair", &clinvar(&format!("{real},{other}")));
    assert_ne!(of(&b, "HADHB"), ["carrier"], "{:?}", facts(&b));
}

/// A hit held for a gene is no second hit beside a deletion of that gene: the
/// one deleted copy stays a carrier finding, and the hit a call left out.
#[test]
fn a_hit_held_for_a_gene_leaves_its_deletion_a_carrier_finding() {
    let table = sv_table(&[del("HADHB", "2", 26_255_000, 26_265_000)]);
    let shared = named(
        &hit(
            "chr2",
            26_244_572,
            "HADHA,HADHB",
            "het",
            "Pathogenic",
            1,
            None,
        ),
        "Mitochondrial trifunctional protein deficiency",
    );
    let held = shared.replace(
        r#""gene":"HADHA,HADHB","#,
        r#""gene":"HADHA,HADHB","genes_elsewhere":["HADHB"],"gene_note":"not in HADHB","#,
    );
    assert_ne!(held, shared);
    for (name, record, category) in [
        ("held", &held, "carrier"),
        // Control: without the mark the same hit can be the second change.
        ("shared", &shared, "monogenic_pathogenic"),
    ] {
        let b = sv_run_with(
            &format!("sv-gene-elsewhere-{name}"),
            &swap("clinvar", &clinvar(record)),
            &but(&[(ANNOTSV, table.clone())]),
            |s| s,
        );
        let f = only(&b);
        let said = st(f, &["summary"]);
        assert_eq!(st(f, &["gene"]), "HADHB", "{name}");
        assert_eq!(st(f, &["category"]), category, "{name}: {said}");
        assert_eq!(
            said.contains("ClinVar match") || said.contains("another disease-causing change"),
            name == "shared",
            "{name}: {said}"
        );
        assert_eq!(
            coverage(&b, "HADHB")
                .iter()
                .any(|c| st(c, &["note"]).contains("not in HADHB")),
            name == "held",
            "{name}: {:?}",
            coverage(&b, "HADHB")
        );
    }
}

/// Step 06's neighbour note on the synthetic hit chr22:30000210 C>T
/// (SYNTH2) with a called C>G one base away in the same gene; the same
/// hit and neighbour as the og-clinvar, og-render and og-live regressions.
const NEIGHBOUR: &str = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted";

#[test]
fn a_called_neighbour_lowers_the_clinvar_fact_to_medium_and_says_why() {
    let record = |extra: &str| {
        format!(
            r#"{{"stars":1,"chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het",
            "gene":"SYNTH2","significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false{extra}}}"#
        )
    };
    // A read count: the run had reads, so a call over the floor is high.
    let sections = |r: String| {
        format!(
            r#""read_count":{{"state":"ok","data":{{}}}},"clinvar":{{"state":"ok","data":{{"hits":[{r}]}}}}"#
        )
    };
    let synth2 = |b: &Built| -> Value {
        facts(b)
            .iter()
            .find(|f| st(f, &["gene"]) == "SYNTH2")
            .cloned()
            .unwrap_or_else(|| panic!("{:?}", facts(b)))
    };
    let (plain, _) = run("neighbour-none", &sections(record("")));
    let plain = synth2(&plain);
    assert_eq!(st(&plain, &["confidence", "level"]), "high", "{plain:?}");
    let (b, _) = run(
        "neighbour",
        &sections(record(&format!(
            r#","combined_allele":".","neighbour":"{NEIGHBOUR}""#
        ))),
    );
    let f = synth2(&b);
    assert_eq!(st(&f, &["confidence", "level"]), "medium", "{f:?}");
    let basis = st(&f, &["confidence", "basis"]);
    assert!(basis.starts_with("GQ 60, DP 35; "), "{basis}");
    assert!(
        basis.contains("chr22:30000211 C>G")
            && basis.contains("may affect how the ClinVar result is interpreted"),
        "{basis}"
    );
}

/// 20+ nearby calls on a paralog gene (PMS2) must never crowd out
/// the paralog warning or the neighbour qualification inside the 2,000-char
/// confidence.basis limit, for both single facts and paired trans facts.
#[test]
fn many_neighbours_on_paralog_gene_stay_under_basis_cap_and_keep_warnings() {
    use og_summary::collect::sections::{Callability, CatalogRow, Data};

    let catalog = [CatalogRow {
        gene: "PMS2".into(),
        hgnc_id: "HGNC:9122".into(),
        chrom: "chr7".into(),
        start: "5970924".into(),
        reasons: "segdup".into(),
        owner: "parascopy".into(),
        table: None,
    }];
    let dir = folder("paralog-many-neighbours-table", &full_sections());
    let table = dir.join("callability.tsv");
    std::fs::write(
        &table,
        "#chrom\tstart\tend\tregion\t10X\nchr7\t5970924\t6009130\tPMS2\t30947\n",
    )
    .unwrap();
    let collected = Callability::read(&catalog, table.to_str().unwrap()).unwrap();
    let callability = Data::Callability(collected).to_json();
    let data = pycompat::json::dumps(&callability, &pycompat::json::Dump::default()).unwrap();

    // 25 unphased unchecked neighbours -> >2,800 characters raw.
    let entries: Vec<String> = (1..=25)
        .map(|i| {
            format!(
                "a called variant chr7:{} A>G sits {i} bp away (phase unknown; whether it lies in the hit's gene was not checked)",
                5_990_000 + i
            )
        })
        .collect();
    let huge = format!(
        "{}; the screen matched the individual change; it is not known whether the nearby change sits on the same copy, and if it does, it may affect how the ClinVar result is interpreted",
        entries.join("; ")
    );
    assert!(
        huge.len() > 2500,
        "fixture should exceed 2,000 chars: {}",
        huge.len()
    );

    let brca2 = hit("chr13", 32_320_000, "BRCA2", "het", "Pathogenic", 2, None);
    let pms2 = hit("chr7", 5_990_000, "PMS2", "het", "Pathogenic", 2, None).replacen(
        '{',
        &format!(r#"{{"neighbour":"{huge}","#),
        1,
    );
    let sections = swap(
        "callability",
        &format!(r#""callability":{{"state":"ok","data":{data}}}"#),
    )
    .replacen(&brca2, &format!("{brca2},{pms2}"), 1);
    let (b, _) = run("paralog-many-neighbours", &sections);
    let f = facts(&b)
        .iter()
        .find(|f| st(f, &["gene"]) == "PMS2")
        .expect("a PMS2 fact");
    let basis = st(f, &["confidence", "basis"]);
    assert!(
        basis.len() <= 2000,
        "basis exceeded 2000 chars: {}",
        basis.len()
    );
    assert!(
        basis.contains("PMS2 has a near-identical copy elsewhere"),
        "{basis}"
    );
    assert!(
        basis.contains("may affect how the ClinVar result is interpreted"),
        "neighbour qualification was cut off: {basis}"
    );
    assert!(
        basis.contains("chr7:5990001 A>G"),
        "first locus missing: {basis}"
    );
    assert!(
        basis.contains("; and ") && basis.contains(" more"),
        "truncation count missing: {basis}"
    );

    // Trans pair where BOTH variants carry >2,500 chars of neighbours on a paralog gene.
    let sites = [5_990_000, 5_990_400];
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr7:{pos} {reference}>{alternate}")
    });
    let rows = keys
        .iter()
        .map(|key| {
            format!(
                r#"{{"gene":"PMS2","variant":"{key}","genotype":"het",
        "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let hits = sites
        .iter()
        .map(|&pos| {
            hit("chr7", pos, "PMS2", "het", "Pathogenic", 2, None).replacen(
                '{',
                &format!(r#"{{"neighbour":"{huge}","#),
                1,
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (pair_b, _) = run(
        "paralog-pair-many-neighbours",
        &format!(
            r#""callability":{{"state":"ok","data":{data}}},
            "clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
            "carrier":{{"state":"ok","data":{{"hom_or_hemizygous":[{rows}]}}}}"#
        ),
    );
    let pair = fact(&pair_b, "monogenic_pathogenic", "PMS2");
    assert_eq!(pair.len(), 1);
    let pair_basis = st(pair[0], &["confidence", "basis"]);
    assert!(
        pair_basis.len() <= 2000,
        "pair basis exceeded 2000 chars: {}",
        pair_basis.len()
    );
    assert!(
        pair_basis.contains("PMS2 has a near-identical copy elsewhere"),
        "{pair_basis}"
    );
    assert!(
        pair_basis.contains("Variant 1: the screen matched the individual change"),
        "{pair_basis}"
    );
    assert!(
        pair_basis.contains("Variant 2: the screen matched the individual change"),
        "{pair_basis}"
    );
    assert!(
        pair_basis.contains("; and ") && pair_basis.contains(" more"),
        "{pair_basis}"
    );
}

#[test]
fn a_trans_pair_keeps_each_called_neighbour() {
    let sites = [117_300_000, 117_300_400];
    let notes = [1, 2].map(|i| {
        og_summary::collect::clinvar::neighbour_note_for_gene(
            format!("chr7:{}:A:G:{i}:unknown:same_gene", 117_300_500 + i).as_bytes(),
            None,
        )
        .unwrap()
    });
    let keys = sites.map(|pos| {
        let (reference, alternate) = snv(pos);
        format!("chr7:{pos} {reference}>{alternate}")
    });
    let rows = keys
        .iter()
        .map(|key| {
            format!(
                r#"{{"gene":"CFTR","variant":"{key}","genotype":"het",
        "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
                keys[0], keys[1]
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    for mask in 0..4 {
        let hits = sites
            .iter()
            .enumerate()
            .map(|(i, &pos)| {
                let mut h = hit("chr7", pos, "CFTR", "het", "Pathogenic", 2, None);
                if mask & (1 << i) != 0 {
                    h = h.replacen('{', &format!(r#"{{"neighbour":"{}","#, notes[i]), 1);
                }
                h
            })
            .collect::<Vec<_>>()
            .join(",");
        let (b, _) = run(
            &format!("pair-neighbour-{mask}"),
            &format!(
                r#""clinvar":{{"state":"ok","data":{{"hits":[{hits}]}}}},
            "carrier":{{"state":"ok","data":{{"hom_or_hemizygous":[{rows}]}}}}"#
            ),
        );
        let calls = fact(&b, "monogenic_pathogenic", "CFTR");
        assert_eq!(calls.len(), 1);
        assert_eq!(arr(calls[0], "variants").len(), 2);
        let Some(Value::Str(basis)) = get(calls[0], &["confidence", "basis"]) else {
            panic!()
        };
        assert!(basis.contains("supports the phase"));
        for i in 0..2 {
            assert_eq!(
                basis.contains(&format!("chr7:{} A>G", 117_300_501 + i)),
                mask & (1 << i) != 0
            );
        }
    }
}

/// One ClinVar hit with reads, and its fact's confidence.
fn neighbour_confidence(name: &str, record: &str, gene: &str) -> (String, String) {
    let (b, _) = run(
        name,
        &format!(
            r#""read_count":{{"state":"ok","data":{{}}}},{}"#,
            clinvar(record)
        ),
    );
    let f = facts(&b)
        .iter()
        .find(|f| st(f, &["gene"]) == gene)
        .unwrap_or_else(|| panic!("{:?}", facts(&b)));
    (
        st(f, &["confidence", "level"]).to_owned(),
        st(f, &["confidence", "basis"]).to_owned(),
    )
}

/// A hit in two genes whose called neighbour lies in one of them only, with
/// no carrier row to give the note of a gene.
#[test]
fn a_neighbour_in_another_gene_of_the_hit_does_not_lower_the_confidence() {
    let record = |gene: &str| {
        let note = og_summary::collect::clinvar::neighbour_note_for_gene(
            format!("chr22:30000211:C:G:1:unknown:in+{gene}").as_bytes(),
            None,
        )
        .unwrap();
        hit(
            "chr22",
            30_000_210,
            "SYNTH1,SYNTH2",
            "het",
            "Pathogenic",
            1,
            None,
        )
        .replacen('{', &format!(r#"{{"neighbour":"{note}","#), 1)
    };
    let (level, basis) = neighbour_confidence("near-other-gene", &record("SYNTH2"), "SYNTH1");
    assert_eq!(level, "high", "{basis}");
    assert!(!basis.contains("30000211"), "{basis}");
    let (level, basis) = neighbour_confidence("near-own-gene", &record("SYNTH1"), "SYNTH1");
    assert_eq!(level, "medium", "{basis}");
    assert!(
        basis.contains("chr22:30000211 C>G sits 1 bp away (phase unknown, in SYNTH1)"),
        "{basis}"
    );
}

/// The same for the parts of a combined allele, in its note and in the reason
/// for its doubt.
#[test]
fn a_combined_part_inside_a_sensitive_gene_is_not_named_in_another_genes_fact() {
    let record = hit("chr3", 46_884_180, "PTH1R", "het", "Pathogenic", 1, None).replacen(
        '{',
        r#"{"joined":true,"phase_unresolved":true,
            "combined_allele":"combined allele of chr3:46884178 GTT>G + chr3:46884188 G>A; unphased, so the parts may sit on different haplotypes",
            "call_doubt":"chr3:46884178 GTT>G: few reads","#,
        1,
    );
    let (_, basis) = neighbour_confidence("combined-near-sensitive", &record, "PTH1R");
    assert!(
        !basis.contains("46884178") && basis.contains("chr3:46884188 G>A"),
        "{basis}"
    );
    assert!(basis.contains("few reads"), "{basis}");
}

/// PTH1R overlaps MYL3, a gene OwnHealth treats as sensitive: a fact of PTH1R
/// gives no position in it, nor in the 2,000 bases beside it that count as it.
#[test]
fn a_neighbour_inside_a_sensitive_gene_is_not_named_in_another_genes_fact() {
    let note = |tag: &str| {
        og_summary::collect::clinvar::neighbour_note_for_gene(tag.as_bytes(), None).unwrap()
    };
    let record = |gene: &str, pos: u64, tag: &str| {
        hit("chr3", pos, gene, "het", "Pathogenic", 1, None).replacen(
            '{',
            &format!(r#"{{"neighbour":"{}","#, note(tag)),
            1,
        )
    };
    let inside = "chr3:46884175:G:A:7:unknown:same_gene";
    let outside = "chr3:46884188:G:A:6:unknown:same_gene";
    let (_, basis) = neighbour_confidence(
        "near-sensitive",
        &record("PTH1R", 46_884_182, &format!("{inside}|{outside}")),
        "PTH1R",
    );
    assert!(
        !basis.contains("46884175") && basis.contains("chr3:46884188 G>A"),
        "{basis}"
    );
    let (_, basis) = neighbour_confidence(
        "near-sensitive-only",
        &record("PTH1R", 46_884_182, inside),
        "PTH1R",
    );
    assert!(!basis.contains("called variant"), "{basis}");
    // The gene's own fact keeps it.
    let (_, basis) = neighbour_confidence(
        "near-own-sensitive",
        &record("MYL3", 46_884_170, inside),
        "MYL3",
    );
    assert!(basis.contains("chr3:46884175 G>A"), "{basis}");
}
