//! A gene a step of its own calls (Parascopy, pypgx, the copy-number
//! engine) and that step 16b did not read is listed under `not_read_owned`
//! with its owner. Its entry also says which step that is and whether it ran
//! for this sample (`owner_step`, `owner_status`: ran, not run, or from an
//! earlier run, the collector's stale rule), so a gene whose own step never
//! ran no longer reads as handed to a step that answered for it. A Parascopy
//! gene is judged by its own table. The share keeps its four decimals:
//! 0.8988 stays 0.8988.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

/// The columns of step 32's summary these tests fill.
const PYPGX: &str = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n";

/// The columns of step 35's Parascopy tables.
const PARASCOPY: &str = "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\n";

/// A region of a Parascopy table that is not SMN1's.
fn region(filter: &str, copies: &str, quality: &str) -> String {
    format!("chr9\t1000\t2000\tX\t{filter}\t{copies}\t{quality}\tPASS\t2,2\t30,30\t.\n")
}

/// The SMN table: SMN1 and SMN2 with a copy number each, at exon 7.
fn smn(copies: &str, qualities: &str) -> String {
    format!(
        "{PARASCOPY}chr5\t70925000\t70953000\tSMN1\tPASS\t4\t40\tPASS\t{copies}\t{qualities}\tchr5:70049000-70077000:-\n"
    )
}

/// Step 35's gene-dosage table.
fn dosage(hp: &str, ccl3l1: &str) -> String {
    format!(
        "locus\tstatus\tcopies\testimate\treason\treading\n\
         HP\t{hp}\t.\t.\tlow_control_depth\t.\nCCL3L1\t{ccl3l1}\t.\t.\tlow_control_depth\t.\n"
    )
}

/// Step 41's table with an RhD row.
fn blood(rhd: &str) -> String {
    format!(
        "system\tphenotype\tgenotype\tconfidence\tnote\nABO\tA\tA/O\thigh\t.\nRhD\t{rhd}\t.\t.\t.\n"
    )
}

const CALLED: &str = "metric\tvalue\nstatus\tcalled\n";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!(
            "og-callability-honesty-{}-{tag}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put(&self, rel: &str, body: &[u8]) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
    fn put_gz(&self, rel: &str, text: &str) {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        self.put(rel, &e.finish().unwrap());
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The shipped catalog's rows: gene, chrom, start, end, owner, reasons.
fn catalog() -> Vec<[String; 6]> {
    let text = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            [f[0], f[2], f[3], f[4], f[6], f[5]].map(str::to_owned)
        })
        .collect()
}

/// A sample folder with step 16b's table at `table` (under `mosdepth/` or
/// `coverage/`): every catalog gene with a position, `ok` of its bases at
/// 10x, as a share of each gene's length.
fn folder(tag: &str, table: &str, ok: impl Fn(&str, i64) -> i64) -> Dir {
    let d = Dir::new(tag);
    let mut bed = String::from("#chrom\tstart\tend\tregion\t10X\n");
    for [gene, chrom, start, end, ..] in catalog() {
        if start == "." {
            continue;
        }
        let (s, e): (i64, i64) = (start.parse().unwrap(), end.parse().unwrap());
        bed.push_str(&format!(
            "{chrom}\t{s}\t{e}\t{gene}\t{}\n",
            ok(&gene, e - s)
        ));
    }
    d.put_gz(&format!("{table}/S_callability.bed.gz"), &bed);
    d
}

fn collect(d: &Dir) -> Value {
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::A,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn get<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key} in {v:?}")),
        _ => panic!("not an object: {v:?}"),
    }
}

fn items(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => panic!("not a list: {v:?}"),
    }
}

fn st(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a string: {v:?}"),
    }
}

/// `not_read_owned` of the summary: (gene, owner, owner_step, owner_status).
fn owned(v: &Value) -> Vec<(String, String, String, String)> {
    let data = get(get(get(v, "sections"), "callability"), "data");
    items(get(data, "not_read_owned"))
        .iter()
        .map(|g| {
            (
                st(get(g, "gene")).to_owned(),
                st(get(g, "owner")).to_owned(),
                st(get(g, "owner_step")).to_owned(),
                st(get(g, "owner_status")).to_owned(),
            )
        })
        .collect()
}

/// The owned hard-to-read genes of the catalog, with a position or not (an ALT-only
/// gene step 08 types).
fn owned_in_catalog() -> usize {
    catalog()
        .iter()
        .filter(|r| r[4] != "." && r[5] != "clinical_panel")
        .count()
}

#[test]
fn an_owned_gene_whose_step_never_ran_says_not_run() {
    let d = folder("never", "mosdepth", |_, _| 0);
    let got = owned(&collect(&d));
    assert_eq!(got.len(), owned_in_catalog());
    assert!(got.len() >= 50, "the catalog owns {} genes", got.len());
    for (gene, owner, step, status) in &got {
        assert_eq!(status, "not run", "{gene} ({owner}, step {step})");
    }
    let step = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.2.clone());
    assert_eq!(step("SMN1").as_deref(), Some("35"));
    assert_eq!(step("CYP2D6").as_deref(), Some("32"));
    assert_eq!(step("HBA1").as_deref(), Some("35"));
    assert_eq!(step("LPA").as_deref(), Some("46"));
    assert_eq!(step("RHD").as_deref(), Some("41"));
}

/// The `table` column of step 35's Parascopy catalog: one table per row.
fn parascopy_tables() -> Vec<String> {
    let text = fs::read_to_string(format!("{REPO}/assets/paralog_loci.tsv")).unwrap();
    let mut rows = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let col = head.iter().position(|h| *h == "table").unwrap();
    rows.map(|l| l.split('\t').nth(col).unwrap().to_owned())
        .collect()
}

#[test]
fn an_owned_gene_whose_step_ran_says_ran() {
    // the Nextflow layout: the table under coverage/
    let d = folder("ran", "coverage", |_, _| 0);
    let locus = format!("{PARASCOPY}{}", region("PASS", "4", "40"));
    for t in parascopy_tables() {
        d.put(&format!("paralogs/S_{t}_copy_number.tsv"), locus.as_bytes());
    }
    let hla = "HLA-DRB3\t1\tHLA-DRB3*02:02\t9\t30\t.\t0\t-1\n\
               HLA-DRB4\t1\tHLA-DRB4*01:03\t9\t30\t.\t0\t-1\n";
    for (f, text) in [
        ("paralogs/S_smn_copy_number.tsv", &*smn("2,2", "30,30")),
        ("paralogs/S_hba_copy_number.tsv", CALLED),
        ("paralogs/S_cyp21a2_psv.tsv", CALLED),
        ("paralogs/S_cn_dosage.tsv", &dosage("called", "called")),
        ("bloodtype/S_bloodtype.tsv", &blood("D+")),
        ("hla/S_hla_genotype.tsv", hla),
    ] {
        d.put(f, text.as_bytes());
    }
    // A KIR gene ran only when T1K typed it.
    let kir: String = catalog()
        .iter()
        .filter(|r| r[4] == "kir")
        .map(|r| format!("{}\t1\t{}*001\t5\t30\t.\t0\t-1\n", r[0], r[0]))
        .collect();
    d.put("kir/S_kir_genotype.tsv", kir.as_bytes());
    // So did a pypgx gene with a call, and LPA with a KIV-2 count.
    let pypgx: String = catalog()
        .iter()
        .filter(|r| r[4] == "pypgx")
        .map(|r| format!("{}\t*1/*2\tN/A\tNormal\tBAM\tcalled\n", r[0]))
        .collect();
    d.put(
        "pypgx/S_pypgx_summary.tsv",
        format!("{PYPGX}{pypgx}").as_bytes(),
    );
    d.put(
        "lpa/S_lpa_kiv2.tsv",
        b"metric\tvalue\nstatus\testimated\nkiv2_copies\t35.0\n",
    );
    let got = owned(&collect(&d));
    assert_eq!(got.len(), owned_in_catalog());
    for (gene, owner, step, status) in &got {
        assert_eq!(status, "ran", "{gene} ({owner}, step {step})");
    }
}

#[test]
fn each_owner_is_judged_by_its_own_file() {
    // step 35's HBA table and step 35b's Paraphase table share paralogs/, and
    // neither is a Parascopy answer; CPIC's comparison shares pypgx/.
    let d = folder("own-file", "mosdepth", |_, _| 0);
    d.put("paralogs/S_hba_copy_number.tsv", CALLED.as_bytes());
    d.put("paralogs/S_paraphase_copy_number.tsv", b"x\n");
    d.put("pypgx/S_pharmcat_comparison.tsv", b"x\n");
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("HBA1"), "ran");
    assert_eq!(status("HBA2"), "ran");
    assert_eq!(status("SMN1"), "not run");
    assert_eq!(status("CYP2D6"), "not run");
    assert_eq!(status("LPA"), "not run");
    for (gene, owner, _, status) in &got {
        if owner == "parascopy" || owner == "pypgx" {
            assert_eq!(status, "not run", "{gene} ({owner})");
        }
    }
}

/// HLA-DRB3, HLA-DRB4 and the KIR genes only ALT scaffolds hold are not
/// on the no-ALT reference, but step 08 types them with T1K: they are
/// owned, never "no other step calls them".
#[test]
fn step_08_owns_the_alt_only_hla_and_kir_genes() {
    let d = folder("t1k", "mosdepth", |_, _| 0);
    d.put(
        "hla_t1k/S_hla_genotype.tsv",
        b"HLA-DRB3\t1\tHLA-DRB3*02:02\t9\t30\t.\t0\t-1\nHLA-DRB4\t0\t.\t0\t-1\t.\t0\t-1\n",
    );
    let v = collect(&d);
    let got = owned(&v);
    let row = |g: &str| got.iter().find(|r| r.0 == g).cloned().unwrap();
    assert_eq!(
        row("HLA-DRB3"),
        ("HLA-DRB3".into(), "hla".into(), "08".into(), "ran".into())
    );
    assert_eq!(row("HLA-DRB4").3, "gave no call");
    // The KIR pass is opt-in and did not run.
    assert_eq!(
        row("KIR2DS1"),
        (
            "KIR2DS1".into(),
            "kir".into(),
            "08".into(),
            "not run".into()
        )
    );
    assert_eq!(row("KIR3DS1").3, "not run");
    let data = get(get(get(&v, "sections"), "callability"), "data");
    let unowned: Vec<&str> = items(get(data, "not_read"))
        .iter()
        .map(|g| st(get(g, "gene")))
        .collect();
    for g in ["HLA-DRB3", "HLA-DRB4", "KIR2DL2", "KIR2DL5A", "KIR2DS1"] {
        assert!(!unowned.contains(&g), "{g} is listed as no other step's");
    }
    // An ALT-only gene no step types stays there.
    assert!(unowned.contains(&"LILRA3"), "{unowned:?}");
}

/// Step 08's KIR pass can run and type no allele for a gene (too few
/// reads, or none resolved): that gene got no call from its own step, so
/// it is never "ran", which the report reads as "called by a step of their
/// own".
#[test]
fn a_kir_gene_t1k_typed_no_allele_for_is_no_call() {
    let d = folder("kir-none", "mosdepth", |_, _| 0);
    d.put(
        "kir_t1k/S_kir_genotype.tsv",
        b"# KIR not typed: T1K found too few reads\n",
    );
    let got = owned(&collect(&d));
    let kir: Vec<_> = got.iter().filter(|r| r.1 == "kir").collect();
    assert_eq!(kir.len(), 8, "{got:?}");
    for (gene, _, step, status) in kir {
        assert_eq!(
            (step.as_str(), status.as_str()),
            ("08", "gave no call"),
            "{gene}"
        );
    }
    // One gene typed, one row with no allele, the rest absent.
    let d = folder("kir-some", "mosdepth", |_, _| 0);
    d.put(
        "kir/S_kir_genotype.tsv",
        b"KIR2DS1\t2\tKIR2DS1*001\t5\t30\t.\t0\t-1\nKIR2DS2\t0\t.\t0\t-1\t.\t0\t-1\n",
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("KIR2DS1"), "ran");
    assert_eq!(status("KIR2DS2"), "gave no call");
    assert_eq!(status("KIR3DS1"), "gave no call");
}

/// T1K can write only tied quality-0 candidates for one KIR gene next to a
/// real call for another. The KIR section reads that gene as low
/// confidence, so its own step gave it no call: it is never "ran".
#[test]
fn a_kir_gene_with_only_quality_zero_candidates_is_no_call() {
    let d = folder("kir-q0", "mosdepth", |_, _| 0);
    d.put(
        "kir_t1k/S_kir_genotype.tsv",
        concat!(
            "KIR2DS1\t2\tKIR2DS1*001\t5\t30\t.\t0\t-1\n",
            "KIR2DS2\t2\tKIR2DS2*001,KIR2DS2*002,KIR2DS2*003,KIR2DS2*004\t5\t0\tKIR2DS2*005\t5\t-1\n",
            "KIR3DS1\t2\tKIR3DS1*013\t9\t12\tKIR3DS1*014,KIR3DS1*055\t3\t0\n",
        )
        .as_bytes(),
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("KIR2DS1"), "ran");
    assert_eq!(status("KIR2DS2"), "gave no call");
    // One allele above quality 0 is a call for the gene.
    assert_eq!(status("KIR3DS1"), "ran");
}

/// Step 32's table can hold a row with no result: pypgx failed, the depth
/// check did, or the gene is not callable on the reference. That gene got no
/// call from its own step. A copy number without two star alleles is one.
#[test]
fn a_pypgx_gene_without_a_result_is_no_call() {
    let d = folder("pypgx-none", "mosdepth", |_, _| 0);
    d.put(
        "pypgx/S_pypgx_summary.tsv",
        format!(
            "{PYPGX}GSTM1\tIndeterminate\tIndeterminate\tWholeDel1\tBAM\tno call\n\
             UGT2B17\t*1/*2\tN/A\tN/A\tVCF\tcalled\n\
             CYP2A6\tFAILED\tFAILED\tFAILED\tBAM\tfailed\n\
             CYP2B6\tIndeterminate\tIndeterminate (depth check)\tN/A (depth check)\tBAM\tno call (depth check)\n\
             UGT1A4\tN/A\tN/A\tN/A\tBAM\tnot callable on this reference\n\
             CYP2D6\tIndeterminate (CYP2D6 depth check)\tN/A\tN/A\tBAM\tno call\n\
             UGT2B15\tIndeterminate\tIndeterminate\tIndeterminate\tBAM\tno call\n"
        )
        .as_bytes(),
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("GSTM1"), "ran");
    assert_eq!(status("UGT2B17"), "ran");
    // SULT1A1 has no row at all.
    for gene in ["CYP2A6", "CYP2B6", "UGT1A4", "CYP2D6", "UGT2B15", "SULT1A1"] {
        assert_eq!(status(gene), "gave no call", "{gene}");
    }
}

/// Step 46 writes its table also when it has no KIV-2 count.
#[test]
fn lpa_ran_only_with_a_kiv2_count() {
    for (value, want) in [
        ("estimated", "ran"),
        ("too little depth", "gave no call"),
        ("not assessed", "gave no call"),
        ("something else", "unknown"),
    ] {
        let d = folder("kiv2", "mosdepth", |_, _| 0);
        d.put(
            "lpa/S_lpa_kiv2.tsv",
            format!("metric\tvalue\nstatus\t{value}\n").as_bytes(),
        );
        let got = owned(&collect(&d));
        let lpa = got.iter().find(|r| r.0 == "LPA").unwrap();
        assert_eq!(lpa.3, want, "{value}");
    }
}

/// Every other owner writes its file also when it has no result: such a gene
/// is no call, and a file that cannot be read leaves it unknown.
#[test]
fn an_owner_ran_only_with_a_result_for_the_gene() {
    let na = "metric\tvalue\nstatus\tnot assessed\nmessage\tnot assessed: too few reads\n";
    let gba1 = "paralogs/S_gba1_copy_number.tsv";
    let smn_table = "paralogs/S_smn_copy_number.tsv";
    let rows = |rows: &[String]| format!("{PARASCOPY}{}", rows.concat());
    let none = "gave no call";
    let mut failures = Vec::new();
    for (file, text, want) in [
        (gba1, rows(&[region("PASS", "4", "40")]), &[("GBA1", "ran")][..]),
        // A part of the regions is a result, as the Parascopy section reads it.
        (
            gba1,
            rows(&[region("PASS", "4", "40"), region("PASS", "4", "12")]),
            &[("GBA1", "ran")],
        ),
        (gba1, rows(&[region("LowQual", "4", "40")]), &[("GBA1", none)]),
        (
            gba1,
            rows(&[region("not assessed: no read over it", ".", ".")]),
            &[("GBA1", none)],
        ),
        (gba1, rows(&[]), &[("GBA1", none)]),
        (gba1, "x\n".into(), &[("GBA1", "unknown")]),
        (smn_table, smn("2,2", "30,30"), &[("SMN1", "ran"), ("SMN2", "ran")]),
        (smn_table, smn("2,2", "30,9"), &[("SMN1", "ran"), ("SMN2", none)]),
        (smn_table, smn("?,?", "0,0"), &[("SMN1", none), ("SMN2", none)]),
        (smn_table, rows(&[region("PASS", "4", "40")]), &[("SMN1", none), ("SMN2", none)]),
        (smn_table, "x\n".into(), &[("SMN1", "unknown"), ("SMN2", "unknown")]),
        ("paralogs/S_hba_copy_number.tsv", na.into(), &[("HBA1", none), ("HBA2", none)]),
        ("paralogs/S_hba_copy_number.tsv", "x\n".into(), &[("HBA1", "unknown"), ("HBA2", "unknown")]),
        ("paralogs/S_cyp21a2_psv.tsv", na.into(), &[("CYP21A2", none)]),
        ("paralogs/S_cyp21a2_psv.tsv", "x\n".into(), &[("CYP21A2", "unknown")]),
        ("paralogs/S_cyp21a2_psv.tsv", "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t2\nfinding\tnone\n".into(), &[("CYP21A2", "ran")]),
        // One copy beside the finding none contradicts itself: its section
        // is not assessed, so it is no call here.
        ("paralogs/S_cyp21a2_psv.tsv", "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t1\nfinding\tnone\n".into(), &[("CYP21A2", none)]),
        (
            "paralogs/S_cn_dosage.tsv",
            dosage("called", "not assessed"),
            &[("HP", "ran"), ("CCL3L3", none)],
        ),
        ("paralogs/S_cn_dosage.tsv", "x\n".into(), &[("HP", "unknown"), ("CCL3L3", "unknown")]),
        ("bloodtype/S_bloodtype.tsv", blood("not determined"), &[("RHD", none)]),
        ("bloodtype/S_bloodtype.tsv", blood("not assessed"), &[("RHD", none)]),
        ("bloodtype/S_bloodtype.tsv", "x\n".into(), &[("RHD", "unknown")]),
        (
            "hla_t1k/S_hla_genotype.tsv",
            "HLA-DRB1\t1\tHLA-DRB1*15:01\t9\t30\t.\t0\t-1\nHLA-DRB3\t1\tHLA-DRB3*01:01,HLA-DRB3*02:02\t9\t0\t.\t0\t-1\n".into(),
            &[("HLA-DRB3", none), ("HLA-DRB4", none)],
        ),
        ("hla_t1k/S_hla_genotype.tsv", "x\n".into(), &[("HLA-DRB3", "unknown"), ("HLA-DRB4", "unknown")]),
    ] {
        let d = folder("owner-result", "mosdepth", |_, _| 0);
        d.put(file, text.as_bytes());
        let got = owned(&collect(&d));
        for (gene, status) in want {
            let is = &got.iter().find(|r| r.0 == *gene).unwrap().3;
            if is != status {
                failures.push(format!("{gene} is {is}, not {status}, with {file}:\n{text}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn a_parascopy_gene_is_judged_by_its_own_table() {
    // GBA1's table is there, SMN1's is not: step 35 answered GBA1 only.
    let d = folder("own-table", "mosdepth", |_, _| 0);
    let locus = format!("{PARASCOPY}{}", region("PASS", "4", "40"));
    d.put("paralogs/S_gba1_copy_number.tsv", locus.as_bytes());
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("GBA1"), "ran");
    assert_eq!(status("SMN1"), "not run");
    assert_eq!(status("SMN2"), "not run");
}

#[test]
fn a_table_from_an_earlier_run_of_a_failed_step_says_so() {
    // step 35 failed in this run; SMN1's table is left from an earlier run,
    // GBA1's was written in this run before the step failed. The collector
    // calls such a section stale; the owned gene says the same.
    let d = folder("earlier", "mosdepth", |_, _| 0);
    let now = std::time::SystemTime::now();
    let started = now.duration_since(std::time::UNIX_EPOCH).unwrap().as_secs() - 60;
    d.put(
        "logs/run_status.tsv",
        format!("meta\tstarted_epoch\t{started}\nstep\t35\tfailed (exit 1)\n").as_bytes(),
    );
    d.put("paralogs/S_smn_copy_number.tsv", b"x\n");
    let locus = format!("{PARASCOPY}{}", region("PASS", "4", "40"));
    d.put("paralogs/S_gba1_copy_number.tsv", locus.as_bytes());
    fs::File::options()
        .write(true)
        .open(d.0.join("paralogs/S_smn_copy_number.tsv"))
        .unwrap()
        .set_modified(now - std::time::Duration::from_secs(3600))
        .unwrap();
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("SMN1"), "from an earlier run");
    assert_eq!(status("SMN2"), "from an earlier run");
    assert_eq!(status("GBA1"), "ran");
    assert_eq!(status("CYP2D6"), "not run");
}

#[test]
fn a_share_under_ninety_percent_keeps_four_decimals() {
    // 8988 of 10000 bases: 0.8988, not 0.9 and not read
    let d = folder("share", "mosdepth", |g, n| {
        if g == "SMN1" { n * 8988 / 10000 } else { 0 }
    });
    let v = collect(&d);
    let data = get(get(get(&v, "sections"), "callability"), "data");
    let smn1 = items(get(data, "not_read_owned"))
        .iter()
        .find(|g| st(get(g, "gene")) == "SMN1")
        .expect("SMN1 is listed");
    let [_, _, start, end, ..] = catalog().into_iter().find(|r| r[0] == "SMN1").unwrap();
    let n: i64 = end.parse::<i64>().unwrap() - start.parse::<i64>().unwrap();
    let want = ((n * 8988 / 10000) as f64 / n as f64 * 10000.0).round() / 10000.0;
    assert_eq!(want, 0.8988, "SMN1 is {n} bases long");
    assert_eq!(get(smn1, "share"), &Value::Float(0.8988));
    assert_eq!(st(get(smn1, "status")), "not read");
}

/// A KIR table that is there but cannot be read (here a cut-off gzip
/// stream) says nothing about the KIR genes: each is unknown, never "gave
/// no call", which would read as T1K having typed none of them.
#[test]
fn an_unreadable_kir_table_leaves_each_kir_gene_unknown() {
    let d = folder("kir-unreadable", "mosdepth", |_, _| 0);
    d.put(
        "kir_t1k/S_kir_genotype.tsv",
        b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03not a deflate stream",
    );
    let got = owned(&collect(&d));
    let kir: Vec<_> = got.iter().filter(|r| r.1 == "kir").collect();
    assert_eq!(kir.len(), 8, "{got:?}");
    for (gene, _, step, status) in kir {
        assert_eq!(
            (step.as_str(), status.as_str()),
            ("08", "unknown"),
            "{gene}"
        );
    }
    // A readable table with no allele for a gene is still no call.
    let d = folder("kir-readable", "mosdepth", |_, _| 0);
    d.put_gz(
        "kir_t1k/S_kir_genotype.tsv",
        "KIR2DS1\t2\tKIR2DS1*001\t5\t30\t.\t0\t-1\n",
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("KIR2DS1"), "ran");
    assert_eq!(status("KIR2DS2"), "gave no call");
}
