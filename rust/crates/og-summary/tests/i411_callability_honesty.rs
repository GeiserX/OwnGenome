//! A gene a step of its own calls (Parascopy, pypgx, the copy-number
//! engine) and that step 16b did not read is listed under `not_read_owned`
//! with its owner. Its entry also says which step that is and whether it ran
//! for this sample (`owner_step`, `owner_status`: usable result, no result,
//! not run, or from an earlier run, the collector's stale rule), so a gene
//! whose own step never ran or gave no call no longer reads as handed to a
//! step that answered for it. The owner's table is read: its being there is
//! not a result. A Parascopy
//! gene is judged by its own table. The share keeps its four decimals:
//! 0.8988 stays 0.8988.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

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

/// The shipped catalog's rows: gene, chrom, start, end, owner.
fn catalog() -> Vec<[String; 5]> {
    let text = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            [f[0], f[2], f[3], f[4], f[6]].map(str::to_owned)
        })
        .collect()
}

/// A sample folder with step 16b's table at `table` (under `mosdepth/` or
/// `coverage/`): every catalog gene with a position, `ok` of its bases at
/// 10x, as a share of each gene's length.
fn folder(tag: &str, table: &str, ok: impl Fn(&str, i64) -> i64) -> Dir {
    let d = Dir::new(tag);
    let mut bed = String::from("#chrom\tstart\tend\tregion\t10X\n");
    for [gene, chrom, start, end, _] in catalog() {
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

/// The header of a Parascopy copy-number table, as step 35 writes it.
const PARASCOPY_HEAD: &str = "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\n";

/// A table at `rel` with a usable call for every gene its owner answers for.
fn usable(rel: &str) -> String {
    if rel.ends_with("_hba_copy_number.tsv") || rel.ends_with("_cyp21a2_psv.tsv") {
        "metric\tvalue\nstatus\tcalled\n".to_owned()
    } else if rel.ends_with("_copy_number.tsv") {
        format!("{PARASCOPY_HEAD}chr1\t100\t200\tX\tPASS\t4\t40\tPASS\t2,2\t30\t.\n")
    } else if rel.ends_with("_cn_dosage.tsv") {
        let mut t = String::from("locus\tstatus\tcopies\testimate\treason\treading\n");
        for l in ["HP", "CCL3L1", "LCE3BC"] {
            t.push_str(&format!("{l}\tcalled\t2\t2.01\t.\t.\n"));
        }
        t
    } else if rel.ends_with("_pypgx_summary.tsv") {
        let mut t = String::from("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n");
        for [gene, _, _, _, owner] in catalog() {
            if owner == "pypgx" {
                t.push_str(&format!(
                    "{gene}\t*1/*1\tNormal Metabolizer\tNormal\tpypgx\tcalled\n"
                ));
            }
        }
        t
    } else if rel.ends_with("_lpa_kiv2.tsv") {
        "metric\tvalue\nstatus\testimated\nkiv2_copies\t30\n".to_owned()
    } else if rel.ends_with("_bloodtype.tsv") {
        "system\tphenotype\tgenotype\tconfidence\nRhD\tRhD positive\tRHD/RHD\thigh\n".to_owned()
    } else {
        panic!("no usable table for {rel}")
    }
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

/// The owned genes of the catalog that have a position.
fn owned_in_catalog() -> usize {
    catalog()
        .iter()
        .filter(|r| r[4] != "." && r[2] != ".")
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
fn an_owned_gene_whose_step_gave_a_call_says_usable_result() {
    // the Nextflow layout: the table under coverage/
    let d = folder("ran", "coverage", |_, _| 0);
    for t in parascopy_tables() {
        let rel = format!("paralogs/S_{t}_copy_number.tsv");
        d.put(&rel, usable(&rel).as_bytes());
    }
    for f in [
        "paralogs/S_hba_copy_number.tsv",
        "paralogs/S_cyp21a2_psv.tsv",
        "paralogs/S_cn_dosage.tsv",
        "pypgx/S_pypgx_summary.tsv",
        "lpa/S_lpa_kiv2.tsv",
        "bloodtype/S_bloodtype.tsv",
    ] {
        d.put(f, usable(f).as_bytes());
    }
    let got = owned(&collect(&d));
    assert_eq!(got.len(), owned_in_catalog());
    for (gene, owner, step, status) in &got {
        assert_eq!(status, "usable result", "{gene} ({owner}, step {step})");
    }
}

#[test]
fn each_owner_is_judged_by_its_own_file() {
    // step 35's HBA table and step 35b's Paraphase table share paralogs/, and
    // neither is a Parascopy answer; CPIC's comparison shares pypgx/.
    let d = folder("own-file", "mosdepth", |_, _| 0);
    d.put(
        "paralogs/S_hba_copy_number.tsv",
        usable("paralogs/S_hba_copy_number.tsv").as_bytes(),
    );
    d.put(
        "paralogs/S_paraphase_copy_number.tsv",
        usable("paralogs/S_paraphase_copy_number.tsv").as_bytes(),
    );
    d.put("pypgx/S_pharmcat_comparison.tsv", b"x\n");
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("HBA1"), "usable result");
    assert_eq!(status("HBA2"), "usable result");
    assert_eq!(status("SMN1"), "not run");
    assert_eq!(status("CYP2D6"), "not run");
    assert_eq!(status("LPA"), "not run");
    for (gene, owner, _, status) in &got {
        if owner == "parascopy" || owner == "pypgx" {
            assert_eq!(status, "not run", "{gene} ({owner})");
        }
    }
}

#[test]
fn a_parascopy_gene_is_judged_by_its_own_table() {
    // GBA1's table is there, SMN1's is not: step 35 answered GBA1 only.
    let d = folder("own-table", "mosdepth", |_, _| 0);
    d.put(
        "paralogs/S_gba1_copy_number.tsv",
        usable("paralogs/S_gba1_copy_number.tsv").as_bytes(),
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("GBA1"), "usable result");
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
    for t in ["smn", "gba1"] {
        let rel = format!("paralogs/S_{t}_copy_number.tsv");
        d.put(&rel, usable(&rel).as_bytes());
    }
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
    assert_eq!(status("GBA1"), "usable result");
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
    let [_, _, start, end, _] = catalog().into_iter().find(|r| r[0] == "SMN1").unwrap();
    let n: i64 = end.parse::<i64>().unwrap() - start.parse::<i64>().unwrap();
    let want = ((n * 8988 / 10000) as f64 / n as f64 * 10000.0).round() / 10000.0;
    assert_eq!(want, 0.8988, "SMN1 is {n} bases long");
    assert_eq!(get(smn1, "share"), &Value::Float(0.8988));
    assert_eq!(st(get(smn1, "status")), "not read");
}

#[test]
fn an_owner_table_without_a_result_for_the_gene_says_no_result() {
    // Step 35 writes PMS2's table also when it could not assess the locus,
    // with one `not assessed` row; GBA1's table holds a call. pypgx's shared
    // summary has a call for CYP2C19 only: CYP2D6 is Indeterminate, CYP2B6
    // FAILED, and CYP2A6 has no row. HBA's table says not assessed.
    let d = folder("no-result", "mosdepth", |_, _| 0);
    let head = PARASCOPY_HEAD;
    d.put(
        "paralogs/S_pms2_pms2cl_copy_number.tsv",
        format!("{head}chr7\t5896086\t5986844\tPMS2\tnot assessed: no reads\t.\t.\tnot assessed: no reads\t.\t.\t.\n").as_bytes(),
    );
    d.put(
        "paralogs/S_gba1_copy_number.tsv",
        format!("{head}chr1\t155231479\t155244699\tGBA\tPASS\t4\t40\tPASS\t2,2\t30\t.\n")
            .as_bytes(),
    );
    d.put(
        "pypgx/S_pypgx_summary.tsv",
        b"Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
CYP2C19\t*1/*2\tIntermediate Metabolizer\tNormal\tpypgx\tcalled\n\
CYP2D6\tIndeterminate\tIndeterminate\t.\tpypgx\tno call (CYP2D6 depth check)\n\
CYP2B6\tFAILED\t.\t.\tpypgx\tfailed\n",
    );
    d.put(
        "paralogs/S_hba_copy_number.tsv",
        b"metric\tvalue\nstatus\tnot assessed\nmessage\tnot assessed: the HBA1/HBA2 depth check failed\n",
    );
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    assert_eq!(status("PMS2"), "no result");
    assert_eq!(status("GBA1"), "usable result");
    assert_eq!(status("CYP2D6"), "no result");
    assert_eq!(status("CYP2B6"), "no result");
    assert_eq!(status("CYP2A6"), "no result");
    assert_eq!(status("HBA1"), "no result");
    assert_eq!(status("SMN1"), "not run");
}

#[test]
fn a_copy_number_table_without_a_passing_estimate_says_no_result() {
    // Each table is there for this run, so a check of the file alone would
    // count it. None holds a call its own section would show: GBA1's agCN
    // is `.` under PASS, PMS2's region fails its filter, SMN1's quality is
    // under 20, CYP21A2's table is cut short before its status, the LPA
    // KIV-2 table had too little depth, the dosage table has no HP row, the
    // RhD row is not determined, and HBA's table is of an unknown shape.
    let d = folder("no-estimate", "mosdepth", |_, _| 0);
    let rows = [
        ("gba1", "chr1\t1\t2\tGBA\tPASS\t.\t40\tPASS\t.\t30\t.\n"),
        (
            "pms2_pms2cl",
            "chr7\t1\t2\tPMS2\tLowQual\t4\t40\tPASS\t2,2\t30\t.\n",
        ),
        ("smn", "chr5\t1\t2\tSMN1\tPASS\t4\t12\tPASS\t2,2\t30\t.\n"),
    ];
    for (t, row) in rows {
        d.put(
            &format!("paralogs/S_{t}_copy_number.tsv"),
            format!("{PARASCOPY_HEAD}{row}").as_bytes(),
        );
    }
    d.put("paralogs/S_cyp21a2_psv.tsv", b"metric\tvalue\n");
    d.put(
        "lpa/S_lpa_kiv2.tsv",
        b"metric\tvalue\nstatus\ttoo little depth\n",
    );
    d.put(
        "paralogs/S_cn_dosage.tsv",
        b"locus\tstatus\tcopies\testimate\treason\treading\nCCL3L1\tcalled\t2\t2.01\t.\t.\n",
    );
    d.put(
        "bloodtype/S_bloodtype.tsv",
        b"system\tphenotype\tgenotype\tconfidence\nRhD\tnot determined\t.\tnot determined\n",
    );
    d.put("paralogs/S_hba_copy_number.tsv", b"x\n");
    let got = owned(&collect(&d));
    let status = |g: &str| got.iter().find(|r| r.0 == g).map(|r| r.3.clone()).unwrap();
    for g in [
        "GBA1", "PMS2", "SMN1", "SMN2", "CYP21A2", "LPA", "HP", "RHD", "HBA1", "HBA2",
    ] {
        assert_eq!(status(g), "no result", "{g}");
    }
    assert_eq!(status("CCL3L3"), "usable result");
}
