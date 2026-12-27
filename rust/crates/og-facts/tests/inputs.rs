//! `inputs[]` of the OwnHealth file: the files the run started from, as
//! pointers. Every folder, path and sample here is made up.

use std::path::{Path, PathBuf};

use og_facts::build::{Built, Genome, Source, build, build_from};
use og_facts::panels::Panels;
use pycompat::json::{self, Value};

const SAMPLE: &str = "SYN-01";
const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const HEADER: &str = "sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

struct NoBases;

impl Genome for NoBases {
    fn get(&mut self, chrom: &str, _: u64, _: u64) -> Result<Vec<u8>, String> {
        Err(format!("{chrom}: no finding here needs a base"))
    }
}

/// `<tmp>/og-facts-inputs-<pid>-<name>/SYN-01` with an empty summary.
fn folder(name: &str) -> PathBuf {
    let root = std::env::temp_dir().join(format!("og-facts-inputs-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let dir = root.join(SAMPLE);
    for d in ["fastq", "aligned", "vcf", "raw", "nextflow"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    summary(&dir, "");
    dir
}

fn summary(dir: &Path, head: &str) {
    std::fs::write(
        dir.join("summary.json"),
        format!(
            r#"{{{head}"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",
            "run":{{"declared_sex":"female"}},"manifest":[],"sections":{{}}}}"#
        ),
    )
    .unwrap();
}

fn put(path: &Path, body: &str) -> String {
    std::fs::write(path, body).unwrap();
    path.to_str().unwrap().to_owned()
}

fn sheet(dir: &Path, header: &str, row: &str) {
    put(
        &dir.join("nextflow/samplesheet.csv"),
        &format!("{header}\n{row}\n"),
    );
}

fn facts(dir: &Path) -> Built {
    build(
        SAMPLE,
        dir,
        &Panels::load(&repo().join("assets")).unwrap(),
        &mut NoBases,
    )
    .unwrap()
}

/// `kind path bytes` of each input; `-` for no size. `None`: no such key.
fn listed(b: &Built) -> Option<Vec<String>> {
    let Value::Object(doc) = &b.doc else {
        panic!("not an object")
    };
    let Value::Array(a) = doc.get("inputs")? else {
        panic!("inputs is not an array")
    };
    Some(
        a.iter()
            .map(|i| {
                let Value::Object(m) = i else {
                    panic!("not an object")
                };
                assert!(
                    m.keys()
                        .all(|k| ["kind", "path", "bytes"].contains(&k.as_str())),
                    "pointers only: {m:?}"
                );
                match (m.get("kind"), m.get("path"), m.get("bytes")) {
                    (Some(Value::Str(k)), Some(Value::Str(p)), None) => format!("{k} {p} -"),
                    (Some(Value::Str(k)), Some(Value::Str(p)), Some(Value::Int(n))) => {
                        format!("{k} {p} {n}")
                    }
                    other => panic!("{other:?}"),
                }
            })
            .collect(),
    )
}

fn schema_errors(doc: &Value) -> Vec<String> {
    let text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    og_dev::schema::validate(&json::loads(&text).unwrap(), doc).unwrap()
}

#[test]
fn a_run_names_the_files_its_samplesheet_starts_from() {
    let dir = folder("fastq");
    let r1 = put(&dir.join("fastq/SYN-01_R1.fastq.gz"), "reads1");
    let r2 = put(&dir.join("fastq/SYN-01_R2.fastq.gz"), "reads two");
    // The BAM and VCF this run made lie in the folder; it did not start from them.
    let bam = put(&dir.join("aligned/SYN-01_sorted.bam"), "bam");
    let vcf = put(&dir.join("vcf/SYN-01.vcf.gz"), "calls!");
    let gvcf = put(&dir.join("vcf/SYN-01.g.vcf.gz"), "gvcf");
    sheet(&dir, HEADER, &format!("{SAMPLE},{r1},{r2},,,,,female"));
    let b = facts(&dir);
    assert_eq!(
        listed(&b).unwrap(),
        [format!("fastq {r1} 6"), format!("fastq {r2} 9")]
    );
    assert!(schema_errors(&b.doc).is_empty());

    // BAM, VCF and the gVCF beside it, as run-all.sh writes that row.
    sheet(
        &dir,
        &format!("{HEADER},gvcf,gvcf_index"),
        &format!("{SAMPLE},,,{bam},{bam}.bai,{vcf},{vcf}.tbi,female,{gvcf},{gvcf}.tbi"),
    );
    let b = facts(&dir);
    assert_eq!(
        listed(&b).unwrap(),
        [
            format!("bam {bam} 3"),
            format!("vcf {vcf} 6"),
            format!("gvcf {gvcf} 4")
        ]
    );
    assert!(schema_errors(&b.doc).is_empty());
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn a_nextflow_samplesheet_gives_the_cram_of_this_sample_only() {
    let dir = folder("cram");
    let cram = put(&dir.join("aligned/SYN-01.cram"), "cram");
    let given = dir.parent().unwrap().join("sheet.csv");
    put(
        &given,
        &format!(
            "cram,crai,sample\n/data/x/other.cram,/data/x/other.cram.crai,SYN-02\n{cram},{cram}.crai,{SAMPLE}\n"
        ),
    );
    let panels = Panels::load(&repo().join("assets")).unwrap();
    let source = Source {
        host_dir: dir.clone(),
        samplesheet: Some(given.clone()),
    };
    let b = build_from(SAMPLE, &dir, &source, &panels, &mut NoBases).unwrap();
    assert_eq!(listed(&b).unwrap(), [format!("cram {cram} 4")]);
    // A samplesheet the user names must be there.
    std::fs::remove_file(&given).unwrap();
    let e = build_from(SAMPLE, &dir, &source, &panels, &mut NoBases)
        .err()
        .unwrap();
    assert!(e.contains("sheet.csv"), "{e}");
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn in_a_container_the_paths_are_the_hosts_and_the_sizes_are_read_through_the_mount() {
    let dir = folder("container");
    put(&dir.join("aligned/SYN-01_sorted.bam"), "bam");
    put(&dir.parent().unwrap().join("shared.vcf.gz"), "shared");
    let host = "/srv/made-up/genomes/SYN-01";
    sheet(
        &dir,
        HEADER,
        &format!(
            "{SAMPLE},/elsewhere/R1.fastq.gz,/srv/made-up/genomes/SYN-01/gone.fastq.gz,{host}/aligned/SYN-01_sorted.bam,,/srv/made-up/genomes/shared.vcf.gz,,female"
        ),
    );
    let source = Source {
        host_dir: host.into(),
        samplesheet: None,
    };
    let panels = Panels::load(&repo().join("assets")).unwrap();
    let b = build_from(SAMPLE, &dir, &source, &panels, &mut NoBases).unwrap();
    assert_eq!(
        listed(&b).unwrap(),
        [
            "fastq /elsewhere/R1.fastq.gz -".to_owned(),
            format!("fastq {host}/gone.fastq.gz -"),
            format!("bam {host}/aligned/SYN-01_sorted.bam 3"),
            "vcf /srv/made-up/genomes/shared.vcf.gz 6".to_owned(),
        ]
    );
    assert!(schema_errors(&b.doc).is_empty());
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn a_chip_run_names_the_vendors_raw_file() {
    let dir = folder("chip");
    let vcf = put(&dir.join("vcf/SYN-01.vcf.gz"), CHIP);
    let raw = put(&dir.join("raw/SYN-01_raw.txt"), "rs1\t1\t1\tAA\n");
    put(&dir.join("raw/SYN-01_tsv2vcf.tsv"), "a working file");
    sheet(
        &dir,
        HEADER,
        &format!("{SAMPLE},,,,,{vcf},{vcf}.tbi,female"),
    );
    let chip_from = |raw: &str| {
        let line = format!("##OwnGenome_chip_conversion=a1B2c3 {raw}\n#CHROM");
        put(
            &dir.join("vcf/SYN-01.vcf.gz"),
            &CHIP.replace("#CHROM", &line),
        );
        facts(&dir)
    };
    let raw_file = |b: &Built| listed(b).unwrap().get(1).cloned();
    let b = chip_from("raw/SYN-01_raw.txt");
    let want = format!("chip_raw {raw} {}", "rs1\t1\t1\tAA\n".len());
    assert_eq!(raw_file(&b), Some(want.clone()));
    assert!(schema_errors(&b.doc).is_empty());
    // Two vendor files: the VCF says which one it was made from.
    let other = put(&dir.join("raw/MyHeritage_raw_dna_data.csv"), "x");
    assert_eq!(raw_file(&chip_from("raw/SYN-01_raw.txt")), Some(want));
    let from_other = "raw/MyHeritage_raw_dna_data.csv";
    assert_eq!(
        raw_file(&chip_from(from_other)),
        Some(format!("chip_raw {other} 1"))
    );
    // That file is not here (deleted, or the VCF is from another folder):
    // neither it nor the other one, still there, is named.
    std::fs::remove_file(&other).unwrap();
    let gone = chip_from(from_other);
    // No record (an older conversion), two of them, or a path the converter
    // never reads: no raw file, and a line says so.
    put(&dir.join("vcf/SYN-01.vcf.gz"), CHIP);
    let none = facts(&dir);
    let two = chip_from("raw/SYN-01_raw.txt\n##OwnGenome_chip_conversion=d4 raw/SYN-01_raw.txt");
    for (b, why) in [
        (gone, "not in this sample folder"),
        (none, "does not say which raw file"),
        (two, "does not say which raw file"),
        (chip_from("raw/../../SYN-02/raw.txt"), "not a raw file of"),
    ] {
        assert_eq!(raw_file(&b), None);
        assert!(
            b.warnings.iter().any(|w| w.contains(why)),
            "{:?}",
            b.warnings
        );
    }
    // A raw file beside a sequencing VCF is not what that run started from.
    put(&dir.join("vcf/SYN-01.vcf.gz"), "##source=DeepVariant\n");
    assert_eq!(listed(&facts(&dir)).unwrap(), [format!("vcf {vcf} 21")]);
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn an_input_ownhealth_would_refuse_is_left_out_and_said() {
    let dir = folder("refused");
    let long = format!("/{}", "x".repeat(1024));
    sheet(
        &dir,
        HEADER,
        &format!(
            "{SAMPLE},reads/R1.fastq.gz,s3://bucket/R2.fastq.gz,{long},,/a/b\u{1}.vcf.gz,,female"
        ),
    );
    let b = facts(&dir);
    assert_eq!(listed(&b), None);
    for why in [
        "\"reads/R1.fastq.gz\" left out, not an absolute path",
        "\"s3://bucket/R2.fastq.gz\" left out, not an absolute path",
        "longer than OwnHealth's 1024",
        "control character",
    ] {
        assert!(
            b.warnings.iter().any(|w| w.contains(why)),
            "{why}: {:?}",
            b.warnings
        );
    }
    // The longest path the schema takes stays; one more character breaks it.
    let edge = format!("/{}", "x".repeat(1023));
    sheet(&dir, HEADER, &format!("{SAMPLE},,,{edge},,,,female"));
    let mut b = facts(&dir);
    assert_eq!(listed(&b).unwrap(), [format!("bam {edge} -")]);
    assert!(schema_errors(&b.doc).is_empty());
    if let Value::Object(doc) = &mut b.doc
        && let Some(Value::Array(a)) = doc.get_mut("inputs")
        && let Value::Object(m) = &mut a[0]
    {
        m.insert("path".into(), Value::Str(long));
    }
    assert_eq!(schema_errors(&b.doc).len(), 1);
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn the_list_stops_at_the_64_inputs_ownhealth_takes() {
    let dir = folder("many");
    let row = |n: usize| format!("{SAMPLE},,,/data/{n}.bam,,,,female");
    // The same file on two rows is one input.
    let rows: Vec<String> = [0].into_iter().chain(0..66).map(row).collect();
    sheet(&dir, HEADER, &rows.join("\n"));
    let mut b = facts(&dir);
    let named = listed(&b).unwrap();
    assert_eq!(named.len(), 64);
    assert_eq!(named[63], "bam /data/63.bam -");
    let left: Vec<&String> = b
        .warnings
        .iter()
        .filter(|w| w.contains("at most 64"))
        .collect();
    assert_eq!(left.len(), 2, "64 and 65: {left:?}");
    assert!(schema_errors(&b.doc).is_empty());
    if let Value::Object(doc) = &mut b.doc
        && let Some(Value::Array(a)) = doc.get_mut("inputs")
    {
        a.push(a[0].clone());
    }
    assert_eq!(schema_errors(&b.doc).len(), 1, "a 65th breaks the file");
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn no_samplesheet_or_no_row_adds_no_key() {
    let dir = folder("none");
    let b = facts(&dir);
    assert_eq!(listed(&b), None);
    assert!(b.warnings.iter().all(|w| !w.starts_with("inputs")));
    sheet(&dir, HEADER, "SYN-010,,,/data/x.bam,,,,male");
    let b = facts(&dir);
    assert_eq!(listed(&b), None, "another sample's files are never named");
    assert!(b.warnings.iter().any(|w| w.contains("names no input")));
    // The folder's own sheet, here with a path that is not UTF-8, costs the
    // list and never the file.
    let row = [SAMPLE.as_bytes(), b",,,/data/\xe9.bam,,,,female\n"].concat();
    let own = dir.join("nextflow/samplesheet.csv");
    std::fs::write(own, [HEADER.as_bytes(), b"\n", &row].concat()).unwrap();
    let b = facts(&dir);
    assert_eq!(listed(&b), None);
    assert!(b.warnings.iter().any(|w| w.contains("samplesheet.csv: ")));
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn a_secondary_findings_opt_out_names_no_raw_file() {
    let dir = folder("opt-out");
    sheet(&dir, HEADER, &format!("{SAMPLE},,,/data/x.bam,,,,female"));
    assert_eq!(listed(&facts(&dir)).unwrap(), ["bam /data/x.bam -"]);
    put(&dir.join(".owngenome-secondary-findings"), "false\n");
    summary(&dir, "\"secondary_findings\":false,");
    assert_eq!(listed(&facts(&dir)), None);
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

/// Assets like the shipped ones, but with a refget table that lists a chrM of
/// 16569 A's as a known copy.
fn list_all_a_chrm(assets: &Path) {
    let shipped = repo().join("assets");
    std::fs::create_dir_all(assets.join("ownhealth")).unwrap();
    for (from, to) in [
        (shipped.clone(), assets.to_owned()),
        (shipped.join("ownhealth"), assets.join("ownhealth")),
    ] {
        for e in std::fs::read_dir(from).unwrap() {
            let e = e.unwrap();
            let link = to.join(e.file_name());
            if e.file_name() != "ownhealth" && e.file_name() != "grch38_refget.tsv" {
                std::os::unix::fs::symlink(e.path().canonicalize().unwrap(), link).unwrap();
            }
        }
    }
    let id = og_facts::vrs::sequence_id(16569, |b, e| Ok(vec![b'A'; (e - b) as usize])).unwrap();
    let table = std::fs::read_to_string(shipped.join("ownhealth/grch38_refget.tsv")).unwrap();
    let rcrs = "SQ.k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct";
    let listed_too = table.replacen(&format!("{rcrs}\t{rcrs}\n"), &format!("{id}\t{rcrs}\n"), 1);
    assert_ne!(listed_too, table);
    put(&assets.join("ownhealth/grch38_refget.tsv"), &listed_too);
}

/// A copy number is stated from its position alone, so a reference with only
/// chrM would let a deletion on chr5 carry an identifier of a sequence nobody
/// checked. It is left out, and its gene is partial.
#[test]
fn a_deletion_on_a_chromosome_the_reference_lacks_is_left_out() {
    let dir = folder("chrm-only");
    let summary = std::fs::read_to_string(dir.join("summary.json")).unwrap();
    let with = summary.replace(
        r#""sections":{}"#,
        r#""sections":{"parascopy":{"state":"ok","source":"paralogs/SYN-01_smn_copy_number.tsv","data":{"smn1":{"cn":1}}}}"#,
    );
    assert_ne!(with, summary);
    put(&dir.join("summary.json"), &with);
    let assets = dir.parent().unwrap().join("assets");
    list_all_a_chrm(&assets);
    let fa = dir.join("ref.fa");
    put(&fa, &format!(">chrM\n{}\n", "A".repeat(16569)));
    put(&dir.join("ref.fa.fai"), "chrM\t16569\t6\t16569\t16570\n");
    let args = [
        "--sample",
        SAMPLE,
        "--sample-dir",
        dir.to_str().unwrap(),
        "--reference",
        fa.to_str().unwrap(),
        "--assets",
        assets.to_str().unwrap(),
    ]
    .map(str::to_owned);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = og_facts::cli(&args, &mut out, &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(rc, 0, "{err}");
    let text = std::fs::read_to_string(dir.join("facts/SYN-01_genome_facts.json")).unwrap();
    let doc = json::loads(&text).unwrap();
    assert!(schema_errors(&doc).is_empty());
    let list = |v: &Value, k: &str| match v {
        Value::Object(m) => match m.get(k) {
            Some(Value::Array(a)) => a.clone(),
            // The document leaves an empty list out.
            None => Vec::new(),
            other => panic!("{k}: {other:?}"),
        },
        other => panic!("{other:?}"),
    };
    assert_eq!(
        list(&doc, "structural_facts"),
        [],
        "an unchecked identifier"
    );
    assert!(err.contains("chr5 is not in the reference"), "{err}");
    let gene = |v: &Value| matches!(v, Value::Object(m) if m.values().any(|x| *x == Value::Str("SMN1".into())));
    let rows: Vec<String> = list(&doc, "coverage")
        .into_iter()
        .filter(gene)
        .map(|v| json::dumps(&v, &json::Dump::default()).unwrap())
        .collect();
    assert_eq!(rows.len(), 1, "{rows:?}");
    assert!(
        rows[0].contains("\"partial\"") && rows[0].contains("sv_not_callable"),
        "{rows:?}"
    );
    // Control: a reference that holds chr5 lets the same call through.
    let b = facts(&dir);
    assert_eq!(list(&b.doc, "structural_facts").len(), 1);
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}

#[test]
fn the_command_writes_the_hosts_paths() {
    let dir = folder("cli");
    let assets = dir.parent().unwrap().join("assets");
    put(&dir.join("aligned/SYN-01_sorted.bam"), "bam");
    let host = "/srv/made-up/genomes/SYN-01";
    sheet(
        &dir,
        HEADER,
        &format!("{SAMPLE},,,{host}/aligned/SYN-01_sorted.bam,,,,female"),
    );
    let fa = dir.join("ref.fa");
    let bases = "A".repeat(16569);
    put(&fa, &format!(">chrM\n{bases}\n"));
    put(&dir.join("ref.fa.fai"), "chrM\t16569\t6\t16569\t16570\n");
    let args: Vec<String> = [
        "--sample",
        SAMPLE,
        "--sample-dir",
        dir.to_str().unwrap(),
        "--reference",
        fa.to_str().unwrap(),
        "--assets",
        assets.to_str().unwrap(),
        "--host-dir",
        host,
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    // The table as it ships does not list these made-up bases: no file.
    let written = dir.join("facts/SYN-01_genome_facts.json");
    let shipped = repo().join("assets");
    std::os::unix::fs::symlink(shipped.canonicalize().unwrap(), &assets).unwrap();
    assert_eq!(og_facts::cli(&args, &mut out, &mut err), 1);
    let said = String::from_utf8(std::mem::take(&mut err)).unwrap();
    assert!(
        said.contains("chrM has GRCh38's length but not its bases"),
        "{said}"
    );
    assert!(!written.exists(), "a refused reference left a facts file");
    // Assets whose table lists them.
    std::fs::remove_file(&assets).unwrap();
    list_all_a_chrm(&assets);
    let rc = og_facts::cli(&args, &mut out, &mut err);
    assert_eq!(rc, 0, "{}", String::from_utf8_lossy(&err));
    let text = std::fs::read_to_string(&written).unwrap();
    // `OG_FACTS_SAMPLE_OUT` keeps the file for a check by OwnHealth's own importer.
    if let Ok(keep) = std::env::var("OG_FACTS_SAMPLE_OUT") {
        std::fs::write(keep, &text).unwrap();
    }
    let b = Built {
        doc: json::loads(&text).unwrap(),
        warnings: Vec::new(),
    };
    assert_eq!(
        listed(&b).unwrap(),
        [format!("bam {host}/aligned/SYN-01_sorted.bam 3")]
    );
    // A relative host folder cannot name a place on another machine.
    let mut bad = args.clone();
    *bad.last_mut().unwrap() = "genomes/SYN-01".to_owned();
    assert_eq!(og_facts::cli(&bad, &mut out, &mut err), 2);
    std::fs::remove_dir_all(dir.parent().unwrap()).unwrap();
}
