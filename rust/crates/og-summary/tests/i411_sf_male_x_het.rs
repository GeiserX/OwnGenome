//! A heterozygous GLA call in a sample with one measured X copy.
//!
//! GLA and OTC report "All hemi, het, homozygous P and LP", so their rows
//! use the single-allele rule. Outside the pseudoautosomal regions a sample
//! with one X copy cannot carry a germline heterozygote: a 0/1 call there
//! comes from mis-mapped reads, contamination, mosaicism or an aneuploidy.
//! The carrier card already turns such a call to genotype unknown with the
//! result unclear. The secondary-findings tier kept it as "het", so the
//! reports counted it as a secondary finding beside "result unclear". The
//! same call with two measured X copies stays a counted het.
//!
//! The production collection path runs on a synthetic ClinVar hit, the
//! same call as the normalized sample site, and a synthetic indexcov PED.

use indexmap::IndexMap;
use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::io::Write;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

fn object(v: &Value) -> &IndexMap<String, Value> {
    match v {
        Value::Object(m) => m,
        other => panic!("not an object: {other:?}"),
    }
}

fn s(v: Option<&Value>) -> &str {
    match v {
        Some(Value::Str(s)) => s,
        _ => "",
    }
}

/// A synthetic GLA ClinVar P hit outside the PARs, called 0/1.
fn gla_het() -> String {
    [
        "chrX",
        "101398000",
        ".",
        "A",
        "T",
        ".",
        "PASS",
        "GENEINFO=GLA:2717;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts",
        "GT:GQ:DP:AD:PS",
        "0/1:50:100:50,50:.",
    ]
    .join("\t")
}

fn write_vcf(path: &std::path::Path, text: &str) {
    let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    bgzf.write_all(text.as_bytes()).unwrap();
    let data = bgzf.finish().unwrap();
    let index = og_io::tabix_write::build(data.as_slice()).unwrap();
    std::fs::write(path, data).unwrap();
    index
        .write_tbi(&path.with_extension("gz.tbi"), true)
        .unwrap();
}

struct Scratch(std::path::PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The bin counts of a whole genome, and of a slice.
const WGS: &str = "312\t205\t174820";
const SLICE: &str = "10\t5\t900";

/// The GLA row of the SF tier (its list and the row) for `x_copies`
/// measured X copies of a whole genome.
fn gla_row(tag: &str, x_copies: &str) -> (String, IndexMap<String, Value>) {
    gla_row_of(tag, &format!("{x_copies}\t1\t{WGS}"))
}

/// As [`gla_row`], for indexcov's copy numbers and bin counts.
fn gla_row_of(tag: &str, cells: &str) -> (String, IndexMap<String, Value>) {
    let dir = std::env::temp_dir().join(format!("og-sf-male-x-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for sub in ["clinvar", "indexcov", "slivar"] {
        std::fs::create_dir_all(dir.join(sub)).unwrap();
    }
    let _scratch = Scratch(dir.clone());
    std::fs::write(dir.join("run_manifest.tsv"), "run\ttools\tclinvar slivar\n").unwrap();
    std::fs::write(
        dir.join("indexcov/indexcov-indexcov.ped"),
        format!("#sample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\nS\t1\t{cells}\n"),
    )
    .unwrap();
    let vcf = format!("{HEAD}{}\n", gla_het());
    std::fs::write(dir.join("clinvar/S_clinvar_hits.vcf"), &vcf).unwrap();
    write_vcf(&dir.join("clinvar/S_pass.vcf.gz"), &vcf);
    std::fs::write(dir.join("slivar/S_compound_het_pairs.tsv"), "").unwrap();
    let input = Input {
        sample: "S".into(),
        sample_dir: dir.to_str().unwrap().into(),
        assets: ASSETS.into(),
        group: Group::All,
        declared_sex: None,
        tables: og_summary::collect::group_c::util::default_tables(),
    };
    let result = post::collect(&input).unwrap();
    let sections = object(&object(&result)["sections"]);
    let sf = object(&object(&sections["acmg_sf"])["data"]);
    for list in ["clinvar_hits", "not_reported"] {
        if let Some(Value::Array(rows)) = sf.get(list) {
            for r in rows {
                let r = object(r);
                if s(r.get("gene")) == "GLA" {
                    return (list.to_owned(), r.clone());
                }
            }
        }
    }
    panic!("no GLA row: {sf:?}");
}

/// Red first: one measured X copy turns the GLA het into an unknown
/// genotype with the result unclear, as the carrier card does.
#[test]
fn red_first_a_one_x_copy_gla_het_is_unknown_and_unclear() {
    let (list, row) = gla_row("one", "1");
    assert_eq!(list, "clinvar_hits", "the row stays listed: {row:?}");
    assert_eq!(s(row.get("genotype")), "unknown", "{row:?}");
    assert_eq!(
        s(row.get("interpretation")),
        "result unclear; confirm with clinical testing",
        "{row:?}"
    );
    let outcome = match row.get("clinical_assessment") {
        Some(Value::Object(a)) => s(a.get("outcome")).to_owned(),
        _ => String::new(),
    };
    assert_eq!(outcome, "unclear", "{row:?}");
}

/// Two measured X copies: the het stands.
#[test]
fn a_two_x_copy_gla_het_stays_het() {
    let (list, row) = gla_row("two", "2");
    assert_eq!(list, "clinvar_hits");
    assert_eq!(s(row.get("genotype")), "het", "{row:?}");
}

/// A slice's chance numbers are no copy number: a woman's het on a panel that
/// reads 1.0 is not one copy's. The same numbers on a whole genome are, and a
/// whole genome between one and two copies settles nothing.
#[test]
fn only_an_assessed_genome_gives_the_x_copies_of_a_het() {
    for (tag, cells, genotype) in [
        ("slice", format!("1.0\t1.0\t{SLICE}"), "het"),
        ("genome", format!("1.0\t1.0\t{WGS}"), "unknown"),
        ("between", format!("1.5\t0\t{WGS}"), "het"),
    ] {
        let (list, row) = gla_row_of(tag, &cells);
        assert_eq!(list, "clinvar_hits", "{tag}: the row stays listed: {row:?}");
        assert_eq!(s(row.get("genotype")), genotype, "{tag}: {row:?}");
    }
}
