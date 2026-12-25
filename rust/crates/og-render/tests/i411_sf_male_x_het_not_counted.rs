//! A male non-PAR X het in GLA is not counted in ACMG secondary findings,
//! while a single-allele pathogenic row whose saved outcome is "unclear"
//! only because SV files are missing is still counted at Act.
//!
//! Every row here is synthetic.

use indexmap::IndexMap;
use og_render::sections::acmg_sf::{clinvar_count, counted};
use og_render::sections::clinvar::D;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Value, loads};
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

fn collect_sf_card(tag: &str, x_copies: &str) -> Value {
    let dir =
        std::env::temp_dir().join(format!("og-render-sf-male-x-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for sub in ["clinvar", "indexcov", "slivar"] {
        std::fs::create_dir_all(dir.join(sub)).unwrap();
    }
    let _scratch = Scratch(dir.clone());
    std::fs::write(dir.join("run_manifest.tsv"), "run\ttools\tclinvar slivar\n").unwrap();
    std::fs::write(
        dir.join("indexcov/indexcov-indexcov.ped"),
        format!("#sample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\nS\t1\t{x_copies}\t1\t312\t205\t174820\n"),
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
    object(&sections["acmg_sf"])["data"].clone()
}

/// A male (one measured X copy) non-PAR X het in GLA gets genotype "unknown"
/// in collection, so rendering keeps it out of the count and sends it to Review.
/// With two measured X copies it stays counted.
#[test]
fn male_non_par_x_het_in_gla_is_not_counted() {
    let one_x = collect_sf_card("one", "1");
    let d_one = D::new(&one_x, "acmg_sf");
    assert_eq!(counted(&d_one).unwrap(), [false]);
    let (reported, suffix) = clinvar_count(&d_one).unwrap();
    assert_eq!(reported, 0);
    assert_eq!(suffix, ", 1 findings need review");

    let two_x = collect_sf_card("two", "2");
    let d_two = D::new(&two_x, "acmg_sf");
    assert_eq!(counted(&d_two).unwrap(), [true]);
    let (reported, suffix) = clinvar_count(&d_two).unwrap();
    assert_eq!(reported, 1);
    assert_eq!(suffix, "");
}

/// A single-allele pathogenic KCNH2-style row whose saved outcome is "unclear"
/// only because SV files are missing is still counted at Act.
#[test]
fn missing_sv_files_unclear_single_allele_row_is_still_counted() {
    let sf = loads(
        r#"{"high_impact":[],"clinvar_hits":[
            {"gene":"KCNH2","variant":"chr7:150960000 C>T","genotype":"het",
             "clinvar_sig":"Pathogenic","significance":"Pathogenic",
             "rule":"All P and LP",
             "interpretation":"result unclear; confirm with clinical testing",
             "clinical_assessment":{"version":5,"outcome":"unclear","witness":[]},
             "evidence_notes":["Manta SV calls (sv/S_manta.vcf.gz): file missing"]}
        ]}"#,
    )
    .unwrap();
    let d = D::new(&sf, "acmg_sf");
    assert_eq!(counted(&d).unwrap(), [true]);
    let (reported, suffix) = clinvar_count(&d).unwrap();
    assert_eq!(reported, 1);
    assert_eq!(suffix, "");
}
