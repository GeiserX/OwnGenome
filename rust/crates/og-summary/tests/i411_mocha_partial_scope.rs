//! A partial MoChA run (step 51 assessed only some autosomes) is no
//! mosaic copy-number evidence on the autosomes it left out, and stands on
//! the others. A homozygous MUTYH call on chr1 keeps its two-allele reading
//! when the summary leaves out chr7 only, and loses it when it leaves out
//! chr1, the call's own chromosome.
use indexmap::IndexMap;
use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::io::Write;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
const TWO: &str = "two pathogenic alleles";

fn object(v: &Value) -> &IndexMap<String, Value> {
    let Value::Object(v) = v else { panic!("{v:?}") };
    v
}

/// The interpretations of the MUTYH rows of a card's lists.
fn readings(card: &Value, keys: &[&str]) -> Vec<String> {
    let mut out = Vec::new();
    for key in keys {
        if let Some(Value::Array(rows)) = object(card).get(*key) {
            for row in rows {
                let row = object(row);
                if row.get("gene") == Some(&Value::Str("MUTYH".into())) {
                    let text = |k: &str| match row.get(k) {
                        Some(Value::Str(s)) => s.clone(),
                        _ => String::new(),
                    };
                    out.push(format!(
                        "{key}:{}:{}",
                        text("genotype"),
                        text("interpretation")
                    ));
                }
            }
        }
    }
    out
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

/// A step 51 summary with this status and these left-out autosomes.
fn mocha_summary(status: &str, unassessed: &str) -> String {
    format!(
        "metric\tvalue\nstatus\t{status}\nmessage\t.\nunassessed_autosomes\t{unassessed}\ndepth\t31.0\n\
         het_sites\t60000\nphased_het_sites\t60000\nhet_per_10mb\t200\nanalysed_mb\t3000.0\n\
         chromosomes\tchr1\ncall_rate\t0.9981\nbaf_auto\t0.0124\nfloor_read\t0.010\nfloor_min\t0.05\n\
         floor\t0.050\ncalls_mocha\t0\ncalls_reported\t0\nphasing\tbeagle\n"
    )
}

#[test]
fn a_partial_mocha_run_holds_only_the_autosomes_it_left_out() {
    let dir = std::env::temp_dir().join(format!("og-mocha-partial-{}", std::process::id()));
    for sub in ["clinvar", "mosaic"] {
        std::fs::create_dir_all(dir.join(sub)).unwrap();
    }
    struct Scratch(std::path::PathBuf);
    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let _scratch = Scratch(dir.clone());
    std::fs::write(dir.join("run_manifest.tsv"), "run\ttools\tclinvar mocha\n").unwrap();
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let hom = "chr1\t45331560\t.\tA\tT\t.\tPASS\t\
        GENEINFO=MUTYH:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;\
        CLNDN=MUTYH-associated_polyposis\tGT:GQ:DP:AD:PS\t1/1:50:100:0,100:.\n";
    let vcf = format!("{head}{hom}");
    std::fs::write(dir.join("clinvar/S_clinvar_hits.vcf"), &vcf).unwrap();
    write_vcf(&dir.join("clinvar/S_pass.vcf.gz"), &vcf);
    std::fs::write(
        dir.join("mosaic/S_mocha.tsv"),
        "chrom\tstart\tend\tlength_mb\tarms\ttype\tcell_fraction\tbdev\trel_cov\tn_hets\t\
         lod_baf_phase\tlod_lrr_baf\treported\treason\n",
    )
    .unwrap();
    let input = Input {
        sample: "S".into(),
        sample_dir: dir.to_str().unwrap().into(),
        assets: ASSETS.into(),
        group: Group::All,
        declared_sex: None,
        tables: og_summary::collect::group_c::util::default_tables(),
    };
    let mut seen = Vec::new();
    for (status, unassessed) in [("assessed", "."), ("partial", "chr7"), ("partial", "chr1")] {
        std::fs::write(
            dir.join("mosaic/S_mocha_summary.tsv"),
            mocha_summary(status, unassessed),
        )
        .unwrap();
        let result = post::collect(&input).unwrap();
        let sections = object(&object(&result)["sections"]);
        let sf = readings(
            &object(&sections["acmg_sf"])["data"],
            &["clinvar_hits", "not_reported"],
        );
        let carrier = readings(
            &object(&sections["carrier"])["data"],
            &["carriers", "hom_or_hemizygous", "uncertain"],
        );
        let two = |rows: &[String]| !rows.is_empty() && rows.iter().all(|r| r.ends_with(TWO));
        seen.push((
            format!("{status} {unassessed}"),
            two(&sf),
            two(&carrier),
            sf,
            carrier,
        ));
    }
    let got: Vec<(&str, bool, bool)> = seen.iter().map(|s| (s.0.as_str(), s.1, s.2)).collect();
    assert_eq!(
        got,
        [
            ("assessed .", true, true),
            ("partial chr7", true, true),
            ("partial chr1", false, false)
        ],
        "{seen:#?}"
    );
}
