//! Step 09's HTT call collected by `og summary collect` and read by the live
//! page: Stranger grades a locus by its largest estimate, sized or not, so
//! the level and title follow the sizes the alleles support. A full-mutation
//! flag that rests only on a copy sized from flanking reads is a review
//! item to confirm; a 42 whose own interval (41-44) places it above the
//! range of reduced penetrance stays a finding to act on. The counts are
//! invented.

use og_summary::collect::{Group, Input, collect};
use pycompat::json::{Dump, Value, dumps};
use std::{fs, path::PathBuf};

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The summary of one HTT record of `20/{big}` repeats that Stranger graded
/// `normal,full_mutation`.
fn collected(tag: &str, big: u32, so: &str, ci: &str, ad: [&str; 3]) -> Value {
    let d = Dir(std::env::temp_dir().join(format!("og-live-htt-{tag}-{}", std::process::id())));
    let vcf = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr4\t3074877\t.\tC\t<STR20>,<STR{big}>\t.\tPASS\tEND=3074940;REPID=HTT;VARID=HTT;\
         STR_STATUS=normal,full_mutation;STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\t\
         GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC\t1/2:{so}:20/{big}:{ci}:{}:{}:{}:30.0\n",
        ad[0], ad[1], ad[2]
    );
    for name in ["S_eh.vcf", "S_eh_stranger.vcf"] {
        let p = d.0.join("S/expansion_hunter").join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, &vcf).unwrap();
    }
    collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.join("S").display().to_string(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    })
    .unwrap()
    .to_json()
}

fn htt(v: &Value) -> Vec<(&'static str, String, String)> {
    og_live::results::findings(v)
        .unwrap()
        .into_iter()
        .filter(|f| f.title.contains("HTT"))
        .map(|f| (f.level, f.title, f.text))
        .collect()
}

/// The live page of a collected summary, as JSON text.
fn page(v: &Value) -> String {
    dumps(
        &og_live::results::build("S", v, None).unwrap(),
        &Dump::default(),
    )
    .unwrap()
}

const UNSIZED: &str = "Only a copy that was not sized (flanking reads only, or no call) reaches \
                       the disease range, so it shows no size either way.";

#[test]
fn a_full_mutation_flag_only_a_flanking_copy_carries_is_review_with_the_raw_flag_kept() {
    let v = collected(
        "flanking",
        42,
        "SPANNING/FLANKING",
        "20-20/36-48",
        ["12/0", "0/8", "0/0"],
    );
    let found = htt(&v);
    assert_eq!(found.len(), 1, "{found:?}");
    let (level, title, text) = &found[0];
    assert_eq!(*level, "review");
    assert_eq!(title, "HTT repeat estimate to confirm");
    assert!(!title.contains("full-mutation range"));
    for want in [
        "Stranger reads it as \"full-mutation range\"",
        UNSIZED,
        "Confirm the size with a clinical repeat test",
    ] {
        assert!(text.contains(want), "{want:?}: {text}");
    }
    let page = page(&v);
    // The raw flag stays as evidence, and the gauge says why it is not
    // confirmed.
    assert!(page.contains("normal,full_mutation"), "{page}");
    assert!(page.contains(&format!("\"note\": \"{UNSIZED}\"")), "{page}");
}

#[test]
fn a_42_whose_interval_lies_above_the_range_stays_a_finding_to_act_on() {
    let v = collected(
        "sized",
        42,
        "SPANNING/SPANNING",
        "20-20/41-44",
        ["12/9", "0/0", "0/0"],
    );
    let found = htt(&v);
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].0, "act");
    assert_eq!(found[0].1, "HTT repeat in the full-mutation range");
    let page = page(&v);
    assert!(!page.contains(UNSIZED), "{page}");
    assert!(!page.contains("is not settled"), "{page}");
}

#[test]
fn a_39_whose_interval_spans_two_bands_says_so_on_its_gauge() {
    let v = collected(
        "spans",
        39,
        "SPANNING/SPANNING",
        "20-20/37-41",
        ["12/9", "0/0", "0/0"],
    );
    let found = htt(&v);
    assert_eq!(
        found[0].1,
        "HTT repeat with its penetrance band not resolved"
    );
    let page = page(&v);
    assert!(
        page.contains(
            "\"note\": \"39 repeats, but the interval 37-41 reaches outside 36-39, so the band is not \
             resolved"
        ),
        "{page}"
    );
    assert!(
        page.contains(
            "Whether it is in the range of reduced or of full penetrance is not settled."
        ),
        "{page}"
    );
}
