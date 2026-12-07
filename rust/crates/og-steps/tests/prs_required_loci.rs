//! `og prs format` copies the loci a score cannot do without (the score
//! list's `required` column) beside the scores, where `og prs table` reads
//! them. It writes the file only when a formatted score names any, and
//! removes one left from an earlier run otherwise.

use og_steps::prs::{Args, REQUIRED_FILE, run};
use std::fs;
use std::path::{Path, PathBuf};

fn list() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/pgs_scores.tsv")
}

fn format(d: &Path, ids: &[&str]) {
    let _ = fs::remove_dir_all(d.join("in"));
    fs::create_dir_all(d.join("in")).expect("dir");
    for id in ids {
        fs::write(
            d.join(format!("in/{id}_hmPOS_GRCh38.txt")),
            format!("#pgs_id={id}\n#HmPOS_build=GRCh38\nhm_chr\thm_pos\teffect_allele\teffect_weight\n1\t5\tA\t1\n"),
        )
        .expect("score");
    }
    let v: Vec<String> = vec![
        "--scores".into(),
        d.join("in").display().to_string(),
        "--out".into(),
        d.join("pgs").display().to_string(),
        "--alleles".into(),
        d.join("alleles.tsv").display().to_string(),
        "--labels".into(),
        list().display().to_string(),
    ];
    run(&Args::parse(&v).expect("args"), &mut Vec::new()).expect("format");
}

#[test]
fn the_alzheimer_score_carries_its_apoe_sites_beside_it() {
    let d = std::env::temp_dir().join(format!("og-prs-required-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    format(&d, &["PGS000334", "PGS000018"]);
    assert_eq!(
        fs::read_to_string(d.join("pgs").join(REQUIRED_FILE)).expect("written"),
        "pgs_id\tlocus\tchrom\tpos\nPGS000334\trs429358\t19\t44908684\nPGS000334\trs7412\t19\t44908822\n"
    );
    // A later run without it leaves no stale file.
    format(&d, &["PGS000018"]);
    assert!(!d.join("pgs").join(REQUIRED_FILE).exists());
    let _ = fs::remove_dir_all(&d);
}
