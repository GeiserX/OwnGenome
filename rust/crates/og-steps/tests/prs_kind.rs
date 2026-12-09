//! The `kind` column of `assets/pgs_scores.tsv`: the scores of a measured
//! level are marked `measurement`, so the reports can say which way they
//! point, and a value other than disease or measurement is refused.

use og_steps::prs::Labels;
use std::fs;
use std::path::Path;

#[test]
fn the_list_marks_exactly_the_six_measurement_scores() {
    let list = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/pgs_scores.tsv");
    let l = Labels::read(&list).expect("read the list");
    let text = fs::read_to_string(&list).expect("list");
    let marked: Vec<&str> = text
        .lines()
        .filter_map(|line| line.split('\t').next())
        .filter(|id| id.starts_with("PGS") && l.measurement(id))
        .collect();
    assert_eq!(
        marked,
        [
            "PGS000027",
            "PGS002257",
            "PGS000065",
            "PGS000064",
            "PGS000066",
            "PGS002802"
        ]
    );
}

#[test]
fn an_unknown_kind_is_refused() {
    let d = std::env::temp_dir().join(format!("og-prs-kind-{}", std::process::id()));
    fs::create_dir_all(&d).expect("dir");
    let p = d.join("pgs_scores.tsv");
    fs::write(
        &p,
        "pgs_id\ttrait_reported\tkind\nPGS000064\tHDL cholesterol\trisk\n",
    )
    .expect("list");
    let err = Labels::read(&p).expect_err("refused");
    assert!(err.contains("kind of PGS000064 is 'risk'"), "{err}");
    fs::write(&p, "pgs_id\ttrait_reported\nPGS000064\tHDL cholesterol\n").expect("list");
    assert!(
        !Labels::read(&p)
            .expect("no kind column")
            .measurement("PGS000064")
    );
    let _ = fs::remove_dir_all(&d);
}
