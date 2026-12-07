//! The score list names a matched-ancestry evaluation wherever the PGS
//! Catalog has one that fits the rules of docs/25-prs.md. Without one, a
//! reader in that group is told no OR or HR was published, when one was.

use og_steps::prs::Labels;
use std::path::Path;

fn groups(labels: &Labels, pid: &str) -> Vec<(String, String, String)> {
    labels
        .evals(pid)
        .iter()
        .map(|e| (e.ancestry.clone(), e.ppm.clone(), e.effect.clone()))
        .collect()
}

#[test]
fn breast_cancer_and_t2d_list_their_published_group_evaluations() {
    let list = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/pgs_scores.tsv");
    let labels = Labels::read(&list).unwrap();
    let t = |a: &str, p: &str, e: &str| (a.to_owned(), p.to_owned(), e.to_owned());
    assert_eq!(
        groups(&labels, "PGS000004"),
        vec![
            t("EUR", "PPM000004", "OR 1.61"),
            t("AFR", "PPM022285", "OR 1.31"),
            t("AMR", "PPM038143", "OR 1.5"),
            t("EAS", "PPM038142", "OR 1.46"),
        ]
    );
    assert!(
        groups(&labels, "PGS000014").contains(&t("AMR", "PPM021506", "OR 1.39")),
        "{:?}",
        groups(&labels, "PGS000014")
    );
}
