use super::*;

fn screen(d: &Dir, weak: bool) {
    let ped = d.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n",
    );
    let mut a = fixture::hits();
    if weak {
        a = a.replace("0/1:60:", "0/1:5:");
    }
    let (rc, log) = common::og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &repo("assets/carrier_genes.tsv"),
            "--clinvar",
            &format!("A={}", d.put("A.vcf", &a)),
            "--clinvar",
            &format!("B={}", d.put("B.vcf", &fixture::hits())),
            "--par-bed",
            &repo("assets/par_grch38.bed"),
            "--out-dir",
            &d.path("family"),
        ],
    );
    assert_eq!(rc, 0, "{log}");
}

pub fn weak_call() {
    let row = |weak| {
        let d = Dir::new("weak-couple");
        screen(&d, weak);
        common::by_gene(&d.path("family/couple_A_B.tsv"))
            .remove("CFTR")
            .unwrap()
    };
    let (strong, weak) = (row(false), row(true));
    assert_eq!(strong["result"], "shared");
    assert_eq!(weak["result"], "shared");
    assert_ne!(strong["genotype_model"], ".");
    assert_eq!(weak["genotype_model"], ".");
    assert!(weak["findings_a"].contains("low-confidence"));
    assert_eq!(weak["findings_b"], strong["findings_b"]);
}

#[test]
fn missing_couple_table_beside_positive_report() {
    let d = Dir::new("missing-table");
    screen(&d, false);
    d.put("family/members.tsv","sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nA\tfemale\t\t\tB\tyes\tyes\nB\tmale\t\t\tA\tyes\tyes\n");
    let read = || {
        let state = og_live::family::family_state("family", Path::new(&d.path("family"))).unwrap();
        json_value(&state)["couples"][0].take()
    };
    let before = read();
    assert_eq!(before["screened"], true);
    assert_eq!(before["shared"], 1);
    fs::remove_file(d.path("family/couple_A_B.tsv")).unwrap();
    assert!(common::read(&d.path("family/couple_A_B.md")).contains("CFTR"));
    let after = read();
    assert_eq!(after["screened"], false);
    assert!(after["table"].is_null());
}
