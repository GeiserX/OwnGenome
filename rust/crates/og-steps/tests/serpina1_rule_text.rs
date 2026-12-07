//! The SERPINA1 rule of step 42 reads two sites (S and Z). Its M/M reading
//! says no S and no Z were detected at those sites, and its note does not
//! present a serum level alone as proof of a deficiency or of its absence:
//! the diagnosis reads the level with Pi typing or gene testing, and
//! inflammation or pregnancy raises the level (ATS/ERS 2003; Sandhaus et al.
//! 2016, recommendations 1f and 1g).

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn serpina1() -> Vec<Vec<String>> {
    std::fs::read_to_string(format!("{REPO}/assets/genotype_rules.tsv"))
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|c| c.len() > 2 && c[1] == "SERPINA1")
        .collect()
}

#[test]
fn the_serpina1_note_does_not_rest_a_diagnosis_on_a_serum_level_alone() {
    let lines = serpina1();
    let note = &lines.iter().find(|c| c[0] == "rule").unwrap()[6];
    assert!(!note.contains("level confirms a deficiency"), "{note}");
    assert!(
        note.contains("Pi typing or SERPINA1 gene testing"),
        "{note}"
    );
    assert!(
        note.contains("inflammation and pregnancy raise the level"),
        "{note}"
    );
    assert!(
        note.contains("other deficiency and null alleles are not read"),
        "{note}"
    );
}

#[test]
fn the_mm_reading_says_what_the_two_sites_show() {
    let lines = serpina1();
    let mm = lines
        .iter()
        .find(|c| c[0] == "combination" && c[2] == "M/M")
        .unwrap();
    assert!(
        mm[4].starts_with("No S and no Z detected at the two sites read"),
        "{}",
        mm[4]
    );
    assert!(
        mm[4].contains("unless a rarer allele is present"),
        "{}",
        mm[4]
    );
}
