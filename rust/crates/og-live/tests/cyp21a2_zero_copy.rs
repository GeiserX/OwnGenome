//! A summary collected again from a run whose CYP21A2 table (step 35) holds
//! 0 copies beside the old one-copy (carrier) reading: the live results show
//! the no-copy reading with its locus-specific confirmation, never the
//! carrier text.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{fs, path::Path};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const STORED: &str = "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t0\nmodule_total\t2\n\
    expected_total\t4\nestimate\t2.00\nfinding\tdeletion\nconversion_sites\t.\n\
    psv_PSV_In2G\t0 gene, 45 pseudogene, 0 other reads; copies 0 (0.00); ratio 0.00\n\
    psv_PSV_I172N\t15 gene, 30 pseudogene, 0 other reads; copies 1 (1.00); ratio 0.50\n\
    psv_PSV_V281L\t30 gene, 15 pseudogene, 0 other reads; copies 2 (2.00); ratio 1.00\n\
    target_depth\t30.00\ncontrol_depth\t30.00\nreason\t.\n\
    reading\tone RCCX module fewer and one CYP21A2 copy fewer at the differing sites: the pattern of the 30 kb CYP21A1P/CYP21A2 chimeric deletion, a common cause of carrier status for 21-hydroxylase deficiency (congenital adrenal hyperplasia); unconfirmed: a clinical test (MLPA or long-range PCR) confirms it\n\
    mapq0_share\t0.100\nmessage\t.\n";

#[test]
fn live_results_reread_a_stored_zero_copy_cyp21a2_table() {
    let root = std::env::temp_dir().join(format!("og-live-cyp21a2-zero-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let file = root.join("paralogs/S_cyp21a2_psv.tsv");
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(&file, STORED).unwrap();
    let repo = Path::new(REPO);
    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    let live = og_live::results::build("S", &summary, None).unwrap();
    let _ = fs::remove_dir_all(&root);
    let json = dumps(&live, &Dump::default()).unwrap();
    let Value::Str(line) = find_line(&live).unwrap_or_else(|| panic!("no CYP21A2 line in {json}"))
    else {
        unreachable!()
    };
    let reading = line
        .split_once(". Reading: ")
        .unwrap_or_else(|| panic!("no reading in {line}"))
        .1;
    for gone in ["carrier status", "one CYP21A2 copy fewer", "PSV_I172N"] {
        assert!(!reading.contains(gone), "{gone:?} in {reading}");
    }
    for want in [
        "PSV_In2G (c.293-13A/C>G (In2G, intron 2))",
        "not a carrier pattern",
        "both chromosomes",
        "clinical confirmation of copy number and phase",
        "(MLPA, long-range PCR or targeted sequencing)",
    ] {
        assert!(reading.contains(want), "{want:?} not in {reading}");
    }
}

/// Step 39's finding for a partner whose CYP21A2 table estimates no copy
/// at a site (og-couple's couple_report test writes this text): the live
/// couple card shows its possible-biallelic, copy-number and phase wording.
#[test]
fn the_live_couple_card_keeps_a_zero_copy_cyp21a2_finding_qualified() {
    let finding = "possible CYP21A2 change on both chromosomes (CYP21A2 0 copies, RCCX module total 2 of 4, PSV sites): an estimate of 0 CYP21A2 copies with the gene's own base at PSV_In2G (c.293-13A/C>G (In2G, intron 2)), from read depth: a possible pattern of a CYP21A2 change on both chromosomes (the 30 kb chimeric deletion or a pseudogene conversion on each, or one of each), as in 21-hydroxylase deficiency (congenital adrenal hyperplasia), not a carrier pattern; not established: a depth estimate rounds, reads with the gene's base can remain, and short reads do not tell which chromosome carries a change; it needs clinical confirmation of copy number and phase (MLPA, long-range PCR or targeted sequencing)";
    let root = std::env::temp_dir().join(format!("og-live-cyp21a2-couple-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let file = root.join("couple/B_couple_carrier.tsv");
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(
        &file,
        format!(
            "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n\
             CYP21A2\tAR\tACMG\t21-hydroxylase deficiency\tshared\t1 in 4 per pregnancy\tA\t{finding}\tB\tCYP21A2 deletion from depth and PSV sites (CYP21A2 1 copies, RCCX module total 2 of 4): the 30 kb chimeric deletion pattern; unconfirmed, short reads\tx\n"
        ),
    )
    .unwrap();
    let repo = Path::new(REPO);
    let summary = post::collect(&Input {
        sample: "B".into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    let live = og_live::results::build("B", &summary, None).unwrap();
    let _ = fs::remove_dir_all(&root);
    let json = dumps(&live, &Dump::default()).unwrap();
    assert!(json.contains(finding), "{json}");
}

/// The first string anywhere in the results that holds the CYP21A2 line.
fn find_line(v: &Value) -> Option<&Value> {
    match v {
        Value::Str(s) if s.contains("CYP21A2 (RCCX module") && s.contains("Reading:") => Some(v),
        Value::Array(a) => a.iter().find_map(find_line),
        Value::Object(o) => o.values().find_map(find_line),
        _ => None,
    }
}
