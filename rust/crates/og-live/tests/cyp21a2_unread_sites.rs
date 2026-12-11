//! CYP21A2 sites step 35 could not read reach the live page: the Paralogs
//! card names them, and the couple card does not show a one-partner
//! CYP21A2 result as if the other partner had been fully assessed.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{fs, path::Path};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const UNREAD: [&str; 5] = ["I172N", "V237E", "V281L", "Q318X", "R356W"];

/// The live results of a sample folder holding `files`.
fn live(sample: &str, name: &str, files: &[(&str, String)]) -> Value {
    let root = std::env::temp_dir().join(format!("og-live-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    for (path, body) in files {
        let file = root.join(path);
        fs::create_dir_all(file.parent().unwrap()).unwrap();
        fs::write(&file, body).unwrap();
    }
    let repo = Path::new(REPO);
    let summary = post::collect(&Input {
        sample: sample.into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    let live = og_live::results::build(sample, &summary, None).unwrap();
    let _ = fs::remove_dir_all(&root);
    live
}

/// One site read, five under the read count, and an older catalog's
/// six-site negative: the Paralogs card names the five sites.
#[test]
fn the_live_paralogs_card_names_the_five_unread_cyp21a2_sites() {
    let mut t = String::from(
        "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t2\nmodule_total\t4\n\
         expected_total\t4\nestimate\t4.01\nfinding\tnone\nconversion_sites\t.\n\
         psv_PSV_In2G\t30 gene, 30 pseudogene, 0 other reads; copies 2 (2.00); ratio 1.00\n",
    );
    for site in UNREAD {
        t += &format!(
            "psv_PSV_{site}\t5 gene, 6 pseudogene, 0 other reads; copies . (.); ratio .\n"
        );
    }
    t += "target_depth\t40.00\ncontrol_depth\t20.00\nreason\t.\n\
          reading\tno sign of the 30 kb chimeric deletion or of a pseudogene conversion at the six sites read\n\
          mapq0_share\t0.100\nmessage\t.\n";
    let live = live("S", "cyp21a2-unread", &[("paralogs/S_cyp21a2_psv.tsv", t)]);
    let json = dumps(&live, &Dump::default()).unwrap();
    let Value::Str(line) = find_line(&live).unwrap_or_else(|| panic!("no CYP21A2 line in {json}"))
    else {
        unreachable!()
    };
    assert!(!line.contains("six sites read"), "{line}");
    assert!(
        line.contains("not read (under 30 reads), so not assessed there"),
        "{line}"
    );
    for site in UNREAD {
        assert!(
            line.contains(&format!("PSV_{site}")),
            "{site} not in {line}"
        );
    }
    assert!(!line.contains("PSV_In2G"), "{line}");
}

/// Step 39's row (og-couple's couple_report test writes this text) for a
/// CYP21A2 finding in A and five unread sites in B: B's live couple card
/// lists it with the sites, not only as a one-partner count.
#[test]
fn the_live_couple_card_lists_a_one_partner_cyp21a2_row_with_the_partners_unread_sites() {
    let gap = "CYP21A2 was not fully assessed for B: CYP21A2 PSV sites not read (too few reads), so not \
               assessed there: I172N, V237E, V281L, Q318X, R356W. This is not evidence that B carries no \
               CYP21A2 change; a change there could make this a shared gene.";
    let table = format!(
        "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n\
         CYP21A2\t.\tACMG\tCondition-specific review\tone_partner\tcondition-specific review; the other partner not fully assessed\tA\t\
         CYP21A2 deletion from depth and PSV sites (CYP21A2 1 copies, RCCX module total 3 of 4): the 30 kb chimeric deletion pattern; unconfirmed, short reads\t\
         B\t.\tReview the CYP21A2 findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk. {gap}\t.\n\
         GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tA has a finding for GJB2 disease.\t.\n"
    );
    let live = live(
        "B",
        "cyp21a2-couple-gap",
        &[("couple/B_couple_carrier.tsv", table)],
    );
    let json = dumps(&live, &Dump::default()).unwrap();
    for want in [
        gap,
        "One partner, the other not fully assessed",
        "One partner has a finding in CYP21A2, the other was not fully assessed",
    ] {
        assert!(json.contains(want), "{want:?} not in {json}");
    }
    assert!(
        !json.contains("One partner has a finding in GJB2"),
        "{json}"
    );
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
