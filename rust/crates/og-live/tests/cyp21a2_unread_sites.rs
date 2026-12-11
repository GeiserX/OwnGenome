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
    // The card and the finding each name the gap: one is not read through
    // the other.
    let card = dumps(couple_card(&live), &Dump::default()).unwrap();
    for want in [
        "One partner, the other not fully assessed",
        &format!(
            "CYP21A2, one partner, the other not fully assessed: Review the CYP21A2 findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk. {gap}"
        ),
        r#"["Genes with findings in one partner", "1"]"#,
        r#"["Genes with findings in one partner, the other not fully assessed", "1"]"#,
    ] {
        assert!(card.contains(want), "{want:?} not in the card {card}");
    }
    let findings = dumps(field(&live, "findings").unwrap(), &Dump::default()).unwrap();
    for want in [
        gap,
        "One partner has a finding in CYP21A2, the other was not fully assessed",
    ] {
        assert!(
            findings.contains(want),
            "{want:?} not in the findings {findings}"
        );
    }
    assert!(
        !findings.contains("One partner has a finding in GJB2"),
        "{findings}"
    );
}

/// Step 39's shared CYP21A2 row (og-couple's couple_report test writes this
/// text) whose partner B has the finding and I172N unread: the live finding
/// keeps the shared result and names B's gap.
#[test]
fn a_shared_cyp21a2_row_names_the_finding_partners_unread_site() {
    let gap = "CYP21A2 was not fully assessed for B: CYP21A2 PSV sites not read (too few reads), so not \
               assessed there: I172N. The CYP21A2 finding listed for B stands; a further CYP21A2 change \
               there was not seen.";
    let del = "CYP21A2 deletion from depth and PSV sites (CYP21A2 1 copies, RCCX module total 3 of 4): the \
               30 kb chimeric deletion pattern; unconfirmed, short reads";
    let table = format!(
        "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n\
         CYP21A2\t.\tACMG\tCondition-specific review\tshared\tcondition-specific review\tA\t{del}\tB\t{del}\t\
         Review the CYP21A2 findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk. {gap}\t.\n"
    );
    let live = live(
        "B",
        "cyp21a2-shared-gap",
        &[("couple/B_couple_carrier.tsv", table)],
    );
    let card = dumps(couple_card(&live), &Dump::default()).unwrap();
    assert!(card.contains(r#"["Shared-gene findings", "1"]"#), "{card}");
    let findings = dumps(field(&live, "findings").unwrap(), &Dump::default()).unwrap();
    for want in [gap, "Both partners have findings in CYP21A2"] {
        assert!(
            findings.contains(want),
            "{want:?} not in the findings {findings}"
        );
    }
}

/// One RCCX module fewer with five sites unread: the Paralogs card gives a
/// module loss of unresolved type with the five sites, never a pseudogene
/// deletion.
#[test]
fn the_live_paralogs_card_leaves_a_module_loss_with_unread_sites_unresolved() {
    let mut t = String::from(
        "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t2\nmodule_total\t3\n\
         expected_total\t4\nestimate\t3.01\nfinding\tmodule_loss\nconversion_sites\t.\n\
         psv_PSV_In2G\t30 gene, 15 pseudogene, 0 other reads; copies 2 (2.00); ratio 1.00\n",
    );
    for site in UNREAD {
        t += &format!(
            "psv_PSV_{site}\t1 gene, 0 pseudogene, 0 other reads; copies . (.); ratio .\n"
        );
    }
    t += &format!(
        "target_depth\t40.00\ncontrol_depth\t20.00\nreason\t.\nreading\t{}; not read (under 30 reads), so not \
         assessed there: PSV_I172N, PSV_V237E, PSV_V281L, PSV_Q318X, PSV_R356W\nmapq0_share\t0.100\nmessage\t.\n",
        "one RCCX module fewer with CYP21A2 kept at the sites read, but the deletion type is not resolved: \
         it may be a CYP21A1P (pseudogene) deletion, common and not a carrier finding, or the 30 kb chimeric \
         deletion, a carrier pattern for 21-hydroxylase deficiency (congenital adrenal hyperplasia); the two \
         can differ at the sites not read, and a clinical test (MLPA or long-range PCR) tells them apart"
    );
    let live = live(
        "S",
        "cyp21a2-module-loss",
        &[("paralogs/S_cyp21a2_psv.tsv", t)],
    );
    let json = dumps(&live, &Dump::default()).unwrap();
    let Value::Str(line) = find_line(&live).unwrap_or_else(|| panic!("no CYP21A2 line in {json}"))
    else {
        unreachable!()
    };
    for want in [
        "module total 3 of 4, finding module_loss",
        "but the deletion type is not resolved",
        "not read (under 30 reads), so not assessed there: PSV_I172N",
    ] {
        assert!(line.contains(want), "{want:?} not in {line}");
    }
    assert!(!line.contains("pseudogene_deletion"), "{line}");
}

/// The couple card of the live results.
fn couple_card(live: &Value) -> &Value {
    let Some(Value::Array(chapters)) = field(live, "chapters") else {
        panic!("no chapters")
    };
    chapters
        .iter()
        .filter_map(|c| match field(c, "sections") {
            Some(Value::Array(s)) => Some(s),
            _ => None,
        })
        .flatten()
        .find(|c| matches!(field(c, "id"), Some(Value::Str(id)) if id == "couple"))
        .expect("a couple card")
}

/// `v[k]` of an object.
fn field<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(k),
        _ => None,
    }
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
