//! Step 39's FXN rows that the counts alone would hide reach the live
//! couple card: unresolved-only calls, listed for review and not counted
//! as a change, and a one-partner row whose other partner has no FXN
//! estimate.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, dumps};
use std::{fs, path::Path};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const HEADER: &str = "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n";

/// B's live results as JSON, from B's copy of the couple table.
fn live_json(name: &str, table: &str) -> String {
    let root = std::env::temp_dir().join(format!("og-live-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let file = root.join("couple/B_couple_carrier.tsv");
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(&file, table).unwrap();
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
    dumps(&live, &Dump::default()).unwrap()
}

#[test]
fn the_live_couple_card_lists_unresolved_only_fxn_calls_for_review() {
    let why = "The FXN call of A and B is unresolved: no allele has the evidence to count as changed, so it is neither counted as a change nor ruled out; a clinical test resolves it.";
    let json = live_json(
        "couple-fxn-unresolved",
        &format!(
            "{HEADER}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review\tA\ta-unresolved\t\
             B\tb-unresolved\t{why}\t.\n"
        ),
    );
    for want in [
        why,
        "Unresolved, not counted as a change",
        "Unresolved finding in FXN, not counted as a change",
    ] {
        assert!(json.contains(want), "{want:?} not in {json}");
    }
    assert!(
        !json.contains("Both partners have findings in FXN"),
        "{json}"
    );
}

#[test]
fn the_live_couple_card_lists_a_one_partner_fxn_row_whose_partner_was_not_called() {
    let gap = "FXN was not fully assessed for B: ExpansionHunter wrote no FXN repeat estimate. This is not \
               evidence that B carries no FXN change; a change there could make this a shared gene.";
    let json = live_json(
        "couple-fxn-gap",
        &format!(
            "{HEADER}FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other partner \
             not fully assessed\tA\ta-expansion\tB\t.\tA has a finding for Friedreich ataxia. {gap}\t.\n\
             GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tx\t.\n"
        ),
    );
    for want in [
        gap,
        "One partner, the other not fully assessed",
        "One partner has a finding in FXN, the other was not fully assessed",
    ] {
        assert!(json.contains(want), "{want:?} not in {json}");
    }
    assert!(
        !json.contains("One partner has a finding in GJB2"),
        "{json}"
    );
}
