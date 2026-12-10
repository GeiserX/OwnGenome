//! The live mito card puts the second-lineage caveat in front of the
//! heteroplasmy count when Haplocheck has not shown the chrM calls to be
//! free of contamination, and names the flag on each heteroplasmic site
//! that the collector marked `possible_contamination` (Haplocheck YES).

use og_live::results;
use og_render::sections::mito::{HETEROPLASMY_CAVEAT, POSSIBLE_CONTAMINATION};
use pycompat::json::{Dump, Value, dumps, loads};

fn mito_card(note: Option<&str>, flagged: bool) -> String {
    let note = note.map_or(String::new(), |n| {
        format!(r#""contamination_note": "{n}","#)
    });
    let flag = if flagged {
        r#", "possible_contamination": true"#
    } else {
        ""
    };
    let raw = format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{"mito": {{"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {{
    {note}
    "pass": 30, "heteroplasmic": 1, "heteroplasmy_floor": 0.05,
    "heteroplasmic_origin_edge": 0, "heteroplasmic_low_af": 0,
    "origin_edge_regions": ["m.1-500", "m.16000-16569"], "low_af_ceiling": 0.1,
    "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
    "heteroplasmic_sites": [{{"pos": 11778, "ref": "G", "alt": "A", "af": 0.12, "origin_edge": false, "low_af": false{flag}}}]
 }}}}}}, "not_run": [], "not_assessed": []}}"#
    );
    let val = loads(&raw).expect("parse summary");
    let built = results::build("TEST", &val, None).expect("build results");
    let Value::Object(root) = built else {
        panic!("expected object");
    };
    let Some(Value::Array(chapters)) = root.get("chapters") else {
        panic!("expected chapters array");
    };
    for ch in chapters {
        if let Value::Object(co) = ch
            && let Some(Value::Array(cards)) = co.get("sections")
        {
            for c in cards {
                if let Value::Object(card) = c
                    && matches!(card.get("id"), Some(Value::Str(id)) if id == "mito")
                {
                    return dumps(c, &Dump::default()).expect("dump card");
                }
            }
        }
    }
    panic!("mito card not found");
}

#[test]
fn mixed_lineages_put_the_caveat_before_the_count_and_flag_the_site() {
    let yes = "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved.";
    let card = mito_card(Some(yes), true);
    let caveat = card.find(HETEROPLASMY_CAVEAT).expect("caveat");
    let count = card.find("Heteroplasmic sites").expect("count");
    assert!(caveat < count, "{card}");
    assert!(
        card.contains(&format!(
            r#"["m.11778G>A", "12.0%", "{POSSIBLE_CONTAMINATION}"]"#
        )),
        "{card}"
    );
}

#[test]
fn a_clean_check_has_no_caveat() {
    let card = mito_card(None, false);
    assert!(!card.contains(HETEROPLASMY_CAVEAT), "{card}");
    assert!(card.contains(r#"["m.11778G>A", "12.0%"]"#), "{card}");
}
