//! A motif table counted before step 9b required reads placed at the locus
//! (no anchor column) cannot dismiss the RFC1 size flag on the live page.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, Value, dumps};

const DISMISSED: &str = "Motif evidence does not support the RFC1 size flag";

fn expansions(v: &Value) -> Option<&Value> {
    match v {
        Value::Array(v) => v.iter().find_map(expansions),
        Value::Object(o) if o.get("id") == Some(&Value::Str("expansions".into())) => Some(v),
        Value::Object(o) => o.values().find_map(expansions),
        _ => None,
    }
}

/// The RFC1 findings and the expansions card of the live page.
fn live(d: &Sample) -> (usize, String) {
    let summary = d.collect();
    let rfc1 = og_live::results::findings(&summary)
        .unwrap()
        .into_iter()
        .filter(|f| f.gene.as_deref() == Some("RFC1"))
        .count();
    let page = og_live::results::build("S", &summary, None).unwrap();
    let card = dumps(
        expansions(&page).expect("the expansions card"),
        &Dump::default(),
    )
    .unwrap();
    (rfc1, card)
}

#[test]
fn a_motif_table_without_the_anchor_column_cannot_dismiss_the_rfc1_flag() {
    let d = Sample::new("live-motif-anchor", "S");
    put_repeat_sizing(&d);
    let (found, card) = live(&d);
    assert_eq!(found, 0, "a current benign count dismisses the flag");
    assert!(card.contains(DISMISSED), "{card}");

    // The same benign count, newer than Stranger's VCF, without the column.
    d.put(RFC1, "locus\tchrom\tstart\tend\trepeat_reads\tdominant_motif\tdominant_class\tdominant_share\tmotif_shares\tverdict\tnote\nRFC1\tchr4\t39348425\t39348479\t24\tAAAAG\tbenign\t0.92\tAAAAG=0.92,AAAGG=0.08\tbenign_motif\tmotif AAAAG (benign) in 22 of 24 repeat reads (92%): the flag is not supported\n");
    let (found, card) = live(&d);
    assert_eq!(found, 1, "{card}");
    assert!(!card.contains(DISMISSED), "{card}");
}
