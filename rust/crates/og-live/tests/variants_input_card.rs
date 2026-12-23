//! The live site's variant card names its input as the report does: a chip
//! file converted by chip-to-vcf (summary `source: array`) or a vendor VCF
//! (`source: vendor_vcf`) is titled "Input genotypes", carries the input
//! caveat, not the DeepVariant one, shows the records and the non-reference
//! genotypes, and shows a PASS count only when the file was filtered. Step
//! 03's own calls keep the card they had. Synthetic summaries.

use og_live::state::Obj;
use og_render::notes::{ARRAY_VARIANTS_NOTE, VARIANTS_NOTE};
use pycompat::json::{self, Value};

/// The results page's variant card for a variants section with `data`.
fn card(data: &str) -> Obj {
    let summary = format!(
        r#"{{"databases": {{}}, "sections": {{"variants": {{"title": "Variant calling", "state": "ok", "data": {data}}}}}}}"#
    );
    let v = json::loads(&summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
    };
    let Some(Value::Array(chapters)) = root.get("chapters") else {
        panic!("no chapters")
    };
    for ch in chapters {
        let Value::Object(ch) = ch else { continue };
        let Some(Value::Array(cards)) = ch.get("sections") else {
            continue;
        };
        for card in cards {
            let Value::Object(card) = card else { continue };
            if card.get("id") == Some(&Value::Str("variants".into())) {
                return card.clone();
            }
        }
    }
    panic!("no variant card in {out:?}")
}

fn text(v: Option<&Value>) -> String {
    match v {
        Some(Value::Str(s)) => s.clone(),
        other => panic!("{other:?}"),
    }
}

fn strings(v: Option<&Value>) -> Vec<String> {
    let Some(Value::Array(items)) = v else {
        panic!("{v:?}")
    };
    items.iter().map(|x| text(Some(x))).collect()
}

/// The card's facts as `label: value`.
fn facts(card: &Obj) -> Vec<String> {
    let Some(Value::Array(rows)) = card.get("facts") else {
        panic!("{card:?}")
    };
    rows.iter()
        .map(|row| {
            let Value::Array(pair) = row else {
                panic!("{row:?}")
            };
            format!("{}: {}", text(pair.first()), text(pair.get(1)))
        })
        .collect()
}

#[test]
fn a_chip_file_is_shown_as_input_genotypes_not_deepvariant_calls() {
    let c = card(
        r#"{"total": 600000, "pass": 0, "snps": 190000, "indels": 1000,
        "source": "array", "variant_genotypes": 200000, "filtered": false}"#,
    );
    assert_eq!(text(c.get("title")), "Input genotypes (genotyping array)");
    let caveats = strings(c.get("caveat"));
    assert_eq!(caveats, [ARRAY_VARIANTS_NOTE], "{caveats:?}");
    assert_eq!(
        facts(&c),
        [
            "Records in the file: 600000",
            "Non-reference genotypes: 200000",
            "SNPs: 190000",
            "Indels: 1000",
        ]
    );
}

#[test]
fn a_filtered_vendor_vcf_shows_its_pass_records() {
    let c = card(
        r#"{"total": 4000000, "pass": 3900000, "snps": 3500000, "indels": 500000,
        "source": "vendor_vcf", "variant_genotypes": 4000000, "filtered": true}"#,
    );
    assert_eq!(text(c.get("title")), "Input genotypes (vendor VCF)");
    assert_eq!(strings(c.get("caveat")), [ARRAY_VARIANTS_NOTE]);
    let f = facts(&c);
    assert!(f.contains(&"PASS records: 3900000".to_owned()), "{f:?}");
    assert!(!f.iter().any(|x| x.starts_with("PASS variants")), "{f:?}");
}

#[test]
fn step_03_calls_keep_their_card() {
    let c = card(r#"{"total": 4800000, "pass": 4700000, "snps": 4000000, "indels": 800000}"#);
    assert_eq!(text(c.get("title")), "Variant calling");
    assert_eq!(strings(c.get("caveat")), [VARIANTS_NOTE]);
    assert_eq!(
        facts(&c),
        [
            "VCF records (PASS and filtered): 4800000",
            "PASS records: 4700000",
            "Variants (PASS, genotype with an ALT allele): not counted (summary from an older version)",
            "SNP records: 4000000",
            "Indel records: 800000",
        ]
    );
}

#[test]
fn a_file_without_genotypes_is_not_said_to_have_any() {
    let c = card(
        r#"{"total": 2, "pass": 2, "snps": 2, "indels": 0, "pass_alt_gt": null,
        "source": "vendor_vcf", "variant_genotypes": 2, "filtered": true}"#,
    );
    assert_eq!(
        facts(&c)[1],
        "Sites with an ALT allele (the file has no genotypes): 2"
    );
}
