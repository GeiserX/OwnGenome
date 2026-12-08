//! A ClinVar hit whose CLNSIG mixes P/LP with low penetrance, a risk-allele
//! term or a non-disease term after `|` keeps those terms, in words.
//!
//! Setup keeps every ClinVar record whose CLNSIG names Pathogenic or
//! Likely_pathogenic, so `Pathogenic,_low_penetrance`,
//! `Likely_pathogenic/Likely_risk_allele` and `Pathogenic|protective` reach
//! step 06's hits. The collector carried only the raw label, so the reports
//! and the live page showed `Pathogenic|protective` as if it were plain P/LP.
//! The headline count does not change here: each still counts as one match.

use indexmap::IndexMap;
use og_summary::collect::clinvar::{ClinVar, Floor, HitsVcf, Qualified};
use pycompat::json::Value;

/// One confident heterozygous step 06 hit in GENE with CLNSIG `clnsig`.
fn hit(pos: i128, gene: &str, clnsig: &str) -> Vec<String> {
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG={clnsig};\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
    );
    [
        "chr1",
        &pos.to_string(),
        ".",
        "C",
        "T",
        ".",
        "PASS",
        &info,
        "GT:GQ:DP",
        "0/1:60:35",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

type Row = IndexMap<String, Value>;

fn object(v: &Value) -> &Row {
    let Value::Object(m) = v else { panic!("{v:?}") };
    m
}

fn str_of<'a>(m: &'a Row, k: &str) -> &'a str {
    match m.get(k) {
        Some(Value::Str(s)) => s,
        other => panic!("{k}: {other:?} in {m:?}"),
    }
}

fn qualifiers(m: &Row) -> Vec<&str> {
    match m.get("qualifiers") {
        Some(Value::Array(a)) => a
            .iter()
            .map(|x| match x {
                Value::Str(s) => s.as_str(),
                _ => panic!("{x:?}"),
            })
            .collect(),
        other => panic!("qualifiers: {other:?} in {m:?}"),
    }
}

#[test]
fn qualified_classifications_keep_their_terms_and_still_count() {
    let records = vec![
        hit(100, "GENEA", "Pathogenic,_low_penetrance"),
        hit(200, "GENEB", "Likely_pathogenic/Likely_risk_allele"),
        hit(300, "GENEC", "Pathogenic|protective"),
        hit(400, "GENED", "Pathogenic"),
    ];
    let hits = HitsVcf {
        path: "hits.vcf".into(),
        rel: "clinvar/S_clinvar_hits.vcf".into(),
        read: Ok((Floor::default(), records)),
    };
    let none = |_: &str| -> Option<(String, String)> { None };
    let v = ClinVar::read(&hits, "", &none, "S").unwrap().to_json();
    let d = object(&v);
    // The headline count is unchanged: four P/LP matches.
    assert_eq!(d.get("count"), Some(&Value::Int(4)), "{d:?}");
    let Some(Value::Array(rows)) = d.get("hits") else {
        panic!("{d:?}")
    };
    let by_gene = |g: &str| {
        rows.iter()
            .map(object)
            .find(|m| str_of(m, "gene") == g)
            .unwrap_or_else(|| panic!("{g} not in {rows:?}"))
    };

    let a = by_gene("GENEA");
    assert_eq!(str_of(a, "significance"), "Pathogenic, low penetrance");
    assert_eq!(
        str_of(a, "significance_label"),
        "Pathogenic (low penetrance)"
    );
    assert_eq!(
        str_of(a, "significance_class"),
        "Pathogenic (low penetrance)"
    );
    assert_eq!(qualifiers(a), ["low penetrance"]);

    let b = by_gene("GENEB");
    assert_eq!(
        str_of(b, "significance_label"),
        "Likely pathogenic; also listed as: likely risk allele"
    );
    assert_eq!(str_of(b, "significance_class"), "Likely pathogenic");
    assert_eq!(qualifiers(b), ["likely risk allele"]);

    let c = by_gene("GENEC");
    assert_eq!(str_of(c, "significance"), "Pathogenic|protective");
    assert_eq!(
        str_of(c, "significance_label"),
        "Pathogenic; also listed as: protective"
    );
    assert_eq!(str_of(c, "significance_class"), "Pathogenic");
    assert_eq!(qualifiers(c), ["protective"]);

    // Plain P/LP: no new field, as before.
    let p = by_gene("GENED");
    assert_eq!(str_of(p, "significance"), "Pathogenic");
    for k in ["significance_label", "significance_class", "qualifiers"] {
        assert!(!p.contains_key(k), "{k} on a plain hit: {p:?}");
    }
}

#[test]
fn the_terms_clinvar_writes_read_in_words() {
    let label = |s: &str| Qualified::of(s).map(|q| q.label);
    assert_eq!(label("Pathogenic"), None);
    assert_eq!(label("Likely_pathogenic"), None);
    assert_eq!(label("Pathogenic/Likely_pathogenic"), None);
    assert_eq!(
        label("Likely_pathogenic,_low_penetrance").as_deref(),
        Some("Likely pathogenic (low penetrance)")
    );
    assert_eq!(
        label("Pathogenic/Likely_pathogenic/Established_risk_allele").as_deref(),
        Some("Pathogenic/Likely pathogenic; also listed as: established risk allele")
    );
    assert_eq!(
        label("Pathogenic/Likely_pathogenic|risk_factor").as_deref(),
        Some("Pathogenic/Likely pathogenic; also listed as: risk factor")
    );
    assert_eq!(
        label("Pathogenic|drug_response|other").as_deref(),
        Some("Pathogenic; also listed as: drug response, other")
    );
    assert_eq!(
        label("Pathogenic|Affects").as_deref(),
        Some("Pathogenic; also listed as: affects")
    );
    let q = Qualified::of("Pathogenic,_low_penetrance|risk_factor").unwrap();
    assert_eq!(q.class, "Pathogenic (low penetrance)");
    assert_eq!(q.qualifiers, ["low penetrance", "risk factor"]);
    for s in [
        "Pathogenic,_low_penetrance",
        "Likely_pathogenic/Likely_risk_allele",
        "Pathogenic|confers_sensitivity",
    ] {
        let q = Qualified::of(s).unwrap();
        for t in [&q.label, &q.class] {
            assert!(!t.contains('_') && !t.contains('|'), "{s}: {t}");
        }
    }
}
