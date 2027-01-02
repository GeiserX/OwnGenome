//! The live ClinVar finding carries step 06's neighbour caveat: a called
//! variant a few bases away that may share the hit's copy.

use og_live::results::build;
use pycompat::json::{Value, loads};

/// Step 06's neighbour note on the synthetic hit chr22:30000210 C>T
/// (SYNTH2) with a called C>G one base away in the same gene; the same
/// hit and neighbour as the og-clinvar, og-render and og-facts regressions.
const NEIGHBOUR: &str = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted";
const NEIGHBOUR_UNCHECKED: &str = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown; whether it lies in the hit's gene was not checked); the screen matched the individual change; it is not known whether the nearby change sits on the same copy, and if it does, it may affect how the ClinVar result is interpreted";
const NEIGHBOUR_CIS: &str = "a called variant chr22:30000211 C>G sits 1 bp away (same haplotype, in the hit's gene); the screen matched the individual change, and this nearby change on the same copy of the gene may affect how it is interpreted";

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

/// The one live finding of a summary holding the synthetic hit, with
/// `extra` fields added to it.
fn finding(extra: &str) -> Value {
    let summary = format!(
        r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
            "chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het",
            "gene":"SYNTH2","significance":"Pathogenic","stars":1,"dp":35,"gq":60,
            "low_confidence":false{extra}}}]}}}}}}}}"#
    );
    let doc = build("S", &loads(&summary).expect("summary"), None).expect("build");
    let found = list(field(&doc, "findings"));
    let [one] = found else { panic!("{found:?}") };
    one.clone()
}

fn evidence(f: &Value) -> Vec<(String, String)> {
    list(field(f, "evidence"))
        .iter()
        .map(|r| {
            let r = list(r);
            (text(&r[0]).to_owned(), text(&r[1]).to_owned())
        })
        .collect()
}

#[test]
fn the_live_clinvar_finding_names_a_called_neighbour() {
    let plain = finding("");
    assert!(
        !evidence(&plain).iter().any(|(k, _)| k == "Nearby call"),
        "{plain:?}"
    );
    assert!(!format!("{plain:?}").contains("a few bases away"));
    // Unknown phase, checked gene.
    let f = finding(&format!(
        r#","combined_allele":".","neighbour":"{NEIGHBOUR}""#
    ));
    assert!(
        evidence(&f)
            .iter()
            .any(|(k, v)| k == "Nearby call" && v == NEIGHBOUR),
        "{f:?}"
    );
    assert!(
        text(field(&f, "text")).contains(
            "We found another change nearby. We do not know whether both changes are on the same copy of the gene. If they are, the ClinVar result may mean something different."
        ),
        "{f:?}"
    );
    // Unknown phase, unchecked gene: must omit "of the gene".
    let f_unk = finding(&format!(
        r#","combined_allele":".","neighbour":"{NEIGHBOUR_UNCHECKED}""#
    ));
    assert!(
        text(field(&f_unk, "text")).contains(
            "We found another change nearby. We do not know whether both changes are on the same copy. If they are, the ClinVar result may mean something different."
        ),
        "{f_unk:?}"
    );
    assert!(
        !text(field(&f_unk, "text")).contains("of the gene"),
        "{f_unk:?}"
    );
    // Known cis phase keeps the same-copy sentence.
    let f_cis = finding(&format!(
        r#","combined_allele":".","neighbour":"{NEIGHBOUR_CIS}""#
    ));
    assert!(
        text(field(&f_cis, "text")).contains(
            "We found another change nearby on the same copy of the gene. That combined change may make the ClinVar result mean something different."
        ),
        "{f_cis:?}"
    );
}

fn carrier_doc(merged: bool) -> Value {
    let other = if merged {
        r#","clinvar":{"state":"ok","data":{"count":1,"hits":[{"gene":"SYNTH2","chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het","significance":"Pathogenic","stars":1}]}}"#
    } else {
        ""
    };
    let summary = format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"carriers":[{{
        "gene":"SYNTH2","variant":"chr22:30000210 C>T","genotype":"het",
        "condition":"Synthetic","inheritance":"AR","significance":"Pathogenic","stars":1,
        "neighbour":"{NEIGHBOUR}"}}]}}}}{other}}}}}"#
    );
    build("S", &loads(&summary).unwrap(), None).unwrap()
}

#[test]
fn carrier_table_keeps_the_neighbour_with_and_without_clinvar() {
    for merged in [false, true] {
        let doc = carrier_doc(merged);
        let card = list(field(&doc, "chapters"))
            .iter()
            .flat_map(|chapter| list(field(chapter, "sections")))
            .find(|c| text(field(c, "id")) == "carrier-list")
            .unwrap();
        let row = &list(field(field(card, "table"), "rows"))[0];
        assert_eq!(text(&list(row)[3]), "Pathogenic");
        assert!(text(list(row).last().unwrap()).contains(NEIGHBOUR));
    }
}

#[test]
fn carrier_finding_keeps_the_neighbour_even_after_merging() {
    for merged in [false, true] {
        let doc = carrier_doc(merged);
        let found = list(field(&doc, "findings"));
        assert_eq!(found.len(), 1);
        assert_eq!(
            evidence(&found[0])
                .iter()
                .filter(|(k, v)| k == "Nearby call" && v == NEIGHBOUR)
                .count(),
            1
        );
    }
}

#[test]
fn neighbour_keeps_finding_level_for_carrier_and_homozygous_act() {
    let het_doc = carrier_doc(false);
    let het_f = &list(field(&het_doc, "findings"))[0];
    assert_eq!(
        text(field(het_f, "level")),
        "carrier",
        "carrier finding keeps carrier level: {het_f:?}"
    );
    assert!(
        text(field(het_f, "text"))
            .contains("We found another change nearby. We do not know whether both changes are on the same copy of the gene. If they are, the ClinVar result may mean something different."),
        "{het_f:?}"
    );
    let hom_summary = format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"hom_or_hemizygous":[{{
        "gene":"SYNTH2","variant":"chr22:30000210 C>T","genotype":"hom",
        "condition":"Synthetic","inheritance":"AR","significance":"Pathogenic","stars":1,
        "clinical_assessment":{{"version":5,"outcome":"hom","witness":["chr22:30000210 C>T"]}},
        "neighbour":"{NEIGHBOUR}"}}]}}}}}}}}"#
    );
    let hom_doc = build("S", &loads(&hom_summary).unwrap(), None).unwrap();
    let hom_f = &list(field(&hom_doc, "findings"))[0];
    assert_eq!(
        text(field(hom_f, "level")),
        "act",
        "homozygous finding keeps act level: {hom_f:?}"
    );
    assert!(
        text(field(hom_f, "text"))
            .contains("We found another change nearby. We do not know whether both changes are on the same copy of the gene. If they are, the ClinVar result may mean something different."),
        "{hom_f:?}"
    );
}

/// force ClinVar to win the merge over carrier-list via a second
/// gene on the ClinVar row (carrier-list only covers SYNTH2), and assert that
/// the winning ClinVar finding still carries `"Nearby call"` exactly once.
#[test]
fn carrier_finding_keeps_the_neighbour_when_clinvar_wins_merge() {
    let summary = format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"carriers":[{{
            "gene":"SYNTH2","variant":"chr22:30000210 C>T","genotype":"het",
            "condition":"Synthetic","inheritance":"AR","significance":"Pathogenic","stars":1,
            "neighbour":"{NEIGHBOUR}"}}]}}}},
            "clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
                "gene":"SYNTH2,SYNTH_OTHER","chrom":"chr22","pos":30000210,"ref":"C","alt":"T",
                "genotype":"het","significance":"Pathogenic","stars":1}}]}}}}}}}}"#
    );
    let doc = build("S", &loads(&summary).unwrap(), None).unwrap();
    let found = list(field(&doc, "findings"));
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(
        text(field(&found[0], "card")),
        "clinvar",
        "ClinVar must win the merge so carrier's Nearby call is carried across: {:?}",
        found[0]
    );
    assert_eq!(
        evidence(&found[0])
            .iter()
            .filter(|(k, v)| k == "Nearby call" && v == NEIGHBOUR)
            .count(),
        1,
        "{:?}",
        found[0]
    );
}

/// ACMG separate `not_reported` rows carry the neighbour plain
/// sentence and `"Nearby call"` evidence in both the held-only and reason branches.
#[test]
fn acmg_not_reported_finding_carries_neighbour_in_live() {
    let summary = format!(
        r#"{{"sections":{{"acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[],"high_impact":[],"structural":[],"not_reported":[
            {{"gene":"BRCA2","variant":"chr13:32338000 G>A","genotype":"het","source":"ClinVar",
              "condition_not_acmg":true,"reason":"Fanconi anemia, not an ACMG secondary-finding condition",
              "neighbour":"{NEIGHBOUR}"}},
            {{"gene":"LDLR","variant":"chr19:11100000 C>T","genotype":"het","source":"ClinVar",
              "call_evidence":"No genotype quality or read depth",
              "reason":"No genotype quality or read depth",
              "neighbour":"{NEIGHBOUR_UNCHECKED}"}}
        ]}}}}}}}}"#
    );
    let doc = build("S", &loads(&summary).unwrap(), None).unwrap();
    let found = list(field(&doc, "findings"));
    assert_eq!(found.len(), 2, "{found:?}");
    let brca2 = found
        .iter()
        .find(|f| text(field(f, "gene")) == "BRCA2")
        .unwrap();
    assert!(
        text(field(brca2, "text"))
            .contains("We do not know whether both changes are on the same copy of the gene."),
        "{brca2:?}"
    );
    assert!(
        evidence(brca2)
            .iter()
            .any(|(k, v)| k == "Nearby call" && v == NEIGHBOUR),
        "{brca2:?}"
    );
    let ldlr = found
        .iter()
        .find(|f| text(field(f, "gene")) == "LDLR")
        .unwrap();
    assert!(
        text(field(ldlr, "text"))
            .contains("We do not know whether both changes are on the same copy. If they are"),
        "{ldlr:?}"
    );
    assert!(
        !text(field(ldlr, "text")).contains("of the gene"),
        "{ldlr:?}"
    );
    assert!(
        evidence(ldlr)
            .iter()
            .any(|(k, v)| k == "Nearby call" && v == NEIGHBOUR_UNCHECKED),
        "{ldlr:?}"
    );
}

/// A joined unphased ClinVar hit with a third neighbour keeps both
/// `combined_allele` and `neighbour` once in the live ClinVar card table.
#[test]
fn joined_unphased_hit_with_neighbour_keeps_table_cell_and_evidence() {
    let joined_note = "combined allele of chr22:30000401 C>T + chr22:30000403 G>C; unphased, so the parts may sit on different haplotypes";
    let summary = format!(
        r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
            "chrom":"chr22","pos":30000401,"ref":"CAG","alt":"TAC","genotype":"het",
            "gene":"SYNTH2","significance":"Pathogenic","stars":1,"dp":35,"gq":60,
            "low_confidence":false,"joined":true,
            "combined_allele":"{joined_note}","neighbour":"{NEIGHBOUR}"}}]}}}}}}}}"#
    );
    let doc = build("S", &loads(&summary).unwrap(), None).unwrap();
    let card = list(field(&doc, "chapters"))
        .iter()
        .flat_map(|c| list(field(c, "sections")))
        .find(|c| text(field(c, "id")) == "clinvar")
        .unwrap();
    let row = &list(field(field(card, "table"), "rows"))[0];
    let details = text(list(row).last().unwrap());
    assert!(details.contains(joined_note), "{details}");
    assert_eq!(details.matches(NEIGHBOUR).count(), 1, "{details}");
    let found = list(field(&doc, "findings"));
    assert_eq!(found.len(), 1);
    assert!(
        evidence(&found[0])
            .iter()
            .any(|(k, v)| k == "Nearby call" && v == NEIGHBOUR)
    );
}

/// The ClinVar table words the neighbour for both genes of the hit and the
/// carrier list for its own: the merged finding tells the call once, and
/// still adds a neighbour that only the carrier row has.
#[test]
fn a_neighbour_worded_for_two_genes_and_for_one_is_told_once() {
    let note = |tag: &str, gene| {
        og_summary::collect::clinvar::neighbour_note_for_gene(tag.as_bytes(), gene).expect("a note")
    };
    let both = "chr22:30000211:C:G:1:unknown:in+SYNTH2+SYNTH_OTHER";
    let more = "chr22:30000214:A:G:4:unknown:in+SYNTH2";
    for (carrier, second) in [(both.to_owned(), false), (format!("{both}|{more}"), true)] {
        let summary = format!(
            r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"carriers":[{{
                "gene":"SYNTH2","variant":"chr22:30000210 C>T","genotype":"het",
                "condition":"Synthetic","inheritance":"AR","significance":"Pathogenic","stars":1,
                "neighbour":"{}"}}]}}}},
                "clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
                    "gene":"SYNTH2,SYNTH_OTHER","chrom":"chr22","pos":30000210,"ref":"C","alt":"T",
                    "genotype":"het","significance":"Pathogenic","stars":1,
                    "neighbour":"{}"}}]}}}}}}}}"#,
            note(&carrier, Some("SYNTH2")),
            note(both, None),
        );
        let doc = build("S", &loads(&summary).unwrap(), None).unwrap();
        let found = list(field(&doc, "findings"));
        assert_eq!(found.len(), 1, "{found:?}");
        let near: Vec<String> = evidence(&found[0])
            .into_iter()
            .filter(|(k, _)| k == "Nearby call")
            .map(|(_, v)| v)
            .collect();
        let told = |change: &str| {
            near.iter()
                .map(|v| v.matches(change).count())
                .sum::<usize>()
        };
        assert_eq!(told("chr22:30000211 C>G"), 1, "{near:?}");
        assert_eq!(told("chr22:30000214 A>G"), usize::from(second), "{near:?}");
        assert!(near[0].contains("in SYNTH2, SYNTH_OTHER"), "{near:?}");
    }
}
