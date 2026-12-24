//! The codons that read differently when their SNVs are read together, on the
//! slivar card of both reports.

use og_render::model::Summary;
use og_render::{html, text};

fn summary(more: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-26 12:00 UTC",
 "run": {{"started_utc": "2026-11-26 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{ "slivar": {{"title": "slivar", "state": "ok", "step": "31", "source": "slivar/S1.tsv",
   "file_date": "2026-11-26 11:00:00", "note": null, "data": {{"prioritized": 4, "compound_het_pairs": 0{more}}}}} }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

const CODONS: &str = r#", "same_codon": {"codons": 9, "changed": 2, "changed_if_cis": 1}, "same_codon_common": 1,
 "same_codon_more": 3, "same_codon_shown": [
 {"gene": "BRCA2", "transcript": "ENST1", "protein": "p.Arg141Ter", "alone": "p.Arg141Cys + p.Arg141=",
  "effect": "stop_gained", "variants": "chr1:101 C>T + chr1:103 T>A", "phase": "cis", "copies": "one",
  "frequency": "rare", "acmg_sf": true},
 {"gene": "GB", "transcript": "ENST2", "protein": "p.Tyr7Ser", "alone": "p.Tyr7Ser + p.Tyr7Ter",
  "effect": "stop_removed", "variants": "chr2:11 A>C + chr2:12 C>A", "phase": "unknown", "copies": ".",
  "frequency": "unknown"}]"#;

#[test]
fn both_reports_say_what_the_codon_gives_and_how_sure_the_phase_is() {
    let s = summary(CODONS);
    let t = text::report(&s).unwrap();
    for line in [
        "  Codons with two or more changes: 9\n",
        "  Codons that read differently together: 2\n",
        "  Codons that may, as it is unknown which changes share a copy: 1\n",
        "  Not listed, because each change is common alone: 1\n",
        "    BRCA2 (ACMG list) p.Arg141Ter: new stop, which no change gives alone (alone: p.Arg141Cys + p.Arg141=); one copy, rare; chr1:101 C>T + chr1:103 T>A\n",
        "    GB       p.Tyr7Ser: would be no stop, though one change alone gives one, if both are on one copy (alone: p.Tyr7Ser + p.Tyr7Ter); phase unknown, frequency unknown; chr2:11 A>C + chr2:12 C>A\n",
        "    ... 3 more in the codon table\n",
        "VEP reads each variant alone.",
    ] {
        assert!(t.contains(line), "no {line:?} in\n{t}");
    }
    let h = html::report(&s).unwrap();
    for part in [
        "p.Arg141Ter: new stop, which no change gives alone",
        "BRCA2 (ACMG list)",
        "one copy, rare",
        "Copies and rarity",
        "would be no stop, though one change alone gives one, if both are on one copy",
        "phase unknown, frequency unknown",
        "3 more in the codon table.",
        "chr1:101-103",
    ] {
        assert!(h.contains(part), "no {part:?} in the page");
    }
}

/// The control: a summary from before the table keeps its card as it was.
#[test]
fn a_summary_without_the_codons_says_nothing_of_them() {
    let s = summary("");
    let t = text::report(&s).unwrap();
    assert!(
        !t.contains("Codons with") && !t.contains("VEP reads each variant alone"),
        "{t}"
    );
    assert!(!html::report(&s).unwrap().contains("Codons with"));
}

/// One shown codon with this effect, phase, frequency and changes.
fn shown(effect: &str, phase: &str, frequency: &str, variants: &str) -> String {
    let s = summary(&format!(
        r#", "same_codon": {{"codons": 1, "changed": 1, "changed_if_cis": 0}}, "same_codon_shown": [
 {{"gene": "GA", "transcript": "ENST1", "protein": "p.X", "alone": "p.Y + p.Z", "effect": "{effect}",
  "variants": "{variants}", "phase": "{phase}", "copies": "one", "frequency": "{frequency}"}}]"#
    ));
    let t = text::report(&s).unwrap();
    t.lines().find(|l| l.contains("p.X: ")).unwrap().to_owned()
}

/// What is only possible is never said as a fact, whatever the effect.
#[test]
fn a_codon_of_unknown_phase_is_worded_as_a_condition() {
    let two = "chr1:1 A>C + chr1:2 A>C";
    for effect in [
        "stop_gained",
        "stop_lost",
        "stop_removed",
        "stop_loss_removed",
        "other_amino_acid",
        "amino_acid_restored",
    ] {
        let open = shown(effect, "unknown", "rare", two);
        assert!(
            open.contains("p.X: would ") && open.contains(" if both are on one copy"),
            "{open}"
        );
        let sure = shown(effect, "cis", "rare", two);
        assert!(!sure.contains("would") && !sure.contains(" if "), "{sure}");
    }
    let three = format!("{two} + chr1:3 A>C");
    let open = shown("stop_gained", "unknown", "rare", &three);
    assert!(
        open.contains("would be a new stop if all three are on one copy"),
        "{open}"
    );
}

/// `CCA` with C>T, C>A and A>C: the first two give `TAA`, a stop, and all three
/// `TAC`. So a row of two of them holds only without the third.
#[test]
fn two_of_three_changes_are_worded_without_the_third() {
    let row = |protein: &str, effect: &str, variants: &str, more: &str| {
        format!(
            r#"{{"gene": "GA", "transcript": "ENST1", "protein": "{protein}", "effect": "{effect}", "phase": "unknown",
  "alone": "p.Y", "variants": "{variants}", "copies": ".", "frequency": "rare"{more}}}"#
        )
    };
    let two = "chr1:1 C>T + chr1:2 C>A";
    let all = format!("{two} + chr1:3 A>C");
    let s = summary(&format!(
        r#", "same_codon": {{"codons": 1, "changed": 0, "changed_if_cis": 1}}, "same_codon_shown": [{}, {}]"#,
        row("p.Pro1Ter", "stop_gained", two, r#", "other_changes": 1"#),
        row("p.Pro1Tyr", "other_amino_acid", &all, "")
    ));
    for page in [text::report(&s).unwrap(), html::report(&s).unwrap()] {
        for part in [
            "p.Pro1Ter: would be a new stop if only these two changes are on one copy",
            "p.Pro1Tyr: would be an amino acid no change gives alone if all three are on one copy",
            "no other change of that codon",
        ] {
            assert!(page.contains(part), "no {part:?} in\n{page}");
        }
        assert!(!page.contains("if both"));
    }
}

/// The frequency is of each change, not of the codon with both.
#[test]
fn a_listed_stop_of_common_changes_says_whose_frequency_it_is() {
    let line = shown("stop_gained", "cis", "common", "chr1:1 A>C + chr1:2 A>C");
    assert!(
        line.contains("one copy, each change is common alone;"),
        "{line}"
    );
}

/// A table that could not be made is no table without codons.
#[test]
fn an_unavailable_table_says_why_and_counts_nothing() {
    let s = summary(r#", "same_codon": {"unavailable": "no Codons in the CSQ"}"#);
    let (t, h) = (text::report(&s).unwrap(), html::report(&s).unwrap());
    let why = "not read together (no Codons in the CSQ)";
    assert!(
        t.contains(&format!("  Codons with two or more changes: {why}\n")),
        "{t}"
    );
    assert!(h.contains(why));
    for page in [t, h] {
        assert!(!page.contains("read differently") && !page.contains("VEP reads each variant"));
    }
}
