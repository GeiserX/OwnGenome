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
        "  Read differently together / if on one copy (phase unknown): 2 / 1\n",
        "  Of these common, not listed: 1\n",
        "    BRCA2 (ACMG list) p.Arg141Ter: new stop, which no change gives alone (alone: p.Arg141Cys + p.Arg141=); one copy, rare; chr1:101 C>T + chr1:103 T>A\n",
        "    GB       p.Tyr7Ser: no stop, though one change alone gives one (alone: p.Tyr7Ser + p.Tyr7Ter); phase unknown, frequency unknown; chr2:11 A>C + chr2:12 C>A\n",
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
