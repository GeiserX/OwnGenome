//! Report rendering tests for the v6d same-codon table: intro, plain
//! calculation wording, contradictory facts, excluded third SNV, in-file note,
//! counts, absence of `[ACMG list]`, missing-table line when step 31 ran, and
//! nothing shown when step 31 did not run.

use og_render::escape::e;
use og_render::model::Summary;
use og_render::notes::SAME_CODON_NOTE;
use og_render::sections::comphet::{SAME_CODON_INTRO, SAME_CODON_MISSING};
use og_render::{html, text};

fn summary_with_state(state: &str, more: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-26 12:00 UTC",
 "run": {{"started_utc": "2026-11-26 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{ "slivar": {{"title": "slivar", "state": "{state}", "step": "31", "source": "slivar/S1.tsv",
   "file_date": "2026-11-26 11:00:00", "note": null, "data": {{"prioritized": 4, "compound_het_pairs": 0{more}}}}} }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

const CODONS: &str = r#", "same_codon": {"codons": 9, "shown": 2, "not_read": 1}, "same_codon_common": 2,
 "same_codon_more": 3, "same_codon_shown": [
 {"gene": "BRCA2", "transcript": "ENST1", "codon_pos": "141",
  "reading": "Applying only these two substitutions to the reference codon gives TGA (stop) from CGT (Arg).",
  "phase_words": "The caller places these changes on opposite copies (PS=100), so this combination disagrees with the calls.",
  "genotypes": "1|0 + 0|1", "reads": "0/6/6/0",
  "variants": "chr13:32316450 C>T + chr13:32316452 T>A",
  "excluded": "chr13:32316451 G>A (0/1)",
  "in_file_note": "indel in codon in VCF"},
 {"gene": "GB", "transcript": "ENST2", "codon_pos": "7",
  "reading": "Applying only these two substitutions to the reference codon gives AGT (Ser) from TCT (Ser).",
  "phase_words": "Both changes are called on both copies.",
  "genotypes": "1/1 + 1/1", "reads": "0/0/0/0 (0 qualifying fragments)",
  "variants": "chr2:11 T>A + chr2:12 C>G"}]"#;

#[test]
fn report_and_live_codon_wording_counts_and_no_clinical_inflation() {
    let s = summary_with_state("ok", CODONS);
    let t = text::report(&s).unwrap();
    for expected in [
        "  Prioritized variants: 4\n",
        "  Codons with two or more changes: 9\n",
        "  Conditional readings shown: 2\n",
        "  Not read (unsupported codon or shared base): 1\n",
        "  Omitted because each change is common alone: 2\n",
        SAME_CODON_INTRO,
        "BRCA2 · ENST1 · codon 141: Applying only these two substitutions to the reference codon gives TGA (stop) from CGT (Arg).",
        "The caller places these changes on opposite copies (PS=100), so this combination disagrees with the calls.",
        "Another change in this codon is not included here: chr13:32316451 G>A (0/1).",
        "Genotypes: 1|0 + 0|1.",
        "Fragments (both/first/second/neither): 0/6/6/0.",
        "Note: indel in codon in VCF.",
        "0/0/0/0 (0 qualifying fragments)",
        "    ... 3 more in the codon table\n",
        SAME_CODON_NOTE,
    ] {
        assert!(t.contains(expected), "missing {expected:?} in text:\n{t}");
    }
    // No ACMG list tag and no definite protein-finding notation.
    assert!(!t.contains("ACMG list"));
    assert!(!t.contains("p.Arg141Ter"));
    assert!(!t.contains("every copy"));

    let escaped_note = e(SAME_CODON_NOTE);
    assert_ne!(
        escaped_note.as_ref(),
        SAME_CODON_NOTE,
        "SAME_CODON_NOTE must require HTML escaping so escaped checks stay meaningful"
    );

    let h = html::report(&s).unwrap();
    for expected in [
        SAME_CODON_INTRO,
        "Gene and codon",
        "Reference calculation",
        "Genotypes and caller phase",
        "Fragments (both/1st/2nd/neither)",
        "BRCA2 · ENST1 · codon 141",
        "Applying only these two substitutions to the reference codon gives TGA (stop) from CGT (Arg).",
        "Another change in this codon is not included here: chr13:32316451 G&gt;A (0/1).",
        "Note: indel in codon in VCF.",
        "0/6/6/0",
        "0/0/0/0 (0 qualifying fragments)",
        "3 more in the codon table.",
        "chr13:32316450-32316452",
        escaped_note.as_ref(),
    ] {
        assert!(h.contains(expected), "missing {expected:?} in HTML");
    }
    assert!(!h.contains("ACMG list"));
    assert!(!h.contains("p.Arg141Ter"));

    // Step 31 ran without a same-codon table: both reports show the exact missing-table message,
    // without SAME_CODON_NOTE and without speculating about the cause.
    let s_missing_table = summary_with_state("ok", "");
    let t_miss = text::report(&s_missing_table).unwrap();
    let h_miss = html::report(&s_missing_table).unwrap();
    assert!(t_miss.contains(SAME_CODON_MISSING));
    assert!(h_miss.contains(SAME_CODON_MISSING));
    assert!(!t_miss.contains(SAME_CODON_NOTE));
    assert!(!h_miss.contains(escaped_note.as_ref()));

    // Step 31 did not run: show nothing about same-codon table.
    let s_not_run = summary_with_state("missing", "");
    let t_nr = text::report(&s_not_run).unwrap();
    let h_nr = html::report(&s_not_run).unwrap();
    assert!(!t_nr.contains(SAME_CODON_MISSING));
    assert!(!h_nr.contains(SAME_CODON_MISSING));
    assert!(!t_nr.contains(SAME_CODON_NOTE));
    assert!(!h_nr.contains(escaped_note.as_ref()));

    // Unavailable table: prints reason and omits SAME_CODON_NOTE.
    let s_unavail = summary_with_state(
        "ok",
        r#", "same_codon": {"unavailable": "no Codons in the CSQ"}"#,
    );
    let t_un = text::report(&s_unavail).unwrap();
    let h_un = html::report(&s_unavail).unwrap();
    assert!(t_un.contains("Codons with two or more changes: not available (no Codons in the CSQ)"));
    assert!(h_un.contains("not available (no Codons in the CSQ)"));
    assert!(!t_un.contains(SAME_CODON_NOTE));
    assert!(!h_un.contains(escaped_note.as_ref()));
}
