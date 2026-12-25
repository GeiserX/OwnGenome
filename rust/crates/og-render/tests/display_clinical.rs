//! The reports show what the secondary-findings card and the carrier list
//! now say (#411: i411-display-sf, clin-33).
//!
//! The collector learned to write each mark into summary.json, but the
//! reports still printed the old rows:
//!
//! - a ClinVar hit keeps the condition ClinVar names for it, and
//!   `condition_not_acmg` when that is another disease than the one ACMG
//!   lists the gene for (a RET Hirschsprung hit in the MEN2 slot);
//! - a HIGH-impact record in TGFBR1, TGFBR2 or RBM20 carries a
//!   `mechanism_note`, and one with no GQ, DP or AD `call_unverified`;
//! - TTN and LMNA findings carry the `rule_condition` of their footnote;
//! - a recessive gene's findings carry the `pair` word, its `phase` and a
//!   `pair_note`;
//! - a run whose step 23 left no clinical VCF has its card in
//!   `sections.acmg_sf` only, built from step 6, with
//!   `high_impact_checked: false` and a `high_impact_note`;
//! - a carrier row keeps `low_confidence`, `pair` and `phase`;
//! - a two-hit line said "both copies may be hit" even when read-backed
//!   phase or a homozygous call proves it.
//!
//! A summary without the new keys keeps its old lines (the control of each
//! test), so the report-render parity goldens of such runs do not move.

use og_render::model::Summary;
use og_render::{html, text};

/// The head of a summary, then `sections`, then the tail.
fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-26 12:00 UTC",
 "run": {{"started_utc": "2026-11-26 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{ {sections} }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

/// A section of state `state` from `step`, with `data`.
fn section(key: &str, title: &str, step: &str, state: &str, data: &str) -> String {
    format!(
        r#""{key}": {{"title": "{title}", "state": "{state}", "step": "{step}", "source": "{key}/S1.tsv",
           "file_date": "2026-11-26 11:00:00", "note": null, "data": {data}}}"#
    )
}

/// Both reports, text and HTML.
fn reports(s: &Summary) -> (String, String) {
    (
        text::report(s).expect("the text report"),
        html::report(s).expect("the HTML report"),
    )
}

/// The clinical section of a run whose SF card holds `clinvar` and `high`
/// (JSON arrays of rows).
fn clinical(clinvar: &str, high: &str) -> Summary {
    clinical_with_sv(clinvar, high, "[]")
}

/// [`clinical`] with the structural rows `sv` too.
fn clinical_with_sv(clinvar: &str, high: &str, sv: &str) -> Summary {
    summary(&section(
        "clinical",
        "Clinical Variant Filter",
        "23",
        "ok",
        &format!(
            r#"{{"variants": 3, "genes": 3, "by_impact": {{"HIGH": 1, "MODERATE": 2}},
                "acmg_sf": {{"version": "ACMG SF v3.3", "genes_on_list": 84, "rules": "assets/acmg_sf.tsv",
                  "clinvar_hits": {clinvar}, "clinvar_checked": true,
                  "high_impact": {high}, "high_impact_checked": true,
                  "high_impact_rare": 0, "high_impact_weak": 0, "high_impact_frequency_unknown": 0,
                  "structural": {sv}, "structural_checked": false, "structural_note": null,
                  "not_reported": [], "two_hit_note": null}}}}"#
        ),
    ))
}

/// A ClinVar row of the SF card, with `extra` fields after the base ones.
fn hit(gene: &str, variant: &str, extra: &str) -> String {
    format!(
        r#"{{"gene": "{gene}", "variant": "{variant}", "genotype": "het", "significance": "Pathogenic",
            "stars": 2, "low_confidence": false, "rule": "All P and LP", "rule_note": null,
            "severity": null{extra}}}"#
    )
}

// --- the ClinVar condition and its mark ----------------------------------------------

#[test]
fn an_sf_hit_shows_the_clinvar_condition_and_the_mismatch_mark() {
    let s = clinical(
        &format!(
            "[{}]",
            hit(
                "RET",
                "chr10:43114500 C>T",
                r#", "clinvar_condition": "Hirschsprung disease", "clinvar_condition_ids": ["MedGen:C0019569"],
                   "acmg_phenotype": "familial medullary thyroid cancer, multiple endocrine neoplasia type 2",
                   "condition_not_acmg": true"#
            )
        ),
        "[]",
    );
    let (t, h) = reports(&s);
    let mark = "ClinVar Pathogenic; ClinVar condition: Hirschsprung disease, not the disease ACMG \
                lists RET for (familial medullary thyroid cancer, multiple endocrine neoplasia type \
                2): check which disease the variant was reported for";
    assert!(t.contains(mark), "{t}");
    assert!(h.contains(mark), "{h}");
}

/// Each row names the disease ACMG lists its gene for, in both reports: a
/// hit with a matching condition, one with no condition and a HIGH-impact
/// record. A hit under another disease keeps the mark, which names it, and
/// gets no second sentence.
#[test]
fn every_sf_row_names_the_listed_disease_in_both_reports() {
    let s = clinical(
        &format!(
            "[{}, {}, {}]",
            hit(
                "BRCA1",
                "chr17:43045712 G>A",
                r#", "clinvar_condition": "Hereditary breast ovarian cancer syndrome", "clinvar_condition_ids": [],
                   "acmg_phenotype": "listed as stored", "condition_not_acmg": false"#
            ),
            hit("LDLR", "chr19:11100236 G>A", ""),
            hit(
                "RET",
                "chr10:43114500 C>T",
                r#", "clinvar_condition": "Hirschsprung disease", "clinvar_condition_ids": [],
                   "condition_not_acmg": true"#
            )
        ),
        r#"[{"gene": "KCNH2", "variant": "chr7:150950000 G>A", "genotype": "het", "consequence": "stop_gained"}]"#,
    );
    let (t, h) = reports(&s);
    for want in [
        "ClinVar condition: Hereditary breast ovarian cancer syndrome; ACMG lists BRCA1 for listed as stored",
        "ClinVar Pathogenic; ACMG lists LDLR for familial hypercholesterolemia",
        "VEP prediction for review: stop_gained; ACMG lists KCNH2 for long QT syndrome type 2",
        "Hirschsprung disease, not the disease ACMG lists RET for (",
    ] {
        assert!(t.contains(want), "{want}: {t}");
        assert!(h.contains(want), "{want}: {h}");
    }
    assert!(!t.contains("; ACMG lists RET for"), "{t}");
    assert!(!h.contains("; ACMG lists RET for"), "{h}");
}

/// KCNH2 and KCNQ1 are listed for long and for short QT, opposite diseases.
/// A saved row without `acmg_phenotype` is named by its own conditions: by
/// name or by id. One with no condition gets the listed disease, never the
/// disease of another row.
#[test]
fn a_saved_short_qt_row_is_not_named_long_qt() {
    for (gene, long, short_id) in [
        ("KCNH2", "long QT syndrome type 2", "OMIM:609620"),
        ("KCNQ1", "long QT syndrome type 1", "OMIM:609621"),
    ] {
        let row = |pos: u32, extra: &str| hit(gene, &format!("chr7:{pos} G>A"), extra);
        let s = clinical(
            &format!(
                "[{}, {}, {}, {}, {}]",
                row(101, r#", "acmg_phenotype": "short QT syndrome""#),
                row(
                    102,
                    r#", "clinvar_condition": "Short QT syndrome 1", "clinvar_condition_ids": []"#
                ),
                row(
                    103,
                    &format!(
                        r#", "clinvar_condition": null, "clinvar_condition_ids": ["{short_id}"]"#
                    )
                ),
                row(
                    104,
                    r#", "clinvar_condition": "Short QT syndrome / Long QT syndrome", "clinvar_condition_ids": []"#
                ),
                row(105, ""),
            ),
            &format!(
                r#"[{{"gene": "{gene}", "variant": "chr7:106 G>A", "genotype": "het", "consequence": "stop_gained"}}]"#
            ),
        );
        let (t, h) = reports(&s);
        for (pos, want) in [
            (101, "short QT syndrome".to_owned()),
            (102, "short QT syndrome".to_owned()),
            (103, "short QT syndrome".to_owned()),
            (104, format!("{long} or short QT syndrome")),
            (105, long.to_owned()),
            (106, long.to_owned()),
        ] {
            let line = t
                .lines()
                .find(|l| l.contains(&format!("chr7:{pos} G>A")))
                .unwrap_or_else(|| panic!("no row {pos}: {t}"));
            assert!(
                line.ends_with(&format!("ACMG lists {gene} for {want}")),
                "{pos}: {line}"
            );
        }
        assert!(
            h.contains(&format!("ACMG lists {gene} for short QT syndrome")),
            "{h}"
        );
    }
}

/// A structural row of KCNH2 or KCNQ1 has no disease of its own either: it
/// gets the listed one, not the short QT of the gene's first ClinVar hit.
#[test]
fn a_structural_row_never_takes_a_short_qt_hits_disease() {
    for (gene, long) in [
        ("KCNH2", "long QT syndrome type 2"),
        ("KCNQ1", "long QT syndrome type 1"),
    ] {
        let s = clinical_with_sv(
            &format!(
                "[{}]",
                hit(
                    gene,
                    "chr7:101 G>A",
                    r#", "acmg_phenotype": "short QT syndrome""#
                )
            ),
            "[]",
            &format!(
                r#"[{{"gene": "{gene}", "variant": "DEL chr7:200-900", "acmg_class": "5",
                    "support": 2, "caller": null, "via": null, "rule_note": null, "severity": null}}]"#
            ),
        );
        let (t, h) = reports(&s);
        let line = t
            .lines()
            .find(|l| l.contains("DEL chr7:200-900"))
            .unwrap_or_else(|| panic!("no structural row: {t}"));
        assert!(
            line.ends_with(&format!("ACMG lists {gene} for {long}")),
            "{line}"
        );
        assert!(h.contains(&format!("ACMG lists {gene} for {long}")), "{h}");
    }
}

#[test]
fn a_matching_condition_is_shown_without_the_mark() {
    let s = clinical(
        &format!(
            "[{}]",
            hit(
                "BRCA1",
                "chr17:43045712 G>A",
                r#", "clinvar_condition": "Hereditary breast ovarian cancer syndrome", "clinvar_condition_ids": [],
                   "acmg_phenotype": "hereditary breast and ovarian cancer", "condition_not_acmg": false"#
            )
        ),
        "[]",
    );
    let (t, _) = reports(&s);
    assert!(
        t.contains(
            "ClinVar Pathogenic; ClinVar condition: Hereditary breast ovarian cancer syndrome"
        ),
        "{t}"
    );
    assert!(!t.contains("not the disease ACMG lists"), "{t}");
}

/// The control: a row from before the condition keys prints as it did.
#[test]
fn an_sf_hit_without_the_new_keys_names_the_listed_disease_only() {
    let s = clinical(
        &format!("[{}]", hit("BRCA1", "chr17:43045712 G>A", "")),
        "[]",
    );
    let (t, _) = reports(&s);
    assert!(
        t.contains("    BRCA1    chr17:43045712 G>A  het  ClinVar Pathogenic; ACMG lists BRCA1 for hereditary breast and ovarian cancer\n"),
        "{t}"
    );
    assert!(
        t.contains(
            "  Secondary-findings genes (ACMG SF v3.3, 84 genes): 1 ClinVar P/LP, 0 rare HIGH-impact predictions for review\n"
        ),
        "{t}"
    );
}

// --- the loss-of-function mark, the TTN/LMNA limit, a call with nothing to judge ------

#[test]
fn a_high_impact_row_shows_its_mechanism_note_and_an_unverified_call() {
    let high = r#"[{"gene": "TGFBR1", "variant": "chr9:99105000 C>T", "genotype": "het",
        "consequence": "stop_gained", "transcript": "MANE", "frequency": "rare", "weak_call": false,
        "call_unverified": true, "gq": null, "dp": null, "ad": null,
        "rule": "All P and LP", "rule_note": null, "severity": null,
        "mechanism_note": "TGFBR1 counts a predicted loss-of-function call with a mark: its disease is mostly caused by missense variants, so a truncating one is a less certain cause; check it with a clinician"}]"#;
    let s = summary(&section(
        "clinical",
        "Clinical Variant Filter",
        "23",
        "ok",
        &format!(
            r#"{{"variants": 1, "acmg_sf": {{"version": "ACMG SF v3.3", "genes_on_list": 84,
                "clinvar_hits": [], "high_impact": {high}, "high_impact_checked": true,
                "high_impact_rare": 0, "high_impact_weak": 0, "high_impact_frequency_unknown": 0,
                "high_impact_unverified": 1, "structural": [], "structural_checked": false,
                "not_reported": [], "two_hit_note": null}}}}"#
        ),
    ));
    let (t, h) = reports(&s);
    for page in [&t, &h] {
        assert!(
            page.contains("stop_gained; ACMG lists TGFBR1 for "),
            "{page}"
        );
        assert!(
            page.contains(
                "; no GQ, DP or AD to judge the call, not counted as rare; TGFBR1 counts \
                 a predicted loss-of-function call with a mark"
            ),
            "{page}"
        );
    }
    assert!(
        t.contains("1 with no GQ, DP or AD to judge the call)"),
        "{t}"
    );
}

/// ClinVar VCV000052919 (BRCA2 p.Glu3309Ter) is a stop-gain an expert panel
/// classed as a VUS; the screen holds only P/LP records, so the card says
/// a HIGH-impact row was not checked against ClinVar's other classes.
#[test]
fn a_high_impact_row_says_clinvar_other_classes_were_not_checked() {
    let high = r#"[{"gene": "BRCA2", "variant": "chr13:32398438 G>T", "genotype": "het",
        "consequence": "stop_gained", "transcript": "MANE", "frequency": "rare", "weak_call": false,
        "gq": 99, "dp": 30, "ad": "15,15", "rule": "All P and LP", "rule_note": null,
        "severity": null}]"#;
    let s = summary(&section(
        "clinical",
        "Clinical Variant Filter",
        "23",
        "ok",
        &format!(
            r#"{{"variants": 1, "acmg_sf": {{"version": "ACMG SF v3.3", "genes_on_list": 84,
                "clinvar_hits": [], "high_impact": {high}, "high_impact_checked": true,
                "high_impact_rare": 1, "high_impact_weak": 0, "high_impact_frequency_unknown": 0,
                "structural": [], "structural_checked": false,
                "not_reported": [], "two_hit_note": null}}}}"#
        ),
    ));
    let (t, h) = reports(&s);
    for page in [&t, &h] {
        assert!(
            page.contains("VEP prediction for review: stop_gained"),
            "{page}"
        );
        assert!(
            page.contains("is not shown. Look the allele up in ClinVar before acting on it."),
            "{page}"
        );
    }
}

#[test]
fn a_ttn_finding_shows_its_rule_condition() {
    let s = clinical(
        &format!(
            "[{}]",
            hit(
                "TTN",
                "chr2:178562000 G>A",
                r#", "rule_condition": "TTN counts only a truncating variant in its exons with high PSI; the clinical VCF holds no record of this hit, so check that it truncates""#
            )
        ),
        "[]",
    );
    let (t, h) = reports(&s);
    let shown = "ClinVar Pathogenic; ACMG lists TTN for dilated cardiomyopathy; TTN counts only a truncating variant in its exons with high PSI";
    assert!(t.contains(shown), "{t}");
    assert!(h.contains(shown), "{h}");
}

// --- the pair word of a recessive gene ---------------------------------------------------

#[test]
fn a_recessive_pair_shows_its_word_phase_and_note() {
    let pair = r#", "pair": "possibly biallelic", "phase": "phase unknown: no read-backed phase links the variants, so they may sit on the same copy (cis)",
        "pair_note": "the pair needs a HIGH-impact call of unknown frequency or with no GQ, DP or AD to judge it: check that call (its frequency in gnomAD, its reads) before you count both copies""#;
    let s = clinical(
        &format!(
            "[{}, {}]",
            hit("MUTYH", "chr1:45331556 C>T", pair),
            hit("MUTYH", "chr1:45332000 G>A", pair)
        ),
        "[]",
    );
    let (t, h) = reports(&s);
    let shown = og_summary::collect::phase::UNCLEAR;
    assert_eq!(t.matches(shown).count(), 2, "{t}");
    assert_eq!(h.matches(shown).count(), 2, "{h}");
}

// --- the card built from step 6 alone ------------------------------------------------------

/// A run whose step 23 did not run: the clinical section is not run and
/// the card lives in `sections.acmg_sf` alone.
fn step6_only(clinical_state: &str) -> Summary {
    step6_with_scope(clinical_state, "")
}

fn step6_with_scope(clinical_state: &str, mark: &str) -> Summary {
    let mut secs = vec![section(
        "acmg_sf",
        "Secondary-Findings Genes",
        "06",
        "ok",
        &format!(
            r#"{{"version": "ACMG SF v3.3", "genes_on_list": 84, "rules": "assets/acmg_sf.tsv",
                "clinvar_hits": [{}], "clinvar_checked": true, "high_impact": [],
                "high_impact_checked": false, "high_impact_rare": 0, "high_impact_weak": 0,
                "high_impact_frequency_unknown": 0, "structural": [], "structural_checked": false,
                "structural_note": null, "not_reported": [], "two_hit_note": null,
                "high_impact_note": "Rare HIGH-impact variants were not screened: step 23 (clinical filter) did not run; it needs VEP's annotation (step 13) and the VEP cache. This card holds the ClinVar P/LP hits and the class 4 and 5 structural variants only, so it can miss a predicted loss-of-function variant that is not in ClinVar, alone or as the second hit of a recessive gene."}}"#,
            hit("BRCA2", "chr13:32340300 C>T", "")
        ),
    )];
    if !mark.is_empty() {
        secs[0] = secs[0].replace(r#""title":"#, &format!(r#""partial": "{mark}", "title":"#));
    }
    if clinical_state != "absent" {
        secs.push(section(
            "clinical",
            "Clinical Variant Filter",
            "23",
            clinical_state,
            "{}",
        ));
    }
    summary(&secs.join(",\n"))
}

#[test]
fn a_step6_only_card_is_shown_with_its_clinvar_only_label() {
    for state in ["missing", "absent", "failed"] {
        let (t, h) = reports(&step6_only(state));
        let label = "ClinVar only, HIGH-impact not checked";
        assert!(
            t.contains(&format!(
                "  Secondary-findings genes (ACMG SF v3.3, 84 genes; {label}): 1 ClinVar P/LP\n"
            )),
            "{state}: {t}"
        );
        assert!(
            t.contains("    BRCA2    chr13:32340300 C>T  het  ClinVar Pathogenic"),
            "{state}: {t}"
        );
        assert!(
            t.contains("Rare HIGH-impact variants were not screened"),
            "{state}: {t}"
        );
        assert!(
            h.contains(&format!("Secondary-Findings Genes (ACMG SF v3.3; {label})")),
            "{state}: {h}"
        );
        assert!(
            h.contains("Rare HIGH-impact variants were not screened"),
            "{state}: {h}"
        );
    }
}

/// A step-6 card whose AnnotSV run gave no class to some SVs: the class 4/5
/// count says it is of the SVs AnnotSV classified and the note says which it
/// left out, in both reports. Control: a fully classified zero has neither.
fn sf_structural(note: &str) -> Summary {
    summary(&section(
        "acmg_sf",
        "Secondary-Findings Genes",
        "06",
        "ok",
        &format!(
            r#"{{"version": "ACMG SF v3.3", "genes_on_list": 84, "rules": "assets/acmg_sf.tsv",
                "clinvar_hits": [{}], "clinvar_checked": true, "high_impact": [],
                "high_impact_checked": false, "high_impact_rare": 0, "high_impact_weak": 0,
                "high_impact_frequency_unknown": 0, "structural": [], "structural_checked": true,
                "structural_note": {note}, "not_reported": [], "two_hit_note": null,
                "high_impact_note": null}}"#,
            hit("BRCA2", "chr13:32340300 C>T", "")
        ),
    ))
}

#[test]
fn a_mixed_annotsv_zero_says_its_sv_count_leaves_svs_out_in_both_reports() {
    let note = "AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 unannotated): \
                not in the class 4/5 SV count";
    let (t, h) = reports(&sf_structural(&format!("\"{note}\"")));
    assert!(
        t.contains(", 0 class 4/5 SV(s) among the SVs AnnotSV gave a class (screened only in "),
        "{t}"
    );
    assert!(t.contains(&format!("    {note}\n")), "{t}");
    assert!(h.contains(note), "{h}");
    // control
    let (t, h) = reports(&sf_structural("null"));
    assert!(t.contains(", 0 class 4/5 SV(s) (screened only in "), "{t}");
    assert!(!t.contains("gave no class") && !h.contains("gave no class"));
}

/// The control: a clinical section that holds the card shows that one, and
/// says nothing of a ClinVar-only card.
#[test]
fn the_clinical_card_wins_over_the_step6_card() {
    let (t, h) = reports(&clinical(
        &format!("[{}]", hit("BRCA1", "chr17:43045712 G>A", "")),
        "[]",
    ));
    assert!(!t.contains("ClinVar only"), "{t}");
    assert!(!h.contains("ClinVar only"), "{h}");
}

// --- the carrier list ---------------------------------------------------------------------

fn carrier(rows: &str, hom: &str) -> Summary {
    summary(&section(
        "carrier",
        "Carrier List",
        "24",
        "ok",
        &format!(
            r#"{{"genes_on_list": 3292, "list": "assets/carrier_genes.tsv", "carriers": {rows},
                "hom_or_hemizygous": {hom}, "set_aside": []}}"#
        ),
    ))
}

fn carrier_row(gene: &str, genotype: &str, extra: &str) -> String {
    format!(
        r#"{{"gene": "{gene}", "variant": "chr1:1000 C>T", "genotype": "{genotype}", "zygosity": "{genotype}",
            "significance": "Pathogenic", "stars": 2, "gq": 20, "dp": 8, "inheritance": "AR",
            "condition": "Invented condition"{extra}}}"#
    )
}

#[test]
fn a_carrier_row_shows_its_low_confidence_mark_and_its_pair() {
    let s = carrier(
        &format!(
            "[{}, {}]",
            carrier_row("GENEA", "het", r#", "low_confidence": true"#),
            carrier_row(
                "GENEB",
                "het",
                r#", "low_confidence": false, "pair": "two hits", "phase": "in trans: read-backed phase puts them on different copies (phase set 77)""#
            )
        ),
        &format!(
            "[{}]",
            carrier_row("GENEC", "hom", r#", "low_confidence": true"#)
        ),
    );
    let (t, h) = reports(&s);
    for page in [&t, &h] {
        assert!(
            page.contains(
                "GENEA (Invented condition; AR): chr1:1000 C&gt;T het, ClinVar Pathogenic; low-confidence call: check the reads"
            ) || page.contains(
                "GENEA (Invented condition; AR): chr1:1000 C>T het, ClinVar Pathogenic; low-confidence call: check the reads"
            ),
            "{page}"
        );
        assert_eq!(
            page.matches(og_summary::collect::phase::UNCLEAR).count(),
            2,
            "{page}"
        );
        assert!(!page.contains("two changed copies"));
    }
}

/// The control: a carrier row with neither mark prints as it did.
#[test]
fn a_carrier_row_without_marks_prints_as_before() {
    let s = carrier(
        &format!(
            "[{}]",
            carrier_row("GENEA", "het", r#", "low_confidence": false"#)
        ),
        "[]",
    );
    let (t, _) = reports(&s);
    assert!(
        t.contains("  GENEA (Invented condition; AR): chr1:1000 C>T het, ClinVar Pathogenic\n"),
        "{t}"
    );
}

/// A heterozygous call in an X-linked dominant gene is listed apart, not
/// counted as a carrier finding, with the list's XLD mark and its note.
#[test]
fn an_x_linked_dominant_row_is_not_counted_as_a_carrier() {
    let x = |gene: &str, inheritance: &str, extra: &str| {
        carrier_row(gene, "het", &format!(r#", "low_confidence": false{extra}"#)).replace(
            r#""inheritance": "AR""#,
            &format!(r#""inheritance": "{inheritance}""#),
        )
    };
    let s = summary(&section(
        "carrier",
        "Carrier List",
        "24",
        "ok",
        &format!(
            r#"{{"genes_on_list": 3292, "list": "assets/carrier_genes.tsv", "carriers": [{}],
                "x_dominant_het": [{}, {}], "hom_or_hemizygous": [], "set_aside": []}}"#,
            x("GENEC", "XL", ""),
            x("GENEA", "XLD", ""),
            x("GENEB", "XL", r#", "dominant": "XLD""#)
        ),
    ));
    let (t, h) = reports(&s);
    for page in [&t, &h] {
        assert!(
            page.contains(
                "Carrier list (3292 genes): 1 finding(s), 2 in an X-linked dominant gene"
            ),
            "{page}"
        );
        assert!(
            page.contains("GENEA (Invented condition; XLD): chr1:1000 C"),
            "{page}"
        );
        assert!(
            page.contains("GENEB (Invented condition; XL, XLD): chr1:1000 C"),
            "{page}"
        );
        assert!(
            page.contains("GENEC (Invented condition; XL): chr1:1000 C"),
            "{page}"
        );
        assert!(
            page.contains(
                "one changed copy of an X-linked dominant gene can cause the condition in a female"
            ),
            "{page}"
        );
    }
}

/// A summary written before the `x_dominant_het` group holds the
/// heterozygous X-linked dominant calls in `carriers`. The reports take them
/// out of the carrier count and give them the XLD wording, as for a new
/// summary.
#[test]
fn a_saved_summary_with_x_linked_dominant_rows_in_carriers_is_read_as_a_new_one() {
    let x = |gene: &str, inheritance: &str, genotype: &str, extra: &str| {
        carrier_row(
            gene,
            genotype,
            &format!(r#", "low_confidence": false{extra}"#),
        )
        .replace(
            r#""inheritance": "AR""#,
            &format!(r#""inheritance": "{inheritance}""#),
        )
    };
    let s = summary(&section(
        "carrier",
        "Carrier List",
        "24",
        "ok",
        &format!(
            r#"{{"genes_on_list": 3292, "list": "assets/carrier_genes.tsv",
                "carriers": [{}, {}, {}], "hom_or_hemizygous": [], "set_aside": []}}"#,
            x("GENEA", "XLD", "het", ""),
            x("GENEB", "XL", "het", r#", "dominant": "XLD""#),
            x("GENEC", "XL", "het", "")
        ),
    ));
    let (t, h) = reports(&s);
    for page in [&t, &h] {
        assert!(
            page.contains(
                "Carrier list (3292 genes): 1 finding(s), 2 in an X-linked dominant gene"
            ),
            "{page}"
        );
        assert!(
            page.contains("GENEB (Invented condition; XL, XLD): chr1:1000 C"),
            "{page}"
        );
        assert!(
            page.contains(
                "one changed copy of an X-linked dominant gene can cause the condition in a female"
            ),
            "{page}"
        );
    }
    // Control: with no XLD row the old summary reads as before.
    let s = summary(&section(
        "carrier",
        "Carrier List",
        "24",
        "ok",
        &format!(
            r#"{{"genes_on_list": 3292, "list": "assets/carrier_genes.tsv",
                "carriers": [{}], "hom_or_hemizygous": [], "set_aside": []}}"#,
            x("GENEC", "XL", "het", "")
        ),
    ));
    let (t, _) = reports(&s);
    assert!(
        t.contains("Carrier list (3292 genes): 1 finding(s)\n"),
        "{t}"
    );
    assert!(!t.contains("X-linked dominant (XLD)"), "{t}");
}

/// Beside rows with no unchanged copy the list has headings, so the X-linked
/// dominant rows get their own and do not read as part of the group above.
#[test]
fn x_linked_dominant_rows_have_a_heading_beside_no_unchanged_copy_rows() {
    let marks = r#", "low_confidence": false"#;
    let s = summary(&section(
        "carrier",
        "Carrier List",
        "24",
        "ok",
        &format!(
            r#"{{"genes_on_list": 3292, "list": "assets/carrier_genes.tsv", "carriers": [],
                "x_dominant_het": [{}], "hom_or_hemizygous": [{}], "set_aside": []}}"#,
            carrier_row("GENEA", "het", marks)
                .replace(r#""inheritance": "AR""#, r#""inheritance": "XLD""#),
            carrier_row("GENED", "hom", marks)
        ),
    ));
    let (t, _) = reports(&s);
    assert!(
        t.contains("0 carrier finding(s), 1 in an X-linked dominant gene"),
        "{t}"
    );
    let at = |needle: &str| t.find(needle).unwrap_or_else(|| panic!("{needle}: {t}"));
    let heading = at("In an X-linked dominant gene:");
    assert!(at("GENED (") < heading && heading < at("GENEA ("), "{t}");
}

// --- the two-hit line ----------------------------------------------------------------------

#[test]
fn a_legacy_deletion_pair_is_provisional_in_both_reports() {
    let two = |verdict: &str| {
        format!(
            r#", "two_hits": {{"genes": [{{"gene": "GENED", "verdict": "{verdict}", "why": "a reason",
                "deletion": "a deletion", "variant": "chr1:1000 C>T", "genotype": "het", "allele": null,
                "condition": "Invented condition", "inheritance": "AR"}}],
                "deletions_read": ["read depth"], "deletions_not_read": []}}"#
        )
    };
    let with = |verdict: &str| {
        summary(&section(
            "carrier",
            "Carrier List",
            "24",
            "ok",
            &format!(
                r#"{{"genes_on_list": 3292, "carriers": [], "hom_or_hemizygous": [], "set_aside": []{}}}"#,
                two(verdict)
            ),
        ))
    };
    for verdict in ["biallelic", "possibly biallelic"] {
        let (text, html) = reports(&with(verdict));
        println!(
            "ROUND4LEGACY	legacy_cached_{verdict}	text_definitive={}	html_definitive={}",
            text.contains("both copies are hit"),
            html.contains("both copies are hit")
        );
        for report in [text, html] {
            assert!(
                report.contains(og_summary::collect::phase::UNCLEAR),
                "{report}"
            );
            assert!(!report.contains("both copies are hit"));
            assert!(!report.contains("a deletion and chr1"));
        }
    }
}

// --- results other chapters hold that are also ones to take to a doctor ---

/// The Clinical chapter of each report: the text between its banner and the
/// next one, and the HTML between its section tag and the next chapter's.
fn clinical_chapter(s: &Summary) -> (String, String) {
    let (txt, page) = reports(s);
    let t = txt
        .split("CLINICAL: Is there anything to take to a doctor?")
        .nth(1)
        .map(|r| r.split("\n####").nth(1).unwrap_or(""))
        .unwrap_or("")
        .to_owned();
    let h = page
        .split("<section class=\"chapter\" id=\"ch-clinical\">")
        .nth(1)
        .map(|r| r.split("<section class=\"chapter\"").next().unwrap_or(""))
        .unwrap_or("")
        .to_owned();
    (t, h)
}

/// Step 11's block with `relationship` (JSON) and `upd_flag` (JSON).
fn roh(relationship: &str, upd_flag: &str) -> String {
    section(
        "roh",
        "Runs of Homozygosity",
        "11",
        "ok",
        &format!(
            r#"{{"segments": 8, "total_mb": 34.0, "largest_mb": 26.0,
                "autosomal_over_5mb": [{{"region": "chr15:20000000-46000000", "mb": 26.0}}],
                "masked_mb": 0.0, "sex_chromosome_segments": 0,
                "long_mb": 26.0, "f_roh": 0.07, "relationship": {relationship},
                "upd_flag": {upd_flag}}}"#
        ),
    )
}

const UPD15: &str = r#"{"chrom": "chr15", "mb": 26.0, "share": 1.0,
    "imprinted": [{"region": "15q11-q13", "maternal_upd": "-", "paternal_upd": "-", "pmid": "37532735"}]}"#;

#[test]
fn a_possible_isodisomy_is_pointed_to_from_the_clinical_chapter() {
    let (t, h) = clinical_chapter(&summary(&roh("null", UPD15)));
    let line = "chr15: possible uniparental isodisomy (both copies may come from one parent); \
                this chromosome has a listed imprinted region";
    assert!(
        t.contains(&format!(
            "## Results from other chapters to discuss with a doctor\n---\n  {line}. \
             See Runs of homozygosity, in the Ancestry chapter.\n"
        )),
        "{t}"
    );
    assert!(
        h.contains(&format!(
            "<p class=\"note\">{line}. See <a href=\"#roh\">Runs of homozygosity</a>, in the Ancestry chapter.</p>"
        )),
        "{h}"
    );
    // The ROH card, still in the Ancestry chapter, is marked.
    let (_, page) = reports(&summary(&roh("null", UPD15)));
    let card = page.split("id=\"roh\"").nth(1).unwrap_or("");
    assert!(card.contains(
        "<span class=\"label\">To discuss with a doctor</span><span class=\"value\"><span class=\"badge badge-red\">possible uniparental isodisomy (chr15)</span>"
    ));
}

/// A pointer to a result of an earlier run says so in the Clinical chapter,
/// each one from the state of its own step.
#[test]
fn a_pointer_to_a_stale_result_carries_its_notice() {
    let stale = |json: String| {
        json.replace("\"state\": \"ok\"", "\"state\": \"stale\"")
            .replace("\"note\": null", "\"note\": \"from an earlier run\"")
    };
    let sex = |karyotype: &str| {
        section(
            "sex_check",
            "Sex Check",
            "16",
            "ok",
            &format!(
                r#"{{"inferred_sex": "male", "karyotype": "{karyotype}", "cn_chrX": 2, "cn_chrY": 1}}"#
            ),
        )
    };
    let qc = section(
        "sample_qc",
        "Sample QC",
        "33",
        "ok",
        r#"{"karyotype": "47,XXY", "x_depth_ratio": 1.0, "y_depth_ratio": 0.5}"#,
    );
    let mark = "chapter. [STALE: from an earlier run]";
    let count = |json: &str| {
        let (t, h) = clinical_chapter(&summary(json));
        (t.matches(mark).count(), h.matches(mark).count())
    };
    let upd = roh("null", UPD15);
    assert_eq!(count(&stale(upd.clone())), (1, 1));
    assert_eq!(count(&upd), (0, 0));
    // One of the two karyotype steps is stale: its line alone says so.
    assert_eq!(count(&format!("{},{qc}", stale(sex("47,XXY")))), (1, 1));
    assert_eq!(
        count(&format!("{},{}", sex("47,XXY"), stale(qc.clone()))),
        (1, 1)
    );
    assert_eq!(count(&format!("{},{qc}", sex("47,XXY"))), (0, 0));
}

/// Step 35's card about the person's own health stands in the Structural
/// variants section: a stale result says so there, and the section names the
/// step instead of "Not run".
#[test]
fn a_recurrent_region_brings_its_steps_state_to_structural_variants() {
    let parascopy = |state: &str, note: &str, locus: &str| {
        section(
            "parascopy",
            "SMN1/SMN2 Copy Number (Parascopy)",
            "35",
            state,
            &format!(
                r#"{{"cn_intervals": {{"by_status": {{"called": 1}}, "changes": [
                    {{"locus": "{locus}", "name": "a region", "chrom": "chr22", "start": 18924717,
                      "end": 21111383, "copies": 1, "expected": 2, "change": "deletion"}}]}}}}"#
            ),
        )
        .replace("\"note\": null", &format!("\"note\": {note}"))
    };
    let title = "Recurrent copy-number regions (step 35, from depth)";
    let sv = |json: &str| {
        let (t, h) = clinical_chapter(&summary(json));
        let t = t
            .split(&format!("## {title}"))
            .nth(1)
            .unwrap_or("")
            .to_owned();
        let h = h.split("id=\"structural-variants\"").nth(1).unwrap_or("");
        let h = h.split("<section").next().unwrap_or("").to_owned();
        (t, h)
    };
    let stale = parascopy("stale", "\"from an earlier run\"", "22q11.2_LCR_A-LCR_D");
    let (t, h) = sv(&stale);
    assert!(
        t.starts_with("\n---\n  [STALE: from an earlier run]\n  Deletion: a region"),
        "{t}"
    );
    assert!(h.contains(title) && h.contains(">Stale<"), "{h}");
    let (t, h) = sv(&parascopy("ok", "null", "22q11.2_LCR_A-LCR_D"));
    assert!(t.starts_with("\n---\n  Deletion: a region"), "{t}");
    assert!(
        h.contains(", 35 &middot;") && h.contains(">Part not run<"),
        "{h}"
    );
    // Control: a carrier allele has no card here, and step 35 no part in it.
    let (t, h) = sv(&parascopy("ok", "null", "CFTR_dele2_3"));
    assert!(t.is_empty(), "{t}");
    assert!(
        h.contains(">Not run<") && !h.contains(", 35 &middot;"),
        "{h}"
    );
}

/// On a genotyping array the line on the parents carries the array mark, as
/// the band in the Ancestry chapter does.
#[test]
fn the_line_on_related_parents_carries_the_array_mark() {
    let mark = "partial: genotyping array, only its preselected sites were typed";
    let plain = roh("\"first cousins (F 1/16)\"", "null");
    let array = plain.replacen(
        "\"data\":",
        &format!("\"partial\": \"{mark}\", \"data\":"),
        1,
    );
    assert_ne!(plain, array);
    let line = "a higher chance of a recessive condition";
    let (t, h) = clinical_chapter(&summary(&array));
    for out in [&t, &h] {
        assert!(out.contains(&format!("{line} ({mark}). See ")), "{out}");
    }
    // Control: a whole-genome run has no mark there.
    let (t, h) = clinical_chapter(&summary(&plain));
    for out in [&t, &h] {
        assert!(out.contains(&format!("{line}. See ")), "{out}");
    }
}

#[test]
fn parents_related_as_first_cousins_or_closer_are_pointed_to() {
    for band in [
        "first cousins (F 1/16)",
        "half siblings, uncle and niece, double first cousins (F 1/8)",
        "parent and child, full siblings (F 1/4)",
    ] {
        let (t, h) = clinical_chapter(&summary(&roh(&format!("\"{band}\""), "null")));
        let line = format!(
            "Runs of homozygosity at the level expected for parents related as {band}: \
             a higher chance of a recessive condition. See Runs of homozygosity, in the Ancestry chapter."
        );
        assert!(t.contains(&line), "{band}: {t}");
        assert!(
            h.contains("<a href=\"#roh\">Runs of homozygosity</a>"),
            "{band}: {h}"
        );
    }
    // Control: more distant bands and no band point nowhere, and leave the
    // block out.
    for relationship in [
        "\"first cousins once removed (F 1/32)\"",
        "\"second cousins (F 1/64)\"",
        "\"no sign of related parents\"",
        "null",
    ] {
        let s = summary(&roh(relationship, "null"));
        let (txt, page) = reports(&s);
        assert!(
            !txt.contains("Results from other chapters") && !page.contains("clinical-flags"),
            "{relationship}"
        );
        assert!(!page.contains("To discuss with a doctor"), "{relationship}");
    }
}

#[test]
fn a_named_sex_chromosome_karyotype_is_pointed_to_with_its_caveat() {
    let s = summary(&section(
        "sex_check",
        "Sex Check",
        "16",
        "ok",
        r#"{"inferred_sex": "male", "karyotype": "47,XXY", "cn_chrX": 2, "cn_chrY": 1}"#,
    ));
    let (t, h) = clinical_chapter(&s);
    let line = "Sex chromosomes: read depth consistent with 47,XXY, not a confirmed karyotype (indexcov copy number chrX 2, chrY 1)";
    assert!(
        t.contains(&format!(
            "  {line}. See Quality control, in the Quality chapter.\n  {}",
            og_render::notes::KARYOTYPE_NOTE
        )),
        "{t}"
    );
    assert!(
        h.contains(&format!(
            "<p class=\"note\">{line}. See <a href=\"#qc\">Quality control</a>, in the Quality chapter.</p>"
        )),
        "{h}"
    );
    assert!(h.contains("Confirm with a karyotype or a"), "{h}");
    // Control: a run that names no karyotype has no block.
    let plain = summary(&section(
        "sex_check",
        "Sex Check",
        "16",
        "ok",
        r#"{"inferred_sex": "male", "karyotype": null, "cn_chrX": 1, "cn_chrY": 1}"#,
    ));
    let (txt, page) = reports(&plain);
    assert!(!txt.contains("Results from other chapters"));
    assert!(!page.contains("clinical-flags"));
}

/// A class 5 deletion of a table that may be from an earlier run is a row to
/// review on the card, and both reports say why on it. Control: without the
/// doubt the rule counts it.
#[test]
fn a_secondary_sv_of_a_table_in_doubt_is_for_review_in_both_reports() {
    let why = "AnnotSV's table is older than its input, so the class 4-5 table may be from an \
               earlier run";
    let card = |note: &str| {
        let data = format!(
            r#"{{"version": "ACMG SF v3.3", "genes_on_list": 84, "clinvar_hits": [], "high_impact": [],
                "high_impact_checked": true, "structural_checked": true, "structural_note": {note},
                "structural": [{{"gene": "BRCA1", "variant": "DEL chr17:43057100-43060000",
                 "acmg_class": "5", "caller": "manta", "support": 2, "via": null}}]}}"#
        );
        let counted = og_render::sections::acmg_sf::counted(&og_render::sections::clinvar::D::new(
            &pycompat::json::loads(&data).unwrap(),
            "acmg_sf",
        ))
        .unwrap();
        let s = summary(&section(
            "acmg_sf",
            "Secondary-Findings Genes",
            "06",
            "ok",
            &data,
        ));
        (counted, reports(&s))
    };
    let (counted, (t, h)) = card(&format!("\"{why}\""));
    assert_eq!(counted, [false]);
    let row = t.lines().find(|l| l.contains("AnnotSV class 5")).unwrap();
    assert!(
        row.contains("BRCA1") && row.ends_with(&format!("; for review: {why}")),
        "{row}"
    );
    // The page escapes the apostrophe.
    let (_, said) = why.split_once('\'').unwrap();
    let (_, row) = h.split_once("; for review: AnnotSV").expect("the row");
    assert!(row.split("</td>").next().unwrap().ends_with(said), "{row}");
    assert!(
        t.contains(", 1 class 4/5 SV(s) in a table that may be from an earlier run"),
        "{t}"
    );
    let (counted, (t, h)) = card("null");
    assert_eq!(counted, [true]);
    assert!(t.contains("AnnotSV class 5, 2 callers"), "{t}");
    assert!(!t.contains("for review:") && !h.contains("for review:"));
}

#[test]
fn secondary_findings_keep_the_site_screen_scope_without_step23() {
    let mark = "partial: covers 1 of 22 autosomes";
    for state in ["missing", "absent", "failed"] {
        let (text, html) = reports(&step6_with_scope(state, mark));
        assert!(
            html.split_once("<h2>Secondary-Findings Genes")
                .unwrap()
                .1
                .contains(mark),
            "HTML {state}"
        );
        assert!(text.contains(&format!("  [{mark}]")), "text {state}");
    }
}

#[test]
fn review_chrx_limit_is_visible_on_the_site_screen() {
    let mark = "partial: no calls on chrX";
    let (text, html) = reports(&step6_with_scope("absent", mark));
    assert!(text.contains(&format!("  [{mark}]")));
    assert!(
        html.split_once("<h2>Secondary-Findings Genes")
            .unwrap()
            .1
            .contains(mark)
    );
}
