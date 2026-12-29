//! The PGx warnings and evidence shown in the text and HTML reports.

use og_render::model::Summary;
use og_render::sections::{hla, pgx};
use og_render::{html, text};
use pycompat::json::loads;

fn summary(sections: &str, top: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-11-22 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": null}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "cyp2d6": {top}, "not_run": [], "not_assessed": []}}"#
    ))
    .expect("summary")
}

#[test]
fn html_shows_a_cpic_warning_even_when_every_call_is_normal() {
    let s = summary(
        r#""cpic": {"state": "ok", "source": "cpic/TEST_cpic_summary.tsv", "data": {
        "undocumented_checked": true, "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 0,
        "genes": [{"gene": "CYP2C19", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "status": "normal"}],
        "warnings": ["Synthetic drug contraindication warning"]}}"#,
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let warning = "WARNING: Synthetic drug contraindication warning";
    assert!(txt.contains(warning));
    assert!(page.contains(warning));
    assert!(!page.contains("<th>Diplotype</th>"));
}

#[test]
fn both_reports_keep_what_a_phenoconversion_is_not_for() {
    // Step 27's warning carries the qualification for the inhibitor
    // itself; the reports show the whole warning, never the converted
    // phenotype alone.
    let warning = "CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score adjusted to 0. Not for paroxetine itself: CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition, so read its guidance with the genotype phenotype.";
    let s = summary(
        &format!(
            r#""cpic": {{"state": "ok", "source": "cpic/TEST_cpic_summary.tsv", "data": {{
        "undocumented_checked": true, "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 0,
        "genes": [{{"gene": "CYP2D6", "diplotype": "*1/*2", "phenotype": "Normal Metabolizer", "status": "normal"}}],
        "warnings": ["{}"]}}}}"#,
            warning
        ),
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    assert!(txt.contains(&format!("WARNING: {warning}")), "{txt}");
    let escaped = warning.replace('\'', "&#x27;");
    assert!(page.contains(&format!("WARNING: {escaped}")), "{page}");
}

#[test]
fn reports_count_and_name_a_cpic_call_with_unread_positions() {
    let s = summary(
        r#""cpic": {"state": "ok", "source": "cpic/TEST_cpic_summary.tsv", "data": {
        "undocumented_checked": true, "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 0, "incomplete": 1,
        "genes": [{"gene": "CYP2C19", "diplotype": "*1/*1",
            "phenotype": "Normal Metabolizer [incomplete: positions not read: rs4244285]",
            "status": "incomplete"}], "warnings": []}}"#,
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let label = "Genes called with positions PharmCAT never read (no drug guidance)";
    assert!(txt.contains(&format!("{label}: 1")));
    assert!(page.contains(&format!("{label}</span><span class=\"value\">1</span>")));
    let reason = "incomplete: positions not read: rs4244285";
    assert!(
        txt.lines()
            .any(|line| line.contains("CYP2C19") && line.contains(reason))
    );
    assert!(page.contains(&format!(
        "<td>CYP2C19</td><td>*1/*1</td><td>Normal Metabolizer [{reason}]</td>"
    )));
}

/// The CPIC card's status badge: never green, red when step 27 could not
/// parse PharmCAT's report, and still saying stale when it is.
#[test]
fn the_cpic_status_is_not_parsed_when_the_report_was_not_parsed() {
    let badge = |state: &str, parse_failed: bool| {
        let s = summary(
            &format!(
                r#""cpic": {{"state": "{state}", "source": "cpic/TEST_cpic_summary.tsv", "data": {{
        "parse_failed": {parse_failed}, "non_normal": 0, "ambiguous": 0, "not_called": 0,
        "genes": [], "warnings": []}}}}"#
            ),
            "null",
        );
        let page = html::report(&s).expect("HTML report");
        let at = page
            .find("CPIC Drug Recommendations")
            .expect("the CPIC card");
        let card = &page[at..];
        let status = "<span class=\"label\">Status</span><span class=\"value\">";
        let start = card.find(status).expect("a status") + status.len();
        card[start..start + card[start..].find("</span>").unwrap()].to_owned()
    };
    assert_eq!(
        badge("ok", true),
        "<span class=\"badge badge-red\">Not parsed"
    );
    assert_eq!(
        badge("stale", true),
        "<span class=\"badge badge-red\">Not parsed (stale)"
    );
    assert_eq!(
        badge("stale", false),
        "<span class=\"badge badge-yellow\">Stale"
    );
    assert_eq!(
        badge("ok", false),
        "<span class=\"badge badge-state\">Complete"
    );
}

fn depth_line(shares: &str) -> String {
    let s = summary(
        &format!(
            r#""pypgx": {{"state": "ok", "data": {{"depth_check": {{
            "status": "ok", "gene_depth_all": "18.50", "flank_depth_all": "29.50",
            "gene_depth_mapq1": "16.50", "flank_depth_mapq1": "29.40"{shares}
            }}}}}}"#
        ),
        "null",
    );
    let lines = pgx::pypgx_lines(&s.section("pypgx")).expect("pypgx lines");
    assert_eq!(lines.len(), 1);
    lines.into_iter().next().expect("depth check line")
}

#[test]
fn depth_check_shows_mean_depths_and_reports_unmeasured_shares_once() {
    let line = depth_line("");
    assert!(
        line.contains("mean depth, all reads: CYP2D6 18.50, flanks 29.50"),
        "{line}"
    );
    assert!(
        line.contains("MAPQ >= 1: CYP2D6 16.50, flanks 29.40"),
        "{line}"
    );
    assert!(
        line.contains("MAPQ shares: not measured in this run"),
        "{line}"
    );
    assert_eq!(line.matches("not measured").count(), 1, "{line}");
}

#[test]
fn measured_depth_check_shows_mean_depths_and_all_four_shares() {
    let line = depth_line(
        r#", "gene_mapq1_share": "0.89", "gene_mapq20_share": "0.75",
            "body_mapq1_share": "0.98", "body_mapq20_share": "0.92""#,
    );
    assert!(line.contains("CYP2D6 18.50, flanks 29.50"), "{line}");
    assert!(
        line.contains("Cyrius's region with REP6 0.89 / 0.75, gene body without REP6 0.98 / 0.92"),
        "{line}"
    );
}

#[test]
fn a_long_read_depth_check_shows_its_status_and_no_depth() {
    // `og pgx cyp2d6-check` on a long-read BAM: no depth was measured.
    let cells: String = [
        "gene_depth_all",
        "gene_depth_mapq1",
        "flank_depth_all",
        "flank_depth_mapq1",
        "gene_mapq1_share",
        "gene_mapq20_share",
        "body_depth_all",
        "body_mapq1_share",
        "body_mapq20_share",
    ]
    .iter()
    .map(|k| format!(r#", "{k}": "not measured""#))
    .collect();
    let s = summary(
        &format!(
            r#""pypgx": {{"state": "ok", "data": {{
            "genes_called": 16, "genes_total": 29, "cyp2d6": "not called",
            "depth_check": {{"status": "unsupported_platform"{cells}}}}}}}"#
        ),
        "null",
    );
    let lines = pgx::pypgx_lines(&s.section("pypgx")).expect("pypgx lines");
    assert_eq!(
        lines,
        ["CYP2D6 depth check: unsupported_platform; MAPQ shares: not measured in this run"]
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for report in [&txt, &page] {
        assert!(report.contains("CYP2D6 depth check: unsupported_platform"));
        assert!(
            !report.contains("mean depth, all reads"),
            "a depth was shown"
        );
    }
}

#[test]
fn cyp2d6_consensus_shows_weak_pypgx_evidence_even_when_callers_agree() {
    let s = summary(
        r#""pypgx": {"state": "ok", "data": {
        "genes_called": 1, "genes_total": 1, "cyp2d6": "*1/*4",
        "cyp2d6_evidence": {"defining_filter": "Synthetic filter", "quality": "low-confidence: check the reads"}}}"#,
        r#"{"calls": {"pypgx": "*1/*4", "Cyrius": "*4/*1"}, "agree": true,
        "consensus": {"result": "*1/*4", "passed_to_pharmcat": true,
        "reason": "pypgx and Cyrius agree; the depth check passed"}}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let flag = "Weak pypgx CYP2D6 evidence: Synthetic filter; low-confidence: check the reads";
    assert!(txt.contains(flag), "{txt}");
    assert!(page.contains(flag));
}

#[test]
fn cyp2d6_saved_probable_requires_current_proof_in_text_and_html_without_recollecting() {
    let make = |pypgx_dip: &str, quality: &str| {
        summary(
            &format!(
                r#""pypgx": {{"state": "ok", "data": {{
                "genes_called": 1, "genes_total": 1, "cyp2d6": "{pypgx_dip}",
                "cnv_call": {{"CYP2D6": "Normal"}},
                "depth_check": {{"status": "ok"}},
                "cyp2d6_evidence": {{"defining_filter": "PASS", "quality": "{quality}", "status": "called"}}}}}}"#
            ),
            r#"{"calls": {"pypgx": "*2/*4", "Cyrius": null}, "agree": null,
            "consensus": null,
            "probable": {"diplotype": "*2/*4", "phenotype": "Intermediate Metabolizer", "label": "probable (one caller: pypgx)"}}"#,
        )
    };
    // Current proof renders probable phenotype in both text and HTML.
    let ok = make(
        "*2/*4",
        "ok (defining ALT copies, phase and sites verified)",
    );
    let ok_txt = text::report(&ok).expect("text report");
    let ok_html = html::report(&ok).expect("HTML report");
    assert!(
        ok_txt.contains("Probable (one caller: pypgx): *2/*4, Intermediate Metabolizer"),
        "{ok_txt}"
    );
    assert!(ok_html.contains("Intermediate Metabolizer"), "{ok_html}");
    assert!(!ok_txt.contains("rerun step 32"), "{ok_txt}");
    assert!(!ok_html.contains("rerun step 32"), "{ok_html}");

    // Legacy tokens, missing evidence, and diplotype mismatch suppress the saved
    // probable phenotype in both formats while keeping the raw caller line.
    for (tag, s) in [
        (
            "dosage-only",
            make("*2/*4", "ok (defining ALT copies verified)"),
        ),
        (
            "presence-only",
            make("*2/*4", "ok (defining ALT genotypes verified)"),
        ),
        ("plain-ok", make("*2/*4", "ok")),
        (
            "mismatch",
            make(
                "*4/*4",
                "ok (defining ALT copies, phase and sites verified)",
            ),
        ),
    ] {
        let txt = text::report(&s).expect("text report");
        let page = html::report(&s).expect("HTML report");
        assert!(txt.contains("*2/*4"), "{tag} raw caller line: {txt}");
        assert!(page.contains("*2/*4"), "{tag} raw caller line: {page}");
        assert!(!txt.contains("Intermediate Metabolizer"), "{tag}: {txt}");
        assert!(!page.contains("Intermediate Metabolizer"), "{tag}: {page}");
        assert!(
            txt.contains("rerun step 32 and regenerate the summary"),
            "{tag}: {txt}"
        );
        assert!(
            page.contains("rerun step 32 and regenerate the summary"),
            "{tag}: {page}"
        );
    }
}

#[test]
fn a_tied_hla_call_with_good_quality_can_still_be_ambiguous_for_pharmcat() {
    let locus = loads(
        r#"{"gene": "HLA-B", "alleles": ["B*57:01,B*57:02", "B*07:02"],
        "quality": ["1", "1"], "candidates": [2, 1],
        "low_confidence": false, "withheld_from_pharmcat": true}"#,
    )
    .expect("locus");
    let line = hla::hla_text(&locus).expect("HLA report line");
    assert!(line.contains("ambiguous for PharmCAT"), "{line}");
    assert!(line.contains("not passed to PharmCAT"), "{line}");
}

/// The summary keeps three of the tied candidates of an allele whose quality
/// is not a finite number, so the line gives their count, as at quality 0.
#[test]
fn a_tied_hla_allele_without_a_finite_quality_is_no_confident_call() {
    for q in ["nan", "inf", "0"] {
        let locus = loads(&format!(
            r#"{{"gene": "HLA-B", "alleles": ["B*57:01,B*57:02,B*57:03", "B*07:02"],
            "quality": ["{q}", "60"], "candidates": [5, 1],
            "low_confidence": true, "withheld_from_pharmcat": true}}"#
        ))
        .expect("locus");
        let line = hla::hla_text(&locus).expect("HLA report line");
        let want = format!("no confident call (5 candidates, quality {q})");
        assert!(line.contains(&want), "{line}");
    }
}

#[test]
fn conflicting_t1k_rows_have_their_own_withhold_reason() {
    let locus = loads(
        r#"{"gene": "HLA-B", "alleles": [],
        "conflicting_t1k_rows": true, "low_confidence": false,
        "withheld_from_pharmcat": true}"#,
    )
    .expect("locus");
    let line = hla::hla_text(&locus).expect("HLA report line");
    assert!(line.contains("T1K reported conflicting rows"), "{line}");
    assert!(line.contains("not passed to PharmCAT"), "{line}");
    assert!(!line.contains("tied candidates"), "{line}");
}

#[test]
fn pharmcat_note_does_not_say_pharmcat_sees_cyp2d6_structural_alleles() {
    let note = og_render::notes::PHARMCAT_NOTE;
    // PharmCAT 3.4.0 makes no CYP2D6 call from a VCF, so the note must not imply it
    // sees deletions, duplications or hybrids inside CYP2D6.
    assert!(!note.contains("outside CYP2D6"), "{note}");
    assert!(
        note.contains("no whole-gene deletion, duplication or hybrid gene"),
        "{note}"
    );
    assert!(note.contains("missing evidence"), "{note}");
    assert!(note.contains("outside calls"), "{note}");
    assert!(
        note.contains("CYP2D6 only when pypgx and Cyrius agree"),
        "{note}"
    );
}

/// PharmCAT 3.4.0 names no VKORC1 phenotype; step 27 derives the -1639
/// genotype and marks it (tests/fixtures/pharmcat/pharmcat-3.4.0-vkorc1-cyp4f2.json
/// has a heterozygous rs9923231 call). Both reports show the genotype with its derivation.
#[test]
fn reports_show_a_derived_vkorc1_genotype_with_its_derivation() {
    let derived = "-1639 GA [derived from the called rs9923231 genotype; \
                   PharmCAT 3.3 and later assign VKORC1 no phenotype]";
    let s = summary(
        &format!(
            r#""cpic": {{"state": "ok", "source": "cpic/TEST_cpic_summary.tsv", "data": {{
        "undocumented_checked": true, "parse_failed": false, "non_normal": 1, "ambiguous": 0, "not_called": 0,
        "genes": [{{"gene": "VKORC1", "diplotype": "rs9923231 reference (C)/rs9923231 variant (T)",
            "phenotype": "{derived}", "status": "non-normal"}}], "warnings": []}}}}"#
        ),
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    assert!(
        txt.lines()
            .any(|line| line.contains("VKORC1") && line.contains(derived)),
        "{txt}"
    );
    assert!(page.contains(&format!(
        "<td>VKORC1</td><td>rs9923231 reference (C)/rs9923231 variant (T)</td><td>{derived}</td>"
    )));
}

/// Step 27's pypgx warnings for a CYP2B6 legacy label and a NUDT15 `*2`
/// call, as og-pgx writes them after `WARNING: ` (og summary collect keeps
/// that part).
const LEGACY_WARNINGS: [&str; 2] = [
    "PharmCAT has no result for CYP2B6, but pypgx (step 32) called *6/*35 (phenotype not shown: legacy pypgx 0.26.0 label; look the diplotype up in CPIC's current table). The medications above do not cover CYP2B6.",
    "PharmCAT has no result for NUDT15, but pypgx (step 32) called *1/*2 (Indeterminate (NUDT15 *2 is a retired allele name; CPIC gives it no current phenotype)). The medications above do not cover NUDT15.",
];

#[test]
fn legacy_and_retired_pypgx_calls_keep_their_caveat_in_both_reports() {
    let warnings = LEGACY_WARNINGS
        .iter()
        .map(|w| format!("{w:?}"))
        .collect::<Vec<_>>()
        .join(", ");
    let s = summary(
        &format!(
            r#""cpic": {{"state": "ok", "source": "cpic/TEST_cpic_summary.tsv", "data": {{
        "undocumented_checked": true, "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 2,
        "genes": [{{"gene": "CYP2C19", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "status": "normal"}}],
        "warnings": [{warnings}]}}}}"#
        ),
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for report in [&txt, &page] {
        assert!(
            report.contains("called *6/*35 (phenotype not shown: legacy pypgx 0.26.0 label"),
            "{report}"
        );
        assert!(
            report.contains("called *1/*2 (Indeterminate (NUDT15 *2 is a retired allele name"),
            "{report}"
        );
        // pypgx's legacy label for *6/*35 is not on either page.
        assert!(!report.contains("Poor Metabolizer"), "{report}");
    }
}

#[test]
fn unverified_legacy_cpic_summary_holds_calls_withholds_links_and_marks_guarded_html() {
    let s = summary(
        r#""pharmcat": {"state": "ok", "source": "pharmcat/TEST.report.json", "data": {
            "version": "3.4.0", "html_report": true
        }},
        "cpic": {"state": "ok", "source": "cpic/TEST_phenotypes.tsv", "data": {
            "parse_failed": false, "non_normal": 1, "ambiguous": 0, "not_called": 0,
            "genes": [{"gene": "TPMT", "diplotype": "*1/*3A", "phenotype": "Intermediate Metabolizer", "status": "non-normal"}],
            "warnings": ["PharmCAT and pypgx (step 32) disagree on TPMT: PharmCAT called *1/*3A (Intermediate Metabolizer), pypgx called *1/*1 (Normal Metabolizer)."]
        }}"#,
        "null",
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    assert!(!txt.contains("Intermediate Metabolizer"), "{txt}");
    assert!(!page.contains("Intermediate Metabolizer"), "{page}");
    assert!(!page.contains("pharmcat/TEST.report.html"), "{page}");
    assert!(
        !page.contains("cpic/TEST_cpic_recommendations.txt"),
        "{page}"
    );
    assert!(
        page.contains(og_summary::pgx_holds::PGX_REPORT_MARKER),
        "{page}"
    );
    assert!(
        !page.contains(og_summary::pgx_holds::PGX_VERIFIED_MARKER),
        "{page}"
    );

    let idx = og_render::index::build(s.root(), None, &[], &mut Vec::new()).expect("index");
    assert!(og_summary::pgx_holds::search_index_allowed(&idx), "{idx:?}");
}

#[test]
fn verified_held_vs_clean_pgx_summary_gates_pharmcat_html_and_emits_verified_marker() {
    let make = |held: bool| {
        let sha_field = if held {
            ""
        } else {
            r#", "html_report_sha256": "0000000000000000000000000000000000000000000000000000000000000000""#
        };
        summary(
            &format!(
                r#""pharmcat": {{"state": "ok", "source": "pharmcat/TEST.report.json", "data": {{
                    "undocumented_checked": true, "undocumented_held": {held}, "version": "3.4.0", "html_report": true{sha_field}
                }}}},
                "cpic": {{"state": "ok", "source": "cpic/TEST_phenotypes.tsv", "data": {{
                    "undocumented_checked": true, "undocumented_held": {held},
                    "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 1,
                    "genes": [{{"gene": "TPMT", "diplotype": "Unknown/Unknown", "phenotype": "Indeterminate (PharmCAT undocumented variation)", "status": "not called"}}],
                    "warnings": []
                }}}}"#
            ),
            "null",
        )
    };
    let held_page = html::report(&make(true)).expect("held HTML");
    assert!(held_page.contains(og_summary::pgx_holds::PGX_REPORT_MARKER));
    assert!(held_page.contains(og_summary::pgx_holds::PGX_VERIFIED_MARKER));
    assert!(held_page.contains("cpic/TEST_cpic_recommendations.txt"));
    assert!(!held_page.contains("pharmcat/TEST.report.html"));

    let clean_page = html::report(&make(false)).expect("clean HTML");
    assert!(clean_page.contains(og_summary::pgx_holds::PGX_REPORT_MARKER));
    assert!(clean_page.contains(og_summary::pgx_holds::PGX_VERIFIED_MARKER));
    assert!(clean_page.contains("pharmcat/TEST.report.html"));
}
