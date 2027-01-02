//! What the callability and ClinVar collectors put in summary.json, shown in
//! both reports: the share at one decimal (0.8988 is 89.9%, never the 90% a
//! gene needs), the coding exon that was not read, the owned genes whose own
//! step gave no result, the introns caveat, and the conflicting ClinVar
//! records to review, apart from every count.

use og_render::model::Summary;
use og_render::{html, text};

fn reports(sections: &str) -> [String; 2] {
    let summary = Summary::parse(&format!(
        r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
            "run": {{"started_utc": null, "declared_sex": "male"}},
            "databases": {{"clinvar_release": "2026-09-28", "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
            "sections": {{{sections}}}}}"#
    ))
    .unwrap();
    [
        text::report(&summary).unwrap(),
        html::report(&summary).unwrap(),
    ]
}

/// A callability section: `not_read` and `not_read_owned` as given, and
/// `extra` fields after them.
fn callability(not_read: &str, owned: &str, extra: &str) -> String {
    format!(
        r#""callability": {{"title": "Gene callability (mosdepth)", "state": "ok", "data": {{
            "min_depth": 10, "min_mapq": 20, "min_share": 0.9, "catalog_genes": 120, "read": 110,
            "not_read": [{not_read}], "not_read_owned": [{owned}], "not_on_reference": []{extra}}}}}"#
    )
}

const NEAR: &str = r#"{"gene": "GENEA", "hgnc_id": "HGNC:1", "reasons": ["paralog"],
    "share": 0.8988, "status": "not read"}"#;

#[test]
fn a_share_under_the_bar_never_reads_as_reaching_it() {
    let edge = r#"{"gene": "GENEB", "hgnc_id": "HGNC:2", "reasons": ["paralog"],
        "share": 0.8999, "status": "not read"}"#;
    let low = r#"{"gene": "GENEC", "hgnc_id": "HGNC:3", "reasons": ["paralog"],
        "share": 0.1667, "status": "not read"}"#;
    for report in reports(&callability(&format!("{NEAR}, {edge}, {low}"), "", "")) {
        assert!(report.contains("GENEA (89.9%)"), "{report}");
        assert!(report.contains("GENEB (89.9%)"), "{report}");
        assert!(report.contains("GENEC (16.7%)"), "{report}");
        assert!(!report.contains("(90%)") && !report.contains("(90.0%)"));
    }
}

#[test]
fn a_gene_whose_body_passed_names_the_exon_that_did_not() {
    let exon = r#"{"gene": "GENED", "hgnc_id": "HGNC:4", "reasons": ["paralog"],
        "share": 0.95, "status": "exon not read",
        "worst_exon": {"exon": "GENED:exon3", "share": 0.41}}"#;
    let [text, html] = reports(&callability(exon, "", r#", "exons_checked": 812"#));
    for report in [&text, &html] {
        assert!(
            report.contains("GENED (95.0%; exon GENED:exon3 not read, 41.0%)"),
            "{report}"
        );
        assert!(report.contains("the 812 coding exons checked must pass too"));
        // The exon share can hide unread splice-site bases: the report says so.
        assert!(
            report.contains(&format!("An exon passes when 90% {EXON_CAVEAT}")),
            "{report}"
        );
    }
    assert!(text.contains("introns included"));
}

#[test]
fn a_read_gene_in_a_collapsed_duplication_carries_its_caveat() {
    for report in reports(&callability(
        NEAR,
        "",
        r#", "read_collapsed": ["GENEE", "GENEF"]"#,
    )) {
        assert!(
            report
                .contains("Read, but in a duplication GRCh38 holds as one copy (2): GENEE, GENEF."),
            "{report}"
        );
        assert!(report.contains("does not show"), "{report}");
    }
    for report in reports(&callability(NEAR, "", "")) {
        assert!(!report.contains("holds as one copy"), "{report}");
    }
}

#[test]
fn an_exome_says_its_genes_were_judged_on_coding_exons() {
    let none = r#"{"gene": "GENEE", "hgnc_id": "HGNC:5", "reasons": ["paralog"],
        "share": null, "status": "not assessed on an exome"}"#;
    for report in reports(&callability(
        none,
        "",
        r#", "exons_checked": 812, "on_exons": true"#,
    )) {
        assert!(
            report.contains("GENEE (not assessed on an exome)"),
            "{report}"
        );
        assert!(
            report.contains("of their coding-exon bases had 10"),
            "{report}"
        );
        assert!(report.contains("This is an exome"), "{report}");
        assert!(!report.contains("introns included"), "{report}");
    }
}

/// The exon caveat: an exon passes on the saved cutoff, not a fixed 90%.
const EXON_CAVEAT: &str =
    "of its bases have that many reads, so the rest of its bases can have fewer";

#[test]
fn the_exon_caveat_follows_the_saved_cutoff() {
    let section = callability(NEAR, "", r#", "exons_checked": 812"#)
        .replace(r#""min_share": 0.9,"#, r#""min_share": 0.876,"#);
    for report in reports(&section) {
        assert!(
            report.contains(&format!("An exon passes when 87.6% {EXON_CAVEAT}")),
            "{report}"
        );
        assert!(!report.contains("a tenth"), "{report}");
    }
}

#[test]
fn a_full_cutoff_exon_caveat_never_claims_the_rest_can_have_fewer() {
    for extra in [
        r#", "exons_checked": 812"#,
        r#", "exons_checked": 812, "on_exons": true"#,
    ] {
        let section =
            callability(NEAR, "", extra).replace(r#""min_share": 0.9,"#, r#""min_share": 1.0,"#);
        for report in reports(&section) {
            assert!(
                report.contains(
                    "An exon passes only when 100% of its bases have that many reads, \
                     splice-site bases included where the exon table adds them"
                ),
                "{report}"
            );
            assert!(
                !report.contains("the rest of its bases can have fewer"),
                "{report}"
            );
            assert!(!report.contains("not a check of each base"), "{report}");
        }
    }
}

#[test]
fn the_splice_site_bases_are_claimed_only_where_the_exon_table_adds_them() {
    for report in reports(&callability(NEAR, "", r#", "exons_checked": 812"#)) {
        assert!(
            report.contains("splice-site bases included where the exon table adds them"),
            "{report}"
        );
    }
}

#[test]
fn an_exome_report_keeps_the_exon_caveat() {
    for report in reports(&callability(
        NEAR,
        "",
        r#", "exons_checked": 812, "on_exons": true"#,
    )) {
        assert!(report.contains("This is an exome"), "{report}");
        assert!(
            report.contains(&format!("An exon passes when 90% {EXON_CAVEAT}")),
            "{report}"
        );
        assert!(
            report.contains("a gene read here is not a check of each base"),
            "{report}"
        );
    }
}

#[test]
fn without_an_exon_table_the_caveat_says_no_exon_was_checked() {
    for report in reports(&callability(NEAR, "", "")) {
        assert!(report.contains("introns included"), "{report}");
        assert!(report.contains("no exon was checked"), "{report}");
    }
}

/// Step 08's KIR pass ran but typed no allele for KIR2DS1: the report
/// counts it with the genes their own step gave no result for, never as
/// called by a step of its own.
#[test]
fn an_owned_gene_its_step_gave_no_call_is_not_called() {
    let owned = r#"
        {"gene": "KIR2DS1", "owner": "kir", "owner_step": "08", "owner_status": "gave no call",
         "reasons": ["ALT-only"], "share": null, "status": "not on this reference"}"#;
    let [text, html] = reports(&callability(NEAR, owned, ""));
    for report in [&text, &html] {
        assert!(
            report.contains(
                "the step that calls them gave no result in this run (1): \
                 KIR2DS1 (not on this reference) by kir, owner step 08 gave no call"
            ),
            "{report}"
        );
        assert!(
            !report.contains("called by a step of their own"),
            "{report}"
        );
    }
}

#[test]
fn an_owned_gene_whose_step_did_not_run_says_so() {
    let owned = r#"
        {"gene": "SMN1", "owner": "parascopy", "owner_step": "35", "owner_status": "not run",
         "share": 0.3712, "status": "not read"},
        {"gene": "LPA", "owner": "cn_loci:LPA_KIV2", "owner_step": "46",
         "owner_status": "from an earlier run", "share": 0.5, "status": "not read"},
        {"gene": "CYP2D6", "owner": "pypgx", "owner_step": "32", "owner_status": "ran",
         "share": 0.8, "status": "not read"}"#;
    let [text, html] = reports(&callability(NEAR, owned, ""));
    let gave_none = "Not read here, and the step that calls them gave no result in this run (2): \
        SMN1 (37.1%) by parascopy, owner step 35 not run, \
        LPA (50.0%) by cn_loci:LPA_KIV2, owner step 46 from an earlier run";
    let called = "Not read here, called by a step of their own (1): CYP2D6 (80.0%) by pypgx";
    for report in [&text, &html] {
        assert!(report.contains(gave_none), "{report}");
        assert!(report.contains(called), "{report}");
    }
    assert!(html.contains("Not read, their own step gave no result"));
    assert!(html.contains(r#"class="badge badge-red">2<"#));
    // A summary from before owner_status leaves the run status unknown.
    let old = r#"{"gene": "SMN1", "owner": "parascopy", "share": 0.3712, "status": "not read"}"#;
    let [text, html] = reports(&callability(NEAR, old, ""));
    for report in [&text, &html] {
        assert!(report.contains(
            "dedicated caller status unknown (1): SMN1 (37.1%) by parascopy, owner status unknown"
        ));
        assert!(!report.contains("called by a step of their own"));
    }
    assert!(!text.contains("gave no result"));
    assert!(!html.contains("their own step gave no result"));
}

/// A ClinVar section with one P/LP hit, and `conflicting` when given.
fn clinvar(conflicting: Option<&str>) -> String {
    let extra = conflicting.map_or(String::new(), |c| format!(r#", "conflicting": {c}"#));
    format!(
        r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
            "count": 1, "by_stars": {{"4": 0, "3": 0, "2": 1, "1": 0, "0": 0}},
            "hits": [{{"chrom": "chr2", "pos": 47403191, "ref": "C", "alt": "T", "genotype": "het",
              "gene": "DEMOA", "significance": "Pathogenic",
              "review_status": "criteria provided, multiple submitters, no conflicts", "stars": 2}}]{extra}}}}}"#
    )
}

const CONFLICTING: &str = r#"{"checked": true, "note": null, "count": 1, "hits": [
    {"chrom": "chr5", "pos": 31400123, "ref": "G", "alt": "A", "genotype": "het", "gene": "DEMOD",
     "clinvar_id": "90004", "stars": 1, "review_status": "criteria provided, conflicting classifications",
     "submissions": "Pathogenic(2), Uncertain_significance(1)", "plp_submissions": 2,
     "clinvar_condition": "Demo condition D", "clinvar_condition_ids": ["MONDO:MONDO:0000001"],
     "dp": 9, "gq": 48, "low_confidence": true}]}"#;

const TITLE: &str = "Conflicting classifications with a P/LP submission: review, not counted";

#[test]
fn the_conflicting_records_get_a_review_list_of_their_own() {
    let [text, html] = reports(&clinvar(Some(CONFLICTING)));
    assert!(text.contains(&format!("  {TITLE}: 1")), "{text}");
    assert!(text.contains(
        "    DEMOD chr5:31400123 G>A het: Pathogenic(2), Uncertain_significance(1); 1 star; \
         Demo condition D; low-confidence call (GQ 48, DP 9): check the reads"
    ));
    assert!(html.contains(&format!("{TITLE} (1 of 1)")), "{html}");
    assert!(html.contains("<td>Pathogenic(2), Uncertain_significance(1)</td>"));
    for report in [&text, &html] {
        assert!(report.contains("They are not in the P/LP count"));
        // The list's order is said, and said not to be a clinical ranking.
        assert!(
            report.contains("The list puts calls not flagged low-confidence first"),
            "{report}"
        );
        assert!(report.contains("is not a clinical ranking"));
    }
}

#[test]
fn the_conflicting_counts_are_submissions_never_labs() {
    let [text, html] = reports(&clinvar(Some(CONFLICTING)));
    assert!(
        html.contains("<th>ClinVar submissions by class</th>"),
        "{html}"
    );
    for report in [&text, &html] {
        assert!(
            report.contains("The counts are ClinVar submissions, not labs"),
            "{report}"
        );
        assert!(report.contains("names each submitter and its condition"));
        assert!(!report.contains("Lab classifications"), "{report}");
        assert!(!report.contains("another lab"), "{report}");
    }
}

/// The stars of a conflicting record vary: 0 when its submissions gave no
/// assertion criteria, 3 when expert panels reviewed it. Each row says what
/// its stars mean.
#[test]
fn a_conflicting_record_is_worded_from_its_review_status() {
    let rows = CONFLICTING
        .replacen(r#""count": 1"#, r#""count": 6"#, 1)
        .replacen(
            "\"low_confidence\": true}]}",
            &format!(
                "\"low_confidence\": true}}, {}, {}, {}, {}, {}]}}",
                conflicting_row("DEMOE", 0, "no assertion criteria provided"),
                conflicting_row("DEMOF", 3, "reviewed by expert panel"),
                conflicting_row("DEMOG", 4, "practice guideline"),
                conflicting_row("DEMOH", 0, "."),
                conflicting_row("DEMOI", 0, "no classification provided")
            ),
            1,
        );
    let [text, html] = reports(&clinvar(Some(&rows)));
    assert!(
        text.contains(
            "    DEMOE chr5:31400200 G>A het: Pathogenic(1), Uncertain_significance(1); 0 stars \
         (submissions without assertion criteria disagree)"
        ),
        "{text}"
    );
    assert!(
        text.contains(
            "    DEMOF chr5:31400200 G>A het: Pathogenic(1), Uncertain_significance(1); 3 stars \
         (expert-panel review: read each submission and its condition in ClinVar)"
        ),
        "{text}"
    );
    assert!(html.contains(
        "<td>no assertion criteria provided; submissions without assertion criteria disagree</td>"
    ));
    assert!(text.contains(
        "4 stars (practice guideline: read each submission and its condition in ClinVar)"
    ));
    assert!(html.contains("<td>practice guideline; practice guideline: read each submission and its condition in ClinVar</td>"));
    assert!(text.contains("Uncertain_significance(1); 1 star; Demo condition D"));
    assert!(html.contains(
        "<td>reviewed by expert panel; expert-panel review: read each submission and its condition in ClinVar</td>"
    ), "{html}");
    // Missing or unrecognized 0-star statuses must not claim missing assertion criteria.
    assert!(
        text.contains(
            "    DEMOH chr5:31400200 G>A het: Pathogenic(1), Uncertain_significance(1); 0 stars\n"
        ),
        "{text}"
    );
    assert!(
        text.contains(
            "    DEMOI chr5:31400200 G>A het: Pathogenic(1), Uncertain_significance(1); 0 stars\n"
        ),
        "{text}"
    );
    assert!(
        html.contains(
            "<td>DEMOH</td><td>Pathogenic(1), Uncertain_significance(1)</td><td>.</td><td>0</td>"
        ),
        "{html}"
    );
    assert!(html.contains("<td>DEMOI</td><td>Pathogenic(1), Uncertain_significance(1)</td><td>no classification provided</td><td>0</td>"), "{html}");
    for report in [&text, &html] {
        assert!(report.contains("at least one submission classed the variant"));
        assert!(report.contains("read each submission and its condition in ClinVar"));
        assert!(report.contains(
            "0 when they did not or when the review status is missing or unrecognized, and 3 when expert panels reviewed it"
        ));
    }
}

/// One conflicting row of `gene` with `stars` and `status`.
fn conflicting_row(gene: &str, stars: u8, status: &str) -> String {
    format!(
        r#"{{"chrom": "chr5", "pos": 31400200, "ref": "G", "alt": "A", "genotype": "het", "gene": "{gene}",
     "clinvar_id": "90005", "stars": {stars}, "review_status": "{status}",
     "submissions": "Pathogenic(1), Uncertain_significance(1)", "plp_submissions": 1,
     "dp": 30, "gq": 50, "low_confidence": false}}"#
    )
}

/// A combined allele of two unphased neighbouring calls, matched to a
/// conflicting record, keeps its note in both reports.
#[test]
fn a_conflicting_combined_allele_keeps_its_note() {
    let note = "combined allele of chr5:31400123 G>A + chr5:31400127 T>C; \
                unphased, so the parts may sit on different haplotypes";
    let joined = CONFLICTING
        .replace(
            r#""ref": "G", "alt": "A""#,
            r#""ref": "GCCTT", "alt": "ACCTC""#,
        )
        .replace(
            r#""low_confidence": true}"#,
            &format!(r#""low_confidence": true, "combined_allele": "{note}"}}"#),
        );
    let [text, html] = reports(&clinvar(Some(&joined)));
    assert!(
        text.contains(&format!(
            "    DEMOD chr5:31400123 GCCTT>ACCTC het: Pathogenic(2), Uncertain_significance(1); 1 star; \
             Demo condition D; {note}; low-confidence call (GQ 48, DP 9): check the reads"
        )),
        "{text}"
    );
    let escaped = note.replace('>', "&gt;");
    assert!(
        html.contains(&format!("<td>het ({escaped})</td>")),
        "{html}"
    );
}

/// `report` without the lines that hold `marks`: what is left must be the
/// report of the same summary without the list, so the list touches no count.
fn without(report: &str, marks: &[&str]) -> String {
    report
        .lines()
        .filter(|l| !marks.iter().any(|m| l.contains(m)))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn the_review_list_never_touches_the_counts() {
    let [text, _] = reports(&clinvar(Some(CONFLICTING)));
    let [plain, plain_html] = reports(&clinvar(None));
    assert!(!plain.contains(TITLE) && !plain_html.contains(TITLE));
    assert_eq!(
        without(&text, &[TITLE, "DEMOD", "They are not in the P/LP count"]),
        without(&plain, &[]),
    );
    assert!(text.contains("  Pathogenic/Likely Pathogenic hits: 1"));
    assert!(
        text.contains("By review status: 4 stars 0, 3 stars 0, 2 stars 1, 1 star 0, 0 stars 0")
    );
    let [_, html] = reports(&clinvar(Some(CONFLICTING)));
    assert!(html.contains(
        r#"<span class="label">ClinVar matches</span><span class="value"><span class="badge badge-yellow">1<"#
    ));
    assert!(html.contains("ClinVar Hits (best-reviewed first, 1 of 1)"));
}

#[test]
fn a_list_that_was_not_checked_never_reads_as_zero() {
    let skipped = r#"{"checked": false, "note": "not checked: run setup.sh --refresh clinvar",
        "count": null, "hits": []}"#;
    let [text, html] = reports(&clinvar(Some(skipped)));
    let line = format!("{TITLE}: not checked: run setup.sh --refresh clinvar");
    assert!(text.contains(&line), "{text}");
    assert!(
        html.contains(r#"class="badge badge-yellow">not checked: run setup.sh --refresh clinvar<"#)
    );
    assert!(!text.contains(&format!("{TITLE}: 0")));
    assert!(
        !html.contains(&format!("{TITLE} (0 of")),
        "an unchecked card title never counts"
    );
    let none = r#"{"checked": true, "note": null, "count": 0, "hits": []}"#;
    let [text, html] = reports(&clinvar(Some(none)));
    assert!(text.contains(&format!("{TITLE}: 0")));
    assert!(html.contains(r#"class="badge badge-gray">0<"#));
    assert!(html.contains(&format!("{TITLE} (0 of 0)")));
}

#[test]
fn a_share_under_any_bar_never_prints_the_bar() {
    use og_summary::callability::format_percent;
    use pycompat::fmt::fixed;
    // 100 * 0.55 is 55.00000000000001 in binary, so a check against the
    // unrounded bar let 0.5499999 print as 55.0.
    assert_eq!(format_percent(0.5499999, 0.55), "54.9");
    for b in 50..100 {
        let min = f64::from(b) / 100.0;
        let bar = fixed(100.0 * min, 1);
        for share in [min - 1e-7, min - 1e-9, f64::from_bits(min.to_bits() - 1)] {
            assert_ne!(
                format_percent(share, min),
                bar,
                "share {share} under the bar {min}"
            );
        }
        assert_eq!(format_percent(min, min), bar);
    }
}

#[test]
fn an_exon_table_with_no_catalog_exon_says_no_exon_was_checked() {
    // Step 16b's exon table can hold no coding exon of the catalog genes:
    // then no exon was checked, and the line must not ask 0 exons to pass.
    let [text, html] = reports(&callability(NEAR, "", r#", "exons_checked": 0"#));
    for report in [&text, &html] {
        assert!(!report.contains("the 0 coding exons"), "{report}");
        assert!(
            report.contains("the exon table from step 16b holds no coding exon of these genes, so no exon was checked."),
            "{report}"
        );
    }
    let [text, _] = reports(&callability(NEAR, "", r#", "exons_checked": 812"#));
    assert!(
        text.contains("the 812 coding exons checked must pass too"),
        "{text}"
    );
}

#[test]
fn text_and_html_show_callability_edges_for_bodies_and_exons() {
    // Saved summaries can contain a measured share on either side of the
    // threshold. Rendering reads the saved verdict and formats both shares.
    let cases = [
        (0.8999, "89.9"),
        (0.89995, "89.9"),
        (0.9, "90.0"),
        (0.90004, "90.0"),
        (0.0, "0.0"),
        (5e-20, "<0.1"),
        (0.0009, "<0.1"),
        (0.001, "0.1"),
        (1.0, "100.0"),
        (0.4286, "42.9"),
    ];
    for (share, display) in cases {
        let gene = format!(
            r#"{{"gene":"GENE","reasons":[],"share":{share},"status":"exon not read",
              "worst_exon":{{"exon":"GENE:exon1","share":{share}}}}}"#
        );
        let expected = format!("GENE ({display}%; exon GENE:exon1 not read, {display}%)");
        let [text, html] = reports(&callability(&gene, "", ""));
        assert!(text.contains(&expected), "{share}: {text}");
        assert!(
            html.contains(&expected.replace('<', "&lt;")),
            "{share}: {html}"
        );
    }
}

#[test]
fn reports_show_the_saved_fractional_callability_cutoff() {
    let mut failures = Vec::new();
    for (cutoff, body, exon, heading, body_pct, exon_pct) in [
        (0.904, 0.901, 0.90396, "90.4", "90.1", "90.3"),
        (0.876, 0.87596, 0.876, "87.6", "87.5", "87.6"),
    ] {
        // The second is a saved-row formatting control at equality.
        let gene = format!(
            r#"{{"gene":"GENE","reasons":[],"share":{body},"status":"not read",
               "worst_exon":{{"exon":"GENE:exon1","share":{exon}}}}}"#
        );
        let sections = callability(&gene, "", "")
            .replace(r#""min_share": 0.9"#, &format!(r#""min_share": {cutoff}"#));
        let reading = format!("GENE ({body_pct}%; exon GENE:exon1 not read, {exon_pct}%)");
        for report in reports(&sections) {
            if !report.contains(&format!("{heading}% or more")) || !report.contains(&reading) {
                failures.push(format!(
                    "cutoff {cutoff}: expected {heading}% or more and {reading}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn saved_callability_cutoff_accepts_supported_precision_and_rejects_extra_digits() {
    let gene = r#"{"gene":"GENE","reasons":[],"share":0.9,"status":"not read"}"#;
    let with_cutoff = |cutoff: &str| {
        callability(gene, "", "")
            .replace(r#""min_share": 0.9"#, &format!(r#""min_share": {cutoff}"#))
    };
    for cutoff in [
        "0.904123456000001",
        "904123456000001e-15",
        "0.9041234560000010",
    ] {
        for report in reports(&with_cutoff(cutoff)) {
            assert!(report.contains("90.4123456000001% or more"));
        }
    }
    for cutoff in ["1e-15", "10.0e-16", "0.0000000000000010"] {
        for report in reports(&with_cutoff(cutoff)) {
            assert!(report.contains("0.0000000000001% or more"));
        }
    }
    for cutoff in [
        "0.90000000000000001",
        "0.9041234560000011",
        "90000000000000001e-17",
    ] {
        let raw = format!(r#"{{"sections":{{{}}}}}"#, with_cutoff(cutoff));
        let error = Summary::parse(&raw).unwrap_err().to_string();
        assert!(
            error.contains("callability.min_share") && error.contains("15 decimal places"),
            "{error}"
        );
    }
}

#[test]
fn a_hit_shows_its_highest_continental_group_af_beside_the_pooled_one() {
    let section = |group: &str| {
        format!(
            r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
                "count": 1, "by_stars": {{"4": 0, "3": 0, "2": 1, "1": 0, "0": 0}},
                "frequency": {{"source": "vep/S_vep.vcf.gz", "note": null, "common_af": 0.01}},
                "hits": [{{"chrom": "chr2", "pos": 47403191, "ref": "C", "alt": "T", "genotype": "het",
                  "gene": "DEMOA", "significance": "Pathogenic",
                  "review_status": "criteria provided, multiple submitters, no conflicts", "stars": 2,
                  "af": 0.001, "common": false{group}}}]}}}}"#
        )
    };
    let [text, html] = reports(&section(r#", "group_af": 0.03, "group_af_pop": "AFR""#));
    for report in [&text, &html] {
        assert!(
            report.contains("gnomAD AF 0.001; highest group AF 0.03 (AFR); above 1% in AFR"),
            "{report}"
        );
        assert!(
            !report.contains("common: unlikely to be a high-penetrance"),
            "{report}"
        );
    }
    let [text, _] = reports(&section(""));
    assert!(text.contains("gnomAD AF 0.001"), "{text}");
    assert!(!text.contains("highest group AF"), "{text}");
}

#[test]
fn a_hit_list_cut_at_50_says_how_many_more_and_where() {
    let hits = |n: usize| -> String {
        (1..=n)
            .map(|i| {
                format!(
                    r#"{{"chrom": "chrX", "pos": {i}, "ref": "C", "alt": "T", "genotype": "het",
                      "gene": "GENE{i}", "significance": "Pathogenic",
                      "review_status": "no assertion criteria provided", "stars": 0}}"#
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    };
    let section = |n: usize| {
        format!(
            r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
                "count": {n}, "by_stars": {{"4": 0, "3": 0, "2": 0, "1": 0, "0": {n}}},
                "hits": [{}]}}}}"#,
            hits(n)
        )
    };
    let [text, html] = reports(&section(53));
    assert!(
        text.contains("    ... and 3 more in clinvar/<sample>_clinvar_hits.tsv"),
        "{text}"
    );
    assert!(html.contains("50 of 53"), "{html}");
    let [text, _] = reports(&section(50));
    assert!(
        !text.contains("more in clinvar/<sample>_clinvar_hits.tsv"),
        "{text}"
    );
}

/// The ClinVar card says what the screen covers: zero hits is not an
/// all-clear, and a hit is not a diagnosis.
#[test]
fn the_clinvar_card_states_what_the_screen_covers() {
    let none = r#""clinvar": {"title": "ClinVar screen", "state": "ok", "data": {
        "count": 0, "by_stars": {"4": 0, "3": 0, "2": 0, "1": 0, "0": 0}, "hits": []}}"#;
    for sections in [clinvar(None), none.to_owned()] {
        for report in reports(&sections) {
            for want in [
                "No hit is not an all-clear",
                "only the small variants (single bases and short insertions or deletions) that ClinVar lists",
                "structural variants, repeat expansions, variants ClinVar does not list",
                "A hit needs clinical confirmation",
            ] {
                assert!(report.contains(want), "{want} not in {report}");
            }
        }
    }
}

/// A weak, half-called other allele at an always-report site, as
/// `og clinvar deep-intronic` words it: both reports keep the low-confidence
/// mark, the allele, its genotype, its metrics and each reason.
#[test]
fn a_weak_other_allele_at_a_deep_intronic_site_stays_qualified_in_both_reports() {
    let call = "other allele (low confidence)";
    let detail = "A>T one copy, other copy not called ref (1/.), GQ 5, DP 4, below the call floor of GQ 30, below the depth floor of DP 10, one copy not called (GT 1/.): confirm the genotype";
    let section = clinvar(None).replace(
        r#""stars": 2}]"#,
        &format!(
            r#""stars": 2}}], "deep_intronic": [{{"gene": "DEMOE", "hgvs": "c.100+500A>G",
              "chrom": "chr1", "pos": 100, "ref": "A", "alt": "G", "clinvar_id": "1",
              "call": "{call}", "detail": "{detail}"}}]"#
        ),
    );
    assert!(section.contains("deep_intronic"));
    let [text, html] = reports(&section);
    let shown = format!("{call}, {detail}");
    assert!(
        text.lines()
            .any(|l| l.contains("DEMOE") && l.contains(&shown)),
        "{text}"
    );
    let cell = format!("<td>{}</td>", shown.replace('>', "&gt;"));
    assert!(html.contains(&cell), "{html}");
}

/// The deep intronic note scopes a 'ref' to its one listed position, not
/// the gene, and says what 'ref (shallow)' is, in both reports.
#[test]
fn the_deep_intronic_note_scopes_a_ref_to_its_listed_position() {
    let deep = r#""deep_intronic": [{"gene": "DEMOE", "hgvs": "NM_000001.1:c.100-500A>G", "chrom": "chr1",
        "pos": 900, "ref": "A", "alt": "G", "call": "ref", "detail": "GQ 40"}]"#;
    let section = clinvar(None).replacen(r#""count": 1,"#, &format!(r#"{deep}, "count": 1,"#), 1);
    let [text, html] = reports(&section);
    for report in [&text, &html.replace("&#x27;", "'")] {
        assert!(report.contains("DEMOE"), "the deep intronic row: {report}");
        assert!(
            report.contains("a reference call at that position only, not a result for the gene"),
            "{report}"
        );
        assert!(
            report.contains(
                "'ref (shallow)' one below the depth floor or at a depth that is not known"
            ),
            "{report}"
        );
    }
}

#[test]
fn a_cftr_5t_hit_shows_its_tg_repeat_note_in_both_reports() {
    let note = "CFTR 5T (c.1210-12T[5]) is a variable-penetrance allele: the TG on this copy is not known.";
    let section = format!(
        r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
            "count": 1, "by_stars": {{"4": 0, "3": 0, "2": 1, "1": 0, "0": 0}},
            "hits": [{{"chrom": "chr7", "pos": 117548628, "ref": "ATT", "alt": "A", "genotype": "het",
              "gene": "CFTR", "significance": "Pathogenic/Likely pathogenic",
              "review_status": "criteria provided, multiple submitters, no conflicts", "stars": 2,
              "allele_note": "{note}"}}]}}}}"#
    );
    let [text, html] = reports(&section);
    assert!(text.contains(&format!("note: {note}")), "{text}");
    assert!(html.contains("chr7:117548628"), "{html}");
    assert!(html.contains("the TG on this copy is not known"), "{html}");
    // A hit without the note shows none.
    for report in reports(&clinvar(None)) {
        assert!(!report.contains("variable-penetrance"), "{report}");
    }
}

/// Step 06's neighbour note on the synthetic hit chr22:30000210 C>T
/// (SYNTH2) with a called C>G one base away in the same gene; the same
/// hit and neighbour as the og-clinvar, og-facts and og-live regressions.
const NEIGHBOUR: &str = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted";

#[test]
fn a_called_neighbour_qualifies_the_hit_in_both_reports() {
    // Plain hit: combined_allele is ".", so the static tables must read `neighbour`.
    let [text, html] = reports(&format!(
        r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
            "count": 1, "by_stars": {{"4": 0, "3": 0, "2": 0, "1": 1, "0": 0}},
            "hits": [{{"chrom": "chr22", "pos": 30000210, "ref": "C", "alt": "T", "genotype": "het",
              "gene": "SYNTH2", "significance": "Pathogenic",
              "review_status": "criteria provided, single submitter", "stars": 1,
              "combined_allele": ".", "neighbour": "{NEIGHBOUR}"}}]}}}}"#
    ));
    assert_eq!(text.matches(NEIGHBOUR).count(), 1, "{text}");
    let escaped = NEIGHBOUR.replace('>', "&gt;").replace('\'', "&#x27;");
    assert_eq!(
        html.matches(&format!("<td>{escaped}</td>")).count(),
        1,
        "{html}"
    );
}

#[test]
fn joined_and_part_hits_show_combined_allele_and_third_neighbour_once() {
    let joined_note = "combined allele of chr22:30000401 C>T + chr22:30000403 G>C; unphased, so the parts may sit on different haplotypes";
    let part_note = "part of a combined allele: chr22:30000401 CAG>TAC; unphased, so the parts may sit on different haplotypes";
    let [text, html] = reports(&format!(
        r#""clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
            "count": 2, "by_stars": {{"4": 0, "3": 0, "2": 0, "1": 2, "0": 0}},
            "hits": [
              {{"chrom": "chr22", "pos": 30000401, "ref": "CAG", "alt": "TAC", "genotype": "het",
                "gene": "SYNTH2", "significance": "Pathogenic",
                "review_status": "criteria provided, single submitter", "stars": 1,
                "combined_allele": "{joined_note}", "neighbour": "{NEIGHBOUR}"}},
              {{"chrom": "chr22", "pos": 30000401, "ref": "C", "alt": "T", "genotype": "het",
                "gene": "SYNTH2", "significance": "Pathogenic",
                "review_status": "criteria provided, single submitter", "stars": 1,
                "combined_allele": "{part_note}", "neighbour": "{NEIGHBOUR}"}}
            ]}}}}"#
    ));
    assert!(
        text.contains(&format!("{joined_note}; {NEIGHBOUR}")),
        "{text}"
    );
    assert!(
        text.contains(&format!("{part_note}; {NEIGHBOUR}")),
        "{text}"
    );
    let esc = |s: &str| s.replace('>', "&gt;").replace('\'', "&#x27;");
    assert!(
        html.contains(&esc(&format!("{joined_note}; {NEIGHBOUR}"))),
        "{html}"
    );
    assert!(
        html.contains(&esc(&format!("{part_note}; {NEIGHBOUR}"))),
        "{html}"
    );
}
