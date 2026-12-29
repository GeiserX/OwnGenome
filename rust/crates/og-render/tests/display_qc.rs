use og_render::model::Summary;
use og_render::{html, text};

fn reports(fields: &str, sections: &str) -> [String; 2] {
    let summary = Summary::parse(&format!(
        r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
            "run": {{"started_utc": null, "declared_sex": "male"}},
            "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
            "sections": {{{sections}}}{fields}}}"#
    ))
    .unwrap();
    [
        text::report(&summary).unwrap(),
        html::report(&summary).unwrap(),
    ]
}

#[test]
fn identity_uncertainty_qualifies_a_possible_match() {
    let [text, html] = reports(
        "",
        r#""sample_qc": {"state": "ok", "data": {
            "identity": "uncertain", "identity_reason": "only 300 shared sites",
            "same_person_as": "S2 (0.99)"}}"#,
    );
    assert!(text.contains("Sample identity: uncertain (only 300 shared sites)"));
    assert!(html.contains(r#"class="badge badge-yellow">uncertain (only 300 shared sites)<"#));
    assert!(html.contains(r#"class="badge badge-yellow">S2 (0.99)<"#));
    for report in [text, html] {
        assert!(report.contains("Possible match to"));
        assert!(report.contains("S2 (0.99)"));
        assert!(!report.contains("Genetic match with"));
        assert!(!report.contains("an identical twin"));
    }
    for report in reports(
        "",
        r#""sample_qc": {"state": "ok", "data": {
            "identity": "checked", "same_person_as": "S2 (0.99)"}}"#,
    ) {
        assert!(!report.contains("Sample identity"));
        assert!(report.contains("Genetic match with"));
        assert!(report.contains("S2 (0.99) (a duplicate, a sample swap or an identical twin)"));
        assert!(!report.contains("The same person as"));
    }
}

#[test]
fn contamination_uncertainty_qualifies_the_estimate() {
    let [text, html] = reports(
        "",
        r#""sample_qc": {"state": "ok", "data": {
          "contamination": "ok", "freemix": "0.0020", "freemix_warn_above": "0.03",
          "contamination_confidence": "uncertain",
          "contamination_confidence_reason": "FREEMIX rests on 300 markers & needs more"}}"#,
    );
    // The uncertain estimate keeps its reason and, being low, the caveat
    // that a relative's DNA reads lower than it is.
    assert!(text.contains(
        "uncertain (FREEMIX 0.0020): FREEMIX rests on 300 markers & needs more; a relative's DNA reads lower than it is"
    ), "{text}");
    assert!(html.contains(
        r#"class="badge badge-yellow">uncertain (FREEMIX 0.0020): FREEMIX rests on 300 markers &amp; needs more; a relative&#x27;s DNA reads lower than it is<"#
    ), "{html}");
    for report in [text, html] {
        assert!(!report.contains("warning above 0.03"));
    }
    let [text, html] = reports(
        "",
        r#""sample_qc": {"state": "ok", "data": {
          "contamination": "ok", "freemix": "0.0020", "freemix_warn_above": "0.03"}}"#,
    );
    // A FREEMIX under the threshold says a relative's DNA would read low in text.
    assert!(
        text.contains("0.0020 (warning above 0.03; a relative's DNA reads lower than it is)"),
        "{text}"
    );
    assert!(!text.contains("uncertain (FREEMIX"));
    // A FREEMIX under the threshold says a relative's DNA would read low in HTML.
    let html_unescaped = html.replace("&#x27;", "'");
    assert!(
        html_unescaped
            .contains("0.0020 (warning above 0.03; a relative's DNA reads lower than it is)"),
        "{html_unescaped}"
    );
    assert!(!html.contains("uncertain (FREEMIX"));
}

#[test]
fn contamination_warning_precedes_uncertainty() {
    let [text, html] = reports(
        "",
        r#""sample_qc": {"state": "ok", "data": {
          "contamination": "warn", "freemix": "0.0930", "freemix_warn_above": "0.03",
          "contamination_confidence": "uncertain",
          "contamination_confidence_reason": "FREEMIX rests on 300 markers"}}"#,
    );
    let warning = "0.0930 (above 0.03: possible contamination, see docs/33-sample-qc.md). The estimate is uncertain: FREEMIX rests on 300 markers";
    assert!(text.contains(warning));
    assert!(html.contains(&format!(r#"class="badge badge-yellow">{warning}<"#)));
}

#[test]
fn a_skipped_marker_check_names_its_rule_not_a_wrong_count() {
    // 6,000 of 100,000 markers: above 1,000 but not above a tenth of the
    // panel, so VerifyBamID2 skipped its check
    let reason = "VerifyBamID2 skipped its marker check: its first run kept 6000 markers, too few for that check (more than 1,000 and more than a tenth of the panel), so FREEMIX is a rough estimate";
    let [text, html] = reports(
        "",
        &format!(
            r#""sample_qc": {{"state": "ok", "data": {{
          "contamination": "warn", "freemix": "0.0930", "freemix_warn_above": "0.03",
          "verifybamid2_marker_check": "skipped", "verifybamid2_markers": "6000",
          "panel_markers": "100000", "contamination_confidence": "uncertain",
          "contamination_confidence_reason": "{reason}"}}}}"#
        ),
    );
    let few = "; too few panel markers had reads for VerifyBamID2's marker check (it needs more than 1,000 and more than a tenth of the panel), so VerifyBamID2 ran without it";
    let few_html = few.replace('\'', "&#x27;");
    for (report, few) in [(text, few), (html, few_html.as_str())] {
        assert!(!report.contains("fewer than 1,000"), "{report}");
        assert!(report.contains(few), "{report}");
        assert!(report.contains("kept 6000 markers"), "{report}");
    }
}

#[test]
fn selected_steps_show_the_reason_the_summary_records() {
    let sections = r#"
        "carrier": {"title": "Carrier screen <A & B>", "state": "missing",
          "note": "selected, no result: --tools named carrier & step 41a wrote nothing"},
        "roh": {"title": "Runs of homozygosity", "state": "failed",
          "note": "step 11 failed"}"#;
    let [text, html] = reports(r#", "selected_no_result": ["carrier"]"#, sections);
    let reason = "Carrier screen <A & B>: selected, no result: --tools named carrier & step 41a wrote nothing";
    let escaped = "Carrier screen &lt;A &amp; B&gt;: selected, no result: --tools named carrier &amp; step 41a wrote nothing";
    assert!(text.contains(reason));
    assert!(html.contains(escaped));
    let [text, html] = reports("", sections);
    assert!(!text.contains(reason));
    assert!(!html.contains(escaped));
}

#[test]
fn coverage_marks_use_the_scope_of_each_section() {
    let sections = r#"
        "callability": {"title": "Callability", "state": "ok",
          "partial": "partial: covers 2 of 22 autosomes"},
        "prs": {"title": "Polygenic risk scores", "state": "stale",
          "partial": "partial: not known, from an earlier run"},
        "ancestry_fine": {"title": "Fine-grained ancestry", "state": "ok",
          "partial": "partial: limited to the run's intervals (chr20:1-9)"},
        "telomere": {"title": "Telomere content", "state": "ok",
          "partial": "partial: covers 2 of 22 autosomes"},
        "roh": {"title": "Runs of homozygosity", "state": "ok",
          "partial": "partial: covers 2 of 22 autosomes"},
        "archaic": {"title": "Archaic ancestry", "state": "ok",
          "partial": "partial: covers 2 of 22 autosomes"},
        "variants": {"title": "Variant calling", "state": "ok"}"#;
    let [text, html] = reports(
        r#", "scope": {"partial": true, "mark": "partial: covers 2 of 22 autosomes"}"#,
        sections,
    );
    for report in [&text, &html] {
        for title in [
            "Callability",
            "Telomere content",
            "Runs of homozygosity",
            "Archaic ancestry",
        ] {
            assert!(report.contains(&format!("{title}: partial: covers 2 of 22 autosomes")));
        }
        assert!(report.contains("Polygenic risk scores: partial: not known, from an earlier run"));
        assert!(!report.contains("Variant calling: partial:"));
    }
    assert!(
        text.contains("Fine-grained ancestry: partial: limited to the run's intervals (chr20:1-9)")
    );
    assert!(html.contains(
        "Fine-grained ancestry: partial: limited to the run&#x27;s intervals (chr20:1-9)"
    ));
}

#[test]
fn partial_scope_is_visible_inside_the_prs_section() {
    let [text, html] = reports(
        "",
        r#""prs": {"title": "Polygenic risk scores", "state": "stale",
          "partial": "partial: not known, from an earlier run",
          "data": {"scores": [], "adjusted": true}}"#,
    );
    let prs_head = "## Polygenic Risk Scores\n---\n  [partial: not known, from an earlier run]\n";
    let prs_card = html.split_once(r#"id="prs">"#).unwrap().1;
    let prs_card = prs_card.split_once("</section>").unwrap().0;
    let marked =
        prs_card.contains(r#"<div class="stale">partial: not known, from an earlier run</div>"#);
    assert_eq!((text.contains(prs_head), marked), (true, true));
}

#[test]
fn callability_zero_counts_are_gray_never_green() {
    let callability = |not_read: &str, owned: &str| {
        format!(
            r#""callability": {{"title": "Callability", "state": "ok", "data": {{
              "read": 1572, "catalog_genes": 1572, "min_share": 0.9, "min_depth": 10,
              "min_mapq": 20, "exons_checked": 0,
              "not_read": [{not_read}], "not_read_owned": [{owned}]}}}}"#
        )
    };
    let owned_ran = r#"{"gene": "GENEB", "share": 0.5, "owner": "step B", "owner_status": "ran",
        "status": "not read"}"#;
    let [_, html] = reports("", &callability("", owned_ran));
    let card = &html[html
        .find("Genes This Genome Could Not Read Reliably")
        .unwrap()..];
    assert!(card.contains(
        r#"Not read, no other caller</span><span class="value"><span class="badge badge-gray">0<"#
    ));
    assert!(card.contains(
        r#"Not read, their own step gave no result</span><span class="value"><span class="badge badge-gray">0<"#
    ));
    assert!(!html.contains(r#"badge-green">0<"#));
    let [_, html] = reports(
        "",
        &callability(
            r#"{"gene": "GENEA", "share": 0.37, "status": "not read"}"#,
            owned_ran,
        ),
    );
    assert!(html.contains(
        r#"Not read, no other caller</span><span class="value"><span class="badge badge-red">1<"#
    ));
}

#[test]
fn the_loss_of_y_range_says_it_is_within_sample_spread() {
    let section = |floor: &str| {
        format!(
            r#""mosaic_sex_loss": {{"state": "ok", "data": {{
            "chrom": "chrY", "call": "detected", "reason": "the low end of the 95% range is above 10%",
            "depth_ratio": 0.351, "depth_ratio_expected": "0.5", "loss_depth": 0.298,
            "loss_depth_low": 0.291, "loss_depth_high": 0.306, "loss_af": null{floor}}}}}"#
        )
    };
    for report in reports("", &section(r#", "floor": 0.1"#)) {
        assert!(
            report.contains(
                "(95% range 29.1% to 30.6% from the spread within this sample; the 10.0% floor \
                 allows for depth bias between libraries)"
            ),
            "{report}"
        );
    }
    // A summary without the floor still says where the range comes from.
    for report in reports("", &section("")) {
        assert!(
            report.contains("(95% range 29.1% to 30.6% from the spread within this sample)"),
            "{report}"
        );
    }
}

#[test]
fn a_chip_or_vendor_vcf_is_not_shown_as_deepvariant_calls() {
    let chip = r#""variants": {"title": "Variant calling", "state": "ok", "data": {
        "total": 600000, "pass": 0, "snps": 190000, "indels": 1000,
        "source": "array", "variant_genotypes": 200000, "filtered": false}}"#;
    let [text, html] = reports("", chip);
    for report in [&text, &html] {
        assert!(!report.contains("DeepVariant"), "{report}");
        assert!(!report.contains("PASS variants"), "{report}");
        assert!(!report.contains("PASS records"), "{report}");
        assert!(
            report.contains("Input genotypes (genotyping array)"),
            "{report}"
        );
        assert!(
            report.contains("not calls this pipeline made from"),
            "{report}"
        );
    }
    assert!(text.contains("  Records in the file: 600000\n  Non-reference genotypes: 200000\n"));
    let vendor = r#""variants": {"title": "Variant calling", "state": "ok", "data": {
        "total": 4000000, "pass": 3900000, "snps": 3500000, "indels": 500000,
        "source": "vendor_vcf", "variant_genotypes": 4000000, "filtered": true}}"#;
    let [text, html] = reports("", vendor);
    for report in [&text, &html] {
        assert!(!report.contains("DeepVariant"), "{report}");
        assert!(report.contains("Input genotypes (vendor VCF)"), "{report}");
        assert!(report.contains("PASS records"), "{report}");
    }
    // A file without genotypes is not said to have any.
    let sites = vendor.replace(r#""source""#, r#""pass_alt_gt": null, "source""#);
    let [text, html] = reports("", &sites);
    for report in [&text, &html] {
        assert!(!report.contains("Non-reference genotypes"), "{report}");
        assert!(
            report.contains("Sites with an ALT allele (the file has no genotypes)"),
            "{report}"
        );
    }
    // Step 03's own calls are shown as before.
    let calls = r#""variants": {"title": "Variant calling", "state": "ok", "data": {
        "total": 4800000, "pass": 4700000, "snps": 4000000, "indels": 800000}}"#;
    let [text, html] = reports("", calls);
    assert!(text.contains("Variant Calling (DeepVariant)"));
    assert!(text.contains("  PASS records: 4700000"));
    assert!(html.contains("The record counts hold every record of the caller"));
    assert!(!html.contains("Input genotypes"));
}

#[test]
fn an_array_run_marks_its_screens_and_says_what_was_not_typed() {
    let mark = "partial: genotyping array, only its preselected sites were typed";
    let untyped = "Variants at positions the genotyping array does not type: only the array's \
preselected sites were tested, so a missing finding is not a negative result";
    let summary = Summary::parse(&format!(
        r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
            "run": {{"started_utc": null, "declared_sex": "male"}},
            "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": ["{untyped}"],
            "sections": {{"clinvar": {{"title": "ClinVar screen", "state": "ok", "partial": "{mark}"}},
              "carrier": {{"title": "Carrier screen", "state": "ok", "partial": "{mark}"}}}},
            "scope": {{"partial": true, "mark": "{mark}"}}}}"#
    ))
    .unwrap();
    let text = text::report(&summary).unwrap();
    let html = html::report(&summary).unwrap();
    for title in ["ClinVar screen", "Carrier screen"] {
        assert!(text.contains(&format!("{title}: {mark}")), "{text}");
        assert!(html.contains(&format!("{title}: {mark}")), "{title}");
    }
    assert!(text.contains(untyped), "{text}");
    assert!(
        html.contains(&untyped.replace('\'', "&#x27;")),
        "the HTML report lists the untyped positions"
    );
}

#[test]
fn a_loss_withheld_for_contamination_gives_its_numbers_only_as_shifts() {
    let why = "inconclusive: the estimates put a loss of the Y above 10%, but possible contamination (FREEMIX 0.1200), and DNA from another person shifts sex-chromosome depth and allele fractions the same way";
    let [text, html] = reports(
        "",
        &format!(
            r#""mosaic_sex_loss": {{"state": "ok", "data": {{
              "call": "not_estimated", "chrom": "chrY", "reason": "{why}",
              "depth_ratio": 0.35, "depth_ratio_expected": 0.5,
              "loss_depth": 0.3, "loss_depth_low": 0.25, "loss_depth_high": 0.35}}}}"#
        ),
    );
    assert!(
        text.contains(&format!("  chrY: not estimated ({why})")),
        "{text}"
    );
    for report in [&text, &html] {
        assert!(
            report.contains("possible contamination (FREEMIX 0.1200)"),
            "{report}"
        );
        assert!(
            report.contains("From depth, if it is a loss of the Y: share of the cells 30.0%"),
            "{report}"
        );
        assert!(!report.contains("share of the cells that lost"), "{report}");
    }
}

#[test]
fn a_regional_chrx_change_is_not_shown_as_a_whole_x_loss() {
    let why = "chrX allele fractions moved in part of the chromosome, not along all of it";
    let [text, html] = reports(
        "",
        &format!(
            r#""mosaic_sex_loss": {{"state": "ok", "data": {{
              "call": "regional", "chrom": "chrX", "reason": "{why}",
              "depth_ratio": "0.988", "depth_ratio_expected": "1.0", "x_het_sites": "9000"}}}}"#
        ),
    );
    assert!(
        text.contains(&format!(
            "  chrX: regional shift in chrX (does not show a whole-X loss) ({why})"
        )),
        "{text}"
    );
    assert!(
        html.contains(
            r#"class="badge badge-yellow">regional shift in chrX (does not show a whole-X loss)<"#
        ),
        "{html}"
    );
    for report in [text, html] {
        assert!(!report.contains("share of the cells that lost"), "{report}");
    }
}

#[test]
fn a_chrx_change_of_unknown_extent_gives_its_shares_only_as_a_whole_x_loss() {
    let why = "chrX depth, pooled, read a loss above 10%, but its stretches do not show that it runs along all of chrX";
    let [text, html] = reports(
        "",
        &format!(
            r#""mosaic_sex_loss": {{"state": "ok", "data": {{
              "call": "extent_unresolved", "chrom": "chrX", "reason": "{why}",
              "depth_ratio": 0.85, "depth_ratio_expected": 1.0, "x_het_sites": 3000,
              "loss_depth": 0.3, "loss_depth_low": 0.25, "loss_depth_high": 0.35,
              "loss_af": 0.3, "loss_af_low": 0.22, "loss_af_high": 0.38}}}}"#
        ),
    );
    assert!(
        text.contains(&format!(
            "  chrX: a chrX change whose extent is not known ({why})"
        )),
        "{text}"
    );
    assert!(
        html.contains(r#"class="badge badge-yellow">a chrX change whose extent is not known<"#),
        "{html}"
    );
    for report in [&text, &html] {
        assert!(
            report.contains("From depth, if it is a loss of one X: share of the cells 30.0%"),
            "{report}"
        );
        assert!(
            report.contains(
                "at 3000 heterozygous sites, if it is a loss of one X: 30.0% if one X was lost"
            ),
            "{report}"
        );
        assert!(!report.contains("share of the cells that lost"), "{report}");
    }
}
