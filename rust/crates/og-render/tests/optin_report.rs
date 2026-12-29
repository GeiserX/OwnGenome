//! The opt-in step sections in both reports: CHIP, viral DNA, MEI, MoChA,
//! VNtyper, Locityper, Exomiser, telomere content and runs of homozygosity,
//! plus the SV caller and cDNA scan blocks other sections compose. Moved
//! from the report checks of
//! tests/test_{chip,viral,mei,mocha,vntyper,locityper,exomiser}_report.py;
//! the byte-for-byte match with render_report.py is the `m-optin-*`
//! report-render parity cases (tests/parity/cases.tsv).
//!
//! The section data is what `og summary collect` writes for the tool tables
//! of each step (og-summary's `tests/optin_summary.rs`).

use og_render::model::{Inline, Line, Summary};
use og_render::notes::{CHIP_NOTE, MCA_NOTE, VIRAL_NOTE};
use og_render::sections::{cdna_scan, chip, exomiser, mei, mocha, sv_callers, viral};
use og_render::{html, text};

/// A summary with the base sections and `sections`, each
/// `(key, title, step, state, data)` with `data` a JSON object.
fn summary(sections: &[(&str, &str, &str, &str, &str)], extra: &str) -> String {
    let mut s = String::new();
    for (key, title, step, state, data) in sections {
        s += &format!(
            r#", "{key}": {{"title": "{title}", "state": "{state}", "step": "{step}", "source": "{key}/S1_{key}.tsv",
             "file_date": "2026-11-06 11:00:00", "note": null, "data": {data}}}"#
        );
    }
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": "2026-11-06 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "coverage": {{"title": "Coverage (mosdepth)", "state": "ok", "step": "16b", "source": "qc/S1.mosdepth.summary.txt",
               "file_date": "2026-11-06 11:00:00", "note": null, "data": {{"mean_depth": 31.25}}}}{s}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": ["MUC1 VNTR frameshifts (ADTKD-MUC1): step 52 (VNtyper, opt-in) gave no reading; no standard caller sees them"]{extra}
}}"#
    )
}

fn parse(json: &str) -> Summary {
    Summary::parse(json).expect("a summary")
}

fn both(json: &str) -> (String, String) {
    let s = parse(json);
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

/// The frame of section `sid` in the HTML report, empty when it has none.
fn frame_of<'a>(page: &'a str, sid: &str) -> &'a str {
    let open = format!("id=\"{sid}\">");
    page.split_once(&open).map_or("", |(_, rest)| {
        rest.split("</section>").next().unwrap_or("")
    })
}

// --- step 49, CHIP ------------------------------------------------------------------

const CHIP_CALL: &str = r#"{"calls": [{"gene": "DNMT3A", "protein_change": "R882H", "vaf": "0.130", "alt_reads": "6",
  "depth": "46", "note": "hotspot R882", "status": "chip"}], "other": 0, "median_depth": 30.0,
  "median_limit": 0.137, "not_covered": ["JAK2"]}"#;

fn chip_summary(data: &str) -> String {
    summary(
        &[("chip", "Clonal haematopoiesis (CHIP)", "49", "ok", data)],
        "",
    )
}

/// The planted check of this package: the limit sentence, word for word.
#[test]
fn the_chip_limit_sentence() {
    let s = parse(&chip_summary(CHIP_CALL));
    let lines = chip::lines(&s.section("chip"), "S").unwrap();
    let want = "Read-support limit: in the median CHIP gene, a clone of VAF about 14% or more shows at \
         least 3 reads with the change 8 times in 10, averaged over the gene's coding bases and \
         splice sites (CDS plus 10 bp), each at its own depth (median gene depth 30x); the \
         caller and its filters find fewer. CHIP starts at a \
         VAF of 2%: smaller clones are likely missed, so no call does not rule one out.";
    assert!(lines.iter().any(|l| l == want), "{lines:?}");
    let none = parse(&chip_summary(
        r#"{"calls": [], "median_depth": null, "median_limit": null, "not_covered": []}"#,
    ));
    let lines = chip::lines(&none.section("chip"), "S").unwrap();
    let want = "No CHIP gene has the depth to find a clone: no result either way.";
    assert!(lines.iter().any(|l| l == want), "{lines:?}");
}

/// A summary with the hotspot column but no share: the limit sentence says
/// which bases it is averaged over for a gene counted only at its hotspots.
#[test]
fn the_chip_limit_without_shares_names_the_hotspot_bases() {
    let data = r#"{"calls": [], "other": 0, "median_depth": 30.0, "median_limit": 0.14,
      "genes": [{"gene": "JAK2", "assessable_fraction": ".", "hotspot_depth": "V617F:30"}], "not_covered": []}"#;
    let s = parse(&chip_summary(data));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    let want = "averaged over the gene's assessed bases (its coding bases and splice sites, CDS plus 10 bp, or its hotspot codons' bases for a gene counted only at its hotspots), each at its own depth (median gene depth 30x)";
    assert!(lines.contains(want), "{lines}");
}

/// With the shares, the limit and the share line name the splice sites the
/// counted bases include.
#[test]
fn the_chip_shares_name_the_splice_sites() {
    let data = r#"{"calls": [], "other": 0, "median_depth": 30.0, "median_limit": 0.14,
      "genes": [{"gene": "DNMT3A", "assessable_fraction": "0.985"}], "not_covered": []}"#;
    let s = parse(&chip_summary(data));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    for want in [
        "calculated from the depth at each coding base and splice site (CDS plus 10 bp; median gene depth 30x)",
        "Share of each gene's coding bases and splice sites (CDS plus 10 bp) assessable at the stated VAF: DNMT3A",
    ] {
        assert!(lines.contains(want), "{want} not in {lines}");
    }
}

#[test]
fn the_chip_lines_show_the_call_the_limit_and_the_uncovered_gene() {
    let s = parse(&chip_summary(CHIP_CALL));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    for want in [
        "DNMT3A R882H: VAF 0.130 (6 of 46 reads)",
        "about 14% or more",
        "JAK2",
    ] {
        assert!(lines.contains(want), "{want} not in {lines}");
    }
    let s = parse(&chip_summary(r#"{"calls": [], "median_limit": null}"#));
    assert!(
        chip::lines(&s.section("chip"), "S1")
            .unwrap()
            .iter()
            .any(|l| l == "No CHIP call.")
    );
    let (txt, page) = both(&chip_summary(CHIP_CALL));
    assert!(txt.contains("## Clonal Haematopoiesis (CHIP, step 49)") && txt.contains(CHIP_NOTE));
    assert!(frame_of(&page, "chip").contains("<h2>Clonal Haematopoiesis (CHIP)</h2>"));
}

#[test]
fn high_fraction_codon_hotspot_qualifies_the_negative_result_in_both_reports() {
    let data = r#"{"calls": [], "other": 0, "median_depth": 39.0, "median_limit": 0.11,
        "high_fraction_hotspots": [{"gene":"DNMT3A","protein_change":"R882H",
        "vaf":"0.480","alt_reads":"19","depth":"39","filter":"PASS",
        "note":"hotspot R882, origin unresolved"}], "not_covered":[]}"#;
    let (txt, page) = both(&chip_summary(data));
    for report in [txt.as_str(), frame_of(&page, "chip")] {
        assert!(!report.contains("No CHIP call."), "{report}");
        for term in [
            "outside the CHIP count",
            "DNMT3A R882H: VAF 0.480",
            "19 of 39 reads",
            "FILTER PASS",
            "origin unresolved",
        ] {
            assert!(report.contains(term), "{term}: {report}");
        }
    }
}

/// A call with no gene-wide limit: before, the line under the call said
/// "no result either way", as if the run had found nothing to read.
#[test]
fn red_first_a_chip_call_without_a_limit_still_stands() {
    let data = r#"{"calls": [{"gene": "JAK2", "protein_change": "V617F", "vaf": "0.300",
      "alt_reads": "3", "depth": "10", "note": "hotspot V617F", "status": "chip"}],
      "other": 0, "median_depth": null, "median_limit": null, "not_covered": ["DNMT3A", "JAK2"]}"#;
    let s = parse(&chip_summary(data));
    let want = "No CHIP gene has the depth for a gene-wide read-support limit. The call above still stands for review, but the rest of the screen has no result either way.";
    let lines = chip::lines(&s.section("chip"), "S1").unwrap();
    assert!(lines[0].starts_with("JAK2 V617F: VAF 0.300"), "{lines:?}");
    // lines[1] says which Mutect2 filters the run had.
    assert_eq!(lines[2], want, "{lines:?}");
    let (txt, page) = both(&chip_summary(data));
    for report in [txt.as_str(), frame_of(&page, "chip")] {
        assert!(report.contains("still stands for review"), "{report}");
        assert!(!report.contains("depth to find a clone"), "{report}");
    }
}

#[test]
fn a_chip_call_says_which_filters_mutect2_ran_without() {
    let with = |filters: &str| CHIP_CALL.replacen('{', &format!("{{{filters}"), 1);
    // A run without a panel of normals names it, in both reports.
    let (txt, page) = both(&chip_summary(&with(
        r#""filters": "gnomad,contamination", "#,
    )));
    let want = "Mutect2 ran without a panel of normals (a recurring sequencing artefact is not removed). scripts/setup.sh --somatic-data installs it.";
    assert!(txt.contains(want), "{txt}");
    assert!(frame_of(&page, "chip").contains(&want.replace('\'', "&#x27;")));
    let s = parse(&chip_summary(&with(r#""filters": "none", "#)));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    for want in [
        "Mutect2 ran without gnomAD's germline resource (an inherited variant can pass as a clone); without a panel of normals",
        "; without the contamination estimate (another person's DNA in the sample can pass as a small clone). scripts/setup.sh --somatic-data installs them.",
    ] {
        assert!(lines.contains(want), "{want} not in {lines}");
    }
    // The estimate without gnomAD changes few calls: its caveat stays.
    let unweighed = "Without gnomAD the contamination estimate removes few calls, so another person's DNA in the sample can still pass as a small clone.";
    assert!(!lines.contains(unweighed), "{lines}");
    let s = parse(&chip_summary(&with(r#""filters": "pon,contamination", "#)));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    assert!(lines.contains(unweighed), "{lines}");
    assert!(
        !lines.contains("without the contamination estimate"),
        "{lines}"
    );
    // All three: nothing to say.
    let s = parse(&chip_summary(&with(
        r#""filters": "gnomad,pon,contamination", "#,
    )));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    assert!(!lines.contains("Mutect2 ran without") && !lines.contains("does not record"));
    assert!(!lines.contains("another person's DNA"), "{lines}");
    // A summary that does not say, beside a call.
    let s = parse(&chip_summary(CHIP_CALL));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    assert!(lines.contains("This run does not record whether Mutect2 had gnomAD's germline resource, a panel of normals and the contamination estimate"), "{lines}");
    // No call: a missing filter adds calls and never hides one.
    let s = parse(&chip_summary(
        r#"{"calls": [], "median_limit": null, "filters": "none"}"#,
    ));
    let lines = chip::lines(&s.section("chip"), "S1").unwrap().join("\n");
    assert!(!lines.contains("Mutect2 ran without"), "{lines}");
}

// --- step 47, viral -----------------------------------------------------------------

fn viral_summary(data: &str) -> String {
    summary(&[("viral", "Viral DNA (step 47)", "47", "ok", data)], "")
}

/// The viral note says what the read thresholds count: single reads, so both
/// reads of one paired DNA fragment count and 10 counted reads can be 5
/// fragments.
#[test]
fn the_viral_note_says_both_reads_of_a_fragment_count() {
    let data = r#"{"hhv6": "not found", "human_depth": "30.00", "genomes": 5, "found": []}"#;
    let s = parse(&viral_summary(data));
    let note = viral::lines(&s.section("viral")).unwrap().pop().unwrap();
    assert_eq!(note, VIRAL_NOTE);
    assert!(
        note.contains("both reads of one DNA fragment can count"),
        "{note}"
    );
    assert!(
        note.contains("10 counted reads can be 5 fragments"),
        "{note}"
    );
}

#[test]
fn the_viral_lines() {
    let data = r#"{"hhv6": "inherited integrated HHV-6B likely", "human_depth": "30.00", "genomes": 5, "found": [
      {"virus": "HHV-6B", "call": "inherited integrated HHV-6 likely", "reads": "400", "breadth": "1.0000",
       "relative_depth": "0.500", "copies_per_cell": "1.0000"}]}"#;
    let s = parse(&viral_summary(data));
    let lines = viral::lines(&s.section("viral")).unwrap();
    assert_eq!(lines[0], "HHV-6: inherited integrated HHV-6B likely");
    assert_eq!(lines.last().unwrap(), VIRAL_NOTE);
    let (_, page) = both(&viral_summary(data));
    assert!(frame_of(&page, "viral").contains("HHV-6B"));
    // Per cell only for an integration; other DNA is a depth ratio per
    // diploid genome, and the table says so.
    assert_eq!(
        lines[1],
        "HHV-6B: inherited integrated HHV-6 likely (400 reads, 100% of the genome, 1.0000 copies per cell)"
    );
    let found = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 5, "found": [
      {"virus": "Human gammaherpesvirus 4", "call": "viral DNA found", "reads": "300", "breadth": "0.9000",
       "relative_depth": "0.010", "copies_per_cell": "0.0200"}]}"#;
    let s = parse(&viral_summary(found));
    assert_eq!(
        viral::lines(&s.section("viral")).unwrap()[1],
        "Human gammaherpesvirus 4: viral DNA found (300 reads, 90% of the genome, 0.0200 copies per diploid genome, a depth ratio)"
    );
    let (_, page) = both(&viral_summary(found));
    assert!(
        frame_of(&page, "viral").contains("<th>Copies per diploid genome (depth ratio)</th>"),
        "{page}"
    );

    // No human depth: the line leaves out copies per cell.
    let nohuman = r#"{"hhv6": "not assessed (no human depth)", "human_depth": ".", "genomes": 5, "found": [
      {"virus": "Human gammaherpesvirus 4", "call": "viral DNA found", "reads": "30", "breadth": "1.0000",
       "relative_depth": ".", "copies_per_cell": "."}]}"#;
    let s = parse(&viral_summary(nohuman));
    assert_eq!(
        viral::lines(&s.section("viral")).unwrap()[1],
        "Human gammaherpesvirus 4: viral DNA found (30 reads, 100% of the genome)"
    );
    // A genome under ten reads is listed, never "No read".
    let below = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 5, "found": [
      {"virus": "Hepatitis C virus genotype 1", "call": "below threshold", "reads": "5", "breadth": "0.0544",
       "relative_depth": "0.000", "copies_per_cell": "0.0000"}]}"#;
    let s = parse(&viral_summary(below));
    assert!(
        !viral::lines(&s.section("viral"))
            .unwrap()
            .iter()
            .any(|l| l.starts_with("No read"))
    );
}

/// The mode-depth ratio measures an integrated HHV-6 genome. Another virus shows `.` there, never a 0.000
/// beside copies counted from its mean depth.
#[test]
fn the_viral_table_shows_the_mode_depth_ratio_for_hhv6_only() {
    let data = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 5, "found": [
      {"virus": "HHV-6B", "call": "below threshold", "reads": "40", "breadth": "0.9000",
       "relative_depth": "0.020", "copies_per_cell": "0.0400"},
      {"virus": "EBV", "call": "viral DNA found", "reads": "60", "breadth": "0.1200",
       "relative_depth": "0.000", "copies_per_cell": "0.0213"}]}"#;
    let (_, page) = both(&viral_summary(data));
    let card = frame_of(&page, "viral");
    assert!(
        card.contains("<th>Mode depth / human depth (HHV-6)</th>"),
        "{card}"
    );
    assert!(card.contains("<td>0.020</td>"), "{card}");
    assert!(card.contains("<td>0.0213</td>"), "{card}");
    assert!(!card.contains("<td>0.000</td>"), "{card}");
}

/// The note names the link with coronary heart disease beside the blood-cancer one.
#[test]
fn the_chip_note_names_the_coronary_heart_disease_link() {
    let (txt, page) = both(&chip_summary(CHIP_CALL));
    for out in [&txt, &page] {
        assert!(
            out.contains("CHIP also went with a higher risk of coronary heart disease")
                && out.contains("This screen does not measure that risk."),
            "{out}"
        );
    }
}

/// Red first: HHV-6 far above one copy per cell is not called inherited, and
/// both reports give its note (what it can be; inheritance not assessed).
#[test]
fn hhv6_above_the_inherited_level_shows_its_note() {
    let note = "Depth over the genome at 3.00 of the human depth, above the 1.30 an inherited integration explains.";
    let data = format!(
        r#"{{"hhv6": "HHV-6B DNA above the inherited level (inheritance not assessed)", "human_depth": "30.00", "genomes": 5, "found": [
      {{"virus": "HHV-6B", "call": "HHV-6 DNA above the inherited level", "reads": "4000", "breadth": "1.0000",
       "relative_depth": "3.000", "copies_per_cell": "6.0000", "note": "{note}"}}]}}"#
    );
    let s = parse(&viral_summary(&data));
    let lines = viral::lines(&s.section("viral")).unwrap();
    assert_eq!(
        lines[0],
        "HHV-6: HHV-6B DNA above the inherited level (inheritance not assessed)"
    );
    assert!(lines.contains(&format!("HHV-6B: {note}")), "{lines:?}");
    let (txt, page) = both(&viral_summary(&data));
    assert!(!txt.contains("inherited integrated"), "{txt}");
    assert!(frame_of(&page, "viral").contains("inheritance not assessed"));
    assert!(frame_of(&page, "viral").contains("above the 1.30 an inherited integration explains"));
}

/// Red first (#2153): HHV-6 above the inherited level whose reads all failed
/// the count keeps its row and its note in both reports; an ordinary genome
/// without reads stays out.
#[test]
fn hhv6_above_the_inherited_level_without_counted_reads_keeps_its_row() {
    let (lines, card) = viral_reports_of(
        "above-zero",
        &[
            (
                "HHV-6B",
                "NC_000898.1",
                "0",
                "HHV-6 DNA above the inherited level",
            ),
            ("EBV", "NC_007605.1", "0", "not found"),
        ],
    );
    assert!(
        lines.contains("HHV-6B: HHV-6 DNA above the inherited level (0 reads"),
        "{lines}"
    );
    assert!(
        card.contains("<td>HHV-6 DNA above the inherited level</td>"),
        "{card}"
    );
    for shown in [&lines, &card] {
        assert!(shown.contains("inheritance not assessed"), "{shown}");
        assert!(!shown.contains("EBV"), "{shown}");
        assert!(!shown.contains("No read met"), "{shown}");
    }
}

/// Follow-up 454: a BAM with no unplaced unmapped read had nothing to look
/// in, so the report says the genomes were not assessed, never that none
/// had a read, in both reports.
#[test]
fn no_unplaced_reads_is_not_assessed_not_no_read() {
    let na = r#"{"hhv6": "not assessed (the BAM has no unplaced unmapped reads)", "human_depth": "30.00",
      "genomes": 24, "found": []}"#;
    let (txt, page) = both(&viral_summary(na));
    assert!(
        txt.contains(
            "  Not assessed on any of the 24 viral genomes: the BAM has no unplaced unmapped reads to look in."
        ),
        "{txt}"
    );
    assert!(!txt.contains("No read on any"), "{txt}");
    let card = frame_of(&page, "viral");
    assert!(
        card.contains(
            "Not assessed on any viral genome: the BAM has no unplaced unmapped reads to look in."
        ),
        "{card}"
    );
    assert!(!card.contains("No read on any"), "{card}");
    // Control: with reads to look in and none counted, the line says no read
    // met the counting criteria. It does not say no read aligned: reads that
    // aligned but did not count leave no row in `found`.
    let none =
        r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 24, "found": []}"#;
    let (txt, page) = both(&viral_summary(none));
    let frame = frame_of(&page, "viral");
    assert!(
        txt.contains("No read met the counting criteria on any of the 24 viral genomes (mapping quality 20 or more, not low complexity, not a duplicate)."),
        "{txt}"
    );
    assert!(
        frame.contains("No read met the counting criteria on any viral genome (mapping quality 20 or more, not low complexity, not a duplicate)."),
        "{frame}"
    );
    assert!(!txt.contains("No read on any") && !frame.contains("No read on any"));
}

/// Both reports of a sample whose step 47 table holds `rows`: the text
/// report's viral lines and the HTML card, by way of `og summary collect`.
fn viral_reports_of(tag: &str, rows: &[(&str, &str, &str, &str)]) -> (String, String) {
    let root = std::env::temp_dir().join(format!("og-render-viral-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(root.join("S1/viral")).unwrap();
    std::fs::create_dir_all(root.join("assets")).unwrap();
    let mut table = "virus\taccession\tlength\treads\tbreadth\tmean_depth\tmode_depth\thuman_depth\trelative_depth\tcopies_per_cell\tcall\tnote\n".to_owned();
    for (virus, acc, reads, call) in rows {
        table += &format!(
            "{virus}\t{acc}\t2000\t{reads}\t0.5000\t0.000\t0\t30.00\t0.000\t.\t{call}\t.\n"
        );
    }
    std::fs::write(root.join("S1/viral/S1_viral.tsv"), table).unwrap();
    let collected = og_summary::collect::collect(&og_summary::collect::Input {
        sample: "S1".into(),
        sample_dir: root.join("S1").display().to_string(),
        declared_sex: None,
        assets: root.join("assets").display().to_string(),
        group: og_summary::collect::Group::C,
        tables: String::new(),
    })
    .unwrap()
    .to_json();
    std::fs::remove_dir_all(&root).unwrap();
    let mut data = &collected;
    for key in ["sections", "viral", "data"] {
        let pycompat::json::Value::Object(fields) = data else {
            panic!("no {key}")
        };
        data = &fields[key];
    }
    let json = viral_summary(&pycompat::json::dumps(data, &Default::default()).unwrap());
    let s = parse(&json);
    let lines = viral::lines(&s.section("viral")).unwrap().join("\n");
    let (txt, page) = both(&json);
    for line in lines.lines() {
        assert!(txt.contains(&format!("  {line}\n")), "{line} not in {txt}");
    }
    (lines, frame_of(&page, "viral").to_owned())
}

/// Three states, never merged, in both reports: looked for and not found;
/// not assessed, with each reason that holds (HHV-6 is not in the panel, the
/// BAM has no unplaced unmapped read); found.
#[test]
fn the_reports_tell_not_found_not_assessed_and_found_apart() {
    const NONE_COUNTED: &str = "No read met the counting criteria on any";
    const NOT_ASSESSED: &str = "Not assessed on any";
    const NO_READS: &str = "the BAM has no unplaced unmapped reads to look in.";
    let full = |call: &'static str| {
        vec![
            ("HHV-6A", "NC_001664.4", "0", call),
            ("HHV-6B", "NC_000898.1", "0", call),
            ("EBV", "NC_007605.1", "0", call),
        ]
    };
    let custom = |call: &'static str| vec![("EBV", "NC_007605.1", "0", call)];
    for (tag, rows, hhv6, assessed) in [
        ("full", full("not found"), "no integrated HHV-6", true),
        (
            "full-na",
            full("not assessed"),
            "not assessed (the BAM has no unplaced unmapped reads)",
            false,
        ),
        (
            "custom",
            custom("not found"),
            "not assessed (HHV-6 is not in the viral panel)",
            true,
        ),
        (
            "custom-na",
            custom("not assessed"),
            "not assessed (HHV-6 is not in the viral panel; the BAM has no unplaced unmapped reads)",
            false,
        ),
    ] {
        let (lines, card) = viral_reports_of(tag, &rows);
        for shown in [&lines, &card] {
            assert!(shown.contains(hhv6), "{tag}: {shown}");
            assert_eq!(shown.contains(NONE_COUNTED), assessed, "{tag}: {shown}");
            assert_eq!(shown.contains(NOT_ASSESSED), !assessed, "{tag}: {shown}");
            assert_eq!(shown.contains(NO_READS), !assessed, "{tag}: {shown}");
        }
    }
    // Found: the row is listed, with neither empty-result line. A BAM with no
    // unplaced read can still give one; the HHV-6 line keeps both reasons.
    for (tag, rest, hhv6) in [
        (
            "found",
            "not found",
            "not assessed (HHV-6 is not in the viral panel)",
        ),
        (
            "found-na",
            "not assessed",
            "not assessed (HHV-6 is not in the viral panel; the BAM has no unplaced unmapped reads)",
        ),
    ] {
        let rows = [
            ("EBV", "NC_007605.1", "300", "viral DNA found"),
            ("CMV", "NC_006273.2", "0", rest),
        ];
        let (lines, card) = viral_reports_of(tag, &rows);
        for shown in [&lines, &card] {
            assert!(shown.contains("viral DNA found"), "{tag}: {shown}");
            assert!(shown.contains(hhv6), "{tag}: {shown}");
            assert!(!shown.contains(NONE_COUNTED), "{tag}: {shown}");
            assert!(!shown.contains(NOT_ASSESSED), "{tag}: {shown}");
        }
    }
}

/// Consumer genomes are often made from saliva or a cheek swab, so the viral
/// caveat says that herpesvirus DNA can then come from the mouth and that
/// blood figures do not apply, on the text report and the HTML card.
#[test]
fn the_viral_caveat_names_oral_samples() {
    let data = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 24, "found": [
      {"virus": "Human betaherpesvirus 7", "call": "viral DNA found", "reads": "40", "breadth": "0.3000",
       "relative_depth": "0.010", "copies_per_cell": "0.0200"}]}"#;
    let want = "From saliva or a cheek swab, herpesvirus DNA can come from virus shed in the \
                mouth, common in healthy adults; figures from blood studies do not apply to such \
                a sample.";
    let (txt, page) = both(&viral_summary(data));
    assert!(txt.contains(want), "{txt}");
    assert!(frame_of(&page, "viral").contains(want));
}

// --- step 50, MEI -------------------------------------------------------------------

const MEI_DATA: &str = r#"{"calls": 2, "by_element": {"Alu": 1, "SVA": 1}, "sites": [
  {"gene": "FKTN", "element": "SVA", "condition": "Fukuyama congenital muscular dystrophy",
   "inheritance": "autosomal recessive", "status": "seen", "mean_depth": "30.0",
   "call": "chr9:105639660 SVA_F 1 copy PASS"},
  {"gene": "TAF1", "element": "SVA", "condition": "X-linked dystonia-parkinsonism", "inheritance": "X-linked",
   "status": "not seen", "mean_depth": "30.0", "call": "."}]}"#;

#[test]
fn the_mei_lines_and_card() {
    let json = summary(
        &[(
            "mei",
            "Mobile element insertions (MEGAnE)",
            "50",
            "ok",
            MEI_DATA,
        )],
        "",
    );
    let s = parse(&json);
    let lines = mei::lines(&s.section("mei")).unwrap();
    assert_eq!(lines[0], "Insertions called: 2 (Alu 1, SVA 1)");
    assert_eq!(
        lines[1],
        "FKTN SVA (Fukuyama congenital muscular dystrophy; autosomal recessive): nearby call (unconfirmed) (depth 30.0, chr9:105639660 SVA_F 1 copy PASS). One copy: a carrier state if confirmed, unless the other copy of the gene also has a disease-causing change. This check does not look for one."
    );
    // A site with no call gets no reading.
    assert!(lines[2].ends_with("(depth 30.0)"), "{}", lines[2]);
    assert_eq!(lines.last().unwrap(), mei::note());
    let (_, page) = both(&json);
    let card = frame_of(&page, "mei");
    assert!(page.contains("Mobile Element Insertions") && card.contains("SVA_F"));
    assert!(card.contains("<td>FKTN</td>"), "{card}");
    assert!(
        card.contains("<td>One copy: a carrier state if confirmed, unless"),
        "{card}"
    );
}

// --- step 51, MoChA -----------------------------------------------------------------

fn mocha_data(status: &str, message: &str, calls: &str) -> String {
    format!(
        r#"{{"status": "{status}", "message": "{message}", "depth": "30.0", "het_sites": "18000",
  "het_per_10mb": "3000", "chromosomes": "chr20", "floor_read": "0.020", "floor_min": "0.05", "floor": "0.050",
  "calls_mocha": "2", "calls_reported": "1", "phasing": "input", "not_reported": 1, "calls": [{calls}]}}"#
    )
}

const CNLOH: &str = r#"{"chrom": "chr20", "start": "60000", "end": "20000000", "length_mb": "19.94",
  "arms": "20p, to the p telomere", "type": "CN-LOH", "cell_fraction": "0.150", "n_hets": "6600",
  "lod_baf_phase": "900.0", "reported": "yes", "reason": "."}"#;

fn mosaic(data: &str) -> Vec<String> {
    let json = summary(
        &[(
            "mosaic",
            "Mosaic chromosomal alterations (MoChA)",
            "51",
            "ok",
            data,
        )],
        "",
    );
    mocha::lines(&parse(&json).section("mosaic")).unwrap()
}

#[test]
fn the_mocha_lines() {
    let lines = mosaic(&mocha_data("assessed", ".", CNLOH));
    assert!(
        lines[0].starts_with("Reported at a cell fraction of 0.050 or more at 30.0x"),
        "{}",
        lines[0]
    );
    assert_eq!(
        lines[1],
        "CN-LOH on 20p, to the p telomere, chr20:60000-20000000 (19.94 Mb): about 0.150 of the cells"
    );
    assert_eq!(lines.last().unwrap(), MCA_NOTE);
    let na = mosaic(&mocha_data(
        "not assessed",
        "phased BAF autocorrelation 0.0500 over 0.03",
        "",
    ));
    assert!(na[0].starts_with("Not assessed: phased BAF"), "{}", na[0]);
    let none = mosaic(&mocha_data("assessed", ".", ""));
    assert!(
        none[1].starts_with("No mosaic alteration reported"),
        "{}",
        none[1]
    );
}

#[test]
fn a_mocha_call_can_be_a_constitutional_mosaic_event() {
    let lines = mosaic(&mocha_data("assessed", ".", CNLOH));
    let note = lines.last().unwrap();
    assert_eq!(note, MCA_NOTE);
    assert!(
        note.contains("A mosaic event can also be constitutional, present since early development"),
        "{note}"
    );
    assert!(
        note.contains("MoChA's filter removes only part of these"),
        "{note}"
    );
    assert!(
        note.contains("one blood sample cannot tell when an event arose or which tissues carry it"),
        "{note}"
    );
}

/// An assessed sample with no event still names the near-clonal CN-LOH blind
/// spot: in nearly all of the cells a CN-LOH turns its heterozygous sites homozygous,
/// and the phased share counts only the sites still called heterozygous.
#[test]
fn a_mocha_negative_names_the_near_clonal_cnloh_blind_spot() {
    let none = mosaic(&mocha_data("assessed", ".", ""));
    let note = none.last().unwrap();
    assert_eq!(note, MCA_NOTE);
    assert!(
        note.contains("a CN-LOH carried by nearly all of the cells"),
        "{note}"
    );
    assert!(
        note.contains("heterozygous sites then look homozygous"),
        "{note}"
    );
    assert!(
        note.contains("only the sites still called heterozygous"),
        "{note}"
    );
}

// --- step 52, VNtyper ---------------------------------------------------------------

const MUC1: &str = "MUC1 VNTR frameshifts (ADTKD-MUC1): step 52 (VNtyper, opt-in) gave no reading; no standard caller sees them";

fn vntyper(status: &str) -> String {
    vntyper_with(status, "")
}

/// `extra` adds fields after the first one, each with its trailing comma.
fn vntyper_with(status: &str, extra: &str) -> String {
    let data = format!(
        r#"{{"status": "{status}", {extra}"confidence": "High_Precision*", "variant": "59dupC", "flag": "Not flagged",
  "alt_depth": "416", "region_depth": "7110", "depth_score": "0.0585", "vntr_mean_depth": "1075.32",
  "vntr_uncovered_pct": "0.00", "coverage_qc": "PASS",
  "sensitivity": "At 1075x the 100x-or-more band: 160 of 161 runs (99%).", "message": "m", "advice": "a"}}"#
    );
    summary(&[("vntyper", "MUC1 VNTR (VNtyper)", "52", "ok", &data)], "")
}

#[test]
fn the_vntyper_section_in_both_reports() {
    let (txt, page) = both(&vntyper("positive"));
    for want in [
        "## MUC1 VNTR Frameshifts (ADTKD-MUC1, VNtyper)",
        "Result: positive",
        "Candidate name: 59dupC (this VNtyper version gives no naming tier). A confirmation test should not rely on the exact name.",
        "Kestrel detection confidence: High_Precision* (estimated alternate-allele k-mer depth 416)",
        "160 of 161 runs",
    ] {
        assert!(txt.contains(want), "{want} not in {txt}");
    }
    assert!(!txt.contains("Variant: 59dupC"), "{txt}");
    let tier_b = r#""naming_tier": "B", "naming_flags": "motif-context-diverges;position-ambiguous", "ambiguity_interval": "53_59", "#;
    let (tier_txt, tier_page) = both(&vntyper_with("positive", tier_b));
    let named = "Candidate name: 59dupC (VNtyper naming tier B: motif-context-diverges; position-ambiguous; interval 53_59). A confirmation test should not rely on the exact name.";
    assert!(tier_txt.contains(named), "{tier_txt}");
    assert!(
        frame_of(&tier_page, "vntyper").contains(named),
        "{tier_page}"
    );
    let tier_a = r#""naming_tier": "A", "naming_flags": ".", "ambiguity_interval": "53_59", "#;
    let (tier_txt, _) = both(&vntyper_with("positive", tier_a));
    assert!(
        tier_txt.contains("Variant: 59dupC (VNtyper naming tier A; interval 53_59)"),
        "{tier_txt}"
    );
    let card = frame_of(&page, "vntyper");
    assert!(
        card.contains("<h2>MUC1 VNTR Frameshifts (VNtyper)</h2>")
            && card.contains("badge-red\">positive<")
            && card.contains("160 of 161 runs"),
        "{card}"
    );
    let (_, page) = both(&vntyper("negative"));
    // A negative does not rule out ADTKD-MUC1: gray, never green.
    assert!(frame_of(&page, "vntyper").contains("badge-gray\">negative<"));
    // A candidate below VNtyper's reporting floor: still negative, never green.
    let sub = vntyper("negative").replace("\"Not flagged\"", "\"subthreshold candidate\"");
    let (_, page) = both(&sub);
    let card = frame_of(&page, "vntyper");
    assert!(
        card.contains("\">negative<") && !card.contains("badge-green"),
        "{card}"
    );
    // Without step 52: no card, no block, and both reports list it.
    let (txt, page) = both(&summary(&[], ""));
    assert!(!page.contains("MUC1 VNTR Frameshifts") && !txt.contains("## MUC1 VNTR"));
    assert!(txt.contains(MUC1) && page.contains(MUC1));
}

// --- step 53, Locityper -------------------------------------------------------------

const LOCI: &str = r#"{"called": 2, "passed": 1, "loci": [
  {"locus": "HLA-DQB1", "region": "chr6:32652604-32669077", "status": "called", "genotype": "HG00733.1,NA19240.2",
   "haplotype_1": "HG00733.1", "haplotype_2": "NA19240.2", "quality": "27.8", "total_reads": "900",
   "unexplained_reads": "12", "weighted_distance": "50.000", "warnings": ".", "filter": "fail",
   "reason": "weighted distance 50.00 over 30", "primary": "T1K (step 08): not run"},
  {"locus": "CYP2D6", "region": "chr22:42122285-42152960", "status": "called", "genotype": "a,b",
   "haplotype_1": "HG00733.1", "haplotype_2": "NA19240.2", "quality": "27.8", "total_reads": "900",
   "unexplained_reads": "12", "weighted_distance": "0.200", "warnings": ".", "filter": "pass", "reason": ".",
   "primary": "pypgx (step 32): not run"},
  {"locus": "FCGR", "region": "chr1:161506762-161681047", "status": "not called", "genotype": ".",
   "haplotype_1": ".", "haplotype_2": ".", "quality": ".", "total_reads": ".", "unexplained_reads": ".",
   "weighted_distance": ".", "warnings": ".", "filter": ".", "reason": "Locityper wrote no result for this locus",
   "primary": "no other step calls FCGR"}]}"#;

#[test]
fn the_locityper_section_in_both_reports() {
    let (txt, page) = both(&summary(
        &[("locityper", "Locityper (step 53)", "53", "ok", LOCI)],
        "",
    ));
    for want in [
        "## Locityper Second Opinion at Hard Loci (step 53)",
        "HG00733.1 + NA19240.2",
        "filter fail: weighted distance 50.00",
        "primary:   no other step calls FCGR",
        "not called: Locityper wrote no result",
    ] {
        assert!(txt.contains(want), "{want} not in {txt}");
    }
    let card = frame_of(&page, "locityper");
    for want in [
        "Locityper Second Opinion at Hard Loci</h2>",
        "badge-green\">pass<",
        "badge-yellow\">fail<",
        "<th>Primary caller</th>",
    ] {
        assert!(card.contains(want), "{want} not in {card}");
    }
    let (txt, page) = both(&summary(&[], ""));
    assert!(
        !page.contains("Locityper Second Opinion") && !txt.contains("Locityper Second Opinion")
    );
}

// --- step 48, Exomiser --------------------------------------------------------------

fn variant(v: &str, gt: &str, acmg: &str) -> String {
    format!(
        r#"{{"variant": "{v}", "genotype": "{gt}", "consequence": "missense_variant", "hgvs": "p.(Glu563Ala)",
  "acmg": "{acmg}", "disease": "."}}"#
    )
}

fn gene(rank: &str, name: &str, moi: &str, variants: &[String]) -> String {
    format!(
        r#"{{"rank": "{rank}", "gene": "{name}", "moi": "{moi}", "exomiser_score": "0.998", "phenotype_score": "0.800",
  "variants": [{}]}}"#,
        variants.join(", ")
    )
}

#[test]
fn the_exomiser_section_in_both_reports() {
    let data = format!(
        r#"{{"terms": [{{"id": "HP:0001156", "label": "Brachydactyly"}}], "genes": [{}, {}, {}]}}"#,
        gene(
            "1",
            "GENEA",
            "AD",
            &[variant("chr10:123256215 T>G", "0/1", "LIKELY_PATHOGENIC")]
        ),
        gene(
            "2",
            "GENEB",
            "AR",
            &[
                variant("chr6:1000 G>A", "0/1", "UNCERTAIN_SIGNIFICANCE"),
                variant("chr6:2000 C>T", "1|0", "PATHOGENIC")
            ]
        ),
        gene(
            "3",
            "GENEC",
            "XR",
            &[variant("chrX:5000 A>G", "1", "UNCERTAIN_SIGNIFICANCE")]
        )
    );
    let json = summary(
        &[(
            "exomiser",
            "Symptom-driven ranking (Exomiser)",
            "48",
            "ok",
            &data,
        )],
        "",
    );
    let (txt, page) = both(&json);
    for want in [
        "1. GENEA (AD) score 0.998",
        "chr6:2000 C>T",
        "not a diagnosis",
    ] {
        assert!(txt.contains(want), "{want} not in {txt}");
    }
    let card = frame_of(&page, "exomiser");
    assert_eq!(card.matches("<tr>").count(), 1 + 4, "{card}");
    assert!(card.contains("Brachydactyly (HP:0001156)") && card.contains("not a diagnosis"));
    // variant_score is Exomiser's gene-level score, not one variant's.
    assert!(
        card.contains("EXOMISER_GENE_VARIANT_SCORE, repeated on each of its variants"),
        "{card}"
    );
    // Red first: GENEB's two heterozygous variants under AR are a pair of
    // unknown phase, in both reports; GENEC's one hemizygous variant is not.
    let unphased = "Two heterozygous variants: they explain a recessive condition only if they are on different copies of the gene (in trans). Exomiser reads no phase from the reads; both parents' genotypes or long reads can show it.";
    let after_geneb = txt.split("2. GENEB (AR)").nth(1).unwrap_or_default();
    let block = after_geneb.split("3. GENEC").next().unwrap_or_default();
    assert!(block.contains(unphased), "{txt}");
    assert!(
        !txt.split("3. GENEC")
            .nth(1)
            .unwrap_or_default()
            .split("\n\n")
            .next()
            .unwrap_or_default()
            .contains("in trans"),
        "{txt}"
    );
    assert!(
        card.contains(">AR (phase not read)<") && card.contains(">XR<"),
        "{card}"
    );
    assert!(
        card.contains("marks a recessive rank on two heterozygous variants"),
        "{card}"
    );
    // The Viewer cell opens every position of the first chromosome a
    // variant names.
    assert_eq!(
        exomiser::locus_span("chr6:2000 C>T + chr6:900 A>C"),
        Some(("chr6".to_owned(), 900, 2000))
    );
}

#[test]
fn a_family_run_says_so_and_names_each_members_genotype() {
    let family = r#""family": {"proband": "S1", "members": [{"id": "S1", "status": "affected"},
        {"id": "SIB", "status": "affected"}, {"id": "DAD", "status": "unaffected"},
        {"id": "MUM", "status": "unknown"}]}"#;
    let genes = format!(
        r#""genes": [{}]"#,
        gene(
            "1",
            "GENEA",
            "AD",
            &[
                variant(
                    "chr10:123256215 T>G",
                    "0/0:0/1:0/1:0/0",
                    "LIKELY_PATHOGENIC"
                ),
                // another number of genotypes than members: Exomiser's own text
                variant("chr6:1000 G>A", "0/1:0/1", "UNCERTAIN_SIGNIFICANCE"),
            ]
        )
    );
    let terms = r#""terms": [{"id": "HP:0001156", "label": "Brachydactyly"}]"#;
    let run = |data: String| {
        let json = summary(
            &[(
                "exomiser",
                "Symptom-driven ranking (Exomiser)",
                "48",
                "ok",
                &data,
            )],
            "",
        );
        both(&json)
    };
    let (txt, page) = run(format!("{{{terms}, {family}, {genes}}}"));
    for want in [
        "  Family: ranked on the family's joint call, proband S1; affected: S1, SIB; unaffected: DAD; \
         status not given: MUM; each genotype lists the members in this order: S1, SIB, DAD, MUM",
        "chr10:123256215 T>G S1 0/0, SIB 0/1, DAD 0/1, MUM 0/0 ",
        "chr6:1000 G>A 0/1:0/1 ",
    ] {
        assert!(txt.contains(want), "{want} not in {txt}");
    }
    let card = frame_of(&page, "exomiser");
    for want in [
        "Family",
        "proband S1; affected: S1, SIB; unaffected: DAD",
        "S1 0/0, SIB 0/1, DAD 0/1, MUM 0/0",
        "0/1:0/1",
    ] {
        assert!(card.contains(want), "{want} not in {card}");
    }
    // The control: the same ranking from one person's VCF has no family line
    // and keeps the genotype as Exomiser wrote it.
    let (txt, page) = run(format!("{{{terms}, {genes}}}"));
    assert!(!txt.contains("  Family:") && txt.contains("chr10:123256215 T>G 0/0:0/1:0/1:0/0 "));
    assert!(!frame_of(&page, "exomiser").contains(">Family<"));
}

/// A ranking made from genotyping-array calls: each variant keeps its
/// array label and the card says the calls need confirmation.
#[test]
fn the_exomiser_section_marks_array_calls() {
    let label = "Genotyping array call. Confirm with clinical testing";
    let held = variant("chr10:123256215 T>G", "0/1", "PATHOGENIC").replace(
        r#""disease": "."}"#,
        &format!(r#""disease": ".", "call_evidence": "{label}"}}"#),
    );
    let data = format!(
        r#"{{"terms": [{{"id": "HP:0001156", "label": "Brachydactyly"}}], "genes": [{}]}}"#,
        gene("1", "GENEA", "AD", &[held])
    );
    let json = summary(
        &[(
            "exomiser",
            "Symptom-driven ranking (Exomiser)",
            "48",
            "ok",
            &data,
        )],
        "",
    );
    let (txt, page) = both(&json);
    assert!(
        txt.contains(&format!(
            "chr10:123256215 T>G 0/1 ({label}) missense_variant"
        )),
        "{txt}"
    );
    assert!(txt.contains(exomiser::ARRAY_NOTE), "{txt}");
    let card = frame_of(&page, "exomiser");
    assert!(card.contains(label), "{card}");
    assert!(card.contains("often a false positive"), "{card}");
    // A sequencing run's card has neither.
    let plain = format!(
        r#"{{"terms": [], "genes": [{}]}}"#,
        gene(
            "1",
            "GENEA",
            "AD",
            &[variant("chr10:123256215 T>G", "0/1", "PATHOGENIC")]
        )
    );
    let (txt, page) = both(&summary(
        &[(
            "exomiser",
            "Symptom-driven ranking (Exomiser)",
            "48",
            "ok",
            &plain,
        )],
        "",
    ));
    assert!(!txt.contains(label) && !txt.contains(exomiser::ARRAY_NOTE));
    assert!(!frame_of(&page, "exomiser").contains("often a false positive"));
}

/// Exomiser's class takes PP4 at Moderate strength from the symptom terms
/// and PP5 from ClinVar: both reports name it as Exomiser's automatic class,
/// show the criteria it applied beside it, and their note says where PP4
/// and PP5 come from. A variant without criteria shows the class alone.
#[test]
fn the_exomiser_class_is_named_with_its_criteria_and_the_note_says_it_uses_the_terms() {
    let with = r#"{"variant": "chr1:10 A>G", "genotype": "0/1", "consequence": "missense_variant",
  "hgvs": "c.1A>G", "acmg": "LIKELY_PATHOGENIC", "acmg_evidence": "PM2,PP4", "disease": "."}"#;
    let no_class = with.replace("LIKELY_PATHOGENIC", ".");
    let data = format!(
        r#"{{"terms": [{{"id": "HP:0001250", "label": "Seizure"}}], "genes": [{}, {}, {}]}}"#,
        gene("1", "GENEA", "AD", &[with.to_owned()]),
        gene(
            "2",
            "GENEB",
            "AD",
            &[variant("chr6:1000 G>A", "0/1", "UNCERTAIN_SIGNIFICANCE")]
        ),
        gene("3", "GENEC", "AD", &[no_class])
    );
    let json = summary(
        &[(
            "exomiser",
            "Symptom-driven ranking (Exomiser)",
            "48",
            "ok",
            &data,
        )],
        "",
    );
    let (txt, page) = both(&json);
    let card = frame_of(&page, "exomiser");
    // No class: the criteria do not hang on a bare dot. The note does not
    // send the reader to the class it warns about.
    for out in [txt.as_str(), card] {
        assert!(out.contains("not given (PM2, PP4)"), "{out}");
        assert!(!out.contains(". (PM2"), "{out}");
        assert!(!out.contains("judge the variant"), "{out}");
    }
    for want in [
        "Exomiser automated ACMG-style class (includes your symptom match)",
        "LIKELY_PATHOGENIC (PM2, PP4)",
        "not an independent classification",
        "PP4 at Moderate strength",
        "PP5 (up to Strong) from ClinVar",
    ] {
        assert!(card.contains(want), "HTML: {want} not in {card}");
    }
    assert!(!card.contains("ACMG (Exomiser)"), "{card}");
    for want in [
        "Exomiser ACMG-style class LIKELY_PATHOGENIC (PM2, PP4)",
        "Exomiser ACMG-style class UNCERTAIN_SIGNIFICANCE",
        "not an independent classification",
        "PP4 at Moderate strength",
        "PP5 (up to Strong) from ClinVar",
    ] {
        assert!(txt.contains(want), "text: {want} not in {txt}");
    }
    assert!(!txt.contains(" ACMG LIKELY"), "{txt}");
    assert!(!txt.contains("UNCERTAIN_SIGNIFICANCE ("), "{txt}");
}

// --- telomere content and runs of homozygosity --------------------------------------

#[test]
fn telomere_and_roh_cards_show_without_their_steps() {
    let (txt, page) = both(&summary(&[], ""));
    assert!(frame_of(&page, "telomere").contains("Telomere content (relative)"));
    assert!(frame_of(&page, "roh").contains("Runs of Homozygosity"));
    assert!(!txt.contains("## Telomere content") && !txt.contains("## Runs of Homozygosity"));
    let tel = r#"{"tel_content": "1.5", "intratelomeric_reads": 1234567, "depth": 30.0, "read_floor": 2000,
      "low_reads": true}"#;
    let (txt, page) = both(&summary(
        &[("telomere", "Telomere content", "10", "ok", tel)],
        "",
    ));
    assert!(
        txt.contains("  Intratelomeric reads: 1,234,567 (floor 2,000 at 30.0x)"),
        "{txt}"
    );
    assert!(
        frame_of(&page, "telomere").contains("badge-yellow\">too few telomeric reads"),
        "{page}"
    );
    // The same lab is not an alternative to the same batch.
    let note = frame_of(&page, "telomere");
    assert!(
        note.contains("the same sequencing batch;") && !note.contains("batch or lab"),
        "{note}"
    );
}

// --- the blocks other sections compose ----------------------------------------------

#[test]
fn the_sv_caller_blocks() {
    let cn = r#"{"total": 10, "deletions": 6, "duplications": 4, "significant": 3, "significant_filtered": 1,
      "dropped": {"q0": 1, "gap": 0, "band": 1, "chry_female": 0}, "declared_sex": null}"#;
    let json = summary(
        &[
            (
                "manta",
                "Manta",
                "04",
                "ok",
                r#"{"total": 100, "pass": 80}"#,
            ),
            ("cnvpytor", "CNVpytor", "18", "ok", cn),
        ],
        "",
    );
    let s = parse(&json);
    let w = sv_callers::text_blocks(&s).unwrap();
    assert!(
        w.contains(&"  Total VCF records: 100  PASS: 80".to_owned()),
        "{w:?}"
    );
    assert!(
        w.contains(
            &"  Significant after filters: 1 (left out: 1 q0 0.5 or more, 1 over a centromere or heterochromatin band); no declared sex, so chrY calls are kept"
                .to_owned()
        ),
        "{w:?}"
    );
    let c = sv_callers::card(&s).unwrap();
    assert_eq!(c.title, "Structural Variants");
    assert!(
        c.body.contains(&Line::Stat(
            "Manta VCF records (total / PASS)".to_owned(),
            Inline::Text("100 / 80".to_owned())
        )),
        "a breakend pair is two records, not two SVs: {:?}",
        c.body
    );
    assert_eq!(
        c.caveats.len(),
        2,
        "the CNVpytor note, then the callers' note"
    );
}

#[test]
fn the_cdna_scan_blocks() {
    let data = r#"{"cdna_scan": {"note": "", "loci": [
      {"chrom": "chr7", "start": 100, "end": 900, "junctions": 3, "reads": 12}]}}"#;
    let json = summary(&[("clinvar", "ClinVar", "06", "ok", data)], "");
    let s = parse(&json);
    let d = s.section("clinvar");
    assert_eq!(
        cdna_scan::lines(&d).unwrap(),
        [
            "cDNA scan of every exon: 1 loci with reads across two or more exon junctions",
            "  chr7:100-900: 3 junctions, 12 reads"
        ]
    );
    assert!(cdna_scan::stat(&d).unwrap().is_some());
    let (lines, caveat) = cdna_scan::html_lines(&d).unwrap();
    assert_eq!(lines.len(), 3, "the count, the table, the Viewer sentence");
    assert!(matches!(lines[1], Line::Table(_)));
    assert_eq!(lines[2], Line::ViewerNote);
    assert!(caveat.is_some());
    let not_run = r#"{"cdna_scan": {"note": "not run (no BAM)", "loci": []}}"#;
    let s = parse(&summary(&[("clinvar", "ClinVar", "06", "ok", not_run)], ""));
    let d = s.section("clinvar");
    assert_eq!(
        cdna_scan::lines(&d).unwrap(),
        ["cDNA scan of every exon: not run (no BAM)"]
    );
    assert!(cdna_scan::stat(&d).unwrap().is_none());
}
