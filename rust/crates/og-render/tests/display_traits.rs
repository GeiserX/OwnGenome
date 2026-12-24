use og_render::model::Summary;
use og_render::{html, text};

fn reports(section: &str, data: &str) -> [String; 2] {
    let summary = Summary::parse(&format!(
        r#"{{
            "schema_version": 2, "sample": "S1", "generated_utc": "2026-01-02 03:04 UTC",
            "run": {{"started_utc": "2026-01-02 02:00 UTC", "declared_sex": "male"}},
            "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
            "sections": {{
                "{section}": {{"title": "{section}", "step": "42", "state": "ok",
                    "source": "{section}/S1.tsv", "file_date": null, "note": null, "data": {data}}}
            }}
        }}"#
    ))
    .unwrap();
    [
        text::report(&summary).unwrap(),
        html::report(&summary).unwrap(),
    ]
}

fn assert_unread_trait_reading(reading: &str) {
    let data = format!(
        r#"{{"called": 0, "not_covered": 0, "other_allele": 0, "low_gq": 1, "rows": [
        {{"rsid": "rs1", "trait": "Example trait", "gene": "GENE", "genotype": "A/G",
         "status": "low_gq", "reading": "{reading}", "note": "Study note",
         "ancestry": "yes", "pmids": "1234"}}]}}"#
    );
    let [text, html] = reports("traits", &data);
    for report in [&text, &html] {
        assert!(report.contains("Low-quality genotype calls"));
        assert!(!report.contains("A/G"));
    }
    assert_eq!(
        [
            text.contains(&format!("  Example trait (GENE rs1): {reading}\n")),
            html.contains(&format!("</span></td><td>.</td><td>{reading}<br>")),
        ],
        [true, true],
        "text and HTML should both show the producer's reading: {reading}"
    );
}

#[test]
fn traits_show_the_genotype_quality_reason() {
    assert_unread_trait_reading(
        "A low-quality call at this position (genotype quality 12, below 20): not read; check the reads.",
    );
}

#[test]
fn traits_show_the_caller_filter_reason() {
    assert_unread_trait_reading(
        "A low-quality call at this position (the caller filtered the call: LowQual): not read; check the reads.",
    );
}

#[test]
fn text_rule_lines_carry_the_ancestry_mark() {
    let data = r#"{"called": 0, "not_covered": 0, "other_allele": 0, "rows": [], "rules": [
        {"rule": "HFE", "trait": "Iron overload", "gene": "HFE", "rsids": "rs1800562,rs1799945",
         "genotypes": "A/A,C/C", "status": "called", "result": "C282Y/C282Y", "phase": "read_backed",
         "reading": "Two C282Y copies.", "ancestry": "yes", "note": "Penetrance note.", "pmids": "1"},
        {"rule": "TAS2R38", "trait": "Bitter taste", "gene": "TAS2R38", "rsids": "rs713598",
         "genotypes": "C/G", "status": "called", "result": "PAV/AVI", "phase": "read_backed",
         "reading": "A taster.", "ancestry": "no", "note": "Haplotype note.", "pmids": "2"}]}"#;
    let [text, _] = reports("traits", data);
    assert!(
        text.contains(
            "    Iron overload (HFE rs1800562, rs1799945): C282Y/C282Y (phased from the reads) [ancestry]. Two C282Y copies. (PMID 1)\n"
        ),
        "{text}"
    );
    assert!(
        text.contains("    Bitter taste (TAS2R38 rs713598): PAV/AVI (phased from the reads). A taster. (PMID 2)\n"),
        "{text}"
    );
}

#[test]
fn blood_groups_display_the_supplied_notes() {
    let data = r#"{"abo": "A1", "rhd": "not determined", "systems": [
        {"system": "ABO", "phenotype": "A1", "genotype": "A1/O.01", "confidence": "high",
         "note": "Rare ABO alleles are outside this panel"},
        {"system": "RhD", "phenotype": "not determined", "genotype": ".", "confidence": ".",
         "note": "RhD needs read depth"},
        {"system": "Duffy", "phenotype": "Fy(a+b-)", "genotype": "FY*A/FY*B", "confidence": "medium",
         "note": "Duffy phase was unknown"},
        {"system": "Kell", "phenotype": "K-k+", "genotype": "k/k", "confidence": "high",
         "note": "."},
        {"system": "Kidd", "phenotype": "Jk(a+b+)", "genotype": "JK*A/JK*B", "confidence": "low",
         "note": "SLC14A1 c.838G>A: weak call (GQ 3 under 20, DP 2 under 8)"},
        {"system": "HPA-1", "phenotype": "HPA-1(a-b+)", "genotype": "HPA-1b/HPA-1b", "confidence": "high",
         "note": "lacks HPA-1a, carried by about 98% of people"}]}"#;
    for report in reports("bloodtype", data) {
        // Every system's note, not only ABO, RhD and Duffy: the reason for
        // a low call and what lacking an antigen means.
        for note in [
            "Rare ABO alleles",
            "RhD needs read depth",
            "Duffy phase was unknown",
            "SLC14A1 c.838G&gt;A: weak call (GQ 3 under 20, DP 2 under 8)",
            "lacks HPA-1a, carried by about 98% of people",
        ] {
            let note = if report.contains("<html") {
                note.to_owned()
            } else {
                note.replace("&gt;", ">")
            };
            assert!(report.contains(&note), "missing {note}");
        }
    }
}

#[test]
fn blood_group_reports_say_regulator_genes_and_lutheran_nulls_are_not_read() {
    // Lu(a-b+) is read from BCAM c.230G>A only. In(Lu) (KLF1), the X-linked
    // GATA1 type and BCAM null alleles can make a serologic Lu(a-b-) that the
    // DNA here reads as Lu(b+); both reports must say they are not read.
    let data = r#"{"systems": [
        {"system": "Lutheran", "phenotype": "Lu(a-b+)", "genotype": "LU*02/LU*02",
         "confidence": "high", "note": "."}]}"#;
    let said = reports("bloodtype", data).map(|report| {
        [
            report.contains("KLF1 (the In(Lu) type"),
            report.contains("GATA1"),
            report.contains("BCAM null alleles"),
        ]
    });
    assert_eq!(said, [[true; 3]; 2]);
}

#[test]
fn the_abo_tile_carries_a_low_confidence() {
    // Every ABO call with an A allele is low: the tile, apart from the
    // table's Confidence column, says so; a high RhD tile stays bare.
    let data = r#"{"abo": "A1", "rhd": "D+", "systems": [
        {"system": "ABO", "phenotype": "A1", "genotype": "A1/O.01", "confidence": "low", "note": "."},
        {"system": "RhD", "phenotype": "D+", "genotype": "RHD/RHD", "confidence": "high", "note": "."}]}"#;
    let [_, html] = reports("bloodtype", data);
    assert!(html.contains("A1 (low confidence)"), "{html}");
    assert!(!html.contains("D+ (high confidence)"), "{html}");
}

#[test]
fn blood_group_reports_show_both_possible_weak_duffy_phenotypes() {
    let data = r#"{"systems": [
        {"system": "Duffy", "phenotype": "Fy(a+b-)", "genotype": "FY*A weak/FY*B GATA",
         "confidence": "medium", "note": "phase unresolved, possible alternative: Fy(a-b+w) (FY*A GATA/FY*X); primary phase could give Fy(a+wb-)"}]}"#;
    let weak_phenotypes_shown = reports("bloodtype", data).map(|report| {
        [
            report.contains("phase unresolved, possible alternative: Fy(a-b+w) (FY*A GATA/FY*X)"),
            report.contains("primary phase could give Fy(a+wb-)"),
        ]
    });
    assert_eq!(weak_phenotypes_shown, [[true; 2]; 2]);
}

#[test]
fn chip_shows_the_assessable_share_and_preserves_the_call_note() {
    let data = r#"{"calls": [
        {"gene": "GENE", "protein_change": "p.X1Y", "vaf": "0.300", "alt_reads": "9",
         "depth": "30", "note": "possible clonal haematopoiesis (not a diagnosis): 9 of 30 reads also fit an inherited heterozygous variant", "status": "chip"}
        ], "median_depth": 30, "median_limit": 0.18, "genes": [
        {"gene": "GENE", "assessable_fraction": "0.800"},
        {"gene": "ZERO", "assessable_fraction": "0.000"},
        {"gene": "UNQUANTIFIED", "assessable_fraction": "."}
        ]}"#;
    for report in reports("chip", data) {
        assert!(report.contains("GENE 80%") && report.contains("ZERO 0%"));
        assert!(report.contains(
            "GENE p.X1Y: VAF 0.300 (9 of 30 reads), possible clonal haematopoiesis (not a diagnosis): 9 of 30 reads also fit an inherited heterozygous variant"
        ));
        assert!(!report.contains("UNQUANTIFIED 0%"));
    }
}

#[test]
fn viral_reads_below_threshold_do_not_read_as_a_positive_or_a_negative() {
    let data = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 24, "found": [
        {"virus": "HHV-6B", "call": "below threshold", "reads": "7", "breadth": "0.0041",
         "relative_depth": "0.000", "copies_per_cell": ".",
         "note": "7 counted reads, under the 10 a call needs: too few to tell the virus from contamination at this depth."}]}"#;
    for report in reports("viral", data) {
        assert!(report.contains("below threshold"));
        assert!(report.contains("under the 10 a call needs"));
        assert!(report.contains("no integration detected"));
        assert!(!report.contains("No read on any"));
    }
}

#[test]
fn viral_notes_are_shown_for_every_found_row() {
    let data = r#"{"hhv6": "inherited integrated HHV-6 likely", "human_depth": "30.00", "genomes": 24, "found": [
        {"virus": "HHV-6B", "call": "inherited integrated HHV-6 likely", "reads": "9000", "breadth": "0.9900",
         "relative_depth": "0.500", "copies_per_cell": "1.0000",
         "note": "Inherited integrated HHV-6 is in every cell and is passed on to about half of the children; it can make a blood test read as an active HHV-6 infection."},
        {"virus": "phiX174", "call": "lab control (phiX)", "reads": "40", "breadth": "0.5000",
         "relative_depth": "0.100", "copies_per_cell": "0.2000",
         "note": "Illumina adds phiX to the run as a control: these reads were added in the lab."}]}"#;
    for report in reports("viral", data) {
        assert!(report.contains("HHV-6B: Inherited integrated HHV-6 is in every cell"));
        assert!(report.contains("read as an active HHV-6 infection"));
        assert!(report.contains("phiX174: Illumina adds phiX to the run as a control"));
    }
}

#[test]
fn chip_explains_why_the_whole_gene_has_no_read_support_limit() {
    let data = r#"{"median_depth": 60, "median_limit": 0.09,
    "genes": [{"gene": "DNMT3A", "assessable_fraction": "0.985"}],
    "not_covered": ["JAK2"]}"#;
    for report in reports("chip", data) {
        assert!(report.contains(
            "No read-support limit for the whole gene (too shallow or not on the reference): JAK2."
        ));
    }
}

/// U2AF1 with no read-support limit keeps the coverage wording, which is
/// what applies on a masked reference, and gets a second line for the default
/// reference: there its reads have mapping quality 0, so the line names the
/// masked-reference fix. The summary does not say which reference was used.
#[test]
fn chip_u2af1_without_a_limit_names_the_reference_not_the_depth() {
    let data = r#"{"median_depth": 60, "median_limit": 0.09,
    "genes": [{"gene": "DNMT3A", "assessable_fraction": "0.985"}],
    "not_covered": ["JAK2", "U2AF1"]}"#;
    for report in reports("chip", data) {
        assert!(report.contains(
            "No read-support limit for the whole gene (too shallow or not on the reference): JAK2, U2AF1."
        ), "{report}");
        assert!(report.contains(
            "U2AF1 on the default GRCh38 reference: a false copy of it on chr21 leaves its reads at mapping quality 0, so more depth does not help; realign to the masked reference (setup.sh --masked-reference) to read it."
        ), "{report}");
    }
    let only = r#"{"median_depth": 60, "median_limit": 0.09,
    "genes": [{"gene": "DNMT3A", "assessable_fraction": "0.985"}],
    "not_covered": ["U2AF1"]}"#;
    for report in reports("chip", only) {
        assert!(report.contains(
            "No read-support limit for the whole gene (too shallow or not on the reference): U2AF1."
        ), "{report}");
        assert!(report.contains("setup.sh --masked-reference"), "{report}");
    }
}

#[test]
fn chip_shows_the_reads_at_each_hotspot_codon() {
    let data = r#"{"median_depth": 30, "median_limit": 0.138,
    "genes": [{"gene": "DNMT3A", "assessable_fraction": "0.950", "hotspot_depth": "R882:31"},
              {"gene": "TET2", "assessable_fraction": "0.950", "hotspot_depth": "."},
              {"gene": "SRSF2", "assessable_fraction": "0.000", "hotspot_depth": "P95:2"},
              {"gene": "U2AF1", "assessable_fraction": "0.000", "hotspot_depth": "S34:30,Q157:-"}],
    "not_covered": ["SRSF2", "U2AF1"]}"#;
    for report in reports("chip", data) {
        assert!(
            report.contains(
                "Reads at each counted hotspot codon (the fewest over its 3 bases; a gene counted only at its hotspots is assessed there): DNMT3A R882 31, SRSF2 P95 2 (under 3 reads: not assessable), U2AF1 S34 30, U2AF1 Q157 (not on the transcript: not assessable)."
            ),
            "{report}"
        );
        assert!(!report.contains("TET2 ."));
        // The limit is over the assessed bases too, and a hotspot gene
        // without one is not said to lack it over the whole gene.
        for want in [
            "calculated from the depth at each assessed base (median gene depth 30x)",
            "No read-support limit over the gene's assessed bases (too shallow or not on the reference): SRSF2, U2AF1.",
        ] {
            assert!(
                report.replace("&#x27;", "'").contains(want),
                "{want}: {report}"
            );
        }
        assert!(!report.contains("each coding base"), "{report}");
        assert!(!report.contains("whole gene"), "{report}");
        // The shares name their denominator: hotspot bases for a gene
        // counted only at its hotspots.
        assert!(
            report.replace("&#x27;", "'").contains(
                "Share of each gene's assessed bases (its coding bases and splice sites, CDS plus 10 bp, or its hotspot codons' bases for a gene counted only at its hotspots) assessable at the stated VAF: DNMT3A 95%, TET2 95%, SRSF2 0%, U2AF1 0%."
            ),
            "{report}"
        );
    }
    // A summary from before the column has no hotspot line, and its shares
    // are over every gene's coding bases.
    let old = r#"{"median_depth": 30, "median_limit": 0.138,
    "genes": [{"gene": "SRSF2", "assessable_fraction": "0.950"}]}"#;
    for report in reports("chip", old) {
        assert!(!report.contains("hotspot codon"), "{report}");
        assert!(
            report.contains(
                "at each coding base and splice site (CDS plus 10 bp; median gene depth 30x)"
            ),
            "{report}"
        );
        assert!(
            report.replace("&#x27;", "'").contains(
                "Share of each gene's coding bases and splice sites (CDS plus 10 bp) assessable at the stated VAF: SRSF2 95%."
            ),
            "{report}"
        );
    }
}

#[test]
fn ebv_reads_below_threshold_preserve_the_hhv6_headline() {
    let data = r#"{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 24, "found": [
        {"virus": "EBV", "call": "below threshold", "reads": "4", "breadth": "0.0041",
         "relative_depth": "0.000", "copies_per_cell": ".",
         "note": "4 counted reads, under the 10 a call needs: too few to tell the virus from contamination at this depth."}]}"#;
    let [text, html] = reports("viral", data);
    assert_eq!(
        [
            text.contains("HHV-6: no integrated HHV-6"),
            html.contains(r#"HHV-6</span><span class="value">no integrated HHV-6</span>"#),
        ],
        [true, true]
    );
    for report in [text, html] {
        assert!(report.contains("EBV: 4 counted reads"));
    }
}

#[test]
fn traits_text_prints_a_called_row_note() {
    let data = r#"{"called": 2, "not_covered": 0, "other_allele": 0, "rows": [
        {"rsid": "rs10455872", "trait": "Lipoprotein(a)", "gene": "LPA", "genotype": "A/G",
         "status": "called", "reading": "One G copy.",
         "note": "A blood test measures the Lp(a) level; this marker does not.",
         "ancestry": "yes", "pmids": "20032323"},
        {"rsid": "rs2", "trait": "Example trait", "gene": "GENE", "genotype": "C/C",
         "status": "called", "reading": "No copy.", "note": "",
         "ancestry": "no", "pmids": "1234"}]}"#;
    let [text, _] = reports("traits", data);
    assert!(
        text.contains(
            "  Lipoprotein(a) (LPA rs10455872): A/G [ancestry]. One G copy. (PMID 20032323)\n    A blood test measures the Lp(a) level; this marker does not.\n"
        ),
        "{text}"
    );
    assert!(
        text.contains("  Example trait (GENE rs2): C/C. No copy. (PMID 1234)\n  "),
        "an empty note adds no line: {text}"
    );
}

#[test]
fn a_negative_scoped_to_one_hhv6_species_keeps_its_scope() {
    let data = r#"{"hhv6": "no integrated HHV-6 (HHV-6B only: HHV-6A is not in the viral panel)",
    "human_depth": "30.00", "genomes": 3, "found": [
        {"virus": "HHV-6B", "call": "below threshold", "reads": "7", "breadth": "0.0041",
         "relative_depth": "0.000", "copies_per_cell": ".",
         "note": "7 counted reads, under the 10 a call needs: too few to tell the virus from contamination at this depth."}]}"#;
    for report in reports("viral", data) {
        assert!(
            report.contains(
                "no integration detected (HHV-6B only: HHV-6A is not in the viral panel)"
            ),
            "{report}"
        );
    }
}
