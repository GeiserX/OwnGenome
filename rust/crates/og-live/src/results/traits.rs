use super::*;
use og_render::sections::traits::{LOW_GQ_LABEL, low_gq_count};
use og_render::sections::{apoe, bloodtype, consumer, g2, prs, telomere, viral};

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "traits-panel" => {
            let d = summary.section("traits").data;
            let rows = array(d, "rows")?
                .iter()
                .filter(|r| !string(r, "gene").eq_ignore_ascii_case("APOE"))
                .map(|r| {
                    // A site with no genotype, a low-quality call or an
                    // allele the table does not describe stays as a row
                    // with its "not read" reading, as in the HTML report:
                    // left out, a missing marker would read like a reading.
                    if string(r, "status") != "called" {
                        return vec![
                            cell(val(r, "gene")),
                            cell(val(r, "trait")),
                            ".".to_owned(),
                            text_or(val(r, "reading"), "."),
                        ];
                    }
                    let genotype = text_or(val(r, "genotype"), ".");
                    let ancestry = if string(r, "ancestry") == "yes" {
                        " (ancestry)"
                    } else {
                        ""
                    };
                    let reading = text_or(val(r, "reading"), ".");
                    let note = val(r, "note");
                    let reading = if truthy(note) {
                        format!("{reading}. {}", text(note))
                    } else {
                        reading
                    };
                    vec![
                        cell(val(r, "gene")),
                        cell(val(r, "trait")),
                        format!("{genotype}{ancestry}"),
                        reading,
                    ]
                })
                .collect();
            out.table(&["Gene", "Trait", "Genotype", "Reading"], rows);
            out.facts(
                d,
                &[
                    ("Rows read", "called"),
                    ("No genotype at the position", "not_covered"),
                    ("Other allele", "other_allele"),
                ],
            );
            if let Some(count) = low_gq_count(d) {
                out.fact(LOW_GQ_LABEL, count.to_string());
            }
            for r in array(d, "rules")? {
                let ancestry = if string(r, "ancestry") == "yes" {
                    " (ancestry)"
                } else {
                    ""
                };
                let note = val(r, "note");
                let note = if truthy(note) && string(r, "note") != "." {
                    format!(" {}", text(note))
                } else {
                    String::new()
                };
                out.lines.push(format!(
                    "{} ({} {}): {}{ancestry}. {}{note}",
                    text(val(r, "trait")),
                    text(val(r, "gene")),
                    text_or(val(r, "rsids"), "").replace(',', ", "),
                    g2::rule_result(r)?,
                    text(val(r, "reading"))
                ));
                if let Some(g2) = g2::g2_text(r)? {
                    out.lines.push(g2);
                }
            }
            let apoe = val(d, "apoe");
            if truthy(apoe) {
                let lines = super::rows(apoe)
                    .iter()
                    .map(|r| {
                        if matches!(r, Value::Object(_)) {
                            og_render::sections::apoe::text_lines(std::slice::from_ref(r))
                                .map(|mut lines| lines.pop().unwrap_or_default().trim().to_owned())
                        } else {
                            Ok(cell(r))
                        }
                    })
                    .collect::<Read<Vec<_>>>()?;
                out.extra(
                    "hidden",
                    obj([
                        ("summary", s(apoe::APOE_WARNING)),
                        ("text", s(&plain(&lines.join("; ")))),
                    ]),
                );
            }
        }
        "prs" => {
            let d = summary.section("prs").data;
            let scores = array(d, "scores")?;
            if !truthy(val(d, "adjusted")) && scores.iter().all(|r| prs::weight(r).is_empty()) {
                out.fact("Scores", scores.len().to_string());
                out.lines.push(prs::note(d)?);
            } else {
                let rows = scores
                    .iter()
                    .map(|r| {
                        let effect = prs::effect(r)?.0;
                        Ok(vec![
                            cell(val(r, "condition")),
                            cell(val(r, "pgs_id")),
                            cell(&s(&prs::ranks(d, r)?)),
                            format!(
                                "{}/{}{}",
                                text(val(r, "matched")),
                                text(val(r, "total")),
                                prs::weight(r)
                            ),
                            cell(&s(&effect)),
                        ])
                    })
                    .collect::<Read<_>>()?;
                out.table(
                    &[
                        "Condition",
                        "Score",
                        "Percentile",
                        "Variants matched",
                        "Effect",
                    ],
                    rows,
                );
                out.lines.push(prs::note(d)?);
            }
        }
        "bloodtype" => {
            let d = summary.section("bloodtype").data;
            let systems = array(d, "systems")?;
            // The headline carries its confidence when low or medium.
            for (label, key) in [("ABO", "abo"), ("RhD", "rhd")] {
                let value = cell(val(d, key));
                out.fact(label, bloodtype::headline(&value, label, systems)?);
            }
            out.fields_table(
                &["System", "Predicted phenotype", "Genotype", "Confidence"],
                systems,
                &["system", "phenotype", "genotype", "confidence"],
            );
            for row in systems {
                if let Some((system, note)) = bloodtype::system_note(row)? {
                    out.lines.push(format!("{system}: {note}"));
                }
            }
        }
        "telomere" => {
            let sec = summary.section("telomere");
            let content = if truthy(val(sec.data, "content_check")) {
                telomere::content(&sec)?
            } else {
                format!(
                    "{} ({})",
                    text(val(sec.data, "tel_content")),
                    telomere::TELOMERE_UNIT
                )
            };
            out.fact("Telomere content", content);
            out.lines = telomere::lines(&sec)?;
            out.attention = truthy(val(sec.data, "low_reads"));
        }
        "viral" => {
            let d = summary.section("viral").data;
            let found = array(d, "found")?;
            let hhv6 = cell(val(d, "hhv6"));
            out.fact("HHV-6", viral::hhv6_reading(&hhv6, found));
            out.fact("Genomes searched", cell(val(d, "genomes")));
            out.fields_table(
                &[
                    "Virus",
                    "Reads",
                    "Breadth",
                    "Copies per diploid genome (depth ratio)",
                    "Call",
                ],
                found,
                &["virus", "reads", "breadth", "copies_per_cell", "call"],
            );
            out.lines = viral::row_notes(found);
        }
        "consumer-export" => {
            let sec = summary.section("consumer_export");
            out.facts(
                sec.data,
                &[
                    ("Sites", "sites"),
                    ("Called", "called"),
                    ("No call", "no_call"),
                ],
            );
            out.lines = consumer::lines(&sec)?;
        }
        _ => unreachable!(),
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const GQ_READING: &str = "A low-quality call at this position (genotype quality 12, below 20): not read; check the reads.";
    const FILTERED_READING: &str = "A low-quality call at this position (the caller filtered the call: LowQual): not read; check the reads.";
    const THRESHOLD_NOTE: &str = "7 counted reads, under the 10 a call needs: too few to tell the virus from contamination at this depth.";

    fn summary() -> Summary {
        Summary::parse(&format!(
            r#"{{"sections": {{
                "traits": {{"data": {{"called": 0, "not_covered": 0, "low_gq": 2, "rows": [
                    {{"gene": "GENE1", "trait": "Example GQ trait", "genotype": "A/G",
                     "status": "low_gq", "reading": "{GQ_READING}", "note": "Study note"}},
                    {{"gene": "GENE2", "trait": "Example filtered trait", "genotype": "C/T",
                     "status": "low_gq", "reading": "{FILTERED_READING}", "note": "Study note"}}
                ]}}}},
                "bloodtype": {{"data": {{"abo": "A1", "rhd": "D+", "systems": [
                    {{"system": "ABO", "confidence": "low", "note": "Rare ABO alleles are outside this panel"}},
                    {{"system": "RhD", "confidence": "high"}},
                    {{"system": "RhD", "note": "RhD needs read depth"}},
                    {{"system": "Duffy", "note": "Duffy phase was unknown"}},
                    {{"system": "Kell", "note": "Kell study note"}}
                ]}}}},
                "viral": {{"data": {{"hhv6": "no integrated HHV-6", "genomes": 24, "found": [
                    {{"virus": "HHV-6B", "call": "below threshold", "reads": "7",
                     "breadth": "0.0041", "copies_per_cell": ".", "note": "{THRESHOLD_NOTE}"}}
                ]}}}}
            }}}}"#
        ))
        .unwrap()
    }

    /// The folded APOE text gives the genotype rule's odds ratios with the
    /// rule's note (whose studies, not a lifetime risk), as the HTML report
    /// does under the reading; a site row keeps its reading alone.
    #[test]
    fn the_apoe_rule_keeps_its_note_in_the_folded_text() {
        let note = "Odds ratios of case-control studies, not a lifetime risk.";
        let summary = Summary::parse(&format!(
            r#"{{"sections": {{"traits": {{"data": {{"called": 2, "not_covered": 0, "rows": [], "apoe": [
                {{"gene": "APOE", "trait": "APOE allele (rs429358)", "rsid": "rs429358",
                 "genotype": "T/C", "status": "called", "reading": "One e4 change.", "note": "Site note"}},
                {{"gene": "APOE", "trait": "APOE alleles", "rsid": "rs429358+rs7412",
                 "genotype": "e3/e4", "status": "called", "reading": "Odds ratio about 3.", "note": "{note}"}}
            ]}}}}}}}}"#
        ))
        .unwrap();
        let traits = card("traits-panel", &summary).unwrap();
        let hidden = text(val(
            traits.extra.get("hidden").expect("the folded APOE text"),
            "text",
        ));
        assert!(
            hidden.ends_with(&format!("Odds ratio about 3. {note}")),
            "{hidden}"
        );
        assert!(!hidden.contains("Site note"), "{hidden}");
    }

    /// A summary saved before 2026-11-21 holds the older built-in APOE note,
    /// which names the studies but not the lifetime-risk limit: the folded
    /// text adds the limit, as both reports do.
    #[test]
    fn a_saved_legacy_apoe_note_gets_the_lifetime_risk_limit() {
        let note = "Odds ratios from a meta-analysis of people of European descent (Farrer 1997); the e4 effect was weaker in African American and Hispanic people and stronger in Japanese people.";
        let summary = Summary::parse(&format!(
            r#"{{"sections": {{"traits": {{"data": {{"called": 1, "not_covered": 0, "rows": [], "apoe": [
                {{"gene": "APOE", "trait": "APOE alleles", "rsid": "rs429358+rs7412",
                 "genotype": "e3/e4", "status": "called", "reading": "Odds about 3.2 times those of e3/e3.",
                 "note": "{note}"}}
            ]}}}}}}}}"#
        ))
        .unwrap();
        let traits = card("traits-panel", &summary).unwrap();
        let hidden = text(val(
            traits.extra.get("hidden").expect("the folded APOE text"),
            "text",
        ));
        assert!(
            hidden.ends_with(&format!(
                "those of e3/e3. {note} {}",
                og_render::sections::apoe::ODDS_RATIO_LIMIT
            )),
            "{hidden}"
        );
    }

    #[test]
    fn uncertain_placement_leads_with_the_continuous_rank() {
        let summary=Summary::parse(r#"{"sections":{"prs":{"data":{"adjusted":true,"ancestry":{"low_confidence":"True"},"scores":[
            {"pgs_id":"PGS000001","condition":"Trait","percentile":"94","group":"EUR",
             "matched":"99","total":"100","weight_matched_pct":40,"z_norm2":0,"percentile_norm2":50}
        ]}}}}"#).unwrap();
        let adapter = card("prs", &summary).unwrap();
        let rows = text(val(adapter.table.as_ref().unwrap(), "rows"));
        assert!(
            rows.contains("50 (PCA-adjusted, Z_norm2 0.00) / 94 (EUR)"),
            "{rows}"
        );
        assert!(
            rows.contains("99/100, 40.0%") && rows.contains("weight missing"),
            "{rows}"
        );
    }

    #[test]
    fn counts_low_quality_trait_calls() {
        let traits = card("traits-panel", &summary()).unwrap();
        assert!(
            traits
                .facts
                .contains(&strings(["Low-quality genotype calls", "2"]))
        );
    }

    #[test]
    fn shows_unread_trait_rows_with_the_producers_reasons() {
        let traits = card("traits-panel", &summary()).unwrap();
        let rows = val(traits.table.as_ref().unwrap(), "rows");
        assert_eq!(
            *rows,
            Value::Array(vec![
                strings(["GENE1", "Example GQ trait", ".", GQ_READING]),
                strings(["GENE2", "Example filtered trait", ".", FILTERED_READING]),
            ])
        );
    }

    #[test]
    fn shows_the_note_of_every_system_that_has_one() {
        let bloodtype = card("bloodtype", &summary()).unwrap();
        assert_eq!(
            bloodtype.lines,
            [
                "ABO: Rare ABO alleles are outside this panel",
                "RhD: RhD needs read depth",
                "Duffy: Duffy phase was unknown",
                "Kell: Kell study note",
            ]
        );
    }

    #[test]
    fn shows_the_note_of_an_inherited_integrated_hhv6_row() {
        let summary = Summary::parse(
            r#"{"sections": {"viral": {"data": {"hhv6": "inherited integrated HHV-6 likely", "genomes": 24, "found": [
                {"virus": "HHV-6B", "call": "inherited integrated HHV-6 likely", "reads": "9000",
                 "breadth": "0.9900", "copies_per_cell": "1.0000",
                 "note": "It can make a blood test read as an active HHV-6 infection."}
            ]}}}}"#,
        )
        .unwrap();
        let viral = card("viral", &summary).unwrap();
        assert_eq!(
            viral.lines,
            ["HHV-6B: It can make a blood test read as an active HHV-6 infection."]
        );
    }

    #[test]
    fn shows_hhv6_above_the_inherited_level_without_counted_reads() {
        let summary = Summary::parse(
            r#"{"sections": {"viral": {"data": {"hhv6": "HHV-6B DNA above the inherited level (inheritance not assessed)", "genomes": 24, "found": [
                {"virus": "HHV-6B", "call": "HHV-6 DNA above the inherited level", "reads": "0",
                 "breadth": "0.0000", "copies_per_cell": "6.0000",
                 "note": "Whether HHV-6 is inherited is not assessed here."}
            ]}}}}"#,
        )
        .unwrap();
        let viral = card("viral", &summary).unwrap();
        assert!(viral.facts.contains(&strings([
            "HHV-6",
            "HHV-6B DNA above the inherited level (inheritance not assessed)"
        ])));
        assert_eq!(
            viral.lines,
            ["HHV-6B: Whether HHV-6 is inherited is not assessed here."]
        );
    }

    #[test]
    fn the_abo_and_rhd_facts_carry_a_low_confidence() {
        let bloodtype = card("bloodtype", &summary()).unwrap();
        assert_eq!(
            bloodtype.facts,
            [
                strings(["ABO", "A1 (low confidence)"]),
                strings(["RhD", "D+"]),
            ]
        );
    }

    #[test]
    fn uses_the_hhv6_reading_for_reads_below_threshold() {
        let viral = card("viral", &summary()).unwrap();
        assert!(
            viral
                .facts
                .contains(&strings(["HHV-6", "no integration detected"]))
        );
    }

    #[test]
    fn explains_why_viral_reads_are_below_threshold() {
        let viral = card("viral", &summary()).unwrap();
        assert_eq!(viral.lines, [format!("HHV-6B: {THRESHOLD_NOTE}")]);
    }

    #[test]
    fn rule_lines_keep_the_ancestry_mark_and_the_note() {
        let summary = Summary::parse(
            r#"{"sections": {"traits": {"data": {"rows": [], "rules": [
                {"trait": "Iron overload", "gene": "HFE", "rsids": "rs1800562,rs1799945",
                 "status": "called", "result": "C282Y/C282Y", "phase": "read_backed",
                 "reading": "Two C282Y copies.", "ancestry": "yes",
                 "note": "Penetrance note."},
                {"trait": "Bitter taste", "gene": "TAS2R38", "rsids": "rs713598",
                 "status": "called", "result": "PAV/AVI", "phase": "read_backed",
                 "reading": "A taster.", "ancestry": "no", "note": "Haplotype note."}
            ]}}}}"#,
        )
        .unwrap();
        let traits = card("traits-panel", &summary).unwrap();
        assert_eq!(
            traits.lines,
            [
                "Iron overload (HFE rs1800562, rs1799945): C282Y/C282Y (phased from the reads) (ancestry). Two C282Y copies. Penetrance note.",
                "Bitter taste (TAS2R38 rs713598): PAV/AVI (phased from the reads). A taster. Haplotype note.",
            ]
        );
    }
}
