use super::*;
use og_render::sections::{
    cdna, cdna_scan,
    clinvar::{self, D, HITS_SHOWN},
    deep_intronic,
};

fn variant(h: &Value) -> String {
    format!(
        "{}:{} {}>{}",
        text(val(h, "chrom")),
        text(val(h, "pos")),
        text(val(h, "ref")),
        text(val(h, "alt"))
    )
}

fn locus(h: &Value) -> String {
    format!("{}:{}", text(val(h, "chrom")), text(val(h, "pos")))
}

fn stars(h: &Value, empty: &str) -> Read<String> {
    let stars = match val(h, "stars") {
        v if !truthy(v) => 0,
        Value::Int(n) => *n,
        Value::Float(n) if n.is_finite() => *n as i128,
        Value::Bool(n) => i128::from(*n),
        Value::Str(s) => s
            .trim()
            .parse()
            .map_err(|_| Malformed("stars is not an integer".into()))?,
        _ => return Err(Malformed("stars is not an integer".into())),
    };
    Ok(if stars <= 0 {
        empty.into()
    } else {
        "★".repeat(stars.min(1000) as usize)
    })
}

fn call(h: &D<'_>, include_neighbour: bool) -> Read<String> {
    let mut parts = Vec::new();
    let call = clinvar::call_text(h)?;
    if !call.is_empty() {
        parts.push(call);
    }
    if h.has("cdna") {
        parts.push(format!("reads: {}", cdna::cdna_text(h)?));
    }
    let origin = og_render::sections::acmg_sf::origin_detail(h)?;
    if !origin.is_empty() {
        parts.push(origin);
    }
    let combined = if include_neighbour {
        clinvar::combined_cell(h)?
    } else {
        match h.get("combined_allele")? {
            None => String::new(),
            Some(n) if n.is(".") || n.is("") => String::new(),
            Some(n) => n.text()?,
        }
    };
    if !combined.is_empty() {
        parts.push(combined);
    }
    Ok(if parts.is_empty() {
        ".".into()
    } else {
        parts.join("; ")
    })
}

fn frequency(h: &D<'_>) -> Read<String> {
    let frequency = clinvar::af_text(h)?;
    Ok(if frequency.is_empty() {
        "frequency unknown".into()
    } else {
        frequency
    })
}

pub(super) fn card(summary: &Summary) -> Read<Adapter> {
    let sec = summary.section("clinvar");
    let d = sec.data;
    let mut out = Adapter::default();
    out.fact("P/LP matches", default(d, "count", "0"));
    let by = val(d, "by_stars");
    out.fact(
        "By review stars (4/3/2/1/0)",
        ["4", "3", "2", "1", "0"]
            .map(|n| default(by, n, "0"))
            .join(" / "),
    );
    let dbs = summary.get("databases").unwrap_or(&Value::Null);
    out.fact(
        "ClinVar file date",
        text_or(val(dbs, "clinvar_release"), "unknown"),
    );
    let clinvar::CallCounts {
        held,
        doubted,
        below,
    } = clinvar::call_quality_counts(&D::of(&sec))?;
    if held > 0 {
        out.fact(clinvar::CONFIRMATION_COUNT_LABEL, held.to_string());
    }
    if doubted > 0 {
        out.fact(clinvar::DOUBT_COUNT_LABEL, doubted.to_string());
    }
    if let Some(below) = below {
        let f = val(d, "call_floor");
        out.fact(
            format!(
                "Low-confidence calls (GQ below {} or DP below {}), not counted",
                text(val(f, "GQ")),
                text(val(f, "DP"))
            ),
            cell(&below),
        );
    }
    let hits = array(d, "hits")?;
    if hits.len() > HITS_SHOWN {
        out.lines.push(format!(
            "The table lists the first {HITS_SHOWN} hits, best-reviewed first; {} more are in clinvar/<sample>_clinvar_hits.tsv.",
            hits.len() - HITS_SHOWN
        ));
    }
    let mut table = Vec::new();
    let mut viewer = Vec::new();
    for h in hits.iter().take(HITS_SHOWN) {
        object_row(h)?;
        let hit = D::new(h, "ClinVar hit");
        table.push(vec![
            match val(h, "gene_note") {
                Value::Str(note) => format!("{} ({note})", cell(val(h, "gene"))),
                _ => cell(val(h, "gene")),
            },
            variant(h),
            cell(val(h, "genotype")),
            cell(val(h, "significance")),
            stars(h, "0")?,
            frequency(&hit)?,
            call(&hit, true)?,
        ]);
        viewer.push(locus(h));
        let note = clinvar::allele_note(&hit)?;
        if !note.is_empty() {
            out.lines
                .push(format!("{} {}: {note}", text(val(h, "gene")), variant(h)));
        }
    }
    out.table(
        &[
            "Gene",
            "Variant",
            "Genotype",
            "Significance",
            "Stars",
            "Frequency",
            "Call",
        ],
        table,
    );
    out.extra("viewer", strings(viewer));
    if let Some(line) = clinvar::freq_line(&D::of(&sec))? {
        out.lines.push(line);
    }
    out.lines.extend(cdna::construct_lines(hits));
    out.lines.extend(cdna::table_note(&D::of(&sec))?);
    out.lines.extend(cdna_scan::lines(&sec)?);
    conflicting(&D::of(&sec), &mut out)?;
    for x in array(d, "deep_intronic")? {
        out.lines.push(format!(
            "Known deep intronic site (always reported): {} {} {}: {}",
            text(val(x, "gene")),
            text(val(x, "hgvs")),
            variant(x),
            deep_intronic::call(&D::new(x, "deep intronic site"))?
        ));
    }
    Ok(out)
}

pub(super) fn findings(summary: &Summary, page: bool, found: &mut Vec<Finding>) {
    let shown = if page { HITS_SHOWN } else { usize::MAX };
    let hits = rows(val(data(summary, "clinvar"), "hits"));
    let pairs = super::clinical::unwitnessed_pairs(summary);
    for h in hits.iter().take(shown) {
        add_row(found, "clinvar", Level::Review, || {
            object_row(h)?;
            let gene = val(h, "gene");
            let d = D::new(h, "ClinVar hit");
            let significance = val(h, "significance");
            let genotype = val(h, "genotype");
            let copies = match str_val(genotype) {
                "hom" => "two copies".into(),
                "het" => "one copy".into(),
                _ => text_or(genotype, "genotype not given"),
            };
            let key = ["gene", "chrom", "pos", "ref", "alt"].map(|k| text_or_null(val(h, k)));
            let pair = super::clinical::pair_gene(summary, &pairs, h);
            // The title leaves out a named gene that the variant does not
            // change; the note below says why.
            let names = og_summary::gene_place::genes_here(h).unwrap_or_else(|| text(gene));
            let (heading, mut detail) = if let Some(reason) = d.opt("call_evidence")? {
                (
                    format!("Unconfirmed ClinVar match in {names}"),
                    format!(
                        "ClinVar classifies this variant as {}. {}.",
                        text_or(significance, "").to_lowercase(),
                        reason.text()?
                    ),
                )
            } else if let Some(caveat) = unconfirmed(h, &d)? {
                // A call below the floor or one the read check flagged is
                // the caller's tentative call, never a plain finding.
                let flagged_only = !d.flag("low_confidence")?;
                (
                    format!(
                        "{} ClinVar match in {names}",
                        if flagged_only {
                            "Possible cDNA contamination:"
                        } else {
                            "Low-confidence"
                        }
                    ),
                    format!(
                        "ClinVar classifies this variant as {}. The caller's tentative call is {copies}, but {caveat}. Confirm it with clinical testing before acting on it.",
                        text_or(significance, "").to_lowercase()
                    ),
                )
            } else {
                (
                    format!("{} change in {names}", text_or(significance, "Pathogenic")),
                    if pair.is_some() {
                        format!(
                            "ClinVar lists this variant as {}.",
                            text_or(significance, "").to_lowercase()
                        )
                    } else {
                        format!(
                            "ClinVar lists this change in {names} as {}; this genome has {copies}. Whether it matters depends on how the gene is inherited: a genetic counsellor reads it with the rest of this report.",
                            text_or(significance, "").to_lowercase()
                        )
                    },
                )
            };
            if let Some(pair) = pair {
                detail.push(' ');
                detail.push_str(&og_summary::collect::phase::multiple_hit_note(pair));
            }
            let allele = clinvar::allele_note(&d)?;
            if !allele.is_empty() {
                detail = format!("{detail} {allele}");
            }
            if let Value::Str(note) = val(h, "gene_note") {
                detail.push_str(&format!(" ClinVar also names another gene: {note}."));
            }
            // Step 06's PGP_NEIGHBOUR: a called variant that may share the
            // hit's copy, so the single record may not describe the allele.
            let neighbour = val(h, "neighbour");
            let detail = if str_val(neighbour).is_empty() {
                detail
            } else {
                format!(
                    "{detail} {}",
                    og_summary::collect::clinvar::neighbour_plain_sentence(str_val(neighbour))
                )
            };
            let mut finding = Finding::new(
                Level::Review,
                "clinvar",
                &["clinvar", &key[0], &key[1], &key[2], &key[3], &key[4]],
                heading,
                detail,
            )
            .gene(gene)
            .variant(VariantKey::from_parts(&key[1], &key[2], &key[3], &key[4]))
            .dominant_condition(val(h, "clinvar_condition"))
            .clinvar_plp(ClinvarPlp::of(h))
            .detail(format!(
                "{} {} {}",
                text(gene),
                variant(h),
                text_or(genotype, "")
            ))
            .evidence("Significance", significance)
            .evidence("ClinVar review", &s(&stars(h, "0 stars")?))
            .evidence("Genotype", genotype)
            .evidence("ClinVar condition", val(h, "clinvar_condition"))
            .evidence("Frequency", &s(&frequency(&d)?))
            .evidence("Call", &s(&call(&d, false)?))
            .evidence(
                "Read check",
                &s(if has_read_check(h) {
                    ""
                } else {
                    cdna::NOT_CHECKED
                }),
            )
            .evidence("Nearby call", neighbour)
            .viewer(locus(h))
            .caveats(clinvar_caveats(h));
            finding.af = val(h, "af").clone();
            Ok(Some(finding))
        });
    }
    if hits.len() > shown {
        let more = hits.len() - shown;
        found.push(Finding::new(
            Level::Review,
            "clinvar",
            &["clinvar", "more"],
            format!("{more} more ClinVar hits are not listed here"),
            format!(
                "This page lists the first {shown} ClinVar hits, best-reviewed first. The other {more} are in clinvar/<sample>_clinvar_hits.tsv. A hit with fewer stars is still a ClinVar Pathogenic or Likely pathogenic classification, so read them too."
            ),
        ));
    }
}

/// The shared caveats of a ClinVar hit that its texts do not say already: a
/// low-confidence, unphased or held call is in the finding's `Call`.
fn clinvar_caveats(h: &Value) -> Vec<String> {
    let ev = og_caveat::ClinvarHit::from_summary_row(h);
    og_caveat::clinvar_hit_active_caveats(&ev, &og_caveat::Context::default()).into_texts()
}

/// Whether the read check says anything of the hit. Its `Call` then does too;
/// without a read-check table a hit has no `cdna`, and no one checked it.
fn has_read_check(h: &Value) -> bool {
    get(h, "cdna").is_some()
}

/// Why a ClinVar hit without call_evidence is still unconfirmed: a call
/// below the call floor or in doubt, a read check that flagged possible cDNA or
/// lab-construct contamination, or both. `None` for a confident call.
fn unconfirmed(h: &Value, d: &D<'_>) -> Read<Option<String>> {
    let mut why = Vec::new();
    if d.flag("low_confidence")? {
        why.push(format!("it is a {}", clinvar::call_text(d)?));
    }
    if str_val(val(val(h, "cdna"), "check")) == "flagged" {
        why.push(format!(
            "the read check flagged it: {}",
            cdna::cdna_text(d)?
        ));
    }
    Ok((!why.is_empty()).then(|| why.join(", and ")))
}

pub(super) fn text_or_null(v: &Value) -> String {
    if matches!(v, Value::Null) {
        String::new()
    } else {
        text(v)
    }
}

/// The conflicting records some labs call P/LP: a fact and one line each,
/// never a finding and never in the counts above.
fn conflicting(d: &D<'_>, out: &mut Adapter) -> Read<()> {
    let Some(c) = d.get("conflicting")? else {
        return Ok(());
    };
    out.fact(clinvar::CONFLICTING_TITLE, clinvar::conflicting_count(&c)?);
    let hits = c.at("hits")?.items()?;
    for h in hits.iter().take(HITS_SHOWN) {
        out.lines
            .push(format!("To review: {}", clinvar::conflicting_line(h)?));
    }
    if hits.len() > HITS_SHOWN {
        out.lines.push(format!(
            "To review: {} more in clinvar/<sample>_clinvar_conflicting.tsv",
            hits.len() - HITS_SHOWN
        ));
    }
    if !hits.is_empty() || !c.flag("checked")? {
        out.lines.push(clinvar::CONFLICTING_NOTE.to_owned());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn summary(conflicting: &str) -> Summary {
        Summary::parse(&format!(
            r#"{{"databases": {{"clinvar_release": "2026-09-28"}}, "sections": {{"clinvar": {{"state": "ok", "data": {{
                "count": 1, "by_stars": {{"4": 0, "3": 0, "2": 1, "1": 0, "0": 0}},
                "hits": [{{"chrom": "chr2", "pos": 47403191, "ref": "C", "alt": "T", "genotype": "het",
                  "gene": "DEMOA", "significance": "Pathogenic", "stars": 2}}]{conflicting}}}}}}}}}"#
        ))
        .unwrap()
    }

    const LIST: &str = r#", "conflicting": {"checked": true, "note": null, "count": 1, "hits": [
        {"chrom": "chr5", "pos": 31400123, "ref": "G", "alt": "A", "genotype": "het", "gene": "DEMOD",
         "stars": 1, "submissions": "Pathogenic(2), Uncertain_significance(1)",
         "clinvar_condition": "Demo condition D", "low_confidence": false}]}"#;

    #[test]
    fn the_review_list_is_on_the_card_and_never_a_finding() {
        let with = card(&summary(LIST)).unwrap();
        let plain = card(&summary("")).unwrap();
        assert_eq!(with.facts[..plain.facts.len()], plain.facts[..]);
        assert_eq!(
            with.facts[plain.facts.len()],
            strings([clinvar::CONFLICTING_TITLE, "1"])
        );
        assert!(with.lines.contains(
            &"To review: DEMOD chr5:31400123 G>A het: Pathogenic(2), Uncertain_significance(1); 1 star; Demo condition D".to_owned()
        ));
        assert!(with.lines.contains(&clinvar::CONFLICTING_NOTE.to_owned()));
        assert_eq!(with.table, plain.table);
        let (mut a, mut b) = (Vec::new(), Vec::new());
        findings(&summary(LIST), true, &mut a);
        findings(&summary(""), true, &mut b);
        assert_eq!(a.len(), 1);
        assert_eq!(
            a.iter().map(|f| f.id.clone()).collect::<Vec<_>>(),
            b.iter().map(|f| f.id.clone()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn mixed_call_quality_counts_are_separate_in_live_facts() {
        let summary = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{
              "count":0, "by_stars":{}, "low_confidence":2, "call_floor":{"GQ":30,"DP":10},
              "hits":[
                {"chrom":"chr1","pos":100,"ref":"C","alt":"T","genotype":"het","gene":"GENEA",
                 "significance":"Pathogenic","stars":1,"gq":12,"dp":6,"low_confidence":true},
                {"chrom":"chr3","pos":10,"ref":"A","alt":"G","genotype":"hom","gene":"GENED",
                 "significance":"Pathogenic","stars":1,"low_confidence":true,
                 "call_evidence":"No genotype quality or read depth. Confirm with clinical testing"}
              ]}}}}"#,
        )
        .unwrap();
        let facts = card(&summary).unwrap().facts;
        let held = "Calls needing confirmation, omitted from the confident count";
        let numeric = "Low-confidence calls (GQ below 30 or DP below 10), not counted";
        assert!(!facts.contains(&strings([held, "2"])), "{facts:?}");
        assert!(facts.contains(&strings([held, "1"])), "{facts:?}");
        assert!(facts.contains(&strings([numeric, "1"])), "{facts:?}");
    }

    /// A weak, half-called other allele at an always-report site keeps its
    /// low-confidence mark, allele, metrics and reasons on the card.
    #[test]
    fn a_weak_other_allele_at_a_deep_intronic_site_stays_qualified_on_the_card() {
        let call = "other allele (low confidence)";
        let detail = "A>T one copy, other copy not called ref (1/.), GQ 5, DP 4, below the call floor of GQ 30, below the depth floor of DP 10, one copy not called (GT 1/.): confirm the genotype";
        let shown = card(&summary(&format!(
            r#", "deep_intronic": [{{"gene": "DEMOE", "hgvs": "c.100+500A>G", "chrom": "chr1",
                "pos": 100, "ref": "A", "alt": "G", "call": "{call}", "detail": "{detail}"}}]"#
        )))
        .unwrap();
        let line = format!(
            "Known deep intronic site (always reported): DEMOE c.100+500A>G chr1:100 A>G: {call}, {detail}"
        );
        assert!(shown.lines.contains(&line), "{:?}", shown.lines);
    }

    #[test]
    fn hits_past_the_first_50_are_counted_on_the_card_and_the_page() {
        let hits: Vec<String> = (1..=52)
            .map(|i| {
                format!(
                    r#"{{"chrom":"chrX","pos":{i},"ref":"C","alt":"T","genotype":"het","gene":"GENE{i}",
                       "significance":"Pathogenic","stars":0,"low_confidence":false}}"#
                )
            })
            .collect();
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{
              "count":52, "by_stars":{{}}, "low_confidence":0, "hits":[{}]}}}}}}}}"#,
            hits.join(",")
        ))
        .unwrap();
        let shown = card(&summary).unwrap();
        assert!(
            shown.lines.contains(
                &"The table lists the first 50 hits, best-reviewed first; 2 more are in clinvar/<sample>_clinvar_hits.tsv."
                    .to_owned()
            ),
            "{:?}",
            shown.lines
        );
        let mut page = Vec::new();
        findings(&summary, true, &mut page);
        assert_eq!(page.len(), 51);
        let last = page.last().unwrap();
        assert_eq!(last.title, "2 more ClinVar hits are not listed here");
        assert!(
            last.text.contains("clinvar/<sample>_clinvar_hits.tsv"),
            "{}",
            last.text
        );
        // The full list (no page limit) has every hit and no such row.
        let mut all = Vec::new();
        findings(&summary, false, &mut all);
        assert_eq!(all.len(), 52);
        assert!(all.iter().all(|f| !f.title.contains("not listed here")));
        // 50 hits or fewer: no line and no row.
        let mut few = Vec::new();
        findings(&summary_with_hits(&hits[..50]), true, &mut few);
        assert_eq!(few.len(), 50);
        let shown = card(&summary_with_hits(&hits[..50])).unwrap();
        assert!(!shown.lines.iter().any(|l| l.contains("more are in")));
    }

    fn summary_with_hits(hits: &[String]) -> Summary {
        Summary::parse(&format!(
            r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{
              "count":{}, "by_stars":{{}}, "low_confidence":0, "hits":[{}]}}}}}}}}"#,
            hits.len(),
            hits.join(",")
        ))
        .unwrap()
    }

    #[test]
    fn a_cftr_5t_finding_carries_its_tg_repeat_note() {
        let summary = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{
              "count":2, "by_stars":{}, "low_confidence":0,
              "hits":[
                {"chrom":"chr7","pos":117548628,"ref":"ATT","alt":"A","genotype":"het","gene":"CFTR",
                 "significance":"Pathogenic/Likely pathogenic","stars":2,"low_confidence":false,
                 "allele_note":"CFTR 5T (c.1210-12T[5]): the TG on this copy is not known."},
                {"chrom":"chr1","pos":100,"ref":"C","alt":"T","genotype":"het","gene":"GENEA",
                 "significance":"Pathogenic","stars":1,"low_confidence":false}
              ]}}}}"#,
        )
        .unwrap();
        // The card says it once, on the hit it belongs to.
        let card = card(&summary).expect("ClinVar card");
        let notes: Vec<_> = card.lines.iter().filter(|l| l.contains("5T")).collect();
        assert_eq!(notes.len(), 1, "{:?}", card.lines);
        assert!(
            notes[0].starts_with("CFTR ")
                && notes[0].ends_with("the TG on this copy is not known."),
            "{notes:?}"
        );
        let mut found = Vec::new();
        findings(&summary, true, &mut found);
        assert_eq!(found.len(), 2);
        assert!(
            found[0]
                .text
                .ends_with(" CFTR 5T (c.1210-12T[5]): the TG on this copy is not known."),
            "{}",
            found[0].text
        );
        assert!(!found[1].text.contains("5T"), "{}", found[1].text);
    }

    #[test]
    fn a_weak_or_flagged_call_is_never_a_plain_pathogenic_change() {
        let summary = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{
              "count":1, "by_stars":{}, "low_confidence":1, "call_floor":{"GQ":30,"DP":10},
              "hits":[
                {"chrom":"chr1","pos":100,"ref":"C","alt":"T","genotype":"hom","gene":"DEMOL",
                 "significance":"Pathogenic","stars":2,"gq":8,"dp":3,"low_confidence":true},
                {"chrom":"chr2","pos":200,"ref":"C","alt":"T","genotype":"het","gene":"DEMOF",
                 "significance":"Pathogenic","stars":2,"gq":60,"dp":40,"low_confidence":false,
                 "cdna":{"check":"flagged","note":"possible cDNA/transgene contamination: check the reads",
                   "alt_reads":"12","alt_clipped":"9","ref_reads":"30","ref_clipped":"1","construct":null}},
                {"chrom":"chr3","pos":300,"ref":"C","alt":"T","genotype":"het","gene":"DEMOC",
                 "significance":"Pathogenic","stars":2,"gq":60,"dp":40,"low_confidence":false,
                 "cdna":{"check":"clear","note":"","alt_reads":"12","alt_clipped":"0","ref_reads":"30","ref_clipped":"0","construct":null}}
              ]}}}}"#,
        )
        .unwrap();
        let mut found = Vec::new();
        findings(&summary, false, &mut found);
        let one = |gene: &str| {
            let f = found
                .iter()
                .find(|f| f.title.ends_with(gene))
                .unwrap_or_else(|| panic!("no finding for {gene}"));
            (f.title.clone(), f.text.clone())
        };
        let (title, text) = one("DEMOL");
        assert_eq!(title, "Low-confidence ClinVar match in DEMOL");
        assert!(!text.contains("this genome has"), "{text}");
        assert!(
            text.contains(
                "tentative call is two copies, but it is a low-confidence call (GQ 8, DP 3)"
            ),
            "{text}"
        );
        assert!(text.contains("Confirm it with clinical testing"), "{text}");
        let (title, text) = one("DEMOF");
        assert_eq!(title, "Possible cDNA contamination: ClinVar match in DEMOF");
        assert!(!text.contains("this genome has"), "{text}");
        assert!(
            text.contains("the read check flagged it: possible cDNA/transgene contamination"),
            "{text}"
        );
        // A confident call keeps its plain wording.
        let (title, text) = one("DEMOC");
        assert_eq!(title, "Pathogenic change in DEMOC");
        assert!(text.contains("this genome has one copy"), "{text}");
    }

    #[test]
    fn mutyh_pair_with_no_carrier_card_discloses_phase_uncertainty() {
        let hits = [100, 200].map(|pos| format!(
            r#"{{"gene":"MUTYH","chrom":"chr1","pos":{pos},"ref":"T","alt":"A","genotype":"het","significance":"Pathogenic","stars":2}}"#
        ));
        let mut found = Vec::new();
        findings(&summary_with_hits(&hits), false, &mut found);
        assert_eq!(found.len(), 2);
        for row in found {
            assert!(
                row.text.contains("More than one MUTYH variant"),
                "{}",
                row.text
            );
            assert!(!row.text.contains("this genome has one copy"));
        }
    }

    /// Without a read-check table the card says it once and each finding says
    /// it. A checked hit has neither.
    #[test]
    fn standalone_clinvar_displays_origin_on_the_card_and_finding() {
        let summary = summary_with_hits(&[r#"{"chrom":"chr17","pos":7670000,"ref":"C","alt":"T",
            "genotype":"het","gene":"TP53","significance":"Pathogenic","stars":2,
            "origin_unresolved":true,"allele_fraction":0.225,"fraction_source":"FORMAT/AD"}"#
            .into()]);
        let mut found = Vec::new();
        findings(&summary, false, &mut found);
        let note = "allele fraction 22.5% (FORMAT/AD), origin unresolved";
        let has_note = |v: &Value| {
            pycompat::json::dumps(v, &pycompat::json::Dump::default())
                .unwrap()
                .contains(note)
        };
        assert!(found[0].evidence.iter().any(has_note));
        assert!(has_note(&card(&summary).unwrap().table.unwrap()));
    }

    #[test]
    fn a_hit_no_one_checked_says_so_on_the_card_and_the_finding() {
        let look = |section: &str, hit: &str| {
            let summary = Summary::parse(&format!(
                r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"by_stars":{{}}{section},
                "hits":[{{"chrom":"chr2","pos":200,"ref":"C","alt":"T","genotype":"het","gene":"DEMOA",
                "significance":"Pathogenic","stars":2{hit}}}]}}}}}}}}"#
            ))
            .unwrap();
            let mut found = Vec::new();
            findings(&summary, false, &mut found);
            let said = found[0]
                .evidence
                .contains(&strings(["Read check", cdna::NOT_CHECKED]));
            let lines = card(&summary).unwrap().lines;
            let note = lines.iter().any(|l| l.contains("No hit was checked"));
            (note, said, found[0].title.clone(), found[0].level)
        };
        let (note, said, title, level) = look("", "");
        assert!(note && said);
        let clear = r#","cdna":{"check":"clear","note":"","alt_reads":"12","alt_clipped":"0","ref_reads":"30","ref_clipped":"0","construct":null}"#;
        let checked = look(r#","cdna_flagged":0"#, clear);
        // The state changes no title and no level.
        assert_eq!(checked, (false, false, title, level));
    }

    #[test]
    fn a_title_names_the_gene_the_variant_is_in() {
        let summary = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{
              "count":2, "by_stars":{}, "low_confidence":0, "call_floor":{"GQ":30,"DP":10},
              "hits":[
                {"chrom":"chr2","pos":47808144,"ref":"C","alt":"A","genotype":"het",
                 "gene":"MSH6,FBXO11","genes_elsewhere":["MSH6"],"gene_note":"the variant is not in MSH6",
                 "significance":"Pathogenic","stars":1,"gq":60,"dp":35,"low_confidence":false},
                {"chrom":"chr2","pos":47806800,"ref":"C","alt":"A","genotype":"het","gene":"MSH6,FBXO11",
                 "significance":"Pathogenic","stars":1,"gq":60,"dp":35,"low_confidence":false}
              ]}}}}"#,
        )
        .unwrap();
        let mut found = Vec::new();
        findings(&summary, true, &mut found);
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].title, "Pathogenic change in FBXO11");
        assert!(
            found[0]
                .text
                .contains("ClinVar lists this change in FBXO11 as")
        );
        assert!(
            found[0]
                .text
                .ends_with("ClinVar also names another gene: the variant is not in MSH6.")
        );
        assert_eq!(found[1].title, "Pathogenic change in MSH6,FBXO11");
        // The card's table gives the reason too.
        let table = card(&summary).unwrap().table.unwrap();
        let genes: Vec<String> = rows(val(&table, "rows"))
            .iter()
            .map(|r| text(&list(r)[0]))
            .collect();
        assert_eq!(
            genes,
            ["MSH6,FBXO11 (the variant is not in MSH6)", "MSH6,FBXO11"]
        );
        assert!(!found[1].text.contains("another gene"));
    }

    #[test]
    fn an_unchecked_list_says_why() {
        let shown = card(&summary(
            r#", "conflicting": {"checked": false, "note": "not checked: run setup.sh --refresh clinvar", "count": null, "hits": []}"#,
        ))
        .unwrap();
        assert!(shown.facts.contains(&strings([
            clinvar::CONFLICTING_TITLE,
            "not checked: run setup.sh --refresh clinvar"
        ])));
    }
}
