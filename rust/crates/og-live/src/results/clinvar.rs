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

fn call(h: &D<'_>) -> Read<String> {
    let mut parts = Vec::new();
    let call = clinvar::call_text(h)?;
    if !call.is_empty() {
        parts.push(call);
    }
    if h.has("cdna") {
        parts.push(format!("reads: {}", cdna::cdna_text(h)?));
    }
    let combined = clinvar::combined_cell(h)?;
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
    let (held, below) = clinvar::call_quality_counts(&D::of(&sec))?;
    if held > 0 {
        out.fact(clinvar::CONFIRMATION_COUNT_LABEL, held.to_string());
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
    let mut table = Vec::new();
    let mut viewer = Vec::new();
    for h in hits.iter().take(HITS_SHOWN) {
        object_row(h)?;
        let hit = D::new(h, "ClinVar hit");
        table.push(vec![
            cell(val(h, "gene")),
            variant(h),
            cell(val(h, "genotype")),
            cell(val(h, "significance")),
            stars(h, "0")?,
            frequency(&hit)?,
            call(&hit)?,
        ]);
        viewer.push(locus(h));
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
    // A hit marked at a known lab-construct site: the site caveat, and the
    // hold when one was flagged by the read check, as step 06's log and
    // both reports say.
    let all: Vec<D<'_>> = hits.iter().map(|h| D::new(h, "ClinVar hit")).collect();
    for note in cdna::construct_notes(&all)? {
        out.lines.push(note.to_owned());
    }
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
    for h in rows(val(data(summary, "clinvar"), "hits"))
        .iter()
        .take(shown)
    {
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
            let (heading, detail) = if let Some(reason) = d.opt("call_evidence")? {
                (
                    format!("Unconfirmed ClinVar match in {}", text(gene)),
                    format!(
                        "ClinVar classifies this variant as {}. {}.",
                        text_or(significance, "").to_lowercase(),
                        reason.text()?
                    ),
                )
            } else if str_val(val(val(h, "cdna"), "check")) == "flagged" {
                // The cDNA read check flagged the reads (alt reads clipped
                // at an exon edge, as reads of construct DNA are): a match
                // to confirm, not a copy this genome is known to carry. og
                // flags at half the alt reads too, so the text gives the
                // counts, or "at least half" without them.
                let c = d.at("cdna")?;
                let clipped = match (c.s_or_none("alt_clipped")?, c.s_or_none("alt_reads")?) {
                    (a, n) if a != "None" && n != "None" => format!("{a} of {n} alt reads are"),
                    _ => "at least half of its alt reads are".to_owned(),
                };
                (
                    format!("Unconfirmed ClinVar match in {}", text(gene)),
                    format!(
                        "ClinVar lists this change in {} as {}. The cDNA read check flagged its reads: {clipped} clipped at an exon edge, as reads of construct DNA are, so this genome may not carry it. Confirm the call before reading it as {copies}.",
                        text(gene),
                        text_or(significance, "").to_lowercase()
                    ),
                )
            } else {
                (
                    format!(
                        "{} change in {}",
                        text_or(significance, "Pathogenic"),
                        text(gene)
                    ),
                    format!(
                        "ClinVar lists this change in {} as {}; this genome has {copies}. Whether it matters depends on how the gene is inherited: a genetic counsellor reads it with the rest of this report.",
                        text(gene),
                        text_or(significance, "").to_lowercase()
                    ),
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
            .evidence("Call", &s(&call(&d)?))
            .evidence(
                "Known lab-construct site",
                &if cdna::construct_past_cap(std::slice::from_ref(&d), 0)?.is_empty() {
                    Value::Null
                } else {
                    s(cdna::CONSTRUCT_CAVEAT)
                },
            )
            .evidence(
                "Held for confirmation",
                &match cdna::construct_notes(std::slice::from_ref(&d))?.get(1) {
                    Some(hold) => s(hold),
                    None => Value::Null,
                },
            )
            .viewer(locus(h));
            finding.af = val(h, "af").clone();
            Ok(Some(finding))
        });
    }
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
    fn a_hit_at_a_construct_site_carries_the_caveat_and_a_flagged_one_the_hold() {
        let checked = |check: &str, construct: &str| {
            Summary::parse(&format!(
                r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"by_stars":{{}},
                  "hits":[{{"chrom":"chr21","pos":1151,"ref":"A","alt":"C","genotype":"het","gene":"GENEX",
                    "significance":"Pathogenic","stars":2,
                    "cdna":{{"check":"{check}","note":"possible cDNA/transgene contamination: check the reads","alt_reads":8,"alt_clipped":0,"ref_reads":6,
                      "ref_clipped":0,"construct":{construct}}}}}]}}}}}}}}"#
            ))
            .unwrap()
        };
        let evidence = |summary: &Summary| {
            let mut found = Vec::new();
            findings(summary, true, &mut found);
            assert_eq!(found.len(), 1);
            found[0]
                .evidence
                .iter()
                .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
                .collect::<Vec<_>>()
        };
        let at_site = |construct: &str| checked("clear", construct);
        let site = at_site(r#""GENEX X1Y""#);
        let shown = card(&site).unwrap();
        assert!(
            shown.lines.contains(&cdna::CONSTRUCT_CAVEAT.to_owned()),
            "{:?}",
            shown.lines
        );
        // Clear reads: the site caveat, no hold.
        assert!(
            !shown
                .lines
                .iter()
                .any(|l| l.contains(cdna::CONSTRUCT_FLAGGED_HOLD)),
            "{:?}",
            shown.lines
        );
        assert!(
            !evidence(&site)
                .iter()
                .any(|e| e.contains(cdna::CONSTRUCT_FLAGGED_HOLD))
        );
        // Flagged reads at the site: the card and the finding hold it.
        let flagged = checked("flagged", r#""GENEX X1Y""#);
        assert!(
            card(&flagged)
                .unwrap()
                .lines
                .contains(&cdna::CONSTRUCT_FLAGGED_HOLD.to_owned())
        );
        assert!(
            evidence(&flagged).contains(&format!(
                "Held for confirmation: {}",
                cdna::CONSTRUCT_FLAGGED_HOLD
            )),
            "{:?}",
            evidence(&flagged)
        );
        // The finding's own words: a flagged call is an unconfirmed match,
        // never "this genome has one copy"; a clear one keeps them.
        let words = |summary: &Summary| {
            let mut found = Vec::new();
            findings(summary, true, &mut found);
            (found[0].title.clone(), found[0].text.clone())
        };
        for construct in [r#""GENEX X1Y""#, "null"] {
            let (title, text) = words(&checked("flagged", construct));
            assert_eq!(title, "Unconfirmed ClinVar match in GENEX", "{construct}");
            assert!(
                !text.contains("this genome has") && text.contains("may not carry it"),
                "{construct}: {text}"
            );
            let (title, text) = words(&checked("clear", construct));
            assert_eq!(title, "Pathogenic change in GENEX", "{construct}");
            assert!(
                text.contains("this genome has one copy"),
                "{construct}: {text}"
            );
        }
        // og flags at exactly half the alt reads too (ALT_SHARE_MIN): the
        // text gives the counts, never "most"; without counts, "at least half".
        let half = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{"count":1,"by_stars":{},
              "hits":[{"chrom":"chr21","pos":1151,"ref":"A","alt":"C","genotype":"het","gene":"GENEX",
                "significance":"Pathogenic","stars":2,
                "cdna":{"check":"flagged","note":"possible cDNA/transgene contamination: check the reads",
                  "alt_reads":12,"alt_clipped":6,"ref_reads":10,"ref_clipped":0,"construct":null}}]}}}}"#,
        )
        .unwrap();
        let (_, text) = words(&half);
        assert!(
            text.contains("6 of 12 alt reads are clipped at an exon edge")
                && !text.contains("most"),
            "{text}"
        );
        let uncounted = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{"count":1,"by_stars":{},
              "hits":[{"chrom":"chr21","pos":1151,"ref":"A","alt":"C","genotype":"het","gene":"GENEX",
                "significance":"Pathogenic","stars":2,
                "cdna":{"check":"flagged","note":"possible cDNA/transgene contamination: check the reads",
                  "alt_reads":null,"alt_clipped":null,"ref_reads":null,"ref_clipped":null,"construct":null}}]}}}}"#,
        )
        .unwrap();
        let (_, text) = words(&uncounted);
        assert!(
            text.contains("at least half of its alt reads are clipped") && !text.contains("most"),
            "{text}"
        );
        // Flagged reads at no construct site: no site text.
        let off_site = checked("flagged", "null");
        assert!(!card(&off_site).unwrap().lines.iter().any(|l| {
            l.contains(cdna::CONSTRUCT_FLAGGED_HOLD) || l.contains(cdna::CONSTRUCT_CAVEAT)
        }));
        let ev = evidence(&site);
        assert!(
            ev.iter()
                .any(|e| e.contains("known lab-construct site (GENEX X1Y)")),
            "{ev:?}"
        );
        assert!(
            ev.contains(&format!(
                "Known lab-construct site: {}",
                cdna::CONSTRUCT_CAVEAT
            )),
            "{ev:?}"
        );
        // Control: a hit at no construct site gets neither.
        let plain = at_site("null");
        assert!(
            !card(&plain)
                .unwrap()
                .lines
                .contains(&cdna::CONSTRUCT_CAVEAT.to_owned())
        );
        assert!(
            !evidence(&plain)
                .iter()
                .any(|e| e.contains(cdna::CONSTRUCT_CAVEAT)),
            "control"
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
