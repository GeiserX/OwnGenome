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
            let copies = copies(h, genotype);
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
            .viewer(locus(h));
            finding.af = val(h, "af").clone();
            Ok(Some(finding))
        });
    }
}

/// What the genotype word says of the copies that carry the change. A
/// mitochondrial call has no diploid copy count. On chrX or chrY outside
/// the pseudoautosomal regions a summary says `hemizygous` only on one
/// measured copy, keeping the GT as called beside it (`gt`), and never
/// `hom`: a `hom` there is from an older summary that measured no copies,
/// so it gives no copy count. A call it could not count says so in its
/// own words, which are shown as they are.
fn copies(h: &Value, genotype: &Value) -> String {
    let chrom = text(val(h, "chrom"));
    let mito = matches!(chrom.strip_prefix("chr").unwrap_or(&chrom), "M" | "MT");
    let sex_chrom = matches!(chrom.strip_prefix("chr").unwrap_or(&chrom), "X" | "Y")
        && match val(h, "pos") {
            Value::Int(p) => u64::try_from(*p).is_ok_and(|p| og_io::one_copy(chrom.as_bytes(), p)),
            _ => true,
        };
    match str_val(genotype) {
        "hom" | "het" | "hemizygous" if mito => {
            "it in its mitochondrial DNA (a copy count does not apply there)".into()
        }
        "hom" if sex_chrom => {
            "no reference allele called (an older summary that did not measure the copies of this chromosome)".into()
        }
        "hom" => "two copies".into(),
        "het" => "one copy".into(),
        "hemizygous" => match val(h, "gt") {
            Value::Str(gt) if !gt.is_empty() => format!(
                "one copy (hemizygous: one copy of this chromosome measured; GT {gt} as called)"
            ),
            _ => "one copy (hemizygous: one copy of this chromosome measured)".into(),
        },
        _ => text_or(genotype, "genotype not given"),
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
    fn copies_follow_the_locus_and_never_say_two_on_one_x() {
        let summary = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"ok","data":{
              "count":6, "by_stars":{}, "low_confidence":0, "call_floor":{"GQ":20,"DP":8},
              "hits":[
                {"chrom":"chrX","pos":101000000,"ref":"C","alt":"T","genotype":"hemizygous","gt":"1/1","gene":"DEMOX",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30},
                {"chrom":"chrX","pos":101000200,"ref":"C","alt":"T","gene":"DEMOU","gt":"1/1",
                 "genotype":"no reference allele called (GT 1/1; two copies of chrX measured, but how the file was called there is not recorded)",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30},
                {"chrom":"chrX","pos":101000100,"ref":"C","alt":"T","genotype":"hom","gene":"DEMOL",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30},
                {"chrom":"chrX","pos":100000,"ref":"C","alt":"T","genotype":"hom","gene":"DEMOP",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30},
                {"chrom":"chrM","pos":3000,"ref":"C","alt":"T","genotype":"hom","gene":"DEMOM",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30},
                {"chrom":"chr1","pos":100,"ref":"C","alt":"T","genotype":"hom","gene":"DEMOA",
                 "significance":"Pathogenic","stars":2,"gq":50,"dp":30}
              ]}}}}"#,
        )
        .unwrap();
        let mut found = Vec::new();
        findings(&summary, false, &mut found);
        let text = |gene: &str| {
            found
                .iter()
                .find(|f| f.title.ends_with(gene))
                .unwrap_or_else(|| panic!("no finding for {gene}"))
                .text
                .clone()
        };
        // The measured basis and the GT as called.
        assert!(
            text("DEMOX").contains(
                "this genome has one copy (hemizygous: one copy of this chromosome measured; GT 1/1 as called)"
            ),
            "{}",
            text("DEMOX")
        );
        // Two measured copies with no record of how the file was called:
        // the summary's own words, never two copies.
        assert!(
            text("DEMOU").contains(
                "no reference allele called (GT 1/1; two copies of chrX measured, but how the file was called there is not recorded)"
            ),
            "{}",
            text("DEMOU")
        );
        assert!(
            !text("DEMOU").contains("two copies (") && !text("DEMOU").contains("has two copies"),
            "{}",
            text("DEMOU")
        );
        // A hom on one-copy X is from an older summary that measured none.
        assert!(
            !text("DEMOL").contains("has two copies"),
            "{}",
            text("DEMOL")
        );
        assert!(
            text("DEMOL").contains(
                "no reference allele called (an older summary that did not measure the copies of this chromosome)"
            ),
            "{}",
            text("DEMOL")
        );
        // chrM has no diploid copy count.
        assert!(
            !text("DEMOM").contains("has two copies"),
            "{}",
            text("DEMOM")
        );
        assert!(
            text("DEMOM").contains("mitochondrial DNA"),
            "{}",
            text("DEMOM")
        );
        // A PAR and an autosome keep two copies.
        assert!(
            text("DEMOP").contains("this genome has two copies"),
            "{}",
            text("DEMOP")
        );
        assert!(
            text("DEMOA").contains("this genome has two copies"),
            "{}",
            text("DEMOA")
        );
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
