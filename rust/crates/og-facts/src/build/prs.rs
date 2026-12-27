use og_summary::prs::{MIN_WEIGHT_PCT, weight_note};
use pycompat::fmt::fixed_below;
use pycompat::json::Value;

use super::{Ctx, get, has_older, list, number, obj, origin, put, s, section, text};
use crate::rules::{clean_text, fact_id};

/// The share of a score's variants, in percent, that a medium confidence needs.
const MEDIUM_MATCH_PCT: f64 = 90.0;

/// The polygenic scores of step 25.
pub(super) fn prs_facts(ctx: &mut Ctx<'_>, summary: &Value) {
    let Some(prs) = section(summary, "prs") else {
        return;
    };
    // pgsc_calc's own low-confidence flag on the reference-group match, or
    // a sample between two groups (og summary collect sets it then too):
    // the percentile may rank the person among the wrong group.
    let low_match = ["low_confidence", "mixed"]
        .iter()
        .any(|k| text(prs, &["ancestry", k]) == Some("True"));
    let old_match = has_older(summary, "prs", "_ancestry.tsv");
    for row in list(prs, &["scores"]) {
        let (Some(pgs), Some(pct)) = (text(row, &["pgs_id"]), number(get(row, &["percentile"])))
        else {
            continue;
        };
        if !pgs.starts_with("PGS") {
            continue;
        }
        let condition = text(row, &["condition"]).unwrap_or_default();
        let group = text(row, &["group"]).unwrap_or("reference");
        // Step 25's `evaluated_in` holds only the groups whose published odds
        // or hazard ratio the report prints (assets/pgs_scores.tsv), not every
        // group the PGS Catalog evaluated the score in: a score evaluated by
        // R2 or AUC alone has none. So the basis and `effect_evaluated_in` say
        // what the list is, and `evaluated_in` keeps its v1 name with the same
        // value.
        let evaluated: Vec<Value> = list(row, &["evaluated_in"]).to_vec();
        let effect_shown = evaluated.iter().any(|e| e == &s(group));
        let raw_matched = match (number(get(row, &["matched"])), number(get(row, &["total"]))) {
            (Some(m), Some(t)) if t > 0.0 => Some(m / t * 100.0),
            _ => None,
        };
        // The limit is tested on the unrounded share, so 89.96% is never medium.
        // One decimal would show it as 90%, so it keeps a second one.
        let under_limit = raw_matched.is_some_and(|m| m < MEDIUM_MATCH_PCT);
        let mut matched = raw_matched.map(|p| (p * 10.0).round() / 10.0);
        let mut limit_note = String::new();
        if let Some(raw) = raw_matched.filter(|_| under_limit)
            && matched.is_some_and(|m| m >= MEDIUM_MATCH_PCT)
        {
            matched = fixed_below(raw, 2, MEDIUM_MATCH_PCT).parse().ok();
            limit_note = format!(", under the {MEDIUM_MATCH_PCT}% limit for medium confidence");
        }
        let weight =
            number(get(row, &["weight_matched_pct"])).filter(|w| (0.0..=100.0).contains(w));
        let low_weight = weight.is_some_and(|w| w < MIN_WEIGHT_PCT);
        let conf = if raw_matched.is_some()
            && !under_limit
            && !low_weight
            && effect_shown
            && !low_match
            && !old_match
        {
            "medium"
        } else {
            "low"
        };
        let mut basis = format!(
            "matched {} of the score's variants{limit_note}; {group}: a published OR/HR for this group is {}",
            matched.map_or("an unknown share".to_owned(), |m| format!("{m}%")),
            if effect_shown { "shown" } else { "not shown" }
        );
        let mut limitations = vec![s(&format!(
            "A percentile within the {group} reference group, not an absolute risk."
        ))];
        if low_match {
            basis += "; the reference-group assignment is low confidence";
            limitations.push(s(&format!(
                "The match to the {group} reference group is low confidence, so the percentile may rank you among the wrong group."
            )));
        }
        if old_match {
            basis += "; the check of the reference-group match is from an earlier run";
        }
        let mut value = obj([
            ("condition", s(&clean_text(condition))),
            ("pgs_id", s(pgs)),
            ("percentile", Value::Float(pct)),
            ("most_similar_pop", s(group)),
            ("effect_evaluated_in", Value::Array(evaluated.clone())),
            ("evaluated_in", Value::Array(evaluated)),
        ]);
        if let Some(w) = weight {
            put(&mut value, "weight_matched_pct", Value::Float(w));
            basis += &format!(", {}", weight_note(w));
            limitations.push(s("Squared effect weight (Σβ²) measures coverage, not accuracy or variance explained. A missing large weight can shift the score."));
        }
        if let Some(m) = matched {
            put(&mut value, "matched_pct", Value::Float(m));
        }
        // A score built for one sex, and the chrX rows left out of it, as
        // the reports show them (og prs table's Applies_To, Sex_Check, ChrX).
        let applies_to = text(row, &["applies_to"]).filter(|a| matches!(*a, "female" | "male"));
        if let Some(a) = applies_to {
            put(&mut value, "applies_to", s(a));
        }
        let sex_check = text(row, &["sex_check"]).filter(|c| !matches!(*c, "" | "."));
        if let Some(c) = sex_check {
            put(&mut value, "sex_check", s(c));
        }
        if let (Some(a), Some(og_summary::prs::SEX_NOT_DECLARED)) = (applies_to, sex_check) {
            let who = if a == "female" { "women" } else { "men" };
            limitations.push(s(&format!(
                "This score was built for {who} only. No sex was declared for this sample, so the percentile is shown whatever the sample's sex."
            )));
        }
        if let Some(x) = text(row, &["chrx"]).filter(|x| x.contains("left out")) {
            let text = if x.contains("scored") {
                format!(
                    "Some variants of this score on chrX were not scored ({x}), so the omitted chrX variants did not contribute to the percentile."
                )
            } else {
                format!(
                    "Variants of this score on chrX were not scored ({x}), so the percentile rests on the other variants only."
                )
            };
            limitations.push(s(&clean_text(&text)));
        }
        let adult = condition.to_lowercase().contains("alzheimer");
        // The cells of og-render/src/sections/prs.rs: a whole number from 1 to
        // 99. Its ">99" and "<1" are words here, because "higher than >99%" is
        // not a sentence.
        let rank = if pct > 99.0 {
            format!("in the top 1% of the {group} reference group")
        } else if pct < 1.0 {
            format!("in the lowest 1% of the {group} reference group")
        } else {
            format!(
                "higher than {}% of the {group} reference group",
                pct.round() as i64
            )
        };
        let mut headline = format!("{rank} for this score.");
        if let Some((z, p)) = number(get(row, &["z_norm2"]))
            .zip(number(get(row, &["percentile_norm2"])).filter(|p| (0.0..=100.0).contains(p)))
        {
            put(&mut value, "z_norm2", Value::Float(z));
            // `percentile_norm2` is not written: OwnHealth up to 1.0.6 removes
            // the rank and the Z values of a score it refuses, but it does not
            // know this field and would keep it. The summary gives the rank.
            let shown = og_summary::prs::whole_percentile(p);
            let adjusted = format!("PCA-adjusted percentile {shown} (Z_norm2 {z:.2}).");
            headline = if low_match {
                format!("{adjusted} Group rank: {headline}")
            } else {
                format!("Group rank: {headline} {adjusted}")
            };
            limitations.push(s("The PCA-adjusted percentile assumes a normal distribution. It cannot establish personal risk or prediction accuracy across groups."));
        }
        let mut fact = obj([
            ("id", s(&fact_id("prs", "", pgs))),
            ("category", s("prs")),
            ("value", value),
            (
                "summary",
                s(&clean_text(&format!("{condition}: {headline}"))),
            ),
            (
                "evidence",
                obj([
                    ("level", s("E3")),
                    ("native", s(&format!("PGS Catalog score {pgs}"))),
                    ("tools", Value::Array(vec![s("pgsc_calc")])),
                ]),
            ),
            (
                "confidence",
                obj([("level", s(conf)), ("basis", s(&basis))]),
            ),
            ("limitations", Value::Array(limitations)),
        ]);
        put(
            &mut fact,
            "sensitivity",
            if adult {
                obj([
                    ("level", s("adult_onset")),
                    ("reason", s("Alzheimer's disease score")),
                ])
            } else {
                obj([("level", s("normal"))])
            },
        );
        put(&mut fact, "origin", origin(summary, "prs", "25"));
        ctx.push(fact);
    }
}

/// Explanation when step 25 ran (`state == "ok"`) but no score had an exported
/// percentile (e.g. all percentiles withheld on variants-only VCFs or below overlap).
fn withheld_prs_note(prs: &Value) -> String {
    let withheld_reason = list(prs, &["scores"])
        .iter()
        .filter_map(|row| text(row, &["percentile_note"]))
        .find(|n| !n.is_empty());
    match withheld_reason {
        Some(why) => {
            format!("polygenic scores (step 25) ran, but no percentile was exported ({why})")
        }
        None => "polygenic scores (step 25) ran, but no score produced a percentile".to_owned(),
    }
}

/// Panel-scoped `not_assessed` coverage row for PRS when step 25 ran with all
/// percentiles withheld.
pub(super) fn prs_not_assessed_coverage(summary: &Value, facts_emitted: usize) -> Option<Value> {
    let prs = section(summary, "prs")?;
    if facts_emitted > 0 {
        return None;
    }
    Some(obj([
        ("scope", s("panel")),
        ("id", s("prs")),
        ("panel", s("other")),
        ("state", s("not_assessed")),
        ("reason", s("other")),
        ("note", s(&withheld_prs_note(prs))),
    ]))
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::super::{Genome, SvCoverage};
    use super::*;
    use crate::panels::Panels;

    #[test]
    fn prs_not_assessed_coverage_reads_percentile_note_as_panel_not_assessed() {
        let summary = pycompat::json::loads(
            r#"{"sections":{"prs":{"state":"ok","source":"prs/S_prs_summary.tsv","data":{"scores":[
                {"pgs_id":"PGS000018","condition":"Coronary artery disease","percentile":"NA",
                 "group":"EUR","matched":"9500","total":"10000","evaluated_in":["EUR"],
                 "percentile_note":"percentile withheld: genotypes list variants only"}
            ]}}}}"#,
        )
        .unwrap();
        let row = prs_not_assessed_coverage(&summary, 0).expect("panel coverage row");
        assert_eq!(text(&row, &["scope"]), Some("panel"));
        assert_eq!(text(&row, &["id"]), Some("prs"));
        assert_eq!(text(&row, &["panel"]), Some("other"));
        assert_eq!(text(&row, &["state"]), Some("not_assessed"));
        assert_eq!(text(&row, &["reason"]), Some("other"));
        let note = text(&row, &["note"]).unwrap();
        assert!(
            note.contains("percentile withheld: genotypes list variants only"),
            "{note}"
        );
        assert!(prs_not_assessed_coverage(&summary, 1).is_none());
    }

    struct NoGenome;
    impl Genome for NoGenome {
        fn get(&mut self, chrom: &str, _: u64, _: u64) -> Result<Vec<u8>, String> {
            Err(format!("no reference in this test: {chrom}"))
        }
    }

    /// The fact of one EUR score with a published effect.
    fn score_fact(percentile: &str, matched: &str, total: &str) -> Value {
        let summary = pycompat::json::loads(&format!(
            r#"{{"sections":{{"prs":{{"state":"ok","source":"prs/S_prs_summary.tsv","data":{{"scores":[
                {{"pgs_id":"PGS000018","condition":"Coronary artery disease","percentile":"{percentile}",
                 "group":"EUR","matched":"{matched}","total":"{total}","evaluated_in":["EUR"]}}
            ]}}}}}}}}"#
        ))
        .unwrap();
        from_summary(&summary)
    }

    #[test]
    fn missing_weight_limits_confidence_and_mixed_ancestry_leads_with_pca() {
        for (mixed, w, expected) in [
            ("False", 40.0, "low"),
            ("False", 89.99, "low"),
            ("False", 90.0, "medium"),
            ("True", 99.0, "low"),
        ] {
            let summary=pycompat::json::loads(&format!(r#"{{"sections":{{"prs":{{"state":"ok","data":{{"ancestry":{{"mixed":"{mixed}"}},"scores":[
                {{"pgs_id":"PGS000018","condition":"Trait","percentile":"95","group":"EUR",
                 "matched":"99","total":"100","weight_matched_pct":{w},"evaluated_in":["EUR"],"z_norm2":0,"percentile_norm2":50}}
            ]}}}}}}}}"#)).unwrap();
            let f = from_summary(&summary);
            assert_eq!(text(&f, &["confidence", "level"]), Some(expected));
            assert_eq!(number(get(&f, &["value", "percentile"])), Some(95.));
            assert!(get(&f, &["value", "percentile_norm2"]).is_none());
            assert_eq!(number(get(&f, &["value", "z_norm2"])), Some(0.));
            assert_eq!(number(get(&f, &["value", "weight_matched_pct"])), Some(w));
            assert_eq!(
                text(&f, &["summary"]).unwrap().starts_with("Trait: PCA"),
                mixed == "True"
            );
            assert_eq!(
                text(&f, &["confidence", "basis"])
                    .unwrap()
                    .contains("missing"),
                w < 90.
            );
        }
    }

    fn from_summary(summary: &Value) -> Value {
        let panels = Panels::default();
        let mut genome = NoGenome;
        let mut ctx = Ctx {
            panels: &panels,
            genome: &mut genome,
            facts: Vec::new(),
            structural: Vec::new(),
            sv: SvCoverage::default(),
            ids: HashSet::new(),
            warnings: Vec::new(),
            vcf_only: false,
            left_out: Vec::new(),
        };
        prs_facts(&mut ctx, summary);
        assert_eq!(ctx.facts.len(), 1);
        ctx.facts.remove(0)
    }

    #[test]
    fn pca_extremes_use_bounded_labels() {
        for (z, p, label) in [(4.0, 100.0, ">99"), (-4.0, 0.0, "<1"), (1.0, 84.1, "84")] {
            let summary = pycompat::json::loads(&format!(
                r#"{{"sections":{{"prs":{{"state":"ok","data":{{"scores":[
                    {{"pgs_id":"PGS000018","condition":"Trait","percentile":"95",
                     "group":"EUR","z_norm2":{z},"percentile_norm2":{p}}}
                ]}}}}}}}}"#
            ))
            .unwrap();
            let f = from_summary(&summary);
            let headline = text(&f, &["summary"]).unwrap();
            assert!(
                headline.contains(&format!("PCA-adjusted percentile {label} (Z_norm2 {z:.2})")),
                "{headline}"
            );
            assert!(get(&f, &["value", "percentile_norm2"]).is_none());
        }
    }

    /// A reader that refuses a score removes its summary and its position
    /// fields. So the position stays out of the texts such a reader keeps.
    #[test]
    fn a_position_is_only_in_the_summary_and_the_fields_a_reader_can_remove() {
        for (case, ancestry, group, matched, weight) in [
            ("normal", "", "EUR", "99", 97.0),
            ("low match", "", "EUR", "71", 97.0),
            ("low weight", "", "EUR", "99", 40.0),
            ("mixed", r#""mixed":"True""#, "EUR", "99", 97.0),
            (
                "low confidence",
                r#""low_confidence":"True""#,
                "EUR",
                "99",
                97.0,
            ),
            ("group not evaluated", "", "AFR", "99", 97.0),
        ] {
            let summary = pycompat::json::loads(&format!(
                r#"{{"sections":{{"prs":{{"state":"ok","data":{{"ancestry":{{{ancestry}}},"scores":[
                    {{"pgs_id":"PGS000018","condition":"Trait","percentile":"91.3","group":"{group}",
                     "matched":"{matched}","total":"100","weight_matched_pct":{weight},"evaluated_in":["EUR"],
                     "z_norm2":1.234,"percentile_norm2":88.7}}
                ]}}}}}}}}"#
            ))
            .unwrap();
            let f = from_summary(&summary);
            let rank = format!(
                "Group rank: higher than 91% of the {group} reference group for this score."
            );
            let adjusted = "PCA-adjusted percentile 89 (Z_norm2 1.23).";
            let said = if ancestry.is_empty() {
                format!("Trait: {rank} {adjusted}")
            } else {
                format!("Trait: {adjusted} {rank}")
            };
            assert_eq!(text(&f, &["summary"]), Some(said.as_str()), "{case}");
            assert!(get(&f, &["value", "percentile_norm2"]).is_none(), "{case}");
            assert_eq!(
                number(get(&f, &["value", "z_norm2"])),
                Some(1.234),
                "{case}"
            );
            let kept: Vec<&str> = list(&f, &["limitations"])
                .iter()
                .map(|l| text(l, &[]).unwrap())
                .chain(text(&f, &["confidence", "basis"]))
                .collect();
            assert!(kept.len() >= 4, "{case}: {kept:?}");
            for position in ["91", "88.7", "89", "1.23"] {
                assert!(
                    kept.iter().all(|t| !t.contains(position)),
                    "{case}: {position} in {kept:?}"
                );
            }
        }
    }

    #[test]
    fn a_percentile_at_either_end_reads_as_a_sentence() {
        for (percentile, rank) in [
            ("99.6", "in the top 1% of the EUR reference group"),
            ("99.01", "in the top 1% of the EUR reference group"),
            ("99", "higher than 99% of the EUR reference group"),
            ("88.4", "higher than 88% of the EUR reference group"),
            ("1", "higher than 1% of the EUR reference group"),
            ("0.99", "in the lowest 1% of the EUR reference group"),
            ("0", "in the lowest 1% of the EUR reference group"),
        ] {
            let fact = score_fact(percentile, "9500", "10000");
            assert_eq!(
                text(&fact, &["summary"]),
                Some(format!("Coronary artery disease: {rank} for this score.").as_str()),
                "percentile {percentile}"
            );
        }
    }

    #[test]
    fn a_share_just_under_the_limit_does_not_read_as_the_limit() {
        for (matched, total, share, level) in [
            ("8996", "10000", 89.96, "low"),
            ("899999", "1000000", 89.99, "low"),
            ("8994", "10000", 89.9, "low"),
            ("9000", "10000", 90.0, "medium"),
            ("9004", "10000", 90.0, "medium"),
        ] {
            let fact = score_fact("88.4", matched, total);
            let note = if (89.95..90.0).contains(&share) {
                ", under the 90% limit for medium confidence"
            } else {
                ""
            };
            assert_eq!(
                text(&fact, &["confidence", "basis"]),
                Some(
                    format!(
                        "matched {share}% of the score's variants{note}; EUR: a published OR/HR for this group is shown"
                    )
                    .as_str()
                ),
                "{matched} of {total}"
            );
            assert_eq!(text(&fact, &["confidence", "level"]), Some(level));
            assert_eq!(
                number(get(&fact, &["value", "matched_pct"])),
                Some(share),
                "{matched} of {total}"
            );
        }
    }
}
