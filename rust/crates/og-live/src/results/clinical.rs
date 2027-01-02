use super::clinvar::text_or_null;
use super::*;
use crate::widgets;
use og_render::model::need;
use og_render::sections::{
    acmg_sf, annotsv, carrier, cdna, clinvar::D, cn_intervals, comphet, couple, cpsr, exomiser,
    paralogs, parascopy, smn1, two_hits,
};
use og_summary::collect::genes::{self, CarrierEligibility, OneCopy, one_copy, symbols};
use og_summary::collect::phase::MultipleHits;

/// The live table's name for Exomiser's class: it is Exomiser's own
/// automatic class, and it counts the symptom match (as both reports
/// name it).
pub(crate) const EXOMISER_ACMG_COLUMN: &str = og_render::sections::exomiser::ACMG_COLUMN;

/// Where two of the class's criteria come from, under the table.
pub(crate) const EXOMISER_ACMG_LINE: &str = "The ACMG-style class is Exomiser's automatic one, not an independent classification of the variant: it adds PP4 at Moderate strength when the gene matches the symptom terms given, and PP5 (up to Strong) from ClinVar, so it changes with the terms. The criteria it applied to each variant are in brackets beside the class, and in the acmg_evidence column of the step's ranking table in the exomiser folder.";

fn sf_rows(summary: &Summary, sf: &Value) -> Read<Vec<acmg_sf::Row>> {
    if !truthy(sf) || truthy(val(sf, "unavailable")) {
        return Ok(Vec::new());
    }
    let consensus = truthy(val(data(summary, "annotsv"), "consensus"));
    acmg_sf::rows(&D::new(sf, "clinical.acmg_sf"), consensus)
}

fn carrier_rows(carrier: &Value) -> impl Iterator<Item = &Value> {
    rows(val(carrier, "carriers"))
        .iter()
        .chain(rows(val(carrier, "x_dominant_het")))
        .chain(rows(val(carrier, "hom_or_hemizygous")))
        .chain(rows(val(carrier, "uncertain")))
}

fn two_hit_genes(carrier: &Value) -> impl Iterator<Item = &Value> {
    rows(val(val(carrier, "two_hits"), "genes"))
        .iter()
        .filter(|g| !matches!(val(g, "clinical_assessment"), Value::Object(_)))
        .map(|g| {
            if matches!(g, Value::Str(_)) {
                g
            } else {
                val(g, "gene")
            }
        })
        .filter(|g| matches!(g, Value::Str(_)))
}

fn smn1_pair(summary: &Summary) -> &Value {
    val(data(summary, "paralogs"), "smn1")
}

const COUPLE_RERUN: &str = "Rerun step 39 for a condition-specific assessment.";

fn current_couple_assessment(row: &Value) -> bool {
    matches!(string(row, "genotype_model"), "." | "ar_het_cross")
}

/// The chance and the explanation of a couple row that is current. In a table
/// from before step 06's cDNA read check they hold only if its ClinVar
/// variants are confirmed, and say so ([`couple::OLD_TABLE`]).
fn couple_words(row: &Value) -> (Value, Value) {
    let (risk, why) = (val(row, "risk"), val(row, "explanation"));
    let unsaid = |k: &str| string(row, k).is_empty();
    if unsaid("own_cdna_check")
        && unsaid("partner_cdna_check")
        && let Some((risk, why)) = couple::old_table(
            [string(row, "own"), string(row, "partner_findings")],
            string(row, "genotype_model"),
            &text(risk),
            string(row, "explanation"),
        )
    {
        return (Value::Str(risk), Value::Str(why));
    }
    (risk.clone(), why.clone())
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "clinical-filter" => {
            let clinical = summary.section("clinical");
            if clinical.state.ran() {
                let d = clinical.data;
                let bi = val(d, "by_impact");
                out.fact(
                    "Variants after the clinical filter",
                    cell(val(d, "variants")),
                );
                out.fact(
                    "By impact (high / moderate / low)",
                    ["HIGH", "MODERATE", "LOW"]
                        .map(|k| default(bi, k, "0"))
                        .join(" / "),
                );
                out.fact("Genes", cell(val(d, "genes")));
            }
            if og_summary::secondary_findings::filtered(summary.root()) {
                return Ok(out);
            }
            let Some(record) = acmg_sf::selected(summary)? else {
                return Ok(out);
            };
            let sf = record.v;
            out.lines = acmg_sf::apart_lines(&record)?;
            if truthy(val(sf, "unavailable")) {
                out.attention = true;
            } else {
                let rows = sf_rows(summary, sf)?
                    .into_iter()
                    .map(|(gene, variant, kind, rule)| {
                        [gene, variant, kind, rule]
                            .into_iter()
                            .map(|t| cell(&s(&t)))
                            .collect()
                    })
                    .collect();
                out.table(&["Gene", "Variant", "Kind", "Rule"], rows);
                let high = if truthy(val(sf, "high_impact_checked")) {
                    format!(
                        "{}{}",
                        acmg_sf::high_rare(&record)?,
                        acmg_sf::high_apart(&record)?
                    )
                } else {
                    "not checked".into()
                };
                let version = text_or(val(sf, "version"), "ACMG SF");
                let (clinvar, suffix) = acmg_sf::clinvar_count(&record)?;
                out.fact(
                    format!("{version}: ClinVar P/LP in its genes"),
                    format!("{clinvar}{suffix}"),
                );
                out.fact("Rare HIGH-impact predictions for review", high);
                out.attention = ["clinvar_hits", "high_impact", "structural", "not_reported"]
                    .iter()
                    .any(|k| truthy(val(sf, k)));
            }
        }
        "cpsr" => {
            let sec = summary.section("cpsr");
            let d = sec.data;
            out.fact(
                "CPSR report",
                if truthy(val(d, "html_report")) {
                    "Ran"
                } else {
                    "No HTML"
                },
            );
            for (k, v) in fields(val(d, "classification")) {
                out.fact(k.replace('_', " "), cell(v));
            }
            let rows = array(d, "plp")?
                .iter()
                .map(|x| {
                    let mut r = row(x, &["gene", "variant", "final"]);
                    r.push(text_or(val(x, "clinvar"), "."));
                    r.push(
                        if truthy(val(x, "low_confidence")) {
                            "low confidence"
                        } else {
                            "."
                        }
                        .into(),
                    );
                    r
                })
                .collect();
            out.table(&["Gene", "Variant", "Final class", "ClinVar", "Call"], rows);
            let dbs = summary.get("databases").unwrap_or(&Value::Null);
            let hits = cpsr::clinvar_hits(summary);
            out.lines = cpsr::lines(&D::of(&sec), &D::new(dbs, "databases"), hits)?;
            out.links = vec!["cpsr"];
        }
        "slivar" => {
            let sec = summary.section("slivar");
            let d = sec.data;
            out.facts(
                d,
                &[
                    ("Prioritized variants", "prioritized"),
                    ("Compound-het candidate variants", "compound_het_variants"),
                    ("Compound-het candidate genes", "compound_het_genes"),
                ],
            );
            if get(d, "compound_het_phase").is_some() {
                out.lines = comphet::phase_text(&D::of(&sec))?;
            }
            if get(d, "same_codon").is_some() {
                out.lines.extend(comphet::codon_text(&D::of(&sec))?);
            } else if matches!(
                sec.state,
                og_render::model::State::Ok | og_render::model::State::Stale
            ) {
                out.lines.push(format!("  {}", comphet::SAME_CODON_MISSING));
            }
        }
        "exomiser" => {
            let d = summary.section("exomiser").data;
            let terms = array(d, "terms")?
                .iter()
                .map(|t| format!("{} ({})", text(val(t, "label")), text(val(t, "id"))))
                .collect::<Vec<_>>()
                .join(", ");
            out.fact("Symptoms searched", text_or(&s(&terms), "none"));
            let mut hits = Vec::new();
            let mut held = false;
            for g in array(d, "genes")? {
                object_row(g)?;
                let variants = array(g, "variants")?;
                let entries = if variants.is_empty() {
                    &[Value::Null]
                } else {
                    variants
                };
                for v in entries {
                    let mut r = row(g, &["rank", "gene", "moi", "exomiser_score"]);
                    r.push(if truthy(val(v, "hgvs")) {
                        cell(val(v, "hgvs"))
                    } else {
                        cell(val(v, "variant"))
                    });
                    r.extend(row(v, &["genotype"]));
                    // The class with the criteria Exomiser applied, so a
                    // class raised by PP4 or PP5 shows it.
                    r.push(if truthy(val(v, "acmg")) {
                        og_render::sections::exomiser::class_with_criteria(cell(val(v, "acmg")), v)
                    } else {
                        cell(val(v, "acmg"))
                    });
                    r.extend(row(v, &["disease"]));
                    // A genotyping-array call keeps its label beside the
                    // genotype, as the reports show it.
                    if let Value::Str(e) = val(v, "call_evidence")
                        && !e.is_empty()
                    {
                        held = true;
                        r[5] = format!("{} ({e})", r[5]);
                    }
                    hits.push(r);
                }
            }
            if !hits.is_empty() {
                out.lines = vec![EXOMISER_ACMG_LINE.to_owned()];
            }
            if held {
                out.lines.push(exomiser::ARRAY_NOTE.to_owned());
            }
            out.table(
                &[
                    "Rank",
                    "Gene",
                    "Inheritance",
                    "Score",
                    "Variant",
                    "Genotype",
                    EXOMISER_ACMG_COLUMN,
                    "Disease",
                ],
                hits,
            );
        }
        "carrier-list" => {
            let sec = summary.section("carrier");
            let d = sec.data;
            let hits = cpsr::clinvar_hits(summary);
            let pairs = unwitnessed_pairs(summary);
            let male = annotsv::male(summary);
            if truthy(val(d, "unavailable")) {
                out.lines = carrier::lines(&D::of(&sec), hits)?;
                out.attention = true;
            } else {
                // An older summary holds calls in `carriers` that are no
                // carrier findings: they are taken out before the count.
                let mut carriers = Vec::new();
                let mut x_dominant: Vec<&Value> = rows(val(d, "x_dominant_het")).iter().collect();
                let mut uncertain: Vec<&Value> = rows(val(d, "uncertain")).iter().collect();
                for c in array(d, "carriers")? {
                    match carrier::group(c, hits, &pairs, male) {
                        carrier::Group::Carrier => carriers.push(c),
                        carrier::Group::XDominant => x_dominant.push(c),
                        carrier::Group::Review => uncertain.push(c),
                    }
                }
                let calls = carriers
                    .iter()
                    .chain(&x_dominant)
                    .copied()
                    .chain(array(d, "hom_or_hemizygous")?)
                    .chain(uncertain.iter().copied());
                let rows: Vec<_> = calls
                    .map(|c| {
                        let mut cells = row(
                            c,
                            &[
                                "gene",
                                "variant",
                                "genotype",
                                "significance",
                                "stars",
                                "inheritance",
                                "condition",
                            ],
                        );
                        let held = str_val(val(c, "call_evidence"));
                        let meaning = carrier_interpretation(c).map(|(meaning, _)| meaning);
                        let mut result = match (meaning, held) {
                            (Some(meaning), "") => meaning.to_owned(),
                            (None, "") => ".".to_owned(),
                            (Some(meaning), held)
                                if meaning.trim_end_matches('.') != held.trim_end_matches('.') =>
                            {
                                format!("{}. {held}", meaning.trim_end_matches('.'))
                            }
                            (_, held) => held.to_owned(),
                        };
                        // The other gene the variant lies in.
                        if let Value::Str(note) = val(c, "gene_note") {
                            result = if result == "." {
                                note.clone()
                            } else {
                                format!("{}. {note}", result.trim_end_matches('.'))
                            };
                        }
                        let notes = two_hits::evidence_notes(&D::new(c, "carrier"))?;
                        if !notes.is_empty() {
                            result.push_str(&format!(" ({notes})"));
                        }
                        let why = carrier::held_note(&D::new(c, "carrier"), hits, &pairs, male)?;
                        if !why.is_empty() {
                            result = if result == "." {
                                why
                            } else {
                                format!("{result}; {why}")
                            };
                        }
                        let neighbour = str_val(val(c, "neighbour"));
                        if !neighbour.is_empty() {
                            result = if result == "." {
                                neighbour.to_owned()
                            } else {
                                format!("{result} ({neighbour})")
                            };
                        }
                        let unchecked = cdna::unchecked_mark(&D::new(c, "carrier"))?;
                        if !unchecked.is_empty() {
                            result = if result == "." {
                                cdna::NOT_CHECKED.to_owned()
                            } else {
                                result + &unchecked
                            };
                        }
                        cells.push(result);
                        Ok(cells)
                    })
                    .collect::<Read<Vec<_>>>()?;
                out.fact("Genes on the carrier list", cell(val(d, "genes_on_list")));
                out.fact("Carrier findings", carriers.len().to_string());
                let two = val(d, "two_hits");
                let genes = array(two, "genes")?;
                let genes_text = genes
                    .iter()
                    .map(|g| match g {
                        Value::Str(t) => t.clone(),
                        _ => default(g, "gene", "."),
                    })
                    .collect::<Vec<_>>()
                    .join(", ");
                out.fact(
                    "Genes with deletion and sequence findings",
                    text_or(&s(&genes_text), "none"),
                );
                out.table(
                    &[
                        "Gene",
                        "Variant",
                        "Genotype",
                        "Significance",
                        "Stars",
                        "Inheritance",
                        "Condition",
                        "Interpretation",
                    ],
                    rows,
                );
                let two = D::new(two, "carrier.two_hits");
                out.lines = two_hits::lines(Some(&two))?;
                if !x_dominant.is_empty() {
                    out.lines.push(carrier::X_DOMINANT_NOTE.to_owned());
                }
                out.attention =
                    !genes.is_empty() || !uncertain.is_empty() || !x_dominant.is_empty();
            }
        }
        "couple" => {
            let d = summary.section("couple").data;
            out.fact("Partner", cell(val(d, "partner")));
            let shared = array(d, "shared")?;
            let x_linked = array(d, "x_linked")?;
            out.fact("Shared-gene findings", shared.len().to_string());
            out.fact("X-linked findings", x_linked.len().to_string());
            out.fact(
                "Genes with findings in one partner",
                og_render::sections::couple::one_partner_only(
                    &default(d, "one_partner", "0"),
                    array(d, "one_partner_not_assessed")?.len(),
                ),
            );
            let unassessed = array(d, "one_partner_not_assessed")?;
            let unresolved = array(d, "unresolved")?;
            if !unassessed.is_empty() {
                out.fact(
                    "Genes with findings in one partner, the other not fully assessed",
                    unassessed.len().to_string(),
                );
            }
            if !unresolved.is_empty() {
                out.fact(
                    "Genes with unresolved findings, not counted as a change",
                    unresolved.len().to_string(),
                );
            }
            // The row's explanation says why it is not counted, and names
            // what was not assessed in the other partner: the card says it,
            // not only the finding page.
            out.lines = [
                ("one partner, the other not fully assessed", unassessed),
                ("unresolved, not counted as a change", unresolved),
            ]
            .into_iter()
            .flat_map(|(label, items)| {
                items.iter().map(move |x| {
                    format!(
                        "{}, {label}: {}",
                        cell(val(x, "gene")),
                        cell(&couple_words(x).1)
                    )
                })
            })
            .collect();
            let rows = [
                ("Both have findings", shared),
                ("X-linked", x_linked),
                ("One partner, the other not fully assessed", unassessed),
                ("Unresolved, not counted as a change", unresolved),
            ]
            .into_iter()
            .flat_map(|(label, items)| {
                items.iter().map(move |x| {
                    let current = current_couple_assessment(x);
                    vec![
                        label.to_owned(),
                        cell(val(x, "gene")),
                        if current {
                            cell(val(x, "condition"))
                        } else {
                            ".".to_owned()
                        },
                        if current {
                            cell(&couple_words(x).0)
                        } else {
                            COUPLE_RERUN.to_owned()
                        },
                        cell(val(x, "own")),
                        cell(val(x, "partner_findings")),
                    ]
                })
            })
            .collect();
            out.table(
                &[
                    "Result",
                    "Gene",
                    "Condition",
                    "Reproductive assessment",
                    "This person",
                    "Partner",
                ],
                rows,
            );
        }
        "paralogs" => {
            let parascopy = summary.section("parascopy");
            let pc = data(summary, "parascopy");
            if parascopy.state.ran() {
                // A row that cannot be read may be about the person's own
                // health: it draws attention too. It costs the card
                // that row only; a table that is no list costs the step's lines.
                let intervals = parascopy.get("cn_intervals")?;
                out.attention |=
                    cn_intervals::each_health_row(intervals).map_or(true, |r| !r.is_empty());
                out.lines = parascopy::page_lines(&parascopy).unwrap_or_else(|err| {
                    vec![format!(
                        "The lines of step 35 could not be drawn ({}): run step 35 again.",
                        error_kind(&err)
                    )]
                });
                if truthy(val(pc, "smn1_marker")) {
                    out.fact("SMN1 copies", default(val(pc, "smn1"), "text", "."));
                    out.fact(
                        "SMN1 g.27134T>G silent-carrier marker",
                        smn1::marker_state(val(pc, "smn1_marker"))?,
                    );
                }
            }
            let p = data(summary, "paralogs");
            if string(smn1_pair(summary), "agree") == "disagree"
                && let Some(verdict) = smn1::smn1_text(smn1_pair(summary))?
            {
                out.lines.push(format!("SMN1 by both tools: {verdict}"));
            }
            let genes = paralogs::worded(array(p, "genes")?);
            out.fields_table(
                &["Gene", "Copies", "Status", "Detail"],
                &genes,
                &["gene", "copy_number", "status", "detail"],
            );
            out.extra("widget", widgets::copies(&genes, pc));
        }
        _ => unreachable!(),
    }
    Ok(out)
}

pub(super) fn clinical_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let selected = acmg_sf::selected(summary);
    let selection_error = selected.as_ref().err();
    let sf_record = selected.as_ref().ok().and_then(Option::as_ref);
    let sf = sf_record.map_or(&Value::Null, |record| record.v);
    let car = data(summary, "carrier");
    let two_hit: BTreeSet<_> = two_hit_genes(car)
        .map(str_val)
        .filter(|g| !g.is_empty())
        .collect();
    let mut sf_list = text_or(val(sf, "version"), "ACMG SF");
    if matches!(val(sf, "high_impact_checked"), Value::Bool(false)) {
        sf_list = format!("{sf_list}; {}", acmg_sf::CLINVAR_ONLY);
    }
    let displayed = || -> Read<_> {
        let Some(sf_record) = sf_record else {
            return Ok(Vec::new());
        };
        let rows = sf_rows(summary, sf)?;
        // No rows means no card to read the marks from (step 23 did not
        // run, or the card is unavailable).
        let (counted, conditions) = if rows.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            (
                acmg_sf::counted(sf_record)?,
                acmg_sf::row_conditions(sf_record)?,
            )
        };
        Ok(rows
            .into_iter()
            .zip(counted)
            .zip(conditions)
            .map(|((r, counted), condition)| {
                (
                    acmg_sf::lede(&r.0, condition.as_deref(), counted),
                    counted,
                    r,
                )
            })
            .collect::<Vec<_>>())
    };
    match selection_error.cloned().map_or_else(displayed, Err) {
        Ok(rows) => {
            // The table lists the ClinVar hits first, in their order.
            let hits = super::rows(val(sf, "clinvar_hits"));
            // The SVs come last. Only a table in doubt holds them back, and
            // the genes stay as private as the act result they would be.
            let first_sv = rows
                .len()
                .saturating_sub(super::rows(val(sf, "structural")).len());
            for (i, (lede, counted, (gene, variant, genotype, why))) in rows.into_iter().enumerate()
            {
                let record = hits.get(i).filter(|_| counted).and_then(ClinvarPlp::of);
                let mut finding = Finding::new(
                    if counted { Level::Act } else { Level::Review },
                    "clinical-filter",
                    &["sf", &gene, &variant],
                    if counted {
                        format!("Secondary finding in {gene}")
                    } else {
                        format!("Variant to review in {gene}")
                    },
                    lede,
                )
                .gene(&s(&gene))
                .detail(format!(
                    "{gene} {variant} {}",
                    if genotype == "." { "" } else { &genotype }
                ))
                .variant(VariantKey::parse(&variant))
                .event_if_none(EventKey::parse(&variant))
                .clinvar_plp(record)
                .evidence("Variant", &s(&variant))
                .evidence("Genotype", &s(&genotype))
                .evidence("Reporting list", &s(&sf_list))
                .evidence(
                    if counted {
                        "Why it is reported"
                    } else {
                        "Evidence to review"
                    },
                    &s(&why),
                );
                finding.close_with_act = !counted && i >= first_sv;
                found.push(finding);
            }
        }
        Err(err) => found.push(unreadable(
            "clinical-filter",
            Level::Act,
            found.len(),
            error_kind(&err),
        )),
    }
    for row in rows(val(sf, "not_reported")) {
        if matches!(
            str_val(val(row, "severity")),
            "hypomorph" | "pseudodeficiency"
        ) {
            continue;
        }
        let rule_condition = str_val(val(row, "rule_condition"));
        let saved = str_val(val(row, "reason"));
        let held = match get(row, "call_evidence") {
            Some(Value::Str(held)) => Some(held.as_str()),
            _ => None,
        };
        let reason_is_hold =
            held.is_some_and(|held| held.trim_end_matches('.') == saved.trim_end_matches('.'));
        let reason = if !rule_condition.is_empty() {
            Some(rule_condition)
        } else if !reason_is_hold
            && (truthy(val(row, "condition_not_acmg")) || (held.is_some() && !saved.is_empty()))
        {
            Some(saved).filter(|text| !text.is_empty())
        } else if let Some(reason) = held {
            let gene = val(row, "gene");
            let g = text_or_null(gene);
            let variant = text_or_null(val(row, "variant"));
            let neighbour = val(row, "neighbour");
            let mut text = format!("{g} {variant}. {reason}.");
            if !str_val(neighbour).is_empty() {
                text.push(' ');
                text.push_str(og_summary::collect::clinvar::neighbour_plain_sentence(
                    str_val(neighbour),
                ));
            }
            found.push(
                Finding::new(
                    Level::Review,
                    "clinical-filter",
                    &["sf-apart", &g, &variant],
                    format!("Unconfirmed variant in {g}"),
                    text,
                )
                .gene(gene)
                .variant(VariantKey::parse(&variant))
                .evidence("Call", &s(reason))
                .evidence("Nearby call", neighbour),
            );
            continue;
        } else {
            og_summary::collect::phase::interpretation(row).map(|(meaning, _)| meaning)
        };
        if let Some(meaning) = reason {
            let gene = val(row, "gene");
            let g = text_or_null(gene);
            let variant = text_or_null(val(row, "variant"));
            let neighbour = val(row, "neighbour");
            let mut text = format!("{g} {variant}: {}.", meaning.trim_end_matches('.'));
            // Keep the confirmation hold beside a distinct gene-rule reason.
            if let Some(held) =
                held.filter(|held| held.trim_end_matches('.') != meaning.trim_end_matches('.'))
            {
                text.push_str(&format!(" {}.", held.trim_end_matches('.')));
            }
            if !str_val(neighbour).is_empty() {
                text.push(' ');
                text.push_str(og_summary::collect::clinvar::neighbour_plain_sentence(
                    str_val(neighbour),
                ));
            }
            let mut finding = Finding::new(
                Level::Review,
                "clinical-filter",
                &["sf-apart", &g, &variant],
                format!("{g}: {meaning}"),
                text,
            )
            .gene(gene)
            .variant(VariantKey::parse(&variant))
            .event_if_none(EventKey::parse(&variant))
            .evidence("Variant", &s(&variant))
            // The list that set it aside and why, which a finding merged
            // by variant keeps (the genes ClinVar lists a hit under).
            .evidence("Reporting list", &s(&sf_list))
            .evidence("Not reported", &s(meaning.trim_end_matches('.')))
            .evidence("Evidence gaps", val(row, "evidence_notes"))
            .evidence("Nearby call", neighbour)
            .elsewhere(val(row, "gene_elsewhere"));
            if let Some(held) = held {
                finding = finding.evidence("Call", &s(held));
            }
            found.push(finding);
        }
    }
    let cpsr = data(summary, "cpsr");
    let cpsr_rows = rows(val(cpsr, "plp"));
    // A row that only CPSR's own rules call P/LP, where the final class (a
    // trusted ClinVar record's) is not P/LP, is a disagreement and not a
    // P/LP row: it is not counted as one, but it keeps its classification
    // review (`cpsr_finding` gives a row whose final class is not P/LP
    // that review, never a P/LP finding).
    let own_class_only = rows(val(cpsr, "disagreements")).iter().filter(|x| {
        use og_summary::collect::cpsr::is_pathogenic_class;
        is_pathogenic_class(str_val(val(x, "cpsr")))
            && !is_pathogenic_class(str_val(val(x, "final")))
            && !cpsr_rows
                .iter()
                .any(|p| val(p, "gene") == val(x, "gene") && val(p, "variant") == val(x, "variant"))
    });
    for x in cpsr_rows.iter().chain(own_class_only) {
        add_row(found, "cpsr", Level::Review, || {
            object_row(x)?;
            Ok(Some(cpsr_finding(
                x,
                cpsr_rows,
                cpsr::clinvar_hits(summary),
            )))
        });
    }
    for gene in two_hit {
        // The alleles the carrier list reads in the gene: their ClinVar rows
        // are these two hits, not findings of their own.
        let alleles = carrier_rows(car)
            .filter(|c| str_val(val(c, "gene")) == gene && get(c, "call_evidence").is_none())
            .chain(
                rows(val(val(car, "two_hits"), "genes"))
                    .iter()
                    .filter(|g| str_val(val(g, "gene")) == gene),
            )
            .filter_map(|c| VariantKey::parse(&text_or_null(val(c, "variant"))))
            .collect();
        found.push(
            Finding::new(
                Level::Review,
                "carrier-list",
                &["two-hits", gene],
                format!("Deletion and sequence finding in {gene}"),
                format!("{gene}: {}.", og_summary::collect::phase::UNCLEAR),
            )
            .gene(&s(gene))
            .absorbs(alleles),
        );
    }
}

/// The disease ACMG SF lists `gene` for: the `phenotype` column of
/// `assets/acmg_sf.tsv`, printed without the list's name (a run can opt out
/// of secondary findings). It describes the gene, not a variant: a P/LP class
/// in RET can be for Hirschsprung disease, and one in TGFBR1 for multiple
/// self-healing squamous epithelioma, so it is printed as the gene's
/// context, never as the title of a finding.
fn acmg_phenotype(gene: &str) -> Option<&'static str> {
    const ACMG: &str = include_str!("../../../../../assets/acmg_sf.tsv");
    let mut lines = ACMG.lines().filter(|l| !l.starts_with('#'));
    let column = lines.next()?.split('\t').position(|c| c == "phenotype")?;
    lines.find_map(|line| {
        let cells: Vec<&str> = line.split('\t').collect();
        (cells.first()?.eq_ignore_ascii_case(gene))
            .then(|| cells.get(column).copied())
            .flatten()
            .filter(|p| !matches!(*p, "" | "."))
    })
}

fn cpsr_finding(row: &Value, rows: &[Value], hits: &[Value]) -> Finding {
    use og_summary::collect::cpsr::{
        classifications_disagree, is_pathogenic_class, is_recessive, is_recessive_only,
        not_a_carrier_result,
    };

    const COMPARE_CLASSES: &str = "Compare the classifications before drawing a conclusion.";

    let gene = val(row, "gene");
    let variant = val(row, "variant");
    let gene_name = text_or_null(gene);
    let variant_label = text_or_null(variant);
    let final_class = str_val(val(row, "final"));
    let final_plp = is_pathogenic_class(final_class);
    let clinvar = str_val(val(row, "clinvar"));
    let cpsr = str_val(val(row, "cpsr"));
    let disagreement = classifications_disagree(clinvar, cpsr)
        || classifications_disagree(clinvar, final_class)
        || classifications_disagree(cpsr, final_class);
    let inheritance = str_val(val(row, "inheritance"));
    let recessive = is_recessive(str_val(variant), inheritance);
    // One changed copy of it has no other reading than a carrier's.
    let recessive_only = is_recessive_only(str_val(gene), str_val(variant), inheritance);
    let heterozygous = matches!(
        str_val(val(row, "genotype")).to_ascii_lowercase().as_str(),
        "heterozygous" | "het" | "0/1" | "1/0" | "0|1" | "1|0"
    );
    let low_confidence = truthy(val(row, "low_confidence"));
    let flagged_reads = str_val(val(val(row, "cdna"), "check")) == "flagged";
    let authority = str_val(val(row, "authority"));
    let held = match get(row, "call_evidence") {
        Some(Value::Str(reason)) => Some(reason.as_str()),
        _ => None,
    };
    let mut description = if let Some(reason) = held {
        format!(
            "{gene_name} {variant_label}. {}.",
            reason.trim_end_matches('.')
        )
    } else if authority.is_empty() {
        format!("CPSR reports {gene_name} as {final_class}.")
    } else {
        format!(
            "CPSR reports {gene_name} as {final_class}, with {authority} as the classification source."
        )
    };
    // The text before the note on the missing condition, for a confident
    // P/LP call whose row names none: a ClinVar P/LP record of the same
    // allele names its own (see `Finding::name_by_clinvar`).
    let mut unnamed = None;
    let (level, title) = if held.is_some() {
        (
            Level::Review,
            format!("Unconfirmed CPSR match in {gene_name}"),
        )
    } else if disagreement || !final_plp {
        description.push(' ');
        description.push_str(COMPARE_CLASSES);
        (
            Level::Review,
            format!("CPSR classification review ({gene_name})"),
        )
    } else if low_confidence || flagged_reads {
        description.push_str(" This call needs confirmation.");
        if let Some(Value::Str(doubt)) = get(row, "call_doubt") {
            description.push_str(&format!(" Reason: {doubt}."));
        }
        (Level::Review, format!("CPSR call for review ({gene_name})"))
    } else if recessive {
        let mut other_pathogenic_calls = rows.iter().filter(|other| {
            val(other, "gene") == gene
                && val(other, "variant") != variant
                && is_pathogenic_class(str_val(val(other, "final")))
        });
        let held_partner = other_pathogenic_calls
            .clone()
            .any(|other| matches!(get(other, "call_evidence"), Some(Value::Str(_))));
        let alone = heterozygous && other_pathogenic_calls.next().is_none();
        if alone && !recessive_only {
            if let Some(why) = symbols(&gene_name).find_map(one_copy) {
                description.push_str(&format!(
                    " CPSR found one heterozygous variant of this class. One changed copy of \
                     {gene_name} {}, so this is not read as a carrier result: a doctor or genetic \
                     counsellor reads it.",
                    why.effect()
                ));
            } else {
                description.push_str(
                    " CPSR found one heterozygous variant of this class. The gene is not one that \
                     is known to have a recessive condition only, so this is not read as a carrier \
                     result: a doctor or genetic counsellor reads it.",
                );
            }
            (
                Level::Review,
                format!("One changed copy of {gene_name} (CPSR)"),
            )
        } else if alone
            && let Some(why) = not_a_carrier_result(str_val(gene), str_val(variant), hits)
        {
            description.push_str(&format!(
                " CPSR found one heterozygous variant of this class. This is not read as a \
                 carrier result, because {why}: a doctor or genetic counsellor reads it."
            ));
            (
                Level::Review,
                format!("One changed copy of {gene_name} (CPSR)"),
            )
        } else if alone {
            description.push_str(
                " CPSR found one heterozygous variant of this class in this recessive gene. \
                 This is compatible with carrier status.",
            );
            (
                Level::Carrier,
                format!("Possible carrier finding ({gene_name})"),
            )
        } else {
            if heterozygous && held_partner {
                description.push_str(concat!(
                    " Another variant of this class in the same gene needs confirmation.",
                    " Review the combined genotype after confirmation."
                ));
            } else {
                description
                    .push_str(" The genotype and phase need review for this recessive condition.");
            }
            (
                Level::Review,
                format!("CPSR recessive finding ({gene_name})"),
            )
        }
    } else {
        unnamed = Some(description.clone());
        // A CPSR row names no condition for its class (CPSR's panel 0 also
        // holds genes of conditions other than cancer, and one gene can have
        // several conditions), so the title names none. Nor does it say that
        // the genotype fits that condition's inheritance, so the call is for
        // review, not for a doctor, when CPSR is its only source. A ClinVar
        // P/LP record of the same allele names its own condition, so the
        // merged finding keeps the level it supports (`resolve_group`); the
        // secondary-findings card, which reads the condition, does the same
        // for a listed gene.
        if let Some(condition) = acmg_phenotype(&gene_name) {
            description.push_str(&format!(
                " Gene context: {gene_name} is known for {condition}. This row does not say \
                 which condition the classification is for."
            ));
        } else {
            description.push_str(
                " CPSR's exploratory panel also lists genes of conditions other than cancer, \
                 and this row does not say which condition the classification is for.",
            );
        }
        description.push_str(
            " This is a variant classification. Personal risk depends on that condition, \
             the genotype, and other clinical evidence. A clinician can confirm which \
             condition the classification is for and whether the genotype fits its \
             inheritance.",
        );
        (Level::Review, format!("CPSR P/LP variant ({gene_name})"))
    };
    let (key, detail) = if held.is_some() {
        ("cpsr-array", String::new())
    } else {
        ("cpsr", format!("{gene_name} {variant_label}"))
    };
    let mut finding = Finding::new(
        level,
        "cpsr",
        &[key, &gene_name, &variant_label],
        title,
        description,
    )
    .gene(gene)
    .variant(VariantKey::parse(&variant_label))
    .detail(detail)
    .evidence_fields(
        row,
        &[
            ("Class", "final"),
            ("Classification source", "authority"),
            ("ClinVar", "clinvar"),
            ("CPSR's own class", "cpsr"),
            ("Genotype", "genotype"),
            ("Inheritance", "inheritance"),
        ],
    )
    .evidence(
        "Call",
        &if let Some(reason) = held {
            s(reason)
        } else if low_confidence {
            match get(row, "call_doubt") {
                Some(Value::Str(doubt)) => s(&format!("low confidence: {doubt}")),
                _ => s("low confidence"),
            }
        } else {
            Value::Null
        },
    );
    // The comparison stays with the evidence when another source presents the allele.
    if held.is_some() && disagreement {
        finding = finding.evidence("CPSR classification conflict", &s(COMPARE_CLASSES));
    }
    finding.close_with_act = true;
    finding.unnamed_plp = unnamed;
    finding
}

fn definitive_carrier_assessment(meaning: &str) -> bool {
    matches!(
        meaning,
        og_summary::collect::phase::TWO | og_summary::collect::phase::HEMI
    )
}

fn carrier_interpretation(row: &Value) -> Option<(&'static str, Vec<&str>)> {
    carrier::interpretation(row).filter(|(meaning, _)| {
        !matches!(get(row, "call_evidence"), Some(Value::Str(_)))
            || !definitive_carrier_assessment(meaning)
    })
}

fn is_dominant_carrier_only(c: &Value, hits: &[Value]) -> bool {
    let gt = text_or(val(c, "genotype"), "");
    if matches!(gt.as_str(), "hom" | "hemizygous") {
        return false;
    }
    if matches!(get(c, "call_evidence"), Some(Value::Str(_)))
        || carrier::interpretation(c).is_some()
    {
        return false;
    }
    let pair = text_or(val(c, "pair"), "");
    if pair == "two hits" || pair.starts_with("possible two hits") {
        return false;
    }
    dominant_gene(c, hits).is_some()
}

fn dominant_gene<'a>(c: &'a Value, hits: &'a [Value]) -> Option<&'a str> {
    carrier::one_copy_gene(c, hits).map(|(gene, _)| gene)
}

/// A gene whose X-linked condition is dominant, by the list's dominant
/// column or its inheritance column: one changed copy can cause signs.
fn is_x_dominant(c: &Value) -> bool {
    let dom = match str_val(val(c, "dominant")) {
        "" => None,
        d => Some(d),
    };
    CarrierEligibility::of_row(
        str_val(val(c, "gene")),
        str_val(val(c, "inheritance")),
        dom,
        None,
    )
    .is_x_dominant()
}

/// The hits of each gene with two or more, without the pairs that have a saved
/// assessment.
pub(super) fn unwitnessed_pairs(summary: &Summary) -> MultipleHits<'_> {
    let car = data(summary, "carrier");
    let cards = [
        data(summary, "acmg_sf"),
        val(data(summary, "clinical"), "acmg_sf"),
    ];
    let mut pairs = carrier::pair_genes(
        car,
        cpsr::clinvar_hits(summary),
        cards,
        og_summary::secondary_findings::filtered(summary.root()),
    );
    for row in carrier_rows(car).chain(
        cards
            .iter()
            .flat_map(|card| rows(val(card, "clinvar_hits"))),
    ) {
        if let Some((_, witness)) = carrier_interpretation(row)
            && witness.len() == 2
        {
            pairs.settle(str_val(val(row, "gene")), &witness);
        }
    }
    pairs
}

/// The gene in which `pairs` holds a heterozygous ClinVar hit, when
/// the summary holds no assessment of them.
pub(super) fn pair_gene<'a>(
    summary: &Summary,
    pairs: &MultipleHits,
    hit: &'a Value,
) -> Option<&'a str> {
    let gene = genes::symbol(str_val(val(hit, "gene")));
    if !carrier::is_het(hit) || !pairs.holds(gene, hit) {
        return None;
    }
    if gene == "MUTYH" {
        return Some(gene);
    }
    let hits = cpsr::clinvar_hits(summary);
    let mut listed = carrier_rows(data(summary, "carrier"))
        .filter(|row| str_val(val(row, "gene")) == gene)
        .peekable();
    (CarrierEligibility::of_gene(gene, Some(str_val(val(hit, "clinvar_condition"))))
        .one_copy()
        .is_none()
        && (listed.peek().is_none()
            || listed.any(|row| carrier::unassessed_pair(row, hits, pairs))))
    .then_some(gene)
}

pub(super) fn family_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let car = data(summary, "carrier");
    let paired: Vec<_> = two_hit_genes(car).collect();
    let pairs = unwitnessed_pairs(summary);
    let male = annotsv::male(summary);
    let female = annotsv::female(summary);
    let hits = cpsr::clinvar_hits(summary);
    // The alleles that have a ClinVar finding of their own: a summary can have
    // no ClinVar section, and the page lists only the first hits of one.
    let clinvar: HashSet<VariantKey> = found
        .iter()
        .filter(|f| f.card == "clinvar")
        .filter_map(|f| match &f.key {
            Some(Key::Allele(key)) => Some(key.clone()),
            _ => None,
        })
        .collect();
    for c in carrier_rows(car) {
        add_row(found, "carrier-list", Level::Act, || {
            object_row(c)?;
            let gene = val(c, "gene");
            if paired.contains(&gene) && get(c, "call_evidence").is_none() {
                return Ok(None);
            }
            let g = text(gene);
            let variant = val(c, "variant");
            let gt = text_or(val(c, "genotype"), "");
            let condition = val(c, "condition");
            let key = ["carrier", &text_or_null(gene), &text_or_null(variant)];
            let evidence = [
                ("Significance", "significance"),
                ("Stars", "stars"),
                ("Inheritance", "inheritance"),
            ];
            const DMD_FOLLOW_UP: &str = "Ask a clinician about confirmation, cardiac assessment and how the variant can be passed on.";
            let result = carrier_interpretation(c);
            let name = text_or(condition, &g);
            // A man usually has one X: said beside every other text too.
            let one_x = if male && carrier::x_linked_het(c) {
                format!(" {}.", carrier::X_LINKED_HET_MALE)
            } else {
                String::new()
            };
            // A woman reads what a carrier passes on, where the text without
            // an assessment or a call question would say it too.
            let carries = if female
                && carrier::x_linked_het(c)
                && carrier::one_copy_of_listed(c)
                && !is_x_dominant(c)
                && !names_dominant_condition(val(c, "clinvar_condition"))
                && dominant_gene(c, hits).is_none()
            {
                format!(" {}.", carrier::X_LINKED_CARRIER)
            } else {
                String::new()
            };
            let (level, title, lede) = if let Some((meaning, _)) = &result {
                let level = if definitive_carrier_assessment(meaning) {
                    Level::Act
                } else {
                    Level::Review
                };
                let lede = if g == "DMD"
                    && carrier::is_het(c)
                    && *meaning == og_summary::collect::phase::UNCLEAR
                    && matches!(str_val(val(c, "inheritance")), "XL" | "XLR")
                {
                    format!("{name}: {meaning}. {DMD_FOLLOW_UP}{one_x}{carries}")
                } else {
                    format!("{name}: {meaning}.{one_x}{carries}")
                };
                (level, format!("{g}: {meaning}"), lede)
            } else if let Some(Value::Str(reason)) = get(c, "call_evidence") {
                (
                    Level::Review,
                    format!("Unconfirmed variant in {g}"),
                    format!("{g}. {reason}.{one_x}{carries}"),
                )
            } else {
                let of = || {
                    format!(
                        "a gene of {} ({})",
                        text_or(condition, "a condition on the carrier list"),
                        text_or(val(c, "inheritance"), "inheritance not given")
                    )
                };
                if matches!(gt.as_str(), "hom" | "hemizygous") {
                    let (title, copies) = if gt == "hom" {
                        ("two changed copies", "two changed copies")
                    } else {
                        ("the only copy changed", "no unchanged copy")
                    };
                    (
                        Level::Act,
                        format!("{name}: {title}"),
                        format!(
                            "This genome has {copies} of {g}, {}. That is not the pattern of a carrier: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else if carrier::x_linked_unread(c) {
                    (
                        Level::Review,
                        format!("{g}: X-linked variant"),
                        format!(
                            "This sample has a variant in {g}. {}.",
                            carrier::X_LINKED_UNREAD
                        ),
                    )
                } else if names_dominant_condition(val(c, "clinvar_condition")) {
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. ClinVar also names a dominant or semidominant condition for this change, where one changed copy can be enough to cause signs, so this is not read as a carrier result: a doctor or genetic counsellor reads it.{one_x}",
                            of()
                        ),
                    )
                } else if is_x_dominant(c) {
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. In an X-linked dominant condition one changed copy can be enough to cause signs, so this is not read as a carrier result: a doctor or genetic counsellor reads it.{one_x}",
                            of()
                        ),
                    )
                } else if !one_x.is_empty() {
                    let follow_up = if g == "DMD" {
                        format!(" {DMD_FOLLOW_UP}")
                    } else {
                        String::new()
                    };
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!("This genome has one changed copy of {g}.{one_x}{follow_up}"),
                    )
                } else if carrier::x_linked_het(c) && dominant_gene(c, hits).is_none() {
                    let follow_up = if g == "DMD" {
                        DMD_FOLLOW_UP
                    } else {
                        "Ask a clinician about confirmation, health implications and how the variant can be passed on."
                    };
                    (
                        Level::Review,
                        format!("{g}: X-linked carrier"),
                        format!(
                            "This sample has one changed copy of {g}. {}. {follow_up}",
                            carrier::X_LINKED_CARRIER
                        ),
                    )
                } else if carrier::unassessed_pair(c, hits, &pairs) {
                    (
                        Level::Review,
                        format!("{name}: phase unknown"),
                        og_summary::collect::phase::multiple_hit_note(&g),
                    )
                } else if let Some(dominant) = dominant_gene(c, hits) {
                    let shares = "ClinVar gives the change to";
                    let why = match (one_copy(dominant), dominant == g) {
                        (Some(risk @ OneCopy::Risk), true) => {
                            format!("One changed copy of {g} {}", risk.effect())
                        }
                        (Some(risk @ OneCopy::Risk), false) => format!(
                            "{shares} {dominant} too, and one changed copy of {dominant} {}",
                            risk.effect()
                        ),
                        (_, own) => {
                            let which = if own {
                                format!("{g} also has")
                            } else {
                                format!("{shares} {dominant} too, which has")
                            };
                            format!(
                                "{which} a dominant or semidominant condition, where one changed copy can be enough to cause signs"
                            )
                        }
                    };
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. {why}, so this is not read as a carrier result: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else if let Some(why) = og_summary::collect::cpsr::not_a_carrier_row(c, hits) {
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. This is not read as a carrier result, because {why}: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else {
                    // The lead reads "A carrier of" and then this title.
                    (
                        Level::Carrier,
                        format!("{name} (one changed copy)"),
                        format!("This sample has a heterozygous carrier finding in {g}."),
                    )
                }
            };
            // The other gene the variant lies in.
            let lede = match val(c, "gene_note") {
                Value::Str(note) => format!("{lede} {note}."),
                _ => lede,
            };
            let neighbour = val(c, "neighbour");
            let lede = if str_val(neighbour).is_empty() {
                lede
            } else {
                format!(
                    "{lede} {}",
                    og_summary::collect::clinvar::neighbour_plain_sentence(str_val(neighbour))
                )
            };
            let finding = Finding::new(level, "carrier-list", &key, title, lede)
                .detail(format!("{g} {} {gt}", text_or(variant, "")))
                .evidence("Genotype", &s(&gt));
            let call = if let Some(reason) = get(c, "call_evidence") {
                reason.clone()
            } else if truthy(val(c, "low_confidence")) {
                match get(c, "call_doubt") {
                    Some(Value::Str(doubt)) => {
                        s(&format!("low confidence: {doubt}. Check the reads"))
                    }
                    _ => s("low confidence: check the reads"),
                }
            } else {
                Value::Null
            };
            let dom = str_val(val(c, "dominant"));
            // The ClinVar finding of the same allele stands for such a row,
            // when there is one.
            let variant_key = VariantKey::parse(&text_or_null(variant));
            let dom_carrier_only = is_dominant_carrier_only(c, hits)
                && variant_key.as_ref().is_some_and(|k| clinvar.contains(k));
            let ctx = {
                let cond = text_or(condition, &g);
                let inh = text_or(val(c, "inheritance"), "inheritance not given");
                if matches!(dom, "AD" | "SD" | "XLD") {
                    format!("{cond} ({inh}; dominant {dom})")
                } else {
                    format!("{cond} ({inh})")
                }
            };
            let meaning = result.as_ref().map_or(Value::Null, |(word, _)| s(word));
            let witness = result.map_or(Value::Null, |(_, keys)| {
                if keys.is_empty() {
                    Value::Null
                } else {
                    s(&keys.join(" and "))
                }
            });
            Ok(Some(
                finding
                    .gene(gene)
                    .variant(variant_key)
                    .merge_only(dom_carrier_only)
                    .elsewhere(val(c, "carrier_gene_elsewhere"))
                    .carrier_context(ctx)
                    .dominant_condition(val(c, "clinvar_condition"))
                    .evidence_fields(c, &evidence)
                    .evidence("ClinVar condition", val(c, "clinvar_condition"))
                    .evidence("Gene", val(c, "gene_note"))
                    .evidence("Call", &call)
                    .evidence(
                        "Read check",
                        &s(cdna::unchecked_mark(&D::new(c, "carrier"))?.trim_start_matches("; ")),
                    )
                    .evidence("Evidence gaps", val(c, "evidence_notes"))
                    .evidence("Interpretation", &meaning)
                    .evidence("Nearby call", neighbour)
                    .evidence("Supporting variants", &witness),
            ))
        });
    }
    let cp = data(summary, "couple");
    for key in [
        "shared",
        "x_linked",
        "one_partner_not_assessed",
        "unresolved",
    ] {
        for x in rows(val(cp, key)) {
            add_row(found, "couple", Level::Review, || {
                object_row(x)?;
                let gene = val(x, "gene");
                let g = text(gene);
                let label = match key {
                    "shared" => format!("Both partners have findings in {g}"),
                    "x_linked" => format!("X-linked finding in {g}"),
                    "unresolved" => format!("Unresolved finding in {g}, not counted as a change"),
                    _ => format!(
                        "One partner has a finding in {g}, the other was not fully assessed"
                    ),
                };
                let current = current_couple_assessment(x);
                let (risk, interpretation) = if current {
                    couple_words(x)
                } else {
                    (Value::Null, Value::Null)
                };
                Ok(Some(
                    Finding::new(
                        Level::Review,
                        "couple",
                        &["couple", key, &text_or_null(gene)],
                        label,
                        text_or(&risk, COUPLE_RERUN),
                    )
                    .gene(gene)
                    .evidence(
                        "Condition",
                        if current {
                            val(x, "condition")
                        } else {
                            &Value::Null
                        },
                    )
                    .evidence("Interpretation", &interpretation)
                    .evidence("Partner", val(cp, "partner")),
                ))
            });
        }
    }
    add_row(found, "paralogs", Level::Review, || {
        let pair = smn1_pair(summary);
        if string(pair, "agree") == "disagree" && smn1::smn1_text(pair)?.is_some() {
            return Ok(None);
        }
        let mut called = None;
        for g in array(data(summary, "paralogs"), "genes")? {
            object_row(g)?;
            if string(g, "gene") == "SMN1" && string(g, "status") == "called" && called.is_none() {
                called = Some(val(g, "copy_number"));
            }
        }
        let (one, by) = if let Some(cn) = called {
            (text(cn) == "1", "Paraphase")
        } else {
            (
                num(Some(val(val(data(summary, "parascopy"), "smn1"), "cn"))) == Some(1.0),
                "Parascopy",
            )
        };
        // A copy number says nothing of the copy that is left, so this is not
        // the carrier level, whose words say "not affected".
        Ok(one.then(|| Finding::new(Level::Review, "paralogs", &["smn1"], "Spinal muscular atrophy: one copy of SMN1",
            "One copy of SMN1 where most people have two, which suggests a carrier of spinal muscular atrophy. Small variants in the remaining copy are not assessed here, and one there can cause the condition. A clinical laboratory confirms the result. It also matters when a partner carries the same change.")
            .gene(&s("SMN1")).evidence("SMN1 copies", &s("1")).evidence("Called by", &s(by))))
    });
}

/// A deletion or a duplication of a region about the person's own health
/// (step 35's ClinGen and AZF regions): a result to act on, as the report's
/// Clinical chapter shows it. It is filed under step 35's card, because the
/// structural-variants card is hidden when no caller of that card ran.
/// The rows that cannot be read are one more result to act on, with their number.
pub(super) fn region_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let intervals = val(data(summary, "parascopy"), "cn_intervals");
    let changed = match cn_intervals::each_health_row(Some(intervals)) {
        Ok(changed) => changed,
        Err(err) => {
            add_row(found, "paralogs", Level::Act, || Err(err));
            return;
        }
    };
    let mut unread = Vec::new();
    for r in changed {
        match r.and_then(region_finding) {
            Ok(finding) => found.push(finding),
            Err(err) => unread.push(err),
        }
    }
    if let Some(first) = unread.first() {
        found.push(unreadable_rows(
            "paralogs",
            Level::Act,
            unread.len(),
            error_kind(first),
        ));
    }
}

fn region_finding(r: &Value) -> Read<Finding> {
    let f = |key: &str| need(r, key, "an interval row").and_then(py);
    let (name, locus, change) = (f("name")?, f("locus")?, f("change")?);
    let (copies, expected) = (f("copies")?, f("expected")?);
    let place = cn_intervals::place(r)?;
    let kind = if change == "duplication" {
        "Duplication"
    } else {
        "Deletion"
    };
    let azfc = cn_intervals::azfc_reading(&locus, &change, &copies);
    let score = cn_intervals::clingen(&locus, &change);
    Ok(Finding::new(
        Level::Act,
        "paralogs",
        &["region", &locus, &change],
        format!("{kind}: {name}"),
        format!(
            "Read depth gives {copies} of {expected} copies of this region{}. Reading: {}.",
            azfc.map_or_else(String::new, |a| format!(": {a}")),
            cn_intervals::reading(r)?
        ),
    )
    .detail(format!("{locus}, {place}"))
    .evidence("Copies", &s(&format!("{copies} of {expected}")))
    .evidence(
        "ClinGen dosage score",
        &score.map_or(Value::Null, |t| s(&t)),
    )
    .viewer(place))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_x_dominant_row_is_one_by_either_column() {
        for mode in ["AR", "XL", "XLR", "XLD", "AD", "SD", ""] {
            for dominant in ["", "AD", "SD", "XLD"] {
                for gene in ["CFTR", "DMD", "MECP2", "CASQ2", "NOTAGENE"] {
                    let row = pycompat::json::loads(&format!(
                        r#"{{"gene":"{gene}","inheritance":"{mode}","dominant":"{dominant}"}}"#
                    ))
                    .unwrap();
                    assert_eq!(
                        is_x_dominant(&row),
                        mode == "XLD" || dominant == "XLD",
                        "{gene} {mode} {dominant}"
                    );
                }
            }
        }
    }

    fn parse(sections: &str) -> Summary {
        Summary::parse(&format!(r#"{{"sections": {{{sections}}}}}"#)).unwrap()
    }

    /// The evidence of a finding as "label: value" lines.
    fn evidence_of(f: &Finding) -> Vec<String> {
        f.evidence
            .iter()
            .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
            .collect()
    }

    #[test]
    fn a_held_nested_interval_row_shows_its_reason_on_the_paralogs_card() {
        let summary = parse(
            r#""parascopy":{"state":"ok","data":{"cn_intervals":{"rows":2,
              "by_status":{"called":1,"not assessed":1},
              "changes":[{"locus":"D-F","name":"D-F region","chrom":"chr22","start":"99",
                          "end":"200","copies":"1","expected":"2","change":"deletion"}],
              "nested":[{"locus":"D-G","name":"D-G region","chrom":"chr22","start":"99",
                         "end":"300","why":"outside_between_counts","inner":"D-F"}]}}}"#,
        );
        let out = card("paralogs", &summary).unwrap();
        assert!(
            out.lines.iter().any(|l| l.contains("D-G region")
                && l.contains("the rest of it falls between two copy numbers")),
            "{:?}",
            out.lines
        );
    }

    #[test]
    fn an_older_paraphase_detail_reads_as_step_35_does_on_the_paralogs_card() {
        let summary = parse(
            r#""paralogs":{"state":"ok","data":{"genes":[
              {"region":"smn1","gene":"SMN1","copy_number":"2","status":"called",
               "detail":"not a carrier by copy number; a 2+0 carrier (both SMN1 copies on one chromosome) or an intragenic SMN1 variant is not ruled out"},
              {"region":"hba","gene":"HBA1","copy_number":"2","status":"called","detail":"genotype aa/aa"}]}}"#,
        );
        let out = card("paralogs", &summary).unwrap();
        let page = format!("{:?} {:?} {:?}", out.table, out.extra, out.lines);
        assert!(!page.contains("not a carrier by copy number"), "{page}");
        assert!(
            page.contains(
                "reduced carrier risk by copy number, not a non-carrier result; a 2+0 carrier"
            ) && page.contains("genotype aa/aa"),
            "{page}"
        );
    }

    #[test]
    fn mutyh_pair_keeps_the_saved_phase_assessment() {
        for (version, outcome) in [(8, "trans"), (6, "unphased")] {
            let rows = ["chr1:100 C>T", "chr1:200 A>G"].map(|variant| format!(
                r#"{{"gene":"MUTYH","variant":"{variant}","genotype":"het","clinical_assessment":{{"version":{version},"outcome":"{outcome}","witness":["chr1:100 C>T","chr1:200 A>G"]}}}}"#
            )).join(",");
            let summary = parse(&format!(
                r#""carrier":{{"state":"ok","data":{{"carriers":[{rows}]}}}}"#
            ));
            assert!(!unwitnessed_pairs(&summary).contains("MUTYH"), "{outcome}");
        }
    }

    #[test]
    fn mutyh_pair_with_no_saved_phase_needs_review() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{"genes_on_list":1,"carriers":[],"set_aside":[],"uncertain":[
            {"gene":"MUTYH","variant":"chr1:45331600 T>A","genotype":"het","condition":"Polyposis","inheritance":"AR","significance":"Pathogenic"},
            {"gene":"MUTYH","variant":"chr1:45331604 T>A","genotype":"het","condition":"Polyposis","inheritance":"AR","significance":"Likely pathogenic"}
        ]}}"#,
        );
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        assert_eq!(found.len(), 2);
        for row in found {
            assert_eq!(row.level, Level::Review);
            assert!(
                row.text.contains("More than one MUTYH variant"),
                "{}",
                row.text
            );
            assert!(!row.title.contains("one changed copy"));
        }
    }

    #[test]
    fn an_unclear_dmd_carrier_keeps_the_cardiac_follow_up() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{"uncertain":[
              {"gene":"DMD","variant":"chrX:32000001 A>C","genotype":"het",
               "inheritance":"XL","condition":"Duchenne muscular dystrophy",
               "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}}
            ]}}"#,
        );
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        assert!(found[0].text.contains("result unclear"));
        assert!(found[0].text.contains("cardiac assessment"));
        assert!(matches!(found[0].level, Level::Review));
    }

    #[test]
    fn the_exomiser_card_keeps_the_array_label_and_caveat() {
        let label = "Genotyping array call. Confirm with clinical testing";
        let summary = parse(&format!(
            r#""exomiser":{{"state":"ok","data":{{"terms":[],"genes":[
              {{"rank":"1","gene":"GENEA","moi":"AD","exomiser_score":"0.95",
                "variants":[{{"variant":"chr1:100 A>G","genotype":"0/1","hgvs":"GENEA:c.1A>G",
                  "acmg":"PATHOGENIC","disease":".","call_evidence":"{label}"}}]}}]}}}}"#
        ));
        let adapter = card("exomiser", &summary).unwrap();
        let table = adapter.table.unwrap();
        let items = rows(val(&table, "rows"));
        assert_eq!(list(&items[0])[5], s(&format!("0/1 ({label})")));
        assert_eq!(adapter.lines, [EXOMISER_ACMG_LINE, exomiser::ARRAY_NOTE]);
        let plain = parse(
            r#""exomiser":{"state":"ok","data":{"terms":[],"genes":[
              {"rank":"1","gene":"GENEA","moi":"AD","exomiser_score":"0.95",
                "variants":[{"variant":"chr1:100 A>G","genotype":"0/1","hgvs":"GENEA:c.1A>G",
                  "acmg":"PATHOGENIC","disease":"."}]}]}}"#,
        );
        let adapter = card("exomiser", &plain).unwrap();
        let items = rows(val(adapter.table.as_ref().unwrap(), "rows")).to_vec();
        assert_eq!(list(&items[0])[5], s("0/1"));
        assert_eq!(adapter.lines, [EXOMISER_ACMG_LINE]);
    }

    #[test]
    fn the_carrier_card_shows_the_confirmation_hold_in_its_table() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{
                "carriers":[{"gene":"DEMO","variant":"chr1:110 A>G","genotype":"het",
                    "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}}],
                "uncertain":[{"gene":"DEMO","variant":"chr1:120 A>T","genotype":"het",
                    "call_evidence":"Confirm the synthetic call"}]
            }}"#,
        );
        let adapter = card("carrier-list", &summary).unwrap();
        // The unclear row is held too, so it is not counted.
        assert!(
            adapter
                .facts
                .contains(&strings(["Carrier findings".to_owned(), "0".to_owned()]))
        );
        let table = adapter.table.unwrap();
        let mut shown: Vec<_> = rows(val(&table, "rows"))
            .iter()
            .map(|row| (str_val(&list(row)[1]), str_val(&list(row)[7])))
            .collect();
        shown.sort_unstable();
        assert_eq!(
            shown,
            [
                ("chr1:110 A>G", og_summary::collect::phase::UNCLEAR),
                ("chr1:120 A>T", "Confirm the synthetic call"),
            ]
        );
    }

    /// Exomiser's class counts the symptom match (PP4) and ClinVar (PP5):
    /// the column says it is Exomiser's automatic class with the symptom
    /// match, and a line under the table says where the two come from.
    #[test]
    fn the_exomiser_class_column_names_it_and_says_it_uses_the_terms() {
        let summary = parse(
            r#""exomiser":{"state":"ok","data":{"terms":[{"id":"HP:0001250","label":"Seizure"}],
              "genes":[{"rank":"1","gene":"GENEA","moi":"AD","exomiser_score":"0.900",
                "variants":[{"variant":"chr1:10 A>G","genotype":"0/1","hgvs":"c.1A>G",
                  "acmg":"LIKELY_PATHOGENIC","disease":"A disease"}]},
                {"rank":"2","gene":"GENEB","moi":"AR","exomiser_score":"0.800",
                "variants":[{"variant":"chr2:20 C>T","genotype":"1/1","hgvs":"c.2C>T",
                  "acmg":"LIKELY_PATHOGENIC","acmg_evidence":"PM2,PP4","disease":"B disease"}]}]}}"#,
        );
        let adapter = card("exomiser", &summary).unwrap();
        let table = adapter.table.unwrap();
        let columns = list(val(&table, "columns"));
        assert!(!columns.contains(&s("ACMG")), "{columns:?}");
        assert_eq!(
            columns[6],
            s("Exomiser automated ACMG-style class (includes your symptom match)")
        );
        assert_eq!(
            list(&rows(val(&table, "rows"))[0])[6],
            s("LIKELY_PATHOGENIC")
        );
        // The criteria beside the class: this one was raised by PP4, the
        // symptom terms.
        assert_eq!(
            list(&rows(val(&table, "rows"))[1])[6],
            s("LIKELY_PATHOGENIC (PM2, PP4)")
        );
        let line = adapter.lines.join(" ");
        for want in [
            "not an independent classification",
            "PP4 at Moderate strength",
            "PP5 (up to Strong) from ClinVar",
            "acmg_evidence",
        ] {
            assert!(line.contains(want), "{want} not in {line}");
        }
        let none = parse(r#""exomiser":{"state":"ok","data":{"terms":[],"genes":[]}}"#);
        assert!(card("exomiser", &none).unwrap().lines.is_empty());
    }

    #[test]
    fn held_clinical_carrier_table_keeps_mismatch_and_hold_once() {
        let (mismatch, _) =
            carrier::interpretation(&obj([("carrier_condition_mismatch", Value::Bool(true))]))
                .unwrap();
        let summary = parse(&format!(
            r#""carrier":{{"state":"ok","data":{{
                "carriers":[
                    {{"variant":"chr1:110 A>G","carrier_condition_mismatch":true}},
                    {{"variant":"chr1:111 A>G"}}
                ],
                "uncertain":[
                    {{"variant":"chr1:120 A>T","carrier_condition_mismatch":true,
                      "call_evidence":"Confirm the synthetic call"}},
                    {{"variant":"chr1:121 A>T","carrier_condition_mismatch":true,
                      "call_evidence":"{mismatch}."}}
                ]
            }}}}"#
        ));
        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let interpretations: Vec<_> = rows(val(&table, "rows"))
            .iter()
            .map(|row| str_val(&list(row)[7]))
            .collect();
        assert_eq!(
            interpretations,
            [
                mismatch.to_owned(),
                ".".to_owned(),
                format!("{mismatch}. Confirm the synthetic call"),
                format!("{mismatch}."),
            ]
        );
    }

    #[test]
    fn held_saved_carrier_assessments_withhold_definitive_wording() {
        use og_summary::collect::phase::{HEMI, TWO};

        let hold = "Confirm the synthetic call";
        let (mismatch, _) =
            carrier::interpretation(&obj([("carrier_condition_mismatch", Value::Bool(true))]))
                .unwrap();
        let summary = parse(&format!(
            r#""carrier":{{"state":"ok","data":{{"uncertain":[
              {{"gene":"DEMO","variant":"chr1:110 A>G","genotype":"het","call_evidence":"{hold}",
                "clinical_assessment":{{"version":8,"outcome":"trans",
                    "witness":["chr1:110 A>G","chr1:111 C>T"]}}}},
              {{"gene":"ABCD1","variant":"chrX:120 A>G","genotype":"hemi","call_evidence":"{hold}",
                "clinical_assessment":{{"version":5,"outcome":"hemi","witness":["chrX:120 A>G"]}}}},
              {{"gene":"DEMO","variant":"chr1:115 A>C","genotype":"hom","call_evidence":"{hold}",
                "carrier_condition_mismatch":true,
                "clinical_assessment":{{"version":5,"outcome":"hom","witness":["chr1:115 A>C"]}}}},
              {{"gene":"DEMO","variant":"chr1:116 A>G","genotype":"hom",
                "clinical_assessment":{{"version":5,"outcome":"hom","witness":["chr1:116 A>G"]}}}},
              {{"gene":"ABCD1","variant":"chrX:121 C>T","genotype":"hemi",
                "clinical_assessment":{{"version":5,"outcome":"hemi","witness":["chrX:121 C>T"]}}}}
            ]}}}}"#
        ));
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        assert_eq!(found.len(), 5);
        for (finding, definitive) in found[..2].iter().zip([TWO, HEMI]) {
            assert_eq!(finding.level, Level::Review);
            assert!(finding.text.contains(hold));
            assert!(!finding.title.contains(definitive));
            assert!(!finding.text.contains(definitive));
            let evidence = evidence_of(finding);
            assert!(evidence.contains(&format!("Call: {hold}")));
            assert!(
                !evidence
                    .iter()
                    .any(|line| line.starts_with("Interpretation:"))
            );
            assert!(
                !evidence
                    .iter()
                    .any(|line| line.starts_with("Supporting variants:"))
            );
        }
        assert_eq!(found[2].level, Level::Review);
        let evidence = evidence_of(&found[2]);
        assert!(evidence.contains(&format!("Call: {hold}")));
        assert!(evidence.contains(&format!("Interpretation: {mismatch}")));
        for (finding, definitive) in found[3..].iter().zip([TWO, HEMI]) {
            assert_eq!(finding.level, Level::Act);
            assert!(finding.text.contains(definitive));
        }

        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let interpretations: Vec<_> = rows(val(&table, "rows"))
            .iter()
            .map(|row| str_val(&list(row)[7]))
            .collect();
        let both = format!("{mismatch}. {hold}");
        assert_eq!(interpretations, [hold, hold, &both, TWO, HEMI]);
    }

    #[test]
    fn couple_card_withholds_stale_assessments_and_keeps_current_evidence() {
        let summary = parse(
            r#""couple":{"state":"ok","data":{"partner":"B","shared":[
               {"gene":"GJB2","condition":"old condition","risk":"1 in 4 per pregnancy",
                "own":"a finding","partner_findings":"another finding"},
               {"gene":"CYP21A2","condition":"Condition-specific review",
                "genotype_model":".","risk":"condition-specific review"}
            ],"x_linked":[
               {"gene":"FMR1","condition":"Fragile X syndrome","genotype_model":".",
                "risk":"expanded allele transmission, conditional"}
            ],"one_partner":0}}"#,
        );
        let adapter = card("couple", &summary).unwrap();
        let table = adapter.table.unwrap();
        let items = rows(val(&table, "rows"));
        assert_eq!(list(&items[0])[2], s("."));
        assert_eq!(list(&items[0])[3], s(COUPLE_RERUN));
        assert_eq!(list(&items[0])[4], s("a finding"));
        assert_eq!(list(&items[1])[3], s("condition-specific review"));
        assert_eq!(
            list(&items[2])[3],
            s("expanded allele transmission, conditional")
        );
    }

    /// A person's couple card and finding cards on a table from before the
    /// cDNA read check: the chance is conditional and says why. On a table
    /// with the check's columns both are as before.
    #[test]
    fn an_older_couple_table_gives_only_conditional_chances() {
        let summary = |checks: &str| {
            parse(&format!(
                r#""couple":{{"state":"ok","data":{{"partner":"B","shared":[
                   {{"gene":"CFTR","condition":"Cystic fibrosis","genotype_model":"ar_het_cross",
                    "risk":"1 in 4 inherit both changes (conditional)","explanation":"Why.",
                    "own":"chr7:10 A>G het, Pathogenic","partner_findings":"chr7:20 C>T het, Pathogenic"{checks}}}
                ],"x_linked":[],"one_partner":0}}}}"#
            ))
        };
        let shown = |summary: &Summary| {
            let table = card("couple", summary).unwrap().table.unwrap();
            let cell = str_val(&list(&rows(val(&table, "rows"))[0])[3]).to_owned();
            let mut found = Vec::new();
            family_findings(summary, &mut found);
            assert_eq!(found.len(), 1);
            let why = format!("{:?}", found[0].evidence);
            (cell, found[0].text.clone(), why)
        };
        let plain = "1 in 4 inherit both changes (conditional)";
        let new = shown(&summary(
            r#","own_cdna_check":"clear","partner_cdna_check":"clear""#,
        ));
        assert_eq!((new.0.as_str(), new.1.as_str()), (plain, plain));
        assert!(
            new.2.contains("Why.") && !new.2.contains("older version"),
            "{}",
            new.2
        );
        let note = couple::OLD_TABLE;
        let old = format!("if these variants are confirmed: {plain}; {note}");
        for checks in ["", r#","own_cdna_check":null,"partner_cdna_check":null"#] {
            let got = shown(&summary(checks));
            assert_eq!(
                (got.0.as_str(), got.1.as_str()),
                (old.as_str(), old.as_str())
            );
            assert!(
                got.2.contains(&format!(
                    "The ClinVar findings here were {note}. What follows holds only if these variants are confirmed. Why."
                )),
                "{}",
                got.2
            );
        }
    }

    #[test]
    fn a_cpsr_title_names_no_condition_the_row_does_not_give() {
        // ACMG lists a gene for one condition; a P/LP class in it can be for
        // another: RET for Hirschsprung disease, TGFBR1 for multiple
        // self-healing squamous epithelioma, GLA for Fabry disease. A CPSR
        // row says none of this, so no title names a condition.
        let row = |gene: &str, genotype: &str, moi: &str| {
            format!(
                r#"{{"gene":"{gene}","variant":"1:100 C>T","final":"Pathogenic","authority":"ClinVar",
                   "clinvar":"Pathogenic","cpsr":"Pathogenic","genotype":"{genotype}","inheritance":"{moi}"}}"#
            )
        };
        let rows = [
            row("RET", "heterozygous", "AD"),
            row("TGFBR1", "heterozygous", "AD"),
            row("GLA", "hemizygous", "XL"),
            row("BRCA1", "heterozygous", "AD"),
            row("GENEX", "heterozygous", "AD"),
        ];
        let summary = parse(&format!(
            r#""cpsr":{{"state":"ok","data":{{"plp":[{}]}}}}"#,
            rows.join(",")
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 5);
        let get = |gene: &str| {
            found
                .iter()
                .find(|f| f.title.contains(&format!("({gene})")))
                .unwrap()
        };
        for (gene, context) in [
            (
                "RET",
                "familial medullary thyroid cancer, multiple endocrine neoplasia type 2",
            ),
            ("TGFBR1", "aortopathy (Loeys-Dietz syndrome)"),
            ("GLA", "Fabry disease"),
            ("BRCA1", "hereditary breast and ovarian cancer"),
        ] {
            let f = get(gene);
            assert_eq!(f.title, format!("CPSR P/LP variant ({gene})"));
            // No condition and no fit to its inheritance: not "Take to a
            // doctor".
            assert_eq!(f.level, Level::Review, "{gene}");
            assert!(
                f.text.contains(&format!(
                    "Gene context: {gene} is known for {context}. This row does not say which condition the classification is for."
                )),
                "{}",
                f.text
            );
            assert!(!f.text.contains("cancer risk"), "{}", f.text);
            // The finding is CPSR's: it does not name the secondary-findings
            // list, which a run can opt out of.
            assert!(!f.text.contains("ACMG"), "{}", f.text);
        }
        let other = get("GENEX");
        assert_eq!(other.title, "CPSR P/LP variant (GENEX)");
        assert_eq!(other.level, Level::Review);
        assert!(
            other
                .text
                .contains("this row does not say which condition the classification is for"),
            "{}",
            other.text
        );
    }

    /// CPSR writes "AR" for its X-linked genes too, and one copy of NBN has a
    /// reported cancer risk: neither is a carrier finding, and the NBN row
    /// says why.
    #[test]
    fn a_cpsr_ar_mark_on_x_or_in_a_one_copy_risk_gene_is_no_carrier_finding() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[
              {"gene":"GLA","variant":"X:101398034 C>T","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Pathogenic","genotype":"het","inheritance":"AR"},
              {"gene":"NBN","variant":"8:89971213 T>C","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Pathogenic","genotype":"het","inheritance":"AR"}
            ]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 2);
        for (f, title, words) in [
            (
                &found[0],
                "CPSR P/LP variant (GLA)",
                "does not say which condition the classification is for",
            ),
            (
                &found[1],
                "One changed copy of NBN (CPSR)",
                "has been linked to a health risk of its own, so this is not read as a carrier result",
            ),
        ] {
            assert_eq!(f.title, title);
            assert_eq!(f.level, Level::Review, "{title}");
            assert!(f.text.contains(words), "{}", f.text);
            assert!(!f.text.contains("carrier status"), "{}", f.text);
        }
    }

    /// CPSR marks MUTYH "AR", and the carrier list gives it a dominant
    /// condition too, so a call only CPSR has is no carrier result.
    #[test]
    fn one_cpsr_copy_of_a_gene_with_a_dominant_condition_is_no_carrier_finding() {
        let row = |gene: &str, variant: &str| {
            let summary = parse(&format!(
                r#""cpsr":{{"state":"ok","data":{{"plp":[
                  {{"gene":"{gene}","variant":"{variant}","final":"Pathogenic","authority":"CPSR",
                   "clinvar":"","cpsr":"Pathogenic","genotype":"het","inheritance":"AR"}}]}}}}"#
            ));
            let mut found = Vec::new();
            clinical_findings(&summary, &mut found);
            assert_eq!(found.len(), 1, "{gene}");
            found.remove(0)
        };
        let mutyh = row("MUTYH", "1:45332000 AG>A");
        assert_eq!(mutyh.level, Level::Review);
        assert!(mutyh.text.contains("not read as a carrier result"));
        assert!(!mutyh.text.contains("compatible with carrier status"));
        assert_eq!(row("NTHL1", "16:2046238 G>A").level, Level::Carrier);
    }

    /// The card names each P/LP row, so every such row, a carrier one too,
    /// keeps a child's page closed, and each line has the tag of its result.
    #[test]
    fn each_cpsr_row_the_card_names_closes_a_childs_page() {
        for (gene, variant, level) in [
            ("NTHL1", "16:2046238 G>A", "carrier"),
            ("MUTYH", "1:45331556 C>T", "review"),
            ("GLA", "X:101398034 C>T", "review"),
        ] {
            let summary = pycompat::json::loads(&format!(
                r#"{{"databases":{{}},"sections":{{"cpsr":{{"state":"ok","data":{{"call_floor_dp":10,"low_confidence":0,"classification":{{"Pathogenic":1}},
                   "classification_column":"CLASSIFICATION","plp":[{{"gene":"{gene}","variant":"{variant}",
                   "final":"Pathogenic","clinvar":"Pathogenic","cpsr":"Pathogenic","authority":"ClinVar",
                   "genotype":"het","inheritance":"AR","dp":30,"low_confidence":false}}]}}}}}}}}"#
            ))
            .unwrap();
            let overview = crate::results::overview(&summary).unwrap();
            assert_eq!(val(&overview, "act_gate_count"), &Value::Int(1), "{gene}");
            let doc = crate::results::build("S", &summary, None).unwrap();
            let found = list(val(&doc, "findings"));
            assert_eq!(found.len(), 1, "{gene}");
            assert_eq!(str_val(val(&found[0], "level")), level);
            assert_eq!(val(&found[0], "close_with_act"), &Value::Bool(true));
            let card = list(val(&doc, "chapters"))
                .iter()
                .flat_map(|c| list(val(c, "sections")))
                .find(|c| str_val(val(c, "id")) == "cpsr")
                .unwrap();
            let named: Vec<usize> = list(val(card, "lines"))
                .iter()
                .enumerate()
                .filter(|(_, l)| str_val(l).contains(gene))
                .map(|(i, _)| i)
                .collect();
            assert_eq!(named.len(), 1, "{gene}: {card:?}");
            let tags = list(val(val(val(&doc, "veil"), "lines"), "cpsr"));
            assert_eq!(&tags[named[0]], val(&found[0], "id"), "{gene}");
        }
    }

    #[test]
    fn cpsr_keeps_disagreement_and_recessive_carrier_separate_from_cancer_risk() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[
              {"gene":"APC","variant":"5:100 A>G","final":"Benign","authority":"ClinVar",
               "clinvar":"Benign","cpsr":"Pathogenic","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"BRCA1","variant":"17:100 A>G","final":"Likely_Pathogenic","authority":"ClinVar",
               "clinvar":"Likely_Pathogenic","cpsr":"Likely Benign","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"NTHL1","variant":"16:100 A>G","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Pathogenic","genotype":"heterozygous","inheritance":"AR"},
              {"gene":"MLH1","variant":"3:100 A>G","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"VUS","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"APC","variant":"5:101 G>A","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Likely_Pathogenic","genotype":"heterozygous","inheritance":"AD"}
            ]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 5);
        assert!(found[0].level == Level::Review);
        assert!(found[0].text.contains("Benign"));
        assert!(!found[0].text.contains("cancer risk"));
        assert!(found[1].level == Level::Review);
        assert!(
            found[1]
                .text
                .contains("ClinVar as the classification source")
        );
        assert!(found[2].level == Level::Carrier);
        assert!(found[2].text.contains("compatible with carrier status"));
        assert!(evidence_of(&found[2]).contains(&"Genotype: heterozygous".to_owned()));
        assert!(found[3].level == Level::Review);
        assert!(found[3].text.contains("reports MLH1 as Pathogenic"));
        assert!(
            evidence_of(&found[3])
                .iter()
                .any(|line| line.contains("VUS"))
        );
        assert!(found[4].level == Level::Review);
    }

    /// A row that only CPSR's own rules call P/LP, whose final class is
    /// ClinVar's Benign, is a disagreement in the summary, not a P/LP row
    /// (`og_summary::collect::cpsr`). It still gets the classification
    /// review it got when the summary listed it under `plp`, and it is not
    /// shown as a P/LP variant.
    #[test]
    fn an_own_class_only_plp_disagreement_keeps_its_classification_review() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[],"disagreements":[
              {"gene":"APC","variant":"5:112800000 T>C","final":"Benign","authority":"ClinVar",
               "clinvar":"Benign","cpsr":"Likely Pathogenic","acmg_codes":"PVS1",
               "low_confidence":true,"cdna":{"check":"not_checked"}}
            ]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let apc: Vec<_> = found.iter().filter(|f| f.text.contains("APC")).collect();
        let titles: Vec<&str> = found.iter().map(|f| f.title.as_str()).collect();
        assert_eq!(apc.len(), 1, "{titles:?}");
        assert!(apc[0].level == Level::Review);
        assert!(
            apc[0].text.contains("Compare the classifications"),
            "{}",
            apc[0].text
        );
        assert!(
            !apc[0].text.contains("CPSR's exploratory panel"),
            "{}",
            apc[0].text
        );
        assert!(
            evidence_of(apc[0])
                .iter()
                .any(|l| l == "CPSR's own class: Likely Pathogenic")
        );

        // A disagreement that no class calls P/LP stays out of the findings,
        // as before.
        let none = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[],"disagreements":[
              {"gene":"MSH6","variant":"2:100 A>G","final":"Uncertain_significance",
               "authority":"ClinVar","clinvar":"Uncertain_significance","cpsr":"Likely Benign"}
            ]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&none, &mut found);
        assert!(found.iter().all(|f| !f.text.contains("MSH6")));
    }

    #[test]
    fn held_clinical_cpsr_conflict_keeps_evidence_after_merging() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[{
                "gene":"DEMO","variant":"chr1:120 A>G","final":"Pathogenic",
                "authority":"ClinVar","clinvar":"Pathogenic","cpsr":"Benign",
                "genotype":"het","inheritance":"AD","low_confidence":true,
                "call_evidence":"Confirm the synthetic call"
            }]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        let held = found.pop().unwrap();
        assert_eq!(held.level, Level::Review);
        assert_eq!(held.title, "Unconfirmed CPSR match in DEMO");
        assert!(held.close_with_act);
        assert!(held.text.contains("Confirm the synthetic call"));
        let evidence = evidence_of(&held);
        for expected in [
            "Class: Pathogenic",
            "Classification source: ClinVar",
            "ClinVar: Pathogenic",
            "CPSR's own class: Benign",
            "Genotype: het",
            "Inheritance: AD",
            "Call: Confirm the synthetic call",
            "CPSR classification conflict: Compare the classifications before drawing a conclusion.",
        ] {
            assert_eq!(
                evidence
                    .iter()
                    .filter(|line| line.as_str() == expected)
                    .count(),
                1,
                "{expected}: {evidence:?}"
            );
        }

        let independent = Finding::new(
            Level::Act,
            "clinvar",
            &["independent"],
            "Supported variant",
            "",
        )
        .variant(VariantKey::parse("chr1:120 A>G"));
        let merged = resolve_group(
            &summary,
            None,
            vec![independent, held],
            &mut HashSet::new(),
            true,
        )
        .unwrap();
        assert_eq!(merged.level, Level::Act);
        assert!(merged.close_with_act);
        let evidence = evidence_of(&merged);
        for expected in [
            "CPSR's own class: Benign",
            "CPSR call: Confirm the synthetic call",
            "CPSR classification conflict: Compare the classifications before drawing a conclusion.",
        ] {
            assert_eq!(
                evidence
                    .iter()
                    .filter(|line| line.as_str() == expected)
                    .count(),
                1,
                "{expected}: {evidence:?}"
            );
        }
        let mut repeated = Vec::new();
        clinical_findings(&summary, &mut repeated);
        clinical_findings(&summary, &mut repeated);
        let repeated = resolve_group(&summary, None, repeated, &mut HashSet::new(), true).unwrap();
        let comparison = "CPSR classification conflict: Compare the classifications before drawing a conclusion.";
        let evidence = evidence_of(&repeated);
        assert_eq!(
            evidence
                .iter()
                .filter(|line| line
                    .contains("Compare the classifications before drawing a conclusion."))
                .count(),
            1,
            "{evidence:?}"
        );
        assert!(evidence.iter().any(|line| line == comparison));
    }

    /// A ClinVar hit in BRCA1 on the SF card: one ClinVar P/LP hit whose
    /// condition step 6 copied, so it carries the disease ACMG lists.
    const BRCA1: &str = r#""clinical": {"state": "ok", "data": {"variants": 1, "acmg_sf": {
        "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact": [], "high_impact_checked": true,
        "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43045712 G>A", "genotype": "het",
          "significance": "Pathogenic", "stars": 3, "low_confidence": false,
          "clinvar_condition": "Hereditary breast ovarian cancer syndrome", "clinvar_condition_ids": [],
          "acmg_phenotype": "hereditary breast and ovarian cancer", "condition_not_acmg": false,
          "rule": "All P and LP", "rule_note": null, "severity": null}]}}}"#;

    /// A deletion of a table that may be from an earlier run is on the SV
    /// card and on the secondary-findings card. The merged finding is one to
    /// review, says why, and its gene stays closed with the act results; so
    /// does the secondary finding alone, class 4 included. Control: the same
    /// deletion without the doubt is a result to act on.
    #[test]
    fn a_secondary_sv_of_a_table_in_doubt_is_a_review_finding() {
        let why = "AnnotSV's table is older than its input, so the class 4-5 table may be from \
                   an earlier run";
        let found = |class: &str, doubt: bool, sv_card: bool| {
            let (note, table_note) = if doubt {
                (format!("\"{why}\""), format!(r#", "table_note": "{why}""#))
            } else {
                ("null".to_owned(), String::new())
            };
            let sv = format!(
                r#", "annotsv": {{"state": "ok", "data": {{"count": 1, "consensus": true, "rows": [
                {{"type": "DEL", "sv": "17:43057100-43060000", "acmg_class": "{class}",
                 "length": "-2900", "genes": ["BRCA1"], "caller": "manta", "support": 2,
                 "support_callers": ["manta", "delly"], "gt": "0/1"}}]{table_note}}}}}"#
            );
            let summary = parse(&format!(
                r#""clinical": {{"state": "ok", "data": {{"acmg_sf": {{"version": "ACMG SF v3.3",
                "high_impact_checked": true, "high_impact": [], "clinvar_hits": [],
                "structural": [{{"gene": "BRCA1", "variant": "DEL chr17:43057100-43060000",
                 "acmg_class": "{class}", "caller": "manta", "support": 2, "via": null}}],
                "structural_checked": true, "structural_note": {note}}}}}}}{}"#,
                if sv_card { sv.as_str() } else { "" }
            ));
            let mut found = crate::results::finding_rows(&summary);
            assert_eq!(found.len(), 1, "one finding for the deletion");
            found.pop().unwrap()
        };
        for class in ["5", "4"] {
            for sv_card in [true, false] {
                let f = found(class, true, sv_card);
                assert_eq!(
                    f.level,
                    Level::Review,
                    "class {class}, {sv_card}: {}",
                    f.title
                );
                assert!(f.close_with_act, "class {class}, {sv_card}");
                let said = format!("{} {}", f.text, evidence_of(&f).join(" "));
                assert!(said.contains(why), "class {class}, {sv_card}: {said}");
                let f = found(class, false, sv_card);
                assert_eq!(f.level, Level::Act, "class {class}, {sv_card}: {}", f.title);
                let said = format!("{} {}", f.text, evidence_of(&f).join(" "));
                assert!(!said.contains("earlier run"), "{said}");
            }
        }
    }

    #[test]
    fn array_secondary_and_cancer_matches_are_review_cards() {
        let summary = parse(
            r#""acmg_sf": {"state": "ok", "data": {
            "version": "ACMG SF v3.3", "clinvar_hits": [], "high_impact": [], "structural": [],
            "not_reported": [{"gene": "BRCA1", "variant": "chr17:43000001 G>A",
              "call_evidence": "Genotyping array call. Confirm with clinical testing"}]}},
            "cpsr": {"state": "ok", "data": {"plp": [{"gene": "BRCA1",
              "variant": "chr17:43000001 G>A",
              "call_evidence": "Genotyping array call. Confirm with clinical testing"}]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let review = found
            .iter()
            .filter(|item| item.title.starts_with("Unconfirmed"));
        assert_eq!(review.clone().count(), 2);
        assert!(review.clone().all(|item| item.level == Level::Review));
        assert!(
            review
                .clone()
                .all(|item| item.text.contains("Confirm with clinical testing"))
        );
        assert!(
            !found
                .iter()
                .any(|item| item.title.starts_with("Secondary finding in"))
        );
    }

    #[test]
    fn merged_clinvar_high_and_cpsr_call_without_quality_stays_review() {
        use og_summary::collect::{Group, Input, group_b};
        use std::path::Path;

        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let sample = std::env::temp_dir().join(format!("og-live-untyped-{}", std::process::id()));
        for folder in ["vcf", "clinvar", "clinical", "cpsr"] {
            std::fs::create_dir_all(sample.join(folder)).unwrap();
        }
        let source = "##fileformat=VCFv4.2\n##source=DeepVariant\n";
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let site = "chr17\t43000001\t.\tG\tA\t.\tPASS";
        let high_only = "chr17\t43000002\t.\tG\tT\t.\tPASS";
        let btd =
            "chr3\t15645186\t.\tG\tC\t.\tPASS\tGENEINFO=BTD:1122;CLNSIG=Pathogenic\tGT\t0/1\n";
        std::fs::write(
            sample.join("vcf/S.vcf"),
            format!(
                "{source}{header}{site}\t.\tGT:AD\t0/1:18,17\n{high_only}\t.\tGT:AD\t0/1:18,17\n"
            ),
        )
        .unwrap();
        std::fs::write(
            sample.join("clinvar/S_clinvar_hits.vcf"),
            format!("{source}{header}{site}\tGENEINFO=BRCA1:672;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\tGT:AD\t0/1:18,17\n{btd}"),
        ).unwrap();
        std::fs::write(
            sample.join("clinical/S_clinical.vcf.gz"),
            format!("{source}##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|IMPACT|SYMBOL|Consequence|gnomADe_AF\">\n{header}{site}\tCSQ=A|HIGH|BRCA1|stop_gained|0.0001\tGT:AD\t0/1:18,17\n{high_only}\tCSQ=T|HIGH|BRCA1|stop_gained|0.0001\tGT:AD\t0/1:18,17\n"),
        ).unwrap();
        std::fs::write(
            sample.join("cpsr/S.cpsr.grch38.classification.tsv.gz"),
            "VAR_ID\tSYMBOL\tCLASSIFICATION\tDP_CONTROL\n17_43000001_G_A\tBRCA1\tPathogenic\t35\n17_43000001_G_C\tBRCA1\tPathogenic\t35\n17_43000002_G_T\tBRCA1\tLikely_pathogenic\t35\n",
        ).unwrap();
        let summary = group_b::collect(&Input {
            sample: "S".into(),
            sample_dir: sample.display().to_string(),
            declared_sex: None,
            assets: root.join("assets").display().to_string(),
            group: Group::B,
            tables: root.join("bin").display().to_string(),
        })
        .unwrap()
        .to_json();
        std::fs::remove_dir_all(&sample).unwrap();
        let acmg = val(val(val(&summary, "sections"), "acmg_sf"), "data");
        let apart = rows(val(acmg, "not_reported"));
        for source in ["ClinVar", "HIGH impact"] {
            assert!(apart.iter().any(|row| {
                str_val(val(row, "source")) == source
                    && str_val(val(row, "call_evidence"))
                        .contains("No genotype quality or read depth")
            }));
        }
        let hypo = apart
            .iter()
            .find(|row| str_val(val(row, "gene")) == "BTD")
            .unwrap();
        assert_eq!(str_val(val(hypo, "severity")), "hypomorph");
        assert!(str_val(val(hypo, "reason")).contains("p.Asp444His"));
        assert!(str_val(val(hypo, "call_evidence")).contains("No genotype quality or read depth"));
        assert!(
            !apart
                .iter()
                .any(|row| str_val(val(row, "source")) == "ClinVar"
                    && str_val(val(row, "variant")).contains("43000002"))
        );
        let sources = crate::results::findings(&summary).unwrap();
        assert!(
            !sources
                .iter()
                .any(|row| row.section == "clinical-filter" && row.gene.as_deref() == Some("BTD"))
        );
        assert!(sources.iter().any(|row| row.section == "cpsr"
            && row.level == "review"
            && row.text.contains("43000002 G>T")));
        for section in ["clinvar", "clinical-filter", "cpsr"] {
            assert!(
                sources
                    .iter()
                    .any(|row| row.section == section && row.level == "review"),
                "{section}: {sources:?}"
            );
        }
        let page = crate::results::build("S", &summary, None).unwrap();
        let merged = rows(val(&page, "findings"));
        let held: Vec<_> = merged
            .iter()
            .filter(|row| {
                str_val(val(row, "gene")) == "BRCA1"
                    && text(val(row, "text")).contains("No genotype quality or read depth")
            })
            .collect();
        assert_eq!(held.len(), 2, "{merged:?}");
        assert!(
            held.iter()
                .all(|row| str_val(val(row, "level")) == "review")
        );
        // A CPSR P/LP row with a good call names no condition: review too.
        assert!(sources.iter().any(|r| r.section == "cpsr"
            && r.level == "review"
            && r.detail.as_ref().is_some_and(|d| d.contains("G>C"))));
    }

    /// A 1/1 call in a gene reported on one allele counts while the copy
    /// number stays unresolved, as step 50's summary saves it: the finding
    /// is a secondary finding, and its visible genotype says one or two
    /// copies, never a bare "hom".
    #[test]
    fn a_counted_hom_of_unresolved_copy_number_shows_one_or_two_copies() {
        use og_summary::collect::phase::HOM_AS_CALLED;
        let summary = parse(&format!(
            r#""clinical": {{"state": "ok", "data": {{"variants": 1, "acmg_sf": {{
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact": [], "high_impact_checked": true,
            "clinvar_hits": [{{"gene": "LDLR", "variant": "chr19:11100000 C>T", "genotype": "{HOM_AS_CALLED}",
              "significance": "Pathogenic", "stars": 2, "low_confidence": false,
              "clinvar_condition": "Familial hypercholesterolemia", "clinvar_condition_ids": [],
              "acmg_phenotype": "familial hypercholesterolemia", "condition_not_acmg": false,
              "rule": "All P and LP", "rule_note": null, "severity": null,
              "interpretation": "result unclear; confirm with clinical testing",
              "clinical_assessment": {{"version": 4, "outcome": "unclear", "witness": []}},
              "evidence_notes": ["Both copies were called with this allele, but the evidence here cannot tell that from one copy with the allele and the other deleted; either way the allele is present"]}}]}}}}}}"#
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let f = found
            .iter()
            .find(|f| f.title.ends_with(" in LDLR"))
            .expect("the LDLR finding");
        assert_eq!(f.level, Level::Act, "{}", f.title);
        assert_eq!(f.title, "Secondary finding in LDLR");
        let detail = f.detail.as_deref().unwrap_or_default();
        assert!(detail.ends_with(HOM_AS_CALLED), "{detail}");
        assert!(!detail.ends_with(" hom"), "{detail}");
        assert!(evidence_of(f).contains(&format!("Genotype: {HOM_AS_CALLED}")));
        assert!(!f.text.contains("two copies") && !f.text.contains("two changed"));
    }

    /// The SF finding opens in plain words: the gene is one doctors report
    /// even unasked, the disease it is listed for, and that this is no
    /// diagnosis. The list's name and the ClinVar class stay in the
    /// evidence rows.
    /// The same BRCA1 P/LP call from CPSR, alone and beside the
    /// secondary-findings card. Alone, the row gives no condition for its
    /// class and no fit of the genotype to it: it is worth a look, and the
    /// lead still says it asks a clinician, never that nothing needs one.
    /// With the card, which reads ClinVar's condition for the allele (the
    /// disease the list gives BRCA1) and a heterozygous call for a dominant
    /// condition, the allele is a finding for a doctor.
    #[test]
    fn a_brca1_call_supported_by_its_condition_and_genotype_keeps_its_priority() {
        let cpsr = r#""cpsr": {"state": "ok", "data": {"plp": [{"gene": "BRCA1",
            "variant": "chr17:43045712 G>A", "final": "Pathogenic", "authority": "ClinVar",
            "clinvar": "Pathogenic", "cpsr": "Pathogenic", "genotype": "heterozygous",
            "inheritance": "AD"}]}}"#;
        let lead = |summary: &Summary, found: &[Finding]| -> String {
            crate::headlines::lead(summary, found)
                .iter()
                .map(|p| p.text.as_str())
                .collect()
        };
        let alone = parse(cpsr);
        let mut found = Vec::new();
        clinical_findings(&alone, &mut found);
        let row = found
            .iter()
            .find(|f| f.title == "CPSR P/LP variant (BRCA1)")
            .expect("the CPSR row");
        assert_eq!(row.level, Level::Review);
        assert!(
            found.iter().all(|f| f.level != Level::Act),
            "{:?}",
            found.iter().map(|f| &f.title).collect::<Vec<_>>()
        );
        let said = lead(&alone, &found);
        assert!(
            said.contains(
                "is marked to act on, but one result worth a look asks a clinician to confirm or follow up"
            ),
            "{said}"
        );
        assert!(!said.contains("needs a doctor"), "{said}");
        let both = parse(&format!("{BRCA1}, {cpsr}"));
        let mut found = Vec::new();
        clinical_findings(&both, &mut found);
        let sf = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the SF finding");
        assert_eq!(sf.level, Level::Act);
        let said = lead(&both, &found);
        assert!(said.contains("one finding should go to a doctor"), "{said}");
    }

    #[test]
    fn the_sf_finding_says_why_in_plain_words() {
        let mut found = Vec::new();
        clinical_findings(&parse(BRCA1), &mut found);
        let f = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the SF finding");
        assert!(
            f.text.contains("hereditary breast and ovarian cancer"),
            "{}",
            f.text
        );
        assert!(f.text.contains("not a diagnosis"), "{}", f.text);
        assert!(f.text.contains("certified laboratory"), "{}", f.text);
        assert!(!f.text.contains("ACMG"), "{}", f.text);
        let ev = evidence_of(f);
        assert!(
            ev.contains(&"Reporting list: ACMG SF v3.3".to_owned()),
            "{ev:?}"
        );
        assert!(
            ev.iter().any(|e| e.starts_with(
                "Why it is reported: ClinVar Pathogenic; \
                ClinVar condition: Hereditary breast ovarian cancer syndrome"
            )),
            "{ev:?}"
        );
    }

    /// Two KCNH2 hits, short QT first, then long QT: each finding opens with
    /// its own hit's disease, not the first hit's.
    #[test]
    fn each_sf_finding_names_its_own_hits_disease() {
        let hit = |pos: u32, condition: &str, phenotype: &str| {
            format!(
                r#"{{"gene": "KCNH2", "variant": "chr7:{pos} G>A", "genotype": "het",
                "significance": "Pathogenic", "stars": 2, "low_confidence": false,
                "clinvar_condition": "{condition}", "clinvar_condition_ids": [],
                "acmg_phenotype": "{phenotype}", "condition_not_acmg": false,
                "rule": "All P and LP", "rule_note": null, "severity": null}}"#
            )
        };
        let summary = parse(&format!(
            r#""clinical": {{"state": "ok", "data": {{"variants": 2, "acmg_sf": {{
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact": [],
            "high_impact_checked": true, "clinvar_hits": [{}, {}]}}}}}}"#,
            hit(150_950_000, "Short QT syndrome 1", "short QT syndrome"),
            hit(150_950_100, "Long QT syndrome 2", "long QT syndrome type 2"),
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let text = |pos: u32| {
            let variant = format!("Variant: chr7:{pos} G>A");
            found
                .iter()
                .find(|f| {
                    f.title == "Secondary finding in KCNH2" && evidence_of(f).contains(&variant)
                })
                .map(|f| f.text.clone())
                .expect("the SF finding")
        };
        let (short, long) = (text(150_950_000), text(150_950_100));
        assert!(short.contains("(short QT syndrome)"), "{short}");
        assert!(long.contains("(long QT syndrome type 2)"), "{long}");
        assert!(!long.contains("short QT"), "{long}");
    }

    /// A HIGH-impact record and a deletion in KCNH2 carry no disease of their
    /// own in an older `summary.json`: each finding opens with the disease
    /// ACMG lists the gene for, not the short QT of the gene's first hit.
    #[test]
    fn an_sf_finding_without_a_disease_never_borrows_a_short_qt_hits() {
        let summary = parse(
            r#""clinical": {"state": "ok", "data": {"variants": 2, "acmg_sf": {
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": true,
            "clinvar_hits": [{"gene": "KCNH2", "variant": "chr7:150950000 G>A", "genotype": "het",
                "significance": "Pathogenic", "stars": 2, "low_confidence": false,
                "clinvar_condition": "Short QT syndrome 1", "clinvar_condition_ids": [],
                "acmg_phenotype": "short QT syndrome", "condition_not_acmg": false,
                "rule": "All P and LP", "rule_note": null, "severity": null}],
            "high_impact": [{"gene": "KCNH2", "variant": "chr7:150950100 G>A", "genotype": "het",
                "consequence": "stop_gained"}],
            "structural": [{"gene": "KCNH2", "variant": "DEL chr7:150960000-150970000",
                "acmg_class": "5", "support": 2, "caller": null, "via": null}]}}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        for (variant, disease) in [
            ("chr7:150950000 G>A", "(short QT syndrome)"),
            ("chr7:150950100 G>A", "(long QT syndrome type 2)"),
            ("DEL chr7:150960000-150970000", "(long QT syndrome type 2)"),
        ] {
            let row = format!("Variant: {variant}");
            let finding = found
                .iter()
                .find(|f| evidence_of(f).contains(&row))
                .unwrap_or_else(|| panic!("no finding for {variant}"));
            assert!(
                finding.text.contains(disease),
                "{variant}: {}",
                finding.text
            );
        }
    }

    /// A carrier row below the call floor, and two heterozygous hits of one
    /// recessive gene, show the mark and the pair on the carrier finding; a
    /// row with neither gains no evidence line.
    #[test]
    fn a_carrier_finding_shows_its_call_and_its_pair() {
        let summary = parse(
            r#""carrier": {"state": "ok", "data": {"genes_on_list": 3, "set_aside": [], "hom_or_hemizygous": [],
              "carriers": [
                {"gene": "GENE1", "variant": "chr1:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition one", "low_confidence": true},
                {"gene": "GENE2", "variant": "chr2:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition two", "low_confidence": false,
                 "pair": "possible two hits", "phase": "phase unknown"},
                {"gene": "GENE3", "variant": "chr3:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition three", "low_confidence": false}]}}"#,
        );
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        let ev = |gene: &str| {
            evidence_of(
                found
                    .iter()
                    .find(|f| f.gene == s(gene))
                    .expect("the carrier finding"),
            )
        };
        assert!(ev("GENE1").contains(&"Call: low confidence: check the reads".to_owned()));
        assert!(
            ev("GENE2")
                .iter()
                .any(|e| e.contains(og_summary::collect::phase::UNCLEAR))
        );
        assert!(
            !ev("GENE3")
                .iter()
                .any(|e| e.starts_with("Call") || e.starts_with("Second hit")),
            "{:?}",
            ev("GENE3")
        );
    }
    /// A summary written before `x_dominant_het` holds a heterozygous XLD
    /// call in `carriers`: the card does not count it as a carrier finding,
    /// still lists it, raises attention and gives the XLD note.
    #[test]
    fn a_saved_x_linked_dominant_row_in_carriers_is_not_a_carrier_finding() {
        let summary = parse(
            r#""carrier": {"state": "ok", "data": {"genes_on_list": 3, "set_aside": [], "hom_or_hemizygous": [],
              "carriers": [
                {"gene": "PHEX", "variant": "chrX:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "XLD", "condition": "Hypophosphatemic rickets", "low_confidence": false},
                {"gene": "F8", "variant": "chrX:200 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "XL", "condition": "Hemophilia A", "low_confidence": false}]}}"#,
        );
        let c = card("carrier-list", &summary).unwrap();
        assert!(
            c.facts.contains(&strings(["Carrier findings", "1"])),
            "{:?}",
            c.facts
        );
        let table = c.table.as_ref().expect("a table");
        assert_eq!(rows(val(table, "rows")).len(), 2, "{table:?}");
        assert!(
            c.lines.iter().any(|l| l == carrier::X_DOMINANT_NOTE),
            "{:?}",
            c.lines
        );
        assert!(c.attention);
    }

    /// Carrier rows of one recessive gene, as the carrier list writes them:
    /// `pair` and `phase` given as `(pair, phase)`, either one `None`.
    fn carriers(rows: &[(&str, Option<&str>, Option<&str>)]) -> Summary {
        let rows: Vec<String> = rows
            .iter()
            .enumerate()
            .map(|(i, (gene, pair, phase))| {
                let opt = |k: &str, v: &Option<&str>| match v {
                    Some(v) => format!(r#", "{k}": "{v}""#),
                    None => String::new(),
                };
                format!(
                    r#"{{"gene": "{gene}", "variant": "chr1:{} C>T", "genotype": "het",
                     "significance": "Pathogenic", "stars": 2, "inheritance": "AR",
                     "condition": "Condition of {gene}", "low_confidence": false{}{}}}"#,
                    100 + i,
                    opt("pair", pair),
                    opt("phase", phase)
                )
            })
            .collect();
        parse(&format!(
            r#""carrier": {{"state": "ok", "data": {{"genes_on_list": 3, "set_aside": [],
              "hom_or_hemizygous": [], "carriers": [{}]}}}}"#,
            rows.join(", ")
        ))
    }

    /// Two hits that read-backed phase puts on different copies are no
    /// carrier finding: the row opens with both copies hit, at the level
    /// of a homozygous row. Two hits on one copy (cis) stay a carrier.
    #[test]
    fn a_cached_trans_label_remains_provisional() {
        let trans = "in trans: read-backed phase puts them on different copies (phase set 77)";
        let cis = "two heterozygous variants in cis: read-backed phase puts them on the same copy \
                   (phase set 9), so one copy is hit";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                ("ATP7B", Some("two hits"), Some(trans)),
                ("ATP7B", Some("two hits"), Some(trans)),
                ("CFTR", None, Some(cis)),
                ("CFTR", None, Some(cis)),
            ]),
            &mut found,
        );
        let pair: Vec<_> = found.iter().filter(|f| f.gene == s("ATP7B")).collect();
        assert_eq!(pair.len(), 2);
        for finding in pair {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(finding.text.contains(og_summary::collect::phase::UNCLEAR));
            assert!(!finding.text.contains("both copies are hit"));
        }
    }

    /// Two hits whose phase is unknown may sit on one copy: the row says
    /// so, never "not affected" and never "both copies are hit", and asks
    /// for a review. A pair that needs a low-confidence call says to
    /// confirm it.
    #[test]
    fn an_unphased_pair_may_sit_on_one_copy() {
        let unknown = "phase unknown: no read-backed phase links the variants, so they may sit \
                       on the same copy (cis)";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                ("MUTYH", Some("possible two hits"), Some(unknown)),
                ("MUTYH", Some("possible two hits"), Some(unknown)),
                (
                    "GAA",
                    Some("possible two hits (low-confidence call)"),
                    Some(unknown),
                ),
                (
                    "GAA",
                    Some("possible two hits (low-confidence call)"),
                    Some(unknown),
                ),
            ]),
            &mut found,
        );
        let pairs: Vec<_> = found
            .iter()
            .filter(|f| f.gene == s("MUTYH") || f.gene == s("GAA"))
            .collect();
        assert_eq!(pairs.len(), 4);
        for finding in &found {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(
                finding.text.contains(og_summary::collect::phase::UNCLEAR),
                "{}",
                finding.text
            );
        }
    }

    /// Predictions and open clinical evidence remain at Review, even if
    /// an older summary listed them with its positive findings.
    #[test]
    fn an_sf_row_listed_apart_is_not_said_to_count() {
        let row = |gene: &str, marks: &str| {
            format!(
                r#"{{"gene": "{gene}", "variant": "chr2:100 C>T", "genotype": "het",
                 "consequence": "stop_gained", "transcript": "MANE", "frequency": "rare",
                 "rule": "All P and LP", "rule_note": null, "severity": null{marks}}}"#
            )
        };
        let high = [
            row(
                "MSH2",
                r#", "weak_call": true, "call_note": "alt reads 0.07""#,
            ),
            row("MYBPC3", r#", "call_unverified": true"#),
            row("PKP2", r#", "frequency_unknown": true"#),
            row("MLH1", ""),
        ]
        .join(", ");
        let summary = parse(&format!(
            r#""clinical": {{"state": "ok", "data": {{"variants": 4, "acmg_sf": {{
                "version": "ACMG SF v3.3", "genes_on_list": 84, "clinvar_hits": [
                  {{"gene": "BRCA2", "variant": "chr13:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": true}},
                  {{"gene": "BRCA1", "variant": "chr17:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false}},
                  {{"gene": "APC", "variant": "chr5:100 C>T", "genotype": "unknown",
                    "significance": "Pathogenic", "low_confidence": false}},
                  {{"gene": "TTN", "variant": "chr2:178600000 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false,
                    "rule_condition": "TTN truncation has not been established"}}],
                "high_impact": [{high}], "high_impact_checked": true,
                "not_reported": [
                  {{"gene": "LMNA", "variant": "chr1:156130000 C>T",
                    "rule_condition": "LMNA cardiac case evidence is unavailable"}}]}}}}}}"#
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        for gene in ["BRCA2", "APC", "MSH2", "MYBPC3", "PKP2", "MLH1", "TTN"] {
            let finding = found
                .iter()
                .find(|f| f.title == format!("Variant to review in {gene}"))
                .expect("the review finding");
            assert!(finding.level == Level::Review, "{gene}");
            assert!(finding.text.contains("needs checking first"), "{gene}");
        }
        let positive = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the positive control");
        assert!(positive.level == Level::Act);
        assert!(positive.text.contains("the gene's reporting rule counts"));
        let lmna = found
            .iter()
            .find(|f| f.gene == s("LMNA"))
            .expect("the set-aside LMNA row is still visible");
        assert!(lmna.level == Level::Review);
        assert!(
            lmna.text
                .contains("LMNA cardiac case evidence is unavailable")
        );
    }
    /// A pair whose trans proof needs a low-confidence call does have a
    /// phase: the row says so, asks to confirm the call, and never claims
    /// that no phase links the two or that both copies are hit.
    #[test]
    fn a_trans_pair_through_a_weak_call_asks_to_confirm_it() {
        let phase = "a call below the call floor (low confidence) is one of them, so confirm it \
                     first; in trans: read-backed phase puts them on different copies (phase set 5)";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                (
                    "RPE65",
                    Some("possible two hits (low-confidence call)"),
                    Some(phase),
                ),
                (
                    "RPE65",
                    Some("possible two hits (low-confidence call)"),
                    Some(phase),
                ),
            ]),
            &mut found,
        );
        let pair: Vec<_> = found.iter().filter(|f| f.gene == s("RPE65")).collect();
        assert_eq!(pair.len(), 2);
        for finding in &found {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(
                finding.text.contains(og_summary::collect::phase::UNCLEAR),
                "{}",
                finding.text
            );
            assert!(!finding.text.contains("both copies are hit"));
        }
    }
    /// A run whose step 23 wrote no card shows the step 6 card's findings,
    /// as both reports do: a pathogenic BRCA1 hit is a secondary finding,
    /// not only a carrier row.
    #[test]
    fn a_step6_card_gives_the_secondary_findings_without_step_23() {
        let summary = parse(
            r#""clinical": {"state": "missing"},
               "acmg_sf": {"state": "ok", "data": {"version": "ACMG SF v3.3", "genes_on_list": 84,
                 "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
                   {"gene": "BRCA1", "variant": "chr17:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false}]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let f = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the SF finding");
        assert!(f.level == Level::Act);
        assert!(f.text.contains("reporting rule counts"), "{}", f.text);
        assert_eq!(
            f.key,
            Some(Key::Allele(VariantKey::parse("17:100 C>T").unwrap()))
        );
    }
    /// A mixed AnnotSV run's SF card: the live card shows the note that its
    /// class 4/5 SV count leaves out the SVs AnnotSV gave no class, as both
    /// reports do; a fully classified zero shows none.
    #[test]
    fn the_live_sf_card_says_which_svs_its_sv_count_leaves_out() {
        let note = "AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, \
                    1 unannotated): not in the class 4/5 SV count";
        let lines = |n: &str| {
            let summary = parse(&format!(
                r#""clinical": {{"state": "missing"}},
                   "acmg_sf": {{"state": "ok", "data": {{"version": "ACMG SF v3.3", "genes_on_list": 84,
                     "high_impact_checked": false, "high_impact": [], "clinvar_hits": [],
                     "structural": [], "structural_checked": true, "structural_note": {n}}}}}"#
            ));
            card("clinical-filter", &summary).unwrap().lines
        };
        assert!(lines(&format!("\"{note}\"")).contains(&note.to_owned()));
        assert!(!lines("null").iter().any(|l| l.contains("gave no class")));
    }
    /// No SF card, or a card with no rows (unavailable), adds no finding:
    /// in particular not "A row of this section could not be read".
    #[test]
    fn no_sf_card_or_an_unavailable_one_adds_no_finding() {
        for clinical in [
            r#""clinical": {"state": "ok", "data": {"variants": 4}}"#,
            r#""clinical": {"state": "ok", "data": {"acmg_sf": {"unavailable": "no VEP output"}}}"#,
        ] {
            let mut found = Vec::new();
            clinical_findings(&parse(clinical), &mut found);
            assert!(found.is_empty(), "{clinical}");
        }
    }

    /// An FBXO11 variant that ClinVar also lists under MSH6: the live page
    /// shows MSH6's rows with the reason and does not call it a condition
    /// mismatch.
    #[test]
    fn a_variant_of_an_overlapping_gene_is_shown_with_the_reason() {
        use og_summary::collect::acmg::{Inputs, acmg_sf};
        use og_summary::collect::carrier::Carrier;
        use og_summary::collect::clinvar::{Floor, HitRecords};
        use og_summary::collect::two_hits::DeletionInputs;
        use pycompat::json::{Dump, dumps};
        const NOTE: &str = "ClinVar calls this variant pathogenic, but it lies in a coding exon or splice site of FBXO11 and in none of MSH6, so it is not counted for MSH6";
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            vec![
                [
                    "chr2",
                    "47808144",
                    ".",
                    "C",
                    "A",
                    ".",
                    "PASS",
                    "GENEINFO=MSH6:2956|FBXO11:80204;CLNSIG=Pathogenic;\
                     CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=not_provided",
                    "GT:GQ:DP:AD",
                    "0/1:60:35:17,18",
                ]
                .map(str::to_owned)
                .to_vec(),
            ],
        ));
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        };
        let sf = acmg_sf(&Inputs {
            assets,
            hits: Some(&hits),
            clinical: None,
            deletions: &deletions,
        })
        .unwrap();
        let car = Carrier::read(assets, &hits, &deletions).unwrap().to_json();
        let json = |v: &Value| dumps(v, &Dump::default()).unwrap();
        let summary = parse(&format!(
            r#""clinical":{{"state":"ok","data":{{"acmg_sf":{}}}}},
               "carrier":{{"state":"ok","data":{}}}"#,
            json(&sf),
            json(&car)
        ));

        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert!(
            !found
                .iter()
                .any(|f| f.title.starts_with("Secondary finding")),
            "{:?}",
            found.iter().map(|f| &f.title).collect::<Vec<_>>()
        );
        let held = found
            .iter()
            .find(|f| f.gene == s("MSH6"))
            .expect("the MSH6 review row reaches the live page");
        assert!(held.level == Level::Review);
        assert!(held.text.contains(NOTE), "{:?}", held.text);

        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        let row = |gene: &str| found.iter().find(|f| f.gene == s(gene)).expect("a row");
        let msh6 = row("MSH6");
        assert!(msh6.level == Level::Review);
        assert!(msh6.text.contains(NOTE), "{:?}", msh6.text);
        assert!(
            !msh6.text.contains("could not be matched"),
            "{:?}",
            msh6.text
        );
        assert!(evidence_of(msh6).contains(&format!("Gene: {NOTE}")));
        assert!(!row("FBXO11").text.contains("splice site"));

        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let results: Vec<String> = rows(val(&table, "rows"))
            .iter()
            .filter(|r| str_val(&list(r)[0]) == "MSH6")
            .map(|r| str_val(&list(r)[7]).to_owned())
            .collect();
        assert_eq!(results, [format!("{}. {NOTE}", carrier::GENE_ELSEWHERE)]);
    }

    /// The summary of step 06 `hits`, as the collectors write it.
    fn of_hits(hits: &[(&str, &str, &str, &str, &str)]) -> Summary {
        parse(&sections_of(hits))
    }

    fn sections_of(hits: &[(&str, &str, &str, &str, &str)]) -> String {
        use og_summary::collect::acmg::{Inputs, acmg_sf};
        use og_summary::collect::carrier::Carrier;
        use og_summary::collect::clinvar::{ClinVar, Floor, HitsVcf};
        use og_summary::collect::two_hits::DeletionInputs;
        use pycompat::json::{Dump, dumps};
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let records = hits
            .iter()
            .map(|(chrom, pos, r, a, genes)| {
                let info = format!(
                    "GENEINFO={genes};CLNSIG=Pathogenic;\
                     CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=not_provided"
                );
                [
                    chrom,
                    pos,
                    ".",
                    r,
                    a,
                    ".",
                    "PASS",
                    &info,
                    "GT:GQ:DP:AD",
                    "0/1:60:35:17,18",
                ]
                .map(str::to_owned)
                .to_vec()
            })
            .collect();
        let vcf = HitsVcf {
            path: "hits.vcf".into(),
            rel: "clinvar/S_clinvar_hits.vcf".into(),
            read: Ok((Floor::default(), records)),
        };
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        };
        let sf = acmg_sf(&Inputs {
            assets,
            hits: Some(&vcf.read),
            clinical: None,
            deletions: &deletions,
        })
        .unwrap();
        let car = Carrier::read(assets, &vcf.read, &deletions)
            .unwrap()
            .to_json();
        let none = |_: &str| -> Option<(String, String)> { None };
        let cv = ClinVar::read(&vcf, "", &none, "S").unwrap().to_json();
        let json = |v: &Value| dumps(v, &Dump::default()).unwrap();
        format!(
            r#""clinical":{{"state":"ok","data":{{"acmg_sf":{}}}}},
               "carrier":{{"state":"ok","data":{}}},"clinvar":{{"state":"ok","data":{}}}"#,
            json(&sf),
            json(&car),
            json(&cv)
        )
    }

    /// One variant is one finding of the page: that of the gene it is in, and
    /// the evidence says why it does not count for the other gene ClinVar
    /// names.
    #[test]
    fn the_gene_a_variant_is_in_gives_its_finding() {
        for (hit, level, title, note) in [
            // ClinVar 579792: HADHA is a carrier finding, HADHB is held.
            (
                (
                    "chr2",
                    "26244572",
                    "T",
                    "TGCCAATCGCCCGGCAGGCC",
                    "HADHA:3030|HADHB:3032",
                ),
                Level::Carrier,
                "heterozygous carrier finding in HADHA.",
                "of HADHA and in none of HADHB, so it is not counted for HADHB",
            ),
            // 3690402: MUTYH, on both lists, is held.
            (
                ("chr1", "45340280", "G", "GT", "MUTYH:4595|TOE1:114034"),
                Level::Carrier,
                "heterozygous carrier finding in TOE1.",
                "of TOE1 and in none of MUTYH, so it is not counted for MUTYH",
            ),
            // 872795: FBXO11's condition is dominant, so ClinVar's row leads.
            (
                ("chr2", "47808144", "C", "A", "MSH6:2956|FBXO11:80204"),
                Level::Review,
                "Pathogenic change in FBXO11",
                "of FBXO11 and in none of MSH6, so it is not counted for MSH6",
            ),
            // 1458646: no list has PET100.
            (
                ("chr19", "7629834", "A", "T", "STXBP2:6813|PET100:100131801"),
                Level::Review,
                "Pathogenic change in PET100",
                "This report does not assess PET100: ask a genetic counsellor what the variant means there",
            ),
        ] {
            let found = crate::results::finding_rows(&of_hits(&[hit]));
            let titles: Vec<&str> = found.iter().map(|f| f.title.as_str()).collect();
            assert_eq!(found.len(), 1, "{titles:?}");
            let f = &found[0];
            assert!(f.level == level, "{titles:?}");
            let said = format!("{}. {}", f.title, f.text);
            assert!(said.contains(title), "{said}");
            let evidence = evidence_of(f);
            assert_eq!(
                evidence.iter().filter(|e| e.contains(note)).count(),
                1,
                "{title}: {evidence:?}"
            );
            // The held gene's own disease and reading are not this finding's.
            assert!(
                !evidence.iter().any(|e| e.contains(carrier::GENE_ELSEWHERE)),
                "{evidence:?}"
            );
        }
    }

    /// The live page says nothing of CDKL5's X-linked condition for a variant
    /// of RS1 that ClinVar also lists under CDKL5: not in the list's table, not
    /// in the finding, for any sex and genotype. RS1's own row keeps its text.
    #[test]
    fn a_held_row_says_nothing_of_its_own_genes_x_linked_condition() {
        for (held, own, hit) in [
            (
                "CDKL5",
                "RS1",
                ("chrX", "18647309", "C", "G", "CDKL5:6792|RS1:6247"),
            ),
            (
                "OFD1",
                "TRAPPC2",
                ("chrX", "13714506", "C", "G", "OFD1:8481|TRAPPC2:6399"),
            ),
            (
                "IKBKG",
                "G6PD",
                ("chrX", "154546061", "T", "C", "IKBKG:8517|G6PD:2539"),
            ),
        ] {
            let sections = sections_of(&[hit]);
            for (sex, genotype, own_text) in [
                ("female", "het", Some(carrier::X_LINKED_CARRIER)),
                ("male", "het", Some(carrier::X_LINKED_HET_MALE)),
                ("male", "hemi", None),
                ("male", "unknown", Some(carrier::X_LINKED_UNREAD)),
            ] {
                let sections = sections.replace(
                    r#""genotype": "het""#,
                    &format!(r#""genotype": "{genotype}""#),
                );
                let summary = Summary::parse(&format!(
                    r#"{{"run": {{"declared_sex": "{sex}"}}, "sections": {{{sections}}}}}"#
                ))
                .unwrap();
                let mut found = Vec::new();
                family_findings(&summary, &mut found);
                let finding = |gene: &str| {
                    let f = found.iter().find(|f| f.gene == s(gene)).expect("a row");
                    format!("{}. {} {}", f.title, f.text, evidence_of(f).join("; "))
                };
                let table = card("carrier-list", &summary).unwrap().table.unwrap();
                let cell = |gene: &str| {
                    rows(val(&table, "rows"))
                        .iter()
                        .find(|r| str_val(&list(r)[0]) == gene)
                        .map(|r| str_val(&list(r)[7]).to_owned())
                        .expect("a table row")
                };
                for said in [finding(held), cell(held)] {
                    assert!(
                        said.contains(carrier::GENE_ELSEWHERE),
                        "{sex} {genotype}: {said}"
                    );
                    for word in [
                        "X-linked",
                        "changed copy",
                        "carrier status",
                        "dominant",
                        "passes",
                    ] {
                        assert!(!said.contains(word), "{sex} {genotype}, {word}: {said}");
                    }
                }
                if let Some(own_text) = own_text {
                    // For an unknown genotype the finding says that the result is
                    // unclear, and the table gives the X-linked text.
                    assert!(
                        genotype == "unknown" || finding(own).contains(own_text),
                        "{sex} {genotype}: {}",
                        finding(own)
                    );
                    assert!(
                        cell(own).contains(own_text),
                        "{sex} {genotype}: {}",
                        cell(own)
                    );
                }
                // The one finding of the page is that of the gene it is in.
                for f in crate::results::finding_rows(&summary) {
                    let said = format!("{}. {} {}", f.title, f.text, evidence_of(&f).join("; "));
                    assert!(
                        !said.contains("X-linked dominant"),
                        "{sex} {genotype}: {said}"
                    );
                    assert!(!said.contains(carrier::GENE_ELSEWHERE), "{said}");
                }
            }
        }
    }

    /// A row that is held in both of ClinVar's genes' lists still shows when
    /// the page has no other row of the variant.
    #[test]
    fn a_held_row_alone_is_shown() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{"carriers":[],"uncertain":[
                {"gene":"MSH6","variant":"chr2:47808144 C>A","genotype":"het","inheritance":"AR",
                 "carrier_gene_elsewhere":true,"gene_note":"it lies in FBXO11"}]}}"#,
        );
        let found = crate::results::finding_rows(&summary);
        assert_eq!(found.len(), 1);
        assert!(found[0].level == Level::Review);
        assert!(found[0].text.contains("it lies in FBXO11"));
    }
}
