use std::path::Path;

use pycompat::json::Value;

use super::{
    Ctx, get, has_older, list, number, obj, origin, put, s, same_diplotype, section, text,
};
use crate::rules::{clean_text, fact_id, gene_ok, sha256_hex};

/// What every HLA drug fact says about its own reach (docs/08-hla-typing.md).
const HLA_LIMITATION: &str = "HLA typing from short-read WGS is approximate; a negative does not rule the allele out; a clinical HLA test is needed before this drug.";

pub(super) struct HlaSupport {
    pub(super) alleles: Vec<Value>,
    pub(super) corroborated: bool,
    pub(super) lone_positive: bool,
    /// The lone positive stands beside a partner of T1K quality 0 or below.
    pub(super) weak_partner: bool,
}

/// Whether the OptiType result beside T1K's is from an earlier run.
pub(super) fn old_optitype(summary: &Value) -> bool {
    ["_hla_concordance.tsv", "_optitype_result.tsv"]
        .iter()
        .any(|end| has_older(summary, "hla", end))
}

/// An observed marker can establish presence with one allele. Absence and
/// combined drug guidance both require a supported pair.
pub(super) fn hla_support(
    hla: &Value,
    gene: &str,
    step36: Option<&og_pgx::tables::ConsensusRow>,
    has_consensus: bool,
    same_consensus: bool,
    old_optitype: bool,
    positive: Option<&str>,
) -> Result<HlaSupport, String> {
    let loci = list(hla, &["loci"]);
    let optitype = get(hla, &["optitype"]);
    let allele = positive.unwrap_or_default();
    let locus = loci.iter().find(|l| text(l, &["gene"]) == Some(gene));
    let alleles: Vec<Value> = locus
        .map(|l| list(l, &["alleles"]).to_vec())
        .unwrap_or_default();
    let comparison = optitype.and_then(|o| {
        list(o, &["genes"])
            .iter()
            .find(|row| text(row, &["gene"]) == Some(gene))
    });
    // An OptiType result of an earlier run supports nothing; its
    // disagreement still counts.
    let said = comparison.and_then(|row| text(row, &["agree"]));
    let optitype = optitype.filter(|_| !old_optitype || said == Some("no"));
    let agrees = !old_optitype && said == Some("yes");
    // Legacy agreement rows could duplicate one OptiType call.
    // The current producer explicitly records two OptiType copies.
    let agreement =
        step36.filter(|row| row.passed && row.reason.starts_with("T1K and OptiType (step 08)"));
    let risk = &allele[allele.find('*').unwrap_or(allele.len())..];
    let suffix_agrees = !old_optitype
        && positive.is_some()
        && same_consensus
        && comparison.and_then(|row| text(row, &["agree"])) == Some("no")
        && comparison
            .and_then(|row| text(row, &["optitype"]))
            .is_some_and(|other| {
                agreement.is_some_and(|row| same_diplotype(other, &row.result))
                    && og_steps::pgx_rules::hla_marker_suffix_agreement(
                        gene,
                        &alleles
                            .iter()
                            .filter_map(|v| text(v, &[]))
                            .collect::<Vec<_>>(),
                        other,
                        risk,
                    )
            });
    let corroborated = (agrees || suffix_agrees)
        && agreement.is_some_and(|row| {
            alleles.len() != 1
                || row
                    .reason
                    .split("; ")
                    .any(|note| note == "OptiType called two copies of T1K's one reported allele")
        });
    if alleles.len() == 1 && corroborated {
        let optitype_pair = comparison.and_then(|row| text(row, &["optitype"]));
        let matches_both = text(&alleles[0], &[]).is_some_and(|called| {
            optitype_pair.is_some_and(|pair| {
                og_steps::pgx_rules::hla_consensus_matches_t1k(gene, &[called, called], pair)
            })
        });
        if !same_consensus
            || !matches_both
            || optitype_pair != step36.map(|row| row.result.as_str())
        {
            return Err(
                "step 36 cannot corroborate the saved HLA typing; regenerate the summary"
                    .to_owned(),
            );
        }
    }
    let complete = alleles.len() == 2 || (alleles.len() == 1 && corroborated);
    let unresolved = step36.is_none_or(|row| {
        !row.passed
            && row.result == "indeterminate"
            && row.reason == "T1K reports one allele: homozygous or a missing second copy"
    });
    // A T1K allele (each of its tied candidates) carries the marker,
    // with no expression suffix.
    let carries = |called: &Value| {
        text(called, &[]).is_some_and(|called| {
            og_steps::pgx_rules::hla_slot_match(called, allele)
                == og_steps::pgx_rules::HlaMatch::Yes
        })
    };
    // A matching legacy T1K-only call preserves the observed marker,
    // with no evidence about the second copy.
    let legacy_positive = optitype.is_none()
        && matches!(alleles.as_slice(), [called] if carries(called))
        && step36.is_some_and(|row| {
            row.passed
                && row.reason == "T1K (step 08): one allele, read as homozygous"
                && row.result.split_once('/') == Some((risk, risk))
        });
    // Presence needs one observed copy. An unresolved second copy
    // still prevents a complete diplotype and any inference of absence.
    let lone_positive = positive.is_some()
        && alleles.len() == 1
        && number(locus.and_then(|l| list(l, &["quality"]).first())).is_some_and(|q| q > 0.0)
        && (optitype.is_none() || agrees)
        && (unresolved || legacy_positive);
    // T1K typed the marker with quality above 0 beside a partner of
    // quality 0 or below, which T1K says to ignore: the observed copy
    // stands and the partner stays unresolved, as for a lone positive.
    // Step 36 withholds the gene from PharmCAT for the weak partner, so
    // no drug guidance comes from it. OptiType, when it ran, must call
    // the marker too.
    let good: Vec<bool> = locus
        .map(|l| {
            list(l, &["quality"])
                .iter()
                .map(|q| number(Some(q)).is_some_and(|q| q > 0.0))
                .collect()
        })
        .unwrap_or_default();
    let kept: Vec<Value> = alleles
        .iter()
        .zip(&good)
        .filter(|(_, good)| **good)
        .map(|(a, _)| a.clone())
        .collect();
    let weak_partner = positive.is_some()
        && alleles.len() == 2
        && good.len() == 2
        && kept.len() == 1
        && carries(&kept[0])
        && step36.is_none_or(|row| {
            !row.passed
                && row.result == "indeterminate"
                && row.reason == og_steps::pgx_rules::UNUSABLE_T1K_ALLELE
        })
        && (get(hla, &["optitype"]).is_none()
            || comparison
                .and_then(|row| text(row, &["optitype"]))
                .is_some_and(|pair| {
                    pair.split('/').any(|called| {
                        called
                            .rsplit_once('*')
                            .is_some_and(|(_, fields)| format!("*{fields}") == risk)
                    })
                }));
    let alleles = if weak_partner { kept } else { alleles };
    let lone_positive = lone_positive || weak_partner;
    let gap = if let Some(row) = step36.filter(|row| !row.passed && !lone_positive) {
        Some(format!("step 36 withheld the gene ({})", row.reason))
    } else if has_consensus && step36.is_none() && !lone_positive {
        Some("step 36 has no decision for this gene".to_owned())
    } else if alleles.len() == 2
        && step36.is_some_and(|row| {
            row.passed
                && !og_steps::pgx_rules::hla_consensus_matches_t1k(
                    gene,
                    &alleles
                        .iter()
                        .filter_map(|v| text(v, &[]))
                        .collect::<Vec<_>>(),
                    &row.result,
                )
        })
    {
        Some("step 36 disagrees with the saved T1K alleles. Regenerate the summary".to_owned())
    } else if optitype.is_some() && !agrees && !suffix_agrees && !weak_partner {
        Some(match comparison.and_then(|row| text(row, &["agree"])) {
            Some("no") => "T1K and OptiType disagree".to_owned(),
            _ => "OptiType did not corroborate the T1K call".to_owned(),
        })
    } else if !weak_partner
        && locus.and_then(|l| get(l, &["withheld_from_pharmcat"])) == Some(&Value::Bool(true))
    {
        Some("T1K's result was withheld from PharmCAT".to_owned())
    } else if !weak_partner
        && locus.and_then(|l| get(l, &["low_confidence"])) == Some(&Value::Bool(true))
    {
        Some("T1K's result is low confidence".to_owned())
    } else if alleles.len() == 1 && agrees && agreement.is_some() && !corroborated {
        Some(
            "step 36 lacks proof of two OptiType calls. Rerun step 36 and regenerate the summary"
                .to_owned(),
        )
    } else if !complete && !lone_positive {
        Some("T1K did not resolve two alleles".to_owned())
    } else {
        None
    };
    if let Some(mut why) = gap {
        if positive.is_some() {
            why.push_str("; T1K observed this marker, with the result unresolved");
        }
        return Err(why);
    }
    Ok(HlaSupport {
        alleles,
        corroborated,
        lone_positive,
        weak_partner,
    })
}

/// The drug-relevant HLA alleles, subject to the run's outside-call
/// decision and the second caller when it ran.
pub(super) fn hla_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(hla) = section(summary, "hla") else {
        return;
    };
    let loci = list(hla, &["loci"]);
    let conflicting =
        |gene: &str| og_summary::collect::group_c::saved_t1k_rows_conflict(loci, gene);
    let path = dir.join(format!("pgx_consensus/{sample}_pgx_consensus.tsv"));
    let consensus = match std::fs::read_to_string(&path) {
        Ok(contents) => og_pgx::tables::parse_consensus(&contents)
            .map(|rows| Some((rows, sha256_hex(contents.as_bytes()))))
            .map_err(|e| e.to_string()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e.to_string()),
    };
    let consensus = match consensus {
        Ok(snapshot) => snapshot,
        Err(e) => {
            let why = format!("cannot read step 36: {e}");
            ctx.warn(why.clone());
            for gene in ["HLA-A", "HLA-B"] {
                if conflicting(gene)
                    || loci.iter().any(|locus| {
                        text(locus, &["gene"]) == Some(gene)
                            && !list(locus, &["alleles"]).is_empty()
                    })
                {
                    ctx.leave_out(gene, gene, &why);
                }
            }
            return;
        }
    };
    let saved_digest = text(hla, &["step36_sha256"]);
    let same_consensus = consensus
        .as_ref()
        .is_some_and(|(_, digest)| saved_digest == Some(digest.as_str()));
    let old_optitype = old_optitype(summary);
    for a in list(hla, &["derived", "alleles"]) {
        if text(a, &["kind"]) != Some("drug") {
            continue;
        }
        let (Some(allele), Some(state)) = (text(a, &["allele"]), text(a, &["state"])) else {
            continue;
        };
        let gene = format!("HLA-{}", allele.split('*').next().unwrap_or_default());
        if !gene_ok(&gene) {
            continue;
        }
        let marker = format!("HLA-{allele}");
        if conflicting(&gene) {
            ctx.leave_out(
                &gene,
                &marker,
                "T1K reported conflicting rows for this locus",
            );
            continue;
        }
        if saved_digest.is_some() && !same_consensus {
            ctx.leave_out(
                &gene,
                &marker,
                "step 36 differs from the saved HLA summary; regenerate the summary",
            );
            continue;
        }
        // Step 36 writes one whole row for a gene. Rows of the gene that
        // differ (also in the reason alone), and a row that is cut short,
        // are no result, in either order: the first one must not stand for
        // the gene.
        if consensus.as_ref().is_some_and(|(rows, _)| {
            matches!(
                og_pgx::sections::step36_row(rows, &gene),
                og_pgx::sections::Step36::Conflict
            )
        }) {
            ctx.leave_out(
                &gene,
                &marker,
                "step 36's consensus table holds rows for the gene that disagree. Run step 36 again, then regenerate the summary",
            );
            continue;
        }
        let step36 = consensus
            .as_ref()
            .and_then(|(rows, _)| og_pgx::sections::step36_rows_of(rows, &gene).next());
        let passed = step36.is_some_and(|row| row.passed);
        let risk = &allele[allele.find('*').unwrap_or(allele.len())..];
        let HlaSupport {
            alleles,
            corroborated,
            lone_positive,
            weak_partner,
        } = match hla_support(
            hla,
            &gene,
            step36,
            consensus.is_some(),
            same_consensus,
            old_optitype,
            (state == "present").then_some(allele),
        ) {
            Ok(support) => support,
            Err(why) => {
                ctx.leave_out(&gene, &marker, &why);
                continue;
            }
        };
        let state = if alleles.len() == 1 && corroborated {
            let diplotype = step36.and_then(|row| row.result.split_once('/'));
            match diplotype {
                Some((first, second)) if first == second && first.starts_with('*') => {
                    if first == risk { "present" } else { "absent" }
                }
                _ => "uncertain",
            }
        } else {
            state
        };
        // The saved state is a copy of what an earlier summary read. The
        // saved alleles are read again here, by the one rule step 36 and
        // the summary read an allele with, before a fact stands on them: a
        // summary of an earlier version called a marker absent beside
        // `HLA-B*?`, `HLA-B*57:xx`, `HLA-B*57`, `HLA-B*57:01N` or an
        // allele of another gene. Absent needs every saved allele to be an
        // allele name of the gene that is not of the marker's group, and
        // present needs one that is an expressed allele of it.
        let saved: Vec<og_steps::pgx_rules::HlaMatch> = alleles
            .iter()
            .map(|called| {
                text(called, &[]).map_or(og_steps::pgx_rules::HlaMatch::Mixed, |called| {
                    og_steps::pgx_rules::hla_slot_match(called, allele)
                })
            })
            .collect();
        let proven = match state {
            "absent" => saved
                .iter()
                .all(|m| *m == og_steps::pgx_rules::HlaMatch::No),
            "present" => saved.contains(&og_steps::pgx_rules::HlaMatch::Yes),
            _ => true,
        };
        if !proven {
            ctx.leave_out(
                &gene,
                &marker,
                "the saved T1K alleles do not show whether the marker is present: one is no allele name of this gene, is typed to fewer fields than the marker, or has an expression suffix. Regenerate the summary",
            );
            continue;
        }
        let present = match state {
            "present" => true,
            "absent" => false,
            _ => {
                ctx.leave_out(
                    &gene,
                    &marker,
                    "the HLA typing could not say whether the marker is present",
                );
                continue;
            }
        };
        if weak_partner {
            ctx.leave_out(
                &gene,
                &format!("{gene} second allele"),
                "T1K typed the second allele with quality 0 or below (T1K says to ignore it)",
            );
        } else if lone_positive {
            ctx.leave_out(
                &gene,
                &format!("{gene} second allele"),
                "T1K did not resolve the second allele",
            );
        }
        let association = text(a, &["association"]).unwrap_or_default();
        let citation = text(a, &["citation"]).unwrap_or_default();
        let found = if lone_positive {
            "detected in a T1K allele. The second allele is unresolved"
        } else if present {
            "detected"
        } else {
            // No clinical negative: short-read typing can miss the allele.
            "not found in the WGS typing"
        };
        let pmids: Vec<Value> = text(a, &["pmids"])
            .unwrap_or_default()
            .split(',')
            .filter_map(|p| p.trim().parse::<i128>().ok().map(Value::Int))
            .collect();
        let mut evidence = obj([("level", s("E1")), ("native", s("CPIC guideline allele"))]);
        if !pmids.is_empty() {
            put(&mut evidence, "pmids", Value::Array(pmids));
        }
        let mut tools = vec![s("T1K")];
        if corroborated {
            tools.push(s("OptiType"));
        }
        put(&mut evidence, "tools", Value::Array(tools));
        // A negative that OptiType did not corroborate rests on one caller
        // of unmeasured sensitivity here, so it cannot clear a drug.
        let level = if !present && !corroborated {
            "low"
        } else {
            "medium"
        };
        let fact = obj([
            ("id", s(&fact_id("hla", &gene, &marker))),
            ("category", s("hla")),
            ("gene", s(&gene)),
            (
                "value",
                obj([
                    ("alleles", Value::Array(alleles)),
                    ("marker", s(&marker)),
                    ("present", Value::Bool(present)),
                    ("call_state", s(if present { "alt" } else { "ref" })),
                ]),
            ),
            (
                "summary",
                s(&clean_text(&format!(
                    "{marker} {found}. Linked to {association} ({citation})."
                ))),
            ),
            ("evidence", evidence),
            (
                "confidence",
                obj([
                    ("level", s(level)),
                    (
                        "basis",
                        s(if weak_partner {
                            "T1K observed this marker on an allele of quality above 0. The other allele has T1K quality 0 or below and is unresolved."
                        } else if lone_positive {
                            "T1K observed this marker on one reported allele. The second allele is unresolved."
                        } else if corroborated {
                            "T1K typing corroborated by OptiType and accepted by step 36"
                        } else if passed {
                            "T1K typing from reads, accepted by step 36"
                        } else {
                            "T1K typing from reads; no step 36 decision available"
                        }),
                    ),
                ]),
            ),
            ("limitations", Value::Array(vec![s(HLA_LIMITATION)])),
            ("sensitivity", obj([("level", s("normal"))])),
            ("origin", origin(summary, "hla", "08")),
        ]);
        ctx.push(fact);
    }
}
