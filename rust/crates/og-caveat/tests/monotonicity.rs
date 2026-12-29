//! Monotonicity property tests and static completeness checks for `og-caveat`.
//!
//! Weakening evidence along any dimension of the evidence partial order must
//! never drop an emitted caveat, and merging member caveats must always retain
//! every member's caveats.

use og_caveat::conformance::{check_registry_and_surfaces, parse_active, parse_surfaces};
use og_caveat::{
    Assay, Caveats, CdnaCheck, ClinvarHit, Context, CpsrRow, Evidence, SURFACES_TSV,
    clinvar_chart_mark_caveats, clinvar_hit_active_caveats, clinvar_hit_caveats, cpsr_row_caveats,
    evaluate, registry, run_caveats,
};
use std::path::Path;

fn repo_root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .parent()
        .unwrap()
}

fn all_contexts() -> Vec<Context> {
    let mut out = Vec::new();
    for assay in [Assay::Wgs, Assay::Exome] {
        for chip in [false, true] {
            for intervals in [false, true] {
                out.push(Context {
                    assay,
                    chip,
                    intervals,
                    sex: None,
                });
            }
        }
    }
    out
}

fn context_weakens_to(stronger: &Context, weaker: &Context) -> bool {
    let assay_ok = stronger.assay == Assay::Wgs || weaker.assay == Assay::Exome;
    assay_ok && (!stronger.chip || weaker.chip) && (!stronger.intervals || weaker.intervals)
}

#[test]
fn clinvar_hit_caveats_are_monotone_across_full_evidence_lattice() {
    let cdna_states = [
        CdnaCheck::Clear,
        CdnaCheck::NotChecked {
            reason: Some("no BAM".to_owned()),
        },
        CdnaCheck::NotChecked { reason: None },
        CdnaCheck::Flagged {
            note: Some("spliced junction reads".to_owned()),
        },
        CdnaCheck::Flagged { note: None },
    ];
    let mut hits = Vec::new();
    for construct in [None, Some("CFTR test site".to_owned())] {
        for cdna in &cdna_states {
            for (low, doubt) in [
                (false, None),
                (true, None),
                (true, Some("GQ 12 < 20".to_owned())),
            ] {
                for unphased in [false, true] {
                    for call_ev in [None, Some("no read support".to_owned())] {
                        hits.push(ClinvarHit {
                            construct_site: construct.clone(),
                            cdna_check: cdna.clone(),
                            low_confidence: low,
                            call_doubt: doubt.clone(),
                            unphased_combined: unphased,
                            call_evidence: call_ev.clone(),
                        });
                    }
                }
            }
        }
    }

    let ctx = Context::default();
    // A result never says that its reads are flagged and that its call is not
    // to be doubted. It still says that the site is a known construct site.
    for hit in &hits {
        let all = [
            clinvar_hit_caveats(hit, &ctx),
            clinvar_hit_active_caveats(hit, &ctx),
            clinvar_chart_mark_caveats(hit, &ctx),
        ];
        for caveats in &all {
            assert_eq!(
                caveats.contains_id("clinvar.construct_site"),
                hit.construct_site.is_some(),
                "{hit:?}"
            );
            let said = caveats.texts().join(" ");
            let flagged = matches!(hit.cdna_check, CdnaCheck::Flagged { .. });
            assert_eq!(
                said.contains("not doubt the call"),
                hit.construct_site.is_some() && !flagged,
                "{hit:?}: {said}"
            );
        }
    }
    let evaluated: Vec<_> = hits
        .iter()
        .map(|h| clinvar_hit_caveats(h, &ctx).ids())
        .collect();
    let mut checked_pairs = 0usize;
    for (i, stronger) in hits.iter().enumerate() {
        for (j, weaker) in hits.iter().enumerate() {
            if stronger.weakens_to(weaker) {
                checked_pairs += 1;
                assert!(
                    evaluated[i].is_subset(&evaluated[j]),
                    "monotonicity violated: {:?} emitted {:?} but weaker {:?} emitted {:?}",
                    stronger,
                    evaluated[i],
                    weaker,
                    evaluated[j]
                );
            }
        }
    }
    assert!(
        checked_pairs > 500,
        "expected broad lattice sweep, got {checked_pairs}"
    );
}

#[test]
fn cpsr_row_and_run_context_caveats_are_monotone() {
    let cdna_states = [
        CdnaCheck::Clear,
        CdnaCheck::NotChecked {
            reason: Some("no BAM".to_owned()),
        },
        CdnaCheck::NotChecked { reason: None },
        CdnaCheck::Flagged {
            note: Some("spliced reads".to_owned()),
        },
        CdnaCheck::Flagged { note: None },
    ];
    let mut rows = Vec::new();
    for cdna in &cdna_states {
        for (low, doubt) in [(false, None), (true, None), (true, Some("DP 4".to_owned()))] {
            rows.push(CpsrRow {
                cdna_check: cdna.clone(),
                low_confidence: low,
                call_doubt: doubt.clone(),
            });
        }
    }

    let contexts = all_contexts();
    for a in &contexts {
        for b in &contexts {
            if context_weakens_to(a, b) {
                let ca = run_caveats(a).ids();
                let cb = run_caveats(b).ids();
                assert!(
                    ca.is_subset(&cb),
                    "run caveat monotonicity violated: {a:?} ({ca:?}) -> {b:?} ({cb:?})"
                );
            }
        }
    }

    for r1 in &rows {
        for r2 in &rows {
            if r1.weakens_to(r2) {
                for c1 in &contexts {
                    for c2 in &contexts {
                        if context_weakens_to(c1, c2) {
                            let s1 = cpsr_row_caveats(r1, c1).ids();
                            let s2 = cpsr_row_caveats(r2, c2).ids();
                            assert!(
                                s1.is_subset(&s2),
                                "CPSR monotonicity violated: ({r1:?}, {c1:?}) -> ({r2:?}, {c2:?})"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn merge_is_monotone_and_preserves_every_member_caveat() {
    let ctx = Context::default();
    let left = evaluate(
        &Evidence::ClinvarHit(ClinvarHit {
            construct_site: Some("CFTR plasmid".to_owned()),
            cdna_check: CdnaCheck::Clear,
            ..Default::default()
        }),
        &ctx,
    );
    let right = evaluate(
        &Evidence::ClinvarHit(ClinvarHit {
            cdna_check: CdnaCheck::Flagged {
                note: Some("exon-exon junction reads".to_owned()),
            },
            low_confidence: true,
            ..Default::default()
        }),
        &ctx,
    );
    let merged = Caveats::merge(&[&left, &right]);
    assert!(left.ids().is_subset(&merged.ids()));
    assert!(right.ids().is_subset(&merged.ids()));
    assert_eq!(merged.ids().len(), left.ids().union(&right.ids()).count());
}

#[test]
fn bundled_registry_surfaces_and_active_kinds_are_complete() {
    let root = repo_root();
    let active_tsv = std::fs::read_to_string(root.join("tests/caveat-active.tsv"))
        .expect("tests/caveat-active.tsv exists");
    let surfaces = parse_surfaces(SURFACES_TSV).expect("assets/caveat_surfaces.tsv parses");
    let active = parse_active(&active_tsv).expect("tests/caveat-active.tsv parses");
    check_registry_and_surfaces(registry(), &surfaces, &active, Some(root))
        .expect("registry, surfaces, and active kinds must be complete");
}

#[test]
fn state_matches_across_core_crates_have_no_wildcard_fallback() {
    let crates = [
        "og-summary",
        "og-render",
        "og-live",
        "og-facts",
        "og-lookup",
        "og-mcp",
    ];
    if let Err(violations) =
        og_caveat::conformance::check_state_matches_exhaustive(repo_root(), &crates)
    {
        panic!(
            "found {} wildcard match arm(s) on State:\n{}",
            violations.len(),
            violations.join("\n")
        );
    }
}
