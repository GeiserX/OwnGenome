//! Labels shared within one Nextflow run. Each row is bound on its own
//! (`IDENTITY_BIND`), against the records of earlier runs only, so two rows
//! of one run that carry the same vendor placeholder have no anchor to
//! compare with yet. The cohort step reads the run's records once all rows
//! are bound and settles each such pair by the same rules as [`crate::bind`]:
//! two people share the label, one person under two rows is refused, two
//! chips share it with no comparison, and a pair the genotypes cannot
//! settle is refused unless the operator overrides it. A pair no comparison
//! could run for (no sites file, or an anchor bound without one) keeps the
//! label as not checked, with a WARNING: a refusal needs a check that ran.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use crate::genotype::{self, Kind, Method, Verdict as Gt};
use crate::record::{self, Binding};
use crate::{IdentityError, Unsure};

/// Two rows of the run that share a label.
#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub a: String,
    pub b: String,
    pub label: String,
    pub sketch_a: Option<PathBuf>,
    pub sketch_b: Option<PathBuf>,
    pub kinds: (Kind, Kind),
    pub method: Method,
    /// Both anchors, when sketched, were sketched on one sites panel.
    pub same_panel: bool,
}

impl Pair {
    /// The key of its pairs table: `A:B`.
    pub fn key(&self) -> String {
        format!("{}:{}", self.a, self.b)
    }
}

fn anchor(genome_dir: &Path, b: &Binding) -> (Option<PathBuf>, Kind, Option<String>) {
    match b.anchor_input() {
        Some(a) => (
            a.sketch
                .as_ref()
                .map(|s| record::dir(genome_dir, &b.declared).join(s)),
            Kind::parse(&a.kind).unwrap_or(Kind::Dense),
            a.panel.clone(),
        ),
        None => (None, Kind::Dense, None),
    }
}

/// Every pair of the roster's samples that share a label, each pair once.
pub fn plan(genome_dir: &Path, roster: &[String]) -> Result<Vec<Pair>, IdentityError> {
    let mut records = Vec::new();
    for s in roster {
        records.push(Binding::load(genome_dir, s)?);
    }
    let mut out = Vec::new();
    for (i, a) in records.iter().enumerate() {
        for b in &records[i + 1..] {
            let shared = a
                .alias_labels()
                .intersection(&b.alias_labels())
                .next()
                .cloned();
            let Some(label) = shared else { continue };
            let (sketch_a, kind_a, panel_a) = anchor(genome_dir, a);
            let (sketch_b, kind_b, panel_b) = anchor(genome_dir, b);
            let same_panel = sketch_a.is_none() || sketch_b.is_none() || panel_a == panel_b;
            out.push(Pair {
                a: a.declared.clone(),
                b: b.declared.clone(),
                label,
                sketch_a,
                sketch_b,
                kinds: (kind_a, kind_b),
                method: if same_panel {
                    Method::of(kind_a, kind_b)
                } else {
                    Method::Cannot
                },
                same_panel,
            });
        }
    }
    Ok(out)
}

/// The verdict of each pair: a notice for the log, or the refusal.
/// `no_sites`: the run has no somalier sites file, so nothing was related.
pub fn decide(
    pairs: &[Pair],
    tables: &BTreeMap<String, String>,
    allow_unverified: bool,
    no_sites: bool,
) -> Vec<Result<String, IdentityError>> {
    pairs
        .iter()
        .map(|p| {
            let input = format!("its input labelled '{}'", p.label);
            if p.kinds == (Kind::Chip, Kind::Chip) {
                return Ok(format!(
                    "NOTICE: samples '{}' and '{}' share the label '{}'; both are chips, which no genotype check can compare, so it is kept as a shared label",
                    p.a, p.b, p.label
                ));
            }
            let unsketched = p.sketch_a.is_none() || p.sketch_b.is_none();
            if no_sites || unsketched {
                return Ok(format!(
                    "WARNING: samples '{}' and '{}' share the label '{}'; their genotypes were not compared ({}), so it is kept as a shared label and neither is checked against the other. To turn the check on, install the sites file (./scripts/setup.sh --sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts).",
                    p.a,
                    p.b,
                    p.label,
                    if no_sites {
                        "the run has no somalier sites file"
                    } else {
                        "one was bound without somalier's sites file"
                    }
                ));
            }
            let verdict = if !p.same_panel {
                Err(Unsure::Panel)
            } else if p.method == Method::Cannot {
                Err(Unsure::Sparse)
            } else {
                match tables.get(&p.key()) {
                    Some(t) => match genotype::from_pairs(t) {
                        Ok(v @ Gt::Inconclusive { .. }) => Err(v.unsure().expect("inconclusive")),
                        Ok(v) => Ok(v),
                        Err(e) => return Err(e),
                    },
                    None => {
                        return Err(IdentityError::Io(format!(
                            "samples '{}' and '{}': no somalier comparison of their inputs was given (og identity cohort decide needs --pairs {}=PAIRS.tsv, or --no-sites when the run has no sites file)",
                            p.a,
                            p.b,
                            p.key()
                        )));
                    }
                }
            };
            match verdict {
                Ok(Gt::Same { relatedness, sites }) => Err(IdentityError::SameAsOther {
                    sample: p.b.clone(),
                    input,
                    other: p.a.clone(),
                    relatedness,
                    sites,
                }),
                Ok(Gt::Different { relatedness, sites }) => Ok(format!(
                    "NOTICE: samples '{}' and '{}' share the label '{}'; the genotypes show two people (relatedness {relatedness:.2} over {} sites), so it is kept as a shared label",
                    p.a,
                    p.b,
                    p.label,
                    crate::thousands(sites)
                )),
                Ok(Gt::Inconclusive { .. }) => unreachable!("mapped to Unsure above"),
                Err(why) if allow_unverified => Ok(format!(
                    "WARNING: samples '{}' and '{}' share the label '{}' and were kept under the identity override ({})",
                    p.a,
                    p.b,
                    p.label,
                    why.short()
                )),
                Err(why) => Err(IdentityError::Unverified {
                    sample: p.b.clone(),
                    input,
                    other: Some(p.a.clone()),
                    why,
                }),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Input;

    fn tmp(tag: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-identity-cohort-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn row(g: &Path, sample: &str, label: &str, kind: Kind) {
        let mut b = Binding::new(sample);
        b.add_alias(label, "vcf", false, "r");
        b.inputs.push(Input {
            role: "vcf".into(),
            kind: kind.as_str().into(),
            path: "x".into(),
            size: 1,
            header_sha256: "0".repeat(64),
            content_sha256: "0".repeat(64),
            label: Some(label.into()),
            verdict: "anchor".into(),
            sketch: Some("s.somalier".into()),
            panel: Some("p".into()),
            run: "r".into(),
        });
        b.anchor = Some(0);
        b.save(g).unwrap();
        std::fs::write(record::dir(g, sample).join("s.somalier"), "s").unwrap();
    }

    const HEAD: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

    fn table(rel: &str, n: &str) -> String {
        format!("{HEAD}a\tb\t{rel}\t0\t1\t1\t2000\t2000\t1\t1\t1\t1\t1\t{n}\t0\t0\t-1\n")
    }

    #[test]
    fn rows_sharing_a_placeholder_are_settled_by_their_anchors() {
        let g = tmp("settle");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::WgsVcf);
        row(&g, "C", "KIT3", Kind::Dense);
        let roster: Vec<String> = ["A", "B", "C"].map(String::from).to_vec();
        let pairs = plan(&g, &roster).unwrap();
        assert_eq!(pairs.len(), 1);
        assert_eq!(
            (pairs[0].key(), pairs[0].method),
            ("A:B".to_owned(), Method::Unknown)
        );
        let two = BTreeMap::from([("A:B".to_owned(), table("0.05", "6000"))]);
        assert!(
            decide(&pairs, &two, false, false)[0]
                .as_ref()
                .unwrap()
                .contains("the genotypes show two people")
        );
        let one = BTreeMap::from([("A:B".to_owned(), table("0.99", "6000"))]);
        let e = decide(&pairs, &one, false, false).remove(0).unwrap_err();
        assert!(
            e.to_string().contains(
                "sample 'B': its input labelled 'sample1' is the same person as sample 'A'"
            ),
            "{e}"
        );
        let thin = BTreeMap::from([("A:B".to_owned(), table("0.99", "300"))]);
        assert!(matches!(
            decide(&pairs, &thin, false, false)[0],
            Err(IdentityError::Unverified {
                why: Unsure::Sites(300),
                ..
            })
        ));
        assert!(
            decide(&pairs, &thin, true, false)[0]
                .as_ref()
                .unwrap()
                .contains("identity override")
        );
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn anchors_sketched_on_two_panels_cannot_be_compared() {
        let g = tmp("panels");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let mut b = Binding::load(&g, "B").unwrap();
        b.inputs[0].panel = Some("another panel".into());
        b.save(&g).unwrap();
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster).unwrap();
        assert!(!pairs[0].same_panel);
        // Nothing to relate: the shell skips method none.
        assert_eq!(pairs[0].method, Method::Cannot);
        assert!(matches!(
            decide(&pairs, &BTreeMap::new(), false, false)[0],
            Err(IdentityError::Unverified {
                why: Unsure::Panel,
                ..
            })
        ));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn two_chips_share_a_placeholder_and_a_chip_with_a_genome_cannot_be_settled() {
        let g = tmp("chips");
        row(&g, "A", "sample1", Kind::Chip);
        row(&g, "B", "sample1", Kind::Chip);
        row(&g, "C", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B", "C"].map(String::from).to_vec();
        let pairs = plan(&g, &roster).unwrap();
        let v = decide(&pairs, &BTreeMap::new(), false, false);
        assert_eq!(pairs.len(), 3);
        assert!(v[0].as_ref().unwrap().contains("both are chips"));
        assert!(matches!(
            v[1],
            Err(IdentityError::Unverified {
                why: Unsure::Sparse,
                ..
            })
        ));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn without_a_sites_file_a_shared_placeholder_is_kept_as_not_checked() {
        let g = tmp("nosites");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::WgsVcf);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster).unwrap();
        // No sites file: nothing was related, and nothing is refused.
        let v = decide(&pairs, &BTreeMap::new(), false, true);
        let w = v[0].as_ref().unwrap();
        assert!(
            w.starts_with("WARNING: samples 'A' and 'B' share the label 'sample1'"),
            "{w}"
        );
        assert!(w.contains("the run has no somalier sites file"), "{w}");
        assert!(
            w.contains("setup.sh --sample-qc-data") && w.contains("--somalier_sites"),
            "{w}"
        );
        // An anchor bound without the sites file has no sketch: not checked
        // either, even when this run has the file.
        let mut b = Binding::load(&g, "B").unwrap();
        b.inputs[0].sketch = None;
        b.save(&g).unwrap();
        let pairs = plan(&g, &roster).unwrap();
        let w = decide(&pairs, &BTreeMap::new(), false, false)
            .remove(0)
            .unwrap();
        assert!(
            w.contains("one was bound without somalier's sites file"),
            "{w}"
        );
        // With the sites file and both sketches, a missing table is the
        // caller's error, never a silent pass.
        row(&g, "B", "sample1", Kind::WgsVcf);
        let pairs = plan(&g, &roster).unwrap();
        let e = decide(&pairs, &BTreeMap::new(), false, false)
            .remove(0)
            .unwrap_err();
        assert!(e.to_string().contains("no somalier comparison"), "{e}");
        let _ = std::fs::remove_dir_all(&g);
    }
}
