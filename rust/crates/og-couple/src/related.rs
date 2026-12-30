//! Whether two partners are related: what the screen's own pedigree declares,
//! and the relatedness somalier measured (step 38's `relationships.tsv`, from
//! `og family check`). A related couple can both carry a recessive variant
//! from a common ancestor, often one this screen does not count, so the
//! report says so at the top.
//!
//! A measured value is used only when the family's folder holds one whole
//! check that passed ([`og_pedigree::gate`]): else the samples may be swapped.

use og_pedigree::gate::{self, Answer};
use og_pedigree::{BINS, DISTANT, Die, Kinship, cell, degree, table_of};
use std::collections::{BTreeSet, HashMap};
use std::path::Path;

/// The lowest relatedness read as related: third degree (first cousins
/// measure about 0.125).
const RELATED_MIN: f64 = BINS[BINS.len() - 1].0;

/// The degree the pedigree gives `a` and `b`, or `None` when it gives them no
/// common ancestor. Second cousins (0.031) are below the third degree, and
/// still related.
pub fn declared_degree(kinship: &mut Kinship, a: &str, b: &str) -> Option<&'static str> {
    let expected = 2.0 * kinship.phi(a, b);
    (expected > 0.0).then(|| {
        if expected >= RELATED_MIN {
            degree(expected)
        } else {
            DISTANT
        }
    })
}

/// One pair's row: relatedness as written, verdict and its reason.
struct Pair {
    relatedness: String,
    verdict: String,
    reason: String,
}

/// Every pair of the table, by its two samples, or why none of them counts.
pub struct Relationships(Result<HashMap<BTreeSet<String>, Pair>, &'static str>);

/// The relatedness somalier measured for a couple.
pub struct Measured {
    /// The line under the report's shared-findings heading.
    pub line: String,
    /// The words that heading adds at third degree or closer.
    pub close: Option<String>,
}

/// What the report says of one couple.
pub struct Related {
    /// The note when the two are related.
    pub note: Option<String>,
    /// Their relatedness, when it was measured.
    pub measured: Option<Measured>,
    /// The gap line when it was not.
    pub gap: Option<String>,
}

impl Relationships {
    /// Step 38 has not run.
    pub fn none() -> Relationships {
        Relationships(Err("there is no relationships.tsv from step 38"))
    }

    /// The pairs of the check in the family's folder `dir`, when it passed.
    pub fn of_family(dir: &Path) -> Result<Relationships, Die> {
        let check = gate::check(dir);
        let why = match check.answer {
            Answer::Passed => return Relationships::read(&check.pairs),
            Answer::NeverChecked => return Ok(Relationships::none()),
            Answer::Refused => {
                "step 38's check refused this family, so a sample may be another person's"
            }
            Answer::PassedUnmarked => {
                "relationships.tsv is not of the last run of step 38: run it again"
            }
            Answer::NotFinished => {
                "step 38's check of this family is not finished, so a swapped sample cannot be ruled out: run step 38 again"
            }
        };
        Ok(Relationships(Err(why)))
    }

    fn read(table: &[u8]) -> Result<Relationships, Die> {
        let path = "relationships.tsv";
        let rows = table_of(table, path)?;
        let mut pairs = HashMap::new();
        for r in &rows {
            let get = |k: &str| cell(r, k, path).map(str::to_owned);
            let key: BTreeSet<String> = [get("sample_a")?, get("sample_b")?].into_iter().collect();
            pairs.insert(
                key,
                Pair {
                    relatedness: get("relatedness")?.trim().to_owned(),
                    verdict: get("verdict")?,
                    reason: get("reason")?,
                },
            );
        }
        Ok(Relationships(Ok(pairs)))
    }

    /// The relatedness somalier measured for `a` and `b`, as written and as a
    /// number, or why there is none.
    fn measured(&self, a: &str, b: &str) -> Result<(&str, f64), String> {
        let pairs = self.0.as_ref().map_err(|why| (*why).to_owned())?;
        let key: BTreeSet<String> = [a.to_owned(), b.to_owned()].into_iter().collect();
        let p = pairs
            .get(&key)
            .ok_or("relationships.tsv has no row for them")?;
        let value = pycompat::num::parse_float(&p.relatedness)
            .ok()
            .filter(|r| r.is_finite() && p.verdict != "not_checked");
        match value {
            Some(r) => Ok((&p.relatedness, r)),
            None if p.reason.is_empty() => Err("no relatedness in relationships.tsv".to_owned()),
            None => Err(p.reason.clone()),
        }
    }

    /// What the report says of `a` and `b`, whom the pedigree declares
    /// related in the degree `declared`.
    pub fn couple(&self, a: &str, b: &str, declared: Option<&str>) -> Related {
        let measured = self.measured(a, b);
        let close = measured.as_ref().ok().filter(|(_, r)| *r >= RELATED_MIN);
        let how = match (declared, close) {
            (Some(d), Some((text, r))) => Some(format!(
                "the pedigree declares them related ({d}) and somalier measures relatedness {text} ({})",
                degree(*r)
            )),
            (Some(d), None) => Some(format!("the pedigree declares them related ({d})")),
            (None, Some((text, r))) => Some(format!(
                "somalier measures relatedness {text} ({}), though the pedigree does not declare them related",
                degree(*r)
            )),
            (None, None) => None,
        };
        Related {
            note: how.map(|how| {
                format!(
                    "**The partners are related.** {a} and {b}: {how}. Related partners can both carry a variant \
                     inherited from a common ancestor, so the chance of a child with a recessive condition is \
                     higher than for unrelated partners (for first cousins, about 2 to 3 in 100 above the \
                     background risk). Such a variant is often rare, private to the family or of uncertain \
                     significance, and this screen counts only ClinVar's pathogenic and likely pathogenic \
                     changes in the listed genes, so a result without shared findings does not remove that \
                     risk. Genetic counselling is advised whatever the screen finds."
                )
            }),
            measured: measured.as_ref().ok().map(|(text, r)| {
                let close = *r >= RELATED_MIN;
                let how = if close {
                    degree(*r)
                } else {
                    "below third degree; somalier does not tell more distant relatives, such as second cousins, \
                     apart from unrelated partners"
                };
                Measured {
                    line: format!(
                        "Measured relatedness of {a} and {b} (somalier, step 38): {text} ({how})."
                    ),
                    close: close.then(|| format!("relatedness {text}, {how}")),
                }
            }),
            gap: measured.err().map(|why| {
                let unseen = if declared.is_some() {
                    ""
                } else {
                    " A couple related in a way the pedigree does not say is not flagged."
                };
                format!("Relatedness of {a} and {b}: not measured ({why}).{unseen}")
            }),
        }
    }
}
