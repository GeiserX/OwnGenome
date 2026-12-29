//! Whether two partners are related: what the screen's own pedigree declares,
//! and the relatedness somalier measured (step 38's `relationships.tsv`, from
//! `og family check`). A related couple can both carry a recessive variant
//! from a common ancestor, often one this screen does not count, so the
//! report says so at the top.
//!
//! A measured value is used only when the table is of the run that wrote the
//! `members.tsv` given with it ([`og_pedigree::run_mark`]) and that run's
//! check did not refuse the family: after a refusal the samples may be swapped.

use og_pedigree::{BINS, DISTANT, Die, Kinship, cell, degree, read_table, run_mark};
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

/// Whether the same run refused the family for a sex: `sex_check.tsv`, which
/// step 38 writes beside `relationships.tsv`. The pipeline does not stage it:
/// there a refused family never reaches this screen. `None` when the file is
/// there and gives no answer: unreadable, empty, or of another run.
fn sexes_refused(relationships: &str, mark: &str) -> Option<bool> {
    let sexes = Path::new(relationships).with_file_name("sex_check.tsv");
    if !sexes.is_file() {
        return Some(false);
    }
    let rows = read_table(&sexes.to_string_lossy(), false)
        .ok()
        .filter(|rows| !rows.is_empty())?;
    let get = |k: &'static str| rows.iter().map(move |r| r.get(k).map(String::as_str));
    run_mark::refused_rows(mark, get(run_mark::COLUMN).zip(get("verdict")))
}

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

    pub fn read(path: &str, members: &str) -> Result<Relationships, Die> {
        let mark = run_mark::of_members(members).map_err(|e| Die::io(members, &e))?;
        let rows = read_table(path, false)?;
        let get = |k: &'static str| rows.iter().map(move |r| r.get(k).map(String::as_str));
        let pairs = run_mark::refused_rows(&mark, get(run_mark::COLUMN).zip(get("verdict")));
        let sexes = sexes_refused(path, &mark);
        match (pairs, sexes) {
            (Some(false), Some(false)) => {}
            (Some(false), None) => {
                return Ok(Relationships(Err(
                    "sex_check.tsv of step 38 cannot be read or is of another run, so a swapped sample cannot be ruled out: run step 38 again",
                )));
            }
            (Some(_), _) => {
                return Ok(Relationships(Err(
                    "step 38's check refused this family, so a sample may be another person's",
                )));
            }
            (None, _) => {
                return Ok(Relationships(Err(
                    "relationships.tsv is not of the last run of step 38: run it again",
                )));
            }
        }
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
