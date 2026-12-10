//! Whether two partners are related, from step 38's `relationships.tsv`
//! (`og family check`): the pedigree's declared relationship and somalier's
//! measured relatedness. A related couple can both carry a recessive variant
//! from a common ancestor, often one this screen does not count, so the
//! report says so at the top.

use og_pedigree::{BINS, Die, cell, degree, read_table};
use std::collections::{BTreeSet, HashMap};

/// The lowest relatedness read as related: third degree (first cousins
/// measure about 0.125).
const RELATED_MIN: f64 = BINS[BINS.len() - 1].0;

/// One pair's row: declared relationship, relatedness as written, verdict
/// and its reason.
struct Pair {
    declared: String,
    relatedness: String,
    verdict: String,
    reason: String,
}

/// Every pair of the file, by its two samples.
pub struct Relationships(HashMap<BTreeSet<String>, Pair>);

impl Relationships {
    pub fn read(path: &str) -> Result<Relationships, Die> {
        let mut pairs = HashMap::new();
        for r in read_table(path, false)? {
            let get = |k: &str| cell(&r, k, path).map(str::to_owned);
            let key: BTreeSet<String> = [get("sample_a")?, get("sample_b")?].into_iter().collect();
            pairs.insert(
                key,
                Pair {
                    declared: get("declared")?,
                    relatedness: get("relatedness")?,
                    verdict: get("verdict")?,
                    reason: get("reason")?,
                },
            );
        }
        Ok(Relationships(pairs))
    }

    /// The relatedness somalier measured for `a` and `b`: the line the report
    /// prints under its shared-findings heading, and, when it is third
    /// degree or closer, the words its heading adds. None when the pair was
    /// not measured.
    pub fn measured(&self, a: &str, b: &str) -> Option<(String, Option<String>)> {
        let key: BTreeSet<String> = [a.to_owned(), b.to_owned()].into_iter().collect();
        let p = self.0.get(&key).filter(|p| p.verdict != "not_checked")?;
        let r = pycompat::num::parse_float(&p.relatedness)
            .ok()
            .filter(|r| r.is_finite())?;
        let close = r >= RELATED_MIN;
        let how = if close {
            degree(r).to_owned()
        } else {
            "below third degree; somalier does not tell more distant relatives, such as second cousins, \
             apart from unrelated partners"
                .to_owned()
        };
        Some((
            format!(
                "Measured relatedness of {a} and {b} (somalier, step 38): {} ({how}).",
                p.relatedness.trim()
            ),
            close.then(|| format!("relatedness {}, {how}", p.relatedness.trim())),
        ))
    }

    /// The report's note when `a` and `b` are related, and a gap line when
    /// their relatedness was not measured.
    pub fn couple(&self, a: &str, b: &str) -> (Option<String>, Option<String>) {
        let key: BTreeSet<String> = [a.to_owned(), b.to_owned()].into_iter().collect();
        let Some(p) = self.0.get(&key) else {
            return (
                None,
                Some(format!(
                    "Relatedness of {a} and {b}: not checked, relationships.tsv has no row for them."
                )),
            );
        };
        let declared = p.declared.strip_prefix("partners, ");
        let measured = if p.verdict == "not_checked" {
            None
        } else {
            pycompat::num::parse_float(&p.relatedness)
                .ok()
                .filter(|r| r.is_finite())
        };
        let gap = measured.is_none().then(|| {
            format!(
                "Relatedness of {a} and {b}: not measured ({}).",
                if p.reason.is_empty() {
                    "no relatedness in relationships.tsv"
                } else {
                    p.reason.as_str()
                }
            )
        });
        let close = measured.filter(|r| *r >= RELATED_MIN);
        let how = match (declared, close) {
            (Some(d), Some(r)) => format!(
                "the pedigree declares them related ({d}) and somalier measures relatedness {} ({})",
                p.relatedness.trim(),
                degree(r)
            ),
            (Some(d), None) => format!("the pedigree declares them related ({d})"),
            (None, Some(r)) => format!(
                "somalier measures relatedness {} ({}), though the pedigree does not declare them related",
                p.relatedness.trim(),
                degree(r)
            ),
            (None, None) => return (None, gap),
        };
        let note = format!(
            "**The partners are related.** {a} and {b}: {how}. Related partners can both carry a variant \
             inherited from a common ancestor, so the chance of a child with a recessive condition is higher \
             than for unrelated partners (for first cousins, about 2 to 3 in 100 above the background risk). \
             Such a variant is often rare, private to the family or of uncertain significance, and this screen \
             counts only ClinVar's pathogenic and likely pathogenic changes in the listed genes, so a result \
             without shared findings does not remove that risk. Genetic counselling is advised whatever the \
             screen finds."
        );
        (Some(note), gap)
    }
}
