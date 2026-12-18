//! Nested interval rows. ClinGen's recurrent regions nest: 15q11.2q13
//! Class II (BP2-BP3) lies inside Class I (BP1-BP3) and inside BP2-BP4,
//! 22q11.2 D-F inside D-G, A-B inside A-C inside A-D. Each row pools its
//! targets into one depth, so a deletion of the inner region alone pulls the
//! outer row's estimate down by the inner region's share of its targets: a
//! Class II deletion reads 1.06 copies over Class I, a D-F deletion 1.27 over
//! D-G, and both round to one copy.
//!
//! So a row with a called change that holds a smaller row with the same
//! called change (half or more of the smaller row's target bases inside its
//! own targets) is assessed again over the parts of its targets outside that
//! smaller row. `og cn bed --kind interval` lists those parts
//! ([`outside_regions`]), so samtools bedcov measures them directly: depth
//! need not be even along a target for the estimate to hold. When the
//! outside parts show the same change, the outer region changed too and the
//! row stays called. When they read the expected count, the row is not
//! assessed, its change explained by the inner row. When they cannot say (a
//! count between two, a change the other way, a part the bedcov table lacks,
//! any reason the engine gives), the row is not assessed with that reason:
//! nothing showed the inner row explains it. When it has no target outside,
//! depth cannot tell the two apart. Rows are taken from the smallest up, so
//! an inner row that is itself not reported explains nothing.

use crate::catalog::{Locus, Segment, TargetMode};
use crate::engine::{self, Block, Means, Sex, Status};
use std::cmp::Reverse;

/// Outside parts shorter than this are not read: rows of one region differ
/// by a base or two at their ends.
const MIN_OUTSIDE: i64 = 1_000;

/// The reason an outer row's change is not reported, or `None`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// The part outside `inner` reads the expected count.
    ExplainedBy(String),
    /// The row has no target outside `inner`.
    NotSeparable(String),
    /// The part outside `inner` does not say whether the larger region
    /// changed: `why` is the engine's reason (`between_counts`, ...),
    /// `other_change` (a change the other way) or `not_measured` (the bedcov
    /// table lacks an outside part).
    Unresolved { inner: String, why: String },
}

impl std::fmt::Display for Verdict {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Verdict::ExplainedBy(id) => write!(f, "explained_by:{id}"),
            Verdict::NotSeparable(id) => write!(f, "not_separable_from:{id}"),
            Verdict::Unresolved { inner, why } => write!(f, "outside_{why}:{inner}"),
        }
    }
}

fn bases(segs: &[Segment]) -> i64 {
    segs.iter().map(|s| s.end - s.start).sum()
}

fn overlap(a: &[Segment], b: &[Segment]) -> i64 {
    a.iter()
        .flat_map(|x| {
            b.iter()
                .map(move |y| (x.end.min(y.end) - x.start.max(y.start)).max(0))
        })
        .sum()
}

/// +1 for a called gain, -1 for a called loss, else `None`.
fn direction(b: &Block) -> Option<i64> {
    match (b.status, b.copies, b.expected) {
        (Status::Called, Some(c), Some(e)) if c != e => Some((c - e).signum()),
        _ => None,
    }
}

/// `outer` holds `inner`: same contig, `outer` pooled and larger, and half
/// or more of `inner`'s target bases inside `outer`'s targets.
fn holds(outer: &Locus, inner: &Locus) -> bool {
    let size = bases(&inner.targets);
    outer.id != inner.id
        && outer.chrom == inner.chrom
        && outer.depth().target_mode == TargetMode::Pooled
        && size < bases(&outer.targets)
        && 2 * overlap(&inner.targets, &outer.targets) >= size
}

/// The parts of `outer`'s targets outside every target of `inner`, named
/// `<target>~outside~<inner>~<n>`. A target whose outside parts add up to
/// fewer than `MIN_OUTSIDE` bases gives none.
pub fn outside_parts(outer: &Locus, inner: &Locus) -> Vec<Segment> {
    let mut out = Vec::new();
    for t in &outer.targets {
        let mut cuts: Vec<(i64, i64)> = inner
            .targets
            .iter()
            .map(|u| (u.start.max(t.start), u.end.min(t.end)))
            .filter(|(s, e)| s < e)
            .collect();
        cuts.sort_unstable();
        let (mut parts, mut cursor) = (Vec::new(), t.start);
        for (s, e) in cuts {
            if s > cursor {
                parts.push((cursor, s));
            }
            cursor = cursor.max(e);
        }
        if cursor < t.end {
            parts.push((cursor, t.end));
        }
        if parts.iter().map(|(s, e)| e - s).sum::<i64>() < MIN_OUTSIDE {
            continue;
        }
        for (k, (start, end)) in parts.into_iter().enumerate() {
            out.push(Segment {
                name: format!("{}~outside~{}~{}", t.name, inner.id, k + 1),
                start,
                end,
                label: t.label.clone(),
            });
        }
    }
    out
}

/// Every outside part [`resolve`] may read, as `(chrom, start, end, name)`:
/// those of each row that holds another. `og cn bed --kind interval` lists
/// them after the rows' own segments.
pub fn outside_regions(rows: &[&Locus]) -> Vec<(String, i64, i64, String)> {
    let mut out = Vec::new();
    for outer in rows {
        for inner in rows {
            if holds(outer, inner) {
                for p in outside_parts(outer, inner) {
                    out.push((outer.chrom.clone(), p.start, p.end, p.name));
                }
            }
        }
    }
    out
}

/// What the parts of `outer` outside `inner` give.
enum Outside {
    /// No outside part of `MIN_OUTSIDE` bases or more.
    None,
    /// The bedcov table lacks an outside part.
    NotMeasured,
    /// `outer` with its targets cut to the outside parts, and their means.
    Read(Box<(Locus, Means)>),
}

fn outside(outer: &Locus, m: &Means, inner: &Locus, parts: &Means) -> Outside {
    let targets = outside_parts(outer, inner);
    if targets.is_empty() {
        return Outside::None;
    }
    let mut means = m.clone();
    for t in &targets {
        let Some(v) = parts.get(&t.name) else {
            return Outside::NotMeasured;
        };
        means.insert(t.name.clone(), *v);
    }
    let mut row = outer.clone();
    row.targets = targets;
    Outside::Read(Box::new((row, means)))
}

/// One verdict per row, in the order given: `None` for a row reported as
/// assessed. `parts` holds the means of the outside parts the bedcov table
/// measured ([`outside_regions`]).
pub fn resolve(rows: &[(&Locus, &Block, &Means)], parts: &Means, sex: Sex) -> Vec<Option<Verdict>> {
    let size: Vec<i64> = rows.iter().map(|r| bases(&r.0.targets)).collect();
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&i| size[i]);
    let mut changed: Vec<Option<i64>> = rows.iter().map(|r| direction(r.1)).collect();
    let mut out = vec![None; rows.len()];
    for &o in &order {
        let Some(dir) = changed[o] else { continue };
        let (outer, _, m) = rows[o];
        let inner = (0..rows.len())
            .filter(|&i| changed[i] == Some(dir) && holds(outer, rows[i].0))
            .max_by_key(|&i| (overlap(&rows[i].0.targets, &outer.targets), Reverse(i)));
        let Some(i) = inner else { continue };
        let inner = rows[i].0;
        let unresolved = |why: &str| {
            Some(Verdict::Unresolved {
                inner: inner.id.clone(),
                why: why.to_owned(),
            })
        };
        let verdict = match outside(outer, m, inner, parts) {
            Outside::None => Some(Verdict::NotSeparable(inner.id.clone())),
            Outside::NotMeasured => unresolved("not_measured"),
            Outside::Read(read) => match engine::assess(&read.0, &read.1, None, sex) {
                Ok(b) if direction(&b) == Some(dir) => None,
                Ok(b) => match (b.status, b.copies, b.expected) {
                    (Status::Called, Some(c), Some(e)) if c == e => {
                        Some(Verdict::ExplainedBy(inner.id.clone()))
                    }
                    (Status::Called, Some(_), Some(_)) => unresolved("other_change"),
                    _ => unresolved(
                        &b.reason
                            .map_or_else(|| "not_assessed".to_owned(), |r| r.to_string()),
                    ),
                },
                Err(_) => unresolved("not_assessed"),
            },
        };
        if verdict.is_some() {
            changed[o] = None;
            out[o] = verdict;
        }
    }
    out
}
