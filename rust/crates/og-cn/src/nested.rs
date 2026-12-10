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
//! own targets) is assessed again over its targets outside that smaller
//! row. The outside depth comes from the bedcov sums: a target's sum less
//! the inner row's sum over the bases they share. When the outside part
//! shows the same change, the outer region changed too and the row stays
//! called. When it does not, the row is not assessed, its change explained
//! by the inner row; when it has no target outside, depth cannot tell the
//! two apart. Rows are taken from the smallest up, so an inner row that is
//! itself explained by a smaller one explains nothing.

use crate::catalog::{Locus, Segment, TargetMode};
use crate::engine::{self, Block, Means, Sex, Status};
use std::cmp::Reverse;

/// Outside parts shorter than this are not read: rows of one region differ
/// by a base or two at their ends.
const MIN_OUTSIDE: i64 = 1_000;

/// The reason an outer row's change is not reported, or `None`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// The part outside `inner` reads no such change.
    ExplainedBy(String),
    /// The row has no target outside `inner`.
    NotSeparable(String),
}

impl std::fmt::Display for Verdict {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Verdict::ExplainedBy(id) => write!(f, "explained_by:{id}"),
            Verdict::NotSeparable(id) => write!(f, "not_separable_from:{id}"),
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

/// `outer` with its targets cut to their parts outside `inner`'s targets,
/// and the means of those parts; `None` when no part of `MIN_OUTSIDE` bases
/// or more is left, or a segment has no mean.
fn outside(outer: &Locus, m: &Means, inner: &Locus, im: &Means) -> Option<(Locus, Means)> {
    let mut targets = Vec::new();
    let mut means = m.clone();
    for t in &outer.targets {
        let tm = *m.get(&t.name)?;
        let mut shared = Vec::new();
        for u in &inner.targets {
            let (s, e) = (u.start.max(t.start), u.end.min(t.end));
            if s < e {
                shared.push((s, e, *im.get(&u.name)?));
            }
        }
        shared.sort_by_key(|p| p.0);
        let (mut cursor, mut len_in, mut sum_in) = (t.start, 0_i64, 0.0_f64);
        for (s, e, d) in shared {
            let s = s.max(cursor);
            if e > s {
                len_in += e - s;
                sum_in += d * (e - s) as f64;
                cursor = e;
            }
        }
        let len = t.end - t.start;
        let len_out = len - len_in;
        if len_out < MIN_OUTSIDE {
            continue;
        }
        let name = format!("{}~outside", t.name);
        means.insert(
            name.clone(),
            ((tm * len as f64 - sum_in) / len_out as f64).max(0.0),
        );
        targets.push(Segment {
            name,
            start: t.start,
            end: t.start + len_out,
            label: t.label.clone(),
        });
    }
    if targets.is_empty() {
        return None;
    }
    let mut row = outer.clone();
    row.targets = targets;
    Some((row, means))
}

/// One verdict per row, in the order given: `None` for a row reported as
/// assessed.
pub fn resolve(rows: &[(&Locus, &Block, &Means)], sex: Sex) -> Vec<Option<Verdict>> {
    let size: Vec<i64> = rows.iter().map(|r| bases(&r.0.targets)).collect();
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&i| size[i]);
    let mut changed: Vec<Option<i64>> = rows.iter().map(|r| direction(r.1)).collect();
    let mut out = vec![None; rows.len()];
    for &o in &order {
        let Some(dir) = changed[o] else { continue };
        let (outer, _, m) = rows[o];
        if outer.depth().target_mode != TargetMode::Pooled {
            continue;
        }
        let inner = (0..rows.len())
            .filter(|&i| {
                let r = rows[i].0;
                i != o
                    && r.chrom == outer.chrom
                    && changed[i] == Some(dir)
                    && size[i] < size[o]
                    && 2 * overlap(&r.targets, &outer.targets) >= size[i]
            })
            .max_by_key(|&i| (overlap(&rows[i].0.targets, &outer.targets), Reverse(i)));
        let Some(i) = inner else { continue };
        let (inner, _, im) = rows[i];
        let verdict = match outside(outer, m, inner, im) {
            None => Some(Verdict::NotSeparable(inner.id.clone())),
            Some((row, means)) => {
                let again = engine::assess(&row, &means, None, sex).ok();
                if again.as_ref().and_then(direction) == Some(dir) {
                    None
                } else {
                    Some(Verdict::ExplainedBy(inner.id.clone()))
                }
            }
        };
        if verdict.is_some() {
            changed[o] = None;
            out[o] = verdict;
        }
    }
    out
}
