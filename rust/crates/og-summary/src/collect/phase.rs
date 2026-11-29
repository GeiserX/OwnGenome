//! Count phase evidence from distinct alleles, including combined calls and their parts.

use super::two_hits::phase_haps;
use std::collections::{BTreeMap, BTreeSet};

type PhaseSets<'a> = BTreeMap<&'a str, Option<BTreeSet<usize>>>;

pub(super) fn phased<'a>(gt: &str, ps: Option<&'a str>) -> Option<(&'a str, BTreeSet<usize>)> {
    let ps = ps.filter(|p| !matches!(*p, "" | "."))?;
    let haps = phase_haps(Some(gt)).filter(|h| !h.is_empty())?;
    Some((ps, haps))
}

/// Keep the haplotypes each phase set agrees on. A disagreement within
/// one allele leaves its placement in that set unknown.
pub(super) fn consistent_phases<'a>(
    calls: impl IntoIterator<Item = (&'a str, Option<&'a str>)>,
) -> PhaseSets<'a> {
    let mut sets = PhaseSets::new();
    for (gt, ps) in calls {
        if let Some((ps, haps)) = phased(gt, ps) {
            sets.entry(ps)
                .and_modify(|old| {
                    if old.as_ref() != Some(&haps) {
                        *old = None;
                    }
                })
                .or_insert(Some(haps));
        }
    }
    sets
}

pub(super) fn half_hap(gt: &str) -> Option<usize> {
    let a: Vec<&str> = gt.split(['/', '|']).collect();
    match a.as_slice() {
        [x, "."] if !matches!(*x, "0" | ".") => Some(0),
        [".", y] if !matches!(*y, "0" | ".") => Some(1),
        _ => None,
    }
}

#[derive(Default)]
pub(super) struct HetPhases<'a> {
    alleles: usize,
    sets: BTreeMap<&'a str, BTreeMap<usize, Vec<usize>>>,
    halves: BTreeMap<(&'a str, i128), BTreeSet<usize>>,
}

impl<'a> HetPhases<'a> {
    pub(super) fn add(&mut self, phases: PhaseSets<'a>, half: Option<(&'a str, i128, usize)>) {
        let allele = self.alleles;
        self.alleles += 1;
        if phases.is_empty()
            && let Some((chrom, pos, hap)) = half
        {
            self.halves.entry((chrom, pos)).or_default().insert(hap);
        }
        for (ps, haps) in phases {
            if let Some(h) = haps
                && h.len() == 1
            {
                self.sets
                    .entry(ps)
                    .or_default()
                    .entry(*h.first().unwrap())
                    .or_default()
                    .push(allele);
            }
        }
    }

    /// Count one copy per group of cis-linked alleles. One allele can have
    /// evidence in more than one set, but still counts only once. A trans
    /// proof needs distinct alleles without a contradictory cis link.
    pub(super) fn finish(self) -> (usize, Option<String>, Vec<String>) {
        let mut parent: Vec<usize> = (0..self.alleles).collect();
        let mut cis = Vec::new();
        for (ps, haps) in &self.sets {
            for group in haps.values() {
                let (first, rest) = group.split_first().unwrap();
                for &allele in rest {
                    let (a, b) = (root(&mut parent, *first), root(&mut parent, allele));
                    parent[b] = a;
                }
            }
            if haps.len() == 1 && haps.values().any(|g| g.len() > 1) {
                cis.push((*ps).to_owned());
            }
        }
        let mut n = parent.iter().enumerate().filter(|&(i, p)| i == *p).count();
        for (ps, haps) in self.sets.iter().filter(|(_, h)| h.len() > 1) {
            // Conflicting trans and cis evidence leaves the phase uncertain.
            n = n.max(2);
            let roots: BTreeSet<_> = haps
                .values()
                .flatten()
                .map(|&a| root(&mut parent, a))
                .collect();
            if roots.len() > 1 {
                return (
                    n,
                    Some(format!(
                        "in trans: read-backed phase puts them on different copies (phase set {ps})"
                    )),
                    cis,
                );
            }
        }
        let split = self.halves.into_iter().find(|(_, haps)| haps.len() > 1);
        let proof = split.map(|((chrom, pos), _)| {
            format!("in trans: the two alt alleles of one call at {chrom}:{pos}")
        });
        (n, proof, cis)
    }
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}
