//! Count phase evidence from distinct alleles, including combined calls and their parts.

use super::two_hits::{VKey, phase_haps};
use std::collections::{BTreeMap, BTreeSet, HashMap};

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

pub(super) struct AlleleCall<'a> {
    pub key: &'a VKey,
    pub joined: &'a [VKey],
    pub gt: &'a str,
    pub ps: Option<&'a str>,
    pub low: bool,
}

pub(super) struct AlleleGroups {
    units: BTreeMap<VKey, VKey>,
    unphased: BTreeSet<VKey>,
}

impl AlleleGroups {
    /// Resolve the parts after grouping every call of the same key. A
    /// combined allele with unresolved phase and multiple present parts
    /// counts through those parts. Its own call can supply no placement.
    pub(super) fn new<'a>(calls: impl IntoIterator<Item = AlleleCall<'a>>) -> Self {
        let mut by_key: BTreeMap<&VKey, Vec<AlleleCall<'_>>> = BTreeMap::new();
        for c in calls {
            by_key.entry(c.key).or_default().push(c);
        }
        let indexes: BTreeMap<_, _> = by_key
            .keys()
            .copied()
            .enumerate()
            .map(|(i, key)| (key, i))
            .collect();
        let mut parent: Vec<usize> = (0..indexes.len()).collect();
        let mut folded = vec![false; indexes.len()];
        let mut unphased = BTreeSet::new();
        for (&key, calls) in &by_key {
            let joined: BTreeSet<_> = calls.iter().flat_map(|c| c.joined).collect();
            if joined.is_empty() {
                continue;
            }
            let confident = calls.iter().any(|c| !c.low);
            let preferred = calls.iter().filter(|c| !confident || !c.low);
            let phases = consistent_phases(preferred.clone().map(|c| (c.gt, c.ps)));
            let in_phase = preferred.clone().all(|c| phased(c.gt, c.ps).is_some())
                && phases.values().all(Option::is_some);
            if !in_phase {
                unphased.insert(key.clone());
            }
            let parts: Vec<_> = joined
                .into_iter()
                .filter(|&k| k != key)
                .filter_map(|k| indexes.get(k).copied())
                .collect();
            let whole = indexes[key];
            if !in_phase && parts.len() > 1 {
                link(&mut parent, &mut folded, whole, parts[0]);
            } else {
                for part in parts {
                    link(&mut parent, &mut folded, part, whole);
                }
            }
        }

        // Prefer the unfolded key. Connected components also resolve
        // overlapping or nested declarations without a chain or cycle.
        let mut representative = vec![None; indexes.len()];
        for &i in indexes.values() {
            let rep = &mut representative[root(&mut parent, i)];
            let priority = |j: usize| (folded[j], j);
            if rep.is_none_or(|j| priority(i) < priority(j)) {
                *rep = Some(i);
            }
        }
        let keys: Vec<_> = indexes.keys().copied().collect();
        let units = indexes
            .iter()
            .filter_map(|(&key, &i)| {
                let rep = representative[root(&mut parent, i)].unwrap();
                (rep != i).then(|| (key.clone(), keys[rep].clone()))
            })
            .collect();
        Self { units, unphased }
    }

    pub(super) fn key<'a>(&'a self, key: &'a VKey) -> &'a VKey {
        self.units.get(key).unwrap_or(key)
    }

    pub(super) fn phase<'a>(&self, key: &VKey, ps: Option<&'a str>) -> Option<&'a str> {
        ps.filter(|_| !self.unphased.contains(key))
    }
}

pub(super) fn allele_groups_by_gene<'a>(
    calls: impl IntoIterator<Item = (&'a str, AlleleCall<'a>)>,
) -> HashMap<String, AlleleGroups> {
    let mut genes: HashMap<&str, Vec<AlleleCall<'_>>> = HashMap::new();
    for (gene, call) in calls {
        genes.entry(gene).or_default().push(call);
    }
    genes
        .into_iter()
        .map(|(gene, calls)| (gene.to_owned(), AlleleGroups::new(calls)))
        .collect()
}

fn link(parent: &mut [usize], folded: &mut [bool], from: usize, to: usize) {
    let (a, b) = (root(parent, from), root(parent, to));
    parent[a] = b;
    folded[from] = true;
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
