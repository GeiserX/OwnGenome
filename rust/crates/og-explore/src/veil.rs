//! The explorer's veil: the map's veil (`og_map::veil`), and the two
//! places the map's chromosomes do not reach.
//!
//! - `ids`, written as `dict.veil`, starts with the map's own list, in the
//!   same order, so a tag means the same finding in `map.json` and in
//!   `explore.json`. The closable findings the map cannot place follow.
//! - A row on chr1-22, X or Y is tagged by the map's rule: the first
//!   closable finding (in `ids` order) whose span the row overlaps.
//! - Wherever a row could carry two tags (its two ends, its place and its
//!   gene, two chrM findings), it carries a gated one first, whatever its
//!   index, then the first in `ids` order ([`Veil::pick`]): the map's own
//!   key puts gated findings first, and the ids the map cannot place come
//!   after all of its own, so the index alone would let an open result to
//!   act on mask a gated one.
//! - A row on chrM (the mitochondrial variants) is tagged by the closable
//!   findings whose `viewer` is on chrM (`chrM:3243`, `chrM:3243-3245`,
//!   `MT:` and `M:` too), by the same overlap rule. The map has no chrM.
//! - A row with no place (a pharmacogene with no span in the installed
//!   GENCODE release) is tagged by the first closable finding that names
//!   its gene.
//!
//! Closable is the map's rule (`og_map::veil::closable`): level `act`, or a
//! gated finding (APOE). Gated findings come first, then the page's order.
//!
//! `gated`, written as `dict.gate`, says for each id whether its finding is
//! gated: the page keeps a gated result closed on every page, an adult's
//! too, and an id the map cannot place has no row of `map.json` to say so.

use og_map::facts::{Finding, Findings};
use og_map::findings::{self, Placed};
use og_map::reference::Reference;
use std::path::Path;

pub use og_map::veil::NONE;

/// The veil of one person's closable findings.
#[derive(Debug, Clone, Default)]
pub struct Veil {
    /// `dict.veil`: the map's ids, then the closable findings it cannot place.
    pub ids: Vec<String>,
    /// `dict.gate`: true for each id in `ids` whose finding is gated (APOE).
    pub gated: Vec<bool>,
    map: og_map::veil::Veil,
    /// chrM spans (0-based, end-exclusive), with their index in `ids`, by index.
    chrm: Vec<(u64, u64, u32)>,
    /// Each closable finding's gene, with its index in `ids`, by index.
    genes: Vec<(String, u32)>,
}

/// A chrM place of a finding's `viewer`: 1-based `pos` or `start-end`, as
/// the 0-based, end-exclusive span.
pub fn chrm_locus(viewer: &str) -> Option<(u64, u64)> {
    let v: String = viewer.chars().filter(|c| !matches!(c, ',' | ' ')).collect();
    let (chrom, at) = v.split_once(':')?;
    if !matches!(chrom, "chrM" | "MT" | "M" | "chrMT") {
        return None;
    }
    let at = at.strip_prefix("m.").unwrap_or(at);
    let num = |x: &str| x.parse::<u64>().ok().filter(|&n| n >= 1);
    match at.split_once('-') {
        Some((a, b)) => {
            let (a, b) = (num(a)?, num(b)?);
            (b >= a).then_some((a - 1, b))
        }
        None => num(at).map(|p| (p - 1, p)),
    }
}

impl Veil {
    /// The veil of the findings of the results body, placed as the map
    /// places them.
    pub fn new(findings: &Findings, root: &Path, run: &str, reference: &Reference) -> Veil {
        let placed: Placed = findings::read(findings, root, run, reference);
        let mut ids = placed.veil.ids.clone();
        let list: &[Finding] = match findings {
            Findings::Read(l) => l,
            _ => &[],
        };
        // The page's order, gated findings first: the map's key.
        let mut closable: Vec<(usize, &Finding)> = list
            .iter()
            .enumerate()
            .filter(|(_, f)| og_map::veil::closable(f))
            .collect();
        closable.sort_by_key(|(order, f)| (f.gate.is_none(), *order));
        fn index(id: &str, ids: &mut Vec<String>) -> u32 {
            match ids.iter().position(|x| x == id) {
                Some(k) => k as u32,
                None => {
                    ids.push(id.to_owned());
                    (ids.len() - 1) as u32
                }
            }
        }
        let mut chrm = Vec::new();
        for (_, f) in &closable {
            if let Some(span) = f.viewer.as_deref().and_then(chrm_locus) {
                let k = index(&f.id, &mut ids);
                chrm.push((span.0, span.1, k));
            }
        }
        let mut genes = Vec::new();
        for (_, f) in &closable {
            if let Some(g) = f.gene.as_deref().filter(|g| !g.trim().is_empty()) {
                let k = index(&f.id, &mut ids);
                genes.push((g.trim().to_owned(), k));
            }
        }
        chrm.sort_by_key(|x| x.2);
        genes.sort_by_key(|x| x.1);
        let gated = ids
            .iter()
            .map(|id| list.iter().any(|f| f.id == *id && f.gate.is_some()))
            .collect();
        Veil {
            ids,
            gated,
            map: placed.veil,
            chrm,
            genes,
        }
    }

    /// The tag of a row on chromosome `chrom` (index into the map's CHROMS).
    pub fn tag(&self, chrom: usize, span: (u64, u64)) -> Option<u32> {
        self.map.tag(chrom, span)
    }

    /// The tag of a row on chrM.
    pub fn tag_chrm(&self, (s, e): (u64, u64)) -> Option<u32> {
        let e = e.max(s + 1);
        self.chrm
            .iter()
            .filter(|&&(vs, ve, _)| s < ve.max(vs + 1) && vs < e)
            .fold(None, |t, x| self.pick(t, Some(x.2)))
    }

    /// The tag of a row two findings could tag: the gated one first,
    /// whatever its index, else the first in `dict.veil` order.
    pub fn pick(&self, a: Option<u32>, b: Option<u32>) -> Option<u32> {
        match (a, b) {
            (Some(x), Some(y)) => Some(match (self.is_gated(a), self.is_gated(b)) {
                (true, false) => x,
                (false, true) => y,
                _ => x.min(y),
            }),
            (x, y) => x.or(y),
        }
    }

    /// True when `tag` names a gated finding: a row it tags carries no call
    /// of its own (no genotype, no size, no status), since the map never
    /// carries a gated result's text either.
    pub fn is_gated(&self, tag: Option<u32>) -> bool {
        tag.is_some_and(|k| self.gated.get(k as usize).copied().unwrap_or(true))
    }

    /// The tag of a row with no place, by its gene's name.
    pub fn tag_gene(&self, gene: &str) -> Option<u32> {
        self.genes
            .iter()
            .filter(|(g, _)| g.eq_ignore_ascii_case(gene))
            .fold(None, |t, x| self.pick(t, Some(x.1)))
    }
}

/// A tag as the document writes it: the index, or -1.
pub fn cell(t: Option<u32>) -> i64 {
    t.map_or(NONE, i64::from)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chrm_places() {
        assert_eq!(chrm_locus("chrM:3243"), Some((3242, 3243)));
        assert_eq!(chrm_locus("MT:8993-8994"), Some((8992, 8994)));
        assert_eq!(chrm_locus("chrM:m.1,555"), Some((1554, 1555)));
        for bad in ["chr1:5", "chrM:0", "chrM:9-3", "chrM", "chrM:x"] {
            assert_eq!(chrm_locus(bad), None, "{bad}");
        }
    }

    #[test]
    fn a_gated_tag_comes_first_whatever_its_index() {
        let v = Veil {
            ids: ["act-1", "act-2", "apoe"].map(str::to_owned).to_vec(),
            gated: vec![false, false, true],
            ..Veil::default()
        };
        assert_eq!(v.pick(Some(1), Some(0)), Some(0));
        assert_eq!(v.pick(Some(0), Some(2)), Some(2));
        assert_eq!(v.pick(Some(2), Some(1)), Some(2));
        assert_eq!(v.pick(None, Some(1)), Some(1));
        assert_eq!(v.pick(None, None), None);
        assert_eq!(cell(None), -1);
        assert_eq!(cell(Some(4)), 4);
    }
}
