//! The installed GENCODE genes (the file the map's gene layer reads, by
//! `og_map::genes`), indexed for the two questions the layers ask: which
//! genes a span lies on, and where a gene is.

use og_map::genes::{self, Gene};
use og_map::reference::CHROMS;
use std::collections::HashMap;
use std::path::Path;

/// The genes of the highest installed release, by chromosome.
#[derive(Debug, Clone)]
pub struct GeneIndex {
    /// `v50`.
    pub release: String,
    /// Per chromosome in CHROMS order, sorted by start.
    by_chrom: Vec<Vec<Gene>>,
    /// The longest gene of each chromosome, so a search knows where to stop.
    longest: Vec<u64>,
    /// Each name's first gene in map order.
    names: HashMap<String, (usize, u64, u64)>,
}

impl GeneIndex {
    /// The index of the highest release under `root/reference`; `None` when
    /// none is installed or it cannot be read (the layers then say so).
    pub fn load(root: &Path) -> Option<GeneIndex> {
        let inputs = genes::locate(root).ok()?;
        let name = inputs
            .gtf
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let parsed = genes::parse_gtf(og_io::open(&inputs.gtf).ok()?, &name).ok()?;
        Some(GeneIndex::new(inputs.release, parsed))
    }

    /// The index of `genes`, in any order.
    pub fn new(release: String, mut all: Vec<Gene>) -> GeneIndex {
        all.sort_by(|a, b| (a.chrom, a.s, a.e, &a.name).cmp(&(b.chrom, b.s, b.e, &b.name)));
        let mut names = HashMap::new();
        let mut by_chrom = vec![Vec::new(); CHROMS.len()];
        let mut longest = vec![0; CHROMS.len()];
        for g in all {
            names.entry(g.name.clone()).or_insert((g.chrom, g.s, g.e));
            longest[g.chrom] = longest[g.chrom].max(g.e - g.s);
            by_chrom[g.chrom].push(g);
        }
        GeneIndex {
            release,
            by_chrom,
            longest,
            names,
        }
    }

    /// The genes the 0-based span `[s, e)` on `chrom` overlaps (a point
    /// covers its base), by start.
    pub fn overlapping(&self, chrom: usize, s: u64, e: u64) -> Vec<&Gene> {
        let e = e.max(s + 1);
        let Some(list) = self.by_chrom.get(chrom) else {
            return Vec::new();
        };
        let hi = list.partition_point(|g| g.s < e);
        let reach = self.longest[chrom];
        let mut out: Vec<&Gene> = list[..hi]
            .iter()
            .rev()
            .take_while(|g| g.s + reach > s)
            .filter(|g| g.e > s)
            .collect();
        out.reverse();
        out
    }

    /// The gene a row is labelled with: the first protein-coding gene it
    /// overlaps, else the first gene; and how many genes it overlaps.
    pub fn label(&self, chrom: usize, s: u64, e: u64) -> (Option<String>, Vec<&Gene>) {
        let all = self.overlapping(chrom, s, e);
        let name = all
            .iter()
            .find(|g| g.kind == "protein_coding")
            .or_else(|| all.first())
            .map(|g| g.name.clone());
        (name, all)
    }

    /// Where gene `name` is: (chromosome, 0-based start, end).
    pub fn span(&self, name: &str) -> Option<(usize, u64, u64)> {
        self.names.get(name).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(chrom: usize, s: u64, e: u64, name: &str, kind: &str) -> Gene {
        Gene {
            chrom,
            s,
            e,
            strand: b'+',
            name: name.into(),
            kind: kind.into(),
        }
    }

    #[test]
    fn overlap_and_label() {
        let idx = GeneIndex::new(
            "v1".into(),
            vec![
                g(0, 100, 10_000, "LONG", "lncRNA"),
                g(0, 500, 600, "SHORT", "protein_coding"),
                g(0, 2000, 2100, "LATER", "protein_coding"),
                g(1, 500, 600, "OTHER", "protein_coding"),
            ],
        );
        let names = |v: Vec<&Gene>| v.iter().map(|g| g.name.clone()).collect::<Vec<_>>();
        assert_eq!(names(idx.overlapping(0, 550, 551)), ["LONG", "SHORT"]);
        assert_eq!(names(idx.overlapping(0, 9_999, 9_999)), ["LONG"]);
        assert_eq!(
            names(idx.overlapping(0, 10_000, 10_001)),
            Vec::<String>::new()
        );
        assert_eq!(names(idx.overlapping(0, 0, 100)), Vec::<String>::new());
        let (label, all) = idx.label(0, 0, 3000);
        assert_eq!((label.as_deref(), all.len()), (Some("SHORT"), 3));
        assert_eq!(idx.label(0, 5000, 5001).0.as_deref(), Some("LONG"));
        assert_eq!(idx.span("OTHER"), Some((1, 500, 600)));
        assert_eq!(idx.span("NONE"), None);
    }
}
