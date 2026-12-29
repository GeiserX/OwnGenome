//! Which of several overlapping genes a ClinVar hit changes.
//!
//! `GENEINFO` names every gene a variant falls in, and not the one ClinVar
//! classified it for: variants in the last exons of FBXO11 also carry MSH6.
//! A hit is held for a gene when its position is in a coding exon or splice
//! site of another gene that `GENEINFO` names and in none of this gene's.
//! In every other case it counts, as for a hit with one gene; when it lies in
//! coding sequence of both, a note names the other gene. ClinVar's condition
//! can say more than the position: a hit whose condition is this gene's
//! disease on the list, and not the other gene's, counts wherever it lies.
//!
//! `assets/gene_overlap_exons.tsv` (built into og) holds the exons: this
//! gene's from every transcript of GENCODE 50 and RefSeq, the other gene's
//! from its MANE Select transcript, with the stop codon and the 2 intron bases
//! of each splice site. A gene or a pair that is not in the table counts.
//!
//! The positions are GRCh38. Nothing here can see another build: step 06
//! refuses a ClinVar file or a sample on one before it writes a hit.

use crate::collect::acmg::{Phenotype, umbrella};
use crate::collect::carrier::matches_condition;
use crate::collect::clinvar::{Condition, Hit};
use crate::collect::genes;
use crate::secondary_findings::{listed_cell, listed_phenotype};
use pycompat::json::Value;
use std::collections::HashMap;
use std::sync::LazyLock;

const TABLE: &str = include_str!("../../../../assets/gene_overlap_exons.tsv");

/// Closed, 1-based intervals in order.
type Exons = Vec<(i128, i128)>;

/// The exons of a listed gene and of the other genes in its span.
#[derive(Default)]
struct Overlap {
    own: Exons,
    others: Vec<(&'static str, Exons)>,
}

static OVERLAPS: LazyLock<HashMap<(&'static str, &'static str), Overlap>> = LazyLock::new(|| {
    let mut out: HashMap<_, Overlap> = HashMap::new();
    for line in TABLE.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let mut cells = line.split('\t');
        let mut next = || {
            cells
                .next()
                .expect("assets/gene_overlap_exons.tsv: 4 columns")
        };
        let (gene, of, chrom, exons) = (next(), next(), next(), next());
        let exons = exons
            .split(',')
            .map(|x| {
                x.split_once('-')
                    .and_then(|(s, e)| Some((s.parse().ok()?, e.parse().ok()?)))
                    .expect("assets/gene_overlap_exons.tsv: start-end")
            })
            .collect();
        let o = out.entry((gene, chrom)).or_default();
        if of == gene {
            o.own = exons;
        } else {
            o.others.push((of, exons));
        }
    }
    out
});

/// Where a hit lies for one of the genes `GENEINFO` names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Place {
    /// It counts for the gene, with nothing to add.
    Here,
    /// It counts, and it also lies in coding exons or splice sites of these.
    Both(Vec<&'static str>),
    /// It is in coding exons or splice sites of these genes and in none of
    /// this gene's: held.
    Elsewhere(Vec<&'static str>),
}

/// The first and last reference base a change touches: every deleted or
/// replaced base, and for an insertion the base on each side of it. Bases
/// REF and ALT share at an end are not changed, in either case of the
/// letters. The shared start goes first, as VCF places a change in a repeat:
/// `G` to `GG` adds a base after the `G`.
fn changed(pos: i128, reference: &str, alt: &str) -> (i128, i128) {
    let (mut r, mut a) = (reference.as_bytes(), alt.as_bytes());
    let mut start = pos;
    while let ([x, r1 @ ..], [y, a1 @ ..]) = (r, a) {
        if !x.eq_ignore_ascii_case(y) {
            break;
        }
        (r, a, start) = (r1, a1, start + 1);
    }
    while let ([r1 @ .., x], [a1 @ .., y]) = (r, a) {
        if !x.eq_ignore_ascii_case(y) {
            break;
        }
        (r, a) = (r1, a1);
    }
    if r.is_empty() {
        (start - 1, start)
    } else {
        (start, start + r.len() as i128 - 1)
    }
}

/// Where the change lies for `gene`, one of the genes `listed` in the hit's
/// `GENEINFO`.
pub fn place(
    gene: &str,
    listed: &[&str],
    chrom: &str,
    pos: i128,
    reference: &str,
    alt: &str,
) -> Place {
    // Ensembl's and NCBI's plain names (`2`) are read as `chr2`.
    let named;
    let chrom = if chrom.starts_with("chr") {
        chrom
    } else {
        named = format!("chr{chrom}");
        &named
    };
    let Some(o) = OVERLAPS.get(&(gene, chrom)) else {
        return Place::Here;
    };
    let (start, end) = changed(pos, reference, alt);
    let touches = |exons: &Exons| exons.iter().any(|&(s, e)| s <= end && start <= e);
    let others: Vec<&'static str> = o
        .others
        .iter()
        .filter(|(g, exons)| listed.contains(g) && touches(exons))
        .map(|(g, _)| *g)
        .collect();
    if others.is_empty() {
        Place::Here
    } else if touches(&o.own) {
        Place::Both(others)
    } else {
        Place::Elsewhere(others)
    }
}

/// What a list does with a hit for one of its genes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// It counts; the note, when there is one, names the other gene it can
    /// also be for.
    Counts(Option<String>),
    /// It is another gene's variant: shown for review with this reason.
    Held(String),
}

/// `A`, `A and B`, `A, B and C`.
fn and_list(items: &[&str]) -> String {
    match items {
        [] => String::new(),
        [one] => (*one).to_owned(),
        [head @ .., last] => format!("{} and {last}", head.join(", ")),
    }
}

/// Whether ClinVar's condition is the disease a list of this repository
/// gives `gene`, or names the gene itself ("HR-related disorder").
fn names_disease_of(gene: &str, c: &Condition) -> bool {
    umbrella(gene, &c.name)
        || genes::condition(gene).is_some_and(|listed| matches_condition(gene, listed, &c.name))
        || Phenotype::of(listed_phenotype(gene), listed_cell(gene, "phenotype_keys"))
            .is_some_and(|p| p.matches(c))
}

impl Hit {
    /// The genes `GENEINFO` names, in ClinVar's order.
    pub fn genes(&self) -> Vec<&str> {
        self.gene
            .split(',')
            .filter(|g| !matches!(*g, "" | "."))
            .collect()
    }

    /// [`place`] of this hit for `gene`.
    pub fn place(&self, gene: &str) -> Place {
        let (r, a) = (&self.reference, &self.alt);
        place(gene, &self.genes(), &self.chrom, self.pos, r, a)
    }

    /// Whether the hit counts for `gene`. `names_disease` says whether a
    /// condition is the one the reading list gives the gene; a missing or a
    /// general one (`not provided`, `Inborn genetic diseases`) is not.
    pub fn verdict(&self, gene: &str, names_disease: impl Fn(&Condition) -> bool) -> Verdict {
        let place = self.place(gene);
        let (Place::Both(others) | Place::Elsewhere(others)) = &place else {
            return Verdict::Counts(None);
        };
        let conditions = self.conditions.as_deref().unwrap_or_default();
        let theirs = |c: &Condition| others.iter().any(|g| names_disease_of(g, c));
        let ours = |c: &Condition| names_disease(c) || umbrella(gene, &c.name);
        if conditions.iter().any(ours) && !conditions.iter().any(theirs) {
            return Verdict::Counts(None);
        }
        let named = and_list(others);
        if matches!(place, Place::Both(_)) {
            return Verdict::Counts(Some(format!(
                "The variant also lies in a coding exon or splice site of {named}, and ClinVar does not say \
                 which gene its classification is for"
            )));
        }
        let unlisted: Vec<&str> = others
            .iter()
            .copied()
            .filter(|g| genes::condition(g).is_none() && listed_phenotype(g).is_none())
            .collect();
        let mut note = format!(
            "ClinVar calls this variant {}, but it lies in a coding exon or splice site of {named} and in none \
             of {gene}, so it is not counted for {gene}",
            self.significance.to_lowercase()
        );
        if !unlisted.is_empty() {
            note += &format!(
                ". This report does not assess {}: ask a genetic counsellor what the variant means there",
                and_list(&unlisted)
            );
        }
        Verdict::Held(note)
    }

    /// The named genes the hit does not count for, and the words that say
    /// so; `None` when it counts for all.
    pub fn elsewhere(&self) -> Option<(Vec<&str>, String)> {
        let (mut out, mut said) = (Vec::new(), Vec::new());
        for g in self.genes() {
            if let Verdict::Held(_) = self.verdict(g, |c| names_disease_of(g, c))
                && let Place::Elsewhere(others) = self.place(g)
            {
                said.push(format!(
                    "the variant lies in a coding exon or splice site of {} and in none of {g}",
                    and_list(&others)
                ));
                out.push(g);
            }
        }
        (!out.is_empty()).then(|| (out, said.join("; ")))
    }
}

/// Whether a saved ClinVar row does not count for `gene`: its
/// `genes_elsewhere` names it.
pub fn held_for(row: &Value, gene: &str) -> bool {
    let Value::Object(m) = row else { return false };
    matches!(m.get("genes_elsewhere"), Some(Value::Array(out))
        if out.iter().any(|x| matches!(x, Value::Str(x) if x == gene)))
}

/// The genes a saved ClinVar row stands for: those of its `gene` cell less
/// its `genes_elsewhere`.
pub fn genes_here(row: &Value) -> Option<String> {
    let Value::Object(m) = row else { return None };
    let (Some(Value::Str(gene)), Some(_)) = (m.get("gene"), m.get("genes_elsewhere")) else {
        return None;
    };
    let kept: Vec<&str> = gene.split(',').filter(|g| !held_for(row, g)).collect();
    (!kept.is_empty()).then(|| kept.join(","))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(gene: &str, listed: &str, chrom: &str, pos: i128, r: &str, a: &str) -> Place {
        let listed: Vec<&str> = listed.split(',').collect();
        place(gene, &listed, chrom, pos, r, a)
    }

    fn row(gene: &str, of: &str) -> Exons {
        let (_, o) = OVERLAPS.iter().find(|(k, _)| k.0 == gene).unwrap();
        if of == gene {
            return o.own.clone();
        }
        o.others.iter().find(|(g, _)| *g == of).unwrap().1.clone()
    }

    #[test]
    fn every_row_of_the_table_reads() {
        assert!(OVERLAPS.len() > 500, "{}", OVERLAPS.len());
        // One row for a gene and another: a second one would replace the
        // first, which lost an exon of CAST that only RefSeq has.
        let mut seen = std::collections::HashSet::new();
        for line in TABLE.lines().filter(|l| !l.starts_with('#')) {
            let key: Vec<&str> = line.split('\t').take(3).collect();
            assert!(seen.insert(key), "{line:.60}");
        }
        let cast = row("CAST", "CAST");
        assert!(
            cast.iter()
                .any(|&(s, e)| s <= 96_663_150 && 96_663_150 <= e)
        );
        for (k, o) in OVERLAPS.iter() {
            assert!(!o.own.is_empty() && !o.others.is_empty(), "{k:?}");
            for exons in std::iter::once(&o.own).chain(o.others.iter().map(|(_, e)| e)) {
                assert!(exons.iter().all(|(s, e)| s <= e), "{k:?}");
                assert!(exons.windows(2).all(|w| w[0].1 < w[1].0), "{k:?}");
            }
        }
    }

    /// ClinVar's own records: the position decides, not the names.
    #[test]
    fn the_position_says_which_gene_a_clinvar_record_is_in() {
        let fbxo11 = Place::Elsewhere(vec!["FBXO11"]);
        assert_eq!(
            at("MSH6", "MSH6,FBXO11", "chr2", 47_808_144, "C", "A"),
            fbxo11
        );
        assert_eq!(at("MSH6", "MSH6,FBXO11", "2", 47_808_144, "C", "A"), fbxo11);
        assert_eq!(
            at("FBXO11", "MSH6,FBXO11", "chr2", 47_808_144, "C", "A"),
            Place::Here
        );
        // Only a gene that GENEINFO names can take the hit.
        assert_eq!(
            at("MSH6", "MSH6", "chr2", 47_808_144, "C", "A"),
            Place::Here
        );
        assert_eq!(
            at("MSH6", "MSH6,LOC106721785", "chr2", 47_808_144, "C", "A"),
            Place::Here
        );
        // An antisense RNA, a neighbour and an uncharacterised gene.
        for (gene, listed, chrom, pos, r, a) in [
            ("TTN", "TTN,TTN-AS1", "chr2", 178_589_395, "C", "T"),
            ("GLA", "GLA,RPL36A-HNRNPH2", "chrX", 101_398_911, "G", "T"),
            ("ATM", "ATM,C11orf65", "chr11", 108_335_104, "G", "T"),
        ] {
            assert_eq!(at(gene, listed, chrom, pos, r, a), Place::Here, "{gene}");
        }
    }

    /// The last base of the splice site counts and the next one does not, on
    /// both sides of an FBXO11 exon in MSH6 that is not its last.
    #[test]
    fn the_splice_site_is_two_bases_on_each_side() {
        let (start, end) = row("MSH6", "FBXO11")[1];
        let own = row("MSH6", "MSH6");
        let snv = |pos| at("MSH6", "MSH6,FBXO11", "chr2", pos, "A", "G");
        for (last, next) in [(start, start - 1), (end, end + 1)] {
            for p in [last, next] {
                assert!(own.iter().all(|&(s, e)| p < s || p > e), "{p}");
            }
            assert_eq!(snv(last), Place::Elsewhere(vec!["FBXO11"]));
            assert_eq!(snv(next), Place::Here);
        }
        // The same margin on this gene's side.
        let (_, end) = *own.last().unwrap();
        assert_eq!(
            at("MSH6", "MSH6,FBXO11", "chr2", end, "A", "G"),
            Place::Here
        );
    }

    /// Every base of the change is read: a deletion that starts in FBXO11 and
    /// reaches the last coding exon of MSH6 is MSH6's too.
    #[test]
    fn the_whole_changed_span_is_read() {
        let (other, _) = row("MSH6", "FBXO11")[0];
        let own = row("MSH6", "MSH6")
            .into_iter()
            .rfind(|&(_, e)| e < other)
            .unwrap()
            .1;
        let deletion = |from: i128, to: i128| {
            let r = format!("C{}", "A".repeat(usize::try_from(to - from + 1).unwrap()));
            at("MSH6", "MSH6,FBXO11", "chr2", from - 1, &r, "C")
        };
        assert_eq!(changed(100, "CAG", "C"), (101, 102));
        assert_eq!(changed(100, "G", "GT"), (100, 101));
        assert_eq!(changed(100, "GTT", "GAT"), (101, 101));
        assert_eq!(changed(100, "AC", "GT"), (100, 101));
        // In a repeat too, and in soft-masked letters.
        assert_eq!(changed(100, "G", "GG"), (100, 101));
        assert_eq!(changed(100, "GG", "G"), (101, 101));
        assert_eq!(changed(100, "g", "GT"), (100, 101));
        assert_eq!(changed(100, "cag", "C"), (101, 102));
        assert_eq!(deletion(own + 1, other), Place::Elsewhere(vec!["FBXO11"]));
        let r = format!(
            "C{}",
            "AG".repeat(usize::try_from(other - own + 2).unwrap() / 2 + 1)
        );
        assert_eq!(
            at("MSH6", "MSH6,FBXO11", "chr2", own - 1, &r, "C"),
            Place::Both(vec!["FBXO11"])
        );
    }

    /// A base added between an exon's splice site and the base before it is a
    /// change of the exon, also when it repeats that base.
    #[test]
    fn an_insertion_at_the_border_of_an_exon_is_in_the_exon() {
        let ((gene, chrom), other, before) = OVERLAPS
            .iter()
            .find_map(|(k, o)| {
                let inside = |v: &Exons, p: i128| v.iter().any(|&(s, e)| s <= p && p <= e);
                o.others.iter().find_map(|(other, exons)| {
                    o.own
                        .iter()
                        .map(|&(s, _)| s - 1)
                        .find(|&p| inside(exons, p) && inside(exons, p - 1))
                        .map(|p| (*k, *other, p))
                })
            })
            .expect("an exon that starts inside another gene's");
        let listed = format!("{gene},{other}");
        let to = |r, a| at(gene, &listed, chrom, before, r, a);
        assert!(matches!(to("G", "A"), Place::Elsewhere(_)), "{gene}");
        for a in ["GT", "GG"] {
            assert_eq!(to("G", a), Place::Both(vec![other]), "{gene} {a}");
        }
    }

    /// PET100 is on neither list: the note of an STXBP2 hit in it says so.
    /// The variant is ClinVar's 1458646.
    #[test]
    fn a_gene_the_report_does_not_assess_is_named_as_such() {
        let info =
            "GENEINFO=STXBP2:6813|PET100:100131801;CLNSIG=Likely_pathogenic;CLNDN=not_provided";
        let r = [
            "chr19",
            "7629834",
            ".",
            "A",
            "T",
            ".",
            "PASS",
            info,
            "GT:GQ:DP",
            "0/1:60:35",
        ];
        let h = Hit::parse(&r.map(str::to_owned), Default::default()).unwrap();
        assert_eq!(
            h.verdict("STXBP2", |_| false),
            Verdict::Held(
                "ClinVar calls this variant likely pathogenic, but it lies in a coding exon or splice site of PET100 and in none of STXBP2, so it is not counted for STXBP2. This report does not assess PET100: ask a genetic counsellor what the variant means there"
                    .to_owned()
            )
        );
    }

    /// ClinVar's 4899701 lies in HRURF, and its condition names HR. A name of
    /// the other gene, alone or beside this one's, holds the hit.
    #[test]
    fn a_condition_that_names_the_gene_says_which_gene_is_meant() {
        let verdict = |conditions: &str| {
            let info =
                format!("GENEINFO=HR:55806|HRURF:120766137;CLNSIG=Pathogenic;CLNDN={conditions}");
            let r = [
                "chr8",
                "22130708",
                ".",
                "T",
                "A",
                ".",
                "PASS",
                &info,
                "GT:GQ:DP",
                "0/1:60:35",
            ];
            Hit::parse(&r.map(str::to_owned), Default::default())
                .unwrap()
                .verdict("HR", |_| false)
        };
        assert_eq!(verdict("HR-related_disorder"), Verdict::Counts(None));
        for c in [
            "not_provided",
            "HRURF-related_disorder",
            "HR-related_disorder|HRURF-related_disorder",
        ] {
            assert!(matches!(verdict(c), Verdict::Held(_)), "{c}");
        }
    }

    /// Two genes share the coding base (MYH11 and NDE1).
    #[test]
    fn a_base_in_both_genes_counts_and_names_the_other() {
        let shared = |gene: &str, other: &str| {
            let own = row(gene, gene);
            row(gene, other).into_iter().find_map(|(s, e)| {
                own.iter()
                    .find(|&&(a, b)| a <= e && s <= b)
                    .map(|&(a, _)| a.max(s))
            })
        };
        let pos = shared("MYH11", "NDE1").expect("a shared coding base");
        assert_eq!(
            at("MYH11", "MYH11,NDE1", "chr16", pos, "A", "G"),
            Place::Both(vec!["NDE1"])
        );
    }
}
