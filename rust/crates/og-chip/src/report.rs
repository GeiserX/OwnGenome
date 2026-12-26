//! `og chip report`: each protein change of a table gene on its MANE
//! transcript, with its class and status, and per gene the depth and the
//! read-support limit.
//!
//! Inputs, written by bcftools (`scripts/49-chip.sh`, `CHIP_ANNOTATE`):
//! - calls: `CHROM POS REF ALT FILTER BCSQ AD AF DP AS_FilterStatus
//!   OG_SPLIT`, one ALT per line, annotated by `bcftools csq --local-csq`
//!   (the last two columns may be missing, see [`allele_filter`]);
//! - depth: `CHROM POS DP` from `bcftools mpileup` over the BED; a base with
//!   no line has depth 0.
//!
//! Statuses, in the order they are tested:
//! - `high_fraction_hotspot`: a supported named hotspot at or above
//!   [`GERMLINE_VAF`] with PASS or only the `germline` filter, kept for
//!   review outside the CHIP count;
//! - `filtered`: FilterMutectCalls did not pass it, or did not pass this
//!   allele of a multi-allelic site ([`allele_filter`]);
//! - `low_support`: fewer than [`MIN_ALT_READS`] reads with the change;
//! - `likely_germline`: other changes above that cut (legacy status,
//!   an inherited variant and a large clone can have the same fraction);
//! - `low_vaf`: VAF under [`CHIP_MIN_VAF`], the 2% that defines CHIP, or
//!   under [`CHIP_MIN_VAF_MALE_X`] for a call on chrX outside the
//!   pseudoautosomal regions when `--sex` is male (one copy of chrX);
//! - `artifact_prone`: in the table's classes, but ASXL1 c.1934delG, or
//!   c.1934dupG under [`ASXL1_DUP_MIN_VAF`] ([`asxl1_slippage`]);
//! - `chip`: in the table's classes. The note says it is a possible finding,
//!   not a diagnosis, and adds a germline-fit sentence when its reads fit an
//!   inherited heterozygous variant ([`fits_inherited`]) or its VAF is
//!   [`GERMLINE_FIT_VAF`] or more, a weak-support sentence under
//!   [`WEAK_ALT_READS`] reads or [`WEAK_DEPTH`], and a ploidy sentence for a
//!   call on chrX outside the pseudoautosomal regions when no sex was given;
//! - `other_change`: a protein change outside them.
//!
//! A base counts once per gene, even when the depth file lists it twice.
//! Its depth goes into the mean of only the last gene of the BED that
//! covers it, as the Python's mean did, and into the per-base limit and
//! the shares of every gene that covers it, so a base two genes share is
//! read for both.
//!
//! Per gene, the limit comes from each coding base's own depth, not from
//! the mean ([`crate::binom::limit_over`]), so an exon the run did not read
//! raises the limit or leaves none. A hotspot-only gene (no truncating
//! change counted, and only named codons or changes counted: JAK2 V617F,
//! SRSF2 P95...) can only show a counted change at those codons, so its
//! limit, status and shares come from each hotspot codon's three bases
//! instead, and the worst hotspot decides ([`hotspot_only`]):
//! - `covered`: a limit exists, under [`GERMLINE_VAF`];
//! - `partly_covered`: some bases have [`MIN_ALT_READS`] reads, too few
//!   for any VAF under [`GERMLINE_VAF`] to reach the power over the gene
//!   (calls at or above that VAF are outside the CHIP count);
//! - `too_shallow`: no base has [`MIN_ALT_READS`] reads;
//! - `not_on_reference`: no coding base on the reference.
//!
//! A limit is written rounded up at the third decimal, so a clone at the
//! written VAF reaches the power. The stated limit of the run is the median
//! of the covered genes' written limits, the figure every reader of the
//! table takes, and the shares are counted at that same figure.
//! Each gene also gets the share of its assessed bases with
//! [`CALLABLE_DEPTH`] reads or more, and the share where a clone at the
//! stated limit shows its reads. Each gene with a named hotspot codon gets
//! the fewest reads over each hotspot codon's bases (`hotspot_depth`).
//!
//! The calls table differs from the Python's on purpose since issue #411:
//! the 2% floor, the notes of `chip` and `likely_germline` rows, and the
//! ASXL1 row of the table. The depth table and the summary line differ on
//! purpose since the per-base limit.

use crate::binom::{detection_limit_over, finite_mean, readable_at};
use crate::prepare::{attr, columns};
use crate::table::{
    Missense, Row, Truncating, digits, parse_missense, parse_truncating, read_table,
};
use crate::{CALLABLE_DEPTH, DETECT_POWER, Error, MIN_ALT_READS, each_line, int, write_atomic};
use indexmap::IndexMap;
use pycompat::fmt::fixed;
use pycompat::num::{parse_float, py_strip};
use std::collections::{BTreeSet, HashMap};

/// At or above this VAF a call is read as a possible inherited variant.
pub const GERMLINE_VAF: f64 = 0.35;
/// CHIP is defined from a VAF of 2% (Steensma et al. 2015, PMID 25931582):
/// a call under it is `low_vaf`, not counted.
pub const CHIP_MIN_VAF: f64 = 0.02;
/// For an X-linked change in a male, with one copy of chrX, the WHO fifth
/// edition puts CHIP at a VAF of 4% (Khoury et al. 2022, PMID 35732831):
/// the same 2% of cells as 2% VAF on two copies.
pub const CHIP_MIN_VAF_MALE_X: f64 = 0.04;
/// The note of a `chip` call on one-copy chrX when no sex was given.
const X_PLOIDY_NOTE: &str = "X-linked: sex not given, so the 2% VAF cut assumes two copies of chrX (in a male the cut is 4%)";

/// The sample's sex, as `--sex` gives it: `male`, `female`, or empty when
/// not known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    Unknown,
}

impl Sex {
    /// `male`, `female` or empty; any other value is an error.
    pub fn parse(s: &str) -> Result<Sex, Error> {
        match s {
            "male" => Ok(Sex::Male),
            "female" => Ok(Sex::Female),
            "" => Ok(Sex::Unknown),
            other => Err(Error(format!(
                "--sex must be male or female (or empty), got {}",
                og_filters::py_repr(other)
            ))),
        }
    }
}

/// True on chrX outside the pseudoautosomal regions, where a male has one
/// copy.
fn x_one_copy(chrom: &str, pos: i128) -> bool {
    chrom.strip_prefix("chr").unwrap_or(chrom) == "X"
        && u64::try_from(pos).is_ok_and(|p| og_io::one_copy(chrom.as_bytes(), p))
}
/// A `chip` call whose alt reads are this likely or more under an inherited
/// heterozygous variant (one-sided, `P(X <= alt)` with `X ~ Binomial(depth,
/// 0.5)`) gets the germline-fit note: 9 or 10 of 30 reads fit, 6 of 46 do
/// not.
pub const GERMLINE_FIT_P: f64 = 0.01;
/// From this VAF a `chip` call gets the germline-fit note at any depth.
/// Real inherited heterozygous variants spread wider than a binomial at
/// 50% (overdispersion, reference bias, indels and hard exons), so from
/// about 40x a germline variant read at 30% to 34% fails the binomial test.
pub const GERMLINE_FIT_VAF: f64 = 0.25;
/// What a `chip` row's note starts with: the step finds a possible clone,
/// it does not diagnose CHIP.
pub const CHIP_LABEL: &str = "possible clonal haematopoiesis (not a diagnosis)";
/// A `chip` call with fewer reads with the change than this, or a depth
/// under [`WEAK_DEPTH`], gets the weak-support note: in the curation of
/// Vlasschaert et al. 2023 (PMID 36652671), calls on 3 or 4 reads were
/// false more often (5-25% at 3 reads in PCR-free 40x genomes, more with
/// PCR), and that curation needed a depth of 20.
pub const WEAK_ALT_READS: i128 = 5;
/// See [`WEAK_ALT_READS`].
pub const WEAK_DEPTH: f64 = 20.0;

/// From this VAF ASXL1 c.1934dupG counts (Vlasschaert et al. 2023, PMID
/// 36652671): under it the calls were mostly sequencing artifacts.
pub const ASXL1_DUP_MIN_VAF: f64 = 0.10;

/// ASXL1's run of 8 G (c.1927-1934 of its MANE Select transcript
/// ENST00000375687, GRCh38 chr20:32,434,639-32,434,646) slips in PCR and
/// sequencing. One G more is c.1934dupG (p.G646Wfs*12), one G less
/// c.1934delG (p.G645Vfs*58), each left-aligned by `bcftools norm` onto the
/// A at 32,434,638. Vlasschaert et al. 2023 (PMID 36652671) found the
/// deletion an artifact at every VAF and the duplication real only from
/// [`ASXL1_DUP_MIN_VAF`]. Returns the change and the VAF it counts from
/// (`None`: never), or `None` for any other call.
pub fn asxl1_slippage(
    gene: &str,
    chrom: &str,
    pos: &str,
    r: &str,
    a: &str,
) -> Option<(&'static str, Option<f64>)> {
    if gene != "ASXL1" || !matches!(chrom, "chr20" | "20") || pos != "32434638" {
        return None;
    }
    match (r, a) {
        ("A", "AG") => Some(("c.1934dupG (p.G646Wfs*12)", Some(ASXL1_DUP_MIN_VAF))),
        ("AG", "A") => Some(("c.1934delG (p.G645Vfs*58)", None)),
        _ => None,
    }
}

/// SRSF2 c.284_307del (p.P95_R102del), the recurrent in-frame deletion of
/// the P95 hotspot (Yoshida et al. 2011, PMID 21909114). It removes GRCh38
/// chr17:76,736,854-76,736,877 (the gene is on the minus strand), and
/// `bcftools norm` left-aligns it to this allele. It counts in the P95
/// class when the table counts that hotspot. Only this exact allele: other
/// deletions near P95 are not curated here.
pub fn srsf2_p95_del(gene: &str, chrom: &str, pos: &str, r: &str, a: &str) -> bool {
    gene == "SRSF2"
        && matches!(chrom, "chr17" | "17")
        && pos == "76736853"
        && r == "CGGCGGCTGTGGTGTGAGTCCGGGG"
        && a == "C"
}

/// `P(X <= alt)` for `X ~ Binomial(depth, 0.5)`, summed in log space so a
/// deep base neither overflows nor underflows. 1 when `alt >= depth`.
pub fn het_lower_tail(alt: u64, depth: u64) -> f64 {
    if alt >= depth {
        return 1.0;
    }
    let n = depth as f64;
    // ln P(X = i), from ln P(X = 0) = n ln(1/2) by the ratio (n - i) / (i + 1).
    let mut l = n * 0.5f64.ln();
    let mut logs = Vec::with_capacity(alt as usize + 1);
    for i in 0..=alt {
        logs.push(l);
        l += ((n - i as f64) / (i as f64 + 1.0)).ln();
    }
    let top = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let sum: f64 = logs.iter().map(|x| (x - top).exp()).sum();
    (top + sum.ln()).exp().min(1.0)
}

/// Whether `alt` of `depth` reads fit an inherited heterozygous variant:
/// [`het_lower_tail`] at [`GERMLINE_FIT_P`] or more.
pub fn fits_inherited(alt: u64, depth: u64) -> bool {
    depth > 0 && het_lower_tail(alt, depth) >= GERMLINE_FIT_P
}

/// The calls table's columns.
pub const OUT_COLUMNS: [&str; 15] = [
    "gene",
    "chrom",
    "pos",
    "ref",
    "alt",
    "consequence",
    "protein_change",
    "exon",
    "vaf",
    "alt_reads",
    "depth",
    "filter",
    "status",
    "class",
    "note",
];
/// The depth table's columns. The last three came after the first release
/// of the table, so a reader of the first seven still reads it.
pub const DEPTH_COLUMNS: [&str; 10] = [
    "gene",
    "transcript",
    "chrom",
    "coding_bases",
    "mean_depth",
    "detection_limit_vaf",
    "status",
    "callable_fraction",
    "assessable_fraction",
    "hotspot_depth",
];
/// The depth table's last column when the runner says which filters
/// Mutect2 had: the same on every row, `none` or a comma list of
/// [`FILTERS`]. A table without it does not say.
pub const FILTERS_COLUMN: &str = "filters";
/// gnomAD's germline resource, a panel of normals, the contamination
/// estimate.
pub const FILTERS: [&str; 3] = ["gnomad", "pon", "contamination"];

/// `--filters` checked: `none`, or a comma list of [`FILTERS`].
fn checked_filters(value: &str) -> Result<&str, Error> {
    if value == "none" || value.split(',').all(|f| FILTERS.contains(&f)) {
        return Ok(value);
    }
    Err(Error(format!(
        "--filters {value:?}: give none or a comma list of {}",
        FILTERS.join(", ")
    )))
}

const TRUNCATING: [&str; 4] = [
    "frameshift",
    "stop_gained",
    "splice_donor",
    "splice_acceptor",
];
const PROTEIN: [&str; 11] = [
    "frameshift",
    "stop_gained",
    "splice_donor",
    "splice_acceptor",
    "missense",
    "inframe_deletion",
    "inframe_insertion",
    "inframe_altering",
    "start_lost",
    "stop_lost",
    "feature_elongation",
];

/// A gene's MANE transcript, from prepare's GFF3.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct GeneModel {
    pub tx: String,
    pub chrom: String,
    pub strand: String,
    /// `(start, end, rank)`, in file order.
    pub exons: Vec<(i128, i128, i128)>,
    /// The coding parts `(start, end)`, in file order.
    pub cds: Vec<(i128, i128)>,
}

impl GeneModel {
    /// The three bases of codon `n` (1-based), in transcript order: the
    /// coding parts are read 5' to 3' on the transcript's strand, from a
    /// first codon that starts at the first coding base (MANE Select
    /// transcripts start with a whole codon). `None` when the coding
    /// sequence has no codon `n`.
    pub fn codon_bases(&self, n: i128) -> Option<[i128; 3]> {
        if n < 1 {
            return None;
        }
        let minus = self.strand == "-";
        let mut parts: Vec<(i128, i128)> =
            self.cds.iter().copied().filter(|(s, e)| s <= e).collect();
        parts.sort_unstable();
        if minus {
            parts.reverse();
        }
        let mut out = [0i128; 3];
        for (k, slot) in out.iter_mut().enumerate() {
            // A codon number too large to place (a custom rule) has no bases.
            let mut rest = (n - 1).checked_mul(3)?.checked_add(k as i128)?;
            let mut at = None;
            for &(s, e) in &parts {
                let len = e - s + 1;
                if rest < len {
                    at = Some(if minus { e - rest } else { s + rest });
                    break;
                }
                rest -= len;
            }
            *slot = at?;
        }
        Some(out)
    }

    /// The rank of the exon holding `pos`, or of the nearest one (a splice
    /// site sits in the intron); 0 without exons.
    pub fn exon_of(&self, pos: i128) -> i128 {
        let mut best: Option<(i128, i128)> = None;
        for &(s, e, rank) in &self.exons {
            let d = if s <= pos && pos <= e {
                0
            } else {
                (pos - s).abs().min((pos - e).abs())
            };
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, rank));
            }
        }
        best.map_or(0, |b| b.1)
    }
}

/// Gene symbol -> its transcript, in the GFF3's order.
pub fn read_gff(path: &str) -> Result<IndexMap<String, GeneModel>, Error> {
    let mut out: IndexMap<String, GeneModel> = IndexMap::new();
    let mut tx_gene: HashMap<String, String> = HashMap::new();
    each_line(path, |ln| {
        if ln.starts_with('#') {
            return Ok(());
        }
        let Some(f) = columns(ln.strip_suffix('\n').unwrap_or(ln)) else {
            return Ok(());
        };
        let c9 = f[8];
        let parent = attr(c9, "Parent").unwrap_or("");
        if f[2] == "gene" {
            tx_gene.insert(
                attr(c9, "ID").unwrap_or("").to_owned(),
                attr(c9, "Name").unwrap_or("").to_owned(),
            );
        } else if let Some(g) = tx_gene.get(parent)
            && let Some(tid) = attr(c9, "transcript_id")
        {
            let g = g.clone();
            out.insert(
                g.clone(),
                GeneModel {
                    tx: tid.to_owned(),
                    chrom: f[0].to_owned(),
                    strand: f[6].to_owned(),
                    exons: Vec::new(),
                    cds: Vec::new(),
                },
            );
            tx_gene.insert(format!("transcript:{tid}"), g);
        } else if f[2] == "CDS"
            && parent.starts_with("transcript:")
            && let Some(g) = tx_gene.get(parent)
            && !g.is_empty()
        {
            let part = (int(f[3], path)?, int(f[4], path)?);
            if let Some(m) = out.get_mut(g) {
                m.cds.push(part);
            }
        } else if f[2] == "exon"
            && parent.starts_with("transcript:")
            && let Some(g) = tx_gene.get(parent)
            && !g.is_empty()
        {
            let rank = match attr(c9, "rank") {
                Some(r) => int(r, path)?,
                None => 0,
            };
            let exon = (int(f[3], path)?, int(f[4], path)?, rank);
            if let Some(m) = out.get_mut(g) {
                m.exons.push(exon);
            }
        }
        Ok(())
    })?;
    Ok(out)
}

/// What BCSQ says of one transcript.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Bcsq {
    pub csq: Vec<String>,
    /// `R882H`, `Q1200fs`, or the raw field when it does not parse.
    pub change: String,
    pub codon: i128,
    pub ref_aa: String,
    pub alt_aa: String,
}

/// `[A-Z*]*` from the start of `s`: its length.
fn residues(s: &[u8]) -> usize {
    s.iter()
        .take_while(|c| c.is_ascii_uppercase() || **c == b'*')
        .count()
}

fn digit_run(s: &[u8]) -> usize {
    s.iter().take_while(|c| c.is_ascii_digit()).count()
}

/// `(\d+)([A-Z*]*)(?:\.\.\d+[A-Z*]*)?>(\d+)?([A-Z*]*)` at the start of the
/// amino-acid field: codon digits, the reference residues and the new ones.
fn parse_aa(aa: &str) -> Option<(&str, &str, &str)> {
    let b = aa.as_bytes();
    let n = digit_run(b);
    if n == 0 {
        return None;
    }
    let r = residues(&b[n..]);
    let mut i = n + r;
    if b[i..].starts_with(b"..") {
        let d = digit_run(&b[i + 2..]);
        if d == 0 {
            return None;
        }
        i += 2 + d;
        i += residues(&b[i..]);
    }
    if b.get(i) != Some(&b'>') {
        return None;
    }
    i += 1;
    i += digit_run(&b[i..]);
    let a = residues(&b[i..]);
    Some((&aa[..n], &aa[n..n + r], &aa[i..i + a]))
}

/// The consequences and protein change of transcript `tx` in a BCSQ field
/// (`missense|DNMT3A|ENST00000321117|protein_coding|-|882R>882H|25234373C>T`
/// -> `missense`, `R882H`). A frameshift reads `R882fs`; a change of several
/// residues keeps the first one. A consequence marked downstream of a stop
/// (a leading `*`) or a compound pointer (`@`) is skipped.
pub fn parse_bcsq(field: &str, tx: &str) -> Bcsq {
    for entry in field.split(',') {
        let p: Vec<&str> = entry.split('|').collect();
        if p.len() < 3
            || p[2].split('.').next() != Some(tx)
            || entry.starts_with('@')
            || entry.starts_with('*')
        {
            continue;
        }
        let csq: Vec<String> = p[0].split('&').map(str::to_owned).collect();
        let aa = p.get(5).copied().unwrap_or("");
        return match parse_aa(aa) {
            Some((num, refs, alts)) => {
                let ref_aa = refs.get(..1).unwrap_or("").to_owned();
                let alt_aa = if refs.len() == 1 {
                    alts.to_owned()
                } else {
                    String::new()
                };
                let change = if csq.iter().any(|c| c == "frameshift") {
                    format!("{ref_aa}{num}fs")
                } else {
                    format!("{ref_aa}{num}{alt_aa}")
                };
                Bcsq {
                    csq,
                    change,
                    codon: digits(num).unwrap_or(0),
                    ref_aa,
                    alt_aa,
                }
            }
            None => Bcsq {
                csq,
                change: aa.to_owned(),
                ..Bcsq::default()
            },
        };
    }
    Bcsq::default()
}

/// The class a change belongs to (`""` when none), why, and the matched
/// missense rule. Only codon and exact-change rules name hotspots, so they
/// win over a broad rule wherever the table lists them.
pub fn in_class(
    row: &Row,
    b: &Bcsq,
    exon: i128,
    nexons: usize,
) -> (&'static str, String, Option<Missense>) {
    let trunc = parse_truncating(&row.truncating).unwrap_or(Truncating::None);
    let mut hit: Vec<&str> = TRUNCATING
        .iter()
        .copied()
        .filter(|t| b.csq.iter().any(|c| c == t))
        .collect();
    hit.sort_unstable();
    if let Some(first) = hit.first() {
        let (class, why) = match trunc {
            Truncating::All => ("truncating", (*first).to_owned()),
            Truncating::Exons(a, z) if a <= exon && exon <= z => {
                ("truncating", format!("{first} in exon {exon}"))
            }
            Truncating::Exons(a, z) => (
                "",
                format!(
                    "truncating, but in exon {exon} of {nexons} (the table counts exons {a}-{z})"
                ),
            ),
            Truncating::None => (
                "",
                "truncating changes of this gene are not counted".to_owned(),
            ),
        };
        return (class, why, None);
    }
    if b.csq.iter().any(|c| c == "missense") {
        let one = |s: &str| s.as_bytes().first().copied();
        let mut broad = None;
        for rule in parse_missense(&row.missense).unwrap_or_default() {
            let why = match rule {
                Missense::All => "missense".to_owned(),
                Missense::Range(a, z) if a <= b.codon && b.codon <= z => {
                    format!("missense in codons {a}-{z}")
                }
                Missense::Exons(a, z) if a <= exon && exon <= z => {
                    format!("missense in exon {exon}")
                }
                Missense::Codon(r, n)
                    if b.codon == n && b.ref_aa.len() == 1 && one(&b.ref_aa) == Some(r) =>
                {
                    format!("hotspot {}{n}", r as char)
                }
                Missense::Change(r, n, a)
                    if b.codon == n
                        && b.ref_aa.len() == 1
                        && one(&b.ref_aa) == Some(r)
                        && b.alt_aa.len() == 1
                        && one(&b.alt_aa) == Some(a) =>
                {
                    format!("{}{n}{}", r as char, a as char)
                }
                _ => continue,
            };
            let hit = ("missense", why, Some(rule));
            if matches!(rule, Missense::Codon(..) | Missense::Change(..)) {
                return hit;
            }
            broad.get_or_insert(hit);
        }
        if let Some(hit) = broad {
            return hit;
        }
        return (
            "",
            "a missense change outside the table's hotspots".to_owned(),
            None,
        );
    }
    (
        "",
        "a protein change outside the table's classes".to_owned(),
        None,
    )
}

fn num(x: &str) -> Option<f64> {
    parse_float(x).ok()
}

/// `int(x)` of a float: truncated; a value that is not finite is an error.
fn float_int(x: f64, what: &str) -> Result<i128, Error> {
    if x.is_finite() {
        Ok(x.trunc() as i128)
    } else {
        Err(Error(format!(
            "{what} {} is not a number of reads",
            pycompat::fmt::repr(x)
        )))
    }
}

/// The FILTER of one allele of a call. FilterMutectCalls passes a
/// multi-allelic site when any one of its alleles passes, and writes each
/// allele's own result in `INFO/AS_FilterStatus`: `|` between alleles, `,`
/// between the filters of one allele, `SITE` for an allele that failed no
/// allele filter. Step 49 splits the site into one line per allele (`bcftools
/// norm -m -any`), so every line carries the site's PASS; `--old-rec-tag
/// OG_SPLIT` writes five `|` fields (`CHROM|POS|REF|ALT|INDEX`) on split
/// multi-allelic records, and four `|` fields (`CHROM|POS|REF|ALT`, no allele
/// index) when `bcftools norm` realigns an unsplit biallelic record. A passing
/// site gives an allele its own entry: `SITE` keeps the site's FILTER, a filter
/// list replaces it, and an allele whose entry cannot be found (no index on a
/// split site, a malformed tag, or an index past the list) reads as not passed.
/// An entry that is neither (`PASS`, or a list with an empty, `.`, `PASS` or
/// `SITE` item) reads `allele_status_unknown:<entry>`: not passed, the entry
/// kept. A split line without the status reads as not passed too: its site's
/// PASS may come from the other allele. A line that was not split and has no
/// status (a calls table of nine columns, or a VCF without the field) keeps the
/// site's FILTER.
pub fn allele_filter(flt: &str, as_status: &str, split: &str) -> String {
    let missing = |v: &str| v.is_empty() || v == ".";
    // A germline-only site can qualify for separate review. Check for
    // additional failures on this allele before treating it as such.
    if !matches!(flt, "PASS" | "." | "germline") {
        return flt.to_owned();
    }
    let parts: Vec<&str> = split.split('|').collect();
    let valid_pos = |p: &str| p.parse::<u64>().is_ok_and(|n| n > 0);
    // bcftools norm --old-rec-tag writes CHROM|POS|REF|ALT (4 fields, no allele
    // index) when it realigns an unsplit biallelic record, and appends |INDEX
    // (5 fields) when it splits a multi-allelic record.
    let unsplit = missing(split)
        || matches!(
            parts.as_slice(),
            [chrom, pos, ref_, alt]
                if !chrom.is_empty()
                    && valid_pos(pos)
                    && !ref_.is_empty()
                    && !alt.is_empty()
                    && !alt.contains(',')
        );
    if missing(as_status) {
        return if unsplit {
            flt.to_owned()
        } else {
            "allele_status_unknown".to_owned()
        };
    }
    let entries: Vec<&str> = as_status.split('|').collect();
    let index = if unsplit {
        (entries.len() == 1).then_some(1)
    } else if let [chrom, pos, ref_, alt, idx] = parts.as_slice()
        && !chrom.is_empty()
        && valid_pos(pos)
        && !ref_.is_empty()
        && !alt.is_empty()
    {
        idx.parse::<usize>().ok()
    } else {
        None
    };
    match index
        .and_then(|i| i.checked_sub(1))
        .and_then(|i| entries.get(i))
    {
        Some(&"SITE") => flt.to_owned(),
        Some(e) if !e.is_empty() && *e != "." => {
            // Only SITE passes an allele. An entry that is not a list of
            // filters (PASS, or an empty or "." item) is kept as evidence
            // but does not pass.
            let list: Vec<&str> = e.split(',').collect();
            if list
                .iter()
                .any(|f| f.is_empty() || matches!(*f, "." | "PASS" | "SITE"))
            {
                format!("allele_status_unknown:{e}")
            } else if flt == "germline" && !list.contains(&"germline") {
                format!("germline;{}", list.join(";"))
            } else {
                list.join(";")
            }
        }
        _ => "allele_status_unknown".to_owned(),
    }
}

/// Distinct from a counted CHIP call and from other high-fraction changes.
pub const HIGH_FRACTION_HOTSPOT: &str = "high_fraction_hotspot";

/// One row of the calls table, in [`OUT_COLUMNS`] order.
pub type OutRow = [String; 15];

/// The rows of the calls (`CHROM POS REF ALT FILTER BCSQ AD AF DP`, then
/// optionally `AS_FilterStatus OG_SPLIT`), in input order: one per call that
/// changes a protein of a table gene.
pub fn classify(
    calls: &[Vec<String>],
    table: &[Row],
    genes: &IndexMap<String, GeneModel>,
    path: &str,
    sex: Sex,
) -> Result<Vec<OutRow>, Error> {
    let rows: HashMap<&str, &Row> = table.iter().map(|r| (r.gene.as_str(), r)).collect();
    let mut out = Vec::new();
    for c in calls {
        let field = |i: usize| c.get(i).map_or("", String::as_str);
        let (chrom, pos, ad, af, dp) = (field(0), field(1), field(6), field(7), field(8));
        let flt = allele_filter(field(4), field(9), field(10));
        let flt = flt.as_str();
        for (g, info) in genes {
            let Some(row) = rows.get(g.as_str()) else {
                continue;
            };
            if info.chrom != chrom {
                continue;
            }
            let b = parse_bcsq(field(5), &info.tx);
            if !b.csq.iter().any(|c| PROTEIN.contains(&c.as_str())) {
                continue;
            }
            let at = int(pos, path)?;
            let exon = info.exon_of(at);
            let x_linked = x_one_copy(chrom, at);
            let (min_vaf, cut) = if x_linked && sex == Sex::Male {
                (
                    CHIP_MIN_VAF_MALE_X,
                    "the 4% VAF that defines CHIP for an X-linked change in a male (one copy of chrX)",
                )
            } else {
                (CHIP_MIN_VAF, "the 2% VAF that defines CHIP")
            };
            let (cls, why, rule) = match in_class(row, &b, exon, info.exons.len()) {
                ("", _, _)
                    if srsf2_p95_del(g, chrom, pos, field(2), field(3))
                        && parse_missense(&row.missense)
                            .unwrap_or_default()
                            .contains(&Missense::Codon(b'P', 95)) =>
                {
                    (
                        "inframe_deletion",
                        "P95_R102del, the in-frame deletion at hotspot P95".to_owned(),
                        None,
                    )
                }
                other => other,
            };
            let ads: Vec<Option<f64>> = if ad.is_empty() || ad == "." {
                Vec::new()
            } else {
                ad.split(',').map(num).collect()
            };
            let alt_reads = match ads.get(1) {
                Some(Some(x)) => float_int(*x, "AD")?,
                _ => 0,
            };
            let mut depth = num(dp);
            if depth.is_none() && !ads.is_empty() && ads.iter().all(Option::is_some) {
                depth = Some(pycompat::num::sum(ads.iter().flatten().copied()));
            }
            let mut vaf = if af.is_empty() || af == "." {
                None
            } else {
                match num(af.split(',').next().unwrap_or("")) {
                    Some(v) if !v.is_finite() => {
                        return Err(Error(format!(
                            "{path}: AF {} is not a finite number",
                            pycompat::fmt::repr(v)
                        )));
                    }
                    other => other,
                }
            };
            if vaf.is_none()
                && let Some(d) = depth
                && d != 0.0
            {
                vaf = Some(alt_reads as f64 / d);
            }
            // The only in-frame deletion admitted above has an exact allele.
            // A germline filter alone permits review, never a counted call.
            let named = cls == "inframe_deletion"
                || (matches!(rule, Some(Missense::Change(..) | Missense::Codon(..)))
                    && b.alt_aa.len() == 1);
            let review = matches!(flt, "PASS" | "germline")
                && named
                && alt_reads >= WEAK_ALT_READS
                && depth.is_some_and(|d| d.is_finite() && d >= WEAK_DEPTH && d >= alt_reads as f64)
                && vaf.is_some_and(|v| (GERMLINE_VAF..=1.0).contains(&v));
            let (status, note) = if review {
                (
                    HIGH_FRACTION_HOTSPOT,
                    format!(
                        "{why}, origin unresolved (inherited vs acquired blood clone). Review separately with a clinician."
                    ),
                )
            } else if flt != "PASS" && flt != "." {
                ("filtered", format!("FilterMutectCalls: {flt}"))
            } else if alt_reads < i128::from(MIN_ALT_READS) {
                (
                    "low_support",
                    format!("{alt_reads} reads with the change, under {MIN_ALT_READS}"),
                )
            } else if let Some(v) = vaf.filter(|v| *v >= GERMLINE_VAF) {
                (
                    "likely_germline",
                    format!(
                        "VAF {}: at or above the 35% cut, where an inherited variant (near 50% or 100%) and a large clone look the same without a matched normal sample; not counted",
                        fixed(v, 2)
                    ),
                )
            } else if let Some(v) = vaf.filter(|v| *v < min_vaf) {
                (
                    "low_vaf",
                    format!("VAF {}: under {cut}, not counted", fixed(v, 3)),
                )
            } else if let Some((name, from)) = asxl1_slippage(g, chrom, pos, field(2), field(3))
                .filter(|(_, from)| {
                    !cls.is_empty() && from.is_none_or(|m| vaf.is_none_or(|v| v < m))
                })
            {
                let at = match from {
                    Some(m) => format!("under {}% VAF it", fixed(m * 100.0, 0)),
                    None => "it".to_owned(),
                };
                (
                    "artifact_prone",
                    format!(
                        "{name} in ASXL1's run of 8 G: {at} is mostly a PCR or sequencing artifact (Vlasschaert et al. 2023); not counted, a clinical test can confirm it"
                    ),
                )
            } else if !cls.is_empty() {
                let mut note = format!("{CHIP_LABEL}: {why}");
                // The reads the table shows: alt_reads of the depth column.
                if let Some(d) = depth.filter(|d| d.is_finite() && *d >= 1.0)
                    && alt_reads >= 0
                    && (fits_inherited(alt_reads as u64, d as u64)
                        || vaf.is_some_and(|v| v >= GERMLINE_FIT_VAF))
                {
                    note.push_str(&format!(
                        "; {alt_reads} of {} reads also fit an inherited heterozygous variant",
                        d as u64
                    ));
                }
                let shallow = depth.is_none_or(|d| d.is_nan() || d < WEAK_DEPTH);
                if alt_reads < WEAK_ALT_READS || shallow {
                    let at = match depth.filter(|d| d.is_finite()) {
                        Some(d) => format!(" at {}x", d as u64),
                        None => String::new(),
                    };
                    note.push_str(&format!(
                        "; weak support, {alt_reads} reads with the change{at}: calls with fewer than {WEAK_ALT_READS} reads or under {}x are more often sequencing artifacts; a targeted deep test can confirm it",
                        WEAK_DEPTH as u64
                    ));
                }
                if x_linked && sex == Sex::Unknown {
                    note.push_str(&format!("; {X_PLOIDY_NOTE}"));
                }
                ("chip", note)
            } else {
                ("other_change", why)
            };
            let depth = match depth {
                Some(d) => float_int(d, "DP")?.to_string(),
                None => String::new(),
            };
            out.push([
                g.clone(),
                chrom.to_owned(),
                pos.to_owned(),
                field(2).to_owned(),
                field(3).to_owned(),
                b.csq.join("&"),
                b.change,
                exon.to_string(),
                vaf.map_or(String::new(), |v| fixed(v, 3)),
                alt_reads.to_string(),
                depth,
                flt.to_owned(),
                status.to_owned(),
                cls.to_owned(),
                note,
            ]);
            break;
        }
    }
    Ok(out)
}

/// The bases of one contig the BED covers, cut where the set of covering
/// rows changes: `(first, last + 1, owner, genes)`, 1-based, ascending and
/// disjoint, where `owner` is the gene whose mean counts the base and
/// `genes` every gene that covers it, with a flag per base for "its depth
/// was counted".
struct Segments {
    segs: Vec<(i128, i128, usize, Vec<usize>)>,
    counted: Vec<Vec<bool>>,
}

impl Segments {
    /// `rows`: `(first, last + 1, gene index, order)`; where rows overlap,
    /// the one with the highest order owns the base.
    fn new(mut rows: Vec<(i128, i128, usize, usize)>) -> Segments {
        rows.retain(|r| r.0 < r.1);
        let mut cuts: Vec<i128> = rows.iter().flat_map(|r| [r.0, r.1]).collect();
        cuts.sort_unstable();
        cuts.dedup();
        let mut starts = rows.clone();
        starts.sort_by_key(|r| r.0);
        let mut ends = rows;
        ends.sort_by_key(|r| r.1);
        let (mut si, mut ei) = (0, 0);
        let mut active: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut segs = Vec::new();
        for w in cuts.windows(2) {
            let (lo, hi) = (w[0], w[1]);
            while ei < ends.len() && ends[ei].1 <= lo {
                active.remove(&(ends[ei].3, ends[ei].2));
                ei += 1;
            }
            while si < starts.len() && starts[si].0 <= lo {
                active.insert((starts[si].3, starts[si].2));
                si += 1;
            }
            if let Some(&(_, owner)) = active.last() {
                let mut genes: Vec<usize> = active.iter().map(|&(_, g)| g).collect();
                genes.sort_unstable();
                genes.dedup();
                segs.push((lo, hi, owner, genes));
            }
        }
        let counted = segs
            .iter()
            .map(|s| vec![false; (s.1 - s.0) as usize])
            .collect();
        Segments { segs, counted }
    }

    /// The owner of `pos`, every gene that covers it, and its counted flag.
    fn at(&mut self, pos: i128) -> Option<(usize, &[usize], &mut bool)> {
        let i = self.segs.partition_point(|s| s.1 <= pos);
        let (lo, hi, owner, genes) = self.segs.get(i)?;
        if pos < *lo || pos >= *hi {
            return None;
        }
        Some((*owner, genes, &mut self.counted[i][(pos - lo) as usize]))
    }
}

/// Bases covered by half-open `(start, end)` rows.
fn bases(mut rows: Vec<(i128, i128)>) -> i128 {
    rows.retain(|r| r.0 < r.1);
    rows.sort_unstable();
    let (mut total, mut cur): (i128, Option<(i128, i128)>) = (0, None);
    for (s, e) in rows {
        match cur {
            Some((cs, ce)) if s <= ce => cur = Some((cs, ce.max(e))),
            Some((cs, ce)) => {
                total += ce - cs;
                cur = Some((s, e));
            }
            None => cur = Some((s, e)),
        }
    }
    total + cur.map_or(0, |(s, e)| e - s)
}

/// One row of the depth table, in [`DEPTH_COLUMNS`] order.
pub type DepthRow = [String; 10];

/// What one gene's assessed bases hold, for its depth row: its coding
/// bases, or the bases of its hotspot codons for a [`hotspot_only`] gene.
struct GeneDepth {
    /// Coding bases on the reference.
    n: u64,
    mean: f64,
    /// Bases the limit, status and shares are over.
    assessed: u64,
    /// `(depth, bases)` of those bases, the unread bases at depth 0.
    depths: Vec<(u64, u64)>,
    limit: Option<f64>,
    status: &'static str,
}

impl GeneDepth {
    /// The share of the assessed bases where `keep` holds for the depth.
    fn share(&self, keep: impl Fn(u64) -> bool) -> String {
        let k: u64 = self
            .depths
            .iter()
            .filter(|&&(d, _)| keep(d))
            .map(|&(_, b)| b)
            .sum();
        fixed(k as f64 / self.assessed as f64, 3)
    }
}

/// The status of bases with these depths and this limit: `covered` with a
/// limit, `partly_covered` when some base has [`MIN_ALT_READS`] reads,
/// else `too_shallow`.
/// The limit over `depths`, or none when it is at the germline cut or
/// above: a call at that VAF is never counted.
fn countable_limit(depths: &[(u64, u64)]) -> Option<f64> {
    detection_limit_over(depths).filter(|&l| written_limit(l) < GERMLINE_VAF)
}

fn status_of(depths: &[(u64, u64)], limit: Option<f64>) -> &'static str {
    if limit.is_some() {
        "covered"
    } else if depths
        .iter()
        .any(|&(d, b)| b > 0 && d >= u64::from(MIN_ALT_READS))
    {
        "partly_covered"
    } else {
        "too_shallow"
    }
}

/// A depth as whole reads: a fraction is cut, a negative or `nan` is 0.
fn reads(d: f64) -> u64 {
    // `as` truncates, saturates and turns NaN into 0.
    d as u64
}

/// `(depth, bases)` of a list of depths, ascending.
fn histogram(depths: impl IntoIterator<Item = u64>) -> Vec<(u64, u64)> {
    let mut h: HashMap<u64, u64> = HashMap::new();
    for d in depths {
        *h.entry(d).or_default() += 1;
    }
    let mut out: Vec<(u64, u64)> = h.into_iter().collect();
    out.sort_unstable();
    out
}

/// A gene's named hotspots: the codon rules (`R882`) and exact changes
/// (`V617F`) of its missense column, as written, with their codon.
pub fn hotspots(row: &Row) -> Vec<(String, i128)> {
    parse_missense(&row.missense)
        .unwrap_or_default()
        .into_iter()
        .filter_map(|m| match m {
            Missense::Codon(r, n) => Some((format!("{}{n}", r as char), n)),
            Missense::Change(r, n, a) => Some((format!("{}{n}{}", r as char, a as char), n)),
            _ => None,
        })
        .collect()
}

/// Whether a counted change of the gene can only sit at its named hotspot
/// codons: no truncating change counts, and every missense rule is a codon
/// or an exact change. Its depth row is then read at those codons only.
pub fn hotspot_only(row: &Row) -> bool {
    let rules = parse_missense(&row.missense).unwrap_or_default();
    parse_truncating(&row.truncating) == Some(Truncating::None)
        && !rules.is_empty()
        && rules
            .iter()
            .all(|m| matches!(m, Missense::Codon(..) | Missense::Change(..)))
}

/// One row per table gene: its coding bases on the reference, the mean
/// depth over them, the read-support limit from each base's depth, its
/// status, the shares of its bases at [`CALLABLE_DEPTH`] reads and at the
/// stated limit of the run, and the fewest reads at each named hotspot
/// codon. A [`hotspot_only`] gene's limit, status and shares are those of
/// its hotspot codons' bases: each hotspot gets its own limit, the gene's
/// limit is the highest of them, none when one has none, and its status is
/// the worst of theirs. A hotspot the coding sequence does not hold counts
/// as three unread bases and reads `-`.
pub fn depth_rows(
    table: &[Row],
    genes: &IndexMap<String, GeneModel>,
    bed: &str,
    depth: &str,
) -> Result<Vec<DepthRow>, Error> {
    // Gene -> its BED rows (contig, start, end), genes in first-seen order.
    let mut regions: IndexMap<String, Vec<(String, i128, i128)>> = IndexMap::new();
    each_line(bed, |ln| {
        let f: Vec<&str> = ln.strip_suffix('\n').unwrap_or(ln).split('\t').collect();
        if f.len() >= 4 {
            let row = (f[0].to_owned(), int(f[1], bed)?, int(f[2], bed)?);
            regions.entry(f[3].to_owned()).or_default().push(row);
        }
        Ok(())
    })?;
    // Per contig, who covers each base, and who owns it for the mean: the
    // last assignment in gene order, then row order, as the Python's
    // position dictionary kept it.
    let mut by_chrom: HashMap<&str, Vec<(i128, i128, usize, usize)>> = HashMap::new();
    let mut order = 0;
    for (gi, rows) in regions.values().enumerate() {
        for (c, s, e) in rows {
            by_chrom
                .entry(c)
                .or_default()
                .push((s + 1, e + 1, gi, order));
            order += 1;
        }
    }
    let mut owner: HashMap<String, Segments> = by_chrom
        .into_iter()
        .map(|(c, rows)| (c.to_owned(), Segments::new(rows)))
        .collect();
    // Per table gene, its hotspots and their bases on its transcript.
    let spots: Vec<Vec<(String, Option<[i128; 3]>)>> = table
        .iter()
        .map(|r| {
            let model = genes.get(r.gene.as_str());
            hotspots(r)
                .into_iter()
                .map(|(label, n)| (label, model.and_then(|m| m.codon_bases(n))))
                .collect()
        })
        .collect();
    // Contig -> hotspot base -> its depth, once read.
    let mut at_spot: HashMap<String, HashMap<i128, u64>> = HashMap::new();
    for (r, list) in table.iter().zip(&spots) {
        let Some(m) = genes.get(r.gene.as_str()) else {
            continue;
        };
        for p in list.iter().filter_map(|(_, b)| *b).flatten() {
            at_spot.entry(m.chrom.clone()).or_default().insert(p, 0);
        }
    }
    let names: Vec<&str> = regions.keys().map(String::as_str).collect();
    let mut total = vec![0.0f64; regions.len()];
    let mut hist: Vec<HashMap<u64, u64>> = vec![HashMap::new(); regions.len()];
    each_line(depth, |ln| {
        let f: Vec<&str> = ln.strip_suffix('\n').unwrap_or(ln).split('\t').collect();
        if f.len() < 3 {
            return Ok(());
        }
        let pos = int(f[1], depth)?;
        if let Some(seg) = owner.get_mut(f[0])
            && let Some((gi, genes, counted)) = seg.at(pos)
            && !*counted
            && let Some(d) = num(f[2]).filter(|d| d.is_finite())
        {
            if !names[gi].is_empty() {
                total[gi] += d;
            }
            for &g in genes.iter().filter(|&&g| !names[g].is_empty()) {
                *hist[g].entry(reads(d)).or_default() += 1;
            }
            if let Some(slot) = at_spot.get_mut(f[0]).and_then(|m| m.get_mut(&pos)) {
                *slot = reads(d);
            }
            *counted = true;
        }
        Ok(())
    })?;
    // The depths of a hotspot's three bases; an unplaced one reads 0.
    let spot_depths = |chrom: &str, b: Option<[i128; 3]>| -> [u64; 3] {
        b.map_or([0; 3], |b| {
            b.map(|p| {
                at_spot
                    .get(chrom)
                    .and_then(|m| m.get(&p))
                    .copied()
                    .unwrap_or(0)
            })
        })
    };

    let mut per_gene: Vec<(&Row, Option<GeneDepth>, String)> = Vec::with_capacity(table.len());
    for (r, list) in table.iter().zip(&spots) {
        let gi = regions.get_index_of(r.gene.as_str());
        let n = gi.map_or(0, |i| {
            let rows = &regions[i];
            let mut per: HashMap<&str, Vec<(i128, i128)>> = HashMap::new();
            for (c, s, e) in rows {
                per.entry(c).or_default().push((*s, *e));
            }
            per.into_values().map(bases).sum()
        });
        if n <= 0 {
            per_gene.push((r, None, String::new()));
            continue;
        }
        let n = n as u64;
        let mean = gi.map_or(0.0, |i| total[i]) / n as f64;
        finite_mean(mean)?;
        let chrom = genes.get(r.gene.as_str()).map_or("", |m| m.chrom.as_str());
        let cell = list
            .iter()
            .map(|(label, b)| match b {
                Some(_) => {
                    let d = spot_depths(chrom, *b);
                    format!("{label}:{}", d.iter().min().copied().unwrap_or(0))
                }
                None => format!("{label}:-"),
            })
            .collect::<Vec<_>>()
            .join(",");
        let gd = if hotspot_only(r) && !list.is_empty() {
            // Each hotspot on its own; the worst one decides.
            let mut all = Vec::new();
            let (mut limit, mut status) = (Some(0.0f64), "covered");
            for (_, b) in list {
                let d = spot_depths(chrom, *b);
                all.extend(d);
                let h = histogram(d);
                let l = countable_limit(&h);
                limit = match (limit, l) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    _ => None,
                };
                let s = status_of(&h, l);
                if s == "too_shallow" || (s == "partly_covered" && status == "covered") {
                    status = s;
                }
            }
            GeneDepth {
                n,
                mean,
                assessed: all.len() as u64,
                depths: histogram(all),
                limit,
                status,
            }
        } else {
            let mut depths: Vec<(u64, u64)> = gi
                .map(|i| hist[i].iter().map(|(&d, &b)| (d, b)).collect())
                .unwrap_or_default();
            let read: u64 = depths.iter().map(|&(_, b)| b).sum();
            if read < n {
                depths.push((0, n - read));
            }
            depths.sort_unstable();
            let limit = countable_limit(&depths);
            GeneDepth {
                n,
                mean,
                assessed: n,
                status: status_of(&depths, limit),
                depths,
                limit,
            }
        };
        per_gene.push((r, Some(gd), cell));
    }
    let stated = stated_limit(
        per_gene
            .iter()
            .filter_map(|(_, g, _)| g.as_ref()?.limit.map(written_limit)),
    );

    let mut out = Vec::with_capacity(per_gene.len());
    for (r, gd, cell) in per_gene {
        let g = r.gene.as_str();
        let info = genes.get(g).cloned().unwrap_or_default();
        let Some(gd) = gd else {
            out.push([
                g.to_owned(),
                info.tx,
                info.chrom,
                "0".to_owned(),
                String::new(),
                String::new(),
                "not_on_reference".to_owned(),
                String::new(),
                String::new(),
                String::new(),
            ]);
            continue;
        };
        out.push([
            g.to_owned(),
            info.tx,
            info.chrom,
            gd.n.to_string(),
            fixed(gd.mean, 1),
            gd.limit
                .map_or(String::new(), |l| fixed(written_limit(l), 3)),
            gd.status.to_owned(),
            gd.share(|d| d >= CALLABLE_DEPTH),
            stated.map_or(String::new(), |f| gd.share(|d| readable_at(d, f))),
            cell,
        ]);
    }
    Ok(out)
}

/// A limit as the depth table writes it: rounded up at the third decimal,
/// so the power at the written VAF is [`DETECT_POWER`] or more. The `1e-9`
/// keeps a limit that is already a whole thousandth from moving up by one.
fn written_limit(l: f64) -> f64 {
    (l * 1000.0 - 1e-9).ceil() / 1000.0
}

/// The stated limit of a run: the median of the covered genes' limits
/// (the mean of the middle two for an even count); `None` with none.
pub fn stated_limit(limits: impl IntoIterator<Item = f64>) -> Option<f64> {
    pycompat::stats::median(limits).ok()
}

/// The read-support sentence for the depth rows, read back from the rows
/// as `og summary collect` reads them; `calls` is the number of `chip`
/// calls, which still stand when no gene has a limit.
pub fn summary_line(depth: &[DepthRow], calls: usize) -> String {
    let covered: Vec<&DepthRow> = depth.iter().filter(|r| r[6] == "covered").collect();
    let (Some(med), Some(lim)) = (
        stated_limit(covered.iter().filter_map(|r| num(&r[4]))),
        stated_limit(covered.iter().filter_map(|r| num(&r[5]))),
    ) else {
        if calls > 0 {
            return format!(
                "No CHIP gene has the depth for a gene-wide read-support limit (at least {MIN_ALT_READS} reads with the change). The CHIP call{} counted above still {} for review, but the rest of the screen has no result either way. Not a diagnosis.",
                if calls == 1 { "" } else { "s" },
                if calls == 1 { "stands" } else { "stand" }
            );
        }
        return format!(
            "No CHIP gene has the depth to find a clone (at least {MIN_ALT_READS} reads with the change): no result either way."
        );
    };
    let short: Vec<String> = depth
        .iter()
        .filter(|r| r[6] == "partly_covered" || r[6] == "too_shallow")
        .map(|r| match num(&r[8]) {
            Some(a) => format!("{} {}%", r[0], fixed(a * 100.0, 0)),
            None => r[0].clone(),
        })
        .collect();
    let short = if short.is_empty() {
        String::new()
    } else {
        format!(
            " Too few reads for any limit in {} gene{}; the share of each one's assessed bases read deep enough for that VAF: {}.",
            short.len(),
            if short.len() == 1 { "" } else { "s" },
            short.join(", ")
        )
    };
    format!(
        "Read-support limit (median {}x over the CHIP genes' coding exons and their splice sites, CDS plus 10 bp): in the median CHIP gene, a clone with a VAF of about {}% or more shows at least {MIN_ALT_READS} reads with the change {} times in 10, counted over the gene's assessed bases (its coding bases and splice sites, or its hotspot codons' bases for a gene counted only at its hotspots). Mutect2 and its filters call fewer than that, and a call at a VAF of {}% or more is outside the CHIP count, so below about 25x a clone near that VAF is counted less often still.{short} CHIP starts at a VAF of {}%, so smaller clones are likely missed: no call here does not rule one out. Not a diagnosis.",
        fixed(med, 0),
        fixed(lim * 100.0, 0),
        (DETECT_POWER * 10.0) as i64,
        fixed(GERMLINE_VAF * 100.0, 0),
        fixed(CHIP_MIN_VAF * 100.0, 0)
    )
}

fn tsv<const N: usize>(columns: &[&str; N], rows: &[[String; N]]) -> String {
    let mut s = columns.join("\t");
    s.push('\n');
    for r in rows {
        let cells: Vec<String> = r.iter().map(|c| c.replace('\t', " ")).collect();
        s.push_str(&cells.join("\t"));
        s.push('\n');
    }
    s
}

/// The files `og chip report` reads and writes.
pub struct Files {
    pub genes: String,
    pub gff: String,
    pub bed: String,
    pub calls: String,
    pub depth: String,
    pub out: String,
    pub depth_out: String,
    /// The filters Mutect2 had (`--filters`), when the runner says.
    pub filters: Option<String>,
}

/// Lines with text, split on tabs, as the Python's `read_lines` read them.
fn read_calls(path: &str) -> Result<Vec<Vec<String>>, Error> {
    let mut out = Vec::new();
    each_line(path, |ln| {
        if !py_strip(ln).is_empty() {
            out.push(
                ln.strip_suffix('\n')
                    .unwrap_or(ln)
                    .split('\t')
                    .map(str::to_owned)
                    .collect(),
            );
        }
        Ok(())
    })?;
    Ok(out)
}

/// `og chip report`: writes both tables (each whole or not at all) and
/// returns the two lines for stdout.
pub fn report(files: &Files, sample: &str, sex: Sex) -> Result<String, Error> {
    let filters = files.filters.as_deref().map(checked_filters).transpose()?;
    let table = read_table(&files.genes)?;
    let genes = read_gff(&files.gff)?;
    let rows = classify(
        &read_calls(&files.calls)?,
        &table,
        &genes,
        &files.calls,
        sex,
    )?;
    let depth = depth_rows(&table, &genes, &files.bed, &files.depth)?;
    let n = rows.iter().filter(|r| r[12] == "chip").count();
    let summary = summary_line(&depth, n);
    write_atomic(&files.out, tsv(&OUT_COLUMNS, &rows).as_bytes())?;
    let mut depth_table = tsv(&DEPTH_COLUMNS, &depth);
    if let Some(f) = filters {
        depth_table = depth_table
            .lines()
            .enumerate()
            .map(|(i, l)| format!("{l}\t{}\n", if i == 0 { FILTERS_COLUMN } else { f }))
            .collect();
    }
    write_atomic(&files.depth_out, depth_table.as_bytes())?;
    let fit = rows
        .iter()
        .filter(|r| r[12] == "chip" && r[14].contains("also fit an inherited"))
        .count();
    let high = rows
        .iter()
        .filter(|r| r[12] == HIGH_FRACTION_HOTSPOT)
        .count();
    let other = rows.len() - n - high;
    let s = |k: usize| if k == 1 { "" } else { "s" };
    let review = if high == 0 {
        String::new()
    } else {
        format!(
            "{high} high-fraction hotspot{} for separate review, origin unresolved; ",
            s(high)
        )
    };
    let fit = if fit == 0 {
        String::new()
    } else {
        format!(
            "{fit} of them also fit{} an inherited variant; ",
            if fit == 1 { "s" } else { "" }
        )
    };
    Ok(format!(
        "{sample}: {n} CHIP call{} in {} genes (possible clonal haematopoiesis, not a diagnosis; {fit}{review}{other} other protein change{} listed, not counted)\n{summary}\n",
        s(n),
        table.len(),
        s(other)
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bcsq_of_one_transcript() {
        let b = parse_bcsq(
            "missense|DNMT3A|ENST00000321117|protein_coding|-|882R>882H|25234373C>T",
            "ENST00000321117",
        );
        assert_eq!(
            (
                b.change.as_str(),
                b.codon,
                b.ref_aa.as_str(),
                b.alt_aa.as_str()
            ),
            ("R882H", 882, "R", "H")
        );
        let fs = parse_bcsq("frameshift|TET2|T.3|protein_coding|+|1200QRS>1200P*|x", "T");
        assert_eq!((fs.change.as_str(), fs.alt_aa.as_str()), ("Q1200fs", ""));
        let span = parse_bcsq("inframe_deletion|G|T|pc|+|10AB..12C>10A|x", "T");
        assert_eq!(span.change, "A10");
        assert_eq!(
            parse_bcsq("*missense|G|T|pc|+|1R>1H|x", "T"),
            Bcsq::default()
        );
        assert_eq!(
            parse_bcsq("missense|G|U|pc|+|1R>1H|x", "T"),
            Bcsq::default()
        );
        let raw = parse_bcsq("splice_acceptor|G|T|pc|-", "T");
        assert_eq!(
            (raw.csq, raw.change, raw.codon),
            (vec!["splice_acceptor".to_owned()], String::new(), 0)
        );
        assert_eq!(
            parse_bcsq("missense|G|T|pc|+|1..x>1H|x", "T").change,
            "1..x>1H"
        );
    }

    #[test]
    fn nearest_exon() {
        let g = GeneModel {
            exons: vec![(100, 200, 2), (300, 400, 1)],
            ..GeneModel::default()
        };
        assert_eq!(g.exon_of(150), 2);
        assert_eq!(g.exon_of(250), 2);
        assert_eq!(g.exon_of(251), 1);
        assert_eq!(GeneModel::default().exon_of(5), 0);
    }

    #[test]
    fn codon_bases_on_either_strand() {
        let plus = GeneModel {
            strand: "+".into(),
            cds: vec![(200, 204), (100, 105)],
            ..GeneModel::default()
        };
        assert_eq!(plus.codon_bases(1), Some([100, 101, 102]));
        // Codon 3 runs from the end of one coding part into the next.
        assert_eq!(plus.codon_bases(3), Some([200, 201, 202]));
        assert_eq!(plus.codon_bases(2), Some([103, 104, 105]));
        assert_eq!(plus.codon_bases(4), None, "only 11 coding bases");
        assert_eq!(plus.codon_bases(0), None);
        assert_eq!(plus.codon_bases(1_i128 << 126), None, "an offset past i128");
        assert_eq!(plus.codon_bases(i128::MAX), None);
        let minus = GeneModel {
            strand: "-".into(),
            cds: vec![(100, 104), (200, 205)],
            ..GeneModel::default()
        };
        assert_eq!(minus.codon_bases(1), Some([205, 204, 203]));
        assert_eq!(minus.codon_bases(3), Some([104, 103, 102]));
        assert_eq!(GeneModel::default().codon_bases(1), None);
    }

    #[test]
    fn a_base_belongs_to_the_last_row_over_it() {
        let mut s = Segments::new(vec![(1, 11, 0, 0), (6, 21, 1, 1), (3, 5, 2, 2)]);
        assert_eq!(s.at(1).map(|x| x.0), Some(0));
        assert_eq!(s.at(4).map(|x| x.0), Some(2));
        assert_eq!(s.at(7).map(|x| x.0), Some(1));
        assert_eq!(s.at(20).map(|x| x.0), Some(1));
        assert!(s.at(21).is_none() && s.at(0).is_none());
        assert_eq!(bases(vec![(0, 10), (5, 20), (30, 31), (40, 40)]), 21);
    }

    #[test]
    fn high_fraction_exact_hotspots_require_support_and_no_other_failed_filter() {
        let genes = IndexMap::from([(
            "JAK2".into(),
            GeneModel {
                tx: "T".into(),
                chrom: "chr9".into(),
                exons: vec![(100, 200, 1)],
                ..GeneModel::default()
            },
        )]);
        let table = [Row {
            gene: "JAK2".into(),
            ..row("none", "V617F")
        }];
        let call = |filter: &str, ad: &str, af: &str, change: &str| {
            let csq = format!("missense|JAK2|T|pc|-|{change}|x");
            let c = ["chr9", "150", "G", "T", filter, &csq, ad, af, "40"].map(str::to_owned);
            classify(&[c.to_vec()], &table, &genes, "calls.tsv", Sex::Unknown)
                .unwrap()
                .remove(0)
        };
        let at = |filter: &str, ad: &str, af: &str| call(filter, ad, af, "617V>617F")[12].clone();
        assert_eq!(at("PASS", "26,14", "0.34"), "chip");
        assert_eq!(at("weak_evidence", "20,20", "0.50"), "filtered");
        assert_eq!(at("PASS", "38,2", "0.50"), "low_support");
        assert_eq!(at("PASS", "36,4", "0.50"), "likely_germline");
        assert_eq!(
            allele_filter("germline", "strand_bias", "."),
            "germline;strand_bias"
        );
        assert_eq!(allele_filter("germline", "SITE", "."), "germline");
        assert_eq!(
            allele_filter("PASS", "SITE|germline", "chr9|150|G|C,T|2"),
            "germline"
        );
        assert_eq!(at("germline;weak_evidence", "20,20", "0.50"), "filtered");
        assert_eq!(at("germline", "36,4", "0.50"), "filtered");
        assert_eq!(at("germline", "26,14", "0.34"), "filtered");
        assert_eq!(at("germline", "20,20", "0.50"), "high_fraction_hotspot");
        assert_eq!(
            call("PASS", "20,20", "0.50", "617V>617L")[12],
            "likely_germline"
        );
        for (af, ad) in [
            ("0.35", "26,14"),
            ("0.50", "20,20"),
            ("0.95", "2,38"),
            (".", "20,20"),
        ] {
            let c = call("PASS", ad, af, "617V>617F");
            assert_eq!(c[12], "high_fraction_hotspot", "{c:?}");
            assert!(c[14].contains("V617F") && c[14].contains("origin unresolved"));
        }
    }

    #[test]
    fn high_fraction_codon_review_starts_at_0_35() {
        let mut genes = IndexMap::new();
        genes.insert(
            "G".to_owned(),
            GeneModel {
                tx: "T".into(),
                chrom: "chr2".into(),
                strand: "-".into(),
                exons: vec![(100, 200, 1)],
                cds: Vec::new(),
            },
        );
        let at = |af: &str, rule: &str, consequence: &str| {
            let csq = format!("{consequence}|G|T|pc|-|882R>882H|x");
            let c: Vec<String> = ["chr2", "150", "C", "T", "PASS", &csq, "30,15", af, "45"]
                .map(str::to_owned)
                .to_vec();
            classify(&[c], &[row("all", rule)], &genes, "calls.tsv", Sex::Unknown).unwrap()[0][12]
                .clone()
        };
        assert_eq!(at("0.34", "R882", "missense"), "chip");
        assert_eq!(at("0.35", "R882", "missense"), "high_fraction_hotspot");
        assert_eq!(at("0.97", "R882", "missense"), "high_fraction_hotspot");
        for broad in ["all", "800-900", "exons:1-2"] {
            assert_eq!(at("0.48", broad, "missense"), "likely_germline");
        }
        assert_eq!(at("0.48", "R882", "stop_gained"), "likely_germline");
    }

    fn row(trunc: &str, mis: &str) -> Row {
        Row {
            gene: "G".into(),
            truncating: trunc.into(),
            missense: mis.into(),
            note: "n".into(),
            pmids: "123456".into(),
        }
    }

    #[test]
    fn classes() {
        let b = |csq: &str, aa: &str| parse_bcsq(&format!("{csq}|G|T|pc|+|{aa}|x"), "T");
        assert_eq!(
            in_class(
                &row("all", "none"),
                &b("stop_gained&splice_donor", "1R>1*"),
                3,
                5
            )
            .1,
            "splice_donor"
        );
        assert_eq!(
            in_class(&row("exons:6-6", "none"), &b("stop_gained", "1R>1*"), 5, 6).0,
            ""
        );
        assert_eq!(
            in_class(&row("none", "R882"), &b("missense", "882R>882H"), 1, 1).1,
            "hotspot R882"
        );
        assert_eq!(
            in_class(&row("none", "V617F"), &b("missense", "617V>617L"), 1, 1).0,
            ""
        );
        assert_eq!(
            in_class(&row("none", "102-292"), &b("missense", "248R>248Q"), 1, 1).1,
            "missense in codons 102-292"
        );
        for rules in ["800-900,R882", "R882,800-900"] {
            let why = |aa| in_class(&row("none", rules), &b("missense", aa), 1, 1).1;
            assert_eq!(why("882R>882H"), "hotspot R882", "{rules}");
            assert_eq!(why("850R>850H"), "missense in codons 800-900", "{rules}");
        }
    }

    #[test]
    fn nan_vaf_is_rejected_and_never_called_chip() {
        let mut genes = IndexMap::new();
        genes.insert(
            "G".to_owned(),
            GeneModel {
                tx: "T".into(),
                chrom: "chr2".into(),
                strand: "-".into(),
                exons: vec![(100, 200, 1)],
                cds: Vec::new(),
            },
        );
        let c: Vec<String> = [
            "chr2",
            "150",
            "C",
            "T",
            "PASS",
            "missense|G|T|pc|-|882R>882H|x",
            "30,15",
            "nan",
            "45",
        ]
        .map(str::to_owned)
        .to_vec();
        let res = classify(
            &[c],
            &[row("none", "R882")],
            &genes,
            "calls.tsv",
            Sex::Unknown,
        );
        assert!(res.is_err(), "non-finite AF must be rejected, got {res:?}");
    }

    #[test]
    fn one_copy_chrx_is_outside_the_pseudoautosomal_regions() {
        assert!(x_one_copy("chrX", 15_790_100));
        assert!(x_one_copy("X", 15_790_100));
        assert!(!x_one_copy("chrX", 1_000_000), "PAR1");
        assert!(!x_one_copy("chrX", 155_800_000), "PAR2");
        assert!(!x_one_copy("chr2", 25_234_373));
        assert!(!x_one_copy("chrY", 10_000_000), "only chrX has the 4% cut");
    }

    #[test]
    fn sex_is_male_female_or_empty() {
        assert_eq!(Sex::parse("male"), Ok(Sex::Male));
        assert_eq!(Sex::parse("female"), Ok(Sex::Female));
        assert_eq!(Sex::parse(""), Ok(Sex::Unknown));
        assert!(Sex::parse("M").is_err());
    }
}
