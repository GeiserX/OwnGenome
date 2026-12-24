//! SNVs in one codon, read together.
//!
//! VEP annotates each record alone, against the reference codon. Two SNVs in
//! one codon on the same copy of the gene make one new codon, which can read
//! as another amino acid, as a stop neither SNV makes alone, or as an amino
//! acid where one SNV alone reads as a stop (Wang et al. 2020,
//! doi:10.1038/s41467-019-12438-5).
//!
//! [`scan`] reads a VEP VCF and keeps the codons that hold two or more called
//! SNVs. [`Group::readings`] combines them, given which of them share a copy:
//! a homozygous SNV sits on every copy, and two heterozygous ones need the
//! reads (`og comphet codons`). Nothing here changes a VEP annotation.
//!
//! VEP's `Codons` field gives the reference and the alternate codon in the
//! direction of the transcript with the changed base in upper case
//! (`aGc/aTc`), so neither the reference sequence nor the strand is needed,
//! and a codon split over two exons is read like any other.
//!
//! Not covered: indels (two frameshifts that restore the frame need the
//! transcript's sequence, which the VCF does not hold), and the mitochondrial
//! genome (another genetic code).

use std::collections::HashMap;
use std::io::BufRead;

use crate::rank::{is_frequency, number};
use crate::{Gt, Header, Lines, Record, csq_field};

/// The copies a called allele sits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Copies {
    /// Heterozygous, or half-called (`1/.`).
    One,
    /// Homozygous, or hemizygous in a haploid genotype.
    Every,
}

/// One called SNV that changes a codon.
#[derive(Debug, Clone, PartialEq)]
pub struct Snv {
    pub chrom: String,
    pub pos: i64,
    pub ref_: String,
    pub alt: String,
    pub gt: String,
    pub copies: Copies,
    /// The highest population frequency over the record's entries, with the
    /// fields `og vcf csq-rank` uses.
    pub af: Option<f64>,
}

/// One SNV's change of the codon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Member {
    /// The place in [`Scan::snvs`].
    pub snv: usize,
    /// The base of the codon it changes, 0 to 2.
    pub at: usize,
    /// The new base, in the direction of the transcript.
    pub base: u8,
    pub consequence: String,
}

/// The transcript set a codon is read on, the preferred one first: the rule
/// of `og vcf csq-rank`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum TxSet {
    Mane,
    Canonical,
    Any,
}

impl TxSet {
    pub fn as_str(self) -> &'static str {
        match self {
            TxSet::Mane => "MANE",
            TxSet::Canonical => "CANONICAL",
            TxSet::Any => "ANY",
        }
    }
}

/// A codon of one transcript with two or more called SNVs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Group {
    pub gene: String,
    pub transcript: String,
    pub set: TxSet,
    pub protein_position: u64,
    pub codon: [u8; 3],
    /// In the order of the VCF.
    pub members: Vec<Member>,
}

/// What a VCF holds.
#[derive(Debug, Clone, PartialEq)]
pub struct Scan {
    pub snvs: Vec<Snv>,
    pub groups: Vec<Group>,
    /// Whether the CSQ has a frequency field at all.
    pub has_frequency: bool,
}

/// What the SNVs of a codon do together, against what VEP says of each.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Effect {
    /// The codon reads as one of the SNVs alone does.
    AsAlone,
    /// The reference amino acid, though an SNV alone changes it.
    AminoAcidRestored,
    /// An amino acid none of the SNVs gives alone.
    OtherAminoAcid,
    /// The reference stop stays a stop, though an SNV alone removes it.
    StopLossRemoved,
    /// An amino acid, though an SNV alone gives a stop.
    StopRemoved,
    /// The reference stop is lost, though no SNV alone removes it.
    StopLost,
    /// A stop none of the SNVs gives alone.
    StopGained,
}

impl Effect {
    pub fn as_str(self) -> &'static str {
        match self {
            Effect::AsAlone => "as_alone",
            Effect::AminoAcidRestored => "amino_acid_restored",
            Effect::OtherAminoAcid => "other_amino_acid",
            Effect::StopLossRemoved => "stop_loss_removed",
            Effect::StopRemoved => "stop_removed",
            Effect::StopLost => "stop_lost",
            Effect::StopGained => "stop_gained",
        }
    }
}

/// How two heterozygous SNVs lie, or the SNVs of one [`Reading`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    Cis,
    Trans,
    Unknown,
}

impl Phase {
    pub fn as_str(self) -> &'static str {
        match self {
            Phase::Cis => "cis",
            Phase::Trans => "trans",
            Phase::Unknown => "unknown",
        }
    }
}

/// Some SNVs of a codon and what they give.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reading {
    /// Places in [`Group::members`].
    pub members: Vec<usize>,
    /// `Cis`: they share a copy. `Unknown`: the codon applies only if they
    /// do. `Trans`: they do not, so VEP's annotation of each stands.
    pub phase: Phase,
    /// Whether every copy carries them all.
    pub every_copy: bool,
    /// The codon and its effect; `None` in trans.
    pub together: Option<([u8; 3], Effect)>,
}

const BASES: &[u8; 4] = b"TCAG";
/// The standard genetic code, the bases in the order of [`BASES`].
const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

/// The amino acid (one letter, `*` for a stop) of a codon in upper case.
pub fn translate(codon: [u8; 3]) -> Option<u8> {
    codon
        .iter()
        .try_fold(0, |n, b| Some(n * 4 + BASES.iter().position(|x| x == b)?))
        .map(|n| CODE[n])
}

/// The three-letter name HGVS uses.
fn three(aa: u8) -> &'static str {
    match aa {
        b'A' => "Ala",
        b'R' => "Arg",
        b'N' => "Asn",
        b'D' => "Asp",
        b'C' => "Cys",
        b'Q' => "Gln",
        b'E' => "Glu",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'L' => "Leu",
        b'K' => "Lys",
        b'M' => "Met",
        b'F' => "Phe",
        b'P' => "Pro",
        b'S' => "Ser",
        b'T' => "Thr",
        b'W' => "Trp",
        b'Y' => "Tyr",
        b'V' => "Val",
        _ => "Ter",
    }
}

impl Group {
    /// The codon with the changes of `members`.
    pub fn with(&self, members: &[usize]) -> [u8; 3] {
        let mut codon = self.codon;
        for &m in members {
            codon[self.members[m].at] = self.members[m].base;
        }
        codon
    }

    /// The protein change of a codon, `p.Ser141Ter` (`p.Ser141=` when the
    /// amino acid stays).
    pub fn protein(&self, codon: [u8; 3]) -> String {
        let (Some(was), Some(is)) = (translate(self.codon), translate(codon)) else {
            return ".".to_owned();
        };
        let (from, at) = (three(was), self.protein_position);
        if was == is {
            format!("p.{from}{at}=")
        } else {
            format!("p.{from}{at}{}", three(is))
        }
    }

    /// The effect of `members` on one copy, against each of them alone.
    pub fn effect(&self, members: &[usize]) -> Option<Effect> {
        let reference = translate(self.codon)?;
        let together = translate(self.with(members))?;
        let alone: Vec<u8> = members
            .iter()
            .map(|&m| translate(self.with(&[m])))
            .collect::<Option<_>>()?;
        let says = |what: &str| {
            members
                .iter()
                .any(|&m| self.members[m].consequence.contains(what))
        };
        // Any change of a start codon loses it, alone or together.
        if says("start_lost") {
            return Some(Effect::AsAlone);
        }
        let stop = |aa: u8| aa == b'*';
        if stop(reference) {
            // TGA inside a selenoprotein is an amino acid, not the end.
            if !says("stop_lost") && !says("stop_retained") {
                return None;
            }
            // Lost together and by one alone is one effect, whatever amino acid
            // stands in its place.
            let lost_alone = alone.iter().any(|&a| !stop(a));
            return Some(match (lost_alone, stop(together)) {
                (true, true) => Effect::StopLossRemoved,
                (false, false) => Effect::StopLost,
                _ => Effect::AsAlone,
            });
        }
        let stop_alone = alone.iter().any(|&a| stop(a));
        Some(match (stop_alone, stop(together)) {
            (false, true) => Effect::StopGained,
            (true, false) => Effect::StopRemoved,
            (true, true) => Effect::AsAlone,
            (false, false) if together == reference => {
                if alone.iter().all(|&a| a == reference) {
                    Effect::AsAlone
                } else {
                    Effect::AminoAcidRestored
                }
            }
            (false, false) if alone.contains(&together) => Effect::AsAlone,
            (false, false) => Effect::OtherAminoAcid,
        })
    }

    /// The pairs of heterozygous members only the reads can phase.
    pub fn open_pairs(&self, snvs: &[Snv]) -> Vec<(usize, usize)> {
        let het = self.hets(snvs);
        let mut out = Vec::new();
        for (i, &a) in het.iter().enumerate() {
            for &b in &het[i + 1..] {
                if self.members[a].at != self.members[b].at {
                    out.push((a, b));
                }
            }
        }
        out
    }

    fn hets(&self, snvs: &[Snv]) -> Vec<usize> {
        (0..self.members.len())
            .filter(|&m| snvs[self.members[m].snv].copies == Copies::One)
            .collect()
    }

    /// The codons this genome holds here. `phase` answers for each of
    /// [`Group::open_pairs`]. A member on every copy joins each reading; two
    /// changes of the same base are never on one copy.
    pub fn readings(
        &self,
        snvs: &[Snv],
        mut phase: impl FnMut(usize, usize) -> Phase,
    ) -> Vec<Reading> {
        let het = self.hets(snvs);
        let hom: Vec<usize> = (0..self.members.len())
            .filter(|m| !het.contains(m))
            .collect();
        if het.is_empty() {
            return self.reading(&hom, Phase::Cis, true).into_iter().collect();
        }
        let n = het.len();
        let mut rel = vec![Phase::Unknown; n * n];
        for i in 0..n {
            for j in i + 1..n {
                let (a, b) = (het[i], het[j]);
                let p = if self.members[a].at == self.members[b].at {
                    Phase::Trans
                } else {
                    phase(a, b)
                };
                rel[i * n + j] = p;
                rel[j * n + i] = p;
            }
        }
        // The hets joined by a cis verdict, directly or through a third.
        let mut part: Vec<usize> = (0..n).collect();
        for i in 0..n {
            for j in i + 1..n {
                if rel[i * n + j] == Phase::Cis {
                    let (from, to) = (part[j], part[i]);
                    for p in &mut part {
                        if *p == from {
                            *p = to;
                        }
                    }
                }
            }
        }
        let mut parts: Vec<Vec<usize>> = Vec::new();
        for id in 0..n {
            let of: Vec<usize> = (0..n).filter(|&i| part[i] == id).collect();
            if !of.is_empty() {
                parts.push(of);
            }
        }
        let trans = |a: &[usize], b: &[usize]| {
            a.iter()
                .any(|&i| b.iter().any(|&j| rel[i * n + j] == Phase::Trans))
        };
        let all = |groups: &[&[usize]]| -> Vec<usize> {
            let mut m = hom.clone();
            m.extend(groups.iter().flat_map(|g| g.iter().map(|&i| het[i])));
            m.sort_unstable();
            m
        };
        let mut open = vec![false; parts.len()];
        let mut out = Vec::new();
        for i in 0..parts.len() {
            // Cis with a third, yet trans to each other: the reads contradict.
            if trans(&parts[i], &parts[i]) {
                open[i] = true;
            }
            for j in i + 1..parts.len() {
                if !trans(&parts[i], &parts[j]) {
                    open[i] = true;
                    open[j] = true;
                    out.extend(self.reading(&all(&[&parts[i], &parts[j]]), Phase::Unknown, false));
                } else if hom.is_empty() {
                    out.extend(self.reading(&all(&[&parts[i], &parts[j]]), Phase::Trans, false));
                }
            }
        }
        // Without the SNV of unknown phase, an open part is a reading of its own.
        for (p, open) in parts.iter().zip(open) {
            let phase = if open { Phase::Unknown } else { Phase::Cis };
            out.extend(self.reading(&all(&[p]), phase, false));
        }
        out
    }

    fn reading(&self, members: &[usize], phase: Phase, every_copy: bool) -> Option<Reading> {
        if members.len() < 2 {
            return None;
        }
        let together = if phase == Phase::Trans {
            None
        } else {
            // Two changes of one base cannot be read as one codon.
            let mut at = [false; 3];
            for &m in members {
                if std::mem::replace(&mut at[self.members[m].at], true) {
                    return None;
                }
            }
            Some((self.with(members), self.effect(members)?))
        };
        Some(Reading {
            members: members.to_vec(),
            phase,
            every_copy,
            together,
        })
    }
}

/// The places of the CSQ fields this reads.
struct Fields {
    codons: usize,
    protein: usize,
    feature: usize,
    consequence: usize,
    symbol: Option<usize>,
    gene: Option<usize>,
    mane: Option<usize>,
    canonical: Option<usize>,
}

/// Field `i` of an entry; empty when the CSQ has no such field.
fn field(entry: &[u8], i: Option<usize>) -> &[u8] {
    i.map_or(&[], |i| csq_field(entry, i))
}

impl Fields {
    /// The gene of an entry: its ID, else its symbol.
    fn gene_key<'e>(&self, entry: &'e [u8]) -> &'e [u8] {
        match field(entry, self.gene) {
            b"" => field(entry, self.symbol),
            id => id,
        }
    }

    fn set(&self, entry: &[u8]) -> TxSet {
        if !field(entry, self.mane).is_empty() {
            TxSet::Mane
        } else if field(entry, self.canonical) == b"YES" {
            TxSet::Canonical
        } else {
            TxSet::Any
        }
    }
}

/// The two codons of VEP's `Codons` value of an SNV: the reference codon, the
/// changed base's place and the new base. `None` for anything but one changed
/// base of a whole codon.
fn change(codons: &[u8]) -> Option<([u8; 3], usize, u8)> {
    let slash = codons.iter().position(|&c| c == b'/')?;
    let (r, a) = (&codons[..slash], &codons[slash + 1..]);
    let (r, a): ([u8; 3], [u8; 3]) = (r.try_into().ok()?, a.try_into().ok()?);
    let up = |c: [u8; 3]| c.map(|b| b.to_ascii_uppercase());
    let (ru, au) = (up(r), up(a));
    if !ru.iter().chain(&au).all(|b| BASES.contains(b)) {
        return None;
    }
    let mut differ = (0..3).filter(|&i| ru[i] != au[i]);
    let at = differ.next()?;
    differ.next().is_none().then_some((ru, at, au[at]))
}

fn string(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

/// Whether `chrom` is the mitochondrial genome.
fn mitochondrial(chrom: &[u8]) -> bool {
    let bare = chrom.strip_prefix(b"chr").unwrap_or(chrom);
    bare == b"M" || bare == b"MT"
}

/// Reads a VEP VCF (one ALT per record, as step 13 writes it; the first
/// sample). `Ok(Err(why))`: the VCF has no CSQ field to read codons from.
pub fn scan(input: impl BufRead) -> Result<Result<Scan, String>, String> {
    let mut lines = Lines::new(input);
    let header = Header::read(&mut lines).map_err(|e| e.to_string())?;
    let Some(layout) = header.csq_layout() else {
        return Ok(Err("no CSQ annotation".to_owned()));
    };
    let find = |name: &'static str| layout.index(name).ok_or(name);
    let fields = match (
        find("Codons"),
        find("Protein_position"),
        find("Feature"),
        find("Consequence"),
    ) {
        (Ok(codons), Ok(protein), Ok(feature), Ok(consequence)) => Fields {
            codons,
            protein,
            feature,
            consequence,
            symbol: layout.symbol,
            gene: layout.index("Gene"),
            mane: layout.mane,
            canonical: layout.canonical,
        },
        (a, b, c, d) => {
            let missing: Vec<&str> = [a, b, c, d].into_iter().filter_map(Result::err).collect();
            return Ok(Err(format!("no {} in the CSQ", missing.join(", "))));
        }
    };

    let mut snvs = Vec::new();
    // Each codon by gene, transcript and place, in the order first seen.
    let mut at: HashMap<(String, String, u64), usize> = HashMap::new();
    let mut groups: Vec<Group> = Vec::new();
    while let Some(line) = lines.next_line().map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with(b"#") {
            continue;
        }
        let r = Record::parse(line).map_err(|e| e.to_string())?;
        let base = |s: &[u8]| s.len() == 1 && BASES.contains(&s[0].to_ascii_uppercase());
        if !base(r.ref_())
            || !base(r.alt())
            || !matches!(r.filter(), b"PASS" | b".")
            || mitochondrial(r.chrom())
        {
            continue;
        }
        let Some(gt) = r.gt(0) else { continue };
        let copies = if gt.alleles.iter().all(|a| *a == Some(1)) {
            Copies::Every
        } else if gt.alleles.contains(&Some(1)) {
            Copies::One
        } else {
            continue;
        };
        let Some(Some(csq)) = r.info_get(b"CSQ") else {
            continue;
        };
        let entries = || csq.split(|&c| c == b',');
        if entries().all(|e| csq_field(e, fields.codons).is_empty()) {
            continue;
        }
        let snv = snvs.len();
        let mut used = false;
        for e in entries() {
            let Some((codon, place, base)) = change(csq_field(e, fields.codons)) else {
                continue;
            };
            // `141`, or `141/500` with --total_length.
            let protein = csq_field(e, fields.protein);
            let protein = protein.split(|&c| c == b'/').next().unwrap_or(protein);
            let Some(protein) = std::str::from_utf8(protein)
                .ok()
                .and_then(|p| p.parse::<u64>().ok())
            else {
                continue;
            };
            let key = fields.gene_key(e);
            // The set this transcript is of, when the gene has no better one
            // at this record: steps 23 and 31 read a gene on that set alone.
            let set = fields.set(e);
            if entries().any(|o| fields.set(o) < set && fields.gene_key(o) == key) {
                continue;
            }
            let feature = string(csq_field(e, fields.feature));
            let symbol = field(e, fields.symbol);
            let slot = (string(key), feature.clone(), protein);
            let g = *at.entry(slot).or_insert_with(|| {
                groups.push(Group {
                    gene: string(if symbol.is_empty() { key } else { symbol }),
                    transcript: feature,
                    set,
                    protein_position: protein,
                    codon,
                    members: Vec::new(),
                });
                groups.len() - 1
            });
            let g = &mut groups[g];
            // One reference codon, or the two entries are not one place.
            if g.codon != codon || g.members.iter().any(|m| m.snv == snv) {
                continue;
            }
            g.members.push(Member {
                snv,
                at: place,
                base,
                consequence: string(csq_field(e, fields.consequence)),
            });
            used = true;
        }
        if used {
            let mut af: Option<f64> = None;
            for e in entries() {
                for &k in &layout.freq {
                    for v in csq_field(e, k).split(|&c| c == b'&') {
                        if is_frequency(v) {
                            let v = number(v);
                            af = Some(af.map_or(v, |a| a.max(v)));
                        }
                    }
                }
            }
            snvs.push(Snv {
                chrom: string(r.chrom()),
                pos: i64::from(r.pos().map_err(|e| e.to_string())?),
                ref_: string(r.ref_()).to_ascii_uppercase(),
                alt: string(r.alt()).to_ascii_uppercase(),
                gt: gt_text(&gt),
                copies,
                af,
            });
        }
    }
    groups.retain(|g| g.members.len() > 1);
    Ok(Ok(Scan {
        groups: one_per_gene(groups),
        snvs,
        has_frequency: !layout.freq.is_empty(),
    }))
}

/// The genotype as text, so a VCF 4.4 prefix reads the same.
fn gt_text(gt: &Gt) -> String {
    let sep = if gt.phased { "|" } else { "/" };
    gt.alleles
        .iter()
        .map(|a| a.map_or(".".to_owned(), |a| a.to_string()))
        .collect::<Vec<_>>()
        .join(sep)
}

/// One transcript per gene and set of SNVs. MANE Select and canonical are one
/// transcript already; of a gene without either, the transcript with the
/// most severe effect, then the first.
fn one_per_gene(groups: Vec<Group>) -> Vec<Group> {
    let rank = |g: &Group| {
        let all: Vec<usize> = (0..g.members.len()).collect();
        (std::cmp::Reverse(g.set), g.effect(&all))
    };
    let mut out: Vec<Group> = Vec::new();
    for g in groups {
        let snvs = |g: &Group| g.members.iter().map(|m| m.snv).collect::<Vec<_>>();
        match out
            .iter_mut()
            .find(|o| o.gene == g.gene && snvs(o) == snvs(&g))
        {
            Some(o) if rank(&g) > rank(o) => *o = g,
            Some(_) => {}
            None => out.push(g),
        }
    }
    out
}
