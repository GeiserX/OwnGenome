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

impl Copies {
    /// The copies of the alternate allele; `None` when it is not called, or
    /// when the genotype names an allele that a record with one ALT lacks.
    pub fn of(gt: &Gt) -> Option<Copies> {
        if gt.alleles.iter().flatten().any(|a| *a > 1) {
            None
        } else if gt.alleles.iter().all(|a| *a == Some(1)) {
            Some(Copies::Every)
        } else {
            gt.alleles.contains(&Some(1)).then_some(Copies::One)
        }
    }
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
        if self.protein_position == 1 && says("start_lost") {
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
    /// [`Group::open_pairs`].
    ///
    /// Every way to put the heterozygous members on two copies that fits the
    /// answers is tried; a member on every copy is on both, and two changes of
    /// one base are never on one copy. A codon that a copy holds in each of
    /// these ways is certain (`Cis`), also the one with the homozygous members
    /// alone; one that a copy holds only in some is `Unknown`. So two members
    /// in trans with a third are in cis with each other, whatever their own
    /// reads say. When the answers contradict each other, none of them counts.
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
        let mut said = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if self.members[het[i]].at != self.members[het[j]].at {
                    said.push((i, j, phase(het[i], het[j])));
                }
            }
        }
        // A way is a set of bits: bit i puts het i on the second copy. The
        // first het stays on the first one, since the copies have no names.
        let apart = |way: u32, i: usize, j: usize| (way >> i ^ way >> j) & 1 == 1;
        let on = |way: u32, copy: u32| -> Vec<usize> {
            let mut m = hom.clone();
            m.extend((0..n).filter(|i| way >> i & 1 == copy).map(|i| het[i]));
            m.sort_unstable();
            m
        };
        // Three bases on two copies hold six heterozygous SNVs at most.
        let possible: Vec<u32> = if n > 6 {
            Vec::new()
        } else {
            (0..1 << n)
                .step_by(2)
                .filter(|&way| (0..2).all(|copy| self.one_change_a_base(&on(way, copy))))
                .collect()
        };
        let mut ways = possible.clone();
        ways.retain(|&way| {
            said.iter().all(|&(i, j, p)| match p {
                Phase::Cis => !apart(way, i, j),
                Phase::Trans => apart(way, i, j),
                Phase::Unknown => true,
            })
        });
        if ways.is_empty() {
            ways = possible;
        }
        let Some(&first) = ways.first() else {
            // Genotypes that no two copies can hold.
            return vec![Reading {
                members: (0..self.members.len()).collect(),
                phase: Phase::Unknown,
                every_copy: false,
                together: None,
            }];
        };
        // Each codon with the number of ways that hold it: a het is on one
        // copy only, so the two copies of a way always differ.
        let mut found: Vec<(Vec<usize>, usize)> = Vec::new();
        for &way in &ways {
            for copy in 0..2 {
                let m = on(way, copy);
                match found.iter_mut().find(|(f, _)| *f == m) {
                    Some((_, times)) => *times += 1,
                    None => found.push((m, 1)),
                }
            }
        }
        let mut out: Vec<Reading> = found
            .iter()
            .filter_map(|(m, times)| {
                let certain = *times == ways.len();
                let phase = if certain { Phase::Cis } else { Phase::Unknown };
                self.reading(m, phase, false)
            })
            .collect();
        // Hets that are surely on different copies, with nothing on both.
        if hom.is_empty() {
            let mut done = vec![false; n];
            for i in 0..n {
                if done[i] {
                    continue;
                }
                // The hets whose place beside het i is the same in every way.
                let fixed: Vec<usize> = (i..n)
                    .filter(|&j| ways.iter().all(|&w| apart(w, i, j) == apart(first, i, j)))
                    .collect();
                for &j in &fixed {
                    done[j] = true;
                }
                if fixed.iter().any(|&j| apart(first, i, j)) {
                    let m: Vec<usize> = fixed.iter().map(|&j| het[j]).collect();
                    out.extend(self.reading(&m, Phase::Trans, false));
                }
            }
        }
        out
    }

    /// Whether `members` change each base of the codon at most once, so that
    /// one copy can hold them all.
    fn one_change_a_base(&self, members: &[usize]) -> bool {
        let mut at = [false; 3];
        members
            .iter()
            .all(|&m| !std::mem::replace(&mut at[self.members[m].at], true))
    }

    fn reading(&self, members: &[usize], phase: Phase, every_copy: bool) -> Option<Reading> {
        if members.len() < 2 {
            return None;
        }
        let together = if phase == Phase::Trans {
            None
        } else {
            // Two changes of one base cannot be read as one codon.
            if !self.one_change_a_base(members) {
                return None;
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
    strand: Option<usize>,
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

/// The base on the other strand.
pub fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

/// Whether the transcript runs along the genome's forward strand, read from
/// the alleles: the change of the codon is the record's own REF and ALT there,
/// and their complements on the reverse strand. `None` when it is neither, or
/// when VEP's STRAND says otherwise: the entry is not of this change.
fn forward(alleles: (u8, u8), change: (u8, u8), strand: &[u8]) -> Option<bool> {
    let forward = if alleles == change {
        true
    } else if (complement(alleles.0), complement(alleles.1)) == change {
        false
    } else {
        return None;
    };
    match strand {
        b"1" if !forward => None,
        b"-1" if forward => None,
        _ => Some(forward),
    }
}

fn string(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

/// The CSQ fields [`scan`] needs, in the order it names the missing ones.
const NEEDED: [&str; 4] = ["Codons", "Protein_position", "Feature", "Consequence"];

const NO_CSQ: &str = "no CSQ annotation";

fn lacks(missing: &[&str]) -> String {
    format!("no {} in the CSQ", missing.join(", "))
}

/// Whether `why` is, word for word, a reason [`scan`] gives. A file that holds
/// one can be damaged, and then its text must not reach a report.
pub fn is_reason(why: &str) -> bool {
    why == NO_CSQ
        || (1..1 << NEEDED.len()).any(|set| {
            let missing = (0..NEEDED.len()).filter(|i| set >> i & 1 == 1);
            lacks(&missing.map(|i| NEEDED[i]).collect::<Vec<_>>()) == why
        })
}

/// Whether `text` can name a gene, a transcript or a contig in the table of
/// `og comphet codons`: letters, digits, `.`, `_` and `-`, and not the `.` or
/// `-` that stands for none. A name with more could hold a second name or a
/// position.
pub fn is_name(text: &str) -> bool {
    let plain = |b: u8| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-');
    !matches!(text, "" | "." | "-") && text.bytes().all(plain)
}

/// Whether `chrom` is the mitochondrial genome: `M` or `MT`, with or without
/// `chr`, in any case.
pub fn is_mitochondrial(chrom: &str) -> bool {
    ["M", "MT", "chrM", "chrMT"]
        .iter()
        .any(|name| chrom.eq_ignore_ascii_case(name))
}

/// Reads a VEP VCF (one ALT per record, as step 13 writes it; the first
/// sample). `Ok(Err(why))`: the VCF has no CSQ field to read codons from.
pub fn scan(input: impl BufRead) -> Result<Result<Scan, String>, String> {
    let mut lines = Lines::new(input);
    let header = Header::read(&mut lines).map_err(|e| e.to_string())?;
    let Some(layout) = header.csq_layout() else {
        return Ok(Err(NO_CSQ.to_owned()));
    };
    let fields = match NEEDED.map(|name| layout.index(name).ok_or(name)) {
        [Ok(codons), Ok(protein), Ok(feature), Ok(consequence)] => Fields {
            codons,
            protein,
            feature,
            consequence,
            symbol: layout.symbol,
            gene: layout.index("Gene"),
            mane: layout.mane,
            canonical: layout.canonical,
            strand: layout.index("STRAND"),
        },
        found => {
            let missing: Vec<&str> = found.into_iter().filter_map(Result::err).collect();
            return Ok(Err(lacks(&missing)));
        }
    };

    let mut snvs: Vec<Snv> = Vec::new();
    // Each codon by contig, gene, transcript, strand and place, in the order
    // first seen.
    let mut at: HashMap<(String, String, String, bool, u64), usize> = HashMap::new();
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
            || is_mitochondrial(&string(r.chrom()))
            || !is_name(&string(r.chrom()))
        {
            continue;
        }
        let alleles = (
            r.ref_()[0].to_ascii_uppercase(),
            r.alt()[0].to_ascii_uppercase(),
        );
        let Some(gt) = r.gt(0) else { continue };
        let Some(copies) = Copies::of(&gt) else {
            continue;
        };
        let Some(Some(csq)) = r.info_get(b"CSQ") else {
            continue;
        };
        let entries = || csq.split(|&c| c == b',');
        if entries().all(|e| csq_field(e, fields.codons).is_empty()) {
            continue;
        }
        let pos = i64::from(r.pos().map_err(|e| e.to_string())?);
        // Position 0 is before the first base.
        if pos == 0 {
            continue;
        }
        let snv = snvs.len();
        let mut used = false;
        for e in entries() {
            let Some((codon, place, base)) = change(csq_field(e, fields.codons)) else {
                continue;
            };
            let strand = field(e, fields.strand);
            let Some(forward) = forward(alleles, (codon[place], base), strand) else {
                continue;
            };
            // `141`, or `141/500` with --total_length. The first is 1.
            let protein = csq_field(e, fields.protein);
            let protein = protein.split(|&c| c == b'/').next().unwrap_or(protein);
            let Some(protein) = std::str::from_utf8(protein)
                .ok()
                .and_then(|p| p.parse::<u64>().ok())
                .filter(|&p| p > 0)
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
            // Without its transcript an entry names no codon.
            let feature = string(csq_field(e, fields.feature));
            if !is_name(&feature) {
                continue;
            }
            // A gene without a name goes by its transcript.
            let names = [field(e, fields.symbol), key].map(string);
            let gene = names.into_iter().find(|n| is_name(n));
            let slot = (
                string(r.chrom()),
                string(key),
                feature.clone(),
                forward,
                protein,
            );
            let g = *at.entry(slot).or_insert_with(|| {
                groups.push(Group {
                    gene: gene.unwrap_or_else(|| feature.clone()),
                    transcript: feature,
                    set,
                    protein_position: protein,
                    codon,
                    members: Vec::new(),
                });
                groups.len() - 1
            });
            let g = &mut groups[g];
            // One reference codon, or the two entries are not one place. A
            // record given twice is one change.
            let same = |m: &Member| m.snv == snv || (m.at, m.base) == (place, base);
            // Its bases lie along the contig in the direction of the strand.
            let astray = |m: &Member| {
                let along = pos.cmp(&snvs[m.snv].pos);
                place.cmp(&m.at) != if forward { along } else { along.reverse() }
            };
            if g.codon != codon || g.members.iter().any(|m| same(m) || astray(m)) {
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
                        // No share of a population is more than all of it.
                        let v = Some(v).filter(|v| is_frequency(v)).map(number);
                        if let Some(v) = v.filter(|v| *v <= 1.0) {
                            af = Some(af.map_or(v, |a| a.max(v)));
                        }
                    }
                }
            }
            snvs.push(Snv {
                chrom: string(r.chrom()),
                pos,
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
pub fn gt_text(gt: &Gt) -> String {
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
