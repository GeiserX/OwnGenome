//! `og comphet codons`: the SNVs of one codon read together.
//!
//! VEP annotates each record alone. When two SNVs of one codon sit on the
//! same copy of the gene, that copy holds one codon with both changes, which
//! can be a stop neither gives alone, or no stop where one alone gives one.
//! This lists each codon with two or more called SNVs ([`og_vcf::codon`]),
//! asks the reads which of the heterozygous ones share a copy, with the rules
//! of [`crate::comphet`], and writes the codon they make. A homozygous SNV
//! sits on every copy, so it needs no reads. Without an answer from the reads
//! the row says `unknown`: the codon applies only if the SNVs share a copy.
//!
//! The VEP annotation of each record is not changed.
//!
//! A VCF without the fields this reads still gives a file, with
//! [`UNAVAILABLE`] and the reason on its first line and no rows, so the table
//! of an earlier run never stands for this one.

use std::collections::{BTreeSet, HashMap};
use std::io::Write;

use og_io::AtomicFile;
use og_vcf::codon::{Copies, Group, Phase, Reading, Scan, scan};

use crate::args::Args;
use crate::comphet::{self, PROVENANCE_COLUMN, Pair, Reads, Var};

/// The columns of the table; the last one names the sample, as in the
/// compound-het pairs table.
pub const COLUMNS: [&str; 18] = [
    "GENE",
    "TRANSCRIPT",
    "TRANSCRIPT_SET",
    "PROTEIN_POSITION",
    "VARIANTS",
    "GENOTYPES",
    "CODON_REF",
    "PROTEIN_ALONE",
    "CODON_TOGETHER",
    "PROTEIN_TOGETHER",
    "EFFECT",
    "COPIES",
    "PHASE",
    "CIS_READS",
    "TRANS_READS",
    "PHASE_NOTE",
    "LOWEST_AF",
    "FREQ_TIER",
];

/// The first line of the table.
pub fn header() -> String {
    format!("{}\t{PROVENANCE_COLUMN}", COLUMNS.join("\t"))
}

/// The start of the first line of a file that holds no result; the reason
/// follows ([`og_vcf::codon::is_reason`]), then the header and no row. A file
/// without it is a table, and one without rows says that no codon holds two
/// SNVs.
pub const UNAVAILABLE: &str = "#unavailable: ";

/// The population frequency below which a variant is rare, as
/// `og vcf csq-rank` has it.
const RARE_AF: f64 = 0.01;

/// What the reads say of one pair.
type Verdicts = HashMap<(Var, Var), comphet::Row>;

fn var(s: &Scan, g: &Group, member: usize) -> Var {
    let v = &s.snvs[g.members[member].snv];
    (v.chrom.clone(), v.pos, v.ref_.clone(), v.alt.clone())
}

/// The key of a pair: the lower position first.
fn key(a: Var, b: Var) -> (Var, Var) {
    if a <= b { (a, b) } else { (b, a) }
}

/// Each pair of heterozygous SNVs of a codon once, sorted.
pub fn pairs(s: &Scan) -> Vec<Pair> {
    let mut out: Vec<Pair> = Vec::new();
    for g in &s.groups {
        for (a, b) in g.open_pairs(&s.snvs) {
            let (a, b) = key(var(s, g, a), var(s, g, b));
            out.push((g.gene.clone(), a, b));
        }
    }
    // One pair in two genes is phased once.
    out.sort_by(|x, y| (&x.1, &x.2).cmp(&(&y.1, &y.2)));
    out.dedup_by(|x, y| x.1 == y.1 && x.2 == y.2);
    out
}

/// The rare tier of the codon: a copy with every change is at most as common
/// as the rarest of them. That is an upper bound: `common` says that each
/// change is common alone, and the copy with all of them can still be rare.
fn tier(s: &Scan, afs: &[Option<f64>]) -> &'static str {
    let lowest = afs.iter().flatten().copied().fold(f64::INFINITY, f64::min);
    if !s.has_frequency {
        "none"
    } else if lowest < RARE_AF {
        "rare"
    } else if afs.iter().any(Option::is_none) {
        "unknown"
    } else {
        "common"
    }
}

/// Whether LOWEST_AF and FREQ_TIER are a pair the table can hold.
pub fn is_frequency(lowest: &str, tier: &str) -> bool {
    let af = lowest
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_sign_positive() && *v <= 1.0 && v.to_string() == lowest);
    match (tier, af) {
        ("none" | "unknown", None) => lowest == ".",
        ("rare", Some(v)) => v < RARE_AF,
        ("common" | "unknown", Some(v)) => v >= RARE_AF,
        _ => false,
    }
}

/// The note of a row whose phase rests on no count of reads: `hets` of its
/// `snvs` SNVs are heterozygous.
fn note_without_reads(phase: Phase, every_copy: bool, hets: usize, snvs: usize) -> &'static str {
    match phase {
        Phase::Cis if every_copy => "homozygous: on every copy",
        Phase::Cis if hets == 0 => {
            "homozygous: on every copy; the other SNV of this codon is not on this one"
        }
        Phase::Cis if hets == snvs => {
            "each is on another copy than a third SNV of this codon, so they share one"
        }
        Phase::Cis => "one of them is homozygous, so it is on every copy",
        Phase::Trans => "two alternate alleles of one base",
        Phase::Unknown => {
            "the phase of another SNV of this codon is unknown, or the pairs contradict"
        }
    }
}

/// Whether a row of `phase` can have these CIS_READS, TRANS_READS and
/// PHASE_NOTE: two counts that give the phase and its note, or no count and the
/// note for that. Where the reads were not asked, the note is the free text of
/// `--skip`.
pub fn is_evidence(
    [cis, trans, note]: [&str; 3],
    phase: Phase,
    every_copy: bool,
    hets: usize,
    snvs: usize,
) -> bool {
    if (cis, trans) == (".", ".") {
        let free = phase == Phase::Unknown && hets > 1 && !note.is_empty();
        return note == note_without_reads(phase, every_copy, hets, snvs)
            || (free && !note.chars().any(char::is_control));
    }
    let count = |s: &str| s.parse::<u32>().ok().filter(|n| n.to_string() == s);
    let (Some(cis), Some(trans)) = (count(cis), count(trans)) else {
        return false;
    };
    let (says, why) = comphet::verdict(cis.into(), trans.into());
    hets > 1 && says == phase.as_str() && why == note
}

/// One row of the table.
fn cells(s: &Scan, g: &Group, r: &Reading, verdicts: &Verdicts) -> [String; 18] {
    let snvs: Vec<_> = r
        .members
        .iter()
        .map(|&m| &s.snvs[g.members[m].snv])
        .collect();
    // In the order of the VCF on each contig, which is the order of members.
    let join = |f: &dyn Fn(usize) -> String| (0..snvs.len()).map(f).collect::<Vec<_>>().join(" + ");
    // The pair with the fewest reads of those the phase rests on.
    let read = g
        .open_pairs(&s.snvs)
        .into_iter()
        .filter(|(a, b)| r.members.contains(a) && r.members.contains(b))
        .filter_map(|(a, b)| verdicts.get(&key(var(s, g, a), var(s, g, b))))
        .filter(|v| v.phase == r.phase.as_str())
        .min_by_key(|v| v.counts.map_or(0, |(c, t)| c + t));
    let hets = r
        .members
        .iter()
        .filter(|&&m| s.snvs[g.members[m].snv].copies == Copies::One)
        .count();
    let count = |f: fn((u64, u64)) -> u64| {
        read.and_then(|v| v.counts)
            .map_or(".".to_owned(), |c| f(c).to_string())
    };
    let note = match read {
        Some(v) => v.note.clone(),
        None => note_without_reads(r.phase, r.every_copy, hets, r.members.len()).to_owned(),
    };
    let afs: Vec<Option<f64>> = snvs.iter().map(|v| v.af).collect();
    let lowest = afs.iter().flatten().copied().reduce(f64::min);
    let codon = |c: [u8; 3]| String::from_utf8_lossy(&c).into_owned();
    [
        g.gene.clone(),
        g.transcript.clone(),
        g.set.as_str().to_owned(),
        g.protein_position.to_string(),
        join(&|i| {
            let v = snvs[i];
            format!("{}:{} {}>{}", v.chrom, v.pos, v.ref_, v.alt)
        }),
        join(&|i| snvs[i].gt.clone()),
        codon(g.codon),
        join(&|i| g.protein(g.with(&[r.members[i]]))),
        r.together.map_or(".".to_owned(), |(c, _)| codon(c)),
        r.together.map_or(".".to_owned(), |(c, _)| g.protein(c)),
        r.together
            .map_or("as_alone", |(_, effect)| effect.as_str())
            .to_owned(),
        match r.phase {
            Phase::Cis if r.every_copy => "every",
            Phase::Cis => "one",
            _ => ".",
        }
        .to_owned(),
        r.phase.as_str().to_owned(),
        count(|c| c.0),
        count(|c| c.1),
        note,
        lowest.map_or(".".to_owned(), |v| v.to_string()),
        tier(s, &afs).to_owned(),
    ]
}

/// Every row of the table, in the order of the VCF.
pub fn rows(s: &Scan, verdicts: Vec<comphet::Row>) -> Vec<[String; 18]> {
    let verdicts: Verdicts = verdicts
        .into_iter()
        .map(|r| ((r.v1.clone(), r.v2.clone()), r))
        .collect();
    let mut out = Vec::new();
    for g in &s.groups {
        let phase = |a, b| match verdicts
            .get(&key(var(s, g, a), var(s, g, b)))
            .map(|v| v.phase)
        {
            Some("cis") => Phase::Cis,
            Some("trans") => Phase::Trans,
            _ => Phase::Unknown,
        };
        for r in g.readings(&s.snvs, phase) {
            out.push(cells(s, g, &r, &verdicts));
        }
    }
    out
}

/// The rows, or why there are none to give.
type Table = Result<Vec<[String; 18]>, String>;

/// Writes the table in one move, over the file of an earlier run.
fn write(path: &str, table: &Table, sample: &str) -> Result<(), String> {
    let fail = |e: std::io::Error| format!("cannot write {path}: {e}");
    let mut f = AtomicFile::create(path).map_err(fail)?;
    if let Err(why) = table {
        writeln!(f, "{UNAVAILABLE}{why}").map_err(fail)?;
    }
    writeln!(f, "{}", header()).map_err(fail)?;
    for r in table.iter().flatten() {
        writeln!(f, "{}\t{sample}", r.join("\t")).map_err(fail)?;
    }
    f.commit().map_err(fail)
}

/// `og comphet codons ARGS`: the exit code; a refused command line is exit 2.
/// A VCF without the CSQ fields this reads gives a note, a file that says so
/// ([`UNAVAILABLE`]) and exit 0.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    const USAGE: &str = "usage: og comphet codons --vcf VEP_VCF --out OUT --evidence-sample SAMPLE \
                         [--bam BAM] [--skip SKIP]";
    let refuse = |err: &mut dyn Write, e: &str| {
        let _ = writeln!(err, "{USAGE}\nog: error: {e}");
        2
    };
    let a = match Args::parse(
        argv,
        &["--vcf", "--out", "--bam", "--skip", "--evidence-sample"],
        &[],
    ) {
        Ok(a) => a,
        Err(e) => return refuse(err, &e),
    };
    let (vcf, path, sample) = match (
        a.required("--vcf"),
        a.required("--out"),
        a.required("--evidence-sample"),
    ) {
        (Ok(v), Ok(o), Ok(s)) => (v, o, s),
        (Err(e), ..) | (_, Err(e), _) | (.., Err(e)) => return refuse(err, &e),
    };
    let given = |k: &str| a.get(k).filter(|s| !s.is_empty());
    let (bam, skip) = (given("--bam"), given("--skip"));
    if bam.is_some() == skip.is_some() {
        return refuse(err, "give --bam or --skip REASON");
    }
    // Both are cells of the table.
    if [sample, skip.unwrap_or_default()]
        .iter()
        .any(|s| s.chars().any(char::is_control))
    {
        return refuse(err, "a tab or a line break in SAMPLE or REASON");
    }
    let run = || -> Result<Table, String> {
        let input = og_io::open(vcf).map_err(|e| format!("{vcf}: {e}"))?;
        let table = match scan(input).map_err(|e| format!("{vcf}: {e}"))? {
            Ok(s) => {
                let mut reads = bam.map(|b| Reads::open(b, true)).transpose()?;
                Ok(rows(&s, comphet::phase(pairs(&s), reads.as_mut(), skip)?))
            }
            Err(why) => Err(why),
        };
        write(path, &table, sample)?;
        Ok(table)
    };
    let rows = match run() {
        Ok(Ok(r)) => r,
        Ok(Err(why)) => {
            let _ = writeln!(
                out,
                "NOTE: SNVs that share a codon were not read together: {why}"
            );
            return 0;
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            return 2;
        }
    };
    // A codon can have several rows, one for each way to read it. It is one
    // place: contig, gene, transcript and position, as `scan` groups them.
    let codons = |keep: &dyn Fn(&[String; 18]) -> bool| -> BTreeSet<[&str; 4]> {
        let kept = rows.iter().filter(|r| keep(r));
        kept.map(|r| {
            let contig = r[4].split(':').next().unwrap_or_default();
            [contig, &r[0], &r[1], &r[3]]
        })
        .collect()
    };
    let changed = |phase: &str| codons(&|r| r[12] == phase && r[10] != "as_alone");
    let certain = changed("cis");
    let tail = skip.map_or(String::new(), |s| format!(" ({s})"));
    match writeln!(
        out,
        "SNVs that share a codon: {} codons; {} read differently together, {} may (phase unknown){tail}",
        codons(&|_| true).len(),
        certain.len(),
        changed("unknown").difference(&certain).count(),
    ) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            2
        }
    }
}
