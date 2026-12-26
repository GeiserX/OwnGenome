//! `og sv survivor-prep`: one caller's structural variants made ready for
//! SURVIVOR's merge in step 22, so that only a call the sample carries
//! counts as that caller's vote.
//!
//! SURVIVOR counts a caller as support for every record of its input,
//! whatever the genotype says. Before this verb, step 22 kept every record
//! whose FILTER was `PASS` or `.`, so a PASS Delly record genotyped `0/0`
//! (Delly tested the site and found the reference), a Delly call whose own
//! sample filter (FORMAT `FT`) says `LowQual`, or a CNVpytor segment no
//! quality rule had looked at, each made a Manta-only call read "2
//! callers". A record gives no vote when:
//!
//! - its FILTER is not `PASS` or `.`;
//! - its first sample's `FT` is there and is not `PASS` or `.`;
//! - its first sample's genotype calls an allele but no ALT: `0/0`, `0|0`,
//!   haploid `0`, `0/.`. A no-call (`./.`), a record without `GT` and a
//!   sites-only record keep their vote: nothing in them says the call is
//!   absent, and SURVIVOR writes `./.` itself;
//! - for `--caller cnvpytor`, its e-value (`pytorP1`) is not below
//!   0.01 (`MAX_EVAL`) or its share of MAPQ 0 reads (`pytorQ0`) is not below
//!   0.5 (`MAX_Q0`): the rule step 05's `og sv add-callers` applies to the same
//!   calls. A missing or unreadable value is no evidence, so the call does
//!   not vote;
//! - for `--caller delly`, a DEL or DUP longer than [`DEPTH_MIN_SIZE`] bp
//!   whose read depth (FORMAT `RDCN`) does not show the change, step 05's
//!   rule ([`depth_contradicts`]), with the normal copies on chrX and chrY
//!   set by `--sex` and `--par-bed` as there. As in step 05, the RDCN is
//!   first corrected for controls a contig end cut short or reference gaps
//!   ([`Rdcn::from_format_corrected`]), with the contig lengths of the
//!   input's `##contig` lines.
//!
//! An insertion has no orientation. Delly writes `CT=NtoN` on its
//! insertions, which SURVIVOR 1.0.7 reads as `++` strands, while an
//! insertion with no `CT` (every Manta insertion) gets `+-`; with the strand
//! rule on, the same insertion from both callers never merged. So `CT=NtoN`
//! is dropped from a kept insertion (`SVTYPE` INS, ALU, LINE1 or SVA), and
//! every insertion reaches SURVIVOR with its `+-` default.
//!
//! SURVIVOR takes a junction's orientation from INFO `CT` or `STRANDS` only,
//! and reads a breakend without them as `++`, whatever its brackets say
//! (Merge_VCF.cpp, 1.0.7). Manta writes neither, so the same junction from
//! Manta and Delly merged only when it was 3to3. A kept record with neither
//! gets `STRANDS` when its orientation is known: from the ALT brackets, or
//! from the `INV3` or `INV5` flag of Manta's converted inversions.
//!
//! The kept records are written as plain text with one sample column named
//! after the caller: SURVIVOR names its output columns after the input
//! samples, and three inputs that all name the sample would give one name
//! three times. A sites-only input gets `GT` `./.`. The header passes
//! through; a header without `GT` or without the CNVpytor tags is read the
//! same as one with them. A summary line goes to stderr.

use std::collections::HashMap;
use std::fmt;
use std::io::{self, BufRead, BufWriter, Write};

use og_filters::args::{self, ArgError, Spec};

use og_pedigree::Par;

use super::add_callers::{MAX_EVAL, MAX_Q0};
use super::consensus_check::breakend;
use super::{
    DEPTH_MIN_SIZE, Rdcn, Sex, SvKind, cnvpytor_exclusion, contig_length, delly_par,
    depth_contradicts, first_gt, info_value,
};

const USAGE: &str =
    "usage: og sv survivor-prep --caller NAME [--sex male|female] [--par-bed PAR.bed]
       IN.vcf[.gz]|- OUT.vcf|-
";

const SPEC: Spec = Spec {
    prog: "og sv survivor-prep",
    usage: USAGE,
    options: &["--caller", "--sex", "--par-bed"],
    positionals: &["IN", "OUT"],
    required: &["--caller"],
};

const GT_HEADER: &str = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">";

const STRANDS_HEADER: &str = "##INFO=<ID=STRANDS,Number=.,Type=String,Description=\"Strands of the junction, from the ALT brackets or INV3/INV5 (og sv survivor-prep)\">";

/// Why a record gives no vote.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoVote {
    /// FILTER is not `PASS` or `.`.
    Filter,
    /// The first sample's `FT` is not `PASS` or `.`.
    SampleFilter,
    /// The first sample's genotype calls an allele, none of them ALT.
    Reference,
    /// A CNVpytor call that fails the quality rule.
    Quality,
    /// A CNVpytor call on reference gaps, majority masked bands, or female chrY.
    Excluded,
    /// A long Delly DEL or DUP whose read depth does not show the change.
    Depth,
}

/// What step 05's read-depth rule for Delly needs: the sample's sex and
/// the pseudoautosomal regions.
#[derive(Debug, Clone)]
pub struct DellyDepth {
    pub sex: Sex,
    pub par: Par,
}

impl Default for DellyDepth {
    fn default() -> DellyDepth {
        DellyDepth {
            sex: Sex::Unknown,
            par: Par::default(),
        }
    }
}

/// Whether a Delly record is a DEL or DUP of more than [`DEPTH_MIN_SIZE`]
/// bp whose RDCN does not show the change ([`depth_contradicts`], as step
/// 05's `og sv add-callers` reads it). The RDCN is the one corrected with
/// `chrom_len`, the record's contig length from the header
/// ([`Rdcn::from_format_corrected`]); without it, the value Delly wrote.
/// Another type, or a POS or END that is not a whole number, is not
/// checked.
pub fn delly_depth_contradicts(fields: &[&str], d: &DellyDepth, chrom_len: Option<i64>) -> bool {
    let info = fields[7];
    let t = info_value(info, "SVTYPE");
    let kind = if t.starts_with("DUP") || fields[4].starts_with("<DUP") {
        SvKind::Dup
    } else if t == "DEL" || fields[4] == "<DEL>" {
        SvKind::Del
    } else {
        return false;
    };
    let int = |v: &str| {
        pycompat::num::parse_int(v)
            .ok()
            .and_then(|v| i64::try_from(v).ok())
    };
    let (Some(s), Some(e)) = (int(fields[1]), int(info_value(info, "END"))) else {
        return false;
    };
    let (keys, vals): (Vec<&str>, Vec<&str>) = if fields.len() > 9 {
        (
            fields[8].split(':').collect(),
            fields[9].split(':').collect(),
        )
    } else {
        (Vec::new(), Vec::new())
    };
    let rdcn = Rdcn::from_format_corrected(&keys, &vals, fields[0], s, e, chrom_len);
    let in_par = delly_par(fields[0], s, e, |chrom, pos| d.par.contains(chrom, pos));
    depth_contradicts(kind, fields[0], e - s, rdcn, d.sex, in_par)
}

/// Whether the genotype calls an allele (`0`, `1`, ...) but no ALT: `0/0`,
/// `0|0`, `0`, `0/.`. `./.`, `.` and an empty value call none.
pub fn reference_only(gt: &str) -> bool {
    let mut called_ref = false;
    for a in gt.split(['/', '|']) {
        if a.is_empty() || !a.bytes().all(|b| b.is_ascii_digit()) {
            continue;
        }
        if a.bytes().all(|b| b == b'0') {
            called_ref = true;
        } else {
            return false;
        }
    }
    called_ref
}

/// The value of the first sample's FORMAT key `key`, when FORMAT has it.
fn sample_value<'a>(fields: &[&'a str], key: &str) -> Option<&'a str> {
    if fields.len() < 10 {
        return None;
    }
    let i = fields[8].split(':').position(|k| k == key)?;
    Some(fields[9].split(':').nth(i).unwrap_or("."))
}

/// A number of INFO, or NaN (missing, a flag or not a number), which no
/// threshold passes.
fn info_number(info: &str, key: &str) -> f64 {
    pycompat::num::parse_float(info_value(info, key)).unwrap_or(f64::NAN)
}

/// `info` without `CT=NtoN` when the record is an insertion: an insertion
/// has no orientation, and SURVIVOR would read `NtoN` as `++` (see the
/// module notes).
pub fn unstranded_info(info: &str) -> String {
    if !matches!(info_value(info, "SVTYPE"), "INS" | "ALU" | "LINE1" | "SVA") {
        return info.to_owned();
    }
    let kept: Vec<&str> = info.split(';').filter(|f| *f != "CT=NtoN").collect();
    if kept.is_empty() {
        ".".to_owned()
    } else {
        kept.join(";")
    }
}

/// `info` with `STRANDS` when the record has neither `CT` nor `STRANDS` and
/// its orientation is known (see the module notes). An insertion has none.
/// `.` says that INFO is empty, so it goes.
fn with_strands(alt: &str, info: String) -> String {
    let has = |key: &str| {
        info.split(';')
            .any(|f| f == key || f.starts_with(&format!("{key}=")))
    };
    let kind = info_value(&info, "SVTYPE");
    if has("CT") || has("STRANDS") || matches!(kind, "INS" | "ALU" | "LINE1" | "SVA") {
        return info;
    }
    let strands = match breakend(alt) {
        Some((_, _, strands)) => strands,
        None if kind == "INV" && has("INV5") != has("INV3") => {
            if has("INV5") {
                "--"
            } else {
                "++"
            }
        }
        None => return info,
    };
    if matches!(info.as_str(), "" | ".") {
        return format!("STRANDS={strands}");
    }
    format!("{info};STRANDS={strands}")
}

/// Why the record `fields` (at least 8) gives no vote, or `None` when it
/// does. `cnvpytor` applies CNVpytor's quality and exclusion rules (with
/// `Sex::Unknown`; use [`verdict_with_sex`] when the sample's sex is known).
pub fn verdict(fields: &[&str], cnvpytor: bool) -> Option<NoVote> {
    verdict_with_sex(fields, cnvpytor, Sex::Unknown)
}

/// [`verdict`] with the sample's `sex`, applying [`cnvpytor_exclusion`]
/// (>50% masked bands, female chrY, and reference gaps via VCF INFO `pytorPN`
/// when present; step 05 supplies `pN` from step 18's table).
pub fn verdict_with_sex(fields: &[&str], cnvpytor: bool, sex: Sex) -> Option<NoVote> {
    if !matches!(fields[6], "PASS" | ".") {
        return Some(NoVote::Filter);
    }
    if let Some(ft) = sample_value(fields, "FT")
        && !matches!(ft, "PASS" | "." | "")
    {
        return Some(NoVote::SampleFilter);
    }
    if fields.len() >= 10 && reference_only(first_gt(fields)) {
        return Some(NoVote::Reference);
    }
    if cnvpytor {
        let info = fields[7];
        let ok = info_number(info, "pytorP1") < MAX_EVAL && info_number(info, "pytorQ0") < MAX_Q0;
        if !ok {
            return Some(NoVote::Quality);
        }
        let int = |v: &str| pycompat::num::parse_int(v).ok();
        let (start, end) = match (int(fields[1]), int(info_value(info, "END"))) {
            (Some(s), Some(e)) => (s, e),
            _ => (0, 0),
        };
        let pn = pycompat::num::parse_float(info_value(info, "pytorPN"))
            .ok()
            .filter(|v| v.is_finite());
        if cnvpytor_exclusion(fields[0], start, end, pn, sex).is_some() {
            return Some(NoVote::Excluded);
        }
    }
    None
}

/// What one run read and kept.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Counts {
    pub records: usize,
    pub kept: usize,
    pub filter: usize,
    pub sample_filter: usize,
    pub reference: usize,
    pub quality: usize,
    pub excluded: usize,
    pub depth: usize,
}

impl fmt::Display for Counts {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} records, {} vote; no vote: {} FILTER not PASS, {} sample FT not PASS, {} genotyped reference",
            self.records, self.kept, self.filter, self.sample_filter, self.reference
        )?;
        if self.quality > 0 {
            write!(f, ", {} below CNVpytor's quality rule", self.quality)?;
        }
        if self.excluded > 0 {
            write!(
                f,
                ", {} on gaps, masked bands or female chrY",
                self.excluded
            )?;
        }
        if self.depth > 0 {
            write!(
                f,
                ", {} longer than {DEPTH_MIN_SIZE} bp whose read depth (RDCN) does not show the change",
                self.depth
            )?;
        }
        Ok(())
    }
}

/// A failure that ends the run with exit 1.
#[derive(Debug)]
pub enum Error {
    Read(String, io::Error),
    Write(String, io::Error),
    Short(String, usize),
    Par(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Read(p, e) => write!(f, "cannot read {p}: {e}"),
            Error::Write(p, e) => write!(f, "cannot write {p}: {e}"),
            Error::Short(p, n) => write!(f, "{p} line {n}: a record needs at least 8 columns"),
            Error::Par(m) => write!(f, "{m}"),
        }
    }
}

/// Reads `input` (named `path`, for messages) and writes the records that
/// vote to `out`, with one sample column named `caller`; Delly's depth rule
/// with no sex and no PAR file.
pub fn prep(
    input: impl BufRead,
    path: &str,
    caller: &str,
    out: &mut impl Write,
) -> Result<Counts, Error> {
    prep_with(input, path, caller, &DellyDepth::default(), out)
}

/// [`prep`] with the sex and PARs of Delly's depth rule.
pub fn prep_with(
    input: impl BufRead,
    path: &str,
    caller: &str,
    depth: &DellyDepth,
    out: &mut impl Write,
) -> Result<Counts, Error> {
    let w = |e| Error::Write("the output".to_owned(), e);
    let cnvpytor = caller == "cnvpytor";
    let delly = caller == "delly";
    let mut c = Counts::default();
    let mut sites = false;
    let mut has_gt = false;
    let mut has_strands = false;
    // The header's contig lengths, for Delly's corrected RDCN.
    let mut lens: HashMap<String, i64> = HashMap::new();
    for (i, line) in input.lines().enumerate() {
        let line = line.map_err(|e| Error::Read(path.to_owned(), e))?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        if line.starts_with("##") {
            has_gt |= line.starts_with("##FORMAT=<ID=GT,");
            has_strands |= line.starts_with("##INFO=<ID=STRANDS,");
            if let Some((id, len)) = contig_length(line) {
                lens.insert(id.to_owned(), len);
            }
            writeln!(out, "{line}").map_err(w)?;
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if line.starts_with("#CHROM") {
            sites = f.len() < 10;
            if sites && !has_gt {
                writeln!(out, "{GT_HEADER}").map_err(w)?;
            }
            if !has_strands {
                writeln!(out, "{STRANDS_HEADER}").map_err(w)?;
            }
            let head = f.get(..8).unwrap_or(&f).join("\t");
            writeln!(out, "{head}\tFORMAT\t{caller}").map_err(w)?;
            continue;
        }
        if f.len() < 8 {
            return Err(Error::Short(path.to_owned(), i + 1));
        }
        c.records += 1;
        let why = verdict_with_sex(&f, cnvpytor, depth.sex).or_else(|| {
            (delly && delly_depth_contradicts(&f, depth, lens.get(f[0]).copied()))
                .then_some(NoVote::Depth)
        });
        match why {
            Some(NoVote::Filter) => c.filter += 1,
            Some(NoVote::SampleFilter) => c.sample_filter += 1,
            Some(NoVote::Reference) => c.reference += 1,
            Some(NoVote::Quality) => c.quality += 1,
            Some(NoVote::Excluded) => c.excluded += 1,
            Some(NoVote::Depth) => c.depth += 1,
            None => {
                c.kept += 1;
                let info = with_strands(f[4], unstranded_info(f[7]));
                let site = [&f[..7], &[info.as_str()]].concat().join("\t");
                if sites || f.len() < 10 {
                    writeln!(out, "{site}\tGT\t./.").map_err(w)?;
                } else {
                    writeln!(out, "{site}\t{}\t{}", f[8], f[9]).map_err(w)?;
                }
            }
        }
    }
    out.flush().map_err(w)?;
    Ok(c)
}

/// Runs the verb on files: `out_path` `-` is stdout.
fn run(
    input: &str,
    out_path: &str,
    caller: &str,
    depth: &DellyDepth,
    stdout: &mut dyn Write,
) -> Result<Counts, Error> {
    let reader = og_io::open(input).map_err(|e| Error::Read(input.to_owned(), e))?;
    if out_path == "-" {
        let mut w = BufWriter::new(stdout);
        return prep_with(reader, input, caller, depth, &mut w);
    }
    // Written beside the target and renamed, so a failed run leaves no
    // half file for SURVIVOR to read.
    let mut file =
        og_io::AtomicFile::create(out_path).map_err(|e| Error::Write(out_path.to_owned(), e))?;
    let c = prep_with(reader, input, caller, depth, &mut file)?;
    file.commit()
        .map_err(|e| Error::Write(out_path.to_owned(), e))?;
    Ok(c)
}

/// `og sv survivor-prep --caller NAME IN OUT`: exit 0, 1 for an input or
/// output problem, 2 for a usage error.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let p = match args::parse(&SPEC, argv) {
        Ok(p) => p,
        Err(ArgError::Help) => {
            let _ = write!(out, "{USAGE}");
            return 0;
        }
        Err(ArgError::Usage(m)) => {
            let _ = writeln!(err, "{USAGE}og sv survivor-prep: error: {m}");
            return 2;
        }
    };
    let caller = p.get("--caller").unwrap_or("");
    if caller.is_empty() || caller.bytes().any(|b| b.is_ascii_whitespace() || b == b':') {
        let _ = writeln!(
            err,
            "{USAGE}og sv survivor-prep: error: argument --caller: a caller name is one word, got {caller:?}"
        );
        return 2;
    }
    let sex = match p.get("--sex").unwrap_or("") {
        "unknown" => Some(Sex::Unknown),
        s => Sex::parse(s),
    };
    let Some(sex) = sex else {
        let _ = writeln!(
            err,
            "{USAGE}og sv survivor-prep: error: argument --sex: male, female or unknown, got {:?}",
            p.get("--sex").unwrap_or("")
        );
        return 2;
    };
    let par = match Par::read(p.get("--par-bed")) {
        Ok(par) => par,
        Err(d) => {
            let _ = writeln!(err, "ERROR: {}", Error::Par(d.lines.join("\n")));
            return 1;
        }
    };
    match run(&p.pos[0], &p.pos[1], caller, &DellyDepth { sex, par }, out) {
        Ok(c) => {
            let _ = writeln!(err, "og sv survivor-prep {caller}: {c}");
            0
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            1
        }
    }
}
