//! The command lines of `og clinvar`.
//!
//! ```text
//! og clinvar join-adjacent --mode prepare|finish|tag|build [--fasta REF] [--calls VCF [--genes GTF]] [--window N] [VCF]
//! og clinvar hits [--with-call-evidence | --table] [HITS_VCF]
//! og clinvar deep-intronic [--no-gvcf] [--min-gq N] [--min-dp N] [--contigs FILE] SITES VCF_CALLS GVCF_CALLS
//! og clinvar conflicting-subset [CLINVAR_VCF]
//! og clinvar conflicting-hits [--min-gq N] [--min-dp N] [--skip WHY | HITS_VCF]
//! og clinvar ref-check --log NORM_LOG [--label NAME] NORMALISED_VCF
//! ```
//!
//! `join-adjacent`, `hits` and the two `conflicting-` verbs read standard input when the VCF is missing, and
//! any VCF given as `-` is standard input; plain, gzip and BGZF input are read
//! alike. `-h` or `--help` before any `--` prints the usage and the defaults on
//! stdout, exit 0. A refused command line is exit 2, a file that cannot be
//! read or written exit 1.

use std::fmt::Display;
use std::io::{self, BufRead, BufWriter, Write};

use og_intervals::fasta::Indexed;

use crate::join::{self, Mode, WINDOW};
use crate::{CallFloor, conflicting, hits, refcheck, sites};

const USAGE: &str = "usage: og clinvar join-adjacent --mode prepare|finish|tag|build [--fasta REF] [--calls VCF [--genes GTF]] [--window N] [VCF]
       og clinvar hits [--with-call-evidence | --table] [HITS_VCF]
       og clinvar deep-intronic [--no-gvcf] [--min-gq N] [--min-dp N] [--contigs FILE] SITES VCF_CALLS GVCF_CALLS
       og clinvar conflicting-subset [CLINVAR_VCF]
       og clinvar conflicting-hits [--min-gq N] [--min-dp N] [--skip WHY | HITS_VCF]
       og clinvar ref-check --log NORM_LOG [--label NAME] NORMALISED_VCF";

/// The usage, then each option's meaning and default: what `--help` prints.
fn help() -> String {
    format!(
        "{USAGE}

  --mode M      join-adjacent: prepare, finish, tag or build
  --fasta REF   join-adjacent --mode build: the reference FASTA (indexed)
  --calls VCF   join-adjacent --mode tag: the sample's split calls; a hit with a called neighbour within the window gets PGP_NEIGHBOUR
  --genes GTF   join-adjacent --mode tag --calls: GENCODE gene lines; a neighbour outside the hit's gene is left out, and without it each neighbour is marked gene_unchecked
  --window N    join-adjacent: join two records when the second starts at most N bases after the first ends (default {WINDOW})
  --min-gq N    deep-intronic: the call floor, the lowest GQ of a plain reference call, never below 20; conflicting-hits: a call with a lower GQ is low confidence (default 30)
  --min-dp N    deep-intronic: the depth floor, the lowest DP of a plain reference call; conflicting-hits: a call with a lower DP is low confidence (default 10)
  --skip WHY    conflicting-hits: the subset was not checked; write '# not checked: WHY' and the header, no row
  --with-call-evidence  hits: append the clinical confirmation reason and the nearby-call note as columns 14 and 15
  --table       hits: write step 06's hits table instead: a header, the record's chrom, pos, ref, alt, genotype (GT),
                clinvar_id, geneinfo, clnsig and clnrevstat, then zygosity, combined_allele, dp, gq,
                low_confidence, confirmation, clndn, part_of and neighbour
  --no-gvcf     deep-intronic: there is no gVCF, so a site with no record is a no call
  --contigs FILE deep-intronic: the contigs the input's headers declare, one a line; a site on another contig is not assessed (not in the input), not an uncalled site
  --log FILE    ref-check: the standard error of bcftools norm -c w -f REF over the ClinVar file
  --label NAME  ref-check: the file to name in the messages (default: NORMALISED_VCF)
  join-adjacent, hits, conflicting-subset and conflicting-hits read standard input when the VCF is missing; any VCF given as - is standard input.
  conflicting-subset keeps the records of a ClinVar VCF whose CLNSIG is conflicting and whose CLNSIGCONF counts a Pathogenic or Likely_pathogenic submission.
  ref-check exits 1 when the ClinVar file is not on the run's reference build: its ##reference= line names GRCh37 or hg19, or more than 1 in 100 of its records have a REF the reference lacks.
"
    )
}

fn refuse(msg: &str) -> u8 {
    eprintln!("{USAGE}");
    eprintln!("og clinvar: error: {msg}");
    2
}

fn fail(what: &str, e: &dyn Display) -> u8 {
    eprintln!("og clinvar {what}: {e}");
    1
}

/// Options with a value, flags, and the other words in order.
struct Line {
    values: Vec<(&'static str, String)>,
    flags: Vec<&'static str>,
    files: Vec<String>,
}

impl Line {
    fn parse(
        args: &[String],
        valued: &[&'static str],
        flags: &[&'static str],
    ) -> Result<Line, String> {
        let mut l = Line {
            values: Vec::new(),
            flags: Vec::new(),
            files: Vec::new(),
        };
        let mut it = args.iter();
        while let Some(w) = it.next() {
            let (name, inline) = match w.split_once('=') {
                Some((n, v)) if n.starts_with("--") => (n, Some(v.to_owned())),
                _ => (w.as_str(), None),
            };
            if let Some(&k) = valued.iter().find(|&&k| k == name) {
                let v = match inline {
                    Some(v) => v,
                    None => it
                        .next()
                        .cloned()
                        .ok_or_else(|| format!("argument {k}: expected one argument"))?,
                };
                l.values.retain(|(n, _)| *n != k);
                l.values.push((k, v));
            } else if let Some(&k) = flags.iter().find(|&&k| k == name && inline.is_none()) {
                l.flags.push(k);
            } else if w.starts_with("--") {
                return Err(format!("unrecognized arguments: {w}"));
            } else {
                l.files.push(w.clone());
            }
        }
        Ok(l)
    }

    fn get(&self, k: &str) -> Option<&str> {
        self.values
            .iter()
            .find(|(n, _)| *n == k)
            .map(|(_, v)| v.as_str())
    }

    /// A whole-number option, or its default.
    fn number(&self, k: &str, default: u64) -> Result<u64, String> {
        match self.get(k) {
            None => Ok(default),
            Some(v) => v
                .parse()
                .ok()
                .filter(|_| v.bytes().all(|c| c.is_ascii_digit()))
                .ok_or_else(|| format!("argument {k}: '{v}' is not a whole number")),
        }
    }
}

/// Standard input for `None` or `-`, else the file.
fn input(path: Option<&str>) -> io::Result<Box<dyn BufRead>> {
    match path {
        None | Some("-") => og_io::reader(io::stdin()),
        Some(p) => og_io::open(p),
    }
}

/// Runs `og clinvar <verb> ...` and returns the exit code.
pub fn main(args: &[String]) -> u8 {
    let stdout = io::stdout();
    let mut out = BufWriter::with_capacity(1 << 16, stdout.lock());
    run_to(args, &mut out)
}

/// Runs `og clinvar <verb> ...`, writing standard output to `out`.
pub fn run_to(args: &[String], out: &mut impl Write) -> u8 {
    // A help word after `--` is an argument, as in og's own help rule.
    if args
        .iter()
        .take_while(|a| *a != "--")
        .any(|a| a == "-h" || a == "--help")
    {
        let _ = write!(out, "{}", help());
        return 0;
    }
    let Some(verb) = args.first() else {
        return refuse("the following arguments are required: verb");
    };
    let rest = &args[1..];
    let code = match verb.as_str() {
        "join-adjacent" => join_adjacent(rest, out),
        "hits" => match Line::parse(rest, &[], &["--with-call-evidence", "--table"]) {
            Err(e) => return refuse(&e),
            Ok(l) if l.files.len() > 1 => return refuse("og clinvar hits reads one hits VCF"),
            Ok(l) if l.flags.contains(&"--table") && l.flags.contains(&"--with-call-evidence") => {
                return refuse("argument --table: not allowed with argument --with-call-evidence");
            }
            Ok(l) => match input(l.files.first().map(String::as_str)) {
                Err(e) => fail("hits", &e),
                Ok(i) if l.flags.contains(&"--table") => {
                    hits::write_table(i, out).map_or_else(|e| fail("hits", &e), |()| 0)
                }
                Ok(i) => hits::write_hits(i, out, l.flags.contains(&"--with-call-evidence"))
                    .map_or_else(|e| fail("hits", &e), |()| 0),
            },
        },
        "deep-intronic" => deep_intronic(rest, out),
        "conflicting-subset" => match Line::parse(rest, &[], &[]) {
            Err(e) => return refuse(&e),
            Ok(l) if l.files.len() > 1 => {
                return refuse("conflicting-subset reads one ClinVar VCF");
            }
            Ok(l) => match input(l.files.first().map(String::as_str)) {
                Err(e) => fail("conflicting-subset", &e),
                Ok(i) => conflicting::subset(i, out)
                    .map_or_else(|e| fail("conflicting-subset", &e), |()| 0),
            },
        },
        "conflicting-hits" => conflicting_hits(rest, out),
        "ref-check" => ref_check(rest, out),
        other => return refuse(&format!("unknown clinvar verb '{other}'")),
    };
    match out.flush() {
        Err(e) if code == 0 => fail(verb, &e),
        _ => code,
    }
}

fn join_adjacent(args: &[String], out: &mut impl Write) -> u8 {
    let l = match Line::parse(
        args,
        &["--mode", "--fasta", "--calls", "--genes", "--window"],
        &[],
    ) {
        Ok(l) => l,
        Err(e) => return refuse(&e),
    };
    let window = match l.number("--window", WINDOW) {
        Ok(w) => w,
        Err(e) => return refuse(&e),
    };
    if l.files.len() > 1 {
        return refuse("join-adjacent reads one VCF");
    }
    let mode = l.get("--mode");
    match (mode, l.get("--fasta")) {
        (Some("build"), None) => return refuse("--mode build needs --fasta"),
        (Some("prepare" | "finish" | "tag"), Some(_)) => {
            return refuse("--fasta goes with --mode build only");
        }
        (None, _) => return refuse("the following arguments are required: --mode"),
        (Some(m), _) if !["prepare", "finish", "tag", "build"].contains(&m) => {
            return refuse(&format!(
                "argument --mode: invalid choice: '{m}' (choose from prepare, finish, tag, build)"
            ));
        }
        _ => {}
    }
    if l.get("--calls").is_some() && mode != Some("tag") {
        return refuse("--calls goes with --mode tag only");
    }
    if l.get("--genes").is_some() && l.get("--calls").is_none() {
        return refuse("--genes goes with --mode tag --calls only");
    }
    let what = "join-adjacent";
    let input = match input(l.files.first().map(String::as_str)) {
        Ok(i) => i,
        Err(e) => return fail(what, &e),
    };
    let done = match (mode, l.get("--fasta")) {
        (Some("prepare"), _) => {
            join::join(Mode::Prepare, window, input, out).map_err(|e| e.to_string())
        }
        (Some("finish"), _) => join::finish(input, out).map_err(|e| e.to_string()),
        (Some("tag"), _) => {
            let genes = l.get("--genes").map(|g| {
                og_io::open(g)
                    .and_then(join::Genes::read)
                    .map_err(|e| format!("{g}: {e}"))
            });
            match (
                l.get("--calls").map(og_io::open).transpose(),
                genes.transpose(),
            ) {
                (Ok(calls), Ok(genes)) => join::tag_near(input, window, calls, genes.as_ref(), out)
                    .map_err(|e| e.to_string()),
                (Err(e), _) => Err(format!("{}: {e}", l.get("--calls").unwrap_or_default())),
                (_, Err(e)) => Err(e),
            }
        }
        (Some("build"), Some(fasta)) => match Indexed::open(fasta) {
            Ok(mut ix) => {
                join::join(Mode::Build(&mut ix), window, input, out).map_err(|e| e.to_string())
            }
            Err(e) => Err(format!("{fasta}: {e}")),
        },
        _ => unreachable!("the mode was checked above"),
    };
    done.map_or_else(|e| fail(what, &e), |()| 0)
}

fn deep_intronic(args: &[String], out: &mut impl Write) -> u8 {
    let l = match Line::parse(args, &["--min-gq", "--min-dp", "--contigs"], &["--no-gvcf"]) {
        Ok(l) => l,
        Err(e) => return refuse(&e),
    };
    let min_gq = match l.number("--min-gq", 30) {
        Ok(v) => v,
        Err(e) => return refuse(&e),
    };
    let min_dp = match l.number("--min-dp", 10) {
        Ok(v) => v,
        Err(e) => return refuse(&e),
    };
    let [s, v, g] = l.files.as_slice() else {
        return refuse("deep-intronic takes SITES VCF_CALLS GVCF_CALLS");
    };
    let mut texts = Vec::new();
    for p in [s, v, g] {
        let mut buf = Vec::new();
        match input(Some(p)).and_then(|mut i| i.read_to_end(&mut buf)) {
            Ok(_) => texts.push(buf),
            Err(e) => return fail("deep-intronic", &format!("{p}: {e}")),
        }
    }
    let contigs = match l.get("--contigs") {
        None => None,
        Some(p) => {
            let mut buf = Vec::new();
            if let Err(e) = input(Some(p)).and_then(|mut i| i.read_to_end(&mut buf)) {
                return fail("deep-intronic", &format!("{p}: {e}"));
            }
            let names: Vec<Vec<u8>> = buf
                .split(|&c| c == b'\n')
                .map(|l| l.strip_suffix(b"\r").unwrap_or(l).trim_ascii().to_vec())
                .filter(|l| !l.is_empty())
                .collect();
            (!names.is_empty()).then_some(names)
        }
    };
    let o = sites::Options {
        min_gq: l.get("--min-gq").unwrap_or("30").to_owned(),
        min_gq_value: min_gq,
        min_dp: l.get("--min-dp").unwrap_or("10").to_owned(),
        min_dp_value: min_dp,
        gvcf: !l.flags.contains(&"--no-gvcf"),
        contigs,
    };
    sites::deep_intronic(&texts[0], &texts[1], &texts[2], &o, out)
        .map_or_else(|e| fail("deep-intronic", &e), |()| 0)
}

fn conflicting_hits(args: &[String], out: &mut impl Write) -> u8 {
    let l = match Line::parse(args, &["--min-gq", "--min-dp", "--skip"], &[]) {
        Ok(l) => l,
        Err(e) => return refuse(&e),
    };
    let (gq, dp) = match (l.number("--min-gq", 30), l.number("--min-dp", 10)) {
        (Ok(g), Ok(d)) => (g, d),
        (Err(e), _) | (_, Err(e)) => return refuse(&e),
    };
    let skip = l.get("--skip");
    match (skip, l.files.len()) {
        (Some(_), n) if n > 0 => {
            return refuse("conflicting-hits takes --skip or a hits VCF, not both");
        }
        (Some(w), _) if w.trim().is_empty() => return refuse("argument --skip: say why"),
        (_, n) if n > 1 => return refuse("conflicting-hits reads one hits VCF"),
        _ => {}
    }
    let floor = CallFloor {
        gq: gq as f64,
        dp: dp as f64,
    };
    let what = "conflicting-hits";
    let input = match skip {
        Some(_) => None,
        None => match input(l.files.first().map(String::as_str)) {
            Ok(i) => Some(i),
            Err(e) => return fail(what, &e),
        },
    };
    conflicting::table(input, skip, &floor, out).map_or_else(|e| fail(what, &e), |()| 0)
}

fn ref_check(args: &[String], out: &mut impl Write) -> u8 {
    let l = match Line::parse(args, &["--log", "--label"], &[]) {
        Ok(l) => l,
        Err(e) => return refuse(&e),
    };
    let Some(log) = l.get("--log") else {
        return refuse("the following arguments are required: --log");
    };
    let [vcf] = l.files.as_slice() else {
        return refuse("ref-check reads one normalised ClinVar VCF");
    };
    let label = l.get("--label").unwrap_or(vcf);
    let what = "ref-check";
    let read = input(Some(vcf))
        .map_err(|e| format!("{vcf}: {e}"))
        .and_then(|v| {
            let g = og_io::open(log).map_err(|e| format!("{log}: {e}"))?;
            refcheck::read(v, g).map_err(|e| e.to_string())
        });
    let c = match read {
        Ok(c) => c,
        Err(e) => return fail(what, &e),
    };
    match refcheck::verdict(&c) {
        Ok(()) => writeln!(
            out,
            "ClinVar build check of {label}: {} of {} records have a REF the reference lacks{}",
            c.mismatches,
            c.records,
            c.reference
                .as_deref()
                .map_or_else(String::new, |r| format!("; ##reference={r}"))
        )
        .map_or_else(|e| fail(what, &e), |()| 0),
        Err(why) => {
            eprintln!("ERROR: {label} is refused: {why}.");
            eprintln!(
                "  Matching its CHROM, POS, REF and ALT would miss true hits and report alleles at other loci."
            );
            eprintln!(
                "  Use the GRCh38 ClinVar that scripts/setup.sh installs (clinvar/clinvar_pathogenic_chr.vcf.gz)."
            );
            1
        }
    }
}
