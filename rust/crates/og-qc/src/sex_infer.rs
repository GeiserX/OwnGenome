//! `og qc infer-sex`: the sex goleft indexcov's copy numbers say, from the
//! BAM index alone (step 16).
//!
//! ```text
//! og qc infer-sex --indexcov indexcov-indexcov.ped --sample S [--out S_sex_check.tsv]
//! ```
//!
//! Male is chrX 1 and chrY 1, female chrX 2 and chrY 0, each within
//! [`CN_TOLERANCE`]. One chrX with a chrY between the two is male as well:
//! some blood cells of many older men have lost the Y, and step 33 calls such
//! a man male too and measures the loss. One chrX with about two chrY is
//! male too, as in 47,XYY. Anything else is `unknown`: 45,X, 47,XXY, a mixed
//! sample. goleft's own `sex` column is never read: it is `int(0.5 + CNchrX)`
//! (goleft 0.2.6, `indexcov.go`), so it calls 45,X male and 47,XXY female.
//!
//! The copy numbers count only for a whole genome with even coverage. A
//! slice, a panel or an exome moves them, so there the sex is `unknown` and
//! `assessed` is `no`: the declared sex was not checked, which is not the
//! same as a genome that disagrees with it. The callers stop on the second
//! and warn on the first.
//!
//! The table has one row: `inferred_sex`, `CNchrX`, `CNchrY`, `assessed`
//! (`yes` or `no`) and `reason`. No cell is ever empty (`NA`).

use crate::sex_loss::Sex;
use std::io::{self, Write};

/// A copy number within this of a whole number is that number. The same 0.3
/// `og qc sample` uses to name a karyotype (docs/33-sample-qc.md).
/// OwnGenome's threshold.
pub const CN_TOLERANCE: f64 = 0.3;
/// goleft counts the autosome bins of 16 kb whose depth over the sample's
/// median lies within 0.85 to 1.15 (`bins.in`) and outside it (`bins.out`).
/// More bins out than in means uneven coverage. OwnGenome's threshold: whole
/// genomes of about 30x give about 0.1.
pub const MAX_BINS_OUT_PER_IN: f64 = 1.0;
/// A whole genome has at least this many autosome bins at or above 0.15 of
/// its median depth (`bins.in + bins.out - bins.lo`). goleft counts a
/// chromosome's bins only up to its last read, so a slice of one chromosome
/// passes the rule above; this one refuses it. OwnGenome's threshold: 1.6 Gb,
/// 57% of the 175,411 autosome bins goleft gives on GRCh38.
pub const MIN_COVERED_BINS: u64 = 100_000;
/// Floating-point slack, so 0.70 and 1.30 count as within [`CN_TOLERANCE`]
/// of 1, as written.
const CN_EPSILON: f64 = 1e-9;

/// The reason of a male call on one chrX and a chrY between 0.3 and 0.7.
const REDUCED_Y: &str = "one chrX and less than one chrY: this can be loss of Y in blood cells, common with age, but a 45,X/46,XY mosaic is not excluded";

/// The reason of a male call on one chrX and about two chrY.
const TWO_Y: &str = "one chrX and about two chrY: this fits 47,XYY, and only a karyotype can confirm it. The steps that use the sex go on as male. Steps 37 and 45 have not been checked on data with two chrY: if the two copies differ, a Y-STR value can be wrong";

/// The `.ped` row of one sample: the copy numbers (`NA` when goleft wrote
/// none) and the bin counts that say whether the BAM is a whole genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Coverage {
    pub cn_x: String,
    pub cn_y: String,
    pub bins_in: Option<u64>,
    pub bins_out: Option<u64>,
    pub bins_lo: Option<u64>,
}

/// What the copy numbers say.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Call {
    pub sex: Option<Sex>,
    /// The copy numbers could be read, so `sex: None` is a finding.
    pub assessed: bool,
    pub reason: String,
}

/// Reads goleft's `.ped`: a header and one row, the columns by name. goleft
/// names a row after the BAM's read group, not after `sample`, so with
/// several rows the sample's is not known and the file is refused.
pub fn coverage(text: &str, file: &str, sample: &str) -> Result<Coverage, String> {
    // A bare carriage return ends a line too, so it cannot hide a row.
    let text = text.replace('\r', "\n");
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head: Vec<&str> = lines
        .next()
        .unwrap_or("")
        .trim_start_matches('#')
        .split('\t')
        .map(str::trim)
        .collect();
    let rows: Vec<Vec<&str>> = lines
        .map(|l| l.split('\t').map(str::trim).collect())
        .collect();
    let cell = |row: &[&str], names: &[&str]| {
        names
            .iter()
            .find_map(|n| head.iter().position(|h| h == n))
            .and_then(|i| row.get(i).copied())
            .filter(|v| !v.is_empty())
            .map(str::to_owned)
    };
    let row = match rows.as_slice() {
        [] => return Err(format!("{file} has no sample row")),
        [row] => row,
        _ => {
            let who: Vec<String> = rows
                .iter()
                .map(|r| cell(r, &["sample_id"]).unwrap_or_else(|| "?".to_owned()))
                .collect();
            return Err(format!(
                "{file} holds {} samples ({}); this step needs the sex check of {sample} alone: run scripts/16-indexcov.sh {sample}",
                rows.len(),
                who.join(", ")
            ));
        }
    };
    // goleft leaves out the column of a chromosome that has no bins.
    let cn = |names: &[&str]| cell(row, names).unwrap_or_else(|| "NA".to_owned());
    let count = |name: &str| cell(row, &[name]).and_then(|v| v.parse().ok());
    Ok(Coverage {
        cn_x: cn(&["CNchrX", "CNX"]),
        cn_y: cn(&["CNchrY", "CNY"]),
        bins_in: count("bins.in"),
        bins_out: count("bins.out"),
        bins_lo: count("bins.lo"),
    })
}

/// Whether a copy number reads as `whole`: within [`CN_TOLERANCE`] of it, the
/// limit included. The karyotype of the reports uses it too, so the sex and
/// the karyotype agree on the limits.
pub fn near(n: f64, whole: f64) -> bool {
    (n - whole).abs() <= CN_TOLERANCE + CN_EPSILON
}

/// Whether the BAM is a whole genome with even coverage, so that its copy
/// numbers count at all; else why not. A whole genome can still lack one of
/// the two numbers: goleft leaves out a chromosome with no reads.
pub fn whole_genome(c: &Coverage) -> Result<(), String> {
    let (Some(inside), Some(out), Some(lo)) = (c.bins_in, c.bins_out, c.bins_lo) else {
        return Err(
            "goleft gave no bin counts, so the BAM cannot be shown to be a whole genome".to_owned(),
        );
    };
    let covered = inside.saturating_add(out).saturating_sub(lo);
    if covered < MIN_COVERED_BINS {
        return Err(format!(
            "the BAM is not a whole genome: {covered} autosome bins of 16 kb hold reads, fewer than {MIN_COVERED_BINS}"
        ));
    }
    if inside == 0 || out as f64 / inside as f64 > MAX_BINS_OUT_PER_IN {
        return Err(format!(
            "the coverage is not even across the genome: {out} autosome bins off the median depth, {inside} on it"
        ));
    }
    Ok(())
}

/// The sex of a row, whether it could be assessed, and why.
pub fn call(c: &Coverage) -> Call {
    let not_assessed = |reason: String| Call {
        sex: None,
        assessed: false,
        reason,
    };
    if let Err(why) = whole_genome(c) {
        return not_assessed(why);
    }
    // goleft writes -9 for a value it does not have.
    let number = |v: &str| v.parse::<f64>().ok().filter(|n| n.is_finite() && *n >= 0.0);
    let (Some(x), Some(y)) = (number(&c.cn_x), number(&c.cn_y)) else {
        return not_assessed("goleft gave no copy number for chrX or chrY".to_owned());
    };
    let (sex, reason) = if near(x, 1.0) && near(y, 1.0) {
        (Some(Sex::Male), "one chrX and one chrY")
    } else if near(x, 1.0) && y > CN_TOLERANCE + CN_EPSILON && y < 1.0 {
        (Some(Sex::Male), REDUCED_Y)
    } else if near(x, 1.0) && near(y, 2.0) {
        (Some(Sex::Male), TWO_Y)
    } else if near(x, 2.0) && near(y, 0.0) {
        (Some(Sex::Female), "two chrX and no chrY")
    } else {
        (
            None,
            "the copy numbers fit neither one chrX and one chrY nor two chrX and no chrY, as in 45,X, 47,XXY or a mixed sample",
        )
    };
    Call {
        sex,
        assessed: true,
        reason: reason.to_owned(),
    }
}

/// Whether a whole genome has one chrX and a chrY between 0.3 and 0.7. The
/// reports say so, as the call alone reads as a plain male.
pub fn reduced_y(c: &Coverage) -> bool {
    call(c).reason == REDUCED_Y
}

/// Whether a whole genome has one chrX and about two chrY, which the call
/// alone reads as a plain male too.
pub fn two_y(c: &Coverage) -> bool {
    call(c).reason == TWO_Y
}

/// The table: a header and one row.
pub fn table(c: &Coverage) -> String {
    let call = call(c);
    format!(
        "inferred_sex\tCNchrX\tCNchrY\tassessed\treason\n{}\t{}\t{}\t{}\t{}\n",
        call.sex.map_or("unknown", Sex::name),
        c.cn_x,
        c.cn_y,
        if call.assessed { "yes" } else { "no" },
        call.reason
    )
}

const USAGE: &str = "usage: og qc infer-sex [-h] --indexcov PED --sample SAMPLE [--out OUT]\n";

const HELP: &str = "
The sex the chrX and chrY copy numbers of goleft indexcov say: male (1 and
1), female (2 and 0) or unknown, with the reason.

options:
  -h, --help       show this help message and exit
  --indexcov PED   goleft indexcov's .ped (indexcov-indexcov.ped), one sample
  --sample SAMPLE  the sample's id, for the messages
  --out OUT        the table to write (default: standard output)
";

fn usage_error(msg: &str) -> u8 {
    eprint!("{USAGE}");
    eprintln!("og qc infer-sex: error: {msg}");
    2
}

/// `og qc infer-sex ARGS`: the exit code. 1 when the `.ped` cannot be read,
/// holds no row or several, or the table cannot be written.
pub fn cli(args: &[String]) -> u8 {
    let (mut ped, mut sample, mut out) = (None, None, None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if arg == "-h" || arg == "--help" {
            print!("{USAGE}{HELP}");
            return 0;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f, Some(v.to_owned())),
            _ => (arg.as_str(), None),
        };
        let slot = match flag {
            "--indexcov" => &mut ped,
            "--sample" => &mut sample,
            "--out" => &mut out,
            _ => return usage_error(&format!("unrecognized arguments: {arg}")),
        };
        let value = match inline {
            Some(v) => v,
            None => match it.next() {
                Some(v) if !(v.starts_with('-') && v.len() > 1) => v.clone(),
                _ => return usage_error(&format!("argument {flag}: expected one argument")),
            },
        };
        *slot = Some(value);
    }
    let (Some(ped), Some(sample)) = (ped, sample) else {
        return usage_error("the following arguments are required: --indexcov, --sample");
    };
    let read = std::fs::read(&ped)
        .map_err(|e| format!("{ped}: {e}"))
        .and_then(|b| coverage(&String::from_utf8_lossy(&b), &ped, &sample));
    let table = match read {
        Ok(c) => table(&c),
        Err(e) => {
            eprintln!("ERROR: {e}");
            return 1;
        }
    };
    let written = match &out {
        Some(out) => og_io::AtomicFile::create(out).and_then(|mut f| {
            f.write_all(table.as_bytes())?;
            f.commit()
        }),
        None => io::stdout().lock().write_all(table.as_bytes()),
    };
    if let Err(e) = written {
        eprintln!(
            "ERROR: could not write {}: {e}",
            out.as_deref().unwrap_or("the table")
        );
        return 1;
    }
    0
}

#[cfg(test)]
mod tests;
