//! `og qc infer-sex`: the sex of a sample that starts from a VCF alone, read
//! from its own genotype calls, so a run needs no declared sex.
//!
//! ```text
//! og qc infer-sex --vcf S.vcf.gz [--declared-sex male|female] --out S_sex.tsv
//! ```
//!
//! **chrX.** somalier's own rule ([`x_rule`], the one `og qc sample` applies
//! to somalier's counts in step 33): heterozygous over homozygous-ALT calls
//! under [`X_MALE_BELOW`] is one X, over [`X_FEMALE_ABOVE`] two, in between
//! nothing; it needs more than [`X_MIN_SITES`] calls. Here the calls are the
//! VCF's PASS non-reference SNV calls (multiallelic SNVs included) on chrX's
//! single-copy part ([`SINGLE_COPY_X`], step 33's GIAB pieces): the
//! pseudoautosomal regions, where a man has two copies, and the
//! X-transposed region, whose reads also map to chrY, are left out. A
//! haploid call (`1`) is homozygous. A `0/0` row is not counted: it says
//! nothing about the number of X.
//!
//! **chrY.** The non-reference SNV calls (heterozygous or homozygous-ALT)
//! on chrY's single-copy part ([`SINGLE_COPY_Y`]). One X needs
//! [`Y_MALE_MIN_CALLS`] or more: with fewer it is a 45,X sample or a VCF
//! without chrY. Two X allow at most [`Y_FEMALE_MAX_CALLS`]: with more it is
//! a 47,XXY or a mixed sample. Each of those is `unknown`, never a guess.
//!
//! **Two X and no chrY in the header** (a chip or an exome VCF that left
//! chrY out): female, and the note says 47,XXY cannot be ruled out. Only
//! the header can tell "no Y calls" from "no Y in the file".
//!
//! **Input.** Only the first sample's column is read. A gVCF reads as its
//! variant calls: reference blocks (`END=` in INFO) are skipped and a
//! `<NON_REF>` or `<*>` allele is ignored.
//!
//! The table (`key\tvalue`) holds the declared and the inferred sex, the sex
//! the run uses (the declared one, else the inferred one, else none), where
//! it came from, the check of one against the other, the counts, and
//! `sex_note`, the sentence the reports show.

use crate::sex_loss::{
    ReadError, SINGLE_COPY_X, SINGLE_COPY_Y, Sex, bare, int, lines, single_copy,
};
use pycompat::text;
use std::io::{self, Write};

/// somalier's rule needs more calls on chrX than this.
/// Source: somalier relate (`add_parents_and_check_sex`), as step 33.
pub const X_MIN_SITES: f64 = 10.0;
/// Heterozygous over homozygous-ALT on chrX below this is one X.
/// Source: somalier relate, as step 33.
pub const X_MALE_BELOW: f64 = 0.05;
/// Heterozygous over homozygous-ALT on chrX above this is two X.
/// Source: somalier relate, as step 33.
pub const X_FEMALE_ABOVE: f64 = 0.4;
/// A sample with one X and a Y has at least this many calls on chrY's
/// single-copy part. OwnGenome's floor, from the region's size: two men of
/// the same Y haplogroup differ at about one site per 100 kb of it, about
/// 100 sites over its 9.7 Mb; a man far from the reference's haplogroup has
/// over a thousand. 20 leaves room for a thin or trimmed VCF.
pub const Y_MALE_MIN_CALLS: usize = 20;
/// A sample with two X has at most this many calls there. OwnGenome's
/// ceiling: without a Y only the few reads from chrX that map to chrY's
/// single-copy part give calls there (the X-transposed and ampliconic
/// regions, where most of them land, are left out).
pub const Y_FEMALE_MAX_CALLS: usize = 5;

/// The sex somalier's chrX rule calls from `n` calls, `het` of them
/// heterozygous and `hom` homozygous-ALT, or nothing when it cannot tell.
pub fn x_rule(n: f64, het: f64, hom: f64) -> Option<Sex> {
    if n <= X_MIN_SITES {
        return None;
    }
    if hom == 0.0 {
        return (het > 0.0).then_some(Sex::Female);
    }
    let ratio = het / hom;
    if ratio < X_MALE_BELOW {
        Some(Sex::Male)
    } else if ratio > X_FEMALE_ABOVE {
        Some(Sex::Female)
    } else {
        None
    }
}

/// The calls the rule reads.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Counts {
    /// Non-reference SNV calls on chrX's single-copy part: `x_het +
    /// x_hom_alt`. A `0/0` row says nothing about the number of X, so it
    /// never counts towards somalier's minimum.
    pub x_sites: usize,
    pub x_het: usize,
    pub x_hom_alt: usize,
    /// Non-reference SNV calls on chrY's single-copy part.
    pub y_calls: usize,
    /// The header declares a chrY (or `Y`) contig. Without it a sample with
    /// two X reads as female, and 47,XXY cannot be ruled out.
    pub y_in_header: bool,
}

/// A genotype as the rule reads it.
#[derive(Debug, PartialEq, Eq)]
enum Gt {
    Missing,
    HomRef,
    Het,
    HomAlt,
}

/// The first sample's `GT`, the first FORMAT key as VCF requires. `alts`
/// says, per ALT allele (1-based in the GT), whether it is a real base: an
/// allele index past the list or onto a symbolic allele (a gVCF's
/// `<NON_REF>`) makes the call unreadable, so it is missing.
fn genotype(format: &str, sample: &str, alts: &[bool]) -> Gt {
    if format.split(':').next() != Some("GT") {
        return Gt::Missing;
    }
    let gt = sample.split(':').next().unwrap_or("");
    let alleles: Vec<&str> = gt.split(['/', '|']).collect();
    if alleles.iter().any(|a| a.is_empty() || *a == ".") {
        return Gt::Missing;
    }
    for a in &alleles {
        match a.parse::<usize>() {
            Ok(0) => {}
            Ok(i) if alts.get(i - 1) == Some(&true) => {}
            _ => return Gt::Missing,
        }
    }
    let first = alleles[0];
    if alleles.iter().any(|a| *a != first) {
        Gt::Het
    } else if first == "0" {
        Gt::HomRef
    } else {
        Gt::HomAlt
    }
}

/// A gVCF's symbolic "any other allele": `<NON_REF>` (GATK) or `<*>`
/// (DeepVariant, bcftools).
fn symbolic_any(a: &str) -> bool {
    a == "<NON_REF>" || a == "<*>"
}

/// Per ALT allele, whether it is one base (not `*`, not symbolic). `None`
/// when the record is no SNV: a multi-base REF, an indel or other symbolic
/// ALT, or no real ALT at all (`.`, or a gVCF reference block whose only
/// ALT is `<NON_REF>`).
fn snv_alts(reference: &str, alt: &str) -> Option<Vec<bool>> {
    if reference.chars().count() != 1 || alt == "." {
        return None;
    }
    let mut out = Vec::new();
    let mut any = false;
    for a in alt.split(',') {
        if symbolic_any(a) {
            out.push(false);
        } else if a.chars().count() == 1 && a != "*" && a != "." {
            out.push(true);
            any = true;
        } else {
            return None;
        }
    }
    any.then_some(out)
}

/// A gVCF reference block: `END=` in INFO. Its genotype is `0/0` over a
/// stretch, never a call at one site.
fn ref_block(info: &str) -> bool {
    info.split(';').any(|kv| kv.starts_with("END="))
}

/// Reads the counts of a VCF (plain, gzip or BGZF). A gVCF reads as its
/// variant calls: reference blocks (`END=`) are skipped, and a symbolic
/// `<NON_REF>` or `<*>` allele is ignored. Only the first sample's column is
/// read.
pub fn counts(path: &str) -> Result<Counts, ReadError> {
    let mut lines = lines(path)?;
    let mut c = Counts::default();
    let mut line = String::new();
    let mut n = 0u64;
    loop {
        match lines.read_line(&mut line) {
            Ok(true) => n += 1,
            Ok(false) => break,
            Err(e) => return Err(ReadError::io(&e, path, n + 1)),
        }
        if let Some(meta) = line.strip_prefix("##contig=<") {
            let id = meta
                .trim_end()
                .trim_end_matches('>')
                .split(',')
                .find_map(|kv| kv.strip_prefix("ID="));
            if id.is_some_and(|id| bare(id) == "Y") {
                c.y_in_header = true;
            }
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let mut p = [""; 10];
        let mut k = 0;
        for (slot, col) in p
            .iter_mut()
            .zip(text::rstrip(&line, Some("\r\n")).split('\t'))
        {
            *slot = col;
            k += 1;
        }
        if k < 10 {
            continue;
        }
        let on_y = match bare(p[0]) {
            "X" => false,
            "Y" => true,
            _ => continue,
        };
        let pieces = if on_y { SINGLE_COPY_Y } else { SINGLE_COPY_X };
        let pos = int(p[1])?;
        if !single_copy(pieces, pos - 1, pos) || !matches!(p[6], "PASS" | ".") || ref_block(p[7]) {
            continue;
        }
        // SNVs only, multiallelic ones included, as somalier's sites are.
        let Some(alts) = snv_alts(p[3], p[4]) else {
            continue;
        };
        let gt = genotype(p[8], p[9], &alts);
        match (on_y, gt) {
            (true, Gt::Het | Gt::HomAlt) => c.y_calls += 1,
            (false, Gt::Het) => c.x_het += 1,
            (false, Gt::HomAlt) => c.x_hom_alt += 1,
            _ => {}
        }
    }
    c.x_sites = c.x_het + c.x_hom_alt;
    Ok(c)
}

/// What the note adds when chrY could not have been called at all.
const NO_Y_CAVEAT: &str = "the VCF's header declares no chrY, so 47,XXY cannot be ruled out";

/// The sex the counts say, with the reason in words.
pub fn infer(c: &Counts) -> (Option<Sex>, String) {
    let (het, hom) = (c.x_het as f64, c.x_hom_alt as f64);
    let ratio = if hom > 0.0 {
        format!("ratio {:.3}", het / hom)
    } else {
        "no homozygous-ALT call".to_owned()
    };
    let evidence = format!(
        "chrX: {} heterozygous and {} homozygous-ALT calls on its single-copy part, {ratio}; chrY: {} calls on its single-copy part",
        c.x_het, c.x_hom_alt, c.y_calls
    );
    if c.x_sites as f64 <= X_MIN_SITES {
        return (
            None,
            format!(
                "only {} non-reference calls on chrX's single-copy part, more than {X_MIN_SITES} needed; {evidence}",
                c.x_sites
            ),
        );
    }
    match x_rule(c.x_sites as f64, het, hom) {
        None => (
            None,
            format!(
                "chrX reads as neither one X nor two (heterozygous over homozygous-ALT between {X_MALE_BELOW} and {X_FEMALE_ABOVE}); {evidence}"
            ),
        ),
        Some(Sex::Male) if c.y_calls < Y_MALE_MIN_CALLS => (
            None,
            format!(
                "chrX reads as one X, but chrY has fewer than {Y_MALE_MIN_CALLS} calls: 45,X, or a VCF without chrY; {evidence}"
            ),
        ),
        Some(Sex::Female) if c.y_calls > Y_FEMALE_MAX_CALLS => (
            None,
            format!(
                "chrX reads as two X, but chrY has more than {Y_FEMALE_MAX_CALLS} calls: 47,XXY or a mixed sample; {evidence}"
            ),
        ),
        // Two X and a VCF that never had chrY: female, with the caveat. A
        // 47,XXY man looks the same on chrX; the header is the only way to
        // tell "no Y calls" from "no Y in the file". OwnGenome calls it
        // female rather than unknown, so a 46,XX sample from a chip or an
        // exome keeps her chrX scores; the note says what it cannot exclude.
        Some(Sex::Female) if !c.y_in_header => {
            (Some(Sex::Female), format!("{evidence}; {NO_Y_CAVEAT}"))
        }
        Some(s) => (Some(s), evidence),
    }
}

/// What the reports say when the sex is neither given nor inferred.
pub const SEX_UNKNOWN: &str = "sex unknown: not given and not inferable from the data";

/// The table's rows, in order.
pub fn table(declared: Option<Sex>, c: &Counts) -> Vec<(&'static str, String)> {
    let (inferred, why) = infer(c);
    let word = |s: Option<Sex>| s.map_or("", Sex::name).to_owned();
    let (used, from) = match (declared, inferred) {
        (Some(d), _) => (Some(d), "declared"),
        (None, Some(i)) => (Some(i), "inferred"),
        (None, None) => (None, "unknown"),
    };
    let (check, note) = match (declared, inferred) {
        (Some(d), Some(i)) if d == i => (
            "ok",
            format!("{} as declared; the genome agrees ({why})", d.name()),
        ),
        (Some(d), Some(i)) => (
            "mismatch",
            format!(
                "declared {}, but the genome reads as {} ({why}). The run used the declared sex. Check that the VCF is this person's; a sex-chromosome aneuploidy is the other explanation",
                d.name(),
                i.name()
            ),
        ),
        (Some(d), None) => (
            "not_checked",
            format!(
                "{} as declared; the genome could not confirm it ({why})",
                d.name()
            ),
        ),
        (None, Some(i)) => (
            "not_checked",
            format!(
                "{}, inferred from the genome because none was given ({why})",
                i.name()
            ),
        ),
        (None, None) => (
            "not_checked",
            format!(
                "{SEX_UNKNOWN} ({why}). Steps that need the sex run without it: PRS scores chr1-22 only, and sex-specific scores get no percentile"
            ),
        ),
    };
    let ratio = if c.x_hom_alt > 0 {
        format!("{:.3}", c.x_het as f64 / c.x_hom_alt as f64)
    } else {
        String::new()
    };
    vec![
        ("declared_sex", word(declared)),
        (
            "inferred_sex",
            inferred.map_or("unknown", Sex::name).to_owned(),
        ),
        ("sex", word(used)),
        ("sex_from", from.to_owned()),
        ("sex_check", check.to_owned()),
        ("x_sites", c.x_sites.to_string()),
        ("x_het", c.x_het.to_string()),
        ("x_hom_alt", c.x_hom_alt.to_string()),
        ("x_het_ratio", ratio),
        ("y_calls", c.y_calls.to_string()),
        (
            "y_in_header",
            if c.y_in_header { "yes" } else { "no" }.to_owned(),
        ),
        ("sex_note", note),
    ]
}

const USAGE: &str =
    "usage: og qc infer-sex [-h] --vcf VCF [--declared-sex {,male,female}] --out OUT\n";

const HELP: &str = "
The sex of a sample from its VCF: somalier's chrX rule on the calls of
chrX's single-copy part, checked against the calls on chrY's. Writes the
sex the run uses (the declared one, else the inferred one, else none), the
check of the declared sex against the genome, and the evidence.

options:
  -h, --help            show this help message and exit
  --vcf VCF             the sample's VCF (its first sample's GT)
  --declared-sex SEX    male, female, or empty for none
  --out OUT             the key/value table to write
";

fn usage_error(msg: &str) -> u8 {
    eprint!("{USAGE}");
    eprintln!("og qc infer-sex: error: {msg}");
    2
}

/// `og qc infer-sex ARGS`: the exit code. 1 when the VCF cannot be read or
/// the table cannot be written.
pub fn cli(args: &[String]) -> u8 {
    let (mut vcf, mut declared, mut out) = (None, None, None);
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
            "--vcf" => &mut vcf,
            "--declared-sex" => &mut declared,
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
    let (Some(vcf), Some(out)) = (vcf, out) else {
        return usage_error("the following arguments are required: --vcf, --out");
    };
    let declared = match declared.as_deref().unwrap_or("") {
        "" => None,
        "male" => Some(Sex::Male),
        "female" => Some(Sex::Female),
        other => {
            return usage_error(&format!(
                "argument --declared-sex: invalid choice: '{other}' (choose from '', 'male', 'female')"
            ));
        }
    };
    let c = match counts(&vcf) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("ERROR: {vcf}: {e}");
            return 1;
        }
    };
    let rows = table(declared, &c);
    let write = || -> io::Result<()> {
        let mut f = og_io::AtomicFile::create(&out)?;
        f.write_all(b"key\tvalue\n")?;
        for (k, v) in &rows {
            writeln!(f, "{k}\t{v}")?;
        }
        f.commit()
    };
    if let Err(e) = write() {
        eprintln!("ERROR: could not write {out}: {e}");
        return 1;
    }
    let mut stdout = io::stdout().lock();
    for (k, v) in &rows {
        if writeln!(stdout, "  {k}: {v}").is_err() {
            return 1;
        }
    }
    0
}

#[cfg(test)]
mod tests;
