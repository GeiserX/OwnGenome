//! Reading the inputs line by line, plain or gzip, the way the step's
//! Python read them: universal newlines, and a byte that is no UTF-8 read
//! as U+FFFD unless the file must be strict UTF-8 (the carrier list).

use og_io::{Lines, Utf8};
use og_pedigree::Die;

/// Calls `f` with every line of `path`, without its ending. One line buffer
/// is reused, so memory stays at the longest line.
pub fn each_line(
    path: &str,
    utf8: Utf8,
    mut f: impl FnMut(&str) -> Result<(), Die>,
) -> Result<(), Die> {
    let read = og_io::open(path).map_err(|e| Die::io(path, &e))?;
    let mut lines = Lines::new(read, utf8);
    let mut line = String::new();
    while lines.read_line(&mut line).map_err(|e| Die::io(path, &e))? {
        if line.ends_with('\n') {
            line.pop();
        }
        f(&line)?;
    }
    Ok(())
}

/// Calls `f` with the tab-separated fields of every data line (not starting
/// with `#`) of a VCF.
pub fn each_record(path: &str, mut f: impl FnMut(&[&str]) -> Result<(), Die>) -> Result<(), Die> {
    each_line(path, Utf8::Replace, |line| {
        if line.starts_with('#') {
            return Ok(());
        }
        let fields: Vec<&str> = line.split('\t').collect();
        f(&fields)
    })
}

/// Reads a VCF to EOF and selects the named sample, even in a multisample file.
/// A valid empty body has a complete header. Record counts in newer step 06
/// headers also detect a file cut at a complete line boundary.
pub fn sample_vcf(
    path: &str,
    sample: &str,
    use_single_column: bool,
    mut metadata: impl FnMut(&str),
    mut record: impl FnMut(&[&str], usize) -> Result<(), Die>,
) -> Result<(), Die> {
    use og_summary::collect::post::envelope::{self, Line};
    let bad = |reason: &str| Die::one(format!("{path}: VCF for {sample} not assessed: {reason}"));
    let mut index = None;
    envelope::read(path, Utf8::Strict, bad, |line| {
        match line {
            Line::Metadata(line) => metadata(line),
            Line::Samples(samples) => {
                // ExpansionHunter uses the BAM filename stem for its sample
                // column. Only its single-sample output may be bound by order.
                let column = samples.iter().position(|&s| s == sample)
                    .or_else(|| (use_single_column && samples.len() == 1).then_some(0))
                    .ok_or_else(|| bad("sample ID absent from #CHROM header. Supply the correct VCF or use bcftools reheader after verifying the sample's identity"))?;
                index = Some(9 + column);
            }
            Line::Record {
                text,
                width,
                number,
            } => {
                let fields: Vec<_> = text.split('\t').collect();
                if fields.len() != width
                    || fields.iter().any(|s| s.is_empty())
                    || !fields[1].parse::<u64>().is_ok_and(|pos| pos > 0)
                {
                    return Err(bad(&format!("malformed VCF record at line {number}")));
                }
                record(&fields, index.expect("envelope checked the sample header"))?;
            }
        }
        Ok(())
    })
}

/// A whole number as Python's `int()` reads a string of ASCII digits (the
/// callers check `isdigit()` first); a value past `i64` is refused.
pub fn int(s: &str, what: &str) -> Result<i64, Die> {
    pycompat::num::parse_int(s)
        .ok()
        .and_then(|v| i64::try_from(v).ok())
        .ok_or_else(|| Die::one(format!("{what}: '{s}' is not a whole number")))
}

/// `str.isdigit()` for ASCII text: not empty, digits only.
pub fn is_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// `info_map`: the `;`-separated `key=value` pairs of an INFO field, a
/// later key over an earlier one.
pub fn info_get<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    let mut found = None;
    for kv in info.split(';') {
        let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
        if k == key {
            found = Some(v);
        }
    }
    found
}
