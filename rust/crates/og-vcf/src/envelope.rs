//! Stream a genotyped VCF through EOF. Count raw records before any selection
//! or display cap. Step 06 stamps the count so a cut at a line boundary is
//! detectable too. Older files without a stamp still need both headers.

use og_io::{Lines, Utf8};
use std::collections::HashSet;

pub enum Line<'a> {
    Metadata(&'a str),
    Samples(&'a [&'a str]),
    Record {
        text: &'a str,
        width: usize,
        number: usize,
    },
}

/// Callers keep their own sample selection and row error policies. A caller
/// must discard its result on error, including a failed check at EOF.
pub fn read<E>(
    path: &str,
    utf8: Utf8,
    bad: impl Fn(&str) -> E,
    mut visit: impl FnMut(Line<'_>) -> Result<(), E>,
) -> Result<(), E> {
    const COLUMNS: [&str; 9] = [
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
    ];
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let input = og_io::open(path).map_err(|e| bad(&e.to_string()))?;
    let mut lines = Lines::new(input, utf8);
    let mut buf = String::new();
    let mut width = None;
    let mut expected = None;
    let mut count = 0usize;
    let mut number = 0;
    while lines.read_line(&mut buf).map_err(|e| bad(&e.to_string()))? {
        number += 1;
        let line = buf
            .strip_suffix('\n')
            .ok_or_else(|| bad("unterminated VCF line"))?;
        if let Some(width) = width {
            if line.starts_with('#') || line.is_empty() {
                return Err(bad(&format!("malformed VCF record at line {number}")));
            }
            count += 1;
            visit(Line::Record {
                text: line,
                width,
                number,
            })?;
            continue;
        }
        if number == 1 {
            if !line.strip_prefix("##fileformat=VCFv4.").is_some_and(digits) {
                return Err(bad("missing or invalid ##fileformat"));
            }
        } else if line.starts_with("##fileformat") {
            return Err(bad("duplicate or invalid ##fileformat"));
        }
        if line.starts_with("##") {
            if let Some(rest) = line.strip_prefix("##PGP_CLINVAR_HIT_COUNT") {
                if expected.is_some() {
                    return Err(bad("duplicate ClinVar record count"));
                }
                expected = Some(
                    rest.strip_prefix('=')
                        .filter(|n| digits(n))
                        .and_then(|n| n.parse::<usize>().ok())
                        .ok_or_else(|| bad("invalid ClinVar record count"))?,
                );
            }
            visit(Line::Metadata(line))?;
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        if !fields.starts_with(&COLUMNS) || fields.len() <= COLUMNS.len() {
            return Err(bad("missing or invalid #CHROM header"));
        }
        let samples = &fields[COLUMNS.len()..];
        let mut seen = HashSet::new();
        if samples.iter().any(|s| s.is_empty() || !seen.insert(*s)) {
            return Err(bad("empty or duplicate sample ID in #CHROM header"));
        }
        visit(Line::Samples(samples))?;
        width = Some(fields.len());
    }
    if width.is_none() {
        return Err(bad("missing #CHROM header"));
    }
    if expected.is_some_and(|n| n != count) {
        return Err(bad("record count disagrees with completed ClinVar screen"));
    }
    Ok(())
}
