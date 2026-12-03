//! The few VCF fields the layers read, from plain or gzip text.

use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

/// Calls `row(fields)` for each record of the VCF at `path` (`name` labels
/// the errors). `row` returns `Err(reason)` for a record it cannot read,
/// which ends the read with `name:line: reason`.
pub fn records(
    path: &Path,
    name: &str,
    mut row: impl FnMut(&[&str]) -> Result<(), String>,
) -> Result<(), String> {
    let input = og_io::open(path).map_err(|e| format!("{name}: {e}"))?;
    read(input, name, &mut row)
}

/// [`records`] over any reader.
pub fn read(
    mut input: impl BufRead,
    name: &str,
    row: &mut impl FnMut(&[&str]) -> Result<(), String>,
) -> Result<(), String> {
    let mut buf = Vec::with_capacity(1024);
    let mut line_no = 0usize;
    loop {
        buf.clear();
        let n = input
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("{name}:{}: {e}", line_no + 1))?;
        if n == 0 {
            return Ok(());
        }
        line_no += 1;
        if buf.first() == Some(&b'#') {
            continue;
        }
        let mut line = &buf[..];
        while let [rest @ .., b'\n' | b'\r'] = line {
            line = rest;
        }
        if line.is_empty() {
            continue;
        }
        let at = |why: String| format!("{name}:{line_no}: {why}");
        let text = std::str::from_utf8(line).map_err(|_| at("not UTF-8 text".into()))?;
        let f: Vec<&str> = text.split('\t').collect();
        if f.len() < 8 {
            return Err(at(format!(
                "expected at least 8 columns, found {}",
                f.len()
            )));
        }
        row(&f).map_err(at)?;
    }
}

/// The INFO column as key to value; a flag's value is "".
pub fn info(col: &str) -> HashMap<&str, &str> {
    col.split(';')
        .filter(|x| !x.is_empty() && *x != ".")
        .map(|x| x.split_once('=').unwrap_or((x, "")))
        .collect()
}

/// The first sample's FORMAT fields as key to value.
pub fn sample<'a>(f: &[&'a str]) -> HashMap<&'a str, &'a str> {
    match (f.get(8), f.get(9)) {
        (Some(keys), Some(vals)) => keys.split(':').zip(vals.split(':')).collect(),
        _ => HashMap::new(),
    }
}

/// A 1-based position column.
pub fn pos(v: &str, what: &str) -> Result<u64, String> {
    v.parse::<u64>()
        .ok()
        .filter(|&p| p >= 1)
        .ok_or_else(|| format!("{what} is not a 1-based position: {v:?}"))
}

/// True for a record the caller kept: `PASS`, or no filter at all.
pub fn passed(filter: &str) -> bool {
    matches!(filter, "PASS" | ".")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields() {
        let i = info("END=5;SVTYPE=DEL;IMPRECISE");
        assert_eq!(
            (i["END"], i["SVTYPE"], i.get("IMPRECISE")),
            ("5", "DEL", Some(&""))
        );
        let f = [
            "c", "1", ".", "N", "<DEL>", ".", "PASS", ".", "GT:AF", "0/1:0.5",
        ];
        let s = sample(&f);
        assert_eq!((s["GT"], s["AF"]), ("0/1", "0.5"));
        assert!(pos("0", "x").is_err() && pos("12", "x") == Ok(12));
        let mut n = 0;
        let text = "##x\n#CHROM\nchr1\t1\t.\tA\tC\t.\tPASS\t.\r\n\nchr1\t2\n";
        let err = read(text.as_bytes(), "t.vcf", &mut |_| {
            n += 1;
            Ok(())
        })
        .unwrap_err();
        assert_eq!(
            (n, err.as_str()),
            (1, "t.vcf:5: expected at least 8 columns, found 2")
        );
    }
}
