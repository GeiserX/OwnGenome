//! `og dev evidence clashes` and `og dev evidence hg002-gvcf`.

use super::{inside, merge, pos, read_fai};
use crate::output::{PendingOutput, input_lines, lines, publish};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;

/// The positions of `path` on `chroms` with two records or more, one of
/// them an SNV. The VCF is sorted, so a position's records are adjacent.
fn clash_positions(
    path: &str,
    chroms: &BTreeSet<Vec<u8>>,
) -> Result<BTreeSet<(Vec<u8>, u64)>, String> {
    let mut hit = BTreeSet::new();
    let (mut key, mut seen, mut multiple, mut snv): (Option<(Vec<u8>, u64)>, bool, bool, bool) =
        (None, false, false, false);
    input_lines(path, true, |line| {
        if line.first() == Some(&b'#') {
            return Ok(());
        }
        let c: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
        if !chroms.contains(c[0]) {
            return Ok(());
        }
        if c.len() < 6 {
            return Err(format!(
                "{path}: a selected record has fewer than 5 columns or missing trailing VCF columns"
            ));
        }
        let k = (c[0].to_vec(), pos(c[1], path)?);
        if key.as_ref() != Some(&k) {
            key = Some(k.clone());
            (seen, multiple, snv) = (false, false, false);
        }
        multiple |= seen;
        seen = true;
        let one = |a: &[u8]| std::str::from_utf8(a).map_or(a.len(), |s| s.chars().count()) == 1;
        snv |= one(c[3]) && one(c[4]);
        if multiple && snv {
            hit.insert(k);
        }
        Ok(())
    })?;
    Ok(hit)
}

pub(super) fn clashes(raw: &str, split: &str, data: &str, out: &str) -> Result<(), String> {
    let mut tables = BTreeMap::new();
    for e in fs::read_dir(data).map_err(|e| format!("{data}: {e}"))? {
        let name = e
            .map_err(|e| format!("{data}: {e}"))?
            .file_name()
            .into_string()
            .unwrap_or_default();
        if let Some(chrom) = name
            .strip_suffix(".tsv.gz")
            .filter(|c| c.starts_with("chr"))
        {
            tables.insert(chrom.as_bytes().to_vec(), Path::new(data).join(&name));
        }
    }
    let chroms: BTreeSet<Vec<u8>> = tables.keys().cloned().collect();
    let sets = [
        ("raw", clash_positions(raw, &chroms)?),
        ("split", clash_positions(split, &chroms)?),
    ];
    let mut on_table = [0u64; 2];
    for (chrom, table) in &tables {
        let want: Vec<BTreeSet<u64>> = sets
            .iter()
            .map(|(_, s)| {
                s.iter()
                    .filter(|(c, _)| c == chrom)
                    .map(|(_, p)| *p)
                    .collect()
            })
            .collect();
        if want.iter().all(BTreeSet::is_empty) {
            continue;
        }
        let path = table.to_string_lossy().into_owned();
        input_lines(&path, true, |line| {
            let c: Vec<&[u8]> = line.splitn(3, |&b| b == b'\t').collect();
            if c[0] != chrom.as_slice() {
                return Ok(());
            }
            if c.len() < 2 {
                return Err(format!("{path}: a selected row has fewer than 2 columns"));
            }
            let p = pos(c[1], &path)?;
            for (k, w) in want.iter().enumerate() {
                let count = on_table
                    .get_mut(k)
                    .ok_or("table counter index out of range")?;
                *count = count
                    .checked_add(u64::from(w.contains(&p)))
                    .ok_or_else(|| format!("{path}: table count overflows"))?;
            }
            Ok(())
        })?;
    }
    let mut text = String::new();
    for (k, (name, s)) in sets.iter().enumerate() {
        text += &format!(
            "{name}_positions\t{}\n{name}_on_table\t{}\n",
            s.len(),
            on_table.get(k).ok_or("table counter index out of range")?
        );
    }
    publish(Path::new(out), text.as_bytes())
}

pub(super) fn hg002_gvcf(
    truth: &str,
    bed: &str,
    reference: &str,
    sites: &str,
    out: &str,
) -> Result<(u64, u64), String> {
    let fai = read_fai(&format!("{reference}.fai"))?;
    let fasta = File::open(reference).map_err(|e| format!("{reference}: {e}"))?;
    let fasta_len = fasta
        .metadata()
        .map_err(|e| format!("{reference}: {e}"))?
        .len();
    let mut magic = [0; 2];
    if fasta
        .read_at(&mut magic, 0)
        .map_err(|e| format!("{reference}: {e}"))?
        == 2
        && magic == [0x1f, 0x8b]
    {
        return Err(format!("{reference}: wrong compression (expected plain)"));
    }
    // The benchmark regions, BED 0-based: (start, end) per chromosome,
    // sorted. A site p (1-based) is confident when the region with the
    // largest start below p ends at p or later, as the Python's bisect did.
    let mut conf: HashMap<Vec<u8>, Vec<(u64, u64)>> = HashMap::new();
    lines(bed, |line| {
        let f: Vec<&[u8]> = line
            .split(|b| matches!(b, b' ' | b'\t'))
            .filter(|x| !x.is_empty())
            .collect();
        if f.iter().any(|field| {
            std::str::from_utf8(field)
                .expect("strict reader")
                .chars()
                .any(|ch| ch.is_whitespace() || matches!(ch, '\u{1c}'..='\u{1f}'))
        }) {
            return Err(format!("{bed}: unsupported whitespace in a field"));
        }
        if f.len() < 3 {
            return Err(format!("{bed}: a row has fewer than 3 columns"));
        }
        conf.entry(f[0].to_vec())
            .or_default()
            .push((pos(f[1], bed)?, pos(f[2], bed)?));
        Ok(())
    })?;
    for v in conf.values_mut() {
        v.sort_unstable();
    }
    let confident = |c: &[u8], p: u64| {
        conf.get(c).is_some_and(|v| {
            let i = v.partition_point(|&(s, _)| s < p);
            i.checked_sub(1)
                .and_then(|j| v.get(j))
                .is_some_and(|&(_, end)| end >= p)
        })
    };

    let (pending, file) = PendingOutput::new(Path::new(out))?;
    let mut w = BufWriter::with_capacity(1 << 20, file);
    let werr = |e: std::io::Error| format!("{out}: {e}");
    let mut covered: HashMap<Vec<u8>, Vec<(u64, u64)>> = HashMap::new();
    let mut records = 0u64;
    input_lines(truth, true, |line| {
        if line.first() == Some(&b'#') && records != 0 {
            return Err(format!("{truth}: VCF header after first data record"));
        }
        if line.starts_with(b"##") {
        } else if line.first() == Some(&b'#') {
            w.write_all(b"##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the reference block\">\n##ALT=<ID=*,Description=\"Any other allele\">\n")
                .map_err(werr)?;
        } else {
            let f: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
            if f.len() < 5 {
                return Err(format!("{truth}: a record has fewer than 5 columns"));
            }
            let p = pos(f[1], truth)?;
            covered.entry(f[0].to_vec()).or_default().push((
                p,
                p.checked_add(
                    std::str::from_utf8(f[3])
                        .expect("strict reader")
                        .chars()
                        .count()
                        .try_into()
                        .map_err(|_| format!("{truth}: allele length overflows"))?,
                )
                .ok_or_else(|| format!("{truth}: position span overflows"))?,
            ));
            records = records
                .checked_add(1)
                .ok_or_else(|| format!("{truth}: record count overflows"))?;
        }
        w.write_all(line)
            .and_then(|()| w.write_all(b"\n"))
            .map_err(werr)
    })?;
    let covered: HashMap<Vec<u8>, Vec<(u64, u64)>> =
        covered.into_iter().map(|(c, v)| (c, merge(v))).collect();

    let mut blocks = 0u64;
    let mut first = true;
    let mut base = [0u8; 1];
    lines(sites, |line| {
        if std::mem::take(&mut first) {
            return Ok(());
        }
        let f: Vec<&[u8]> = line.splitn(4, |&b| b == b'\t').collect();
        if f.len() < 3 {
            return Err(format!("{sites}: a row has fewer than 3 columns"));
        }
        let (c, p) = (f[1], pos(f[2], sites)?);
        let Some(row) = fai.get(c) else { return Ok(()) };
        if p == 0 || p > row.len || covered.get(c).is_some_and(|v| inside(v, p)) || !confident(c, p)
        {
            return Ok(());
        }
        let invalid = || format!("{reference}: invalid FASTA offset: overflow or outside file");
        let zero = p.checked_sub(1).ok_or_else(invalid)?;
        let at = zero
            .checked_div(row.line_bases)
            .and_then(|line| line.checked_mul(row.line_bytes))
            .and_then(|relative| row.offset.checked_add(relative))
            .and_then(|start| {
                zero.checked_rem(row.line_bases)
                    .and_then(|col| start.checked_add(col))
            })
            .ok_or_else(invalid)?;
        if at > i64::MAX as u64 || at.checked_add(1).is_none_or(|end| end > fasta_len) {
            return Err(invalid());
        }
        fasta
            .read_exact_at(&mut base, at)
            .map_err(|e| format!("{reference}: {e}"))?;
        std::str::from_utf8(&base).map_err(|e| format!("{reference}: invalid UTF-8: {e}"))?;
        let b = base[0].to_ascii_uppercase();
        if !b"ACGT".contains(&b) {
            return Ok(());
        }
        blocks = blocks
            .checked_add(1)
            .ok_or_else(|| format!("{sites}: block count overflows"))?;
        w.write_all(c)
            .and_then(|()| {
                writeln!(
                    w,
                    "\t{p}\t.\t{}\t<*>\t.\t.\tEND={p}\tGT\t0/0",
                    char::from(b)
                )
            })
            .map_err(werr)
    })?;
    if first {
        return Err(format!("{sites}: missing header"));
    }
    let file = w.into_inner().map_err(|e| werr(e.into_error()))?;
    drop(file);
    pending.commit()?;
    Ok((records, blocks))
}
