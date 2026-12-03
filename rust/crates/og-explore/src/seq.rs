//! `og explore seq`: the reference bases of one window, read through the
//! FASTA's `.fai` index (one seek, never the whole file).
//!
//! - The window is `chrom:start-end`, 0-based with an exclusive end, at
//!   most [`MAX`] bases; an end past the chromosome is cut to its length.
//! - The bases come out uppercase, with no line break.
//! - A contig of the `.fai` named `chrom:a-b` (1-based, inclusive, the
//!   name `samtools faidx ref.fa chrom:a-b` writes) stands for that stretch
//!   of `chrom`, so a slice of the reference answers for the windows inside
//!   it. The tests and the public demo read such a slice.

use std::fmt;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// The most bases one window may hold: one tile of the page.
pub const MAX: u64 = 4096;

/// Why no window was read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SeqError {
    /// The region is not a window (exit 2).
    Usage(String),
    /// No reference, no index, or no such stretch in it (exit 3).
    NoReference(String),
}

impl fmt::Display for SeqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SeqError::Usage(s) | SeqError::NoReference(s) => f.write_str(s),
        }
    }
}

/// A window: chromosome, 0-based start, exclusive end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Window {
    pub chrom: String,
    pub s: u64,
    pub e: u64,
}

/// Parses `chrom:start-end` (0-based, end exclusive, at most [`MAX`] bases).
pub fn parse_region(region: &str) -> Result<Window, SeqError> {
    let bad = |why: &str| SeqError::Usage(format!("{region:?}: {why}"));
    let (chrom, span) = region
        .rsplit_once(':')
        .ok_or_else(|| bad("expected CHROM:START-END"))?;
    if chrom.is_empty()
        || !chrom
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-'))
    {
        return Err(bad("not a chromosome name"));
    }
    let (a, b) = span
        .split_once('-')
        .ok_or_else(|| bad("expected CHROM:START-END"))?;
    let num = |x: &str| {
        (!x.is_empty() && x.len() <= 12 && x.bytes().all(|c| c.is_ascii_digit()))
            .then(|| x.parse::<u64>().ok())
            .flatten()
    };
    let (Some(s), Some(e)) = (num(a), num(b)) else {
        return Err(bad("START and END are whole numbers"));
    };
    if e <= s {
        return Err(bad("END must be after START"));
    }
    if e - s > MAX {
        return Err(bad(&format!("a window holds at most {MAX} bases")));
    }
    Ok(Window {
        chrom: chrom.to_owned(),
        s,
        e,
    })
}

/// One line of a `.fai`.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Entry {
    name: String,
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

fn fai_path(fasta: &Path) -> PathBuf {
    let mut p = fasta.as_os_str().to_owned();
    p.push(".fai");
    PathBuf::from(p)
}

fn read_fai(fai: &Path) -> Result<Vec<Entry>, SeqError> {
    let text = std::fs::read_to_string(fai)
        .map_err(|e| SeqError::NoReference(format!("{}: {e}", fai.display())))?;
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .enumerate()
        .map(|(i, l)| {
            let f: Vec<&str> = l.split('\t').collect();
            let n = |k: usize| f.get(k).and_then(|x| x.trim().parse::<u64>().ok());
            match (n(1), n(2), n(3), n(4)) {
                // A line ends in \n or \r\n: one or two bytes past its bases.
                (Some(len), Some(offset), Some(lb), Some(lw))
                    if lb > 0 && lw > lb && lw - lb <= 2 =>
                {
                    Ok(Entry {
                        name: f[0].to_owned(),
                        len,
                        offset,
                        line_bases: lb,
                        line_bytes: lw,
                    })
                }
                _ => Err(SeqError::NoReference(format!(
                    "{}:{}: not a .fai line",
                    fai.display(),
                    i + 1
                ))),
            }
        })
        .collect()
}

/// The contig that holds the window, and the window's start inside it.
fn locate<'a>(entries: &'a [Entry], w: &Window) -> Result<(&'a Entry, u64, u64), SeqError> {
    if let Some(e) = entries.iter().find(|e| e.name == w.chrom) {
        if w.s >= e.len {
            return Err(SeqError::NoReference(format!(
                "{}:{}-{} starts past the end of {} ({} bases)",
                w.chrom, w.s, w.e, w.chrom, e.len
            )));
        }
        return Ok((e, w.s, w.e.min(e.len)));
    }
    // A slice named chrom:a-b (1-based, inclusive).
    for e in entries {
        let Some((c, span)) = e.name.rsplit_once(':') else {
            continue;
        };
        let Some((a, b)) = span.split_once('-') else {
            continue;
        };
        let (Ok(a), Ok(b)) = (a.parse::<u64>(), b.parse::<u64>()) else {
            continue;
        };
        if c != w.chrom || a == 0 || b < a || b - a + 1 != e.len {
            continue;
        }
        let (lo, hi) = (a - 1, b);
        if w.s >= lo && w.e <= hi {
            return Ok((e, w.s - lo, w.e - lo));
        }
    }
    Err(SeqError::NoReference(format!(
        "the reference holds no {}:{}-{}",
        w.chrom, w.s, w.e
    )))
}

/// The uppercase bases of `w` from `fasta` (and its `.fai`).
pub fn window(fasta: &Path, w: &Window) -> Result<String, SeqError> {
    if !fasta.is_file() {
        return Err(SeqError::NoReference(format!(
            "no reference genome at {}",
            fasta.display()
        )));
    }
    let name = fasta.to_string_lossy();
    if name.ends_with(".gz") {
        return Err(SeqError::NoReference(format!(
            "{name}: a compressed reference cannot be read here; use the plain FASTA with its .fai"
        )));
    }
    let fai = fai_path(fasta);
    if !fai.is_file() {
        return Err(SeqError::NoReference(format!(
            "no index {}: run samtools faidx on the reference",
            fai.display()
        )));
    }
    let entries = read_fai(&fai)?;
    let (e, s, end) = locate(&entries, w)?;
    let bad = || {
        SeqError::NoReference(format!(
            "{name}: the .fai does not match the file ({} points past its end)",
            e.name
        ))
    };
    // Checked: a .fai is a file, not a promise.
    let byte = |p: u64| {
        (p / e.line_bases)
            .checked_mul(e.line_bytes)
            .and_then(|x| x.checked_add(p % e.line_bases))
            .and_then(|x| x.checked_add(e.offset))
    };
    let (from, to) = match (byte(s), byte(end - 1).and_then(|b| b.checked_add(1))) {
        (Some(a), Some(b)) if a < b => (a, b),
        _ => return Err(bad()),
    };
    let mut f = File::open(fasta).map_err(|x| SeqError::NoReference(format!("{name}: {x}")))?;
    let size = f
        .metadata()
        .map_err(|x| SeqError::NoReference(format!("{name}: {x}")))?
        .len();
    // Never more than the window's own bytes, and never past the file.
    if to > size || to - from > MAX * 3 {
        return Err(bad());
    }
    f.seek(SeekFrom::Start(from))
        .map_err(|x| SeqError::NoReference(format!("{name}: {x}")))?;
    let mut raw = Vec::with_capacity((to - from) as usize);
    f.take(to - from)
        .read_to_end(&mut raw)
        .map_err(|x| SeqError::NoReference(format!("{name}: {x}")))?;
    let bases: String = raw
        .iter()
        .filter(|b| !matches!(b, b'\n' | b'\r'))
        .map(|b| b.to_ascii_uppercase() as char)
        .collect();
    if bases.len() as u64 != end - s {
        return Err(SeqError::NoReference(format!(
            "{name}: the .fai does not match the file (read {} bases, expected {})",
            bases.len(),
            end - s
        )));
    }
    Ok(bases)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions() {
        assert_eq!(
            parse_region("chr2:233754624-233758720"),
            Ok(Window {
                chrom: "chr2".into(),
                s: 233_754_624,
                e: 233_758_720
            })
        );
        for bad in [
            "chr2",
            "chr2:5",
            "chr2:5-5",
            "chr2:9-3",
            "chr2:0-4097",
            "chr2:-1-3",
            "chr 2:1-3",
            ":1-3",
            "chr2:1,000-2,000",
        ] {
            assert!(
                matches!(parse_region(bad), Err(SeqError::Usage(_))),
                "{bad}"
            );
        }
        assert!(parse_region("chr2:0-4096").is_ok());
    }

    #[test]
    fn a_reference_and_a_slice() {
        let dir = std::env::temp_dir().join(format!("og-explore-seq-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // chrA: 10 bases on lines of 4; a slice of chrB from 101 to 106.
        let fa = dir.join("r.fa");
        std::fs::write(&fa, ">chrA\nacgt\nACGT\nNN\n>chrB:101-106\nTTGGCC\n").unwrap();
        std::fs::write(
            dir.join("r.fa.fai"),
            "chrA\t10\t6\t4\t5\nchrB:101-106\t6\t33\t60\t61\n",
        )
        .unwrap();
        let w = |c: &str, s, e| Window {
            chrom: c.into(),
            s,
            e,
        };
        assert_eq!(window(&fa, &w("chrA", 0, 10)).unwrap(), "ACGTACGTNN");
        assert_eq!(window(&fa, &w("chrA", 3, 6)).unwrap(), "TAC");
        assert_eq!(window(&fa, &w("chrA", 8, 50)).unwrap(), "NN");
        assert_eq!(window(&fa, &w("chrB", 102, 105)).unwrap(), "GGC");
        assert!(matches!(
            window(&fa, &w("chrB", 99, 102)),
            Err(SeqError::NoReference(_))
        ));
        assert!(matches!(
            window(&fa, &w("chrA", 10, 12)),
            Err(SeqError::NoReference(_))
        ));
        assert!(matches!(
            window(&fa, &w("chrZ", 0, 1)),
            Err(SeqError::NoReference(_))
        ));
        assert!(matches!(
            window(&dir.join("none.fa"), &w("chrA", 0, 1)),
            Err(SeqError::NoReference(_))
        ));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_fai_that_lies_is_refused_before_anything_is_read() {
        let dir = std::env::temp_dir().join(format!("og-explore-seq-bad-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("r.fa");
        std::fs::write(&fa, ">chrA\nacgt\nACGT\nNN\n").unwrap();
        let w = Window {
            chrom: "chrA".into(),
            s: 0,
            e: 10,
        };
        for fai in [
            // An offset that overflows the byte arithmetic.
            "chrA\t10\t18446744073709551610\t4\t5\n",
            // A line width that would make the window terabytes long.
            "chrA\t10\t6\t4\t1099511627776\n",
            // An offset past the end of the file.
            "chrA\t10\t5000\t4\t5\n",
        ] {
            std::fs::write(dir.join("r.fa.fai"), fai).unwrap();
            assert!(
                matches!(window(&fa, &w), Err(SeqError::NoReference(_))),
                "{fai:?}"
            );
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
