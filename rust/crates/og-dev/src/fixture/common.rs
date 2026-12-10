//! What the table-driven kinds of [`super::lineage`] and [`super::clinical`]
//! share: why a kind stopped ([`Fail`]), the usage text and exit code of a
//! table of kinds, and the line reader and file writer their kinds use.

use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};

/// Why a kind stopped.
#[derive(Debug)]
pub enum Fail {
    /// The arguments are wrong (exit 2).
    Usage(String),
    /// An input is missing or has the wrong shape (exit 1).
    Run(String),
}

impl From<io::Error> for Fail {
    fn from(e: io::Error) -> Self {
        Fail::Run(e.to_string())
    }
}

/// One kind: its name, its usage line and the function that runs it.
pub type Run = fn(&[String], &mut dyn Write, &mut dyn Write) -> Result<(), Fail>;

/// The usage lines of every kind of TABLE, one per line.
pub fn usage(table: &[(&str, &str, Run)]) -> String {
    table
        .iter()
        .map(|(name, args, _)| {
            let line = format!("       og dev fixture {name} {args}");
            format!("{}\n", line.trim_end())
        })
        .collect()
}

/// Runs `og dev fixture KIND ARGS` when KIND is one of the kinds of TABLE;
/// `None` for a kind TABLE does not have. With FLUSH, a failed flush of OUT
/// after the kind ran is the kind's own failure (exit 1), as the clinical
/// kinds have always done; the lineage kinds leave OUT to the caller.
pub fn cli(
    table: &[(&str, &str, Run)],
    flush: bool,
    kind: &str,
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> Option<u8> {
    let (name, line, run) = table.iter().find(|(name, _, _)| *name == kind)?;
    if matches!(args, [a] if a == "-h" || a == "--help") {
        return Some(match writeln!(out, "usage: og dev fixture {name} {line}") {
            Ok(()) => 0,
            Err(e) => {
                let _ = writeln!(err, "og dev fixture {name}: {e}");
                1
            }
        });
    }
    Some(
        match run(args, out, err).and_then(|()| {
            if flush {
                out.flush().map_err(Fail::from)
            } else {
                Ok(())
            }
        }) {
            Ok(()) => 0,
            Err(Fail::Usage(msg)) => {
                let _ = writeln!(
                    err,
                    "usage: og dev fixture {name} {line}\nog dev fixture {name}: error: {msg}"
                );
                2
            }
            Err(Fail::Run(msg)) => {
                let _ = writeln!(err, "og dev fixture {name}: {msg}");
                1
            }
        },
    )
}

/// A [`Fail::Run`] from any message.
pub fn bad(msg: impl Into<String>) -> Fail {
    Fail::Run(msg.into())
}

/// `int(s)` of a table cell (Python's `int` allows surrounding blanks), or
/// an error naming the cell.
pub fn cell_int(s: &str) -> Result<i64, Fail> {
    s.trim()
        .parse()
        .map_err(|_| bad(format!("'{s}' is not a whole number")))
}

/// Calls `f` on each line of `path` (plain or gzip) without its `\n`, as
/// `for l in open(path): l.rstrip("\n")` reads it.
pub fn each_line(path: &str, mut f: impl FnMut(&str) -> Result<(), Fail>) -> Result<(), Fail> {
    let mut input = og_io::open(path).map_err(|e| bad(format!("{path}: {e}")))?;
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if input
            .read_until(b'\n', &mut buf)
            .map_err(|e| bad(format!("{path}: {e}")))?
            == 0
        {
            return Ok(());
        }
        if buf.last() == Some(&b'\n') {
            buf.pop();
        }
        let line = std::str::from_utf8(&buf).map_err(|_| bad(format!("{path}: not UTF-8")))?;
        f(line)?;
    }
}

/// A file to write, buffered, with the path in the error.
pub fn create(path: &str) -> Result<BufWriter<File>, Fail> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|e| bad(format!("{path}: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Takes every write, fails every flush.
    struct FlushFails;

    impl Write for FlushFails {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Err(io::Error::other("flush refused"))
        }
    }

    fn says_x(_: &[String], out: &mut dyn Write, _: &mut dyn Write) -> Result<(), Fail> {
        Ok(write!(out, "x")?)
    }

    const TABLE: &[(&str, &str, Run)] = &[("x", "", says_x)];

    #[test]
    fn only_a_flushing_table_fails_on_a_failed_flush() {
        let mut err = Vec::new();
        assert_eq!(
            cli(TABLE, true, "x", &[], &mut FlushFails, &mut err),
            Some(1)
        );
        assert_eq!(
            String::from_utf8(err).unwrap(),
            "og dev fixture x: flush refused\n"
        );
        let mut err = Vec::new();
        assert_eq!(
            cli(TABLE, false, "x", &[], &mut FlushFails, &mut err),
            Some(0)
        );
        assert!(err.is_empty());
    }
}
