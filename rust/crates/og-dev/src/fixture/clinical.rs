//! `og dev fixture <kind>`: the inputs the clinical, consumer-export and
//! HLA e2e cases make for themselves, and the two consumer-export checks
//! that read the gVCF a second, independent way.
//!
//! Each kind replaces a Python heredoc of a case under `tests/e2e/`. It takes
//! the arguments the heredoc took, in the same order, and writes the same
//! bytes, so a case keeps every count and threshold it asserts.
//!
//! Exit 0 when written, 1 when an input cannot be read or has the wrong
//! shape, 2 on a usage error.

use super::common::{Fail, Run, bad, cell_int, create, each_line};
use std::io::Write;

mod consumer;
mod hla;
mod vep;

const TABLE: &[(&str, &str, Run)] = &[
    (
        "vep-af",
        "HITS.tsv OUT.vcf CHROM POS [--filler] [--want WANT.tsv] [--rsids]",
        vep::af,
    ),
    (
        "consumer-expected",
        "GVCF.gz SITES.tsv.gz PAR.bed",
        consumer::expected,
    ),
    (
        "consumer-roundtrip",
        "LIFTED.tsv CALLS.tsv SITES.tsv.gz CHIP.txt",
        consumer::roundtrip,
    ),
    ("hla-spike", "HLA_DAT OUT_DIR ALLELE...", hla::spike),
];

/// The usage lines of every kind, one per line.
pub fn usage() -> String {
    super::common::usage(TABLE)
}

/// Runs `og dev fixture KIND ARGS` when KIND is one of these kinds; `None`
/// for a kind this module does not have.
pub fn cli(kind: &str, args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    super::common::cli(TABLE, true, kind, args, out, err)
}

/// The parts of a GT, split on `/` and `|` as `re.split(r"[/|]", gt)` splits
/// it (empty parts kept).
fn gt_parts(gt: &str) -> Vec<&str> {
    gt.split(['/', '|']).collect()
}

/// Python's `repr` of a list of plain strings: `['A', 'G']`.
fn repr_list(items: &[String]) -> String {
    let quoted: Vec<String> = items.iter().map(|x| format!("'{x}'")).collect();
    format!("[{}]", quoted.join(", "))
}

#[cfg(test)]
pub(crate) mod testutil {
    use std::path::PathBuf;

    /// A fresh scratch folder for one test.
    pub fn dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-clinical-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).expect("scratch");
        d
    }

    /// Runs a kind; returns its exit code, stdout and stderr.
    pub fn run(kind: &str, args: &[&str]) -> (u8, String, String) {
        let args: Vec<String> = args.iter().map(|s| s.to_string()).collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = super::cli(kind, &args, &mut out, &mut err).expect("a kind of this module");
        (
            code,
            String::from_utf8(out).expect("utf8"),
            String::from_utf8(err).expect("utf8"),
        )
    }

    /// A path in `d` as a string argument.
    pub fn arg(d: &std::path::Path, name: &str) -> String {
        d.join(name).to_str().expect("utf8").to_string()
    }

    /// Writes `text` gzipped to `path`.
    pub fn gz(path: &std::path::Path, text: &str) {
        use std::io::Write;
        let f = std::fs::File::create(path).expect("create");
        let mut w = flate2::write::GzEncoder::new(f, flate2::Compression::default());
        w.write_all(text.as_bytes()).expect("write");
        w.finish().expect("finish");
    }
}

#[cfg(test)]
mod tests {
    use super::testutil::run;

    #[test]
    fn every_kind_prints_its_usage_and_refuses_bad_arguments() {
        for (name, line, _) in super::TABLE {
            let (code, out, _) = run(name, &["--help"]);
            assert_eq!(code, 0, "{name}");
            assert_eq!(out, format!("usage: og dev fixture {name} {line}\n"));
            let (code, _, err) = run(name, &[]);
            assert_eq!(code, 2, "{name}: {err}");
            assert!(
                err.starts_with(&format!("usage: og dev fixture {name} ")),
                "{err}"
            );
        }
    }

    #[test]
    fn fixture_help_and_an_unknown_kind_list_every_clinical_kind() {
        for (args, want) in [(["--help"], 0), (["bogus"], 2)] {
            let args: Vec<String> = args.iter().map(|s| s.to_string()).collect();
            let (mut out, mut err) = (Vec::new(), Vec::new());
            assert_eq!(crate::fixture::cli(&args, &mut out, &mut err), want);
            let text = String::from_utf8([out, err].concat()).expect("utf8");
            for (name, line, _) in super::TABLE {
                let usage = format!("og dev fixture {name} {line}\n");
                assert!(text.contains(&usage), "{name}: {text}");
            }
        }
    }

    #[test]
    fn a_kind_of_another_module_is_not_taken() {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert!(super::cli("rfc1", &[], &mut out, &mut err).is_none());
    }
}
