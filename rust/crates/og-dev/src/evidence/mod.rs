//! `og dev evidence`: the measurements of `.github/workflows/public-evidence.yml`
//! on public data (GIAB's HG002), which were Python inside the workflow.
//!
//! - `og dev evidence clashes RAW.vcf.gz SPLIT.vcf.gz DATA_DIR OUT.tsv`: the
//!   positions with two records or more, one of them an SNV, in the VCF as
//!   GIAB writes it and split with `bcftools norm -m-`, on the chromosomes
//!   of the archaic tables in DATA_DIR (`chr*.tsv.gz`), and how many rows of
//!   those tables sit at such a position. OUT holds `raw_positions`,
//!   `raw_on_table`, `split_positions` and `split_on_table`.
//! - `og dev evidence hg002-gvcf TRUTH.vcf.gz TRUTH.bed REF.fasta SITES.tsv OUT.vcf`:
//!   a gVCF of GIAB's genotypes plus a one-base reference block at every
//!   panel site inside the benchmark regions that no GIAB record covers,
//!   with the reference base from the FASTA (through its `.fai`). The
//!   output is unsorted: the workflow sorts it with bcftools.
//! - `og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN`: the Y
//!   benchmark. CALLS has the columns `sample`, `published`, `tool` and
//!   `call`: a man's published haplogroup, written `<clade>-<SNP>` as
//!   Poznik et al. 2016 give it, and the branch a tool placed him on. Both
//!   are placed on the current YFull tree (TREE, `current_tree.json`): the
//!   published call by its SNP (a SNP on two branches by the clade letter
//!   too), the tool's by its branch id, else by the SNP after the dash.
//!   Each call is `exact`, `below` (deeper on the same
//!   line), `ancestor` (above it only), `sibling` (splits off at the
//!   published branch's parent), `wrong` (splits off higher), `no_call` or
//!   `unknown_name`. OUT has one row per call; one table row per tool goes
//!   to stdout. It exits 1 when a tool puts fewer than MIN of its men on
//!   the published branch or below it (MIN is a share from 0 to 1): the
//!   gate of the workflow's y-benchmark job.
//! - `og dev evidence lpa-truth`: the KIV-2 repeats of each haplotype of
//!   the public assemblies the LPA benchmark compares with ([`LPA_TRUTH`]),
//!   one row per genome: `sample`, `hap1`, `hap2`, `total`.
//! - `og dev evidence lpa-bench CALLS.tsv OUT.tsv MIN`: the LPA benchmark.
//!   CALLS has the columns `sample`, `kiv2_copies`, `ci95_low` and
//!   `ci95_high`, from step 46's table of each genome's short reads. OUT has
//!   one row per genome: the assembled count, the estimate, its interval,
//!   whether the interval holds the count and ln((estimate + 2) / (count +
//!   2)). The table and the summary (bias, spread, share held) go to stdout.
//!   It exits 1 when the interval holds the count in fewer than MIN of the
//!   genomes: the gate of the workflow's lpa-benchmark job.
//!
//! - `og dev evidence accuracy Q100.csv V421.csv SV.json GATE.tsv VERSIONS.env` prints a
//!   Markdown table from hap.py extended CSVs and a Truvari variant summary.
//!   A missing row, missing threshold or score below a threshold fails.
//! - `og dev evidence accuracy-measure Q100.csv V421.csv SV.json VERSIONS.env` prints
//!   the same table when establishing a gate from a baseline run.
//!
//! - `og dev evidence accuracy-controls QUERY.vcf.gz ANNOTATED.vcf.gz TRUTH.vcf.gz REGIONS.bed REF.fa REMOVE.vcf ADD.vcf`
//!   writes two red controls for the v4.2.1 score. Remove confirmed true SNVs
//!   for 1% of annotated true calls or add reference-discordant SNVs for 1%
//!   of assessed calls. Sort and index ADD.vcf before scoring it.
//!   The two controls are one result: `accuracy-controls.sha256`, beside
//!   REMOVE.vcf, names both with their SHA-256 and is written only after both
//!   are in place. A run that fails leaves no such file, so check it with
//!   `sha256sum --check` before scoring either control.
//!
//! The first two stream their VCFs. hg002-gvcf keeps, per chromosome, the merged
//! spans the GIAB records cover instead of every covered position, and
//! reads one reference base per site with a positioned read.
//!
//! Exit 0 when written, 1 when an input cannot be read or parsed or a
//! gate fails (y-bench and lpa-bench after OUT is written, accuracy after
//! its table is printed), 2 on a usage error.

use crate::output::lines;
use std::collections::HashMap;
use std::io::Write;

mod accuracy;
mod gvcf;
mod lpa;
mod ybench;

use accuracy::{accuracy_controls, accuracy_report};
use gvcf::{clashes, hg002_gvcf};
pub use lpa::LPA_TRUTH;
use lpa::{lpa_bench, lpa_truth};
use ybench::y_bench;

const USAGE: &str = "usage: og dev evidence clashes RAW.vcf.gz SPLIT.vcf.gz DATA_DIR OUT.tsv\n       og dev evidence hg002-gvcf TRUTH.vcf.gz TRUTH.bed REF.fasta SITES.tsv OUT.vcf\n       og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN\n       og dev evidence lpa-truth\n       og dev evidence lpa-bench CALLS.tsv OUT.tsv MIN\n       og dev evidence accuracy Q100.csv V421.csv SV.json GATE.tsv VERSIONS.env\n       og dev evidence accuracy-measure Q100.csv V421.csv SV.json VERSIONS.env\n       og dev evidence accuracy-controls QUERY.vcf.gz ANNOTATED.vcf.gz TRUTH.vcf.gz REGIONS.bed REF.fa REMOVE.vcf ADD.vcf\n";

/// Runs `og dev evidence ARGS`; returns the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let usage = |err: &mut dyn Write, msg: &str| {
        let _ = writeln!(err, "{USAGE}og dev evidence: error: {msg}");
        2
    };
    let rest = args.get(1..).unwrap_or(&[]);
    let result = match args.first().map(String::as_str) {
        Some("clashes") if rest.len() == 4 => clashes(&rest[0], &rest[1], &rest[2], &rest[3]),
        Some("hg002-gvcf") if rest.len() == 5 => {
            hg002_gvcf(&rest[0], &rest[1], &rest[2], &rest[3], &rest[4]).map(|(records, blocks)| {
                let _ = writeln!(
                    out,
                    "gVCF: {records} GIAB records, {blocks} reference blocks at panel sites"
                );
            })
        }
        Some("y-bench") if rest.len() == 4 => y_bench(&rest[0], &rest[1], &rest[2], &rest[3], out),
        Some("lpa-truth") if rest.is_empty() => {
            lpa_truth(out);
            Ok(())
        }
        Some("lpa-bench") if rest.len() == 3 => lpa_bench(&rest[0], &rest[1], &rest[2], out),
        Some("accuracy") if rest.len() == 5 => accuracy_report(rest, Some(&rest[3]), &rest[4], out),
        Some("accuracy-measure") if rest.len() == 4 => accuracy_report(rest, None, &rest[3], out),
        Some("accuracy-controls") if rest.len() == 7 => accuracy_controls(rest, out),
        Some(
            "accuracy" | "accuracy-measure" | "accuracy-controls" | "clashes" | "hg002-gvcf"
            | "y-bench" | "lpa-truth" | "lpa-bench",
        ) => {
            return usage(err, "wrong number of arguments");
        }
        Some("-h" | "--help") => {
            let _ = out.write_all(USAGE.as_bytes());
            return 0;
        }
        Some(other) => return usage(err, &format!("unknown evidence '{other}'")),
        None => return usage(err, "the following arguments are required: evidence"),
    };
    match result {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "og dev evidence: {e}");
            1
        }
    }
}

fn pos(field: &[u8], path: &str) -> Result<u64, String> {
    std::str::from_utf8(field)
        .ok()
        .and_then(|s| s.trim().parse().ok())
        .ok_or_else(|| {
            format!(
                "{path}: position '{}' is not a number",
                String::from_utf8_lossy(field)
            )
        })
}

/// One `.fai` row: length, byte offset, bases per line, bytes per line.
struct Fai {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

fn read_fai(path: &str) -> Result<HashMap<Vec<u8>, Fai>, String> {
    let mut fai = HashMap::new();
    lines(path, |line| {
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        let n = |i: usize| {
            f.get(i)
                .ok_or_else(|| format!("{path}: a row has fewer than 5 columns"))
                .and_then(|x| pos(x, path))
        };
        let row = Fai {
            len: n(1)?,
            offset: n(2)?,
            line_bases: n(3)?,
            line_bytes: n(4)?,
        };
        if row.line_bases == 0 {
            return Err(format!("{path}: a row has 0 bases per line"));
        }
        fai.insert(f[0].to_vec(), row);
        Ok(())
    })?;
    Ok(fai)
}

/// Sorted, merged half-open spans `[start, end)` of 1-based positions.
fn merge(mut spans: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    spans.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (s, e) in spans {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// Is `p` inside one of the sorted, disjoint spans?
fn inside(spans: &[(u64, u64)], p: u64) -> bool {
    let i = spans.partition_point(|&(s, _)| s <= p);
    i.checked_sub(1)
        .and_then(|j| spans.get(j))
        .is_some_and(|&(_, end)| p < end)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::{open, publish};
    use std::collections::BTreeSet;
    use std::fs;
    use std::os::unix::fs::PermissionsExt;
    use std::path::{Path, PathBuf};

    #[test]
    fn hg002_gvcf_keeps_truth_and_adds_only_valid_reference_blocks() {
        let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let inputs = repo.join("tests/parity/inputs/dev-evidence-hg002-gvcf");
        let temp = std::env::temp_dir().join(format!(
            "og-evidence-gvcf-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&temp).unwrap();
        let output = temp.join("out.vcf");
        let args = [
            "hg002-gvcf".to_owned(),
            inputs.join("truth.vcf.gz").to_str().unwrap().to_owned(),
            inputs
                .join("truth-past-end.bed")
                .to_str()
                .unwrap()
                .to_owned(),
            inputs.join("ref.fasta").to_str().unwrap().to_owned(),
            inputs
                .join("sites-past-end.tsv")
                .to_str()
                .unwrap()
                .to_owned(),
            output.to_str().unwrap().to_owned(),
        ];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&args, &mut out, &mut err), 0, "{err:?}");
        assert_eq!(
            out,
            b"gVCF: 4 GIAB records, 1 reference blocks at panel sites\n"
        );
        assert!(err.is_empty());
        let actual = fs::read(&output).unwrap();
        fs::remove_dir_all(&temp).unwrap();
        assert_eq!(
            actual,
            include_bytes!(
                "../../../../../tests/parity/golden/dev-evidence-hg002-gvcf/past-the-end/out.vcf"
            )
        );
    }

    struct Case {
        dir: std::path::PathBuf,
        kind: &'static str,
    }

    impl Case {
        fn new(kind: &'static str, label: &str) -> Self {
            let dir = std::env::temp_dir().join(format!(
                "og-evidence-{kind}-{label}-{}-{:?}",
                std::process::id(),
                std::thread::current().id()
            ));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            let src = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../tests/parity/inputs")
                .join(format!("dev-evidence-{kind}"));
            for e in fs::read_dir(src).unwrap() {
                let e = e.unwrap();
                fs::copy(e.path(), dir.join(e.file_name())).unwrap();
            }
            Self { dir, kind }
        }
        fn text(&self, name: &str) -> Vec<u8> {
            use std::io::Read;
            let mut bytes = Vec::new();
            open(self.dir.join(name).to_str().unwrap(), name.ends_with(".gz"))
                .unwrap()
                .read_to_end(&mut bytes)
                .unwrap();
            bytes
        }
        fn put(&self, name: &str, bytes: &[u8]) {
            if name.ends_with(".gz") {
                let mut gz =
                    flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                gz.write_all(bytes).unwrap();
                fs::write(self.dir.join(name), gz.finish().unwrap()).unwrap();
            } else {
                fs::write(self.dir.join(name), bytes).unwrap();
            }
        }
        fn args(&self) -> Vec<String> {
            let p = |n: &str| self.dir.join(n).to_str().unwrap().to_owned();
            if self.kind == "clashes" {
                vec![
                    "clashes".to_owned(),
                    p("raw.vcf.gz"),
                    p("split.vcf.gz"),
                    self.dir.to_str().unwrap().to_owned(),
                    p("out"),
                ]
            } else {
                vec![
                    "hg002-gvcf".to_owned(),
                    p("truth.vcf.gz"),
                    p("truth.bed"),
                    p("ref.fasta"),
                    p("sites.tsv"),
                    p("out"),
                ]
            }
        }
        fn run(&self) -> Result<(), String> {
            let (mut out, mut err) = (Vec::new(), Vec::new());
            match cli(&self.args(), &mut out, &mut err) {
                0 => Ok(()),
                1 => Err(String::from_utf8(err).unwrap()),
                code => panic!("unexpected CLI exit {code}: {err:?}"),
            }
        }
        fn fails_without_publication(&self) {
            fs::write(self.dir.join("out"), b"PREVIOUS OUTPUT\n").unwrap();
            assert!(self.run().is_err(), "{} must fail", self.dir.display());
            assert_eq!(
                fs::read(self.dir.join("out")).unwrap(),
                b"PREVIOUS OUTPUT\n"
            );
            let leftovers: Vec<_> = fs::read_dir(&self.dir)
                .unwrap()
                .filter_map(|e| {
                    let name = e.unwrap().file_name();
                    name.to_str()
                        .filter(|n| n.starts_with(".out."))
                        .map(str::to_owned)
                })
                .collect();
            assert!(leftovers.is_empty(), "{leftovers:?}");
        }
    }
    impl Drop for Case {
        fn drop(&mut self) {
            fs::remove_dir_all(&self.dir).unwrap();
        }
    }

    #[test]
    fn evidence_status_uses_checked_runner() {
        for kind in ["clashes", "hg002-gvcf"] {
            let c = Case::new(kind, "streams");
            crate::stream_tests::assert_status_errors(cli, &c.args(), kind == "hg002-gvcf");
        }
    }

    #[test]
    fn fai_offsets_reject_overflow_and_out_of_file_before_publication() {
        for (offset, bases, bytes, position) in [
            (18446744073709551598u64, 1, 2, 13),
            (1, 1, u64::MAX, 3),
            (u64::MAX, 1, 1, 1),
            (u64::MAX - 1, 50, 51, 3),
            (1000, 50, 51, 1),
        ] {
            let c = Case::new("hg002-gvcf", &format!("offset-{offset}-{position}"));
            c.put(
                "ref.fasta.fai",
                format!("chrA\t50\t{offset}\t{bases}\t{bytes}\n").as_bytes(),
            );
            c.put(
                "sites.tsv",
                format!("id\tchr\tpos\nx\tchrA\t{position}\n").as_bytes(),
            );
            c.put("truth.bed", b"chrA\t0\t50\n");
            c.put(
                "truth.vcf.gz",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n",
            );
            c.fails_without_publication();
            assert!(c.run().unwrap_err().contains(": invalid FASTA offset:"));
        }
    }

    #[test]
    fn late_vcf_headers_fail_before_publication() {
        for header in [b"##late=yes\n".as_slice(), b"#CHROM\tPOS\n"] {
            let c = Case::new("hg002-gvcf", &format!("late-{}", header.len()));
            c.put(
                "truth.vcf.gz",
                &[c.text("truth.vcf.gz"), header.to_vec()].concat(),
            );
            c.fails_without_publication();
            assert!(
                c.run()
                    .unwrap_err()
                    .contains(": VCF header after first data record")
            );
        }
    }

    #[test]
    fn empty_gzip_inputs_and_unused_zero_width_fai_rows_fail() {
        for (kind, name) in [
            ("clashes", "raw.vcf.gz"),
            ("clashes", "split.vcf.gz"),
            ("clashes", "chrA.tsv.gz"),
            ("hg002-gvcf", "truth.vcf.gz"),
        ] {
            let c = Case::new(kind, name);
            fs::write(c.dir.join(name), b"").unwrap();
            c.fails_without_publication();
            assert!(
                c.run()
                    .unwrap_err()
                    .contains(": wrong compression (expected gzip)")
            );
        }
        let c = Case::new("hg002-gvcf", "unused-row");
        c.put(
            "ref.fasta.fai",
            &[c.text("ref.fasta.fai"), b"chrUnused\t0\t0\t0\t0\n".to_vec()].concat(),
        );
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains(": a row has 0 bases per line")
        );
    }

    #[test]
    fn gzip_fasta_with_ascii_fname_is_refused_by_format_guard() {
        let c = Case::new("hg002-gvcf", "fname");
        let mut gz = flate2::GzBuilder::new()
            .filename(vec![b'A'; 200])
            .write(Vec::new(), flate2::Compression::default());
        gz.write_all(&c.text("ref.fasta")).unwrap();
        fs::write(c.dir.join("ref.fasta"), gz.finish().unwrap()).unwrap();
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains(": wrong compression (expected plain)")
        );
    }

    #[test]
    fn non_writable_parents_preserve_evidence_destinations() {
        for kind in ["clashes", "hg002-gvcf"] {
            let c = Case::new(kind, "parent-mode");
            fs::write(c.dir.join("out"), b"PREVIOUS OUTPUT\n").unwrap();
            fs::set_permissions(&c.dir, fs::Permissions::from_mode(0o555)).unwrap();
            let result = c.run();
            fs::set_permissions(&c.dir, fs::Permissions::from_mode(0o755)).unwrap();
            assert!(
                result
                    .unwrap_err()
                    .contains(": parent directory is not writable")
            );
            assert_eq!(fs::read(c.dir.join("out")).unwrap(), b"PREVIOUS OUTPUT\n");
        }
    }

    #[test]
    fn selected_truncated_clash_records_fail() {
        for name in ["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"] {
            let c = Case::new("clashes", name);
            c.put(
                name,
                if name == "chrA.tsv.gz" {
                    b"chrA"
                } else {
                    b"chrA\t3\n"
                },
            );
            c.fails_without_publication();
        }
    }

    #[test]
    fn missing_panel_header_and_blank_bed_fail() {
        for name in ["sites.tsv", "truth.bed"] {
            let c = Case::new("hg002-gvcf", name);
            let bytes = if name == "sites.tsv" {
                vec![]
            } else {
                [c.text(name), b"\n".to_vec()].concat()
            };
            c.put(name, &bytes);
            c.fails_without_publication();
        }
    }

    #[test]
    fn every_evidence_text_input_rejects_invalid_utf8() {
        for (kind, names) in [
            ("clashes", vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"]),
            (
                "hg002-gvcf",
                vec!["truth.vcf.gz", "truth.bed", "ref.fasta.fai", "sites.tsv"],
            ),
        ] {
            for name in names {
                let c = Case::new(kind, name);
                // Invalid bytes in a header or filtered-out record must still fail.
                let mut bytes = c.text(name);
                bytes.extend_from_slice(b"#ignored\xff\n");
                c.put(name, &bytes);
                c.fails_without_publication();
            }
        }
    }

    #[test]
    fn every_evidence_text_input_has_universal_newlines() {
        for (kind, names) in [
            (
                "clashes",
                vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz", "chrB.tsv.gz"],
            ),
            (
                "hg002-gvcf",
                vec!["truth.vcf.gz", "truth.bed", "ref.fasta.fai", "sites.tsv"],
            ),
        ] {
            for name in names {
                for ending in [b"\r".as_slice(), b"\r\n".as_slice()] {
                    let c = Case::new(kind, &format!("{name}-{}", ending.len()));
                    c.run().unwrap();
                    let expected = fs::read(c.dir.join("out")).unwrap();
                    let bytes = c
                        .text(name)
                        .split(|b| *b == b'\n')
                        .collect::<Vec<_>>()
                        .join(ending);
                    c.put(name, &bytes);
                    c.run().unwrap();
                    assert_eq!(
                        fs::read(c.dir.join("out")).unwrap(),
                        expected,
                        "{kind}/{name}/{ending:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn failed_gvcf_inputs_preserve_existing_output() {
        for name in ["truth.vcf.gz", "sites.tsv"] {
            for fault in ["missing", "directory", "malformed", "truncated"] {
                let c = Case::new("hg002-gvcf", &format!("{name}-{fault}"));
                let path = c.dir.join(name);
                match fault {
                    "missing" => fs::remove_file(path).unwrap(),
                    "directory" => {
                        fs::remove_file(&path).unwrap();
                        fs::create_dir(path).unwrap();
                    }
                    "malformed" => {
                        let mut bytes = c.text(name);
                        bytes.extend_from_slice(b"bad\n");
                        c.put(name, &bytes);
                    }
                    _ if name.ends_with(".gz") => {
                        let mut bytes = fs::read(&path).unwrap();
                        bytes.truncate(bytes.len() - 5);
                        fs::write(path, bytes).unwrap();
                    }
                    _ => c.put(name, b"header\nbad\n"),
                }
                c.fails_without_publication();
            }
        }
    }

    #[test]
    fn explicit_compression_is_required_at_every_input() {
        for (kind, names) in [
            ("clashes", vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"]),
            (
                "hg002-gvcf",
                vec![
                    "truth.vcf.gz",
                    "truth.bed",
                    "ref.fasta.fai",
                    "ref.fasta",
                    "sites.tsv",
                ],
            ),
        ] {
            for name in names {
                let c = Case::new(kind, &format!("compression-{name}"));
                let bytes = c.text(name);
                let wrong = if name.ends_with(".gz") {
                    bytes
                } else {
                    let mut gz =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                    gz.write_all(&bytes).unwrap();
                    gz.finish().unwrap()
                };
                fs::write(c.dir.join(name), wrong).unwrap();
                c.fails_without_publication();
                assert!(
                    c.run()
                        .unwrap_err()
                        .contains(": wrong compression (expected "),
                    "{name}"
                );
            }
        }
    }

    #[test]
    fn bed_rejects_python_whitespace_inside_fields_and_as_separators() {
        for ch in [
            '\u{2028}', '\u{85}', '\u{b}', '\u{a0}', '\u{1c}', '\u{1d}', '\u{1e}', '\u{1f}',
        ] {
            for embedded in [true, false] {
                let c = Case::new("hg002-gvcf", &format!("space-{}-{embedded}", ch as u32));
                let text = String::from_utf8(c.text("truth.bed")).unwrap();
                let text = if embedded {
                    text.replacen("chrA", &format!("chr{ch}A"), 1)
                } else {
                    text.replace('\t', &ch.to_string())
                };
                c.put("truth.bed", text.as_bytes());
                c.fails_without_publication();
                assert!(c.run().unwrap_err().contains("unsupported whitespace"));
            }
        }
    }

    #[test]
    fn publication_preserves_permissions_and_follows_symlinks() {
        use std::os::unix::fs::{PermissionsExt, symlink};
        let c = Case::new("clashes", "publication");
        let target = c.dir.join("target");
        let link = c.dir.join("link");
        fs::write(&target, b"old").unwrap();
        fs::set_permissions(&target, fs::Permissions::from_mode(0o600)).unwrap();
        symlink("target", &link).unwrap();
        publish(&link, b"new").unwrap();
        assert!(
            fs::symlink_metadata(&link)
                .unwrap()
                .file_type()
                .is_symlink()
        );
        assert_eq!(fs::read(&target).unwrap(), b"new");
        assert_eq!(
            fs::metadata(&target).unwrap().permissions().mode() & 0o777,
            0o600
        );
        fs::set_permissions(&target, fs::Permissions::from_mode(0o4600)).unwrap();
        publish(&link, b"new").unwrap();
        assert_eq!(
            fs::metadata(&target).unwrap().permissions().mode() & 0o7777,
            0o4600
        );
        fs::set_permissions(&target, fs::Permissions::from_mode(0o444)).unwrap();
        assert!(publish(&link, b"bad").unwrap_err().contains("read-only"));
        assert_eq!(fs::read(&target).unwrap(), b"new");
        let dir_link = c.dir.join("dir-link");
        symlink(&c.dir, &dir_link).unwrap();
        for path in [&c.dir, &dir_link] {
            assert!(
                publish(path, b"bad")
                    .unwrap_err()
                    .contains("not a regular file")
            );
        }
    }

    #[test]
    fn approved_strict_evidence_shapes_fail_with_stable_errors() {
        for value in ["3_0", "٣", "-3", "18446744073709551616"] {
            let c = Case::new("hg002-gvcf", value);
            c.put(
                "truth.vcf.gz",
                format!("chrA\t{value}\t.\tA\tC\n").as_bytes(),
            );
            c.fails_without_publication();
            assert!(c.run().unwrap_err().contains("not a number"));
        }
        let c = Case::new("hg002-gvcf", "short-vcf");
        c.put("truth.vcf.gz", b"chrA\t3\t.\tA\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("fewer than 5 columns"));
        let c = Case::new("hg002-gvcf", "blank-fai");
        c.put("ref.fasta.fai", b"\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("fewer than 5 columns"));
        let c = Case::new("clashes", "newline-alt");
        c.put("raw.vcf.gz", b"chrA\t3\t.\tA\tC\nchrA\t3\t.\tAA\tA\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("VCF columns"));
    }

    #[test]
    fn approved_record_limit_and_final_lf_are_pinned() {
        let c = Case::new("clashes", "record-limit");
        c.put("raw.vcf.gz", &vec![b'#'; (16 << 20) + 1]);
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains("record exceeds 16777216 bytes")
        );
        let c = Case::new("hg002-gvcf", "final-lf");
        c.run().unwrap();
        let expected = fs::read(c.dir.join("out")).unwrap();
        let mut truth = c.text("truth.vcf.gz");
        assert_eq!(truth.pop(), Some(b'\n'));
        c.put("truth.vcf.gz", &truth);
        c.run().unwrap();
        let result = fs::read(c.dir.join("out")).unwrap();
        assert_eq!(result, expected);
        assert_eq!(result.last(), Some(&b'\n'));
    }

    #[test]
    fn spans_merge_and_answer_inside() {
        let m = merge(vec![(10, 12), (5, 6), (11, 15), (15, 16)]);
        assert_eq!(m, [(5, 6), (10, 16)]);
        assert!(
            inside(&m, 5) && !inside(&m, 6) && inside(&m, 15) && !inside(&m, 16) && !inside(&m, 4)
        );
    }

    const YTREE: &str = r#"{"id": "", "snps": "", "children": [
        {"id": "A-a1", "snps": "a1, a2/a2b", "children": [
            {"id": "A-a11", "snps": "a11, dup2"},
            {"id": "A-a21", "snps": "a21", "children": [{"id": "A-a2x", "snps": "a2x, dup2"}]}]},
        {"id": "B-b1", "snps": "b1", "children": [
            {"id": "B-b11", "snps": "b11"},
            {"id": "B-b21", "snps": "b21, dup"}]},
        {"id": "C-c1", "snps": "dup"}]}"#;

    struct YCase(PathBuf);
    impl YCase {
        fn new(name: &str, calls: &str) -> Self {
            let d = std::env::temp_dir().join(format!("og-ybench-{}-{name}", std::process::id()));
            let _ = fs::remove_dir_all(&d);
            fs::create_dir_all(&d).unwrap();
            fs::write(d.join("tree.json"), YTREE).unwrap();
            fs::write(d.join("calls.tsv"), calls).unwrap();
            YCase(d)
        }
        fn run(&self, min: &str) -> (u8, String, String) {
            let p = |n: &str| self.0.join(n).to_str().unwrap().to_owned();
            let args: Vec<String> = vec![
                "y-bench".into(),
                p("tree.json"),
                p("calls.tsv"),
                p("out.tsv"),
                min.into(),
            ];
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let code = cli(&args, &mut out, &mut err);
            (
                code,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        }
        fn out(&self) -> String {
            fs::read_to_string(self.0.join("out.tsv")).unwrap_or_default()
        }
    }
    impl Drop for YCase {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    const YHEAD: &str = "sample\tpublished\ttool\tcall\n";

    #[test]
    fn y_bench_classifies_every_result() {
        let calls = format!(
            "{YHEAD}m1\tA2-a21\tt\tA-a21\nm2\tA2-a21\tt\tA-a2x\nm3\tA2-a21\tt\tA-a1\nm4\tA2-a21\tt\tA-a11\n\
             m5\tA2-a21\tt\tB-b11\nm6\tA2-a21\tt\tNA\nm7\tA2-a21\tt\tZ-zz\nm8\tA2-a21\tt\tB-dup\n"
        );
        let c = YCase::new("classes", &calls);
        let (code, table, err) = c.run("0");
        assert_eq!(code, 0, "{err}");
        let got: Vec<String> = c
            .out()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                format!("{}:{}:{}:{}", f[0], f[5], f[6], f[7])
            })
            .collect();
        assert_eq!(
            got,
            [
                "m1:A-a21:exact:+0",
                "m2:A-a2x:below:+1",
                "m3:A-a1:ancestor:-1",
                "m4:A-a11:sibling:+0",
                "m5:B-b11:wrong:+0",
                "m6:.:no_call:.",
                "m7:.:unknown_name:.",
                "m8:.:unknown_name:.",
            ]
        );
        assert!(
            table.contains("| t | 8 | 1 | 1 | 1 | 1 | 1 | 1 | 2 | 2 of 8 (25.0%) |"),
            "{table}"
        );
    }

    #[test]
    fn y_bench_reads_names_as_the_tools_and_the_paper_write_them() {
        // Yleaf's marks, a published clade name that is not the tree's id
        // (found by its SNP), an alias after a slash, and a branch renamed
        // since the tool's tree (found by the SNP after the dash).
        let calls = format!(
            "{YHEAD}m1\tA1-a2b\tyleaf\tA-a1*(xA-a11)\nm2\tA2b-a21\tog\tA-a21\nm3\tB2-b21\tog\tOld-b21\n"
        );
        let c = YCase::new("names", &calls);
        let (code, table, err) = c.run("1");
        assert_eq!(code, 0, "{err}{table}");
        assert!(
            c.out()
                .contains("m1\tA1-a2b\tyleaf\tA-a1*(xA-a11)\tA-a1\tA-a1\texact\t+0\n")
        );
        assert!(
            c.out()
                .contains("m3\tB2-b21\tog\tOld-b21\tB-b21\tB-b21\texact\t+0\n")
        );
        // A SNP on two branches is settled by the clade letter alone.
        let c = YCase::new("letter", &format!("{YHEAD}m1\tC1-dup\tog\tC-c1\n"));
        assert_eq!(c.run("1").0, 0);
        assert!(c.out().contains("\tC-c1\tC-c1\texact\t"));
        // A published SNP on no branch, or on two the letter does not
        // settle, is refused: it is the truth.
        for bad in ["X-nope", "D-dup", "A2-dup2"] {
            let c = YCase::new("truth", &format!("{YHEAD}m1\t{bad}\tog\tA-a1\n"));
            let (code, _, err) = c.run("0");
            assert_eq!(code, 1);
            assert!(err.contains("published call"), "{err}");
            assert!(c.out().is_empty());
        }
    }

    #[test]
    fn y_bench_gate_and_its_red_control() {
        let men = [
            ("m1", "A2-a21"),
            ("m2", "A1-a11"),
            ("m3", "B1-b11"),
            ("m4", "B2-b21"),
        ];
        let calls = ["A-a21", "A-a11", "B-b11", "B-b21"];
        let table = |rotate: usize| {
            let mut t = YHEAD.to_owned();
            for (i, (m, p)) in men.iter().enumerate() {
                t += &format!("{m}\t{p}\tog\t{}\n", calls[(i + rotate) % calls.len()]);
            }
            t
        };
        let c = YCase::new("gate", &table(0));
        let (code, out, err) = c.run("1");
        assert_eq!(code, 0, "{err}{out}");
        assert!(out.contains("4 of 4 (100.0%)"), "{out}");
        // Red control: the same calls given to the wrong men.
        let c = YCase::new("rotated", &table(2));
        let (code, out, err) = c.run("0.5");
        assert_eq!(code, 1, "{out}");
        assert!(
            err.contains("y-bench gate: under 0.5") && err.contains("og 0.000"),
            "{err}"
        );
        assert_eq!(
            c.out().matches("\twrong\t").count(),
            4,
            "the rows are written before the gate fails"
        );
    }

    #[test]
    fn y_bench_refuses_bad_input() {
        for (name, calls, min, want) in [
            ("header", "sample\tpublished\ttool\n", "0", "the header"),
            (
                "columns",
                &*format!("{YHEAD}m1\tA-a1\tog\n"),
                "0",
                "columns, not 4",
            ),
            (
                "twice",
                &*format!("{YHEAD}m1\tA-a1\tog\tA-a1\nm1\tA-a1\tog\tA-a1\n"),
                "0",
                "two calls",
            ),
            ("empty", YHEAD, "0", "no calls"),
            (
                "min",
                &*format!("{YHEAD}m1\tA-a1\tog\tA-a1\n"),
                "1.5",
                "not a share",
            ),
        ] {
            let c = YCase::new(name, calls);
            let (code, _, err) = c.run(min);
            assert_eq!(code, 1, "{name}");
            assert!(err.contains(want), "{name}: {err}");
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&["y-bench".into(), "x".into()], &mut out, &mut err), 2);
    }

    /// A scratch folder with CALLS for `lpa-bench`.
    struct LpaCase(PathBuf);
    impl LpaCase {
        fn new(name: &str, calls: &str) -> Self {
            let d = std::env::temp_dir().join(format!("og-lpabench-{}-{name}", std::process::id()));
            let _ = fs::remove_dir_all(&d);
            fs::create_dir_all(&d).unwrap();
            fs::write(d.join("calls.tsv"), calls).unwrap();
            LpaCase(d)
        }
        fn run(&self, min: &str) -> (u8, String, String) {
            let p = |n: &str| self.0.join(n).to_str().unwrap().to_owned();
            let args: Vec<String> =
                vec!["lpa-bench".into(), p("calls.tsv"), p("out.tsv"), min.into()];
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let code = cli(&args, &mut out, &mut err);
            (
                code,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        }
        fn out(&self) -> String {
            fs::read_to_string(self.0.join("out.tsv")).unwrap_or_default()
        }
    }
    impl Drop for LpaCase {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    const LHEAD: &str = "sample\tkiv2_copies\tci95_low\tci95_high\n";

    #[test]
    fn lpa_truth_lists_each_genome_once_with_hg002_from_its_q100_assembly() {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&["lpa-truth".into()], &mut out, &mut err), 0);
        let out = String::from_utf8(out).unwrap();
        let mut rows = out.lines();
        assert_eq!(rows.next(), Some("sample\thap1\thap2\ttotal"));
        assert_eq!(rows.count(), LPA_TRUTH.len());
        assert!(
            LPA_TRUTH.len() >= 20,
            "the benchmark needs 20 genomes or more"
        );
        assert!(out.contains("\nHG002\t24\t14\t38\n"), "{out}");
        let names: BTreeSet<&str> = LPA_TRUTH.iter().map(|t| t.0).collect();
        assert_eq!(names.len(), LPA_TRUTH.len(), "a genome is listed twice");
        assert!(
            LPA_TRUTH
                .iter()
                .all(|t| t.1 >= 1 && t.2 >= 1 && t.1 <= 60 && t.2 <= 60)
        );
        assert_eq!(
            cli(
                &["lpa-truth".into(), "x".into()],
                &mut Vec::new(),
                &mut Vec::new()
            ),
            2
        );
    }

    #[test]
    fn lpa_bench_gate_and_its_red_control() {
        // HG002 38, HG00097 28 (10 + 18), HG00099 20 (10 + 10).
        let calls = [("HG002", 40.1), ("HG00097", 30.4), ("HG00099", 21.9)];
        let table = |rotate: usize| {
            let mut t = LHEAD.to_owned();
            for (i, (s, _)) in calls.iter().enumerate() {
                let e = calls[(i + rotate) % calls.len()].1;
                t += &format!("{s}\t{e:.1}\t{:.1}\t{:.1}\n", e * 0.9, e * 1.1);
            }
            t
        };
        let c = LpaCase::new("gate", &table(0));
        let (code, out, err) = c.run("1");
        assert_eq!(code, 0, "{err}{out}");
        assert!(
            out.contains("| HG002 | 38 (24 + 14) | 40.1 | 36.1 to 44.1 | yes |"),
            "{out}"
        );
        assert!(
            out.contains("holds the assembled count in 3 of 3 genomes (100.0%)"),
            "{out}"
        );
        assert!(out.contains("over 3 genomes with a count"), "{out}");
        assert!(c.out().starts_with(
            "sample\thap1\thap2\tassembled\tkiv2_copies\tci95_low\tci95_high\tholds\tlog_ratio\nHG002\t24\t14\t38\t40.1\t36.1\t44.1\tyes\t0.0512\n"
        ), "{}", c.out());
        // Red control: each genome gets another genome's estimate.
        let c = LpaCase::new("rotated", &table(1));
        let (code, _, err) = c.run("0.5");
        assert_eq!(code, 1);
        assert!(
            err.contains("lpa-bench gate: the interval holds the assembled count in 0 of 3 genomes (0.000), under 0.5"),
            "{err}"
        );
        assert_eq!(
            c.out().matches("\tno\t").count(),
            3,
            "the rows are written before the gate fails"
        );
        // A genome with no count is not held.
        let c = LpaCase::new(
            "nocount",
            &format!("{LHEAD}HG002\t.\t.\t.\nHG00097\t30.4\t27.4\t33.4\n"),
        );
        let (code, out, err) = c.run("0.6");
        assert_eq!(code, 1, "{out}");
        assert!(err.contains("in 1 of 2 genomes"), "{err}");
        assert!(
            c.out()
                .contains("HG002\t24\t14\t38\t.\t.\t.\tno_count\t.\n"),
            "{}",
            c.out()
        );
    }

    #[test]
    fn lpa_bench_refuses_bad_input() {
        for (name, calls, min, want) in [
            ("header", "sample\tkiv2_copies\n", "0", "the header"),
            (
                "columns",
                &*format!("{LHEAD}HG002\t40\t36\n"),
                "0",
                "columns, not 4",
            ),
            (
                "twice",
                &*format!("{LHEAD}HG002\t40\t36\t44\nHG002\t40\t36\t44\n"),
                "0",
                "HG002 is there twice",
            ),
            (
                "unknown",
                &*format!("{LHEAD}NA00000\t40\t36\t44\n"),
                "0",
                "no assembled count",
            ),
            (
                "number",
                &*format!("{LHEAD}HG002\tforty\t36\t44\n"),
                "0",
                "kiv2_copies 'forty'",
            ),
            ("empty", LHEAD, "0", "no calls"),
            (
                "min",
                &*format!("{LHEAD}HG002\t40\t36\t44\n"),
                "1.5",
                "not a share",
            ),
        ] {
            let c = LpaCase::new(name, calls);
            let (code, _, err) = c.run(min);
            assert_eq!(code, 1, "{name}");
            assert!(err.contains(want), "{name}: {err}");
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(
            cli(&["lpa-bench".into(), "x".into()], &mut out, &mut err),
            2
        );
    }
}
