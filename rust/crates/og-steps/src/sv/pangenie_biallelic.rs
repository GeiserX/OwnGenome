//! `og sv pangenie-biallelic`: PanGenie's genotypes of the pangenome's
//! bubbles as one record per variant.
//!
//! PanGenie genotypes a multi-allelic record per bubble of the graph, where
//! one ALT can hold several variants. Its panel names them: INFO `ID` has one
//! entry per ALT, the variant IDs inside an entry joined by `:`. The panel's
//! biallelic VCF holds POS, REF and ALT of every ID. This writes one record
//! per ID, with the allele 1 where the sample's allele holds that ID.
//!
//! Ported from `pipelines/run-from-callset/scripts/convert-to-biallelic.py` in
//! PanGenie (`https://github.com/eblerjana/pangenie`, Copyright (c) 2020 Jana
//! Ebler, MIT licence; `assets/licences/PanGenie-LICENSE.txt`). Where the
//! upstream script's order of two variants at one position changes from run to
//! run, this one sorts them by ID.

use std::collections::{BTreeSet, HashMap};
use std::fmt;
use std::io::{self, BufRead, BufWriter, Write};

use og_filters::args::{self, ArgError, Spec};

const USAGE: &str =
    "usage: og sv pangenie-biallelic --panel BIALLELIC.vcf[.gz] IN.vcf[.gz]|- OUT.vcf|-
";
const SPEC: Spec = Spec {
    prog: "og sv pangenie-biallelic",
    usage: USAGE,
    options: &["--panel"],
    positionals: &["IN", "OUT"],
    required: &["--panel"],
};

#[derive(Debug)]
pub enum Error {
    Read(String, io::Error),
    Write(String, io::Error),
    /// File, line number and what is wrong with the record.
    Record(String, usize, String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Read(p, e) => write!(f, "cannot read {p}: {e}"),
            Error::Write(p, e) => write!(f, "cannot write {p}: {e}"),
            Error::Record(p, n, why) => write!(f, "{p} line {n}: {why}"),
        }
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// Records of the input.
    pub bubbles: u64,
    /// Records written.
    pub written: u64,
    /// Input records written as they were: one ALT whose ID the panel
    /// does not list.
    pub unchanged: u64,
}

impl fmt::Display for Counts {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} records, {} written; {} kept unchanged (ID not in the panel)",
            self.bubbles, self.written, self.unchanged
        )
    }
}

/// POS, REF and ALT of one variant ID.
#[derive(Debug)]
struct Variant {
    pos: u64,
    reference: Box<str>,
    alt: Box<str>,
}

/// contig -> variant ID -> variant.
#[derive(Debug, Default)]
pub struct Panel(HashMap<String, HashMap<String, Variant>>);

fn info_get<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';')
        .filter_map(|kv| kv.split_once('='))
        .find_map(|(k, v)| (k == key).then_some(v))
}

impl Panel {
    /// The panel's biallelic VCF: each record has one ALT and one INFO `ID`.
    pub fn read(input: impl BufRead, name: &str) -> Result<Panel, Error> {
        let mut panel = Panel::default();
        for (i, line) in input.lines().enumerate() {
            let line = line.map_err(|e| Error::Read(name.to_owned(), e))?;
            if line.starts_with('#') {
                continue;
            }
            let bad = |why: &str| Error::Record(name.to_owned(), i + 1, why.to_owned());
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 8 {
                return Err(bad("fewer than 8 columns"));
            }
            if f[4].is_empty() || f[4] == "." {
                return Err(bad("missing ALT"));
            }
            if f[4].contains(',') {
                return Err(bad("more than one ALT: not the biallelic panel VCF"));
            }
            let id = info_get(f[7], "ID").ok_or_else(|| bad("no INFO/ID"))?;
            if id.contains(',') {
                return Err(bad("more than one ID: not the biallelic panel VCF"));
            }
            let pos = f[1].parse().map_err(|_| bad("POS is not a number"))?;
            let contig = panel.0.entry(f[0].to_owned()).or_default();
            if let Some(prev) = contig.get(id) {
                if prev.pos != pos || prev.reference.as_ref() != f[3] || prev.alt.as_ref() != f[4] {
                    return Err(Error::Record(
                        name.to_owned(),
                        i + 1,
                        format!("conflicting duplicate ID {id}"),
                    ));
                }
                continue;
            }
            contig.insert(
                id.to_owned(),
                Variant {
                    pos,
                    reference: f[3].into(),
                    alt: f[4].into(),
                },
            );
        }
        Ok(panel)
    }
}

/// Writes the biallelic form of `input`, PanGenie's genotypes.
///
/// Original VCF header declarations are preserved so records written unchanged
/// (single ALT with an ID absent from the panel) never reference undeclared
/// INFO or FORMAT tags when piped to `bcftools`.
pub fn convert(
    input: impl BufRead,
    name: &str,
    panel: &Panel,
    out: &mut dyn Write,
) -> Result<Counts, Error> {
    let w = |e| Error::Write("the output".to_owned(), e);
    let mut counts = Counts::default();
    let mut expected_cols: Option<usize> = None;
    let mut line_count = 0usize;
    for (i, line) in input.lines().enumerate() {
        line_count = i + 1;
        let line = line.map_err(|e| Error::Read(name.to_owned(), e))?;
        let bad = |why: String| Error::Record(name.to_owned(), i + 1, why);
        if line.starts_with("##") {
            writeln!(out, "{line}").map_err(w)?;
            continue;
        }
        if line.starts_with("#CHROM\t") || line == "#CHROM" {
            let cols = line.split('\t').count();
            if cols < 10 {
                return Err(bad(
                    "#CHROM header has fewer than 10 columns (no sample column)".to_owned(),
                ));
            }
            expected_cols = Some(cols);
            writeln!(out, "{line}").map_err(w)?;
            continue;
        }
        if line.starts_with('#') {
            writeln!(out, "{line}").map_err(w)?;
            continue;
        }
        let header_cols =
            expected_cols.ok_or_else(|| bad("record before #CHROM header".to_owned()))?;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 10 {
            return Err(bad("fewer than 10 columns".to_owned()));
        }
        if fields.len() != header_cols {
            return Err(bad(format!(
                "expected {header_cols} columns to match #CHROM, found {}",
                fields.len()
            )));
        }
        if fields[4].is_empty() || fields[4] == "." {
            return Err(bad("missing ALT".to_owned()));
        }
        let alt_count = fields[4].split(',').count();
        counts.bubbles += 1;
        let ids = info_get(fields[7], "ID").ok_or_else(|| bad("no INFO/ID".to_owned()))?;
        // Allele 0 is the reference and holds no variant.
        let alleles: Vec<Vec<&str>> = std::iter::once(Vec::new())
            .chain(ids.split(',').map(|a| a.split(':').collect()))
            .collect();
        if alleles.len() - 1 != alt_count {
            return Err(bad(format!(
                "INFO/ID lists {} alleles, but ALT has {alt_count}",
                alleles.len() - 1
            )));
        }

        let keys: Vec<&str> = fields[8].split(':').collect();
        let gt_at = keys
            .iter()
            .position(|&k| k == "GT")
            .ok_or_else(|| bad("FORMAT has no GT".to_owned()))?;
        let gq_at = keys.iter().position(|&k| k == "GQ");
        // Each sample: its alleles' numbers (None is `.`) and its GQ.
        // Phase separators (`|`) and VCF 4.4 leading phase marks (`|`, `/`) are
        // accepted on input and normalized to unphased genotypes on output
        // because PS is dropped when splitting bubbles.
        let mut samples = Vec::with_capacity(fields.len() - 9);
        for sample in &fields[9..] {
            let values: Vec<&str> = sample.split(':').collect();
            let gt = values
                .get(gt_at)
                .filter(|g| !g.is_empty())
                .ok_or_else(|| bad("a sample has no GT".to_owned()))?;
            let rest = match gt.as_bytes().first() {
                Some(&b'|' | &b'/') => &gt[1..],
                _ => *gt,
            };
            if rest.is_empty() {
                return Err(bad(format!("GT {gt} names no allele of this record")));
            }
            let mut called = Vec::with_capacity(2);
            for a in rest.split(['/', '|']) {
                if a == "." {
                    called.push(None);
                    continue;
                }
                let n: usize = a
                    .parse()
                    .ok()
                    .filter(|&n| n < alleles.len())
                    .ok_or_else(|| bad(format!("GT {gt} names no allele of this record")))?;
                called.push(Some(n));
            }
            // VCF 4.2 allows omitting trailing missing FORMAT subfields.
            let gq = gq_at.map(|at| values.get(at).copied().unwrap_or("."));
            samples.push((called, gq));
        }

        let known = panel.0.get(fields[0]);
        let lookup = |id: &str| known.and_then(|m| m.get(id));
        if alleles.len() == 2 && alleles[1].iter().any(|id| lookup(id).is_none()) {
            writeln!(out, "{line}").map_err(w)?;
            counts.written += 1;
            counts.unchanged += 1;
            continue;
        }
        let mut variants = BTreeSet::new();
        for id in alleles.iter().flatten() {
            let v = lookup(id).ok_or_else(|| bad(format!("ID {id} is not in the panel")))?;
            variants.insert((v.pos, *id));
        }

        // INFO items carried to every record of the bubble.
        let carried: String = fields[7]
            .split(';')
            .filter(|kv| matches!(kv.split_once('='), Some(("MA" | "UK", _))))
            .flat_map(|kv| [";", kv])
            .collect();
        let format = if gq_at.is_some() { "GT:GQ" } else { "GT" };

        for (pos, id) in variants {
            let v = lookup(id).ok_or_else(|| bad(format!("ID {id} is not in the panel")))?;
            write!(
                out,
                "{}\t{pos}\t{id}\t{}\t{}\t{}\t{}\tID={id}{carried}\t{format}",
                fields[0], v.reference, v.alt, fields[5], fields[6]
            )
            .map_err(w)?;
            for (called, gq) in &samples {
                out.write_all(b"\t").map_err(w)?;
                for (k, allele) in called.iter().enumerate() {
                    let text = match allele {
                        None => ".",
                        Some(n) if alleles[*n].contains(&id) => "1",
                        Some(_) => "0",
                    };
                    if k > 0 {
                        out.write_all(b"/").map_err(w)?;
                    }
                    out.write_all(text.as_bytes()).map_err(w)?;
                }
                if let Some(gq) = gq {
                    write!(out, ":{gq}").map_err(w)?;
                }
            }
            out.write_all(b"\n").map_err(w)?;
            counts.written += 1;
        }
    }
    if expected_cols.is_none() {
        return Err(Error::Record(
            name.to_owned(),
            line_count.max(1),
            "VCF has no #CHROM header".to_owned(),
        ));
    }
    out.flush().map_err(w)?;
    Ok(counts)
}

fn run(
    panel_path: &str,
    input: &str,
    out_path: &str,
    stdout: &mut dyn Write,
) -> Result<Counts, Error> {
    let read = |p: &str| og_io::open(p).map_err(|e| Error::Read(p.to_owned(), e));
    let panel = Panel::read(read(panel_path)?, panel_path)?;
    let reader = read(input)?;
    if out_path == "-" {
        let mut w = BufWriter::new(stdout);
        return convert(reader, input, &panel, &mut w);
    }
    // Written beside the target and renamed: a failed run leaves no half file.
    let mut file =
        og_io::AtomicFile::create(out_path).map_err(|e| Error::Write(out_path.to_owned(), e))?;
    let counts = convert(reader, input, &panel, &mut file)?;
    file.commit()
        .map_err(|e| Error::Write(out_path.to_owned(), e))?;
    Ok(counts)
}

/// Exit 0 on success, 1 on an input or output problem, 2 on incorrect usage.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let p = match args::parse(&SPEC, argv) {
        Ok(p) => p,
        Err(ArgError::Help) => {
            let _ = write!(out, "{USAGE}");
            return 0;
        }
        Err(ArgError::Usage(m)) => {
            let _ = writeln!(err, "{USAGE}og sv pangenie-biallelic: error: {m}");
            return 2;
        }
    };
    match run(p.get("--panel").unwrap(), &p.pos[0], &p.pos[1], out) {
        Ok(c) => {
            let _ = writeln!(err, "og sv pangenie-biallelic: {c}");
            0
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PANEL: &str = "##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tAT\t.\t.\tID=ins1
chr1\t105\t.\tGC\tG\t.\t.\tID=del1
chr1\t105\t.\tG\tT\t.\t.\tID=abc
chr1\t200\t.\tC\tG\t.\t.\tID=snv1
";

    const HEADER_1: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    const HEADER_2: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

    fn run_raw(vcf: &str) -> Result<(String, Counts), Error> {
        let panel = Panel::read(PANEL.as_bytes(), "panel")?;
        let mut out = Vec::new();
        let counts = convert(vcf.as_bytes(), "in", &panel, &mut out)?;
        Ok((String::from_utf8(out).unwrap(), counts))
    }

    fn run_on(header: &str, records: &str) -> Result<(String, Counts), Error> {
        let (out, counts) = run_raw(&format!("{header}{records}"))?;
        let body = out.strip_prefix(header).unwrap_or(&out).to_owned();
        Ok((body, counts))
    }

    #[test]
    fn each_variant_of_a_bubble_gets_its_own_genotype() {
        // ALT 1 holds ins1 and del1, ALT 2 holds del1 only.
        let (out, counts) = run_on(
            HEADER_2,
            "chr1\t100\t.\tAAAAAGC\tATAAAAG,AAAAAG\t.\tPASS\tAF=0.5,0.1;ID=ins1:del1,del1;AK=3;UK=7;MA=1\tGT:GQ:KC\t1/2:33:4\t0/1:9:5\n",
        )
        .unwrap();
        assert_eq!(
            out,
            "chr1\t100\tins1\tA\tAT\t.\tPASS\tID=ins1;UK=7;MA=1\tGT:GQ\t1/0:33\t0/1:9\n\
             chr1\t105\tdel1\tGC\tG\t.\tPASS\tID=del1;UK=7;MA=1\tGT:GQ\t1/1:33\t0/1:9\n"
        );
        assert_eq!(
            counts,
            Counts {
                bubbles: 1,
                written: 2,
                unchanged: 0
            }
        );
    }

    #[test]
    fn missing_alleles_stay_missing_and_phase_bars_become_slashes() {
        let (out, _) = run_on(
            HEADER_2,
            "chr1\t200\t.\tC\tG\t.\t.\tID=snv1\tGT\t.|1\t./.\n",
        )
        .unwrap();
        assert_eq!(out, "chr1\t200\tsnv1\tC\tG\t.\t.\tID=snv1\tGT\t./1\t./.\n");
    }

    #[test]
    fn omitted_trailing_gq_becomes_missing_dot() {
        let (out, _) = run_on(
            HEADER_2,
            "chr1\t200\t.\tC\tG\t.\t.\tID=snv1\tGT:GQ:GL:KC\t./.\t0/1:25\n",
        )
        .unwrap();
        assert_eq!(
            out,
            "chr1\t200\tsnv1\tC\tG\t.\t.\tID=snv1\tGT:GQ\t./.:.\t0/1:25\n"
        );
    }

    #[test]
    fn records_come_out_by_position_then_id() {
        let (out, _) = run_on(
            HEADER_1,
            "chr1\t100\t.\tA\tB,C,D\t.\t.\tID=snv1,del1,abc\tGT\t1/2\n",
        )
        .unwrap();
        let ids: Vec<&str> = out.lines().map(|l| l.split('\t').nth(2).unwrap()).collect();
        assert_eq!(ids, ["abc", "del1", "snv1"]);
    }

    #[test]
    fn one_alt_with_an_id_the_panel_lacks_keeps_header_tags_and_record() {
        let vcf = format!(
            "##fileformat=VCFv4.2\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             ##INFO=<ID=ID,Number=A,Type=String,Description=\"ID\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=KC,Number=1,Type=Float,Description=\"KC\">\n\
             {HEADER_1}\
             chr1\t300\t.\tA\tG\t.\tPASS\tID=other;AF=1\tGT:KC\t1/1:2\n"
        );
        let (out, counts) = run_raw(&vcf).unwrap();
        assert_eq!(out, vcf);
        assert_eq!(counts.unchanged, 1);
        // The same ID on another contig is not the panel's.
        let line = "chr2\t200\t.\tC\tG\t.\t.\tID=snv1\tGT\t0/1\n";
        assert_eq!(run_on(HEADER_1, line).unwrap().0, line);
    }

    #[test]
    fn valid_header_only_vcf_succeeds_with_zero_records() {
        let vcf = format!("##fileformat=VCFv4.2\n{HEADER_1}");
        let (out, counts) = run_raw(&vcf).unwrap();
        assert_eq!(out, vcf);
        assert_eq!(counts, Counts::default());
    }

    #[test]
    fn broken_input_is_an_error_with_its_line() {
        for (record, why) in [
            ("chr1\t1\t.\tA\tG\t.\t.\tAF=1\tGT\t0/1", "no INFO/ID"),
            ("chr1\t1\t.\tA\tG\t.\t.\tID=snv1\tGQ\t4", "FORMAT has no GT"),
            (
                "chr1\t1\t.\tA\tG\t.\t.\tID=snv1\tGT\t0/2",
                "names no allele",
            ),
            (
                "chr1\t1\t.\tA\tG\t.\t.\tID=unknown\tGT\t0/2",
                "names no allele",
            ),
            (
                "chr1\t1\t.\tA\tG,T\t.\t.\tID=snv1,zz\tGT\t0/1",
                "ID zz is not in the panel",
            ),
            (
                "chr1\t1\t.\tA\tG,T\t.\t.\tID=snv1\tGT\t0/1",
                "INFO/ID lists 1 alleles, but ALT has 2",
            ),
            (
                "chr1\t1\t.\tA\tG\t.\t.\tID=snv1\tGT\t0/1\t0/0",
                "expected 10 columns to match #CHROM",
            ),
            ("chr1\t1\t.\tA\tG", "fewer than 10 columns"),
        ] {
            let e = run_raw(&format!("{HEADER_1}{record}\n"))
                .unwrap_err()
                .to_string();
            assert!(e.starts_with("in line 2: ") && e.contains(why), "{e}");
        }
        let no_sample = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n";
        let e = run_raw(no_sample).unwrap_err().to_string();
        assert!(
            e.starts_with("in line 1: ") && e.contains("fewer than 10 columns"),
            "{e}"
        );
    }

    #[test]
    fn empty_or_headerless_input_fails_and_leaves_existing_output_untouched() {
        let dir =
            std::env::temp_dir().join(format!("og-pangenie-biallelic-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let panel = dir.join("panel.vcf");
        let existing = dir.join("out.vcf");
        std::fs::write(&panel, PANEL).unwrap();
        std::fs::write(&existing, "KEEP_ME\n").unwrap();

        for (label, content, why) in [
            ("empty", "", "no #CHROM header"),
            (
                "headerless",
                "chr1\t200\t.\tC\tG\t.\t.\tID=snv1\tGT\t0/1\n",
                "record before #CHROM header",
            ),
        ] {
            let input = dir.join(format!("{label}.vcf"));
            std::fs::write(&input, content).unwrap();
            let mut stdout = Vec::new();
            let err = run(
                panel.to_str().unwrap(),
                input.to_str().unwrap(),
                existing.to_str().unwrap(),
                &mut stdout,
            )
            .unwrap_err()
            .to_string();
            assert!(err.contains(why), "{label}: {err}");
            assert_eq!(std::fs::read_to_string(&existing).unwrap(), "KEEP_ME\n");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn multiallelic_or_conflicting_duplicate_panel_is_refused() {
        for (panel, why) in [
            ("chr1\t1\t.\tA\tG,T\t.\t.\tID=a,b\n", "more than one ALT"),
            ("chr1\t1\t.\tA\tG,T\t.\t.\tID=a\n", "more than one ALT"),
            (
                "chr1\t100\t.\tA\tAT\t.\t.\tID=ins1\nchr1\t105\t.\tA\tAT\t.\t.\tID=ins1\n",
                "conflicting duplicate ID ins1",
            ),
        ] {
            let err = Panel::read(panel.as_bytes(), "p").unwrap_err().to_string();
            assert!(err.contains(why), "{err}");
        }
    }

    #[test]
    fn vcf44_leading_phase_mark_is_normalized_unphased_consistent_with_dropped_ps() {
        let panel = Panel::read(PANEL.as_bytes(), "panel").unwrap();
        let input = concat!(
            "##fileformat=VCFv4.4\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
            "chr1\t100\t.\tA\tAT,ATT\t.\tPASS\tID=ins1,ins1:snv1\tGT:PS:GQ\t|1:100:30\t|1|2:100:40\t/0/2:.:25\t|.:100:.\n",
        );
        let mut out = Vec::new();
        convert(input.as_bytes(), "in", &panel, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(rows.len(), 2, "{text}");
        // PS is dropped and genotypes are unphased consistently (no leading `|` on `/` genotypes).
        assert!(
            rows[0].ends_with("\tGT:GQ\t1:30\t1/1:40\t0/1:25\t.:."),
            "{}",
            rows[0]
        );
        assert!(
            rows[1].ends_with("\tGT:GQ\t0:30\t0/1:40\t0/1:25\t.:."),
            "{}",
            rows[1]
        );
        assert!(!rows[0].contains('|') && !rows[1].contains('|'), "{text}");

        for bad_gt in ["|", "/"] {
            let bad = format!(
                "##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t100\t.\tA\tAT\t.\tPASS\tID=ins1\tGT\t{bad_gt}\n"
            );
            let err = convert(bad.as_bytes(), "in", &panel, &mut Vec::new())
                .unwrap_err()
                .to_string();
            assert!(err.contains("names no allele"), "{bad_gt}: {err}");
        }
    }
}
