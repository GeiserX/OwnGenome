//! The genotype lookup: "what is my genotype at rs4988235, at
//! chr2:135851076, or in CFTR?", answered from the files the pipeline
//! already wrote (`docs/lookup.md`).
//!
//! - `og lookup query --gvcf G [--annotated A] [--summary S] [--sites T]
//!   [--table T]... [--genes GTF] Q...` answers every query of the command
//!   line in one process. `scripts/owngenome-lookup.sh` runs it.
//! - `og lookup why`, with the same options, answers for each query why the
//!   reports have no finding for it ([`why`]).
//! - `og lookup resolve` and `og lookup report` are its two halves, with
//!   the command lines `bin/genome_lookup.py` had.
//!
//! A gVCF or annotated VCF is read region by region through an index only
//! when og built that index for it ([`og_io::owned_index`]: the wrapper
//! builds one for its private copy); any other is streamed whole, keeping
//! only the region's records. An rsID the tables do not
//! place is looked for in the annotated VCF in one pass for every such
//! rsID of the command line.
//!
//! Parity tests in `tests/parity` compare the output with the former Python
//! lookup. The Rust lookup counts each base in a gene span once, even when
//! called records overlap. It also reads negative genotype indexes as missing
//! alleles. A record counts toward gene coverage only when at least one index
//! names an allele.

mod query;
mod report;
mod resolve;
mod summary;
mod vcf;
pub mod why;

/// The summary names rule the search index shares (`og report index`).
pub mod names {
    pub use crate::summary::{
        APOE_WARNING, ODDS_RATIO_LIMIT, flat, is_rsid, lines as summary_lines, names_of,
        shown_note, text_field, with_shown_note,
    };
}
pub use query::{Query, parse as parse_query};

use pycompat::text;
use std::io::{self, Write};
use std::path::Path;
use vcf::{Region, Span};

/// Why a query or a command stopped: the message after `ERROR: ` and the
/// exit code (1 an unreadable file, 2 a bad query or value, 3 not found).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Error {
    pub msg: String,
    pub code: u8,
}

impl Error {
    fn value(msg: impl Into<String>) -> Error {
        Error {
            msg: msg.into(),
            code: 2,
        }
    }
    fn not_found(msg: impl Into<String>) -> Error {
        Error {
            msg: msg.into(),
            code: 3,
        }
    }
    fn other(msg: impl Into<String>) -> Error {
        Error {
            msg: msg.into(),
            code: 1,
        }
    }
    fn io(e: &io::Error, path: &str) -> Error {
        Error::other(format!("{path}: {e}"))
    }
}

/// Python's `repr()` of a string.
fn repr(s: &str) -> String {
    pycompat::value::py_repr(&pycompat::json::Value::Str(s.to_owned())).unwrap_or_default()
}

/// The files a lookup reads.
#[derive(Debug, Default)]
pub struct Inputs {
    pub gvcf: Option<String>,
    /// How messages name the gVCF: the user's file when `gvcf` is a
    /// private copy of it (`--gvcf-name`).
    pub gvcf_name: Option<String>,
    pub annotated: Option<String>,
    /// How messages name the annotated VCF: `-` when `annotated` is a
    /// private copy of stdin.
    pub annotated_name: Option<String>,
    /// The callset the annotated VCF is older than, when the launcher found
    /// it so: its genotypes may come from an earlier callset.
    pub annotated_older_than: Option<String>,
    pub summary: Option<String>,
    pub sites: Option<String>,
    pub tables: Vec<String>,
    pub genes: Option<String>,
    /// The names the genotype file's one sample may carry: the sample asked
    /// about (`--sample`) and its other ids, such as a provider's
    /// (`--sample-alias`). Empty, any one sample is read.
    pub samples: Vec<String>,
    /// The coding exons a gene's answer measures (assets/callability_exons.tsv).
    pub exons: Option<String>,
}

const USAGE: &str = "usage: og lookup query --gvcf GVCF [--gvcf-name NAME] [--annotated VCF] [--annotated-older-than CALLSET] [--summary JSON] [--sites TSV] [--table TSV]... [--genes GTF] [--exons TSV] [--sample NAME] [--sample-alias ID]... [--] QUERY...
       og lookup why --gvcf GVCF [the options of query] [--] QUERY...
       og lookup resolve --query Q [--sites TSV] [--table TSV]... [--genes GTF] [--annotated VCF]
       og lookup report --query Q --kind site|gene --chrom C --start N --end N [--ref BASE] [--source TEXT] --gvcf GVCF [--annotated VCF] [--annotated-older-than CALLSET] [--summary JSON] [--exons TSV] [--sample NAME] [--sample-alias ID]...
";

/// A command line read as `--name VALUE` / `--name=VALUE` options (the
/// repeatable ones gathered) and positionals.
struct Args {
    opts: Vec<(String, String)>,
    pos: Vec<String>,
}

impl Args {
    fn parse(args: &[String], known: &[&str], positionals: bool) -> Result<Args, String> {
        let mut a = Args {
            opts: Vec::new(),
            pos: Vec::new(),
        };
        let mut it = args.iter();
        while let Some(x) = it.next() {
            if x == "--" && positionals {
                a.pos.extend(it.by_ref().cloned());
                break;
            }
            if x.starts_with("--") {
                let (name, val) = match x.split_once('=') {
                    Some((n, v)) => (n.to_owned(), Some(v.to_owned())),
                    None => (x.clone(), None),
                };
                if !known.contains(&name.as_str()) {
                    return Err(format!("unrecognized arguments: {x}"));
                }
                let val = match val {
                    Some(v) => v,
                    None => it
                        .next()
                        .cloned()
                        .ok_or_else(|| format!("argument {name}: expected one argument"))?,
                };
                a.opts.push((name, val));
            } else if positionals {
                a.pos.push(x.clone());
            } else {
                return Err(format!("unrecognized arguments: {x}"));
            }
        }
        Ok(a)
    }

    /// The last value of `name`.
    fn get(&self, name: &str) -> Option<&str> {
        self.opts
            .iter()
            .rev()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v.as_str())
    }

    /// The last value of `name`, `None` when absent or empty.
    fn path(&self, name: &str) -> Option<String> {
        self.get(name).filter(|v| !v.is_empty()).map(str::to_owned)
    }

    fn all(&self, name: &str) -> Vec<String> {
        self.opts
            .iter()
            .filter(|(n, _)| n == name)
            .map(|(_, v)| v.clone())
            .collect()
    }

    fn required(&self, names: &[&str]) -> Result<(), String> {
        let missing: Vec<&str> = names
            .iter()
            .copied()
            .filter(|n| self.get(n).is_none())
            .collect();
        if missing.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "the following arguments are required: {}",
                missing.join(", ")
            ))
        }
    }

    fn inputs(&self) -> Inputs {
        Inputs {
            gvcf: self.path("--gvcf"),
            gvcf_name: self.path("--gvcf-name"),
            annotated: self.path("--annotated"),
            annotated_name: None,
            annotated_older_than: self.path("--annotated-older-than"),
            summary: self.path("--summary"),
            sites: self.path("--sites"),
            tables: self.all("--table"),
            genes: self.path("--genes"),
            samples: self
                .all("--sample")
                .into_iter()
                .chain(self.all("--sample-alias"))
                .filter(|s| !s.is_empty())
                .collect(),
            exons: self.path("--exons"),
        }
    }
}

/// `og lookup VERB ARGS`: the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let usage = |err: &mut dyn Write, msg: &str| {
        err_line(err, &format!("{USAGE}og lookup: error: {msg}"));
        2
    };
    let (verb, rest) = match args.split_first() {
        Some((v, r)) => (v.as_str(), r),
        None => return usage(err, "the following arguments are required: verb"),
    };
    if rest.iter().any(|a| a == "-h" || a == "--help") || verb == "-h" || verb == "--help" {
        let _ = out.write_all(USAGE.as_bytes());
        return 0;
    }
    let parsed = match verb {
        "query" | "why" => Args::parse(
            rest,
            &[
                "--gvcf",
                "--gvcf-name",
                "--annotated",
                "--annotated-older-than",
                "--summary",
                "--sites",
                "--table",
                "--genes",
                "--sample",
                "--sample-alias",
                "--exons",
            ],
            true,
        )
        .and_then(|a| {
            a.required(&["--gvcf"])?;
            if a.pos.is_empty() {
                return Err("the following arguments are required: QUERY".into());
            }
            Ok(a)
        }),
        "resolve" => Args::parse(
            rest,
            &["--query", "--sites", "--table", "--genes", "--annotated"],
            false,
        )
        .and_then(|a| a.required(&["--query"]).map(|()| a)),
        "report" => Args::parse(
            rest,
            &[
                "--query",
                "--kind",
                "--chrom",
                "--start",
                "--end",
                "--ref",
                "--source",
                "--gvcf",
                "--annotated",
                "--annotated-older-than",
                "--summary",
                "--sample",
                "--sample-alias",
                "--exons",
            ],
            false,
        )
        .and_then(|a| {
            a.required(&["--query", "--kind", "--chrom", "--start", "--end", "--gvcf"])?;
            match a.get("--kind") {
                Some("site" | "gene") => Ok(a),
                Some(k) => Err(format!(
                    "argument --kind: invalid choice: {} (choose from 'site', 'gene')",
                    repr(k)
                )),
                None => unreachable!("--kind is required"),
            }
        }),
        other => {
            return usage(
                err,
                &format!(
                    "unknown lookup verb {} (choose from query, why, resolve, report)",
                    repr(other)
                ),
            );
        }
    };
    let a = match parsed {
        Ok(a) => a,
        Err(msg) => return usage(err, &msg),
    };
    match verb {
        "query" => run_query(&a, out, err),
        "why" => run_why(&a, out, err),
        "resolve" => run_resolve(&a, out, err),
        _ => run_report(&a, out, err),
    }
}

fn fail(err: &mut dyn Write, e: &Error) -> u8 {
    err_line(err, &format!("ERROR: {}", e.msg));
    e.code
}

/// Writes `line` and its newline to stderr in one call. `writeln!` on an
/// unbuffered stderr makes one write per piece, and `docker run` copies
/// stdout and stderr on separate threads, so the blank line that ends an
/// answer on stdout could land inside `ERROR: ` + message.
fn err_line(err: &mut dyn Write, line: &str) {
    let _ = err.write_all(format!("{line}\n").as_bytes());
}

fn run_resolve(a: &Args, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let q = a.get("--query").unwrap_or_default().to_owned();
    match resolve::resolve_all(&[q], &a.inputs()).remove(0) {
        Ok(rows) => {
            let text: String = rows.iter().map(resolve::Row::line).collect();
            match out.write_all(text.as_bytes()) {
                Ok(()) => 0,
                Err(e) => fail(err, &Error::other(format!("cannot write stdout: {e}"))),
            }
        }
        Err(e) => fail(err, &e),
    }
}

/// `--start`/`--end` as argparse's `type=int` reads them.
fn position(a: &Args, name: &str) -> Result<u64, String> {
    let v = a.get(name).unwrap_or_default();
    pycompat::num::parse_int(v)
        .ok()
        .and_then(|n| u64::try_from(n).ok())
        .ok_or_else(|| format!("argument {name}: invalid int value: {}", repr(v)))
}

struct LookupSummary {
    data: Option<summary::Summary>,
    hide_secondary: bool,
}

impl LookupSummary {
    fn load(inp: &Inputs) -> Result<Self, Error> {
        use og_summary::secondary_findings::{enabled, filtered};

        let mut hide_secondary = false;
        let summary_dir = inp.summary.as_deref().and_then(|p| Path::new(p).parent());
        let analysis_dirs = [
            (inp.gvcf.as_deref(), "vcf"),
            (inp.annotated.as_deref(), "vep"),
        ];
        let run_dirs = analysis_dirs.into_iter().filter_map(|(p, name)| {
            let dir = Path::new(p?).parent()?;
            (dir.file_name()?.to_str()? == name).then_some(dir.parent()?)
        });
        for dir in summary_dir.into_iter().chain(run_dirs) {
            hide_secondary |= !enabled(dir).map_err(|e| {
                Error::other(format!(
                    "cannot read the secondary-findings preference: {e}"
                ))
            })?;
        }
        let data = inp.summary.as_deref().map(summary::load);
        let is_filtered = data
            .as_ref()
            .is_some_and(|s| s.as_ref().is_ok_and(filtered));
        if hide_secondary && data.is_some() && !is_filtered {
            return Err(Error::other(
                "secondary findings are off. Generate a filtered summary first.",
            ));
        }
        hide_secondary |= is_filtered;
        // An older filtered summary can still hold an SV row withheld today.
        let data = data.map(|s| {
            s.map(|mut v| {
                if hide_secondary {
                    og_summary::collect::group_c::prune_saved_annotsv(&mut v);
                }
                v
            })
        });
        Ok(Self {
            data,
            hide_secondary,
        })
    }
}

fn run_report(a: &Args, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let (start, end) = match (position(a, "--start"), position(a, "--end")) {
        (Ok(s), Ok(e)) => (s, e),
        (Err(m), _) | (_, Err(m)) => {
            err_line(err, &format!("{USAGE}og lookup: error: {m}"));
            return 2;
        }
    };
    let inp = a.inputs();
    let row = resolve::Row {
        kind: if a.get("--kind") == Some("site") {
            "site"
        } else {
            "gene"
        },
        chrom: a.get("--chrom").unwrap_or_default().to_owned(),
        start,
        end,
        ref_: a.get("--ref").unwrap_or(".").to_owned(),
        source: a.get("--source").unwrap_or_default().to_owned(),
        rsid: None,
    };
    let summary = match LookupSummary::load(&inp) {
        Ok(summary) => summary,
        Err(e) => return fail(err, &e),
    };
    let query = a.get("--query").unwrap_or_default();
    match answer(query, &row, &inp, &summary, err, report::write) {
        Ok(text) => write_out(out, err, &text, 0),
        Err((text, e)) => {
            let rc = write_out(out, err, &text, 0);
            if rc != 0 { rc } else { fail(err, &e) }
        }
    }
}

fn write_out(out: &mut dyn Write, err: &mut dyn Write, text: &str, rc: u8) -> u8 {
    match out.write_all(text.as_bytes()).and_then(|()| out.flush()) {
        Ok(()) => rc,
        Err(e) => fail(err, &Error::other(format!("cannot write stdout: {e}"))),
    }
}

/// The answer for one region, or what was written before the error and
/// the error.
fn answer(
    query: &str,
    row: &resolve::Row,
    inp: &Inputs,
    summary: &LookupSummary,
    note: &mut dyn Write,
    write: fn(&report::Ask, &mut String) -> Result<(), Error>,
) -> Result<String, (String, Error)> {
    let chrom = query::norm_chrom(&row.chrom);
    // A gene's answer measures its coding exons, read from the table here.
    let exons = match (&inp.exons, row.kind) {
        (Some(p), "gene") => Some((p.as_str(), report::read_exons(p))),
        _ => None,
    };
    let mut span = Span {
        chrom: &chrom,
        start: row.start,
        end: row.end,
    };
    // An exon's splice-site bases can lie past the gene's edge: read them too.
    if let Some((_, Ok(rows))) = &exons {
        for x in report::gene_exons(rows, query, &chrom, row.start, row.end) {
            span.start = span.start.min(x.first);
            span.end = span.end.max(x.last);
        }
    }
    let gvcf_path = inp.gvcf.as_deref().unwrap_or_default();
    let gvcf_name = inp.gvcf_name.as_deref().unwrap_or(gvcf_path);
    let read = |p: &str, shown: &str, note: &mut dyn Write| vcf::read(p, shown, span, note);
    let gvcf = read(gvcf_path, gvcf_name, note).map_err(|e| (String::new(), e))?;
    let ann: Option<Region> = match &inp.annotated {
        Some(p) => {
            let shown = inp.annotated_name.as_deref().unwrap_or(p);
            Some(read(p, shown, note).map_err(|e| (String::new(), e))?)
        }
        None => None,
    };
    check_samples(&gvcf, gvcf_name, ann.as_ref(), inp).map_err(|e| (String::new(), e))?;
    let ask = report::Ask {
        query,
        row,
        gvcf: &gvcf,
        ann: ann.as_ref(),
        ann_older_than: inp.annotated_older_than.as_deref(),
        summary: summary.data.as_ref(),
        hide_secondary: summary.hide_secondary,
        exons: exons.as_ref().map(|(p, r)| (*p, r)),
    };
    let mut text = String::new();
    match write(&ask, &mut text) {
        Ok(()) => Ok(text),
        Err(e) => Err((text, e)),
    }
}

/// Whose genotypes the files hold, before any record is read. The genotype
/// file must name exactly one sample, and that sample must be one of
/// `inp.samples` when the caller named any: a lookup prints its answer under
/// the asked-for sample's name. The annotated VCF also carries genotypes, so
/// it must name exactly one sample too, the same one.
/// `gvcf_name` is how messages name the gVCF (`--gvcf-name`). The sample
/// names come from the regions already read, so each file, stdin included,
/// is read once.
fn check_samples(
    gvcf: &Region,
    gvcf_name: &str,
    ann: Option<&Region>,
    inp: &Inputs,
) -> Result<(), Error> {
    let g = vcf::sole_sample(gvcf, gvcf_name)?;
    if !inp.samples.is_empty() && !inp.samples.contains(&g) {
        return Err(Error::other(format!(
            "{gvcf_name} holds sample {g}, not {}; a lookup answers only for the sample it is asked about. If {g} is the same person under the provider's id, name it as an alias (--sample-alias {g}; owngenome-lookup.sh reads LOOKUP_VCF_SAMPLE)",
            inp.samples.join(" or ")
        )));
    }
    if let (Some(ann_path), Some(ann)) = (&inp.annotated, ann) {
        let ann_path = inp.annotated_name.as_deref().unwrap_or(ann_path);
        let a = vcf::sole_sample(ann, ann_path)?;
        if a != g {
            return Err(Error::other(format!(
                "{gvcf_name} holds sample {g} but {ann_path} holds sample {a}; a lookup reads one person's genotypes, so give it the genotype and annotated VCFs of the same sample"
            )));
        }
    }
    Ok(())
}

/// A private copy of stdin, removed when dropped. Each query and each of
/// its rows reads the files again, and stdin can be read only once, so a
/// `-` input is copied once before the first read.
struct Spool(Option<std::path::PathBuf>);

impl Spool {
    fn stdin(inp: &mut Inputs) -> Result<Self, Error> {
        let gvcf = inp.gvcf.as_deref() == Some("-");
        let ann = inp.annotated.as_deref() == Some("-");
        if gvcf && ann {
            return Err(Error::other(
                "--gvcf and --annotated cannot both read stdin (-); give one of them as a file",
            ));
        }
        if !gvcf && !ann {
            return Ok(Spool(None));
        }
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.subsec_nanos());
        let path =
            std::env::temp_dir().join(format!("og-lookup-stdin-{}-{nanos}", std::process::id()));
        let spool = Spool(Some(path.clone()));
        let copy = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .and_then(|mut f| io::copy(&mut io::stdin().lock(), &mut f));
        copy.map_err(|e| Error::other(format!("cannot copy stdin to {}: {e}", path.display())))?;
        let copied = path.to_string_lossy().into_owned();
        if gvcf {
            inp.gvcf_name.get_or_insert_with(|| "-".to_owned());
            inp.gvcf = Some(copied);
        } else {
            inp.annotated_name = Some("-".to_owned());
            inp.annotated = Some(copied);
        }
        Ok(spool)
    }
}

impl Drop for Spool {
    fn drop(&mut self) {
        if let Some(path) = &self.0 {
            let _ = std::fs::remove_file(path);
        }
    }
}

/// Every query in turn: its answer and a blank line, or its error on
/// stderr and a blank line. The exit code is the last failing query's.
fn run_query(a: &Args, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut inp = a.inputs();
    let _spool = match Spool::stdin(&mut inp) {
        Ok(spool) => spool,
        Err(e) => return fail(err, &e),
    };
    let summary = match LookupSummary::load(&inp) {
        Ok(summary) => summary,
        Err(e) => return fail(err, &e),
    };
    let mut rc = 0;
    for (q, res) in a.pos.iter().zip(resolve::resolve_all(&a.pos, &inp)) {
        match res {
            Err(e) => rc = fail(err, &e),
            Ok(rows) => {
                for row in rows {
                    let (text, e) = match answer(q, &row, &inp, &summary, err, report::write) {
                        Ok(t) => (t, None),
                        Err((t, e)) => (t, Some(e)),
                    };
                    let w = write_out(out, err, &text, 0);
                    if w != 0 {
                        return w;
                    }
                    if let Some(e) = e {
                        rc = fail(err, &e);
                    }
                    let w = write_out(out, err, "\n", 0);
                    if w != 0 {
                        return w;
                    }
                }
                continue;
            }
        }
        let w = write_out(out, err, "\n", 0);
        if w != 0 {
            return w;
        }
    }
    rc
}

/// Every query in turn: `== QUERY`, why the reports have no finding for it,
/// and a blank line. The exit code is the last failing query's.
fn run_why(a: &Args, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut inp = a.inputs();
    let _spool = match Spool::stdin(&mut inp) {
        Ok(spool) => spool,
        Err(e) => return fail(err, &e),
    };
    let summary = match LookupSummary::load(&inp) {
        Ok(summary) => summary,
        Err(e) => return fail(err, &e),
    };
    let reports = match &summary.data {
        Some(Err(e)) => return fail(err, e),
        Some(Ok(v)) => Some(why::Why::new(v)),
        None => None,
    };
    // With secondary findings off, the fixed tables alone place a query: no
    // file of the sample is read before the settings have decided.
    let tables = Inputs {
        annotated: inp.annotated.clone().filter(|_| !summary.hide_secondary),
        sites: inp.sites.clone(),
        tables: inp.tables.clone(),
        genes: inp.genes.clone(),
        ..Inputs::default()
    };
    let mut rc = 0;
    for (q, found) in a.pos.iter().zip(resolve::resolve_all(&a.pos, &tables)) {
        let text = match why_not(q, found, &inp, &summary, reports.as_ref(), err) {
            Ok(lines) => format!("== {}\n{lines}\n", text::strip(q, None)),
            Err(e) => {
                rc = fail(err, &e);
                "\n".to_owned()
            }
        };
        let w = write_out(out, err, &text, 0);
        if w != 0 {
            return w;
        }
    }
    rc
}

/// VEP names a gene for a variant up to this far from it.
const BESIDE_GENE_BP: u64 = 5_000;

/// The rsIDs of a position, from the tables (`row`) and the sample's annotated
/// variants there, and whether these are all: not when an annotated variant
/// has no rsID, or when no file could say. Then a line for a variant called
/// there that no annotated record read here has: step 13 can write an indel at
/// another position, under an rsID that is not in the list, and can leave any
/// variant out. With secondary
/// findings off the annotated VCF is not read, so the answer never depends on
/// it.
fn position_rsids(
    row: Option<&resolve::Row>,
    inp: &Inputs,
    hide: bool,
) -> Result<(Vec<String>, bool, Vec<&'static str>), Error> {
    let mut ids: Vec<String> = row.and_then(|row| row.rsid.clone()).into_iter().collect();
    let mut all = !ids.is_empty();
    let Some(row) = row else {
        return Ok((ids, all, Vec::new()));
    };
    let chrom = query::norm_chrom(&row.chrom);
    let span = Span {
        chrom: &chrom,
        start: row.start,
        end: row.end,
    };
    // `answer` reads the same regions again and gives their notes.
    let read = |path: &str, name: &Option<String>| {
        vcf::read(path, name.as_deref().unwrap_or(path), span, &mut io::sink())
    };
    let mut ann = None;
    if let (Some(path), false) = (&inp.annotated, hide) {
        let region = read(path, &inp.annotated_name)?;
        all = true;
        for r in &region.records {
            let own: Vec<String> = r
                .ids(&region.csq)
                .iter()
                .map(|id| text::lower(id))
                .filter(|id| query::is_rsid(id))
                .collect();
            all &= !own.is_empty();
            for id in own {
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        ann = Some(region);
    }
    let gvcf = read(inp.gvcf.as_deref().unwrap_or_default(), &inp.gvcf_name)?;
    let (indel, other) = report::unmatched(&gvcf, ann.as_ref(), &chrom, row.start)?;
    let mut unmatched = Vec::new();
    if indel {
        unmatched.push(why::MOVED);
    }
    // A table's rsID names a single base here, annotated or not.
    if other && ann.is_some() && row.rsid.is_none() {
        unmatched.push(why::NOT_ANNOTATED);
    }
    Ok((ids, all, unmatched))
}

/// The lines for one query, which the tables resolved to `found`. With
/// secondary findings off, the fixed tables alone decide whether it is closed,
/// before a file of the sample is read: an rsID that only the sample's own
/// variants could place is closed too, or the answer would tell that the
/// sample has it.
fn why_not(
    q: &str,
    found: Result<Vec<resolve::Row>, Error>,
    inp: &Inputs,
    summary: &LookupSummary,
    reports: Option<&why::Why>,
    note: &mut dyn Write,
) -> Result<String, Error> {
    use og_summary::secondary_findings::{hides, hides_region};
    let closed = || Ok(format!("  {}\n", why::CLOSED));
    let parsed = query::parse(q)?;
    let hide = summary.hide_secondary;
    if let Query::Gene(gene) = &parsed
        && hide
        && hides(gene)
    {
        return closed();
    }
    let found = match found {
        Ok(rows) => Ok(rows),
        // No gene table, or an rsID that no table places: the reports still
        // answer. A symbol that is in no gene table is a mistake.
        Err(e) if e.code == 3 && !(inp.genes.is_some() && matches!(parsed, Query::Gene(_))) => {
            Err(e)
        }
        Err(e) => return Err(e),
    };
    let rows = found.as_deref().unwrap_or_default();
    let near = |row: &resolve::Row| {
        hides_region(
            &row.chrom,
            row.start.saturating_sub(BESIDE_GENE_BP),
            row.end.saturating_add(BESIDE_GENE_BP),
        )
    };
    if hide && !matches!(parsed, Query::Gene(_)) && (rows.is_empty() || rows.iter().any(near)) {
        return closed();
    }
    let mut lines = match (reports, &parsed) {
        (None, _) => vec![
            "No summary.json for this sample: run scripts/generate-report.sh <sample> to add what \
             the reports say."
                .to_owned(),
        ],
        (Some(why), Query::Gene(gene)) => why.gene(gene),
        (Some(why), Query::Rsid(rsid)) => why.rsid(rsid, true),
        (Some(why), Query::Site(..)) => {
            let (rsids, all, unmatched) = position_rsids(rows.first(), inp, hide)?;
            why.position(&rsids, all, &unmatched)
        }
    };
    if let (Err(e), Query::Rsid(_)) = (&found, &parsed) {
        lines.push(format!("Not placed: {}", e.msg));
    }
    let mut out: String = lines.iter().map(|line| format!("  {line}\n")).collect();
    for row in rows {
        if row.kind == "site"
            && let Some(line) = reports.and_then(|why| why.outside(&row.chrom, row.start))
        {
            out += &format!("  {line}\n");
        }
        out += &answer(q, row, inp, summary, note, report::why).map_err(|(_, e)| e)?;
    }
    Ok(out)
}
