//! `og identity plan|bind|compare` (docs/design/sample-identity.md).
//!
//! - `plan` reads an input's label, applies the label rules and prints what
//!   the genotype rule needs, as `key<TAB>value` lines:
//!   `label`, `verdict`, `kind`, `action` (`none` or `sketch`) and one
//!   `compare<TAB>SAMPLE<TAB>SKETCH<TAB>METHOD` line per anchor to compare
//!   with (`-` for an anchor that has no sketch; METHOD `plain`, `unknown`
//!   for `somalier relate --unknown`, or `none`: run nothing, as for an
//!   anchor sketched on another sites panel). Its stdout is for
//!   `scripts/lib/identity.sh`, which never prints it.
//! - `bind` decides with the sketch and the pairs tables and writes the
//!   record. It prints `label`, `verdict`, `kind`, `status` and `note` (the
//!   status in words) lines, and
//!   its notices on stderr.
//! - Both take the run's policy: `--sites FILE` (somalier's sites file,
//!   read for its panel digest) or `--no-sites` (no comparison can run, so
//!   the input is bound as not checked), and `--allow-unverified`. A
//!   decision kept from a run with another policy is made again.
//! - `cohort plan|decide` settles the labels rows of one Nextflow run share:
//!   `plan` prints one `pair<TAB>A<TAB>B<TAB>SKETCH_A<TAB>SKETCH_B<TAB>METHOD`
//!   line per pair, `decide` reads their pairs tables (`--pairs A:B=FILE`)
//!   and prints a `status<TAB>SAMPLE<TAB>CODE` line for each sample of a
//!   pair kept under the override or without a comparison, whose status
//!   file in `--status-dir` it marks, and `pairs<TAB>N`.
//! - `compare` prints the verdict of one `somalier relate` pairs table.
//!
//! A refusal is `ERROR: ...` on stderr and exit 1; a usage error exit 2.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::IdentityError;
use crate::bind::{self, Assay, Evidence, Policy, Request, Status};
use crate::cohort;
use crate::genotype::{self, Verdict as Gt};
use crate::header;
use crate::label::{Role, Verdict};
use crate::record;

pub const USAGE: &str = "usage: og identity plan --genome-dir DIR --sample S --role bam|cram|vcf|gvcf --input FILE [--header FILE] [--roster FILE]
                        [--run ID] [--assay wgs|exome] --sites FILE|--no-sites [--allow-unverified]
       og identity bind --genome-dir DIR --sample S --role bam|cram|vcf|gvcf --input FILE [--header FILE] [--roster FILE]
                        [--run ID] [--assay wgs|exome] --sites FILE|--no-sites [--allow-unverified] [--sketch FILE] [--pairs SAMPLE=PAIRS.tsv]...
       og identity cohort plan --genome-dir DIR --roster FILE
       og identity cohort decide --genome-dir DIR --roster FILE [--pairs A:B=PAIRS.tsv]... [--allow-unverified] [--no-sites]
                                 [--status-dir DIR]
       og identity compare PAIRS.tsv
";

#[derive(Default)]
struct Args {
    genome_dir: Option<PathBuf>,
    sample: Option<String>,
    role: Option<Role>,
    input: Option<PathBuf>,
    header: Option<PathBuf>,
    roster: Option<PathBuf>,
    run: Option<String>,
    assay: Assay,
    sketch: Option<PathBuf>,
    pairs: Vec<(String, PathBuf)>,
    allow_unverified: bool,
    no_sites: bool,
    sites: Option<PathBuf>,
    status_dir: Option<PathBuf>,
}

fn parse(verb: &str, args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let takes = !matches!(flag, "--allow-unverified" | "--no-sites");
        let value = if takes {
            i += 1;
            Some(
                args.get(i)
                    .ok_or_else(|| format!("{flag} needs a value"))?
                    .clone(),
            )
        } else {
            None
        };
        let v = value.unwrap_or_default();
        match flag {
            "--genome-dir" => a.genome_dir = Some(v.into()),
            "--sample" => a.sample = Some(v),
            "--role" => {
                a.role = Some(Role::parse(&v).ok_or_else(|| format!("unknown role '{v}'"))?);
            }
            "--input" => a.input = Some(v.into()),
            "--header" => a.header = Some(v.into()),
            "--roster" => a.roster = Some(v.into()),
            "--run" => a.run = Some(v),
            "--assay" => {
                a.assay = Assay::parse(&v).ok_or_else(|| format!("unknown assay '{v}'"))?
            }
            "--sketch" if verb == "bind" => a.sketch = Some(v.into()),
            "--pairs" if verb == "bind" || verb == "cohort decide" => {
                let (s, f) = v
                    .split_once('=')
                    .ok_or_else(|| format!("--pairs needs SAMPLE=FILE, not '{v}'"))?;
                a.pairs.push((s.to_owned(), f.into()));
            }
            "--allow-unverified" if verb != "cohort plan" => a.allow_unverified = true,
            "--no-sites" if verb != "cohort plan" => a.no_sites = true,
            "--sites" if verb == "plan" || verb == "bind" => a.sites = Some(v.into()),
            "--status-dir" if verb == "cohort decide" => a.status_dir = Some(v.into()),
            other => return Err(format!("unrecognized argument '{other}'")),
        }
        i += 1;
    }
    Ok(a)
}

fn read_text(p: &Path) -> Result<String, IdentityError> {
    std::fs::read_to_string(p)
        .map_err(|e| IdentityError::Io(format!("cannot read {}: {e}", p.display())))
}

fn verdict_word(v: &Verdict) -> &'static str {
    match v {
        Verdict::Unlabelled => "unlabelled",
        Verdict::Declared => "declared",
        Verdict::KnownAlias => "known-alias",
        Verdict::NewAlias => "new-alias",
        Verdict::Shared(_) => "shared-label",
    }
}

/// The request's parts that outlive the borrow: header and roster text.
fn request_parts(a: &Args) -> Result<(String, Option<String>), Result<IdentityError, String>> {
    let need = |o: bool, name: &str| {
        if o {
            Ok(())
        } else {
            Err(Err(format!("{name} is required")))
        }
    };
    need(a.genome_dir.is_some(), "--genome-dir")?;
    need(a.sample.is_some(), "--sample")?;
    need(a.role.is_some(), "--role")?;
    need(a.input.is_some(), "--input")?;
    let input = a.input.as_ref().expect("checked");
    let role = a.role.expect("checked");
    let header = match &a.header {
        Some(h) => read_text(h).map_err(Ok)?,
        None => header::read(input, role).map_err(Ok)?,
    };
    let roster = match &a.roster {
        Some(r) => Some(read_text(r).map_err(Ok)?),
        None => None,
    };
    Ok((header, roster))
}

fn run(
    verb: &str,
    args: &[String],
    out: &mut dyn Write,
) -> Result<(), Result<IdentityError, String>> {
    if verb == "compare" {
        let [file] = args else {
            return Err(Err("compare takes one pairs table".into()));
        };
        let v = genotype::from_pairs(&read_text(Path::new(file)).map_err(Ok)?).map_err(Ok)?;
        let rel = match v {
            Gt::Same { relatedness, .. } | Gt::Different { relatedness, .. } => {
                format!("{relatedness:.4}")
            }
            Gt::Inconclusive { .. } => "NA".into(),
        };
        let _ = writeln!(
            out,
            "verdict\t{}\nrelatedness\t{rel}\nsites\t{}",
            v.word(),
            v.sites()
        );
        return Ok(());
    }
    if verb == "cohort" {
        return run_cohort(args, out);
    }
    let a = parse(verb, args).map_err(Err)?;
    let (header_text, roster) = request_parts(&a)?;
    let run_id = a.run.clone().unwrap_or_default();
    let panel = match (&a.sites, a.no_sites) {
        (Some(f), false) => Some(record::panel_digest(f).map_err(Ok)?),
        (None, true) => None,
        _ => return Err(Err("give --sites FILE or --no-sites".into())),
    };
    let req = Request {
        genome_dir: a.genome_dir.as_deref().expect("checked"),
        sample: a.sample.as_deref().expect("checked"),
        role: a.role.expect("checked"),
        input: a.input.as_deref().expect("checked"),
        header: &header_text,
        roster: roster.as_deref(),
        run: &run_id,
        assay: a.assay,
        policy: Policy {
            panel,
            allow_unverified: a.allow_unverified,
        },
    };
    match verb {
        "plan" => {
            let p = bind::plan(&req).map_err(Ok)?;
            let _ = writeln!(out, "label\t{}", p.label.as_deref().unwrap_or(""));
            let _ = writeln!(out, "verdict\t{}", verdict_word(&p.verdict));
            let _ = writeln!(out, "kind\t{}", p.kind.as_str());
            let _ = writeln!(
                out,
                "action\t{}",
                if p.wants_sketch() { "sketch" } else { "none" }
            );
            for c in &p.compare {
                let sketch = c
                    .sketch
                    .as_ref()
                    .map_or("-".into(), |s| s.display().to_string());
                // Sketches on two panels: nothing to relate.
                let method = if c.same_panel {
                    c.method.as_str()
                } else {
                    "none"
                };
                let _ = writeln!(out, "compare\t{}\t{sketch}\t{method}", c.with);
            }
        }
        "bind" => {
            let mut pairs = BTreeMap::new();
            for (s, f) in &a.pairs {
                pairs.insert(s.clone(), read_text(f).map_err(Ok)?);
            }
            let ev = Evidence {
                sketch: a.sketch.clone(),
                pairs,
            };
            let o = bind::bind(&req, &ev).map_err(Ok)?;
            for n in &o.notices {
                eprintln!("{n}");
            }
            let _ = writeln!(out, "label\t{}", o.label.as_deref().unwrap_or(""));
            let _ = writeln!(out, "verdict\t{}", verdict_word(&o.verdict));
            let _ = writeln!(out, "kind\t{}", o.kind.as_str());
            let _ = writeln!(out, "status\t{}", o.status.as_str());
            let _ = writeln!(out, "note\t{}", o.status.words());
        }
        _ => unreachable!("routed verbs only"),
    }
    Ok(())
}

/// `og identity cohort plan|decide ARGS`.
fn run_cohort(args: &[String], out: &mut dyn Write) -> Result<(), Result<IdentityError, String>> {
    let (mode, rest) = match args.split_first() {
        Some((m, rest)) if m == "plan" || m == "decide" => (m.as_str(), rest),
        _ => return Err(Err("cohort needs plan or decide".into())),
    };
    let a = parse(&format!("cohort {mode}"), rest).map_err(Err)?;
    let (Some(genome), Some(roster)) = (&a.genome_dir, &a.roster) else {
        return Err(Err("--genome-dir and --roster are required".into()));
    };
    let roster: Vec<String> = read_text(roster)
        .map_err(Ok)?
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_owned)
        .collect();
    let pairs = cohort::plan(genome, &roster).map_err(Ok)?;
    if mode == "plan" {
        for p in &pairs {
            let show =
                |s: &Option<PathBuf>| s.as_ref().map_or("-".into(), |s| s.display().to_string());
            let _ = writeln!(
                out,
                "pair\t{}\t{}\t{}\t{}\t{}",
                p.a,
                p.b,
                show(&p.sketch_a),
                show(&p.sketch_b),
                p.method.as_str()
            );
        }
        return Ok(());
    }
    let mut tables = BTreeMap::new();
    for (k, f) in &a.pairs {
        tables.insert(k.clone(), read_text(f).map_err(Ok)?);
    }
    let mut first_error = None;
    let mut caveats: BTreeMap<String, Status> = BTreeMap::new();
    for (p, v) in pairs.iter().zip(cohort::decide(
        &pairs,
        &tables,
        a.allow_unverified,
        a.no_sites,
    )) {
        match v {
            Ok(kept) => {
                eprintln!("{kept}");
                if let Some(c) = kept.caveat {
                    for s in [&p.a, &p.b] {
                        let e = caveats.entry(s.clone()).or_insert(c);
                        if c == Status::InconclusiveOverride {
                            *e = c;
                        }
                    }
                }
            }
            Err(e) => {
                if first_error.is_some() {
                    eprintln!("ERROR: {e}");
                } else {
                    first_error = Some(e);
                }
            }
        }
    }
    if let Some(e) = first_error {
        let _ = writeln!(out, "pairs\t{}", pairs.len());
        return Err(Ok(e));
    }
    // Both samples of a pair kept with a caveat show it on every surface:
    // their status files (--status-dir, the copies the reports read) say
    // inconclusive_override or not_checked, as a row's own would. One
    // `status` line per such sample gives the status it ends with.
    for (s, caveat) in &caveats {
        let shown = match &a.status_dir {
            Some(dir) => {
                cohort::mark(&dir.join(format!("{s}.identity.tsv")), *caveat).map_err(Ok)?
            }
            None => *caveat,
        };
        let _ = writeln!(out, "status\t{s}\t{}", shown.as_str());
    }
    let _ = writeln!(out, "pairs\t{}", pairs.len());
    Ok(())
}

/// `og identity VERB ARGS`: the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let Some(verb) = args.first().map(String::as_str) else {
        let _ = writeln!(
            err,
            "{USAGE}og identity: error: a verb is required (plan, bind, cohort or compare)"
        );
        return 2;
    };
    if args.iter().any(|a| a == "--help" || a == "-h") {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    if !matches!(verb, "plan" | "bind" | "cohort" | "compare") {
        let _ = writeln!(err, "{USAGE}og identity: error: unknown verb '{verb}'");
        return 2;
    }
    match run(verb, &args[1..], out) {
        Ok(()) => 0,
        Err(Ok(e)) => {
            let _ = writeln!(err, "ERROR: {e}");
            1
        }
        Err(Err(msg)) => {
            let _ = writeln!(err, "{USAGE}og identity {verb}: error: {msg}");
            2
        }
    }
}
