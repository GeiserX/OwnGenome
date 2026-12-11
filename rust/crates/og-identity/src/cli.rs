//! `og identity plan|bind|cohort|compare|cpsr-id|roster|anchor-role|evidence|format`
//! (docs/design/sample-identity.md).
//!
//! - `plan` reads an input's label, applies the label rules and prints what
//!   the genotype rule needs, as `key<TAB>value` lines:
//!   `label`, `verdict`, `kind`, `action` (`none` or `sketch`) and one
//!   `compare<TAB>SAMPLE<TAB>SKETCH<TAB>METHOD` line per anchor to compare
//!   with (`-` for an anchor that has no sketch; METHOD `plain`: `somalier
//!   relate` without `--unknown`, or `none`: run nothing, as for an anchor
//!   sketched on another sites panel), then `token<TAB>T` and
//!   `prefix<TAB>og-<first 32 hex of T>-`: the `--sample-prefix` for
//!   `somalier extract`, so the sketch's stored name carries the token.
//!   Its stdout is for `scripts/lib/identity.sh`, which never prints it.
//! - `--reference FASTA` names the reference `somalier extract` reads: the
//!   token covers it, its `.fai`, and each index htslib finds beside the
//!   input, when a sketch is made. `--extract-sites FILE` names the sites
//!   file extraction reads, when it is a normalized copy of `--sites`: its
//!   panel must be the run's. `--attempt ID` names this try of the row:
//!   the inputs bound under the latest ID are the sample's current ones.
//! - `bind` takes the plan's token (`--token T`) and refuses when a plan
//!   made now differs: the input, the sites file or an anchor changed
//!   since, and refuses a sketch or a table not made under that token. It
//!   decides with the sketch and the pairs tables (`--pairs`) and writes
//!   the record. It prints `label`, `verdict`,
//!   `kind`, `status` and `note` (the status in words) lines, and its
//!   notices on stderr.
//! - Both take the run's policy: `--sites FILE` (somalier's sites file,
//!   read for its panel digest) or `--no-sites` (no comparison can run, so
//!   the input is bound as not checked), and `--allow-unverified`. A
//!   decision kept from a run with another policy is made again.
//! - `cohort plan|decide` settles the labels rows of one Nextflow run share,
//!   with the run's `--sites FILE` or `--no-sites`: `plan` prints one
//!   `pair<TAB>A<TAB>B<TAB>SKETCH_A<TAB>SKETCH_B<TAB>METHOD` line per pair
//!   (`none` for anchors not sketched on the run's panel): rows that share
//!   a label, and every other pair whose anchors can be related, to find
//!   one person's genotypes under two rows. Then a `token<TAB>T` line;
//!   `decide` takes the token, reads their pairs tables (`--pairs A:B=FILE`)
//!   and prints a `status<TAB>ROW<TAB>CODE` line (ROW: the sample's
//!   samplesheet row, its place in the roster) for each sample of a
//!   pair kept under the override or without a comparison, whose status
//!   file in `--status-dir` it marks, and `pairs<TAB>N`.
//! - `compare` prints the verdict of one `somalier relate` pairs table, as
//!   [`crate::pair::pair_status`] gives it for two dense inputs.
//! - `exact-sketch --input VCF --sites FILE --sketch FILE --prefix P` keeps
//!   a variants-only VCF's sketch to the VCF's exact panel calls and marks
//!   its name ([`crate::exact`]): `scripts/lib/identity.sh` runs it after
//!   `somalier extract`, and `bind` refuses a VCF's sketch without it.
//!   Prints `zeroed<TAB>N`.
//! - `cpsr-id NAME` prints the `--sample_id` CPSR gets for a sample
//!   ([`evidence::cpsr_id`]): `bin/cpsr_sample_id` prints it, so the
//!   producer and the output check use one rule.
//! - `roster FILE` prints the run's declared samples, one per line
//!   ([`evidence::roster`]), for `scripts/lib/identity.sh`.
//! - `anchor-role` prints the role of the sample's anchor, or nothing:
//!   `identity_row` binds that role's file first, so an anchor bound
//!   without the sites file is sketched again before it is compared with.
//! - `evidence --input FILE [--reference FASTA] [--sites FILE]` prints what
//!   the evidence fingerprint reads for an input ([`evidence::reads`]), one
//!   `WHAT<TAB>FORM<TAB>PATH<TAB>DIGEST` line each, then the fingerprint:
//!   the index htslib opens, the reference and its `.fai`, the sites query.
//!   `tests/test_identity_somalier_index.sh` holds it to the pinned somalier.
//! - `format --input FILE [--role R] [--row N] [--column C]` prints
//!   `format<TAB>R`, the role the input's bytes are (`bam`, `cram`, `vcf`
//!   or `gvcf`), and with `--role` refuses a role the bytes contradict,
//!   naming the samplesheet row and column: Nextflow asks it of each
//!   samplesheet file before it routes or converts the file.
//! - `plan` and `bind` take `--column C`, the samplesheet column the input
//!   came from (else its role), and name the row by its place in
//!   `--roster`: no message names a sample, a label or a path.
//! - `--assay wgs|exome` is a claim og cannot check, and it changes
//!   nothing: what a sketch knows of the sites an input did not call is
//!   read from the bytes (a BAM's or CRAM's reads, a gVCF's reference
//!   blocks), and a VCF without them is compared only at the sites both
//!   inputs called.
//! - The input's format comes from its bytes; `--role` is a claim, and a
//!   role the bytes contradict is refused. og reads every header itself,
//!   a CRAM's too. `--header FILE` (`samtools view -H` of a CRAM) is a
//!   claim: refused unless the bytes are a CRAM whose own read groups name
//!   the same samples, so a stale header file cannot stand in for it.
//!
//! A refusal is `ERROR: ...` on stderr and exit 1; a usage error exit 2.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::IdentityError;
use crate::bind::{self, Evidence, Policy, Request};
use crate::cohort;
use crate::evidence;
use crate::exact;
use crate::genotype::{Kind, Pairing};
use crate::header;
use crate::label::{Role, Verdict};
use crate::pair::{self, Outcome, pair_status};
use crate::record;

pub const USAGE: &str = "usage: og identity plan --genome-dir DIR --sample S --role bam|cram|vcf|gvcf --input FILE [--header FILE] [--roster FILE]
                        [--run ID] [--assay wgs|exome] [--reference FASTA] --sites FILE|--no-sites [--extract-sites FILE] [--attempt ID] [--allow-unverified]
       og identity bind --genome-dir DIR --sample S --role bam|cram|vcf|gvcf --input FILE [--header FILE] [--roster FILE]
                        [--run ID] [--assay wgs|exome] [--reference FASTA] --sites FILE|--no-sites [--extract-sites FILE] [--attempt ID] [--allow-unverified] --token T [--sketch FILE]
                        [--pairs SAMPLE=PAIRS.tsv]...
       og identity cohort plan --genome-dir DIR --roster FILE --sites FILE|--no-sites
       og identity cohort decide --genome-dir DIR --roster FILE --sites FILE|--no-sites --token T [--pairs A:B=PAIRS.tsv]...
                                 [--allow-unverified] [--status-dir DIR]
       og identity compare PAIRS.tsv
       og identity exact-sketch --input VCF --sites FILE --sketch FILE --prefix P [--row N] [--column C]
       og identity cpsr-id NAME
       og identity roster FILE
       og identity anchor-role --genome-dir DIR --sample S
       og identity evidence --input FILE [--reference FASTA] [--sites FILE]
       og identity format --input FILE [--role bam|cram|vcf|gvcf] [--row N] [--column C]
";

#[derive(Default)]
struct Args {
    genome_dir: Option<PathBuf>,
    sample: Option<String>,
    row: Option<usize>,
    column: Option<String>,
    role: Option<Role>,
    input: Option<PathBuf>,
    header: Option<PathBuf>,
    roster: Option<PathBuf>,
    run: Option<String>,
    reference: Option<PathBuf>,
    sketch: Option<PathBuf>,
    prefix: Option<String>,
    pairs: Vec<(String, PathBuf)>,
    token: Option<String>,
    allow_unverified: bool,
    no_sites: bool,
    sites: Option<PathBuf>,
    status_dir: Option<PathBuf>,
    extract_sites: Option<PathBuf>,
    attempt: Option<String>,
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
            // Where the input sits, for the messages: the samplesheet row
            // (else its place in --roster) and column (else the role).
            "--row" if matches!(verb, "format" | "exact-sketch") => {
                a.row = Some(v.parse().map_err(|_| "--row needs a number".to_owned())?);
            }
            "--column" if matches!(verb, "plan" | "bind" | "format" | "exact-sketch") => {
                a.column = Some(v)
            }
            "--role" => {
                a.role = Some(Role::parse(&v).ok_or_else(|| format!("unknown role '{v}'"))?);
            }
            "--input" => a.input = Some(v.into()),
            "--header" => a.header = Some(v.into()),
            "--roster" => a.roster = Some(v.into()),
            "--run" => a.run = Some(v),
            // A claim og cannot check: the bytes say what was covered.
            "--assay" if matches!(v.as_str(), "wgs" | "exome") => {}
            "--assay" => return Err(format!("unknown assay '{v}'")),
            "--reference" if matches!(verb, "plan" | "bind" | "evidence") => {
                a.reference = Some(v.into())
            }
            "--sketch" if verb == "bind" || verb == "exact-sketch" => a.sketch = Some(v.into()),
            "--prefix" if verb == "exact-sketch" => a.prefix = Some(v),
            "--extract-sites" if verb == "plan" || verb == "bind" => {
                a.extract_sites = Some(v.into())
            }
            "--attempt" if verb == "plan" || verb == "bind" => a.attempt = Some(v),
            "--pairs" if verb == "bind" || verb == "cohort decide" => {
                let (s, f) = v
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} needs SAMPLE=FILE"))?;
                a.pairs.push((s.to_owned(), f.into()));
            }
            "--token" if verb == "bind" || verb == "cohort decide" => a.token = Some(v),
            "--allow-unverified" if verb != "cohort plan" => a.allow_unverified = true,
            "--no-sites" => a.no_sites = true,
            "--sites" => a.sites = Some(v.into()),
            "--status-dir" if verb == "cohort decide" => a.status_dir = Some(v.into()),
            // The argument itself is never echoed: it may be a sample's name
            // or a path.
            _ => return Err(format!("unrecognized argument (argument {})", i + 1)),
        }
        i += 1;
    }
    Ok(a)
}

/// The text of `p`. A failure names what the file is (`what`), never its
/// path: a path often holds the sample's name.
fn read_text(p: &Path, what: &str) -> Result<String, IdentityError> {
    std::fs::read_to_string(p)
        .map_err(|e| IdentityError::Io(format!("cannot read the {what}: {e}")))
}

/// The run's panel digest: `--sites FILE` or `--no-sites`, one of them.
fn active_panel(a: &Args) -> Result<Option<String>, Result<IdentityError, String>> {
    match (&a.sites, a.no_sites) {
        (Some(f), false) => Ok(Some(record::panel_digest(f).map_err(Ok)?)),
        (None, true) => Ok(None),
        _ => Err(Err("give --sites FILE or --no-sites".into())),
    }
}

/// Each `KEY=FILE` read.
fn tables(list: &[(String, PathBuf)]) -> Result<BTreeMap<String, String>, IdentityError> {
    let mut out = BTreeMap::new();
    for (k, f) in list {
        out.insert(k.clone(), read_text(f, "somalier pairs table")?);
    }
    Ok(out)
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

/// The request's parts that outlive the borrow: the `--header` text, if
/// given, and the roster text. The plan checks the header against the
/// bytes ([`crate::header::of`]).
fn request_parts(
    a: &Args,
) -> Result<(Option<String>, Option<String>), Result<IdentityError, String>> {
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
    let header = match &a.header {
        Some(h) => Some(read_text(h, "header given with --header").map_err(Ok)?),
        None => None,
    };
    let roster = match &a.roster {
        Some(r) => Some(read_text(r, "roster").map_err(Ok)?),
        None => None,
    };
    Ok((header, roster))
}

fn run(
    verb: &str,
    args: &[String],
    out: &mut dyn Write,
) -> Result<(), Result<IdentityError, String>> {
    if verb == "cpsr-id" {
        let [name] = args else {
            return Err(Err("cpsr-id takes one sample name".into()));
        };
        let _ = writeln!(out, "{}", evidence::cpsr_id(name));
        return Ok(());
    }
    if verb == "roster" {
        let [file] = args else {
            return Err(Err("roster takes one file".into()));
        };
        let text = read_text(Path::new(file), "roster").map_err(Ok)?;
        for name in evidence::roster(&text) {
            let _ = writeln!(out, "{name}");
        }
        return Ok(());
    }
    if verb == "anchor-role" {
        let (genome, sample) = match args {
            [g, gv, s, sv] if g == "--genome-dir" && s == "--sample" => (gv, sv),
            [s, sv, g, gv] if g == "--genome-dir" && s == "--sample" => (gv, sv),
            _ => return Err(Err("anchor-role takes --genome-dir DIR --sample S".into())),
        };
        let b = record::Binding::load(Path::new(genome), sample).map_err(Ok)?;
        if let Some(a) = b.anchor_input() {
            let _ = writeln!(out, "{}", a.role);
        }
        return Ok(());
    }
    if verb == "evidence" {
        let a = parse(verb, args).map_err(Err)?;
        let Some(input) = &a.input else {
            return Err(Err("--input is required".into()));
        };
        let content = record::file_sha256(input).map_err(Ok)?;
        let query = match &a.sites {
            Some(s) => Some(record::query_digest(s).map_err(Ok)?),
            None => None,
        };
        let reference = a.reference.as_deref();
        for r in evidence::reads(input, &content, reference, query.as_deref()).map_err(Ok)? {
            let path = r
                .path
                .as_ref()
                .map_or_else(|| "-".to_owned(), |p| p.display().to_string());
            let _ = writeln!(out, "{}\t{}\t{path}\t{}", r.what, r.form, r.digest);
        }
        let ev = evidence::fingerprint(input, &content, reference, query.as_deref()).map_err(Ok)?;
        let _ = writeln!(out, "fingerprint\t{ev}");
        return Ok(());
    }
    if verb == "format" {
        let a = parse(verb, args).map_err(Err)?;
        let Some(input) = &a.input else {
            return Err(Err("--input is required".into()));
        };
        let format = match a.role {
            Some(role) => {
                let at = crate::At {
                    row: a.row,
                    column: Some(a.column.clone().unwrap_or_else(|| role.as_str().to_owned())),
                };
                header::of(&at, input, role, None).map_err(Ok)?.0
            }
            None => header::detect(input).map_err(Ok)?.0,
        };
        let _ = writeln!(out, "format\t{}", Role::of_format(format).as_str());
        return Ok(());
    }
    if verb == "exact-sketch" {
        let a = parse(verb, args).map_err(Err)?;
        let (Some(input), Some(sites), Some(sketch), Some(prefix)) =
            (&a.input, &a.sites, &a.sketch, &a.prefix)
        else {
            return Err(Err(
                "exact-sketch takes --input VCF --sites FILE --sketch FILE --prefix P".into(),
            ));
        };
        // Every failure names the caller's row and column (--row,
        // --column), never the file.
        let at = crate::At {
            row: a.row,
            column: Some(a.column.clone().unwrap_or_else(|| "vcf".to_owned())),
        };
        let not_exact = |why: String| {
            Ok(IdentityError::NotExact {
                at: at.clone(),
                why,
            })
        };
        match header::detect(input) {
            Ok((header::Format::Vcf, ..)) => {}
            Ok(_) => return Err(not_exact("the file has reference blocks".into())),
            Err(e) => return Err(not_exact(e.to_string())),
        }
        let n = exact::exact_sketch(input, sites, sketch, prefix)
            .map_err(|e| not_exact(e.to_string()))?;
        let _ = writeln!(out, "zeroed\t{n}");
        return Ok(());
    }
    if verb == "compare" {
        let [file] = args else {
            return Err(Err("compare takes one pairs table".into()));
        };
        // The status of the table's pair as two dense inputs: the verb
        // knows no kinds, so the thin rule of a variants-only VCF never
        // applies here.
        let text = read_text(Path::new(file), "somalier pairs table").map_err(Ok)?;
        let status = pair_status(pair::Evidence {
            own: true,
            kinds: (Kind::Dense, Kind::Dense),
            pairing: Pairing::Relate,
            table: Some(&text),
        })
        .map_err(Ok)?;
        let (word, rel, sites) = match status.outcome() {
            Outcome::Same { relatedness, sites } => ("same", format!("{relatedness:.4}"), sites),
            Outcome::Different { relatedness, sites } => {
                ("different", format!("{relatedness:.4}"), sites)
            }
            Outcome::Unsure { sites, .. } => ("inconclusive", "NA".into(), sites.unwrap_or(0)),
            Outcome::Chips | Outcome::NotChecked(_) => {
                unreachable!("two dense inputs, related")
            }
        };
        let _ = writeln!(out, "verdict\t{word}\nrelatedness\t{rel}\nsites\t{sites}");
        return Ok(());
    }
    if verb == "cohort" {
        return run_cohort(args, out);
    }
    let a = parse(verb, args).map_err(Err)?;
    let (header_text, roster) = request_parts(&a)?;
    let run_id = a.run.clone().unwrap_or_default();
    let panel = active_panel(&a)?;
    let req = Request {
        genome_dir: a.genome_dir.as_deref().expect("checked"),
        sample: a.sample.as_deref().expect("checked"),
        role: a.role.expect("checked"),
        input: a.input.as_deref().expect("checked"),
        cram_header: header_text.as_deref(),
        roster: roster.as_deref(),
        column: a.column.as_deref(),
        run: &run_id,
        reference: a.reference.as_deref(),
        sites: a.extract_sites.as_deref().or(a.sites.as_deref()),
        attempt: a.attempt.as_deref(),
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
                let method = c.method_shown(p.kind);
                let _ = writeln!(out, "compare\t{}\t{sketch}\t{}", c.with, method.as_str());
            }
            let _ = writeln!(out, "token\t{}", p.token);
            let _ = writeln!(out, "prefix\t{}", p.sketch_prefix());
        }
        "bind" => {
            let ev = Evidence {
                token: a.token.clone().ok_or_else(|| {
                    Err("--token is required: the token og identity plan printed".to_owned())
                })?,
                sketch: a.sketch.clone(),
                pairs: tables(&a.pairs).map_err(Ok)?,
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
    let roster = evidence::roster(&read_text(roster, "roster").map_err(Ok)?);
    let active = active_panel(&a)?;
    let pairs = cohort::plan(genome, &roster, active.as_deref()).map_err(Ok)?;
    let token = cohort::token(&pairs, active.as_deref());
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
        let _ = writeln!(out, "token\t{token}");
        return Ok(());
    }
    let Some(given) = &a.token else {
        return Err(Err(
            "--token is required: the token og identity cohort plan printed".into(),
        ));
    };
    // The records or the sites file changed since the plan: its pairs and
    // tables may describe other files.
    if *given != token {
        return Err(Ok(IdentityError::Io(
            "the identity records or the somalier sites file changed while the run's shared labels were being checked; nothing was settled. Run again.".into(),
        )));
    }
    let main = tables(&a.pairs).map_err(Ok)?;
    let decided = cohort::decide(&pairs, &main, a.allow_unverified);
    // Both samples of a pair kept with a caveat show it on every surface:
    // their status files (--status-dir, the copies the reports read) say
    // inconclusive_override or not_checked, as a row's own would. The
    // caveat comes from cohort::marks, built from what cohort::decide kept
    // from pair_status: nothing else can make one.
    let marks = cohort::marks(
        pairs
            .iter()
            .zip(&decided)
            .filter_map(|(p, v)| v.as_ref().ok().map(|k| (p, k))),
    );
    let mut first_error = None;
    for v in decided {
        match v {
            Ok(kept) => {
                if !kept.is_empty() {
                    eprintln!("{kept}");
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
    // One `status` line per such sample gives its samplesheet row (its
    // place in the roster, never its name) and the status it ends with.
    for (s, m) in marks {
        let shown = match &a.status_dir {
            Some(dir) => cohort::mark(&dir.join(format!("{s}.identity.tsv")), m).map_err(Ok)?,
            None => m.status(),
        };
        let row = roster.iter().position(|r| *r == s).map_or(0, |i| i + 1);
        let _ = writeln!(out, "status\t{row}\t{}", shown.as_str());
    }
    let _ = writeln!(out, "pairs\t{}", pairs.len());
    Ok(())
}

/// `og identity VERB ARGS`: the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let Some(verb) = args.first().map(String::as_str) else {
        let _ = writeln!(
            err,
            "{USAGE}og identity: error: a verb is required (plan, bind, cohort, compare, exact-sketch, cpsr-id, roster, anchor-role, evidence or format)"
        );
        return 2;
    };
    if args.iter().any(|a| a == "--help" || a == "-h") {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    if !matches!(
        verb,
        "plan"
            | "bind"
            | "cohort"
            | "compare"
            | "exact-sketch"
            | "cpsr-id"
            | "roster"
            | "anchor-role"
            | "evidence"
            | "format"
    ) {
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
