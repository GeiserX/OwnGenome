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

use crate::bind::{self, Evidence, Policy, Request};
use crate::cohort;
use crate::evidence;
use crate::exact;
use crate::genotype::{Kind, Pairing};
use crate::header;
use crate::label::{Role, Verdict};
use crate::pair::{self, Outcome, pair_status};
use crate::record;
use crate::{IdentityError, Refusal};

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
    column: Option<Role>,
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

/// Whether `verb` takes `flag`. Checked before the flag's value is read,
/// so an argument og does not know is named by its position only: it may
/// be a sample's name or a path.
fn takes(verb: &str, flag: &str) -> bool {
    match flag {
        "--genome-dir" | "--sample" | "--role" | "--input" | "--header" | "--roster" | "--run"
        | "--assay" | "--no-sites" | "--sites" => true,
        // Where the input sits, for the messages: the samplesheet row
        // (else its place in --roster) and column (else the role).
        "--row" => matches!(verb, "format" | "exact-sketch"),
        "--column" => matches!(verb, "plan" | "bind" | "format" | "exact-sketch"),
        "--reference" => matches!(verb, "plan" | "bind" | "evidence"),
        "--sketch" => matches!(verb, "bind" | "exact-sketch"),
        "--prefix" => verb == "exact-sketch",
        "--extract-sites" | "--attempt" => matches!(verb, "plan" | "bind"),
        "--pairs" | "--token" => matches!(verb, "bind" | "cohort decide"),
        "--status-dir" => verb == "cohort decide",
        "--allow-unverified" => verb != "cohort plan",
        _ => false,
    }
}

/// The arguments of `verb`. A usage error names the argument by its
/// position, never its text ([`Refusal`]).
fn parse(verb: &str, args: &[String]) -> Result<Args, Refusal> {
    let mut a = Args::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let at = i + 1;
        if !takes(verb, flag) {
            return Err(Refusal::new("unrecognized argument").argument(at));
        }
        let v = if matches!(flag, "--allow-unverified" | "--no-sites") {
            String::new()
        } else {
            i += 1;
            args.get(i)
                .ok_or_else(|| Refusal::new("the last flag needs a value").argument(at))?
                .clone()
        };
        let bad = |reason: &'static str| Refusal::new(reason).argument(i + 1);
        match flag {
            "--genome-dir" => a.genome_dir = Some(v.into()),
            "--sample" => a.sample = Some(v),
            "--row" => a.row = Some(v.parse().map_err(|_| bad("--row needs a number"))?),
            "--column" => {
                a.column =
                    Some(Role::parse(&v).ok_or_else(|| {
                        bad("unknown column: --column takes bam, cram, vcf or gvcf")
                    })?)
            }
            "--role" => {
                a.role = Some(
                    Role::parse(&v)
                        .ok_or_else(|| bad("unknown role: --role takes bam, cram, vcf or gvcf"))?,
                )
            }
            "--input" => a.input = Some(v.into()),
            "--header" => a.header = Some(v.into()),
            "--roster" => a.roster = Some(v.into()),
            "--run" => a.run = Some(v),
            // A claim og cannot check: the bytes say what was covered.
            "--assay" if matches!(v.as_str(), "wgs" | "exome") => {}
            "--assay" => return Err(bad("unknown assay: --assay takes wgs or exome")),
            "--reference" => a.reference = Some(v.into()),
            "--sketch" => a.sketch = Some(v.into()),
            "--prefix" => a.prefix = Some(v),
            "--extract-sites" => a.extract_sites = Some(v.into()),
            "--attempt" => a.attempt = Some(v),
            "--pairs" => {
                let (s, f) = v
                    .split_once('=')
                    .ok_or_else(|| bad("--pairs needs SAMPLE=FILE"))?;
                a.pairs.push((s.to_owned(), f.into()));
            }
            "--token" => a.token = Some(v),
            "--allow-unverified" => a.allow_unverified = true,
            "--no-sites" => a.no_sites = true,
            "--sites" => a.sites = Some(v.into()),
            "--status-dir" => a.status_dir = Some(v.into()),
            _ => unreachable!("takes() lists every flag"),
        }
        i += 1;
    }
    Ok(a)
}

/// The text of `p`. A failure names what the file is (`what`), never its
/// path: a path often holds the sample's name.
fn read_text(p: &Path, what: &'static str) -> Result<String, IdentityError> {
    std::fs::read_to_string(p).map_err(|e| IdentityError::Failed(Refusal::new(what).cause(&e)))
}

/// The run's panel digest: `--sites FILE` or `--no-sites`, one of them.
fn active_panel(a: &Args) -> Result<Option<String>, Result<IdentityError, Refusal>> {
    match (&a.sites, a.no_sites) {
        (Some(f), false) => Ok(Some(record::panel_digest(f).map_err(Ok)?)),
        (None, true) => Ok(None),
        _ => Err(Err(Refusal::new("give --sites FILE or --no-sites"))),
    }
}

/// Each `KEY=FILE` read.
fn tables(list: &[(String, PathBuf)]) -> Result<BTreeMap<String, String>, IdentityError> {
    let mut out = BTreeMap::new();
    for (k, f) in list {
        out.insert(
            k.clone(),
            read_text(f, "cannot read a somalier pairs table")?,
        );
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

/// Load the roster first so even early I/O failures have a location.
fn request_roster(a: &Args) -> Result<Option<String>, Result<IdentityError, Refusal>> {
    let need = |o: bool, reason: &'static str| {
        if o {
            Ok(())
        } else {
            Err(Err(Refusal::new(reason)))
        }
    };
    need(a.genome_dir.is_some(), "--genome-dir is required")?;
    need(a.sample.is_some(), "--sample is required")?;
    need(a.role.is_some(), "--role is required")?;
    need(a.input.is_some(), "--input is required")?;
    a.roster
        .as_deref()
        .map(|r| read_text(r, "cannot read the roster"))
        .transpose()
        .map_err(Ok)
}

fn run(
    verb: &str,
    args: &[String],
    out: &mut dyn Write,
) -> Result<(), Result<IdentityError, Refusal>> {
    if verb == "cpsr-id" {
        let [name] = args else {
            return Err(Err(Refusal::new("cpsr-id takes one sample name")));
        };
        let _ = writeln!(out, "{}", evidence::cpsr_id(name));
        return Ok(());
    }
    if verb == "roster" {
        let [file] = args else {
            return Err(Err(Refusal::new("roster takes one file")));
        };
        let text = read_text(Path::new(file), "cannot read the roster").map_err(Ok)?;
        for name in evidence::roster(&text) {
            let _ = writeln!(out, "{name}");
        }
        return Ok(());
    }
    if verb == "anchor-role" {
        let (genome, sample) = match args {
            [g, gv, s, sv] if g == "--genome-dir" && s == "--sample" => (gv, sv),
            [s, sv, g, gv] if g == "--genome-dir" && s == "--sample" => (gv, sv),
            _ => {
                return Err(Err(Refusal::new(
                    "anchor-role takes --genome-dir DIR --sample S",
                )));
            }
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
            return Err(Err(Refusal::new("--input is required")));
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
            return Err(Err(Refusal::new("--input is required")));
        };
        // Every failure names the caller's row and column (--row,
        // --column), never the file.
        let at = crate::At {
            row: a.row,
            column: a.column.or(a.role),
        };
        let format = match a.role {
            Some(role) => header::of(&at, input, role, None),
            None => header::detect(input),
        }
        .map_err(|e| Ok(e.placed(&at)))?
        .0;
        let _ = writeln!(out, "format\t{}", Role::of_format(format).as_str());
        return Ok(());
    }
    if verb == "exact-sketch" {
        let a = parse(verb, args).map_err(Err)?;
        let (Some(input), Some(sites), Some(sketch), Some(prefix)) =
            (&a.input, &a.sites, &a.sketch, &a.prefix)
        else {
            return Err(Err(Refusal::new(
                "exact-sketch takes --input VCF --sites FILE --sketch FILE --prefix P",
            )));
        };
        // Every failure names the caller's row and column (--row,
        // --column), never the file.
        let at = crate::At {
            row: a.row,
            column: Some(a.column.unwrap_or(Role::Vcf)),
        };
        let not_exact = |e: IdentityError| match e {
            IdentityError::Failed(why) => Ok(IdentityError::NotExact {
                at: at.clone(),
                why,
            }),
            other => Ok(other.placed(&at)),
        };
        match header::detect(input) {
            Ok((header::Format::Vcf, ..)) => {}
            Ok(_) => {
                return Err(not_exact(IdentityError::Failed(Refusal::new(
                    "the file has reference blocks",
                ))));
            }
            Err(e) => return Err(not_exact(e)),
        }
        let n = exact::exact_sketch(input, sites, sketch, prefix).map_err(not_exact)?;
        let _ = writeln!(out, "zeroed\t{n}");
        return Ok(());
    }
    if verb == "compare" {
        let [file] = args else {
            return Err(Err(Refusal::new("compare takes one pairs table")));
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
    let roster = request_roster(&a)?;
    let at = crate::At::new(
        roster.as_deref(),
        a.sample.as_deref().expect("checked"),
        a.column.or(a.role),
    );
    let header_text = a
        .header
        .as_deref()
        .map(|h| read_text(h, "cannot read the header given with --header"))
        .transpose()
        .map_err(|e| Ok(e.placed(&at)))?;
    let run_id = a.run.clone().unwrap_or_default();
    let panel = active_panel(&a).map_err(|e| e.map(|failure| failure.placed(&at)))?;
    let req = Request {
        genome_dir: a.genome_dir.as_deref().expect("checked"),
        sample: a.sample.as_deref().expect("checked"),
        role: a.role.expect("checked"),
        input: a.input.as_deref().expect("checked"),
        cram_header: header_text.as_deref(),
        roster: roster.as_deref(),
        column: a.column,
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
            let p = bind::plan(&req).map_err(|e| Ok(e.placed(&req.at())))?;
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
                    Err(Refusal::new(
                        "--token is required: the token og identity plan printed",
                    ))
                })?,
                sketch: a.sketch.clone(),
                pairs: tables(&a.pairs).map_err(|e| Ok(e.placed(&at)))?,
            };
            let o = bind::bind(&req, &ev).map_err(|e| Ok(e.placed(&req.at())))?;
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
fn run_cohort(args: &[String], out: &mut dyn Write) -> Result<(), Result<IdentityError, Refusal>> {
    let (mode, rest) = match args.split_first() {
        Some((m, rest)) if m == "plan" || m == "decide" => (m.as_str(), rest),
        _ => return Err(Err(Refusal::new("cohort needs plan or decide"))),
    };
    let a = parse(&format!("cohort {mode}"), rest).map_err(Err)?;
    let (Some(genome), Some(roster)) = (&a.genome_dir, &a.roster) else {
        return Err(Err(Refusal::new("--genome-dir and --roster are required")));
    };
    let roster = evidence::roster(&read_text(roster, "cannot read the roster").map_err(Ok)?);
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
        return Err(Err(Refusal::new(
            "--token is required: the token og identity cohort plan printed",
        )));
    };
    // The records or the sites file changed since the plan: its pairs and
    // tables may describe other files.
    if *given != token {
        return Err(Ok(IdentityError::Failed(Refusal::new(
            "the identity records or the somalier sites file changed while the run's shared labels were being checked; nothing was settled. Run again.",
        ))));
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
    if args.len() == 1 && matches!(verb, "--help" | "-h") {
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
        let _ = writeln!(
            err,
            "{USAGE}og identity: error: {}",
            Refusal::new("unknown verb").argument(1)
        );
        return 2;
    }
    // A flag value may itself be a help word. Only a standalone help
    // option immediately after a command requests usage.
    let options = match &args[1..] {
        [mode, rest @ ..] if verb == "cohort" && matches!(mode.as_str(), "plan" | "decide") => rest,
        rest => rest,
    };
    if matches!(options, [flag] if matches!(flag.as_str(), "--help" | "-h")) {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    match run(verb, &args[1..], out) {
        Ok(()) => 0,
        Err(Ok(e)) => {
            let _ = writeln!(err, "ERROR: {e}");
            1
        }
        Err(Err(usage)) => {
            let _ = writeln!(err, "{USAGE}og identity {verb}: error: {usage}");
            2
        }
    }
}
