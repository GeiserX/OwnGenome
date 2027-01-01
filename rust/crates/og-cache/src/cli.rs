//! `og cache`: the command line the step scripts and Nextflow call.

use crate::action::{Action, Hit, Kind, Sealed};
use crate::digest::{Memo, digest};
use std::io::Write;
use std::path::Path;
use std::sync::OnceLock;

pub const USAGE: &str = "usage: og cache hit|token|seal [--token KEY] [--adopted] [--continues PATH] [--presence] --step STEP --recipe N [--image REF]... [--og] [--param KEY=VALUE]...
         [--group NAME|-] [--in ROLE=PATH] [--in-opt ROLE=[PATH]] [--res ROLE=PATH] [--res-opt ROLE=[PATH]]
         [--require ROLE=PATH --producer ROLE=STEP:OUTPUT:NUMBER:RECIPE] [--hint ROLE=TEXT]... --out ROLE=PATH... [--out-opt ROLE=PATH]...
         [--stage NAME] [--notes DIR] [--mark ROLE]
       og cache prepare-upgrade
       og cache recipe --recipe N [--image REF]... [--og]
       og cache digest FILE...
       og cache id FILE...
       og cache memo FILE
       og cache sealed FILE...
       og cache verify DIGEST FILE [DIGEST FILE]...
       og cache verify --unchanged
hit: exit 0 when every output is the one these inputs make, 1 when the step must run; either way it
     prints the token of the inputs as they are now (each file, each index beside it and each declared
     absence, with its bytes and its receipt), and on a hit of legacy outputs
     (adopted, or made from a legacy input) a second line, legacy.
token: print hit's token alone, exit 0; a step takes it before it reads anything. It needs no --out: a run
     may only bind what a later part of the step reads. --presence adds one
     line per declared file and per index beside one (ROLE#LABEL), \"present ROLE\" or \"absent ROLE\", as
     the token saw them, plus an extra \"empty ROLE\" line for each zero-byte file.
     A required input that is absent is printed absent by token; hit and seal refuse it (exit 2).
     --out-opt: an output the run may leave unwritten; a hit needs it there exactly when the seal recorded it.
     --stage NAME creates new folders and binds them to this token. Use the same NAME for seal.
prepare-upgrade: record assets from the old PGP_ROOT before replacing the checkout.
seal: record the outputs; --token is the token printed before the tool ran, and seal refuses when an
     input's bytes or receipt changed since. --stage NAME (required unless --adopted): the tool wrote each
     output into the folder NAME beside its path; seal publishes each one there by a rename, with
     whatever else the tool wrote in that folder, withdraws an output the run did not write with its receipt,
     and removes the folders (exit 2 when a --out is missing, after withdrawing every output). Before that it
     removes the old indexes of each output, but not one that may be of another file. It refuses a symbolic
     link there (exit 2), except one inside a staged folder that is relative and never leaves that folder.
     --adopted only when no output has a receipt yet (exit 1 when one has). It reads the outputs
     in place. Custom resources outside GENOME_DIR and OG_DOWNLOADS lack upgrade evidence, so old outputs
     need a fresh run. Exit 3: no input is known to have changed, but
     nothing says what one was when the old outputs were made (a file that ships with OwnGenome and is the
     one of an earlier release, a folder that keeps no upgrade record, or a file that is gone from a folder
     og could not read at the upgrade). Nothing is recorded, and a hit still says run;
     only the step's own check from before receipts can keep such outputs, as unknown.
     --continues: the run resumes the workspace PATH, sealed with the same key; hit, token and seal read
     it with the inputs, so a workspace replaced after the token stops the seal, and the outputs are
     legacy when it or an input is (exit 2 when it has no such receipt). A run resumes one workspace:
     a second --continues is an error.
--notes DIR: for hit and token. DIR is a private folder one run of a step made for itself. A digest the run
     took is noted there with the file's path, size and times, and used again while those are the same, on
     any disk. A call without it reads every file (or asks the host's memo), so a step ends its run with one.
     seal takes no notes: a receipt always rests on that full look.
     --mark ROLE: for hit and token, by a step that only wants to skip. ROLE is an --in or --in-opt that is a
     BAM or CRAM. Where og keeps no memo, the receipt holds its mark: size, time, first and last MiB, taken with the
     seal's full read. While the mark is the same the file is not read, and the answer says so: token prints a line
     \"marked ROLE\" and hit exits 4, not 0, with the same line. Another mark, or none, reads the file.
     A seal refuses a token with a marked line: a step that has to run takes one without --mark first.
recipe: print the recipe hash of a step, for a reader's --producer.
memo: exit 0 when og keeps the digest of FILE from run to run, 1 when each check reads it whole.
sealed: exit 0 when each FILE has a whole receipt that records the bytes it has now, 1 when one has no receipt,
     a damaged one or other bytes. It says that a step wrote FILE, not that its inputs are still the same.
verify: at the start of a task, check each staged FILE has DIGEST (from og cache digest at launch) and
     note what each is now in .og-verify; with --unchanged, at its end, check none changed since.
Exit 2: the step must not run (inputs that disagree, a prerequisite with no receipt or legacy evidence), with what to do.
     Also for an output with .. in its path (only GENOME_DIR may have it) or no name of its own, one that holds
     a staging folder, another output or an input, and two outputs that are one file.
";

static OG_ID: OnceLock<String> = OnceLock::new();

/// og's identity (its tree hash), for steps whose output og computes
/// (`--og`). The og binary sets it before it calls [`cli`].
pub fn set_og_id(id: &str) {
    let _ = OG_ID.set(id.to_owned());
}

fn is_role(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_' || b == b'-')
}

fn role_value<'a>(flag: &str, v: &'a str) -> Result<(&'a str, &'a str), String> {
    match v.split_once('=') {
        Some((r, p)) if is_role(r) => Ok((r, p)),
        _ => Err(format!(
            "{flag} wants ROLE=VALUE with a role of a-z, 0-9, _ and -: {v:?}"
        )),
    }
}

/// `STEP:OUTPUT:NUMBER:RECIPE`, split from the right so a step name may
/// hold a colon.
fn producer(v: &str) -> Result<(&str, &str, u64, &str), String> {
    let bad = || format!("--producer wants ROLE=STEP:OUTPUT:NUMBER:RECIPE: {v:?}");
    let mut it = v.rsplitn(4, ':');
    let recipe = it.next().ok_or_else(bad)?;
    let number = it.next().ok_or_else(bad)?;
    let output = it.next().ok_or_else(bad)?;
    let step = it.next().ok_or_else(bad)?;
    let number: u64 = number
        .bytes()
        .all(|b| b.is_ascii_digit())
        .then(|| number.parse().ok())
        .flatten()
        .ok_or_else(bad)?;
    if step.is_empty() || !is_role(output) || !crate::digest::is_sha256(recipe) {
        return Err(bad());
    }
    Ok((step, output, number, recipe))
}

/// The flags of a run.
struct Built {
    act: Action,
    adopted: bool,
    token: Option<String>,
    presence: bool,
    stage: bool,
    notes: bool,
    mark: bool,
    /// How many outputs: a token needs none (a run that only binds what a
    /// later part reads), a hit and a seal at least one.
    outs: usize,
}

fn build(args: &[String]) -> Result<Built, String> {
    let (mut step, mut recipe) = (None, None);
    let mut adopted = false;
    let mut presence = false;
    let mut token = None;
    let mut continues: Option<String> = None;
    let mut group: Option<String> = None;
    let mut stage: Option<String> = None;
    let mut notes: Option<String> = None;
    let mut mark: Option<String> = None;
    let mut ops: Vec<(String, String)> = Vec::new();
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        if flag == "--adopted" {
            adopted = true;
            continue;
        }
        if flag == "--presence" {
            presence = true;
            continue;
        }
        if flag == "--og" {
            ops.push((flag.clone(), String::new()));
            continue;
        }
        let v = it
            .next()
            .ok_or_else(|| format!("{flag} needs a value"))?
            .clone();
        match flag.as_str() {
            "--step" => step = Some(v),
            "--recipe" => recipe = Some(v),
            "--token" => token = Some(v),
            "--stage" => {
                if !crate::stage::valid(&v) {
                    return Err("--stage wants a folder name".into());
                }
                stage = Some(v);
            }
            "--notes" => {
                if v.is_empty() {
                    return Err("--notes names no folder".into());
                }
                notes = Some(v);
            }
            "--mark" => {
                if mark.is_some() {
                    return Err("--mark is given twice: a run has one alignment".into());
                }
                mark = Some(v);
            }
            "--continues" => {
                if continues.is_some() {
                    return Err("--continues is given twice: a run resumes one workspace".into());
                }
                continues = Some(v);
            }
            "--image" | "--param" | "--group" | "--in" | "--in-opt" | "--res" | "--res-opt"
            | "--require" | "--producer" | "--hint" | "--out" | "--out-opt" => {
                ops.push((flag.clone(), v))
            }
            other => return Err(format!("unknown option {other}")),
        }
    }
    let step = step.ok_or("--step is required")?;
    let recipe = recipe.ok_or("--recipe is required")?;
    if !recipe.bytes().all(|b| b.is_ascii_digit()) || recipe.is_empty() {
        return Err(format!(
            "--recipe wants the step's CACHE_RECIPE number: {recipe:?}"
        ));
    }
    let genome = std::env::var_os("GENOME_DIR")
        .filter(|g| !g.is_empty())
        .map(std::path::PathBuf::from);
    let downloads = std::env::var_os("OG_DOWNLOADS")
        .filter(|g| !g.is_empty())
        .map(std::path::PathBuf::from);
    let host = Memo::for_host();
    let memo = match &notes {
        Some(d) => Some(Memo::with_notes(host, Path::new(d))),
        None => host,
    };
    let mut act = Action::new(&step, &recipe)
        .memo(memo)
        .genome_dir(genome.as_deref())
        .downloads_dir(downloads.as_deref())
        .continues(continues.as_deref().map(Path::new))
        .stage(stage.as_deref());
    let mut outs = 0;
    let mut params = std::collections::BTreeMap::new();
    for (flag, v) in &ops {
        act = match flag.as_str() {
            "--og" => {
                let id = OG_ID
                    .get()
                    .ok_or("--og: this og does not know its identity")?;
                act.og(id)
            }
            "--image" => act.image(v),
            "--param" => {
                let (k, val) = role_value(flag, v)?;
                if params.insert(k, val).is_some_and(|had| had != val) {
                    return Err(format!("--param {k} is given twice with two values"));
                }
                act.param(k, val)
            }
            "--group" => {
                group = match v.as_str() {
                    "-" => None,
                    g if is_role(g) => Some(g.to_owned()),
                    g => return Err(format!("--group wants a-z, 0-9, _ and -, or -: {g:?}")),
                };
                act
            }
            "--hint" => {
                let (r, text) = role_value(flag, v)?;
                act.hint(r, text)
            }
            "--producer" => {
                let (r, spec) = role_value(flag, v)?;
                let (s, o, n, h) = producer(spec)?;
                act.producer(r, s, o, n, h)
            }
            "--out" | "--out-opt" => {
                let (r, p) = role_value(flag, v)?;
                if p.is_empty() {
                    return Err(format!("{flag} {r}= names no file"));
                }
                outs += 1;
                if flag == "--out" {
                    act.output(r, Path::new(p))
                } else {
                    act.output_opt(r, Path::new(p))
                }
            }
            _ => {
                let (r, p) = role_value(flag, v)?;
                let (kind, optional) = match flag.as_str() {
                    "--in" => (Kind::Input, false),
                    "--in-opt" => (Kind::Input, true),
                    "--res" => (Kind::Resource, false),
                    "--res-opt" => (Kind::Resource, true),
                    _ => (Kind::Require, false),
                };
                if p.is_empty() && !optional {
                    return Err(format!("{flag} {r}= names no file"));
                }
                let path = (!p.is_empty()).then(|| Path::new(p));
                act.input(kind, r, group.as_deref(), path, optional)
            }
        };
    }
    if let Some(m) = &mark
        && !act.declares_input(m)
    {
        return Err(format!("--mark {m}: the run has no --in or --in-opt {m}"));
    }
    Ok(Built {
        act: act.mark(mark.as_deref()),
        adopted,
        token,
        presence,
        stage: stage.is_some(),
        notes: notes.is_some(),
        mark: mark.is_some(),
        outs,
    })
}

/// `og cache recipe`: the recipe hash of a step.
fn recipe(args: &[String]) -> Result<String, String> {
    let (mut number, mut images, mut og) = (None, Vec::new(), None);
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--og" => {
                og = Some(
                    OG_ID
                        .get()
                        .ok_or("--og: this og does not know its identity")?
                        .clone(),
                );
            }
            "--recipe" | "--image" => {
                let v = it.next().ok_or_else(|| format!("{flag} needs a value"))?;
                if flag == "--recipe" {
                    number = Some(v.clone());
                } else {
                    images.push(v.clone());
                }
            }
            other => return Err(format!("unknown option {other}")),
        }
    }
    let number = number.ok_or("--recipe is required")?;
    let n: u64 = number
        .bytes()
        .all(|b| b.is_ascii_digit())
        .then(|| number.parse().ok())
        .flatten()
        .ok_or_else(|| format!("--recipe wants the step's CACHE_RECIPE number: {number:?}"))?;
    Ok(crate::receipt::recipe_hash(n, &images, og.as_deref()))
}

fn usage_error(err: &mut dyn Write, msg: &str) -> u8 {
    let _ = write!(err, "{USAGE}");
    let _ = writeln!(err, "og cache: error: {msg}");
    2
}

/// `og cache ARGS`; returns the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let verb = args.first().map(String::as_str);
    let rest = args.get(1..).unwrap_or(&[]);
    if verb.is_none() {
        return usage_error(err, "a verb is required");
    }
    if matches!(verb, Some("-h" | "--help")) || rest.iter().any(|a| a == "-h" || a == "--help") {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    match verb {
        Some("prepare-upgrade") => {
            let path = |key| {
                std::env::var_os(key)
                    .filter(|s| !s.is_empty())
                    .map(std::path::PathBuf::from)
            };
            let (Some(genome), Some(root)) = (path("GENOME_DIR"), path("PGP_ROOT")) else {
                return usage_error(err, "prepare-upgrade needs GENOME_DIR and the old PGP_ROOT");
            };
            if !rest.is_empty() {
                return usage_error(err, "prepare-upgrade takes no arguments");
            }
            match crate::upgrade::prepare_upgrade(
                &genome,
                path("OG_DOWNLOADS").as_deref(),
                &root.join("assets"),
            ) {
                Ok(()) => 0,
                Err(e) => {
                    let _ = writeln!(err, "{e}");
                    2
                }
            }
        }
        Some("recipe") => match recipe(rest) {
            Ok(h) => {
                if writeln!(out, "{h}").is_err() {
                    return 1;
                }
                0
            }
            Err(e) => usage_error(err, &e),
        },
        Some("hit" | "token" | "seal") => {
            let Built {
                act,
                adopted,
                token,
                presence,
                stage,
                notes,
                mark,
                outs,
            } = match build(rest) {
                Ok(x) => x,
                Err(e) => return usage_error(err, &e),
            };
            if verb != Some("token") && outs == 0 {
                return usage_error(err, "at least one --out is required");
            }
            if verb != Some("seal") && (adopted || token.is_some()) {
                return usage_error(err, "--adopted and --token are for seal");
            }
            if verb == Some("hit") && stage {
                return usage_error(err, "--stage is for seal and token");
            }
            if notes && verb == Some("seal") {
                return usage_error(
                    err,
                    "--notes is for hit and token: seal reads every input again",
                );
            }
            if mark && verb == Some("seal") {
                return usage_error(
                    err,
                    "--mark is for hit and token: seal reads every input again",
                );
            }
            if presence && verb != Some("token") {
                return usage_error(err, "--presence is for token");
            }
            if verb == Some("token") {
                return match act.token_listing(presence) {
                    Ok(text) => {
                        if out.write_all(text.as_bytes()).is_err() {
                            return 2;
                        }
                        0
                    }
                    Err(e) => {
                        let _ = writeln!(err, "{e}");
                        2
                    }
                };
            }
            if verb == Some("hit") {
                match act.skip() {
                    Ok((hit, key, legacy, marked)) => {
                        if writeln!(out, "{key}").is_err() {
                            return 2;
                        }
                        match hit {
                            Hit::Hit => {
                                if legacy && writeln!(out, "legacy").is_err() {
                                    return 2;
                                }
                                for role in &marked {
                                    if writeln!(out, "marked {role}").is_err() {
                                        return 2;
                                    }
                                }
                                if marked.is_empty() { 0 } else { 4 }
                            }
                            Hit::Miss(why) => {
                                let _ = writeln!(err, "og cache: run: {why}");
                                1
                            }
                        }
                    }
                    Err(e) => {
                        let _ = writeln!(err, "{e}");
                        2
                    }
                }
            } else {
                let Some(token) = token else {
                    return usage_error(err, "seal needs --token, taken before the tool ran");
                };
                if !adopted && !stage {
                    return usage_error(
                        err,
                        "seal needs --stage: it publishes only what the tool wrote into the staging folder",
                    );
                }
                match act.seal(&token, adopted) {
                    Ok(Sealed::Sealed) => 0,
                    Ok(Sealed::NotAdopted(why)) => {
                        let _ = writeln!(err, "og cache: not adopted: {why}");
                        1
                    }
                    Ok(Sealed::Unknown(why)) => {
                        let _ = writeln!(err, "og cache: inputs unknown, nothing recorded: {why}");
                        3
                    }
                    Err(e) => {
                        let _ = writeln!(err, "{e}");
                        2
                    }
                }
            }
        }
        Some("memo") => match rest {
            [file] => u8::from(!Memo::for_host().is_some_and(|m| m.keeps(Path::new(file)))),
            _ => usage_error(err, "memo wants one FILE"),
        },
        Some("sealed") => {
            if rest.is_empty() {
                return usage_error(err, "sealed needs a FILE");
            }
            let memo = Memo::for_host();
            for f in rest {
                match crate::action::identify(Path::new(f), memo.as_ref()) {
                    Ok((_, Some(_))) => {}
                    Ok((_, None)) => return 1,
                    Err(e) => {
                        let _ = writeln!(err, "og cache: {f}: {e}");
                        return 2;
                    }
                }
            }
            0
        }
        Some(v @ ("digest" | "id")) => {
            if rest.is_empty() {
                return usage_error(err, &format!("{v} needs a FILE"));
            }
            let memo = Memo::for_host();
            for f in rest {
                let p = Path::new(f);
                let line = if v == "digest" {
                    digest(p, memo.as_ref()).map(|d| format!("{}\t{}\t{f}", d.sha256, d.size))
                } else {
                    crate::action::identify(p, memo.as_ref()).map(|(id, _)| format!("{id}\t{f}"))
                };
                match line {
                    Ok(l) => {
                        if writeln!(out, "{l}").is_err() {
                            return 1;
                        }
                    }
                    Err(e) => {
                        let _ = writeln!(err, "og cache: {f}: {e}");
                        return 2;
                    }
                }
            }
            0
        }
        Some("verify") => match crate::verify::cli(rest, Path::new(crate::verify::STATE)) {
            Ok(()) => 0,
            Err(crate::verify::Failed::Usage(e)) => usage_error(err, &e),
            Err(crate::verify::Failed::Changed(e)) => {
                let _ = writeln!(err, "{e}");
                2
            }
        },
        Some(other) => usage_error(err, &format!("unknown verb {other:?}")),
        None => 2,
    }
}
