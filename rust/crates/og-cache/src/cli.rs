//! `og cache`: the command line the step scripts and Nextflow call.

use crate::action::{Action, Hit, Kind, Sealed};
use crate::digest::{Memo, digest};
use std::io::Write;
use std::path::Path;
use std::sync::OnceLock;

pub const USAGE: &str = "usage: og cache hit|seal [--adopted] --step STEP --recipe N [--image REF]... [--og] [--param KEY=VALUE]...
         [--group NAME|-] [--in ROLE=PATH] [--in-opt ROLE=[PATH]] [--res ROLE=PATH] [--res-opt ROLE=[PATH]]
         [--require ROLE=PATH] [--hint ROLE=TEXT]... --out ROLE=PATH...
       og cache digest FILE...
       og cache id FILE...
hit: exit 0 when every output is the one these inputs make, 1 when the step must run.
seal: record the outputs; --adopted only when no output has a receipt yet (exit 1 when one has).
Exit 2: the step must not run (inputs that disagree, a required input with no receipt), with what to do.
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

fn build(args: &[String]) -> Result<(Action, bool), String> {
    let (mut step, mut recipe) = (None, None);
    let mut adopted = false;
    let mut group: Option<String> = None;
    let mut ops: Vec<(String, String)> = Vec::new();
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        if flag == "--adopted" {
            adopted = true;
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
            "--image" | "--param" | "--group" | "--in" | "--in-opt" | "--res" | "--res-opt"
            | "--require" | "--hint" | "--out" => ops.push((flag.clone(), v)),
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
    let mut act = Action::new(&step, &recipe)
        .memo(Memo::for_host())
        .genome_dir(genome.as_deref());
    let mut outs = 0;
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
            "--out" => {
                let (r, p) = role_value(flag, v)?;
                if p.is_empty() {
                    return Err(format!("--out {r}= names no file"));
                }
                outs += 1;
                act.output(r, Path::new(p))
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
    if outs == 0 {
        return Err("at least one --out is required".into());
    }
    Ok((act, adopted))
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
        Some("hit" | "seal") => {
            let (act, adopted) = match build(rest) {
                Ok(x) => x,
                Err(e) => return usage_error(err, &e),
            };
            if verb == Some("hit") {
                if adopted {
                    return usage_error(err, "--adopted is for seal");
                }
                match act.hit() {
                    Ok(Hit::Hit) => 0,
                    Ok(Hit::Miss(why)) => {
                        let _ = writeln!(err, "og cache: run: {why}");
                        1
                    }
                    Err(e) => {
                        let _ = writeln!(err, "{e}");
                        2
                    }
                }
            } else {
                match act.seal(adopted) {
                    Ok(Sealed::Sealed) => 0,
                    Ok(Sealed::NotAdopted(why)) => {
                        let _ = writeln!(err, "og cache: not adopted: {why}");
                        1
                    }
                    Err(e) => {
                        let _ = writeln!(err, "{e}");
                        2
                    }
                }
            }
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
        Some(other) => usage_error(err, &format!("unknown verb {other:?}")),
        None => 2,
    }
}
