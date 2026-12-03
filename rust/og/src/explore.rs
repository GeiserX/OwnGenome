//! `og explore <verb>`: the 3D genome explorer (`rust/crates/og-explore`).
//!
//! `og explore build --root DIR --run RUN --assets DIR --cache-dir DIR < input.json > explore.json.gz`
//! `og explore seq --fasta REF_FASTA --region CHROM:START-END`: the uppercase
//! reference bases of a window (0-based start, exclusive end, at most 4096
//! bases), with no line break.
//!
//! Exit codes: 0 the answer is on stdout; 2 usage; 3 no explorer for this
//! run, or no reference (the reason on stderr); 1 an internal error.

use crate::map::options;
use og_explore::seq::{self, SeqError};
use og_explore::{BuildError, Request};
use std::io::{Read, Write};
use std::path::Path;
use std::process::ExitCode;

const USAGE: &str = "usage: og explore build --root DIR --run RUN --assets DIR --cache-dir DIR < input.json > explore.json.gz
       og explore seq --fasta REF_FASTA --region CHROM:START-END
";

fn usage(msg: &str) -> ExitCode {
    eprint!("{USAGE}");
    eprintln!("og explore: error: {msg}");
    ExitCode::from(2)
}

pub fn run(args: &[String], tree_hash: &str) -> ExitCode {
    match args.first().map(String::as_str) {
        Some("-h" | "--help") => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        Some("build") => build(&args[1..], tree_hash),
        Some("seq") => sequence(&args[1..]),
        Some(other) => usage(&format!("unknown verb '{other}'")),
        None => usage("the following arguments are required: verb"),
    }
}

fn out(verb: &str, bytes: &[u8]) -> ExitCode {
    let mut o = std::io::stdout().lock();
    match o.write_all(bytes).and_then(|()| o.flush()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("og explore {verb}: stdout: {e}");
            ExitCode::FAILURE
        }
    }
}

fn build(args: &[String], tree_hash: &str) -> ExitCode {
    let v = match options(args, &["--root", "--run", "--assets", "--cache-dir"], &[]) {
        Ok((v, _)) => v,
        Err(e) => return usage(&e),
    };
    let [root, run, assets, cache_dir] = <[Option<String>; 4]>::try_from(v)
        .expect("one value per option")
        .map(Option::unwrap_or_default);
    let mut stdin = Vec::new();
    if let Err(e) = std::io::stdin().lock().read_to_end(&mut stdin) {
        eprintln!("og explore build: stdin: {e}");
        return ExitCode::FAILURE;
    }
    let req = Request {
        root: Path::new(&root),
        run: &run,
        assets: Path::new(&assets),
        made_by: tree_hash,
        stdin: &stdin,
    };
    match og_explore::build_cached(&req, Path::new(&cache_dir)) {
        Ok(doc) => out("build", &doc),
        Err(BuildError::Usage(e)) => usage(&e),
        Err(BuildError::NoMap(e)) => {
            eprintln!("og explore build: {e}");
            ExitCode::from(3)
        }
        Err(BuildError::Internal(e)) => {
            eprintln!("og explore build: {e}");
            ExitCode::FAILURE
        }
    }
}

fn sequence(args: &[String]) -> ExitCode {
    let v = match options(args, &["--fasta", "--region"], &[]) {
        Ok((v, _)) => v,
        Err(e) => return usage(&e),
    };
    let [fasta, region] = <[Option<String>; 2]>::try_from(v)
        .expect("one value per option")
        .map(Option::unwrap_or_default);
    let w = match seq::parse_region(&region) {
        Ok(w) => w,
        Err(e) => return usage(&e.to_string()),
    };
    match seq::window(Path::new(&fasta), &w) {
        Ok(bases) => out("seq", bases.as_bytes()),
        Err(SeqError::Usage(e)) => usage(&e),
        Err(SeqError::NoReference(e)) => {
            eprintln!("og explore seq: {e}");
            ExitCode::from(3)
        }
    }
}
