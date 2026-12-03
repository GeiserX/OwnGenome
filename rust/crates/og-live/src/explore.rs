//! The 3D genome explorer's files on the live site.
//!
//! ```text
//! GET /runs/<run>/explore.html        the explorer page, from assets/live/explore.html
//! GET /runs/<run>/explore.json        `og explore build` of a person's run: stdin is
//!                                     {"results": the body /runs/<run>/results.json sends,
//!                                     "summary": the summary the site serves}, the answer is
//!                                     og's stdout (gzip). With `?snapshot=<hash>` (the page's
//!                                     snapshot.json ETag) the results and the summary are that
//!                                     snapshot's, as for map.json, and a snapshot that changed
//!                                     is 409. A summary the site does not serve is sent as
//!                                     null, which og reads as none
//! GET /map/seq/<chrom>/<start>-<end>.txt
//!                                     `og explore seq` of the site's reference genome
//!                                     (`viewer_fasta`): the uppercase bases of the window,
//!                                     0-based start, exclusive end, at most 4096 bases
//! ```
//!
//! As with the map ([`crate::map`]), og builds each answer and the site
//! sends og's bytes with its own headers: og's exit 0 is 200; 3 (no explorer
//! for this run, no such stretch of the reference) is 404 with og's reason;
//! 127 (og cannot run here) is 503; anything else is 500, with og's first
//! stderr line on the server's stderr. A site started without a reference
//! answers every window 404 with that reason. Each request writes one
//! access-log row `explore`, with the run (or `-`) and the section `-`,
//! `page` or `seq`, never a finding, a gene or a chromosome.

use crate::map::{Ended, OG_SECONDS, run_og};
use crate::server::Req;
use crate::state::dumps;
use crate::static_files as sf;
use pycompat::json::Value;
use std::io;
use std::time::Duration;

/// The most bases one window holds (`og_explore::seq::MAX`).
const MAX: u64 = 4096;

const GZIP: &str = "application/gzip";
const TEXT: &str = "text/plain; charset=utf-8";
/// The answer when og cannot run on this host.
pub const NO_OG: &str = "The explorer needs og on this host: run scripts/setup.sh --og\n";
/// The answer when og failed.
pub const FAILED: &str = "The explorer could not be built: the server's log says why.\n";
/// The answer while the site has no results to build from.
pub const NO_RESULTS: &str = "The explorer needs the results, which og live serve does not serve yet: the report still works.\n";
/// The answer for a window while the site has no reference genome.
pub const NO_REFERENCE: &str =
    "The site has no reference genome: start it with --viewer-fasta to show the bases.\n";

/// Runs og with `args` and `stdin` and sends its answer as `ctype`; one
/// access-log row.
fn relay(
    req: &mut Req<'_>,
    args: &[String],
    stdin: &[u8],
    (run, section): (&str, &str),
    ctype: &str,
) -> io::Result<()> {
    let og = req.live.cfg.og.clone();
    let (ended, out, err) = run_og(&og, args, stdin, Duration::from_secs(OG_SECONDS));
    let verb = args.get(1).map_or("", String::as_str);
    let (code, ctype, body): (u16, &str, Vec<u8>) = match ended {
        Ended::Code(0) => (200, ctype, out),
        Ended::Code(3) => (404, TEXT, format!("{err}\n").into_bytes()),
        Ended::Code(127) | Ended::Missing => {
            if !err.is_empty() {
                eprintln!("og live serve: og explore {verb} unavailable: {err}");
            }
            (503, TEXT, NO_OG.into())
        }
        other => {
            let why = match other {
                Ended::Code(c) => c.to_string(),
                Ended::Timeout => "timeout".into(),
                Ended::Other(w) => w,
                Ended::Missing => unreachable!("answered above"),
            };
            eprintln!("og live serve: og explore {verb} failed ({why}): {err}");
            (500, TEXT, FAILED.into())
        }
    };
    req.log("explore", run, section, code);
    req.send_body(code, ctype, body)
}

/// `GET /runs/<run>/explore.json`: og explore build of a person's run.
pub fn build(req: &mut Req<'_>, name: &str) -> io::Result<()> {
    let live = req.live;
    let Some(run) = live.run(name).filter(|r| !r.is_family()) else {
        req.log("explore", name, "-", 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    let Some(fns) = live.cfg.results else {
        req.log("explore", &run.name, "-", 503);
        return req.send_body(503, TEXT, NO_RESULTS);
    };
    // The results the page gated on: its snapshot's, as map.json takes them,
    // with the summary that snapshot was built from, never one read again
    // after it (a publication in between would mix the two).
    let body = if let Some(hash) = sf::query_value(&req.query, "snapshot") {
        match crate::snapshot::Snapshot::read(live, &run) {
            Ok(snapshot) if snapshot.hash == hash => Ok((snapshot.results, snapshot.summary)),
            Ok(_) => {
                req.log("explore", &run.name, "-", 409);
                return req.send_body(
                    409,
                    TEXT,
                    "The report changed. Reload it for the new explorer.\n",
                );
            }
            Err(e) => Err(e),
        }
    } else {
        // The summary the site serves: the published one, or what the folder
        // holds, filtered by the person's secondary-findings choice.
        crate::plugins::results_body(live, &run, &fns).map(|b| {
            let d = run.folder(&live.root);
            let (st, _) = live.base_state(&run);
            (b, live.summary(&run.name, &d, &st).map(|s| (*s).clone()))
        })
    };
    let (body, summary) = match body {
        Ok(b) => b,
        Err(e) => {
            eprintln!(
                "og live serve: results of {} not built for the explorer: {e}",
                run.name
            );
            req.log("explore", &run.name, "-", 500);
            return req.send_body(500, TEXT, FAILED);
        }
    };
    // An explicit null summary: og reads none, not the folder's.
    let mut o = indexmap::IndexMap::new();
    o.insert("results".to_owned(), body);
    o.insert("summary".to_owned(), summary.unwrap_or(Value::Null));
    let stdin = dumps(&Value::Object(o));
    let cache = live.cfg.state_dir.join("explore");
    let args: Vec<String> = [
        "explore",
        "build",
        "--root",
        &live.root.to_string_lossy(),
        "--run",
        &run.name,
        "--assets",
        &live.cfg.repo_assets.to_string_lossy(),
        "--cache-dir",
        &cache.to_string_lossy(),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    relay(req, &args, stdin.as_bytes(), (&run.name, "-"), GZIP)
}

/// `chrom/start-end` of a window path, when it is one: a chromosome of the
/// map or chrM, whole numbers of at most 12 digits, end after start, at
/// most 4096 bases.
pub fn valid_window(tail: &str) -> Option<(&str, u64, u64)> {
    let (chrom, span) = tail.split_once('/')?;
    let c = chrom.strip_prefix("chr")?;
    let ok_chrom = matches!(c, "X" | "Y" | "M")
        || c.parse::<u8>()
            .is_ok_and(|n| (1..=22).contains(&n) && !c.starts_with('0'));
    let (a, b) = span.split_once('-')?;
    let num = |x: &str| {
        (!x.is_empty() && x.len() <= 12 && x.bytes().all(|d| d.is_ascii_digit()))
            .then(|| x.parse::<u64>().ok())
            .flatten()
    };
    let (s, e) = (num(a)?, num(b)?);
    (ok_chrom && e > s && e - s <= MAX).then_some((chrom, s, e))
}

/// `GET /map/seq/<chrom>/<start>-<end>.txt`: a window of the reference.
pub fn seq(req: &mut Req<'_>, chrom: &str, s: u64, e: u64) -> io::Result<()> {
    let Some(fasta) = req.live.cfg.viewer_fasta.clone() else {
        req.log("explore", "-", "seq", 404);
        return req.send_body(404, TEXT, NO_REFERENCE);
    };
    let args: Vec<String> = vec![
        "explore".into(),
        "seq".into(),
        "--fasta".into(),
        fasta.to_string_lossy().into_owned(),
        "--region".into(),
        format!("{chrom}:{s}-{e}"),
    ];
    relay(req, &args, b"", ("-", "seq"), TEXT)
}

/// `GET /runs/<run>/explore.html`: the explorer page of a person's run.
pub fn page(req: &mut Req<'_>, name: &str) -> io::Result<()> {
    let live = req.live;
    let Some(run) = live.run(name).filter(|r| !r.is_family()) else {
        req.log("explore", name, "page", 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    match sf::explore_page(&live.cfg.assets, &run.name) {
        Ok(p) => {
            req.log("explore", &run.name, "page", 200);
            req.send_body(200, "text/html; charset=utf-8", p)
        }
        Err(_) => {
            req.log("explore", &run.name, "page", 500);
            req.deny(500, None)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows() {
        assert_eq!(
            valid_window("chr2/233754624-233758720"),
            Some(("chr2", 233_754_624, 233_758_720))
        );
        assert_eq!(valid_window("chrM/0-4096"), Some(("chrM", 0, 4096)));
        assert_eq!(valid_window("chrX/5-6"), Some(("chrX", 5, 6)));
        for bad in [
            "chr2/5-5",
            "chr2/9-3",
            "chr2/0-4097",
            "chr23/0-10",
            "chr0/0-10",
            "chr02/0-10",
            "2/0-10",
            "chrUn/0-10",
            "chr2/a-10",
            "chr2/0-10/x",
            "chr2/-1-10",
            "chr2/0-1234567890123",
            "chr2",
        ] {
            assert_eq!(valid_window(bad), None, "{bad}");
        }
    }
}
