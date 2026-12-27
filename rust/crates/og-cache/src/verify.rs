//! `og cache verify`: a Nextflow task's check that the bytes it reads are
//! the bytes `main.nf` digested at launch (docs/design/cache-keys.md,
//! "Operating assumptions", rule 3).
//!
//! Nextflow stages a file as a link, so a file replaced after the launch
//! digest is read through the link. At its start the task digests each
//! staged file and fails when one differs from its declared digest; then it
//! notes each file's stamp. At its end, `--unchanged` takes the stamps again
//! (on a file system without a real ctime, and for a folder, the digests)
//! and fails when any changed while the task ran. A failed task is never
//! cached, so the next `-resume` runs it on the file as it is then.

use crate::digest::{Memo, ctime_reliable, digest, is_sha256, sha256_hex, stamp};
use std::fs;
use std::path::Path;

/// The state file, in the task's work folder. Its first line holds the
/// number of files and the SHA-256 of the lines after it, one per file, so a
/// record that lost any of them is damaged, never shorter.
pub const STATE: &str = ".og-verify";

/// Why a check did not pass.
#[derive(Debug, PartialEq, Eq)]
pub enum Failed {
    /// Bad arguments.
    Usage(String),
    /// A staged file is not the one of the launch, or changed during the task.
    Changed(String),
}

/// The first line of the state file over `rows`.
fn head(rows: &str) -> String {
    let n = rows.lines().count();
    format!("og-verify-1\t{n}\t{}", sha256_hex(rows.as_bytes()))
}

fn changed(path: &str, why: &str) -> Failed {
    Failed::Changed(format!(
        "ERROR: {path} {why}, so this task may have read other bytes than its inputs name.\n  Run the pipeline again with -resume: this task runs again on the file as it is then."
    ))
}

/// Checks each `DIGEST FILE` pair and writes `state`, or with
/// `--unchanged` checks the files `state` lists.
pub fn cli(args: &[String], state: &Path) -> Result<(), Failed> {
    if args.first().map(String::as_str) == Some("--unchanged") {
        if args.len() > 1 {
            return Err(Failed::Usage("--unchanged takes no FILE".into()));
        }
        return unchanged(state);
    }
    if args.is_empty() || !args.len().is_multiple_of(2) {
        return Err(Failed::Usage("verify wants DIGEST FILE pairs".into()));
    }
    let memo = Memo::for_host();
    let mut lines = String::new();
    for pair in args.chunks(2) {
        let want = pair[0].strip_prefix("sha256:").unwrap_or(&pair[0]);
        if !is_sha256(want) {
            return Err(Failed::Usage(format!(
                "{:?} is not a SHA-256 digest",
                pair[0]
            )));
        }
        let file = &pair[1];
        let p = Path::new(file);
        let before = stamp(p).map_err(|e| changed(file, &format!("cannot be read ({e})")))?;
        let d = digest(p, memo.as_ref())
            .map_err(|e| changed(file, &format!("cannot be read ({e})")))?;
        if d.sha256 != want {
            return Err(changed(
                file,
                "is not the file the run digested when it started: it was replaced since",
            ));
        }
        lines.push_str(&format!("{want}\t{before}\t{file}\n"));
    }
    fs::write(state, format!("{}\n{lines}", head(&lines)))
        .map_err(|e| Failed::Changed(format!("ERROR: cannot write {}: {e}", state.display())))
}

fn unchanged(state: &Path) -> Result<(), Failed> {
    let text = fs::read_to_string(state).map_err(|e| {
        Failed::Changed(format!(
            "ERROR: cannot read {} ({e}): og cache verify did not run at the start of this task.",
            state.display()
        ))
    })?;
    let damaged = || {
        Failed::Changed(format!(
            "ERROR: {} is damaged, so nothing shows that this task's inputs stayed the same.\n  Run the pipeline again with -resume: this task runs again.",
            state.display()
        ))
    };
    let rows = match text.split_once('\n') {
        Some((first, rows)) if !rows.is_empty() && first == head(rows) => rows,
        _ => return Err(damaged()),
    };
    for line in rows.lines() {
        let mut it = line.splitn(3, '\t');
        let (Some(want), Some(was), Some(file)) = (it.next(), it.next(), it.next()) else {
            return Err(damaged());
        };
        let p = Path::new(file);
        let now = stamp(p).map_err(|e| changed(file, &format!("cannot be read ({e})")))?;
        if now != was {
            return Err(changed(file, "changed while this task ran"));
        }
        // A folder's stamp misses a change inside it, and a file system
        // without a real ctime may keep a stamp across a write: read again.
        if (p.is_dir() || !ctime_reliable(p))
            && digest(p, None).map(|d| d.sha256).ok().as_deref() != Some(want)
        {
            return Err(changed(file, "changed while this task ran"));
        }
    }
    Ok(())
}
