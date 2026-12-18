//! `og setup prune`: delete the raw downloads setup keeps.
//!
//! Setup keeps every raw download in the downloads folder (`OG_DOWNLOADS`,
//! or `$GENOME_DIR/downloads`), so a rerun, a second install or another use
//! of the same data does not download it again. Prune removes them on
//! request: the files of the table's rows under `downloads/` (and their
//! `.part` and saved `.checksum`), all of them or the rows named. It never removes a file a step
//! reads (a row stored elsewhere in `GENOME_DIR`), and leaves any other file
//! in the downloads folder alone.
//!
//! Without `--dry-run` it lists the files first, then asks on a terminal,
//! and with no terminal deletes only with `--yes`. Setup's own deletes under
//! `SETUP_KEEP_DOWNLOADS=false` do not come here (`install::keep`).

use crate::fetch::{Ctx, Source, Sources, flag, root_of, take};
use crate::plan::human;
use std::fs;
use std::io::ErrorKind;
use std::io::{BufRead, IsTerminal, Write};
use std::path::{Path, PathBuf};

/// True when the folder that holds FILE resolves inside DL (the resolved
/// downloads folder). The leaf itself is not followed: a symlink there is
/// unlinked, never its target.
fn inside(file: &Path, dl: &Path) -> bool {
    file.parent()
        .and_then(|d| d.canonicalize().ok())
        .is_some_and(|d| d.starts_with(dl))
}

/// The rows prune works on: every download of the table, or the IDS named,
/// each of which must be a download (a row stored where a step reads it is
/// refused).
pub fn rows<'a>(s: &'a Sources, ids: &[String]) -> Result<Vec<&'a Source>, String> {
    if ids.is_empty() {
        return Ok(s.rows.values().filter(|r| r.is_download()).collect());
    }
    let mut v = vec![];
    for id in ids {
        let r = s.get(id)?;
        if !r.is_download() {
            return Err(format!(
                "ERROR: {id} is stored at {}, where a step reads it; prune removes only the downloads folder",
                r.path
            ));
        }
        v.push(r);
    }
    Ok(v)
}

/// The files prune would remove for ROWS: each existing download, its
/// `.part` and its saved `.checksum`, with its size.
pub fn targets(ctx: &Ctx, rows: &[&Source]) -> Result<Vec<(PathBuf, u64)>, String> {
    let mut out = vec![];
    let dl = ctx.downloads()?;
    let dl = match dl.canonicalize() {
        Ok(d) => d,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(out),
        Err(e) => return Err(format!("ERROR: cannot read {}: {e}", dl.display())),
    };
    let outside = |c: &Path| {
        format!(
            "ERROR: {} resolves outside the downloads folder {}; nothing was removed",
            c.display(),
            dl.display()
        )
    };
    for r in rows {
        let parts: Vec<Option<&str>> = if r.parts.is_empty() {
            vec![None]
        } else {
            r.parts.iter().map(|p| Some(p.as_str())).collect()
        };
        for p in parts {
            let f = ctx.path(r, p)?;
            if r.path.ends_with('/') {
                // A folder row: the files in it.
                let entries = match fs::read_dir(&f) {
                    Ok(x) => x,
                    Err(e) if e.kind() == ErrorKind::NotFound => continue,
                    Err(e) => return Err(format!("ERROR: cannot read {}: {e}", f.display())),
                };
                for e in entries {
                    let e = e.map_err(|e| format!("ERROR: cannot read {}: {e}", f.display()))?;
                    let m = e
                        .metadata()
                        .map_err(|x| format!("ERROR: cannot read {}: {x}", e.path().display()))?;
                    if m.is_file() {
                        if !inside(&e.path(), &dl) {
                            return Err(outside(&e.path()));
                        }
                        out.push((e.path(), m.len()));
                    }
                }
                continue;
            }
            for c in [
                f.clone(),
                PathBuf::from(format!("{}.part", f.display())),
                crate::fetch::saved_checksum_path(&f),
            ] {
                let m = match fs::symlink_metadata(&c) {
                    Ok(m) => m,
                    Err(e) if e.kind() == ErrorKind::NotFound => continue,
                    Err(e) => return Err(format!("ERROR: cannot read {}: {e}", c.display())),
                };
                if m.is_file() || m.file_type().is_symlink() {
                    if !inside(&c, &dl) {
                        return Err(outside(&c));
                    }
                    out.push((c, m.len()));
                }
            }
        }
    }
    let mut seen = std::collections::HashSet::new();
    out.retain(|(p, _)| seen.insert(p.clone()));
    Ok(out)
}

const USAGE: &str = "usage: og setup prune [ID...] [--dry-run] [--yes] [--root DIR]
";

const HELP: &str = "usage: og setup prune [ID...] [--dry-run] [--yes] [--root DIR]

Deletes the raw downloads that setup keeps in the downloads folder
(OG_DOWNLOADS, or GENOME_DIR/downloads): the download of every source, or
only of the sources named by ID. It deletes nothing else. The installed data
stays, and a rerun of setup does not download a file again while its install
is done. Setup downloads it again only when it must install that source
again (for example a new release in versions.env, setup.sh --refresh
clinvar, or installed data that is gone). That can take many hours.

Prune first lists each file it will delete and the total size. On a
terminal it then asks before it deletes. With no terminal it deletes
nothing unless --yes is given.

  --dry-run   only list the files and the total; delete nothing
  --yes       delete without asking (for a script or a run with no terminal)
  --root DIR  the OwnGenome checkout (default: the one this og is in)

Docs: https://geiserx.github.io/OwnGenome/00-reference-setup/#the-downloads-folder
";

/// How prune gets the go-ahead to delete.
pub enum Ask<'a> {
    /// `--yes`: delete without asking.
    Yes,
    /// A person at a terminal: ask, and read the answer from it.
    Terminal(&'a mut dyn BufRead),
    /// No terminal and no `--yes`: delete nothing.
    NoTerminal,
}

/// `og setup prune`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let stdin = std::io::stdin();
    let terminal = stdin.is_terminal();
    let mut input = stdin.lock();
    cli_with(
        args,
        terminal.then_some(&mut input as &mut dyn BufRead),
        out,
        err,
    )
}

/// [`cli`] with the terminal given: `None` when stdin is not a terminal.
pub fn cli_with(
    args: &[String],
    terminal: Option<&mut dyn BufRead>,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let mut a = args.to_vec();
    if a.iter().any(|x| x == "--help" || x == "-h") {
        let _ = write!(out, "{HELP}");
        return 0;
    }
    let dry = flag(&mut a, "--dry-run");
    let yes = flag(&mut a, "--yes");
    let root = match take(&mut a, "--root") {
        Ok(r) => r,
        Err(m) => {
            let _ = writeln!(err, "og setup prune: {m}");
            return 2;
        }
    };
    if a.iter().any(|x| x.starts_with('-')) {
        let _ = write!(err, "{USAGE}");
        return 2;
    }
    let ctx = match Ctx::from_env(&root_of(root.as_deref())) {
        Ok(c) => c,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return 1;
        }
    };
    let ask = match (yes, terminal) {
        (true, _) => Ask::Yes,
        (false, Some(t)) => Ask::Terminal(t),
        (false, None) => Ask::NoTerminal,
    };
    run(&ctx, &a, dry, ask, out, err)
}

/// Lists the downloads of IDS (all when empty) and, unless DRY, deletes
/// them once ASK allows it. Returns the exit code.
pub fn run(
    ctx: &Ctx,
    ids: &[String],
    dry: bool,
    ask: Ask,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let res = (|| -> Result<u8, String> {
        let s = Sources::read(&ctx.root)?;
        let rows = rows(&s, ids)?;
        let t = targets(ctx, &rows)?;
        let total: u64 = t.iter().map(|(_, n)| n).sum();
        let files = |n: usize| format!("{n} file{}", if n == 1 { "" } else { "s" });
        // The list first, with or without --dry-run.
        for (p, n) in &t {
            writeln!(out, "would remove {} ({})", p.display(), human(*n))
                .map_err(|e| e.to_string())?;
        }
        if dry || t.is_empty() {
            writeln!(out, "{}, would free {}.", files(t.len()), human(total))
                .map_err(|e| e.to_string())?;
            return Ok(0);
        }
        writeln!(out, "{}, {} to delete.", files(t.len()), human(total))
            .map_err(|e| e.to_string())?;
        out.flush().map_err(|e| e.to_string())?;
        match ask {
            Ask::Yes => {}
            Ask::NoTerminal => {
                writeln!(
                    err,
                    "og setup prune: there is no terminal to ask before it deletes. Nothing was removed. Run it on a terminal, or add --yes to delete without asking."
                )
                .map_err(|e| e.to_string())?;
                return Ok(1);
            }
            Ask::Terminal(input) => {
                write!(
                    err,
                    "Delete the {} listed ({})? The installed data stays. [y/N] ",
                    files(t.len()),
                    human(total)
                )
                .map_err(|e| e.to_string())?;
                err.flush().map_err(|e| e.to_string())?;
                let mut answer = String::new();
                input
                    .read_line(&mut answer)
                    .map_err(|e| format!("ERROR: cannot read the answer: {e}"))?;
                if !matches!(answer.trim().to_ascii_lowercase().as_str(), "y" | "yes") {
                    writeln!(err, "Nothing was removed.").map_err(|e| e.to_string())?;
                    return Ok(1);
                }
            }
        }
        let dl = ctx.downloads()?;
        let dl = dl
            .canonicalize()
            .map_err(|e| format!("ERROR: cannot read {}: {e}", dl.display()))?;
        for (p, _) in &t {
            if !inside(p, &dl) {
                return Err(format!(
                    "ERROR: {} resolves outside the downloads folder {}; nothing was removed",
                    p.display(),
                    dl.display()
                ));
            }
        }
        let mut freed = 0u64;
        for (p, n) in &t {
            fs::remove_file(p).map_err(|e| format!("ERROR: cannot remove {}: {e}", p.display()))?;
            writeln!(out, "removed {} ({})", p.display(), human(*n)).map_err(|e| e.to_string())?;
            freed += n;
        }
        writeln!(out, "{}, freed {}.", files(t.len()), human(freed)).map_err(|e| e.to_string())?;
        Ok(0)
    })();
    match res {
        Ok(code) => code,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            1
        }
    }
}
