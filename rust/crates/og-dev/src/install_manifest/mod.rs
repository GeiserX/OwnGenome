//! `og dev install-manifest`: what an install tree holds, file by file, and
//! the compare of two such lists. It is the check every slice of the Rust
//! port of `scripts/setup.sh` must pass: install one component with bash
//! and with og into two empty folders, and the two trees must hold the
//! same content (`tests/setup/ab.sh`).
//!
//! # The manifest
//!
//! `og dev install-manifest DIR [--exclude PATH]...` writes to stdout a
//! `#og-install-manifest 1` line, the column line
//! `path type size sha256 mode digests`, then one row per entry under DIR,
//! sorted by path bytes. `type` is `f` (a file: its size and sha256), `d`
//! (a folder), `l` (a symlink: `->` and its target in the sha256 column) or
//! `o` (anything else). `mode` is the permission bits in octal (`-` for a
//! symlink). Paths are relative to DIR, so trees at two places have equal
//! manifests. Left out: the folder `downloads` at the top (raw downloads,
//! kept or not by choice) and each `--exclude` path with all under it. A
//! file whose name ends in `.log` (a tool log, with times and hosts in it)
//! is listed for its presence only unless it is Locityper's `build.log`.
//! Presence-only rows are `f`, then `-` for size, sha256, mode and digests.
//! In a name, a tab, a newline, a carriage return, a backslash, any other
//! control byte and any byte that is not UTF-8 are
//! written as `\t`, `\n`, `\r`, `\\` and `\xHH`.
//! A file that changes while it is read (its size, modification time or
//! identity) stops the manifest with an error: its row would describe
//! neither version.
//!
//! `digests` holds, for a file of a kind a compare mode reads, the sha256 of
//! what that mode compares (`kind=hex`, comma separated, `-` for none). The
//! manifest carries them so a tree can be compared after it is gone (the
//! reference manifest of a full install). The `gzip` and `vcf` digests
//! start with the container, `bgzf:`, `gzip:` or (a plain VCF) `plain:`:
//! tabix and every region read need BGZF, so plain gzip is not the same
//! file. BGZF means every gzip member is a BGZF block (htslib's header
//! check), each starting where the one before ends, up to the end, and
//! each member ending where its block header says and decoding to at most
//! 64 KiB.
//!
//! - `gzip`: the decompressed content of a gzip or BGZF file (every
//!   member), so the header's time and OS byte do not count. `bad` when it
//!   does not decompress.
//! - `vcf`: a VCF (plain or gzip) with the value of its `##fileDate=` line
//!   and the `Date=` part of each `##bcftools_<cmd>Command=` line masked.
//!   Everything else, the bcftools version and command lines included, is
//!   compared. A header line longer than 16 MiB (its newline included) is
//!   compared as it is.
//! - `index`: a `.tbi` or `.csi` whose data file beside it is a regular file,
//!   not a link: its header (format, columns, the CSI shift and depth, with
//!   CSI depth in `0..=10` and `shift + 3 * depth <= 62`), its sequence names,
//!   and per sequence what does not move with the data file's bytes: the
//!   record counts of htslib's pseudo-bin (mapped and unmapped) and, in a
//!   `.tbi`, the length of the linear index (the last 16 kb window holding a
//!   record); then the count of records with no position, when the index has
//!   it. `invalid` when it does not fit the data file, when a reference lists
//!   a bin number twice, when a pseudo-bin does not have exactly two chunks
//!   (valid file offsets then record counts), when bytes other than that count
//!   follow the last sequence, or when the index is over 64 MiB. Chunk offsets
//!   (including the pseudo-bin's first chunk) can point anywhere in a BGZF
//!   block up to its decoded end, or to byte 0 at the end of the file. A
//!   lookup offset (a CSI lower offset or a TBI linear offset) can be 0,
//!   htslib's sentinel. Any other lookup offset must point into a block and
//!   have data at or after it, possibly after a run of empty blocks. Each
//!   block checked must decode whole to at most 64 KiB, with matching CRC and
//!   length. The digest leaves out offsets and bin numbers because they can
//!   move when the data file changes. htslib merges bins whose chunks span
//!   less than 64 KiB of the compressed file into their parents.
//! - `jellyfish`: a jellyfish file (9 digits, then its JSON header): when the
//!   header is at most 16 MiB, the header with the values of `hostname`, `pwd`
//!   and `time` masked (the host, the folder and the time of the count), then
//!   the counts. Jellyfish 2 pads its header with NUL bytes to its alignment
//!   and counts them in the 9-digit length, so the counts start right after
//!   that length; the trailing NULs are left out of the header, since a longer
//!   host name needs fewer of them. The rest of the header (the layout, the
//!   hash matrix, the command line) is compared: it decides how the counts are
//!   read. A header over 16 MiB is still checked as JSON (streaming, with only
//!   trailing NUL padding) and compared unmasked (byte for byte). Invalid JSON
//!   of any size yields no digest.
//! - `locityper-log`: Locityper's `reference/locityper-*/build.log` with
//!   the logger's clock prefixes, its startup date and the elapsed times in
//!   the build summaries masked. The rest of the log is compared, including warnings,
//!   commands and locus counts. Logs over 16 MiB are compared byte for byte.
//! - `numeric`: a text file of at most 16 MiB with a decimal number in it:
//!   its lines and whitespace-separated words, each word with a decimal
//!   point or an exponent rounded to 4 significant digits, every other word
//!   as it is. Two runs of a multithreaded float program agree on it unless a
//!   value sits on a rounding edge, which makes the compare red, never green.
//!
//! # The compare
//!
//! `og dev install-manifest --compare A.tsv B.tsv [--allow ALLOW.tsv]`
//! prints one line per difference, `DIFF<TAB>kind<TAB>path<TAB>detail`, with
//! kind `removed` (in A only), `added` (in B only), `type`, `content` (a
//! file's bytes, or what its compare mode reads, or a symlink's target) or
//! `mode`. A difference in bytes that the path's compare mode finds equal is
//! printed as `ALLOWED` with the mode and the row's reason. A manifest has
//! no comments: after its first two lines every line is a row, and a path
//! may start with `#`. In the allowlist, lines starting with `#` are
//! comments.
//!
//! The allowlist (`tests/setup/install-manifest-allow.tsv`) has the columns
//! `path mode component reason cannot_compare`. `path` is a pattern over the
//! whole relative path: `*` and `?` match within one segment, `**` across
//! segments; the first matching row counts. `mode` is one of `gzip`, `vcf`,
//! `index`, `jellyfish`, `locityper-log`, `numeric` or `skip` (content not
//! compared), and may add `perm` (`gzip,perm`, or `perm` alone): the permission bits may
//! differ. `component` and `reason` must not be empty; `cannot_compare` says
//! why no other mode can compare the file: required for `skip`, and exactly
//! `-` for any other mode. A manifest row that names one digest kind twice
//! is refused. A stamp (`DONE`, `INSTALLED`, `RELEASE`, `version.txt`,
//! `pins.tsv`, `*.stamp`, `*.installed`, `*.release`, `*.sha256`) is
//! always compared byte for byte: its bytes decide whether the next setup
//! run reinstalls or reuses, so a row whose last segment can match any
//! stamp name is refused, and no row applies to a stamp.
//!
//! # For tests/setup/ab.sh
//!
//! `--control B.tsv [--allow ALLOW.tsv] [--not-in SEED.tsv]` prints the
//! smallest non-empty file compared byte for byte, leaving out files with
//! the same raw size and SHA-256 in SEED.tsv. --flip DIR PATH flips one
//! bit in the middle of DIR/PATH. A second flip restores it. PATH must name
//! a regular file inside DIR, reached through folders only. --compare-logs
//! A B compares two setup logs with times, durations, speeds, download and
//! git clone progress and mktemp's random stage names masked. Download
//! retries are left out (fetch's Download attempt i/n failed: URL and
//! Checksum download attempt i/n failed: URL, and the curl: (N) ... message
//! right before one; a curl message no retry notice follows stays). The
//! missing list (Missing (...), item and retry lines) is compared line by
//! line, unmasked.
//!
//! Exit 0 when nothing differs outside the allowlist, 1 when something
//! does, 2 when an argument, a manifest or the allowlist is wrong or a file
//! cannot be read.

use std::fmt::Write as _;
use std::fs;
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::PermissionsExt;
use std::path::Path;

mod compare;
mod digest;
mod logs;

use compare::{compare_cli, control_cli, flip_cli, glob};
use digest::digest_file;
pub(crate) use digest::sha_of;
use logs::logs_cli;

pub(crate) const USAGE: &str = "usage: og dev install-manifest DIR [--exclude PATH]...
       og dev install-manifest --compare A.tsv B.tsv [--allow ALLOW.tsv]
       og dev install-manifest --control B.tsv [--allow ALLOW.tsv] [--not-in SEED.tsv]
       og dev install-manifest --flip DIR PATH
       og dev install-manifest --compare-logs A.log B.log
";
const MAGIC: &str = "#og-install-manifest 1";
const COLUMNS: &str = "path\ttype\tsize\tsha256\tmode\tdigests";
const ALLOW_COLUMNS: &str = "path\tmode\tcomponent\treason\tcannot_compare";
const LOCITYPER_BUILD_LOG: &[u8] = b"reference/locityper-*/build.log";
/// Files up to this size are read once into memory; larger ones are
/// streamed. Decompressed content is always streamed.
const SMALL: u64 = 16 << 20;
/// The longest VCF header line masked, and the longest jellyfish header
/// buffered for masking: past it a VCF line is hashed as it is, and a
/// jellyfish header is stream-validated as JSON and hashed byte for byte
/// (unmasked), so memory stays bounded on any input.
const HEADER_MAX: usize = 16 << 20;
/// The largest index read, compressed and decompressed; the real ones are a
/// few MB. A larger one is `invalid`, which never compares equal.
const INDEX_MAX: u64 = 64 << 20;
/// The most a BGZF block decodes to.
const BGZF_MAX: u64 = 64 << 10;
/// Stamp names: whole names, and endings. `pins.tsv` (the fine panel's
/// pins) and `*.sha256` (a saved region's checksum) decide a reuse.
const STAMP_NAMES: [&str; 5] = ["DONE", "INSTALLED", "RELEASE", "version.txt", "pins.tsv"];
const STAMP_ENDINGS: [&str; 4] = [".stamp", ".installed", ".release", ".sha256"];

/// Runs `og dev install-manifest ARGS`; returns the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let result = match args.first().map(String::as_str) {
        Some("--compare") => compare_cli(&args[1..], out),
        Some("--control") => control_cli(&args[1..], out),
        Some("--flip") => flip_cli(&args[1..], out),
        Some("--compare-logs") => logs_cli(&args[1..], out),
        _ => manifest_cli(args, out, err),
    };
    match result {
        Ok(code) => code,
        Err(msg) => {
            if msg.is_empty() {
                let _ = write!(err, "{USAGE}");
            } else {
                let _ = writeln!(err, "og dev install-manifest: {msg}");
            }
            2
        }
    }
}

fn shown(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

fn io_err(p: &Path) -> impl Fn(std::io::Error) -> String + '_ {
    move |e| format!("{}: {e}", shown(p))
}

// ---------------------------------------------------------------- manifest

fn manifest_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> Result<u8, String> {
    let mut dir = None;
    let mut exclude = Vec::new();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--exclude" => {
                let p = it.next().ok_or("--exclude needs a path")?;
                exclude.push(p.trim_matches('/').as_bytes().to_vec());
            }
            "-h" | "--help" => return Err(String::new()),
            s if s.starts_with('-') => return Err(format!("unknown option {s}")),
            _ if dir.is_some() => return Err(String::new()),
            _ => dir = Some(a.clone()),
        }
    }
    let dir = dir.ok_or_else(String::new)?;
    let root = Path::new(&dir);
    if !fs::symlink_metadata(root).map_err(io_err(root))?.is_dir() {
        return Err(format!("{dir} is not a folder"));
    }
    let mut w = Walk {
        exclude,
        rows: Vec::new(),
        skipped: 0,
        bytes: 0,
    };
    w.walk(root, &[])?;
    w.rows.sort();
    let mut text = format!("{MAGIC}\n{COLUMNS}\n");
    for (path, rest) in &w.rows {
        let _ = writeln!(text, "{}\t{rest}", escape(path));
    }
    out.write_all(text.as_bytes())
        .map_err(|e| format!("stdout: {e}"))?;
    let _ = writeln!(
        err,
        "og dev install-manifest: {} entries, {} bytes hashed, {} left out",
        w.rows.len(),
        w.bytes,
        w.skipped
    );
    Ok(0)
}

struct Walk {
    exclude: Vec<Vec<u8>>,
    /// (relative path bytes, the row's columns after the path)
    rows: Vec<(Vec<u8>, String)>,
    skipped: usize,
    bytes: u64,
}

impl Walk {
    fn walk(&mut self, dir: &Path, rel: &[u8]) -> Result<(), String> {
        for entry in fs::read_dir(dir).map_err(io_err(dir))? {
            let entry = entry.map_err(io_err(dir))?;
            let name = entry.file_name();
            let mut path = rel.to_vec();
            if !path.is_empty() {
                path.push(b'/');
            }
            path.extend_from_slice(name.as_bytes());
            let full = entry.path();
            let meta = fs::symlink_metadata(&full).map_err(io_err(&full))?;
            let ft = meta.file_type();
            if self.exclude.contains(&path)
                || (rel.is_empty() && ft.is_dir() && name.as_bytes() == b"downloads")
                || is_idle_lock(name.as_bytes(), ft.is_file(), meta.len())
            {
                self.skipped += 1;
                continue;
            }
            let mode = format!("{:04o}", meta.permissions().mode() & 0o7777);
            let locityper_log = glob(LOCITYPER_BUILD_LOG, &path);
            let row = if ft.is_file() && name.as_bytes().ends_with(b".log") && !locityper_log {
                // A log's bytes hold times and hosts: its presence only.
                "f\t-\t-\t-\t-".to_owned()
            } else if ft.is_symlink() {
                let target = fs::read_link(&full).map_err(io_err(&full))?;
                format!("l\t-\t->{}\t-\t-", escape(target.as_os_str().as_bytes()))
            } else if ft.is_dir() {
                format!("d\t-\t-\t{mode}\t-")
            } else if ft.is_file() {
                let (sha, digests) = digest_file(&full, &meta, locityper_log)?;
                self.bytes += meta.len();
                format!("f\t{}\t{sha}\t{mode}\t{digests}", meta.len())
            } else {
                format!("o\t-\t-\t{mode}\t-")
            };
            self.rows.push((path.clone(), row));
            if ft.is_dir() {
                self.walk(&full, &path)?;
            }
        }
        Ok(())
    }
}

/// og keeps an empty `.<name>.lock.flock` file beside each installer lock
/// (flock needs a file that outlives the run); bash removes its lock
/// folder. An empty regular one is not install content.
fn is_idle_lock(name: &[u8], is_file: bool, len: u64) -> bool {
    is_file && len == 0 && name.starts_with(b".") && name.ends_with(b".lock.flock")
}

/// A path's bytes as one TSV field: valid UTF-8 as it is, except `\`, tab,
/// newline, carriage return and other control bytes; any byte that is not
/// UTF-8 as `\xHH`.
fn escape(bytes: &[u8]) -> String {
    let mut s = String::with_capacity(bytes.len());
    for chunk in bytes.utf8_chunks() {
        for c in chunk.valid().chars() {
            match c {
                '\\' => s.push_str("\\\\"),
                '\t' => s.push_str("\\t"),
                '\n' => s.push_str("\\n"),
                '\r' => s.push_str("\\r"),
                c if (c as u32) < 0x20 || c == '\x7f' => {
                    let _ = write!(s, "\\x{:02x}", c as u32);
                }
                c => s.push(c),
            }
        }
        for b in chunk.invalid() {
            let _ = write!(s, "\\x{b:02x}");
        }
    }
    s
}

/// The bytes an escaped path stands for (the inverse of [`escape`]).
fn unescape(s: &str) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(s.len());
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] != b'\\' {
            out.push(b[i]);
            i += 1;
            continue;
        }
        match b.get(i + 1)? {
            b'\\' => out.push(b'\\'),
            b't' => out.push(b'\t'),
            b'n' => out.push(b'\n'),
            b'r' => out.push(b'\r'),
            b'x' => {
                out.push(u8::from_str_radix(s.get(i + 2..i + 4)?, 16).ok()?);
                i += 2;
            }
            _ => return None,
        }
        i += 2;
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn escapes_round_trip() {
        let raw = b"a\tb\nc\\d\x01\xffe\r";
        assert_eq!(escape(raw), "a\\tb\\nc\\\\d\\x01\\xffe\\r");
        assert_eq!(unescape(&escape(raw)).unwrap(), raw);
        assert_eq!(escape("é".as_bytes()), "é");
    }

    #[test]
    fn idle_setup_locks_are_left_out() {
        let d = std::env::temp_dir().join(format!("og-idle-lock-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(d.join("vep_cache")).unwrap();
        fs::write(d.join("vep_cache/info.txt"), "x").unwrap();
        fs::write(d.join("vep_cache/.setup.lock.flock"), "").unwrap();
        fs::write(d.join("vep_cache/.setup-indexed.lock.flock"), "").unwrap();
        // Not an idle lock: content, or a symlink, stays in the manifest.
        fs::write(d.join("vep_cache/.full.lock.flock"), "pid").unwrap();
        std::os::unix::fs::symlink("info.txt", d.join("vep_cache/.link.lock.flock")).unwrap();
        let mut w = Walk {
            exclude: Vec::new(),
            rows: Vec::new(),
            skipped: 0,
            bytes: 0,
        };
        w.walk(&d, b"").unwrap();
        let _ = fs::remove_dir_all(&d);
        let mut paths: Vec<String> = w
            .rows
            .iter()
            .map(|r| String::from_utf8_lossy(&r.0).into_owned())
            .collect();
        paths.sort();
        assert_eq!(
            paths,
            [
                "vep_cache",
                "vep_cache/.full.lock.flock",
                "vep_cache/.link.lock.flock",
                "vep_cache/info.txt"
            ]
        );
        assert_eq!(w.skipped, 2);
    }
}
