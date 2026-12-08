//! `og dev install-manifest compare`, `control` and `flip`: the compare of two
//! manifests through the allow table.

use super::{ALLOW_COLUMNS, COLUMNS, MAGIC, STAMP_ENDINGS, STAMP_NAMES, io_err, shown, unescape};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::{Read, Seek, SeekFrom, Write};
use std::os::unix::ffi::OsStrExt;
use std::path::Path;

#[derive(Clone, PartialEq, Eq)]
struct Entry {
    kind: String,
    size: String,
    sha: String,
    mode: String,
    digests: BTreeMap<String, String>,
}

/// Whether `v` is a value the manifest writes for the digest kind `k`: a
/// sha256, with its container for `gzip` and `vcf`, or the kind's failure
/// mark.
fn digest_ok(k: &str, v: &str) -> bool {
    let sha = |s: &str| s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'));
    let with = |kinds: &[&str]| {
        v.split_once(':')
            .is_some_and(|(c, s)| kinds.contains(&c) && sha(s))
    };
    match k {
        "gzip" => v == "bad" || with(&["bgzf", "gzip"]),
        "vcf" => with(&["bgzf", "gzip", "plain"]),
        "index" => v == "invalid" || sha(v),
        "jellyfish" | "locityper-log" | "numeric" => sha(v),
        _ => false,
    }
}

fn read_manifest(path: &str) -> Result<BTreeMap<String, Entry>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut lines = text.lines();
    if lines.next() != Some(MAGIC) {
        return Err(format!(
            "{path} is not an install manifest (no {MAGIC} line)"
        ));
    }
    // No comment lines: a path may start with `#`.
    let mut rows = lines;
    if rows.next() != Some(COLUMNS) {
        return Err(format!("{path}: the column line is not {COLUMNS:?}"));
    }
    let mut map = BTreeMap::new();
    for (i, line) in rows.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let [p, kind, size, sha, mode, digests] = f[..] else {
            return Err(format!(
                "{path}: row {} has {} columns, not 6",
                i + 1,
                f.len()
            ));
        };
        if !matches!(kind, "f" | "d" | "l" | "o") {
            return Err(format!("{path}: {p} has type {kind:?}"));
        }
        let mut d = BTreeMap::new();
        if digests != "-" {
            for kv in digests.split(',') {
                let (k, v) = kv
                    .split_once('=')
                    .ok_or_else(|| format!("{path}: {p}: digest {kv:?}"))?;
                if !digest_ok(k, v) {
                    return Err(format!("{path}: {p}: {k} digest {v:?}"));
                }
                if d.insert(k.to_owned(), v.to_owned()).is_some() {
                    return Err(format!("{path}: {p} has two {k} digests"));
                }
            }
        }
        let e = Entry {
            kind: kind.to_owned(),
            size: size.to_owned(),
            sha: sha.to_owned(),
            mode: mode.to_owned(),
            digests: d,
        };
        if map.insert(p.to_owned(), e).is_some() {
            return Err(format!("{path}: {p} is listed twice"));
        }
    }
    Ok(map)
}

const MODES: [&str; 7] = [
    "gzip",
    "vcf",
    "index",
    "jellyfish",
    "locityper-log",
    "numeric",
    "skip",
];

struct Allow {
    pattern: String,
    /// The compare mode for content; None compares the bytes.
    content: Option<String>,
    perm: bool,
    reason: String,
}

fn is_stamp(path: &str) -> bool {
    let name = path.rsplit('/').next().unwrap_or(path);
    STAMP_NAMES.contains(&name) || STAMP_ENDINGS.iter().any(|s| name.ends_with(s))
}

/// The stamp name or ending the pattern of one path segment can match, if
/// any: `*` matches any bytes, `?` one byte.
fn stamp_match(seg: &str) -> Option<&'static str> {
    let seg = seg.as_bytes();
    if let Some(n) = STAMP_NAMES.iter().find(|n| glob(seg, n.as_bytes())) {
        return Some(n);
    }
    let fits = |p: &[u8], s: &[u8]| p.iter().zip(s).all(|(&a, &b)| a == b'?' || a == b);
    STAMP_ENDINGS.iter().copied().find(|end| {
        let end = end.as_bytes();
        match seg.iter().rposition(|&b| b == b'*') {
            // No `*`: the pattern's last bytes must fit the ending.
            None => seg.len() >= end.len() && fits(&seg[seg.len() - end.len()..], end),
            // A `*`, then a tail: the `*` takes any bytes the tail leaves.
            Some(i) => {
                let tail = &seg[i + 1..];
                if tail.len() >= end.len() {
                    fits(&tail[tail.len() - end.len()..], end)
                } else {
                    fits(tail, &end[end.len() - tail.len()..])
                }
            }
        }
    })
}

fn read_allow(path: &str) -> Result<Vec<Allow>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut rows = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    if rows.next() != Some(ALLOW_COLUMNS) {
        return Err(format!("{path}: the first row is not {ALLOW_COLUMNS:?}"));
    }
    let mut out = Vec::new();
    for line in rows {
        let f: Vec<&str> = line.split('\t').collect();
        let [pattern, mode, component, reason, cannot] = f[..] else {
            return Err(format!("{path}: {line:?} has {} columns, not 5", f.len()));
        };
        if pattern.is_empty() || component.trim().is_empty() || reason.trim().is_empty() {
            return Err(format!(
                "{path}: {pattern}: a row needs a path, a component and a reason"
            ));
        }
        let last = pattern.rsplit('/').next().unwrap_or(pattern);
        if let Some(s) = stamp_match(last) {
            return Err(format!(
                "{path}: {pattern} can match a stamp ({s}); stamps are compared byte for byte, never allowed"
            ));
        }
        let mut a = Allow {
            pattern: pattern.to_owned(),
            content: None,
            perm: false,
            reason: reason.to_owned(),
        };
        for k in mode.split(',') {
            match k {
                "perm" => a.perm = true,
                k if MODES.contains(&k) && a.content.is_none() => a.content = Some(k.to_owned()),
                _ => {
                    return Err(format!(
                        "{path}: {pattern}: mode {mode:?}: one of {} with an optional perm",
                        MODES.join(", ")
                    ));
                }
            }
        }
        let skip = a.content.as_deref() == Some("skip");
        let cannot = cannot.trim();
        let fits = if skip {
            !cannot.is_empty() && cannot != "-"
        } else {
            cannot == "-"
        };
        if !fits {
            return Err(format!(
                "{path}: {pattern}: cannot_compare must say why no mode can compare a skipped file, and be - for any other row"
            ));
        }
        out.push(a);
    }
    Ok(out)
}

/// `*` and `?` within one segment, `**` across segments; the whole path.
pub(super) fn glob(mut p: &[u8], s: &[u8]) -> bool {
    // After each token, matched[i] tells whether the tokens so far match
    // s[..i]. One pass per token bounds the work to O(p.len() * s.len()).
    let mut matched = vec![false; s.len() + 1];
    matched[0] = true;
    while let [token, rest @ ..] = p {
        p = rest;
        if *token == b'*' {
            let crosses_slash = rest.starts_with(b"*");
            if crosses_slash {
                p = &rest[1..];
            }
            // Keep empty matches and extend them left to right.
            for (i, &byte) in s.iter().enumerate() {
                matched[i + 1] |= matched[i] && (crosses_slash || byte != b'/');
            }
        } else {
            // The previous token's matches are still intact to the left.
            for (i, &byte) in s.iter().enumerate().rev() {
                matched[i + 1] = matched[i] && (*token == byte || (*token == b'?' && byte != b'/'));
            }
            matched[0] = false;
        }
    }
    matched[s.len()]
}

fn row_for<'a>(allow: &'a [Allow], path: &str) -> Option<&'a Allow> {
    if is_stamp(path) {
        return None;
    }
    allow
        .iter()
        .find(|r| glob(r.pattern.as_bytes(), path.as_bytes()))
}

enum Verdict {
    Same,
    Allowed(String),
    Differs(String),
}

/// Two files of one path under the path's row.
fn content(ea: &Entry, eb: &Entry, row: Option<&Allow>) -> Verdict {
    let short = |h: &str| h.chars().take(12).collect::<String>();
    if ea.kind == "l" {
        return if ea.sha == eb.sha {
            Verdict::Same
        } else {
            Verdict::Differs(format!("{} -> {}", ea.sha, eb.sha))
        };
    }
    if ea.size == eb.size && ea.sha == eb.sha {
        // Equal bytes, but an index must still fit its data file, and a
        // jellyfish file must still be one.
        match row.and_then(|r| r.content.as_deref()) {
            Some("index")
                if [ea, eb]
                    .iter()
                    .any(|e| e.digests.get("index").is_none_or(|v| v == "invalid")) =>
            {
                return Verdict::Differs("index: the index does not fit its data file".into());
            }
            Some("jellyfish")
                if [ea, eb]
                    .iter()
                    .any(|e| !e.digests.contains_key("jellyfish")) =>
            {
                return Verdict::Differs("jellyfish: not a valid jellyfish file".into());
            }
            _ => {}
        }
        return Verdict::Same;
    }
    let bytes = format!(
        "size {} -> {}, sha256 {} -> {}",
        ea.size,
        eb.size,
        short(&ea.sha),
        short(&eb.sha)
    );
    let Some(mode) = row.and_then(|r| r.content.as_deref()) else {
        return Verdict::Differs(bytes);
    };
    if mode == "skip" {
        return Verdict::Allowed(format!("skip: {bytes}"));
    }
    match (ea.digests.get(mode), eb.digests.get(mode)) {
        (Some(a), Some(b)) if a == b && !matches!(a.as_str(), "bad" | "invalid") => {
            Verdict::Allowed(format!("{mode} equal: {bytes}"))
        }
        (Some(a), Some(b)) => {
            Verdict::Differs(format!("{mode} {} -> {}: {bytes}", short(a), short(b)))
        }
        (a, b) => Verdict::Differs(format!(
            "{mode}: {} has no {mode} digest: {bytes}",
            if a.is_none() {
                "A"
            } else if b.is_none() {
                "B"
            } else {
                "?"
            }
        )),
    }
}

pub(super) fn compare_cli(args: &[String], out: &mut dyn Write) -> Result<u8, String> {
    let (a, b, allow) = match args {
        [a, b] => (a, b, None),
        [a, b, flag, al] if flag == "--allow" => (a, b, Some(al)),
        _ => return Err(String::new()),
    };
    let (ma, mb) = (read_manifest(a)?, read_manifest(b)?);
    let allow = match allow {
        Some(p) => read_allow(p)?,
        None => Vec::new(),
    };
    // (path, kind, detail, Some(reason) when allowed)
    let mut lines: Vec<(&str, &str, String, Option<String>)> = Vec::new();
    for (p, ea) in &ma {
        let Some(eb) = mb.get(p) else {
            lines.push((p, "removed", format!("{} in A only", ea.kind), None));
            continue;
        };
        if ea.kind != eb.kind {
            lines.push((p, "type", format!("{} -> {}", ea.kind, eb.kind), None));
            continue;
        }
        let row = row_for(&allow, p);
        match content(ea, eb, row) {
            Verdict::Same => {}
            Verdict::Allowed(d) => lines.push((p, "content", d, row.map(|r| r.reason.clone()))),
            Verdict::Differs(d) => lines.push((p, "content", d, None)),
        }
        if ea.mode != eb.mode {
            let reason = row.filter(|r| r.perm).map(|r| r.reason.clone());
            lines.push((p, "mode", format!("{} -> {}", ea.mode, eb.mode), reason));
        }
    }
    for (p, eb) in &mb {
        if !ma.contains_key(p) {
            lines.push((p, "added", format!("{} in B only", eb.kind), None));
        }
    }
    lines.sort_by(|x, y| x.0.cmp(y.0).then(x.1.cmp(y.1)));
    let mut text = String::new();
    let (mut bad, mut allowed) = (0usize, 0usize);
    for (p, kind, detail, reason) in &lines {
        match reason {
            Some(r) => {
                allowed += 1;
                let _ = writeln!(text, "ALLOWED\t{kind}\t{p}\t{detail}\t{r}");
            }
            None => {
                bad += 1;
                let _ = writeln!(text, "DIFF\t{kind}\t{p}\t{detail}");
            }
        }
    }
    let _ = writeln!(
        text,
        "# {} entries in A, {} in B: {bad} differences, {allowed} allowed",
        ma.len(),
        mb.len()
    );
    out.write_all(text.as_bytes())
        .map_err(|e| format!("stdout: {e}"))?;
    Ok(u8::from(bad > 0))
}

pub(super) fn control_cli(args: &[String], out: &mut dyn Write) -> Result<u8, String> {
    let Some((m, mut rest)) = args.split_first() else {
        return Err(String::new());
    };
    let (mut allow, mut seed) = (None, None);
    while let [flag, value, tail @ ..] = rest {
        match flag.as_str() {
            "--allow" if allow.is_none() => allow = Some(value),
            "--not-in" if seed.is_none() => seed = Some(value),
            _ => return Err(String::new()),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(String::new());
    }
    let m = read_manifest(m)?;
    let allow = match allow {
        Some(p) => read_allow(p)?,
        None => Vec::new(),
    };
    let seed = match seed {
        Some(p) => read_manifest(p)?,
        None => BTreeMap::new(),
    };
    let pick = m
        .iter()
        .filter(|(p, e)| {
            e.kind == "f"
                && e.size != "0"
                && e.size != "-"
                // Only new bytes can exercise the component's output.
                && !seed
                    .get(*p)
                    .is_some_and(|old| old.kind == "f" && old.size == e.size && old.sha == e.sha)
                && row_for(&allow, p)
                    .and_then(|r| r.content.as_ref())
                    .is_none()
        })
        .min_by_key(|(p, e)| (e.size.parse::<u64>().unwrap_or(u64::MAX), p.as_str()));
    match pick {
        Some((p, _)) => {
            writeln!(out, "{p}").map_err(|e| format!("stdout: {e}"))?;
            Ok(0)
        }
        None => Ok(1),
    }
}

pub(super) fn flip_cli(args: &[String], out: &mut dyn Write) -> Result<u8, String> {
    let [dir, path] = args else {
        return Err(String::new());
    };
    let rel = unescape(path).ok_or_else(|| format!("{path} is not an escaped manifest path"))?;
    let rel = Path::new(std::ffi::OsStr::from_bytes(&rel));
    // Only a regular file inside DIR, reached through folders: never a
    // path that climbs out or starts at /, and never through a symlink.
    let mut full = Path::new(dir).to_path_buf();
    let mut parts = rel.components().peekable();
    if parts.peek().is_none() {
        return Err(format!("{path} names no file"));
    }
    while let Some(c) = parts.next() {
        let std::path::Component::Normal(c) = c else {
            return Err(format!("{path} is not a path inside {dir}"));
        };
        full.push(c);
        let t = fs::symlink_metadata(&full)
            .map_err(io_err(&full))?
            .file_type();
        let (ok, want) = match parts.peek() {
            Some(_) => (t.is_dir(), "folder"),
            None => (t.is_file(), "regular file"),
        };
        if !ok {
            return Err(format!("{path}: {} is not a {want}", shown(&full)));
        }
    }
    let e = io_err(&full);
    let mut f = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&full)
        .map_err(&e)?;
    let len = f.metadata().map_err(&e)?.len();
    if len == 0 {
        return Err(format!("{} is empty", shown(&full)));
    }
    let at = len / 2;
    let mut b = [0u8; 1];
    f.seek(SeekFrom::Start(at)).map_err(&e)?;
    f.read_exact(&mut b).map_err(&e)?;
    b[0] ^= 1;
    f.seek(SeekFrom::Start(at)).map_err(&e)?;
    f.write_all(&b).map_err(&e)?;
    writeln!(out, "flipped one bit at byte {at} of {path}").map_err(|e| format!("stdout: {e}"))?;
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glob_segments() {
        assert!(glob(b"a/*.lock", b"a/x.lock"));
        assert!(!glob(b"a/*.lock", b"a/b/x.lock"));
        assert!(glob(b"a/**.lock", b"a/b/x.lock"));
        assert!(glob(
            b"**/__pycache__/*.pyc",
            b"tools/c/x/__pycache__/y.pyc"
        ));
        assert!(glob(b"a/?.txt", b"a/x.txt"));
        assert!(!glob(b"a/?.txt", b"a//.txt"));
        assert!(!glob(b"a/x", b"a/x/y"));
    }

    #[test]
    fn stamps() {
        for s in STAMP_NAMES {
            assert!(is_stamp(&format!("a/{s}")), "{s}");
        }
        for s in STAMP_ENDINGS {
            assert!(is_stamp(&format!("a/chr1{s}")), "{s}");
        }
        assert!(!is_stamp("a/catalog.json"));
        for p in [
            "DONE",
            "D?NE",
            "*",
            "**",
            "x.stamp",
            "*.stamp",
            "*mp",
            "*.st?mp",
            "foo*",
            "foo.*",
            "?.release",
            "*.inst*",
            "version.*",
            "*e",
            "pins.tsv",
            "*.tsv",
            "p?ns.*",
            "region.sha256",
            "*.sha2?6",
            "*56",
        ] {
            assert!(stamp_match(p).is_some(), "{p} can match a stamp");
        }
        for p in [
            "*.stamps",
            "DONE.txt",
            "x.release.gz",
            "?????",
            "*.vcf.gz",
            "*chr.vcf.gz.tbi",
            "stamp",
            "*.tbi",
            "DONE?",
            "pins.tsv.gz",
            "*.sha256sum",
            "*.csv",
        ] {
            assert_eq!(stamp_match(p), None, "{p} matches no stamp");
        }
        assert!(is_stamp("reference/fine/pins.tsv"));
        assert!(is_stamp("reference/locityper/region.bed.sha256"));
    }
}
