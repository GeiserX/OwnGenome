//! Reading the inputs and publishing the outputs of the `og dev` verbs:
//! strict UTF-8 text with universal newlines, and staged writes that
//! replace a destination only when the whole output is ready.

use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

pub(crate) fn open(path: &str, gzip: bool) -> Result<Box<dyn BufRead>, String> {
    let mut file = BufReader::new(File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let head = file.fill_buf().map_err(|e| format!("{path}: {e}"))?;
    if head.starts_with(&[0x1f, 0x8b]) != gzip {
        return Err(format!(
            "{path}: wrong compression (expected {})",
            if gzip { "gzip" } else { "plain" }
        ));
    }
    if gzip {
        og_io::reader(file).map_err(|e| format!("{path}: {e}"))
    } else {
        Ok(Box::new(file))
    }
}

/// Plain repository text with Python's universal-newline normalization.
pub(crate) fn read_text(path: &Path) -> Result<String, String> {
    use std::io::Read;
    let mut text = String::new();
    open(&path.to_string_lossy(), false)?
        .read_to_string(&mut text)
        .map_err(|e| format!("{}: invalid text: {e}", path.display()))?;
    Ok(text.replace("\r\n", "\n").replace('\r', "\n"))
}

/// Strict UTF-8 and universal newlines, with a 16 MiB record limit. This
/// local reader can use og-io's bounded reader once that API is available.
pub(crate) fn lines(path: &str, f: impl FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
    input_lines(path, false, f)
}

pub(crate) fn input_lines(
    path: &str,
    gzip: bool,
    mut f: impl FnMut(&[u8]) -> Result<(), String>,
) -> Result<(), String> {
    const MAX_LINE: usize = 16 << 20;
    let mut r = open(path, gzip)?;
    let mut line = Vec::new();
    let mut after_cr = false;
    loop {
        let chunk = r.fill_buf().map_err(|e| format!("{path}: {e}"))?;
        if chunk.is_empty() {
            if !line.is_empty() {
                std::str::from_utf8(&line).map_err(|e| format!("{path}: invalid UTF-8: {e}"))?;
                f(&line)?;
            }
            return Ok(());
        }
        if after_cr {
            after_cr = false;
            if chunk[0] == b'\n' {
                r.consume(1);
                continue;
            }
        }
        let end = chunk.iter().position(|b| matches!(b, b'\r' | b'\n'));
        let n = end.unwrap_or(chunk.len());
        if line.len().checked_add(n).is_none_or(|len| len > MAX_LINE) {
            return Err(format!("{path}: record exceeds {MAX_LINE} bytes"));
        }
        line.extend_from_slice(&chunk[..n]);
        if end.is_some() {
            after_cr = chunk[n] == b'\r';
            r.consume(
                n.checked_add(1)
                    .ok_or_else(|| format!("{path}: record size overflows"))?,
            );
            std::str::from_utf8(&line).map_err(|e| format!("{path}: invalid UTF-8: {e}"))?;
            f(&line)?;
            line.clear();
        } else {
            r.consume(n);
        }
    }
}

/// Follow the final symlink, including relative and dangling link targets.
pub(crate) fn resolve_destination(destination: &Path) -> Result<PathBuf, String> {
    let mut path = destination.to_owned();
    for _ in 0..40 {
        match fs::read_link(&path) {
            Ok(target) => {
                path = if target.is_absolute() {
                    target
                } else {
                    path.parent().unwrap_or(Path::new(".")).join(target)
                }
            }
            Err(e)
                if matches!(
                    e.kind(),
                    std::io::ErrorKind::InvalidInput | std::io::ErrorKind::NotFound
                ) =>
            {
                return Ok(path);
            }
            Err(e) => return Err(format!("{}: {e}", path.display())),
        }
    }
    Err(format!(
        "{}: too many destination symlinks",
        destination.display()
    ))
}

fn validate_destination(path: &Path) -> Result<Option<fs::Permissions>, String> {
    match fs::metadata(path) {
        Ok(meta) => {
            if !meta.is_file() {
                return Err(format!(
                    "{}: destination is not a regular file",
                    path.display()
                ));
            }
            let permissions = meta.permissions();
            if permissions.mode() & 0o222 == 0 {
                return Err(format!("{}: read-only destination", path.display()));
            }
            // Check ACLs and effective-user access without truncating the old file.
            File::options()
                .write(true)
                .open(path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            Ok(Some(permissions))
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

/// A unique, exclusively created sibling. Dropping it on any read, write
/// or rename error removes this temporary file. A multi-file set is staged
/// together, but its renames are separate transactions.
pub(crate) struct PendingOutput {
    path: PathBuf,
    destination: PathBuf,
}

impl PendingOutput {
    pub(crate) fn new(destination: &Path) -> Result<(Self, File), String> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let destination = resolve_destination(destination)?;
        let permissions = validate_destination(&destination)?;
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let meta = fs::metadata(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
        if meta.permissions().mode() & 0o222 == 0 {
            return Err(format!(
                "{}: parent directory is not writable",
                destination.display()
            ));
        }
        let name = destination.file_name().ok_or("output has no file name")?;
        loop {
            let mut tmp = std::ffi::OsString::from(".");
            tmp.push(name);
            tmp.push(format!(
                ".tmp-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            let path = destination.with_file_name(tmp);
            match File::options().write(true).create_new(true).open(&path) {
                Ok(file) => {
                    let pending = Self {
                        path,
                        destination: destination.to_owned(),
                    };
                    if let Some(permissions) = permissions {
                        file.set_permissions(permissions)
                            .map_err(|e| format!("{}: {e}", destination.display()))?;
                    }
                    return Ok((pending, file));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("{}: {e}", destination.display())),
            }
        }
    }

    pub(crate) fn commit(self) -> Result<(), String> {
        if let Some(permissions) = validate_destination(&self.destination)? {
            // A write can clear set-user-ID or set-group-ID bits. Apply the
            // final mode after every byte is staged, immediately before rename.
            fs::set_permissions(&self.path, permissions)
                .map_err(|e| format!("{}: {e}", self.destination.display()))?;
        }
        fs::rename(&self.path, &self.destination)
            .map_err(|e| format!("{}: {e}", self.destination.display()))
    }
}

impl Drop for PendingOutput {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

pub(crate) fn publish(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let (pending, mut file) = PendingOutput::new(path)?;
    file.write_all(bytes)
        .and_then(|()| file.flush())
        .map_err(|e| format!("{}: {e}", path.display()))?;
    drop(file);
    pending.commit()
}
