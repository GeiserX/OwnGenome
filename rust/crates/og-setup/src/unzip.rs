//! `og setup unzip ZIP DEST`: every member of ZIP unpacked under DEST, as
//! `zipfile.ZipFile(ZIP).extractall(DEST)` does it: directories made as
//! needed, files written in the order of the central directory (so the last
//! member of a repeated name wins), mode bits and times not restored.
//!
//! Each member is streamed to a temporary file and replaces its target
//! only after its size and CRC pass and the write succeeds. A member
//! whose name climbs out of DEST (an absolute path or a `..` part) is
//! refused, exit 2, where `extractall` drops those parts silently and
//! writes the file somewhere else than its name says.

use og_io::AtomicFile;
use og_io::zip::{Archive, Entry};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

/// Where `e` goes under `dest`, or why it may not go anywhere. Empty and
/// `.` parts are dropped, as `extractall` drops them.
pub fn target(dest: &Path, e: &Entry) -> Result<PathBuf, String> {
    if e.name.starts_with('/') {
        return Err(format!("member {:?} has an absolute path", e.name));
    }
    let mut out = dest.to_path_buf();
    for part in e.name.split('/') {
        match part {
            "" | "." => {}
            ".." => return Err(format!("member {:?} climbs out of the folder", e.name)),
            p => out.push(p),
        }
    }
    Ok(out)
}

fn unpack(zip: &str, dest: &str) -> Result<(), (u8, String)> {
    let mut a = Archive::open(zip).map_err(|e| (2, format!("{zip}: {e}")))?;
    let dest = Path::new(dest);
    // Every name is checked before anything is written.
    let plan: Vec<(Entry, PathBuf)> = a
        .entries()
        .iter()
        .map(|e| target(dest, e).map(|t| (e.clone(), t)))
        .collect::<Result<_, _>>()
        .map_err(|m| (2, format!("{zip}: {m}")))?;
    let io = |p: &Path, e: io::Error| (1, format!("{}: {e}", p.display()));
    fs::create_dir_all(dest).map_err(|e| io(dest, e))?;
    for (e, t) in plan {
        if e.is_dir() {
            fs::create_dir_all(&t).map_err(|err| io(&t, err))?;
            continue;
        }
        if let Some(parent) = t.parent() {
            fs::create_dir_all(parent).map_err(|err| io(parent, err))?;
        }
        // Renaming needs directory permissions only. Preserve the old write
        // check on an existing file without truncating it before validation.
        match t.symlink_metadata() {
            Ok(meta) if meta.is_file() && !meta.permissions().readonly() => {
                fs::OpenOptions::new()
                    .write(true)
                    .open(&t)
                    .map_err(|err| io(&t, err))?;
            }
            Ok(_) => {
                return Err((
                    1,
                    "cannot replace a read-only or non-file destination".into(),
                ));
            }
            Err(err) if err.kind() == io::ErrorKind::NotFound => {}
            Err(err) => return Err(io(&t, err)),
        }
        let mut out = AtomicFile::create(&t).map_err(|err| io(&t, err))?;
        a.copy_to(&e, &mut out).map_err(|err| match err {
            og_io::zip::ZipError::Io(x) => io(&t, x),
            og_io::zip::ZipError::Bad(m) => (2, format!("{zip}: {m}")),
        })?;
        out.commit().map_err(|err| io(&t, err))?;
    }
    Ok(())
}

/// The command line; returns the exit code: 0, 1 on an I/O error, 2 on a
/// bad zip, a refused member name or a wrong command line.
pub fn cli(args: &[String]) -> u8 {
    let [zip, dest] = args else {
        eprintln!("usage: og setup unzip ZIP DEST");
        return 2;
    };
    match unpack(zip, dest) {
        Ok(()) => 0,
        Err((code, msg)) => {
            eprintln!("og setup unzip: {msg}");
            code
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use og_io::zip::fixture::build;

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-unzip-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn run(dir: &Path, members: &[(&str, &[u8], bool)]) -> u8 {
        fs::write(dir.join("a.zip"), build(members, false)).unwrap();
        cli(&[
            dir.join("a.zip").display().to_string(),
            dir.join("out").display().to_string(),
        ])
    }

    #[test]
    fn unpacks_dirs_files_and_the_last_of_a_name() {
        let d = scratch("ok");
        let rc = run(
            &d,
            &[
                ("top/", b"", false),
                ("top/./x//y.txt", b"deep", true),
                ("top/a.txt", b"one", false),
                ("top/a.txt", b"two", true),
                ("empty/", b"", false),
            ],
        );
        assert_eq!(rc, 0);
        assert_eq!(fs::read(d.join("out/top/x/y.txt")).unwrap(), b"deep");
        assert_eq!(fs::read(d.join("out/top/a.txt")).unwrap(), b"two");
        assert!(d.join("out/empty").is_dir());
    }

    #[test]
    fn a_name_that_climbs_out_is_refused_and_nothing_is_written() {
        for bad in ["../evil.txt", "a/../../evil.txt", "/etc/evil.txt"] {
            let d = scratch("bad");
            let rc = run(&d, &[("fine.txt", b"x", false), (bad, b"y", false)]);
            assert_eq!(rc, 2, "{bad}");
            assert!(!d.join("out").exists(), "{bad}");
            assert!(!d.join("evil.txt").exists(), "{bad}");
        }
    }

    #[test]
    fn a_read_only_file_is_not_replaced() {
        let d = scratch("readonly");
        let out = d.join("out");
        fs::create_dir(&out).unwrap();
        let target = out.join("protected");
        fs::write(&target, b"keep").unwrap();
        let original = target.metadata().unwrap().permissions();
        let mut mode = original.clone();
        mode.set_readonly(true);
        fs::set_permissions(&target, mode).unwrap();
        assert_eq!(run(&d, &[("protected", b"new", false)]), 1);
        assert_eq!(fs::read(&target).unwrap(), b"keep");
        fs::set_permissions(target, original).unwrap();
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn a_full_length_member_name_leaves_room_for_the_temporary_file() {
        let d = scratch("long");
        let name = "x".repeat(255);
        assert_eq!(run(&d, &[(&name, b"complete", false)]), 0);
        assert_eq!(fs::read(d.join("out").join(name)).unwrap(), b"complete");
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn a_damaged_member_exits_2_without_publishing_or_overwriting() {
        let d = scratch("crc");
        let mut z = build(&[("a.txt", b"some content", false)], false);
        z[30 + 5 + 2] ^= 1;
        fs::write(d.join("a.zip"), z).unwrap();
        let out = d.join("out");
        let args = [
            d.join("a.zip").display().to_string(),
            out.display().to_string(),
        ];
        assert_eq!(cli(&args), 2);
        assert_eq!(fs::read_dir(&out).unwrap().count(), 0);

        let target = out.join("a.txt");
        fs::write(&target, b"previous content").unwrap();
        assert_eq!(cli(&args), 2);
        assert_eq!(fs::read(&target).unwrap(), b"previous content");
        assert_eq!(fs::read_dir(&out).unwrap().count(), 1);
    }
}
