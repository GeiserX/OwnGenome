//! Opening a file once and checking what was opened, never a path that is
//! opened again after the check. A path can change in between: a file that
//! was checked can turn into a pipe, whose open never returns, or into a
//! link to a file somewhere else.

use std::fs::{self, File};
use std::io;
use std::path::Path;

/// `path` opened for reading, with its metadata, when it is a regular file
/// (a link to one counts); anything else is an error. The type is checked
/// on the descriptor. The open never waits (`O_NONBLOCK`), as the open of a
/// pipe with no writer would, and the flag is cleared again once the file
/// is known to be regular, so it is read as any file is.
pub fn open_regular(path: &Path) -> io::Result<(File, fs::Metadata)> {
    #[cfg(unix)]
    let file = {
        use rustix::fs::OFlags;
        use std::os::unix::fs::OpenOptionsExt;
        fs::OpenOptions::new()
            .read(true)
            .custom_flags(OFlags::NONBLOCK.bits() as i32)
            .open(path)?
    };
    #[cfg(not(unix))]
    let file = File::open(path)?;
    regular(file, path)
}

/// `file`, opened from `path` without waiting, when it is a regular file.
fn regular(file: File, path: &Path) -> io::Result<(File, fs::Metadata)> {
    let m = file.metadata()?;
    if !m.is_file() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a regular file", path.display()),
        ));
    }
    #[cfg(unix)]
    {
        use rustix::fs::{OFlags, fcntl_getfl, fcntl_setfl};
        fcntl_setfl(&file, fcntl_getfl(&file)? - OFlags::NONBLOCK)?;
    }
    Ok((file, m))
}

fn refused(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::PermissionDenied,
        format!("{} is outside its folder", path.display()),
    )
}

/// [`open_regular`] of a `path` that lies inside every folder of `roots`,
/// its links followed. A link that stays inside is fine; one that leaves is
/// refused.
///
/// The path is resolved once. The resolved path has no link left in it, so
/// it is then opened one folder at a time from the outermost root, and a
/// link met on the way was put there since: the open fails. The descriptor
/// is therefore of a file at that place inside the roots, whatever happens
/// to the path meanwhile.
pub fn open_within(path: &Path, roots: &[&Path]) -> io::Result<(File, fs::Metadata)> {
    let real = path.canonicalize()?;
    let mut top = None;
    for root in roots {
        let root = root.canonicalize()?;
        if !real.starts_with(&root) {
            return Err(refused(path));
        }
        // Every root holds `real`, so each holds or is held by the others.
        if top.as_ref().is_none_or(|t| root < *t) {
            top = Some(root);
        }
    }
    below(path, &real, &top.ok_or_else(|| refused(path))?)
}

/// [`open_within`] one folder that the caller resolved earlier. `root` is
/// not resolved again: when it, or a folder above it, has turned into a link
/// since, nothing is opened.
pub fn open_under(path: &Path, root: &Path) -> io::Result<(File, fs::Metadata)> {
    below(path, &path.canonicalize()?, root)
}

/// `real`, the resolved `path`, opened below the resolved folder `top`.
fn below(path: &Path, real: &Path, top: &Path) -> io::Result<(File, fs::Metadata)> {
    let rel = real.strip_prefix(top).map_err(|_| refused(path))?;
    regular(open_below(top, rel)?, path)
}

/// Whether `e` says that a file lies outside the folder it must lie in, not
/// that the system could not open it.
pub fn is_outside(e: &io::Error) -> bool {
    e.kind() == io::ErrorKind::PermissionDenied && e.raw_os_error().is_none()
}

/// `top/rel` opened for reading without following a link at `top` or below
/// it, and without waiting on a pipe. `top` is a resolved path; when a folder
/// above it has turned into a link since, the folder that was opened has
/// another path, and that is refused.
#[cfg(unix)]
fn open_below(top: &Path, rel: &Path) -> io::Result<File> {
    use rustix::fs::{Mode, OFlags, open, openat};
    // To go through a folder needs no right to list it, where the system
    // has a flag for that.
    #[cfg(any(target_os = "linux", target_os = "android"))]
    let through = OFlags::PATH;
    // macOS: O_EXEC, which with O_DIRECTORY is O_SEARCH. rustix has no name
    // for it.
    #[cfg(target_vendor = "apple")]
    let through = OFlags::from_bits_retain(0x4000_0000);
    #[cfg(not(any(target_os = "linux", target_os = "android", target_vendor = "apple")))]
    let through = OFlags::RDONLY;
    let folder = through | OFlags::DIRECTORY | OFlags::NOFOLLOW | OFlags::CLOEXEC;
    let file = OFlags::RDONLY | OFlags::NONBLOCK | OFlags::NOFOLLOW | OFlags::CLOEXEC;
    let mut at = open(top, folder, Mode::empty())?;
    if real_path(&at)? != top {
        return Err(refused(&top.join(rel)));
    }
    let mut parts = rel.components().peekable();
    while let Some(part) = parts.next() {
        let flags = if parts.peek().is_some() { folder } else { file };
        at = openat(&at, part.as_os_str(), flags, Mode::empty())?;
    }
    Ok(at.into())
}

/// The path the kernel gives for an open folder, with every link resolved.
#[cfg(target_os = "linux")]
fn real_path(fd: &std::os::fd::OwnedFd) -> io::Result<std::path::PathBuf> {
    use std::os::fd::AsRawFd;
    // The system's own error would say that the file does not exist.
    fs::read_link(format!("/proc/self/fd/{}", fd.as_raw_fd()))
        .map_err(|_| io::Error::other("cannot check the folder of the file: /proc is not mounted"))
}

/// The path the kernel gives for an open folder, with every link resolved.
#[cfg(target_vendor = "apple")]
fn real_path(fd: &std::os::fd::OwnedFd) -> io::Result<std::path::PathBuf> {
    use std::os::unix::ffi::OsStringExt;
    let path = rustix::fs::getpath(fd)?.into_bytes();
    Ok(std::ffi::OsString::from_vec(path).into())
}

/// No way to ask: the file is refused.
#[cfg(all(unix, not(any(target_os = "linux", target_vendor = "apple"))))]
fn real_path(_: &std::os::fd::OwnedFd) -> io::Result<std::path::PathBuf> {
    Err(io::ErrorKind::Unsupported.into())
}

/// Without `openat` the resolved path is opened by its name.
#[cfg(not(unix))]
fn open_below(top: &Path, rel: &Path) -> io::Result<File> {
    File::open(top.join(rel))
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use crate::scratch::ScratchDir;
    use std::io::Read;
    use std::os::unix::fs::symlink;

    fn text(opened: io::Result<(File, fs::Metadata)>) -> io::Result<String> {
        let mut s = String::new();
        opened?.0.read_to_string(&mut s)?;
        Ok(s)
    }

    /// `root/run/in/f` and `root/other/f` inside, `out/f` outside.
    fn tree() -> ScratchDir {
        let d = ScratchDir::new("og-confined");
        for (dir, body) in [
            ("root/run/in", "in"),
            ("root/other", "other"),
            ("out", "out"),
        ] {
            fs::create_dir_all(d.join(dir)).unwrap();
            fs::write(d.join(dir).join("f"), body).unwrap();
        }
        d
    }

    #[test]
    fn only_a_file_inside_every_root_is_opened() {
        let d = tree();
        let (root, run) = (d.join("root"), d.join("root/run"));
        let open = |p: &str, roots: &[&Path]| text(open_within(&d.join(p), roots));
        assert_eq!(open("root/run/in/f", &[&root, &run]).unwrap(), "in");
        assert_eq!(open("root/run/in/f", &[&run, &root]).unwrap(), "in");
        // Inside one root and not the other, inside none, and no root.
        for roots in [&[&*root, &*run][..], &[&run, &root]] {
            let e = open("root/other/f", roots).unwrap_err();
            assert_eq!(e.kind(), io::ErrorKind::PermissionDenied);
        }
        assert!(open("out/f", &[&root]).is_err());
        assert!(open("root/run/in/f", &[]).is_err());
        // A link that stays inside is followed, as a file and as a folder,
        // and so is a link to the root itself; one that leaves is refused.
        symlink("in/f", run.join("near")).unwrap();
        symlink("in", run.join("folder")).unwrap();
        symlink("root", d.join("alias")).unwrap();
        symlink("../../out/f", run.join("far")).unwrap();
        symlink("../../out", run.join("away")).unwrap();
        assert_eq!(open("root/run/near", &[&root, &run]).unwrap(), "in");
        assert_eq!(open("root/run/folder/f", &[&run]).unwrap(), "in");
        assert_eq!(open("alias/run/in/f", &[&d.join("alias")]).unwrap(), "in");
        assert!(open("root/run/far", &[&root]).is_err());
        assert!(open("root/run/away/f", &[&root]).is_err());
        // A folder, the root itself and a missing file are no file.
        assert!(open("root/run", &[&root]).is_err());
        assert!(open("root", &[&root]).is_err());
        let e = open("root/run/none", &[&root]).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::NotFound);
    }

    /// A folder that can be entered and not listed (mode 0111) is no
    /// obstacle, as the root and on the way.
    #[test]
    #[cfg(any(target_os = "linux", target_vendor = "apple"))]
    fn a_folder_that_cannot_be_listed_is_gone_through() {
        use std::os::unix::fs::PermissionsExt;
        let d = tree();
        let (root, run) = (d.join("root"), d.join("root/run"));
        let mode = |m| {
            for dir in [&run, &root] {
                fs::set_permissions(dir, fs::Permissions::from_mode(m)).unwrap();
            }
        };
        mode(0o111);
        let got = text(open_within(&run.join("in/f"), &[&root, &run]));
        let link = symlink("f", d.join("root/run/in/near"))
            .and_then(|()| text(open_within(&run.join("in/near"), &[&run])));
        // The folders are listed again before the check, so that they can be
        // removed when it fails.
        for dir in [&root, &run] {
            fs::set_permissions(dir, fs::Permissions::from_mode(0o755)).unwrap();
        }
        assert_eq!(got.unwrap(), "in");
        assert_eq!(link.unwrap(), "in");
    }

    /// What a swap between the resolving and the open leaves behind: a link
    /// in the place of the file, of a folder on the way, of the root or of a
    /// folder above the root is not followed.
    #[test]
    fn a_link_put_in_the_way_after_the_path_was_resolved_is_not_followed() {
        let d = tree();
        let d = d.canonicalize().unwrap();
        let root = d.join("root/run");
        let rel = Path::new("in/f");
        let read = || text(open_below(&root, rel).and_then(|f| regular(f, rel)));
        assert_eq!(read().unwrap(), "in");
        for (part, target) in [
            ("root/run/in/f", "out/f"),
            ("root/run/in", "out"),
            ("root/run", "root/run.kept"),
            ("root", "root.kept"),
        ] {
            let (at, kept) = (d.join(part), d.join(format!("{part}.kept")));
            fs::rename(&at, &kept).unwrap();
            symlink(d.join(target), &at).unwrap();
            assert!(
                fs::read(root.join(rel)).is_ok(),
                "control: {part} is a link to follow"
            );
            assert!(read().is_err(), "{part}");
            fs::remove_file(&at).unwrap();
            fs::rename(&kept, &at).unwrap();
        }
        assert_eq!(read().unwrap(), "in");
    }

    /// The kernel's path of a folder is its resolved path also below a temp
    /// folder that is a link (`/tmp` and `/var` on macOS), and for a name
    /// with "ñ" as one letter or as "n" and a tilde. macOS finds either name
    /// by the other.
    #[test]
    fn a_folder_is_opened_whatever_its_path_and_name() {
        let temp = ScratchDir::new("og-name");
        let base = Path::new("/tmp").join(temp.file_name().unwrap());
        let made = fs::create_dir(&base).is_ok();
        for parent in [&*temp, &*base] {
            for (name, other) in [
                ("ma\u{f1}ana", "man\u{303}ana"),
                ("man\u{303}ana", "ma\u{f1}ana"),
            ] {
                let run = parent.join(name);
                fs::create_dir(&run).unwrap();
                fs::write(run.join("f"), name).unwrap();
                let asked = if cfg!(target_vendor = "apple") {
                    [name, other]
                } else {
                    [name, name]
                };
                for asked in asked {
                    let run = parent.join(asked);
                    let real = run.canonicalize().unwrap();
                    assert_eq!(text(open_within(&run.join("f"), &[&run])).unwrap(), name);
                    assert_eq!(text(open_under(&run.join("f"), &real)).unwrap(), name);
                }
                fs::remove_dir_all(&run).unwrap();
            }
        }
        if made {
            fs::remove_dir(&base).unwrap();
        }
    }

    /// The folder a caller resolved once turns into a link to another one:
    /// a file there is not a file of the folder.
    #[test]
    fn a_resolved_folder_that_turns_into_a_link_is_refused() {
        let d = tree();
        let root = d.join("root/run").canonicalize().unwrap();
        let file = root.join("in/f");
        assert_eq!(text(open_under(&file, &root)).unwrap(), "in");
        let e = open_under(&d.join("out/f"), &root).unwrap_err();
        assert!(is_outside(&e), "{e}");
        fs::rename(&root, d.join("kept")).unwrap();
        fs::create_dir(d.join("out/in")).unwrap();
        fs::write(d.join("out/in/f"), "out").unwrap();
        symlink(d.join("out"), &root).unwrap();
        // Control: resolved again, the folder is the other one.
        assert_eq!(text(open_within(&file, &[&root])).unwrap(), "out");
        assert!(is_outside(&open_under(&file, &root).unwrap_err()));
        // The system's own refusal is told apart.
        assert!(!is_outside(&io::Error::from_raw_os_error(13)));
    }

    #[test]
    fn a_pipe_is_refused_at_once() {
        let d = tree();
        let pipe = d.join("root/pipe");
        let made = std::process::Command::new("mkfifo").arg(&pipe).status();
        assert!(made.unwrap().success());
        let (tx, rx) = std::sync::mpsc::channel();
        let root = d.join("root");
        std::thread::spawn(move || {
            let opened = [open_regular(&pipe), open_within(&pipe, &[&root])];
            let _ = tx.send(opened.map(|r| r.is_err()));
        });
        let got = rx.recv_timeout(std::time::Duration::from_secs(10));
        assert_eq!(got.expect("still waiting on the pipe"), [true, true]);
    }
}
