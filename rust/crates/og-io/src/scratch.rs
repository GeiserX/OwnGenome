//! A new, empty folder for one test.
//!
//! A folder named by the process ID alone is not new: two containers that
//! share one `TMPDIR` can get the same ID, and a run that was killed leaves
//! its files behind, so a test would read what an earlier run wrote.
//! [`new_dir`] makes a folder that did not exist before, and [`ScratchDir`]
//! also removes it when the test ends, passed or failed.

use std::ffi::OsStr;
use std::fs;
use std::io;
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

/// Makes a folder in the temp folder whose name starts with `prefix`. It is
/// new: a name that is already taken is never used. The caller removes it.
pub fn new_dir(prefix: &str) -> PathBuf {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let parent = std::env::temp_dir();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    new_dir_in(&parent, || {
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        format!("{prefix}-{}-{nanos:x}-{n}", std::process::id())
    })
}

/// The first folder `name` gives that is not there yet. `create_dir` fails
/// on a taken name, so no check and no removal comes before it.
fn new_dir_in(parent: &Path, mut name: impl FnMut() -> String) -> PathBuf {
    loop {
        let dir = parent.join(name());
        match fs::create_dir(&dir) {
            Ok(()) => return dir,
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {}
            Err(e) => panic!("cannot make {}: {e}", dir.display()),
        }
    }
}

/// A folder of [`new_dir`], removed with all it holds when this is dropped.
#[derive(Debug)]
pub struct ScratchDir(PathBuf);

impl ScratchDir {
    pub fn new(prefix: &str) -> ScratchDir {
        ScratchDir(new_dir(prefix))
    }
}

impl Drop for ScratchDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Deref for ScratchDir {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for ScratchDir {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<OsStr> for ScratchDir {
    fn as_ref(&self) -> &OsStr {
        self.0.as_os_str()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_folder_an_earlier_run_left_is_never_used() {
        let base = ScratchDir::new("og-scratch-taken");
        fs::create_dir(base.join("x-0")).unwrap();
        fs::write(base.join("x-0/eof.vcf.gz.tbi"), "an earlier run").unwrap();
        let mut n = 0;
        let got = new_dir_in(&base, || {
            n += 1;
            format!("x-{}", n - 1)
        });
        assert_eq!(got, base.join("x-1"));
        assert_eq!(fs::read_dir(&got).unwrap().count(), 0);
        assert!(base.join("x-0/eof.vcf.gz.tbi").is_file());
    }

    #[test]
    fn each_folder_is_its_own_and_goes_with_its_owner() {
        let (a, b) = (ScratchDir::new("og-scratch"), ScratchDir::new("og-scratch"));
        assert_ne!(*a, *b);
        fs::write(a.join("f"), "x").unwrap();
        let (pa, pb) = (a.to_path_buf(), b.to_path_buf());
        drop(a);
        assert!(!pa.exists() && pb.is_dir());
        let failed = std::panic::catch_unwind(move || {
            let _b = b;
            panic!("a failed test");
        });
        assert!(failed.is_err() && !pb.exists());
    }
}
