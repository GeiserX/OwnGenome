//! The temporary names of [`og_io::AtomicFile`]: each process draws its own,
//! and a long target name never makes its temporary name too long.

use og_io::AtomicFile;
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::Command;

const CHILD: &str = "OG_IO_KILLED_RUN_DIR";

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("og-io-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Runs itself again three times as a run that is killed while it writes:
/// the child opens a file and exits without committing or removing it. Each
/// leftover temporary name carries a different nonce, so a later run never
/// tries the names an earlier run left, whatever its pid.
#[test]
fn each_run_draws_its_own_nonce() {
    if let Some(dir) = std::env::var_os(CHILD) {
        let mut f = AtomicFile::create(PathBuf::from(dir).join("out.tsv")).unwrap();
        f.write_all(b"partial\n").unwrap();
        f.flush().unwrap();
        // As if killed: no commit and no drop.
        std::process::exit(0);
    }
    let dir = scratch("nonce");
    let exe = std::env::current_exe().unwrap();
    for _ in 0..3 {
        let status = Command::new(&exe)
            .args([
                "--exact",
                "each_run_draws_its_own_nonce",
                "--test-threads=1",
            ])
            .env(CHILD, &dir)
            .status()
            .unwrap();
        assert!(status.success());
    }
    let mut nonces: Vec<String> = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .map(|name| {
            let rest = name
                .strip_prefix(".out.tsv.tmp-")
                .unwrap_or_else(|| panic!("{name} is not a temporary name of out.tsv"));
            // <pid>-<nonce>-<n>
            let parts: Vec<&str> = rest.split('-').collect();
            assert_eq!(parts.len(), 3, "{name}");
            parts[1].to_owned()
        })
        .collect();
    assert_eq!(nonces.len(), 3, "each child leaves one file");
    nonces.sort();
    nonces.dedup();
    assert_eq!(nonces.len(), 3, "two runs drew the same nonce");
    // A write after the killed runs still works.
    let mut f = AtomicFile::create(dir.join("out.tsv")).unwrap();
    f.write_all(b"new\n").unwrap();
    f.commit().unwrap();
    assert_eq!(fs::read_to_string(dir.join("out.tsv")).unwrap(), "new\n");
    fs::remove_dir_all(&dir).unwrap();
}

/// A target whose own name fits in 255 bytes is written, however little
/// room that leaves for the temporary name's suffix.
#[test]
fn a_long_target_name_is_written() {
    let dir = scratch("long");
    for len in [200, 240, 250, 255] {
        let target = dir.join("a".repeat(len));
        let mut f =
            AtomicFile::create(&target).unwrap_or_else(|e| panic!("a {len}-byte target name: {e}"));
        f.write_all(b"new\n").unwrap();
        f.commit().unwrap();
        assert_eq!(fs::read_to_string(&target).unwrap(), "new\n");
    }
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        4,
        "a temporary file is left"
    );
    fs::remove_dir_all(&dir).unwrap();
}
