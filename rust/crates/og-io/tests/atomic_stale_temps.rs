//! Temporary files that killed runs of [`og_io::AtomicFile`] left behind never
//! stop the next write. In a container og often runs as pid 1 on every run,
//! so an earlier run's temporary names carry this process's pid. This is the
//! only test in its binary, so the counter in this process's names starts at
//! 0, as it does in a new og process. That every run draws its own nonce,
//! so names an earlier run left in today's form are not tried again, is
//! `atomic_temp_names.rs`.

use og_io::AtomicFile;
use std::fs;
use std::io::Write;

#[test]
fn stale_temporary_files_of_the_same_pid_do_not_block_a_write() {
    let pid = std::process::id();
    let dir = std::env::temp_dir().join(format!("og-io-stale-{pid}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let target = dir.join("out.tsv");
    // 128 killed runs with this pid: more names than one write tries, in the
    // name form of 1.0.0 (`.<target>.tmp-<pid>-<n>`) and of releases before
    // it (`.<target>.tmp-<pid>`).
    let mut stale: Vec<String> = (0..128)
        .map(|n| format!(".out.tsv.tmp-{pid}-{n}"))
        .collect();
    stale.push(format!(".out.tsv.tmp-{pid}"));
    for name in &stale {
        fs::write(dir.join(name), "partial\n").unwrap();
    }

    let mut f = AtomicFile::create(&target).expect("a write after 128 killed runs");
    f.write_all(b"new\n").unwrap();
    f.commit().unwrap();

    assert_eq!(fs::read_to_string(&target).unwrap(), "new\n");
    // The stale files are left as they were; only the target was added.
    for name in &stale {
        assert_eq!(
            fs::read_to_string(dir.join(name)).unwrap(),
            "partial\n",
            "{name} changed"
        );
    }
    assert_eq!(fs::read_dir(&dir).unwrap().count(), stale.len() + 1);
    fs::remove_dir_all(&dir).unwrap();
}
