//! [`og_io::AtomicFile`] creates its temporary file and never opens one that
//! is already there. This is the only test in its binary, so the temporary
//! names this process tries next are known: a first file shows the
//! `.<target>.tmp-<pid>-<nonce>-<n>` it was given, and the next file tries
//! `<n> + 1`, then `<n> + 2`.

use og_io::AtomicFile;
use std::fs;
use std::io::Write;
use std::os::unix::fs::symlink;

#[test]
fn a_link_at_the_temporary_name_is_left_alone() {
    let pid = std::process::id();
    let dir = std::env::temp_dir().join(format!("og-io-planted-{pid}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let target = dir.join("out.tsv");
    let other = dir.join("other.tsv");
    fs::write(&other, "keep\n").unwrap();
    let missing = dir.join("missing.tsv");
    // The nonce and counter of this process, read off a first file's name.
    let first = AtomicFile::create(dir.join("probe")).unwrap();
    let name = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .find(|n| n.starts_with(".probe.tmp-"))
        .expect("the first file's temporary name");
    drop(first);
    let rest = name
        .strip_prefix(&format!(".probe.tmp-{pid}-"))
        .unwrap_or_else(|| panic!("{name} does not carry this pid"));
    let (nonce, n) = rest.rsplit_once('-').expect("<nonce>-<n>");
    let n: u64 = n.parse().unwrap();
    // Links at the next two names this process tries, and at the names
    // 1.0.0 (`.<target>.tmp-<pid>-<n>`) and releases before it
    // (`.<target>.tmp-<pid>`) used.
    let planted = [
        (format!(".out.tsv.tmp-{pid}"), &other),
        (format!(".out.tsv.tmp-{pid}-0"), &other),
        (format!(".out.tsv.tmp-{pid}-{nonce}-{}", n + 1), &other),
        (format!(".out.tsv.tmp-{pid}-{nonce}-{}", n + 2), &missing),
    ];
    for (name, to) in &planted {
        symlink(to, dir.join(name)).unwrap();
    }

    let mut f = AtomicFile::create(&target).unwrap();
    f.write_all(b"new\n").unwrap();
    f.commit().unwrap();

    assert_eq!(fs::read_to_string(&other).unwrap(), "keep\n");
    assert!(
        !missing.exists(),
        "a file was created through a dangling link"
    );
    assert!(
        !fs::symlink_metadata(&target)
            .unwrap()
            .file_type()
            .is_symlink()
    );
    assert_eq!(fs::read_to_string(&target).unwrap(), "new\n");
    for (name, to) in &planted {
        assert_eq!(
            &fs::read_link(dir.join(name)).unwrap(),
            *to,
            "{name} changed"
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}
