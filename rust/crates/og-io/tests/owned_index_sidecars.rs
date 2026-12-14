//! What [`og_io::owned_index`] reads beside a VCF, and how it places a
//! record: a marker or an index that is not a regular file is never read,
//! and a zero-padded POS is placed where a reader looks for it.

#![cfg(unix)]

use og_io::owned_index::{MARKER, index_path, open, own};
use std::fs::{self, File};
use std::io::Write;
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::mpsc;
use std::time::Duration;

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-io-sidecars-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn plus(path: &Path, ext: &str) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(ext);
    PathBuf::from(p)
}

fn bgzip(path: &Path, text: &str) {
    let mut w =
        og_io::bgzf::Writer::new(File::create(path).unwrap(), NonZero::<usize>::MIN).unwrap();
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
}

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n";

/// A pipe with no writer: a read of it never returns.
fn fifo(at: &Path, name: &str) -> PathBuf {
    let p = at.join(name);
    assert!(Command::new("mkfifo").arg(&p).status().unwrap().success());
    p
}

/// `f()` on another thread, or a failure when it has not returned in time.
fn within<T: Send + 'static>(what: &str, f: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(f());
    });
    rx.recv_timeout(Duration::from_secs(10))
        .unwrap_or_else(|_| panic!("{what}: still reading after 10 s"))
}

#[test]
fn a_sidecar_that_is_not_a_regular_file_is_never_read() {
    let d = dir("fifo");
    let vcf = d.join("x.vcf.gz");
    bgzip(
        &vcf,
        &format!("{HEAD}chr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n"),
    );
    let pipe = fifo(&d, "pipe");
    for ext in [MARKER, ".tbi"] {
        own(&vcf).unwrap();
        assert!(index_path(&vcf).is_some());
        // The sidecar becomes a link to the pipe, and then the pipe itself.
        let side = plus(&vcf, ext);
        fs::remove_file(&side).unwrap();
        std::os::unix::fs::symlink(&pipe, &side).unwrap();
        let v = vcf.clone();
        assert_eq!(
            within(&format!("index_path, {ext} links a pipe"), move || {
                index_path(&v)
            }),
            None
        );
        let v = vcf.clone();
        assert!(within(&format!("open, {ext} links a pipe"), move || open(
            &v
        )
        .is_none()));
        fs::remove_file(&side).unwrap();
        fifo(&d, side.file_name().unwrap().to_str().unwrap());
        let v = vcf.clone();
        assert_eq!(
            within(&format!("index_path, {ext} is a pipe"), move || index_path(
                &v
            )),
            None
        );
    }
    fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_zero_padded_pos_is_placed_as_a_reader_reads_it() {
    let d = dir("decimal");
    let vcf = d.join("x.vcf.gz");
    // POS 0133257521 is base 133257521, as every VCF reader reads it; read
    // as C's strtoll with base 0 it would be octal 23945041.
    bgzip(
        &vcf,
        &format!(
            "{HEAD}chr9\t0133257521\t.\tT\tTC\t60\tPASS\t.\tGT\t0/1\n\
             chr9\t133257530\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n"
        ),
    );
    own(&vcf).unwrap();
    let mut r = open(&vcf).unwrap();
    assert_eq!(
        r.query("chr9", 133_257_520, 133_257_521).count(),
        1,
        "padded"
    );
    assert_eq!(
        r.query("chr9", 133_257_529, 133_257_530).count(),
        1,
        "unpadded"
    );
    assert_eq!(r.query("chr9", 23_945_040, 23_945_041).count(), 0, "octal");
    // With no marker, the index built in memory places it the same way.
    fs::remove_file(plus(&vcf, MARKER)).unwrap();
    let mut r = og_io::owned_index::open_or_build(&vcf).unwrap();
    assert_eq!(
        r.query("chr9", 133_257_520, 133_257_521).count(),
        1,
        "built, padded"
    );
    assert_eq!(
        r.query("chr9", 133_257_529, 133_257_530).count(),
        1,
        "built, unpadded"
    );
    fs::remove_dir_all(&d).unwrap();
}
