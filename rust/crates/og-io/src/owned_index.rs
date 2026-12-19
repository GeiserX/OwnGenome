//! The one way og reads a VCF through an index: only an index og built
//! itself, for exactly the file it is about to read.
//!
//! An index found beside a VCF proves nothing about that VCF. It can be
//! older than the file, written in the same second, or newer and still
//! belong to another file. Read through such an index, a region it does
//! not cover comes back empty, with no error. So og never reads one.
//!
//! [`own`] reads a BGZF VCF once, builds its `.tbi` ([`crate::tabix_write`])
//! and writes a marker beside it, `VCF.og-index`. The marker records the
//! identity of the file the index was built from (device, inode, size,
//! modification and change time) and the SHA-256 of the index bytes.
//! [`open`] reads through the index only when the marker is there, the
//! file it opens has that identity, and the index has that digest; the
//! file is checked on the descriptor it then reads. Anything else, a
//! missing or different marker, another file, another index, gives `None`,
//! and the caller reads the whole file. A reader with no whole-file way
//! calls [`open_or_build`], which then builds the index in memory.
//!
//! The wrappers write the marker beside their private copy of an input
//! (`scripts/lib/companion-input.sh`), never beside the user's file.
//! `tests/index_gate.rs` fails when a crate other than this one opens an
//! index by another way.

use std::fs::{self, File};
use std::io::{self, BufReader, Read};
use std::num::NonZero;
use std::path::{Path, PathBuf};

use sha2::{Digest, Sha256};

use crate::{bgzf, tabix, tabix_write, write_atomic};

/// The marker's suffix, after the VCF's own name.
pub const MARKER: &str = ".og-index";

fn plus(path: &Path, ext: &str) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(ext);
    PathBuf::from(p)
}

/// What names one version of one file: a file rewritten in place gets a
/// new change time, which no program can set back.
#[cfg(unix)]
fn identity(m: &fs::Metadata) -> Option<String> {
    use std::os::unix::fs::MetadataExt;
    m.is_file().then(|| {
        format!(
            "dev {}\nino {}\nsize {}\nmtime {}.{:09}\nctime {}.{:09}\n",
            m.dev(),
            m.ino(),
            m.size(),
            m.mtime(),
            m.mtime_nsec(),
            m.ctime(),
            m.ctime_nsec()
        )
    })
}

/// Without inodes there is no identity to check: no index is trusted.
#[cfg(not(unix))]
fn identity(_: &fs::Metadata) -> Option<String> {
    None
}

/// The marker for `index` (its file name and bytes) built from a file of
/// identity `id`.
fn marker(id: &str, index: &Path, bytes: &[u8]) -> String {
    let name = index.file_name().map(|n| n.to_string_lossy().into_owned());
    let hex: String = Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    format!(
        "og-index 1\nindex {}\nsha256 {hex}\n{id}",
        name.unwrap_or_default()
    )
}

/// Builds the `.tbi` of the BGZF VCF `vcf` from its bytes and writes it,
/// with the marker [`open`] checks, beside `vcf`. An index already there
/// is replaced. Refused, with nothing trusted: a file that is not BGZF, or
/// that changes while it is read.
pub fn own(vcf: &Path) -> io::Result<()> {
    let marker_path = plus(vcf, MARKER);
    match fs::remove_file(&marker_path) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
        _ => {}
    }
    let (file, m) = open_regular(vcf)?;
    let changed = || io::Error::other("the file changed while it was indexed");
    let before = identity(&m).ok_or_else(changed)?;
    let built = tabix_write::build_decimal(BufReader::with_capacity(1 << 16, &file))?;
    // The descriptor read and the path still name the same, unchanged file.
    if identity(&file.metadata()?).as_ref() != Some(&before)
        || identity(&fs::metadata(vcf)?).as_ref() != Some(&before)
    {
        return Err(changed());
    }
    let mut w = bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN)?;
    built.write_to(&mut w)?;
    let bytes = w.finish()?;
    let tbi = plus(vcf, ".tbi");
    write_atomic(&tbi, &bytes)?;
    write_atomic(&marker_path, marker(&before, &tbi, &bytes).as_bytes())
}

/// `path` opened for reading, with its metadata, when it is a regular file
/// (a link to one counts); anything else is an error. The type is checked
/// on the descriptor, never on the path first: a path checked and then
/// opened can be swapped for a pipe in between, and the open of a pipe
/// with no writer never returns. So the open never waits (`O_NONBLOCK`),
/// and the flag is cleared again once the file is known to be regular, so
/// it is read as any file is.
fn open_regular(path: &Path) -> io::Result<(File, fs::Metadata)> {
    #[cfg(unix)]
    let file = {
        use rustix::fs::{OFlags, fcntl_getfl, fcntl_setfl};
        use std::os::unix::fs::OpenOptionsExt;
        let file = fs::OpenOptions::new()
            .read(true)
            .custom_flags(OFlags::NONBLOCK.bits() as i32)
            .open(path)?;
        if file.metadata()?.is_file() {
            fcntl_setfl(&file, fcntl_getfl(&file)? - OFlags::NONBLOCK)?;
        }
        file
    };
    #[cfg(not(unix))]
    let file = File::open(path)?;
    let m = file.metadata()?;
    if !m.is_file() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a regular file", path.display()),
        ));
    }
    Ok((file, m))
}

/// A caller's folder policy: it gets the real path of each file opened,
/// read from the descriptor, and says whether that file may be read.
type Allow<'a> = Option<&'a dyn Fn(&Path) -> bool>;

/// Where the open `file` lies, read from its descriptor: the path it was
/// opened by may have changed since.
#[cfg(any(target_os = "linux", target_os = "android"))]
fn real_path(file: &File) -> Option<PathBuf> {
    use std::os::fd::AsRawFd;
    fs::read_link(format!("/proc/self/fd/{}", file.as_raw_fd())).ok()
}

#[cfg(target_vendor = "apple")]
fn real_path(file: &File) -> Option<PathBuf> {
    use std::os::unix::ffi::OsStringExt;
    let path = rustix::fs::getpath(file).ok()?;
    Some(PathBuf::from(std::ffi::OsString::from_vec(
        path.into_bytes(),
    )))
}

/// No way to read it: no confined file is read.
#[cfg(not(any(target_os = "linux", target_os = "android", target_vendor = "apple")))]
fn real_path(_: &File) -> Option<PathBuf> {
    None
}

/// [`open_regular`], and then, under a folder policy, the file the
/// descriptor names must be one `allow` accepts. A path checked and then
/// opened can be swapped in between for a link out of the folder; the
/// file actually opened cannot.
fn open_allowed(path: &Path, allow: Allow<'_>) -> io::Result<(File, fs::Metadata)> {
    let (file, m) = open_regular(path)?;
    if let Some(allow) = allow
        && !real_path(&file).is_some_and(|real| allow(&real))
    {
        return Err(io::Error::new(
            io::ErrorKind::PermissionDenied,
            format!("{} lies out of the folder", path.display()),
        ));
    }
    Ok((file, m))
}

/// The bytes of `path` when it is a regular file `allow` accepts, or
/// `None`, read up to its size: a device can be endless.
fn read_regular(path: &Path, allow: Allow<'_>) -> Option<Vec<u8>> {
    let (file, m) = open_allowed(path, allow).ok()?;
    let mut bytes = Vec::new();
    file.take(m.len()).read_to_end(&mut bytes).ok()?;
    Some(bytes)
}

/// The data file, opened, and the bytes and path of its index, when the
/// marker beside `vcf` vouches for both. Each of the three is opened once,
/// and the policy is checked on that descriptor.
fn checked(vcf: &Path, allow: Allow<'_>) -> Option<(File, Vec<u8>, PathBuf)> {
    let written = read_regular(&plus(vcf, MARKER), allow)?;
    let (file, m) = open_allowed(vcf, allow).ok()?;
    let id = identity(&m)?;
    let tbi = plus(vcf, ".tbi");
    let bytes = read_regular(&tbi, allow)?;
    (written == marker(&id, &tbi, &bytes).as_bytes()).then_some((file, bytes, tbi))
}

/// `vcf` opened for region queries through the index og built for it, or
/// `None`: then read the whole file.
pub fn open(vcf: &Path) -> Option<tabix::Reader> {
    reader(checked(vcf, None)?)
}

/// [`open`] for a caller that confines reads to a folder: the VCF, its
/// index and the marker are each read only when `allow` accepts the real
/// path of the file opened, taken from its descriptor. A file that lies
/// out of the folder, even one a link swapped in after the caller's own
/// check points to, gives `None`.
pub fn open_within(vcf: &Path, allow: &dyn Fn(&Path) -> bool) -> Option<tabix::Reader> {
    reader(checked(vcf, Some(allow))?)
}

fn reader((file, bytes, _): (File, Vec<u8>, PathBuf)) -> Option<tabix::Reader> {
    let mut raw = Vec::new();
    crate::reader(io::Cursor::new(bytes))
        .ok()?
        .read_to_end(&mut raw)
        .ok()?;
    let index = tabix::Index::parse(&raw).ok()?;
    (index.conf().preset == tabix::Preset::Vcf).then(|| tabix::Reader::from_parts(file, index))
}

/// For a reader that has no whole-file way: `vcf` opened for region
/// queries through the index og built for it, or else through an index og
/// builds now, in memory, from the bytes of the open file (one pass). The
/// file still needs a `.tbi` or `.csi` beside it, as these readers always
/// did, but that index is never read. Beside a `.csi` the built index is a
/// `.csi` too, so records past the 2^29 of a `.tbi` are held.
pub fn open_or_build(vcf: &Path) -> io::Result<tabix::Reader> {
    if let Some(reader) = open(vcf) {
        return Ok(reader);
    }
    let csi = plus(vcf, ".csi").is_file();
    if !csi && !plus(vcf, ".tbi").is_file() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("{} has no .tbi or .csi index beside it", vcf.display()),
        ));
    }
    let (file, _) = open_regular(vcf)?;
    let input = BufReader::with_capacity(1 << 16, &file);
    let built = match csi {
        true => tabix_write::build_decimal_csi(input)?,
        false => tabix_write::build_decimal(input)?,
    };
    let index = tabix::Index::parse(&built.into_bytes())?;
    Ok(tabix::Reader::from_parts(file, index))
}

/// The files [`open`] and [`index_path`] read beside `vcf`: its index and
/// its marker. A caller that confines reads to a folder checks these
/// first, and reads through [`open_within`] or [`index_path_within`].
pub fn sidecars(vcf: &Path) -> [PathBuf; 2] {
    [plus(vcf, ".tbi"), plus(vcf, MARKER)]
}

/// The path of the index og built for `vcf`, for a reader outside og (the
/// genome viewer), or `None`.
pub fn index_path(vcf: &Path) -> Option<PathBuf> {
    checked(vcf, None).map(|(_, _, tbi)| tbi)
}

/// [`index_path`] under a folder policy, as [`open_within`] checks it.
pub fn index_path_within(vcf: &Path, allow: &dyn Fn(&Path) -> bool) -> Option<PathBuf> {
    checked(vcf, Some(allow)).map(|(_, _, tbi)| tbi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::time::Duration;

    fn dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-owned-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn bgzip(path: &Path, text: &str) {
        let mut w = bgzf::Writer::new(File::create(path).unwrap(), NonZero::<usize>::MIN).unwrap();
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
    }

    const HEAD: &str =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n";
    const CHR1: &str = "chr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
    const CHR2: &str = "chr2\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";

    fn chr2(vcf: &Path) -> Option<usize> {
        open(vcf).map(|mut r| r.query("chr2", 199, 200).count())
    }

    #[test]
    fn an_owned_index_is_read() {
        let d = dir("read");
        let vcf = d.join("x.vcf.gz");
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        own(&vcf).unwrap();
        assert_eq!(chr2(&vcf), Some(1));
        assert_eq!(index_path(&vcf), Some(d.join("x.vcf.gz.tbi")));
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn an_index_og_did_not_build_for_this_file_is_never_read() {
        let d = dir("never");
        let pause = || std::thread::sleep(Duration::from_millis(30));
        let vcf = d.join("x.vcf.gz");
        // An index of a chr1-only file, then the file gains chr2.
        bgzip(&vcf, &format!("{HEAD}{CHR1}"));
        own(&vcf).unwrap();
        let (tbi, mark) = (plus(&vcf, ".tbi"), plus(&vcf, MARKER));
        let (old_tbi, old_mark) = (fs::read(&tbi).unwrap(), fs::read(&mark).unwrap());
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        // Whatever the index's age, the old marker no longer matches.
        let t = fs::metadata(&vcf).unwrap().modified().unwrap();
        for at in [t - Duration::from_secs(60), t, t + Duration::from_secs(60)] {
            File::options()
                .write(true)
                .open(&tbi)
                .unwrap()
                .set_modified(at)
                .unwrap();
            assert!(open(&vcf).is_none());
        }
        // No marker: never read, even with a fresh index.
        own(&vcf).unwrap();
        fs::remove_file(&mark).unwrap();
        assert!(open(&vcf).is_none());
        // A marker that names another index.
        own(&vcf).unwrap();
        fs::write(&tbi, &old_tbi).unwrap();
        assert!(open(&vcf).is_none());
        // The marker of another file, moved beside this one.
        own(&vcf).unwrap();
        fs::write(&mark, &old_mark).unwrap();
        assert!(open(&vcf).is_none());
        // A copy of the file with its index and marker: another inode.
        own(&vcf).unwrap();
        let copy = d.join("y.vcf.gz");
        fs::copy(&vcf, &copy).unwrap();
        fs::copy(&tbi, plus(&copy, ".tbi")).unwrap();
        fs::copy(&mark, plus(&copy, MARKER)).unwrap();
        assert!(open(&copy).is_none());
        // The file rewritten in place with its size and times put back.
        assert_eq!(chr2(&vcf), Some(1));
        let m = fs::metadata(&vcf).unwrap();
        pause();
        let body = fs::read(&vcf).unwrap();
        let f = File::options().write(true).open(&vcf).unwrap();
        (&f).write_all(&body).unwrap();
        f.set_modified(m.modified().unwrap()).unwrap();
        drop(f);
        assert_eq!(fs::metadata(&vcf).unwrap().len(), m.len());
        assert!(open(&vcf).is_none());
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn open_or_build_never_reads_the_index_beside_the_file() {
        let d = dir("build");
        let vcf = d.join("x.vcf.gz");
        bgzip(&vcf, &format!("{HEAD}{CHR1}"));
        let stale = tabix_write::build(File::open(&vcf).unwrap()).unwrap();
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        // No index beside it: refused, as before.
        let e = open_or_build(&vcf).err().unwrap();
        assert!(
            e.to_string()
                .contains("has no .tbi or .csi index beside it"),
            "{e}"
        );
        // The index of the chr1-only file beside it is not read.
        stale.write_tbi(&plus(&vcf, ".tbi"), true).unwrap();
        let mut r = open_or_build(&vcf).unwrap();
        assert_eq!(r.query("chr2", 199, 200).count(), 1);
        fs::remove_dir_all(&d).unwrap();
    }

    fn mkfifo(p: &Path) {
        let ok = std::process::Command::new("mkfifo").arg(p).status();
        assert!(ok.unwrap().success(), "mkfifo {}", p.display());
    }

    /// `f` returns within 10 s; a read stuck on a pipe never does.
    fn promptly<T: Send + 'static>(what: &str, f: impl FnOnce() -> T + Send + 'static) -> T {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(f());
        });
        rx.recv_timeout(Duration::from_secs(10))
            .unwrap_or_else(|_| panic!("{what}: still waiting on a pipe after 10 s"))
    }

    /// A pipe where the marker, the index or the VCF should be is never
    /// waited on: the read gives up at once and the caller reads the whole
    /// file (or, with no whole-file way, gets an error).
    #[test]
    fn a_pipe_at_any_path_never_blocks() {
        let d = dir("pipe");
        let vcf = d.join("x.vcf.gz");
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        own(&vcf).unwrap();
        for side in [plus(&vcf, MARKER), plus(&vcf, ".tbi"), vcf.clone()] {
            let saved = d.join("saved");
            fs::rename(&side, &saved).unwrap();
            mkfifo(&side);
            let v = vcf.clone();
            let name = side.display().to_string();
            assert!(promptly(&name, move || open(&v).is_none()), "{name}");
            let v = vcf.clone();
            let got = promptly(&name, move || index_path(&v));
            assert_eq!(got, None, "{name}");
            if side == vcf {
                let v = vcf.clone();
                assert!(promptly(&name, move || open_or_build(&v).is_err()));
                let v = vcf.clone();
                assert!(promptly(&name, move || own(&v).is_err()));
            }
            fs::remove_file(&side).unwrap();
            fs::rename(&saved, &side).unwrap();
            if side == vcf {
                own(&vcf).unwrap();
            }
            assert_eq!(chr2(&vcf), Some(1), "{name} restored");
        }
        fs::remove_dir_all(&d).unwrap();
    }

    /// The marker turns into a pipe between the check of its type and its
    /// open, again and again, while the index is read: no read ever waits
    /// on the pipe.
    #[test]
    fn a_pipe_swapped_in_for_the_marker_never_blocks() {
        use std::sync::Arc;
        use std::sync::atomic::{AtomicBool, Ordering};
        let d = dir("swap");
        let vcf = d.join("x.vcf.gz");
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        own(&vcf).unwrap();
        let marker = plus(&vcf, MARKER);
        let (file, pipe) = (d.join("file"), d.join("pipe"));
        fs::rename(&marker, &file).unwrap();
        mkfifo(&pipe);
        let stop = Arc::new(AtomicBool::new(false));
        let swapper = {
            let (stop, marker) = (Arc::clone(&stop), marker.clone());
            std::thread::spawn(move || {
                while !stop.load(Ordering::Relaxed) {
                    fs::rename(&file, &marker).unwrap();
                    fs::rename(&marker, &file).unwrap();
                    fs::rename(&pipe, &marker).unwrap();
                    fs::rename(&marker, &pipe).unwrap();
                }
                fs::rename(&file, &marker).unwrap();
            })
        };
        let v = vcf.clone();
        let reads = promptly("open during the swaps", move || {
            let (mut read, start) = (0, std::time::Instant::now());
            while start.elapsed() < Duration::from_secs(3) {
                read += usize::from(open(&v).is_some());
            }
            read
        });
        stop.store(true, Ordering::Relaxed);
        swapper.join().unwrap();
        assert!(
            reads > 0,
            "the index was never read while the marker was a file"
        );
        assert_eq!(chr2(&vcf), Some(1));
        fs::remove_dir_all(&d).unwrap();
    }

    /// Under a folder policy, a marker, an index or a VCF that is a link
    /// out of the folder is never read, whatever it holds; a link that
    /// stays in the folder is. Without a policy the link is followed.
    #[test]
    fn a_link_out_of_the_folder_is_never_read_within_it() {
        let base = dir("within");
        let (d, out) = (base.join("in"), base.join("out"));
        fs::create_dir_all(&d).unwrap();
        fs::create_dir_all(&out).unwrap();
        let vcf = d.join("x.vcf.gz");
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}"));
        own(&vcf).unwrap();
        let root = d.canonicalize().unwrap();
        let allow = |real: &Path| real.starts_with(&root);
        let count = |r: Option<tabix::Reader>| r.map(|mut r| r.query("chr2", 199, 200).count());
        assert_eq!(count(open_within(&vcf, &allow)), Some(1));
        for side in [plus(&vcf, MARKER), plus(&vcf, ".tbi"), vcf.clone()] {
            let name = side.display().to_string();
            for (place, inside) in [(out.join("away"), false), (d.join("near"), true)] {
                fs::rename(&side, &place).unwrap();
                std::os::unix::fs::symlink(&place, &side).unwrap();
                // A moved file has a new change time: index it again.
                if side == vcf {
                    own(&vcf).unwrap();
                }
                let want = inside.then_some(1);
                assert_eq!(count(open_within(&vcf, &allow)), want, "{name} {inside}");
                let got = index_path_within(&vcf, &allow);
                assert_eq!(got.is_some(), inside, "{name} {inside}");
                assert_eq!(chr2(&vcf), Some(1), "{name} {inside}: no policy");
                fs::remove_file(&side).unwrap();
                fs::rename(&place, &side).unwrap();
                if side == vcf {
                    own(&vcf).unwrap();
                }
            }
        }
        assert_eq!(count(open_within(&vcf, &|_: &Path| false)), None);
        fs::remove_dir_all(&base).unwrap();
    }

    #[test]
    fn open_or_build_beside_a_csi_holds_records_past_the_tbi_limit() {
        let d = dir("csi");
        let vcf = d.join("x.vcf.gz");
        let far = "chrLong\t600000000\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        bgzip(&vcf, &format!("{HEAD}{CHR1}{CHR2}{far}"));
        // Beside a .tbi, as a .tbi cannot hold it: refused.
        fs::write(plus(&vcf, ".tbi"), b"").unwrap();
        let e = open_or_build(&vcf).err().unwrap();
        assert!(e.to_string().contains("a position is past"), "{e}");
        // Beside a .csi (never read): every record is found.
        fs::remove_file(plus(&vcf, ".tbi")).unwrap();
        fs::write(plus(&vcf, ".csi"), b"").unwrap();
        let mut r = open_or_build(&vcf).unwrap();
        assert_eq!(r.query("chr1", 99, 100).count(), 1);
        assert_eq!(r.query("chr2", 199, 200).count(), 1);
        assert_eq!(r.query("chrLong", 599_999_999, 600_000_000).count(), 1);
        assert_eq!(r.query("chrLong", 0, 599_999_999).count(), 0);
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn open_or_build_reads_info_end_in_base_10() {
        let d = dir("end");
        let vcf = d.join("x.vcf.gz");
        // A gVCF block whose END has a leading zero, then a later record.
        let block = "chr22\t36257790\t.\tA\t<NON_REF>\t.\t.\tEND=036266010\tGT\t0/0\n";
        let after = "chr22\t36300000\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        bgzip(&vcf, &format!("{HEAD}{block}{after}"));
        fs::write(plus(&vcf, ".tbi"), b"").unwrap();
        let mut r = open_or_build(&vcf).unwrap();
        // Inside the block, 8 kb past its first base.
        assert_eq!(r.query("chr22", 36_266_000, 36_266_001).count(), 1);
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn plain_gzip_gets_no_index() {
        let d = dir("plain");
        let vcf = d.join("x.vcf.gz");
        let mut gz = flate2::write::GzEncoder::new(File::create(&vcf).unwrap(), Default::default());
        gz.write_all(format!("{HEAD}{CHR1}").as_bytes()).unwrap();
        gz.finish().unwrap();
        assert!(own(&vcf).is_err());
        assert!(!plus(&vcf, MARKER).exists());
        assert!(open(&vcf).is_none());
        fs::remove_dir_all(&d).unwrap();
    }
}
