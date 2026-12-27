//! `og setup flush PATH...`: what is in each file, and the names in each folder,
//! are on the disk itself when this returns (`flush`, scripts/lib/common.sh).
//!
//! Until then they can be in memory alone, and a power cut leaves a file empty or
//! short, or takes back a rename. `sync` writes all the disks of the computer, and
//! only the one of GNU takes the names of files, so the steps do not use it.

use rustix::io::Errno;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::Path;

/// Flush the file or the folder at `path`.
///
/// # Errors
/// It cannot be opened, or the disk could not write it.
pub fn flush(path: &Path) -> io::Result<()> {
    // Not a pipe: opening one waits for its other end.
    let kind = fs::metadata(path)?;
    if !kind.is_file() && !kind.is_dir() {
        return Err(io::Error::other("not a file or a folder"));
    }
    let file = File::open(path)?;
    match file.sync_all() {
        // On macOS that call also empties the cache of the drive, which a network
        // disk may not offer. The plain one is then the most there is.
        Err(e) if not_offered(&e) => match rustix::fs::fsync(&file).map_err(io::Error::from) {
            // Some disks have no such call for a folder.
            Err(e) if kind.is_dir() && not_offered(&e) => Ok(()),
            done => done,
        },
        done => done,
    }
}

/// The disk does not have the call, which is not a write that failed.
fn not_offered(e: &io::Error) -> bool {
    [
        Errno::INVAL,
        Errno::NOSYS,
        Errno::NOTSUP,
        Errno::OPNOTSUPP,
        Errno::NOTTY,
    ]
    .iter()
    .any(|x| e.raw_os_error() == Some(x.raw_os_error()))
}

/// `og setup flush PATH...`.
pub fn cli(args: &[String], _out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.is_empty() {
        let _ = writeln!(err, "Usage: og setup flush PATH...");
        return 2;
    }
    for path in args {
        if let Err(e) = flush(Path::new(path)) {
            let _ = writeln!(err, "ERROR: {path} could not be written to the disk: {e}");
            return 1;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(args: &[&str]) -> (u8, String) {
        let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
        let mut err = Vec::new();
        let rc = cli(&args, &mut Vec::new(), &mut err);
        (rc, String::from_utf8(err).unwrap())
    }

    #[test]
    fn files_and_folders_are_flushed_and_anything_else_is_an_error() {
        let d = std::env::temp_dir().join(format!("og-flush-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let (dir, file) = (d.to_str().unwrap(), d.join("a"));
        fs::write(&file, "text").unwrap();
        let file = file.to_str().unwrap();
        assert_eq!(run(&[file, dir]), (0, String::new()));
        assert_eq!(fs::read_to_string(file).unwrap(), "text");

        let gone = format!("{dir}/gone");
        let (rc, said) = run(&[file, &gone]);
        assert_eq!(rc, 1);
        assert!(
            said.starts_with(&format!("ERROR: {gone} could not be written to the disk: ")),
            "{said}"
        );
        assert_eq!(run(&["/dev/null"]).0, 1);
        assert_eq!(run(&[]).0, 2);
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn only_a_call_the_disk_does_not_have_is_let_go() {
        let is = |e: Errno| not_offered(&io::Error::from(e));
        assert!(is(Errno::INVAL) && is(Errno::NOTSUP));
        assert!(!is(Errno::IO) && !is(Errno::NOSPC));
    }
}
