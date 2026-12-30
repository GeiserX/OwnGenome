//! What `scripts/setup.sh` runs once per install, in the `og` binary:
//!
//! - [`install`] (`og setup install`, `og setup ported`, `og setup flags`):
//!   setup.sh's installers run by og, with the same arguments, files,
//!   messages and exit codes; a flag og has not ported yet is run by
//!   setup.sh's bash. [`components`] is the one table of setup's flags;
//!   [`engine`] builds the container runs, [`images`] pulls and tags the
//!   images, [`lock`] is the installers' lock and [`disk`] the disk checks
//!   before a large install. [`check`] is `og setup check`, the check
//!   before a run, from the same table.
//! - [`fetch`] (`og setup fetch`, `og setup source`, `og setup path`): every
//!   download of setup, checked and kept, from the table
//!   `assets/data-sources.tsv`; [`plan`] (`og setup plan`) lists what a
//!   setup will download before it starts, [`prune`] (`og setup prune`)
//!   removes the kept raw downloads.
//! - [`strchive`] (`og str catalog`): the STRchive repeat catalog of steps
//!   09 and 9b, one file for ExpansionHunter and Stranger.
//! - [`capture_bed`] (`og setup capture-bed`): refuses an exome's capture BED
//!   that is not on GRCh38, for steps 03 and 16b and the Nextflow run.
//! - [`unzip`] (`og setup unzip`): Exomiser's data zips unpacked, each
//!   member streamed to disk.
//! - [`genetic_map`] (`og setup genetic-map`): the PLINK GRCh38 genetic map
//!   per chromosome for steps 26b and 51, written atomically.
//! - [`revel`] (`og setup revel`): the REVEL release projected onto GRCh38,
//!   the score table of step 30.
//! - [`megane_kmers`] (`og setup megane-kmers`): MEGAnE's k-mer index of the
//!   reference for step 50.
//! - [`take_name`] (`og setup take-name`): the rename that gives the finished
//!   file of a bash step its own name, and never enters a folder.
//! - [`flush`] (`og setup flush`): files and folders of a bash step written to
//!   the disk itself, so a power cut cannot damage them.
//!
//! [`og_io::zip`] reads the archives `unzip`, `genetic_map` and `revel`
//! take. Step 11's allele-frequency panel needs no tool of its own: `og setup
//! fetch` downloads and checks it, and setup.sh indexes it with tabix.

pub mod capture_bed;
pub mod check;
pub mod child;
pub mod components;
pub mod disk;
pub mod engine;
pub mod fetch;
pub mod flush;
pub mod genetic_map;
pub mod images;
pub mod install;
pub mod lock;
pub mod megane_kmers;
pub mod plan;
pub mod prune;
pub mod realign;
pub mod revel;
pub mod strchive;
pub mod unzip;

/// `og setup take-name [--new] NEW FILE`: the rename that puts the finished
/// file of a bash step at its own name (`take_name`, scripts/lib/common.sh).
///
/// `mv NEW FILE` moves NEW *into* FILE when that is a folder, or a link to one,
/// and writes over a file of NEW's name in there. No look at FILE before the
/// `mv` can prevent it, because the folder can come after the look. `rename(2)`
/// never enters a folder: over one it fails, and nothing in it is touched.
pub mod take_name {
    use rustix::fs::{CWD, RenameFlags, renameat_with};
    use rustix::io::Errno;
    use std::fs::{self, File, Metadata};
    use std::io::{self, ErrorKind, Write};
    use std::path::{Path, PathBuf};

    /// NEW gets the name FILE, over a file, or a link to one, that is there.
    /// With `only_new` nothing at all may be there. The error is what to say.
    pub fn take(new: &Path, file: &Path, only_new: bool) -> Result<(), String> {
        let folder = || {
            format!(
                "{} became a folder, or a link to one: not written.",
                file.display()
            )
        };
        let was = fs::symlink_metadata(new).map_err(|e| format!("{}: {e}", new.display()))?;
        if !was.is_file() {
            let new = new.display();
            return Err(format!(
                "{new} is a folder or a link, not a file: not moved."
            ));
        }
        if file.is_dir() {
            return Err(folder());
        }
        let moved = match rename(new, file, only_new) {
            Err(e) if e.kind() == ErrorKind::CrossesDevices => {
                from_another_disk(new, &was, file, only_new)
            }
            done => done,
        };
        // No look at FILE after this: another writer may have put its own there.
        moved.map_err(|e| match e.kind() {
            _ if file.is_dir() => folder(),
            ErrorKind::AlreadyExists => {
                format!("{} is there already: not written.", file.display())
            }
            _ => format!("{} cannot get its name: {e}", file.display()),
        })
    }

    fn rename(new: &Path, file: &Path, only_new: bool) -> io::Result<()> {
        if !only_new {
            return fs::rename(new, file);
        }
        match renameat_with(CWD, new, CWD, file, RenameFlags::NOREPLACE) {
            // This disk has no such rename. (Two of these are one number on
            // Linux, so this is no match pattern.)
            Err(e)
                if [Errno::INVAL, Errno::NOSYS, Errno::NOTSUP, Errno::OPNOTSUPP].contains(&e) =>
            {
                link_then_remove(new, file)
            }
            done => Ok(done?),
        }
    }

    /// NEW gets the name FILE, when nothing is there, by a second name for it:
    /// link(2) refuses a name that is taken, in one go. Then the name NEW goes.
    /// Only a disk without links either is left with a look and then a rename,
    /// which can write over a file that comes between the two.
    /// FILE has its name once the link is made: a NEW that then cannot be
    /// removed (its folder is read-only) is a leftover, not a failure.
    fn link_then_remove(new: &Path, file: &Path) -> io::Result<()> {
        match fs::hard_link(new, file) {
            Ok(()) => {
                let _ = fs::remove_file(new);
                Ok(())
            }
            Err(e) if e.kind() == ErrorKind::AlreadyExists => Err(e),
            Err(_) if fs::symlink_metadata(file).is_ok() => Err(ErrorKind::AlreadyExists.into()),
            Err(_) => fs::rename(new, file),
        }
    }

    /// No rename goes from one disk to another. So NEW is copied beside FILE,
    /// the whole copy is renamed, and then NEW goes, if it can: see
    /// [`link_then_remove`].
    fn from_another_disk(
        new: &Path,
        was: &Metadata,
        file: &Path,
        only_new: bool,
    ) -> io::Result<()> {
        let mut name = std::ffi::OsString::from(".");
        name.push(file.file_name().ok_or(ErrorKind::InvalidInput)?);
        name.push(format!(".{}", std::process::id()));
        let copy: PathBuf = file.with_file_name(name);
        // NEW first: one that cannot be read must leave no empty copy.
        let mut from = File::open(new)?;
        let mut to = File::create_new(&copy)?;
        let done = io::copy(&mut from, &mut to)
            .and_then(|n| {
                if n != was.len() {
                    return Err(io::Error::other("its copy is not the whole file"));
                }
                to.set_permissions(was.permissions())
            })
            .and_then(|()| to.set_modified(was.modified()?))
            .and_then(|()| to.sync_all())
            .and_then(|()| rename(&copy, file, only_new));
        if done.is_err() {
            let _ = fs::remove_file(&copy);
            return done;
        }
        let _ = fs::remove_file(new);
        Ok(())
    }

    /// `og setup take-name [--new] NEW FILE`.
    pub fn cli(args: &[String], _out: &mut dyn Write, err: &mut dyn Write) -> u8 {
        let (only_new, new, file) = match args {
            [new, file] => (false, new, file),
            [flag, new, file] if flag == "--new" => (true, new, file),
            _ => {
                let _ = writeln!(err, "Usage: og setup take-name [--new] NEW FILE");
                return 2;
            }
        };
        match take(Path::new(new), Path::new(file), only_new) {
            Ok(()) => 0,
            Err(why) => {
                let _ = writeln!(err, "ERROR: {why}");
                1
            }
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use std::os::unix::fs::{PermissionsExt, symlink};

        /// A folder with `out`, the new file, and `mine/`, a folder of the
        /// user's that holds a file with the same name.
        fn tmp(name: &str) -> PathBuf {
            let d = std::env::temp_dir().join(format!("og-take-{name}-{}", std::process::id()));
            let _ = fs::remove_dir_all(&d);
            fs::create_dir_all(d.join("mine")).unwrap();
            fs::write(d.join("out"), "new").unwrap();
            fs::write(d.join("mine/out"), "the user's").unwrap();
            d
        }
        fn text(p: PathBuf) -> String {
            fs::read_to_string(p).unwrap()
        }

        #[test]
        fn a_folder_or_a_link_to_one_keeps_what_it_holds() {
            for only_new in [false, true] {
                let d = tmp("folder");
                symlink(d.join("mine"), d.join("link")).unwrap();
                fs::create_dir(d.join("empty")).unwrap();
                for at in ["mine", "link", "empty"] {
                    let said = take(&d.join("out"), &d.join(at), only_new).unwrap_err();
                    assert!(
                        said.ends_with(&format!(
                            "/{at} became a folder, or a link to one: not written."
                        )),
                        "{said}"
                    );
                    // The rename itself, when the folder comes after the look.
                    if at != "link" {
                        assert!(
                            rename(&d.join("out"), &d.join(at), only_new).is_err(),
                            "{at}"
                        );
                    }
                }
                assert_eq!(text(d.join("out")), "new");
                assert_eq!(text(d.join("mine/out")), "the user's");
                assert_eq!(fs::read_dir(d.join("mine")).unwrap().count(), 1);
                assert_eq!(fs::read_dir(d.join("empty")).unwrap().count(), 0);
                assert!(d.join("link").is_symlink());
                fs::remove_dir_all(&d).unwrap();
            }
        }

        #[test]
        fn a_file_is_replaced_unless_only_a_new_one_may_come() {
            let d = tmp("file");
            let (out, file) = (d.join("out"), d.join("mine/out"));
            let said = take(&out, &file, true).unwrap_err();
            assert!(
                said.ends_with("/mine/out is there already: not written."),
                "{said}"
            );
            assert_eq!(
                (text(out.clone()), text(file.clone())),
                ("new".into(), "the user's".into())
            );
            take(&out, &file, false).unwrap();
            assert!(!out.exists() && text(file.clone()) == "new");
            // A link to nothing, or to a file, goes; the file it names stays.
            for (n, to) in ["nowhere", "mine/out"].into_iter().enumerate() {
                let link = d.join(format!("link{n}"));
                symlink(d.join(to), &link).unwrap();
                fs::write(&out, "newer").unwrap();
                assert!(take(&out, &link, true).is_err());
                take(&out, &link, false).unwrap();
                assert!(!link.is_symlink() && text(link) == "newer");
            }
            assert_eq!(text(file), "new");
            fs::remove_dir_all(&d).unwrap();
        }

        /// A folder in the place of the file to move stays where it is, or a
        /// step would take it along and delete it with its own files.
        #[test]
        fn only_a_file_is_moved() {
            let d = tmp("source");
            symlink(d.join("out"), d.join("link")).unwrap();
            for from in ["mine", "link"] {
                let said = take(&d.join(from), &d.join("to"), false).unwrap_err();
                assert!(
                    said.ends_with("is a folder or a link, not a file: not moved."),
                    "{said}"
                );
            }
            assert!(take(&d.join("none"), &d.join("to"), false).is_err());
            assert!(!d.join("to").exists() && d.join("link").is_symlink());
            assert_eq!(text(d.join("mine/out")), "the user's");
            fs::remove_dir_all(&d).unwrap();
        }

        #[test]
        fn a_file_from_another_disk_is_copied_first() {
            let d = tmp("disk");
            let (out, file) = (d.join("out"), d.join("to"));
            fs::set_permissions(&out, PermissionsExt::from_mode(0o640)).unwrap();
            let was = fs::symlink_metadata(&out).unwrap();
            for at in ["mine", "mine/out"] {
                assert!(from_another_disk(&out, &was, &d.join(at), true).is_err());
            }
            assert_eq!(text(d.join("mine/out")), "the user's");
            from_another_disk(&out, &was, &file, true).unwrap();
            let is = fs::symlink_metadata(&file).unwrap();
            assert_eq!(is.permissions().mode(), was.permissions().mode());
            assert_eq!(is.modified().unwrap(), was.modified().unwrap());
            assert!(!out.exists() && text(file) == "new");
            // Only `to` and `mine/` are left, so no copy.
            assert_eq!(fs::read_dir(&d).unwrap().count(), 2);
            assert_eq!(fs::read_dir(d.join("mine")).unwrap().count(), 1);
            fs::remove_dir_all(&d).unwrap();
        }

        /// The new file's folder is read-only, so the file keeps its old name
        /// as well. It has the new one, so that is no failure.
        #[test]
        fn a_file_that_keeps_its_old_name_too_is_no_failure() {
            let d = tmp("both");
            let shut = d.join("shut");
            fs::create_dir(&shut).unwrap();
            let out = shut.join("out");
            fs::write(&out, "new").unwrap();
            let was = fs::symlink_metadata(&out).unwrap();
            fs::set_permissions(&shut, PermissionsExt::from_mode(0o555)).unwrap();
            // Root removes a file from any folder.
            if File::create(shut.join("probe")).is_err() {
                let (linked, copied) = (d.join("linked"), d.join("copied"));
                link_then_remove(&out, &linked).unwrap();
                from_another_disk(&out, &was, &copied, false).unwrap();
                assert!([out, linked, copied].map(text).iter().all(|t| t == "new"));
            }
            fs::set_permissions(&shut, PermissionsExt::from_mode(0o755)).unwrap();
            fs::remove_dir_all(&d).unwrap();
        }

        /// Two writers of one file, whose files differ in size. Each one that
        /// moved its file says so, whatever the other put there since.
        #[test]
        fn a_second_writer_makes_no_false_failure() {
            let d = tmp("writers");
            let to = d.join("to");
            std::thread::scope(|s| {
                for body in ["a", "the other"] {
                    let (out, to) = (d.join(body), &to);
                    s.spawn(move || {
                        for n in 0..3000 {
                            fs::write(&out, body).unwrap();
                            assert_eq!(take(&out, to, false), Ok(()), "{body} {n}");
                        }
                    });
                }
            });
            assert!(["a", "the other"].contains(&text(to).as_str()));
            fs::remove_dir_all(&d).unwrap();
        }

        /// Where NOREPLACE does not work, of two that want one name only the
        /// first gets it, and the other keeps its file.
        #[test]
        fn only_one_new_file_gets_a_name_by_a_link() {
            let d = tmp("link");
            for n in 0..2000 {
                let to = d.join(format!("to{n}"));
                let start = std::sync::Barrier::new(2);
                let took = std::thread::scope(|s| {
                    ["a", "b"]
                        .map(|body| {
                            let (out, to, start) = (d.join(body), &to, &start);
                            s.spawn(move || {
                                fs::write(&out, body).unwrap();
                                start.wait();
                                link_then_remove(&out, to).map_err(|e| e.kind())
                            })
                        })
                        .map(|t| t.join().unwrap())
                });
                let (first, other) = if took[0].is_ok() {
                    ("a", "b")
                } else {
                    ("b", "a")
                };
                assert!(took.contains(&Ok(())), "{n}: {took:?}");
                assert!(
                    took.contains(&Err(ErrorKind::AlreadyExists)),
                    "{n}: {took:?}"
                );
                assert_eq!(text(to), first);
                assert!(!d.join(first).exists() && text(d.join(other)) == other);
            }
            // A link to nothing is a name that is taken too.
            symlink(d.join("nowhere"), d.join("dangling")).unwrap();
            let said = link_then_remove(&d.join("out"), &d.join("dangling")).unwrap_err();
            assert_eq!(said.kind(), ErrorKind::AlreadyExists);
            assert_eq!(text(d.join("out")), "new");
            fs::remove_dir_all(&d).unwrap();
        }

        /// The copy on the other disk is compared with the file before it gets
        /// the name.
        #[test]
        fn a_copy_that_is_not_whole_gets_no_name() {
            let d = tmp("short");
            let (out, to) = (d.join("out"), d.join("to"));
            fs::write(d.join("longer"), "new and longer").unwrap();
            let was = fs::symlink_metadata(d.join("longer")).unwrap();
            assert!(from_another_disk(&out, &was, &to, false).is_err());
            assert!(!to.exists() && text(out) == "new");
            // `out`, `longer` and `mine/`, so no copy.
            assert_eq!(fs::read_dir(&d).unwrap().count(), 3);
            fs::remove_dir_all(&d).unwrap();
        }

        /// A file that cannot be opened, and one that opens and cannot be read.
        #[test]
        fn a_file_that_cannot_be_read_leaves_no_copy() {
            let d = tmp("unread");
            let out = d.join("out");
            let was = fs::symlink_metadata(&out).unwrap();
            let shut = d.join("shut");
            fs::write(&shut, "new").unwrap();
            fs::set_permissions(&shut, PermissionsExt::from_mode(0o000)).unwrap();
            for from in ["none", "mine", "shut"] {
                let from = d.join(from);
                // Root reads every file.
                if from == shut && File::open(&shut).is_ok() {
                    continue;
                }
                for only_new in [false, true] {
                    let to = d.join("mine/to");
                    assert!(from_another_disk(&from, &was, &to, only_new).is_err());
                    let left: Vec<_> = fs::read_dir(d.join("mine"))
                        .unwrap()
                        .map(|e| e.unwrap().file_name())
                        .collect();
                    assert_eq!(left, ["out"], "{}", from.display());
                }
            }
            fs::remove_dir_all(&d).unwrap();
        }

        #[test]
        fn the_command_line_says_why() {
            let d = tmp("cli");
            let path = |p: &str| d.join(p).to_str().unwrap().to_owned();
            let mut err = Vec::new();
            let mut run = |args: &[String]| cli(args, &mut io::sink(), &mut err);
            assert_eq!(run(&[path("out")]), 2);
            assert_eq!(run(&["--old".into(), path("out"), path("to")]), 2);
            assert_eq!(run(&[path("out"), path("mine")]), 1);
            assert_eq!(run(&["--new".into(), path("out"), path("to")]), 0);
            let said = String::from_utf8(err).unwrap();
            assert!(said.starts_with("Usage: og setup take-name [--new] NEW FILE\n"));
            assert!(said.contains("\nERROR: ") && text(d.join("to")) == "new");
            fs::remove_dir_all(&d).unwrap();
        }
    }
}
