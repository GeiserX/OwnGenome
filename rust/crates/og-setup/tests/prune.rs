//! `og setup prune`: its help, and that it lists before it deletes, asks on
//! a terminal and refuses with no terminal unless `--yes` is given. Setup's
//! own delete under `SETUP_KEEP_DOWNLOADS=false` never asks.

use og_setup::fetch::Ctx;
use og_setup::install::keep;
use og_setup::prune::{Ask, cli_with, run};
use std::collections::HashMap;
use std::fs;
use std::io::Cursor;
use std::path::{Path, PathBuf};

const TABLE: &str = "# a table\n\
    id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
    raw\tsetup\t13\tdownloads/raw.tar.gz\t\thttps://h/raw.tar.gz\t\t\t\t\traw.done\n\
    fam\tsetup\t43\tdownloads/f/{part}.gz\t1..2\thttps://h/{part}.gz\t\t\t\t\tf{part}.done\n\
    dir\tsetup\t43\tdownloads/dir/\t\t-\t\t\t\t\tdir.done\n\
    inst\tsetup\t33\treference/inst.vcf.gz\t\thttps://h/inst.vcf.gz\t\t\t\t\t-\n";

/// The kept downloads of the table, and two files prune must never touch.
const KEPT: [&str; 3] = [
    "downloads/raw.tar.gz",
    "downloads/raw.tar.gz.part",
    "downloads/f/2.gz",
];
const OTHERS: [&str; 2] = ["downloads/mine.txt", "reference/inst.vcf.gz"];

/// A checkout with the table and a genome folder holding every file.
fn setup(name: &str) -> (PathBuf, Ctx) {
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let base = std::env::var_os("TMPDIR").map_or_else(std::env::temp_dir, PathBuf::from);
    let d = base.join(format!("og-setup-prune-{name}-{}-{n}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("assets")).unwrap();
    fs::write(d.join("assets/data-sources.tsv"), TABLE).unwrap();
    fs::write(d.join("versions.env"), "").unwrap();
    let g = d.join("g");
    for f in KEPT.iter().chain(&OTHERS) {
        fs::create_dir_all(g.join(f).parent().unwrap()).unwrap();
        fs::write(g.join(f), b"data").unwrap();
    }
    let env: HashMap<String, String> =
        HashMap::from([("GENOME_DIR".to_owned(), g.display().to_string())]);
    let ctx = Ctx::new(&d, Box::new(move |k| env.get(k).cloned())).unwrap();
    (d, ctx)
}

fn left(d: &Path, files: &[&str]) -> Vec<String> {
    files
        .iter()
        .filter(|f| d.join("g").join(f).exists())
        .map(|f| (*f).to_owned())
        .collect()
}

fn prune(ctx: &Ctx, dry: bool, ask: Ask) -> (u8, String, String) {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = run(ctx, &[], dry, ask, &mut out, &mut err);
    let s = |b: Vec<u8>| String::from_utf8(b).unwrap();
    (code, s(out), s(err))
}

#[test]
fn help_says_what_it_deletes_what_stays_and_how_to_skip_the_question() {
    for word in ["--help", "-h"] {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = cli_with(&[word.to_owned()], None, &mut out, &mut err);
        let help = String::from_utf8(out).unwrap();
        assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
        for want in [
            "usage: og setup prune [ID...] [--dry-run] [--yes]",
            "downloads folder",
            "It deletes nothing else.",
            "The installed data\nstays",
            "downloads it again only when it must install that source",
            "--dry-run   only list",
            "--yes       delete without asking",
            "With no terminal it deletes\nnothing unless --yes is given.",
            "https://geiserx.github.io/OwnGenome/00-reference-setup/#the-downloads-folder",
        ] {
            assert!(help.contains(want), "{word}: no {want:?} in:\n{help}");
        }
    }
}

#[test]
fn dry_run_lists_the_files_and_the_total_and_deletes_nothing() {
    let (d, ctx) = setup("dry");
    let (code, out, err) = prune(&ctx, true, Ask::NoTerminal);
    assert_eq!(code, 0, "{err}");
    assert_eq!(out.matches("would remove ").count(), 3, "{out}");
    assert!(out.ends_with("3 files, would free 12 bytes.\n"), "{out}");
    assert_eq!(left(&d, &KEPT), KEPT);
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn no_terminal_and_no_yes_lists_refuses_and_deletes_nothing() {
    let (d, ctx) = setup("noterm");
    let (code, out, err) = prune(&ctx, false, Ask::NoTerminal);
    assert_eq!(code, 1);
    assert_eq!(out.matches("would remove ").count(), 3, "{out}");
    assert!(out.ends_with("3 files, 12 bytes to delete.\n"), "{out}");
    assert!(
        err.contains("no terminal") && err.contains("Nothing was removed") && err.contains("--yes"),
        "{err}"
    );
    assert_eq!(left(&d, &KEPT), KEPT);
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn on_a_terminal_only_a_yes_deletes() {
    for answer in ["", "\n", "n\n", "no\n", "sure\n"] {
        let (d, ctx) = setup("declined");
        let mut input = Cursor::new(answer.as_bytes());
        let (code, _, err) = prune(&ctx, false, Ask::Terminal(&mut input));
        assert_eq!(code, 1, "answer {answer:?}");
        assert!(
            err.starts_with(
                "Delete the 3 files listed (12 bytes)? The installed data stays. [y/N] "
            ),
            "{err}"
        );
        assert!(err.ends_with("Nothing was removed.\n"), "{err}");
        assert_eq!(left(&d, &KEPT), KEPT, "answer {answer:?}");
        let _ = fs::remove_dir_all(&d);
    }
    for answer in ["y\n", "Yes\n"] {
        let (d, ctx) = setup("agreed");
        let mut input = Cursor::new(answer.as_bytes());
        let (code, out, err) = prune(&ctx, false, Ask::Terminal(&mut input));
        assert_eq!(code, 0, "{err}");
        assert!(out.ends_with("3 files, freed 12 bytes.\n"), "{out}");
        assert!(left(&d, &KEPT).is_empty(), "answer {answer:?}");
        assert_eq!(left(&d, &OTHERS), OTHERS);
        let _ = fs::remove_dir_all(&d);
    }
}

#[test]
fn yes_deletes_the_downloads_and_nothing_else_without_asking() {
    let (d, ctx) = setup("yes");
    let (code, out, err) = prune(&ctx, false, Ask::Yes);
    assert_eq!(code, 0, "{err}");
    assert!(err.is_empty(), "{err}");
    assert_eq!(out.matches("would remove ").count(), 3, "{out}");
    assert_eq!(
        out.lines().filter(|l| l.starts_with("removed ")).count(),
        3,
        "{out}"
    );
    assert!(out.ends_with("3 files, freed 12 bytes.\n"), "{out}");
    assert!(left(&d, &KEPT).is_empty());
    assert_eq!(left(&d, &OTHERS), OTHERS);
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn nothing_to_delete_needs_no_answer() {
    let (d, ctx) = setup("empty");
    for f in KEPT {
        fs::remove_file(d.join("g").join(f)).unwrap();
    }
    let (code, out, err) = prune(&ctx, false, Ask::NoTerminal);
    assert_eq!(code, 0, "{err}");
    assert_eq!(out, "0 files, would free 0 bytes.\n");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn setup_without_kept_downloads_still_deletes_with_no_question() {
    // SETUP_KEEP_DOWNLOADS=false (setup.sh --no-keep-downloads) deletes in
    // install::keep, not through og setup prune: it reads no answer.
    let (d, _) = setup("nokeep");
    let raw = d.join("g/downloads/raw.tar.gz");
    let name = raw.display().to_string();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let ok = keep::done_with_keep(Some("false"), &[&name], &mut out, &mut err);
    assert!(ok, "{}", String::from_utf8_lossy(&err));
    assert!(!raw.exists() && !d.join("g/downloads/raw.tar.gz.part").exists());
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!("  Deleted the raw download {name} (SETUP_KEEP_DOWNLOADS=false).\n")
    );
    let _ = fs::remove_dir_all(&d);
}

/// A terminal whose person answers yes after CHANGE has run, as a fetch in
/// another shell would while the question is open.
struct YesAfter<F: FnMut()>(F);

impl<F: FnMut()> std::io::Read for YesAfter<F> {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        Ok(0)
    }
}

impl<F: FnMut()> std::io::BufRead for YesAfter<F> {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        Ok(&[])
    }
    fn consume(&mut self, _: usize) {}
    fn read_line(&mut self, buf: &mut String) -> std::io::Result<usize> {
        (self.0)();
        buf.push_str("y\n");
        Ok(2)
    }
}

/// The lock a fetch of downloads/raw.tar.gz holds.
fn fetch_lock(d: &Path) -> fs::File {
    let f = fs::File::create(d.join("g/downloads/.raw.tar.gz.lock")).unwrap();
    f.lock().unwrap();
    f
}

#[test]
fn a_file_a_fetch_changed_while_prune_asked_stays_and_so_does_the_rest() {
    // The size stays 4 bytes in each case, so the size alone cannot tell.
    type Change = fn(&Path);
    let cases: [(&str, Change, &str); 3] = [
        (
            "replaced",
            |part| {
                let new = part.with_file_name("new");
                fs::write(&new, b"more").unwrap();
                fs::rename(&new, part).unwrap();
            },
            "raw.tar.gz.part changed after it was listed",
        ),
        (
            "resumed",
            |part| {
                fs::write(part, b"more").unwrap();
                let later = std::time::SystemTime::now() + std::time::Duration::from_secs(5);
                let f = fs::File::options().write(true).open(part).unwrap();
                f.set_modified(later).unwrap();
            },
            "raw.tar.gz.part changed after it was listed",
        ),
        (
            "finished",
            |part| fs::remove_file(part).unwrap(),
            "raw.tar.gz.part is gone since it was listed",
        ),
    ];
    for (name, change, want) in cases {
        let (d, ctx) = setup(name);
        let part = d.join("g/downloads/raw.tar.gz.part");
        let mut input = YesAfter(|| change(&part));
        let (code, out, err) = prune(&ctx, false, Ask::Terminal(&mut input));
        assert_eq!(code, 1, "{name}: {err}");
        assert!(err.contains(want), "{name}: {err}");
        assert!(err.ends_with("; nothing was removed\n"), "{name}: {err}");
        assert!(!out.contains("\nremoved "), "{name}: {out}");
        let kept = left(&d, &KEPT);
        assert_eq!(kept.len(), if name == "finished" { 2 } else { 3 }, "{name}");
        let _ = fs::remove_dir_all(&d);
    }
}

#[test]
fn a_running_fetch_stops_prune_with_or_without_the_question() {
    for yes in [false, true] {
        let (d, ctx) = setup("busy");
        let mut held = None;
        let mut input = YesAfter(|| held = Some(fetch_lock(&d)));
        let (code, _, err) = if yes {
            let _held = fetch_lock(&d);
            prune(&ctx, false, Ask::Yes)
        } else {
            prune(&ctx, false, Ask::Terminal(&mut input))
        };
        assert_eq!(code, 1, "yes={yes}: {err}");
        assert!(
            err.contains("another setup is downloading")
                && err.contains("downloads/raw.tar.gz now")
                && err.ends_with("; nothing was removed\n"),
            "yes={yes}: {err}"
        );
        assert_eq!(left(&d, &KEPT), KEPT, "yes={yes}");
        drop(held);
        // Once the fetch has ended, prune works again.
        let (code, _, err) = prune(&ctx, false, Ask::Yes);
        assert_eq!(code, 0, "yes={yes}: {err}");
        assert!(left(&d, &KEPT).is_empty(), "yes={yes}");
        let _ = fs::remove_dir_all(&d);
    }
}

#[test]
fn a_folder_rows_files_go_under_their_download_and_its_locks_stay() {
    let files = ["a.gz", "b.gz.part", "b.gz.checksum"];
    let (d, ctx) = setup("folder");
    let dir = d.join("g/downloads/dir");
    fs::create_dir_all(&dir).unwrap();
    for f in files {
        fs::write(dir.join(f), b"data").unwrap();
    }
    // A fetch of b.gz guards its .part and .checksum too.
    let held = fs::File::create(dir.join(".b.gz.lock")).unwrap();
    held.lock().unwrap();
    let (code, out, err) = prune(&ctx, false, Ask::Yes);
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("downloads/dir/b.gz now"), "{err}");
    assert!(!out.contains(".lock"), "{out}");
    assert!(files.iter().all(|f| dir.join(f).exists()));
    drop(held);
    let (code, _, err) = prune(&ctx, false, Ask::Yes);
    assert_eq!(code, 0, "{err}");
    assert!(files.iter().all(|f| !dir.join(f).exists()));
    assert!(dir.join(".b.gz.lock").exists());
    let _ = fs::remove_dir_all(&d);
}

#[cfg(unix)]
#[test]
fn rechecks_containment_after_confirmation_before_removing_anything() {
    use std::io::{self, BufRead, Read};
    use std::os::unix::fs::symlink;

    let (d, ctx) = setup("recheck");
    let sub = d.join("g/downloads/f");
    let outside = d.join("outside");
    fs::create_dir_all(&outside).unwrap();
    let victim = outside.join("2.gz");
    fs::write(&victim, b"secret").unwrap();

    struct MutatingInput {
        sub: PathBuf,
        outside: PathBuf,
        done: bool,
    }
    impl Read for MutatingInput {
        fn read(&mut self, _buf: &mut [u8]) -> io::Result<usize> {
            Ok(0)
        }
    }
    impl BufRead for MutatingInput {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            Ok(&[])
        }
        fn consume(&mut self, _amt: usize) {}
        fn read_line(&mut self, buf: &mut String) -> io::Result<usize> {
            if !self.done {
                self.done = true;
                fs::remove_dir_all(&self.sub).unwrap();
                symlink(&self.outside, &self.sub).unwrap();
                buf.push_str("y\n");
                return Ok(2);
            }
            Ok(0)
        }
    }

    let mut input = MutatingInput {
        sub,
        outside,
        done: false,
    };
    let (code, _out, err) = prune(&ctx, false, Ask::Terminal(&mut input));
    assert_eq!(code, 1, "expected error after symlink swap; err={err}");
    assert!(
        err.contains("resolves outside the downloads folder"),
        "expected containment error; err={err}"
    );
    assert!(victim.exists(), "outside file must not be removed");
    assert!(
        d.join("g/downloads/raw.tar.gz").exists(),
        "no other file should be removed when one target fails containment"
    );
    let _ = fs::remove_dir_all(&d);
}
