//! Installer locks use flock on persistent files. Closing the last
//! descriptor releases the lock, even if its owner is killed. Never unlink
//! a lock file: waiters may already have its inode open.
//!
//! The ClinVar files have one lock for their readers and their writers
//! ([`CLINVAR_LOCK`]).
//!
//! The scores installer also holds a flock on its annotations directory,
//! which Bash shares through `og setup lock-scores`. Staging folders made
//! with `create_cleanup_dir` are removed when SIGINT, SIGTERM or SIGHUP
//! ends og, after its children stop ([`crate::child`]).

use rustix::fs::{FlockOperation, flock};
use rustix::io::Errno;
use std::fs::{self, File, TryLockError};
use std::io::{self, Write};
use std::os::fd::AsFd;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, OnceLock};
use std::time::{Duration, Instant};

use rustix::fs::{Mode, OFlags};

/// How long a busy lock is retried before og says it waits. A child that any
/// thread of this process forks inherits every open file description, a held
/// lock's included, until its exec closes the close-on-exec copies. For that
/// moment the child holds the lock. It is not an installer worth naming.
pub(crate) const FORK_HOLD_GRACE: Duration = Duration::from_millis(250);
const GRACE_STEP: Duration = Duration::from_millis(5);

/// Try a non-blocking lock until it is taken or [`FORK_HOLD_GRACE`] passes.
/// `try_once` returns Ok(true) when it took the lock and Ok(false) when the
/// lock is busy. Ok(false) here means a real holder: say so, then block.
fn try_past_fork_holds(
    grace: Duration,
    mut try_once: impl FnMut() -> io::Result<bool>,
) -> io::Result<bool> {
    let start = Instant::now();
    loop {
        if try_once()? {
            return Ok(true);
        }
        if start.elapsed() >= grace {
            return Ok(false);
        }
        std::thread::sleep(GRACE_STEP);
    }
}

/// Owns the open file description that holds the lock.
#[derive(Debug)]
pub struct Lock(File);

impl Lock {
    /// A descriptor to give to a child whose writes must stay locked if
    /// the installer dies while waiting for it.
    pub(crate) fn duplicate(&self) -> io::Result<File> {
        self.0.try_clone()
    }
}

/// Temporary staging paths this process owns, removed by [`on_signals`] after
/// children stop and before held locks are released.
static CLEANUP: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

fn cleanup_paths() -> MutexGuard<'static, Vec<PathBuf>> {
    CLEANUP
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Serialize local stage entry changes with signal cleanup. The operation
/// must finish without starting or waiting for a managed child, since the
/// signal watcher stops and reaps those children before removing stages.
pub(crate) fn with_stage_write<T>(operation: impl FnOnce() -> T) -> T {
    let _cleanup = cleanup_paths();
    operation()
}

/// Creates and registers a stage while the signal watcher cannot drain the
/// registry. Keep the returned directory lock open until the stage is removed.
pub(crate) fn create_cleanup_dir(path: &Path) -> io::Result<File> {
    let mut paths = cleanup_paths();
    fs::create_dir(path)?;
    match try_lock_directory(path) {
        Ok(owner) => {
            paths.push(path.to_owned());
            Ok(owner)
        }
        Err(e) => {
            let _ = fs::remove_dir(path);
            Err(e)
        }
    }
}

pub(crate) fn try_lock_directory(path: &Path) -> io::Result<File> {
    let file = File::open(path)?;
    flock(&file, FlockOperation::NonBlockingLockExclusive)?;
    Ok(file)
}

/// Unregisters PATH after normal cleanup in Drop.
pub(crate) fn unregister_cleanup(path: &Path) {
    let mut c = cleanup_paths();
    if let Some(i) = c.iter().rposition(|p| p == path) {
        c.remove(i);
    }
}

/// Once per process, before the first lock is made: on SIGINT, SIGTERM or
/// SIGHUP, stop and reap every child og started, then exit to release the
/// locks. As in the shell, the exit status is 128 + the signal (130, 143,
/// 129). Signals ignored at startup stay ignored, including SIGHUP under
/// nohup and SIGINT for a command started in the shell with `&`.
fn on_signals() -> std::io::Result<()> {
    use signal_hook::consts::{SIGHUP, SIGINT, SIGTERM};
    static ARMED: OnceLock<Result<(), String>> = OnceLock::new();
    ARMED
        .get_or_init(|| {
            let ignored = ignored_at_start();
            let watch: Vec<i32> = [SIGINT, SIGTERM, SIGHUP]
                .into_iter()
                .filter(|s| !ignored.contains(s))
                .collect();
            if watch.is_empty() {
                return Ok(());
            }
            let mut signals =
                signal_hook::iterator::Signals::new(watch).map_err(|e| e.to_string())?;
            std::thread::Builder::new()
                .name("og-lock-signals".to_owned())
                .spawn(move || {
                    if let Some(sig) = signals.forever().next() {
                        // No child is left to write under a lock that goes.
                        crate::child::stop_all(sig);
                        // Held to the end, so no stage is made after the
                        // list is emptied.
                        let mut c = cleanup_paths();
                        for p in c.drain(..) {
                            let _ = std::fs::remove_dir_all(&p);
                        }
                        std::process::exit(128 + sig);
                    }
                })
                .map(|_| crate::child::own_groups())
                .map_err(|e| e.to_string())
        })
        .clone()
        .map_err(|e| std::io::Error::other(format!("cannot watch for signals: {e}")))
}

/// The signals this process ignores (SIG_IGN), read before og sets any
/// handler, so they are the ones it started with. Linux lists them in
/// /proc/self/status (`SigIgn:`, a hex mask, bit N-1 for signal N).
/// Elsewhere a child bash inherits them and `trap -p` prints each as
/// `trap -- '' SIGHUP` (bash 4.2 or later, and setup needs 4.4; the 3.2 of
/// macOS's /bin/bash, or no bash, lists none).
pub(super) fn ignored_at_start() -> Vec<i32> {
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        return status
            .lines()
            .find_map(|l| l.strip_prefix("SigIgn:"))
            .and_then(|m| u64::from_str_radix(m.trim(), 16).ok())
            .map(|mask| (1..=64).filter(|n| mask >> (n - 1) & 1 == 1).collect())
            .unwrap_or_default();
    }
    let Ok(o) = crate::child::output(
        std::process::Command::new("bash")
            .args(["-c", "trap -p"])
            .stdin(std::process::Stdio::null())
            .stderr(std::process::Stdio::null()),
    ) else {
        return Vec::new();
    };
    String::from_utf8_lossy(&o.stdout)
        .lines()
        .filter_map(|l| l.strip_prefix("trap -- '' "))
        .filter_map(|name| {
            [
                signal_hook::consts::SIGINT,
                signal_hook::consts::SIGTERM,
                signal_hook::consts::SIGHUP,
            ]
            .into_iter()
            .find(|&s| signal_hook::low_level::signal_name(s) == Some(name.trim()))
        })
        .collect()
}

/// Hold the annotations directory while checking, taking over, or releasing
/// its PID lock. Waiters cannot rename a replacement PID lock, and the stable
/// directory inode needs no lock file to create or unlink.
pub(crate) fn scores_guard(dir: &Path, out: &mut dyn Write) -> io::Result<File> {
    directory_guard(dir, &dir.join(".setup-scores.lock"), out)
}

/// Serialize installers on an existing directory inode without creating a lock file.
pub(crate) fn directory_guard(dir: &Path, label: &Path, out: &mut dyn Write) -> io::Result<File> {
    on_signals()?;
    let file = File::open(dir)?;
    lock_open(&file, label, "another installer", out, false)?;
    Ok(file)
}

/// The lock file in a genome folder's `clinvar/`. A run and step 06 hold it
/// shared while they read ClinVar (`clinvar_read_lock` in
/// scripts/lib/common.sh), and everything that replaces those files holds it
/// exclusive. A second lock for the writers would protect no reader.
pub const CLINVAR_LOCK: &str = ".refresh.lock";

/// `og recheck --refresh-clinvar` holds [`CLINVAR_LOCK`] and then starts
/// `setup.sh --refresh clinvar`, which needs the same lock. A second open of
/// the file would wait for its own parent for ever, so recheck hands its
/// descriptor over as stdin and sets this variable to `stdin`
/// (`CLINVAR_LOCK_HANDED` in og-recheck).
pub const CLINVAR_LOCK_HANDED: &str = "OWNGENOME_CLINVAR_LOCK";

/// Hold the ClinVar files of `dir` (`GENOME_DIR/clinvar`) until the returned
/// file is dropped: shared to read them, exclusive to replace them.
pub(crate) fn clinvar_lock(dir: &Path, shared: bool, out: &mut dyn Write) -> io::Result<File> {
    on_signals()?;
    let path = dir.join(CLINVAR_LOCK);
    if std::env::var_os(CLINVAR_LOCK_HANDED).is_some_and(|v| v == "stdin") {
        return handed_clinvar_lock(io::stdin(), &path);
    }
    let file = File::options()
        .read(true)
        .append(true)
        .create(true)
        .open(&path)?;
    let holder = if shared {
        "a ClinVar refresh or install"
    } else {
        "a run or step 06 that reads ClinVar, or another installer"
    };
    lock_open(&file, &path, holder, out, shared)?;
    Ok(file)
}

/// Take over the exclusive lock the parent already holds on `fd`. A copy of a
/// descriptor shares its lock, so asking for it again is granted at once, and
/// closing the copy leaves the parent's lock in place. Anything else is an
/// error, never a wait: the parent waits for this process.
fn handed_clinvar_lock(fd: impl AsFd, path: &Path) -> io::Result<File> {
    use std::os::unix::fs::MetadataExt;
    let refuse = |why: &str| {
        io::Error::other(format!(
            "{CLINVAR_LOCK_HANDED} is set, but {why}. Only `og recheck --refresh-clinvar` sets it: unset it, then run this again"
        ))
    };
    let file = File::from(fd.as_fd().try_clone_to_owned()?);
    let (given, wanted) = (file.metadata()?, fs::metadata(path));
    if !wanted.is_ok_and(|w| (w.dev(), w.ino()) == (given.dev(), given.ino())) {
        return Err(refuse(&format!("stdin is not {}", path.display())));
    }
    match flock(&file, FlockOperation::NonBlockingLockExclusive) {
        Ok(()) => Ok(file),
        Err(Errno::WOULDBLOCK) => Err(refuse(&format!(
            "stdin does not hold {}: another process does",
            path.display()
        ))),
        Err(e) => Err(e.into()),
    }
}

/// Take the lock of an open file or folder. When someone else has it, say
/// that this waits for `holder`, then wait.
fn lock_open(
    fd: impl AsFd,
    label: &Path,
    holder: &str,
    out: &mut dyn Write,
    shared: bool,
) -> io::Result<()> {
    let (try_lock, wait_lock) = if shared {
        (
            FlockOperation::NonBlockingLockShared,
            FlockOperation::LockShared,
        )
    } else {
        (
            FlockOperation::NonBlockingLockExclusive,
            FlockOperation::LockExclusive,
        )
    };
    let locked = try_past_fork_holds(FORK_HOLD_GRACE, || match flock(&fd, try_lock) {
        Ok(()) => Ok(true),
        Err(Errno::WOULDBLOCK) => Ok(false),
        Err(e) => Err(e.into()),
    })?;
    if locked {
        return Ok(());
    }
    let _ = writeln!(
        out,
        "  Waiting for {} (held by {holder})...",
        label.display()
    );
    let _ = out.flush();
    loop {
        match flock(&fd, wait_lock) {
            Err(Errno::INTR) => continue,
            result => return result.map_err(Into::into),
        }
    }
}

/// Bash passes an open directory descriptor as stdin. The advisory lock
/// stays held by the shell when this command closes its copy.
pub fn scores_lock_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let [dir] = args else {
        let _ = writeln!(err, "Usage: og setup lock-scores DIR <&FD");
        return 2;
    };
    match lock_open(
        io::stdin(),
        &Path::new(dir).join(".setup-scores.lock"),
        "another installer",
        out,
        false,
    ) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock annotation scores in {dir}: {e}");
            1
        }
    }
}

/// Hold a shared lock on the already-open ROH panel directory. The host
/// reader retains its descriptor through the last use of the panel.
pub fn roh_lock_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let [dir] = args else {
        let _ = writeln!(err, "Usage: og setup lock-roh DIR <&FD");
        return 2;
    };
    match lock_open(io::stdin(), Path::new(dir), "another process", out, true) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock the ROH panel directory {dir}: {e}");
            1
        }
    }
}

/// Hold a shared lock on the already-open [`CLINVAR_LOCK`] of DIR, for a
/// shell with no `flock(1)` (macOS). The shell keeps its descriptor, and the
/// lock with it, until it ends.
pub fn clinvar_lock_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let [dir] = args else {
        let _ = writeln!(err, "Usage: og setup lock-clinvar DIR <&FD");
        return 2;
    };
    let path = Path::new(dir).join(CLINVAR_LOCK);
    match lock_open(
        io::stdin(),
        &path,
        "a ClinVar refresh or install",
        out,
        true,
    ) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock {}: {e}", path.display());
            1
        }
    }
}

/// Wait for the installer lock and report contention on OUT. The suffix
/// keeps the persistent file separate from the old Bash lock directory,
/// which some existing installations may still have.
pub fn acquire(lock: &Path, out: &mut dyn Write) -> io::Result<Lock> {
    acquire_with_grace(lock, out, FORK_HOLD_GRACE)
}

fn acquire_with_grace(lock: &Path, out: &mut dyn Write, grace: Duration) -> io::Result<Lock> {
    on_signals()?;
    let mut path = lock.as_os_str().to_os_string();
    path.push(".flock");
    let path = Path::new(&path);
    let file = rustix::fs::open(
        path,
        OFlags::RDWR | OFlags::CREATE | OFlags::CLOEXEC | OFlags::NOFOLLOW | OFlags::NONBLOCK,
        Mode::RUSR | Mode::WUSR,
    )
    .map(File::from)
    .map_err(io::Error::from)
    .map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("cannot create the lock {}: {e}", path.display()),
        )
    })?;
    if !file.metadata()?.is_file() {
        return Err(io::Error::other(format!(
            "lock {} must be a regular file",
            path.display()
        )));
    }
    let locked = try_past_fork_holds(grace, || match file.try_lock() {
        Ok(()) => Ok(true),
        Err(TryLockError::WouldBlock) => Ok(false),
        Err(TryLockError::Error(e)) => Err(e),
    });
    let result = match locked {
        Ok(true) => Ok(()),
        Ok(false) => {
            let _ = writeln!(
                out,
                "  Waiting for {} (held by another process)...\n  To see which process holds it: fuser -v {} (or lsof {}). Do not delete the file while a process holds it; stop that process instead.",
                path.display(),
                path.display(),
                path.display()
            );
            let _ = out.flush();
            file.lock()
        }
        Err(e) => Err(e),
    };
    result
        .map(|()| Lock(file))
        .map_err(|e| io::Error::new(e.kind(), format!("cannot lock {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::time::Duration;

    fn can_lock(path: &Path) -> bool {
        let file = File::options().read(true).write(true).open(path).unwrap();
        file.try_lock().is_ok()
    }

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-lock-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_kernel_lock_excludes_other_processes_and_survives_on_disk() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};

        const NAME: &str =
            "lock::tests::a_kernel_lock_excludes_other_processes_and_survives_on_disk";
        const OWNER: &str = "OG_LOCK_TEST_KERNEL_OWNER";
        if let Some(path) = std::env::var_os(OWNER) {
            let _held = acquire(Path::new(&path), &mut std::io::sink()).unwrap();
            println!("kernel-test-lock-held");
            let _ = std::io::stdout().flush();
            std::thread::sleep(Duration::from_secs(20));
            std::process::exit(9);
        }

        let d = tmp("kernel");
        let lock = d.join("x.lock");
        let mut owner = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", NAME, "--nocapture"])
            .env(OWNER, &lock)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let ready = std::io::BufReader::new(owner.stdout.take().unwrap())
            .lines()
            .map_while(Result::ok)
            .any(|line| line.contains("kernel-test-lock-held"));
        let file = File::options()
            .read(true)
            .write(true)
            .open(d.join("x.lock.flock"));
        let blocked = file
            .as_ref()
            .is_ok_and(|f| matches!(f.try_lock(), Err(TryLockError::WouldBlock)));
        owner.kill().unwrap();
        owner.wait().unwrap();
        assert!(ready, "owner never reached its critical section");
        assert!(
            blocked,
            "a second process could not observe the owner's kernel lock"
        );
        let file = file.unwrap();
        file.try_lock()
            .expect("SIGKILL must release the kernel lock");
        file.unlock().unwrap();
        let guard = acquire(&lock, &mut std::io::sink()).unwrap();
        assert!(matches!(file.try_lock(), Err(TryLockError::WouldBlock)));
        drop(guard);
        // A child that another test forks while the guard is held has the lock
        // until its exec, so one refusal is not a leak.
        let free = try_past_fork_holds(FORK_HOLD_GRACE, || Ok(file.try_lock().is_ok())).unwrap();
        assert!(free, "dropping the guard must release the same inode");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A folder this user may not write into is no contention: acquire
    /// says so at once instead of trying again (it spun with no message).
    #[test]
    fn a_lock_that_cannot_be_made_is_an_error() {
        use std::os::unix::fs::PermissionsExt;
        if rustix::process::geteuid().is_root() {
            return; // root writes into a read-only folder
        }
        let d = tmp("readonly");
        let ro = d.join("ro");
        std::fs::create_dir(&ro).unwrap();
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
        let lock = ro.join("x.lock");
        let (tx, rx) = std::sync::mpsc::channel();
        let l = lock.clone();
        std::thread::spawn(move || {
            let _ = tx.send(acquire(&l, &mut std::io::sink()).map(drop));
        });
        let got = rx.recv_timeout(Duration::from_secs(20));
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let e = got
            .expect("acquire did not return for a folder it may not write into")
            .expect_err("acquire took a lock it could not make");
        assert_eq!(e.kind(), std::io::ErrorKind::PermissionDenied, "{e}");
        assert_eq!(
            e.to_string(),
            format!(
                "cannot create the lock {}: Permission denied (os error 13)",
                ro.join("x.lock.flock").display()
            )
        );
    }

    /// A signal stops the child og is waiting for (a download, a container
    /// run) and releases the lock only once that child is gone, as the
    /// shell's EXIT trap runs only after its command: a child left running
    /// would write under a lock the next run takes. The thread that waited
    /// for the child goes no further. This test runs itself as og.
    #[test]
    fn a_signal_stops_the_children_before_the_lock_goes() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_CHILDREN";
        if let Some(dir) = std::env::var_os(CHILD) {
            let dir = PathBuf::from(dir);
            let _held = acquire(&dir.join("x.lock"), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            let _ = crate::child::status(
                Command::new("bash")
                    .args([
                        "-c",
                        "echo $$ > \"$0.tmp\" && mv \"$0.tmp\" \"$0\" && exec sleep 60",
                    ])
                    .arg(dir.join("child.pid"))
                    // Its own stdio: a child holding og's stdout open
                    // would keep the test reading until it ends by itself.
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null()),
            );
            println!("went on after its child");
            let _ = std::io::stdout().flush();
            std::process::exit(9);
        }
        if ignored_at_start().contains(&rustix::process::Signal::TERM.as_raw()) {
            return;
        }
        let d = tmp("children");
        let mut og = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "lock::tests::a_signal_stops_the_children_before_the_lock_goes",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, &d)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let mut lines = std::io::BufReader::new(og.stdout.take().unwrap()).lines();
        assert!(lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))));
        let pid_file = d.join("child.pid");
        let start = std::time::Instant::now();
        while !pid_file.exists() && start.elapsed() < Duration::from_secs(20) {
            std::thread::sleep(Duration::from_millis(50));
        }
        let child: i32 = std::fs::read_to_string(&pid_file)
            .expect("the child never started")
            .trim()
            .parse()
            .unwrap();
        let child = rustix::process::Pid::from_raw(child).unwrap();
        let og_pid = rustix::process::Pid::from_raw(og.id() as i32).unwrap();
        rustix::process::kill_process(og_pid, rustix::process::Signal::TERM).unwrap();
        let status = og.wait().unwrap();
        // Looked at the moment og is gone: its child must be gone already.
        let left = rustix::process::test_kill_process(child).is_ok();
        if left {
            let _ = rustix::process::kill_process(child, rustix::process::Signal::KILL);
        }
        let rest: Vec<String> = lines.map_while(Result::ok).collect();
        let lock_released = can_lock(&d.join("x.lock.flock"));
        let _ = std::fs::remove_dir_all(&d);
        assert!(!left, "og exited and left its child running");
        assert_eq!(status.code(), Some(143), "{status}");
        assert!(lock_released, "the lock stayed held");
        assert!(
            !rest.iter().any(|l| l.contains("went on after its child")),
            "the waiting thread went on: {rest:?}"
        );
    }

    /// A child's own children are stopped too before the lock goes: a
    /// wrapper that dies on the signal must not leave its curl writing.
    /// The child here is a shell that starts a writer in the background and
    /// waits; on SIGTERM the shell ends at once, and the writer, its child,
    /// would write a second later. This test runs itself as og.
    #[test]
    fn a_signal_stops_a_child_s_children_before_the_lock_goes() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_GRANDCHILD";
        if let Some(dir) = std::env::var_os(CHILD) {
            // On Linux, take responsibility for the orphaned writer just as
            // og does when it is the PID 1 process in a container.
            #[cfg(target_os = "linux")]
            rustix::process::set_child_subreaper(Some(rustix::process::getpid())).unwrap();
            let dir = PathBuf::from(dir);
            let _held = acquire(&dir.join("x.lock"), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            let _ = crate::child::status(
                Command::new("bash")
                    .args([
                        "-c",
                        "( while :; do echo late >> \"$0/written\"; sleep 0.2; done ) & echo $! > \"$0/w.tmp\" && mv \"$0/w.tmp\" \"$0/writer.pid\"; wait",
                    ])
                    .arg(&dir)
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null()),
            );
            std::process::exit(9);
        }
        if ignored_at_start().contains(&rustix::process::Signal::TERM.as_raw()) {
            return;
        }
        let d = tmp("grandchild");
        let mut og = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "lock::tests::a_signal_stops_a_child_s_children_before_the_lock_goes",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, &d)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let mut lines = std::io::BufReader::new(og.stdout.take().unwrap()).lines();
        assert!(lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))));
        let pid_file = d.join("writer.pid");
        let start = std::time::Instant::now();
        while !(pid_file.exists() && d.join("written").exists())
            && start.elapsed() < Duration::from_secs(20)
        {
            std::thread::sleep(Duration::from_millis(50));
        }
        let writer = std::fs::read_to_string(&pid_file)
            .ok()
            .and_then(|text| text.trim().parse().ok())
            .and_then(rustix::process::Pid::from_raw);
        let og_pid = rustix::process::Pid::from_raw(og.id() as i32).unwrap();
        rustix::process::kill_process(og_pid, rustix::process::Signal::TERM).unwrap();
        let deadline = std::time::Instant::now() + Duration::from_secs(10);
        let status = loop {
            if let Some(status) = og.try_wait().unwrap() {
                break status;
            }
            if std::time::Instant::now() >= deadline {
                og.kill().unwrap();
                break og.wait().unwrap();
            }
            std::thread::sleep(Duration::from_millis(20));
        };
        let Some(writer) = writer else {
            let _ = std::fs::remove_dir_all(&d);
            panic!("the writer never started; shutdown returned {status}");
        };
        // Looked at the moment og is gone: the writer must be gone already.
        let left = rustix::process::test_kill_process(writer).is_ok();
        let lock_released = can_lock(&d.join("x.lock.flock"));
        let before = std::fs::read_to_string(d.join("written")).unwrap_or_default();
        std::thread::sleep(Duration::from_millis(600));
        let after = std::fs::read_to_string(d.join("written")).unwrap_or_default();
        if left {
            let _ = rustix::process::kill_process(writer, rustix::process::Signal::KILL);
        }
        let _ = std::fs::remove_dir_all(&d);
        assert!(!left, "og exited and left its child's writer running");
        assert_eq!(before, after, "the writer wrote after the lock went");
        assert_eq!(
            status.code(),
            Some(143),
            "shutdown did not finish: {status}"
        );
        assert!(lock_released, "the lock stayed held");
    }

    /// Ctrl-C, a kill or a closed terminal releases the lock and exits
    /// 128 + the signal, as setup.sh's `trap 'lock_release ...' EXIT` does.
    /// This test runs itself as the child that holds the lock.
    #[test]
    fn a_signal_releases_the_held_lock() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};
        const CHILD: &str = "OG_LOCK_TEST_HOLD";
        if let Some(lock) = std::env::var_os(CHILD) {
            let _held = acquire(Path::new(&lock), &mut std::io::sink()).unwrap();
            println!("lock-held");
            let _ = std::io::stdout().flush();
            std::thread::sleep(Duration::from_secs(60));
            std::process::exit(9);
        }
        let d = tmp("signal");
        // The child, started by bash after IGNORE (a `trap '' SIG` that
        // ignores signals, as nohup or a script's `&` does); it says when
        // it holds LOCK.
        let hold = |lock: &Path, ignore: &str| {
            let mut child = Command::new("bash")
                .args(["-c", &format!("{ignore}exec \"$0\" \"$@\"")])
                .arg(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "lock::tests::a_signal_releases_the_held_lock",
                    "--nocapture",
                    "--test-threads=1",
                ])
                .env(CHILD, lock)
                .stdin(Stdio::null())
                .stdout(Stdio::piped())
                .stderr(Stdio::null())
                .spawn()
                .unwrap();
            let mut lines = std::io::BufReader::new(child.stdout.take().unwrap()).lines();
            assert!(
                lines.any(|l| l.is_ok_and(|l| l.contains("lock-held"))),
                "the child never held {}",
                lock.display()
            );
            assert!(!can_lock(&lock.with_extension("lock.flock")));
            let pid = rustix::process::Pid::from_raw(child.id() as i32).unwrap();
            (child, pid)
        };
        for (sig, code) in [
            (rustix::process::Signal::INT, 130),
            (rustix::process::Signal::TERM, 143),
            (rustix::process::Signal::HUP, 129),
        ] {
            // A signal this test itself started with ignored (under nohup)
            // is ignored in the child too, which is the case below.
            if ignored_at_start().contains(&sig.as_raw()) {
                continue;
            }
            let lock = d.join(format!("{code}.lock"));
            let (mut child, pid) = hold(&lock, "");
            rustix::process::kill_process(pid, sig).unwrap();
            let status = child.wait().unwrap();
            assert_eq!(status.code(), Some(code), "after {sig:?}: {status}");
            assert!(
                can_lock(&lock.with_extension("lock.flock")),
                "{sig:?} left {}",
                lock.display()
            );
        }
        // Ignored when og started: still ignored, and the lock stays held.
        // Without /proc, only a bash that lists inherited ignores (4.2 or
        // later; macOS's /bin/bash 3.2 does not) tells og about them.
        let told = Path::new("/proc/self/status").exists()
            || Command::new("bash")
                .args(["-c", "trap '' HUP; bash -c 'trap -p'"])
                .output()
                .is_ok_and(|o| String::from_utf8_lossy(&o.stdout).contains("SIGHUP"));
        if !told {
            let _ = std::fs::remove_dir_all(&d);
            return;
        }
        let lock = d.join("nohup.lock");
        let (mut child, pid) = hold(&lock, "trap '' HUP INT; ");
        for sig in [rustix::process::Signal::HUP, rustix::process::Signal::INT] {
            rustix::process::kill_process(pid, sig).unwrap();
        }
        std::thread::sleep(Duration::from_millis(500));
        let gone = child.try_wait().unwrap();
        assert!(
            gone.is_none(),
            "an ignored signal ended the child: {gone:?}"
        );
        assert!(
            !can_lock(&lock.with_extension("lock.flock")),
            "an ignored signal released the lock"
        );
        rustix::process::kill_process(pid, rustix::process::Signal::TERM).unwrap();
        assert_eq!(child.wait().unwrap().code(), Some(143));
        assert!(can_lock(&lock.with_extension("lock.flock")));
        let _ = std::fs::remove_dir_all(&d);
    }

    /// OG_LOCK_FORK_ROUNDS, default 300.
    fn fork_round_count() -> usize {
        std::env::var("OG_LOCK_FORK_ROUNDS")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(300)
    }

    /// Other threads fork children while this thread takes the lock, holds it
    /// for a moment and drops it. A child forked during the hold keeps the
    /// locked description until its exec. Returns the rounds whose acquire
    /// printed a wait. OG_LOCK_FORK_ROUNDS sets the rounds (default 300).
    fn fork_rounds(name: &str, grace: Duration) -> usize {
        use std::sync::Arc;
        use std::sync::atomic::{AtomicBool, Ordering};
        let rounds = fork_round_count();
        let d = tmp(name);
        let lock = d.join("x.lock");
        let stop = Arc::new(AtomicBool::new(false));
        let forkers: Vec<_> = (0..4)
            .map(|_| {
                let stop = stop.clone();
                std::thread::spawn(move || {
                    while !stop.load(Ordering::Relaxed) {
                        let _ = std::process::Command::new("true").status();
                    }
                })
            })
            .collect();
        let mut waited = 0;
        for _ in 0..rounds {
            let mut out = Vec::new();
            let held = acquire_with_grace(&lock, &mut out, grace).unwrap();
            std::thread::sleep(Duration::from_millis(1));
            drop(held);
            if !out.is_empty() {
                waited += 1;
            }
        }
        stop.store(true, Ordering::Relaxed);
        for f in forkers {
            f.join().unwrap();
        }
        let _ = std::fs::remove_dir_all(&d);
        waited
    }

    #[test]
    fn a_child_forked_by_another_thread_is_not_reported_as_a_holder() {
        const NAME: &str =
            "lock::tests::a_child_forked_by_another_thread_is_not_reported_as_a_holder";
        const RUN: &str = "OG_LOCK_TEST_FORK_ROUNDS_RUN";
        if std::env::var_os(RUN).is_some() {
            // Its own process: these forks must not hold other tests' locks.
            println!(
                "fork-rounds-waited={}",
                fork_rounds("fork-grace", FORK_HOLD_GRACE)
            );
            return;
        }
        let out = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", NAME, "--nocapture"])
            .env(RUN, "1")
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{text}");
        // A child still between fork and exec after the grace is reported, and
        // that is correct, so a stalled runner may show a round or two. Without
        // the grace about two rounds in three report a wait, so 1 in 100 still
        // tells the two apart.
        let waited: usize = text
            .split("fork-rounds-waited=")
            .nth(1)
            .and_then(|t| t.lines().next())
            .and_then(|n| n.trim().parse().ok())
            .unwrap_or_else(|| panic!("no count: {text}"));
        assert!(
            waited * 100 <= fork_round_count(),
            "{waited} rounds waited: {text}"
        );
    }

    /// A sink that keeps what is written and tells `tx` once the wait line is
    /// in it, so a test starts its hold when a waiter really waits.
    struct WaitSignal(Vec<u8>, Option<std::sync::mpsc::Sender<()>>);

    impl Write for WaitSignal {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            self.0.extend_from_slice(b);
            if self.1.is_some() && self.0.windows(14).any(|w| w == b"  Waiting for ") {
                let _ = self.1.take().map(|tx| tx.send(()));
            }
            Ok(b.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn a_lock_held_for_two_seconds_still_reports_the_wait() {
        let d = tmp("held-2s");
        let lock = d.join("x.lock");
        let held = acquire(&lock, &mut std::io::sink()).unwrap();
        let (l, (tx, rx)) = (lock.clone(), std::sync::mpsc::channel());
        let waiter = std::thread::spawn(move || {
            let (mut out, start) = (WaitSignal(Vec::new(), Some(tx)), Instant::now());
            let _got = acquire(&l, &mut out).unwrap();
            (String::from_utf8(out.0).unwrap(), start.elapsed())
        });
        // Hold for 2 s from the waiter's wait line, far past its grace. The
        // bound fails a waiter that never reports instead of hanging.
        rx.recv_timeout(Duration::from_secs(60))
            .expect("the waiter never reported a wait");
        std::thread::sleep(Duration::from_secs(2));
        drop(held);
        let (out, waited) = waiter.join().unwrap();
        assert!(out.contains("  Waiting for "), "no wait line: {out:?}");
        assert!(waited >= Duration::from_millis(1900), "{waited:?}");
        let _ = std::fs::remove_dir_all(&d);
    }

    /// The lock a run takes with `flock -s` on `clinvar/.refresh.lock`.
    fn clinvar_reader(dir: &Path) -> File {
        let reader = File::options()
            .append(true)
            .create(true)
            .open(dir.join(CLINVAR_LOCK))
            .unwrap();
        reader.lock_shared().unwrap();
        reader
    }

    #[test]
    fn a_clinvar_writer_waits_for_a_run_that_reads_it() {
        let d = tmp("clinvar-writer");
        let reader = clinvar_reader(&d);
        // Another reader comes in beside the first one.
        drop(clinvar_lock(&d, true, &mut std::io::sink()).unwrap());
        let (dd, (tx, rx)) = (d.clone(), std::sync::mpsc::channel());
        let (done, finished) = std::sync::mpsc::channel();
        let writer = std::thread::spawn(move || {
            let mut out = WaitSignal(Vec::new(), Some(tx));
            let held = clinvar_lock(&dd, false, &mut out).unwrap();
            done.send(()).unwrap();
            drop(held);
            String::from_utf8(out.0).unwrap()
        });
        rx.recv_timeout(Duration::from_secs(60))
            .expect("the writer took the lock a run holds");
        assert!(finished.try_recv().is_err(), "the writer did not wait");
        drop(reader);
        finished
            .recv_timeout(Duration::from_secs(60))
            .expect("the writer never got the lock the run let go");
        let out = writer.join().unwrap();
        assert!(
            out.contains("clinvar-writer") && out.contains("a run or step 06"),
            "{out:?}"
        );
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_handed_clinvar_lock_is_taken_over_and_stays_with_the_parent() {
        let d = tmp("clinvar-handed");
        let path = d.join(CLINVAR_LOCK);
        let parent = File::options()
            .read(true)
            .append(true)
            .create(true)
            .open(&path)
            .unwrap();
        parent.lock().unwrap();
        drop(handed_clinvar_lock(&parent, &path).unwrap());
        assert!(!can_lock(&path), "the child's end let the parent's lock go");

        // Another file, and the right file opened anew, are not that lock.
        let other = File::create(d.join("other")).unwrap();
        let e = handed_clinvar_lock(&other, &path).unwrap_err().to_string();
        assert!(e.contains("stdin is not"), "{e}");
        let anew = File::open(&path).unwrap();
        let e = handed_clinvar_lock(&anew, &path).unwrap_err().to_string();
        assert!(e.contains("another process does"), "{e}");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_directory_held_for_two_seconds_still_reports_the_wait() {
        let d = tmp("dir-held-2s");
        let label = d.join(".setup-scores.lock");
        let held = directory_guard(&d, &label, &mut std::io::sink()).unwrap();
        let (dd, l, (tx, rx)) = (d.clone(), label.clone(), std::sync::mpsc::channel());
        let waiter = std::thread::spawn(move || {
            let (mut out, start) = (WaitSignal(Vec::new(), Some(tx)), Instant::now());
            let _got = directory_guard(&dd, &l, &mut out).unwrap();
            (String::from_utf8(out.0).unwrap(), start.elapsed())
        });
        // Hold for 2 s from the waiter's wait line, far past its grace. The
        // bound fails a waiter that never reports instead of hanging.
        rx.recv_timeout(Duration::from_secs(60))
            .expect("the waiter never reported a wait");
        std::thread::sleep(Duration::from_secs(2));
        drop(held);
        let (out, waited) = waiter.join().unwrap();
        assert!(out.contains("  Waiting for "), "no wait line: {out:?}");
        assert!(waited >= Duration::from_millis(1900), "{waited:?}");
        let _ = std::fs::remove_dir_all(&d);
    }
}
