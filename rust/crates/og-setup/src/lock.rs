//! The installers' lock, as scripts/lib/common.sh's lock_acquire makes it:
//! a folder holding its owner's process id in `pid`.
//!
//! A lock is stale when that process is gone (a killed run), or when it has
//! no pid a minute after it was made (a run killed between making the
//! folder and writing the pid). A stale lock is renamed before it is
//! removed. The scores installer also serializes takeover with Bash.
//! A live one is waited for, five seconds at a time. The lock goes when its
//! [`Lock`] is dropped, and when SIGINT, SIGTERM or SIGHUP ends og (Ctrl-C,
//! a kill, a closed terminal): the shell's `trap 'lock_release ...' EXIT`
//! removed it then too, after the command it was waiting for had exited,
//! so og first stops and reaps its children ([`crate::child`]). A signal
//! ignored when og started (nohup's SIGHUP) stays ignored, as bash keeps
//! it. A lock left by a run killed with SIGKILL is taken over as stale.

use rustix::fs::{FlockOperation, Mode, OFlags, flock};
use rustix::io::Errno;
use std::fs::{self, File, TryLockError};
use std::io::{self, Write};
use std::os::fd::AsFd;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, OnceLock};
use std::time::{Duration, SystemTime};

/// A held lock; dropping it removes the folder (lock_release).
#[derive(Debug)]
pub struct Lock {
    path: PathBuf,
}

impl Drop for Lock {
    fn drop(&mut self) {
        let mut h = held();
        let _ = std::fs::remove_dir_all(&self.path);
        h.retain(|p| p != &self.path);
    }
}

/// The locks this process holds, for [`on_signals`].
static HELD: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

fn held() -> MutexGuard<'static, Vec<PathBuf>> {
    HELD.lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Temporary staging paths this process owns, removed by [`on_signals`] after
/// children stop and before held locks are released.
static CLEANUP: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

fn cleanup_paths() -> MutexGuard<'static, Vec<PathBuf>> {
    CLEANUP
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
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
/// SIGHUP, stop and reap every child og started, then remove every held
/// lock and exit 128 + the signal (130, 143, 129), the status a shell gives
/// a script those signals end. A signal
/// this process ignored when it started stays ignored, as bash keeps it:
/// nohup's SIGHUP, the SIGINT of a job a script started with `&`.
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
                        // Held to the end, so no lock is made or dropped
                        // after the list is emptied.
                        let mut h = held();
                        let mut c = cleanup_paths();
                        for p in c.drain(..) {
                            let _ = std::fs::remove_dir_all(&p);
                        }
                        for p in h.drain(..) {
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
fn ignored_at_start() -> Vec<i32> {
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
    lock_directory(&file, label, out)?;
    Ok(file)
}

fn lock_directory(fd: impl AsFd, label: &Path, out: &mut dyn Write) -> io::Result<()> {
    match flock(&fd, FlockOperation::NonBlockingLockExclusive) {
        Ok(()) => return Ok(()),
        Err(Errno::WOULDBLOCK) => {
            let _ = writeln!(
                out,
                "  Waiting for {} (held by another installer)...",
                label.display()
            );
            let _ = out.flush();
        }
        Err(e) => return Err(e.into()),
    }
    loop {
        match flock(&fd, FlockOperation::LockExclusive) {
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
    match lock_directory(io::stdin(), &Path::new(dir).join(".setup-scores.lock"), out) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot lock annotation scores in {dir}: {e}");
            1
        }
    }
}

/// Whether a process with this pid text is alive, as `kill -0 PID` says:
/// a pid that is not a number, a process that is gone, or one this user may
/// not signal all count as gone.
pub fn alive(pid: &str) -> bool {
    match pid.parse::<i32>() {
        Ok(0) => true,
        Ok(n) if n > 0 => rustix::process::Pid::from_raw(n)
            .is_some_and(|p| rustix::process::test_kill_process(p).is_ok()),
        _ => false,
    }
}

/// Whether a lock folder with no pid is older than a minute
/// (`find LOCK -maxdepth 0 -mmin +1`). As find, it looks at the entry
/// itself: a symlink by its own age, whether or not it leads anywhere.
pub fn older_than_a_minute(lock: &Path, now: SystemTime) -> bool {
    std::fs::symlink_metadata(lock)
        .and_then(|m| m.modified())
        .ok()
        .and_then(|t| now.duration_since(t).ok())
        .is_some_and(|age| age > Duration::from_secs(60))
}

/// Why a lock is stale, or `None` when its owner may still be working.
pub fn stale(lock: &Path, now: SystemTime) -> Option<String> {
    let pid = std::fs::read_to_string(lock.join("pid"))
        .map(|p| p.trim_end_matches('\n').to_owned())
        .unwrap_or_default();
    if !pid.is_empty() {
        return (!alive(&pid)).then(|| format!("process {pid} is gone"));
    }
    older_than_a_minute(lock, now).then(|| "no owner after a minute".to_owned())
}

/// lock_acquire LOCK: wait for LOCK, take it over when it is stale, and hold
/// it with this process's id. Messages go to OUT, as the shell's echo did.
///
/// Only a lock that is there already is waited for. Any other reason the
/// folder cannot be made (its parent is not writable, the disk is
/// read-only) is an error at once, `cannot create the lock LOCK: ...`.
/// lock_acquire waits forever in that case, printing that the lock is held.
pub fn acquire(lock: &Path, out: &mut dyn Write) -> std::io::Result<Lock> {
    on_signals()?;
    loop {
        // Made and listed under the list's mutex, so a signal removes
        // every lock this process made and none it did not.
        let mut h = held();
        match std::fs::create_dir(lock) {
            Ok(()) => {
                h.push(lock.to_path_buf());
                break;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => drop(h),
            Err(e) => {
                return Err(std::io::Error::new(
                    e.kind(),
                    format!("cannot create the lock {}: {e}", lock.display()),
                ));
            }
        }
        if let Some(why) = stale(lock, SystemTime::now()) {
            let aside = PathBuf::from(format!("{}.stale.{}", lock.display(), std::process::id()));
            match std::fs::rename(lock, &aside) {
                Ok(()) => {
                    let _ = writeln!(out, "  Removing stale lock {} ({why}).", lock.display());
                    let _ = std::fs::remove_dir_all(&aside);
                }
                // Another waiter took it over first.
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                // A lock that cannot be moved aside would be tried forever.
                Err(e) => {
                    return Err(std::io::Error::new(
                        e.kind(),
                        format!(
                            "cannot remove the stale lock {} ({why}): {e}",
                            lock.display()
                        ),
                    ));
                }
            }
            continue;
        }
        // A lock that vanished between the two reads is taken next round.
        // Anything else there (a symlink, dangling or not, or a file) is
        // waited for as a lock with no pid, and taken over as stale after
        // a minute, as lock_acquire does.
        if std::fs::symlink_metadata(lock).is_err() {
            continue;
        }
        let pid = std::fs::read_to_string(lock.join("pid"))
            .map(|p| p.trim_end_matches('\n').to_owned())
            .unwrap_or_default();
        let by = if pid.is_empty() {
            "starting"
        } else {
            pid.as_str()
        };
        let _ = writeln!(
            out,
            "  Waiting for {} (held by process {by})...",
            lock.display()
        );
        let ran = crate::child::status(
            std::process::Command::new("sleep")
                .arg("5")
                .stdin(std::process::Stdio::null()),
        )
        .is_ok_and(|s| s.success());
        if !ran {
            std::thread::sleep(Duration::from_secs(5));
        }
    }
    let guard = Lock {
        path: lock.to_path_buf(),
    };
    std::fs::write(lock.join("pid"), format!("{}\n", std::process::id())).map_err(|e| {
        std::io::Error::new(
            e.kind(),
            format!("cannot write {}/pid: {e}", lock.display()),
        )
    })?;
    Ok(guard)
}

/// Owns the open file description that holds the lock.
#[derive(Debug)]
pub struct FileLock(File);

impl FileLock {
    /// A descriptor to give to a child whose writes must stay locked if
    /// the installer dies while waiting for it.
    pub(crate) fn duplicate(&self) -> io::Result<File> {
        self.0.try_clone()
    }
}

/// Wait for the installer lock and report contention on OUT. The suffix
/// keeps the persistent file separate from the old Bash lock directory,
/// which some existing installations may still have.
pub(crate) fn acquire_file(lock: &Path, out: &mut dyn Write) -> io::Result<FileLock> {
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
    let result = match file.try_lock() {
        Ok(()) => Ok(()),
        Err(TryLockError::WouldBlock) => {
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
        Err(TryLockError::Error(e)) => Err(e),
    };
    result
        .map(|()| FileLock(file))
        .map_err(|e| io::Error::new(e.kind(), format!("cannot lock {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-lock-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_dead_pid_is_stale_and_taken_over() {
        let d = tmp("dead");
        let lock = d.join("x.lock");
        std::fs::create_dir(&lock).unwrap();
        // A pid far above any kernel's default pid_max.
        std::fs::write(lock.join("pid"), "2147483646\n").unwrap();
        let mut out = Vec::new();
        let held = acquire(&lock, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(
            text,
            format!(
                "  Removing stale lock {} (process 2147483646 is gone).\n",
                lock.display()
            )
        );
        assert_eq!(
            std::fs::read_to_string(lock.join("pid")).unwrap(),
            format!("{}\n", std::process::id())
        );
        drop(held);
        assert!(!lock.exists(), "the lock stays after it is released");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_live_pid_is_not_stale() {
        let d = tmp("live");
        let lock = d.join("x.lock");
        std::fs::create_dir(&lock).unwrap();
        std::fs::write(lock.join("pid"), format!("{}\n", std::process::id())).unwrap();
        assert_eq!(stale(&lock, SystemTime::now()), None);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_pidless_lock_is_stale_only_after_a_minute() {
        let d = tmp("pidless");
        let lock = d.join("x.lock");
        std::fs::create_dir(&lock).unwrap();
        let now = SystemTime::now();
        assert_eq!(
            stale(&lock, now),
            None,
            "a new pid-less lock is a run starting"
        );
        assert_eq!(stale(&lock, now + Duration::from_secs(59)), None);
        assert_eq!(
            stale(&lock, now + Duration::from_secs(62)).as_deref(),
            Some("no owner after a minute")
        );
        let _ = std::fs::remove_dir_all(&d);
    }

    /// A buffer two threads can write and read.
    #[derive(Clone, Default)]
    struct Shared(std::sync::Arc<Mutex<Vec<u8>>>);

    impl Write for Shared {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    /// A dangling symlink where the lock goes (mkdir says it exists, and
    /// the link leads nowhere) is a lock with no pid, as for lock_acquire:
    /// waited for with its notice, never spun on in silence.
    #[test]
    fn a_dangling_symlink_at_the_lock_is_waited_for() {
        let d = tmp("dangling");
        let lock = d.join("x.lock");
        std::os::unix::fs::symlink(d.join("nowhere"), &lock).unwrap();
        let out = Shared::default();
        let mut w = out.clone();
        let l = lock.clone();
        std::thread::spawn(move || {
            let _ = acquire(&l, &mut w);
        });
        let want = format!(
            "  Waiting for {} (held by process starting)...\n",
            lock.display()
        );
        let start = std::time::Instant::now();
        let mut said = String::new();
        while start.elapsed() < Duration::from_secs(3) {
            said = String::from_utf8(out.0.lock().unwrap().clone()).unwrap();
            if said.contains(&want) {
                break;
            }
            std::thread::sleep(Duration::from_millis(20));
        }
        // Without its folder the waiter's next round fails, and it ends.
        let _ = std::fs::remove_dir_all(&d);
        assert!(
            said.starts_with(&want),
            "no waiting notice in 3 s: {said:?}"
        );
    }

    /// A dangling symlink older than a minute is a stale lock: moved aside
    /// and replaced by this process's lock, with lock_acquire's message.
    #[test]
    fn an_old_dangling_symlink_at_the_lock_is_taken_over() {
        let d = tmp("dangling-old");
        let lock = d.join("x.lock");
        std::os::unix::fs::symlink(d.join("nowhere"), &lock).unwrap();
        let old = rustix::fs::Timespec {
            tv_sec: (SystemTime::now()
                .duration_since(SystemTime::UNIX_EPOCH)
                .unwrap()
                .as_secs()
                - 120) as _,
            tv_nsec: 0,
        };
        rustix::fs::utimensat(
            rustix::fs::CWD,
            &lock,
            &rustix::fs::Timestamps {
                last_access: old,
                last_modification: old,
            },
            rustix::fs::AtFlags::SYMLINK_NOFOLLOW,
        )
        .unwrap();
        let mut out = Vec::new();
        let held = acquire(&lock, &mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            format!(
                "  Removing stale lock {} (no owner after a minute).\n",
                lock.display()
            )
        );
        assert!(std::fs::symlink_metadata(&lock).unwrap().is_dir());
        assert!(!d.join("nowhere").exists(), "the link was followed");
        drop(held);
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
                lock.display()
            )
        );
    }

    /// A stale lock that cannot be moved aside (its folder is read-only)
    /// is an error at once, naming the lock: acquire tried it again with
    /// no wait and no message, forever.
    #[test]
    fn a_stale_lock_that_cannot_be_moved_aside_is_an_error() {
        use std::os::unix::fs::PermissionsExt;
        if rustix::process::geteuid().is_root() {
            return; // root renames inside a read-only folder
        }
        let d = tmp("stale-ro");
        let ro = d.join("ro");
        std::fs::create_dir(&ro).unwrap();
        let lock = ro.join("x.lock");
        std::fs::create_dir(&lock).unwrap();
        std::fs::write(lock.join("pid"), "2147483646\n").unwrap();
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
        let (tx, rx) = std::sync::mpsc::channel();
        let l = lock.clone();
        std::thread::spawn(move || {
            let _ = tx.send(acquire(&l, &mut std::io::sink()).map(drop));
        });
        let got = rx.recv_timeout(Duration::from_secs(20));
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let e = got
            .expect("acquire did not return for a stale lock it cannot move aside")
            .expect_err("acquire took a lock it could not move aside");
        assert_eq!(e.kind(), std::io::ErrorKind::PermissionDenied, "{e}");
        assert_eq!(
            e.to_string(),
            format!(
                "cannot remove the stale lock {} (process 2147483646 is gone): Permission denied (os error 13)",
                lock.display()
            )
        );
    }

    /// A signal stops the child og is waiting for (a download, a container
    /// run) and removes the lock only once that child is gone, as the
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
        let lock_left = d.join("x.lock").exists();
        let _ = std::fs::remove_dir_all(&d);
        assert!(!left, "og exited and left its child running");
        assert_eq!(status.code(), Some(143), "{status}");
        assert!(!lock_left, "the lock stayed");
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
        let writer: i32 = std::fs::read_to_string(&pid_file)
            .expect("the writer never started")
            .trim()
            .parse()
            .unwrap();
        let writer = rustix::process::Pid::from_raw(writer).unwrap();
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
        // Looked at the moment og is gone: the writer must be gone already.
        let left = rustix::process::test_kill_process(writer).is_ok();
        let lock_left = d.join("x.lock").exists();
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
        assert!(!lock_left, "the lock stayed");
    }

    /// Ctrl-C, a kill or a closed terminal removes the lock and exits
    /// 128 + the signal, as setup.sh's `trap 'lock_release ...' EXIT` does.
    /// This test runs itself as the child that holds the lock.
    #[test]
    fn a_signal_removes_the_held_lock() {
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
                    "lock::tests::a_signal_removes_the_held_lock",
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
            assert!(lock.join("pid").exists());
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
            assert!(!lock.exists(), "{sig:?} left {}", lock.display());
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
            lock.join("pid").exists(),
            "an ignored signal removed the lock"
        );
        rustix::process::kill_process(pid, rustix::process::Signal::TERM).unwrap();
        assert_eq!(child.wait().unwrap().code(), Some(143));
        assert!(!lock.exists());
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_pid_that_is_no_number_is_gone() {
        assert!(!alive("abc"));
        assert!(!alive("-3"));
        assert!(alive(&std::process::id().to_string()));
    }

    #[test]
    fn a_kernel_lock_excludes_other_processes_and_survives_on_disk() {
        use std::io::BufRead;
        use std::process::{Command, Stdio};

        const NAME: &str =
            "lock::tests::a_kernel_lock_excludes_other_processes_and_survives_on_disk";
        const OWNER: &str = "OG_LOCK_TEST_KERNEL_OWNER";
        if let Some(path) = std::env::var_os(OWNER) {
            let _held = acquire_file(Path::new(&path), &mut std::io::sink()).unwrap();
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
        let guard = acquire_file(&lock, &mut std::io::sink()).unwrap();
        assert!(matches!(file.try_lock(), Err(TryLockError::WouldBlock)));
        drop(guard);
        file.try_lock()
            .expect("dropping the guard must release the same inode");
        let _ = std::fs::remove_dir_all(&d);
    }

}
