//! Every process og's setup starts goes through here, so a signal that ends
//! og can stop them before an installer lock goes ([`crate::lock`]).
//!
//! The shell runs its `trap 'lock_release ...' EXIT` only after the
//! command it is waiting for has exited, so a curl killed with setup never
//! writes into a `.part` file a new run has locked. og goes further. Once
//! og watches for signals (its first lock), each child starts in a process
//! group of its own, so what that child starts (a wrapper's curl, a shell
//! pipeline) is in the group too. On SIGINT, SIGTERM or SIGHUP no new child
//! starts, every group gets the signal, and the locks go once every child
//! has been reaped and every group is empty. After 30 seconds og sends
//! SIGKILL to groups still present. It reaps orphaned descendants it has
//! adopted, for example as PID 1 in a container, and waits at most 10
//! seconds more before reporting a timeout and releasing the locks.
//! A process that leaves its group (setsid) is outside this supervision.
//! A child in a group of its own is outside the
//! terminal's foreground group. This module supplies null stdin or an
//! explicit pipe so it cannot read the terminal. When og is stopping, the
//! thread that waited for a child parks until og exits with the signal status.

use std::io;
use std::os::unix::process::CommandExt;
use std::process::{Child, Command, ExitStatus, Output, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

struct Running {
    /// A signal is ending og: nothing starts any more.
    stopping: bool,
    /// The children started and not yet reaped.
    pids: Vec<u32>,
    /// The process groups of the children started in one of their own
    /// (each one's id is its first child's pid), while a process is in it.
    groups: Vec<u32>,
}

static RUNNING: Mutex<Running> = Mutex::new(Running {
    stopping: false,
    pids: Vec::new(),
    groups: Vec::new(),
});
/// og forwards the signals that end it: children start in groups of their
/// own ([`own_groups`]).
static GROUPS: AtomicBool = AtomicBool::new(false);

/// From now on each child starts in a process group of its own. The lock
/// calls it once it watches SIGINT, SIGTERM and SIGHUP, so a signal from
/// the terminal, which reaches only og's own group, still reaches every
/// child: og forwards it ([`stop_all`]).
pub(crate) fn own_groups() {
    GROUPS.store(true, Ordering::SeqCst);
}

fn pid_of(p: u32) -> Option<rustix::process::Pid> {
    i32::try_from(p)
        .ok()
        .and_then(rustix::process::Pid::from_raw)
}

/// Whether a process is still in group G.
fn group_alive(g: u32) -> bool {
    pid_of(g).is_some_and(|p| rustix::process::test_kill_process_group(p).is_ok())
}
/// Notified each time a child leaves the list.
static LEFT: Condvar = Condvar::new();

fn running() -> MutexGuard<'static, Running> {
    RUNNING.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Wait here until og exits (the signal thread ends the process).
fn hold_forever() -> ! {
    loop {
        std::thread::park();
    }
}

/// A child in the list, until [`Ticket::done`] after its wait.
#[derive(Debug)]
pub struct Ticket(u32);

impl Ticket {
    /// The child has been reaped: take it off the list. When a signal is
    /// ending og, this thread goes no further.
    pub fn done(self) {
        drop(self);
        if running().stopping {
            hold_forever();
        }
    }
}

impl Drop for Ticket {
    fn drop(&mut self) {
        let mut r = running();
        r.pids.retain(|&p| p != self.0);
        // A group with nothing left in it goes: its id may be reused.
        r.groups.retain(|&g| g != self.0 || group_alive(g));
        LEFT.notify_all();
    }
}

/// Start a child with stdin closed off from og's terminal. The child stays
/// listed until its [`Ticket`] is done.
pub fn spawn(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::null()))
}

/// Start a child with a pipe for its stdin. The caller writes to and closes
/// the pipe before waiting for the child.
pub fn spawn_piped(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    start(cmd.stdin(Stdio::piped()))
}

fn start(cmd: &mut Command) -> io::Result<(Child, Ticket)> {
    let mut r = running();
    if r.stopping {
        drop(r);
        hold_forever();
    }
    let grouped = GROUPS.load(Ordering::SeqCst);
    if grouped {
        cmd.process_group(0);
    }
    r.groups.retain(|&g| group_alive(g));
    let child = cmd.spawn()?;
    let pid = child.id();
    r.pids.push(pid);
    if grouped {
        r.groups.push(pid);
    }
    Ok((child, Ticket(pid)))
}

/// Wait for a child with null stdin. Stdout and stderr retain the caller's
/// settings and otherwise inherit og's.
pub fn status(cmd: &mut Command) -> io::Result<ExitStatus> {
    let (mut child, ticket) = spawn(cmd)?;
    let status = child.wait();
    ticket.done();
    status
}

/// Wait for a child with null stdin and capture stdout. Stderr retains
/// the caller's setting and otherwise inherits og's.
pub fn output(cmd: &mut Command) -> io::Result<Output> {
    cmd.stdout(Stdio::piped());
    let (child, ticket) = spawn(cmd)?;
    let output = child.wait_with_output();
    ticket.done();
    output
}

/// Stop the managed processes and reap any adopted descendants. Give them
/// 30 seconds to exit after the initial signal and up to 10 seconds after
/// SIGKILL.
pub(crate) fn stop_all(sig: i32) {
    let mut r = running();
    r.stopping = true;
    send(&r, sig);
    r = wait_for_none(r, Duration::from_secs(30));
    if busy(&mut r) {
        send(&r, signal_hook::consts::SIGKILL);
        r = wait_for_none(r, Duration::from_secs(10));
        if busy(&mut r) {
            eprintln!(
                "og: timed out waiting for its processes after SIGKILL. Releasing setup locks."
            );
        }
    }
}

fn busy(r: &mut Running) -> bool {
    use rustix::process::{WaitOptions, waitpgid};

    if !r.pids.is_empty() {
        return true;
    }
    // Wait for each Ticket's owner to reap its direct child before calling
    // waitpgid. Any children still in these groups belong to us only if
    // they were adopted as orphans, such as when running as PID 1.
    r.groups.retain(|&g| {
        if let Some(group) = pid_of(g) {
            while let Ok(Some(_)) = waitpgid(group, WaitOptions::NOHANG) {}
        }
        group_alive(g)
    });
    !r.groups.is_empty()
}

fn send(r: &Running, sig: i32) {
    let Some(sig) = rustix::process::Signal::from_named_raw(sig) else {
        return;
    };
    for &g in &r.groups {
        if let Some(p) = pid_of(g) {
            let _ = rustix::process::kill_process_group(p, sig);
        }
    }
    for &p in &r.pids {
        if let Some(pid) = pid_of(p) {
            let _ = rustix::process::kill_process(pid, sig);
        }
    }
}

fn wait_for_none(
    mut r: MutexGuard<'static, Running>,
    limit: Duration,
) -> MutexGuard<'static, Running> {
    let end = Instant::now() + limit;
    while busy(&mut r) {
        let left = end.saturating_duration_since(Instant::now());
        if left.is_zero() {
            break;
        }
        // A group empties without a word: look again at least every 50 ms.
        r = LEFT
            .wait_timeout(r, left.min(Duration::from_millis(50)))
            .unwrap_or_else(PoisonError::into_inner)
            .0;
    }
    r
}
