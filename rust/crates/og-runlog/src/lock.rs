//! Whether a sample's run still goes on, read from its run lock.
//!
//! `scripts/run-all.sh` holds `<sample>/.run-all.lock` while it runs. Its exit
//! trap writes the end record into `logs/run_status.tsv` and then removes the
//! lock. A run that is killed, or whose computer goes down, does neither: the
//! status alone would say for ever that it goes on. The lock names its owner,
//! so it tells the two apart, without a guess from how old a file is.
//!
//! Step 34 takes the same lock and is no run. Its lock holds a file named
//! `step`, and the lock of a cut-off run waits beside it as
//! `.run-all.lock.before` until the step ends, or for good when the step is
//! killed as it puts that lock back.
//!
//! This judges a lock as `lock_place`, `lock_stale` and `lock_nextflow_group`
//! of `scripts/lib/common.sh` do. Change both: `tests/lock.rs` holds one
//! against the other. Nothing here takes or removes a lock.

use rustix::process::{Pid, test_kill_process, test_kill_process_group};
use std::fs;
use std::path::Path;
use std::process::Command;

/// The run lock's name in the sample's folder.
pub const RUN_LOCK: &str = ".run-all.lock";

/// What the run lock says of the run that took it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Owner {
    /// Its run goes on, or the Nextflow it started does.
    Running,
    /// Its process is gone, or this computer restarted since.
    CutOff,
    /// Nothing here can tell; the text says why.
    Unknown(String),
}

/// The owner of the run lock in `sample_dir`.
pub fn run_owner(sample_dir: &Path) -> Owner {
    let mut lock = sample_dir.join(RUN_LOCK);
    // Without it a kill can have come while a step handed the lock back.
    if !lock.is_dir() || lock.join("step").exists() {
        lock = sample_dir.join(format!("{RUN_LOCK}.before"));
    }
    if !lock.is_dir() {
        return Owner::Unknown("no run lock says whether it still goes on".into());
    }
    owner_at(&lock, &this_host(), &process_start)
}

/// The owner of `lock` as a computer that calls itself `here`
/// ([`this_host`]) sees it. `started` is [`process_start`].
fn owner_at(lock: &Path, here: &str, started: &dyn Fn(Pid) -> String) -> Owner {
    let read = |name: &str| {
        let text = fs::read_to_string(lock.join(name)).unwrap_or_default();
        text.trim_end_matches('\n').to_owned()
    };
    let host = read("host");
    match place(&host, here) {
        Place::Gone => return Owner::CutOff,
        Place::Elsewhere => {
            let name = host.splitn(4, ' ').nth(3).unwrap_or("-");
            return Owner::Unknown(format!(
                "its run lock was taken on another computer or in another container ({name})"
            ));
        }
        Place::Here => {}
    }
    let Some(pid) = pid_of(&read("pid")) else {
        return Owner::Unknown("its run lock names no process".into());
    };
    if is_process(pid, &read("start"), started) || nextflow_runs(&read("nextflow"), started) {
        Owner::Running
    } else {
        Owner::CutOff
    }
}

/// Where a lock's process ID was given, seen from here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Place {
    /// In this boot of this computer.
    Here,
    /// In an earlier boot of it: no process outlives that.
    Gone,
    /// On another computer, or in another container.
    Elsewhere,
}

/// Compares two "BOOT NAMESPACE MACHINE NAME" lines, `-` for what a system
/// does not tell. A lock of an older version has no such line, and counts as
/// taken here.
fn place(owner: &str, here: &str) -> Place {
    if owner.is_empty() {
        return Place::Here;
    }
    let fields = |line: &str| {
        let mut f = line.splitn(4, ' ').map(str::to_owned);
        std::array::from_fn::<String, 4, _>(|_| f.next().unwrap_or_default())
    };
    let [boot, space, machine, name] = fields(owner);
    let [b, s, m, n] = fields(here);
    if boot != "-" && boot == b && space == s {
        Place::Here
    } else if machine == "-" || space != s || machine != m || name != n {
        Place::Elsewhere
    } else if boot == "-" || b == "-" {
        Place::Here
    } else {
        Place::Gone
    }
}

/// This computer's line, as `lock_host` prints it.
fn this_host() -> String {
    let [boot, space, machine] =
        if let Ok(boot) = fs::read_to_string("/proc/sys/kernel/random/boot_id") {
            let space = fs::read_link("/proc/self/ns/pid")
                .map(|p| p.to_string_lossy().into_owned())
                .unwrap_or_default();
            let id = fs::read_to_string("/etc/machine-id").unwrap_or_default();
            let id = id.get(..32).unwrap_or_default();
            let hex = id.bytes().all(|c| matches!(c, b'0'..=b'9' | b'a'..=b'f'));
            [
                boot.trim().to_owned(),
                space,
                if hex { id.to_owned() } else { String::new() },
            ]
        } else if Path::new("/usr/sbin/ioreg").exists() {
            let io = output("/usr/sbin/ioreg", &["-rd1", "-c", "IOPlatformExpertDevice"]);
            let id = io
                .lines()
                .find_map(|l| l.split_once("\"IOPlatformUUID\""))
                .and_then(|(_, v)| v.split('"').nth(1))
                .unwrap_or_default();
            [
                output("/usr/sbin/sysctl", &["-n", "kern.bootsessionuuid"])
                    .trim()
                    .to_owned(),
                "none".to_owned(),
                id.to_owned(),
            ]
        } else {
            Default::default()
        };
    let or_dash = |v: &str| if v.is_empty() { "-" } else { v }.to_owned();
    let machine: String = machine.chars().take(12).collect();
    let uname = rustix::system::uname();
    let name = uname.nodename().to_string_lossy();
    [&boot, &space, &machine, &*name].map(or_dash).join(" ")
}

fn output(program: &str, args: &[&str]) -> String {
    Command::new(program)
        .args(args)
        .env("LC_ALL", "C")
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).into_owned())
        .unwrap_or_default()
}

fn pid_of(text: &str) -> Option<Pid> {
    text.parse().ok().filter(|p| *p > 1).and_then(Pid::from_raw)
}

/// Whether a signal could reach it: also a process of another user counts, as
/// in `process_runs` of `common.sh`.
fn exists(answer: rustix::io::Result<()>) -> bool {
    !matches!(answer, Err(rustix::io::Errno::SRCH))
}

/// Whether a process that runs has the number of one that started at `was`: the
/// system gives the number of an ended process to a new one. Only two times that
/// differ prove it. No time proves nothing: the process can have ended since it
/// was seen, or the system did not tell, now or when the lock was made.
fn reused(was: &str, now: &str) -> bool {
    !was.is_empty() && !now.is_empty() && was != now
}

/// Whether `pid` runs and is the process that started at `start`.
fn is_process(pid: Pid, start: &str, started: &dyn Fn(Pid) -> String) -> bool {
    exists(test_kill_process(pid)) && !reused(start, &started(pid))
}

/// Whether the process group "GROUP START" that the run recorded for its
/// Nextflow still runs. Its tasks can outlive its first process, which can end
/// during the look at it, so the group comes last.
fn nextflow_runs(record: &str, started: &dyn Fn(Pid) -> String) -> bool {
    let (group, start) = record.split_once(' ').unwrap_or((record, ""));
    let Some(group) = pid_of(group) else {
        return false;
    };
    let other = exists(test_kill_process(group)) && reused(start, &started(group));
    !other && exists(test_kill_process_group(group))
}

/// When a process started, as one word; "" when it is gone, or when the system
/// does not tell.
fn process_start(pid: Pid) -> String {
    let pid = pid.as_raw_nonzero().to_string();
    if Path::new("/proc/self").exists() {
        // Field 22, in ticks since the boot. The name in field 2 can hold
        // spaces and brackets.
        let stat = fs::read_to_string(format!("/proc/{pid}/stat")).unwrap_or_default();
        stat.rsplit_once(") ")
            .and_then(|(_, rest)| rest.split(' ').nth(19))
            .unwrap_or_default()
            .to_owned()
    } else {
        output("/bin/ps", &["-o", "lstart=", "-p", &pid])
            .trim_end_matches('\n')
            .replace(' ', "")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rustix::process::{Signal, kill_process_group};
    use std::cell::RefCell;
    use std::io::{BufRead, BufReader};
    use std::os::unix::process::CommandExt;
    use std::path::PathBuf;
    use std::process::{Child, Stdio};

    /// A run that was killed, whose Nextflow group has a first process and a
    /// task. The group ends with the test.
    struct Left {
        lock: PathBuf,
        first: RefCell<Child>,
        group: Pid,
    }

    impl Left {
        fn new(name: &str) -> Left {
            let id = std::process::id();
            let lock = std::env::temp_dir().join(format!("og-lock-{name}-{id}"));
            let _ = fs::remove_dir_all(&lock);
            fs::create_dir(&lock).unwrap();
            let mut first = Command::new("sh")
                .args(["-c", "sleep 300 >/dev/null & echo up; wait"])
                .stdout(Stdio::piped())
                .process_group(0)
                .spawn()
                .unwrap();
            let mut up = String::new();
            BufReader::new(first.stdout.take().unwrap())
                .read_line(&mut up)
                .unwrap();
            assert_eq!(up, "up\n");
            let group = Pid::from_child(&first);
            let left = Left {
                lock,
                first: RefCell::new(first),
                group,
            };
            // No process has this ID: Linux and macOS stop below it.
            left.write("pid", "99999999");
            left.nextflow("then");
            left
        }
        fn write(&self, file: &str, text: &str) {
            fs::write(self.lock.join(file), format!("{text}\n")).unwrap();
        }
        fn nextflow(&self, start: &str) {
            self.write(
                "nextflow",
                &format!("{} {start}", self.group.as_raw_nonzero()),
            );
        }
        fn end_first(&self) {
            let mut first = self.first.borrow_mut();
            let _ = first.kill();
            let _ = first.wait();
        }
        fn owner(&self, started: &dyn Fn(Pid) -> String) -> Owner {
            owner_at(&self.lock, "- - - -", started)
        }
    }

    impl Drop for Left {
        fn drop(&mut self) {
            let _ = kill_process_group(self.group, Signal::KILL);
            self.end_first();
            let _ = fs::remove_dir_all(&self.lock);
        }
    }

    #[test]
    fn a_task_keeps_the_lock_when_its_first_process_ends_during_the_look() {
        let left = Left::new("ends");
        let asked = std::cell::Cell::new(0);
        let ends = |pid: Pid| {
            assert_eq!(pid, left.group);
            asked.set(asked.get() + 1);
            left.end_first();
            String::new()
        };
        assert_eq!(left.owner(&ends), Owner::Running);
        assert_eq!(asked.get(), 1);
        // The first process is gone now, and the task still runs.
        assert_eq!(left.owner(&process_start), Owner::Running);
        kill_process_group(left.group, Signal::KILL).unwrap();
        for _ in 0..1000 {
            if !exists(test_kill_process_group(left.group)) {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert_eq!(left.owner(&process_start), Owner::CutOff);
    }

    #[test]
    fn only_another_start_time_says_that_a_number_was_reused() {
        let left = Left::new("reused");
        let none = |_: Pid| String::new();
        let then = |_: Pid| "then".to_owned();
        let later = |_: Pid| "later".to_owned();
        assert_eq!(left.owner(&none), Owner::Running);
        assert_eq!(left.owner(&then), Owner::Running);
        assert_eq!(left.owner(&later), Owner::CutOff);
        // No time was recorded.
        left.nextflow("");
        assert_eq!(left.owner(&later), Owner::Running);
        // The same for the process that took the lock.
        fs::remove_file(left.lock.join("nextflow")).unwrap();
        left.write("pid", &left.group.as_raw_nonzero().to_string());
        left.write("start", "then");
        assert_eq!(left.owner(&none), Owner::Running);
        assert_eq!(left.owner(&then), Owner::Running);
        assert_eq!(left.owner(&later), Owner::CutOff);
    }

    #[test]
    fn a_lock_counts_only_in_the_boot_and_container_it_was_taken_in() {
        let here = "b1 pid:[1] aaaaaaaaaaaa box";
        for (owner, want) in [
            ("", Place::Here),
            (here, Place::Here),
            // The same boot under a new network name.
            ("b1 pid:[1] aaaaaaaaaaaa other", Place::Here),
            ("b0 pid:[1] aaaaaaaaaaaa box", Place::Gone),
            // Another container on this computer, and one after a restart.
            ("b1 pid:[2] aaaaaaaaaaaa box", Place::Elsewhere),
            ("b0 pid:[2] aaaaaaaaaaaa box", Place::Elsewhere),
            // Two computers with one name.
            ("b2 pid:[1] bbbbbbbbbbbb box", Place::Elsewhere),
            ("b2 pid:[1] - box", Place::Elsewhere),
            ("b2 pid:[1] aaaaaaaaaaaa other", Place::Elsewhere),
            ("- pid:[1] aaaaaaaaaaaa box", Place::Here),
        ] {
            assert_eq!(place(owner, here), want, "{owner}");
        }
        assert_eq!(
            place("b0 pid:[1] aaaaaaaaaaaa box", "- pid:[1] aaaaaaaaaaaa box"),
            Place::Here
        );
    }

    #[test]
    fn only_a_positive_number_above_one_is_a_process() {
        for text in ["", "0", "1", "-5", "12x", "99999999999"] {
            assert_eq!(pid_of(text), None, "{text}");
        }
        assert!(pid_of("4242").is_some());
    }
}
