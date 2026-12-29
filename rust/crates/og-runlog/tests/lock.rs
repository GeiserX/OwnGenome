//! The run lock, read by `og` and by the scripts that take it. Each lock here
//! is made and judged by `scripts/lib/common.sh`, and `og_runlog::lock` must
//! say the same of it.

use og_runlog::lock::{Owner, RUN_LOCK, run_owner};
use og_runlog::state::{RunFiles, RunState, Sources};
use std::fs;
use std::io::{BufRead, BufReader};
use std::ops::Deref;
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

/// A process that ends with its test.
struct Running(Child);

impl Running {
    fn stop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        self.stop();
    }
}

/// `bash -c BODY` with common.sh sourced and `$1` the sample's folder.
fn bash(body: &str, sample: &Path) -> Command {
    let common = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/lib/common.sh");
    let mut c = Command::new("bash");
    c.arg("-c")
        .arg(format!("set -euo pipefail; . \"$0\"; {body}"))
        .arg(common)
        .arg(sample);
    c
}

/// What `run_going_on` of common.sh answers.
fn goes_on(sample: &Path) -> bool {
    let out = bash(
        "if run_going_on \"$1\"; then echo yes; else echo no; fi",
        sample,
    )
    .output()
    .unwrap();
    match String::from_utf8(out.stdout).unwrap().trim() {
        "yes" => true,
        "no" => false,
        x => panic!("{x:?}: {}", String::from_utf8_lossy(&out.stderr)),
    }
}

/// A sample's folder, removed with its test.
struct Sample(PathBuf);

impl Deref for Sample {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Sample {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// A sample whose run has started and has no end record. Its folder has the
/// process in its name: two test runs can share a target folder.
fn sample(name: &str) -> Sample {
    let d =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("lock-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("logs")).unwrap();
    fs::write(
        d.join("logs/run_status.tsv"),
        "meta\tstarted_epoch\t1000\nstep\t06\tplanned\n",
    )
    .unwrap();
    Sample(d)
}

/// A shell that takes the run lock as run-all.sh does, and keeps it.
fn holder(sample: &Path) -> Running {
    let mut child = bash(
        "lock_acquire \"$1/.run-all.lock\"; echo held; read -r _",
        sample,
    )
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let mut line = String::new();
    BufReader::new(child.stdout.take().unwrap())
        .read_line(&mut line)
        .unwrap();
    assert_eq!(line, "held\n");
    Running(child)
}

/// A shell that takes the run lock as step 34 does, and hands it back when its
/// standard input closes.
fn step(s: &Path) -> Running {
    let mut child = bash(
        "LOCK_KEEP=true lock_acquire \"$1/.run-all.lock\"; echo held; read -r _ || true; \
         lock_hand_back \"$1/.run-all.lock\"",
        s,
    )
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let mut out = String::new();
    let mut lines = BufReader::new(child.stdout.take().unwrap());
    while !out.ends_with("held\n") {
        assert_ne!(lines.read_line(&mut out).unwrap(), 0, "{out}");
    }
    Running(child)
}

/// Both sides on one lock: og's answer, after a check that Bash agrees.
fn owner(sample: &Path) -> Owner {
    let o = run_owner(sample);
    assert_eq!(goes_on(sample), o != Owner::CutOff, "{o:?}");
    o
}

fn run_state(sample: &Path) -> RunState {
    let src = Sources {
        traces: &[],
        events: None,
        stale: false,
    };
    RunFiles::read(sample, &src)
        .unwrap()
        .state("S1", &[], 2000.0, &jiff::tz::TimeZone::UTC)
        .run
}

#[test]
fn a_killed_run_is_cut_off_and_a_live_one_runs() {
    let s = sample("killed");
    let mut run = holder(&s);
    assert_eq!(owner(&s), Owner::Running);
    assert_eq!(run_state(&s), RunState::Running);
    // SIGKILL: no trap, so the lock and the open status stay behind.
    run.stop();
    assert!(s.join(RUN_LOCK).join("pid").is_file());
    assert_eq!(owner(&s), Owner::CutOff);
    assert_eq!(run_state(&s), RunState::Stopped);
}

#[test]
fn a_lock_from_another_boot_box_or_process_is_judged_as_the_scripts_do() {
    let s = sample("host");
    let _run = holder(&s);
    let file = |name: &str| s.join(RUN_LOCK).join(name);
    let host = fs::read_to_string(file("host")).unwrap();
    let start = fs::read_to_string(file("start")).unwrap();
    let f: Vec<&str> = host.trim_end().splitn(4, ' ').collect();
    assert_eq!(f.len(), 4, "{host}");
    let with = |i: usize, v: &str| {
        let mut g = f.clone();
        g[i] = v;
        fs::write(file("host"), g.join(" ") + "\n").unwrap();
        owner(&s)
    };

    // The computer restarted since. One that tells no machine ID cannot know
    // that, and protects the lock.
    let restarted = with(0, "an-earlier-boot");
    if f[2] == "-" {
        assert!(matches!(restarted, Owner::Unknown(_)), "{restarted:?}");
    } else {
        assert_eq!(restarted, Owner::CutOff);
    }
    assert!(matches!(with(1, "pid:[another]"), Owner::Unknown(_)));
    // The same boot under another name, and a computer that tells no boot.
    assert_eq!(with(3, "renamed"), Owner::Running);
    if f[2] != "-" {
        assert_eq!(with(0, "-"), Owner::Running);
    }
    fs::write(file("host"), "b0 none 0123456789ab box-b\n").unwrap();
    let Owner::Unknown(why) = owner(&s) else {
        panic!("a lock of another computer was judged here");
    };
    assert!(why.contains("(box-b)"), "{why}");
    assert_eq!(run_state(&s), RunState::Running);

    // A lock of an older version names no host, and counts as taken here.
    fs::remove_file(file("host")).unwrap();
    assert_eq!(owner(&s), Owner::Running);
    // Its process ID went to another process since.
    fs::write(file("start"), "another-start\n").unwrap();
    assert_eq!(owner(&s), Owner::CutOff);
    fs::write(file("start"), start).unwrap();
    assert_eq!(owner(&s), Owner::Running);
}

/// The run of another user goes on, though no signal may reach it: it is not
/// cut off, for the scripts and for og.
#[test]
fn a_run_of_another_user_goes_on() {
    let ps = Command::new("ps")
        .args(["-A", "-o", "pid="])
        .output()
        .unwrap();
    // The lowest numbers are of system processes, which stay.
    let mut pids: Vec<i32> = String::from_utf8(ps.stdout)
        .unwrap()
        .lines()
        .filter_map(|l| l.trim().parse().ok())
        .filter(|p| *p > 1)
        .collect();
    pids.sort_unstable();
    let of_another = pids.into_iter().find(|p| {
        let pid = rustix::process::Pid::from_raw(*p).unwrap();
        rustix::process::test_kill_process(pid) == Err(rustix::io::Errno::PERM)
    });
    let Some(pid) = of_another else {
        eprintln!("SKIP: no process of another user here that this one may not signal");
        return;
    };
    let s = sample("other-user");
    holder(&s).stop();
    assert_eq!(owner(&s), Owner::CutOff);
    fs::write(s.join(RUN_LOCK).join("pid"), format!("{pid}\n")).unwrap();
    fs::write(s.join(RUN_LOCK).join("start"), "\n").unwrap();
    assert_eq!(owner(&s), Owner::Running);
    // The number went to this process of another user since.
    fs::write(s.join(RUN_LOCK).join("start"), "another-start\n").unwrap();
    assert_eq!(owner(&s), Owner::CutOff);
}

/// A killed run-all.sh can leave its Nextflow, which goes on to write.
#[test]
fn a_nextflow_that_outlived_its_run_keeps_the_run_going() {
    let s = sample("nextflow");
    let mut nextflow = Running(
        Command::new("sleep")
            .arg("300")
            .process_group(0)
            .spawn()
            .unwrap(),
    );
    let group = nextflow.0.id().to_string();
    holder(&s).stop();
    let record = |start: &str| {
        fs::write(
            s.join(RUN_LOCK).join("nextflow"),
            format!("{group} {start}\n"),
        )
        .unwrap();
    };
    let start = bash(&format!("process_start {group}"), &s)
        .output()
        .unwrap();
    let start = String::from_utf8(start.stdout).unwrap();
    assert!(!start.trim().is_empty());

    record(start.trim());
    assert_eq!(owner(&s), Owner::Running);
    // The number belongs to another process by now.
    record("another-start");
    assert_eq!(owner(&s), Owner::CutOff);
    // The system gave no start time when the run recorded the group.
    record("");
    assert_eq!(owner(&s), Owner::Running);
    record(start.trim());
    nextflow.stop();
    assert_eq!(owner(&s), Owner::CutOff);
}

/// Step 34 takes the lock of a run that was cut off, and is no run: the sample
/// stays cut off while it works, after it, and after it was killed.
#[test]
fn a_step_that_takes_the_lock_is_not_the_run() {
    let s = sample("step");
    let mut run = holder(&s);
    let of_run = fs::read_to_string(s.join(RUN_LOCK).join("pid")).unwrap();
    run.stop();
    for killed in [true, true, false] {
        let mut now = step(&s);
        assert!(s.join(RUN_LOCK).join("step").is_file());
        assert_eq!(owner(&s), Owner::CutOff);
        assert_eq!(run_state(&s), RunState::Stopped);
        if killed {
            now.stop();
        } else {
            drop(now.0.stdin.take());
            assert!(now.0.wait().unwrap().success());
        }
        assert_eq!(owner(&s), Owner::CutOff);
    }
    // The run's own lock is back, also after two steps that were killed.
    assert_eq!(
        fs::read_to_string(s.join(RUN_LOCK).join("pid")).unwrap(),
        of_run
    );
    assert!(!s.join(".run-all.lock.before").exists());
    // A step on a sample without a lock says nothing of a run.
    fs::remove_dir_all(s.join(RUN_LOCK)).unwrap();
    let _now = step(&s);
    assert!(matches!(run_owner(&s), Owner::Unknown(_)));
    assert!(!goes_on(&s));
}

/// A step hands the lock of a cut-off run back with two renames. A kill
/// between them leaves that lock only under its waiting name. It still says
/// that the run was cut off, or the sample could not be rerun.
#[test]
fn a_lock_that_was_not_handed_back_still_says_that_the_run_was_cut_off() {
    let s = sample("hand-back");
    holder(&s).stop();
    assert_eq!(owner(&s), Owner::CutOff);
    fs::rename(s.join(RUN_LOCK), s.join(format!("{RUN_LOCK}.before"))).unwrap();
    assert_eq!(owner(&s), Owner::CutOff);
    assert_eq!(run_state(&s), RunState::Stopped);
}

/// The kept lock of an earlier run ends when a new run takes the free name:
/// after that run, it must not call the sample cut off again. A step leaves
/// it, because a step is no run.
#[test]
fn a_run_ends_a_kept_lock_and_a_step_does_not() {
    let s = sample("kept");
    let kept = s.join(format!("{RUN_LOCK}.before"));
    holder(&s).stop();
    fs::rename(s.join(RUN_LOCK), &kept).unwrap();
    let mut now = step(&s);
    drop(now.0.stdin.take());
    assert!(now.0.wait().unwrap().success());
    assert!(kept.join("pid").is_file());
    assert_eq!(owner(&s), Owner::CutOff);
    let run = holder(&s);
    assert!(!kept.exists());
    assert_eq!(owner(&s), Owner::Running);
    // The run ends well: its lock goes, and no older one speaks for it.
    drop(run);
    fs::remove_dir_all(s.join(RUN_LOCK)).unwrap();
    assert!(matches!(run_owner(&s), Owner::Unknown(_)));
    assert!(!goes_on(&s));
}

/// With no lock, or one that names no process yet, nothing says that the run
/// was cut off, so it is not called that.
#[test]
fn a_run_without_a_lock_owner_is_not_called_cut_off() {
    let s = sample("none");
    assert!(matches!(run_owner(&s), Owner::Unknown(_)));
    assert_eq!(run_state(&s), RunState::Running);
    fs::create_dir(s.join(RUN_LOCK)).unwrap();
    assert!(matches!(run_owner(&s), Owner::Unknown(_)));
    assert_eq!(run_state(&s), RunState::Running);
}
