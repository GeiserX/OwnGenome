//! `og cache` as a step calls it (docs/design/cache-keys.md): the real og
//! binary, a small step's inputs and output in a planted genome folder.
//!
//! - A second run hits; a new setting, a new panel and a raised recipe each
//!   miss; a byte-identical copy of the input, a moved GENOME_DIR and a
//!   read-only GENOME_DIR hit, and the read-only hit writes nothing there.
//! - An output made before receipts is adopted once, then hits, and a
//!   changed input after that misses.
//! - A prerequisite made before receipts passes while its sample's
//!   alignment is unchanged; after it changed, exit 2 names the file and the
//!   step to run again, and no digest.
//! - `--og` keys on og's identity; `digest` and `id` print what they say;
//!   `sealed` accepts only a file with a whole receipt of its bytes;
//!   a bad call exits 2 with the usage.

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = chmod_r(&self.0, true);
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn scratch(tag: &str) -> Dir {
    let d = std::env::temp_dir().join(format!("og-cache-cli-{}-{tag}", std::process::id()));
    let _ = chmod_r(&d, true);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    Dir(d)
}

fn chmod_r(p: &Path, writable: bool) -> std::io::Result<()> {
    let m = fs::symlink_metadata(p)?;
    if m.is_dir() {
        let mode = if writable { 0o755 } else { 0o555 };
        if writable {
            fs::set_permissions(p, fs::Permissions::from_mode(mode))?;
        }
        for e in fs::read_dir(p)? {
            chmod_r(&e?.path(), writable)?;
        }
        if !writable {
            fs::set_permissions(p, fs::Permissions::from_mode(mode))?;
        }
    } else if m.is_file() {
        let mode = if writable { 0o644 } else { 0o444 };
        fs::set_permissions(p, fs::Permissions::from_mode(mode))?;
    }
    Ok(())
}

/// og cache ARGS with GENOME_DIR and the cache folder set: (exit, stdout,
/// stderr). Simulate a step that takes its token right before sealing.
fn og(genome: &Path, cache: Option<&Path>, args: &[&str]) -> (i32, String, String) {
    if args.first() == Some(&"seal") && !args.contains(&"--token") {
        let mut hit: Vec<&str> = args.iter().copied().filter(|a| *a != "--adopted").collect();
        hit[0] = "token";
        if !args.contains(&"--adopted") {
            hit.extend(["--stage", STAGE]);
        }
        let (rc, token, err) = og_raw(genome, cache, &hit);
        if rc == 2 {
            return (rc, token, err);
        }
        let token = token.lines().next().unwrap_or("").to_owned();
        let mut a = args.to_vec();
        a.insert(1, &token);
        a.insert(1, "--token");
        if !args.contains(&"--adopted") {
            stage_outputs(args);
            a.extend(["--stage", STAGE]);
        }
        return og_raw(genome, cache, &a);
    }
    og_raw(genome, cache, args)
}

/// The staging folder a test seal names: the test writes an output where
/// readers find it, and [`og`] moves it there first, as the tool would have
/// written it.
const STAGE: &str = ".og-stage-test";

fn stage_outputs(args: &[&str]) {
    for w in args.windows(2) {
        if !matches!(w[0], "--out" | "--out-opt") {
            continue;
        }
        let Some((_, p)) = w[1].split_once('=') else {
            continue;
        };
        let p = Path::new(p);
        if !p.exists() {
            continue;
        }
        let dir = p.parent().unwrap().join(STAGE);
        fs::create_dir_all(&dir).unwrap();
        fs::rename(p, dir.join(p.file_name().unwrap())).unwrap();
    }
}

fn og_raw(genome: &Path, cache: Option<&Path>, args: &[&str]) -> (i32, String, String) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_og"));
    c.arg("cache").args(args).env("GENOME_DIR", genome);
    match cache {
        Some(d) => c.env("OG_CACHE_DIR", d),
        None => c.env_remove("OG_CACHE_DIR"),
    };
    let o = c.output().unwrap();
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// Step 99: one input, an optional panel, a setting, one output.
fn step(g: &Path, verb: &str, mode: &str, recipe: &str) -> Vec<String> {
    let mut a: Vec<String> = vec![verb.into()];
    a.extend(
        [
            "--step",
            "99",
            "--recipe",
            recipe,
            "--param",
            &format!("mode={mode}"),
            "--in",
            &format!("reads={}", g.join("S1/reads.txt").display()),
            "--res-opt",
            &format!("panel={}", g.join("panel.txt").display()),
            "--out",
            &format!("result={}", g.join("S1/out.txt").display()),
        ]
        .map(str::to_owned),
    );
    a
}

fn run(g: &Path, cache: &Path, verb: &str, mode: &str, recipe: &str) -> i32 {
    let a = step(g, verb, mode, recipe);
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    og(g, Some(cache), &a).0
}

fn genome(root: &Path) -> PathBuf {
    let g = root.join("g");
    fs::create_dir_all(g.join("S1")).unwrap();
    fs::write(g.join("S1/reads.txt"), "ACGT\n").unwrap();
    g
}

#[test]
fn a_change_of_content_setting_or_recipe_misses_and_nothing_else_does() {
    let d = scratch("keys");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    assert_eq!(run(&g, &cache, "hit", "a", "1"), 1, "no output yet");
    fs::write(g.join("S1/out.txt"), "result 1\n").unwrap();
    assert_eq!(run(&g, &cache, "seal", "a", "1"), 0);
    assert_eq!(run(&g, &cache, "hit", "a", "1"), 0, "a second run hits");
    assert_eq!(run(&g, &cache, "hit", "b", "1"), 1, "another setting");
    assert_eq!(run(&g, &cache, "hit", "a", "2"), 1, "CACHE_RECIPE raised");
    fs::write(g.join("panel.txt"), "panel\n").unwrap();
    assert_eq!(
        run(&g, &cache, "hit", "a", "1"),
        1,
        "a panel where there was none"
    );
    fs::remove_file(g.join("panel.txt")).unwrap();
    assert_eq!(run(&g, &cache, "hit", "a", "1"), 0, "the panel gone again");
    // A byte-identical copy of the input.
    let copy = d.0.join("copy");
    fs::copy(g.join("S1/reads.txt"), &copy).unwrap();
    fs::remove_file(g.join("S1/reads.txt")).unwrap();
    fs::rename(&copy, g.join("S1/reads.txt")).unwrap();
    assert_eq!(run(&g, &cache, "hit", "a", "1"), 0, "a byte-identical copy");
    // A moved GENOME_DIR.
    let moved = d.0.join("moved");
    fs::rename(&g, &moved).unwrap();
    assert_eq!(run(&moved, &cache, "hit", "a", "1"), 0, "GENOME_DIR moved");
    // The miss says why, on stderr.
    let a = step(&moved, "hit", "b", "1");
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    let (rc, _, err) = og(&moved, Some(&cache), &a);
    assert_eq!(rc, 1);
    assert!(
        err.contains("og cache: run:") && err.contains("other inputs or settings"),
        "{err}"
    );
}

#[test]
fn a_read_only_genome_folder_hits_and_stays_untouched() {
    // root writes through a read-only mode.
    if is_root() {
        eprintln!("skip: root ignores a read-only mode");
        return;
    }
    let d = scratch("ro");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "result\n").unwrap();
    // Sealed with the default cache folder, inside GENOME_DIR.
    let a = step(&g, "seal", "a", "1");
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    assert_eq!(og(&g, None, &a).0, 0);
    chmod_r(&g, false).unwrap();
    let before = listing(&g);
    let a = step(&g, "hit", "a", "1");
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    let mut c = Command::new(env!("CARGO_BIN_EXE_og"));
    c.arg("cache")
        .args(&a)
        .env("GENOME_DIR", &g)
        .env_remove("OG_CACHE_DIR")
        .env("XDG_CACHE_HOME", d.0.join("xdg"));
    let rc = c.status().unwrap().code();
    let after = listing(&g);
    chmod_r(&g, true).unwrap();
    assert_eq!(rc, Some(0), "a read-only GENOME_DIR hits");
    assert_eq!(after, before, "a hit wrote nothing in GENOME_DIR");
}

fn is_root() -> bool {
    Command::new("id")
        .arg("-u")
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim() == "0")
        .unwrap_or(false)
}

/// Every path under `p` with its size and modification time.
fn listing(p: &Path) -> Vec<(PathBuf, u64, std::time::SystemTime)> {
    let mut out = Vec::new();
    let mut stack = vec![p.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in fs::read_dir(&d).unwrap() {
            let e = e.unwrap();
            let m = fs::symlink_metadata(e.path()).unwrap();
            if m.is_dir() {
                stack.push(e.path());
            }
            out.push((e.path(), m.len(), m.modified().unwrap()));
        }
    }
    out.sort();
    out
}

#[test]
fn an_old_output_is_adopted_once_and_a_changed_input_then_misses() {
    let d = scratch("adopt");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "made before the upgrade\n").unwrap();
    assert_eq!(run(&g, &cache, "hit", "a", "1"), 1, "no receipt yet");
    let a = step(&g, "seal", "a", "1");
    let mut a: Vec<&str> = a.iter().map(String::as_str).collect();
    a.insert(1, "--adopted");
    assert_eq!(og(&g, Some(&cache), &a).0, 0, "adopted");
    let receipt = fs::read_to_string(g.join("S1/out.txt.ogkey")).unwrap();
    assert!(receipt.contains("\"adopted\": true"), "{receipt}");
    assert_eq!(
        run(&g, &cache, "hit", "a", "1"),
        0,
        "the adopted output hits"
    );
    let (rc, _, err) = og(&g, Some(&cache), &a);
    assert_eq!(rc, 1, "adopted only once");
    assert!(err.contains("already has a receipt"), "{err}");
    assert_eq!(
        fs::read_to_string(g.join("S1/out.txt")).unwrap(),
        "made before the upgrade\n"
    );
    fs::write(g.join("S1/reads.txt"), "TTTT\n").unwrap();
    assert_eq!(
        run(&g, &cache, "hit", "a", "1"),
        1,
        "a changed input after adoption"
    );
}

#[test]
fn a_prerequisite_from_before_receipts_passes_until_the_alignment_changes() {
    let d = scratch("require");
    let cache = d.0.join("cache");
    let g = d.0.join("g");
    fs::create_dir_all(g.join("S1")).unwrap();
    fs::write(g.join("S1/a.bam"), "bam A\n").unwrap();
    fs::write(g.join("S1/out.txt"), "made before the upgrade\n").unwrap();
    let args = |g: &Path| -> Vec<String> {
        [
            "hit".to_owned(),
            "--step".into(),
            "98".into(),
            "--recipe".into(),
            "1".into(),
            "--in".into(),
            format!("alignment={}", g.join("S1/a.bam").display()),
            "--require".into(),
            format!("result={}", g.join("S1/out.txt").display()),
            "--hint".into(),
            "result=scripts/99-step.sh S1".into(),
            "--producer".into(),
            format!("result=99:result:1:{}", recipe1()),
            "--out".into(),
            format!("report={}", g.join("S1/report.txt").display()),
        ]
        .to_vec()
    };
    let a = args(&g);
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    let (rc, _, err) = og(&g, Some(&cache), &a);
    assert_eq!(rc, 1, "it runs: {err}");
    fs::write(g.join("S1/a.bam"), "bam B\n").unwrap();
    let (rc, _, err) = og(&g, Some(&cache), &a);
    assert_eq!(rc, 2, "{err}");
    assert!(
        err.contains("S1/out.txt") && err.contains("Run scripts/99-step.sh S1 again"),
        "{err}"
    );
    assert!(
        !err.contains("sha256"),
        "messages name files, never digests: {err}"
    );
}

#[test]
fn og_counts_only_when_asked_and_digest_and_id_print_what_they_say() {
    let d = scratch("misc");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "result\n").unwrap();
    assert_eq!(run(&g, &cache, "seal", "a", "1"), 0);
    let a = step(&g, "hit", "a", "1");
    let mut a: Vec<&str> = a.iter().map(String::as_str).collect();
    a.push("--og");
    assert_eq!(og(&g, Some(&cache), &a).0, 1, "--og changes the key");
    let reads = g.join("S1/reads.txt");
    let out = g.join("S1/out.txt");
    let (rc, text, _) = og(&g, Some(&cache), &["digest", reads.to_str().unwrap()]);
    assert_eq!(rc, 0);
    // The SHA-256 of "ACGT\n", its size and the path.
    assert_eq!(
        text,
        format!(
            "a4b0723993d3751f3d530e3c20da4c24ccdd32e65820fba897cc5f119e85ca55\t5\t{}\n",
            reads.display()
        )
    );
    let (rc, text, _) = og(
        &g,
        Some(&cache),
        &["id", reads.to_str().unwrap(), out.to_str().unwrap()],
    );
    assert_eq!(rc, 0);
    let ids: Vec<&str> = text
        .lines()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    // An id names the bytes, for a source and a sealed output alike.
    assert!(
        ids[0].starts_with("sha256:") && ids[1].starts_with("sha256:"),
        "{text}"
    );
    let missing = g.join("S1/none");
    assert_eq!(
        og(&g, Some(&cache), &["id", missing.to_str().unwrap()]).0,
        2
    );
}

#[test]
fn a_bad_call_exits_2_with_the_usage() {
    let d = scratch("usage");
    let g = &d.0;
    for (args, want) in [
        (&[][..], "a verb is required"),
        (&["fetch"][..], "unknown verb"),
        (
            &["hit", "--step", "1", "--recipe", "x", "--out", "r=/x"][..],
            "CACHE_RECIPE number",
        ),
        (
            &["hit", "--step", "1", "--recipe", "1"][..],
            "at least one --out",
        ),
        (
            &["hit", "--step", "1", "--recipe", "1", "--out", "R=/x"][..],
            "a role of a-z",
        ),
        (
            &[
                "token", "--step", "1", "--recipe", "1", "--param", "k=a", "--param", "k=b",
            ][..],
            "given twice with two values",
        ),
        (
            &["hit", "--step", "1", "--recipe", "1", "--bogus", "x"][..],
            "unknown option",
        ),
        (
            &[
                "hit",
                "--adopted",
                "--step",
                "1",
                "--recipe",
                "1",
                "--out",
                "r=/x",
            ][..],
            "--adopted and --token are for seal",
        ),
        (&["digest"][..], "needs a FILE"),
        (
            &["seal", "--step", "1", "--recipe", "1", "--out", "r=/x"][..],
            "seal needs --token",
        ),
        (
            &[
                "seal", "--token", "t", "--step", "1", "--recipe", "1", "--out", "r=/x",
            ][..],
            "seal needs --stage",
        ),
        (
            &[
                "hit", "--stage", "s", "--step", "1", "--recipe", "1", "--out", "r=/x",
            ][..],
            "--stage is for seal",
        ),
        (
            &[
                "seal", "--token", "t", "--stage", "s", "--notes", "/n", "--step", "1", "--recipe",
                "1", "--out", "r=/x",
            ][..],
            "--notes is for hit and token",
        ),
        (
            &[
                "token", "--notes", "", "--step", "1", "--recipe", "1", "--out", "r=/x",
            ][..],
            "--notes names no folder",
        ),
        (
            &[
                "hit",
                "--step",
                "1",
                "--recipe",
                "1",
                "--producer",
                "r=99:out:one:ab",
                "--out",
                "r=/x",
            ][..],
            "STEP:OUTPUT:NUMBER:RECIPE",
        ),
        (&["recipe", "--image"][..], "needs a value"),
    ] {
        let (rc, _, err) = og_raw(g, None, args);
        assert_eq!(rc, 2, "{args:?}: {err}");
        assert!(
            err.contains("usage: og cache") && err.contains(want),
            "{args:?}: {err}"
        );
    }
    let (rc, out, _) = og(g, None, &["--help"]);
    assert_eq!(rc, 0);
    assert!(out.starts_with("usage: og cache"));
}

#[test]
fn an_old_output_is_not_adopted_once_the_step_recipe_is_above_1() {
    let d = scratch("adopt-raised");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "made by older code\n").unwrap();
    let a = step(&g, "seal", "a", "2");
    let mut a: Vec<&str> = a.iter().map(String::as_str).collect();
    a.insert(1, "--adopted");
    let (rc, _, err) = og(&g, Some(&cache), &a);
    assert_eq!(rc, 1, "{err}");
    assert!(
        err.contains("not adopted") && err.contains("CACHE_RECIPE is 2"),
        "{err}"
    );
    assert!(!g.join("S1/out.txt.ogkey").exists());
    assert_eq!(run(&g, &cache, "hit", "a", "2"), 1, "the step runs");
}

/// The recipe of a step at 1 with no image, as `og cache recipe` prints it.
fn recipe1() -> String {
    let d = std::env::temp_dir();
    let (rc, out, err) = og_raw(&d, None, &["recipe", "--recipe", "1"]);
    assert_eq!(rc, 0, "{err}");
    out.trim().to_owned()
}

#[test]
fn the_recipe_verb_counts_number_images_and_og() {
    let d = std::env::temp_dir();
    let get = |a: &[&str]| {
        let (rc, out, err) = og_raw(&d, None, a);
        assert_eq!(rc, 0, "{err}");
        out.trim().to_owned()
    };
    let one = get(&["recipe", "--recipe", "1"]);
    assert_eq!(one.len(), 64);
    assert_ne!(one, get(&["recipe", "--recipe", "2"]));
    assert_ne!(
        one,
        get(&["recipe", "--recipe", "1", "--image", "a@sha256:1"])
    );
    assert_ne!(one, get(&["recipe", "--recipe", "1", "--og"]));
}

/// The folder above, as a step in its run folder would name it.
#[test]
fn a_seal_of_the_folder_above_removes_nothing() {
    let d = scratch("above");
    let run = d.0.join("g/S1/run");
    fs::create_dir_all(run.join(".stage")).unwrap();
    let (above, beside) = (d.0.join("witness"), d.0.join("g/S1/witness"));
    for p in [&above, &beside, &run.join(".stage/x")] {
        fs::write(p, "witness").unwrap();
    }
    let step = ["--step", "99", "--recipe", "1", "--out", "workspace=.."];
    let call = |verb: &str, more: &[&str]| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_og"));
        c.args(["cache", verb]).args(step).args(more);
        c.current_dir(&run).env_remove("GENOME_DIR");
        c.env("OG_CACHE_DIR", d.0.join("c")).output().unwrap()
    };
    let token = call("token", &[]);
    let t = String::from_utf8_lossy(&token.stdout).trim().to_owned();
    let seal = call("seal", &["--token", &t, "--stage", ".stage"]);
    assert!(beside.exists(), "the seal removed the folder above");
    assert!(above.exists() && run.join(".stage/x").exists());
    assert_eq!(
        (token.status.code(), seal.status.code()),
        (Some(2), Some(2))
    );
}

/// A person may set GENOME_DIR with `..` in it; an output below it goes on.
#[test]
fn a_genome_dir_with_dots_in_it_still_works() {
    let d = scratch("genome-dots");
    let s = d.0.join("genome/S1");
    fs::create_dir_all(&s).unwrap();
    fs::create_dir_all(d.0.join("hop")).unwrap();
    let g = d.0.join("hop/../genome");
    let call = |verb: &str, out: &str, more: &[&str]| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_og"));
        c.args(["cache", verb, "--step", "99", "--recipe", "1", "--out"]);
        c.arg(format!("calls={}/{out}", g.display())).args(more);
        c.env("GENOME_DIR", &g).env("OG_CACHE_DIR", d.0.join("c"));
        c.output().unwrap()
    };
    let token = call("token", "S1/calls", &["--stage", ".stage"]);
    assert!(token.status.success(), "{token:?}");
    fs::write(s.join(".stage/calls"), "calls").unwrap();
    let t = String::from_utf8_lossy(&token.stdout).trim().to_owned();
    let seal = call("seal", "S1/calls", &["--token", &t, "--stage", ".stage"]);
    assert_eq!(seal.status.code(), Some(0), "{seal:?}");
    assert_eq!(fs::read_to_string(s.join("calls")).unwrap(), "calls");
    assert_eq!(call("hit", "S1/calls", &[]).status.code(), Some(0));
    let up = call("token", "../foo", &[]);
    assert_eq!(up.status.code(), Some(2));
    let said = String::from_utf8_lossy(&up.stderr);
    assert!(
        said.contains("which only GENOME_DIR itself may have"),
        "{said}"
    );
}

/// The answer of a verb is its stdout: with no place to write it, the verb
/// fails. A closed stdout is not among these: Rust opens /dev/null there
/// before og starts.
#[test]
fn a_verb_whose_answer_cannot_be_written_fails() {
    let d = scratch("stdout");
    let g = genome(&d.0);
    let reads = g.join("S1/reads.txt").display().to_string();
    fs::write(g.join("S1/out.txt"), "result\n").unwrap();
    assert_eq!(run(&g, &d.0.join("c"), "seal", "a", "1"), 0);
    let hit = step(&g, "hit", "a", "1");
    let hit: Vec<&str> = hit.iter().map(String::as_str).collect();
    let mut token = hit.clone();
    token[0] = "token";
    for args in [
        &["recipe", "--recipe", "1"][..],
        &["digest", &reads],
        &["id", &reads],
        &hit,
        &token,
    ] {
        let call = |out: fs::File| {
            Command::new(env!("CARGO_BIN_EXE_og"))
                .arg("cache")
                .args(args)
                .env("GENOME_DIR", &g)
                .env("OG_CACHE_DIR", d.0.join("c"))
                .stdout(out)
                .status()
                .unwrap()
                .code()
        };
        let written = fs::File::create(d.0.join("answer")).unwrap();
        assert_eq!(call(written), Some(0), "{args:?}");
        let read_only = fs::File::open(d.0.join("answer")).unwrap();
        assert_ne!(call(read_only), Some(0), "{args:?}");
    }
}

#[test]
fn a_seal_with_the_token_of_other_inputs_exits_2_and_writes_nothing() {
    let d = scratch("token");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "result\n").unwrap();
    let a = step(&g, "hit", "a", "1");
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    let (rc, token, _) = og_raw(&g, Some(&cache), &a);
    assert_eq!(rc, 1);
    let token = token.trim().to_owned();
    assert_eq!(token.len(), 64, "hit prints the key: {token}");
    let mut prepare = a;
    prepare[0] = "token";
    prepare.extend(["--stage", STAGE]);
    let (rc, staged, err) = og_raw(&g, Some(&cache), &prepare);
    assert_eq!(rc, 0, "{err}");
    assert!(staged.starts_with(&token));
    let token = staged.trim();
    // The input is replaced while the tool runs.
    fs::write(g.join("S1/reads.txt"), "TTTT\n").unwrap();
    let s = step(&g, "seal", "a", "1");
    let mut s: Vec<&str> = s.iter().map(String::as_str).collect();
    s.insert(1, token);
    s.insert(1, "--token");
    stage_outputs(&s);
    s.extend(["--stage", STAGE]);
    let (rc, _, err) = og_raw(&g, Some(&cache), &s);
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("changed while the step ran"), "{err}");
    assert!(!g.join("S1/out.txt.ogkey").exists());
    // What the tool wrote is dropped with the run, never published.
    assert!(!g.join("S1/out.txt").exists() && !g.join("S1").join(STAGE).exists());
}

#[test]
fn a_staged_seal_withdraws_an_optional_output_the_run_did_not_write() {
    let d = scratch("out-opt");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    let args = |mode: &str| -> Vec<String> {
        let mut a = step(&g, "seal", mode, "1");
        let i = a.iter().position(|x| x == "--out").unwrap();
        a[i] = "--out-opt".into();
        a
    };
    let run_opt = |mode: &str, verb: &str| {
        let mut a = args(mode);
        a[0] = verb.into();
        let a: Vec<&str> = a.iter().map(String::as_str).collect();
        og(&g, Some(&cache), &a).0
    };
    fs::write(g.join("S1/out.txt"), "result 1\n").unwrap();
    assert_eq!(run_opt("a", "seal"), 0);
    assert_eq!(run_opt("a", "hit"), 0);
    // Another setting; the tool writes nothing: the earlier output and its
    // receipt are withdrawn.
    let mut hit = args("b");
    hit[0] = "hit".into();
    let hit: Vec<&str> = hit.iter().map(String::as_str).collect();
    let (rc, token, _) = og_raw(&g, Some(&cache), &hit);
    assert_eq!(rc, 1);
    let mut prepare = hit;
    prepare[0] = "token";
    prepare.extend(["--stage", STAGE]);
    let (rc, staged, err) = og_raw(&g, Some(&cache), &prepare);
    assert_eq!(rc, 0, "{err}");
    assert!(staged.starts_with(token.trim()));
    let token = staged.trim().to_owned();
    let mut seal = args("b");
    seal.extend(["--token".into(), token, "--stage".into(), STAGE.into()]);
    let seal: Vec<&str> = seal.iter().map(String::as_str).collect();
    let (rc, _, err) = og_raw(&g, Some(&cache), &seal);
    assert_eq!(rc, 0, "{err}");
    assert!(!g.join("S1/out.txt").exists() && !g.join("S1/out.txt.ogkey").exists());
    assert_eq!(run_opt("b", "hit"), 1, "a run with no output never hits");
}

#[test]
fn a_prerequisite_from_another_producer_recipe_exits_2() {
    let d = scratch("producer");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "result\n").unwrap();
    assert_eq!(run(&g, &cache, "seal", "a", "1"), 0);
    let reader = |producer: String| -> Vec<String> {
        vec![
            "hit".to_owned(),
            "--step".into(),
            "98".into(),
            "--recipe".into(),
            "1".into(),
            "--require".into(),
            format!("result={}", g.join("S1/out.txt").display()),
            "--producer".into(),
            producer,
            "--out".into(),
            format!("report={}", g.join("S1/report.txt").display()),
        ]
    };
    let ok = reader(format!("result=99:result:1:{}", recipe1()));
    let ok: Vec<&str> = ok.iter().map(String::as_str).collect();
    let (rc, _, err) = og_raw(&g, Some(&cache), &ok);
    assert_eq!(rc, 1, "it runs: {err}");
    let d2 = std::env::temp_dir();
    let (_, two, _) = og_raw(&d2, None, &["recipe", "--recipe", "2"]);
    let raised = reader(format!("result=99:result:2:{}", two.trim()));
    let raised: Vec<&str> = raised.iter().map(String::as_str).collect();
    let (rc, _, err) = og_raw(&g, Some(&cache), &raised);
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("recipe 1, now 2"), "{err}");
    let none = reader("result=99:result:1:x".into());
    let none: Vec<&str> = none.iter().map(String::as_str).collect();
    assert_eq!(og_raw(&g, Some(&cache), &none).0, 2);
}

#[test]
fn a_hit_says_legacy_for_an_adopted_output_and_nothing_for_a_verified_one() {
    let d = scratch("legacy-line");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    fs::write(g.join("S1/out.txt"), "made before the upgrade\n").unwrap();
    let a = step(&g, "seal", "a", "1");
    let mut a: Vec<&str> = a.iter().map(String::as_str).collect();
    a.insert(1, "--adopted");
    assert_eq!(og(&g, Some(&cache), &a).0, 0, "adopted");
    let h = step(&g, "hit", "a", "1");
    let h: Vec<&str> = h.iter().map(String::as_str).collect();
    let (rc, out, _) = og(&g, Some(&cache), &h);
    assert_eq!((rc, out.lines().nth(1)), (0, Some("legacy")), "{out}");
    // Made again: a verified hit prints the key alone.
    fs::write(g.join("S1/out.txt"), "made now\n").unwrap();
    fs::remove_file(g.join("S1/out.txt.ogkey")).unwrap();
    assert_eq!(run(&g, &cache, "seal", "a", "1"), 0);
    let (rc, out, _) = og(&g, Some(&cache), &h);
    assert_eq!((rc, out.lines().count()), (0, 1), "{out}");
}

#[test]
fn verify_exits_2_for_a_staged_file_that_is_not_the_launchs() {
    let d = scratch("verify");
    let g = genome(&d.0);
    let f = g.join("S1/reads.txt");
    let (_, line, _) = og_raw(&g, None, &["digest", f.to_str().unwrap()]);
    let sha = line.split('\t').next().unwrap().to_owned();
    let work = d.0.join("work");
    fs::create_dir_all(&work).unwrap();
    let verify = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_og"))
            .current_dir(&work)
            .arg("cache")
            .arg("verify")
            .args(args)
            .output()
            .unwrap()
    };
    assert_eq!(verify(&[&sha, f.to_str().unwrap()]).status.code(), Some(0));
    assert!(work.join(".og-verify").is_file());
    assert_eq!(verify(&["--unchanged"]).status.code(), Some(0));
    fs::write(&f, "TTTT\n").unwrap();
    let o = verify(&["--unchanged"]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("changed while this task ran"));
    let o = verify(&[&sha, f.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("replaced"));
}

/// A run resumes one workspace. Two `--continues` (a legacy workspace, then
/// a verified one, or one with no receipt, then a verified one) used to keep
/// only the last, and sealed verified: a second one is now refused, and
/// nothing is sealed.
#[test]
fn a_second_continues_is_refused() {
    let d = scratch("continues-twice");
    let g = d.0.as_path();
    fs::create_dir_all(g.join("S1")).unwrap();
    fs::write(g.join("S1/in.txt"), b"input").unwrap();
    fs::write(g.join("S1/out.txt"), b"output").unwrap();
    fs::write(g.join("S1/ws_a.py"), b"workspace a").unwrap();
    fs::write(g.join("S1/ws_b.py"), b"workspace b").unwrap();
    let inp = format!("in={}", g.join("S1/in.txt").display());
    let out = format!("out={}", g.join("S1/out.txt").display());
    let (a, b) = (
        g.join("S1/ws_a.py").display().to_string(),
        g.join("S1/ws_b.py").display().to_string(),
    );
    let (rc, err) = {
        let (rc, _, err) = og_raw(
            g,
            None,
            &[
                "seal",
                "--token",
                "t",
                "--continues",
                &a,
                "--continues",
                &b,
                "--step",
                "99",
                "--recipe",
                "1",
                "--in",
                &inp,
                "--out",
                &out,
            ],
        );
        (rc, err)
    };
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("--continues is given twice"), "{err}");
    assert!(!g.join("S1/out.txt.ogkey").exists());
}

/// `token` prints the token hit prints, alone, whether or not the step
/// must run, and with no image or setting declared yet: a step takes it at
/// cache_step, before it reads anything. It takes no seal option.
#[test]
fn token_prints_the_token_hit_prints_before_any_image_or_setting() {
    let d = scratch("token-verb");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    let reads = format!("reads={}", g.join("S1/reads.txt").display());
    let panel = format!("panel={}", g.join("panel.txt").display());
    let out = format!("result={}", g.join("S1/out.txt").display());
    let bare = [
        "token",
        "--step",
        "99",
        "--recipe",
        "1",
        "--in",
        &reads,
        "--res-opt",
        &panel,
        "--out",
        &out,
    ];
    let (rc, token, err) = og_raw(&g, Some(&cache), &bare);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(token.lines().count(), 1, "{token}");
    let a = step(&g, "hit", "a", "1");
    let mut a: Vec<&str> = a.iter().map(String::as_str).collect();
    a.extend(["--image", "example/tool:1@sha256:00"]);
    let (rc, hit, _) = og_raw(&g, Some(&cache), &a);
    assert_eq!(rc, 1);
    assert_eq!(hit.lines().next(), token.lines().next());
    let mut t = bare.to_vec();
    t.extend(["--token", "x"]);
    assert_eq!(og_raw(&g, Some(&cache), &t).0, 2);
}

/// `token --presence` prints, after the token, what it saw of each declared
/// file and each index beside one: a step builds its arguments from these
/// lines, so a file gone or new after the token cannot slip into the run
/// unkeyed. An empty optional is declared absent; `--presence` is for token.
#[test]
fn token_presence_prints_what_the_token_saw_of_each_declared_file() {
    let d = scratch("token-presence");
    let cache = d.0.join("cache");
    let g = genome(&d.0);
    let reads = format!("reads={}", g.join("S1/reads.txt").display());
    let panel = format!("panel={}", g.join("panel.txt").display());
    let gone = format!("blacklist={}", g.join("blacklist.bed").display());
    fs::write(g.join("S1/reads.txt.tbi"), "index").unwrap();
    fs::write(g.join("panel.txt"), "chr1\t5\n").unwrap();
    let out = format!("result={}", g.join("S1/out.txt").display());
    let args = [
        "token",
        "--presence",
        "--step",
        "99",
        "--recipe",
        "1",
        "--in",
        &reads,
        "--res-opt",
        &panel,
        "--res-opt",
        &gone,
        "--res-opt",
        "catalog=",
        "--out",
        &out,
    ];
    let (rc, text, err) = og_raw(&g, Some(&cache), &args);
    assert_eq!(rc, 0, "{err}");
    let lines: Vec<&str> = text.lines().collect();
    let (rc, plain, _) = og_raw(
        &g,
        Some(&cache),
        &args
            .iter()
            .copied()
            .filter(|a| *a != "--presence")
            .collect::<Vec<_>>(),
    );
    assert_eq!(rc, 0);
    assert_eq!(Some(lines[0]), plain.lines().next());
    for want in [
        "present reads",
        "present reads#.tbi",
        "absent reads#.bai",
        "present res/panel",
        "absent res/blacklist",
        "absent res/catalog",
    ] {
        assert!(lines.contains(&want), "{want} not in {text}");
    }
    fs::write(g.join("blacklist.bed"), "").unwrap();
    let (_, empty, _) = og_raw(&g, Some(&cache), &args);
    assert!(empty.lines().any(|l| l == "present res/blacklist"));
    assert!(empty.lines().any(|l| l == "empty res/blacklist"));
    assert!(!empty.lines().any(|l| l == "empty res/panel"));
    // What it saw is in the token: the blacklist appearing changes it.
    fs::write(g.join("blacklist.bed"), "chr1\t0\t10\n").unwrap();
    let (_, after, _) = og_raw(&g, Some(&cache), &args);
    assert_ne!(after.lines().next(), Some(lines[0]));
    assert!(
        after.lines().any(|l| l == "present res/blacklist"),
        "{after}"
    );
    let mut hit = args.to_vec();
    hit[0] = "hit";
    let (rc, _, err) = og_raw(&g, Some(&cache), &hit);
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("--presence is for token"), "{err}");
}

#[test]
fn a_token_needs_no_output_and_sees_a_missing_required_input_absent() {
    let d = scratch("token-no-out");
    let g = genome(&d.0);
    let reads = format!("reads={}", g.join("S1/reads.txt").display());
    let gone = format!("gone={}", g.join("S1/gone.txt").display());
    let (rc, out, err) = og_raw(
        &g,
        None,
        &[
            "token",
            "--presence",
            "--step",
            "99",
            "--recipe",
            "1",
            "--in",
            &reads,
            "--in",
            &gone,
        ],
    );
    assert_eq!(rc, 0, "{err}");
    assert!(
        out.contains("present reads\n") && out.contains("absent gone\n"),
        "{out}"
    );
}

/// Prepare a synthetic old checkout before an unrelated first token.
fn upgrade(root: &Path) {
    let g = root.join("genome");
    fs::create_dir_all(&g).unwrap();
    fs::write(g.join("SENTINEL.out"), b"old").unwrap();
    fs::create_dir_all(root.join("assets")).unwrap();
    assert_eq!(
        cache_in(root, &["prepare-upgrade"]),
        (0, String::new(), String::new())
    );
    let o = cache_in(root, &["token", "--step", "00", "--recipe", "1"]);
    assert_eq!(o.0, 0, "{}", o.2);
    assert!(g.join(".owngenome-upgrade/.stamps").is_file());
}

fn cache_in(root: &Path, args: &[&str]) -> (i32, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_og"))
        .arg("cache")
        .args(args)
        .env("GENOME_DIR", root.join("genome"))
        .env("OG_CACHE_DIR", root.join("memo"))
        .env("PGP_ROOT", root)
        .env_remove("OG_DOWNLOADS")
        .output()
        .unwrap();
    (
        o.status.code().unwrap(),
        String::from_utf8(o.stdout).unwrap(),
        String::from_utf8(o.stderr).unwrap(),
    )
}

fn try_old_output(root: &Path, resource: &Path) -> (i32, String, String) {
    let res = format!("table={}", resource.display());
    let out = format!("result={}", root.join("genome/SENTINEL.out").display());
    let args = [
        "--step",
        "01",
        "--recipe",
        "1",
        "--res-opt",
        &res,
        "--out",
        &out,
    ];
    let (rc, token, err) = cache_in(root, &[&["token"][..], &args].concat());
    assert_eq!(rc, 0, "{err}");
    cache_in(
        root,
        &[&["seal", "--adopted", "--token", token.trim()][..], &args].concat(),
    )
}

#[test]
fn external_resources_require_a_cold_run() {
    for folder in [false, true] {
        let d = scratch("external");
        let root = &d.0;
        let dir = root.join("custom/assets");
        fs::create_dir_all(&dir).unwrap();
        let file = dir.join("SENTINEL.tsv");
        fs::write(&file, b"unchanged").unwrap();
        upgrade(root);
        let resource = if folder { &dir } else { &file };
        let (rc, stdout, stderr) = try_old_output(root, resource);
        assert_eq!(rc, 1, "custom resources cannot vouch for old output");
        assert!(stdout.is_empty());
        assert_eq!(
            stderr,
            "og cache: not adopted: a custom resource outside the genome and downloads folders has no upgrade record. Run the step again.\n"
        );
        assert!(!root.join("genome/SENTINEL.out.ogkey").exists());
    }
}

/// Puts `abc` in the checkout's assets/SENTINEL.tsv, named in the table of
/// released files with the SHA-256 of `released`.
fn shipped(root: &Path, released: &str) -> PathBuf {
    fs::create_dir_all(root.join("assets")).unwrap();
    let file = root.join("assets/SENTINEL.tsv");
    fs::write(&file, released).unwrap();
    let (rc, line, err) = cache_in(root, &["digest", file.to_str().unwrap()]);
    assert_eq!(rc, 0, "{err}");
    let sha = line.split('\t').next().unwrap();
    fs::write(
        root.join("assets/released_assets.tsv"),
        format!("asset\tsha256\treleases\nSENTINEL.tsv\t{sha}\tv1.0.0\n"),
    )
    .unwrap();
    fs::write(&file, "abc").unwrap();
    file
}

#[test]
fn a_shipped_file_of_an_earlier_release_exits_3_and_records_nothing() {
    let d = scratch("shipped-same");
    let root = &d.0;
    let file = shipped(root, "abc");
    fs::create_dir(root.join("genome")).unwrap();
    fs::write(root.join("genome/SENTINEL.out"), b"old").unwrap();
    for _ in 0..2 {
        let (rc, out, err) = try_old_output(root, &file);
        assert_eq!((rc, out.as_str()), (3, ""));
        assert_eq!(
            err,
            "og cache: inputs unknown, nothing recorded: a resource shipped with OwnGenome has no record of what it was when the old output was made.\n"
        );
        assert!(!root.join("genome/SENTINEL.out.ogkey").exists());
    }
    // hit knows no such answer: it says run.
    let res = format!("table={}", file.display());
    let out = format!("result={}", root.join("genome/SENTINEL.out").display());
    let (rc, _, _) = cache_in(
        root,
        &[
            "hit",
            "--step",
            "01",
            "--recipe",
            "1",
            "--res-opt",
            &res,
            "--out",
            &out,
        ],
    );
    assert_eq!(rc, 1);
}

#[test]
fn a_shipped_file_of_this_release_exits_1() {
    let d = scratch("shipped-new");
    let root = &d.0;
    let file = shipped(root, "xyz");
    fs::create_dir(root.join("genome")).unwrap();
    fs::write(root.join("genome/SENTINEL.out"), b"old").unwrap();
    let (rc, _, err) = try_old_output(root, &file);
    assert_eq!(rc, 1, "{err}");
    assert!(
        err.starts_with("og cache: not adopted: ") && !err.contains("SENTINEL"),
        "{err}"
    );
    assert!(!root.join("genome/SENTINEL.out.ogkey").exists());
}

#[test]
fn cache_miss_messages_omit_identifiers() {
    let d = scratch("diagnostics");
    let root = &d.0;
    upgrade(root);
    let out = format!("result={}", root.join("genome/SENTINEL.out").display());
    let args = ["hit", "--step", "01", "--recipe", "1", "--out", &out];
    let (rc, token, err) = cache_in(root, &args);
    assert_eq!(rc, 1);
    assert!(!format!("{token}{err}").contains("SENTINEL"));
    assert_eq!(err, "og cache: run: an output has no receipt\n");
    fs::remove_file(root.join("genome/SENTINEL.out")).unwrap();
    assert_eq!(
        cache_in(root, &args).2,
        "og cache: run: an output does not exist\n"
    );
}

#[test]
fn rejected_adoption_omits_the_resource_and_output_names() {
    let d = scratch("adoption-message");
    let root = &d.0;
    upgrade(root);
    let file = root.join("genome/SENTINEL.tsv");
    fs::write(&file, b"added").unwrap();
    let (rc, text, err) = try_old_output(root, &file);
    assert_eq!(rc, 1);
    assert!(!format!("{text}{err}").contains("SENTINEL"));
    assert_eq!(
        err,
        "og cache: not adopted: a resource was not there, or was another file, when OwnGenome was upgraded. Run the step again.\n"
    );
}

#[test]
fn a_skip_by_the_mark_exits_4_and_names_the_input() {
    let d = scratch("mark-cli");
    let g = d.0.join("genome");
    fs::create_dir_all(g.join("S1")).unwrap();
    let bam = g.join("S1/a.bam");
    fs::write(&bam, vec![7u8; 3 << 20]).unwrap();
    fs::write(g.join("table"), "table").unwrap();
    std::thread::sleep(std::time::Duration::from_millis(2300));
    let run = |memo: &str, verb: &str, more: &[&str]| {
        let o = Command::new(env!("CARGO_BIN_EXE_og"))
            .args(["cache", verb, "--step", "03a", "--recipe", "1"])
            .arg("--in")
            .arg(format!("alignment={}", bam.display()))
            .arg("--res")
            .arg(format!("table={}", g.join("table").display()))
            .arg("--out")
            .arg(format!("calls={}", g.join("S1/o.vcf").display()))
            .args(more)
            .env("GENOME_DIR", &g)
            .env("OG_CACHE_DIR", d.0.join("memo"))
            .env("OG_CACHE_MEMO", memo)
            .output()
            .unwrap();
        (
            o.status.code().unwrap(),
            String::from_utf8(o.stdout).unwrap(),
            String::from_utf8(o.stderr).unwrap(),
        )
    };
    let mark = ["--mark", "alignment"];
    let (_, token, _) = run("off", "token", &["--mark", "alignment", "--stage", "stage"]);
    fs::write(g.join("S1/stage/o.vcf"), "calls").unwrap();
    assert_eq!(token.lines().count(), 1, "nothing is recorded yet: {token}");
    let token = token.trim();
    let sealed = run("off", "seal", &["--token", token, "--stage", "stage"]);
    assert_eq!(sealed.0, 0, "{}", sealed.2);
    let token = token.split_once('.').unwrap().0;
    let (rc, quick, _) = run("off", "token", &mark);
    assert_eq!((rc, quick.lines().nth(1)), (0, Some("marked alignment")));
    let quick = quick.lines().next().unwrap();
    assert_ne!(quick, token);
    assert_eq!(
        run("off", "hit", &mark),
        (4, format!("{quick}\nmarked alignment\n"), String::new())
    );
    // Without --mark, or where the memo works, it is a plain hit.
    let plain = (0, format!("{token}\n"), String::new());
    assert_eq!(run("off", "hit", &[]), plain);
    if og_cache_memo_works(&bam) {
        assert_eq!(run("on", "hit", &mark), plain);
    }
    // For a seal, for a resource, for a role the run lacks and twice: refused.
    for (verb, more, why) in [
        (
            "seal",
            vec!["--token", token, "--stage", "stage", "--mark", "alignment"],
            "seal reads every input again",
        ),
        ("hit", vec!["--mark", "table"], "no --in or --in-opt table"),
        ("hit", vec!["--mark", "bam"], "no --in or --in-opt bam"),
        (
            "hit",
            vec!["--mark", "alignment", "--mark", "alignment"],
            "given twice",
        ),
    ] {
        let (rc, _, err) = run("off", verb, &more);
        assert!(rc == 2 && err.contains(why), "{verb} {more:?}: {rc} {err}");
    }
}

/// `og cache memo` says whether og keeps the digest of a file from run to run.
/// It records nothing.
#[test]
fn sealed_wants_a_whole_receipt_of_these_bytes() {
    let d = scratch("sealed");
    let g = genome(&d.0);
    let cache = d.0.join("cache");
    let out = g.join("S1/out.txt");
    let at = out.to_str().unwrap();
    let other = g.join("S1/other.txt");
    let sealed = |files: &[&str]| {
        let mut a = vec!["sealed"];
        a.extend(files);
        og_raw(&g, Some(&cache), &a).0
    };
    assert_eq!(sealed(&[at]), 2, "there is no file");
    fs::write(&out, "result 1\n").unwrap();
    assert_eq!(sealed(&[at]), 1, "a file without a receipt");
    assert_eq!(run(&g, &cache, "seal", "a", "1"), 0);
    assert_eq!(sealed(&[at]), 0);
    // Another input makes the result old, not another step's.
    fs::write(g.join("S1/reads.txt"), "TTTT\n").unwrap();
    assert_eq!(sealed(&[at]), 0);
    // Every file has to be one.
    fs::write(&other, "other\n").unwrap();
    assert_eq!(sealed(&[at, other.to_str().unwrap()]), 1);
    // A receipt with another field changed still names the digest of the file.
    let key = g.join("S1/out.txt.ogkey");
    let text = fs::read_to_string(&key).unwrap();
    let edited = text.replacen("\"cache_recipe\": 1", "\"cache_recipe\": 2", 1);
    assert_ne!(text, edited);
    fs::write(&key, &edited).unwrap();
    assert_eq!(sealed(&[at]), 1, "a damaged receipt");
    fs::write(&key, &text).unwrap();
    assert_eq!(sealed(&[at]), 0);
    fs::write(&out, "result 2\n").unwrap();
    assert_eq!(sealed(&[at]), 1, "other bytes");
    assert_eq!(sealed(&[]), 2, "no FILE");
}

#[test]
fn memo_says_whether_a_digest_is_kept_from_run_to_run() {
    let d = scratch("memo-verb");
    let f = d.0.join("a.bam");
    fs::write(&f, b"reads").unwrap();
    let memo = d.0.join("memo");
    let run_in = |dir: &Path, on: &str, files: &[&Path]| {
        let o = Command::new(env!("CARGO_BIN_EXE_og"))
            .args(["cache", "memo"])
            .args(files)
            .env("OG_CACHE_DIR", dir)
            .env("OG_CACHE_MEMO", on)
            .output()
            .unwrap();
        assert!(o.stdout.is_empty());
        o.status.code().unwrap()
    };
    let run = |on: &str, files: &[&Path]| run_in(&memo, on, files);
    assert_eq!(run("off", &[&f]), 1);
    assert_eq!(run("on", &[&f]), i32::from(!og_cache_memo_works(&f)));
    // A file system that cannot be asked keeps nothing.
    assert_eq!(run("on", &[&d.0.join("gone")]), 1);
    assert_eq!(run("on", &[]), 2);
    assert_eq!(run("on", &[&f, &f]), 2);
    let kept = fs::read_dir(memo.join("memo")).map_or(0, Iterator::count);
    assert_eq!(kept, 0, "it records nothing");
    // Nobody can make a folder below a file, not even root.
    assert_eq!(run_in(&f.join("cache"), "on", &[&f]), 1);
}

/// Whether this host's og keeps a memo for `p`: not in a container.
fn og_cache_memo_works(p: &Path) -> bool {
    og_cache::digest::Memo::for_host().is_some_and(|m| m.keeps(p))
}

#[test]
fn checkout_before_the_first_token_cannot_supply_legacy_evidence() {
    for kind in ["file", "folder", "removed", "unchanged"] {
        let d = scratch("release");
        let root = &d.0;
        let dir = root.join("assets/tables");
        let file = dir.join("SENTINEL.tsv");
        fs::create_dir_all(&dir).unwrap();
        fs::write(&file, b"old").unwrap();
        let genome = root.join("genome");
        fs::create_dir(&genome).unwrap();
        let out = genome.join("SENTINEL.out");
        fs::write(&out, b"old result").unwrap();
        match kind {
            "removed" => fs::remove_file(&file).unwrap(),
            "unchanged" => (),
            _ => fs::write(&file, b"new").unwrap(),
        }
        // Even a first, unrelated action must not establish a new baseline.
        let args = ["token", "--step", "00", "--recipe", "1"];
        assert_eq!(cache_in(root, &args).0, 0);
        let resource = if kind == "folder" { &dir } else { &file };
        let (rc, stdout, stderr) = try_old_output(root, resource);
        assert_eq!(rc, 1, "{kind} without a pre-checkout record");
        assert!(stdout.is_empty());
        assert_eq!(
            stderr,
            "og cache: not adopted: a resource shipped with OwnGenome is not known from a release without receipts. Run the step again.\n"
        );
        assert_eq!(fs::read(out).unwrap(), b"old result");
        assert!(!genome.join("SENTINEL.out.ogkey").exists());
    }
}

#[test]
fn preparation_cannot_backfill_an_unknown_or_version_two_baseline() {
    for v2 in [false, true] {
        let d = scratch("unknown-origin");
        let root = &d.0;
        let table = root.join("assets/table");
        fs::create_dir(root.join("assets")).unwrap();
        fs::write(&table, b"new checkout").unwrap();
        let g = root.join("genome");
        let stamps = g.join(".owngenome-upgrade/.stamps");
        if v2 {
            upgrade(root);
            // Same checksummed body, but this version might have hashed
            // replacement bytes at first use.
            let text = fs::read_to_string(&stamps).unwrap();
            fs::write(&stamps, text.replacen("og-stamps-3", "og-stamps-2", 1)).unwrap();
        } else {
            fs::create_dir(&g).unwrap();
            fs::write(g.join("SENTINEL.out"), b"old").unwrap();
            assert_eq!(
                cache_in(root, &["token", "--step", "00", "--recipe", "1"]).0,
                0
            );
        }
        let before = fs::read(&stamps).unwrap();
        let (rc, _, err) = cache_in(root, &["prepare-upgrade"]);
        assert_eq!(rc, 2);
        assert_eq!(
            err,
            "ERROR: no complete pre-upgrade asset record is available. Steps using shipped assets must run again.\n"
        );
        assert_eq!(fs::read(stamps).unwrap(), before);
        assert_eq!(try_old_output(root, &table).0, 1);
        assert!(!g.join("SENTINEL.out.ogkey").exists());
    }
}

#[test]
fn only_a_matching_prepared_asset_can_support_adoption() {
    for changed in [false, true] {
        let d = scratch("prepared");
        let root = &d.0;
        let file = shipped(root, "original");
        upgrade(root);
        if changed {
            fs::write(&file, "replacement").unwrap();
        }
        assert_eq!(try_old_output(root, &file).0, i32::from(changed));
        assert_eq!(root.join("genome/SENTINEL.out.ogkey").exists(), !changed);
    }
}

#[test]
fn failed_preparation_leaves_the_upgrade_record_available_for_retry() {
    let d = scratch("prepare-retry");
    let root = &d.0;
    let genome = root.join("genome");
    fs::create_dir(&genome).unwrap();
    fs::write(genome.join("SENTINEL.out"), b"old").unwrap();
    let stamps = genome.join(".owngenome-upgrade/.stamps");
    assert_eq!(cache_in(root, &["prepare-upgrade"]).0, 2);
    assert!(!stamps.exists());

    let file = shipped(root, "original");
    assert_eq!(cache_in(root, &["prepare-upgrade"]).0, 0);
    assert!(stamps.is_file());
    assert_eq!(try_old_output(root, &file).0, 0);
}
