//! `og setup prune` as a script runs it, with no terminal on stdin: it
//! lists the downloads and deletes nothing unless `--yes` is given.

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

fn scratch() -> PathBuf {
    let base = std::env::var_os("TMPDIR").map_or_else(std::env::temp_dir, PathBuf::from);
    let d = base.join(format!("og-setup-prune-cli-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("assets")).unwrap();
    fs::write(
        d.join("assets/data-sources.tsv"),
        "id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
         raw\tsetup\t13\tdownloads/raw.tar.gz\t\thttps://h/raw.tar.gz\t\t\t\t\traw.done\n",
    )
    .unwrap();
    fs::write(d.join("versions.env"), "").unwrap();
    fs::create_dir_all(d.join("g/downloads")).unwrap();
    fs::write(d.join("g/downloads/raw.tar.gz"), b"data").unwrap();
    d
}

fn prune(d: &PathBuf, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_og"))
        .args(["setup", "prune", "--root"])
        .arg(d)
        .args(extra)
        .env("GENOME_DIR", d.join("g"))
        .env_remove("OG_DOWNLOADS")
        .stdin(Stdio::null())
        .output()
        .expect("og runs")
}

#[test]
fn with_no_terminal_prune_refuses_unless_yes() {
    let d = scratch();
    let raw = d.join("g/downloads/raw.tar.gz");
    let o = prune(&d, &[]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert_eq!(o.status.code(), Some(1), "{err}");
    assert!(String::from_utf8_lossy(&o.stdout).contains("1 file, 4 bytes to delete."));
    assert!(
        err.contains("Nothing was removed") && err.contains("--yes"),
        "{err}"
    );
    assert!(raw.exists(), "deleted with no terminal and no --yes");

    let o = prune(&d, &["--yes"]);
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(String::from_utf8_lossy(&o.stdout).ends_with("1 file, freed 4 bytes.\n"));
    assert!(!raw.exists(), "--yes did not delete");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn prune_help_is_its_own_text() {
    let o = Command::new(env!("CARGO_BIN_EXE_og"))
        .args(["setup", "prune", "--help"])
        .stdin(Stdio::null())
        .output()
        .expect("og runs");
    let help = String::from_utf8_lossy(&o.stdout);
    assert_eq!(o.status.code(), Some(0));
    assert!(
        help.contains("It deletes nothing else.") && help.contains("--yes"),
        "{help}"
    );
}
