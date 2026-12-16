//! `og dev --help` is og-dev's own usage, every line of it, plus the lines
//! of the `og dev` verbs the og binary runs itself. og-dev's test
//! `og_dev_usage_lists_every_sub_verb` keeps those lines in step with each
//! verb's own usage, so this pins the public help to the verbs that exist.

use std::process::Command;

#[test]
fn og_dev_help_prints_every_line_of_og_dev_usage() {
    let out = Command::new(env!("CARGO_BIN_EXE_og"))
        .args(["dev", "--help"])
        .output()
        .expect("og dev --help runs");
    assert!(out.status.success(), "og dev --help failed");
    let help = String::from_utf8(out.stdout).expect("utf-8 help");
    let shown: Vec<&str> = help
        .lines()
        .map(|l| l.trim_start_matches("usage:").trim())
        .collect();
    let missing: Vec<&str> = og_dev::USAGE
        .lines()
        .map(|l| l.trim_start_matches("usage:").trim())
        .filter(|l| !l.is_empty() && !shown.contains(l))
        .collect();
    assert!(missing.is_empty(), "og dev --help lacks: {missing:?}");
    for verb in [
        "og dev evidence lpa-truth|lpa-bench [args]",
        "og dev pgs trait|label-match|metric-match|licence [args]",
        "og dev freshness [--out FILE]",
    ] {
        assert!(
            shown.iter().any(|l| l.starts_with(verb)),
            "og dev --help lacks {verb}"
        );
    }
}
