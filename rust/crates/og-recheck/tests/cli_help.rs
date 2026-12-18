//! `og recheck --help` lists `--steps`, the flag its own error names, and
//! the error for a missing checkout says how to fix it. On main the error
//! said "pass --steps", a flag the help did not list, and a run with no
//! --sample outside the checkout never said that --sample was missing.

use og_recheck::cli::{NO_CHECKOUT, run};

fn help() -> String {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(run(&["--help".to_owned()], &mut out, &mut err), 0);
    String::from_utf8(out).unwrap()
}

#[test]
fn the_help_lists_steps_and_the_checkout_error_says_what_to_do() {
    let h = help();
    assert!(h.contains("--steps FILE"), "{h}");
    // Control: the flags the help listed before are still there.
    assert!(
        h.contains("--sample S") && h.contains("--affected KEYS"),
        "{h}"
    );
    assert!(NO_CHECKOUT.contains("bin/og") && NO_CHECKOUT.contains("cd into the checkout"));
}

#[test]
fn a_missing_sample_is_named_before_anything_else() {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    // A step list that cannot be read stands in for a missing checkout:
    // the test binary itself always sits inside one.
    let args = [
        "--genome-dir",
        "/nonexistent",
        "--steps",
        "/nonexistent/steps.tsv",
    ]
    .map(str::to_owned);
    let code = run(&args, &mut out, &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(code, 2, "{err}");
    assert!(err.contains("give --sample"), "{err}");
}

#[test]
fn launch_dir_needs_no_step_list() {
    let dir = std::env::temp_dir().join(format!("og-recheck-launch-{}", std::process::id()));
    std::fs::create_dir_all(dir.join(".nextflow")).unwrap();
    std::fs::write(
        dir.join(".nextflow/history"),
        "2026-12-01 10:00:00\t1m\tsilly_name\tOK\tabc\tid\tnextflow run main.nf --sample S\n",
    )
    .unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let args = [
        "--launch-dir".to_owned(),
        dir.display().to_string(),
        "--steps".to_owned(),
        "/nonexistent/steps.tsv".to_owned(),
    ];
    let code = run(&args, &mut out, &mut err);
    let _ = std::fs::remove_dir_all(&dir);
    let (out, err) = (
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    );
    assert_eq!(code, 0, "{err}");
    assert!(out.contains("-resume"), "{out}");
}
