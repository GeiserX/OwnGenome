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
    let args = ["--genome-dir".to_owned(), "/nonexistent".to_owned()];
    let code = run(&args, &mut out, &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(code, 2, "{err}");
    assert!(err.contains("give --sample"), "{err}");
}
