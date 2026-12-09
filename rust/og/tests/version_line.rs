//! `og version` and `og --version` name the release first, then the tree
//! hash and target the build came from. On main they printed only
//! `og rust tree <hash> (<target>)`, so a person could not tell which
//! release they had.

use std::process::Command;

fn version(flag: &str) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_og"))
        .arg(flag)
        .output()
        .unwrap();
    assert!(out.status.success(), "og {flag}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn the_version_line_names_the_release_then_the_tree() {
    for flag in ["version", "--version"] {
        let line = version(flag);
        let want = format!("og {} (rust tree ", env!("CARGO_PKG_VERSION"));
        assert!(line.starts_with(&want), "og {flag}: {line:?}");
        let tail = &line[want.len()..];
        let (hash, rest) = tail.split_once(", ").unwrap_or_else(|| panic!("{line:?}"));
        // A plain cargo build stamps `unknown`; bin/og passes the real hash.
        assert!(
            hash == "unknown"
                || ((40..=64).contains(&hash.len()) && hash.bytes().all(|b| b.is_ascii_hexdigit())),
            "{line:?}"
        );
        assert!(rest.ends_with(")\n") && rest.len() > 2, "{line:?}");
    }
}
