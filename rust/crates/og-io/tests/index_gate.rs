//! Only og-io opens a VCF index, and only one og built for that very file
//! (`og_io::owned_index`). This test fails when the Rust source of any
//! other crate opens a `.tbi` or `.csi` another way:
//!
//! - a call of a tabix or htslib index loader (`FORBIDDEN`), or
//! - a new line that names a `.tbi` or `.csi` file. The lines there today
//!   check that an index exists, build one, hash one for a manifest or
//!   name a BAM's `.csi`; none of them reads a VCF through it. A change to
//!   that count must be reviewed and written into `NAMED` below, or a
//!   name-only line (such as a fixture writer) can end with the exact
//!   comment `// index-gate: not-an-open`.
//!
//! `OG_INDEX_GATE_ROOT` points the test at another copy of `rust/`, for the
//! planted-call control.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

/// Calls that load an index outside og-io.
const FORBIDDEN: &[&str] = &[
    "tabix::Reader::open",
    "tabix::Reader::with_index",
    "Reader::with_index(",
    "Reader::from_parts(",
    "tabix::Index::read",
    "tabix::Index::parse",
    "bcf::IndexedReader",
    "tbx::Reader",
    "hts_idx_load",
    "tbx_index_load",
    "bcf_index_load",
];

/// Source files outside og-io with lines that name a `.tbi` or `.csi`, and
/// how many. None opens a VCF through it.
const NAMED: &[(&str, usize)] = &[
    // Test support: writes a synthetic VCF's .tbi beside it, for the viewer
    // checks. It never opens one.
    ("crates/og-browser/src/synthetic.rs", 1),
    // The names a tool may look for beside an input, so that og cache digests
    // them into its key. It never opens one.
    ("crates/og-cache/src/action.rs", 1),
    ("crates/og-dev/src/install_manifest/compare.rs", 2),
    ("crates/og-dev/src/install_manifest/digest.rs", 1),
    ("crates/og-facts/src/build/mod.rs", 2),
    // Its unit test, which writes stand-in files. The code works out which
    // index htslib would take for an input and hashes that file. It never
    // opens a VCF through it.
    ("crates/og-identity/src/evidence.rs", 9),
    // The URL name of the .tbi the viewer builds in memory from a VCF
    // (Served::name). It opens no index. (The probe for a BAM's .csi is
    // gone: the viewer builds the reads' index too.)
    ("crates/og-live/src/viewer.rs", 1),
    ("crates/og-lookup/src/vcf.rs", 2),
    ("crates/og-recheck/src/lib.rs", 1),
    ("crates/og-recheck/src/tests.rs", 1),
    ("crates/og-setup/src/check.rs", 7),
    ("crates/og-setup/src/components.rs", 9),
    ("crates/og-setup/src/install/annotation.rs", 5),
    ("crates/og-setup/src/install/base.rs", 1),
    ("crates/og-setup/src/install/base/clinvar.rs", 16),
    ("crates/og-setup/src/install/base/data.rs", 13),
    ("crates/og-setup/src/install/panels.rs", 14),
    ("crates/og-setup/src/install/small.rs", 3),
    ("crates/og-setup/src/install/tools.rs", 8),
    ("crates/og-summary/src/collect/clinvar.rs", 1),
    ("crates/og-summary/src/collect/group_b.rs", 2),
    ("crates/og-summary/src/collect/group_c/roh.rs", 3),
    ("crates/og-summary/src/collect/group_c/traits.rs", 1),
    ("crates/og-summary/src/mito.rs", 2),
    ("crates/og-summary/src/mito/tests.rs", 2),
    ("crates/og-vcf/src/shift.rs", 2),
];

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for e in entries.flatten() {
        let p = e.path();
        if p.is_dir() {
            rust_files(&p, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            out.push(p);
        }
    }
}

/// Exact trailing comment marking a line that names `.tbi` or `.csi` without
/// opening a VCF index.
const NOT_AN_OPEN: &str = "// index-gate: not-an-open";

fn scan_text(rel: &str, text: &str, bad: &mut Vec<String>, named: &mut BTreeMap<String, usize>) {
    for (n, line) in text.lines().enumerate() {
        if let Some(call) = FORBIDDEN.iter().find(|c| line.contains(*c)) {
            bad.push(format!("{rel}:{}: {call}", n + 1));
        }
        if (line.contains(".tbi\"") || line.contains(".csi\"")) && !line.ends_with(NOT_AN_OPEN) {
            *named.entry(rel.to_owned()).or_insert(0usize) += 1;
        }
    }
}

#[test]
fn only_og_io_opens_an_index() {
    let root = std::env::var_os("OG_INDEX_GATE_ROOT").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../.."),
        PathBuf::from,
    );
    let mut files = Vec::new();
    rust_files(&root.join("og/src"), &mut files);
    for e in fs::read_dir(root.join("crates")).unwrap().flatten() {
        if e.file_name() != "og-io" {
            rust_files(&e.path().join("src"), &mut files);
        }
    }
    assert!(
        files.len() > 100,
        "the scan found only {} files",
        files.len()
    );
    let mut bad = Vec::new();
    let mut named = BTreeMap::new();
    for f in &files {
        let rel = f
            .strip_prefix(&root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        let text = fs::read_to_string(f).unwrap();
        scan_text(&rel, &text, &mut bad, &mut named);
    }
    let want: BTreeMap<String, usize> = NAMED.iter().map(|(f, n)| ((*f).to_owned(), *n)).collect();
    for (f, n) in &named {
        if want.get(f) != Some(n) {
            bad.push(format!(
                "{f}: {n} lines name a .tbi or .csi, {} expected (end name-only lines with `{NOT_AN_OPEN}`)",
                want.get(f).unwrap_or(&0)
            ));
        }
    }
    for f in want.keys().filter(|f| !named.contains_key(*f)) {
        bad.push(format!("{f}: no longer names a .tbi or .csi; update NAMED"));
    }
    assert!(
        bad.is_empty(),
        "read a VCF index only through og_io::owned_index:\n{}",
        bad.join("\n")
    );
}

#[test]
fn marked_name_only_line_is_not_counted() {
    let mut bad = Vec::new();
    let mut named = BTreeMap::new();
    scan_text(
        "crates/og-browser/src/synthetic.rs",
        "fs::write(format!(\"{}.tbi\", p.display()), out).unwrap(); // index-gate: not-an-open\n",
        &mut bad,
        &mut named,
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert!(named.is_empty(), "{named:?}");
}

#[test]
fn real_open_still_fails_with_marker_on_adjacent_line() {
    for src in [
        "// index-gate: not-an-open\ntabix::Reader::open(\"x.vcf.gz\");\n",
        "tabix::Reader::open(\"x.vcf.gz\");\n// index-gate: not-an-open\n",
        "tabix::Reader::open(\"x.vcf.gz\"); // index-gate: not-an-open\n",
    ] {
        let mut bad = Vec::new();
        let mut named = BTreeMap::new();
        scan_text("crates/example/src/lib.rs", src, &mut bad, &mut named);
        assert!(
            bad.iter().any(|b| b.contains("tabix::Reader::open")),
            "expected forbidden open to fail for:\n{src}"
        );
    }
}

#[test]
fn marker_in_middle_of_line_does_not_suppress_count() {
    for src in [
        "/* // index-gate: not-an-open */ let _ = \"x.tbi\";\n",
        "let _ = \"x.tbi\"; // index-gate: not-an-open trailing\n",
    ] {
        let mut bad = Vec::new();
        let mut named = BTreeMap::new();
        scan_text("crates/example/src/lib.rs", src, &mut bad, &mut named);
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(
            named.get("crates/example/src/lib.rs").copied(),
            Some(1),
            "expected mid-line marker not to suppress count for:\n{src}"
        );
    }
}
