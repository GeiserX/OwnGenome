//! Only og-io opens a VCF index, and only one og built for that very file
//! (`og_io::owned_index`). This test fails when the Rust source of any
//! other crate opens a `.tbi` or `.csi` another way:
//!
//! - a call of a tabix or htslib index loader (`FORBIDDEN`), or
//! - a new line that names a `.tbi` or `.csi` file. The lines there today
//!   check that an index exists, build one, hash one for a manifest or
//!   name a BAM's `.csi`; none of them reads a VCF through it. A change to
//!   that count must be reviewed and written into `NAMED` below.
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
    ("crates/og-dev/src/install_manifest.rs", 3),
    ("crates/og-facts/src/build/mod.rs", 2),
    // One line probes for a BAM's .csi; the other is the URL name of the
    // .tbi the viewer builds in memory from a VCF (Served::name). Neither
    // opens a VCF index.
    ("crates/og-live/src/viewer.rs", 2),
    ("crates/og-lookup/src/vcf.rs", 2),
    ("crates/og-recheck/src/lib.rs", 1),
    ("crates/og-recheck/src/tests.rs", 1),
    ("crates/og-setup/src/check.rs", 7),
    ("crates/og-setup/src/components.rs", 9),
    ("crates/og-setup/src/install/annotation.rs", 5),
    ("crates/og-setup/src/install/base.rs", 1),
    ("crates/og-setup/src/install/base/clinvar.rs", 16),
    ("crates/og-setup/src/install/base/data.rs", 13),
    ("crates/og-setup/src/install/panels.rs", 12),
    ("crates/og-setup/src/install/small.rs", 3),
    ("crates/og-setup/src/install/tools.rs", 7),
    ("crates/og-summary/src/collect/clinvar.rs", 1),
    ("crates/og-summary/src/collect/group_b.rs", 2),
    ("crates/og-summary/src/collect/group_c/roh.rs", 3),
    ("crates/og-summary/src/collect/group_c/traits.rs", 2),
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
        for (n, line) in text.lines().enumerate() {
            if let Some(call) = FORBIDDEN.iter().find(|c| line.contains(*c)) {
                bad.push(format!("{rel}:{}: {call}", n + 1));
            }
            if line.contains(".tbi\"") || line.contains(".csi\"") {
                *named.entry(rel.clone()).or_insert(0usize) += 1;
            }
        }
    }
    let want: BTreeMap<String, usize> = NAMED.iter().map(|(f, n)| ((*f).to_owned(), *n)).collect();
    for (f, n) in &named {
        if want.get(f) != Some(n) {
            bad.push(format!(
                "{f}: {n} lines name a .tbi or .csi, {} expected",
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
