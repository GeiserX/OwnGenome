//! `og y tree-place` gives one vote to one observation. Synthetic tree,
//! tables and pileups (no real sample):
//!
//! ```text
//! (root) -> R (r1, m1) -> R2 (m1, r2a)
//!        -> L (l1, l1dup; one site)
//! ```
//!
//! 1. m1 is on R and on R2 at one site: its derived call is R's evidence
//!    and cannot place the sample on R2 until an R2 site of its own is
//!    derived;
//! 2. two names of L at one site give L one derived call, not two.

use std::fs;
use std::path::{Path, PathBuf};

const TREE: &str = r#"{"id": "", "snps": "", "children": [
 {"id": "R", "snps": "r1, m1", "children": [
  {"id": "R2", "snps": "m1, r2a", "children": []}]},
 {"id": "L", "snps": "l1, l1dup", "children": []}]}"#;

/// name, position, ancestral, derived.
const TABLE: [(&str, u32, char, char); 5] = [
    ("r1", 3000100, 'C', 'T'),
    ("m1", 3000200, 'A', 'T'),
    ("r2a", 3000300, 'G', 'A'),
    ("l1", 3000400, 'T', 'A'),
    ("l1dup", 3000400, 'T', 'A'),
];

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-y-dup-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn setup(d: &Path) {
    setup_with(d, TREE, &TABLE);
}

fn setup_with(d: &Path, tree: &str, table: &[(&str, u32, char, char)]) {
    let rows: String = table
        .iter()
        .map(|(n, p, a, de)| format!("chry\t{n}\tR-{n}\t{p}\t{a}->{de}\t{a}\t{de}\n"))
        .collect();
    fs::write(d.join("current_tree.json"), tree).unwrap();
    fs::write(d.join("positions_ftdna_hg38.txt"), rows).unwrap();
    fs::write(d.join("positions_yfull_hg38.txt"), "").unwrap();
    fs::write(
        d.join("version.txt"),
        "tree\tYFull YTree test\npositions\ttest tables\n",
    )
    .unwrap();
}

/// The `_y_tree.txt` row and the `_y_tree_path.tsv` rows of a pileup where
/// each named SNP reads derived at depth 12.
fn place(d: &Path, tag: &str, derived: &[&str]) -> (Vec<(String, String)>, String) {
    place_with(d, &TABLE, tag, derived)
}

fn place_with(
    d: &Path,
    table: &[(&str, u32, char, char)],
    tag: &str,
    derived: &[&str],
) -> (Vec<(String, String)>, String) {
    let pileup: String = derived
        .iter()
        .map(|n| {
            let (_, pos, _, der) = table.iter().find(|r| r.0 == *n).unwrap();
            format!(
                "chrY\t{pos}\tN\t12\t{}\t{}\n",
                der.to_string().repeat(12),
                "I".repeat(12)
            )
        })
        .collect();
    let pileup_file = d.join(format!("{tag}.pileup"));
    fs::write(&pileup_file, pileup).unwrap();
    let prefix = d.join(tag);
    let args: Vec<String> = [
        "--tree-dir",
        d.to_str().unwrap(),
        "--pileup",
        pileup_file.to_str().unwrap(),
        "--sample",
        "S",
        "--out-prefix",
        prefix.to_str().unwrap(),
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = og_reports::y::cli(Some("tree-place"), &args, &mut out, &mut err);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
    let row = fs::read_to_string(format!("{}_y_tree.txt", prefix.display())).unwrap();
    let mut lines = row.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let vals: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row = head
        .iter()
        .zip(vals)
        .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
        .collect();
    let path = fs::read_to_string(format!("{}_y_tree_path.tsv", prefix.display())).unwrap();
    (row, path)
}

fn get<'a>(row: &'a [(String, String)], k: &str) -> &'a str {
    row.iter().find(|(h, _)| h == k).map_or("", |(_, v)| v)
}

#[test]
fn a_site_shared_with_the_parent_does_not_place_the_child() {
    let d = scratch("parent-child");
    setup(&d);
    let (row, _) = place(&d, "shared", &["r1", "m1"]);
    assert_eq!(get(&row, "Hg"), "R", "{row:?}");
    assert_eq!(get(&row, "Path_derived"), "2", "{row:?}");
    // The table says it counts each site once, so og summary collect reads
    // it; a table without the mark is from before and is recomputed.
    assert_eq!(get(&row, "Site_votes"), "once", "{row:?}");
    // The control: an R2 site of its own places the sample on R2.
    let (row, _) = place(&d, "own", &["r1", "m1", "r2a"]);
    assert_eq!(get(&row, "Hg"), "R2", "{row:?}");
    assert_eq!(get(&row, "Path_derived"), "3", "{row:?}");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn two_names_at_one_site_give_one_vote() {
    let d = scratch("one-branch");
    setup(&d);
    let (row, path) = place(&d, "dup", &["l1"]);
    assert_eq!(get(&row, "Hg"), "L", "{row:?}");
    assert_eq!(get(&row, "Path_derived"), "1", "{row:?}");
    // Level, Branch, SNPs, On_tables, Derived, Ancestral, No_call.
    assert!(path.contains("\n1\tL\t2\t2\t1\t0\t0\t"), "{path}");
    let _ = fs::remove_dir_all(&d);
}

/// The row's site counts count a site once over the tree. Sibling branches
/// A and B both list one site (a1, b1), A has a site of its own (a2) and an
/// uncovered site under two names (u, udup). With a1 and a2 derived, two
/// sites are called and two are callable, and A's path covers 2 of its 3
/// sites. Counted per name, that was 3 calls, 3 callable and 2 of 4. The
/// path file keeps the catalog's 4 names on A.
#[test]
fn the_row_counts_a_site_shared_by_siblings_once() {
    const SIBLINGS: &str = r#"{"id": "", "snps": "", "children": [
 {"id": "A", "snps": "a1, a2, u, udup", "children": []},
 {"id": "B", "snps": "b1", "children": []}]}"#;
    const T: [(&str, u32, char, char); 5] = [
        ("a1", 3000500, 'C', 'T'),
        ("a2", 3000600, 'G', 'A'),
        ("u", 3000700, 'A', 'G'),
        ("udup", 3000700, 'A', 'G'),
        ("b1", 3000500, 'C', 'T'),
    ];
    let d = scratch("siblings");
    setup_with(&d, SIBLINGS, &T);
    let (row, path) = place_with(&d, &T, "siblings", &["a1", "a2"]);
    assert_eq!(get(&row, "Hg"), "A", "{row:?}");
    assert_eq!(get(&row, "SNPs_called"), "2", "{row:?}");
    assert_eq!(get(&row, "Informative_callable"), "2", "{row:?}");
    assert_eq!(get(&row, "Path_breadth"), "0.667", "{row:?}");
    // Level, Branch, SNPs, On_tables, Derived, Ancestral, No_call.
    assert!(path.contains("\n1\tA\t4\t4\t2\t0\t1\t"), "{path}");
    let _ = fs::remove_dir_all(&d);
}
