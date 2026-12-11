//! A step 37 Y-tree table from before each site counted once, through og
//! summary collect to both reports: the shared R/R2 site (M741) could place
//! the sample on R2 by itself, with inflated counts, so the table is not
//! read and the reports say to rerun step 37; the same row marked as
//! counting each site once is shown.

use std::fs;
use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::{html, text};
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, dumps};

const HEAD: &str = "Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\t\
Ancestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\t\
Informative_callable\tPath_breadth\tConflict\tConflict_support\tTerminal_support";

/// The row an earlier step 37 wrote: M741 on R and on R2 counted twice,
/// placing the sample on R2.
const ROW: &str =
    "S\tR2\t2\t3\t0\t0\t.\t3\t10\tYFull YTree test\ttest tables\t.\t3\t1.000\t.\t.\t.";

const PATH: &str = "Level\tBranch\tSNPs\tOn_tables\tDerived\tAncestral\tNo_call\tAncestral_SNPs\n\
1\tR\t2\t2\t2\t0\t0\t.\n2\tR2\t1\t1\t1\t0\t0\t.\n";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// The text and HTML reports of a sample folder whose only result is this
/// Y-tree table.
fn reports(tag: &str, table: &str) -> (String, String) {
    let d = std::env::temp_dir().join(format!("og-render-ytree-{}-{tag}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("y_haplogroup")).unwrap();
    fs::write(d.join("y_haplogroup/S_y_tree.txt"), table).unwrap();
    fs::write(d.join("y_haplogroup/S_y_tree_path.tsv"), PATH).unwrap();
    let v = post::collect(&Input {
        sample: "S".to_owned(),
        sample_dir: d.display().to_string(),
        declared_sex: None,
        assets: root().join("assets").display().to_string(),
        group: Group::All,
        tables: root().join("bin").display().to_string(),
    })
    .expect("a summary");
    let _ = fs::remove_dir_all(&d);
    let s = Summary::parse(&dumps(&v, &Dump::default()).unwrap()).unwrap();
    (text::report(&s).unwrap(), html::report(&s).unwrap())
}

#[test]
fn a_y_tree_table_from_before_one_vote_per_site_is_recomputed() {
    let (txt, page) = reports("legacy", &format!("{HEAD}\n{ROW}\n"));
    let why = "S_y_tree.txt predates counting each Y site once: rerun step 37";
    for out in [&txt, &page] {
        assert!(out.contains(why), "{out}");
        assert!(!out.contains("R2"), "{out}");
    }
    // The control: the same row marked as counting each site once is read.
    let (txt, page) = reports("once", &format!("{HEAD}\tSite_votes\n{ROW}\tonce\n"));
    for out in [&txt, &page] {
        assert!(!out.contains(why), "{out}");
        assert!(out.contains("R2"), "{out}");
    }
}
