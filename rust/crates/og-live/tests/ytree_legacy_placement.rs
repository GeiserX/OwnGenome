//! A step 37 Y-tree table from before each site counted once, through og
//! summary collect to the live Y-chromosome card: the shared R/R2 site
//! (M741) could place the sample on R2 by itself, so the card does not show
//! that placement and says to rerun step 37; the same row marked as counting
//! each site once is shown.

use std::fs;
use std::path::{Path, PathBuf};

use og_live::results;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};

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

/// The live Y-chromosome card, as JSON, of a sample folder whose only
/// result is this Y-tree table.
fn y_card(tag: &str, table: &str) -> String {
    let d = std::env::temp_dir().join(format!("og-live-ytree-{}-{tag}", std::process::id()));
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
    let Value::Object(built) = results::build("S", &v, None).expect("results") else {
        panic!("expected an object");
    };
    let Some(Value::Array(chapters)) = built.get("chapters") else {
        panic!("expected chapters");
    };
    for ch in chapters {
        if let Value::Object(co) = ch
            && let Some(Value::Array(cards)) = co.get("sections")
        {
            for c in cards {
                if let Value::Object(card) = c
                    && matches!(card.get("id"), Some(Value::Str(id)) if id == "y-chromosome")
                {
                    return dumps(c, &Dump::default()).unwrap();
                }
            }
        }
    }
    panic!("no y-chromosome card");
}

#[test]
fn the_live_y_card_recomputes_a_table_from_before_one_vote_per_site() {
    let card = y_card("legacy", &format!("{HEAD}\n{ROW}\n"));
    let why = "S_y_tree.txt predates counting each Y site once: rerun step 37";
    assert!(card.contains(why), "{card}");
    assert!(!card.contains("R2"), "{card}");
    // The control: the same row marked as counting each site once is read.
    let card = y_card("once", &format!("{HEAD}\tSite_votes\n{ROW}\tonce\n"));
    assert!(!card.contains(why), "{card}");
    assert!(card.contains("R2"), "{card}");
}
