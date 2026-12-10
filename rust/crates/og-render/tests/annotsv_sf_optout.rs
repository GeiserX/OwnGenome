//! With the secondary-findings preference off, step 05's collector
//! withholds a class 4-5 SV row whole when it names a secondary-findings
//! gene outside the CPSR panel. A large multi-gene copy-number change, such
//! as a recurrent 16p13.11 deletion (which contains MYH11), goes with it.
//! The reports then printed "Class 4-5 SVs: 0" as if the list were complete.
//!
//! The reports now say, whenever the preference is off, that such SVs are
//! withheld and the list is not complete. The caveat is the same whether or
//! not a row was withheld, so it tells an opted-out reader nothing about
//! their genome.

use std::fs;
use std::path::PathBuf;

use og_render::escape::e;
use og_render::model::{Card, Line, Summary};
use og_render::sections::annotsv::{self, SF_WITHHELD_NOTE};
use og_summary::collect::{Group, Input};
use og_summary::secondary_findings::PREFERENCE;
use pycompat::json::{Dump, dumps};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const HEADER: &str = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\n";

/// A synthetic 1.5 Mb class 4 deletion over several genes, MYH11 among them.
const MULTI_GENE_DEL: &str =
    "DEL1\t16\t15000000\t16500000\tDEL\t4\tmanta\tABCC1;ABCC6;MYH11;NDE1;NTAN1\tno\t\tno\n";

/// A scratch folder, removed when dropped.
struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let p = std::env::temp_dir().join(format!(
            "og-render-annotsv-sf-{name}-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn put(&self, rel: &str, text: &str) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, text).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The summary of sample `S` with the step 05 table `rows` and the
/// preference `opted_in`, as `og summary collect` writes it.
fn summary(name: &str, rows: &str, opted_in: bool) -> Summary {
    let dir = Dir::new(name);
    dir.put(
        &format!("S/{PREFERENCE}"),
        if opted_in { "true\n" } else { "false\n" },
    );
    dir.put(
        "S/annotsv/S_sv_class4_5_checked.tsv",
        &format!("{HEADER}{rows}"),
    );
    let v = og_summary::collect::post::collect(&Input {
        sample: "S".to_owned(),
        sample_dir: dir.0.join("S").to_string_lossy().into_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::C,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    Summary::parse(&dumps(&v, &Dump::default()).unwrap()).unwrap()
}

/// The AnnotSV card of the HTML report.
fn card(s: &Summary) -> Vec<Card> {
    annotsv::html(s).unwrap().cards
}

#[test]
fn opted_out_reports_say_multi_gene_svs_are_withheld_without_telling_if_one_was() {
    let withheld = summary("withheld", MULTI_GENE_DEL, false);
    let text = annotsv::text(&withheld).unwrap().join("\n");
    // The row is still withheld (the open question is not settled here).
    assert!(!text.contains("16:15000000-16500000"), "{text}");
    // The count is of the SVs shown, and the caveat says why it is partial.
    assert!(text.contains("  Class 4-5 SVs shown: 0"), "{text}");
    assert!(!text.contains("  Class 4-5 SVs: 0"), "{text}");
    assert!(text.contains(&format!("  {SF_WITHHELD_NOTE}")), "{text}");
    let cards = card(&withheld);
    let [c] = cards.as_slice() else {
        panic!("one AnnotSV card: {cards:?}");
    };
    assert!(c.caveats.contains(&SF_WITHHELD_NOTE), "{c:?}");
    assert!(
        c.body
            .contains(&Line::Note("Class 4-5 SVs shown: 0".to_owned())),
        "{c:?}"
    );
    let html = og_render::html::report(&withheld).unwrap();
    assert!(
        html.contains(&format!("<p class=\"caveat\">{}</p>", e(SF_WITHHELD_NOTE))),
        "the HTML report"
    );

    // Nothing to withhold: the same words, so the caveat leaks nothing.
    let clean = summary("clean", "", false);
    assert_eq!(annotsv::text(&clean).unwrap().join("\n"), text);
    assert_eq!(card(&clean), cards);
}

#[test]
fn opted_in_reports_show_the_sv_and_no_withheld_caveat() {
    let shown = summary("shown", MULTI_GENE_DEL, true);
    let text = annotsv::text(&shown).unwrap().join("\n");
    assert!(text.contains("  Class 4-5 SVs: 1 "), "{text}");
    assert!(text.contains("16:15000000-16500000"), "{text}");
    assert!(!text.contains(SF_WITHHELD_NOTE), "{text}");
    assert!(
        card(&shown)
            .iter()
            .all(|c| !c.caveats.contains(&SF_WITHHELD_NOTE))
    );
}
