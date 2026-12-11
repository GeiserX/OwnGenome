//! A collected EPCAM deletion that may not remove EPCAM's last exon reaches
//! the live page as a review item with its breakpoint reason, never as an
//! MSH2 finding to act on.

use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

const HEADER: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn put(root: &Path, relative: &str, content: &str) {
    let file = root.join(relative);
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(file, content).unwrap();
}

fn bgzf(file: &Path, input: &str, index: bool) {
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    let mut w = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    w.write_all(input.as_bytes()).unwrap();
    let data = w.finish().unwrap();
    if index {
        og_io::tabix_write::build(data.as_slice())
            .unwrap()
            .write_tbi(&file.with_extension("gz.tbi"), true)
            .unwrap();
    }
    fs::write(file, data).unwrap();
}

/// A sample whose only secondary-findings evidence is one class 5 EPCAM
/// deletion from `start`: AnnotSV's `SV_start` (the base before the deleted
/// ones), or the first deleted base when `projected` is `yes`.
fn collected(root: &Path, start: i64, projected: &str) -> Value {
    put(root, "run_manifest.tsv", "run\ttools\tclinvar slivar\n");
    put(root, "clinvar/S_clinvar_hits.vcf", HEADER);
    bgzf(&root.join("clinvar/S_pass.vcf.gz"), HEADER, true);
    bgzf(&root.join("clinical/S_clinical.vcf.gz"), HEADER, false);
    put(
        root,
        "annotsv/S_sv_class4_5_checked.tsv",
        &format!(
            "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\t\
             Exon_edge\tExon_edge_detail\tPopulation_AF\tPopulation_source\tCommon\tINFO\t\
             Source_filter\tDisrupted_genes\tClinical_common\tClinical_common_exact\tFORMAT\tS\t\
             OG_Projected_deletion\n\
             2\t{start}\t47390000\t-{}\tDEL\tEPCAM\t5\tmanta\tno\t.\t\t\tno\t\
             SVTYPE=DEL;END=47390000\tPASS\tEPCAM\tno\tno\tGT\t0/1\t{projected}\n",
            47_390_000 - start
        ),
    );
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::All,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    })
    .unwrap()
}

fn msh2(v: &Value) -> Vec<(&'static str, String)> {
    og_live::results::findings(v)
        .unwrap()
        .into_iter()
        .filter(|f| f.gene.as_deref() == Some("MSH2") || f.title.contains("MSH2"))
        .map(|f| (f.level, f.text))
        .collect()
}

/// The held deletion is a review item with `why`, on the page too, and no
/// MSH2 finding to act on.
fn assert_held(held: &Value, why: &str) {
    let found = msh2(held);
    assert!(!found.iter().any(|(level, _)| *level == "act"), "{found:?}");
    assert!(
        found
            .iter()
            .any(|(level, text)| *level == "review" && text.contains(why)),
        "{found:?}"
    );
    let page = dumps(
        &og_live::results::build("S", held, None).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    assert!(page.contains(why), "{page}");
}

fn assert_counted(counted: &Value) {
    assert!(
        msh2(counted).iter().any(|(level, _)| *level == "act"),
        "{:?}",
        msh2(counted)
    );
}

#[test]
fn an_epcam_deletion_from_the_last_exons_first_base_is_review_only_on_the_live_page() {
    let dir = Scratch(std::env::temp_dir().join(format!("og-epcam-hold-{}", std::process::id())));
    // From the base before EPCAM's last exon (47386572): all of it goes, an
    // MSH2 finding. From its first base: that base stays, held for review.
    assert_counted(&collected(&dir.0.join("counted"), 47_386_571, "no"));
    let held = collected(&dir.0.join("held"), 47_386_572, "no");
    assert_held(&held, "does not remove all of its last exon");
}

#[test]
fn a_projected_epcam_deletion_start_is_its_first_deleted_base_on_the_live_page() {
    let dir = Scratch(std::env::temp_dir().join(format!("og-epcam-proj-{}", std::process::id())));
    let at =
        |name: &str, start: i64, projected: &str| collected(&dir.0.join(name), start, projected);
    // A projected start is the first deleted base: from the last exon's
    // first base all of it goes; from exon 1's last base (47369581) exon 1
    // loses it. The same starts as the base before read the other way.
    assert_counted(&at("last-yes", 47_386_572, "yes"));
    assert_held(
        &at("last-no", 47_386_572, "no"),
        "does not remove all of its last exon",
    );
    assert_held(
        &at("first-yes", 47_369_581, "yes"),
        "first exon and promoter",
    );
    assert_counted(&at("first-no", 47_369_581, "no"));
}
