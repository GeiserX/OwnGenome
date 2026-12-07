//! A recessive repeat call goes from the Stranger VCF through
//! `og summary collect` to both reports: the caller's filter is carried, so
//! a call it did not pass reads as unresolved, never as a carrier result.
//!
//! The record is synthetic: an invented CSTB count, kept apart from any real
//! genotype.

use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::{html, text};
use pycompat::json::{Dump, dumps};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// Both reports of a sample whose only repeat record is `record`.
fn reports(name: &str, record: &str) -> (String, String) {
    let d = std::env::temp_dir().join(format!("og-str-recessive-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.join("expansion_hunter")).unwrap();
    std::fs::write(d.join("expansion_hunter/S_eh_stranger.vcf"), record).unwrap();
    let input = og_summary::collect::Input {
        sample: "S".to_owned(),
        sample_dir: d.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: og_summary::collect::Group::All,
        tables: repo().join("bin").display().to_string(),
    };
    let summary = dumps(
        &og_summary::collect::post::collect(&input).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    let _ = std::fs::remove_dir_all(&d);
    let s = Summary::parse(&summary).unwrap();
    (text::report(&s).unwrap(), html::report(&s).unwrap())
}

/// A CSTB record the catalog marks autosomal recessive, one allele of
/// normal size and one expanded, with eight spanning reads each.
fn cstb(filter: &str) -> String {
    format!(
        "chr21\t43776443\t.\tC\t<STR35>\t.\t{filter}\tREPID=CSTB;STR_STATUS=normal,full_mutation;STR_NORMAL_MAX=3;STR_PATHOLOGIC_MIN=30;InheritanceMode=AR\tGT:REPCN:REPCI:SO:ADSP\t1/2:2/35:2-2/34-36:SPANNING/SPANNING:8/8\n"
    )
}

#[test]
fn a_filtered_recessive_call_from_the_vcf_reads_unresolved_in_both_reports() {
    let (txt, page) = reports("pass", &cstb("PASS"));
    for doc in [&txt, &page] {
        assert!(doc.contains("consistent with carrier status"), "{doc}");
    }
    for filter in ["LowDepth", "."] {
        let (txt, page) = reports(if filter == "." { "dot" } else { filter }, &cstb(filter));
        for doc in [&txt, &page] {
            assert!(
                doc.contains("Autosomal recessive: the allele evidence is unresolved"),
                "{filter}\n{doc}"
            );
            assert!(
                !doc.contains("consistent with carrier status"),
                "{filter}\n{doc}"
            );
        }
    }
}
