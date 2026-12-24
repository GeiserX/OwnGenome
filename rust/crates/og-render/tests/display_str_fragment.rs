//! An FMR1 or C9ORF72 allele that no read spanned, sized on a catalog where
//! the locus is a plain `Repeat` (no off-target regions), reaches both
//! reports with the note that a larger expansion cannot be excluded: with
//! Stranger (step 9b), and on a run where only ExpansionHunter (step 09)
//! ran. A `RareRepeat` catalog gives no note.
//!
//! Each case writes the step 09 files of one made-up sample S, collects the
//! summary and renders both reports. The counts are invented.

use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::{html, text};
use pycompat::json::{Dump, dumps};

const FMR1: &str = concat!(
    "chrX\t147912049\t.\tC\t<STR30>,<STR150>\t.\tPASS\tREPID=FMR1{status}",
    "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
    "1/2:30/150:30-30/140-160:SPANNING/INREPEAT:12/0:4/0:0/30\n",
);
const C9: &str = concat!(
    "chr9\t27573484\t.\tC\t<STR6>,<STR55>\t.\tPASS\tREPID=C9ORF72{status}",
    "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
    "1/2:6/55:6-6/50-60:SPANNING/INREPEAT:12/0:4/0:0/30\n",
);
const PLAIN: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "Repeat"}]"#;
const RARE: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]}]"#;
const NOTE: &str = "a larger expansion cannot be excluded";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// A scratch folder that is removed when the test ends, also when it fails.
struct Tmp(PathBuf);

impl Tmp {
    /// A new folder that only this test owns: `create_dir` fails when the
    /// path exists.
    fn new(tag: &str) -> Tmp {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let d = std::env::temp_dir().join(format!(
            "og-str-fragment-{}-{tag}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir(&d).unwrap();
        Tmp(d)
    }

    fn put(&self, name: &str, text: &str) {
        let p = self.0.join(name);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(p, text).unwrap();
    }
}

impl Drop for Tmp {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Both reports of sample S, from the step 09 VCF (Stranger's copy when
/// `stranger`) and the catalog copy step 09 left beside it.
fn reports(stranger: bool, catalog: &str, calls: &str) -> (String, String) {
    let d = Tmp::new(if stranger { "stranger" } else { "eh-only" });
    let (name, status) = if stranger && calls == C9 {
        ("S_eh_stranger.vcf", ";STR_STATUS=normal,full_mutation")
    } else if stranger {
        ("S_eh_stranger.vcf", ";STR_STATUS=normal,pre_mutation")
    } else {
        ("S_eh.vcf", "")
    };
    d.put(
        &format!("expansion_hunter/{name}"),
        &calls.replace("{status}", status),
    );
    d.put("expansion_hunter/S_eh_catalog.json", catalog);
    let input = og_summary::collect::Input {
        sample: "S".to_owned(),
        sample_dir: d.0.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: og_summary::collect::Group::All,
        tables: repo().join("bin").display().to_string(),
    };
    let json = dumps(
        &og_summary::collect::post::collect(&input).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    let s = Summary::parse(&json).unwrap();
    (text::report(&s).unwrap(), html::report(&s).unwrap())
}

/// The block of section `sid` in the HTML report.
fn frame<'a>(page: &'a str, sid: &str) -> &'a str {
    page.split_once(&format!("id=\"{sid}\">"))
        .map_or("", |(_, rest)| {
            rest.split("</section>").next().unwrap_or("")
        })
}

/// Text with its line breaks and runs of spaces folded, so a wrapped table
/// cell still matches.
fn flat(s: &str) -> String {
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}

#[test]
fn an_unspanned_fmr1_allele_on_a_plain_catalog_says_a_larger_expansion_cannot_be_excluded() {
    for stranger in [true, false] {
        let (txt, page) = reports(stranger, PLAIN, FMR1);
        let card = frame(&page, "expansions");
        assert_eq!(
            txt.contains("Stranger (step 9b) did not run"),
            !stranger,
            "{txt}"
        );
        assert!(flat(&txt).contains(NOTE), "stranger {stranger}: {txt}");
        assert!(card.contains(NOTE), "stranger {stranger}: {card}");
        for report in [&txt, &page] {
            assert!(!report.contains("lower bound"), "stranger {stranger}");
        }

        // The catalog from setup has FMR1 as a RareRepeat: no note.
        let (txt, page) = reports(stranger, RARE, FMR1);
        assert!(!flat(&txt).contains(NOTE), "stranger {stranger}: {txt}");
        assert!(!page.contains(NOTE), "stranger {stranger}");
    }
}

#[test]
fn c9orf72_fragment_warning_avoids_fmr1_categories_in_both_reports() {
    let catalog = r#"[{"LocusId":"C9ORF72","LocusStructure":"(CCCCGG)*","ReferenceRegion":"chr9:27573484-27573546","VariantType":"Repeat"}]"#;
    for stranger in [false, true] {
        let (txt, page) = reports(stranger, catalog, C9);
        for report in [flat(&txt), flat(frame(&page, "expansions"))] {
            assert!(report.contains(NOTE));
            assert!(!report.contains("a full mutation can read as premutation"));
        }
    }
}
