//! The CFTR TG and poly-T reading, collected by `og summary collect` from
//! ExpansionHunter's REPCN and REPCI and shown in both reports. A poly-T
//! bound that is missing beside a valid 5-7 keeps 5T open, and TG counts
//! the intervals leave open on both sides of TG12 are said to be.

use std::fs;
use std::path::PathBuf;

use og_render::model::Summary;
use og_summary::collect::{Group, Input};
use pycompat::json::{Dump, Value, dumps};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

/// A scratch sample folder, removed when dropped.
struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let p = std::env::temp_dir().join(format!("og-render-cftr-{name}-{}", std::process::id()));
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

/// Both reports of sample `S` whose CFTR tracts ExpansionHunter sized at
/// `tg` and `t` with the intervals `tg_ci` and `t_ci`, R117H read G/G.
fn reports(name: &str, tg: &str, tg_ci: &str, t: &str, t_ci: &str) -> (String, String) {
    let d = Dir::new(name);
    d.put(
        "expansion_hunter/S_eh.vcf",
        &format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr7\t117548606\t.\tT\t<STR>\t.\tPASS\tEND=117548628;REPID=CFTR;VARID=CFTR_TG\tGT:REPCN:REPCI\t0/1:{tg}:{tg_ci}\n\
             chr7\t117548628\t.\tT\t<STR>\t.\tPASS\tEND=117548635;REPID=CFTR;VARID=CFTR_T\tGT:REPCN:REPCI\t0/1:{t}:{t_ci}\n"
        ),
    );
    d.put(
        "traits/S_traits.tsv",
        "rsid\tgene\tchrom\tpos\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\n\
         rs78655421\tCFTR\tchr7\t117530975\tCFTR R117H\tG/G\tcalled\tr\tno\tn\t32404922\n",
    );
    let v: Value = og_summary::collect::post::collect(&Input {
        sample: "S".to_owned(),
        sample_dir: d.0.to_string_lossy().into_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let s = Summary::parse(&dumps(&v, &Dump::default()).unwrap()).unwrap();
    (
        og_render::text::report(&s).unwrap(),
        og_render::html::report(&s).unwrap(),
    )
}

#[test]
fn both_reports_keep_5t_open_beside_a_missing_poly_t_bound() {
    let (txt, page) = reports("dot", "11/11", "11-11/11-11", "6/7", "5-7/.");
    for (name, report) in [("text", &txt), ("HTML", &page)] {
        assert!(
            report.contains(
                "5T not settled (6T/7T, 95% interval 5-7/.): a poly-T interval holds 5T and another length, and another is missing or unreadable"
            ),
            "{name}: {report}"
        );
        assert!(!report.contains("No 5T copy"), "{name}");
    }
}

#[test]
fn both_reports_say_when_open_tg_counts_straddle_tg12() {
    let (txt, page) = reports("tg", "11/13", "9-30/12-13", "5/7", "5-5/7-7");
    for (name, report) in [("text", &txt), ("HTML", &page)] {
        assert!(
            report.contains("TG9 to TG30 possible on the 5T copy"),
            "{name}: {report}"
        );
        assert!(
            report.contains(
                "Those TG counts reach both below TG12 and TG12 or more, so the counts do not tell whether a 5T copy carries the TG12 or TG13 that raises its risk."
            ),
            "{name}"
        );
    }
}
