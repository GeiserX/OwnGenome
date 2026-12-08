//! Both reports of step 26b's table (`og ancestry-fine report` writes it):
//! the groups with their bootstrap range, the group the model leaves out,
//! the chromosome the painting failed on, the painted shares and the painting.
//! It replaces the render part of `tests/test_ancestry_fine_report.py`;
//! og-ancestry's own tests check the table the report command writes.

use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::{html, text};
use pycompat::json::{Dump, dumps};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// The table `og ancestry-fine report` wrote for the Python test's inputs.
const TABLE: &str = "level\tcode\tgroup\tfraction\tse\tlow\thigh
continent\tWEA\tWest Eurasia (Europe, Middle East, North Africa)\t0.9000\t0.0332\t0.8025\t0.8975
continent\tEAS\tEast Asia\t0.0500\t0.0000\t0.0500\t0.0500
continent\tAFR\tAfrica\t0.0500\t0.0332\t0.0525\t0.1475
region\tIBE\tIberia\t0.6000\t.\t.\t.
region\tITA\tItaly\t0.4000\t.\t.\t.
painting\tWEA\tWest Eurasia (Europe, Middle East, North Africa)\t0.7000\t.\t.\t.
painting\tAFR\tAfrica\t0.3000\t.\t.\t.
left_out\tOCE\tOceania (continental group)\t.\t.\t.\t.
left_out\tOCE\tOceania (regional group)\t.\t.\t.\t.
not_painted\tchr19\tpainting failed\t.\t.\t.\t.
";

/// A scratch folder that is removed when the test ends, also when it fails.
struct Tmp(PathBuf);

impl std::ops::Deref for Tmp {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Tmp {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<std::ffi::OsStr> for Tmp {
    fn as_ref(&self) -> &std::ffi::OsStr {
        self.0.as_os_str()
    }
}

impl Tmp {
    /// A new folder that only this test owns. `create_dir` fails when the
    /// path exists, so a run never shares or deletes another run's folder.
    fn new(kind: &str, tag: &str) -> Tmp {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let d = std::env::temp_dir().join(format!(
            "og-ancestry-{kind}-{}-{tag}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir(&d).unwrap();
        Tmp(d)
    }
}

impl Drop for Tmp {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn sample(tag: &str, painting: bool) -> Tmp {
    let d = Tmp::new("fine", tag);
    std::fs::create_dir(d.join("ancestry_fine")).unwrap();
    std::fs::write(d.join("ancestry_fine/S_ancestry_fine.tsv"), TABLE).unwrap();
    if painting {
        std::fs::write(
            d.join("ancestry_fine/S_painting.png"),
            b"\x89PNG\r\n\x1a\nnot a real picture",
        )
        .unwrap();
    }
    d
}

fn reports(d: &Path) -> (String, String) {
    reports_with(d, |s| s)
}

/// Both reports of the summary og summary collect writes, after `edit`.
fn reports_with(d: &Path, edit: impl Fn(String) -> String) -> (String, String) {
    let s = Summary::parse(&edit(summary_json(d))).unwrap();
    (text::report(&s).unwrap(), html::report(&s).unwrap())
}

/// The summary.json og summary collect writes for the sample folder `d`.
fn summary_json(d: &Path) -> String {
    let input = og_summary::collect::Input {
        sample: "S".to_owned(),
        sample_dir: d.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: og_summary::collect::Group::All,
        tables: repo().join("bin").display().to_string(),
    };
    dumps(
        &og_summary::collect::post::collect(&input).unwrap(),
        &Dump::default(),
    )
    .unwrap()
}

#[test]
fn both_reports_name_the_group_left_out_and_the_chromosome_not_painted() {
    let (txt, page) = reports(&sample("full", true));
    for doc in [&txt, &page] {
        assert!(
            doc.contains(
                "Left out of the model: Oceania (continental and regional group). The panel has \
                 fewer than 10"
            ),
            "{doc}"
        );
        assert!(
            doc.contains("not painted: the painting failed on chr19"),
            "{doc}"
        );
    }
    assert!(txt.contains("## Fine-Grained Ancestry\n"));
    assert!(
        txt.contains("    West Eurasia (Europe, Middle East, North Africa)     90% (80% to 90%)"),
        "{txt}"
    );
    assert!(
        txt.contains(
            "  Chromosome painting, share of the painted genome: West Eurasia (Europe, Middle \
             East, North Africa) 70%, Africa 30%; not painted: the painting failed on chr19"
        ),
        "{txt}"
    );
    assert!(page.contains("<h2>Fine-Grained Ancestry</h2>"));
    assert!(page.contains(
        "<tr><td>West Eurasia (Europe, Middle East, North Africa)</td><td>90%</td><td>80% to \
         90%</td></tr>"
    ));
    assert!(
        page.contains("<tr><td>Iberia</td><td>60%</td><td>.</td></tr>"),
        "a level without bootstrap replicates has no range"
    );
    assert!(
        page.contains("src=\"data:image/png;base64,iVBORw0KGg"),
        "the painting"
    );
    assert!(
        page.contains("&#9632;</span> not painted</p>"),
        "its legend"
    );
    let [r, g, b] = og_ancestry::COLOURS
        .iter()
        .find(|(code, _)| *code == "WEA")
        .unwrap()
        .1;
    let entry = format!(
        "<span style=\"color:#{r:02x}{g:02x}{b:02x}\">&#9632;</span> West Eurasia (Europe, \
         Middle East, North Africa)"
    );
    assert!(
        page.contains(&entry),
        "a group of the legend, in its colour"
    );
}

#[test]
fn a_legend_colour_that_is_not_a_hex_colour_is_shown_grey() {
    let d = sample("colour", true);
    let (_, page) = reports_with(&d, |s| {
        let at = s.find("\"colour\": \"#").expect("a legend colour");
        let start = at + "\"colour\": \"".len();
        format!("{}red;display:none{}", &s[..start], &s[start + 7..])
    });
    assert!(!page.contains("display:none"), "a planted CSS declaration");
    assert!(
        page.contains("<span style=\"color:#808080\">&#9632;</span>"),
        "the fixed grey"
    );
}

#[test]
fn without_a_picture_the_card_has_no_image() {
    let (_, page) = reports(&sample("nopng", false));
    assert!(page.contains("<h2>Fine-Grained Ancestry</h2>"));
    assert!(!page.contains("data:image/png;base64,"));
    assert!(
        !page.contains("not painted</p>"),
        "no legend without the painting"
    );
}

#[test]
fn a_small_continental_group_with_a_wide_range_is_shown_like_a_regional_one() {
    // Africa at 0.6% with a range up to 7%, and West Africa, its regional
    // group, at 0% with a range up to 6%. Both levels keep a group whose
    // range reaches 5%, so the region is never shown without its continent.
    // East Asia, at 0.4% with a narrow range, stays out at both.
    let d = Tmp::new("fine", "wide");
    std::fs::create_dir(d.join("ancestry_fine")).unwrap();
    std::fs::write(
        d.join("ancestry_fine/S_ancestry_fine.tsv"),
        "level\tcode\tgroup\tfraction\tse\tlow\thigh
continent\tWEA\tWest Eurasia (Europe, Middle East, North Africa)\t0.9900\t0.0200\t0.9300\t1.0000
continent\tAFR\tAfrica\t0.0060\t0.0200\t0.0000\t0.0700
continent\tEAS\tEast Asia\t0.0040\t0.0010\t0.0000\t0.0100
region\tIBE\tIberia\t0.9800\t0.0200\t0.9200\t1.0000
region\tWAF\tWest Africa\t0.0000\t0.0200\t0.0000\t0.0600
region\tCHN\tChina\t0.0040\t0.0010\t0.0000\t0.0100
",
    )
    .unwrap();
    let (txt, page) = reports(&d);
    assert!(
        page.contains("<tr><td>Africa</td><td>1%</td><td>0% to 7%</td></tr>"),
        "{page}"
    );
    assert!(
        page.contains("<tr><td>West Africa</td><td>0%</td><td>0% to 6%</td></tr>"),
        "{page}"
    );
    assert!(!page.contains("<td>East Asia</td>"), "{page}");
    assert!(txt.contains("    Africa "), "{txt}");
    assert!(txt.contains("    West Africa "), "{txt}");
    assert!(!txt.contains("    East Asia "), "{txt}");
    // The live lineage card lists the rows the reports show.
    let s = Summary::parse(&summary_json(&d)).unwrap();
    let data = s.section("ancestry_fine").data;
    let groups = |level| -> Vec<String> {
        og_render::sections::ancestry_fine::rows(data, level)
            .unwrap()
            .iter()
            .map(|r| match r {
                pycompat::json::Value::Object(m) => match m.get("code") {
                    Some(pycompat::json::Value::Str(c)) => c.clone(),
                    other => panic!("{other:?}"),
                },
                other => panic!("{other:?}"),
            })
            .collect()
    };
    assert_eq!(groups("continent"), ["WEA", "AFR"]);
    assert_eq!(groups("region"), ["IBE", "WAF"]);
}

#[test]
fn a_chromosome_with_no_genetic_map_is_not_blamed_on_the_genome() {
    assert_eq!(
        og_render::sections::ancestry_fine::NO_MAP,
        og_ancestry::NO_MAP
    );
    // No chromosome painted: the table og ancestry-fine report writes when
    // chroms found chr7 with enough SNVs but no map in the panel.
    let keep = |l: &&str| !l.starts_with("painting\t") && !l.starts_with("not_painted\t");
    let base: Vec<&str> = TABLE.lines().filter(keep).collect();
    let with = |extra: &str| format!("{}\n{extra}", base.join("\n"));
    for (tag, table, want, not) in [
        (
            "nomap",
            with(&format!(
                "not_painted\tchr7\t{}\t.\t.\t.\t.\n",
                og_ancestry::NO_MAP
            )),
            "none; not painted: the panel has no genetic map for chr7 (reinstall the panel)",
            "no chromosome long enough",
        ),
        // Control: nothing named, so the genome's SNVs are the reason.
        (
            "sparse",
            with(""),
            "none (no chromosome long enough)",
            "no genetic map",
        ),
    ] {
        let d = sample(tag, false);
        std::fs::write(d.join("ancestry_fine/S_ancestry_fine.tsv"), table).unwrap();
        let (txt, page) = reports(&d);
        for doc in [&txt, &page] {
            assert!(doc.contains(want), "{tag}: {doc}");
            assert!(!doc.contains(not), "{tag}: {doc}");
        }
    }
}

#[test]
fn both_reports_say_how_far_the_fractions_reach() {
    // The coverage rows og ancestry-fine report writes reach summary.json
    // and both reports, beside the fractions and their bootstrap ranges.
    let d = sample("coverage", false);
    let table = format!(
        "{TABLE}coverage\tsnvs\tgenotyped model SNVs\t812\t.\t.\t.\n\
         coverage\tautosomes\tautosomes with a genotyped SNV\t3\t.\t.\t.\n\
         coverage\tblocks\tblocks of 5 cM\t6\t.\t.\t.\n"
    );
    std::fs::write(d.join("ancestry_fine/S_ancestry_fine.tsv"), table).unwrap();
    let (txt, html) = reports(&d);
    let line =
        "Coverage of the fractions: 812 genotyped model SNVs on 3 autosomes, in 6 blocks of 5 cM";
    assert!(txt.contains(line), "{txt}");
    assert!(html.contains(line), "{html}");
    // A table without the rows (a result from before) prints no line.
    let (txt, html) = reports(&sample("no-coverage", false));
    assert!(!txt.contains("Coverage of the fractions"));
    assert!(!html.contains("Coverage of the fractions"));
}
