//! A repeat whose count is known to be wrong is not graded, in any reader.
//!
//! `tests/fixtures/strchive-counts` holds what ExpansionHunter and Stranger write for
//! seven public genomes on STRchive v2.28.0: every one of them has COMP
//! 6/6 and FOXL2 15/15, a "full mutation" by the catalog, where the reads
//! show 5 and 14. The test reads those records as a fresh run and as a
//! summary.json that an older version saved.

use og_live::results;
use og_render::model::Summary;
use og_render::{html, text};
use og_summary::callability::load_summary;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::path::{Path, PathBuf};

const RECORDS: &str = include_str!("../../../../tests/fixtures/strchive-counts/records.tsv");
const CORRECTED: &str = include_str!("../../../../tests/fixtures/strchive-counts/corrected.tsv");
const HELD: [&str; 11] = [
    "AFF2", "AR", "COMP", "FAM193B", "FOXL2", "PABPN1", "PHOX2B", "PRDM12", "RUNX2", "XYLT1",
    "ZIC2",
];
const WHY: &str =
    "The count of this repeat cannot be relied on, so it is neither shown nor graded. ";

/// The VCF lines of `genome`, and the two true expansions beside them.
fn records(genome: &str) -> Vec<&'static str> {
    records_of(RECORDS, genome)
}

fn records_of(file: &'static str, genome: &str) -> Vec<&'static str> {
    file.lines()
        .filter_map(|l| l.split_once('\t'))
        .filter(|(g, _)| *g == genome || *g == "SIM")
        .map(|(_, r)| r)
        .collect()
}

fn info<'a>(record: &'a str, key: &str) -> &'a str {
    record
        .split('\t')
        .nth(7)
        .unwrap()
        .split(';')
        .find_map(|kv| kv.strip_prefix(key)?.strip_prefix('='))
        .unwrap_or("")
}

fn json(v: &Value) -> String {
    dumps(v, &Dump::default()).unwrap()
}

/// summary.json of a run whose step 9 or 9b wrote `lines` to `file`.
fn collected(name: &str, file: &str, lines: &[String]) -> String {
    collected_on(None, name, file, lines)
}

/// The same, with the catalog that step 9 copies beside its VCF.
fn collected_on(catalog: Option<&str>, name: &str, file: &str, lines: &[String]) -> String {
    let dir: PathBuf = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("repeat-holds-{name}-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("expansion_hunter")).unwrap();
    std::fs::write(
        dir.join("expansion_hunter").join(file),
        lines.join("\n") + "\n",
    )
    .unwrap();
    if let Some(c) = catalog {
        std::fs::write(dir.join("expansion_hunter/S_eh_catalog.json"), c).unwrap();
    }
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let v = post::collect(&Input {
        sample: "S".into(),
        sample_dir: dir.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: repo.join("assets").to_str().unwrap().to_owned(),
        group: Group::All,
        tables: repo.join("bin").to_str().unwrap().to_owned(),
    })
    .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    json(&v)
}

fn owned(records: &[&str]) -> Vec<String> {
    records.iter().map(|r| (*r).to_owned()).collect()
}

/// The section an older version saved: Stranger's grade on every locus.
fn saved(records: &[&str], key: &str) -> String {
    let mut loci = Vec::new();
    for r in records {
        let format: Vec<&str> = r.split('\t').nth(8).unwrap().split(':').collect();
        let sample: Vec<&str> = r.split('\t').nth(9).unwrap().split(':').collect();
        let of = |k: &str| sample[format.iter().position(|f| *f == k).unwrap()];
        loci.push(format!(
            r#"{{"locus": "{}", "repeat_count": "{}", "status": "{}", "normal_max": "{}", "pathologic_min": "{}",
                "support": "{}", "adsp": "{}", "ci": "{}", "sizing": "sized", "allele_sizing": "sized/sized",
                "zone": "", "zone_label": "", "zone_citation": "", "penetrance": "36-37",
                "penetrance_label": "reduced penetrance", "penetrance_citation": "x"}}"#,
            info(r, "VARID"),
            of("REPCN"),
            info(r, "STR_STATUS"),
            info(r, "STR_NORMAL_MAX"),
            info(r, "STR_PATHOLOGIC_MIN"),
            of("SO"),
            of("ADSP"),
            of("REPCI"),
        ));
    }
    let loci = loci.join(",");
    format!(
        r#"{{"schema_version": 2, "sample": "S", "generated_utc": "2026-11-24 12:00 UTC",
  "run": {{"started_utc": "2026-11-24 10:00 UTC", "declared_sex": "female"}},
  "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}}, "manifest": [],
  "sections": {{"expansions": {{"title": "Repeat Expansions (ExpansionHunter)", "state": "ok", "step": "09",
    "source": "x.vcf", "file_date": "2026-11-24 11:00:00", "note": null, "data": {{"records": {}, "key_loci": [],
    "loci": [{loci}], "stranger": true, "stranger_outdated": false, "unsized": ["XYLT1"], "intermediate": ["AR"],
    "readings": [], "flagged": [{loci}], "no_status": 0, "withheld_by_source": true{key}}}}}}},
  "cyp2d6": null, "not_run": [], "not_assessed": []}}"#,
        records.len()
    )
}

/// The titles of the repeat findings, with their level.
fn findings(summary: &str) -> Vec<(String, &'static str)> {
    results::findings(&load_summary(summary).unwrap())
        .unwrap()
        .into_iter()
        .filter(|f| f.section == "expansions")
        .map(|f| (f.title, f.level))
        .collect()
}

/// No reader may grade a held locus; the two true expansions stay act.
fn check(at: &str, summary: &str, records: &[&str]) {
    let found = findings(summary);
    for gene in HELD {
        assert!(
            !found.iter().any(|(t, _)| t.contains(gene)),
            "{at} {gene}: {found:?}"
        );
    }
    for gene in ["HTT", "DMPK"] {
        assert!(
            found.iter().any(|(t, l)| t.contains(gene) && *l == "act"),
            "{at} {gene}: {found:?}"
        );
    }
    let parsed = Summary::parse(summary).unwrap();
    let txt = text::report(&parsed).unwrap();
    let page = html::report(&parsed).unwrap();
    let live = json(&results::build("S", &load_summary(summary).unwrap(), None).unwrap());
    let rows = txt
        .split_once("Every locus (key loci first)")
        .unwrap()
        .1
        .lines();
    for gene in HELD {
        let row = rows
            .clone()
            .find(|l| l.split_whitespace().next() == Some(gene))
            .unwrap();
        // A record that failed ExpansionHunter's filter says that first.
        assert!(
            row.contains("not clinically graded")
                || row.contains("not assessed (ExpansionHunter filter"),
            "{at} {row}"
        );
        assert!(row.contains(WHY), "{at} {row}");
        assert!(row.contains("This is not a normal result."), "{at} {row}");
        // No count and no interval stands open, in the text, the page's
        // table, its gauge or the summary behind them.
        let record = records.iter().find(|r| info(r, "VARID") == gene).unwrap();
        let sample: Vec<&str> = record.split('\t').nth(9).unwrap().split(':').collect();
        let (count, interval) = (sample[2], sample[3]);
        assert!(row.starts_with(&format!("    {gene:<8} .  ")), "{at} {row}");
        assert!(!row.contains(interval), "{at} {interval}: {row}");
        let read = json(&load_summary(summary).unwrap());
        for shown in [&read, &live] {
            for at_locus in shown.split(&format!("\"{gene}\"")).skip(1) {
                let item = &at_locus[..at_locus.find(['}', ']']).unwrap_or(at_locus.len())];
                assert!(
                    !item.contains(&format!("\"{count}\"")),
                    "{at} {gene}: {item}"
                );
                assert!(
                    !item.contains(&format!("\"{interval}\"")),
                    "{at} {gene}: {item}"
                );
            }
        }
        for grade in ["_mutation", "Stranger", "normal max", "penetrance"] {
            assert!(!row.contains(grade), "{at} {grade}: {row}");
        }
    }
    assert!(page.matches(WHY).count() >= HELD.len(), "{at}");
    assert!(live.matches(WHY).count() >= HELD.len(), "{at}");
    for shown in [&txt, &page, &live] {
        for said in [
            "A normal result there does not rule out an expansion.",
            "at any repeat is not a normal result",
            "This step does not find the FGF14 expansion (SCA27B)",
        ] {
            assert!(shown.contains(said), "{at}: {said}");
        }
    }
}

#[test]
fn seven_public_genomes_get_no_grade_where_the_count_is_wrong() {
    for n in 1..=7 {
        let genome = format!("HG00{n}");
        let lines = records(&genome);
        assert_eq!(lines.len(), HELD.len() + 2, "{genome}");
        check(
            &genome,
            &collected(&genome, "S_eh_stranger.vcf", &owned(&lines)),
            &lines,
        );
    }
}

#[test]
fn a_summary_saved_by_an_older_version_loses_the_wrong_grades() {
    for n in 1..=7 {
        let genome = format!("HG00{n}");
        let lines = records(&genome);
        check(&format!("{genome} saved"), &saved(&lines, ""), &lines);
    }
}

#[test]
fn a_saved_summary_of_the_bundled_catalog_keeps_its_grades() {
    // ExpansionHunter's own catalog has none of STRchive's other loci, and
    // its AR region is sound.
    let ar: Vec<&str> = records("HG005")
        .into_iter()
        .filter(|r| matches!(info(r, "VARID"), "AR" | "HTT"))
        .collect();
    let found = findings(&saved(&ar, ""));
    assert!(found.iter().any(|(t, _)| t.contains("AR")), "{found:?}");
}

#[test]
fn a_record_on_another_region_keeps_its_grade() {
    // The same count on the bundled region, without STRchive as its source.
    let lines: Vec<String> = records("HG005")
        .into_iter()
        .filter(|r| info(r, "VARID") == "AR")
        .map(|r| {
            r.replace("\t67545316\t", "\t67545318\t")
                .replace("END=67545419", "END=67545384")
                .replace("Source=STRchive", "Source=GeneReviews")
        })
        .collect();
    let found = findings(&collected("bundled", "S_eh_stranger.vcf", &lines));
    assert!(found.iter().any(|(t, _)| t.contains("AR")), "{found:?}");
}

#[test]
fn a_run_without_step_9b_names_no_penetrance_at_a_held_locus() {
    // ExpansionHunter's own VCF names no source: the region tells.
    let lines: Vec<String> = records("HG003")
        .into_iter()
        .map(|r| r.replace("Source=STRchive;", ""))
        .collect();
    let summary = collected("no-stranger", "S_eh.vcf", &lines);
    let txt = text::report(&Summary::parse(&summary).unwrap()).unwrap();
    let row = txt
        .lines()
        .find(|l| l.trim_start().starts_with("AR "))
        .unwrap();
    assert!(row.contains(WHY), "{row}");
    assert!(!row.contains("penetrance"), "{row}");
}

/// Every surface of a summary: the text, the page and the live cards.
fn surfaces(summary: &str) -> [String; 3] {
    let parsed = Summary::parse(summary).unwrap();
    [
        text::report(&parsed).unwrap(),
        html::report(&parsed).unwrap(),
        json(&results::build("S", &load_summary(summary).unwrap(), None).unwrap()),
    ]
}

#[test]
fn the_corrected_regions_read_the_seven_genomes_as_normal() {
    for n in 1..=7 {
        let genome = format!("HG00{n}");
        let lines: Vec<&str> = CORRECTED
            .lines()
            .filter_map(|l| l.strip_prefix(&genome)?.strip_prefix('\t'))
            .collect();
        assert_eq!(lines.len(), 9, "{genome}");
        let summary = collected(
            &format!("new-{genome}"),
            "S_eh_stranger.vcf",
            &owned(&lines),
        );
        assert_eq!(findings(&summary), [], "{genome}");
        for shown in surfaces(&summary) {
            assert!(!shown.contains(WHY), "{genome}: a sound count is held");
            assert!(
                !shown.contains("count can be a little too high"),
                "{genome}"
            );
            assert!(shown.contains("This step does not find the FGF14 expansion (SCA27B)"));
        }
    }
}

#[test]
fn a_carrier_at_every_corrected_locus_is_found() {
    let lines = records_of(CORRECTED, "SIM");
    assert_eq!(lines.len(), 39);
    let summary = collected("new-carriers", "S_eh_stranger.vcf", &owned(&lines));
    let found = findings(&summary);
    for r in &lines {
        let locus = info(r, "VARID");
        let level = found
            .iter()
            .find(|(t, _)| {
                t.split(|c: char| !c.is_alphanumeric() && c != '-')
                    .any(|w| w == locus)
            })
            .map(|(_, l)| *l);
        // Longer than a read: the step cannot find it, and says so.
        if locus == "FGF14" {
            assert_eq!(level, None);
        } else {
            assert!(level.is_some(), "{locus}: {found:?}");
        }
    }
    let [txt, ..] = surfaces(&summary);
    let row = txt
        .lines()
        .find(|l| l.trim_start().starts_with("FGF14 "))
        .unwrap();
    assert!(
        row.contains("not clinically graded")
            && row.contains("Not assessed: short reads can miss an expansion of this repeat."),
        "{row}"
    );
}

/// The item of `locus` in the loci of a summary, as every reader loads it.
fn loaded(summary: &str, locus: &str) -> String {
    let read = json(&load_summary(summary).unwrap());
    let loci = read.split_once(r#""loci": ["#).unwrap().1;
    let item = loci.split(&format!(r#"{{"locus": "{locus}""#)).nth(1);
    let item = item.unwrap_or_else(|| panic!("no {locus}: {loci}"));
    item[..item.find('}').unwrap()].to_owned()
}

/// A catalog of the user's own can have the corrected region of COMP and the
/// old one of AR. Each record is read by its own region: COMP keeps its
/// count, its grade and its finding, and AR stays held.
#[test]
fn a_corrected_locus_keeps_its_grade_beside_one_on_the_old_region() {
    const MARK: &str = r#""repeat_holds_applied": true"#;
    let of = |file: &'static str, genome: &str, locus: &str| {
        file.lines()
            .filter_map(|l| l.strip_prefix(genome)?.strip_prefix('\t'))
            .find(|r| info(r, "VARID") == locus)
            .unwrap_or_else(|| panic!("{genome} {locus}"))
    };
    let ar = of(RECORDS, "HG005", "AR");
    for (name, genome, finds) in [("carrier", "SIM", true), ("usual", "HG001", false)] {
        let comp = of(CORRECTED, genome, "COMP");
        let count = comp.split('\t').nth(9).unwrap().split(':').nth(2).unwrap();
        for (step, file) in [("9b", "S_eh_stranger.vcf"), ("9", "S_eh.vcf")] {
            let at = format!("{name} {step}");
            let lines: Vec<String> = [comp, ar]
                .iter()
                .map(|r| match step {
                    "9b" => (*r).to_owned(),
                    // ExpansionHunter's own VCF names no source.
                    _ => r.replace("Source=STRchive;", ""),
                })
                .collect();
            let summary = collected(&format!("mixed-{name}-{step}"), file, &lines);
            assert!(summary.contains(MARK), "{at}");
            assert!(!summary.contains("repeat_regions_corrected"), "{at}");
            let item = loaded(&summary, "COMP");
            assert!(
                item.contains(&format!(r#""repeat_count": "{count}""#)),
                "{at}: {item}"
            );
            assert!(!item.contains(WHY), "{at}: {item}");
            let held = loaded(&summary, "AR");
            assert!(held.contains(r#""repeat_count": ".""#), "{at}: {held}");
            assert!(held.contains(WHY), "{at}: {held}");
            if step == "9b" {
                let found = findings(&summary);
                assert_eq!(
                    found.iter().any(|(t, _)| t.contains("COMP")),
                    finds,
                    "{at}: {found:?}"
                );
                assert!(
                    !found.iter().any(|(t, _)| t.contains("AR")),
                    "{at}: {found:?}"
                );
            }
            // A summary without the mark, or with another value, is held by
            // name as before.
            for other in ["false", r#""true""#, "null"] {
                let old = summary.replace(MARK, &format!(r#""repeat_holds_applied": {other}"#));
                for locus in ["COMP", "AR"] {
                    let item = loaded(&old, locus);
                    assert!(item.contains(WHY), "{at} {other} {locus}: {item}");
                }
            }
        }
    }
}

/// The same locus twice in one file, as from two merged catalogs: one record
/// on the corrected region and one on the old. Each row keeps its own
/// reading, and the full mutation of the sound record stays flagged.
#[test]
fn a_held_record_does_not_unflag_a_sound_one_of_the_same_locus() {
    let of = |file: &'static str, genome: &str| {
        file.lines()
            .filter_map(|l| l.strip_prefix(genome)?.strip_prefix('\t'))
            .find(|r| info(r, "VARID") == "COMP")
            .unwrap()
    };
    let (sound, old) = (of(CORRECTED, "SIM"), of(RECORDS, "HG001"));
    for (at, lines) in [("sound-first", [sound, old]), ("old-first", [old, sound])] {
        let summary = collected(&format!("twice-{at}"), "S_eh_stranger.vcf", &owned(&lines));
        let read = json(&load_summary(&summary).unwrap());
        let flagged = read.split_once(r#""flagged": ["#).unwrap().1;
        let flagged = &flagged[..flagged.find(']').unwrap()];
        assert_eq!(
            flagged.matches(r#""locus": "COMP""#).count(),
            1,
            "{at}: {flagged}"
        );
        assert!(
            flagged.contains(r#""repeat_count": "5/7""#),
            "{at}: {flagged}"
        );
        let found = findings(&summary);
        assert!(
            found.iter().any(|(t, _)| t.contains("COMP")),
            "{at}: {found:?}"
        );
        // The key after the list; `flagged` further on names COMP again.
        let loci = read.split_once(r#""loci": ["#).unwrap().1;
        let loci = loci.split_once(r#"], "stranger": "#).unwrap().0;
        let rows: Vec<&str> = loci
            .split(r#"{"locus": "COMP""#)
            .skip(1)
            .map(|r| &r[..r.find('}').unwrap()])
            .collect();
        assert_eq!(rows.len(), 2, "{at}: {rows:?}");
        let count = |n: &str| {
            let n = format!(r#""repeat_count": "{n}""#);
            rows.iter().filter(|r| r.contains(&n)).count()
        };
        assert_eq!(
            (count("5/7"), count("."), count("6/6")),
            (1, 1, 0),
            "{at}: {rows:?}"
        );
        assert_eq!(rows.iter().filter(|r| r.contains(WHY)).count(), 1, "{at}");
    }
}

/// The lines of the text report's block of flagged loci.
fn flagged_block(txt: &str) -> String {
    let at = txt
        .lines()
        .skip_while(|l| !l.starts_with("  Outside the normal range (Stranger): 1"))
        .chain(
            txt.lines()
                .skip_while(|l| !l.starts_with("  Repeat results to review: 1")),
        );
    let mut block = at.skip(1).take_while(|l| l.starts_with("    ")).peekable();
    assert!(block.peek().is_some(), "{txt}");
    block.collect::<Vec<_>>().join("\n")
}

/// The reports show a flagged locus with its own row, not with the held row
/// of the same locus, whichever comes last.
#[test]
fn the_reports_show_a_flagged_locus_with_its_own_row() {
    let of = |file: &'static str, genome: &str, locus: &str| {
        file.lines()
            .filter_map(|l| l.strip_prefix(genome)?.strip_prefix('\t'))
            .find(|r| info(r, "VARID") == locus)
            .unwrap()
            .to_owned()
    };
    // AR has a range of reduced penetrance, which the page names beside the
    // flagged locus: the simulated carrier's longer copy is moved into it.
    let ar = of(CORRECTED, "SIM", "AR")
        .replace("<STR39>", "<STR36>")
        .replace(":23/39:23-23/39-39:", ":23/36:23-23/36-36:")
        .replace("STR_STATUS=full_mutation", "STR_STATUS=pre_mutation");
    assert!(ar.contains(":23/36:"), "{ar}");
    for (locus, sound, old, count, note) in [
        (
            "COMP",
            of(CORRECTED, "SIM", "COMP"),
            of(RECORDS, "HG001", "COMP"),
            "5/7  full_mutation",
            None,
        ),
        (
            "AR",
            ar,
            of(RECORDS, "HG005", "AR"),
            "23/36  ",
            Some("36 repeats in 36-37: "),
        ),
    ] {
        for (at, lines) in [
            ("sound-last", [old.clone(), sound.clone()]),
            ("old-last", [sound.clone(), old.clone()]),
        ] {
            let at = format!("{locus} {at}");
            let name = format!("own-row-{}", at.replace(' ', "-"));
            let summary = collected(&name, "S_eh_stranger.vcf", &lines);
            let [txt, page, _] = surfaces(&summary);
            let block = flagged_block(&txt);
            assert!(
                block.starts_with(&format!("    {locus:<8} {count}")),
                "{at}: {block}"
            );
            assert!(!block.contains(WHY), "{at}: {block}");
            if let Some(note) = note {
                assert!(block.contains(note), "{at}: {block}");
                assert!(
                    page.contains(&format!("{locus} {note}")),
                    "{at}: no note on the page"
                );
            }
        }
    }
}

/// The mark opens nothing: a summary in which the collector held every
/// locus reads the same with it and without it.
#[test]
fn the_mark_of_applied_holds_opens_no_held_locus() {
    const MARK: &str = r#", "repeat_holds_applied": true"#;
    for n in 1..=7 {
        let genome = format!("HG00{n}");
        let summary = collected(
            &format!("mark-{genome}"),
            "S_eh_stranger.vcf",
            &owned(&records(&genome)),
        );
        let old = summary.replace(MARK, "");
        assert_ne!(old, summary, "{genome}: no mark");
        let read = |s: &str| json(&load_summary(s).unwrap());
        assert_eq!(read(&summary).replace(MARK, ""), read(&old), "{genome}");
    }
}

/// A held locus without a call: the live page counts it as a no call, and says
/// so when no locus was sized at all.
#[test]
fn a_held_locus_without_a_call_stays_a_no_call() {
    let lines: Vec<&str> = records("HG001")
        .into_iter()
        .filter(|r| matches!(info(r, "VARID"), "COMP" | "HTT"))
        .collect();
    assert_eq!(lines.len(), 2);
    let uncalled: Vec<String> = lines
        .iter()
        .map(|r| {
            let mut c: Vec<&str> = r.split('\t').collect();
            c[9] = "./.:./.:./.:./.:./.:./.:./.:0";
            c.join("\t")
        })
        .collect();
    let mut old = saved(&lines, "");
    for r in &lines {
        let count = r.split('\t').nth(9).unwrap().split(':').nth(2).unwrap();
        old = old.replace(
            &format!(r#""repeat_count": "{count}""#),
            r#""repeat_count": ".""#,
        );
    }
    let old = old
        .replace(r#""sizing": "sized""#, r#""sizing": "no_call""#)
        .replace("sized/sized", "no_call/no_call");
    for (at, summary) in [
        (
            "fresh",
            collected("no-call", "S_eh_stranger.vcf", &uncalled),
        ),
        ("saved", old),
    ] {
        let summary = load_summary(&summary).unwrap();
        let live = json(&results::build("S", &summary, None).unwrap());
        let read = json(&summary);
        let comp = read.split(r#""locus": "COMP""#).nth(1).unwrap();
        let comp = &comp[..comp.find('}').unwrap()];
        assert!(comp.contains(r#""sizing": "no_call""#), "{at}: {comp}");
        for gone in ["full_mutation", "sized", "6/6", "24/24"] {
            assert!(!comp.contains(gone), "{at} {gone}: {comp}");
        }
        assert!(comp.contains(WHY), "{at}: {comp}");
        if at == "fresh" {
            assert!(read.contains(r#""unsized": ["HTT", "COMP"]"#), "{read}");
        }
        assert!(
            live.contains("ExpansionHunter sized no repeat at any locus"),
            "{at}: {live}"
        );
        assert!(live.contains(r#"["No call", "2"]"#), "{at}: {live}");
    }
}

#[test]
fn fmr1_and_c9orf72_on_the_corrected_and_off_target_regions_carry_no_limit() {
    // ExpansionHunter's own records on the catalog that has both changes.
    let lines: Vec<&str> = records_of(CORRECTED, "SIM")
        .into_iter()
        .filter(|r| matches!(info(r, "VARID"), "FMR1" | "C9ORF72"))
        .collect();
    assert_eq!(lines.len(), 2);
    let catalog = |kind: &str| {
        format!(
            r#"[{{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912050-147912110", "RegionSource": "x", {kind}}},
                {{"LocusId": "C9ORF72", "LocusStructure": "(GGCCCC)*", "ReferenceRegion": "chr9:27573528-27573546", "RegionSource": "x", {kind}}}]"#
        )
    };
    let both = catalog(r#""VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]"#);
    // Control: the corrected region alone does not lift the limit.
    let region_only = catalog(r#""VariantType": "Repeat""#);
    for (name, catalog, limited) in [("both", both, false), ("region-only", region_only, true)] {
        let summary = collected_on(
            Some(&catalog),
            &format!("rare-{name}"),
            "S_eh_stranger.vcf",
            &owned(&lines),
        );
        let found = findings(&summary);
        for locus in ["FMR1", "C9ORF72"] {
            assert!(
                found.iter().any(|(t, _)| t.contains(locus)),
                "{name} {locus}: {found:?}"
            );
        }
        for shown in surfaces(&summary) {
            assert_eq!(
                shown.contains("a larger expansion cannot be excluded"),
                limited,
                "{name}"
            );
            assert!(!shown.contains(WHY), "{name}: a sound count is held");
        }
    }
}
