//! An absent AnnotSV classification is no screen: step 05's class 4-5 count
//! is not 0 when AnnotSV wrote no classified table.
//!
//! Step 05 and the ANNOTSV module write `<sample>_annotsv_status.tsv`
//! (bin/annotsv-status): `classified`, `no_input` or `unavailable`, with the
//! input and unannotated SV counts. Before this, an empty checked table, or
//! the header-only table og sv postfilter wrote when AnnotSV produced no
//! table, collected as `count: 0`, and both reports said "Class 4-5 SVs: 0"
//! under a "Complete" badge. Now the status decides: `unavailable`, or an
//! empty (0-byte) checked table without a status saying AnnotSV classified
//! the SVs, gives `count: null` and an `unavailable` reason; a classified
//! zero stays 0.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
const HEADER: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!(
            "og-annotsv-unavailable-{}-{tag}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put(&self, rel: &str, body: &str) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or(&Value::Null),
        _ => panic!("not an object: {v:?}"),
    }
}

/// The annotsv section's data for a sample folder holding `checked` and,
/// when given, `status` (its data row).
fn annotsv(tag: &str, checked: &str, status: Option<&str>) -> Value {
    let d = Dir::new(tag);
    d.put("annotsv/S_sv_class4_5_checked.tsv", checked);
    status_and_collect(&d, status)
}

fn status_and_collect(d: &Dir, status: Option<&str>) -> Value {
    if let Some(row) = status {
        // a five-column row is today's status, with classified_svs
        let head = if row.split('\t').count() == 5 {
            "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs"
        } else {
            "status\tinput_svs\tannotated_svs\tunannotated_svs"
        };
        d.put("annotsv/S_annotsv_status.tsv", &format!("{head}\n{row}\n"));
    }
    let summary = post::collect(&input(d, Group::C)).unwrap();
    let section = field(field(&summary, "sections"), "annotsv");
    assert_eq!(
        field(section, "state"),
        &Value::Str("ok".into()),
        "{section:?}"
    );
    field(section, "data").clone()
}

fn input(d: &Dir, group: Group) -> Input {
    Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group,
        tables: format!("{REPO}/bin"),
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a string: {v:?}"),
    }
}

#[test]
fn red_first_an_empty_checked_table_without_a_status_is_unavailable() {
    // A 0-byte checked table and no status: nothing says AnnotSV classified
    // anything, so the count is not 0.
    let data = annotsv("empty", "", None);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification table"
    );
}

#[test]
fn a_status_of_unavailable_wins_over_an_empty_table() {
    // AnnotSV wrote no table for 12 input SVs; og sv postfilter's header
    // alone is no screen either.
    let data = annotsv("unavailable", HEADER, Some("unavailable\t12\t0\t12"));
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 12 SVs"
    );
    assert_eq!(field(&data, "input_svs"), &Value::Int(12));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(12));
    assert_eq!(text(field(&data, "annotsv_status")), "unavailable");
    assert_eq!(field(&data, "rows"), &Value::Array(Vec::new()));
}

#[test]
fn a_classified_zero_stays_zero() {
    for (tag, checked, status) in [
        ("classified", HEADER, Some("classified\t12\t10\t2")),
        ("no-input", "", Some("no_input\t0\t0\t0")),
    ] {
        let data = annotsv(tag, checked, status);
        assert_eq!(field(&data, "count"), &Value::Int(0), "{tag}: {data:?}");
        assert_eq!(field(&data, "unavailable"), &Value::Null, "{tag}");
    }
    let data = annotsv("classified-counts", HEADER, Some("classified\t12\t10\t2"));
    assert_eq!(field(&data, "input_svs"), &Value::Int(12));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(2));
}

#[test]
fn full_rows_without_a_class_are_no_classification() {
    // AnnotSV annotated the one inversion it was given but could not rank
    // it (ACMG_class NA): bin/annotsv-status says unavailable, and the
    // reason says the SV was annotated without a class.
    let data = annotsv("unranked", "", Some("unavailable\t1\t1\t0\t0"));
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 1 SVs: it annotated 1 but gave none a class"
    );
    assert_eq!(field(&data, "classified_svs"), &Value::Int(0));
}

#[test]
fn a_mixed_run_keeps_its_count_and_how_many_have_a_class() {
    // 5 SVs: 2 with a class, 2 annotated with ACMG_class NA, 1 unannotated.
    let data = annotsv("mixed", HEADER, Some("classified\t5\t4\t1\t2"));
    assert_eq!(field(&data, "count"), &Value::Int(0), "{data:?}");
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(field(&data, "classified_svs"), &Value::Int(2));
    assert_eq!(field(&data, "input_svs"), &Value::Int(5));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(1));
}

/// The class 4-5 table og sv postfilter wrote, before the status file,
/// when AnnotSV wrote no table: its header alone
/// (tests/parity/golden/sv-postfilter/empty/out.tsv on main before this
/// change).
const HISTORICAL_HEADER: &str = "AnnotSV_ID\tID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tAnnotSV_ranking_score\tCaller\tExon_edge\tExon_edge_detail\tPopulation_AF\tPopulation_source\tCommon\tAnnotSV_class\tDepth_support\tRule\tRule_detail\n";

const INPUT_HEAD: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

fn input_vcf(n: usize) -> String {
    let mut v = INPUT_HEAD.to_owned();
    for i in 0..n {
        v.push_str(&format!(
            "chr1\t{}\tsv{i}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={}\n",
            1000 * (i + 1),
            1000 * (i + 1) + 500
        ));
    }
    v
}

/// AnnotSV's table: one full row per class (`NA` for an unranked SV).
fn annotated(classes: &[&str]) -> String {
    let mut t = "AnnotSV_ID\tSV_chrom\tAnnotation_mode\tACMG_class\n".to_owned();
    for (i, class) in classes.iter().enumerate() {
        t.push_str(&format!(
            "sv{i}\t1\tfull\t{class}\nsv{i}\t1\tsplit\t{class}\n"
        ));
    }
    t
}

/// A legacy run: the historical header-only checked table, no status file,
/// and the AnnotSV input and table the run kept, when given.
fn legacy(tag: &str, input: Option<&str>, table: Option<&str>) -> (Dir, Value) {
    let d = Dir::new(tag);
    d.put("annotsv/S_sv_class4_5_checked.tsv", HISTORICAL_HEADER);
    if let Some(v) = input {
        d.put("annotsv/S_annotsv_input.vcf", v);
    }
    if let Some(t) = table {
        d.put("annotsv/S_sv_annotated.tsv", t);
    }
    let data = status_and_collect(&d, None);
    (d, data)
}

#[test]
fn a_historical_header_only_table_without_a_status_is_unresolved() {
    // The header og sv postfilter wrote from AnnotSV's missing table, from a
    // run that kept no status, input or AnnotSV table: nothing shows that
    // AnnotSV classified anything, so the count is not 0.
    let (_d, data) = legacy("legacy-bare", None, None);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        og_summary::collect::group_c::NO_STATUS
    );
    assert_eq!(field(&data, "annotsv_status"), &Value::Null);
}

#[test]
fn a_legacy_run_gets_its_status_from_its_annotsv_input_and_table() {
    // The run kept 3 input SVs and no AnnotSV table: unavailable, as
    // bin/annotsv-status would have said.
    let (_d, data) = legacy("legacy-no-table", Some(&input_vcf(3)), None);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 3 SVs"
    );
    assert_eq!(text(field(&data, "annotsv_status")), "unavailable");
    // Every SV annotated with ACMG_class NA: still no classification.
    let (_d, data) = legacy(
        "legacy-na",
        Some(&input_vcf(2)),
        Some(&annotated(&["NA", "NA"])),
    );
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 2 SVs: it annotated 2 but gave none a class"
    );
    // Control: AnnotSV gave both SVs class 3, so the header-only table is a
    // verified classified zero.
    let (_d, data) = legacy(
        "legacy-classified",
        Some(&input_vcf(2)),
        Some(&annotated(&["3", "3"])),
    );
    assert_eq!(field(&data, "count"), &Value::Int(0), "{data:?}");
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(text(field(&data, "annotsv_status")), "classified");
    assert_eq!(field(&data, "classified_svs"), &Value::Int(2));
    // Control: the input held no SV, so the zero is no_input.
    let (_d, data) = legacy("legacy-no-input", Some(INPUT_HEAD), None);
    assert_eq!(field(&data, "count"), &Value::Int(0), "{data:?}");
    assert_eq!(text(field(&data, "annotsv_status")), "no_input");
}

#[test]
fn a_legacy_annotsv_table_older_than_its_input_is_an_earlier_runs() {
    // Before step 05 deleted it, a table from an earlier run stayed when
    // AnnotSV wrote none: it is no classification of this run's input.
    let d = Dir::new("legacy-stale");
    d.put("annotsv/S_sv_class4_5_checked.tsv", HISTORICAL_HEADER);
    d.put("annotsv/S_sv_annotated.tsv", &annotated(&["3"]));
    d.put("annotsv/S_annotsv_input.vcf", &input_vcf(1));
    let old = std::time::SystemTime::now() - std::time::Duration::from_secs(3600);
    fs::File::options()
        .write(true)
        .open(d.0.join("annotsv/S_sv_annotated.tsv"))
        .unwrap()
        .set_modified(old)
        .unwrap();
    let data = status_and_collect(&d, None);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 1 SVs"
    );
}

/// Step 06's hits: a BRCA2 P/LP heterozygote and two MUTYH heterozygotes.
const HITS: &str = "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=20,DP=8\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr13\t32340300\t1\tC\tT\t.\tPASS\tGENEINFO=BRCA2:675;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD\t0/1:60:35:17,18\n\
chr1\t45331556\t2\tC\tT\t.\tPASS\tGENEINFO=MUTYH:4595;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD\t0/1:50:30:15,15\n\
chr1\t45332400\t3\tG\tA\t.\tPASS\tGENEINFO=MUTYH:4595;CLNSIG=Likely_pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD\t0/1:55:32:16,16\n";

#[test]
fn the_two_hit_evidence_reads_an_unresolved_legacy_table_as_not_read() {
    // The secondary-findings and two-hit checks of group b list AnnotSV as
    // evidence not read, with the reason, not as zero deletions.
    let (d, _) = legacy("legacy-b", None, None);
    d.put("clinvar/S_clinvar_hits.vcf", HITS);
    let json = og_summary::collect::group_b::collect(&input(&d, Group::B))
        .unwrap()
        .to_json();
    let dump = format!("{json:?}");
    assert!(
        dump.contains(&format!(
            "AnnotSV (annotsv/S_sv_class4_5_checked.tsv): {}",
            og_summary::collect::group_c::NO_STATUS
        )),
        "{dump}"
    );
    // Control: the classified legacy run is read.
    let (d, _) = legacy(
        "legacy-b-ok",
        Some(&input_vcf(2)),
        Some(&annotated(&["3", "3"])),
    );
    d.put("clinvar/S_clinvar_hits.vcf", HITS);
    let json = og_summary::collect::group_b::collect(&input(&d, Group::B))
        .unwrap()
        .to_json();
    assert!(
        !format!("{json:?}").contains("AnnotSV (annotsv/"),
        "{json:?}"
    );
}

/// A mixed run, AnnotSV gave a class to 2 of 5 SVs and none is in class 4 or
/// 5: the secondary-findings screen keeps the checked count and says beside
/// it which SVs it does not cover, and the two-hit evidence lists those SVs
/// as not read, not as zero deletions. Control: every SV classified, the
/// same zero with no note.
#[test]
fn a_mixed_annotsv_zero_carries_its_unclassified_svs_into_group_b() {
    let collect = |tag: &str, status: &str| {
        let d = Dir::new(tag);
        d.put("annotsv/S_sv_class4_5_checked.tsv", HISTORICAL_HEADER);
        d.put(
            "annotsv/S_annotsv_status.tsv",
            &format!(
                "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\n{status}\n"
            ),
        );
        d.put("clinvar/S_clinvar_hits.vcf", HITS);
        let json = og_summary::collect::group_b::collect(&input(&d, Group::B))
            .unwrap()
            .to_json();
        format!("{json:?}")
    };
    let why = "AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 unannotated)";
    let dump = collect("mixed-b", "classified\t5\t4\t1\t2");
    assert!(
        dump.contains(&format!("{why}: they are not in the class 4/5 SV count")),
        "{dump}"
    );
    assert!(
        dump.contains(&format!("AnnotSV (step 05): {why}")),
        "{dump}"
    );
    assert!(
        dump.contains("AnnotSV class 4 and 5 deletions (step 05)"),
        "{dump}"
    );
    let dump = collect("all-b", "classified\t5\t5\t0\t5");
    assert!(!dump.contains("gave no class"), "{dump}");
    assert!(
        dump.contains("AnnotSV class 4 and 5 deletions (step 05)"),
        "{dump}"
    );
}
