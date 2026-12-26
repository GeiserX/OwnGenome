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

use og_summary::collect::group_c::{CLASS_SCOPE, prune_saved_annotsv};
use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
const HEADER: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n";

struct Dir(PathBuf);

impl Dir {
    /// A folder of its own for every call: two tests at once may use one tag.
    fn new(tag: &str) -> Dir {
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let d = std::env::temp_dir().join(format!(
            "og-annotsv-unavailable-{}-{}-{tag}",
            std::process::id(),
            CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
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
        format!("AnnotSV gave a class to 0 of 12 SVs; {CLASS_SCOPE}")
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
        format!(
            "AnnotSV gave a class to 0 of 1 SV (1 annotated without a class, 0 unannotated); \
             {CLASS_SCOPE}"
        )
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
        "AnnotSV's classification cannot be checked: this run kept AnnotSV's input (3 SVs) but \
         no table from AnnotSV"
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
        format!(
            "AnnotSV gave a class to 0 of 2 SVs (2 annotated without a class, 0 unannotated); \
             {CLASS_SCOPE}"
        )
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

/// Two class 5 deletions, as the checked table lists them.
fn two_rows() -> String {
    format!(
        "{HEADER}sv0\t1\t1000\t1500\t-500\tDEL\tFIXG1\t5\tmanta\tno\t\tno\n\
         sv1\t1\t2000\t2500\t-500\tDEL\tFIXG2\t5\tmanta\tno\t\tno\n"
    )
}

/// A run from before the status file, whose AnnotSV table is an hour older
/// than AnnotSV's input. `nextflow` adds what v1.0.1's ANNOTSV task
/// published beside them: its versions.yml.
fn older_table(tag: &str, checked: &str, class: &str, nextflow: bool) -> Value {
    let d = Dir::new(tag);
    d.put("annotsv/S_sv_class4_5_checked.tsv", checked);
    d.put("annotsv/S_sv_annotated.tsv", &annotated(&[class, class]));
    d.put("annotsv/S_annotsv_input.vcf", &input_vcf(2));
    if nextflow {
        d.put(
            "annotsv/versions.yml",
            "\"OWNGENOME:ANNOTSV\":\n    annotsv: 3.5.8\n",
        );
    } else {
        d.put("logs/run_status.tsv", "step\t05\tok\n");
    }
    let base = std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_800_000_000);
    for (name, secs) in [("S_sv_annotated.tsv", 0), ("S_annotsv_input.vcf", 3600)] {
        fs::File::options()
            .write(true)
            .open(d.0.join("annotsv").join(name))
            .unwrap()
            .set_modified(base + std::time::Duration::from_secs(secs))
            .unwrap();
    }
    status_and_collect(&d, None)
}

fn rows(data: &Value) -> usize {
    match field(data, "rows") {
        Value::Array(rows) => rows.len(),
        v => panic!("not a list: {v:?}"),
    }
}

/// v1.0.0 and v1.0.1 published copies without the files' times, so the table
/// can be older than the input of the same task. One task wrote both: the
/// times say nothing, the rows are shown and an empty table is a real zero.
#[test]
fn a_nextflow_folder_reads_the_same_whatever_its_file_times() {
    let data = older_table("nf-rows", &two_rows(), "5", true);
    assert_eq!(field(&data, "count"), &Value::Int(2), "{data:?}");
    assert_eq!(rows(&data), 2);
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(field(&data, "table_note"), &Value::Null);
    assert_eq!(text(field(&data, "annotsv_status")), "classified");
    let data = older_table("nf-empty", HISTORICAL_HEADER, "3", true);
    assert_eq!(field(&data, "count"), &Value::Int(0), "{data:?}");
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(text(field(&data, "annotsv_status")), "classified");
}

/// Step 05 did not always delete an earlier run's table, so in its folder an
/// older table may be one. Its class 4 and 5 rows are shown with that doubt;
/// only an empty table cannot be checked.
#[test]
fn an_older_table_never_hides_its_rows() {
    let data = older_table("bash-rows", &two_rows(), "5", false);
    assert_eq!(field(&data, "count"), &Value::Int(2), "{data:?}");
    assert_eq!(rows(&data), 2);
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(
        text(field(&data, "table_note")),
        "AnnotSV's table is older than its input, so the class 4-5 table may be from an earlier run"
    );
    assert_eq!(text(field(&data, "annotsv_status")), "unverified");
    let data = older_table("bash-empty", HISTORICAL_HEADER, "3", false);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV's classification cannot be checked: AnnotSV's table is older than its input, so \
         it may be from an earlier run, and the class 4-5 table holds no row"
    );
}

/// Rows are shown too when the run kept no AnnotSV table (a user deleted the
/// large file) and when the status says that no SV got a class; a folder
/// with the checked table alone has nothing against its rows.
#[test]
fn rows_are_shown_whatever_the_folder_kept_beside_them() {
    let d = Dir::new("rows-no-table");
    d.put("annotsv/S_sv_class4_5_checked.tsv", &two_rows());
    d.put("annotsv/S_annotsv_input.vcf", &input_vcf(2));
    let no_table = status_and_collect(&d, None);
    for data in [
        &no_table,
        &annotsv("rows-status", &two_rows(), Some("unavailable\t2\t0\t2\t0")),
    ] {
        assert_eq!(field(data, "count"), &Value::Int(2), "{data:?}");
        assert_eq!(rows(data), 2);
        assert!(
            text(field(data, "table_note")).ends_with("may be from an earlier run"),
            "{data:?}"
        );
    }
    let bare = annotsv("rows-bare", &two_rows(), None);
    assert_eq!(field(&bare, "count"), &Value::Int(2), "{bare:?}");
    assert_eq!(field(&bare, "table_note"), &Value::Null);
}

/// The summary's `not_assessed` list, which og_findings reads for its
/// "assessed", names AnnotSV exactly when step 05 has no classification to
/// show: on a run with everything else assessed, that entry is the whole list.
#[test]
fn an_unavailable_annotsv_is_in_the_not_assessed_list() {
    let list = |tag: &str, status: &str| {
        let d = Dir::new(tag);
        d.put("annotsv/S_sv_class4_5_checked.tsv", HEADER);
        status_and_collect(&d, Some(status));
        let summary = post::collect(&input(&d, Group::C)).unwrap();
        match field(&summary, "not_assessed") {
            Value::Array(a) => a.iter().map(|v| text(v).to_owned()).collect::<Vec<_>>(),
            v => panic!("not a list: {v:?}"),
        }
    };
    let without = list("na-ok", "classified\t2\t2\t0\t2");
    let mut extra = list("na-unavailable", "unavailable\t2\t0\t2\t0");
    extra.retain(|x| !without.contains(x));
    assert_eq!(
        extra,
        [
            "Class 4 and 5 structural variants: step 05 (AnnotSV) has no classification that can \
             be shown, so an empty list is not a negative result"
        ]
    );
}

/// The class 4 and 5 rows of the opt-out tests: SMAD3 is on the ACMG
/// secondary-findings list alone, so the opt-out withholds its row.
const HIDDEN_ROW: &str = "sv0\t15\t67000000\t67100000\t-100000\tDEL\tSMAD3\t5\tmanta\tyes\t\tyes\n";
const PLAIN_ROW: &str = "sv1\t1\t2000\t2500\t-500\tDEL\tFIXG2\t5\tmanta\tno\t\tno\n";

/// What a folder kept beside its class 4 and 5 table.
const KEPT: [&str; 7] = [
    "no evidence",
    "older table",
    "no table",
    "table without a class",
    "status unavailable\t2\t1\t1\t0",
    "status no_input\t0\t0\t0\t0",
    "status classified\t2\t2\t0\t2",
];

/// The whole summary of a folder with these class 4 and 5 rows, without the
/// collection timestamp.
fn summary_of(kept: &str, rows: &str, secondary: bool, group: Group) -> Value {
    let d = Dir::new(&format!(
        "opt-out-{}-{}-{secondary}-{}",
        kept.replace(|c: char| !c.is_alphanumeric(), "-"),
        rows.len(),
        matches!(group, Group::B)
    ));
    // Group B also saves the ClinVar file date to the minute. Give both
    // folders identical times even when collection crosses a minute boundary.
    let put = |rel: &str, body: &str| {
        d.put(rel, body);
        fs::File::options()
            .write(true)
            .open(d.0.join(rel))
            .unwrap()
            .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_700_000_000))
            .unwrap();
    };
    put(
        og_summary::secondary_findings::PREFERENCE,
        if secondary { "true\n" } else { "false\n" },
    );
    put(
        "annotsv/S_sv_class4_5_checked.tsv",
        &format!("{HEADER}{rows}"),
    );
    put("clinvar/S_clinvar_hits.vcf", HITS);
    if let Some(row) = kept.strip_prefix("status ") {
        put(
            "annotsv/S_annotsv_status.tsv",
            &format!("status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\n{row}\n"),
        );
    } else if kept != "no evidence" {
        put("annotsv/S_annotsv_input.vcf", &input_vcf(2));
    }
    if kept == "older table" {
        put("annotsv/S_sv_annotated.tsv", &annotated(&["5", "5"]));
        fs::File::options()
            .write(true)
            .open(d.0.join("annotsv/S_sv_annotated.tsv"))
            .unwrap()
            .set_modified(std::time::UNIX_EPOCH)
            .unwrap();
    } else if kept == "table without a class" {
        put("annotsv/S_sv_annotated.tsv", &annotated(&["NA", "NA"]));
    }
    let mut summary = match group {
        Group::B => og_summary::collect::group_b::collect(&input(&d, Group::B))
            .unwrap()
            .to_json(),
        _ => post::collect(&input(&d, group)).unwrap(),
    };
    if let Value::Object(root) = &mut summary {
        root.shift_remove("generated_utc");
    }
    summary
}

fn section(summary: &Value) -> &Value {
    field(field(summary, "sections"), "annotsv")
}

/// With secondary findings off, a folder reads the same with a withheld row
/// and without it, whatever it kept beside the table: no count, status, note
/// or reason tells that a row was there. An ordinary row beside it stays.
/// The two-hit check and the `not_assessed` list read the same too.
#[test]
fn a_withheld_row_leaves_no_trace_in_the_folder() {
    let dump = |v: &Value| pycompat::json::dumps(v, &pycompat::json::Dump::default()).unwrap();
    let mut told = Vec::new();
    for kept in KEPT {
        for beside in ["", PLAIN_ROW] {
            let with = format!("{HIDDEN_ROW}{beside}");
            let read = |rows: &str| summary_of(kept, rows, false, Group::C);
            let (a, b) = (read(&with), read(beside));
            let left = usize::from(!beside.is_empty());
            assert_eq!(rows(field(section(&b), "data")), left, "{kept}");
            for (what, a, b) in [
                ("section", section(&a), section(&b)),
                (
                    "not_assessed",
                    field(&a, "not_assessed"),
                    field(&b, "not_assessed"),
                ),
            ] {
                if dump(a) != dump(b) {
                    told.push(format!(
                        "{kept}, {left} left, {what}: {} / {}",
                        dump(a),
                        dump(b)
                    ));
                }
            }
            let hits = |rows: &str| summary_of(kept, rows, false, Group::B);
            if dump(&hits(&with)) != dump(&hits(beside)) {
                told.push(format!("{kept}, {left} left, two-hit check"));
            }
        }
    }
    assert!(told.is_empty(), "{told:#?}");
    // control: with secondary findings on, the row is there
    let on = summary_of(KEPT[0], HIDDEN_ROW, true, Group::C);
    assert_eq!(rows(field(section(&on), "data")), 1);
}

/// The same for a saved summary: with the row withheld on reading, it is the
/// summary saved without the row, for one saved before the status was kept
/// too.
#[test]
fn a_withheld_row_leaves_no_trace_in_a_saved_summary() {
    let dump = |v: &Value| pycompat::json::dumps(v, &pycompat::json::Dump::default()).unwrap();
    let old = |mut v: Value| {
        // what the collector wrote before it kept AnnotSV's status
        if let Value::Object(root) = &mut v {
            root.shift_remove("not_assessed");
            if let Some(Value::Object(sections)) = root.get_mut("sections")
                && let Some(Value::Object(section)) = sections.get_mut("annotsv")
                && let Some(Value::Object(data)) = section.get_mut("data")
            {
                for key in [
                    "annotsv_status",
                    "input_svs",
                    "unannotated_svs",
                    "classified_svs",
                    "unavailable",
                    "table_note",
                ] {
                    data.shift_remove(key);
                }
                if data.get("count") == Some(&Value::Null) {
                    data.insert("count".into(), Value::Int(0));
                }
            }
        }
        v
    };
    let mut told = Vec::new();
    for kept in KEPT {
        for beside in ["", PLAIN_ROW] {
            for before_status in [false, true] {
                let read = |rows: &str| {
                    let mut v = summary_of(kept, rows, true, Group::C);
                    if before_status {
                        v = old(v);
                    }
                    prune_saved_annotsv(&mut v);
                    v
                };
                let with = read(&format!("{HIDDEN_ROW}{beside}"));
                let without = read(beside);
                for (what, a, b) in [
                    ("section", section(&with), section(&without)),
                    (
                        "not_assessed",
                        field(&with, "not_assessed"),
                        field(&without, "not_assessed"),
                    ),
                ] {
                    if dump(a) != dump(b) {
                        told.push(format!(
                            "{kept}, before the status {before_status}, {what}: {} / {}",
                            dump(a),
                            dump(b)
                        ));
                    }
                }
            }
        }
    }
    assert!(told.is_empty(), "{told:#?}");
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
        dump.contains(&format!("{why}: not in the class 4/5 SV count")),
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

/// A read limited to the sample folder (the live site's) takes nothing from
/// a file beside the class 4-5 table that links to another sample: it reads
/// as absent, never as a clean zero. The unlimited read follows the link, as
/// Nextflow stages its inputs.
#[cfg(unix)]
#[test]
fn a_limited_read_takes_no_annotsv_file_of_another_sample() {
    let other = Dir::new("other-sample");
    let table = annotated(&["3", "3"]);
    let status = "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\n\
                  classified\t2\t2\t0\t2\n";
    let versions = "\"OWNGENOME:ANNOTSV\":\n    annotsv: 3.5.8\n";
    // Each folder as (file, its text, whether it is the other sample's).
    let read = |checked: &str, files: &[(&str, &str, bool)]| {
        let d = Dir::new("limited");
        d.put("annotsv/S_sv_class4_5_checked.tsv", checked);
        for (name, body, linked) in files {
            let at = if *linked { &other } else { &d };
            at.put(&format!("annotsv/{name}"), body);
            if *linked {
                let to = d.0.join("annotsv").join(name);
                std::os::unix::fs::symlink(other.0.join("annotsv").join(name), to).unwrap();
            }
            if *name == "S_sv_annotated.tsv" {
                fs::File::options()
                    .write(true)
                    .open(at.0.join("annotsv").join(name))
                    .unwrap()
                    .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(1))
                    .unwrap();
            }
        }
        let input = input(&d, Group::C);
        [post::collect(&input), post::collect_within(&input)]
            .map(|v| field(section(&v.unwrap()), "data").clone())
    };
    let zero = |data: &Value| {
        assert_eq!(field(data, "count"), &Value::Int(0), "{data:?}");
        assert_eq!(field(data, "unavailable"), &Value::Null, "{data:?}");
    };
    let no_zero = |data: &Value, why: &str| {
        assert_eq!(field(data, "count"), &Value::Null, "{data:?}");
        assert!(text(field(data, "unavailable")).contains(why), "{data:?}");
    };
    let vcf = input_vcf(2);
    let no_status = og_summary::collect::group_c::NO_STATUS;
    // The status file.
    let [all, limited] = read(HEADER, &[("S_annotsv_status.tsv", status, true)]);
    zero(&all);
    no_zero(&limited, no_status);
    assert_eq!(field(&limited, "input_svs"), &Value::Null);
    // AnnotSV's input, then its table.
    let versions_yml = ("versions.yml", versions, false);
    let kept = |input: bool, annotated: bool| {
        read(
            HEADER,
            &[
                ("S_annotsv_input.vcf", &vcf, input),
                ("S_sv_annotated.tsv", &table, annotated),
                versions_yml,
            ],
        )
    };
    let [all, limited] = kept(true, false);
    zero(&all);
    no_zero(&limited, no_status);
    let [all, limited] = kept(false, true);
    zero(&all);
    no_zero(&limited, "no table from AnnotSV");
    // Control: both are the sample's own.
    kept(false, false).iter().for_each(zero);
    // The mark of a Nextflow folder, which makes the files' times say nothing.
    let nextflow = |linked: bool| {
        read(
            &two_rows(),
            &[
                ("S_annotsv_input.vcf", &vcf, false),
                ("S_sv_annotated.tsv", &annotated(&["5", "5"]), false),
                ("versions.yml", versions, linked),
            ],
        )
    };
    let [all, limited] = nextflow(true);
    assert_eq!(field(&all, "table_note"), &Value::Null, "{all:?}");
    assert!(
        text(field(&limited, "table_note")).ends_with("may be from an earlier run"),
        "{limited:?}"
    );
    assert_eq!(rows(&limited), 2);
    for data in nextflow(false) {
        assert_eq!(field(&data, "table_note"), &Value::Null, "{data:?}");
    }
}

/// The record of `run-all.sh` that links outside the folder stops a limited
/// read, so it never passes for a folder `run-all.sh` did not write.
#[cfg(unix)]
#[test]
fn a_limited_read_refuses_a_run_status_of_another_sample() {
    let (d, other) = (Dir::new("status-link"), Dir::new("status-other"));
    d.put("annotsv/S_sv_class4_5_checked.tsv", HEADER);
    other.put("run_status.tsv", "step\t05\tok\n");
    fs::create_dir_all(d.0.join("logs")).unwrap();
    std::os::unix::fs::symlink(
        other.0.join("run_status.tsv"),
        d.0.join("logs/run_status.tsv"),
    )
    .unwrap();
    assert!(post::collect(&input(&d, Group::C)).is_ok());
    assert!(post::collect_within(&input(&d, Group::C)).is_err());
}

/// A sample named after a column of AnnotSV's table: its genotypes are not
/// read as the class or the row type.
#[test]
fn a_sample_named_after_an_annotsv_column_keeps_the_classes() {
    for sample in ["ACMG_class", "Annotation_mode", "S"] {
        let mut table =
            format!("AnnotSV_ID\tSV_chrom\tFORMAT\t{sample}\tAnnotation_mode\tACMG_class\n");
        for sv in ["sv0", "sv1"] {
            table.push_str(&format!("{sv}\t1\tGT\t0/1\tfull\t3\n"));
        }
        let (_d, data) = legacy("sample-column", Some(&input_vcf(2)), Some(&table));
        assert_eq!(field(&data, "count"), &Value::Int(0), "{sample}: {data:?}");
        assert_eq!(field(&data, "classified_svs"), &Value::Int(2), "{sample}");
        assert_eq!(field(&data, "unannotated_svs"), &Value::Int(0), "{sample}");
    }
}
