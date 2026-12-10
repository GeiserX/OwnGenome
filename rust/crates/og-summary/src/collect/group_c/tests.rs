//! Group c through `collect`: each section's state, and the post pass
//! (CNVpytor's chrY filter, Locityper's primary calls, the repeat readings).
//! The section readers are checked against the Python collector by the
//! summary-collect parity cases (tests/parity/cases.tsv).

use super::super::{Group, Input, collect};
use super::{GROUP_C, Others};
use crate::testutil::Dir;
use pycompat::json::Value;

fn summary(d: &Dir, declared_sex: Option<&str>) -> Value {
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: declared_sex.map(str::to_owned),
        assets: d.path("assets"),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    collect(&input).unwrap().to_json()
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k).unwrap_or_else(|| panic!("no {k} in {v:?}")),
        Value::Array(a) => &a[k.parse::<usize>().unwrap()],
        _ => panic!("{k} of {v:?}"),
    })
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a text: {v:?}"),
    }
}

const CNVS: &str = "deletion\tchrY:2800001-2900000\t100000\t0.0\t1e-15\t1\t1\t1\t0.05\t0\t9\n\
deletion\tchr2:10000001-10100000\t100000\t0.4\t1e-9\t1\t1\t1\t0.01\t0\t9\n\
deletion\tchr1:122000001-123000000\t1000000\t0.1\t1e-12\t1\t1\t1\t0.2\t0\t9\n";

#[test]
fn chip_nan_depth_is_unreadable() {
    let d = Dir::new("c-chip-nan");
    d.put(
        "S/chip/S_chip.tsv",
        "gene\tprotein_change\tvaf\talt_reads\tdepth\tstatus\tnote\n",
    );
    d.put("S/chip/S_chip_depth.tsv", "gene\tmean_depth\tdetection_limit_vaf\tstatus\nA\t30\t.\tcovered\nB\tnan\t.\tcovered\nC\t40\t.\tcovered\n");
    let v = summary(&d, None);
    let chip = at(&v, &["sections", "chip"]);
    assert_eq!(text(at(chip, &["state"])), "unreadable");
    assert_eq!(at(chip, &["data"]), &Value::Object(Default::default()));
}

#[test]
fn chip_infinity_only_fails_when_the_median_is_nonfinite() {
    let d = Dir::new("c-chip-inf");
    d.put(
        "S/chip/S_chip.tsv",
        "gene\tprotein_change\tvaf\talt_reads\tdepth\tstatus\tnote\n",
    );
    for (depths, median) in [
        (vec!["30", "inf", "40"], Some(40.0)),
        (vec!["30", "-inf", "40"], Some(30.0)),
        (vec!["inf"], None),
        (vec!["-inf"], None),
        (vec!["-inf", "inf"], None),
    ] {
        let mut body = "gene\tmean_depth\tdetection_limit_vaf\tstatus\n".to_owned();
        for (i, value) in depths.iter().enumerate() {
            body.push_str(&format!("G{i}\t{value}\t.\tcovered\n"));
        }
        d.put("S/chip/S_chip_depth.tsv", body);
        let v = summary(&d, None);
        let chip = at(&v, &["sections", "chip"]);
        if let Some(median) = median {
            assert_eq!(text(at(chip, &["state"])), "ok", "{depths:?}");
            assert_eq!(at(chip, &["data", "median_depth"]), &Value::Float(median));
        } else {
            assert_eq!(text(at(chip, &["state"])), "unreadable", "{depths:?}");
            assert_eq!(at(chip, &["data"]), &Value::Object(Default::default()));
        }
    }
}

#[test]
fn every_section_of_group_c_is_written_in_order() {
    let d = Dir::new("c-order");
    let v = summary(&d, None);
    let Value::Object(secs) = at(&v, &["sections"]) else {
        panic!()
    };
    let keys: Vec<&str> = secs.keys().map(String::as_str).collect();
    let want: Vec<&str> = GROUP_C.iter().map(|s| s.key).collect();
    assert_eq!(keys, want);
    assert!(secs.values().all(|s| text(at(s, &["state"])) == "missing"));
}

#[test]
fn cnvpytor_drops_chry_for_a_declared_female_only() {
    let d = Dir::new("c-cnv");
    d.put("S/cnvpytor/S_cnvs.txt", CNVS);
    let female = summary(&d, Some("female"));
    let data = at(&female, &["sections", "cnvpytor", "data"]);
    assert_eq!(at(data, &["significant_filtered"]), &Value::Int(1));
    assert_eq!(at(data, &["dropped", "chry_female"]), &Value::Int(1));
    assert_eq!(at(data, &["dropped", "band"]), &Value::Int(1));
    let male = summary(&d, Some("male"));
    let data = at(&male, &["sections", "cnvpytor", "data"]);
    assert_eq!(at(data, &["significant_filtered"]), &Value::Int(2));
    assert_eq!(at(data, &["declared_sex"]), &Value::Str("male".into()));
}

#[test]
fn locityper_names_the_primary_call_of_each_locus() {
    let d = Dir::new("c-loci");
    d.put(
        "S/hla_t1k/S_hla_genotype.tsv",
        "HLA-DRB1\t2\tDRB1*03:01\t1\t40\tDRB1*07:01\t1\t0\n",
    );
    let head = "locus\tregion\tstatus\tgenotype\thaplotype_1\thaplotype_2\tquality\ttotal_reads\tunexplained_reads\tweighted_distance\twarnings\tfilter\treason\n";
    d.put(
        "S/locityper/S_locityper.tsv",
        format!(
            "{head}HLA-DRB1\tx\tcalled\th\th\th\t1\t1\t1\t1\t\tpass\t\n\
             HLA-DQB1\tx\tcalled\th\th\th\t1\t1\t1\t1\t\tpass\t\n\
             CYP2D6\tx\tcalled\th\th\th\t1\t1\t1\t1\t\tpass\t\n\
             OTHER\tx\tcalled\th\th\th\t1\t1\t1\t1\t\tpass\t\n"
        ),
    );
    let v = summary(&d, None);
    let loci = at(&v, &["sections", "locityper", "data", "loci"]);
    let primary = |i: &str| text(at(loci, &[i, "primary"])).to_owned();
    assert_eq!(
        primary("0"),
        "T1K (step 08): DRB1*03:01/DRB1*07:01 (low confidence)"
    );
    assert_eq!(primary("1"), "T1K (step 08) did not run");
    assert_eq!(
        primary("2"),
        "pypgx (step 32) and Cyrius (step 21) did not run"
    );
    assert_eq!(primary("3"), "no other step calls this locus");
}

#[test]
fn locityper_reads_pypgx_and_cyrius_from_group_b() {
    let mut v = pycompat::json::loads(r#"{"loci": [{"locus": "CYP2D6"}]}"#).unwrap();
    let others = Others {
        pypgx: Some((super::State::Stale, "*1/*4".into())),
        cyrius: Some((super::State::Ok, Some("*1/*2".into()), None)),
        ..Others::default()
    };
    super::optin::locityper_post(&mut v, super::State::Missing, None, &others);
    assert_eq!(
        text(at(&v, &["loci", "0", "primary"])),
        "pypgx (step 32): *1/*4 (stale: from an earlier run); Cyrius (step 21): *1/*2 (not usable: Filter missing)"
    );
}

#[test]
fn a_cftr_5t_with_r117h_reads_the_phase() {
    let d = Dir::new("c-cftr");
    // Invented calls. Keep FORMAT separate from the values, as in the parity generator.
    let vcf = concat!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr7\t1\t.\tT\t<STR11>\t.\tPASS\tVARID=CFTR_TG;REPID=CFTR_TG\t",
        "GT:SO:REPCN:REPCI:ADSP\t",
        "0/1:SPANNING/SPANNING:11/12:11-11/12-12:8/9\n",
        "chr7\t2\t.\tT\t<STR5>\t.\tPASS\tVARID=CFTR_T;REPID=CFTR_T\t",
        "GT:SO:REPCN:REPCI:ADSP\t",
        "0/1:SPANNING/SPANNING:5/7:5-5/7-7:8/9\n",
    );
    d.put("S/expansion_hunter/S_eh.vcf", vcf);
    d.put(
        "S/traits/S_traits.tsv",
        "rsid\tgene\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\n\
rs78655421\tCFTR\tR117H\tG/A\tcalled\tr\ta\tn\tp\n",
    );
    let v = summary(&d, None);
    let cftr = at(&v, &["sections", "expansions", "data", "readings", "0"]);
    assert_eq!(text(at(cftr, &["phase"])), "unknown");
    assert_eq!(text(at(cftr, &["r117h"])), "G/A");
    assert!(text(at(cftr, &["reading"])).contains("phase unknown"));
}

#[test]
fn a_stale_section_says_from_which_run() {
    let d = Dir::new("c-stale");
    d.put(
        "S/logs/run_status.tsv",
        "meta\tstarted_epoch\t4102444800\nstep\t11\tskipped\n",
    );
    d.put(
        "S/vcf/S_roh.txt",
        "RG\tS\tchr2\t10000001\t17000000\t7000000\t9\t9\n",
    );
    let v = summary(&d, None);
    let roh = at(&v, &["sections", "roh"]);
    assert_eq!(text(at(roh, &["state"])), "stale");
    assert!(text(at(roh, &["note"])).contains("step 11 was skipped"));
    assert_eq!(at(roh, &["data", "largest_mb"]), &Value::Float(7.0));
}

/// Every locus of the checkout's `bin/str_intermediate_ranges.tsv` is read
/// (tests/test_str_ranges.py checked the Python reader the same way).
#[test]
fn every_row_of_the_repeat_ranges_table_is_read() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../bin/str_intermediate_ranges.tsv"
    );
    let rows = super::util::bin_rows(path).unwrap();
    let text = std::fs::read_to_string(path).unwrap();
    let loci: Vec<&str> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .skip(1)
        .map(|l| l.split('\t').next().unwrap_or(""))
        .collect();
    let read: Vec<&str> = rows.iter().map(|r| r["locus"].as_str()).collect();
    assert_eq!(read, loci);
    assert!(loci.len() >= 3, "{loci:?}");
}

#[test]
fn clinical_repeat_boundaries_agree_across_stranger_catalogs() {
    let cases = [
        ("FMR1", 44, "", ""),
        ("FMR1", 45, "intermediate", "45–54"),
        ("FMR1", 54, "intermediate", "45–54"),
        ("FMR1", 55, "review", "premutation size range"),
        ("FMR1", 200, "review", "premutation size range"),
        ("FMR1", 201, "action", "full-mutation size range"),
        ("ATXN1", 35, "", ""),
        ("ATXN1", 36, "intermediate", "36–38"),
        ("ATXN1", 38, "intermediate", "mutable normal"),
        ("ATXN1", 39, "uncertain", "CAT interruptions"),
        ("ATXN1", 44, "uncertain", "CAT interruptions"),
        ("ATXN1", 45, "action", "sized allele"),
        // Short reads can miss an expansion here: a usual count is held.
        ("PHOX2B", 20, "not_graded", "short reads can miss"),
        ("PHOX2B", 21, "uncertain", "21–23"),
        ("PHOX2B", 23, "uncertain", "21–23"),
        ("PHOX2B", 24, "review", "24–25"),
        ("PHOX2B", 25, "review", "24–25"),
        ("PHOX2B", 26, "action", "sized allele"),
        ("PABPN1", 10, "", ""),
        ("PABPN1", 11, "review", "11-repeat"),
        ("PABPN1", 12, "action", "sized allele"),
    ];
    for (gene, n, wanted_status, wanted_note) in cases {
        for (normal, pathologic) in match gene {
            "FMR1" => [(55, 200), (44, 201)],
            "ATXN1" => [(35, 40), (35, 39)],
            "PHOX2B" => [(21, 25), (20, 26)],
            _ => [(10, 12), (10, 12)],
        } {
            let raw = if n <= normal {
                "normal"
            } else if n < pathologic {
                "pre_mutation"
            } else {
                "full_mutation"
            };
            let d = Dir::new("repeat-policy");
            d.put(
                "S/expansion_hunter/S_eh_stranger.vcf",
                format!("chr1\t100\t.\tA\t<STR{n}>\t.\tPASS\tREPID={gene};STR_STATUS={raw};STR_NORMAL_MAX={normal};STR_PATHOLOGIC_MIN={pathologic}\tGT:REPCN:REPCI:SO:ADSP\t1/1:{n}/{n}:{n}-{n}/{n}-{n}:SPANNING/SPANNING:8/8\n"),
            );
            let v = summary(&d, None);
            let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
            let Value::Object(fields) = locus else {
                panic!("expected locus object")
            };
            let shown = if wanted_status == "not_graded" {
                ""
            } else {
                raw
            };
            assert_eq!(text(at(locus, &["status"])), shown, "{gene} {n}");
            assert_eq!(
                fields.get("clinical_status").map_or("", text),
                wanted_status,
                "{gene} {n} with catalog status {raw}",
            );
            assert!(
                fields
                    .get("clinical_note")
                    .map_or("", text)
                    .contains(wanted_note),
                "{gene} {n} with catalog status {raw}",
            );
            if gene == "PABPN1" && n == 11 {
                assert!(text(at(locus, &["clinical_note"])).contains("11/11"));
            }
        }
    }
}

#[test]
fn an_atxn1_allele_of_36_to_38_repeats_says_the_cat_pattern_decides() {
    let d = Dir::new("atxn1-36-38");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        // Synthetic repeat counts; listed in ALLOW in scripts/ci/check-personal-data.sh.
        "chr6\t16327633\t.\tA\t<STR30>,<STR37>\t.\tPASS\tREPID=ATXN1;STR_STATUS=normal,pre_mutation;STR_NORMAL_MAX=35;STR_PATHOLOGIC_MIN=39\tGT:REPCN:REPCI:SO:ADSP\t1/2:30/37:30-30/37-37:SPANNING/SPANNING:9/7\n",
    );
    let v = summary(&d, None);
    let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
    assert_eq!(text(at(locus, &["clinical_status"])), "intermediate");
    assert_eq!(
        text(at(locus, &["clinical_allele_status"])),
        "unclassified/intermediate"
    );
    let note = text(at(locus, &["clinical_note"]));
    assert!(note.contains("normal if CAT interruptions"), "{note}");
    assert!(note.contains("does not determine"), "{note}");
    assert!(text(at(locus, &["clinical_citation"])).contains("NBK1184"));
}

#[test]
fn a_sized_repeat_can_need_action_even_when_stranger_records_normal() {
    let d = Dir::new("repeat-policy-unflagged");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        "chr1\t100\t.\tA\t<STR45>\t.\tPASS\tREPID=ATXN1;STR_STATUS=normal;STR_NORMAL_MAX=45;STR_PATHOLOGIC_MIN=50\tGT:REPCN:REPCI:SO:ADSP\t1:45:45-45:SPANNING:8\n",
    );
    let v = summary(&d, None);
    let card = at(&v, &["sections", "expansions", "data"]);
    let locus = at(card, &["loci", "0"]);
    assert_eq!(text(at(locus, &["status"])), "normal");
    assert_eq!(text(at(locus, &["clinical_status"])), "action");
    assert_eq!(
        text(at(card, &["flagged", "0", "clinical_status"])),
        "action"
    );
}

#[test]
fn a_repeat_that_failed_its_filter_is_never_read_as_sized() {
    // Same counts and reads; only ExpansionHunter's FILTER differs.
    for (filter, sizing, in_unsized) in [
        ("PASS", "sized", false),
        ("LowDepth", "low_confidence", true),
        // `.`: no filter was applied, so the call was never passed.
        (".", "low_confidence", true),
    ] {
        let d = Dir::new("repeat-filter-lowdepth");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr19\t45770204\t.\tC\t<STR12>\t.\t{filter}\tREPID=DMPK;STR_STATUS=normal,normal;STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=50\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t1/2:5/12:5-5/12-12:SPANNING/SPANNING:2/2:3/3:0/0\n"),
        );
        let v = summary(&d, None);
        let data = at(&v, &["sections", "expansions", "data"]);
        let locus = at(data, &["loci", "0"]);
        assert_eq!(text(at(locus, &["sizing"])), sizing, "{filter}");
        assert_eq!(text(at(locus, &["repeat_count"])), "5/12", "{filter}");
        let Value::Array(unsized_) = at(data, &["unsized"]) else {
            panic!("no unsized list")
        };
        assert_eq!(
            unsized_.contains(&Value::Str("DMPK".into())),
            in_unsized,
            "{filter}"
        );
        match locus {
            Value::Object(m) if filter == "PASS" => assert!(!m.contains_key("filter")),
            _ => assert_eq!(text(at(locus, &["filter"])), filter),
        }
    }
}

#[test]
fn motif_evidence_without_a_size_grade_is_not_a_stranger_flag() {
    let d = Dir::new("motif-only");
    d.put("S/expansion_hunter/S_eh_catalog.json",
        r#"[{"LocusId":"RAI1","NoThresholds":"no benign maximum","MotifOnly":true,"Evidence":["Limited"]}]"#);
    // Synthetic motif-only repeat counts, listed in ALLOW in scripts/ci/check-personal-data.sh.
    d.put("S/expansion_hunter/S_eh_stranger.vcf",
        "chr17\t17808359\t.\tA\t<STR40>\t.\tPASS\tREPID=RAI1;VARID=RAI1\tGT:REPCN:REPCI:SO:ADSP\t0/1:20/40:20-20/40-40:SPANNING/SPANNING:8/8\n");
    d.put(
        "S/expansion_hunter/S_str_motifs.tsv",
        "locus\tverdict\tnote\nRAI1\tpathogenic_motif\tTTTCA in five reads\n",
    );
    let v = summary(&d, None);
    let card = at(&v, &["sections", "expansions", "data"]);
    let locus = at(card, &["loci", "0"]);
    assert_eq!(text(at(locus, &["not_graded"])), "no benign maximum");
    assert_eq!(text(at(locus, &["motif", "verdict"])), "pathogenic_motif");
    assert_eq!(at(card, &["flagged"]), &Value::Array(vec![]));
}

#[test]
fn a_weak_strchive_link_makes_a_full_mutation_uncertain() {
    // og str catalog keeps the thresholds of a Limited or Provisional link
    // and names the tier; a Definitive locus carries no Evidence field.
    let catalog = r#"[
        {"LocusId": "TBX1", "NormalMax": 15, "PathologicMin": 25, "Evidence": ["Limited"], "Source": "STRchive", "SourceId": "TOF_TBX1"},
        {"LocusId": "EP400", "NormalMax": 39, "PathologicMin": 71, "Evidence": ["Provisional"], "Source": "STRchive", "SourceId": "SCA_EP400"},
        {"LocusId": "HTT", "NormalMax": 26, "PathologicMin": 36, "Source": "STRchive", "SourceId": "HD_HTT"}
    ]"#;
    // Synthetic repeat counts generated below, listed in ALLOW in scripts/ci/check-personal-data.sh.
    let row = |locus: &str, source: &str, n: u32, status: &str, normal: u32, path: u32| {
        format!(
            "chr1\t100\t.\tA\t<STR{n}>\t.\tPASS\tREPID={locus};STR_STATUS={status};STR_NORMAL_MAX={normal};STR_PATHOLOGIC_MIN={path};Source=STRchive;SourceId={source}\tGT:REPCN:REPCI:SO:ADSP\t0/1:12/{n}:12-12/{n}-{n}:SPANNING/SPANNING:8/8\n"
        )
    };
    let d = Dir::new("repeat-weak-link");
    d.put("S/expansion_hunter/S_eh_catalog.json", catalog);
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        [
            row("TBX1", "TOF_TBX1", 25, "full_mutation", 15, 25),
            row("EP400", "SCA_EP400", 80, "full_mutation", 39, 71),
            row("HTT", "HD_HTT", 45, "full_mutation", 26, 36),
            row("TBX1", "TOF_TBX1", 14, "normal", 15, 25),
        ]
        .concat(),
    );
    let v = summary(&d, None);
    let card = at(&v, &["sections", "expansions", "data"]);
    let Value::Array(loci) = at(card, &["loci"]) else {
        panic!("expected loci")
    };
    let field = |i: usize, k: &str| match &loci[i] {
        Value::Object(m) => m.get(k).map_or("", text),
        _ => panic!("expected locus object"),
    };
    // Sorted: HTT first, then EP400, TBX1 (25), TBX1 (14).
    assert_eq!(field(0, "locus"), "HTT");
    assert_eq!(field(0, "clinical_status"), "");
    assert_eq!(field(1, "locus"), "EP400");
    assert_eq!(field(1, "clinical_status"), "uncertain");
    assert!(field(1, "clinical_note").contains("Provisional"));
    for i in [2, 3] {
        assert_eq!(field(i, "locus"), "TBX1");
    }
    let (full, normal) = if field(2, "status") == "full_mutation" {
        (2, 3)
    } else {
        (3, 2)
    };
    assert_eq!(field(full, "status"), "full_mutation");
    assert_eq!(field(full, "clinical_status"), "uncertain");
    assert!(field(full, "clinical_note").contains("as Limited"));
    assert!(field(full, "clinical_note").contains("not an established diagnosis"));
    assert_eq!(field(normal, "clinical_status"), "");
}

#[test]
fn prnp_grade_requires_evidence_for_additional_octapeptides() {
    for (n, ci, filter, support, spanning, in_repeat, motif, expected) in [
        (
            3,
            "3-3",
            "PASS",
            "SPANNING",
            8,
            0,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "",
        ),
        (
            4,
            "4-4",
            "PASS",
            "SPANNING",
            8,
            0,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "",
        ),
        (
            5,
            "5-5",
            "PASS",
            "SPANNING",
            8,
            0,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
        (
            8,
            "8-8",
            "PASS",
            "SPANNING",
            8,
            0,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
        (
            9,
            "9-11",
            "PASS",
            "INREPEAT",
            0,
            8,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "action",
        ),
        (
            9,
            "8-11",
            "PASS",
            "INREPEAT",
            0,
            8,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
        (
            9,
            "9-11",
            "PASS",
            "INREPEAT",
            0,
            1,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
        (
            9,
            "9-11",
            "LowDepth",
            "INREPEAT",
            0,
            8,
            "CCTCATGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
        (
            9,
            "9-11",
            "PASS",
            "INREPEAT",
            0,
            8,
            "CCTCAGGGCGGTGGTGGCTGGGGGCAG",
            "uncertain",
        ),
    ] {
        let d = Dir::new("repeat-policy-prnp");
        let raw = if n <= 4 { "normal" } else { "full_mutation" };
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr20\t4699397\t.\tA\t<STR{n}>\t.\t{filter}\tEND=4699493;REF=4;RU={motif};VARID=PRNP;REPID=PRNP;STR_STATUS={raw};STR_PATHOLOGIC_MIN=5\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t0/1:4/{n}:4-4/{ci}:SPANNING/{support}:8/{spanning}:0/0:0/{in_repeat}\n"),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        let Value::Object(fields) = locus else {
            panic!("{locus:?}");
        };
        assert_eq!(text(at(locus, &["status"])), raw);
        assert_eq!(text(at(locus, &["repeat_count"])), format!("4/{n}"));
        assert_eq!(
            fields.get("clinical_status").map_or("", text),
            expected,
            "{n}: {locus:?}"
        );
        if expected == "action" {
            assert!(text(at(locus, &["clinical_note"])).contains("five additional octapeptides"));
        } else if (5..=8).contains(&n) {
            assert!(
                text(at(locus, &["clinical_note"])).contains("one to four additional octapeptides")
            );
        }
    }
}

#[test]
fn zfhx3_reports_disease_associated_short_read_sizes_and_sizing_uncertainty() {
    for (n, ci, raw, expected, note) in [
        (
            41,
            "41-41",
            "pre_mutation",
            "intermediate",
            "intermediate ZFHX3",
        ),
        (
            42,
            "42-42",
            "pre_mutation",
            "review",
            "reported in people with SCA4",
        ),
        (
            45,
            "45-45",
            "pre_mutation",
            "review",
            "reported in people with SCA4",
        ),
        (
            46,
            "46-46",
            "full_mutation",
            "action",
            "reported in people with SCA4",
        ),
        (
            44,
            "40-49",
            "pre_mutation",
            "uncertain",
            "overlaps sizes reported in people with SCA4",
        ),
    ] {
        let d = Dir::new("repeat-policy-zfhx3");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr16\t72787694\t.\tG\t<STR{n}>\t.\tPASS\tEND=72787758;RU=CCG;REPID=ZFHX3;VARID=ZFHX3;STR_STATUS={raw};STR_PATHOLOGIC_MIN=46\tGT:REPCN:REPCI:SO:ADSP\t0/1:21/{n}:21-21/{ci}:SPANNING/SPANNING:8/8\n"),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        assert_eq!(text(at(locus, &["status"])), raw);
        assert_eq!(text(at(locus, &["clinical_status"])), expected, "{locus:?}");
        assert!(
            text(at(locus, &["clinical_note"])).contains(note),
            "{locus:?}"
        );
    }
}

#[test]
fn taf1_reference_repeat_is_observational_with_or_without_a_legacy_flag() {
    for (leaf, info) in [
        ("S_eh.vcf", "VARID=TAF1;REPID=TAF1"),
        (
            "S_eh_stranger.vcf",
            "VARID=TAF1;REPID=TAF1;STR_STATUS=full_mutation;Disease=XDP",
        ),
    ] {
        let d = Dir::new("repeat-policy-taf1");
        d.put(
            &format!("S/expansion_hunter/{leaf}"),
            format!("chrX\t71453054\t.\tG\t<STR40>\t.\tPASS\tEND=71453131;RU=AGAGGG;{info}\tGT:REPCN:REPCI:SO:ADSP\t1:40:40-40:SPANNING:8\n"),
        );
        let v = summary(&d, None);
        let data = at(&v, &["sections", "expansions", "data"]);
        let locus = at(data, &["loci", "0"]);
        assert_eq!(text(at(locus, &["repeat_count"])), "40");
        assert_eq!(text(at(locus, &["clinical_status"])), "not_graded");
        assert!(text(at(locus, &["clinical_note"])).contains("outside the disease-associated"));
        if leaf == "S_eh_stranger.vcf" {
            assert_eq!(at(data, &["flagged"]), &Value::Array(Vec::new()));
        }
    }
}

#[test]
fn lrp12_uses_the_published_expansion_range_with_sizing_evidence() {
    for (n, interval, filter, so, clinical) in [
        (45, "45-45", "PASS", "SPANNING", ""),
        (46, "46-46", "PASS", "SPANNING", "uncertain"),
        (49, "49-49", "PASS", "SPANNING", "uncertain"),
        (50, "50-50", "PASS", "SPANNING", "action"),
        (58, "58-60", "PASS", "SPANNING", "action"),
        (65, "58-72", "PASS", "INREPEAT", "action"),
        (84, "83-85", "PASS", "SPANNING", "action"),
        (85, "84-86", "PASS", "SPANNING", "action"),
        (50, "49-51", "PASS", "SPANNING", "uncertain"),
        (65, "58-72", "PASS", "FLANKING", "uncertain"),
        (65, "58-72", "LowDepth", "SPANNING", "uncertain"),
        (65, "49-72", "PASS", "INREPEAT", "uncertain"),
    ] {
        let adsp = 8 * u8::from(so == "SPANNING");
        let adir = 12 * u8::from(so == "INREPEAT");
        let raw = match n {
            ..=45 => "normal",
            46..=84 => "pre_mutation",
            _ => "full_mutation",
        };
        let d = Dir::new("repeat-policy-lrp12");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr1\t100\t.\tA\t<STR{n}>\t.\t{filter}\tREPID=LRP12;STR_STATUS={raw};STR_NORMAL_MAX=45;STR_PATHOLOGIC_MIN=85;Source=STRchive;SourceId=OPDM1_LRP12\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t0/1:20/{n}:20-20/{interval}:SPANNING/{so}:8/{adsp}:0/0:0/{adir}\n"),
        );
        let v = summary(&d, None);
        let data = at(&v, &["sections", "expansions", "data"]);
        let locus = at(data, &["loci", "0"]);
        // A usual count is held: short reads can miss an expansion here.
        let held = clinical.is_empty();
        assert_eq!(text(at(locus, &["status"])), if held { "" } else { raw });
        assert_eq!(
            text(at(locus, &["pathologic_min"])),
            if held { "" } else { "85" }
        );
        if n == 84 {
            assert_eq!(text(at(locus, &["allele_sizing"])), "sized/sized");
        }
        if clinical.is_empty() {
            assert_eq!(text(at(locus, &["clinical_status"])), "not_graded");
            assert!(text(at(data, &["short_read_not_assessed"])).contains("LRP12"));
        } else {
            let flagged = at(data, &["flagged", "0"]);
            for row in [locus, flagged] {
                assert_eq!(
                    text(at(row, &["clinical_status"])),
                    clinical,
                    "{n}, {interval}, {so}, {filter}"
                );
                let note = text(at(row, &["clinical_note"]));
                if clinical == "action" {
                    assert!(note.contains("LRP12-related neuromuscular disease"));
                    if so == "INREPEAT" {
                        assert!(note.contains("In-repeat reads support at least 58 repeats."));
                    }
                } else if n < 50 {
                    assert!(note.contains("46–49"));
                } else {
                    assert!(note.contains("does not resolve"));
                }
                let citation = text(at(row, &["clinical_citation"]));
                assert!(citation.contains("39013564") && citation.contains("42788121"));
            }
        }
    }
}

#[test]
fn clinical_repeat_policy_keeps_supported_larger_allele_lower_bounds() {
    for (gene, smaller, larger, interval, quality, status, alleles, note) in [
        (
            "ATXN1",
            41,
            60,
            "50-80",
            "PASS",
            "action",
            "uncertain/action",
            "In-repeat reads support at least 50 repeats.",
        ),
        (
            "FMR1",
            55,
            230,
            "201-280",
            "PASS",
            "action",
            "review/action",
            "In-repeat reads support at least 201 repeats.",
        ),
        (
            "FMR1",
            55,
            230,
            "200-280",
            "PASS",
            "review",
            "review/uncertain",
            "does not resolve a clinical size range",
        ),
        (
            "FMR1",
            55,
            230,
            "201-280",
            "LowDepth",
            "uncertain",
            "uncertain/uncertain",
            "does not resolve a clinical size range",
        ),
    ] {
        let d = Dir::new("repeat-policy-larger-allele");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr1\t100\t.\tA\t<STR{larger}>\t.\t{quality}\tREPID={gene};STR_STATUS=full_mutation\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t0/1:{smaller}/{larger}:{smaller}-{smaller}/{interval}:SPANNING/INREPEAT:8/0:0/0:0/20\n"),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        assert_eq!(text(at(locus, &["status"])), "full_mutation");
        assert_eq!(text(at(locus, &["clinical_status"])), status);
        assert_eq!(text(at(locus, &["clinical_allele_status"])), alleles);
        assert!(text(at(locus, &["clinical_note"])).contains(note));
    }
}

#[test]
fn weak_higher_range_str_evidence_is_uncertain() {
    for (quality, interval) in [("LowDepth", "26-26"), ("PASS", "20-30")] {
        let d = Dir::new("repeat-policy-weak-higher");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr1\t100\t.\tA\t<STR26>\t.\t{quality}\tREPID=PHOX2B;STR_STATUS=full_mutation\tGT:REPCN:REPCI:SO:ADSP\t1:26:{interval}:SPANNING:8\n"),
        );
        let v = summary(&d, None);
        let card = at(&v, &["sections", "expansions", "data"]);
        let locus = at(card, &["loci", "0"]);
        assert_eq!(text(at(locus, &["clinical_status"])), "uncertain");
        assert_eq!(
            text(at(card, &["flagged", "0", "clinical_status"])),
            "uncertain"
        );
    }
}

#[test]
fn clinical_repeat_policy_preserves_unresolved_size_and_excludes_old_refuted_grade() {
    let d = Dir::new("repeat-policy-unresolved");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        concat!(
            "chr1\t100\t.\tA\t<STR60>\t.\tPASS\tREPID=DMD;STR_STATUS=full_mutation;Source=STRchive;SourceId=DMD_DMD",
            "\tGT:REPCN:REPCI:SO:ADSP\t1:60:60-60:SPANNING:8\nchr1\t200\t.\tA\t<STR55>\t.\tPASS\tREPID=FMR1;STR_STATUS=normal;STR_PATHOLOGIC_MIN=200\tGT:REPCN:REPCI:SO:ADSP\t1:55:54-56:SPANNING:8\n",
        ),
    );
    let v = summary(&d, None);
    let data = at(&v, &["sections", "expansions", "data"]);
    let dmd = at(data, &["loci", "1"]);
    assert_eq!(text(at(dmd, &["status"])), "full_mutation");
    assert_eq!(text(at(dmd, &["clinical_status"])), "not_graded");
    assert_eq!(text(at(dmd, &["repeat_count"])), "60");
    assert_eq!(text(at(data, &["flagged", "0", "locus"])), "FMR1");
    assert_eq!(
        text(at(data, &["flagged", "0", "clinical_status"])),
        "uncertain"
    );
    assert!(text(at(data, &["not_graded", "DMD"])).contains("refuted"));
    assert_eq!(at(data, &["withheld_by_source"]), &Value::Bool(true));
}

#[test]
fn a_fragment_capped_fmr1_or_c9orf72_estimate_says_a_larger_expansion_cannot_be_excluded() {
    // A female FMR1 full-mutation carrier on a catalog where FMR1 is a plain
    // Repeat: the expanded allele stops near the fragment length (in-repeat
    // reads only), in the premutation range.
    const FMR1: &str = concat!(
        "chrX\t147912049\t.\tC\t<STR30>,<STR150>\t.\tPASS\tREPID=FMR1;STR_STATUS=normal,pre_mutation",
        "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
        "1/2:30/150:30-30/140-160:SPANNING/INREPEAT:12/0:4/0:0/30\n",
    );
    const CALL: &str = ":SPANNING/INREPEAT:12/0:4/0:0/30\n";
    const C9: &str = concat!(
        "chr9\t27573484\t.\tC\t<STR6>,<STR55>\t.\tPASS\tREPID=C9ORF72;STR_STATUS=normal,full_mutation",
        "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
        "1/2:6/55:6-6/50-60:SPANNING/INREPEAT:12/0:4/0:0/30\n",
    );
    const PLAIN: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "Repeat"},
        {"LocusId": "C9ORF72", "LocusStructure": "(CCCCGG)*", "ReferenceRegion": "chr9:27573484-27573546", "VariantType": "Repeat"}]"#;
    const RARE: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]},
        {"LocusId": "C9ORF72", "LocusStructure": "(CCCCGG)*", "ReferenceRegion": "chr9:27573484-27573546", "VariantType": "RareRepeat", "OfftargetRegions": ["chr2:1-100"]}]"#;
    let limit = "a larger expansion cannot be excluded";
    // The pipeline measures no fragment length: no estimate is called a
    // lower bound, at the cap or away from it.
    let unproven = "lower bound";
    for (catalog, capped) in [(Some(PLAIN), true), (Some(RARE), false), (None, false)] {
        let d = Dir::new("repeat-fragment-capped");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("{FMR1}{C9}"),
        );
        if let Some(cat) = catalog {
            d.put("S/expansion_hunter/S_eh_catalog.json", cat);
        }
        let v = summary(&d, None);
        let data = at(&v, &["sections", "expansions", "data"]);
        for (i, locus) in ["FMR1", "C9ORF72"].iter().enumerate() {
            let row = at(data, &["loci", &i.to_string()]);
            assert_eq!(text(at(row, &["locus"])), *locus);
            assert_eq!(text(at(row, &["clinical_status"])), "uncertain");
            let note = text(at(row, &["clinical_note"]));
            assert_eq!(
                note.contains(limit),
                capped,
                "{locus} with catalog {catalog:?}"
            );
            assert!(!note.contains(unproven), "{note}");
            if *locus == "C9ORF72" {
                assert!(!note.contains("premutation") && !note.contains("full mutation"));
            }
            let flagged = at(data, &["flagged", &i.to_string()]);
            assert_eq!(text(at(flagged, &["clinical_note"])), note);
        }
    }

    // A flanking-only estimate far below the cap (40 CGG): nothing shows it
    // is capped, but no read spanned it, so the same note, still no lower
    // bound.
    let d = Dir::new("repeat-fragment-flanking");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        concat!(
            "chrX\t147912049\t.\tC\t<STR30>,<STR40>\t.\tPASS\tREPID=FMR1;STR_STATUS=normal,normal",
            "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
            "1/2:30/40:30-30/35-45:SPANNING/FLANKING:12/0:0/9:0/0\n",
        ),
    );
    d.put("S/expansion_hunter/S_eh_catalog.json", PLAIN);
    let v = summary(&d, None);
    let row = at(&v, &["sections", "expansions", "data", "loci", "0"]);
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains(limit), "{note}");
    assert!(!note.contains(unproven), "{note}");

    // An in-repeat allele with too few in-repeat reads is low confidence, and
    // the cap of the catalog still stands.
    let (many, few) = (":0/30\n", ":0/1\n");
    for (catalog, capped) in [(PLAIN, true), (RARE, false)] {
        let d = Dir::new("repeat-fragment-few-in-repeat");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            FMR1.replace(many, few),
        );
        d.put("S/expansion_hunter/S_eh_catalog.json", catalog);
        let v = summary(&d, None);
        let row = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        assert_eq!(text(at(row, &["clinical_status"])), "uncertain");
        let note = text(at(row, &["clinical_note"]));
        assert_eq!(note.contains(limit), capped, "{note}");
    }

    // One read spans the in-repeat allele: the cap stands, but the note does
    // not say that none did. Without a count it does not say so either.
    let one = ":SPANNING/INREPEAT:12/1:4/0:0/30\n";
    let uncounted = ":SPANNING/INREPEAT:.:4/0:0/30\n";
    let (none_did, not_sized) = ("No read spanned", "from reads that span it");
    for (stranger, call, says, not) in [
        (true, FMR1.to_owned(), none_did, not_sized),
        (true, FMR1.replace(CALL, one), not_sized, none_did),
        (true, FMR1.replace(CALL, uncounted), not_sized, none_did),
        (false, FMR1.replace(CALL, one), not_sized, none_did),
    ] {
        let d = Dir::new("repeat-fragment-one-spanning");
        if stranger {
            d.put("S/expansion_hunter/S_eh_stranger.vcf", &call);
        } else {
            let raw = call.replace(";STR_STATUS=normal,pre_mutation", "");
            d.put("S/expansion_hunter/S_eh.vcf", raw);
        }
        d.put("S/expansion_hunter/S_eh_catalog.json", PLAIN);
        let v = summary(&d, None);
        let row = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        let note = text(at(row, &["clinical_note"]));
        assert!(
            note.contains(limit) && note.contains(says),
            "{call}: {note}"
        );
        assert!(!note.contains(not), "{call}: {note}");
    }

    // Without Stranger (step 9b) the raw rows grade nothing, but carry the
    // same note on a plain catalog, and none on a RareRepeat one or none.
    let raw = FMR1.replace(";STR_STATUS=normal,pre_mutation", "")
        + &C9.replace(";STR_STATUS=normal,full_mutation", "");
    for (catalog, capped) in [(Some(PLAIN), true), (Some(RARE), false), (None, false)] {
        let d = Dir::new("repeat-fragment-capped-eh-only");
        d.put("S/expansion_hunter/S_eh.vcf", &raw);
        if let Some(cat) = catalog {
            d.put("S/expansion_hunter/S_eh_catalog.json", cat);
        }
        let v = summary(&d, None);
        let data = at(&v, &["sections", "expansions", "data"]);
        assert_eq!(at(data, &["stranger"]), &Value::Bool(false));
        for (i, locus) in ["FMR1", "C9ORF72"].iter().enumerate() {
            let row = at(data, &["loci", &i.to_string()]);
            assert_eq!(text(at(row, &["locus"])), *locus);
            let field = |k: &str| match row {
                Value::Object(m) => m.get(k).map_or("", text),
                _ => panic!("not a row: {row:?}"),
            };
            assert_eq!(field("clinical_status"), "");
            let note = field("clinical_note");
            assert_eq!(
                note.contains(limit),
                capped,
                "{locus} with catalog {catalog:?}"
            );
            assert!(!note.contains(unproven), "{note}");
            if *locus == "C9ORF72" {
                assert!(!note.contains("premutation") && !note.contains("full mutation"));
            }
        }
    }

    // Reads that span both alleles were not capped: no caveat.
    let d = Dir::new("repeat-fragment-spanned");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        concat!(
            "chrX\t147912049\t.\tC\t<STR30>,<STR60>\t.\tPASS\tREPID=FMR1;STR_STATUS=normal,pre_mutation",
            "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
            "1/2:30/60:30-30/60-60:SPANNING/SPANNING:12/8:0/0:0/0\n",
        ),
    );
    d.put("S/expansion_hunter/S_eh_catalog.json", PLAIN);
    let v = summary(&d, None);
    let row = at(&v, &["sections", "expansions", "data", "loci", "0"]);
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    assert!(!text(at(row, &["clinical_note"])).contains(limit));
}

#[test]
fn cbl_fragile_site_expansion_is_a_review_for_children_not_an_action() {
    for (so, n, raw, wanted, note) in [
        (
            "SPANNING",
            120,
            "full_mutation",
            "review",
            "new 11q deletion in a child",
        ),
        ("INREPEAT", 120, "full_mutation", "uncertain", "FRA11B"),
        ("SPANNING", 60, "normal", "", ""),
    ] {
        let d = Dir::new("repeat-cbl");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!(
                "chr11\t119206289\t.\tC\t<STR{n}>\t.\tPASS\tREPID=CBL;STR_STATUS={raw};STR_NORMAL_MAX=79;STR_PATHOLOGIC_MIN=101\tGT:REPCN:REPCI:SO:ADSP\t0/1:20/{n}:20-20/{n}-{n}:SPANNING/{so}:8/8\n"
            ),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        let Value::Object(fields) = locus else {
            panic!("expected locus object")
        };
        assert_eq!(text(at(locus, &["status"])), raw, "{so} {n}");
        assert_eq!(
            fields.get("clinical_status").map_or("", text),
            wanted,
            "{so} {n}"
        );
        let said = fields.get("clinical_note").map_or("", text);
        assert!(said.contains(note), "{so} {n}: {said}");
        if !wanted.is_empty() {
            assert!(said.contains("does not cause Jacobsen syndrome in the person"));
        }
    }
}

#[test]
fn bundled_catalog_repeat_keeps_its_stranger_grade() {
    // Stranger's bundled GRCh38 catalog grades DIP2B, and its records carry
    // no STRchive source, so the collector keeps the flag.
    let d = Dir::new("repeat-policy-bundled-dip2b");
    d.put(
        "S/expansion_hunter/S_eh_stranger.vcf",
        "chr1\t100\t.\tA\t<STR30>\t.\tPASS\tREPID=DIP2B;STR_STATUS=pre_mutation\tGT:REPCN:REPCI:SO:ADSP\t1:30:30-30:SPANNING:8\n",
    );
    let v = summary(&d, None);
    let data = at(&v, &["sections", "expansions", "data"]);
    assert_eq!(text(at(data, &["flagged", "0", "locus"])), "DIP2B");
    assert_eq!(text(at(data, &["flagged", "0", "status"])), "pre_mutation");
    assert_eq!(at(data, &["withheld_by_source"]), &Value::Bool(true));

    // Without Stranger's copy the section still says the collector decides,
    // so the reports do not withhold an ungraded row by name.
    let d = Dir::new("repeat-policy-no-stranger");
    d.put(
        "S/expansion_hunter/S_eh.vcf",
        "chr1\t100\t.\tA\t<STR30>\t.\tPASS\tREPID=DIP2B\tGT:REPCN:REPCI:SO:ADSP\t1:30:30-30:SPANNING:8\n",
    );
    let v = summary(&d, None);
    let data = at(&v, &["sections", "expansions", "data"]);
    assert_eq!(at(data, &["stranger"]), &Value::Bool(false));
    assert_eq!(at(data, &["withheld_by_source"]), &Value::Bool(true));
}

// i411-roh-scope: ST rows describe assessed chromosomes, including ones
// with no long run. A run list alone cannot establish whole-genome scope.
fn roh_scope_summary(sites: &[u8], runs: &str) -> Value {
    let d = Dir::new("i411-roh-scope");
    let mut body = String::new();
    for c in sites {
        body.push_str(&format!("ST\tS\tchr{c}\t40000000\t0\t60\n"));
    }
    body.push_str(runs);
    d.put("S/roh/S_roh.txt", body);
    at(&summary(&d, None), &["sections", "roh", "data"]).clone()
}

#[test]
fn roh_scope_chr20_uses_its_own_unmasked_denominator() {
    let r = roh_scope_summary(&[20], "RG\tS\tchr20\t1000001\t22000000\t21000000\n");
    assert_eq!(at(&r, &["f_roh"]), &Value::Float(0.3515));
    assert_eq!(at(&r, &["relationship"]), &Value::Null);
    assert_eq!(at(&r, &["upd_flag"]), &Value::Null);
    assert_eq!(at(&r, &["scope", "unmasked_bp"]), &Value::Int(59_744_167));
    assert_eq!(
        at(&r, &["scope", "autosomes"]),
        &Value::Array(vec![Value::Str("chr20".into())])
    );
}

#[test]
fn roh_scope_counts_sites_without_runs_and_keeps_partial_labels_empty() {
    let r = roh_scope_summary(
        &[22, 20, 20],
        "RG\tS\tchr20\t1000001\t9000000\t8000000\nRG\tS\tchr22\t20000001\t28000000\t8000000\n",
    );
    assert_eq!(at(&r, &["f_roh"]), &Value::Float(0.1717));
    assert_eq!(at(&r, &["relationship"]), &Value::Null);
    assert_eq!(at(&r, &["scope", "unmasked_bp"]), &Value::Int(93_162_635));
    let mixed = roh_scope_summary(&[20, 22], "RG\tS\tchr20\t1000001\t9000000\t8000000\n");
    assert_eq!(at(&mixed, &["f_roh"]), &Value::Float(0.0859));
    assert_eq!(
        at(&mixed, &["scope", "unmasked_bp"]),
        &Value::Int(93_162_635)
    );
    let no_runs = roh_scope_summary(&[20], "");
    assert_eq!(at(&no_runs, &["f_roh"]), &Value::Float(0.0));
    assert_eq!(at(&no_runs, &["relationship"]), &Value::Null);
    // Value::Float(-0.0) == Value::Float(0.0), so check the sign apart: a
    // sample with no long run must read 0.0, never -0.0, in both reports.
    for key in ["f_roh", "long_mb"] {
        assert!(
            matches!(at(&no_runs, &[key]), Value::Float(f) if f.is_sign_positive()),
            "{key} must be +0.0 without long runs, got {:?}",
            at(&no_runs, &[key])
        );
    }
}

#[test]
fn roh_scope_sparse_all_autosomes_keep_the_whole_genome_band() {
    let sites: Vec<u8> = (1..=22).collect();
    let r = roh_scope_summary(&sites, "RG\tS\tchr2\t10000001\t18000000\t8000000\n");
    assert_eq!(at(&r, &["f_roh"]), &Value::Float(0.003));
    assert_eq!(
        at(&r, &["relationship"]),
        &Value::Str(
            "below the second-cousin range (F < 1/128); does not exclude distantly related parents"
                .into()
        )
    );
    assert_eq!(
        at(&r, &["scope", "unmasked_bp"]),
        &Value::Int(2_658_001_522)
    );
    assert_eq!(at(&r, &["scope", "partial"]), &Value::Bool(false));
}

#[test]
fn roh_two_10mb_runs_under_1_128_do_not_read_as_unrelated_parents() {
    // Two 10 Mb runs on different autosomes: F_ROH 0.0075, under 1/128,
    // and no one-chromosome flag. A child of second cousins can read this.
    let sites: Vec<u8> = (1..=22).collect();
    let r = roh_scope_summary(
        &sites,
        "RG\tS\tchr2\t10000001\t20000000\t10000000\nRG\tS\tchr5\t10000001\t20000000\t10000000\n",
    );
    assert_eq!(at(&r, &["f_roh"]), &Value::Float(0.0075));
    assert_eq!(at(&r, &["largest_mb"]), &Value::Float(10.0));
    assert_eq!(at(&r, &["upd_flag"]), &Value::Null);
    let band = at(&r, &["relationship"]);
    assert!(
        matches!(band, Value::Str(b) if !b.contains("no sign") && b.contains("does not exclude")),
        "{band:?}"
    );
}

#[test]
fn roh_scope_a_segment_only_file_never_establishes_scope() {
    let r = roh_scope_summary(&[], "RG\tS\tchr20\t1000001\t22000000\t21000000\n");
    assert_eq!(at(&r, &["f_roh"]), &Value::Float(0.3515));
    assert_eq!(at(&r, &["relationship"]), &Value::Null);
    assert_eq!(at(&r, &["upd_flag"]), &Value::Null);
    assert_eq!(
        at(&r, &["scope", "source"]),
        &Value::Str("segments_only".into())
    );
    let empty = roh_scope_summary(&[], "# empty\n");
    assert_eq!(at(&empty, &["f_roh"]), &Value::Null);
}

#[test]
fn roh_scope_upd_is_a_region_hint_without_syndrome_names() {
    let sites: Vec<u8> = (1..=22).collect();
    // Distal chr15 and chr11 runs do not establish the imprinted locus's
    // parental origin, but mixed iso/heterodisomy can involve that locus.
    for (chrom, start, end, length, region) in [
        (
            15,
            40000001,
            101991189,
            61991189,
            "15q11-q13 (SNRPN, UBE3A)",
        ),
        (
            11,
            60000001,
            100000000,
            40000000,
            "11p15 (H19/IGF2, KCNQ1OT1)",
        ),
        (20, 1000001, 22000000, 21000000, "20q13.32 (GNAS)"),
    ] {
        let r = roh_scope_summary(
            &sites,
            &format!("RG\tS\tchr{chrom}\t{start}\t{end}\t{length}\n"),
        );
        let u = at(&r, &["upd_flag"]);
        assert_eq!(
            at(u, &["imprinted", "0", "region"]),
            &Value::Str(region.into())
        );
        assert_eq!(
            at(u, &["imprinted", "0", "maternal_upd"]),
            &Value::Str("-".into())
        );
        assert_eq!(
            at(u, &["imprinted", "0", "paternal_upd"]),
            &Value::Str("-".into())
        );
        let note = text(at(u, &["note"]));
        assert!(note.contains("deletion") && note.contains("acquired") && note.contains("parent"));
        assert_eq!(at(&r, &["relationship"]), &Value::Null);
    }
}

#[test]
fn cnvpytor_ignores_nan_evalue_calls() {
    let d = Dir::new("c-cnv-nan");
    d.put(
        "S/cnvpytor/S_cnvs.txt",
        "deletion\tchr1:1000000-2000000\t1000000\t0.5\tnan\t1e-5\t0.1\t0.2\t0.0\t0.0\n\
         duplication\tchr2:5000000-6000000\t1000000\t1.5\t1e-5\t1e-5\t0.1\t0.2\t0.0\t0.0\n",
    );
    let out = summary(&d, None);
    let data = at(&out, &["sections", "cnvpytor", "data"]);
    assert_eq!(at(data, &["total"]), &Value::Int(2));
    assert_eq!(at(data, &["significant"]), &Value::Int(1));
    assert_eq!(at(data, &["significant_filtered"]), &Value::Int(1));
}

/// One PABPN1 (GCN)11 allele beside a sized normal allele stays in `review`
/// with cautious wording: GeneReviews NBK1126 (Table 3; Richard et al. 2017)
/// lists affected 10/11 heterozygotes alongside the polymorphic, recessive,
/// and modifier roles (Brais et al. 1998, doi:10.1038/ng0298-164).
#[test]
fn one_pabpn1_gcn11_allele_beside_a_normal_allele_stays_in_review() {
    for (gt, counts, ci, support, wanted, single_note) in [
        (
            "0/1",
            "10/11",
            "10-10/11-11",
            "SPANNING/SPANNING",
            "review",
            true,
        ),
        (
            "0/1",
            "11/10",
            "11-11/10-10",
            "SPANNING/SPANNING",
            "review",
            true,
        ),
        (
            "1/1",
            "11/11",
            "11-11/11-11",
            "SPANNING/SPANNING",
            "review",
            false,
        ),
        (
            "1/2",
            "11/13",
            "11-11/13-13",
            "SPANNING/SPANNING",
            "action",
            false,
        ),
        // The normal-looking allele must be sized with its whole interval
        // at 10 or less to get the single-(GCN)11 note; otherwise the generic
        // PABPN1 11-repeat review note applies.
        (
            "0/1",
            "10/11",
            "10-11/11-11",
            "SPANNING/SPANNING",
            "review",
            false,
        ),
        (
            "0/1",
            "10/11",
            "10-10/11-11",
            "FLANKING/SPANNING",
            "review",
            false,
        ),
    ] {
        let d = Dir::new("repeat-pabpn1-gcn11");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!("chr14\t23321471\t.\tG\t<STR11>\t.\tPASS\tREPID=PABPN1;STR_STATUS=pre_mutation;STR_NORMAL_MAX=10;STR_PATHOLOGIC_MIN=12\tGT:REPCN:REPCI:SO:ADSP\t{gt}:{counts}:{ci}:{support}:8/8\n"),
        );
        let v = summary(&d, None);
        let card = at(&v, &["sections", "expansions", "data"]);
        let locus = at(card, &["loci", "0"]);
        assert_eq!(
            text(at(locus, &["clinical_status"])),
            wanted,
            "{counts} {ci} {support}"
        );
        let note = text(at(locus, &["clinical_note"]));
        assert_eq!(
            note.contains("reported in some affected people; confirm with clinical testing"),
            single_note,
            "{counts}: {note}"
        );
        assert!(
            !note.contains("does not cause oculopharyngeal muscular dystrophy on its own"),
            "{counts}: {note}"
        );
        let Value::Array(flagged) = at(card, &["flagged"]) else {
            panic!("flagged is a list")
        };
        assert!(
            !flagged.is_empty(),
            "{counts} {ci} {support} must stay flagged"
        );
    }
}

/// An ATXN3 locus is graded on its most severe allele, in either order, and
/// both alleles stay in the text: 60 or more CAG is GeneReviews' (NBK1196)
/// full-penetrance range, also beside an allele of 45-59.
#[test]
fn atxn3_is_graded_on_its_most_severe_allele() {
    const BAND: &str = "45–59 repeats are an intermediate range";
    const FULL: &str = "full-penetrance size range for spinocerebellar ataxia type 3";
    const OPEN: &str = "does not resolve a clinical size range";
    for (gt, counts, ci, expected, alleles, notes) in [
        // A mixed pair, in both orders.
        (
            "1/2",
            "50/70",
            "50-50/70-70",
            "action",
            "review/action",
            &[BAND, "has 70 repeats", FULL][..],
        ),
        (
            "1/2",
            "70/50",
            "70-70/50-50",
            "action",
            "action/review",
            &[BAND, "has 70 repeats", FULL],
        ),
        // Two full expansions, of one size and of two.
        (
            "1/1",
            "70/70",
            "70-70/70-70",
            "action",
            "action/action",
            &["has 70 repeats", FULL],
        ),
        (
            "1/2",
            "65/72",
            "65-65/72-72",
            "action",
            "action/action",
            &["has 65 repeats", "has 72 repeats", FULL],
        ),
        // One full expansion beside a normal allele, at the boundary too.
        (
            "0/1",
            "23/70",
            "23-23/70-70",
            "action",
            "unclassified/action",
            &["has 70 repeats", FULL],
        ),
        (
            "0/1",
            "23/60",
            "23-23/60-60",
            "action",
            "unclassified/action",
            &["has 60 repeats", FULL],
        ),
        // The band alone stays a review.
        (
            "0/1",
            "23/50",
            "23-23/50-50",
            "review",
            "unclassified/review",
            &[BAND],
        ),
        (
            "0/1",
            "23/59",
            "23-23/59-59",
            "review",
            "unclassified/review",
            &[BAND],
        ),
        ("0/1", "23/44", "23-23/44-44", "", "", &[]),
        // An interval that reaches below 60 is not called full.
        (
            "0/1",
            "23/70",
            "23-23/58-82",
            "uncertain",
            "unclassified/uncertain",
            &[OPEN],
        ),
        (
            "1/2",
            "50/70",
            "50-50/58-82",
            "review",
            "review/uncertain",
            &[BAND, OPEN],
        ),
        // One allele reported, then one missing: a partial call is no call.
        (
            "1",
            "70",
            "70-70",
            "action",
            "action",
            &["has 70 repeats", FULL],
        ),
        ("./1", "./70", "./70-70", "", "", &[]),
    ] {
        let d = Dir::new("repeat-policy-atxn3-pair");
        let n = counts.split('/').count();
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!(
                concat!(
                    "chr14\t92071010\t.\tG\t<STR70>\t.\tPASS\t",
                    "REPID=ATXN3;VARID=ATXN3;STR_STATUS=full_mutation;STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=60\t",
                    "GT:REPCN:REPCI:SO:ADSP\t{gt}:{counts}:{ci}:{so}:{adsp}\n"
                ),
                gt = gt,
                counts = counts,
                ci = ci,
                so = vec!["SPANNING"; n].join("/"),
                adsp = vec!["8"; n].join("/"),
            ),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        let Value::Object(fields) = locus else {
            panic!("expected locus object")
        };
        let field = |k: &str| fields.get(k).map_or("", text);
        assert_eq!(
            field("clinical_status"),
            expected,
            "{counts} {ci}: {locus:?}"
        );
        assert_eq!(field("clinical_allele_status"), alleles, "{counts} {ci}");
        let got = field("clinical_note");
        for note in notes {
            assert!(got.contains(note), "{counts} {ci}: no {note:?} in {got}");
        }
        assert_eq!(
            got.contains(FULL),
            expected == "action",
            "{counts} {ci}: {got}"
        );
        if !expected.is_empty() {
            assert!(field("clinical_citation").contains("NBK1196"));
        }
    }
}

/// ATXN3 45-59 CAG is the intermediate range of reduced penetrance (GeneReviews
/// NBK1196): a sized count there gets the locus note, like ATXN2, ATXN7 and TBP.
#[test]
fn atxn3_names_its_reduced_penetrance_range() {
    for (n, ci, raw, expected, note) in [
        (44, "44-44", "normal", "", ""),
        (45, "45-45", "pre_mutation", "review", "reduced penetrance"),
        (50, "50-50", "pre_mutation", "review", "reduced penetrance"),
        (59, "59-59", "pre_mutation", "review", "reduced penetrance"),
        (
            59,
            "58-61",
            "pre_mutation",
            "uncertain",
            "does not resolve a clinical size range",
        ),
    ] {
        let d = Dir::new("repeat-policy-atxn3");
        d.put(
            "S/expansion_hunter/S_eh_stranger.vcf",
            format!(
                concat!(
                    "chr14\t92071010\t.\tG\t<STR{n}>\t.\tPASS\t",
                    "REPID=ATXN3;VARID=ATXN3;STR_STATUS={raw};STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=60\t",
                    "GT:REPCN:REPCI:SO:ADSP\t",
                    "0/1:20/{n}:20-20/{ci}:SPANNING/SPANNING:8/8\n"
                ),
                n = n,
                raw = raw,
                ci = ci,
            ),
        );
        let v = summary(&d, None);
        let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]);
        let Value::Object(fields) = locus else {
            panic!("expected locus object")
        };
        assert_eq!(text(at(locus, &["status"])), raw);
        assert_eq!(
            fields.get("clinical_status").map_or("", text),
            expected,
            "{n} {ci}: {locus:?}"
        );
        let got = fields.get("clinical_note").map_or("", text);
        assert!(got.contains(note), "{n} {ci}: {got}");
        if expected == "review" {
            assert!(text(at(locus, &["clinical_citation"])).contains("NBK1196"));
        }
    }
}

#[test]
fn y_str_counts_markers_with_no_region_in_the_marker_set() {
    let d = Dir::new("c-ystr-no-region");
    d.put(
        "S/y_str/S_y_str.tsv",
        "order\tpanel\tmarker\tcount\tconfidence\tnote\n\
         1\tY-12\tDYS393\t13\thigh\t\n\
         4\tY-12\tDYS385a\t\tnot callable\tnot callable from short reads: a multi-copy marker in duplicated Y sequence\n\
         13\tY-25\tDYS439\t\tnot callable\tnot callable: no region for it in the HipSTR marker set\n\
         33\tY-37\tDYS447\t\tnot callable\tnot callable: no region for it in the HipSTR marker set\n",
    );
    let s = summary(&d, Some("male"));
    let data = at(&s, &["sections", "y_str", "data"]);
    assert_eq!(at(data, &["not_callable"]), &Value::Int(3));
    assert_eq!(at(data, &["no_region"]), &Value::Int(2));
}

/// The CFTR and UGT1A1 readings of a folder whose ExpansionHunter VCF holds
/// the TG tract sized 11/12 and the two records given (`FORMAT`, then the
/// sample cell), with a heterozygous R117H.
fn tract_readings(name: &str, poly_t: (&str, &str), ugt1a1: (&str, &str)) -> (Value, Value) {
    let d = Dir::new(name);
    d.put(
        "S/expansion_hunter/S_eh.vcf",
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr7\t1\t.\tT\t<STR11>\t.\tPASS\tVARID=CFTR_TG;REPID=CFTR_TG\t{FULL}\t{tg}\n\
             chr7\t2\t.\tT\t<STR5>\t.\tPASS\tVARID=CFTR_T;REPID=CFTR_T\t{}\t{}\n\
             chr2\t3\t.\tA\t<STR8>\t.\tPASS\tVARID=UGT1A1;REPID=UGT1A1\t{}\t{}\n",
            poly_t.0,
            poly_t.1,
            ugt1a1.0,
            ugt1a1.1,
            tg = "0/1:SPANNING/SPANNING:11/12:11-11/12-12:8/9",
        ),
    );
    d.put(
        "S/traits/S_traits.tsv",
        "rsid\tgene\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\n\
rs78655421\tCFTR\tR117H\tG/A\tcalled\tr\ta\tn\tp\n",
    );
    let v = summary(&d, None);
    let Value::Array(readings) = at(&v, &["sections", "expansions", "data", "readings"]) else {
        panic!("no readings")
    };
    let of = |locus: &str| {
        readings
            .iter()
            .find(|r| text(at(r, &["locus"])) == locus)
            .unwrap_or_else(|| panic!("no {locus} reading"))
            .clone()
    };
    (of("CFTR"), of("UGT1A1"))
}

/// The FORMAT of a record with every field the tract readings need, of one
/// without the support type, and of one without the interval.
const FULL: &str = "GT:SO:REPCN:REPCI:ADSP";
const NO_SUPPORT: &str = "GT:REPCN:REPCI:ADSP";
const NO_INTERVAL: &str = "GT:SO:REPCN:ADSP";

/// "No 5T copy" and "no decreased-function TA allele" are reassurances: each
/// needs both copies sized by spanning reads to exactly one count. An
/// interval wider than its count, a record with no support type or no
/// interval, and a record with one copy are not read.
#[test]
fn a_poly_t_or_ta_tract_is_read_only_from_two_exactly_sized_copies() {
    let t_79 = (FULL, "0/1:SPANNING/SPANNING:7/9:7-7/9-9:8/9");
    let ta_66 = (FULL, "0/0:SPANNING/SPANNING:7/7:7-7/7-7:5/6");
    // The controls: both tracts read.
    let (cftr, ugt1a1) = tract_readings("c-tract-control", t_79, ta_66);
    assert_eq!(text(at(&cftr, &["status"])), "read");
    assert!(text(at(&cftr, &["reading"])).starts_with("No 5T copy (7T/9T)"));
    assert_eq!(text(at(&ugt1a1, &["status"])), "read");
    assert_eq!(text(at(&ugt1a1, &["genotype"])), "TA6/TA6");
    assert!(text(at(&ugt1a1, &["reading"])).contains("no decreased-function TA allele."));
    /// A record: its FORMAT and its sample cell.
    type Record = (&'static str, &'static str);
    let unread: [(&str, Record, Record); 8] = [
        // The interval of one copy reaches 5T, and TA7 (*28).
        (
            "interval",
            (FULL, "1/1:SPANNING/SPANNING:7/7:5-7/7-7:8/9"),
            (FULL, "0/0:SPANNING/SPANNING:7/7:7-8/7-7:5/6"),
        ),
        // No support type: nothing says spanning reads sized the copies.
        (
            "no-support",
            (NO_SUPPORT, "0/1:7/9:7-7/9-9:8/9"),
            (NO_SUPPORT, "0/0:7/7:7-7/7-7:5/6"),
        ),
        // No interval to check the counts against.
        (
            "no-interval",
            (NO_INTERVAL, "0/1:SPANNING/SPANNING:7/9:8/9"),
            (NO_INTERVAL, "0/0:SPANNING/SPANNING:7/7:5/6"),
        ),
        // One copy on an autosome is not two copies of that count.
        (
            "one-copy",
            (FULL, "1:SPANNING:5:5-5:8"),
            (FULL, "1:SPANNING:8:8-8:5"),
        ),
        // No count of spanning reads for one copy: a missing count is not
        // support, whatever the other copy has.
        (
            "no-spanning-count",
            (FULL, "0/1:SPANNING/SPANNING:7/9:7-7/9-9:8/."),
            (FULL, "0/0:SPANNING/SPANNING:7/7:7-7/7-7:./6"),
        ),
        // One count for two copies says nothing of the second copy.
        (
            "one-spanning-count",
            (FULL, "0/1:SPANNING/SPANNING:7/9:7-7/9-9:8"),
            (FULL, "0/0:SPANNING/SPANNING:7/7:7-7/7-7:6"),
        ),
        // One support type for two copies, and a type this reader does not
        // know: neither says spanning reads sized both copies.
        (
            "one-support-type",
            (FULL, "0/1:SPANNING:7/9:7-7/9-9:8/9"),
            (FULL, "0/0:SPANNING:7/7:7-7/7-7:5/6"),
        ),
        (
            "unknown-support-type",
            (FULL, "0/1:SPANNING/SOFTCLIP:7/9:7-7/9-9:8/9"),
            (FULL, "0/0:SOFTCLIP/SPANNING:7/7:7-7/7-7:5/6"),
        ),
    ];
    for (name, poly_t, ta) in unread {
        let (cftr, _) = tract_readings(&format!("c-tract-t-{name}"), poly_t, ta_66);
        assert_eq!(text(at(&cftr, &["status"])), "not_sized", "{name}");
        assert_eq!(text(at(&cftr, &["phase"])), ".", "{name}");
        let reading = text(at(&cftr, &["reading"]));
        assert!(reading.ends_with("not read."), "{name}: {reading}");
        assert!(!reading.contains("No 5T copy"), "{name}: {reading}");
        let (_, ugt1a1) = tract_readings(&format!("c-tract-ta-{name}"), t_79, ta);
        assert_eq!(text(at(&ugt1a1, &["status"])), "not_sized", "{name}");
        assert_eq!(text(at(&ugt1a1, &["genotype"])), ".", "{name}");
        assert_eq!(text(at(&ugt1a1, &["agreement"])), "not_compared", "{name}");
        let reading = text(at(&ugt1a1, &["reading"]));
        assert!(reading.ends_with("not read."), "{name}: {reading}");
    }
    // The reason names the interval when that is what is wider.
    let (cftr, ugt1a1) = tract_readings("c-tract-interval-words", unread[0].1, unread[0].2);
    assert!(
        text(at(&cftr, &["reading"])).contains("poly-T 7/7, interval 5-7/7-7"),
        "{}",
        text(at(&cftr, &["reading"]))
    );
    assert!(
        text(at(&ugt1a1, &["reading"])).contains("7/7, interval 7-8/7-7"),
        "{}",
        text(at(&ugt1a1, &["reading"]))
    );
    // And the missing support when that is what stops it.
    let (cftr, ugt1a1) = tract_readings("c-tract-support-words", unread[4].1, unread[4].2);
    for reading in [&cftr, &ugt1a1] {
        let reading = text(at(reading, &["reading"]));
        assert!(
            reading.contains("no spanning reads given for each copy"),
            "{reading}"
        );
    }
}

/// `SO=INREPEAT` says in-repeat reads sized the allele. A record whose own
/// count of in-repeat reads is 0 or 1 contradicts that, at every graded
/// locus: it never reads "In-repeat reads support" and never reaches action.
/// A record without the count (an older format) is read as before.
#[test]
fn an_in_repeat_allele_needs_its_own_in_repeat_reads_at_every_graded_locus() {
    for (gene, smaller, larger, interval, floor) in [
        ("FMR1", 55, 230, "201-280", 201),
        ("C9ORF72", 2, 400, "300-500", 0),
        ("ATXN1", 30, 60, "50-70", 0),
    ] {
        let run = |name: &str, format: &str, reads: &str| {
            let d = Dir::new(&format!("repeat-in-repeat-{gene}-{name}"));
            d.put(
                "S/expansion_hunter/S_eh_stranger.vcf",
                format!("chr1\t100\t.\tA\t<STR{larger}>\t.\tPASS\tREPID={gene};STR_STATUS=full_mutation\t{format}\t0/1:{smaller}/{larger}:{smaller}-{smaller}/{interval}:SPANNING/INREPEAT{reads}\n"),
            );
            let v = summary(&d, None);
            let locus = at(&v, &["sections", "expansions", "data", "loci", "0"]).clone();
            let field = |k: &str| match &locus {
                Value::Object(m) => m.get(k).map_or(String::new(), |v| text(v).to_owned()),
                _ => String::new(),
            };
            (field("clinical_status"), field("clinical_note"))
        };
        // The control: twenty in-repeat reads behind the larger allele.
        const COUNTED: &str = "GT:REPCN:REPCI:SO:ADSP:ADFL:ADIR";
        let (status, note) = run("supported", COUNTED, ":8/0:0/0:0/20");
        assert_eq!(status, "action", "{gene}: {note}");
        if floor > 0 {
            assert!(
                note.contains(&format!(
                    "In-repeat reads support at least {floor} repeats."
                )),
                "{gene}: {note}"
            );
        }
        for (name, reads) in [("none", ":8/0:0/0:0/0"), ("one", ":8/0:0/0:0/1")] {
            let (status, note) = run(name, COUNTED, reads);
            assert_ne!(status, "action", "{gene} {name}: {note}");
            assert!(
                !note.contains("In-repeat reads support"),
                "{gene} {name}: {note}"
            );
            assert!(
                matches!(status.as_str(), "uncertain" | "review"),
                "{gene} {name}: the possible expansion stays visible: {status}"
            );
        }
        // No ADIR field at all: an older record, read as before.
        const LEGACY: &str = "GT:REPCN:REPCI:SO:ADSP";
        let (status, _) = run("legacy", LEGACY, ":8/0");
        assert_eq!(status, "action", "{gene}");
    }
}
