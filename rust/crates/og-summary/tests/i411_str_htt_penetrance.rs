//! Step 09's repeat counts as `og summary collect` reads them.
//!
//! 1. HTT 36 to 39 CAG is the reduced-penetrance range (GeneReviews:
//!    Huntington Disease). Stranger grades it with the catalog's pathogenic
//!    minimum alone, so 37 reads as plain `full_mutation` under STRchive's
//!    thresholds. A sized HTT allele in that range carries the range, its
//!    label and its citation from `assets/str_penetrance_ranges.tsv`.
//! 2. An allele whose ExpansionHunter estimate rests on in-repeat reads only
//!    (ADSP and ADFL 0, ADIR above 0) is longer than a read: it is
//!    `in_repeat`, not sized, whatever its SO field says. Its point estimate
//!    must never earn a range label.

use og_summary::collect::{Group, Input, collect};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const FMT: &str = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let p = std::env::temp_dir().join(format!(
            "og-summary-i411-str-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).display().to_string()
    }

    fn put(&self, name: &str, body: &str) {
        let p = self.0.join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// One ExpansionHunter record with Stranger's INFO fields. The counts are
/// invented.
fn rec(locus: &str, so: &str, cn: &str, ci: &str, ad: [&str; 3], st: &str) -> String {
    format!(
        "chr4\t3074877\t.\tC\t<STR40>\t.\tPASS\tEND=3074940;REPID={locus};VARID={locus};\
         STR_STATUS={st};STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\t{FMT}\t\
         0/1:{so}:{cn}:{ci}:{}:{}:{}:30.0\n",
        ad[0], ad[1], ad[2]
    )
}

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

/// The expansions section for one ExpansionHunter VCF that Stranger graded,
/// with the assets folder `assets` (`None`: one written in the scratch
/// folder, holding `table` as the penetrance table when given).
fn section(tag: &str, records: &str, assets: Option<&str>, table: Option<&str>) -> Value {
    section_with_catalog(tag, records, assets, table, None)
}

fn section_with_catalog(
    tag: &str,
    records: &str,
    assets: Option<&str>,
    table: Option<&str>,
    catalog: Option<&str>,
) -> Value {
    let d = Dir::new(tag);
    let vcf = format!("{HEAD}{records}");
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    if let Some(catalog) = catalog {
        d.put("S/expansion_hunter/S_eh_catalog.json", catalog);
    }
    d.put("assets/README", "a staged assets folder\n");
    if let Some(t) = table {
        d.put("assets/str_penetrance_ranges.tsv", t);
    }
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: assets.map_or_else(|| d.path("assets"), str::to_owned),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    at(&v, &["sections", "expansions"]).clone()
}

/// The expansions section's loci by name, with the repository's assets.
fn loci(tag: &str, records: &str) -> Vec<(String, Value)> {
    named_loci(&section(tag, records, Some(ASSETS), None))
}

fn named_loci(sec: &Value) -> Vec<(String, Value)> {
    assert_eq!(at(sec, &["state"]), &Value::Str("ok".into()), "{sec:?}");
    match at(sec, &["data", "loci"]) {
        Value::Array(xs) => xs
            .iter()
            .map(|x| (text(at(x, &["locus"])).to_owned(), x.clone()))
            .collect(),
        other => panic!("loci: {other:?}"),
    }
}

fn locus<'a>(ls: &'a [(String, Value)], name: &str) -> &'a Value {
    &ls.iter()
        .find(|(k, _)| k == name)
        .unwrap_or_else(|| panic!("no {name}"))
        .1
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k).unwrap_or_else(|| panic!("no {k} in {v:?}")),
        _ => panic!("{k} of {v:?}"),
    })
}

fn get<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(k),
        _ => None,
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a text: {v:?}"),
    }
}

#[test]
fn stranger_normal_requires_a_called_genotype_and_repeat_counts() {
    let reference = rec(
        "HTT",
        "SPANNING/SPANNING",
        "19/19",
        "19-19/19-19",
        ["12/12", "0/0", "0/0"],
        "normal",
    )
    .replace("<STR40>", ".")
    .replace("\t0/1:", "\t0/0:");
    let called = loci("called-hom-ref", &reference);
    assert_eq!(text(at(locus(&called, "HTT"), &["status"])), "normal");
    for gt in ["./.", "0/."] {
        let uncalled = reference.replace("\t0/0:", &format!("\t{gt}:"));
        let ls = loci(&format!("no-gt-{}", gt.replace('/', "_")), &uncalled);
        let row = locus(&ls, "HTT");
        assert_eq!(text(at(row, &["sizing"])), "no_call");
        assert_eq!(text(at(row, &["status"])), "");
        assert_eq!(text(at(row, &["repeat_count"])), ".");
    }
    let no_counts = reference.replace(":19/19:", ":.:");
    let ls = loci("no-counts", &no_counts);
    assert_eq!(text(at(locus(&ls, "HTT"), &["status"])), "");
    let no_gt_field = reference
        .replace(FMT, FMT.trim_start_matches("GT:"))
        .replace("\t0/0:", "\t");
    let ls = loci("no-gt-field", &no_gt_field);
    assert_eq!(text(at(locus(&ls, "HTT"), &["sizing"])), "no_call");
    for (gt, cn, ci) in [
        ("0/1", "19/40", "19-19/40-40"),
        ("1/1", "40/40", "40-40/40-40"),
    ] {
        let call = rec(
            "HTT",
            "SPANNING/SPANNING",
            cn,
            ci,
            ["12/12", "0/0", "0/0"],
            "full_mutation",
        )
        .replace("\t0/1:", &format!("\t{gt}:"));
        let ls = loci(&format!("alt-{}", gt.replace('/', "_")), &call);
        assert_eq!(text(at(locus(&ls, "HTT"), &["repeat_count"])), cn);
        assert_eq!(text(at(locus(&ls, "HTT"), &["status"])), "full_mutation");
    }
}

/// Synthetic counts and ExpansionHunter 5 VCF fields for the pinned
/// STRchive GRCh38 repeat intervals.
fn sca8_record(variant: &str, cn: &str, ci: &str, status: &str) -> String {
    let (pos, end, ru, bp) = match variant {
        "ATXN8OS_CTA" => (70139353, 70139383, "CTA", 30),
        "ATXN8OS" => (70139383, 70139429, "CTG", 46),
        _ => panic!("unexpected SCA8 variant {variant}"),
    };
    rec(variant, SPAN2, cn, ci, ["12/12", "0/0", "0/0"], status)
        .replace("chr4\t3074877", &format!("chr13\t{pos}"))
        .replace(
            "END=3074940;",
            &format!("END={end};RU={ru};RL={bp};REF={};", bp / 3),
        )
}

fn sca8_cta_equal() -> String {
    sca8_record("ATXN8OS_CTA", "10/10", "10-10/10-10", ".")
        .replace("<STR40>", ".")
        .replace("\t0/1:", "\t0/0:")
}

#[test]
fn sca8_uses_same_copy_combined_repeats_when_phase_is_immaterial() {
    let cta_equal = sca8_cta_equal();
    let ctg = sca8_record("ATXN8OS", "15/65", "15-15/65-65", "pre_mutation");
    let ls = loci("combined-sca8", &format!("{ctg}{cta_equal}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    assert!(text(at(row, &["clinical_note"])).contains("25/75"));
    assert_eq!(text(at(row, &["repeat_count"])), "15/65");
    assert_eq!(text(at(row, &["status"])), "pre_mutation");
    assert_eq!(
        text(at(locus(&ls, "ATXN8OS_CTA"), &["repeat_count"])),
        "10/10"
    );

    let cta_het = sca8_record("ATXN8OS_CTA", "8/16", "8-8/16-16", ".");
    let ctg_het = sca8_record("ATXN8OS", "45/60", "45-45/60-60", "full_mutation");
    let ls = loci("unphased-sca8", &format!("{cta_het}{ctg_het}"));
    let row = locus(&ls, "ATXN8OS");
    // 53/76 or 61/68: both pairings reach 54, so the locus is for review.
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    assert!(text(at(row, &["clinical_note"])).contains("53/76 or 61/68"));
    assert!(text(at(row, &["clinical_note"])).contains("do not resolve"));

    let ctg_short = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let ls = loci("usual-sca8", &format!("{cta_equal}{ctg_short}"));
    assert_eq!(
        text(at(locus(&ls, "ATXN8OS"), &["clinical_status"])),
        "normal"
    );

    // ExpansionHunter also ships a catalog with the CTG boundary one base
    // earlier. Keep existing chromosome spelling and locus aliases.
    let bundled = format!("{cta_equal}{ctg_short}")
        .replace("END=70139429;RU=CTG;RL=46;", "END=70139428;RU=CTG;RL=45;")
        .replace("chr13", "13");
    let shared_repid = bundled.replace("REPID=ATXN8OS_CTA;", "REPID=ATXN8OS;");
    let ls = loci("bundled-sca8", &bundled);
    let alias = loci("shared-repid-sca8", &shared_repid);
    for ls in [&ls, &alias] {
        let row = locus(ls, "ATXN8OS");
        assert_eq!(text(at(row, &["clinical_status"])), "normal");
        assert!(text(at(row, &["clinical_note"])).contains("25/30"));
    }
}

#[test]
fn sca8_grades_both_pairings_when_both_tracts_differ() {
    // CTA 8/16 with CTG 39/40 pairs as 47/56 or 48/55. Stranger grades the
    // CTG tract normal, yet both pairings reach the review range.
    let cta = sca8_record("ATXN8OS_CTA", "8/16", "8-8/16-16", ".");
    let ctg = sca8_record("ATXN8OS", "39/40", "39-39/40-40", "normal");
    let sec = section(
        "both-pairings-sca8",
        &format!("{cta}{ctg}"),
        Some(ASSETS),
        None,
    );
    let row = locus(&named_loci(&sec), "ATXN8OS").clone();
    assert_eq!(text(at(&row, &["clinical_status"])), "review");
    assert!(text(at(&row, &["clinical_note"])).contains("47/56 or 48/55"));
    let Value::Array(flagged) = at(&sec, &["data", "flagged"]) else {
        panic!("flagged is not a list")
    };
    assert!(
        flagged
            .iter()
            .any(|f| get(f, "locus").map(text) == Some("ATXN8OS")),
        "SCA8 is flagged"
    );

    // CTA 8/30 with CTG 20/30 pairs as 28/60 or 38/50: only one pairing
    // reaches 54, so the size range is uncertain, not review and not normal.
    let cta = sca8_record("ATXN8OS_CTA", "8/30", "8-8/30-30", ".");
    let ctg = sca8_record("ATXN8OS", "20/30", "20-20/30-30", "normal");
    let ls = loci("one-pairing-sca8", &format!("{cta}{ctg}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "uncertain");

    // CTA 8/10 with CTG 20/30: 28/40 or 38/30, both within 15-50.
    let cta = sca8_record("ATXN8OS_CTA", "8/10", "8-8/10-10", ".");
    let ctg = sca8_record("ATXN8OS", "20/30", "20-20/30-30", "normal");
    let ls = loci("usual-pairings-sca8", &format!("{cta}{ctg}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "normal");
}

#[test]
fn sca8_leaves_measurements_separate_when_component_identity_is_unverified() {
    let cta = sca8_cta_equal();
    let ctg = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let abnormal_ctg = ctg.replace("STR_STATUS=normal", "STR_STATUS=pre_mutation");
    let cases = [
        (
            "cta-pos",
            cta.replace("chr13\t70139353", "chr13\t70139354"),
            ctg.clone(),
        ),
        (
            "cta-end",
            cta.replace("END=70139383", "END=70139386"),
            ctg.clone(),
        ),
        ("cta-ru", cta.replace("RU=CTA", "RU=CTG"), ctg.clone()),
        (
            "ctg-pos",
            cta.clone(),
            ctg.replace("chr13\t70139383", "chr13\t70139384"),
        ),
        (
            "ctg-end",
            cta.clone(),
            ctg.replace("END=70139429", "END=70139430"),
        ),
        (
            "ctg-ru",
            cta.clone(),
            abnormal_ctg.replace("RU=CTG", "RU=CTA"),
        ),
        ("missing-ru", cta, ctg.replace("RU=CTG;", "")),
    ];
    let statuses = cases.map(|(tag, cta, ctg)| {
        let ls = loci(tag, &format!("{cta}{ctg}"));
        let row = locus(&ls, "ATXN8OS");
        assert_eq!(text(at(row, &["repeat_count"])), "15/20", "{tag}");
        assert_eq!(
            text(at(locus(&ls, "ATXN8OS_CTA"), &["repeat_count"])),
            "10/10",
            "{tag}"
        );
        let note = text(at(row, &["clinical_note"]));
        (
            tag,
            text(at(row, &["clinical_status"])).to_owned(),
            note.contains("against the GRCh38 catalog"),
        )
    });
    assert!(
        statuses
            .iter()
            .all(|(_, status, explains)| status == "not_graded" && *explains),
        "{statuses:?}"
    );
}

#[test]
fn sca8_does_not_grade_a_named_extra_catalog_spoof() {
    // This custom catalog lacks the CTA component of SCA8. An extra locus
    // can use the free CTA name and a whole number of CTA repeats elsewhere.
    let catalog = r#"[
        {"LocusId":"ATXN8OS","LocusStructure":"(CTG)*",
         "ReferenceRegion":"chr13:70139383-70139429","VariantType":"Repeat",
         "NormalMax":50,"PathologicMin":71},
        {"LocusId":"ATXN8OS_CTA","LocusStructure":"(CTA)*",
         "ReferenceRegion":"chr13:70000000-70000030","VariantType":"Repeat",
         "NoThresholds":"Extra count-only locus"}
    ]"#;
    let extra = sca8_cta_equal()
        .replace("chr13\t70139353", "chr13\t70000000")
        .replace("END=70139383", "END=70000030");
    let ctg = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let spoofed = |tag: &str, extra: &str, ctg: &str| {
        named_loci(&section_with_catalog(
            tag,
            &format!("{extra}{ctg}"),
            Some(ASSETS),
            None,
            Some(catalog),
        ))
    };
    let ls = spoofed("extra-sca8", &extra, &ctg);
    let cta = locus(&ls, "ATXN8OS_CTA");
    let ctg = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(cta, &["not_graded"])), "Extra count-only locus");
    assert_eq!(text(at(cta, &["repeat_count"])), "10/10");
    assert_eq!(text(at(ctg, &["repeat_count"])), "15/20");
    assert_eq!(text(at(ctg, &["clinical_status"])), "not_graded");
    assert!(text(at(ctg, &["clinical_note"])).contains("against the GRCh38 catalog"));

    // 40 repeats elsewhere and 20 here are not one SCA8 size of 60. A CTG
    // tract that reaches 54 by itself, by its count or its interval, does not
    // need the other one.
    let large = extra.replace("10/10", "40/40").replace("10-10", "40-40");
    for (tag, cn, ci, may_act) in [
        ("spoof-sum-sca8", "15/20", "15-15/20-20", false),
        ("spoof-53-sca8", "15/53", "15-15/53-53", false),
        ("spoof-54-sca8", "15/54", "15-15/54-54", true),
        ("spoof-interval-sca8", "15/20", "15-15/20-54", true),
    ] {
        let ls = spoofed(tag, &large, &sca8_record("ATXN8OS", cn, ci, "normal"));
        assert_eq!(
            text(at(locus(&ls, "ATXN8OS_CTA"), &["repeat_count"])),
            "40/40",
            "{tag}"
        );
        let row = locus(&ls, "ATXN8OS");
        assert_eq!(text(at(row, &["repeat_count"])), cn, "{tag}");
        assert_eq!(text(at(row, &["clinical_status"])), "not_graded", "{tag}");
        assert!(
            text(at(row, &["clinical_note"])).contains("against the GRCh38 catalog"),
            "{tag}"
        );
        assert_eq!(
            matches!(get(row, "clinical_may_act"), Some(Value::Bool(true))),
            may_act,
            "{tag}"
        );
    }

    // The same sizes in the two SCA8 tracts themselves are one size.
    let cta = sca8_record("ATXN8OS_CTA", "40/40", "40-40/40-40", ".");
    let ctg = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let ls = loci("verified-sum-sca8", &format!("{cta}{ctg}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    assert!(text(at(row, &["clinical_note"])).contains("55/60"));
    assert_eq!(get(row, "clinical_may_act"), Some(&Value::Bool(true)));
}

#[test]
fn c9orf72_intermediate_sizes_and_intervals_do_not_set_an_action() {
    for (n, bounds, want) in [
        (31, "31-31", "uncertain"),
        (40, "40-40", "uncertain"),
        (60, "60-60", "uncertain"),
        (61, "60-62", "uncertain"),
        (61, "61-62", "action"),
    ] {
        let row = rec(
            "C9ORF72",
            "SPANNING/SPANNING",
            &format!("4/{n}"),
            &format!("4-4/{bounds}"),
            ["12/12", "0/0", "0/0"],
            "full_mutation",
        );
        let ls = loci(&format!("c9-{bounds}"), &row);
        let row = locus(&ls, "C9ORF72");
        assert_eq!(text(at(row, &["clinical_status"])), want, "{row:?}");
        assert_eq!(text(at(row, &["status"])), "full_mutation");
    }
    let large = rec(
        "C9ORF72",
        "SPANNING/INREPEAT",
        "4/180",
        "4-4/91-252",
        ["12/0", "0/0", "0/12"],
        "full_mutation",
    );
    let ls = loci("c9-in-repeat-lower-bound", &large);
    let row = locus(&ls, "C9ORF72");
    assert_eq!(text(at(row, &["clinical_status"])), "action");
    assert!(text(at(row, &["clinical_note"])).contains("at least 91"));
}

#[test]
fn locus_specific_intermediate_results_use_penetrance_and_sequence_caveats() {
    for (gene, n, note) in [
        ("ATXN2", 34, "reduced penetrance"),
        ("ATXN7", 35, "reduced penetrance"),
        ("TBP", 44, "reduced penetrance"),
        ("FGF14", 260, "repeat purity"),
    ] {
        let row = rec(
            gene,
            "SPANNING/SPANNING",
            &format!("22/{n}"),
            &format!("22-22/{n}-{n}"),
            ["12/12", "0/0", "0/0"],
            "pre_mutation",
        );
        let ls = loci(&format!("clinical-{gene}"), &row);
        let row = locus(&ls, gene);
        assert_eq!(text(at(row, &["clinical_status"])), "review");
        assert!(text(at(row, &["clinical_note"])).contains(note), "{row:?}");
    }
}

#[test]
fn sca6_19_and_20_repeats_carry_the_disputed_range_note() {
    for (n, bounds, want, note) in [
        (19, "19-19", "review", "Sources differ on 19 CAG repeats"),
        (20, "20-20", "review", "20 CAG repeats have been reported"),
        // An interval across 19 and 20 does not resolve which note applies.
        (20, "19-20", "uncertain", "does not resolve"),
        (22, "21-23", "action", "spinocerebellar ataxia type 6"),
    ] {
        let row = rec(
            "CACNA1A",
            SPAN2,
            &format!("13/{n}"),
            &format!("13-13/{bounds}"),
            ["12/12", "0/0", "0/0"],
            if n > 20 {
                "full_mutation"
            } else {
                "pre_mutation"
            },
        );
        let ls = loci(&format!("sca6-{bounds}"), &row);
        let row = locus(&ls, "CACNA1A");
        assert_eq!(text(at(row, &["clinical_status"])), want, "{row:?}");
        assert!(text(at(row, &["clinical_note"])).contains(note), "{row:?}");
    }
    // 18 repeats is in the normal range: no locus note.
    let row = rec(
        "CACNA1A",
        SPAN2,
        "13/18",
        "13-13/18-18",
        ["12/12", "0/0", "0/0"],
        "normal",
    );
    let ls = loci("sca6-18", &row);
    if let Some((_, row)) = ls.iter().find(|(k, _)| k == "CACNA1A") {
        assert!(get(row, "clinical_note").is_none(), "{row:?}");
    }
}

#[test]
fn atxn7_mutable_normal_alleles_carry_a_transmission_note_when_the_interval_stays_in_range() {
    // (allele, its interval, clinical status, a note it must hold, a note it
    // must not hold). 28-33 is SCA7's mutable-normal range; an interval that
    // reaches 34 (reduced penetrance) resolves neither range.
    for (n, bounds, want, has, lacks) in [
        (27, "27-27", "", "", "mutable normal"),
        (28, "28-28", "intermediate", "passed to a child", ""),
        (30, "29-31", "intermediate", "mutable normal", ""),
        (33, "33-33", "intermediate", "mutable normal", ""),
        (
            30,
            "30-35",
            "uncertain",
            "does not resolve",
            "mutable normal",
        ),
        (
            34,
            "34-34",
            "review",
            "reduced penetrance",
            "mutable normal",
        ),
    ] {
        let row = rec(
            "ATXN7",
            SPAN2,
            &format!("10/{n}"),
            &format!("10-10/{bounds}"),
            ["12/12", "0/0", "0/0"],
            "normal,pre_mutation",
        );
        let ls = loci(&format!("atxn7-{n}-{bounds}"), &row);
        let row = locus(&ls, "ATXN7");
        let status = get(row, "clinical_status").map_or("", text);
        let note = get(row, "clinical_note").map_or("", text);
        assert_eq!(status, want, "{n} {bounds}: {row:?}");
        assert!(note.contains(has), "{n} {bounds}: {note}");
        assert!(
            lacks.is_empty() || !note.contains(lacks),
            "{n} {bounds}: {note}"
        );
        if want == "intermediate" {
            assert!(
                text(at(row, &["clinical_citation"])).contains("NBK1256"),
                "{row:?}"
            );
        }
    }
}

const SPAN2: &str = "SPANNING/SPANNING";

#[test]
fn htt_37_reads_reduced_penetrance() {
    let ls = loci(
        "htt37",
        &rec(
            "HTT",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["12/9", "0/0", "0/0"],
            "normal,full_mutation",
        ),
    );
    let htt = locus(&ls, "HTT");
    assert_eq!(text(at(htt, &["sizing"])), "sized", "{htt:?}");
    assert_eq!(text(at(htt, &["penetrance"])), "36-39", "{htt:?}");
    assert!(
        text(at(htt, &["penetrance_label"])).starts_with("reduced penetrance"),
        "{htt:?}"
    );
    assert!(
        text(at(htt, &["penetrance_citation"])).contains("NBK1305"),
        "{htt:?}"
    );
    // Stranger's own grade stays as it wrote it.
    assert_eq!(text(at(htt, &["status"])), "normal,full_mutation");
}

#[test]
fn the_flagged_list_carries_the_penetrance_range() {
    let d = Dir::new("flagged");
    let vcf = format!(
        "{HEAD}{}",
        rec(
            "HTT",
            SPAN2,
            "20/38",
            "20-20/38-38",
            ["10/8", "0/0", "0/0"],
            "normal,full_mutation"
        )
    );
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: ASSETS.into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    let flagged = match at(&v, &["sections", "expansions", "data", "flagged"]) {
        Value::Array(xs) => xs.clone(),
        other => panic!("{other:?}"),
    };
    assert_eq!(flagged.len(), 1, "{flagged:?}");
    assert_eq!(text(at(&flagged[0], &["penetrance"])), "36-39");
}

#[test]
fn the_ends_of_the_range_and_their_neighbours() {
    for (cn, want) in [
        ("20/35", None),
        ("20/36", Some("36-39")),
        ("20/39", Some("36-39")),
        ("20/40", None),
    ] {
        let (a, b) = cn.split_once('/').unwrap();
        let ls = loci(
            &format!("ends-{b}"),
            &rec(
                "HTT",
                SPAN2,
                cn,
                &format!("{a}-{a}/{b}-{b}"),
                ["10/8", "0/0", "0/0"],
                "normal",
            ),
        );
        let htt = locus(&ls, "HTT");
        assert_eq!(get(htt, "penetrance").map(text), want, "{cn}: {htt:?}");
        // The keys come together or not at all.
        assert_eq!(get(htt, "penetrance_label").is_some(), want.is_some());
        assert_eq!(get(htt, "penetrance_citation").is_some(), want.is_some());
    }
}

#[test]
fn only_a_sized_allele_earns_the_label_and_only_at_its_locus() {
    // A low-confidence 37 (one spanning read), and 37 at another locus.
    let ls = loci(
        "unsized37",
        &(rec(
            "HTT",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["10/1", "0/0", "0/0"],
            "normal,full_mutation",
        ) + &rec(
            "ATXN1",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["10/8", "0/0", "0/0"],
            "normal",
        )),
    );
    let htt = locus(&ls, "HTT");
    assert_eq!(text(at(htt, &["sizing"])), "low_confidence");
    assert!(get(htt, "penetrance").is_none(), "{htt:?}");
    assert!(get(locus(&ls, "ATXN1"), "penetrance").is_none());
}

#[test]
fn an_allele_of_in_repeat_reads_only_is_not_sized() {
    // No SO value, and SO=FLANKING, on an allele that only in-repeat reads
    // support: each is longer than a read. The first allele has spanning
    // reads (sized, or unknown where SO is empty).
    for (so, want) in [
        (".", "unknown/in_repeat"),
        ("SPANNING/.", "sized/in_repeat"),
        ("SPANNING/FLANKING", "sized/in_repeat"),
    ] {
        let ls = loci(
            &format!("irr-{}", so.replace(['/', '.'], "_")),
            &rec(
                "HTT",
                so,
                "17/37",
                "17-17/37-60",
                ["12/0", "0/0", "0/14"],
                "normal,full_mutation",
            ),
        );
        let htt = locus(&ls, "HTT");
        assert_eq!(text(at(htt, &["allele_sizing"])), want, "{so}: {htt:?}");
        assert_eq!(text(at(htt, &["sizing"])), "in_repeat", "{so}");
        // The point estimate 37 of an unsized allele earns no label.
        assert!(get(htt, "penetrance").is_none(), "{so}: {htt:?}");
        assert_eq!(text(at(htt, &["zone"])), "", "{so}");
    }
}

#[test]
fn spanning_or_flanking_reads_keep_the_allele_as_it_was() {
    // Reads beside the in-repeat ones: the IRR rule does not fire.
    let ls = loci(
        "not-irr",
        &(rec(
            "HTT",
            ".",
            "17/37",
            "17-17/37-37",
            ["12/3", "0/0", "0/14"],
            "normal,full_mutation",
        ) + &rec(
            "ATXN1",
            "SPANNING/FLANKING",
            "17/50",
            "17-17/40-60",
            ["12/0", "0/4", "0/14"],
            "normal",
        ) + &rec(
            "DMPK",
            SPAN2,
            "5/12",
            "5-5/12-12",
            ["12/9", "0/0", "0/0"],
            "normal",
        )),
    );
    assert_eq!(
        text(at(locus(&ls, "HTT"), &["allele_sizing"])),
        "unknown/unknown"
    );
    assert_eq!(
        text(at(locus(&ls, "ATXN1"), &["allele_sizing"])),
        "sized/flanking_only"
    );
    assert_eq!(
        text(at(locus(&ls, "DMPK"), &["allele_sizing"])),
        "sized/sized"
    );
}

#[test]
fn a_broken_table_is_refused_and_a_missing_one_labels_nothing() {
    let htt37 = rec(
        "HTT",
        SPAN2,
        "17/37",
        "17-17/37-37",
        ["12/9", "0/0", "0/0"],
        "normal,full_mutation",
    );
    let head = "locus\tmin\tmax\tlabel\tcitation\n";
    let state = |tag: &str, table: Option<&str>| {
        let sec = section(tag, &htt37, None, table);
        (text(at(&sec, &["state"])).to_owned(), sec)
    };
    // A good table in a staged folder: the control for the three below.
    let good = format!("# a comment\n{head}HTT\t36\t39\treduced\tGeneReviews\n");
    let (st, sec) = state("good", Some(&good));
    assert_eq!(st, "ok", "{sec:?}");
    let loci = match at(&sec, &["data", "loci"]) {
        Value::Array(xs) => xs.clone(),
        other => panic!("{other:?}"),
    };
    assert_eq!(text(at(&loci[0], &["penetrance"])), "36-39");
    // Inverted bounds, a header alone, and a header without the columns.
    for (tag, table) in [
        (
            "inverted",
            format!("{head}HTT\t39\t36\treduced\tGeneReviews\n"),
        ),
        ("header", head.to_owned()),
        ("columns", "locus\tmin\n".to_owned()),
    ] {
        let (st, sec) = state(tag, Some(&table));
        assert_eq!(st, "unreadable", "{tag}: {sec:?}");
    }
    // No table in the staged folder: the section reads, with no label.
    let (st, sec) = state("missing", None);
    assert_eq!(st, "ok", "{sec:?}");
    match at(&sec, &["data", "loci"]) {
        Value::Array(xs) => assert!(get(&xs[0], "penetrance").is_none(), "{sec:?}"),
        other => panic!("{other:?}"),
    }
}

/// AR 36-37 CAG is a range of reduced penetrance for SBMA (GeneReviews:
/// Spinal and Bulbar Muscular Atrophy); full penetrance starts at 38. Under
/// STRchive's thresholds (normal 34, pathogenic 38) Stranger reads it as
/// plain `pre_mutation`. AR is on the X, so ExpansionHunter sizes one copy
/// for a male and two for a female: one copy of 36 reads as a possible
/// cause of SBMA, two copies with a 36 read as a carried allele. A count of
/// 35 keeps Stranger's grade alone. The counts are invented.
#[test]
fn ar_names_its_reduced_penetrance_range_by_copy_count() {
    let ar = |gt: &str, so: &str, cn: &str, ci: &str, ad: [&str; 3]| {
        rec("AR", so, cn, ci, ad, "pre_mutation")
            .replace(
                "STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36",
                "STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=38",
            )
            .replace("\t0/1:", &format!("\t{gt}:"))
    };
    let one = ar("1", "SPANNING", "36", "36-36", ["12", "0", "0"]);
    let ls = loci("ar-one-copy", &one);
    let row = locus(&ls, "AR");
    assert_eq!(text(at(row, &["penetrance"])), "36-37");
    assert!(text(at(row, &["penetrance_citation"])).contains("NBK1333"));
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains("one AR copy (as in a male)"), "{note}");
    assert!(note.contains("may or may not cause"), "{note}");
    assert!(note.contains("full penetrance starts at 38"), "{note}");
    assert!(text(at(row, &["clinical_citation"])).contains("NBK1333"));

    let two = ar(
        "0/1",
        "SPANNING/SPANNING",
        "22/36",
        "22-22/36-36",
        ["12/12", "0/0", "0/0"],
    );
    let ls = loci("ar-two-copies", &two);
    let row = locus(&ls, "AR");
    assert_eq!(text(at(row, &["penetrance"])), "36-37");
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains("two AR copies (as in a female)"), "{note}");
    assert!(note.contains("usually not affected"), "{note}");
    assert!(!note.contains("as in a male"), "{note}");

    let below = ar("1", "SPANNING", "35", "35-35", ["12", "0", "0"]);
    let ls = loci("ar-35", &below);
    let row = locus(&ls, "AR");
    assert!(get(row, "penetrance").is_none(), "{row:?}");
    assert!(get(row, "clinical_status").is_none(), "{row:?}");
    assert_eq!(text(at(row, &["status"])), "pre_mutation");
}

#[test]
fn ar_preserves_higher_range_companion_over_reduced_penetrance() {
    let ar = |gt: &str, so: &str, cn: &str, ci: &str, ad: [&str; 3], st: &str| {
        rec("AR", so, cn, ci, ad, st)
            .replace(
                "STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36",
                "STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=38",
            )
            .replace("\t0/1:", &format!("\t{gt}:"))
    };
    let higher = ar(
        "1/2",
        "SPANNING/SPANNING",
        "36/40",
        "36-36/40-40",
        ["12/12", "0/0", "0/0"],
        "full_mutation",
    );
    let ls = loci("ar-36-40", &higher);
    let row = locus(&ls, "AR");
    assert_eq!(text(at(row, &["clinical_status"])), "action");
    assert_eq!(text(at(row, &["clinical_allele_status"])), "review/action");
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains("40 repeats"), "{note}");
    assert!(note.contains("above the 36–37 range"), "{note}");
    assert!(text(at(row, &["clinical_citation"])).contains("NBK1333"));
}

/// DRPLA (ATN1 36-47 CAG) and SCA12 (PPP2R2B 43-50 CAG) counts of reduced
/// penetrance: Stranger reads them as a bare `pre_mutation`, so the summary
/// names the range, a review note and its source. A count at or above the
/// full range keeps a clinical-confirmation reading, also beside a count in
/// the range, and a normal count gets neither.
#[test]
fn atn1_and_ppp2r2b_name_their_reduced_penetrance_ranges() {
    let one = |tag: &str, name: &str, cn: &str, st: &str| {
        let (a, b) = cn.split_once('/').unwrap();
        let ci = format!("{a}-{a}/{b}-{b}");
        let ls = loci(tag, &rec(name, SPAN2, cn, &ci, ["12/9", "0/0", "0/0"], st));
        locus(&ls, name).clone()
    };
    let status = |l: &Value| get(l, "clinical_status").map(|v| text(v).to_owned());
    for (name, cn, range, cites, says) in [
        (
            "ATN1",
            "15/40",
            "36-47",
            "NBK1491",
            "dentatorubral-pallidoluysian",
        ),
        (
            "PPP2R2B",
            "10/45",
            "43-50",
            "brain/article/140/1/27",
            "spinocerebellar ataxia type 12",
        ),
    ] {
        let l = one(&format!("{name}-band"), name, cn, "normal,pre_mutation");
        assert_eq!(status(&l).as_deref(), Some("review"), "{l:?}");
        assert_eq!(text(at(&l, &["penetrance"])), range, "{l:?}");
        assert!(text(at(&l, &["clinical_note"])).contains(says), "{l:?}");
        assert!(
            text(at(&l, &["clinical_note"])).contains("reduced penetrance"),
            "{l:?}"
        );
        assert!(
            text(at(&l, &["clinical_citation"])).contains(cites),
            "{l:?}"
        );
        // Stranger's own grade stays as it wrote it.
        assert_eq!(text(at(&l, &["status"])), "normal,pre_mutation");
    }
    // At or above the full range: no penetrance range, a confirmation reading.
    for (name, a, b) in [("ATN1", 15, 48), ("PPP2R2B", 10, 51)] {
        let cn = format!("{a}/{b}");
        let l = one(&format!("{name}-full"), name, &cn, "normal,full_mutation");
        assert!(get(&l, "penetrance").is_none(), "{l:?}");
        assert_eq!(status(&l).as_deref(), Some("action"), "{l:?}");
    }
    // One allele in the range and one above it: the higher one leads.
    let mixed_cn = format!("{}/{}", 40, 50);
    let mixed = one(
        "ATN1-mixed",
        "ATN1",
        &mixed_cn,
        "pre_mutation,full_mutation",
    );
    assert_eq!(status(&mixed).as_deref(), Some("action"), "{mixed:?}");
    // Normal counts get no range and no review.
    for (name, a, b) in [("ATN1", 15, 20), ("PPP2R2B", 10, 32)] {
        let cn = format!("{a}/{b}");
        let l = one(&format!("{name}-normal"), name, &cn, "normal");
        assert!(get(&l, "penetrance").is_none(), "{l:?}");
        assert_ne!(status(&l).as_deref(), Some("review"), "{l:?}");
    }
}

#[test]
fn htt_34_35_names_the_unchecked_caa_interruption() {
    let at35 = |counts: &str, ci: &str| {
        let ls = loci(
            &format!("htt-caa-{}", counts.replace('/', "-")),
            &rec(
                "HTT",
                SPAN2,
                counts,
                ci,
                ["12/9", "0/0", "0/0"],
                "normal,pre_mutation",
            ),
        );
        locus(&ls, "HTT").clone()
    };
    let htt = at35("17/35", "17-17/35-35");
    assert_eq!(text(at(&htt, &["zone"])), "27-35", "{htt:?}");
    assert!(
        text(at(&htt, &["zone_label"])).contains("usual CAA-interrupted sequence"),
        "{htt:?}"
    );
    assert!(
        text(at(&htt, &["zone_note"])).contains("does not check the CAA interruption"),
        "{htt:?}"
    );
    // Control: 30 is in the range but far from 36, so no note.
    let htt = at35("17/30", "17-17/30-30");
    assert_eq!(text(at(&htt, &["zone"])), "27-35", "{htt:?}");
    assert!(get(&htt, "zone_note").is_none(), "{htt:?}");
}

#[test]
fn fgf14_200_to_249_reads_uncertain_with_the_purity_caveat() {
    // (allele, its interval, clinical status, a note it must hold).
    for (n, bounds, want, has) in [
        (180, "180-180", "", ""),
        (199, "199-199", "", ""),
        (200, "200-200", "uncertain", "200–249"),
        (220, "215-225", "uncertain", "repeat purity"),
        (249, "249-249", "uncertain", "200–249"),
        // An interval that reaches 250 resolves neither range.
        (245, "240-255", "uncertain", "does not resolve"),
        (260, "260-260", "review", "250–300"),
    ] {
        let row = rec(
            "FGF14",
            SPAN2,
            &format!("20/{n}"),
            &format!("20-20/{bounds}"),
            ["12/12", "0/0", "0/0"],
            "normal,pre_mutation",
        );
        let ls = loci(&format!("fgf14-{n}-{bounds}"), &row);
        let row = locus(&ls, "FGF14");
        let status = get(row, "clinical_status").map_or("", text);
        let note = get(row, "clinical_note").map_or("", text);
        assert_eq!(status, want, "{n} {bounds}: {row:?}");
        assert!(note.contains(has), "{n} {bounds}: {note}");
        if !want.is_empty() {
            assert!(note.contains("purity"), "{n} {bounds}: {note}");
        }
    }
}

/// TBP 41-46: some ill people with such a count also carry a STUB1 variant,
/// and some do not, so the note says both and gives no personal risk. The
/// interval may reach 48: the whole of 41-48 is one reduced-penetrance range,
/// so the reading stays `review`. 47-48 keeps the plain range note.
#[test]
fn tbp_41_to_46_says_what_a_stub1_variant_does_and_does_not_mean() {
    for (n, ci, stub1) in [
        (41, "41-41", true),
        (46, "46-46", true),
        (46, "45-48", true),
        (47, "46-48", false),
        (48, "48-48", false),
    ] {
        let row = rec(
            "TBP",
            SPAN2,
            &format!("37/{n}"),
            &format!("37-37/{ci}"),
            ["12/12", "0/0", "0/0"],
            "pre_mutation",
        );
        let ls = loci(&format!("tbp-stub1-{n}-{ci}"), &row);
        let row = locus(&ls, "TBP");
        assert_eq!(text(at(row, &["clinical_status"])), "review", "{n} {ci}");
        let note = text(at(row, &["clinical_note"]));
        assert!(note.contains("reduced penetrance"), "{n}: {note}");
        for part in [
            "STUB1",
            "has also been reported without a STUB1 variant",
            "cannot tell a person's own risk",
        ] {
            assert_eq!(note.contains(part), stub1, "{n} {ci}: {note}");
        }
        let citation = text(at(row, &["clinical_citation"]));
        assert!(citation.contains("NBK1438"), "{citation}");
        for pmid in ["34906452", "36422518", "39950762"] {
            assert_eq!(citation.contains(pmid), stub1, "{n} {ci}: {citation}");
        }
    }
}

/// JPH3 (Huntington disease-like 2): GeneReviews NBK1529 lists 29-39 repeats
/// as alleles of questionable significance and 40 or more as disease-causing.
/// Stranger alone reads 29-39 as a bare `pre_mutation`. No source gives that
/// range a penetrance, so it gets no reduced-penetrance mark either.
#[test]
fn jph3_29_to_39_reads_as_a_range_of_unknown_meaning() {
    for (n, ci, st, want) in [
        (28, "28-28", "normal", ""),
        (29, "29-29", "pre_mutation", "uncertain"),
        (39, "39-39", "pre_mutation", "uncertain"),
        // The interval reaches 40, or starts in the usual range.
        (39, "37-41", "pre_mutation", "uncertain"),
        (28, "26-30", "normal", "uncertain"),
        (40, "40-40", "full_mutation", "action"),
        (45, "43-50", "full_mutation", "action"),
    ] {
        let row = rec(
            "JPH3",
            SPAN2,
            &format!("14/{n}"),
            &format!("14-14/{ci}"),
            ["12/12", "0/0", "0/0"],
            st,
        );
        let ls = loci(&format!("jph3-{n}-{ci}"), &row);
        let row = locus(&ls, "JPH3");
        let status = get(row, "clinical_status").map_or("", text);
        assert_eq!(status, want, "{n} {ci}: {row:?}");
        assert!(get(row, "penetrance").is_none(), "{n}: {row:?}");
        if want.is_empty() {
            continue;
        }
        assert!(
            text(at(row, &["clinical_citation"])).contains("NBK1529"),
            "{row:?}"
        );
        let note = text(at(row, &["clinical_note"]));
        if want == "action" {
            assert!(note.contains("40 or more"), "{note}");
        } else if ci == "29-29" || ci == "39-39" {
            for part in ["not known", "not in a person with fewer", "clinical test"] {
                assert!(note.contains(part), "{part}: {note}");
            }
        } else {
            assert!(note.contains("does not resolve"), "{ci}: {note}");
        }
    }
}

/// One record of a tract that ExpansionHunter's bundled catalog (`bundled`)
/// counts in part, or as the STRchive catalog counts it. RU and REF are what
/// ExpansionHunter writes for each. The counts are invented.
fn tract(locus: &str, bundled: bool, cn: &str, st: &str) -> String {
    let (ru, reference) = match (locus, bundled) {
        ("PABPN1", true) => ("GCG", 6),
        ("PABPN1", false) => ("GCN", 10),
        ("ATXN3", true) => ("GCT", 11),
        ("ATXN3", false) => ("CTG", 14),
        _ => panic!("{locus}"),
    };
    let (a, b) = cn.split_once('/').unwrap();
    let ci = format!("{a}-{a}/{b}-{b}");
    rec(locus, SPAN2, cn, &ci, ["12/12", "0/0", "0/0"], st)
        .replace("REPID=", &format!("RU={ru};REF={reference};REPID="))
}

/// PABPN1 is (GCG)6(GCA)3GCG on GRCh38, 10 units, and the thresholds count
/// all of them. The bundled catalog counts the 6 GCG alone. Some people with
/// oculopharyngeal muscular dystrophy have (GCG)6 and an insertion after it
/// (PMID 16619122), so a count of 6 is not graded. The 4 other units are added
/// to the rest: (GCG)7 is the allele now called 11, and (GCG)8 to 13 the
/// dominant range (Brais et al. 1998, PMID 9462747).
#[test]
fn a_pabpn1_count_of_the_gcg_part_alone_never_reads_as_normal() {
    let (usual, whole) = ("6/6", "10/10");
    let sec = section(
        "pabpn1-part-6",
        &tract("PABPN1", true, usual, "normal"),
        Some(ASSETS),
        None,
    );
    let ls = named_loci(&sec);
    let row = locus(&ls, "PABPN1");
    assert_eq!(text(at(row, &["clinical_status"])), "not_graded");
    for k in ["status", "normal_max", "pathologic_min"] {
        assert_eq!(text(at(row, &[k])), "", "{k}");
    }
    let why = text(at(&sec, &["data", "not_graded", "PABPN1"]));
    assert_eq!(why, text(at(row, &["clinical_note"])));
    for part in ["6 of its 10 units", "--strchive-data"] {
        assert!(why.contains(part), "{why}");
    }
    for (cn, want) in [
        ("6/7", "review"),
        ("6/8", "action"),
        ("6/11", "action"),
        ("6/13", "action"),
    ] {
        let tag = format!("pabpn1-part-{}", cn.replace('/', "-"));
        let ls = loci(&tag, &tract("PABPN1", true, cn, "normal"));
        let row = locus(&ls, "PABPN1");
        assert_eq!(text(at(row, &["clinical_status"])), want, "{cn}");
        assert_eq!(text(at(row, &["status"])), "", "{cn}");
        let note = text(at(row, &["clinical_note"]));
        for part in ["last 4 units", "clinical test"] {
            assert!(note.contains(part), "{cn}: {note}");
        }
    }
    // Control: all 10 units counted.
    let ls = loci("pabpn1-whole", &tract("PABPN1", false, whole, "normal"));
    let row = locus(&ls, "PABPN1");
    assert_eq!(text(at(row, &["status"])), "normal");
    assert!(get(row, "clinical_status").is_none(), "{row:?}");
}

/// The ATXN3 tract starts CAG CAG CAA, and the bundled catalog leaves those 3
/// units out, while the published ranges count them. They are added, so a
/// count of 42 is graded as 45, and 57 as 60.
#[test]
fn an_atxn3_count_without_its_first_units_is_graded_with_them() {
    for (n, bundled, want) in [
        (41, true, ""),
        (42, true, "review"),
        (44, true, "review"),
        (45, true, "review"),
        (56, true, "review"),
        (57, true, "action"),
        (60, true, "action"),
        // Control: the whole tract counted.
        (42, false, ""),
        (44, false, ""),
        (57, false, "review"),
    ] {
        let row = tract(
            "ATXN3",
            bundled,
            &format!("20/{n}"),
            if n > 44 {
                "normal,pre_mutation"
            } else {
                "normal"
            },
        );
        let ls = loci(&format!("atxn3-part-{n}-{bundled}"), &row);
        let row = locus(&ls, "ATXN3");
        let status = get(row, "clinical_status").map_or("", text);
        assert_eq!(status, want, "{n} {bundled}: {row:?}");
        let note = get(row, "clinical_note").map_or("", text);
        if want == "action" {
            let whole = n + 3;
            assert!(
                note.contains(&format!("interval {whole}–{whole}")),
                "{note}"
            );
        }
        assert_eq!(
            note.contains("first 3 units"),
            bundled && !want.is_empty(),
            "{n} {bundled}: {note}"
        );
    }
}

/// Loci whose expansion short reads can miss (STRchive v2.28.0 and the
/// GeneReviews chapters or papers it cites): ExpansionHunter then reports the
/// usual allele twice, so a usual count is not graded, with either catalog.
#[test]
fn a_usual_count_is_not_graded_where_short_reads_can_miss_the_expansion() {
    let held = [
        ("ATXN7", "NBK1256"),
        ("CSTB", "NBK1142"),
        ("DAB1", "NBK541729"),
        ("EIF4A3", "29112243"),
        ("FGF14", "NBK599589"),
        ("GIPC1", "32413282"),
        ("HFG_HOXA13-I", "NBK1423"),
        ("HFG_HOXA13-II", "NBK1423"),
        ("HFG_HOXA13-III", "NBK1423"),
        ("LRP12", "40858832"),
        ("PHOX2B", "NBK1427"),
        ("TCF4", "32735996"),
    ];
    let usual = |name: &str| {
        let ad = ["12/12", "0/0", "0/0"];
        rec(name, SPAN2, "3/3", "3-3/3-3", ad, "normal,normal")
    };
    let rows: String = held.iter().map(|(name, _)| usual(name)).collect();
    // Control: HTT has no such limit.
    let sec = section(
        "short-read-limit",
        &(rows + &usual("HTT")),
        Some(ASSETS),
        None,
    );
    let ls = named_loci(&sec);
    let line = text(at(&sec, &["data", "short_read_not_assessed"]));
    for (name, source) in held {
        let row = locus(&ls, name);
        assert_eq!(text(at(row, &["clinical_status"])), "not_graded", "{name}");
        for k in ["status", "normal_max", "pathologic_min"] {
            assert_eq!(text(at(row, &[k])), "", "{name} {k}");
        }
        assert_eq!(text(at(row, &["repeat_count"])), "3/3", "{name}");
        let note = text(at(row, &["clinical_note"]));
        assert!(
            note.starts_with("Not assessed: short reads can miss"),
            "{note}"
        );
        assert!(
            text(at(row, &["clinical_citation"])).contains(source),
            "{name}"
        );
        assert!(line.contains(name), "{name}: {line}");
    }
    assert!(line.contains("clinical test"), "{line}");
    assert!(!line.contains("HTT"), "{line}");
    let row = locus(&ls, "HTT");
    assert_eq!(text(at(row, &["status"])), "normal,normal");
    assert!(get(row, "clinical_status").is_none(), "{row:?}");
}

/// The hold is only for a count that would read as usual: an expansion that
/// was seen keeps its grade, and a no-call stays one. Without either there is
/// no line.
#[test]
fn a_seen_expansion_or_a_no_call_is_not_held_as_a_short_read_limit() {
    let ad = ["12/12", "0/0", "0/0"];
    for (tag, row, want) in [
        (
            "seen",
            rec(
                "ATXN7",
                SPAN2,
                "10/40",
                "10-10/40-40",
                ad,
                "normal,full_mutation",
            ),
            "action",
        ),
        (
            "other-grade",
            rec(
                "GIPC1",
                SPAN2,
                "10/80",
                "10-10/80-80",
                ad,
                "normal,full_mutation",
            ),
            "",
        ),
        (
            "no-call",
            rec("ATXN7", ".", ".", ".", [".", ".", "."], "normal"),
            "",
        ),
    ] {
        let sec = section(&format!("short-read-{tag}"), &row, Some(ASSETS), None);
        assert!(
            get(at(&sec, &["data"]), "short_read_not_assessed").is_none(),
            "{tag}"
        );
        let ls = named_loci(&sec);
        let status = get(&ls[0].1, "clinical_status").map_or("", text);
        assert_eq!(status, want, "{tag}: {:?}", ls[0].1);
    }
}

/// ATXN10 280-850 ATTCT is a range of reduced penetrance (GeneReviews:
/// SCA10). Under STRchive's thresholds (normal 32, pathogenic 800) Stranger
/// reads it as plain `pre_mutation`. A sized allele there carries the range
/// from `assets/str_penetrance_ranges.tsv` and a review note; an in-repeat
/// estimate, a lower bound, gets the locus note at `uncertain` and no range
/// label; a normal count gets neither.
#[test]
fn atxn10_names_its_reduced_penetrance_range_and_the_lower_bound() {
    let atxn10 = |so: &str, cn: &str, ci: &str, ad: [&str; 3], st: &str| {
        rec("ATXN10", so, cn, ci, ad, st).replace(
            "STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36",
            "STR_NORMAL_MAX=32;STR_PATHOLOGIC_MIN=800",
        )
    };
    let sized = atxn10(
        "SPANNING/SPANNING",
        "14/400",
        "14-14/400-400",
        ["12/6", "0/0", "0/0"],
        "pre_mutation",
    );
    let ls = loci("atxn10-sized", &sized);
    let row = locus(&ls, "ATXN10");
    assert_eq!(text(at(row, &["penetrance"])), "280-850");
    assert!(text(at(row, &["penetrance_citation"])).contains("NBK1175"));
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains("reduced penetrance"), "{note}");
    assert!(note.contains("lower bound"), "{note}");
    assert!(note.contains("interruptions"), "{note}");

    let in_repeat = atxn10(
        "SPANNING/INREPEAT",
        "14/400",
        "14-14/400-900",
        ["12/0", "0/0", "0/25"],
        "pre_mutation",
    );
    let ls = loci("atxn10-in-repeat", &in_repeat);
    let row = locus(&ls, "ATXN10");
    assert!(get(row, "penetrance").is_none(), "{row:?}");
    assert_eq!(text(at(row, &["clinical_status"])), "uncertain");
    let note = text(at(row, &["clinical_note"]));
    assert!(note.contains("lower bound"), "{note}");
    assert!(note.contains("280–850"), "{note}");

    // The larger allele sets the grade: 800 and more is the disease range,
    // beside a normal allele and beside one of reduced penetrance. An interval
    // that crosses 800 resolves neither range.
    for (tag, cn, ci, status, alleles) in [
        (
            "both",
            "400/900",
            "400-400/900-900",
            "action",
            "review/action",
        ),
        (
            "one",
            "14/900",
            "14-14/900-900",
            "action",
            "unclassified/action",
        ),
        (
            "limit",
            "14/800",
            "14-14/800-800",
            "action",
            "unclassified/action",
        ),
        (
            "below",
            "14/799",
            "14-14/799-799",
            "review",
            "unclassified/review",
        ),
        (
            "crosses",
            "14/850",
            "14-14/700-1000",
            "uncertain",
            "unclassified/uncertain",
        ),
    ] {
        let call = atxn10(
            "SPANNING/SPANNING",
            cn,
            ci,
            ["12/6", "0/0", "0/0"],
            "full_mutation",
        );
        let ls = loci(&format!("atxn10-high-{tag}"), &call);
        let row = locus(&ls, "ATXN10");
        assert_eq!(text(at(row, &["clinical_status"])), status, "{tag}");
        assert_eq!(text(at(row, &["clinical_allele_status"])), alleles, "{tag}");
        let note = text(at(row, &["clinical_note"]));
        assert_eq!(
            note.contains("800 or more"),
            status == "action",
            "{tag}: {note}"
        );
        // A result that may be in the disease range closes with the act results.
        assert_eq!(
            get(row, "clinical_may_act").is_some(),
            tag != "below",
            "{tag}"
        );
    }

    let normal = atxn10(
        "SPANNING/SPANNING",
        "14/30",
        "14-14/30-30",
        ["12/10", "0/0", "0/0"],
        "normal",
    );
    let ls = loci("atxn10-normal", &normal);
    let row = locus(&ls, "ATXN10");
    assert!(get(row, "penetrance").is_none(), "{row:?}");
    assert!(get(row, "clinical_status").is_none(), "{row:?}");
}
