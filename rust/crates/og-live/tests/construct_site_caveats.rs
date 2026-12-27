//! The caveat of a known lab-construct site on the live page: which hits it
//! names, what it says of a flagged hit, and where a finding's own caveats go.

#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code, reason = "one of the fixtures")]
mod fixtures;

use og_caveat::{CONSTRUCT_CAVEAT, CONSTRUCT_FLAGGED_CAVEAT, text as caveat_text};
use og_live::results::build;
use pycompat::json::{Dump, Value, dumps, loads};

const UNPHASED: &str = "combined allele of chr1:100 A>G + chr1:101 C>T; unphased, so the parts may sit on different haplotypes";

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

fn texts(v: &Value) -> Vec<&str> {
    list(v).iter().map(text).collect()
}

/// A ClinVar hit A>G at `chr1:pos`, with a read check of `check` at a
/// construct site or not.
fn hit(gene: &str, pos: usize, check: &str, construct: bool) -> String {
    hit_of(gene, pos, check, construct, ".")
}

fn hit_of(gene: &str, pos: usize, check: &str, construct: bool, combined: &str) -> String {
    let construct = if construct {
        r#""a test vector""#
    } else {
        "null"
    };
    format!(
        r#"{{"gene":"{gene}","chrom":"chr1","pos":{pos},"ref":"A","alt":"G","genotype":"het",
            "significance":"Pathogenic","stars":2,"dp":30,"gq":60,"low_confidence":false,
            "combined_allele":"{combined}",
            "cdna":{{"check":"{check}","note":"a note","alt_reads":12,"alt_clipped":0,
                     "ref_reads":30,"ref_clipped":0,"construct":{construct}}}}}"#
    )
}

fn page(hits: &[String], more: &str) -> Value {
    let summary = format!(
        r#"{{"sections":{{"clinvar":{{"title":"ClinVar","step":"06","state":"ok","data":{{
            "count":{},"by_stars":{{}},"low_confidence":0,"hits":[{}]}}}}{more}}}}}"#,
        hits.len(),
        hits.join(",")
    );
    build("S", &loads(&summary).unwrap(), None).unwrap()
}

fn card(page: &Value) -> &Value {
    list(field(page, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|card| text(field(card, "id")) == "clinvar")
        .unwrap()
}

fn construct_lines(page: &Value) -> Vec<&str> {
    let lines = texts(field(card(page), "lines"));
    let about =
        |line: &&str| line.contains("lab-construct site") || line.contains("Lab constructs carry");
    lines.into_iter().filter(about).collect()
}

fn finding<'a>(page: &'a Value, gene: &str) -> &'a Value {
    list(field(page, "findings"))
        .iter()
        .find(|f| text(field(f, "gene")) == gene)
        .unwrap_or_else(|| panic!("no finding in {gene}"))
}

fn evidence<'a>(finding: &'a Value, label: &str) -> &'a str {
    list(field(finding, "evidence"))
        .iter()
        .map(|row| texts(row))
        .find(|row| row[0] == label)
        .map_or("", |row| row[1])
}

#[test]
fn the_card_names_the_hits_its_construct_lines_are_about() {
    let hits = |hidden: bool| {
        let mut hits = vec![
            hit("GENEA", 100, "clear", true),
            hit("GENEB", 200, "clear", false),
            hit("GENEC", 300, "flagged", true),
            hit("GENED", 400, "not_checked", true),
        ];
        if hidden {
            hits.remove(0);
        }
        hits
    };
    let flagged =
        format!("Known lab-construct site: GENEC chr1:300 A>G. {CONSTRUCT_FLAGGED_CAVEAT}");
    assert_eq!(
        construct_lines(&page(&hits(false), "")),
        [
            &format!(
                "Known lab-construct site: GENEA chr1:100 A>G; GENED chr1:400 A>G. {CONSTRUCT_CAVEAT}"
            ),
            &flagged
        ]
    );
    // Without the row of one gene, its name goes and the others keep the
    // caveat. The lines follow the order of the hits.
    assert_eq!(
        construct_lines(&page(&hits(true), "")),
        [
            &flagged,
            &format!("Known lab-construct site: GENED chr1:400 A>G. {CONSTRUCT_CAVEAT}")
        ]
    );
    // No construct site, no line.
    let plain = page(&[hit("GENEB", 200, "flagged", false)], "");
    assert!(construct_lines(&plain).is_empty());
}

#[test]
fn a_construct_hit_past_the_end_of_the_table_is_named_too() {
    let mut hits: Vec<_> = (1..=52)
        .map(|i| hit(&format!("GENE{i}"), i * 1000, "clear", false))
        .collect();
    hits.push(hit("GENEZ", 99, "clear", true));
    let page = page(&hits, "");
    let table = list(field(field(card(&page), "table"), "rows"));
    assert!(table.iter().all(|row| !texts(row).contains(&"GENEZ")));
    assert_eq!(
        construct_lines(&page),
        [&format!(
            "Known lab-construct site: GENEZ chr1:99 A>G. {CONSTRUCT_CAVEAT}"
        )]
    );
}

#[test]
fn a_finding_has_the_construct_caveat_that_fits_its_read_check() {
    let page = page(
        &[
            hit("GENEA", 100, "clear", true),
            hit("GENEB", 200, "clear", false),
            hit("GENEC", 300, "flagged", true),
            hit("GENED", 400, "not_checked", true),
            hit("GENEE", 500, "flagged", false),
        ],
        "",
    );
    for (gene, own) in [
        ("GENEA", &[CONSTRUCT_CAVEAT][..]),
        ("GENEB", &[]),
        ("GENEC", &[CONSTRUCT_FLAGGED_CAVEAT]),
        ("GENED", &[CONSTRUCT_CAVEAT]),
        ("GENEE", &[]),
    ] {
        let finding = finding(&page, gene);
        assert_eq!(texts(field(finding, "finding_caveats")), own, "{gene}");
        // The article of the finding shows the section's caveats, then these.
        let all = texts(field(finding, "caveat"));
        let section = texts(field(card(&page), "caveat"));
        assert!(!section.is_empty());
        assert_eq!(all, [&section[..], own].concat(), "{gene}");
        assert!(own.iter().all(|c| !section.contains(c)));
    }
    let flagged = evidence(finding(&page, "GENEC"), "Call");
    assert!(flagged.contains("a note"), "{flagged}");
}

/// The call of the finding says already that the parts are not phased, so the
/// finding needs no caveat for it.
#[test]
fn an_unphased_combined_allele_is_in_the_call_and_not_in_a_caveat() {
    let unphased = caveat_text("clinvar.unphased_combined").unwrap();
    let hits = [hit_of("GENEA", 100, "clear", true, UNPHASED)];
    let alone = page(&hits, "");
    let f = finding(&alone, "GENEA");
    assert!(evidence(f, "Call").contains(UNPHASED), "{f:?}");
    assert_eq!(texts(field(f, "finding_caveats")), [CONSTRUCT_CAVEAT]);
    assert!(!texts(field(f, "caveat")).contains(&unphased));
    // Also when the finding is another source's.
    let shared = page(&hits, SF);
    let f = finding(&shared, "GENEA");
    assert_eq!(text(field(f, "card")), "clinical-filter");
    assert!(evidence(f, "ClinVar call").contains(UNPHASED), "{f:?}");
}

const SF: &str = r#","clinical":{"title":"Clinical filter","step":"23","state":"ok","data":{"acmg_sf":{
    "version":"ACMG SF","clinvar_hits":[{"gene":"GENEA","variant":"chr1:100 A>G","genotype":"het",
    "significance":"Pathogenic"}],"high_impact":[],"structural":[],"not_reported":[]}}}"#;

#[test]
fn a_finding_of_another_source_keeps_the_caveat_of_its_clinvar_hit() {
    let page = |construct| page(&[hit("GENEA", 100, "clear", construct)], SF);
    let with = page(true);
    let f = finding(&with, "GENEA");
    assert_eq!(text(field(f, "card")), "clinical-filter");
    assert_eq!(texts(field(f, "finding_caveats")), [CONSTRUCT_CAVEAT]);
    let without = page(false);
    let f = finding(&without, "GENEA");
    assert!(texts(field(f, "finding_caveats")).is_empty(), "{f:?}");
}

/// With secondary findings off, a hit in a closed gene is not in the summary,
/// so no line of the page can name it.
#[test]
fn an_opted_out_page_says_nothing_of_a_construct_hit_in_a_closed_gene() {
    let sample = fixtures::Sample::new("live-construct-closed", "S");
    fixtures::put_closed_construct(&sample);
    let page = || {
        dumps(
            &build("S", &sample.collect(), None).unwrap(),
            &Dump::default(),
        )
        .unwrap()
    };
    let told = ["LDLR", "11100000", CONSTRUCT_FLAGGED_CAVEAT];
    let shown = page();
    for open in told {
        assert!(shown.contains(open), "no {open} on the page");
    }
    sample.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let shown = page();
    assert!(shown.contains("GENEA"));
    for closed in told {
        assert!(!shown.contains(closed), "{closed} on the page");
    }
}
