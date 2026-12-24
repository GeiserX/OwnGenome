//! Step 31's same-codon table in the summary: the codons that read
//! differently on one copy, the ones a report must not miss first, and the
//! common ones only counted.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{Sample, put_comphet};
use pycompat::json::{Value, dumps};

const TABLE: &str = "slivar/S_same_codon.tsv";

/// GENE, PROTEIN_TOGETHER, EFFECT, COPIES, PHASE, FREQ_TIER
type Row<'a> = [&'a str; 6];

/// `@` in a protein change is the place of the codon.
const ROWS: [Row; 7] = [
    ["GA", "p.Ser@Thr", "other_amino_acid", "one", "cis", "rare"],
    ["GB", "p.Arg@Ter", "stop_gained", ".", "unknown", "unknown"],
    ["GC", "p.Arg@Ter", "stop_gained", "one", "cis", "rare"],
    ["GD", "p.Tyr@Ser", "stop_removed", "every", "cis", "common"],
    ["GE", "p.Gly@Ala", "as_alone", "one", "cis", "rare"],
    // In trans VEP's annotation stands.
    ["GF", ".", "as_alone", ".", "trans", "rare"],
    ["BRCA2", "p.Tyr@Ser", "stop_removed", "one", "cis", "rare"],
];

const HEADER: &str = "GENE\tTRANSCRIPT\tTRANSCRIPT_SET\tPROTEIN_POSITION\tVARIANTS\tGENOTYPES\tCODON_REF\tPROTEIN_ALONE\tCODON_TOGETHER\tPROTEIN_TOGETHER\tEFFECT\tCOPIES\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE\tLOWEST_AF\tFREQ_TIER\tPGP_READ_PHASE_V2\n";

/// Two SNVs of one codon, in no gene of the ACMG list.
const PLACE: &str = "chr1:5 A>G + chr1:6 C>T";

/// A row for `sample`, on the codon `at` of a transcript.
fn line(sample: &str, at: usize, place: &str, row: &Row) -> String {
    let [gene, protein, effect, copies, phase, tier] = row;
    let alone = vec!["p.Arg@Cys"; place.split(" + ").count()].join(" + ");
    format!(
        "{gene}\tENST1\tMANE\t@\t{place}\t0/1 + 0/1\tCGT\t{alone}\tTGA\t{protein}\t{effect}\t{copies}\t{phase}\t.\t.\tno BAM\t0.001\t{tier}\t{sample}\n"
    )
    .replace('@', &at.to_string())
}

/// The table of `sample`, each row another codon.
fn table(sample: &str, rows: &[Row]) -> String {
    let rows = rows.iter().enumerate();
    let rows = rows.map(|(i, r)| line(sample, i + 1, PLACE, r));
    HEADER.to_owned() + &rows.collect::<String>()
}

/// The slivar data with `text` as the same-codon table.
fn with(name: &str, text: &str) -> Value {
    let d = Sample::new(name, "S");
    put_comphet(&d, false);
    d.put(TABLE, text);
    slivar(&d)
}

fn slivar(d: &Sample) -> Value {
    get(&get(&get(&d.collect(), "sections"), "slivar"), "data")
}

fn get(v: &Value, key: &str) -> Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key}")).clone(),
        _ => panic!("no object at {key}"),
    }
}

fn json(v: &Value) -> String {
    dumps(v, &Default::default()).unwrap()
}

/// The genes shown, each with its phase, in order.
fn shown(v: &Value) -> Vec<(String, String)> {
    let Value::Array(rows) = get(v, "same_codon_shown") else {
        panic!("no list")
    };
    let text = |r: &Value, k| match get(r, k) {
        Value::Str(s) => s,
        other => panic!("{other:?}"),
    };
    rows.iter()
        .map(|r| (text(r, "gene"), text(r, "phase")))
        .collect()
}

#[test]
fn both_report_layouts_read_the_table() {
    for nextflow in [false, true] {
        let d = Sample::new(if nextflow { "codon-nf" } else { "codon-bash" }, "S");
        put_comphet(&d, nextflow);
        d.put(TABLE, table("S", &ROWS));
        let got = slivar(&d);
        assert_eq!(
            json(&get(&got, "same_codon")),
            r#"{"codons": 7, "changed": 4, "changed_if_cis": 1}"#
        );
        assert_eq!(json(&get(&got, "same_codon_common")), "1");
        assert_eq!(json(&get(&got, "same_codon_more")), "0");
        // The proven ones before the unknown one, and stops first in each.
        let want = [
            ("GC", "cis"),
            ("BRCA2", "cis"),
            ("GA", "cis"),
            ("GB", "unknown"),
        ];
        assert_eq!(shown(&got), want.map(|(g, p)| (g.to_owned(), p.to_owned())));
        // Only a gene of the ACMG list is marked.
        assert_eq!(json(&got).matches("\"acmg_sf\": true").count(), 1);
    }
}

#[test]
fn a_run_without_the_table_has_none_of_the_keys() {
    let d = Sample::new("codon-old", "S");
    put_comphet(&d, false);
    assert!(!json(&slivar(&d)).contains("same_codon"));
}

/// Why the table says nothing; it then adds no other key.
fn unavailable(v: &Value) -> String {
    let text = json(v);
    assert_eq!(text.matches("same_codon").count(), 1, "{text}");
    match get(&get(v, "same_codon"), "unavailable") {
        Value::Str(why) => why,
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_rows_of_another_sample_are_never_this_ones() {
    let got = with("codon-other", &table("OTHER", &ROWS[2..3]));
    assert_eq!(unavailable(&got), "the table is of another sample");
    let text = json(&got);
    assert!(
        !text.contains("GC") && !text.contains("p.Arg1Ter"),
        "{text}"
    );
    // Beside rows of its own, they are left out.
    let both = table("S", &ROWS[..1]) + &line("OTHER", 9, PLACE, &ROWS[2]);
    let got = with("codon-both", &both);
    assert_eq!(shown(&got), [("GA".to_owned(), "cis".to_owned())]);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 1, "changed": 1, "changed_if_cis": 0}"#
    );
}

/// A table that does not name its sample as og does can be of anybody, so not
/// even its unphased changes are shown.
#[test]
fn a_table_that_does_not_name_its_sample_is_damaged() {
    for (i, column) in ["PGP_READ_PHASX_V2", "PGP_READ_PHASE_V1", "SAMPLE", ""]
        .iter()
        .enumerate()
    {
        for sample in ["OTHER", "S"] {
            let text = table(sample, &ROWS[2..3]).replace("PGP_READ_PHASE_V2", column);
            let got = with(&format!("codon-column{i}{sample}"), &text);
            assert_eq!(
                unavailable(&got),
                "damaged table: not the columns og writes"
            );
            assert!(!json(&got).contains(PLACE), "{column} {sample}");
        }
    }
    let none = table("S", &ROWS[2..3])
        .replace("\tPGP_READ_PHASE_V2\n", "\n")
        .replace("\tS\n", "\n");
    assert!(unavailable(&with("codon-nosample", &none)).starts_with("damaged table: "));
}

/// No table to make is not the same as no codon to list.
#[test]
fn an_unavailable_table_is_not_an_empty_one() {
    let why = "no Codons in the CSQ";
    let marker = og_bam::codon::UNAVAILABLE;
    let got = with("codon-none", &format!("{marker}{why}\n{HEADER}"));
    assert_eq!(unavailable(&got), why);
    let got = with("codon-empty", HEADER);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 0, "changed": 0, "changed_if_cis": 0}"#
    );
}

/// The reason is og's own, word for word, over a header and no row: a damaged
/// file must not put its text, or a withheld gene, in the report.
#[test]
fn only_a_reason_og_gives_is_repeated() {
    let marker = og_bam::codon::UNAVAILABLE;
    for (i, why) in [
        "no CSQ annotation",
        "no Codons, Protein_position in the CSQ",
        "no Codons, Protein_position, Feature, Consequence in the CSQ",
    ]
    .iter()
    .enumerate()
    {
        let got = with(
            &format!("codon-why{i}"),
            &format!("{marker}{why}\n{HEADER}"),
        );
        assert_eq!(unavailable(&got), *why);
    }
    let rows = table("S", &ROWS[2..3]);
    let secret = "ATP7B chr13:51950000 C>T";
    let known = "no Codons in the CSQ";
    for (i, text) in [
        format!("{marker}{secret}\n{HEADER}"),
        format!("{marker}{secret}\n{rows}"),
        format!("{marker}no {secret} in the CSQ\n{HEADER}"),
        format!("{marker}{known} {secret}\n{HEADER}"),
        format!("{marker}no Codons, Codons in the CSQ\n{HEADER}"),
        format!("{marker}no  in the CSQ\n{HEADER}"),
        format!("{marker}\n{HEADER}"),
        // A known reason, but not the file og writes with it.
        format!("{marker}{known}\n{rows}"),
        format!("{marker}{known}\n{secret}\n"),
        format!("{marker}{known}\n"),
        format!("{marker}{known}\n{marker}{known}\n{HEADER}"),
    ]
    .iter()
    .enumerate()
    {
        for hide in [false, true] {
            let d = Sample::new(&format!("codon-reason{i}{hide}"), "S");
            put_comphet(&d, false);
            d.put(TABLE, text);
            if hide {
                d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
            }
            let got = slivar(&d);
            let why = unavailable(&got);
            assert!(why.starts_with("damaged table: "), "case {i}: {why}");
            let all = json(&d.collect());
            assert!(
                !all.contains("51950000") && !all.contains("p.Arg1Ter"),
                "case {i}"
            );
        }
    }
}

#[test]
fn a_damaged_table_gives_no_finding() {
    let good = table("S", &ROWS[2..3]);
    assert_eq!(shown(&with("codon-good", &good)).len(), 1);
    let cut = |n: usize| -> String {
        let cells = |l: &str| l.split('\t').take(n).collect::<Vec<_>>().join("\t") + "\n";
        good.lines().map(cells).collect()
    };
    for (i, text) in [
        String::new(),
        "broken\nmalformed\n".to_owned(),
        cut(4),
        good.replace("GENE\t", "SYMBOL\t"),
        good.replace("GENE\t", "GENE\tGENE\t"),
        // A row that is cut, or has a cell too many.
        good.trim_end().rsplit_once('\t').unwrap().0.to_owned(),
        good.replace("\tS\n", "\tS\tS\n"),
        good.replace("\tcis\t", "\tCIS\t"),
        good.replace("\tcis\t", "\ttrans\t"),
        good.replace("\tone\t", "\t.\t"),
        good.replace("stop_gained", "stop"),
        good.replace("\trare\t", "\t0.1\t"),
        good.replace("chr1:5 A>G", "chr1:5"),
        good.replace("chr1:5 A>G + ", ""),
        good.replace("\t1\tchr1", "\t0\tchr1"),
        good.replace("\t1\tchr1", "\t+1\tchr1"),
        good.replace("ENST1", ""),
        good.replace("ENST1", "."),
        good.replace("ENST1", "-"),
        good.replace("\tFREQ_TIER", "\tPGP_READ_PHASE_V2"),
        good.replace("\tFREQ_TIER", "\tFREQ_TIER\tNEW"),
        // Not one contig, colon and number, or not one contig for all.
        good.replace("chr1:", "chr1::"),
        good.replace("chr1:", ":"),
        good.replace("chr1:5", "chr1:+5"),
        good.replace("chr1:5", "chr1:05"),
        good.replace("chr1:5", "chr1:0"),
        good.replace("chr1:5", "chr1 :5"),
        good.replace("chr1:5", "chr1:5:5"),
        good.replace("chr1:5", "chr1:99999999999999999999"),
        good.replace("chr1:6", "chr2:6"),
        // Not two SNVs of two bases.
        good.replace("chr1:6 C>T", "chr1:5 A>G"),
        good.replace("chr1:6 C>T", "chr1:5 A>T"),
        good.replace("chr1:6 C>T", "chr1:6 C>C"),
        good.replace("chr1:6 C>T", "chr1:6 C>TT"),
        good.replace("chr1:6 C>T", "chr1:6 C>T + chr1:7 A>C"),
        // Text where a name or a protein change goes.
        good.replace("GC\t", "GC chr13:51950000 C>T\t"),
        good.replace("ENST1", "ENST1 chr13:51950000"),
        good.replace("p.Arg1Ter", "chr13:51950000"),
        good.replace("p.Arg1Ter", "p.Arg2Ter"),
        good.replace("p.Arg1Ter", "."),
        good.replace("p.Arg1Cys + ", "chr13:51950000 + "),
        good.replace("p.Arg1Cys + ", ""),
    ]
    .iter()
    .enumerate()
    {
        assert_ne!(*text, good, "case {i}");
        let got = with(&format!("codon-bad{i}"), text);
        let why = unavailable(&got);
        assert!(why.starts_with("damaged table: "), "case {i}: {why}");
        let all = json(&got);
        assert!(
            !all.contains("p.Arg1Ter") && !all.contains("51950000"),
            "case {i}"
        );
    }
}

/// The rows og writes for SNVs that are in no codon together: two changes of
/// one base, and genotypes no two copies can hold.
#[test]
fn a_row_without_a_shared_codon_can_name_one_base_twice() {
    let one_base = "chr1:5 A>G + chr1:5 A>T";
    let four = "chr1:5 A>G + chr1:5 A>T + chr1:6 C>T + chr1:7 A>C";
    let text = HEADER.to_owned()
        + &line("S", 1, one_base, &ROWS[5])
        + &line(
            "S",
            2,
            four,
            &["GG", ".", "as_alone", ".", "unknown", "rare"],
        );
    assert_eq!(
        json(&get(&with("codon-one-base", &text), "same_codon")),
        r#"{"codons": 2, "changed": 0, "changed_if_cis": 0}"#
    );
    // Not the same change twice, nor two bases at one position.
    for (i, place) in ["chr1:5 A>G + chr1:5 A>G", "chr1:5 A>G + chr1:5 C>T"]
        .iter()
        .enumerate()
    {
        let text = HEADER.to_owned() + &line("S", 1, place, &ROWS[5]);
        let got = with(&format!("codon-twice{i}"), &text);
        assert!(unavailable(&got).starts_with("damaged table: "), "{place}");
    }
}

/// One transcript and position on two contigs is two codons, as listed.
#[test]
fn a_codon_is_counted_on_each_contig() {
    let other = PLACE.replace("chr1:", "chr2:");
    let text = table("S", &ROWS[2..3]) + &line("S", 1, &other, &ROWS[2]);
    let got = with("codon-contigs", &text);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 2, "changed_if_cis": 0}"#
    );
    assert_eq!(shown(&got).len(), 2);
}

/// A row that reads two of the three SNVs of a codon says that there is one
/// more, so the report can word its condition.
#[test]
fn a_row_of_some_of_the_changes_says_how_many_are_left_out() {
    let open = |protein| ["GA", protein, "stop_gained", ".", "unknown", "rare"];
    let text = HEADER.to_owned()
        + &line("S", 7, &format!("{PLACE} + chr1:7 A>C"), &open("p.Pro@Ter"))
        + &line("S", 7, PLACE, &open("p.Ser@Ter"))
        + &line("S", 8, PLACE, &open("p.Gly@Ter"));
    let Value::Array(rows) = get(&with("codon-some", &text), "same_codon_shown") else {
        panic!("no list")
    };
    let more = rows
        .iter()
        .map(|r| json(r).contains(r#""other_changes": 1"#));
    assert_eq!(more.collect::<Vec<_>>(), [false, true, false]);
    assert_eq!(
        json(&Value::Array(rows)).matches("other_changes").count(),
        1
    );
}

/// Each change being common alone does not make the codon with both common.
#[test]
fn a_stop_gained_or_lost_is_listed_whatever_its_frequency() {
    let row = |effect| ["GX", "p.Arg@Ter", effect, "one", "cis", "common"];
    for (effect, listed) in [
        ("stop_gained", 1),
        ("stop_lost", 1),
        ("stop_removed", 0),
        ("other_amino_acid", 0),
    ] {
        let got = with(&format!("codon-{effect}"), &table("S", &[row(effect)]));
        assert_eq!(shown(&got).len(), listed, "{effect}");
        let left = (1 - listed).to_string();
        assert_eq!(json(&get(&got, "same_codon_common")), left, "{effect}");
    }
    // Nor does the limit cut one: 22 proven changes come before it.
    let mut rows = vec![ROWS[0]; 22];
    rows.push(ROWS[1]);
    let got = with("codon-late-stop", &table("S", &rows));
    let last = shown(&got).pop().unwrap();
    assert_eq!(last, ("GB".to_owned(), "unknown".to_owned()));
    assert_eq!(json(&get(&got, "same_codon_more")), "2");
}

/// A codon is counted once, however many ways there are to read it.
#[test]
fn a_codon_with_several_readings_is_one_codon() {
    let open = ["GA", "p.Arg@Ter", "stop_gained", ".", "unknown", "rare"];
    let rows = |at: [usize; 4]| {
        let rows = at.map(|n| line("S", n, PLACE, &open));
        HEADER.to_owned() + &rows.concat()
    };
    let got = with("codon-ways", &rows([7, 7, 7, 8]));
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 0, "changed_if_cis": 2}"#
    );
    assert_eq!(shown(&got).len(), 4);
    // One that is certain on one copy is not counted as possible too.
    let mut certain = ROWS[2];
    certain[0] = "GA";
    let certain = line("S", 7, PLACE, &certain);
    let got = with("codon-certain", &(rows([7, 7, 7, 8]) + &certain));
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 1, "changed_if_cis": 1}"#
    );
}

/// The first six cells of a row are the ones a short view keeps.
#[test]
fn the_phase_stands_right_after_the_effect() {
    let got = with("codon-order", &table("S", &ROWS[1..2]));
    assert!(
        json(&got).contains(r#""effect": "stop_gained", "phase": "unknown""#),
        "{}",
        json(&got)
    );
}

#[test]
fn rows_past_the_limit_are_counted() {
    let d = Sample::new("codon-many", "S");
    put_comphet(&d, false);
    d.put(TABLE, table("S", &[ROWS[0]; 23]));
    let got = slivar(&d);
    assert_eq!(
        (shown(&got).len(), json(&get(&got, "same_codon_more"))),
        (20, "3".to_owned())
    );
}

#[test]
fn opting_out_of_secondary_findings_hides_the_listed_genes() {
    let d = Sample::new("codon-optout", "S");
    put_comphet(&d, false);
    let mut rows = ROWS.to_vec();
    rows.push(["ATP7B", "p.Arg@Ter", "stop_gained", "one", "cis", "rare"]);
    d.put(TABLE, table("S", &rows));
    let count = |changed: u8, codons: u8| {
        format!(r#"{{"codons": {codons}, "changed": {changed}, "changed_if_cis": 1}}"#)
    };
    let got = slivar(&d);
    assert!(json(&got).contains("ATP7B"));
    assert_eq!(json(&get(&got, "same_codon")), count(5, 8));
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let got = slivar(&d);
    // BRCA2 is a primary cancer gene too, so its row stays, without the mark.
    assert!(!json(&got).contains("ATP7B") && !json(&got).contains("acmg_sf"));
    assert!(json(&got).contains("BRCA2"));
    assert_eq!(json(&get(&got, "same_codon")), count(4, 7));
}

/// A gene that overlaps a listed one holds the same variants, so its row would
/// show the withheld codon under another name.
#[test]
fn opting_out_hides_the_codon_of_an_overlapping_gene_too() {
    let d = Sample::new("codon-overlap", "S");
    put_comphet(&d, false);
    let stop = |gene| [gene, "p.Arg@Ter", "stop_gained", "one", "cis", "rare"];
    // Inside ATP7B, and past its end.
    let inside = "chr13:51950000 C>T + chr13:51950002 T>A";
    let edge = "chr13:59999998 C>T + chr13:59999999 T>A";
    let text = HEADER.to_owned()
        + &line("S", 1, inside, &stop("ATP7B"))
        + &line("S", 2, inside, &stop("GENEX"))
        + &line("S", 3, &inside.replace("chr13", "13"), &stop("GENEY"))
        + &line("S", 4, edge, &stop("GENEZ"));
    d.put(TABLE, text);
    assert_eq!(shown(&slivar(&d)).len(), 4);
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let got = slivar(&d);
    assert_eq!(shown(&got), [("GENEZ".to_owned(), "cis".to_owned())]);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 1, "changed": 1, "changed_if_cis": 0}"#
    );
    assert!(!json(&got).contains("51950000"));
    // On another contig nobody can tell which genes hold the position.
    d.put(
        TABLE,
        HEADER.to_owned()
            + &line(
                "S",
                1,
                &inside.replace("chr13", "chr13_x_alt"),
                &stop("GENEX"),
            )
            + &line("S", 2, &edge.replace("chr13", "chrX"), &stop("GENEZ")),
    );
    assert_eq!(shown(&slivar(&d)), [("GENEZ".to_owned(), "cis".to_owned())]);
    // A place that is not one hides no codon by its position: damaged.
    for bad in ["chr13::", "chr13:+", "chr13:0", "chr13 :"] {
        let place = inside.replace("chr13:", bad);
        d.put(
            TABLE,
            HEADER.to_owned() + &line("S", 2, &place, &stop("GENEX")),
        );
        let got = slivar(&d);
        assert!(unavailable(&got).starts_with("damaged table: "), "{bad}");
        assert!(!json(&got).contains("51950000"), "{bad}");
    }
    // A damaged table cannot be filtered, so it shows nothing.
    d.put(
        TABLE,
        table("S", &[stop("ATP7B")]).replace("GENE\t", "NAME\t"),
    );
    assert!(!json(&slivar(&d)).contains("ATP7B"));
}
