//! Tests for `og-summary` same-codon table reading: shared schema round-trip,
//! sample provenance, gzip, malformed/unreadable/outside-folder errors,
//! whole-codon opt-out filtering (including excluded-pair variant and
//! mitochondrial rows hidden under `--hide-secondary-findings`), counts, and
//! valid empty tables.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{Sample, put_comphet};
use og_vcf::codon::{
    CodonRow, Effect, ExcludedSnv, IN_FILE_INDEL, NOT_READ_MITO, NOT_READ_SAME_BASE, NOT_READ_TGA,
    RowVariant, Status, aa_name, format_reading, translate, write_table, write_unavailable,
};
use pycompat::json::{Value, dumps};

const TABLE: &str = "slivar/S_same_codon.tsv";

fn slivar(d: &Sample) -> Value {
    get(&get(&get(&d.collect(), "sections"), "slivar"), "data")
}

fn get(v: &Value, key: &str) -> Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key}")).clone(),
        _ => panic!("no object at {key}"),
    }
}

fn opt(v: &Value, key: &str) -> Option<Value> {
    match v {
        Value::Object(m) => m.get(key).cloned(),
        _ => None,
    }
}

fn json(v: &Value) -> String {
    dumps(v, &Default::default()).unwrap()
}

#[allow(clippy::too_many_arguments)]
fn make_conditional(
    sample: &str,
    gene: &str,
    tx: &str,
    pos: u64,
    chrom: &str,
    gpos: u64,
    ref_codon: [u8; 3],
    comb_codon: [u8; 3],
    effect: Effect,
    gt1: &str,
    gt2: &str,
    ps1: Option<&str>,
    ps2: Option<&str>,
    caller_phase: &str,
    read_counts: &str,
    reads_note: &str,
    excluded: Option<ExcludedSnv>,
    lowest_af: &str,
    freq_tier: &str,
    in_file_note: &str,
) -> CodonRow {
    let variants: Vec<RowVariant> = (0..3)
        .filter(|&i| ref_codon[i] != comb_codon[i])
        .map(|i| RowVariant {
            chrom: chrom.to_owned(),
            pos: gpos + i as u64,
            ref_: ref_codon[i],
            alt: comb_codon[i],
        })
        .collect();
    assert_eq!(
        variants.len(),
        2,
        "make_conditional expects exactly two differing bases"
    );
    CodonRow {
        sample: sample.to_owned(),
        gene: gene.to_owned(),
        transcript: tx.to_owned(),
        codon_pos: pos,
        ref_codon,
        ref_aa: aa_name(translate(ref_codon).unwrap()).to_owned(),
        variants,
        genotypes: vec![gt1.to_owned(), gt2.to_owned()],
        phase_sets: vec![ps1.map(str::to_owned), ps2.map(str::to_owned)],
        caller_phase: caller_phase.to_owned(),
        read_counts: read_counts.to_owned(),
        reads_note: reads_note.to_owned(),
        combined_codon: String::from_utf8_lossy(&comb_codon).into_owned(),
        combined_aa: aa_name(translate(comb_codon).unwrap()).to_owned(),
        effect: Some(effect),
        excluded_in_codon: excluded,
        lowest_af: lowest_af.to_owned(),
        freq_tier: freq_tier.to_owned(),
        in_file_note: in_file_note.to_owned(),
        status: Status::Conditional,
        reading: format_reading(2, ref_codon, comb_codon).unwrap(),
    }
}

#[allow(clippy::too_many_arguments)]
fn make_not_read(
    sample: &str,
    gene: &str,
    tx: &str,
    pos: u64,
    chrom: &str,
    gpos: u64,
    ref_codon: [u8; 3],
    reading: &str,
) -> CodonRow {
    let variants = if reading == NOT_READ_SAME_BASE {
        vec![
            RowVariant {
                chrom: chrom.to_owned(),
                pos: gpos,
                ref_: ref_codon[0],
                alt: if ref_codon[0] == b'C' { b'T' } else { b'C' },
            },
            RowVariant {
                chrom: chrom.to_owned(),
                pos: gpos,
                ref_: ref_codon[0],
                alt: if ref_codon[0] == b'A' { b'G' } else { b'A' },
            },
        ]
    } else {
        vec![
            RowVariant {
                chrom: chrom.to_owned(),
                pos: gpos,
                ref_: b'C',
                alt: b'T',
            },
            RowVariant {
                chrom: chrom.to_owned(),
                pos: gpos + 1,
                ref_: b'G',
                alt: b'A',
            },
        ]
    };
    CodonRow {
        sample: sample.to_owned(),
        gene: gene.to_owned(),
        transcript: tx.to_owned(),
        codon_pos: pos,
        ref_codon,
        ref_aa: ".".to_owned(),
        variants,
        genotypes: vec!["0/1".to_owned(), "0/1".to_owned()],
        phase_sets: vec![None, None],
        caller_phase: ".".to_owned(),
        read_counts: ".".to_owned(),
        reads_note: ".".to_owned(),
        combined_codon: ".".to_owned(),
        combined_aa: ".".to_owned(),
        effect: None,
        excluded_in_codon: None,
        lowest_af: ".".to_owned(),
        freq_tier: "none".to_owned(),
        in_file_note: ".".to_owned(),
        status: Status::NotRead,
        reading: reading.to_owned(),
    }
}

fn table_text(rows: &[CodonRow]) -> String {
    let mut buf = Vec::new();
    write_table(&mut buf, rows).unwrap();
    String::from_utf8(buf).unwrap()
}

#[test]
fn codon_table_round_trip_provenance_opt_out_and_errors() {
    // 1. Rich valid table: rare stop_gained (with in-file indel note and contradictory reads),
    //    common non-stop (omitted from shown), as_alone (counted in codons, not shown),
    //    excluded third SNV inside secondary-only gene ATP7B (chr13:51950000) on a pair row
    //    whose own variants lie outside ATP7B and whose gene label is non-ACMG,
    //    mitochondrial not_read, unsupported TGA not_read, same-base not_read.
    let rows = vec![
        make_conditional(
            "S",
            "GA",
            "ENST_A",
            141,
            "chr1",
            100,
            *b"CGT",
            *b"TGA",
            Effect::StopGained,
            "1/1",
            "1/1",
            None,
            None,
            "both_on_both",
            "0/6/6/0",
            ".",
            None,
            "0.001",
            "rare",
            IN_FILE_INDEL,
        ),
        make_conditional(
            "S",
            "GCOMMON",
            "ENST_C",
            10,
            "chr1",
            200,
            *b"GCT",
            *b"AAT",
            Effect::OtherAminoAcid,
            "0/1",
            "0/1",
            None,
            None,
            "unphased",
            ".",
            "no BAM",
            None,
            "0.25",
            "common",
            ".",
        ),
        make_conditional(
            "S",
            "GALONE",
            "ENST_L",
            15,
            "chr1",
            300,
            *b"GCT",
            *b"ACC",
            Effect::AsAlone,
            "0/1",
            "0/1",
            None,
            None,
            "unphased",
            "0/0/0/0",
            ".",
            None,
            "0.001",
            "rare",
            ".",
        ),
        // Pair row whose gene label is non-ACMG and own positions sit outside ATP7B, while
        // EXCLUDED_IN_CODON sits inside secondary-only ATP7B (chr13:51950000) across an exon boundary.
        make_conditional(
            "S",
            "OTHER_NAME",
            "ENST_OV",
            50,
            "chr13",
            51_900_000,
            *b"CCA",
            *b"TAA",
            Effect::StopGained,
            "1|0",
            "0|1",
            Some("100"),
            Some("100"),
            "opposite_copies",
            "0/5/5/0",
            ".",
            Some(ExcludedSnv {
                variant: RowVariant {
                    chrom: "chr13".to_owned(),
                    pos: 51_950_000,
                    ref_: b'A',
                    alt: b'C',
                },
                gt: "0/1".to_owned(),
            }),
            "0.001",
            "rare",
            ".",
        ),
        make_not_read(
            "S",
            "MT-ND1",
            "ENST_M",
            5,
            "chrM",
            100,
            *b"CGT",
            NOT_READ_MITO,
        ),
        make_not_read(
            "S",
            "SELENOP",
            "ENST_S",
            141,
            "chr5",
            400,
            *b"TGA",
            NOT_READ_TGA,
        ),
        make_not_read(
            "S",
            "GSAME",
            "ENST_B",
            22,
            "chr2",
            500,
            *b"CGT",
            NOT_READ_SAME_BASE,
        ),
    ];

    // Secondary findings VISIBLE: all 7 distinct codons counted, 3 not_read (including mito),
    // 2 shown (GA + OTHER_NAME), 1 common omitted, NO acmg_sf field on any row.
    let s = Sample::new("v6-visible", "S");
    put_comphet(&s, false);
    s.put(TABLE, table_text(&rows));
    let d = slivar(&s);
    assert_eq!(
        json(&get(&d, "same_codon")),
        r#"{"codons": 7, "shown": 2, "not_read": 3}"#
    );
    assert_eq!(json(&get(&d, "same_codon_common")), "1");
    assert_eq!(json(&get(&d, "same_codon_more")), "0");
    let shown_json = json(&get(&d, "same_codon_shown"));
    assert!(shown_json.contains(IN_FILE_INDEL));
    assert!(shown_json.contains("0/6/6/0"));
    assert!(shown_json.contains("chr13:51950000 A>C (0/1)"));
    assert!(!shown_json.contains("acmg_sf"));

    // Secondary findings HIDDEN: BOTH the excluded-ATP7B codon (OTHER_NAME) AND the
    // mitochondrial row (MT-ND1, withheld by hides_position) are excluded from rows and counts!
    s.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let dh = slivar(&s);
    assert_eq!(
        json(&get(&dh, "same_codon")),
        r#"{"codons": 5, "shown": 1, "not_read": 2}"#
    );
    let hidden_json = json(&get(&dh, "same_codon_shown"));
    assert!(!hidden_json.contains("OTHER_NAME"));
    assert!(!hidden_json.contains("MT-ND1"));

    // 2. Gzip-compressed table parses cleanly via og_io::reader.
    let s_gz = Sample::new("v6-gzip", "S");
    put_comphet(&s_gz, false);
    s_gz.gzip(TABLE, &table_text(&rows[..1]));
    let d_gz = slivar(&s_gz);
    assert_eq!(
        json(&get(&d_gz, "same_codon")),
        r#"{"codons": 1, "shown": 1, "not_read": 0}"#
    );

    // 3. Valid empty table (comment + header, 0 rows).
    let s_empty = Sample::new("v6-empty", "S");
    put_comphet(&s_empty, false);
    s_empty.put(TABLE, table_text(&[]));
    let d_empty = slivar(&s_empty);
    assert_eq!(
        json(&get(&d_empty, "same_codon")),
        r#"{"codons": 0, "shown": 0, "not_read": 0}"#
    );

    // 4. Absent table omits `same_codon` from summary JSON (keeping pre-feature summary goldens intact).
    let s_absent = Sample::new("v6-absent", "S");
    put_comphet(&s_absent, false);
    let d_absent = slivar(&s_absent);
    assert!(opt(&d_absent, "same_codon").is_none());

    // 5. Wrong sample fails as unavailable, keeping the rest of slivar intact.
    let s_wrong = Sample::new("v6-wrong-sample", "S");
    put_comphet(&s_wrong, false);
    let mut other_row = rows[0].clone();
    other_row.sample = "OTHER_PERSON".to_owned();
    s_wrong.put(TABLE, table_text(&[other_row]));
    let d_wrong = slivar(&s_wrong);
    assert_eq!(
        json(&get(&d_wrong, "same_codon")),
        r#"{"unavailable": "the table is of another sample"}"#
    );
    assert!(opt(&d_wrong, "prioritized").is_some());

    // 6. Unavailable table (#unavailable: ...) preserves reason and keeps slivar intact.
    let s_unavail = Sample::new("v6-unavailable", "S");
    put_comphet(&s_unavail, false);
    let mut ubuf = Vec::new();
    write_unavailable(&mut ubuf, "no Codons in the CSQ").unwrap();
    s_unavail.put(TABLE, String::from_utf8(ubuf).unwrap());
    let d_unavail = slivar(&s_unavail);
    assert_eq!(
        json(&get(&d_unavail, "same_codon")),
        r#"{"unavailable": "no Codons in the CSQ"}"#
    );

    // 7. Malformed/damaged table fails as unavailable without leaking path or sample name.
    let s_bad = Sample::new("v6-damaged", "S");
    put_comphet(&s_bad, false);
    s_bad.put(TABLE, "not a codon table\n");
    let d_bad = slivar(&s_bad);
    let Value::Str(why) = get(&get(&d_bad, "same_codon"), "unavailable") else {
        panic!("expected unavailable string");
    };
    assert!(why.starts_with("damaged table:"), "got {why}");
    assert!(!why.contains("slivar/"));

    // 8. Arbitrary #unavailable text (even mentioning an opted-out gene under --hide-secondary-findings)
    //    is rejected as damaged and never echoed into summary JSON.
    let s_arb_unavail = Sample::new("v6-arb-unavail", "S");
    put_comphet(&s_arb_unavail, false);
    s_arb_unavail.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let mut arb_buf = Vec::new();
    write_unavailable(&mut arb_buf, "BRCA1 c.123 pathogenic").unwrap();
    s_arb_unavail.put(TABLE, String::from_utf8(arb_buf).unwrap());
    let d_arb = slivar(&s_arb_unavail);
    let Value::Str(arb_why) = get(&get(&d_arb, "same_codon"), "unavailable") else {
        panic!("expected unavailable string");
    };
    assert_eq!(arb_why, "damaged table: an unknown reason for no result");
    assert!(!arb_why.contains("BRCA1"));

    // 9. Arbitrary READS_NOTE is sanitized to a fixed fallback and never echoed into summary JSON.
    let s_arb_skip = Sample::new("v6-arb-skip", "S");
    put_comphet(&s_arb_skip, false);
    let mut skip_row = rows[0].clone();
    skip_row.read_counts = ".".to_owned();
    skip_row.reads_note = "custom skip mentioning BRCA1".to_owned();
    s_arb_skip.put(TABLE, table_text(&[skip_row]));
    let d_skip = slivar(&s_arb_skip);
    let skip_json = json(&get(&d_skip, "same_codon_shown"));
    assert!(skip_json.contains("not checked (reads skipped)"));
    assert!(!skip_json.contains("BRCA1"));

    // 10. Tampered TSV (T>A changed to T>C on a CGT->TGA stop row) is rejected as damaged.
    let s_tampered = Sample::new("v6-tampered", "S");
    put_comphet(&s_tampered, false);
    let tampered_tsv = table_text(&rows[..1]).replace("chr1:102 T>A", "chr1:102 T>C");
    s_tampered.put(TABLE, tampered_tsv);
    let d_tampered = slivar(&s_tampered);
    let Value::Str(t_why) = get(&get(&d_tampered, "same_codon"), "unavailable") else {
        panic!("expected unavailable string");
    };
    assert!(t_why.starts_with("damaged table:"), "got {t_why}");
}
