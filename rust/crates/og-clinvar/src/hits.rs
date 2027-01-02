//! One row per hit of step 06's hits VCF (`og clinvar hits`).
//!
//! Columns, tab-separated, no header: STARS CHROM POS REF ALT GENOTYPE GENE
//! SIGNIFICANCE REVIEW_STATUS COMBINED_ALLELE DP GQ LOW_CONFIDENCE.
//! The optional 14th column gives the clinical confirmation reason, if any.
//!
//! With `--table`, the verb writes step 06's `<sample>_clinvar_hits.tsv`
//! instead: a header, then per hit the [`TABLE_COLUMNS`]. The first nine are
//! the record as `bcftools query` prints them (the raw GT, `.` for a missing
//! tag); the rest are this verb's own: the genotype in words, the
//! combined-allele note, DP, GQ, low confidence, the confirmation reason,
//! ClinVar's condition (CLNDN), machine-readable `PGP_PART_OF` (`part_of`), and nearby-call note (`neighbour`). A hit the reports mark low confidence, as an
//! array call or one in a combined allele, is marked the same way here.
//!
//! - STARS from [`ReviewStatus`]; GENOTYPE from [`zygosity`]; GENE the
//!   GENEINFO symbols, comma-joined (`.` when none); SIGNIFICANCE and
//!   REVIEW_STATUS are CLNSIG and CLNREVSTAT with `_` as spaces (`.` when
//!   absent); COMBINED_ALLELE from [`combined_note`].
//! - DP and GQ are FORMAT/DP and FORMAT/GQ when they are whole numbers
//!   (GQ also with a fraction, the `Type=Float` GQ FreeBayes writes), else
//!   `.`; LOW_CONFIDENCE is `yes` for array probes, when both metrics
//!   are absent, when either is below the call floor
//!   (`##PGP_CALL_FLOOR=GQ=..,DP=..`, GQ 30 and DP 10 without the line), or
//!   when [`record_doubt`] names a reason.

use std::io::{self, BufRead, Write};

use crate::hap::note_gt;
use crate::text::{info_flag, info_get, is_digits, is_quality, nth, split, underscores_as_spaces};
use crate::{
    CallFloor, ReviewStatus, SHARED_COPY, array_source, combined_note, record_doubt,
    unverified_call, zygosity,
};

/// The row of one hit record, under `floor`.
pub fn row(line: &[u8], floor: &CallFloor) -> Vec<u8> {
    row_with_source(line, floor, false, false)
}

fn row_with_source(line: &[u8], floor: &CallFloor, array: bool, show_evidence: bool) -> Vec<u8> {
    let f = split(line, b'\t');
    let (mut geneinfo, mut clnsig, mut rev): (&[u8], &[u8], &[u8]) = (b"", b"", b"");
    let (mut joined, mut part_of, mut one): (&[u8], &[u8], &[u8]) = (b"", b"", b"");
    for kv in split(nth(&f, 8), b';') {
        let Some(eq) = kv.iter().position(|&c| c == b'=') else {
            continue;
        };
        let v = &kv[eq + 1..];
        match &kv[..eq] {
            b"GENEINFO" => geneinfo = v,
            b"CLNSIG" => clnsig = v,
            b"CLNREVSTAT" => rev = v,
            b"PGP_JOINED_FROM" => joined = v,
            b"PGP_PART_OF" => part_of = v,
            b"PGP_ONE_ALLELE" => one = v,
            _ => {}
        }
    }
    let stars = ReviewStatus::parse(rev).stars();
    let genes: Vec<&[u8]> = split(geneinfo, b'|')
        .into_iter()
        .filter(|g| !g.is_empty())
        .map(|g| nth(&split(g, b':'), 1))
        .collect();
    let gene = genes.join(&b',');
    let gene = if gene.is_empty() { b".".to_vec() } else { gene };
    let sample = split(nth(&f, 10), b':');
    let gt = nth(&sample, 1);
    let (mut dp, mut gq): (&[u8], &[u8]) = (b".", b".");
    for (i, k) in split(nth(&f, 9), b':').into_iter().enumerate() {
        let v = nth(&sample, i + 1);
        if k == b"DP" && is_digits(v) {
            dp = v;
        } else if k == b"GQ" && is_quality(v) {
            gq = v;
        }
    }
    let gq_value = (gq != b".").then_some(gq);
    let dp_value = (dp != b".").then_some(dp);
    let evidence = (!gt.is_empty())
        .then(|| unverified_call(array, gq_value.is_some(), dp_value.is_some()))
        .flatten();
    let low = evidence.is_some()
        || floor.low(gq_value, dp_value)
        || record_doubt(nth(&f, 8), nth(&f, 9), nth(&f, 10)).is_some();
    let mut row = [
        stars.to_string().as_bytes(),
        nth(&f, 1),
        nth(&f, 2),
        nth(&f, 4),
        nth(&f, 5),
        &zygosity(gt),
        &gene,
        &underscores_as_spaces(clnsig),
        &underscores_as_spaces(rev),
        &combined_note(
            joined,
            part_of,
            one,
            info_flag(nth(&f, 8), SHARED_COPY),
            &note_gt(nth(&f, 9), nth(&f, 10)),
        ),
        dp,
        gq,
        if low { b"yes" } else { b"no" },
    ]
    .join(&b'\t');
    if show_evidence {
        row.push(b'\t');
        row.extend_from_slice(evidence.unwrap_or(".").as_bytes());
        row.push(b'\t');
        row.extend_from_slice(&neighbour_cell(info_get(nth(&f, 8), b"PGP_NEIGHBOUR")));
    }
    row
}

/// The nearby-call note of a `PGP_NEIGHBOUR` value, `.` when there is none.
fn neighbour_cell(tag: &[u8]) -> Vec<u8> {
    let note = if tag == b"." {
        Vec::new()
    } else {
        crate::neighbour_note(tag)
    };
    if note.is_empty() { b".".to_vec() } else { note }
}

/// The header of step 06's hits table (`--table`).
pub const TABLE_COLUMNS: [&str; 18] = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "genotype",
    "clinvar_id",
    "geneinfo",
    "clnsig",
    "clnrevstat",
    "zygosity",
    "combined_allele",
    "dp",
    "gq",
    "low_confidence",
    "confirmation",
    "clndn",
    "part_of",
    "neighbour",
];

/// One line of the hits table: the record's own nine columns, then the
/// columns of its `--with-call-evidence` row and CLNDN.
fn table_row(line: &[u8], floor: &CallFloor, array: bool) -> Vec<u8> {
    let f = split(line, b'\t');
    let info = |key: &[u8]| -> &[u8] {
        split(nth(&f, 8), b';')
            .into_iter()
            .find_map(|kv| {
                let eq = kv.iter().position(|&c| c == b'=')?;
                (&kv[..eq] == key).then(|| &kv[eq + 1..])
            })
            .filter(|v| !v.is_empty())
            .unwrap_or(b".")
    };
    let or_dot = |v: &'_ [u8]| -> Vec<u8> {
        if v.is_empty() {
            b".".to_vec()
        } else {
            v.to_vec()
        }
    };
    let gt = nth(&split(nth(&f, 10), b':'), 1);
    let evidence = row_with_source(line, floor, array, true);
    let ev = split(&evidence, b'\t');
    let mut cells: Vec<Vec<u8>> = vec![
        or_dot(nth(&f, 1)),
        or_dot(nth(&f, 2)),
        or_dot(nth(&f, 4)),
        or_dot(nth(&f, 5)),
        or_dot(gt),
        or_dot(nth(&f, 3)),
        info(b"GENEINFO").to_vec(),
        info(b"CLNSIG").to_vec(),
        info(b"CLNREVSTAT").to_vec(),
    ];
    for i in [6, 10, 11, 12, 13, 14] {
        cells.push(or_dot(nth(&ev, i)));
    }
    cells.push(info(b"CLNDN").to_vec());
    cells.push(info(b"PGP_PART_OF").to_vec());
    cells.push(neighbour_cell(info(b"PGP_NEIGHBOUR")));
    cells.join(&b'\t')
}

/// The rows of a hits VCF. A `##PGP_CALL_FLOOR=` line sets the floor for
/// the records after it.
pub fn hits(input: impl BufRead, out: &mut impl Write) -> io::Result<()> {
    write_hits(input, out, false)
}

pub(crate) fn write_hits(
    input: impl BufRead,
    out: &mut impl Write,
    show_evidence: bool,
) -> io::Result<()> {
    write_rows(input, out, |line, floor, array| {
        row_with_source(line, floor, array, show_evidence)
    })
}

/// Step 06's hits table: [`TABLE_COLUMNS`], then a line per hit.
pub fn write_table(input: impl BufRead, out: &mut impl Write) -> io::Result<()> {
    out.write_all(TABLE_COLUMNS.join("\t").as_bytes())?;
    out.write_all(b"\n")?;
    write_rows(input, out, table_row)
}

fn write_rows(
    mut input: impl BufRead,
    out: &mut impl Write,
    row: impl Fn(&[u8], &CallFloor, bool) -> Vec<u8>,
) -> io::Result<()> {
    let mut floor = CallFloor::default();
    let mut array = false;
    let mut line = Vec::new();
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.starts_with(b"##PGP_CALL_FLOOR=") {
            floor.read_line(&line);
        } else if line.starts_with(b"#") {
            array |= std::str::from_utf8(&line).is_ok_and(array_source);
        } else {
            out.write_all(&row(&line, &floor, array))?;
            out.write_all(b"\n")?;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(line: &str) -> String {
        String::from_utf8(row(line.as_bytes(), &CallFloor::default())).unwrap()
    }

    #[test]
    fn a_hit_in_thirteen_columns() {
        assert_eq!(
            r(
                "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1|B:2;CLNSIG=Likely_pathogenic;CLNREVSTAT=reviewed_by_expert_panel\tGT:GQ:DP\t0/1:20:30"
            ),
            "3\tchr1\t10\tC\tT\thet\tA,B\tLikely pathogenic\treviewed by expert panel\t.\t30\t20\tyes"
        );
    }

    #[test]
    fn missing_values_and_an_empty_gene_segment() {
        assert_eq!(
            r("chr1\t10\t.\tC\tT\t.\tPASS\t.\tGT\t1/."),
            "0\tchr1\t10\tC\tT\tone copy, other copy not called ref (1/.)\t.\t.\t.\t.\t.\t.\tyes"
        );
        assert_eq!(
            r("c\t1\t.\tC\tT\t.\t.\tGENEINFO=A:1||:3\tGT:DP\t1/1:x"),
            "0\tc\t1\tC\tT\thom\tA,\t.\t.\t.\t.\t.\tyes"
        );
    }

    #[test]
    fn array_provenance_marks_a_probe_even_with_numeric_metrics() {
        let vcf = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1\tGT:GQ:DP\t0/1:60:35\n";
        let mut out = Vec::new();
        hits(vcf.as_bytes(), &mut out).unwrap();
        assert!(out.ends_with(b"\t35\t60\tyes\n"));
    }

    #[test]
    fn optional_evidence_column_distinguishes_array_and_numeric_gq() {
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let row = "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1\tGT:GQ:DP";
        for (source, call, expected) in [
            (
                "##source=OwnGenome-chip-to-vcf\n",
                "0/1:60:35",
                crate::ARRAY_REVIEW,
            ),
            ("", "0/1:12:35", "."),
            ("", "0/1:.:.", crate::MISSING_READ_QUALITY),
        ] {
            let vcf = format!("##fileformat=VCFv4.2\n{source}{header}{row}\t{call}\n");
            let mut out = Vec::new();
            write_hits(vcf.as_bytes(), &mut out, true).unwrap();
            let out = String::from_utf8(out).unwrap();
            let columns: Vec<_> = out.trim_end().split('\t').collect();
            assert_eq!(columns.len(), 15);
            assert_eq!(&columns[12..], &["yes", expected, "."]);
            // A nearby call has its own column: the 10th stays the
            // combined-allele note, which other readers parse.
            let near = vcf.replace(
                "GENEINFO=A:1",
                "GENEINFO=A:1;PGP_NEIGHBOUR=chr1:11:A:G:1:cis:same_gene",
            );
            let mut out = Vec::new();
            write_hits(near.as_bytes(), &mut out, true).unwrap();
            let out = String::from_utf8(out).unwrap();
            let columns: Vec<_> = out.trim_end().split('\t').collect();
            assert_eq!(columns[9], ".");
            assert!(columns[14].starts_with("a called variant chr1:11 A>G"));
        }
    }

    #[test]
    fn a_failed_genotype_or_a_skewed_share_of_reads_is_low_confidence() {
        let row = |format: &str, sample: &str| {
            r(&format!(
                "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1\t{format}\t{sample}"
            ))
        };
        assert!(row("GT:GQ:DP:AD:FT", "0/1:60:40:20,20:PASS").ends_with("\t40\t60\tno"));
        assert!(row("GT:GQ:DP:AD", "0/1:60:40:34,6").ends_with("\t40\t60\tyes"));
        assert!(row("GT:GQ:DP:FT", "0/1:60:40:LowGQ").ends_with("\t40\t60\tyes"));
    }

    /// FreeBayes writes GQ as a Float. A fractional GQ is compared with the
    /// floor like a whole one, so a weak call with good depth stays low.
    #[test]
    fn a_fractional_gq_is_judged_against_the_floor() {
        let row = "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1\tGT:GQ:DP\t0/1:";
        assert!(r(&format!("{row}2.5:30")).ends_with("\t30\t2.5\tyes"));
        assert!(r(&format!("{row}29.9:30")).ends_with("\t30\t29.9\tyes"));
        assert!(r(&format!("{row}35.0:30")).ends_with("\t30\t35.0\tno"));
        // bcftools may re-encode 0.000025 as 2.5e-05: still a weak GQ.
        assert!(r(&format!("{row}2.5e-05:30")).ends_with("\t30\t2.5e-05\tyes"));
    }

    #[test]
    fn the_hits_table_keeps_the_reports_marks() {
        let vcf = "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=30,DP=10\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=Disease_A\tGT:GQ:DP\t0/1:12:35\n\
chr1\t20\t6\tG\tA\t.\tPASS\tGENEINFO=A:1;CLNSIG=Pathogenic;CLNREVSTAT=no_assertion_criteria_provided;PGP_PART_OF=chr1:20:GA:AT\tGT:GQ:DP\t0/1:50:40\n\
chr1\t30\t.\tC\tG\t.\tPASS\t.\tGT\t1/.\n";
        let mut out = Vec::new();
        write_table(vcf.as_bytes(), &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let lines: Vec<Vec<&str>> = out.lines().map(|l| l.split('\t').collect()).collect();
        assert_eq!(lines[0], TABLE_COLUMNS);
        // The nine columns of the old table come first, as bcftools query wrote them.
        assert_eq!(
            lines[1][..9],
            [
                "chr1",
                "10",
                "C",
                "T",
                "0/1",
                "5",
                "A:1",
                "Pathogenic",
                "reviewed_by_expert_panel"
            ]
        );
        // GQ 12 is under the call floor: low confidence, as in the reports.
        assert_eq!(
            lines[1][9..],
            ["het", ".", "35", "12", "yes", ".", "Disease_A", ".", "."]
        );
        assert_eq!(
            lines[2][10],
            "part of a combined allele: chr1:20 GA>AT; unphased, so the parts may sit on different haplotypes"
        );
        assert_eq!(lines[2][13], "no");
        assert_eq!(lines[2][16], "chr1:20:GA:AT");
        // No GQ or DP: low confidence with the reason; missing tags read '.'.
        assert_eq!(
            lines[3],
            [
                "chr1",
                "30",
                "C",
                "G",
                "1/.",
                ".",
                ".",
                ".",
                ".",
                "one copy, other copy not called ref (1/.)",
                ".",
                ".",
                ".",
                "yes",
                crate::MISSING_READ_QUALITY,
                ".",
                ".",
                "."
            ]
        );
        // A genotyping-array VCF marks every row for confirmation.
        let chip = vcf.replace(
            "##PGP_CALL_FLOOR=GQ=30,DP=10\n",
            "##source=OwnGenome-chip-to-vcf\n",
        );
        let mut out = Vec::new();
        write_table(chip.as_bytes(), &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        for line in out.lines().skip(1) {
            let c: Vec<&str> = line.split('\t').collect();
            assert_eq!((c[13], c[14]), ("yes", crate::ARRAY_REVIEW), "{line}");
        }
    }

    #[test]
    fn crlf_vcf_preserves_last_format_field_for_low_confidence() {
        let vcf = "##fileformat=VCFv4.2\r\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\r\n\
chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\tGT:GQ:DP\t0/1:40:4\r\n";
        let mut out = Vec::new();
        hits(vcf.as_bytes(), &mut out).unwrap();
        let line = String::from_utf8(out).unwrap();
        assert_eq!(
            line.trim_end_matches('\n'),
            "3\tchr1\t10\tC\tT\thet\tA\tPathogenic\treviewed by expert panel\t.\t4\t40\tyes"
        );
    }
}
