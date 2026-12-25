//! ClinVar's conflicting records that some labs call pathogenic: setup's
//! subset of them and step 06's table of the ones a sample carries.
//!
//! A record ClinVar labels `Conflicting_classifications_of_pathogenicity`
//! (`Conflicting_interpretations_of_pathogenicity` before 2024) is not in
//! setup's pathogenic subset, whose rule is `CLNSIG` holding `Pathogenic` or
//! `Likely_pathogenic`. When at least one lab submitted it as pathogenic or
//! likely pathogenic, a clinician would still want to see it. `CLNSIGCONF`
//! counts the submissions of each class, as in
//! `Pathogenic_(2)|Uncertain_significance_(1)` (ClinVar puts a `_` before
//! each count; a form without it reads the same).
//!
//! - [`keep`] (`og clinvar conflicting-subset`): the records of the subset,
//!   `clinvar_conflicting_plp_chr.vcf.gz`. A record of the pathogenic subset
//!   is never kept, so the two subsets share no record.
//! - [`table`] (`og clinvar conflicting-hits`): one row per carried record,
//!   with the submissions, the stars, the condition and, for a combined
//!   allele of two neighbouring calls, the note the hits table gives it
//!   ([`crate::combined_note`]), or a note that says the subset was not
//!   checked.

use std::io::{self, BufRead, Write};

use crate::text::{info_flag, info_get, is_digits, is_quality, nth, split, underscores_as_spaces};
use crate::{
    CallFloor, ReviewStatus, SHARED_COPY, array_source, combined_note, record_doubt,
    unverified_call, zygosity,
};

/// The columns of step 06's `<sample>_clinvar_conflicting.tsv`.
pub const COLUMNS: &str = "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\tcall_evidence\tcombined_allele";

/// True when `CLNSIG` is ClinVar's conflicting label (one of the `|` or
/// `/` parts, under either name).
pub fn conflicting(clnsig: &[u8]) -> bool {
    clnsig.split(|&c| c == b'|' || c == b'/').any(|t| {
        t == b"Conflicting_classifications_of_pathogenicity"
            || t == b"Conflicting_interpretations_of_pathogenicity"
    })
}

/// True when setup's pathogenic subset keeps the record: its rule is
/// `CLNSIG~"Pathogenic" || CLNSIG~"Likely_pathogenic"` (a case-sensitive
/// substring), so `pathogenicity` of the conflicting label is no match.
pub fn in_plp_subset(clnsig: &[u8]) -> bool {
    memchr::memmem::find(clnsig, b"Pathogenic").is_some()
        || memchr::memmem::find(clnsig, b"Likely_pathogenic").is_some()
}

/// True for a pathogenic or likely pathogenic class of `CLNSIGCONF`:
/// `Pathogenic`, `Likely_pathogenic`, `Pathogenic/Likely_pathogenic`, each
/// also with `,_low_penetrance`, as setup's pathogenic subset counts them.
pub fn plp_class(class: &[u8]) -> bool {
    class.split(|&c| c == b'/').any(|p| {
        let p = p.strip_suffix(b",_low_penetrance").unwrap_or(p);
        p == b"Pathogenic" || p == b"Likely_pathogenic"
    })
}

/// One part of `CLNSIGCONF` as its class and its count. ClinVar writes
/// `Pathogenic_(2)`: the `_` before the bracket is not part of the class.
/// The form without it, `Pathogenic(2)`, reads the same. A class without a
/// count, `Pathogenic` alone, is one submission.
fn class_count(part: &[u8]) -> (&[u8], Option<&[u8]>) {
    let (class, n) = match part.strip_suffix(b")").and_then(|r| {
        let open = r.iter().rposition(|&c| c == b'(')?;
        Some((&r[..open], &r[open + 1..]))
    }) {
        Some((class, n)) if is_digits(n) => (class, Some(n)),
        _ => (part, None),
    };
    (class.strip_suffix(b"_").unwrap_or(class), n)
}

/// The submissions `CLNSIGCONF` counts as pathogenic or likely pathogenic.
pub fn plp_submissions(clnsigconf: &[u8]) -> u64 {
    split(clnsigconf, b'|')
        .into_iter()
        .map(class_count)
        .filter(|(class, _)| plp_class(class))
        .map(|(_, n)| n.map_or(1, |n| crate::text::whole(n).unwrap_or(0)))
        .sum()
}

/// The submitter split as the table shows it: `Pathogenic(2),
/// Uncertain_significance(1)`, without ClinVar's `_` before each count.
fn submitter_split(clnsigconf: &[u8]) -> Vec<u8> {
    let parts: Vec<Vec<u8>> = split(clnsigconf, b'|')
        .into_iter()
        .map(|p| match class_count(p) {
            (class, Some(n)) => [class, b"(", n, b")"].concat(),
            (class, None) => class.to_vec(),
        })
        .collect();
    parts.join(&b", "[..])
}

/// True when the subset keeps the record whose INFO column this is: a
/// conflicting record with at least one pathogenic or likely pathogenic
/// submission, that the pathogenic subset does not hold.
pub fn keep(info: &[u8]) -> bool {
    let clnsig = info_get(info, b"CLNSIG");
    conflicting(clnsig)
        && !in_plp_subset(clnsig)
        && plp_submissions(info_get(info, b"CLNSIGCONF")) > 0
}

/// `og clinvar conflicting-subset`: the header of a ClinVar VCF as it is,
/// then the records [`keep`] keeps.
pub fn subset(mut input: impl BufRead, out: &mut impl Write) -> io::Result<()> {
    let mut line = Vec::new();
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(&line);
        let body = body.strip_suffix(b"\r").unwrap_or(body);
        if body.is_empty() {
            continue;
        }
        if body.starts_with(b"#") || keep(nth(&split(body, b'\t'), 8)) {
            out.write_all(body)?;
            out.write_all(b"\n")?;
        }
    }
}

/// ClinVar's placeholders for a submission that names no condition.
fn placeholder(name: &[u8]) -> bool {
    let n = name.to_ascii_lowercase();
    matches!(n.as_slice(), b"" | b"not provided" | b"not specified")
}

/// The condition columns of a record: the names `CLNDN` gives (`_` read as
/// a space), joined by ` / `, ClinVar's placeholders left out; and the
/// database ids `CLNDISDB` gives for those conditions and for a condition
/// with ids and no name, comma-joined without repeats. `.` for none.
/// The run summary words a P/LP hit's condition the same way.
pub fn condition(clndn: &[u8], clndisdb: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let list = |v: &[u8]| -> Vec<Vec<u8>> {
        if v.is_empty() || v == b"." {
            Vec::new()
        } else {
            split(v, b'|').into_iter().map(<[u8]>::to_vec).collect()
        }
    };
    let (names, dbs) = (list(clndn), list(clndisdb));
    let mut named: Vec<Vec<u8>> = Vec::new();
    let mut ids: Vec<Vec<u8>> = Vec::new();
    for i in 0..names.len().max(dbs.len()) {
        let name: Vec<u8> = names
            .get(i)
            .map(|n| {
                n.iter()
                    .map(|&c| if c == b'_' { b' ' } else { c })
                    .collect::<Vec<u8>>()
                    .trim_ascii()
                    .to_vec()
            })
            .filter(|n| n != b".")
            .unwrap_or_default();
        if !name.is_empty() && placeholder(&name) {
            continue;
        }
        if !name.is_empty() {
            named.push(name);
        }
        for id in dbs.get(i).map(|d| split(d, b',')).unwrap_or_default() {
            let id = id.trim_ascii();
            if !id.is_empty() && id != b"." && !ids.iter().any(|x| x == id) {
                ids.push(id.to_vec());
            }
        }
    }
    let join = |v: Vec<Vec<u8>>, sep: &[u8]| {
        if v.is_empty() {
            b".".to_vec()
        } else {
            v.join(sep)
        }
    };
    (join(named, b" / "), join(ids, b","))
}

/// The row of one carried record of the annotated subset, under `floor`.
/// `array` (the sample VCF comes from a genotyping array) or a call with
/// neither GQ nor DP makes the row low confidence with the reason in
/// `call_evidence`, as the hits table does ([`unverified_call`]).
pub fn row(line: &[u8], floor: &CallFloor, array: bool) -> Vec<u8> {
    let f = split(line, b'\t');
    let info = nth(&f, 8);
    let get = |k: &[u8]| info_get(info, k);
    let genes: Vec<&[u8]> = split(get(b"GENEINFO"), b'|')
        .into_iter()
        .filter(|g| !g.is_empty())
        .map(|g| nth(&split(g, b':'), 1))
        .collect();
    let gene = genes.join(&b',');
    let gene = if gene.is_empty() { b".".to_vec() } else { gene };
    let id = nth(&f, 3);
    let rev = get(b"CLNREVSTAT");
    let conf = get(b"CLNSIGCONF");
    let submissions = if conf.is_empty() {
        b".".to_vec()
    } else {
        submitter_split(conf)
    };
    let (names, ids) = condition(get(b"CLNDN"), get(b"CLNDISDB"));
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
    let (gq_value, dp_value) = ((gq != b".").then_some(gq), (dp != b".").then_some(dp));
    let evidence = (!gt.is_empty())
        .then(|| unverified_call(array, gq_value.is_some(), dp_value.is_some()))
        .flatten();
    let low = evidence.is_some()
        || floor.low(gq_value, dp_value)
        || record_doubt(info, nth(&f, 9), nth(&f, 10)).is_some();
    [
        nth(&f, 1),
        nth(&f, 2),
        nth(&f, 4),
        nth(&f, 5),
        &zygosity(gt),
        &gene,
        if id.is_empty() { &b"."[..] } else { id },
        ReviewStatus::parse(rev).stars().to_string().as_bytes(),
        &underscores_as_spaces(rev),
        &submissions,
        plp_submissions(conf).to_string().as_bytes(),
        &names,
        &ids,
        dp,
        gq,
        if low { b"yes" } else { b"no" },
        evidence.unwrap_or(".").as_bytes(),
        &combined_note(
            get(b"PGP_JOINED_FROM"),
            b"",
            b"",
            info_flag(info, SHARED_COPY),
            gt,
        ),
    ]
    .join(&b'\t')
}

/// `og clinvar conflicting-hits`: the header, then one row per record of
/// the annotated subset hits. `skip` (why the subset was not checked) gives
/// a first line `# not checked: <why>`, the header and no row, so a missing
/// subset never reads as zero hits. A header line that marks a genotyping
/// array ([`array_source`]) holds every row for clinical confirmation.
pub fn table(
    input: Option<impl BufRead>,
    skip: Option<&str>,
    floor: &CallFloor,
    out: &mut impl Write,
) -> io::Result<()> {
    if let Some(why) = skip {
        writeln!(out, "# not checked: {why}")?;
    }
    writeln!(out, "{COLUMNS}")?;
    let Some(mut input) = input else {
        return Ok(());
    };
    let mut line = Vec::new();
    let mut array = false;
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(&line);
        let body = body.strip_suffix(b"\r").unwrap_or(body);
        if body.starts_with(b"#") {
            array |= std::str::from_utf8(body).is_ok_and(array_source);
        } else if !body.is_empty() {
            out.write_all(&row(body, floor, array))?;
            out.write_all(b"\n")?;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "##fileformat=VCFv4.1\n##fileDate=20261101\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn rec(pos: u32, info: &str) -> String {
        format!("chr22\t{pos}\t{pos}\tC\tT\t.\t.\t{info}\n")
    }

    fn run_subset(vcf: &str) -> String {
        let mut out = Vec::new();
        subset(vcf.as_bytes(), &mut out).unwrap();
        String::from_utf8(out).unwrap()
    }

    /// Records of NCBI's ClinVar release of 2026-11-22 (public), with the
    /// INFO tags this module reads copied as ClinVar writes them: a class,
    /// `_`, then its count in brackets.
    const REAL: [&str; 7] = [
        "1\t930200\t1043045\tG\tA\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Uncertain_significance_(1)|Likely_benign_(2);GENEINFO=SAMD11:148398\n",
        "1\t1435945\t1264926\tC\tCCGGGCGGGGGCG\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=VUS-mid_(1)|Benign_(1);GENEINFO=VWA1:64856\n",
        "1\t196725256\t1696102\tG\tA\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Likely_pathogenic,_low_penetrance_(1)|Uncertain_significance_(1);GENEINFO=CFH:3075\n",
        "1\t201364335\t181617\tC\tT\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(2)|Likely_pathogenic_(8)|Uncertain_significance_(3)|VUS-mid_(1);GENEINFO=TNNT2:7139\n",
        "1\t207757204\t4291205\tT\tC\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic,_low_penetrance_(1)|Uncertain_significance_(1);GENEINFO=CD46:4179\n",
        "9\t34648896\t2580245\tT\tC\t.\t.\tCLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Likely_pathogenic_(1)|Benign_(1);GENEINFO=GALT:2592\n",
        "22\t19177779\t42196\tC\tT\t.\t.\tCLNDISDB=MONDO:MONDO:0014072,MedGen:C5574940,OMIM:615182,Orphanet:356978|MedGen:C3661900;CLNDN=D,L-2-hydroxyglutaric_aciduria|not_provided;CLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(2)|Uncertain_significance_(1);GENEINFO=SLC25A1:6576\n",
    ];

    /// ClinVar's own syntax: the records with a P/LP submission are kept
    /// (low penetrance too), the two with only benign and uncertain ones
    /// are dropped, and a plain pathogenic record stays out (the pathogenic
    /// subset holds it).
    #[test]
    fn the_subset_reads_clinvar_s_own_syntax() {
        let plain = "22\t20982374\t3238279\tG\tA\t.\t.\tCLNREVSTAT=criteria_provided,_single_submitter;CLNSIG=Pathogenic;GENEINFO=LZTR1:8216|LOC130067016:130067016\n";
        let got = run_subset(&format!("{HEAD}{}{plain}", REAL.concat()));
        assert_eq!(got, format!("{HEAD}{}", REAL[2..].concat()));
        for (rec, n) in REAL.iter().zip([0, 0, 1, 10, 1, 1, 2]) {
            let info = rec.trim_end().split('\t').nth(7).unwrap();
            assert_eq!(
                plp_submissions(info_get(info.as_bytes(), b"CLNSIGCONF")),
                n,
                "{info}"
            );
        }
    }

    /// The plan's fixture in the hand-made form, without ClinVar's `_`
    /// before the count, still parses, alone and beside the real form.
    #[test]
    fn the_subset_keeps_conflicting_records_with_a_plp_submission() {
        let kept = rec(
            100,
            "CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(2)|Uncertain_significance(1);CLNREVSTAT=criteria_provided,_conflicting_classifications",
        );
        let benign = rec(
            200,
            "CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Benign(1)|Uncertain_significance(3)",
        );
        let plain = rec(
            300,
            "CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
        );
        let got = run_subset(&format!("{HEAD}{kept}{benign}{plain}"));
        assert_eq!(got, format!("{HEAD}{kept}"));
        assert_eq!(
            plp_submissions(b"Pathogenic(2)|Likely_pathogenic_(1)|Uncertain_significance_(1)"),
            3
        );
    }

    #[test]
    fn the_older_label_and_every_plp_class_count() {
        for (conf, n) in [
            ("Likely_pathogenic_(1)|Benign_(4)", 1),
            (
                "Pathogenic/Likely_pathogenic_(3)|Uncertain_significance_(1)",
                3,
            ),
            ("Pathogenic,_low_penetrance_(1)|Likely_benign_(1)", 1),
            ("Likely_pathogenic,_low_penetrance_(1)|Likely_benign_(1)", 1),
            ("Pathogenic_(2)|Likely_pathogenic_(1)|Benign_(1)", 3),
            ("Likely_benign_(2)|Uncertain_significance_(1)", 0),
            ("VUS-high_(1)|Likely_risk_allele_(1)", 0),
            ("Pathogenic|Benign_(1)", 1),
            ("Pathogenic_|Benign_(1)", 1),
            ("", 0),
        ] {
            assert_eq!(plp_submissions(conf.as_bytes()), n, "{conf}");
        }
        // Releases from before 2024: the older label, no `_` before the count.
        let old = "CLNSIG=Conflicting_interpretations_of_pathogenicity;CLNSIGCONF=Likely_pathogenic(1)|Benign(1)";
        assert!(keep(old.as_bytes()));
        // A conflicting record with no CLNSIGCONF cannot show a P/LP lab.
        assert!(!keep(
            b"CLNSIG=Conflicting_classifications_of_pathogenicity"
        ));
        // A CLNSIG the pathogenic subset also matches is left to it.
        assert!(!keep(
            b"CLNSIG=Conflicting_classifications_of_pathogenicity|Pathogenic;CLNSIGCONF=Pathogenic_(1)"
        ));
        // Another label beside the conflicting one does not hide it.
        assert!(keep(
            b"CLNSIG=Conflicting_classifications_of_pathogenicity|risk_factor;CLNSIGCONF=Likely_pathogenic_(1)|Benign_(1)"
        ));
        // Uncertain alone is not conflicting.
        assert!(!keep(
            b"CLNSIG=Uncertain_significance;CLNSIGCONF=Pathogenic_(1)"
        ));
    }

    /// The submitter split drops ClinVar's `_` before each count, so it
    /// reads `Pathogenic(2), Uncertain_significance(1)`, in either form.
    #[test]
    fn a_carried_record_in_seventeen_columns() {
        let real = REAL[6].trim_end().replacen("22\t", "chr22\t", 1);
        let line = format!("{real}\tGT:GQ:DP\t0/1:20:30");
        let got = String::from_utf8(row(line.as_bytes(), &CallFloor::default(), false)).unwrap();
        assert_eq!(
            got,
            "chr22\t19177779\tC\tT\thet\tSLC25A1\t42196\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\tD,L-2-hydroxyglutaric aciduria\tMONDO:MONDO:0014072,MedGen:C5574940,OMIM:615182,Orphanet:356978\t30\t20\tyes\t.\t."
        );
        assert_eq!(got.split('\t').count(), COLUMNS.split('\t').count());
        let old = line.replace(
            "Pathogenic_(2)|Uncertain_significance_(1)",
            "Pathogenic(2)|Uncertain_significance(1)",
        );
        assert_eq!(
            String::from_utf8(row(old.as_bytes(), &CallFloor::default(), false)).unwrap(),
            got
        );
    }

    /// A conflicting record is not always 1 star: each row keeps its own
    /// review status and the stars ClinVar gives it (0 without assertion
    /// criteria, 3 after expert-panel review).
    #[test]
    fn each_row_keeps_its_own_review_status() {
        let real = REAL[6].trim_end().replacen("22\t", "chr22\t", 1);
        for (status, stars, words) in [
            (
                "criteria_provided,_conflicting_classifications",
                "1",
                "criteria provided, conflicting classifications",
            ),
            (
                "no_assertion_criteria_provided",
                "0",
                "no assertion criteria provided",
            ),
            ("reviewed_by_expert_panel", "3", "reviewed by expert panel"),
        ] {
            let rec = real.replace(
                "CLNREVSTAT=criteria_provided,_conflicting_classifications",
                &format!("CLNREVSTAT={status}"),
            );
            let line = format!("{rec}\tGT:GQ:DP\t0/1:40:30");
            let got =
                String::from_utf8(row(line.as_bytes(), &CallFloor::default(), false)).unwrap();
            let f: Vec<&str> = got.split('\t').collect();
            assert_eq!((f[7], f[8]), (stars, words), "{status}");
        }
    }

    /// A fractional GQ (FreeBayes's Float) is judged against the floor.
    #[test]
    fn a_fractional_gq_is_judged_against_the_floor() {
        let real = REAL[6].trim_end().replacen("22\t", "chr22\t", 1);
        // bcftools may re-encode 0.000025 as 2.5e-05: a GQ, and a weak one.
        for (gq, low) in [("2.5", "yes"), ("2.5e-05", "yes"), ("35.0", "no")] {
            let line = format!("{real}\tGT:GQ:DP\t0/1:{gq}:30");
            let got =
                String::from_utf8(row(line.as_bytes(), &CallFloor::default(), false)).unwrap();
            assert!(
                got.ends_with(&format!("\t30\t{gq}\t{low}\t.\t.")),
                "GQ {gq}: {got}"
            );
        }
    }

    #[test]
    fn a_missing_subset_is_not_zero_rows() {
        let mut out = Vec::new();
        table(
            None::<&[u8]>,
            Some("run setup.sh --refresh clinvar"),
            &CallFloor::default(),
            &mut out,
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            format!("# not checked: run setup.sh --refresh clinvar\n{COLUMNS}\n")
        );
        let mut out = Vec::new();
        table(Some(HEAD.as_bytes()), None, &CallFloor::default(), &mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), format!("{COLUMNS}\n"));
    }

    #[test]
    fn conditions_drop_placeholders_and_repeats() {
        assert_eq!(
            condition(
                b"not_provided|Long_QT_syndrome_1",
                b"MedGen:CN517202|OMIM:192500,OMIM:192500"
            ),
            (b"Long QT syndrome 1".to_vec(), b"OMIM:192500".to_vec())
        );
        assert_eq!(condition(b"", b""), (b".".to_vec(), b".".to_vec()));
        assert_eq!(
            condition(b"", b"OMIM:1"),
            (b".".to_vec(), b"OMIM:1".to_vec())
        );
    }

    #[test]
    fn crlf_vcf_preserves_last_format_field_for_low_confidence() {
        let vcf = "##fileformat=VCFv4.2\r\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\r\n\
chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(1),Benign(1);CLNREVSTAT=criteria_provided,_conflicting_classifications\tGT:GQ:DP\t0/1:40:4\r\n";
        let mut out = Vec::new();
        table(Some(vcf.as_bytes()), None, &CallFloor::default(), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let row = text.lines().nth(1).unwrap();
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[cols.len() - 5], "4", "DP column: {row}");
        assert_eq!(cols[cols.len() - 4], "40", "GQ column: {row}");
        assert_eq!(cols[cols.len() - 3], "yes", "low_confidence column: {row}");
        assert_eq!(cols[cols.len() - 2], ".", "call_evidence column: {row}");
        assert_eq!(cols[cols.len() - 1], ".", "combined_allele column: {row}");
    }

    /// The low_confidence and call_evidence cells of each row of `vcf`.
    fn held(vcf: &str) -> Vec<(String, String)> {
        let mut out = Vec::new();
        table(Some(vcf.as_bytes()), None, &CallFloor::default(), &mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|r| {
                let c: Vec<&str> = r.split('\t').collect();
                (c[c.len() - 3].to_owned(), c[c.len() - 2].to_owned())
            })
            .collect()
    }

    const CONF: &str = "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1;CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(1)|Benign_(1);CLNREVSTAT=criteria_provided,_conflicting_classifications";

    /// A failed genotype or a skewed share of reads, as in the hits table.
    #[test]
    fn a_call_in_doubt_is_low_confidence() {
        let low = |format: &str, sample: &str| {
            let line = format!("chr22\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1\t{format}\t{sample}");
            let row = row(line.as_bytes(), &CallFloor::default(), false);
            let row = String::from_utf8(row).unwrap();
            row.split('\t').nth(15).unwrap().to_owned()
        };
        assert_eq!(low("GT:GQ:DP:AD:FT", "0/1:60:40:20,20:PASS"), "no");
        assert_eq!(low("GT:GQ:DP:AD", "0/1:60:40:34,6"), "yes");
        assert_eq!(low("GT:GQ:DP:FT", "0/1:60:40:LowGQ"), "yes");
    }

    /// A genotyping array's call is held for clinical confirmation even with
    /// GQ and DP above the floor, as in the hits table: array calls of rare
    /// variants are mostly false positives.
    #[test]
    fn an_array_call_is_held_for_confirmation() {
        for source in [
            "##source=OwnGenome-chip-to-vcf",
            "##PGP_SOURCE=genotyping_array",
        ] {
            let vcf = format!(
                "##fileformat=VCFv4.2\n{source}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{CONF}\tGT:GQ:DP\t0/1:99:40\n"
            );
            assert_eq!(
                held(&vcf),
                [("yes".to_owned(), crate::ARRAY_REVIEW.to_owned())],
                "{source}"
            );
        }
    }

    /// A call with neither GQ nor DP is held for confirmation; one with a
    /// metric above the floor is not.
    #[test]
    fn a_call_without_gq_or_dp_is_held_for_confirmation() {
        let head =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
        assert_eq!(
            held(&format!(
                "{head}{CONF}\tGT:GQ:DP\t0/1:.:.\n{CONF}\tGT\t0/1\n"
            )),
            [
                ("yes".to_owned(), crate::MISSING_READ_QUALITY.to_owned()),
                ("yes".to_owned(), crate::MISSING_READ_QUALITY.to_owned()),
            ]
        );
        assert_eq!(
            held(&format!("{head}{CONF}\tGT:GQ:DP\t0/1:.:40\n")),
            [("no".to_owned(), ".".to_owned())]
        );
    }

    /// A combined allele of two neighbouring calls (step 06's
    /// `PGP_JOINED_FROM`) matched to a conflicting record keeps the note
    /// the hits table gives it: two unphased het parts may sit on
    /// different haplotypes, so the allele may not exist at all.
    #[test]
    fn a_combined_allele_keeps_its_note() {
        let line = |gt: &str| {
            format!(
                "chr22\t30000203\t42\tTGTAAT\tAGTAAC\t.\tPASS\t\
PGP_JOINED_FROM=chr22:30000203:T:A|chr22:30000208:T:C;GENEINFO=SYNTH:1;\
CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(1)|Uncertain_significance_(1);\
CLNREVSTAT=criteria_provided,_conflicting_classifications\tGT:GQ:DP\t{gt}:40:30"
            )
        };
        let note = |gt: &str| {
            let got =
                String::from_utf8(row(line(gt).as_bytes(), &CallFloor::default(), false)).unwrap();
            assert_eq!(
                got.split('\t').count(),
                COLUMNS.split('\t').count(),
                "{got}"
            );
            got.rsplit('\t').next().unwrap().to_owned()
        };
        assert_eq!(
            note("0/1"),
            "combined allele of chr22:30000203 T>A + chr22:30000208 T>C; unphased, so the parts may sit on different haplotypes"
        );
        assert_eq!(
            note("0|1"),
            "combined allele of chr22:30000203 T>A + chr22:30000208 T>C"
        );
        // A hom alt part and a het part share a copy: nothing to phase.
        let shared = line("0/1").replace(";GENEINFO=", ";PGP_SHARED_COPY;GENEINFO=");
        let got = String::from_utf8(row(shared.as_bytes(), &CallFloor::default(), false)).unwrap();
        assert!(
            got.ends_with("\tcombined allele of chr22:30000203 T>A + chr22:30000208 T>C"),
            "{got}"
        );
        let plain =
            line("0/1").replace("PGP_JOINED_FROM=chr22:30000203:T:A|chr22:30000208:T:C;", "");
        let got = String::from_utf8(row(plain.as_bytes(), &CallFloor::default(), false)).unwrap();
        assert!(got.ends_with("\tno\t.\t."), "{got}");
    }
}
