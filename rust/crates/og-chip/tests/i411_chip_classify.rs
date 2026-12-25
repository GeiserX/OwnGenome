//! Issue #411, the CHIP classes and statuses of `og chip report`.
//!
//! Before the fix:
//! - a call under the 2% VAF that defines CHIP still read `chip`, though
//!   the step and its doc said CHIP starts at 2%;
//! - a passing call whose reads fit an inherited heterozygous variant as
//!   well as a clone (10 of 30 reads, under the 35% cut) read `chip` with
//!   nothing to say so, and the summary line counted it like any other;
//! - a `chip` row and the summary line named the result CHIP, a clinical
//!   category that needs a blood count and a doctor, with no word that it
//!   is a possible finding only;
//! - ASXL1 counted a truncating change in any exon, where the CHIP studies
//!   count the ones in its last two exons (12 and 13 of the MANE Select
//!   transcript).
//! - SF3B1 counted missense changes at K700 only, so a K666 change (K666N,
//!   K666T and others), a recurrent SF3B1 hotspot in myelodysplasia and in
//!   the CHIP variant lists, read `other_change`.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

static N: AtomicUsize = AtomicUsize::new(0);

const TABLE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../assets/chip_genes.tsv"
);
const DNMT3A: &str = "ENST00000321117";
const ASXL1: &str = "ENST00000375687";
const SF3B1: &str = "ENST00000335508";
/// ASXL1's MANE Select exons in Ensembl 116 (chr20, + strand).
const ASXL1_EXONS: [(u64, u64); 13] = [
    (32_358_331, 32_358_832),
    (32_366_384, 32_366_466),
    (32_367_727, 32_367_729),
    (32_369_015, 32_369_123),
    (32_428_128, 32_428_248),
    (32_428_325, 32_428_422),
    (32_429_338, 32_429_431),
    (32_429_901, 32_430_053),
    (32_431_321, 32_431_484),
    (32_431_583, 32_431_679),
    (32_432_880, 32_432_985),
    (32_433_284, 32_433_917),
    (32_434_432, 32_439_319),
];

fn gff() -> String {
    let mut s = "##gff-version 3\n".to_owned();
    s += "chr2\tensembl\tgene\t25234000\t25240300\t.\t-\t.\tID=gene:DNMT3A;Name=DNMT3A\n";
    s += &format!(
        "chr2\tensembl\tmRNA\t25234000\t25240300\t.\t-\t.\tID=transcript:{DNMT3A};Parent=gene:DNMT3A;transcript_id={DNMT3A}\n"
    );
    s += &format!(
        "chr2\tensembl\texon\t25234000\t25234500\t.\t-\t.\tParent=transcript:{DNMT3A};rank=23\n###\n"
    );
    // One SF3B1 exon (chr2, - strand) around codons 666 and 700.
    s += "chr2\tensembl\tgene\t197401900\t197402800\t.\t-\t.\tID=gene:SF3B1;Name=SF3B1\n";
    s += &format!(
        "chr2\tensembl\tmRNA\t197401900\t197402800\t.\t-\t.\tID=transcript:{SF3B1};Parent=gene:SF3B1;transcript_id={SF3B1}\n"
    );
    s += &format!(
        "chr2\tensembl\texon\t197401900\t197402800\t.\t-\t.\tParent=transcript:{SF3B1};rank=15\n###\n"
    );
    s += "chr20\tensembl\tgene\t32358331\t32439319\t.\t+\t.\tID=gene:ASXL1;Name=ASXL1\n";
    s += &format!(
        "chr20\tensembl\tmRNA\t32358331\t32439319\t.\t+\t.\tID=transcript:{ASXL1};Parent=gene:ASXL1;transcript_id={ASXL1}\n"
    );
    for (i, (a, b)) in ASXL1_EXONS.iter().enumerate() {
        s += &format!(
            "chr20\tensembl\texon\t{a}\t{b}\t.\t+\t.\tParent=transcript:{ASXL1};rank={}\n",
            i + 1
        );
    }
    s + "###\n"
}

/// One bcftools query line: a call with its reads.
fn line(
    chrom: &str,
    pos: u64,
    csq: &str,
    gene: &str,
    tx: &str,
    aa: &str,
    (ad, af, dp): (&str, &str, &str),
) -> String {
    format!(
        "{chrom}\t{pos}\tC\tT\tPASS\t{csq}|{gene}|{tx}|protein_coding|+|{aa}|{pos}C>T\t{ad}\t{af}\t{dp}\n"
    )
}

/// DNMT3A R882H with these reads.
fn r882(ad: &str, af: &str, dp: &str) -> String {
    line(
        "chr2",
        25_234_373,
        "missense",
        "DNMT3A",
        DNMT3A,
        "882R>882H",
        (ad, af, dp),
    )
}

/// `og chip report` on the calls: its stdout and its rows by column.
fn report(calls: &str) -> (String, Vec<HashMap<String, String>>) {
    run(calls, TABLE, "", "", &[])
}

/// `og chip report` with another gene table, more GFF and BED lines, and
/// more arguments.
fn run(
    calls: &str,
    table: &str,
    more_gff: &str,
    more_bed: &str,
    extra: &[&str],
) -> (String, Vec<HashMap<String, String>>) {
    let n = N.fetch_add(1, Ordering::Relaxed);
    let dir: PathBuf =
        std::env::temp_dir().join(format!("og-chip-classify-{}-{n}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let put = |f: &str, body: &str| {
        let p = dir.join(f);
        fs::write(&p, body).unwrap();
        p.to_str().unwrap().to_owned()
    };
    let gff = put("chip.gff3", &(gff() + more_gff));
    let bed = put(
        "chip.bed",
        &("chr2\t25233990\t25234510\tDNMT3A\nchr20\t32434421\t32439319\tASXL1\n".to_owned()
            + more_bed),
    );
    let calls = put("calls.tsv", calls);
    let depth = put("depth.tsv", "");
    let out = dir.join("S_chip.tsv").to_str().unwrap().to_owned();
    let dout = dir.join("S_chip_depth.tsv").to_str().unwrap().to_owned();
    let mut args: Vec<String> = [
        "--genes",
        table,
        "--gff",
        &gff,
        "--bed",
        &bed,
        "--calls",
        &calls,
        "--depth",
        &depth,
        "--sample",
        "S",
        "--out",
        &out,
        "--depth-out",
        &dout,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    args.extend(extra.iter().map(|s| (*s).to_owned()));
    let (mut so, mut se) = (Vec::new(), Vec::new());
    let code = og_chip::cli("report", &args, &mut so, &mut se);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&se));
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows = lines
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
                .collect()
        })
        .collect();
    let _ = fs::remove_dir_all(&dir);
    (String::from_utf8(so).unwrap(), rows)
}

fn one(calls: &str) -> HashMap<String, String> {
    let (_, mut rows) = report(calls);
    assert_eq!(rows.len(), 1, "{rows:?}");
    rows.remove(0)
}

#[test]
fn red_first_a_call_under_2_percent_is_not_counted() {
    // 1% of 600 reads: 6 reads, enough support, but under the 2% of CHIP.
    let r = one(&r882("594,6", "0.010", "600"));
    assert_eq!(r["status"], "low_vaf", "{r:?}");
    assert_eq!(r["class"], "missense", "the class still says what it is");
    assert!(r["note"].contains("under the 2% VAF"), "{r:?}");
    // Just under and at the floor.
    assert_eq!(one(&r882("589,11", "0.019", "600"))["status"], "low_vaf");
    assert_eq!(one(&r882("588,12", "0.020", "600"))["status"], "chip");
    // The VAF from AD when AF is missing: 10 of 1000 reads is 1%.
    assert_eq!(one(&r882("990,10", ".", "1000"))["status"], "low_vaf");
    let (out, _) = report(&r882("594,6", "0.010", "600"));
    assert!(out.starts_with("S: 0 CHIP calls "), "{out}");
}

#[test]
fn red_first_a_call_that_fits_an_inherited_variant_keeps_chip_with_a_note() {
    // 10 of 30 reads: P(X <= 10) is 0.049 for a heterozygous variant.
    let r = one(&r882("20,10", "0.333", "30"));
    assert_eq!(r["status"], "chip", "no new status: {r:?}");
    assert!(
        r["note"].contains("10 of 30 reads also fit an inherited heterozygous variant"),
        "{r:?}"
    );
    // 9 of 30 reads: 0.021, still a fit.
    let r = one(&r882("21,9", "0.300", "30"));
    assert_eq!(r["status"], "chip");
    assert!(r["note"].contains("9 of 30 reads also fit"), "{r:?}");
    // From 25% VAF the sentence comes at any depth: 26 of 80 reads (32.5%)
    // fail the binomial (0.0012), but an inherited variant read there is
    // common, as real heterozygous fractions spread wider than a binomial.
    let r = one(&r882("54,26", "0.325", "80"));
    assert_eq!(r["status"], "chip");
    assert!(
        r["note"].contains("26 of 80 reads also fit an inherited heterozygous variant"),
        "{r:?}"
    );
    // 13 of 40 still fits the binomial.
    assert!(one(&r882("27,13", "0.325", "40"))["note"].contains("13 of 40 reads also fit"));
    // 6 of 46 reads: 0.0000009, a clone; 8 of 40: 0.00011; 8 of 80 (10%).
    for (ad, af, dp) in [
        ("40,6", "0.130", "46"),
        ("32,8", "0.200", "40"),
        ("72,8", "0.100", "80"),
    ] {
        let r = one(&r882(ad, af, dp));
        assert_eq!(r["status"], "chip");
        assert!(!r["note"].contains("inherited"), "{r:?}");
    }
    // The summary line counts the calls that fit apart.
    let calls = r882("20,10", "0.333", "30")
        + &line(
            "chr2",
            25_234_374,
            "missense",
            "DNMT3A",
            DNMT3A,
            "882R>882C",
            ("40,6", "0.130", "46"),
        );
    let (out, rows) = report(&calls);
    assert_eq!(rows.len(), 2);
    assert!(
        out.starts_with("S: 2 CHIP calls in 13 genes (possible clonal haematopoiesis, not a diagnosis; 1 of them also fits an inherited variant; 0 other protein changes listed, not counted)\n"),
        "{out}"
    );
    let (out, _) = report(&r882("40,6", "0.130", "46"));
    assert!(
        !out.contains("fits an inherited"),
        "only when one fits: {out}"
    );
}

#[test]
fn red_first_a_chip_row_says_it_is_a_possible_finding_not_a_diagnosis() {
    let r = one(&r882("40,6", "0.130", "46"));
    assert_eq!(r["status"], "chip");
    assert_eq!(
        r["note"],
        "possible clonal haematopoiesis (not a diagnosis): hotspot R882"
    );
    let (out, _) = report(&r882("40,6", "0.130", "46"));
    assert!(
        out.starts_with(
            "S: 1 CHIP call in 13 genes (possible clonal haematopoiesis, not a diagnosis; "
        ),
        "{out}"
    );
}

#[test]
fn high_fraction_r882h_keeps_its_codon_and_origin_caution() {
    let r = one(&r882("20,19", "0.48", "39"));
    assert_eq!(r["status"], "high_fraction_hotspot");
    assert_eq!(r["protein_change"], "R882H");
    assert!(
        r["note"].contains("hotspot R882") && r["note"].contains("origin unresolved"),
        "{r:?}"
    );
}

#[test]
fn high_fraction_germline_filter_alone_permits_review_but_no_other_failure_does() {
    for (filter, expected) in [
        ("germline", "high_fraction_hotspot"),
        ("germline;weak_evidence", "filtered"),
        ("strand_bias", "filtered"),
    ] {
        let r = one(&r882("20,19", "0.48", "39").replace("PASS", filter));
        assert_eq!(r["filter"], filter);
        assert_eq!(r["status"], expected, "{r:?}");
    }
}

#[test]
fn red_first_asxl1_counts_truncating_changes_in_its_last_two_exons() {
    let table = fs::read_to_string(TABLE).unwrap();
    let row: Vec<&str> = table
        .lines()
        .find(|l| l.starts_with("ASXL1\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(&row[1..3], ["exons:12-13", "none"], "{row:?}");
    let asxl1 = |pos: u64, csq: &str, aa: &str| {
        one(&line(
            "chr20",
            pos,
            csq,
            "ASXL1",
            ASXL1,
            aa,
            ("40,6", "0.130", "46"),
        ))
    };
    // G646fs (c.1934dupG), the ASXL1 hotspot, in exon 13.
    let r = asxl1(32_434_638, "frameshift", "645G>645GX");
    assert_eq!(
        (r["status"].as_str(), r["exon"].as_str()),
        ("chip", "13"),
        "{r:?}"
    );
    let r = asxl1(32_433_500, "stop_gained", "500R>500*");
    assert_eq!(
        (r["status"].as_str(), r["exon"].as_str()),
        ("chip", "12"),
        "{r:?}"
    );
    // A stop in exon 5 is listed, not counted.
    let r = asxl1(32_428_200, "stop_gained", "120R>120*");
    assert_eq!(
        (r["status"].as_str(), r["exon"].as_str()),
        ("other_change", "5"),
        "{r:?}"
    );
    assert!(r["note"].contains("the table counts exons 12-13"), "{r:?}");
}

#[test]
fn the_germline_fit_is_a_binomial_tail_at_half() {
    use og_chip::report::{fits_inherited, het_lower_tail};
    let near = |a: f64, b: f64| (a - b).abs() < 1e-4;
    assert!(
        near(het_lower_tail(10, 30), 0.04937),
        "{}",
        het_lower_tail(10, 30)
    );
    assert!(
        near(het_lower_tail(9, 30), 0.02139),
        "{}",
        het_lower_tail(9, 30)
    );
    assert!(
        near(het_lower_tail(15, 30), 0.57223),
        "{}",
        het_lower_tail(15, 30)
    );
    assert_eq!(het_lower_tail(30, 30), 1.0);
    // Deep runs stay finite: 2^-5000 underflows a plain product.
    let deep = het_lower_tail(2400, 5000);
    assert!(deep.is_finite() && deep > 0.0 && deep < 0.01, "{deep}");
    assert!(
        near(het_lower_tail(2500, 5000), 0.50564),
        "{}",
        het_lower_tail(2500, 5000)
    );
    assert!(fits_inherited(10, 30) && fits_inherited(5, 20));
    // docs/49-chip.md: 5 of 21 (23.8%) fits; at no greater depth does a call
    // under 25% fit.
    assert!(near(het_lower_tail(5, 21), 0.01330) && fits_inherited(5, 21));
    assert!((22..=600).all(|n| !fits_inherited((n - 1) / 4, n)));
    assert!(!fits_inherited(6, 46) && !fits_inherited(12, 60) && !fits_inherited(0, 0));
}

#[test]
fn red_first_a_chip_call_without_a_limit_still_stands() {
    // No depth file rows: no gene has a read-support limit, but the call
    // has its own reads. Before, the line under the count said "no result
    // either way".
    let (out, _) = report(&r882("40,6", "0.130", "46"));
    let second = out.lines().nth(1).unwrap();
    assert_eq!(
        second,
        "No CHIP gene has the depth for a gene-wide read-support limit (at least 3 reads with the change). The CHIP call counted above still stands for review, but the rest of the screen has no result either way. Not a diagnosis.",
        "{out}"
    );
    let calls = r882("40,6", "0.130", "46")
        + &line(
            "chr2",
            25_234_374,
            "missense",
            "DNMT3A",
            DNMT3A,
            "882R>882C",
            ("40,6", "0.130", "46"),
        );
    let (out, _) = report(&calls);
    assert!(
        out.contains("The CHIP calls counted above still stand for review"),
        "{out}"
    );
    // No call: the run has no result either way, as before.
    let (out, _) = report(&r882("594,6", "0.010", "600"));
    assert!(
        out.contains("No CHIP gene has the depth to find a clone (at least 3 reads with the change): no result either way."),
        "{out}"
    );
}

#[test]
fn red_first_sf3b1_counts_missense_changes_at_k666_and_k700() {
    let sf3b1 = |pos: u64, aa: &str| {
        one(&line(
            "chr2",
            pos,
            "missense",
            "SF3B1",
            SF3B1,
            aa,
            ("48,12", "0.200", "60"),
        ))
    };
    for aa in ["666K>666N", "666K>666T", "666K>666E"] {
        let r = sf3b1(197_402_635, aa);
        assert_eq!(r["status"], "chip", "{aa}: {r:?}");
        assert_eq!(
            r["note"], "possible clonal haematopoiesis (not a diagnosis): hotspot K666",
            "{aa}"
        );
    }
    let r = sf3b1(197_402_110, "700K>700E");
    assert_eq!(r["status"], "chip", "{r:?}");
    // Another SF3B1 missense change is still listed, not counted.
    let r = sf3b1(197_402_200, "670A>670V");
    assert_eq!(r["status"], "other_change", "{r:?}");
}

/// A custom table with an X-linked gene (ZRSR2, truncating changes count):
/// a male has one copy of chrX outside the pseudoautosomal regions, so the
/// WHO fifth edition puts CHIP for an X-linked change in a male at 4% VAF.
/// Before the fix every call was judged at 2%, whatever the sex.
#[test]
fn red_first_an_x_linked_call_in_a_male_needs_4_percent() {
    const ZRSR2: &str = "ENST00000307771";
    let dir = std::env::temp_dir().join(format!("og-chip-x-table-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let table = dir.join("chip_genes.tsv");
    fs::write(
        &table,
        fs::read_to_string(TABLE).unwrap() + "ZRSR2\tall\tnone\tAn X-linked test gene.\t35732831\n",
    )
    .unwrap();
    let table = table.to_str().unwrap().to_owned();
    let gff = format!(
        "chrX\tensembl\tgene\t15790000\t15800000\t.\t+\t.\tID=gene:ZRSR2;Name=ZRSR2\n\
         chrX\tensembl\tmRNA\t15790000\t15800000\t.\t+\t.\tID=transcript:{ZRSR2};Parent=gene:ZRSR2;transcript_id={ZRSR2}\n\
         chrX\tensembl\texon\t15790000\t15790500\t.\t+\t.\tParent=transcript:{ZRSR2};rank=1\n###\n"
    );
    let bed = "chrX\t15789989\t15790510\tZRSR2\n";
    // 3% of 300 reads: 9 reads, enough support; over 2%, under 4%.
    let call = line(
        "chrX",
        15_790_100,
        "stop_gained",
        "ZRSR2",
        ZRSR2,
        "34Q>34*",
        ("291,9", "0.030", "300"),
    );
    let row = |sex: Option<&str>| {
        let extra: Vec<&str> = sex.map_or(Vec::new(), |s| vec!["--sex", s]);
        let (_, mut rows) = run(&call, &table, &gff, bed, &extra);
        assert_eq!(rows.len(), 1, "{rows:?}");
        rows.remove(0)
    };
    let male = row(Some("male"));
    assert_eq!(male["status"], "low_vaf", "{male:?}");
    assert!(
        male["note"]
            .contains("under the 4% VAF that defines CHIP for an X-linked change in a male"),
        "{male:?}"
    );
    let female = row(Some("female"));
    assert_eq!(female["status"], "chip", "{female:?}");
    assert!(!female["note"].contains("X-linked"), "{female:?}");
    for unknown in [row(None), row(Some(""))] {
        assert_eq!(unknown["status"], "chip", "{unknown:?}");
        assert!(
            unknown["note"]
                .contains("X-linked: sex not given, so the 2% VAF cut assumes two copies"),
            "{unknown:?}"
        );
    }
    // At 4% a male's X-linked call counts.
    let at4 = line(
        "chrX",
        15_790_100,
        "stop_gained",
        "ZRSR2",
        ZRSR2,
        "34Q>34*",
        ("288,12", "0.040", "300"),
    );
    let (_, rows) = run(&at4, &table, &gff, bed, &["--sex", "male"]);
    assert_eq!(rows[0]["status"], "chip", "{rows:?}");
    let _ = fs::remove_dir_all(&dir);
}

/// `og chip report` with no calls on a GFF, BED and depth file of the
/// test's own, with the real gene table: the depth table by gene.
fn depth_table(gff: &str, bed: &str, depth: &str) -> HashMap<String, HashMap<String, String>> {
    let n = N.fetch_add(1, Ordering::Relaxed);
    let dir: PathBuf =
        std::env::temp_dir().join(format!("og-chip-hotspot-{}-{n}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let put = |f: &str, body: &str| {
        let p = dir.join(f);
        fs::write(&p, body).unwrap();
        p.to_str().unwrap().to_owned()
    };
    let (gff, bed, depth) = (
        put("chip.gff3", gff),
        put("chip.bed", bed),
        put("depth.tsv", depth),
    );
    let calls = put("calls.tsv", "");
    let out = dir.join("S_chip.tsv").to_str().unwrap().to_owned();
    let dout = dir.join("S_chip_depth.tsv").to_str().unwrap().to_owned();
    let args: Vec<String> = [
        "--genes",
        TABLE,
        "--gff",
        &gff,
        "--bed",
        &bed,
        "--calls",
        &calls,
        "--depth",
        &depth,
        "--sample",
        "S",
        "--out",
        &out,
        "--depth-out",
        &dout,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let (mut so, mut se) = (Vec::new(), Vec::new());
    let code = og_chip::cli("report", &args, &mut so, &mut se);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&se));
    let text = fs::read_to_string(&dout).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows = lines
        .map(|l| {
            let row: HashMap<String, String> = head
                .iter()
                .zip(l.split('\t'))
                .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
                .collect();
            (row["gene"].clone(), row)
        })
        .collect();
    let _ = fs::remove_dir_all(&dir);
    rows
}

/// A synthetic JAK2 on the + strand (one coding part, 1001-3000, so codon
/// 617 is 2849-2851) and U2AF1 on the - strand (coding parts 6001-6600 and
/// 5001-5300, read from 6600 down: S34 is 6499-6501, Q157 6130-6132).
fn hotspot_gff() -> String {
    let mut s = "##gff-version 3\n".to_owned();
    s += "chr9\te\tgene\t900\t3100\t.\t+\t.\tID=gene:J;Name=JAK2\n";
    s += "chr9\te\tmRNA\t900\t3100\t.\t+\t.\tID=transcript:TJ;Parent=gene:J;transcript_id=TJ\n";
    s += "chr9\te\texon\t900\t3100\t.\t+\t.\tParent=transcript:TJ;rank=1\n";
    s += "chr9\te\tCDS\t1001\t3000\t.\t+\t0\tParent=transcript:TJ\n###\n";
    s += "chr21\te\tgene\t4900\t6700\t.\t-\t.\tID=gene:U;Name=U2AF1\n";
    s += "chr21\te\tmRNA\t4900\t6700\t.\t-\t.\tID=transcript:TU;Parent=gene:U;transcript_id=TU\n";
    s += "chr21\te\texon\t4900\t5300\t.\t-\t.\tParent=transcript:TU;rank=2\n";
    s += "chr21\te\tCDS\t5001\t5300\t.\t-\t0\tParent=transcript:TU\n";
    s += "chr21\te\texon\t6001\t6700\t.\t-\t.\tParent=transcript:TU;rank=1\n";
    s += "chr21\te\tCDS\t6001\t6600\t.\t-\t0\tParent=transcript:TU\n###\n";
    s
}

const HOTSPOT_BED: &str =
    "chr9\t990\t3010\tJAK2\nchr21\t4990\t5310\tU2AF1\nchr21\t5990\t6610\tU2AF1\n";

/// Every BED base at 30 reads, except `low` (contig, pos, reads); a base at
/// `None` has no line.
fn depth_with(low: &[(&str, u64, Option<u64>)]) -> String {
    let mut s = String::new();
    for (c, a, z) in [
        ("chr9", 991, 3010),
        ("chr21", 4991, 5310),
        ("chr21", 5991, 6610),
    ] {
        for p in a..=z {
            match low.iter().find(|l| l.0 == c && l.1 == p) {
                Some((_, _, None)) => {}
                Some((_, _, Some(d))) => s += &format!("{c}\t{p}\t{d}\n"),
                None => s += &format!("{c}\t{p}\t30\n"),
            }
        }
    }
    s
}

#[test]
fn red_first_a_hotspot_only_gene_is_read_at_its_hotspot_codons() {
    // Evenly read: each hotspot at 30x, the limit of 30x (0.138).
    let t = depth_table(&hotspot_gff(), HOTSPOT_BED, &depth_with(&[]));
    let jak2 = &t["JAK2"];
    assert_eq!(
        (
            jak2["status"].as_str(),
            jak2["detection_limit_vaf"].as_str(),
            jak2["hotspot_depth"].as_str()
        ),
        ("covered", "0.138", "V617F:30"),
        "{jak2:?}"
    );
    assert_eq!(t["U2AF1"]["hotspot_depth"], "S34:30,Q157:30", "{t:?}");
    assert_eq!(t["U2AF1"]["status"], "covered");

    // JAK2 codon 617 at 2 reads inside a gene read at 30x: the gene-wide
    // average still gives a limit, but no clone at V617F can show 3 reads.
    let low = [
        ("chr9", 2849, Some(2)),
        ("chr9", 2850, Some(2)),
        ("chr9", 2851, Some(2)),
        // U2AF1 Q157 unread (no pileup line), S34 at 30x.
        ("chr21", 6130, None),
        ("chr21", 6131, None),
        ("chr21", 6132, None),
    ];
    let t = depth_table(&hotspot_gff(), HOTSPOT_BED, &depth_with(&low));
    let jak2 = &t["JAK2"];
    assert_eq!(
        (
            jak2["status"].as_str(),
            jak2["detection_limit_vaf"].as_str(),
            jak2["hotspot_depth"].as_str(),
            jak2["callable_fraction"].as_str()
        ),
        ("too_shallow", "", "V617F:2", "0.000"),
        "{jak2:?}"
    );
    assert_eq!(jak2["coding_bases"], "2020", "the gene-wide count stays");
    // The worst hotspot decides.
    let u2af1 = &t["U2AF1"];
    assert_eq!(
        (
            u2af1["status"].as_str(),
            u2af1["detection_limit_vaf"].as_str(),
            u2af1["hotspot_depth"].as_str()
        ),
        ("too_shallow", "", "S34:30,Q157:0"),
        "{u2af1:?}"
    );

    // One base of the codon at 2 reads: some reads, no limit at that codon.
    let t = depth_table(
        &hotspot_gff(),
        HOTSPOT_BED,
        &depth_with(&[("chr9", 2850, Some(2))]),
    );
    assert_eq!(
        (
            t["JAK2"]["status"].as_str(),
            t["JAK2"]["hotspot_depth"].as_str()
        ),
        ("partly_covered", "V617F:2")
    );
    // A gene not read at its hotspots only (no row) has no hotspot cell.
    assert_eq!(t["SRSF2"]["status"], "not_on_reference");
    assert_eq!(t["SRSF2"]["hotspot_depth"], "");
}

/// A hotspot-only gene gets the 35% germline cut too: a call at a VAF of
/// 35% or more is never counted, even if listed for review, so a hotspot
/// codon whose limit is at the cut or above gives no limit. Before, JAK2
/// with codon 617 at 10x read "covered" at 0.381.
#[test]
fn red_first_a_hotspot_limit_at_the_germline_cut_is_no_limit() {
    let at10 = og_chip::binom::detection_limit(10.0).unwrap().unwrap();
    let at12 = og_chip::binom::detection_limit(12.0).unwrap().unwrap();
    assert!(at10 >= 0.35 && at12 < 0.35, "{at10} {at12}");
    let low = [
        // JAK2 V617F at 10x: its limit is at the cut or above.
        ("chr9", 2849, Some(10)),
        ("chr9", 2850, Some(10)),
        ("chr9", 2851, Some(10)),
        // U2AF1 S34 and Q157 at 12x: under the cut, still a limit.
        ("chr21", 6499, Some(12)),
        ("chr21", 6500, Some(12)),
        ("chr21", 6501, Some(12)),
        ("chr21", 6130, Some(12)),
        ("chr21", 6131, Some(12)),
        ("chr21", 6132, Some(12)),
    ];
    let t = depth_table(&hotspot_gff(), HOTSPOT_BED, &depth_with(&low));
    let jak2 = &t["JAK2"];
    assert_eq!(
        (
            jak2["status"].as_str(),
            jak2["detection_limit_vaf"].as_str(),
            jak2["hotspot_depth"].as_str()
        ),
        ("partly_covered", "", "V617F:10"),
        "{jak2:?}"
    );
    let u2af1 = &t["U2AF1"];
    assert_eq!(
        (
            u2af1["status"].as_str(),
            u2af1["detection_limit_vaf"].as_str(),
            u2af1["hotspot_depth"].as_str()
        ),
        ("covered", "0.324", "S34:12,Q157:12"),
        "{u2af1:?}"
    );
}
