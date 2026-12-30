//! A low-quality reference call never reaches PharmCAT as a confident 0/0
//! (issue #411, pgx-07; floor D10).
//!
//! Step 07 expands the gVCF's reference blocks into one record per base and
//! `og pgx refblock-fill` passes that stream on to PharmCAT. Before this fix
//! the GQ 20 floor held only for the 0/0 records the filter writes itself at
//! positions longer than one base: a one-base block, or a DeepVariant
//! `RefCall`, with GQ 5 at CYP2C19 rs4244285 (the *2 position) passed through
//! as 0/0, and PharmCAT read the sample as confidently not *2. Now every
//! reference call (GT all 0) below the floor, or without a GQ, is left out
//! of the stream, so PharmCAT reads the position as missing. Alternate calls
//! below the floor or failing FILTER are also left out.
//!
//! GQ alone is not read support: a reference call from the gVCF also needs a
//! read depth of 10 or more (MIN_DP for a block, else DP), the floor of the
//! PRS and imputation sites. A GQ 25 block over 3 reads is left out.

use og_filters::refblock::{MIN_DP, MIN_GQ, Outcome, RefblockError, run, run_vcf};

const HEADER: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
##FILTER=<ID=LowQual,Description=\"Failed call\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP\">\n\
##contig=<ID=chr10,length=133797422>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

/// PharmCAT's positions: CYP2C19 *2 (one base) and *17 (one base), and a
/// CYP2C9 deletion (two bases), as in its positions file.
const POSITIONS: &str = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPharmCAT\n\
chr10\t94761900\trs12248560\tC\tT\t.\tPASS\tPX=CYP2C19\tGT\t0/0\n\
chr10\t94781859\trs4244285\tG\tA\t.\tPASS\tPX=CYP2C19\tGT\t0/0\n\
chr10\t94942205\trs1\tCT\tC\t.\tPASS\tPX=CYP2C9\tGT\t0/0\n";

const RS4244285: &str = "chr10\t94781859";

struct Run {
    out: String,
    outcome: Outcome,
}

/// The verb on `records` (the gVCF's records over the region, as step 07
/// writes them with `bcftools view -R`) and `stream` (the expanded records
/// on stdin), with `min_gq`.
fn fill(records: &str, stream: &str, min_gq: i128) -> Run {
    try_fill(records, stream, min_gq).unwrap()
}

fn try_fill(records: &str, stream: &str, min_gq: i128) -> Result<Run, RefblockError> {
    let dir = std::env::temp_dir().join(format!(
        "og-i411-refblock-gq-{}-{}",
        std::process::id(),
        std::thread::current()
            .name()
            .unwrap_or("t")
            .replace("::", "-")
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let positions = dir.join("positions.vcf");
    let gvcf = dir.join("gvcf.vcf");
    std::fs::write(&positions, POSITIONS).unwrap();
    std::fs::write(&gvcf, format!("{HEADER}{records}")).unwrap();
    let mut out = Vec::new();
    let result = run(
        positions.to_str().unwrap(),
        gvcf.to_str().unwrap(),
        min_gq,
        format!("{HEADER}{stream}").as_bytes(),
        &mut out,
    );
    std::fs::remove_dir_all(&dir).unwrap();
    result.map(|(_, outcome)| Run {
        out: String::from_utf8(out).unwrap(),
        outcome,
    })
}

/// The one record the output holds at rs4244285, if any.
fn at_rs4244285(out: &str) -> Option<String> {
    let found: Vec<&str> = out
        .lines()
        .filter(|l| l.starts_with(&format!("{RS4244285}\t")))
        .collect();
    assert!(found.len() <= 1, "one record at most: {found:?}");
    found.first().map(|l| (*l).to_owned())
}

/// A one-base reference block over rs4244285 with `gq` and 30 reads: the
/// gVCF record and what `bcftools convert --gvcf2vcf | bcftools view
/// --trim-alt-alleles` makes of it.
fn one_base_block(gq: u32) -> (String, String) {
    block_with(&format!("0/0:{gq}:30"))
}

/// The same one-base block with the sample column `sample` (GT:GQ:MIN_DP).
fn block_with(sample: &str) -> (String, String) {
    (
        format!("{RS4244285}\t.\tG\t<*>\t0\t.\tEND=94781859\tGT:GQ:MIN_DP\t{sample}\n"),
        format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:MIN_DP\t{sample}\n"),
    )
}

#[test]
fn red_first_a_gq_5_block_at_rs4244285_is_a_no_call() {
    let (records, stream) = one_base_block(5);
    let r = fill(&records, &stream, MIN_GQ);
    assert_eq!(
        at_rs4244285(&r.out),
        None,
        "a one-base block with GQ 5 at CYP2C19 rs4244285 must not reach PharmCAT as 0/0"
    );
}

#[test]
fn a_gq_25_block_at_rs4244285_stays_0_0() {
    let (records, stream) = one_base_block(25);
    let r = fill(&records, &stream, MIN_GQ);
    assert_eq!(
        at_rs4244285(&r.out).as_deref(),
        Some(stream.trim_end()),
        "a block with GQ 25 is confident reference and passes unchanged"
    );
    assert_eq!(r.outcome.weak, 0);
    assert!(r.outcome.weak_at.is_empty());
}

#[test]
fn the_floor_is_d10s_20_and_follows_min_gq() {
    for (gq, min_gq, kept) in [
        (20, MIN_GQ, true),
        (19, MIN_GQ, false),
        (25, 30, false),
        (30, 30, true),
    ] {
        let (records, stream) = one_base_block(gq);
        let r = fill(&records, &stream, min_gq);
        assert_eq!(
            at_rs4244285(&r.out).is_some(),
            kept,
            "GQ {gq} with --min-gq {min_gq}: kept {kept}"
        );
    }
    assert_eq!(MIN_GQ, 20, "the shared floor D10");
}

#[test]
fn refcall_records_take_the_same_floor() {
    // DeepVariant's RefCall: a candidate it called reference, GT 0/0, its ALT
    // trimmed to . by --trim-alt-alleles.
    for (gq, kept) in [(8, false), (30, true)] {
        let records =
            format!("{RS4244285}\t.\tG\tA,<*>\t0\tRefCall\t.\tGT:GQ:MIN_DP\t0/0:{gq}:30\n");
        let stream = format!("{RS4244285}\t.\tG\t.\t0\tRefCall\t.\tGT:GQ:MIN_DP\t0/0:{gq}:30\n");
        let r = fill(&records, &stream, MIN_GQ);
        assert_eq!(
            at_rs4244285(&r.out).is_some(),
            kept,
            "a RefCall with GQ {gq}: kept {kept}"
        );
    }
}

#[test]
fn other_reference_calls_without_confidence_are_left_out() {
    for (what, sample) in [
        ("haploid, GQ 5", "0:5:3"),
        ("phased, GQ 5", "0|0:5:3"),
        ("no GQ value", "0/0:.:3"),
    ] {
        let stream = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:MIN_DP\t{sample}\n");
        let r = fill("", &stream, MIN_GQ);
        assert_eq!(at_rs4244285(&r.out), None, "{what}: left out");
    }
    let stream = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:MIN_DP\t0/0:3\n");
    let r = fill("", &stream, MIN_GQ);
    assert_eq!(at_rs4244285(&r.out), None, "no GQ field: left out");
}

#[test]
fn alternate_calls_follow_filter_and_the_supplied_gq() {
    for (filter, sample, kept) in [
        ("LowQual", "0/1:50:24", false),
        ("PASS", "0/1:5:24", false),
        ("PASS", "1/1:3:24", false),
        (".", "1:2:24", false),
        ("PASS", "0/1:20:24", true),
        (".", "0/1:.:24", true),
    ] {
        let stream = format!("{RS4244285}\t.\tG\tA\t10\t{filter}\t.\tGT:GQ:MIN_DP\t{sample}\n");
        let r = fill(&stream, &stream, MIN_GQ);
        assert_eq!(
            at_rs4244285(&r.out).as_deref(),
            kept.then_some(stream.trim_end()),
            "FILTER {filter}, sample {sample}"
        );
    }
}

#[test]
fn a_failed_sample_filter_withholds_the_call() {
    // A PASS site with a good GQ whose genotype failed the caller's sample
    // filter (FORMAT/FT) is no call: PharmCAT must not read *2 from it.
    for (ft, kept) in [
        ("LowAB", false),
        ("LowGQ;LowDP", false),
        ("PASS", true),
        (".", true),
    ] {
        let stream = format!("{RS4244285}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:FT\t0/1:60:{ft}\n");
        let r = fill(&stream, &stream, MIN_GQ);
        assert_eq!(
            at_rs4244285(&r.out).as_deref(),
            kept.then_some(stream.trim_end()),
            "FT {ft}"
        );
    }
    // A reference call whose sample filter failed is left out too.
    let stream = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:FT\t0/0:60:LowDP\n");
    let r = fill(&stream, &stream, MIN_GQ);
    assert_eq!(at_rs4244285(&r.out), None, "failed-FT 0/0: left out");
}

#[test]
fn a_failed_partial_reference_call_is_left_out() {
    // 0/. is neither all reference nor an alternate. With a failed sample
    // filter the caller rejected it: PharmCAT must not read the reference
    // allele from it. With a passing filter it is kept for PharmCAT, which
    // handles a partly missing genotype itself.
    for (gt, ft, kept) in [
        ("0/.", "LowDP", false),
        ("./0", "LowGQ", false),
        ("0|.", "LowDP", false),
        ("0/.", "PASS", true),
        ("0/.", ".", true),
    ] {
        let stream = format!("{RS4244285}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:FT\t{gt}:60:{ft}\n");
        let r = fill(&stream, &stream, MIN_GQ);
        assert_eq!(
            at_rs4244285(&r.out).as_deref(),
            kept.then_some(stream.trim_end()),
            "GT {gt} FT {ft}"
        );
    }
    // A failed partial alternate (1/.) still holds the reference calls it
    // overlaps, as any failed alternate does.
    let alt = format!("{RS4244285}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:FT\t1/.:60:LowDP\n");
    let r = fill(&alt, &alt, MIN_GQ);
    assert_eq!(at_rs4244285(&r.out), None, "failed 1/.: left out");
    assert_eq!(
        r.outcome.rejected_alternates, 1,
        "failed 1/.: a rejected alternate"
    );
}

#[test]
fn a_block_whose_sample_filter_failed_fills_no_indel() {
    // A GQ 60 block over the CYP2C9 deletion whose FT failed: no 0/0 is
    // written for the deletion. The same block with FT PASS fills it.
    let stream: String = (94_942_200..=94_942_210)
        .map(|p| format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP:FT\t0/0:60:20:PASS\n"))
        .collect();
    for (ft, filled) in [("LowDP", false), ("PASS", true)] {
        let records = format!(
            "chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942210\tGT:GQ:MIN_DP:FT\t0/0:60:20:{ft}\n"
        );
        let r = fill(&records, &stream, MIN_GQ);
        assert_eq!(
            !r.outcome.filled.is_empty(),
            filled,
            "block FT {ft}: {:?}",
            r.outcome.filled
        );
    }
}

#[test]
fn the_outcome_counts_them_and_names_pharmcat_positions() {
    // A GQ 5 block over three bases: rs4244285 and the two after it.
    let records = format!("{RS4244285}\t.\tG\t<*>\t0\t.\tEND=94781861\tGT:GQ:MIN_DP\t0/0:5:3\n");
    let stream: String = (94_781_859..=94_781_861)
        .map(|p| format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:5:3\n"))
        .collect();
    let r = fill(&records, &stream, MIN_GQ);
    assert_eq!(
        r.out.lines().filter(|l| !l.starts_with('#')).count(),
        0,
        "all three left out"
    );
    assert_eq!(r.outcome.weak, 3);
    assert_eq!(r.outcome.weak_at, vec!["CYP2C19 chr10:94781859".to_owned()]);
}

#[test]
fn a_low_gq_block_inside_a_multi_base_span_still_fills_nothing() {
    // The CYP2C9 deletion at 94942205 (CT): a GQ 5 block over both bases. No
    // 0/0 is written for it, and its one-base records are left out too.
    let records = "chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942210\tGT:GQ:MIN_DP\t0/0:5:3\n";
    let stream: String = (94_942_200..=94_942_210)
        .map(|p| format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:5:3\n"))
        .collect();
    let r = fill(records, &stream, MIN_GQ);
    assert!(r.outcome.filled.is_empty(), "nothing filled");
    assert_eq!(
        r.out.lines().filter(|l| !l.starts_with('#')).count(),
        0,
        "no record reaches PharmCAT"
    );
    assert_eq!(r.outcome.weak_at, vec!["CYP2C9 chr10:94942205".to_owned()]);
}

#[test]
fn red_first_a_gq_25_block_over_3_reads_is_a_no_call() {
    // GQ 25 passes the GQ floor, but MIN_DP 3 is below the depth floor.
    let (records, stream) = block_with("0/0:25:3");
    let r = fill(&records, &stream, MIN_GQ);
    assert_eq!(
        at_rs4244285(&r.out),
        None,
        "a block over 3 reads must not reach PharmCAT as 0/0"
    );
    assert_eq!(r.outcome.weak, 0, "not a GQ exclusion");
    assert_eq!(r.outcome.shallow, 1);
    assert_eq!(
        r.outcome.shallow_at,
        vec!["CYP2C19 chr10:94781859".to_owned()]
    );
}

#[test]
fn the_depth_floor_is_10_reads_from_min_dp_else_dp() {
    assert_eq!(MIN_DP, 10, "the floor of scripts/lib/gvcf-panel-sites.sh");
    for (what, format, sample, kept) in [
        ("MIN_DP 10", "GT:GQ:MIN_DP", "0/0:50:10", true),
        ("MIN_DP 9", "GT:GQ:MIN_DP", "0/0:50:9", false),
        ("MIN_DP 0", "GT:GQ:MIN_DP", "0/0:50:0", false),
        ("MIN_DP missing", "GT:GQ:MIN_DP", "0/0:50:.", false),
        ("no depth field", "GT:GQ", "0/0:50", false),
        ("DP 12, a one-site record", "GT:GQ:DP", "0/0:50:12", true),
        ("DP 4, a one-site record", "GT:GQ:DP", "0/0:50:4", false),
    ] {
        let stream = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\t{format}\t{sample}\n");
        let r = fill("", &stream, MIN_GQ);
        assert_eq!(at_rs4244285(&r.out).is_some(), kept, "{what}: kept {kept}");
    }
    // A DeepVariant RefCall carries DP, not MIN_DP.
    for (dp, kept) in [(6, false), (25, true)] {
        let stream = format!("{RS4244285}\t.\tG\t.\t0\tRefCall\t.\tGT:GQ:DP\t0/0:30:{dp}\n");
        let r = fill("", &stream, MIN_GQ);
        assert_eq!(at_rs4244285(&r.out).is_some(), kept, "RefCall DP {dp}");
    }
}

#[test]
fn a_multi_base_span_needs_the_depth_on_every_block() {
    // The CYP2C9 deletion at 94942205 (CT) spans two blocks with GQ 50. With
    // one block over 3 reads nothing is filled; with both over 30 it is.
    let stream: String = (94_942_200..=94_942_210)
        .map(|p| format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:50:30\n"))
        .collect();
    for (second, filled) in [(3, false), (30, true)] {
        let records = format!(
            "chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942205\tGT:GQ:MIN_DP\t0/0:50:30\n\
             chr10\t94942206\t.\tT\t<*>\t0\t.\tEND=94942210\tGT:GQ:MIN_DP\t0/0:50:{second}\n"
        );
        let r = fill(&records, &stream, MIN_GQ);
        assert_eq!(
            r.outcome.filled == vec!["CYP2C9 chr10:94942205".to_owned()],
            filled,
            "second block MIN_DP {second}: {:?}",
            r.outcome.filled
        );
    }
}

#[test]
fn a_multi_base_block_needs_its_min_dp_not_its_dp_in_both_paths() {
    // A block over 94781855-94781865 (rs4244285 inside it) that gives DP
    // but no MIN_DP: DP need not hold at every base, so the expanded stream
    // does not take it at rs4244285, though each expanded record carries
    // it. With MIN_DP 30 as well, the base is kept.
    let expanded = |format: &str, sample: &str| -> String {
        (94_781_855..=94_781_865)
            .map(|p| format!("chr10\t{p}\t.\tG\t.\t0\t.\t.\t{format}\t{sample}\n"))
            .collect()
    };
    for (format, sample, kept) in [
        ("GT:GQ:DP", "0/0:50:30", false),
        ("GT:GQ:MIN_DP:DP", "0/0:50:.:30", false),
        ("GT:GQ:MIN_DP:DP", "0/0:50:30:30", true),
    ] {
        let records =
            format!("chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\t{format}\t{sample}\n");
        let r = fill(&records, &expanded(format, sample), MIN_GQ);
        assert_eq!(at_rs4244285(&r.out).is_some(), kept, "{format} {sample}");
        if !kept {
            assert!(
                r.outcome
                    .shallow_at
                    .contains(&"CYP2C19 chr10:94781859".to_owned())
            );
        }
    }
    // The block-fill path: the CYP2C9 deletion at 94942205 (CT) under a
    // DP-only block is not filled; with MIN_DP it is.
    let stream: String = (94_942_200..=94_942_210)
        .map(|p| format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:50:30\n"))
        .collect();
    for (format, sample, filled) in [
        ("GT:GQ:DP", "0/0:50:30", false),
        ("GT:GQ:MIN_DP:DP", "0/0:50:30:30", true),
    ] {
        let records =
            format!("chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942210\t{format}\t{sample}\n");
        let r = fill(&records, &stream, MIN_GQ);
        assert_eq!(
            r.outcome.filled == vec!["CYP2C9 chr10:94942205".to_owned()],
            filled,
            "{format} {sample}: {:?}",
            r.outcome.filled
        );
    }
}

#[test]
fn a_single_site_refcall_without_min_dp_takes_its_dp() {
    // A DeepVariant RefCall is one site with DP and no MIN_DP value: its DP
    // is the depth there, in the stream and under a multi-base position.
    for (sample, kept) in [("0/0:30:25:.", true), ("0/0:30:6:.", false)] {
        let line = format!("{RS4244285}\t.\tG\t.\t0\tRefCall\t.\tGT:GQ:DP:MIN_DP\t{sample}\n");
        let r = fill(&line.replace("\tG\t.\t", "\tG\tA,<*>\t"), &line, MIN_GQ);
        assert_eq!(at_rs4244285(&r.out).is_some(), kept, "RefCall {sample}");
    }
    // The same RefCall record, as DeepVariant writes it (FILTER RefCall, ALT
    // the rejected candidate and <*>), under a multi-base PharmCAT position:
    // the fill path takes it as the one-base path does, by its own DP.
    let stream_with = |refcall: &str| -> String {
        (94_942_200..=94_942_210)
            .map(|p| {
                if p == 94_942_205 {
                    format!("{refcall}\n")
                } else {
                    format!("chr10\t{p}\t.\tN\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:50:30\n")
                }
            })
            .collect()
    };
    for (dp, filled) in [(25, true), (6, false)] {
        let refcall =
            format!("chr10\t94942205\t.\tC\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP:MIN_DP\t0/0:50:{dp}:.");
        let records = format!(
            "chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942204\tGT:GQ:MIN_DP\t0/0:50:30\n\
             {refcall}\n\
             chr10\t94942206\t.\tT\t<*>\t0\t.\tEND=94942210\tGT:GQ:MIN_DP\t0/0:50:30\n"
        );
        let r = fill(
            &records,
            &stream_with(&refcall.replace("\tA,<*>\t", "\t.\t")),
            MIN_GQ,
        );
        assert_eq!(
            r.outcome.filled == vec!["CYP2C9 chr10:94942205".to_owned()],
            filled,
            "one-site RefCall DP {dp}: {:?}",
            r.outcome.filled
        );
    }
    // Its evidence stays on its own base: with no record over the next base,
    // the position is not filled, however deep the RefCall.
    let refcall = "chr10\t94942205\t.\tC\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP:MIN_DP\t0/0:50:40:.";
    let records = format!(
        "chr10\t94942200\t.\tA\t<*>\t0\t.\tEND=94942204\tGT:GQ:MIN_DP\t0/0:50:30\n\
         {refcall}\n\
         chr10\t94942207\t.\tT\t<*>\t0\t.\tEND=94942210\tGT:GQ:MIN_DP\t0/0:50:30\n"
    );
    let r = fill(
        &records,
        &stream_with(&refcall.replace("\tA,<*>\t", "\t.\t")),
        MIN_GQ,
    );
    assert!(
        r.outcome.filled.is_empty(),
        "a RefCall filled a base it does not cover: {:?}",
        r.outcome.filled
    );
}

#[test]
fn an_explicit_low_depth_refcall_inside_a_deep_block_keeps_its_own_dp() {
    // A block over 94781855-94781865 with MIN_DP 30, and an explicit
    // DeepVariant RefCall at rs4244285 inside its span with DP 6 (or 25).
    // The RefCall's record in the stream is its own, not a base of the
    // block: it is judged by its own DP, so DP 6 never reaches PharmCAT as
    // a confident 0/0.
    for (dp, kept) in [(6, false), (25, true)] {
        let refcall = format!("{RS4244285}\t.\tG\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:30:{dp}\n");
        let records = format!(
            "chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\tGT:GQ:MIN_DP\t0/0:50:30\n{refcall}"
        );
        let stream = format!("{RS4244285}\t.\tG\t.\t0\tRefCall\t.\tGT:GQ:DP\t0/0:30:{dp}\n");
        let r = fill(&records, &stream, MIN_GQ);
        assert_eq!(at_rs4244285(&r.out).is_some(), kept, "RefCall DP {dp}");
    }
}

#[test]
fn only_a_reference_block_lends_its_depth_and_an_overlap_is_held() {
    // A deletion call (GT 0/1) over rs4244285 with MIN_DP 30 is no reference
    // block: a 0/0 record there with the same GQ and MIN_DP but DP 6 does
    // not take the deletion's depth.
    let records = "chr10\t94781858\t.\tCGTTT\tC\t50\tPASS\t.\tGT:GQ:MIN_DP:DP\t0/1:50:30:6\n";
    let stream = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:MIN_DP:DP\t0/0:50:.:6\n");
    let r = fill(records, &stream, MIN_GQ);
    assert_eq!(at_rs4244285(&r.out), None, "a variant call lends no depth");
    // Two reference blocks over rs4244285: which one the base came from is
    // not known, so it is held even when the one it matches is deep.
    let expanded = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:50:30\n");
    let one = "chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\tGT:GQ:MIN_DP\t0/0:50:30\n";
    let r = fill(one, &expanded, MIN_GQ);
    assert!(at_rs4244285(&r.out).is_some(), "one deep block: kept");
    let two =
        format!("{one}chr10\t94781857\t.\tT\t<*>\t0\t.\tEND=94781861\tGT:GQ:MIN_DP\t0/0:50:4\n");
    let r = fill(&two, &expanded, MIN_GQ);
    assert_eq!(at_rs4244285(&r.out), None, "two blocks over the base: held");
}

#[test]
fn an_explicit_refcall_with_the_block_mark_uses_its_own_dp() {
    // A DP-only block and an explicit RefCall can have identical FORMAT
    // values. The RefCall remains a single-site call and uses its own DP.
    let refcall = format!("{RS4244285}\t.\tG\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:30:25\n");
    let records =
        format!("chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\tGT:GQ:DP\t0/0:30:25\n{refcall}");
    let r = fill(&records, &refcall.replace("A,<*>", "."), MIN_GQ);
    assert!(
        at_rs4244285(&r.out).is_some(),
        "the explicit RefCall was omitted"
    );
}

#[test]
fn overlapping_deep_blocks_do_not_generate_a_fill() {
    let records = "chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\tGT:GQ:MIN_DP\t0/0:50:30\n\
chr10\t94781859\t.\tG\t<*>\t0\t.\tEND=94781870\tGT:GQ:MIN_DP\t0/0:50:30\n";
    let r = fill(records, "", MIN_GQ);
    assert!(
        r.outcome.filled.is_empty(),
        "overlapping blocks were filled: {:?}",
        r.outcome.filled
    );
}

#[test]
fn overlapping_blocks_are_counted_separately_from_shallow_calls() {
    let expanded = format!("{RS4244285}\t.\tG\t.\t0\t.\t.\tGT:GQ:MIN_DP\t0/0:50:30\n");
    let records = "chr10\t94781855\t.\tG\t<*>\t0\t.\tEND=94781865\tGT:GQ:MIN_DP\t0/0:50:30\n\
chr10\t94781857\t.\tT\t<*>\t0\t.\tEND=94781861\tGT:GQ:MIN_DP\t0/0:50:30\n";
    let r = fill(records, &expanded, MIN_GQ);
    assert_eq!(r.outcome.ambiguous, 1);
    assert_eq!(
        r.outcome.ambiguous_at,
        vec!["CYP2C19 chr10:94781859".to_owned()]
    );
    assert_eq!(r.outcome.shallow, 0);
}

/// A deep block and a deep one-site RefCall over one base of a multi-base
/// position leave it unclear which record speaks for the base: the position
/// is not filled, whichever of the two the gVCF lists first.
#[test]
fn a_block_and_a_refcall_over_one_base_fill_nothing_in_either_order() {
    let refcall = "chr10\t94942205\t.\tC\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:50:40\n";
    for start in [94_942_200, 94_942_205] {
        let block =
            format!("chr10\t{start}\t.\tN\t<*>\t0\t.\tEND=94942206\tGT:GQ:MIN_DP\t0/0:50:30\n");
        let alone = fill(&block, "", MIN_GQ);
        assert_eq!(
            alone.outcome.filled,
            ["CYP2C9 chr10:94942205"],
            "the block alone fills the position"
        );
        for records in [format!("{block}{refcall}"), format!("{refcall}{block}")] {
            let r = fill(&records, "", MIN_GQ);
            assert!(
                r.outcome.filled.is_empty(),
                "filled {:?} from:\n{records}",
                r.outcome.filled
            );
        }
    }
}

/// A stream record cut before its FILTER column is an error that names its
/// line, not a panic.
#[test]
fn a_stream_record_without_a_filter_column_is_an_error() {
    let line = HEADER.lines().count() + 1;
    for (record, columns) in [
        ("chr10\t94781859", 2),
        ("chr10\t94781859\t.\tG\t.\t0", 6),
        ("chr10\t94942205\t.\tC", 4),
    ] {
        let block = "chr10\t94942205\t.\tC\t<*>\t0\t.\tEND=94942206\tGT:GQ:MIN_DP\t0/0:50:30\n";
        let e = try_fill(block, &format!("{record}\n"), MIN_GQ)
            .err()
            .unwrap_or_else(|| panic!("{record:?} was accepted"));
        assert_eq!(
            e.to_string(),
            format!("<stdin>:{line}: a record with {columns} columns, not 8 or more")
        );
    }
}

fn fill_vcf(records: &str, stream: &str, min_gq: i128) -> Run {
    let dir = std::env::temp_dir().join(format!(
        "og-i411-refblock-vcf-{}-{}",
        std::process::id(),
        std::thread::current()
            .name()
            .unwrap_or("t")
            .replace("::", "-")
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let positions = dir.join("positions.vcf");
    let calls = dir.join("calls.vcf");
    std::fs::write(&positions, POSITIONS).unwrap();
    std::fs::write(&calls, format!("{HEADER}{records}")).unwrap();
    let mut out = Vec::new();
    let result = run_vcf(
        positions.to_str().unwrap(),
        calls.to_str().unwrap(),
        min_gq,
        format!("{HEADER}{stream}").as_bytes(),
        &mut out,
    )
    .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    Run {
        out: String::from_utf8(out).unwrap(),
        outcome: result.1,
    }
}

/// A failed symbolic deletion described solely by INFO/SVLEN (without INFO/END)
/// suppresses overlapping 0/0 reference calls up to POS + |SVLEN| in both
/// `--input-kind gvcf` and `--input-kind vcf` modes, while a deletion ending
/// one base short leaves the downstream reference call intact.
#[test]
fn failed_svlen_deletion_without_end_suppresses_downstream_reference_in_both_modes() {
    let pass_ref = format!(
        "{RS4244285}	.	G	.	0	PASS	.	GT:GQ:DP	0/0:50:30
"
    );
    let svlen_only = "chr10	94781858	.	N	<DEL>	0	LowQual	SVLEN=1	GT:GQ:DP	0/1:50:30
";
    let with_end = "chr10	94781858	.	N	<DEL>	0	LowQual	END=94781859;SVLEN=1	GT:GQ:DP	0/1:50:30
";
    let one_short = "chr10	94781857	.	N	<DEL>	0	LowQual	SVLEN=1	GT:GQ:DP	0/1:50:30
";

    for (mode, run_mode) in [
        ("gvcf", fill as fn(&str, &str, i128) -> Run),
        ("vcf", fill_vcf as fn(&str, &str, i128) -> Run),
    ] {
        for (tag, del) in [("svlen-only", svlen_only), ("with-end", with_end)] {
            let records = format!("{del}{pass_ref}");
            let r = run_mode(&records, &pass_ref, MIN_GQ);
            assert_eq!(
                at_rs4244285(&r.out),
                None,
                "{mode}/{tag}: failed deletion must suppress 0/0 at 94781859"
            );
            assert_eq!(r.outcome.held_references, 1, "{mode}/{tag}");
        }
        let short_records = format!("{one_short}{pass_ref}");
        let r = run_mode(&short_records, &pass_ref, MIN_GQ);
        assert!(
            at_rs4244285(&r.out).is_some(),
            "{mode}: deletion ending at 94781858 must not suppress 94781859"
        );
    }
}

/// For a rejected multiallelic record listing both a point ALT and a symbolic
/// deletion (`ALT=A,<DEL>`, `SVLEN=.,100`), the whole rejected record's span is
/// suppressed for both `0/1` and `0/2` in both input modes.
#[test]
fn failed_multiallelic_svlen_record_suppresses_whole_span_for_0_1_and_0_2() {
    let pass_ref = format!(
        "{RS4244285}	.	G	.	0	PASS	.	GT:GQ:DP	0/0:50:30
"
    );
    for (mode, run_mode) in [
        ("gvcf", fill as fn(&str, &str, i128) -> Run),
        ("vcf", fill_vcf as fn(&str, &str, i128) -> Run),
    ] {
        for gt in ["0/1", "0/2"] {
            let failed = format!(
                "chr10	94781858	.	N	A,<DEL>	0	LowQual	SVLEN=.,100	GT:GQ:DP	{gt}:50:30
"
            );
            let records = format!("{failed}{pass_ref}");
            let r = run_mode(&records, &pass_ref, MIN_GQ);
            assert_eq!(
                at_rs4244285(&r.out),
                None,
                "{mode}/{gt}: whole rejected multiallelic SVLEN span must suppress 94781859"
            );
            assert_eq!(r.outcome.held_references, 1, "{mode}/{gt}");
        }
    }
}

/// A failed SVLEN-only deletion overlapping any base of a multi-base PharmCAT
/// target prevents generating a synthetic 0/0 fill from a surrounding gVCF
/// reference block; a deletion ending one base before the target leaves the
/// synthetic fill intact.
#[test]
fn failed_svlen_deletion_blocks_multibase_synthetic_fill() {
    let block = "chr10	94942200	.	N	<*>	0	.	END=94942210	GT:GQ:MIN_DP	0/0:50:30
";
    let alone = fill(block, "", MIN_GQ);
    assert_eq!(
        alone.outcome.filled,
        ["CYP2C9 chr10:94942205"],
        "control block fills multi-base target"
    );

    // Ends at 94942200 + 6 = 94942206 (overlaps multi-base target 94942205..=94942206).
    let overlaps = "chr10	94942200	.	N	<DEL>	0	LowQual	SVLEN=6	GT:GQ:DP	0/1:50:30
";
    for records in [format!("{block}{overlaps}"), format!("{overlaps}{block}")] {
        let r = fill(&records, "", MIN_GQ);
        assert!(
            r.outcome.filled.is_empty(),
            "failed SVLEN deletion must block multi-base synthetic fill: {:?}",
            r.outcome.filled
        );
    }

    // Ends at 94942200 + 4 = 94942204 (one base short of 94942205).
    let short = "chr10	94942200	.	N	<DEL>	0	LowQual	SVLEN=4	GT:GQ:DP	0/1:50:30
";
    let r = fill(&format!("{block}{short}"), "", MIN_GQ);
    assert_eq!(
        r.outcome.filled,
        ["CYP2C9 chr10:94942205"],
        "1-base-short deletion must not block multi-base synthetic fill"
    );
}
