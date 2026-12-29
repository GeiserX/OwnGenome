//! A combined allele whose parts share a padding base
//! (`og clinvar join-adjacent`).
//!
//! A caller can write the delins AC>G as two records at one position: A>G
//! and AC>A, whose first A is only the padding base of the deletion. The two
//! change different bases (A to G, and the C deleted), yet their REF spans
//! overlap, and the join refused any pair whose REF spans overlap. So the
//! combined AC>G was never built, and a ClinVar record for AC>G found no
//! match. Now such a pair is joined when both parts are surely on one copy
//! and their changes do not touch; a pair on two copies, or two changes of
//! the same base, still gives nothing.
//!
//! Each check builds the combined records of two calls on a small
//! reference, through `build` and through `prepare`, a fill of
//! `PGP_JOIN_SEQ` as `bcftools +fill-from-fasta` does it, and `finish`.

use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use og_clinvar::hits;
use og_clinvar::join::{self, Mode, WINDOW};
use og_intervals::fasta::Indexed;

/// GRCh38 chr22 from 30000200, as contig t from position 1. Position 16 is
/// A and 17 is C, so AC>G at 16 is a delins.
const SEQ: &str = "GCCTGTAATCCCAGCACTTTGGGAGGCTGAG";

const HEAD: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=t,length=31>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

/// The ClinVar columns step 06 copies onto a matched record.
const CV: &str = "GENEINFO=SYNTH:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts";

/// A scratch reference of its own, removed when dropped.
struct Ref(PathBuf);

impl Ref {
    fn new(tag: &str) -> Ref {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let dir = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let name = format!("og-clinvar-i411-pad-{}-{tag}-{id}", std::process::id());
            let path = std::env::temp_dir().join(name);
            match std::fs::create_dir(&path) {
                Ok(()) => break path,
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => panic!("cannot create fixture directory: {}", e.kind()),
            }
        };
        std::fs::write(dir.join("ref.fa"), format!(">t\n{SEQ}\n")).unwrap();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("t\t{}\t3\t{}\t{}\n", SEQ.len(), SEQ.len(), SEQ.len() + 1),
        )
        .unwrap();
        Ref(dir)
    }
}

impl Drop for Ref {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn references_with_the_same_tag_are_independent() {
    let first = Ref::new("shared");
    let second = Ref::new("shared");
    drop(first);
    assert!(second.0.join("ref.fa").is_file());
    assert!(second.0.join("ref.fa.fai").is_file());
}

/// One call: POS, REF, ALT and the sample's FORMAT and value.
fn rec(pos: u32, r: &str, a: &str, fmt: &str, smp: &str) -> String {
    format!("t\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\t{fmt}\t{smp}\n")
}

fn records(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

/// What `bcftools +fill-from-fasta -- -c INFO/PGP_JOIN_SEQ` does: the
/// reference bases from POS for the length of REF.
fn fill(vcf: &str) -> String {
    vcf.lines()
        .map(|line| {
            if line.starts_with('#') {
                return line.to_owned() + "\n";
            }
            let mut f: Vec<String> = line.split('\t').map(str::to_owned).collect();
            let pos: usize = f[1].parse().unwrap();
            let seq = &SEQ[pos - 1..pos - 1 + f[3].len()];
            f[7] = f[7].replacen("PGP_JOIN_SEQ=.", &format!("PGP_JOIN_SEQ={seq}"), 1);
            f.join("\t") + "\n"
        })
        .collect()
}

/// The combined records `build` writes for these calls, after checking
/// that prepare, fill and finish write the same ones.
fn combined(tag: &str, calls: &[String]) -> Vec<String> {
    let input = HEAD.to_owned() + &calls.concat();
    let r = Ref::new(tag);
    let mut fa = Indexed::open(r.0.join("ref.fa")).unwrap();
    let mut out = Vec::new();
    join::join(Mode::Build(&mut fa), WINDOW, input.as_bytes(), &mut out).unwrap();
    let built = records(&String::from_utf8(out).unwrap());
    let mut prep = Vec::new();
    join::join(Mode::Prepare, WINDOW, input.as_bytes(), &mut prep).unwrap();
    let filled = fill(&String::from_utf8(prep).unwrap());
    let mut fin = Vec::new();
    join::finish(filled.as_bytes(), &mut fin).unwrap();
    assert_eq!(
        records(&String::from_utf8(fin).unwrap()),
        built,
        "prepare | fill | finish writes what build writes"
    );
    built
}

/// CHROM, POS, REF and ALT of a record.
fn allele(record: &str) -> Vec<&str> {
    let f: Vec<&str> = record.split('\t').collect();
    vec![f[0], f[1], f[3], f[4]]
}

const SNV: (u32, &str, &str) = (16, "A", "G");
const DEL: (u32, &str, &str) = (16, "AC", "A");

fn call(v: (u32, &str, &str), fmt: &str, smp: &str) -> String {
    rec(v.0, v.1, v.2, fmt, smp)
}

#[test]
fn a_phased_snv_and_deletion_sharing_the_padding_base_give_the_delins() {
    // Either order of the two records at one position.
    for (tag, first, second) in [("snv-first", SNV, DEL), ("del-first", DEL, SNV)] {
        let out = combined(
            tag,
            &[
                call(first, "GT:PS", "0|1:100"),
                call(second, "GT:PS", "0|1:100"),
            ],
        );
        assert_eq!(out.len(), 1, "{tag}: {out:?}");
        assert_eq!(allele(&out[0]), ["t", "16", "AC", "G"], "{tag}: {out:?}");
        let f: Vec<&str> = out[0].split('\t').collect();
        assert_eq!((f[8], f[9]), ("GT:PS", "0|1:100"), "{tag}");
        let from = format!(
            "PGP_JOINED_FROM=t:16:{}:{}|t:16:{}:{}",
            first.1, first.2, second.1, second.2
        );
        assert_eq!(f[7], from, "{tag}");

        // The combined record is the allele of a ClinVar AC>G record, so
        // with ClinVar's columns on it, it is a hit of its own.
        let mut c: Vec<String> = f.iter().map(|s| (*s).to_owned()).collect();
        c[7] = format!("{CV};{}", c[7]);
        let mut hit = Vec::new();
        hits::hits(format!("#CHROM\n{}\n", c.join("\t")).as_bytes(), &mut hit).unwrap();
        let hit = String::from_utf8(hit).unwrap();
        assert!(
            hit.contains("combined allele of t:16"),
            "{tag}: the delins is reported: {hit}"
        );
    }
}

#[test]
fn both_parts_homozygous_give_the_delins() {
    let out = combined("hom", &[call(SNV, "GT", "1/1"), call(DEL, "GT", "1/1")]);
    assert_eq!(out.len(), 1, "{out:?}");
    assert_eq!(allele(&out[0]), ["t", "16", "AC", "G"]);
}

/// A complete hom alt part is on every copy, so it shares one with a het
/// part however that part is phased: the delins is carried once, and an
/// unphased one says that its parts share a copy.
#[test]
fn a_homozygous_part_and_a_het_part_give_the_delins_once() {
    for (tag, snv, del, want, flag) in [
        ("hom-snv", "1/1", "0/1", "0/1", true),
        ("hom-del", "0/1", "1/1", "0/1", true),
        ("hom-phased", "1/1", "0|1", "0|1", true),
        // One copy only: the genotype of a haploid contig.
        ("haploid", "1", "1", "1", false),
    ] {
        let out = combined(tag, &[call(SNV, "GT", snv), call(DEL, "GT", del)]);
        assert_eq!(out.len(), 1, "{tag}: {out:?}");
        assert_eq!(allele(&out[0]), ["t", "16", "AC", "G"], "{tag}");
        let f: Vec<&str> = out[0].split('\t').collect();
        assert_eq!(f[9], want, "{tag}: {out:?}");
        assert_eq!(f[7].contains("PGP_SHARED_COPY"), flag, "{tag}: {out:?}");
    }
}

/// A third call whose ALT is not plain bases can change the span too: a
/// `*` (the base is deleted), a symbolic deletion that reaches it, or a
/// record with a missing allele. On the other copy, or past the span, it
/// changes nothing.
#[test]
fn a_third_call_without_plain_bases_drops_the_pair() {
    let del = |pos: u32, end: u32, gt: &str| {
        format!("t\t{pos}\t.\tN\t<DEL>\t50\tPASS\tEND={end}\tGT:PS\t{gt}:100\n")
    };
    let pair = || [call(SNV, "GT:PS", "0|1:100"), call(DEL, "GT:PS", "0|1:100")];
    for (tag, third, at, keep) in [
        ("star", call((17, "C", "*"), "GT:PS", "0|1:100"), 2, false),
        (
            "star-other",
            call((17, "C", "*"), "GT:PS", "1|0:100"),
            2,
            true,
        ),
        ("del-over", del(10, 20, "0|1"), 0, false),
        ("del-over-other", del(10, 20, "1|0"), 0, true),
        ("del-before", del(10, 15, "0|1"), 0, true),
        ("missing", call((17, "C", "T"), "GT", "./."), 2, false),
        ("past", call((18, "C", "T"), "GT:PS", "0|1:100"), 2, true),
    ] {
        let mut calls = pair().to_vec();
        calls.insert(at, third);
        let out = combined(tag, &calls);
        assert_eq!(
            out.iter().any(|r| allele(r) == ["t", "16", "AC", "G"]),
            keep,
            "{tag}: {out:?}"
        );
    }
}

#[test]
fn parts_on_two_copies_or_maybe_on_two_copies_give_nothing() {
    for (tag, a, b) in [
        ("opposite", ("GT:PS", "0|1:100"), ("GT:PS", "1|0:100")),
        ("two-sets", ("GT:PS", "0|1:100"), ("GT:PS", "0|1:200")),
        // An unphased het pair can be one change on each copy.
        ("unphased", ("GT", "0/1"), ("GT", "0/1")),
    ] {
        let out = combined(tag, &[call(SNV, a.0, a.1), call(DEL, b.0, b.1)]);
        assert!(out.is_empty(), "{tag}: {out:?}");
    }
}

#[test]
fn two_changes_of_one_base_give_nothing() {
    let phased = ("GT:PS", "0|1:100");
    for (tag, first, second) in [
        // Two ALTs for the same base.
        ("same-base", (16, "A", "G"), (16, "A", "T")),
        // The deletion removes the base the SNV changes.
        ("deleted-base", (16, "AC", "A"), (17, "C", "T")),
        // In the CCC run, the deleted C can be any of the three, so the
        // C>T before the run cannot be placed against it.
        ("repeat", (10, "C", "T"), (10, "CC", "C")),
        // The deleted C can also be the one at 12, past both REFs, and then
        // the TA inserted before 12 sits on the other side of it.
        ("repeat-past-the-span", (10, "CC", "C"), (11, "C", "CTA")),
    ] {
        let out = combined(
            tag,
            &[
                call(first, phased.0, phased.1),
                call(second, phased.0, phased.1),
            ],
        );
        assert!(out.is_empty(), "{tag}: {out:?}");
    }
}

#[test]
fn neighbours_apart_join_as_before() {
    // T>A at 4 and T>C at 9 on one copy: the reference bases between them.
    let out = combined(
        "apart",
        &[
            rec(4, "T", "A", "GT:PS", "0|1:100"),
            rec(9, "T", "C", "GT:PS", "0|1:100"),
        ],
    );
    assert_eq!(out.len(), 1, "{out:?}");
    assert_eq!(allele(&out[0]), ["t", "4", "TGTAAT", "AGTAAC"]);
}

#[test]
fn two_deletions_that_remove_the_whole_span_keep_a_padding_base() {
    let phased = ("GT:PS", "0|1:100");
    for (tag, a, b, want) in [
        // At 16, AC>C deletes the A and AC>A deletes the C. Together they
        // delete AC, written with the C at 15 before it.
        (
            "inside",
            (16, "AC", "C"),
            (16, "AC", "A"),
            ["t", "15", "CAC", "C"],
        ),
        // At the start of the sequence there is no base before, so the
        // deletion keeps the base after it (VCF v4.3, section 1.6.1).
        (
            "at-start",
            (1, "GC", "C"),
            (1, "GC", "G"),
            ["t", "1", "GCC", "C"],
        ),
    ] {
        for (order, first, second) in [("ab", a, b), ("ba", b, a)] {
            let tag = format!("{tag}-{order}");
            let out = combined(
                &tag,
                &[
                    call(first, phased.0, phased.1),
                    call(second, phased.0, phased.1),
                ],
            );
            assert_eq!(out.len(), 1, "{tag}: {out:?}");
            assert_eq!(allele(&out[0]), want, "{tag}: {out:?}");
        }
    }
}

#[test]
fn records_out_of_order_give_nothing() {
    // A record before the one above it cannot be placed against it.
    let phased = ("GT:PS", "0|1:100");
    let out = combined(
        "unsorted",
        &[
            call((17, "C", "T"), phased.0, phased.1),
            call((16, "A", "G"), phased.0, phased.1),
        ],
    );
    assert!(out.is_empty(), "{out:?}");
}

/// The POS column of each record, in the order written.
fn positions(out: &[String]) -> Vec<u32> {
    out.iter().map(|r| allele(r)[1].parse().unwrap()).collect()
}

#[test]
fn records_from_pairs_at_one_position_stay_sorted_by_the_pos_they_get() {
    // At 16, in one phase set: on the second copy A>G with AC>ACT gives
    // AC>GCT at 16, and on the first copy AC>C with AC>A deletes the whole
    // AC, written from the C at 15. Both pairs start at 16 and the first is
    // found first, so writing them in the order found put 16 before 15: a
    // VCF that cannot be indexed. The calls of one copy change nothing of
    // the other copy's pair, so both pairs are written. `combined` checks
    // that prepare, fill and finish write the same records in the same
    // order.
    let (one, two) = (("GT:PS", "1|0:100"), ("GT:PS", "0|1:100"));
    let out = combined(
        "one-pos",
        &[
            call((16, "A", "G"), two.0, two.1),
            call((16, "AC", "ACT"), two.0, two.1),
            call((16, "AC", "C"), one.0, one.1),
            call((16, "AC", "A"), one.0, one.1),
        ],
    );
    let alleles: Vec<Vec<&str>> = out.iter().map(|r| allele(r)).collect();
    assert_eq!(
        alleles,
        [["t", "15", "CAC", "C"], ["t", "16", "AC", "GCT"]],
        "both records, lowest POS first: {out:?}"
    );
    let pos = positions(&out);
    assert!(pos.windows(2).all(|w| w[0] <= w[1]), "{pos:?}");
}

/// A third call on the copy inside a pair's span: at 16 on one copy, A>G,
/// A>AT and AC>A read GT where the reference reads AC, so neither AC>G
/// (A>G with AC>A) nor AC>AT (A>AT with AC>A) is an allele the copy
/// carries, and neither is written, in any order of the three records, by
/// `build` or by prepare, fill and finish. A>G with A>AT, whose span is the
/// A alone, still gives A>GT: the deleted C is past it. Controls: the third
/// call on the other copy leaves AC>G; in another phase set it may be on
/// the same copy, so AC>G is not written.
#[test]
fn a_third_call_on_the_copy_inside_the_span_drops_the_pair() {
    let calls = [(16, "A", "G"), (16, "A", "AT"), (16, "AC", "A")];
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    for order in orders {
        let tag = format!("third-{}{}{}", order[0], order[1], order[2]);
        let out = combined(&tag, &order.map(|i| call(calls[i], "GT:PS", "0|1:100")));
        let alleles: Vec<Vec<&str>> = out.iter().map(|r| allele(r)).collect();
        assert_eq!(alleles, [["t", "16", "A", "GT"]], "{tag}: {out:?}");
    }
    // control: the insertion on the other copy
    let out = combined(
        "third-other-copy",
        &[
            call(SNV, "GT:PS", "0|1:100"),
            call((16, "A", "AT"), "GT:PS", "1|0:100"),
            call(DEL, "GT:PS", "0|1:100"),
        ],
    );
    let alleles: Vec<Vec<&str>> = out.iter().map(|r| allele(r)).collect();
    assert_eq!(alleles, [["t", "16", "AC", "G"]], "{out:?}");
    // another phase set: it may be the same copy
    let out = combined(
        "third-other-set",
        &[
            call(SNV, "GT:PS", "0|1:100"),
            call((16, "A", "AT"), "GT:PS", "0|1:200"),
            call(DEL, "GT:PS", "0|1:100"),
        ],
    );
    assert!(out.is_empty(), "{out:?}");
}

/// A missing allele cannot establish that the insertion is in trans.
/// Exercise an insertion seen before, between and after the pair's parts.
#[test]
fn a_partial_third_call_cannot_prove_the_pair_is_intact() {
    for (case, insertion, keep) in [
        ("unphased", "1/.:100", false),
        ("unphased-reversed", "./1:100", false),
        ("phased", "1|.:100", false),
        ("phased-reversed", ".|1:100", false),
        ("heterozygous", "0/1:100", false),
        ("trans", "1|0:100", true),
    ] {
        for at in 0..=2 {
            let mut calls = vec![call(SNV, "GT:PS", "0|1:100"), call(DEL, "GT:PS", "0|1:100")];
            calls.insert(at, call((16, "A", "AT"), "GT:PS", insertion));
            let out = combined(case, &calls);
            assert_eq!(
                out.iter().any(|r| allele(r) == ["t", "16", "AC", "G"]),
                keep,
                "{case} at {at}"
            );
        }
    }
}

/// A pair whose span ends at the last base of the sequence (31 bases): A>T
/// and AG>A at 30 are AG>T. `prepare` asks the fill for the base before the
/// span and the span only, as no base follows it: asking one past the end
/// makes `bcftools +fill-from-fasta` stop (htslib fetches fewer bases than
/// asked for). The fill here takes the bases as the plugin does and fails
/// the same way on a request past the end.
#[test]
fn a_pair_that_ends_at_the_last_base_asks_for_no_base_past_it() {
    let calls = [
        call((30, "A", "T"), "GT:PS", "0|1:100"),
        call((30, "AG", "A"), "GT:PS", "0|1:100"),
    ];
    let out = combined("terminal", &calls);
    let alleles: Vec<Vec<&str>> = out.iter().map(|r| allele(r)).collect();
    assert_eq!(alleles, [["t", "30", "AG", "T"]], "{out:?}");
    let mut prep = Vec::new();
    join::join(
        Mode::Prepare,
        WINDOW,
        (HEAD.to_owned() + &calls.concat()).as_bytes(),
        &mut prep,
    )
    .unwrap();
    let cand = records(&String::from_utf8(prep).unwrap());
    assert_eq!(cand.len(), 1, "{cand:?}");
    let f: Vec<&str> = cand[0].split('\t').collect();
    assert_eq!((f[1], f[3]), ("29", "NNN"), "{cand:?}");
    // A sequence whose length the header does not declare: prepare cannot
    // bound the request, so it writes no candidate for such a pair.
    let bare = HEAD.replace("##contig=<ID=t,length=31>\n", "");
    let mut prep = Vec::new();
    join::join(
        Mode::Prepare,
        WINDOW,
        (bare + &calls.concat()).as_bytes(),
        &mut prep,
    )
    .unwrap();
    assert!(records(&String::from_utf8(prep).unwrap()).is_empty());
}
