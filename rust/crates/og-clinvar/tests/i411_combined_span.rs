//! A combined allele (`og clinvar join-adjacent`) never skips a call that
//! lies between its two parts.
//!
//! The combined ALT is ALT1, the reference bases between the parts, then
//! ALT2. When a third call with an ALT allele sits between them on a copy
//! the pair may be on, that copy does not hold the reference there, so the
//! combined ALT is a sequence neither copy carries, and a ClinVar record for
//! it would be a false hit. Before, three homozygous changes in a row gave a
//! combined record for the outer pair too. Now a pair is built only when no
//! such call lies between its parts. A call phased in the same phase set
//! with its ALT on the other haplotype does not stop the pair.

use std::path::PathBuf;

use og_clinvar::join::{self, Mode, WINDOW};
use og_intervals::fasta::Indexed;

/// GRCh38 chr22 from 30000200, as contig t from position 1.
const SEQ: &str = "GCCTGTAATCCCAGCACTTTGGGAGGCTGAG";

/// A scratch reference of its own, removed when dropped.
struct Ref(PathBuf);

impl Ref {
    fn new(tag: &str) -> Ref {
        let dir =
            std::env::temp_dir().join(format!("og-clinvar-span-{}-{tag}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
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

/// A VCF of the records `(pos, ref, alt, format, sample)`.
fn vcf(recs: &[(u32, &str, &str, &str, &str)]) -> String {
    let mut v = String::from(
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    for (pos, r, a, f, s) in recs {
        v.push_str(&format!("t\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\t{f}\t{s}\n"));
    }
    v
}

/// The PGP_JOINED_FROM of every combined record, in build and in prepare
/// mode (which must agree).
fn joined(tag: &str, text: &str) -> Vec<String> {
    let from = |out: Vec<u8>| -> Vec<String> {
        String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let info = l.split('\t').nth(7).unwrap();
                info.split(';')
                    .find_map(|kv| kv.strip_prefix("PGP_JOINED_FROM="))
                    .unwrap()
                    .to_owned()
            })
            .collect()
    };
    let r = Ref::new(tag);
    let mut fa = Indexed::open(r.0.join("ref.fa")).unwrap();
    let mut out = Vec::new();
    join::join(Mode::Build(&mut fa), WINDOW, text.as_bytes(), &mut out).unwrap();
    let mut prep = Vec::new();
    join::join(Mode::Prepare, WINDOW, text.as_bytes(), &mut prep).unwrap();
    let (built, prepared) = (from(out), from(prep));
    assert_eq!(built, prepared, "build and prepare pair the same records");
    built
}

const OUTER: &str = "t:4:T:A|t:6:T:G";

#[test]
fn three_homozygous_changes_give_no_outer_pair() {
    // The reference TGT at 4-6 reads ACG on both copies. The outer pair
    // alone would give TGT>AGG, a sequence on neither copy.
    let hom = ("GT:GQ:DP", "1/1:60:40");
    let got = joined(
        "hom3",
        &vcf(&[
            (4, "T", "A", hom.0, hom.1),
            (5, "G", "C", hom.0, hom.1),
            (6, "T", "G", hom.0, hom.1),
        ]),
    );
    assert_eq!(got, ["t:4:T:A|t:5:G:C", "t:5:G:C|t:6:T:G"], "{got:?}");
}

#[test]
fn the_outer_pair_still_joins_without_a_call_between() {
    let hom = ("GT:GQ:DP", "1/1:60:40");
    let got = joined(
        "hom2",
        &vcf(&[(4, "T", "A", hom.0, hom.1), (6, "T", "G", hom.0, hom.1)]),
    );
    assert_eq!(got, [OUTER]);
    // A record between them with no ALT allele does not stop it.
    let got = joined(
        "ref-mid",
        &vcf(&[
            (4, "T", "A", hom.0, hom.1),
            (5, "G", "C", "GT:GQ:DP", "0/0:60:40"),
            (6, "T", "G", hom.0, hom.1),
        ]),
    );
    assert_eq!(got, [OUTER]);
    // Nor does a call not made at a record with no ALT.
    let got = joined(
        "nocall-noalt",
        &vcf(&[
            (4, "T", "A", hom.0, hom.1),
            (5, "G", ".", "GT:GQ:DP", "./.:60:40"),
            (6, "T", "G", hom.0, hom.1),
        ]),
    );
    assert_eq!(got, [OUTER]);
}

#[test]
fn a_call_between_that_may_share_a_copy_stops_the_pair() {
    let het = ("GT:GQ:DP", "0/1:60:40");
    for (tag, mid, why) in [
        (
            "unphased",
            ("GT:GQ:DP", "0/1:60:40"),
            "an unphased het call",
        ),
        ("half", ("GT:GQ:DP", "./1:60:40"), "a half call"),
        ("hom", ("GT:GQ:DP", "1/1:60:40"), "a homozygous call"),
        ("no-call", ("GT:GQ:DP", "./.:60:40"), "a call not made"),
    ] {
        let got = joined(
            tag,
            &vcf(&[
                (4, "T", "A", het.0, het.1),
                (5, "G", "C", mid.0, mid.1),
                (6, "T", "G", het.0, het.1),
            ]),
        );
        assert!(!got.contains(&OUTER.to_owned()), "{why}: {got:?}");
    }
    // A call that cannot be joined itself, such as a spanning deletion's
    // `*`, still changes the bases between.
    let got = joined(
        "star",
        &vcf(&[
            (4, "T", "A", het.0, het.1),
            (5, "G", "*", "GT:GQ:DP", "0/1:60:40"),
            (6, "T", "G", het.0, het.1),
        ]),
    );
    assert_eq!(got, Vec::<String>::new());
}

#[test]
fn phase_decides_whether_a_call_between_counts() {
    let pair = ("GT:GQ:DP:PS", "1|0:60:40:7");
    let mid = |s: &'static str| ("GT:GQ:DP:PS", s);
    for (tag, m, joins) in [
        // ALT on the other haplotype of the same phase set: the pair's copy
        // holds the reference between the parts.
        ("other-hap", mid("0|1:60:40:7"), true),
        // ALT on the pair's haplotype.
        ("same-hap", mid("1|0:60:40:7"), false),
        // Another phase set: the haplotypes cannot be compared.
        ("other-ps", mid("0|1:60:40:9"), false),
        // A missing allele on the pair's haplotype may be an ALT.
        ("missing", mid(".|1:60:40:7"), false),
        // So it may with no ALT digit anywhere in the call.
        ("missing-ref", mid(".|0:60:40:7"), false),
        // A missing allele on the other haplotype leaves the pair's copy
        // at the reference.
        ("missing-other", mid("0|.:60:40:7"), true),
    ] {
        let got = joined(
            tag,
            &vcf(&[
                (4, "T", "A", pair.0, pair.1),
                (5, "G", "C", m.0, m.1),
                (6, "T", "G", pair.0, pair.1),
            ]),
        );
        assert_eq!(got.contains(&OUTER.to_owned()), joins, "{tag}: {got:?}");
    }
}

#[test]
fn a_call_between_without_ps_shares_the_implicit_phase_set() {
    // Parts phased with no PS share the implicit phase set `.`; so does a
    // call between them with no PS and no ALT digit.
    let pair = ("GT:GQ:DP", "1|0:60:40");
    for (tag, m, joins) in [
        ("implicit-missing-other", "0|.:60:40", true),
        ("implicit-missing-ref", ".|0:60:40", false),
    ] {
        let got = joined(
            tag,
            &vcf(&[
                (4, "T", "A", pair.0, pair.1),
                (5, "G", "C", "GT:GQ:DP", m),
                (6, "T", "G", pair.0, pair.1),
            ]),
        );
        assert_eq!(got.contains(&OUTER.to_owned()), joins, "{tag}: {got:?}");
    }
}

#[test]
fn a_symbolic_deletion_reaching_into_the_gap_stops_the_pair() {
    // A <DEL> anchored at 3 (REF C) whose END reaches 6 deletes 4-6, the
    // first part and the bases after it: its REF is only the anchor, so
    // the span is its END. Build and prepare must both leave the pair out.
    let het = ("GT:GQ:DP", "0/1:60:40");
    let with_info = |alt: &str, info: &str| {
        vcf(&[
            (3, "C", "<DEL>", "GT:GQ:DP", "0/1:60:40"),
            (4, "T", "A", het.0, het.1),
            (9, "T", "C", het.0, het.1),
        ])
        .replace(
            "t\t3\t.\tC\t<DEL>\t50\tPASS\t.\t",
            &format!("t\t3\t.\tC\t{alt}\t50\tPASS\t{info}\t"),
        )
    };
    let got = joined("del-into-gap", &with_info("<DEL>", "SVTYPE=DEL;END=6"));
    assert_eq!(got, Vec::<String>::new(), "{got:?}");
    // With no END, the declared length gives the same span.
    let got = joined("del-svlen", &with_info("<DEL>", "SVTYPE=DEL;SVLEN=-3"));
    assert_eq!(got, Vec::<String>::new(), "{got:?}");
    // A deletion that ends at its anchor leaves the bases between the parts
    // alone: the pair joins. So does an insertion, whose length is not a
    // span of reference.
    let got = joined("del-at-anchor", &with_info("<DEL>", "SVTYPE=DEL;END=3"));
    assert_eq!(got, ["t:4:T:A|t:9:T:C"], "{got:?}");
    let got = joined("ins-svlen", &with_info("<INS>", "SVTYPE=INS;SVLEN=8"));
    assert_eq!(got, ["t:4:T:A|t:9:T:C"], "{got:?}");
}

#[test]
fn a_per_allele_phase_set_list_is_unresolved_phase() {
    // The pair is phased with no PS. A call between them with its ALT on
    // the other haplotype would not count, but when it names its phase sets
    // per allele (PSL), its phase set may be another one: it stops the pair.
    let pair = ("GT:GQ:DP", "1|0:60:40");
    let with_mid = |m: (&'static str, &'static str)| {
        vcf(&[
            (4, "T", "A", pair.0, pair.1),
            (5, "G", "C", m.0, m.1),
            (6, "T", "G", pair.0, pair.1),
        ])
    };
    let got = joined("psl-mid", &with_mid(("GT:GQ:DP:PSL", "0|1:60:40:5,5")));
    assert!(!got.contains(&OUTER.to_owned()), "{got:?}");
    // An empty list (every value `.`) says nothing more than no PSL.
    let got = joined("psl-empty", &with_mid(("GT:GQ:DP:PSL", "0|1:60:40:.,.")));
    assert!(got.contains(&OUTER.to_owned()), "{got:?}");
    // A part with a populated PSL is unphased and cannot join a phased het.
    let got = joined(
        "psl-part",
        &vcf(&[
            (4, "T", "A", "GT:GQ:DP:PSL", "1|0:60:40:5,5"),
            (6, "T", "G", pair.0, pair.1),
        ]),
    );
    assert_eq!(got, Vec::<String>::new(), "{got:?}");
}

#[test]
fn an_insertion_anchored_on_the_first_parts_last_base_stops_the_pair() {
    // TCC at 4 puts CC right after the first part's base, so between the
    // parts: a copy with it reads A CC G G, not the combined AGG.
    let het = ("GT:GQ:DP", "0/1:60:40");
    let got = joined(
        "ins-at-end",
        &vcf(&[
            (4, "T", "A", het.0, het.1),
            (4, "T", "TCC", het.0, het.1),
            (6, "T", "G", het.0, het.1),
        ]),
    );
    assert!(!got.iter().any(|j| j == OUTER), "{got:?}");
    // Anchored one base before the first part, it is not between them.
    let got = joined(
        "ins-before",
        &vcf(&[
            (3, "C", "CAA", het.0, het.1),
            (4, "T", "A", het.0, het.1),
            (6, "T", "G", het.0, het.1),
        ]),
    );
    assert!(got.iter().any(|j| j == OUTER), "{got:?}");
    // A first part that is itself the insertion still joins.
    let got = joined(
        "ins-first",
        &vcf(&[(4, "T", "TCC", het.0, het.1), (6, "T", "G", het.0, het.1)]),
    );
    assert_eq!(got, ["t:4:T:TCC|t:6:T:G"], "{got:?}");
}

#[test]
fn the_intervening_call_is_compared_with_the_combined_haplotype() {
    for (left, right) in [("1/1:.", "1|0:7"), ("1|0:7", "1/1:.")] {
        for (middle, allowed) in [("0|1:7", true), ("1|0:7", false), ("0|1:8", false)] {
            let got = joined(
                "mixed",
                &vcf(&[
                    (4, "T", "A", "GT:PS", left),
                    (5, "G", "C", "GT:PS", middle),
                    (6, "T", "G", "GT:PS", right),
                ]),
            );
            assert_eq!(got.iter().any(|p| p == OUTER), allowed, "{got:?}");
        }
    }
}
