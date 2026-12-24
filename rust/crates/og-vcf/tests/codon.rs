//! What two SNVs in one codon give together (`og_vcf::codon`), on made-up
//! records with the CSQ fields VEP writes.

use og_vcf::codon::{Copies, Effect, Phase, Reading, Scan, TxSet, is_reason, scan, translate};

const FIELDS: &str = "Allele|Consequence|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL|Protein_position|Codons|MAX_AF|gnomADe_AF|gnomADg_AF";

/// One CSQ entry on the MANE transcript of gene G.
fn entry(consequence: &str, protein: &str, codons: &str, af: &str) -> String {
    format!("X|{consequence}|G|ENSG1|ENST1|NM_1.1|YES|{protein}|{codons}|{af}|{af}|{af}")
}

/// (chrom, position, REF, ALT, FILTER, GT, CSQ)
type Line<'a> = (&'a str, u32, &'a str, &'a str, &'a str, &'a str, String);

fn vcf(fields: &str, lines: &[Line]) -> String {
    let mut out = format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: {fields}\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    for (chrom, pos, r, a, filter, gt, csq) in lines {
        out.push_str(&format!(
            "{chrom}\t{pos}\t.\t{r}\t{a}\t50\t{filter}\tCSQ={csq}\tGT:GQ\t{gt}:50\n"
        ));
    }
    out
}

fn read(lines: &[Line]) -> Scan {
    scan(vcf(FIELDS, lines).as_bytes()).unwrap().unwrap()
}

/// The record of a `Codons` value on the forward strand, in codon 141, whose
/// first base is at chr1:100.
fn snv<'a>(consequence: &str, codons: &'a str, gt: &'a str) -> Line<'a> {
    let at = codons.find(|c: char| c.is_ascii_uppercase()).unwrap();
    let csq = entry(consequence, "141", codons, "0.0001");
    let (r, a) = (&codons[at..=at], &codons[at + 4..=at + 4]);
    ("chr1", 100 + at as u32, r, a, "PASS", gt, csq)
}

/// Two SNVs of one codon, with the genotypes given.
fn two(first: (&str, &str), second: (&str, &str), gts: [&str; 2]) -> Scan {
    read(&[
        snv(first.0, first.1, gts[0]),
        snv(second.0, second.1, gts[1]),
    ])
}

/// (codon, phase) of each reading, in order; no codon for one in trans.
fn codons(r: &[Reading]) -> Vec<(String, Phase)> {
    r.iter()
        .map(|r| {
            let codon = r
                .together
                .map(|(c, _)| String::from_utf8(c.to_vec()).unwrap());
            (codon.unwrap_or_default(), r.phase)
        })
        .collect()
}

fn named(want: &[(&str, Phase)]) -> Vec<(String, Phase)> {
    want.iter().map(|(c, p)| ((*c).to_owned(), *p)).collect()
}

fn readings(s: &Scan, phase: Phase) -> Vec<Reading> {
    s.groups[0].readings(&s.snvs, |_, _| phase)
}

/// (codon, protein change, effect) of the one reading, in cis.
fn together(s: &Scan) -> (String, String, Effect) {
    let r = readings(s, Phase::Cis);
    assert_eq!(r.len(), 1, "{r:?}");
    let (codon, effect) = r[0].together.unwrap();
    let text = String::from_utf8(codon.to_vec()).unwrap();
    (text, s.groups[0].protein(codon), effect)
}

const HET: [&str; 2] = ["0/1", "0/1"];

#[test]
fn the_genetic_code_is_the_standard_one() {
    // Every amino acid with all its codons, written apart from the table.
    let code = "F TTT TTC|L TTA TTG CTT CTC CTA CTG|I ATT ATC ATA|M ATG|V GTT GTC GTA GTG|\
                S TCT TCC TCA TCG AGT AGC|P CCT CCC CCA CCG|T ACT ACC ACA ACG|A GCT GCC GCA GCG|\
                Y TAT TAC|* TAA TAG TGA|H CAT CAC|Q CAA CAG|N AAT AAC|K AAA AAG|D GAT GAC|\
                E GAA GAG|C TGT TGC|W TGG|R CGT CGC CGA CGG AGA AGG|G GGT GGC GGA GGG";
    let mut seen = 0;
    for line in code.split('|') {
        let mut words = line.split_whitespace();
        let aa = words.next().unwrap().as_bytes()[0];
        for codon in words {
            assert_eq!(translate(codon.as_bytes().try_into().unwrap()), Some(aa));
            seen += 1;
        }
    }
    assert_eq!(seen, 64);
    assert_eq!(translate(*b"ANG"), None);
}

#[test]
fn each_effect_is_read_against_the_snvs_alone() {
    let missense = "missense_variant";
    for (first, second, codon, protein, effect) in [
        // Ser>Leu and Ser>Pro alone: CTA, Leu, as one alone. A control.
        (
            (missense, "tCa/tTa"),
            (missense, "Tca/Cca"),
            "CTA",
            "p.Ser141Leu",
            Effect::AsAlone,
        ),
        // Gln>Arg and Gln>Glu alone; Gly together.
        (
            (missense, "cAg/cGg"),
            (missense, "Cag/Gag"),
            "GGG",
            "p.Gln141Gly",
            Effect::OtherAminoAcid,
        ),
        // Tyr>Ser by its second base and Tyr>stop by its third: TCA, Ser.
        (
            (missense, "tAc/tCc"),
            ("stop_gained", "taC/taA"),
            "TCA",
            "p.Tyr141Ser",
            Effect::StopRemoved,
        ),
        // Lys>Glu and a synonymous change: Glu, as one alone.
        (
            (missense, "Aag/Gag"),
            ("synonymous_variant", "aaG/aaA"),
            "GAA",
            "p.Lys141Glu",
            Effect::AsAlone,
        ),
        // CGT, Arg: TGT is Cys and CGA is Arg, neither a stop; TGA is.
        (
            (missense, "Cgt/Tgt"),
            ("synonymous_variant", "cgT/cgA"),
            "TGA",
            "p.Arg141Ter",
            Effect::StopGained,
        ),
        // AGA, Arg: CGA is Arg; AGC is Ser; CGC is Arg again.
        (
            ("synonymous_variant", "Aga/Cga"),
            (missense, "agA/agC"),
            "CGC",
            "p.Arg141=",
            Effect::AminoAcidRestored,
        ),
        // A stop either way.
        (
            ("stop_gained", "tCa/tAa"),
            ("synonymous_variant", "tcA/tcG"),
            "TAG",
            "p.Ser141Ter",
            Effect::AsAlone,
        ),
        // The natural stop: TGA to TAA and back.
        (
            ("stop_retained_variant", "tGa/tAa"),
            ("stop_lost", "tgA/tgG"),
            "TAG",
            "p.Ter141=",
            Effect::StopLossRemoved,
        ),
        (
            ("stop_retained_variant", "taA/taG"),
            ("stop_retained_variant", "tAa/tGa"),
            "TGG",
            "p.Ter141Trp",
            Effect::StopLost,
        ),
    ] {
        let s = two(first, second, HET);
        assert_eq!(
            together(&s),
            (codon.to_owned(), protein.to_owned(), effect),
            "{first:?} {second:?}"
        );
    }
}

/// A changed start codon is lost, whatever else changes.
#[test]
fn a_lost_start_codon_reads_as_each_snv_alone() {
    let start = [("Atg/Gtg", 100, "A", "G"), ("aTg/aCg", 101, "T", "C")];
    let lines = start.map(|(codons, pos, r, a)| {
        let csq = entry("start_lost", "1", codons, "0.0001");
        ("chr1", pos, r, a, "PASS", "0/1", csq)
    });
    assert_eq!(
        together(&read(&lines)),
        ("GCG".to_owned(), "p.Met1Ala".to_owned(), Effect::AsAlone)
    );
}

#[test]
fn a_selenocysteine_is_not_read_as_a_stop() {
    let s = two(
        ("missense_variant", "tGa/tCa"),
        ("missense_variant", "tgA/tgC"),
        HET,
    );
    assert_eq!(s.groups.len(), 1);
    assert!(readings(&s, Phase::Cis).is_empty());
}

const STOP: ((&str, &str), (&str, &str)) = (
    ("missense_variant", "Cgt/Tgt"),
    ("synonymous_variant", "cgT/cgA"),
);

#[test]
fn only_a_shared_copy_makes_a_new_codon() {
    // Two hets: the reads decide.
    let s = two(STOP.0, STOP.1, HET);
    assert_eq!(s.groups[0].open_pairs(&s.snvs), [(0, 1)]);
    let one = |p| readings(&s, p).remove(0);
    let new = Some((*b"TGA", Effect::StopGained));
    assert_eq!(
        (one(Phase::Cis).together, one(Phase::Cis).every_copy),
        (new, false)
    );
    assert_eq!(one(Phase::Unknown).phase, Phase::Unknown);
    assert_eq!(one(Phase::Unknown).together, new);
    assert_eq!(one(Phase::Trans).together, None);

    // A homozygous one is on every copy: nothing to ask, one copy or both.
    for (gts, every) in [
        (["1/1", "0/1"], false),
        (["0/1", "1|1"], false),
        (["1/1", "1/1"], true),
        (["1", "1"], true),
    ] {
        let s = two(STOP.0, STOP.1, gts);
        assert!(s.groups[0].open_pairs(&s.snvs).is_empty(), "{gts:?}");
        let r = readings(&s, Phase::Unknown);
        assert_eq!(r.len(), 1, "{gts:?}");
        assert_eq!(
            (r[0].phase, r[0].every_copy),
            (Phase::Cis, every),
            "{gts:?}"
        );
        assert_eq!(r[0].together, new, "{gts:?}");
    }

    // A half-called allele is on one copy.
    let s = two(STOP.0, STOP.1, ["./1", "1/."]);
    assert!(s.snvs.iter().all(|v| v.copies == Copies::One));
    assert_eq!(s.groups[0].open_pairs(&s.snvs).len(), 1);
}

#[test]
fn three_snvs_are_read_by_the_copies_they_share() {
    let three = |gts: [&'static str; 3]| {
        read(&[
            snv("missense_variant", "Cgt/Tgt", gts[0]),
            snv("missense_variant", "cGt/cAt", gts[1]),
            snv("missense_variant", "cgT/cgA", gts[2]),
        ])
    };
    let s = three(["0/1"; 3]);
    let got = s.groups[0].readings(&s.snvs, |_, _| Phase::Cis);
    assert_eq!(codons(&got), [("TAA".to_owned(), Phase::Cis)]);
    // The first and the third on one copy, the second on the other.
    let got = s.groups[0].readings(&s.snvs, |a, b| {
        if (a, b) == (0, 2) {
            Phase::Cis
        } else {
            Phase::Trans
        }
    });
    assert!(
        codons(&got).contains(&("TGA".to_owned(), Phase::Cis)),
        "{got:?}"
    );
    assert_eq!(got.iter().filter(|r| r.phase == Phase::Trans).count(), 1);
    // The third of unknown phase: both codons are only possible.
    let got = s.groups[0].readings(&s.snvs, |a, b| {
        if (a, b) == (0, 1) {
            Phase::Cis
        } else {
            Phase::Unknown
        }
    });
    assert_eq!(
        codons(&got),
        [
            ("TAA".to_owned(), Phase::Unknown),
            ("TAT".to_owned(), Phase::Unknown)
        ]
    );
    // One homozygous, the hets on different copies: a codon on each.
    let s = three(["0/1", "1/1", "0/1"]);
    let got = s.groups[0].readings(&s.snvs, |_, _| Phase::Trans);
    assert_eq!(
        codons(&got),
        [
            ("TAT".to_owned(), Phase::Cis),
            ("CAA".to_owned(), Phase::Cis)
        ]
    );
}

/// CCA (Pro) with a homozygous C>T and C>A, and a heterozygous A>C: one copy
/// holds TAC (Tyr), the other TAA, a stop.
#[test]
fn the_copy_without_the_heterozygous_snv_is_read_too() {
    let s = read(&[
        snv("missense_variant", "Cca/Tca", "1/1"),
        snv("missense_variant", "cCa/cAa", "1/1"),
        snv("synonymous_variant", "ccA/ccC", "0/1"),
    ]);
    let got = readings(&s, Phase::Unknown);
    assert_eq!(
        codons(&got),
        named(&[("TAC", Phase::Cis), ("TAA", Phase::Cis)])
    );
    assert_eq!(got[1].together, Some((*b"TAA", Effect::StopGained)));
    assert_eq!(got[1].members, [0, 1]);
    assert!(got.iter().all(|r| !r.every_copy));
}

/// CCC (Pro) with a heterozygous change of each base: T, A and A.
fn three_hets() -> Scan {
    read(&[
        snv("missense_variant", "Ccc/Tcc", "0/1"),
        snv("missense_variant", "cCc/cAc", "0/1"),
        snv("synonymous_variant", "ccC/ccA", "0/1"),
    ])
}

#[test]
fn three_unphased_snvs_can_all_share_a_copy() {
    let s = three_hets();
    let mut got = codons(&readings(&s, Phase::Unknown));
    got.sort_by(|a, b| a.0.cmp(&b.0));
    // The stop needs all three; CAA, TAC and TCA two of them.
    let open = ["CAA", "TAA", "TAC", "TCA"].map(|c| (c, Phase::Unknown));
    assert_eq!(got, named(&open));
}

#[test]
fn two_snvs_in_trans_with_a_third_share_the_other_copy() {
    let s = three_hets();
    // The first and the third each in trans with the second; the reads do not
    // say how they lie themselves.
    let got = s.groups[0].readings(&s.snvs, |a, b| {
        if (a, b) == (0, 2) {
            Phase::Unknown
        } else {
            Phase::Trans
        }
    });
    assert_eq!(
        codons(&got),
        named(&[("TCA", Phase::Cis), ("", Phase::Trans)])
    );
}

#[test]
fn reads_that_contradict_each_other_prove_nothing() {
    let s = three_hets();
    // No two copies hold three SNVs that are all in trans, or two in trans
    // that are both in cis with the third.
    let all_trans = |_, _| Phase::Trans;
    let odd = |a, b| {
        if (a, b) == (1, 2) {
            Phase::Trans
        } else {
            Phase::Cis
        }
    };
    let readings = [
        s.groups[0].readings(&s.snvs, all_trans),
        s.groups[0].readings(&s.snvs, odd),
    ];
    for got in readings {
        assert_eq!(got.len(), 4, "{got:?}");
        assert!(got.iter().all(|r| r.phase == Phase::Unknown), "{got:?}");
        assert!(codons(&got).contains(&("TAA".to_owned(), Phase::Unknown)));
    }
}

/// Genotypes that no two copies can hold give no codon at all.
#[test]
fn impossible_genotypes_give_no_codon() {
    let s = read(&[
        snv("missense_variant", "Cgt/Tgt", "1/1"),
        snv("missense_variant", "Cgt/Agt", "0/1"),
        snv("synonymous_variant", "cgT/cgA", "0/1"),
    ]);
    let got = readings(&s, Phase::Unknown);
    assert_eq!(codons(&got), named(&[("", Phase::Unknown)]));
}

/// Every true arrangement of three SNVs, each homozygous or on one of the two
/// copies, with every set of its pairs phased: what is said to be certain is
/// on a copy, and no codon of a copy is missed.
#[test]
fn what_is_certain_is_true_and_no_codon_is_missed() {
    let changes = ["Ccc/Tcc", "cCc/cAc", "ccC/ccA"];
    let mut checked = 0;
    // 0: the first copy, 1: the second, 2: both.
    for code in 0..27 {
        let place = [code % 3, code / 3 % 3, code / 9];
        let gt = |i: usize| if place[i] == 2 { "1/1" } else { "0/1" };
        let s = read(&[0, 1, 2].map(|i| snv("missense_variant", changes[i], gt(i))));
        let copy = |c: usize| -> Vec<usize> {
            (0..3).filter(|&i| place[i] == 2 || place[i] == c).collect()
        };
        let truth = [copy(0), copy(1)];
        for known in 0..8 {
            let got = s.groups[0].readings(&s.snvs, |a, b| {
                if known >> (a + b - 1) & 1 == 0 {
                    Phase::Unknown
                } else if place[a] == place[b] {
                    Phase::Cis
                } else {
                    Phase::Trans
                }
            });
            let what = format!("{place:?}, pairs {known:03b}: {got:?}");
            for r in &got {
                match r.phase {
                    Phase::Cis => assert!(truth.contains(&r.members), "{what}"),
                    Phase::Trans => assert!(!truth.contains(&r.members), "{what}"),
                    Phase::Unknown => assert!(known != 7, "{what}"),
                }
            }
            for t in truth.iter().filter(|t| t.len() > 1) {
                assert!(got.iter().any(|r| r.members == *t), "{what}");
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 216);
}

#[test]
fn two_changes_of_one_base_are_never_on_one_copy() {
    let s = two(
        ("missense_variant", "cGt/cAt"),
        ("missense_variant", "cGt/cCt"),
        ["1/.", "./1"],
    );
    assert!(s.groups[0].open_pairs(&s.snvs).is_empty());
    let r = readings(&s, Phase::Cis);
    assert_eq!(
        (r.len(), r[0].phase, r[0].together),
        (1, Phase::Trans, None)
    );
}

#[test]
fn only_called_snvs_of_one_codon_are_grouped() {
    let stop = |p: &str| entry("missense_variant", p, "Cgt/Tgt", "0.0001");
    let syn = |p: &str| entry("synonymous_variant", p, "cgT/cgA", "0.0001");
    let pair = |a: Line<'static>, b: Line<'static>| read(&[a, b]).groups.len();
    let first = || ("chr1", 100, "C", "T", "PASS", "0/1", stop("141"));
    let second = || ("chr1", 102, "T", "A", "PASS", "0/1", syn("141"));
    assert_eq!(pair(first(), second()), 1);
    // `.` in FILTER passes, as in step 13.
    assert_eq!(
        pair(first(), ("chr1", 102, "T", "A", ".", "0/1", syn("141"))),
        1
    );
    // `--total_length` writes the length after the position.
    let total = ("chr1", 102, "T", "A", "PASS", "0/1", syn("141/500"));
    assert_eq!(pair(first(), total), 1);
    // The next codon, a filtered call, a reference call, no call, an indel.
    for other in [
        ("chr1", 105, "T", "A", "PASS", "0/1", syn("142")),
        ("chr1", 102, "T", "A", "LowQual", "0/1", syn("141")),
        ("chr1", 102, "T", "A", "PASS", "0/0", syn("141")),
        ("chr1", 102, "T", "A", "PASS", "./.", syn("141")),
        (
            "chr1",
            102,
            "TA",
            "T",
            "PASS",
            "0/1",
            entry("frameshift_variant", "141", "cgTa/cg", "0.0001"),
        ),
        (
            "chr1",
            102,
            "T",
            "A",
            "PASS",
            "0/1",
            entry("intron_variant", "", "", "0.0001"),
        ),
    ] {
        let what = format!("{other:?}");
        assert_eq!(pair(first(), other), 0, "{what}");
    }
}

/// Two records of one codon on `chrom`, with these genotypes.
fn on(chrom: &'static str, gts: [&str; 2]) -> usize {
    let stop = entry("missense_variant", "141", "Cgt/Tgt", "0.0001");
    let syn = entry("synonymous_variant", "141", "cgT/cgA", "0.0001");
    placed(
        (chrom, 100, "C", "T", "PASS", gts[0], stop),
        (chrom, 102, "T", "A", "PASS", gts[1], syn),
    )
}

/// The mitochondrial code reads TGA as an amino acid.
#[test]
fn a_mitochondrial_codon_is_left_out_under_each_name() {
    for chrom in ["chrM", "MT", "M", "chrMT", "ChrM", "CHRMT", "mt", "chrm"] {
        assert_eq!(on(chrom, ["1", "1"]), 0, "{chrom}");
    }
    assert_eq!(on("chrX", ["1", "1"]), 1);
}

/// A record has one ALT, so another allele than 0 and 1 is not of it.
#[test]
fn a_genotype_with_an_allele_the_record_lacks_is_no_call() {
    assert_eq!(on("chr1", ["0/1", "0/1"]), 1);
    for gt in ["1/99", "99/1", "1/2", "1|2", "0/2/1", "2"] {
        assert_eq!(on("chr1", ["0/1", gt]), 0, "{gt}");
        assert_eq!(on("chr1", [gt, "0/1"]), 0, "{gt}");
    }
}

/// The groups of two records whose CSQ entries are on a transcript of gene G.
fn placed(first: Line, second: Line) -> usize {
    read(&[first, second]).groups.len()
}

#[test]
fn an_entry_that_names_no_codon_is_left_out() {
    let e = |feature: &str, protein: &str, codons: &str| {
        format!("X|missense_variant|G|ENSG1|{feature}|NM_1.1|YES|{protein}|{codons}|||")
    };
    let pair = |feature: &str, protein: &str, chrom: &'static str| {
        placed(
            (
                "chr1",
                100,
                "C",
                "T",
                "PASS",
                "1/1",
                e(feature, protein, "Cgt/Tgt"),
            ),
            (
                chrom,
                102,
                "T",
                "A",
                "PASS",
                "1/1",
                e(feature, protein, "cgT/cgA"),
            ),
        )
    };
    assert_eq!(pair("ENST1", "141", "chr1"), 1);
    // No transcript, on one contig or two.
    assert_eq!(pair("", "141", "chr1"), 0);
    assert_eq!(pair("", "141", "chr2"), 0);
    // The marks for a missing value name none either.
    assert_eq!(pair(".", "141", "chr1"), 0);
    assert_eq!(pair("-", "141", "chr1"), 0);
    // Nor does text that holds more than a name.
    assert_eq!(pair("ENST1 chr1:5", "141", "chr1"), 0);
    // A transcript lies on one contig.
    assert_eq!(pair("ENST1", "141", "chr2"), 0);
    // Amino acids count from 1.
    assert_eq!(pair("ENST1", "0", "chr1"), 0);
}

#[test]
fn the_codon_must_hold_the_change_of_the_record() {
    const STRAND: &str = "Allele|Consequence|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL|Protein_position|Codons|STRAND";
    let e = |codons: &str, strand: &str| {
        format!("X|missense_variant|G|ENSG1|ENST1|NM_1.1|YES|141|{codons}|{strand}")
    };
    // (position, REF, ALT, Codons, STRAND) of two records.
    type Change<'a> = (u32, &'a str, &'a str, &'a str, &'a str);
    let groups = |pair: [Change; 2]| {
        let lines = pair.map(|(pos, r, a, codons, strand)| {
            ("chr1", pos, r, a, "PASS", "1/1", e(codons, strand))
        });
        scan(vcf(STRAND, &lines).as_bytes())
            .unwrap()
            .unwrap()
            .groups
    };
    let forward = (100, "C", "T", "Cgt/Tgt", "1");
    assert_eq!(groups([forward, (102, "T", "A", "cgT/cgA", "1")]).len(), 1);
    // The same codon on the reverse strand, and split over two exons.
    let reverse = (5000, "G", "A", "Cgt/Tgt", "-1");
    let got = groups([(100, "A", "T", "cgT/cgA", "-1"), reverse]);
    assert_eq!(got.len(), 1);
    assert_eq!(got[0].with(&[0, 1]), *b"TGA");
    // Without STRAND the alleles say it.
    assert_eq!(groups([forward, (102, "T", "A", "cgT/cgA", "")]).len(), 1);
    for other in [
        // Another ALT, and another REF.
        (102, "T", "G", "cgT/cgA", "1"),
        (102, "C", "A", "cgT/cgA", "1"),
        // The alleles of the other strand than VEP names, and than the first.
        (102, "T", "A", "cgT/cgA", "-1"),
        (102, "A", "T", "cgT/cgA", ""),
    ] {
        assert!(groups([forward, other]).is_empty(), "{other:?}");
    }
}

/// A gene goes by its symbol, else its ID, else its transcript, each only when
/// it is a name; a contig without one is left out.
#[test]
fn a_gene_and_a_contig_have_a_name() {
    let gene = |chrom: &'static str, symbol: &str, id: &str| {
        let e = |protein: &str, codons: &str| {
            format!("X|missense_variant|{symbol}|{id}|ENST1|NM_1.1|YES|{protein}|{codons}|||")
        };
        let s = read(&[
            (chrom, 100, "C", "T", "PASS", "1/1", e("141", "Cgt/Tgt")),
            (chrom, 102, "T", "A", "PASS", "1/1", e("141", "cgT/cgA")),
        ]);
        s.groups.first().map(|g| g.gene.clone()).unwrap_or_default()
    };
    for symbol in ["HLA-A", "AC012345.1", "Y_RNA", "7SK"] {
        assert_eq!(gene("chr1", symbol, "ENSG1"), symbol);
    }
    for symbol in ["", ".", "-", "A/B", "A B", "A:5"] {
        assert_eq!(gene("chr1", symbol, "ENSG1"), "ENSG1", "{symbol}");
        assert_eq!(gene("chr1", symbol, ""), "ENST1", "{symbol}");
    }
    assert_eq!(gene("chr14_KI270846v1_alt", "G", "ENSG1"), "G");
    assert_eq!(gene("HLA-A*01:01", "G", "ENSG1"), "");
}

/// The bases of a codon lie along the contig in the direction of the strand,
/// so another order is no codon.
#[test]
fn the_bases_of_a_codon_are_in_the_order_of_the_strand() {
    let c = |r: &'static str, a: &'static str, pos, codons: &str| {
        let csq = entry("missense_variant", "141", codons, "0.0001");
        ("chr1", pos, r, a, "PASS", "1/1", csq)
    };
    assert_eq!(
        placed(c("C", "T", 100, "Cgt/Tgt"), c("T", "A", 900, "cgT/cgA")),
        1
    );
    assert_eq!(
        placed(c("G", "A", 900, "Cgt/Tgt"), c("A", "T", 100, "cgT/cgA")),
        1
    );
    assert_eq!(
        placed(c("C", "T", 900, "Cgt/Tgt"), c("T", "A", 100, "cgT/cgA")),
        0
    );
    assert_eq!(
        placed(c("G", "A", 100, "Cgt/Tgt"), c("A", "T", 900, "cgT/cgA")),
        0
    );
    // One position is one base, and one base one position.
    assert_eq!(
        placed(c("C", "T", 100, "Cgt/Tgt"), c("C", "A", 100, "Cgt/Agt")),
        1
    );
    assert_eq!(
        placed(c("C", "T", 100, "Cgt/Tgt"), c("C", "A", 101, "Cgt/Agt")),
        0
    );
    assert_eq!(
        placed(c("G", "A", 100, "cGg/cAg"), c("G", "A", 100, "cgG/cgA")),
        0
    );
}

/// A share of a population is 1 at most.
#[test]
fn a_frequency_above_one_is_not_one() {
    let af = |af: &str| {
        let line = |pos, r, a, codons: &str| {
            let csq = entry("missense_variant", "141", codons, af);
            ("chr1", pos, r, a, "PASS", "1/1", csq)
        };
        read(&[
            line(100, "C", "T", "Cgt/Tgt"),
            line(102, "T", "A", "cgT/cgA"),
        ])
        .snvs[0]
            .af
    };
    assert_eq!(af("1"), Some(1.0));
    assert_eq!(af("2"), None);
    assert_eq!(af("1e999"), None);
}

#[test]
fn a_record_given_twice_is_one_change() {
    let first = || snv("missense_variant", "Cgt/Tgt", "0/1");
    assert_eq!(placed(first(), first()), 0);
}

#[test]
fn a_gene_is_read_on_its_mane_transcript() {
    // On ENST1 (MANE) the two SNVs lie in two codons; on ENST2 in one.
    let e = |tx: &str, mane: &str, canon: &str, protein: &str, codons: &str| {
        format!("X|missense_variant|G|ENSG1|{tx}|{mane}|{canon}|{protein}|{codons}|||")
    };
    let line = |pos, mane: String, other: String| {
        let (r, a) = if pos == 100 { ("C", "T") } else { ("T", "A") };
        let csq = format!("{other},{mane}");
        ("chr1", pos, r, a, "PASS", "0/1", csq)
    };
    let s = read(&[
        line(
            100,
            e("ENST1", "NM_1.1", "YES", "10", "acC/acT"),
            e("ENST2", "", "", "9", "Cgt/Tgt"),
        ),
        line(
            102,
            e("ENST1", "NM_1.1", "YES", "11", "gTg/gAg"),
            e("ENST2", "", "", "9", "cgT/cgA"),
        ),
    ]);
    assert!(s.groups.is_empty(), "{:?}", s.groups);
    // A gene without MANE or canonical: one row, the most severe transcript.
    let s = read(&[
        line(
            100,
            e("ENST3", "", "", "9", "Cct/Tct"),
            e("ENST2", "", "", "9", "Cgt/Tgt"),
        ),
        line(
            102,
            e("ENST3", "", "", "9", "ccT/ccA"),
            e("ENST2", "", "", "9", "cgT/cgA"),
        ),
    ]);
    assert_eq!(s.groups.len(), 1);
    assert_eq!(
        (s.groups[0].transcript.as_str(), s.groups[0].set),
        ("ENST2", TxSet::Any)
    );
}

#[test]
fn a_vcf_without_the_fields_says_so() {
    let none =
        scan("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".as_bytes());
    assert_eq!(none.unwrap().unwrap_err(), "no CSQ annotation");
    let without = scan(vcf("Allele|Consequence|SYMBOL|Feature", &[]).as_bytes());
    assert_eq!(
        without.unwrap().unwrap_err(),
        "no Codons, Protein_position in the CSQ"
    );
}

/// What a file may repeat as the reason: each one [`scan`] gives, and no other
/// text.
#[test]
fn only_the_reasons_a_scan_gives_are_known() {
    let needed = ["Codons", "Protein_position", "Feature", "Consequence"];
    for kept in 0..1 << needed.len() {
        let fields: Vec<&str> = (0..needed.len())
            .map(|i| if kept >> i & 1 == 1 { needed[i] } else { "X" })
            .collect();
        if let Err(why) = scan(vcf(&fields.join("|"), &[]).as_bytes()).unwrap() {
            assert!(is_reason(&why), "{why}");
        } else {
            assert_eq!(kept, 15);
        }
    }
    assert!(is_reason("no CSQ annotation"));
    for other in [
        "",
        "no  in the CSQ",
        "no Gene in the CSQ",
        "no Feature, Codons in the CSQ",
        "no Codons in the CSQ ",
        "no Codons in the CSQ, chr1:5 A>G",
    ] {
        assert!(!is_reason(other), "{other:?}");
    }
}
