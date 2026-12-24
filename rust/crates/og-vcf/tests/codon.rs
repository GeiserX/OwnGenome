//! What two SNVs in one codon give together (`og_vcf::codon`), on made-up
//! records with the CSQ fields VEP writes.

use og_vcf::codon::{Copies, Effect, Phase, Reading, Scan, TxSet, scan, translate};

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

/// Two SNVs of one codon, with the genotypes given.
fn two(first: (&str, &str), second: (&str, &str), gts: [&str; 2]) -> Scan {
    let line = |pos, (consequence, codons): (&str, &str), gt| {
        let csq = entry(consequence, "141", codons, "0.0001");
        ("chr1", pos, "A", "G", "PASS", gt, csq)
    };
    read(&[line(100, first, gts[0]), line(101, second, gts[1])])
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
        // A changed start codon is lost, whatever else changes.
        (
            ("start_lost", "Atg/Gtg"),
            ("start_lost", "aTg/aCg"),
            "GCG",
            "p.Met141Ala",
            Effect::AsAlone,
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
    let line = |pos, codons: &str, gt| {
        let csq = entry("missense_variant", "141", codons, "0.0001");
        ("chr1", pos, "A", "G", "PASS", gt, csq)
    };
    let three = |gts: [&'static str; 3]| {
        read(&[
            line(100, "Cgt/Tgt", gts[0]),
            line(101, "cGt/cAt", gts[1]),
            line(102, "cgT/cgA", gts[2]),
        ])
    };
    let s = three(["0/1"; 3]);
    let codons = |r: &[Reading]| {
        r.iter()
            .map(|r| {
                let codon = r
                    .together
                    .map(|(c, _)| String::from_utf8(c.to_vec()).unwrap());
                (codon.unwrap_or_default(), r.phase)
            })
            .collect::<Vec<_>>()
    };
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
    // The mitochondrial code differs.
    let mito = |pos, csq| ("chrM", pos, "C", "T", "PASS", "1", csq);
    assert_eq!(pair(mito(100, stop("141")), mito(102, syn("141"))), 0);
}

#[test]
fn a_gene_is_read_on_its_mane_transcript() {
    // On ENST1 (MANE) the two SNVs lie in two codons; on ENST2 in one.
    let e = |tx: &str, mane: &str, canon: &str, protein: &str, codons: &str| {
        format!("X|missense_variant|G|ENSG1|{tx}|{mane}|{canon}|{protein}|{codons}|||")
    };
    let line = |pos, mane: String, other: String| {
        (
            "chr1",
            pos,
            "C",
            "T",
            "PASS",
            "0/1",
            format!("{other},{mane}"),
        )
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
            e("ENST3", "", "", "9", "acC/acT"),
            e("ENST2", "", "", "9", "Cgt/Tgt"),
        ),
        line(
            102,
            e("ENST3", "", "", "9", "aCc/aTc"),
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
