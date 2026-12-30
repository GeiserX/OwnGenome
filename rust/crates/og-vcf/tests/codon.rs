//! Tests for same-codon SNV scanning, shared schema, and v6d rules.

use std::io::Cursor;

use og_vcf::Gt;
use og_vcf::codon::{
    COLUMNS, CodonRow, Effect, ExcludedSnv, IN_FILE_BOTH, IN_FILE_INDEL, IN_FILE_MISSING,
    IN_FILE_MNV, LIMIT_COMMENT, NOT_READ_MITO, NOT_READ_SAME_BASE, NOT_READ_TGA, NotReadReason,
    PairPhase, ReadQuad, RowVariant, Status, Table, aa_name, classify_pair, format_caller_phase,
    format_reading, is_name, is_reason, parse_table, scan, scan_sample, translate, write_table,
    write_unavailable,
};

const HEADER: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|Protein_position|Codons|MANE_SELECT|CANONICAL|MAX_AF\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

fn vcf(records: &[&str]) -> String {
    let mut s = HEADER.to_owned();
    for r in records {
        s.push_str(r);
        s.push('\n');
    }
    s
}

fn rec(chrom: &str, pos: u64, r: &str, a: &str, csq: &str, gt: &str, ps: Option<&str>) -> String {
    match ps {
        Some(p) => format!("{chrom}\t{pos}\t.\t{r}\t{a}\t.\tPASS\tCSQ={csq}\tGT:PS\t{gt}:{p}"),
        None => format!("{chrom}\t{pos}\t.\t{r}\t{a}\t.\tPASS\tCSQ={csq}\tGT\t{gt}"),
    }
}

#[allow(clippy::too_many_arguments)]
fn csq(
    alt: &str,
    conseq: &str,
    gene: &str,
    tx: &str,
    pos: &str,
    codons: &str,
    mane: &str,
    canon: &str,
    af: &str,
) -> String {
    format!(
        "{alt}|{conseq}|MODERATE|{gene}|ENSG_{gene}|Transcript|{tx}|{pos}|{codons}|{mane}|{canon}|{af}"
    )
}

fn pair_sentence(
    a_gt: &str,
    a_ps: Option<&str>,
    b_gt: &str,
    b_ps: Option<&str>,
) -> (PairPhase, String) {
    let ga = Gt::parse(a_gt.as_bytes()).expect("valid gt a");
    let gb = Gt::parse(b_gt.as_bytes()).expect("valid gt b");
    let phase = classify_pair(&ga, a_ps, &gb, b_ps).expect("called pair");
    let shared = match (a_ps, b_ps) {
        (Some(x), Some(y)) if x == y => Some(x),
        _ => None,
    };
    (phase, phase.sentence(shared))
}

#[test]
fn codon_translation_strands_split_exons_and_limits() {
    // Forward strand stop_gained: CGT (Arg) -> Tgt + cgA -> TGA (stop).
    // Reverse strand stop_removed: CGT -> Tga (stop) + Cgt -> CCA -> TCA (Ser).
    // Split exon codon: positions 100, 101, and 300 (across an intron) on same codon 10.
    // Synonymous combined reading: TCT (Ser) -> Act (Thr) + tGt (Cys) -> AGT (Ser, amino_acid_restored).
    // In-file indel touching codon 20 and missing call touching codon 20 (both) and codon 30 (missing only).
    let text = vcf(&[
        // Forward strand CGT -> TGA
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GFWD",
                "ENST1",
                "141",
                "Cgt/Tgt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            102,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "GFWD",
                "ENST1",
                "141",
                "cgT/cgA",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        // Reverse strand split exon: pos 500 (at=2) and pos 900 (at=0) -> CCA -> TAA (stop)
        &rec(
            "chr2",
            500,
            "T",
            "G",
            &csq(
                "G",
                "synonymous_variant",
                "GREV",
                "ENST2",
                "10",
                "ccA/ccC",
                "NM_2",
                "YES",
                "0.002",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            900,
            "G",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GREV",
                "ENST2",
                "10",
                "Cca/Tca",
                "NM_2",
                "YES",
                "0.002",
            ),
            "0/1",
            None,
        ),
        // Synonymous restoration TCT (Ser) -> AGT (Ser)
        &rec(
            "chr3",
            200,
            "T",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GSYN",
                "ENST3",
                "5",
                "Tct/Act",
                "NM_3",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr3",
            201,
            "C",
            "G",
            &csq(
                "G",
                "missense_variant",
                "GSYN",
                "ENST3",
                "5",
                "tCt/tGt",
                "NM_3",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        // Codon 20 with an in-file indel and an in-file missing record (./.), plus an earlier frameshift at codon 4
        &rec(
            "chr4",
            10,
            "AT",
            "A",
            &csq(
                "-",
                "frameshift_variant",
                "GIND",
                "ENST4",
                "4",
                "",
                "NM_4",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr4",
            200,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GIND",
                "ENST4",
                "20",
                "Cgt/Tgt",
                "NM_4",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr4",
            201,
            "G",
            "GCCC",
            &csq(
                "CCC",
                "inframe_insertion",
                "GIND",
                "ENST4",
                "20",
                "",
                "NM_4",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr4",
            202,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "GIND",
                "ENST4",
                "20",
                "cgT/cgA",
                "NM_4",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        // Missing third base in VEP VCF at codon 30
        &rec(
            "chr5",
            300,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GMISS",
                "ENST5",
                "30",
                "Cca/Tca",
                "NM_5",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr5",
            301,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GMISS",
                "ENST5",
                "30",
                "cCa/cAa",
                "NM_5",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr5",
            302,
            "A",
            "C",
            &csq(
                "C",
                "synonymous_variant",
                "GMISS",
                "ENST5",
                "30",
                "ccA/ccC",
                "NM_5",
                "YES",
                "0.001",
            ),
            "./.",
            None,
        ),
    ]);

    let scanned = scan(Cursor::new(text)).unwrap().unwrap();
    assert_eq!(scanned.groups.len(), 5);

    let g_fwd = &scanned.groups[0];
    assert_eq!(g_fwd.gene, "GFWD");
    assert_eq!(g_fwd.with(&[0, 1]), *b"TGA");
    assert_eq!(g_fwd.effect(&[0, 1]), Some(Effect::StopGained));
    assert_eq!(
        format_reading(2, g_fwd.codon, *b"TGA").as_deref(),
        Some(
            "Applying only these two substitutions to the reference codon gives TGA (stop) from CGT (Arg)."
        )
    );

    let g_rev = &scanned.groups[1];
    assert_eq!(g_rev.gene, "GREV");
    assert_eq!(g_rev.with(&[0, 1]), *b"TCC");
    assert_eq!(g_rev.effect(&[0, 1]), Some(Effect::AsAlone));

    let g_syn = &scanned.groups[2];
    assert_eq!(g_syn.gene, "GSYN");
    assert_eq!(g_syn.with(&[0, 1]), *b"AGT");
    assert_eq!(g_syn.effect(&[0, 1]), Some(Effect::AminoAcidRestored));
    assert_eq!(
        format_reading(2, g_syn.codon, *b"AGT").as_deref(),
        Some(
            "Applying only these two substitutions to the reference codon gives AGT (Ser) from TCT (Ser)."
        )
    );

    let g_ind = &scanned.groups[3];
    assert_eq!(g_ind.gene, "GIND");
    assert_eq!(g_ind.in_file_note(&scanned.snvs), IN_FILE_INDEL);
    assert_eq!(g_ind.with(&[0, 1]), *b"TGA");

    let g_miss = &scanned.groups[4];
    assert_eq!(g_miss.gene, "GMISS");
    assert_eq!(g_miss.in_file_note(&scanned.snvs), IN_FILE_MISSING);
    assert_eq!(g_miss.members.len(), 2);
}

#[test]
fn codon_precedence_rule_1_hom_plus_phased_het() {
    let (p1, s1) = pair_sentence("1/1", None, "0|1", Some("100"));
    assert_eq!(p1, PairPhase::FirstBothSecondOne);
    assert_eq!(
        s1,
        "The first change is called on both copies and the second on one."
    );

    let (p2, s2) = pair_sentence("1|1", Some("100"), "1|0", Some("100"));
    assert_eq!(p2, PairPhase::FirstBothSecondOne);
    assert_eq!(
        s2,
        "The first change is called on both copies and the second on one."
    );

    let (p3, s3) = pair_sentence("0|1", Some("100"), "1|1", Some("100"));
    assert_eq!(p3, PairPhase::FirstOneSecondBoth);
    assert_eq!(
        s3,
        "The first change is called on one copy and the second on both."
    );
}

#[test]
fn codon_precedence_rule_2_incomplete_same_phased_copy() {
    let (p, s) = pair_sentence("1|.", Some("100"), "1|0", Some("100"));
    assert_eq!(p, PairPhase::FirstIncompleteSamePhasedCopy);
    assert_eq!(
        s,
        "The first genotype is incomplete and both alternate alleles are recorded together on one phased copy (PS=100)."
    );

    let (pm, sm) = pair_sentence("0|1", Some("100"), ".|1", Some("100"));
    assert_eq!(pm, PairPhase::SecondIncompleteSamePhasedCopy);
    assert_eq!(
        sm,
        "The second genotype is incomplete and both alternate alleles are recorded together on one phased copy (PS=100)."
    );
}

#[test]
fn codon_precedence_rule_3_incomplete_no_opposite_claim() {
    let (p, s) = pair_sentence("1|.", Some("100"), "0|1", Some("100"));
    assert_eq!(p, PairPhase::FirstIncomplete);
    assert_eq!(s, "The first genotype is incomplete.");
    assert!(!s.contains("opposite"));
}

#[test]
fn codon_precedence_rule_4_incomplete_different_ps() {
    let (p, s) = pair_sentence("1|.", Some("100"), "1|.", Some("200"));
    assert_eq!(p, PairPhase::BothIncomplete);
    assert_eq!(s, "Both genotypes are incomplete.");
    assert!(!s.contains("phased copy"));
    assert!(!s.contains("same copy"));
}

#[test]
fn codon_precedence_rule_5_hom_plus_incomplete_phased() {
    let (p, s) = pair_sentence("1/1", None, "1|.", Some("100"));
    assert_eq!(p, PairPhase::FirstBothSecondIncomplete);
    assert_eq!(
        s,
        "The first change is called on both copies and the second genotype is incomplete."
    );

    let (pm, sm) = pair_sentence("1|.", Some("100"), "1|1", Some("100"));
    assert_eq!(pm, PairPhase::FirstIncompleteSecondBoth);
    assert_eq!(
        sm,
        "The first genotype is incomplete and the second change is called on both copies."
    );
}

#[test]
fn codon_precedence_rule_6_phased_without_shared_ps() {
    let (p1, s1) = pair_sentence("1|0", Some("100"), "0|1", Some("200"));
    assert_eq!(p1, PairPhase::NoSharedPhaseSet);
    assert_eq!(s1, "No shared phase set is available for this pair.");

    let (p2, s2) = pair_sentence("1|0", None, "1|0", None);
    assert_eq!(p2, PairPhase::NoSharedPhaseSet);
    assert_eq!(s2, "No shared phase set is available for this pair.");

    // Unphased hets use the caller-does-not-say wording.
    let (p3, s3) = pair_sentence("0/1", None, "0/1", None);
    assert_eq!(p3, PairPhase::Unphased);
    assert_eq!(
        s3,
        "The caller does not say whether these changes share a copy."
    );

    // Shared PS phased hets establish same or opposite copies.
    let (p4, s4) = pair_sentence("1|0", Some("100"), "1|0", Some("100"));
    assert_eq!(p4, PairPhase::SameCopy);
    assert_eq!(
        s4,
        "The caller places these changes on the same copy (PS=100)."
    );

    let (p5, s5) = pair_sentence("1|0", Some("100"), "0|1", Some("100"));
    assert_eq!(p5, PairPhase::OppositeCopies);
    assert_eq!(
        s5,
        "The caller places these changes on opposite copies (PS=100), so this combination disagrees with the calls."
    );
}

#[test]
fn codon_lone_allele_unresolved_copies_and_no_suppression() {
    let (p1, s1) = pair_sentence("1", None, "1", None);
    assert_eq!(p1, PairPhase::LoneBoth);
    assert_eq!(
        s1,
        "Each genotype records one alternate allele. The number of copies is unresolved."
    );
    assert!(!s1.contains("hemizygous"));

    let (p2, s2) = pair_sentence("1", None, "0/1", None);
    assert_eq!(p2, PairPhase::LoneFirstSecondOne);
    assert_eq!(
        s2,
        "The first genotype records one alternate allele (number of copies unresolved) and the second is called on one copy."
    );

    let (p3, s3) = pair_sentence("1/1", None, "1", None);
    assert_eq!(p3, PairPhase::FirstBothLoneSecond);
    assert_eq!(
        s3,
        "The first change is called on both copies and the second genotype records one alternate allele (number of copies unresolved)."
    );

    let (p4, s4) = pair_sentence("1", None, "1/.", None);
    assert_eq!(p4, PairPhase::LoneFirstSecondIncomplete);
    assert_eq!(
        s4,
        "The first genotype records one alternate allele (number of copies unresolved) and the second genotype is incomplete."
    );

    // Lone `1` as the excluded third SNV must NOT suppress the pair row.
    let text = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GLONE",
                "ENST1",
                "10",
                "Cca/Tca",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            101,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GLONE",
                "ENST1",
                "10",
                "cCa/cAa",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            102,
            "A",
            "C",
            &csq(
                "C",
                "synonymous_variant",
                "GLONE",
                "ENST1",
                "10",
                "ccA/ccC",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1",
            None,
        ),
    ]);
    let scanned = scan(Cursor::new(text)).unwrap().unwrap();
    assert_eq!(scanned.groups.len(), 1);
    let subsets = scanned.groups[0].subsets(&scanned.snvs);
    // All 3 pairs kept + triple = 4 subsets (lone `1` never suppresses pair [0, 1]).
    assert_eq!(subsets.len(), 4);
    assert!(subsets.iter().any(|(m, ex)| m == &[0, 1] && *ex == Some(2)));
}

#[test]
fn three_snv_codon_subsets_ruled_out_pairs_and_mixed_ps() {
    // Case A: all 3 het, mixed PS (100, 100, 200) with opposite phase on 1+2.
    let het_text = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "G3H",
                "ENST1",
                "10",
                "Cca/Tca",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1|0",
            Some("100"),
        ),
        &rec(
            "chr1",
            101,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "G3H",
                "ENST1",
                "10",
                "cCa/cAa",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0|1",
            Some("100"),
        ),
        &rec(
            "chr1",
            102,
            "A",
            "C",
            &csq(
                "C",
                "synonymous_variant",
                "G3H",
                "ENST1",
                "10",
                "ccA/ccC",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1|0",
            Some("200"),
        ),
    ]);
    let s_het = scan(Cursor::new(het_text)).unwrap().unwrap();
    let g_het = &s_het.groups[0];
    let sub_het = g_het.subsets(&s_het.snvs);
    assert_eq!(sub_het.len(), 4);
    let snv_refs: Vec<(&Gt, Option<&str>)> = g_het
        .members
        .iter()
        .map(|m| {
            let v = &s_het.snvs[m.snv];
            (&v.gt_parsed, v.ps.as_deref())
        })
        .collect();
    let cp = format_caller_phase(&snv_refs).unwrap();
    assert_eq!(
        cp,
        "1+2=opposite_copies, 1+3=no_shared_phase_set, 2+3=no_shared_phase_set"
    );

    // Case B: CCA with C>T 1/1, C>A 1/1, A>C 1|1 -> every pair excluded; only triple remains (TAC, not TAA stop).
    let hom_text = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "G3O",
                "ENST1",
                "10",
                "Cca/Tca",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr1",
            101,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "G3O",
                "ENST1",
                "10",
                "cCa/cAa",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr1",
            102,
            "A",
            "C",
            &csq(
                "C",
                "synonymous_variant",
                "G3O",
                "ENST1",
                "10",
                "ccA/ccC",
                "NM_1",
                "YES",
                "0.001",
            ),
            "1|1",
            Some("50"),
        ),
    ]);
    let s_hom = scan(Cursor::new(hom_text)).unwrap().unwrap();
    let g_hom = &s_hom.groups[0];
    let sub_hom = g_hom.subsets(&s_hom.snvs);
    assert_eq!(sub_hom, vec![(vec![0, 1, 2], None)]);
    assert_eq!(g_hom.with(&[0, 1, 2]), *b"TAC");
    assert_eq!(
        format_reading(3, g_hom.codon, *b"TAC").as_deref(),
        Some(
            "Applying only these three substitutions to the reference codon gives TAC (Tyr) from CCA (Pro)."
        )
    );

    // Case C: only the 3rd SNV is 1/1 (reverse strand order), so pair [0, 1] is omitted while [0, 2] and [1, 2] stay.
    let one_hom_text = vcf(&[
        &rec(
            "chr2",
            200,
            "T",
            "G",
            &csq(
                "G",
                "synonymous_variant",
                "G3R",
                "ENST2",
                "10",
                "ccA/ccC",
                "NM_2",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chr2",
            201,
            "G",
            "T",
            &csq(
                "T",
                "missense_variant",
                "G3R",
                "ENST2",
                "10",
                "cCa/cAa",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            202,
            "G",
            "A",
            &csq(
                "A",
                "missense_variant",
                "G3R",
                "ENST2",
                "10",
                "Cca/Tca",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
    ]);
    let s_r = scan(Cursor::new(one_hom_text)).unwrap().unwrap();
    let sub_r = s_r.groups[0].subsets(&s_r.snvs);
    // Pair [1, 2] excludes member 0 (1/1), so [1, 2] MUST be omitted; [0, 1], [0, 2], [0, 1, 2] remain.
    assert_eq!(
        sub_r,
        vec![
            (vec![0, 1], Some(2)),
            (vec![0, 2], Some(1)),
            (vec![0, 1, 2], None),
        ]
    );
}

#[test]
fn same_base_and_four_plus_snvs_emit_single_not_read_row() {
    // Split multiallelic at same base (2 SNVs at pos 100) AND 4 SNVs across 3 positions.
    let text = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GSAME",
                "ENST1",
                "10",
                "Cgt/Tgt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            100,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GSAME",
                "ENST1",
                "10",
                "Cgt/Agt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        // Four SNVs across 3 positions of one codon
        &rec(
            "chr2",
            200,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GFOUR",
                "ENST2",
                "20",
                "Cca/Tca",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            200,
            "C",
            "G",
            &csq(
                "G",
                "missense_variant",
                "GFOUR",
                "ENST2",
                "20",
                "Cca/Gca",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            201,
            "C",
            "A",
            &csq(
                "A",
                "missense_variant",
                "GFOUR",
                "ENST2",
                "20",
                "cCa/cAa",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            202,
            "A",
            "G",
            &csq(
                "G",
                "synonymous_variant",
                "GFOUR",
                "ENST2",
                "20",
                "ccA/ccG",
                "NM_2",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
    ]);
    let scanned = scan(Cursor::new(text)).unwrap().unwrap();
    assert_eq!(scanned.groups.len(), 2);
    for g in &scanned.groups {
        assert_eq!(
            g.not_read_reason(&scanned.snvs),
            Some(NotReadReason::SameCodonPosition)
        );
        assert!(g.all_pairs(&scanned.snvs).is_empty());
    }
    assert_eq!(scanned.groups[1].members.len(), 4);
}

#[test]
fn unsupported_codons_mito_and_tga_all_phases() {
    let text = vcf(&[
        // Mitochondrial chrM
        &rec(
            "chrM",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "MT-ND1",
                "ENST_MT",
                "5",
                "Cgt/Tgt",
                "",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        &rec(
            "chrM",
            102,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "MT-ND1",
                "ENST_MT",
                "5",
                "cgT/cgA",
                "",
                "YES",
                "0.001",
            ),
            "1/1",
            None,
        ),
        // Mitochondrial bare MT
        &rec(
            "MT",
            200,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "MT-ND2",
                "ENST_MT2",
                "6",
                "Cgt/Tgt",
                "",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "MT",
            202,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "MT-ND2",
                "ENST_MT2",
                "6",
                "cgT/cgA",
                "",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        // Selenocysteine TGA in opposite phase (same PS), cis, and unphased -> must ALL be not_read
        &rec(
            "chr1",
            300,
            "G",
            "C",
            &csq(
                "C",
                "missense_variant",
                "SELENOP",
                "ENST_SEL",
                "141",
                "tGa/tCa",
                "NM_S",
                "YES",
                "0.001",
            ),
            "1|0",
            Some("100"),
        ),
        &rec(
            "chr1",
            301,
            "A",
            "C",
            &csq(
                "C",
                "missense_variant",
                "SELENOP",
                "ENST_SEL",
                "141",
                "tgA/tgC",
                "NM_S",
                "YES",
                "0.001",
            ),
            "0|1",
            Some("100"),
        ),
        // Real stop codon TGA annotated with stop_lost / stop_retained -> readable
        &rec(
            "chr1",
            400,
            "G",
            "A",
            &csq(
                "A",
                "stop_retained_variant",
                "GREAL",
                "ENST_R",
                "500",
                "tGa/tAa",
                "NM_R",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            401,
            "A",
            "C",
            &csq(
                "C",
                "stop_lost",
                "GREAL",
                "ENST_R",
                "500",
                "tgA/tgC",
                "NM_R",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
    ]);

    let scanned = scan(Cursor::new(text)).unwrap().unwrap();
    assert_eq!(scanned.groups.len(), 4);
    assert_eq!(
        scanned.groups[0].not_read_reason(&scanned.snvs),
        Some(NotReadReason::Mitochondrial)
    );
    assert_eq!(
        scanned.groups[1].not_read_reason(&scanned.snvs),
        Some(NotReadReason::Mitochondrial)
    );
    assert_eq!(
        scanned.groups[2].not_read_reason(&scanned.snvs),
        Some(NotReadReason::UnsupportedTga)
    );
    assert_eq!(scanned.groups[3].not_read_reason(&scanned.snvs), None);
    assert_eq!(scanned.groups[3].effect(&[0, 1]), Some(Effect::AsAlone));
}

#[test]
fn multi_sample_vcf_selection_and_refusal() {
    let text = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|Protein_position|Codons|MANE_SELECT|CANONICAL|MAX_AF\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA1\tB2
chr1\t100\t.\tC\tT\t.\tPASS\tCSQ=T|missense_variant|MODERATE|G1|ENSG1|Transcript|ENST1|10|Cgt/Tgt|NM_1|YES|0.001\tGT\t0/0\t1/1
chr1\t102\t.\tT\tA\t.\tPASS\tCSQ=A|synonymous_variant|LOW|G1|ENSG1|Transcript|ENST1|10|cgT/cgA|NM_1|YES|0.001\tGT\t0/0\t1/1
";
    let b2 = scan_sample(Cursor::new(text), Some("B2")).unwrap().unwrap();
    assert_eq!(b2.groups.len(), 1);
    let a1 = scan_sample(Cursor::new(text), Some("A1")).unwrap().unwrap();
    assert!(a1.groups.is_empty());
    let missing = scan_sample(Cursor::new(text), Some("NOPE"));
    assert!(missing.is_err());
    assert!(missing.unwrap_err().contains("none named 'NOPE'"));
}

#[test]
fn codon_row_write_parse_round_trip_every_variant() {
    let rows = vec![
        // 2-SNV conditional with BAM counts and excluded third SNV
        CodonRow {
            sample: "S1".to_owned(),
            gene: "G1".to_owned(),
            transcript: "ENST1".to_owned(),
            codon_pos: 141,
            ref_codon: *b"CGT",
            ref_aa: aa_name(translate(*b"CGT").unwrap()).to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 100,
                    ref_: b'C',
                    alt: b'T',
                },
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 102,
                    ref_: b'T',
                    alt: b'A',
                },
            ],
            genotypes: vec!["1|0".to_owned(), "0|1".to_owned()],
            phase_sets: vec![Some("100".to_owned()), Some("100".to_owned())],
            caller_phase: "opposite_copies".to_owned(),
            read_counts: "0/6/6/0".to_owned(),
            reads_note: ".".to_owned(),
            combined_codon: "TGA".to_owned(),
            combined_aa: "stop".to_owned(),
            effect: Some(Effect::StopGained),
            excluded_in_codon: Some(ExcludedSnv {
                variant: RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 101,
                    ref_: b'G',
                    alt: b'A',
                },
                gt: "0/1".to_owned(),
            }),
            lowest_af: "0.001".to_owned(),
            freq_tier: "rare".to_owned(),
            in_file_note: IN_FILE_BOTH.to_owned(),
            status: Status::Conditional,
            reading: format_reading(2, *b"CGT", *b"TGA").unwrap(),
        },
        // 3-SNV conditional with no BAM
        CodonRow {
            sample: "S1".to_owned(),
            gene: "G2".to_owned(),
            transcript: "ENST2".to_owned(),
            codon_pos: 10,
            ref_codon: *b"CCA",
            ref_aa: "Pro".to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 200,
                    ref_: b'C',
                    alt: b'T',
                },
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 201,
                    ref_: b'C',
                    alt: b'A',
                },
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 202,
                    ref_: b'A',
                    alt: b'C',
                },
            ],
            genotypes: vec!["1/1".to_owned(), "0|1".to_owned(), "1|.".to_owned()],
            phase_sets: vec![None, Some("50".to_owned()), Some("50".to_owned())],
            caller_phase:
                "1+2=first_both_second_one, 1+3=first_both_second_incomplete, 2+3=second_incomplete"
                    .to_owned(),
            read_counts: ".".to_owned(),
            reads_note: "no BAM".to_owned(),
            combined_codon: "TAC".to_owned(),
            combined_aa: "Tyr".to_owned(),
            effect: Some(Effect::OtherAminoAcid),
            excluded_in_codon: None,
            lowest_af: ".".to_owned(),
            freq_tier: "none".to_owned(),
            in_file_note: IN_FILE_MISSING.to_owned(),
            status: Status::Conditional,
            reading: format_reading(3, *b"CCA", *b"TAC").unwrap(),
        },
        // 2-SNV conditional with 0/0/0/0 reads and lone alleles
        CodonRow {
            sample: "S1".to_owned(),
            gene: "G3".to_owned(),
            transcript: "ENST3".to_owned(),
            codon_pos: 12,
            ref_codon: *b"TCT",
            ref_aa: "Ser".to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 300,
                    ref_: b'T',
                    alt: b'A',
                },
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 301,
                    ref_: b'C',
                    alt: b'G',
                },
            ],
            genotypes: vec!["1".to_owned(), "1".to_owned()],
            phase_sets: vec![None, None],
            caller_phase: "lone_both".to_owned(),
            read_counts: ReadQuad {
                both: 0,
                first_only: 0,
                second_only: 0,
                neither: 0,
            }
            .format(),
            reads_note: ".".to_owned(),
            combined_codon: "AGT".to_owned(),
            combined_aa: "Ser".to_owned(),
            effect: Some(Effect::AminoAcidRestored),
            excluded_in_codon: None,
            lowest_af: "0.05".to_owned(),
            freq_tier: "common".to_owned(),
            in_file_note: ".".to_owned(),
            status: Status::Conditional,
            reading: format_reading(2, *b"TCT", *b"AGT").unwrap(),
        },
        // Mitochondrial not_read
        CodonRow {
            sample: "S1".to_owned(),
            gene: "MT-ND1".to_owned(),
            transcript: "ENST_MT".to_owned(),
            codon_pos: 5,
            ref_codon: *b"CGT",
            ref_aa: ".".to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chrM".to_owned(),
                    pos: 100,
                    ref_: b'C',
                    alt: b'T',
                },
                RowVariant {
                    chrom: "chrM".to_owned(),
                    pos: 102,
                    ref_: b'T',
                    alt: b'A',
                },
            ],
            genotypes: vec!["1/1".to_owned(), "1/1".to_owned()],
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
            reading: NOT_READ_MITO.to_owned(),
        },
        // Unsupported reference TGA not_read
        CodonRow {
            sample: "S1".to_owned(),
            gene: "SELENOP".to_owned(),
            transcript: "ENST_SEL".to_owned(),
            codon_pos: 141,
            ref_codon: *b"TGA",
            ref_aa: ".".to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 400,
                    ref_: b'G',
                    alt: b'C',
                },
                RowVariant {
                    chrom: "chr1".to_owned(),
                    pos: 401,
                    ref_: b'A',
                    alt: b'C',
                },
            ],
            genotypes: vec!["1|0".to_owned(), "0|1".to_owned()],
            phase_sets: vec![Some("100".to_owned()), Some("100".to_owned())],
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
            reading: NOT_READ_TGA.to_owned(),
        },
        // Same-base not_read with 4 variants
        CodonRow {
            sample: "S1".to_owned(),
            gene: "GFOUR".to_owned(),
            transcript: "ENST4".to_owned(),
            codon_pos: 20,
            ref_codon: *b"CCA",
            ref_aa: ".".to_owned(),
            variants: vec![
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 200,
                    ref_: b'C',
                    alt: b'T',
                },
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 200,
                    ref_: b'C',
                    alt: b'G',
                },
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 201,
                    ref_: b'C',
                    alt: b'A',
                },
                RowVariant {
                    chrom: "chr2".to_owned(),
                    pos: 202,
                    ref_: b'A',
                    alt: b'G',
                },
            ],
            genotypes: vec![
                "0/1".to_owned(),
                "0/1".to_owned(),
                "0/1".to_owned(),
                "0/1".to_owned(),
            ],
            phase_sets: vec![None, None, None, None],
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
            reading: NOT_READ_SAME_BASE.to_owned(),
        },
    ];

    let mut buf = Vec::new();
    write_table(&mut buf, &rows).unwrap();
    let lines: Vec<String> = String::from_utf8(buf)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    assert_eq!(lines[0], LIMIT_COMMENT);
    assert_eq!(lines[1], COLUMNS.join("\t"));
    let parsed = parse_table(&lines).unwrap();
    assert_eq!(parsed, Table::Rows(rows.clone()));

    // Check read_display and caller_phase_sentences on parsed rows.
    assert_eq!(rows[0].read_display(), "0/6/6/0");
    assert_eq!(rows[1].read_display(), "not checked (no BAM)");
    assert_eq!(rows[2].read_display(), "0/0/0/0 (0 qualifying fragments)");
    assert!(rows[1].caller_phase_sentences().contains("Pair 1+2:"));
    assert!(
        rows[1]
            .caller_phase_sentences()
            .contains("Pair 2+3: The second genotype is incomplete.")
    );

    // Unavailable round-trip.
    let mut ubuf = Vec::new();
    write_unavailable(&mut ubuf, "no Codons in the CSQ").unwrap();
    let ulines: Vec<String> = String::from_utf8(ubuf)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    assert_eq!(
        parse_table(&ulines).unwrap(),
        Table::Unavailable("no Codons in the CSQ".to_owned())
    );

    // Reject non-empty REF_AA on not_read row.
    let mut bad_not_read = rows[4].clone();
    bad_not_read.ref_aa = "stop".to_owned();
    assert!(CodonRow::parse_line(&bad_not_read.format_line()).is_err());

    // Reject diploid hom in EXCLUDED_IN_CODON.
    let mut bad_excl = rows[0].clone();
    bad_excl.excluded_in_codon = Some(ExcludedSnv {
        variant: RowVariant {
            chrom: "chr1".to_owned(),
            pos: 101,
            ref_: b'G',
            alt: b'A',
        },
        gt: "1/1".to_owned(),
    });
    assert!(CodonRow::parse_line(&bad_excl.format_line()).is_err());

    // Reject tampered TSV where VARIANTS (T>C instead of T>A) do not give COMBINED_CODON (TGA).
    let mut tampered = rows[0].clone();
    tampered.variants[1].alt = b'C';
    let err = CodonRow::parse_line(&tampered.format_line()).unwrap_err();
    assert!(
        err.contains("variants do not give"),
        "expected variant cross-check failure, got: {err}"
    );

    // Reject impossible GCT -> AAT from C>T + T>A.
    let mut impossible = rows[0].clone();
    impossible.ref_codon = *b"GCT";
    impossible.ref_aa = "Ala".to_owned();
    impossible.combined_codon = "AAT".to_owned();
    impossible.combined_aa = "Asn".to_owned();
    impossible.effect = Some(Effect::OtherAminoAcid);
    impossible.excluded_in_codon = None;
    impossible.reading = format_reading(2, *b"GCT", *b"AAT").unwrap();
    assert!(CodonRow::parse_line(&impossible.format_line()).is_err());

    // Reject arbitrary #unavailable reason text.
    let mut bad_u = Vec::new();
    write_unavailable(&mut bad_u, "BRCA1 c.123 pathogenic").unwrap();
    let bad_ulines: Vec<String> = String::from_utf8(bad_u)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    assert!(parse_table(&bad_ulines).is_err());
    assert!(is_reason("no CSQ annotation"));
    assert!(is_reason("no Codons, Protein_position in the CSQ"));
    assert!(!is_reason("BRCA1 c.123 pathogenic"));

    // Sanitize arbitrary READS_NOTE in read_display(), and reject control characters in parse_line.
    let mut custom_skip = rows[1].clone();
    custom_skip.reads_note = "custom skip mentioning BRCA1".to_owned();
    assert_eq!(custom_skip.read_display(), "not checked (reads skipped)");
    let mut contig_skip = rows[1].clone();
    contig_skip.reads_note = "the BAM has no contig chr1".to_owned();
    assert_eq!(
        contig_skip.read_display(),
        "not checked (contig absent in BAM)"
    );
    let mut ctrl_line = rows[0].format_line();
    ctrl_line.push('\x07');
    assert!(CodonRow::parse_line(&ctrl_line).is_err());
}

#[test]
fn scan_cross_checks_alleles_strand_contigs_missing_gene_mnv_and_af() {
    // 1. Stale CSQ: chr1:100 C>T (Cgt/Tgt) and chr1:102 T>C with stale cgT/cgA must NOT group.
    let stale = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GSTALE",
                "ENST1",
                "141",
                "Cgt/Tgt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            102,
            "T",
            "C",
            &csq(
                "A",
                "synonymous_variant",
                "GSTALE",
                "ENST1",
                "141",
                "cgT/cgA",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
    ]);
    let s_stale = scan(Cursor::new(stale)).unwrap().unwrap();
    assert!(
        s_stale.groups.is_empty(),
        "stale CSQ allele mismatch must be rejected"
    );

    // 2. CSQ layout without Gene or SYMBOL falls back to transcript name and rejects invalid transcript.
    let no_gene_vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Consequence|Feature|Protein_position|Codons\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\t.\tC\tT\t.\tPASS\tCSQ=missense_variant|ENST_FALLBACK|141|Cgt/Tgt,missense_variant|.|141|Cgt/Tgt\tGT\t0/1
chr1\t102\t.\tT\tA\t.\tPASS\tCSQ=synonymous_variant|ENST_FALLBACK|141|cgT/cgA,synonymous_variant|.|141|cgT/cgA\tGT\t0/1
";
    let s_ng = scan(Cursor::new(no_gene_vcf)).unwrap().unwrap();
    assert_eq!(s_ng.groups.len(), 1);
    assert_eq!(s_ng.groups[0].gene, "ENST_FALLBACK");
    assert_eq!(s_ng.groups[0].transcript, "ENST_FALLBACK");
    assert!(is_name(&s_ng.groups[0].gene));

    // 3. Distinct contigs with same transcript + codon must NOT merge.
    let split_contig = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GSPLIT",
                "ENST_X",
                "10",
                "Cgt/Tgt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr2",
            102,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "GSPLIT",
                "ENST_X",
                "10",
                "cgT/cgA",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
    ]);
    let s_sc = scan(Cursor::new(split_contig)).unwrap().unwrap();
    assert!(
        s_sc.groups.is_empty(),
        "records on distinct contigs must not merge into one codon"
    );

    // 4. Same-length CG>AA MNV sets IN_FILE_MNV (not IN_FILE_INDEL), and out-of-range MAX_AF=1.5 is ignored.
    let mnv_and_af = vcf(&[
        &rec(
            "chr1",
            100,
            "C",
            "T",
            &csq(
                "T",
                "missense_variant",
                "GMNV",
                "ENST_MNV",
                "25",
                "Cgt/Tgt",
                "NM_1",
                "YES",
                "1.5",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            100,
            "CG",
            "AA",
            &csq(
                "AA",
                "missense_variant",
                "GMNV",
                "ENST_MNV",
                "25",
                "CGt/AAt",
                "NM_1",
                "YES",
                "0.001",
            ),
            "0/1",
            None,
        ),
        &rec(
            "chr1",
            102,
            "T",
            "A",
            &csq(
                "A",
                "synonymous_variant",
                "GMNV",
                "ENST_MNV",
                "25",
                "cgT/cgA",
                "NM_1",
                "YES",
                "0.002",
            ),
            "0/1",
            None,
        ),
    ]);
    let s_mnv = scan(Cursor::new(mnv_and_af)).unwrap().unwrap();
    assert_eq!(s_mnv.groups.len(), 1);
    assert_eq!(s_mnv.groups[0].in_file_note(&s_mnv.snvs), IN_FILE_MNV);
    assert!(!s_mnv.groups[0].has_indel_in_vcf);
    assert!(s_mnv.groups[0].has_mnv_in_vcf);
    // Out-of-range MAX_AF=1.5 was ignored on SNV 0 (af=None), while valid 0.002 kept on SNV 1.
    assert_eq!(s_mnv.snvs[0].af, None);
    assert_eq!(s_mnv.snvs[1].af, Some(0.002));
}
