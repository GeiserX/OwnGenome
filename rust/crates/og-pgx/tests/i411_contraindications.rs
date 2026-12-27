//! The disease-gene drug warnings of `og pgx cpic-report` against the shipped
//! `assets/pgx_contraindications.tsv` (issue #411, pgx-21, pgx-22, pgx-23):
//!
//! - one heterozygous pathogenic variant in a recessive urea-cycle gene
//!   (ASL, ASS1, CPS1, NAGS) makes a carrier: a NOTE, never a WARNING;
//! - both copies changed, or two variants in the gene, give the WARNING;
//! - one POLG variant still warns (a known valproate risk);
//! - SCN1A gives nothing: no label or guideline names it;
//! - the CPIC level is printed as the provisional level it is.

use std::collections::HashSet;

use og_pgx::sections::contraindication_lines;
use og_pgx::tables::{ClinvarHit, Contraindication, read_contraindications};

fn table() -> Vec<Contraindication> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../assets/pgx_contraindications.tsv"
    );
    read_contraindications(path).unwrap()
}

fn hit(gene: &str, pos: &str, alt: &str, genotype: &str) -> ClinvarHit {
    ClinvarHit {
        chrom: if gene == "HPRT1" { "chrX" } else { "chr13" }.to_owned(),
        pos: pos.to_owned(),
        ref_: "G".to_owned(),
        alt: alt.to_owned(),
        genotype: genotype.to_owned(),
        geneinfo: Some(format!("{gene}:1")),
        clnsig: Some("Pathogenic".to_owned()),
        part_of: None,
    }
}

fn lines(hits: &[ClinvarHit]) -> Vec<String> {
    let meds: HashSet<String> = ["valproate".to_owned()].into();
    contraindication_lines(hits, &table(), &meds)
}

fn warnings(out: &[String]) -> Vec<&str> {
    out.iter()
        .map(|l| l.trim())
        .filter(|l| l.starts_with("WARNING:"))
        .collect()
}

#[test]
fn one_heterozygous_urea_cycle_hit_is_a_note() {
    for gene in ["ASL", "ASS1", "CPS1", "NAGS"] {
        let out = lines(&[hit(gene, "40000000", "A", "0/1")]);
        assert!(warnings(&out).is_empty(), "{gene}: {out:#?}");
        let note = format!(
            "  NOTE: valproic acid -- {gene} chr13:40000000 G>A, genotype 0/1, ClinVar Pathogenic; ON THE MEDICATION LIST."
        );
        assert_eq!(out.first(), Some(&note), "{gene}: {out:#?}");
        assert!(
            out.iter().any(|l| l.contains("a carrier, not a patient")),
            "{gene}: {out:#?}"
        );
    }
    // A phased genotype is still one changed copy.
    for gt in ["0|1", "1|0"] {
        let out = lines(&[hit("ASS1", "40000000", "A", gt)]);
        assert!(warnings(&out).is_empty(), "{gt}: {out:#?}");
    }
}

#[test]
fn isolated_heterozygous_hprt1_does_not_trigger_a_deficiency_warning() {
    for gt in ["0/1", "1|0", "1/."] {
        let out = lines(&[hit("HPRT1", "134499000", "A", gt)]);
        assert!(warnings(&out).is_empty(), "{gt}: {out:#?}");
        assert!(out.iter().any(|l| l.contains("NOTE:")), "{gt}: {out:#?}");
    }
    for gt in ["1", "1/1", "1|1", "hom"] {
        let out = lines(&[hit("HPRT1", "134499000", "A", gt)]);
        assert_eq!(warnings(&out).len(), 1, "{gt}: {out:#?}");
        assert!(
            warnings(&out)[0].contains("mycophenolic acid"),
            "{gt}: {out:#?}"
        );
    }
}

/// Two distinct HPRT1 variants in a woman may sit on both X copies:
/// HGPRT deficiency is then possible and the mycophenolate line is a
/// review WARNING that says the phase is not known. A combined allele and
/// the parts step 06 marks with PGP_PART_OF are one variant.
#[test]
fn two_heterozygous_hprt1_variants_warn_with_phase_unknown() {
    let out = lines(&[
        hit("HPRT1", "134499000", "A", "0/1"),
        hit("HPRT1", "134499500", "T", "0/1"),
    ]);
    let w = warnings(&out);
    assert_eq!(w.len(), 2, "{out:#?}");
    assert!(
        w.iter().all(|l| l.contains("mycophenolic acid")
            && l.contains("2 variants in HPRT1 (phase not known)")),
        "{w:#?}"
    );
    assert!(
        out.iter().any(|l| l.contains("possible HGPRT deficiency")),
        "{out:#?}"
    );
    assert!(!out.iter().any(|l| l.contains("NOTE:")), "{out:#?}");
    // One heterozygous variant stays a NOTE; the same variant twice is one.
    let out = lines(&[
        hit("HPRT1", "134499000", "A", "0/1"),
        hit("HPRT1", "134499000", "A", "0/1"),
    ]);
    assert!(warnings(&out).is_empty(), "{out:#?}");
    // A combined record and its two parts are one allele: NOTEs only.
    let mut combined = hit("HPRT1", "134499000", "ATG", "0/1");
    combined.ref_ = "GCC".to_owned();
    let part = |pos: &str, alt: &str| ClinvarHit {
        part_of: Some("chrX:134499000:GCC:ATG".to_owned()),
        ..hit("HPRT1", pos, alt, "0/1")
    };
    let out = lines(&[combined, part("134499000", "A"), part("134499002", "G")]);
    assert!(warnings(&out).is_empty(), "{out:#?}");
    assert_eq!(
        out.iter().filter(|l| l.contains("NOTE:")).count(),
        3,
        "{out:#?}"
    );
    // A part whose combined record is not a P/LP hit here still counts.
    let out = lines(&[
        ClinvarHit {
            part_of: Some("chrX:134499000:GCC:ATG".to_owned()),
            ..hit("HPRT1", "134499000", "A", "0/1")
        },
        hit("HPRT1", "134499500", "T", "0/1"),
    ]);
    assert_eq!(warnings(&out).len(), 2, "{out:#?}");
}

#[test]
fn both_copies_or_two_variants_in_a_urea_cycle_gene_warn() {
    for gt in ["1/1", "1|1", "hom"] {
        let out = lines(&[hit("ASS1", "40000000", "A", gt)]);
        assert_eq!(warnings(&out).len(), 1, "{gt}: {out:#?}");
        assert!(
            warnings(&out)[0].contains("both copies changed"),
            "{gt}: {out:#?}"
        );
    }
    // One pathogenic row can only establish the allele it describes.
    for gt in ["1/.", "./1", "1", "1/2"] {
        let out = lines(&[hit("ASS1", "40000000", "A", gt)]);
        assert!(warnings(&out).is_empty(), "{gt}: {out:#?}");
        assert!(out.iter().any(|l| l.contains("NOTE:")), "{gt}: {out:#?}");
        assert!(
            out.iter()
                .any(|l| l.contains("second pathogenic copy is unresolved")),
            "{gt}: {out:#?}"
        );
    }
    // Two variants in trans, at two positions or as the two alleles of one
    // split multi-allelic site: one WARNING for each.
    for (pos2, alt2) in [("40000500", "A"), ("40000000", "C")] {
        let out = lines(&[
            hit("CPS1", "40000000", "A", "0/1"),
            hit("CPS1", pos2, alt2, "1/0"),
        ]);
        let w = warnings(&out);
        assert_eq!(w.len(), 2, "{pos2}>{alt2}: {out:#?}");
        assert!(w.iter().all(|l| l.contains("2 variants in CPS1")), "{w:#?}");
        assert!(!out.iter().any(|l| l.contains("NOTE:")), "{out:#?}");
    }
    // The same variant listed twice (two ClinVar records) is one variant.
    let out = lines(&[
        hit("NAGS", "40000000", "A", "0/1"),
        hit("NAGS", "40000000", "A", "0/1"),
    ]);
    assert!(warnings(&out).is_empty(), "{out:#?}");
}

#[test]
fn one_polg_or_otc_variant_still_warns() {
    for gene in ["POLG", "OTC"] {
        let out = lines(&[hit(gene, "89300000", "T", "0/1")]);
        assert_eq!(
            warnings(&out),
            [format!(
                "WARNING: valproic acid -- {gene} chr13:89300000 G>T, genotype 0/1, ClinVar Pathogenic; ON THE MEDICATION LIST."
            )],
            "{out:#?}"
        );
    }
}

#[test]
fn an_scn1a_hit_gives_no_drug_line() {
    assert!(!table().iter().any(|r| r.gene == "SCN1A"));
    let out = lines(&[hit("SCN1A", "166000000", "T", "0/1")]);
    assert!(out.is_empty(), "{out:#?}");
}

#[test]
fn every_row_quotes_a_label() {
    let bad: Vec<String> = table()
        .into_iter()
        .filter(|r| !r.label_source.starts_with("https://dailymed.nlm.nih.gov/"))
        .map(|r| format!("{} {}", r.gene, r.drug))
        .collect();
    assert!(bad.is_empty(), "rows no label names: {bad:?}");
}

#[test]
fn the_cpic_level_reads_as_provisional() {
    let out = lines(&[hit("POLG", "89300000", "T", "0/1")]);
    assert!(
        out.iter().any(
            |l| l.ends_with("(provisional CPIC level A/B: no CPIC guideline covers this pair)")
        ),
        "{out:#?}"
    );
    assert!(
        !out.iter().any(|l| l.ends_with("(CPIC level A/B)")),
        "{out:#?}"
    );
}

/// Two heterozygous HPRT1 variants must not rule out HGPRT deficiency ("none")
/// if they sit on one X copy: skewed X inactivation can still cause symptoms
/// in a heterozygous female, and phase and X inactivation are unknown here.
#[test]
fn two_heterozygous_hprt1_variants_do_not_rule_out_deficiency_in_cis() {
    let out = lines(&[
        hit("HPRT1", "134499000", "A", "0/1"),
        hit("HPRT1", "134499500", "T", "0/1"),
    ]);
    let body = out.join("\n");
    assert!(
        !body.contains("none if they share one"),
        "must not rule out HGPRT deficiency when both variants share one X copy:\n{body}"
    );
    assert!(
        body.contains("WARNING:") && body.contains("confirm with a clinician"),
        "must keep WARNING header and clinician-review line:\n{body}"
    );
    assert!(
        body.contains("skewed X inactivation")
            && body.contains("Phase and X inactivation are not known"),
        "must explain that genotype alone cannot settle it due to unknown phase and skewed X inactivation:\n{body}"
    );
}

/// A combined record and the part step 06 marks with PGP_PART_OF are one
/// event in a recessive gene too: adding the linked part never turns a
/// carrier NOTE into the two-variant WARNING.
#[test]
fn a_combined_record_and_its_part_are_one_variant_in_a_recessive_gene() {
    for gene in ["ASL", "ASS1", "CPS1", "NAGS"] {
        let combined = || ClinvarHit {
            ref_: "GCC".to_owned(),
            ..hit(gene, "40000000", "ATG", "0/1")
        };
        let part = |pos: &str, alt: &str| ClinvarHit {
            part_of: Some("chr13:40000000:GCC:ATG".to_owned()),
            ..hit(gene, pos, alt, "0/1")
        };
        // The combined record alone, and a part alone: a carrier.
        for alone in [combined(), part("40000000", "A")] {
            let out = lines(&[alone]);
            assert!(warnings(&out).is_empty(), "{gene}: {out:#?}");
        }
        // The combined record with one part, and with both: still one event.
        for parts in [
            vec![combined(), part("40000000", "A")],
            vec![combined(), part("40000000", "A"), part("40000002", "G")],
        ] {
            let out = lines(&parts);
            assert!(warnings(&out).is_empty(), "{gene}: {out:#?}");
            assert_eq!(
                out.iter().filter(|l| l.contains("NOTE:")).count(),
                parts.len(),
                "{gene}: {out:#?}"
            );
            assert!(
                out.iter().any(|l| l.contains("a carrier, not a patient")),
                "{gene}: {out:#?}"
            );
        }
        // The controls: two unrelated variants warn with the count of two,
        // a part whose combined record is no hit still counts, and a
        // homozygote warns by its own genotype.
        let out = lines(&[combined(), hit(gene, "40000500", "T", "0/1")]);
        assert_eq!(warnings(&out).len(), 2, "{gene}: {out:#?}");
        assert!(
            warnings(&out)
                .iter()
                .all(|l| l.contains(&format!("2 variants in {gene}, a recessive gene"))),
            "{gene}: {out:#?}"
        );
        let out = lines(&[
            combined(),
            part("40000000", "A"),
            hit(gene, "40000500", "T", "0/1"),
        ]);
        assert_eq!(warnings(&out).len(), 3, "{gene}: {out:#?}");
        assert!(
            warnings(&out)
                .iter()
                .all(|l| l.contains(&format!("2 variants in {gene}, a recessive gene"))),
            "three records, two events: {gene}: {out:#?}"
        );
        let out = lines(&[part("40000000", "A"), hit(gene, "40000500", "T", "0/1")]);
        assert_eq!(warnings(&out).len(), 2, "{gene}: {out:#?}");
        let out = lines(&[ClinvarHit {
            ref_: "GCC".to_owned(),
            ..hit(gene, "40000000", "ATG", "1/1")
        }]);
        assert!(
            warnings(&out)[0].contains("both copies changed"),
            "{gene}: {out:#?}"
        );
    }
}
