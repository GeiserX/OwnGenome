//! CPSR's own GENOTYPE values (`het`, `hom_alt`, `undefined`, from
//! `pcgr_summarise.py` in CPSR 2.x) read from a CPSR table, through
//! `og summary collect`, to the live findings of X-linked genes.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;

#[test]
fn cpsr_genotype_values_set_the_level_of_x_linked_calls() {
    let d = Sample::new("live-cpsr-x", "S");
    let head = "VAR_ID\tGENOMIC_CHANGE\tSYMBOL\tCLINVAR_CLASSIFICATION\tCPSR_CLASSIFICATION\t\
                ACMG_CODE\tASSERTION_AUTHORITY\tCLASSIFICATION\tDP_CONTROL\tGENOTYPE\tCPG_MOI\n";
    let rows = [
        ("X_100_C_T", "DKC1", "het", "XLR"),
        ("X_200_G_A", "DKC1", "hom_alt", "XLR"),
        ("X_300_A_G", "DKC1", "undefined", "XLR"),
        ("X_400_C_T", "PHF6", "hom_alt", "XD/XLR"),
        ("X_500_G_T", "PHF6", "het", "XD/XLR"),
        ("X_600_C_G", "FMR1", "hom_alt", "XD"),
    ];
    let mut table = head.to_owned();
    for (id, gene, genotype, moi) in rows {
        let [chrom, pos, r, a] = id.split('_').collect::<Vec<_>>()[..] else {
            unreachable!()
        };
        table.push_str(&format!(
            "{id}\t{chrom}:g.{pos}{r}>{a}\t{gene}\tPathogenic\tPathogenic\tPVS1\tClinVar\tPathogenic\t30\t{genotype}\t{moi}\n"
        ));
    }
    d.gzip("cpsr/S.cpsr.grch38.classification.tsv.gz", &table);
    d.put(
        CLINVAR,
        VCF.replacen("#CHROM", "##PGP_CALL_FLOOR=GQ=30,DP=10\n#CHROM", 1),
    );
    let summary = d.collect();
    let findings = og_live::results::findings(&summary).unwrap();
    let at = |pos: &str| {
        findings
            .iter()
            .find(|f| {
                f.detail
                    .as_deref()
                    .is_some_and(|d| d.contains(&format!("X:{pos} ")))
            })
            .unwrap_or_else(|| panic!("no finding at {pos}: {findings:?}"))
    };
    let (het, hom, undef) = (at("100"), at("200"), at("300"));
    assert_eq!(
        (het.level, het.title.as_str()),
        ("review", "CPSR X-linked finding (DKC1)")
    );
    assert!(het.text.contains("X-linked recessive gene"), "{}", het.text);
    // hom_alt is CPSR's word for no normal copy: an XLR call keeps the level
    // of a dominant finding.
    assert_eq!(
        (hom.level, hom.title.as_str()),
        ("act", "Cancer predisposition (DKC1)")
    );
    assert_eq!(undef.level, "review");
    assert!(undef.text.contains("no usable genotype"), "{}", undef.text);
    // A mixed mode stays at review whatever the genotype.
    for pos in ["400", "500"] {
        let f = at(pos);
        assert_eq!(
            (f.level, f.title.as_str()),
            ("review", "CPSR X-linked finding (PHF6)"),
            "{pos}"
        );
        assert!(!f.text.contains("X-linked recessive gene"), "{}", f.text);
    }
    assert!(
        at("400").text.contains("no normal copy of the gene"),
        "{}",
        at("400").text
    );
    assert!(
        at("400").text.contains("mixes X-linked modes"),
        "{}",
        at("400").text
    );
    let fmr1 = at("600");
    assert_eq!(fmr1.level, "review");
    assert!(
        fmr1.text.contains("no normal copy of the gene"),
        "{}",
        fmr1.text
    );
}
