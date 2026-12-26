//! The rule that says which hits can be the two of a recessive pair. The facts
//! export asks it with the carrier list it loads, the reports and the live page
//! with the list the program is built with.

use og_summary::collect::carrier::{can_pair, pairs_on_list};
use og_summary::collect::phase::VKey;

fn allele(chrom: &str, pos: i128, r: &str, a: &str) -> VKey {
    (chrom.into(), pos, r.into(), a.into())
}

#[test]
fn a_hit_pairs_only_for_the_recessive_condition_of_its_gene() {
    let cftr = allele("7", 117_559_590, "A", "G");
    let btd = allele("3", 15_645_190, "G", "C");
    for (name, gene, named, key, want) in [
        ("no condition given", "CFTR", "", &cftr, true),
        (
            "the listed condition",
            "CFTR",
            "Cystic fibrosis",
            &cftr,
            true,
        ),
        (
            "the listed one among others",
            "CFTR",
            "Hereditary pancreatitis / Cystic fibrosis",
            &cftr,
            true,
        ),
        (
            "a dominant condition",
            "CFTR",
            "Autosomal dominant condition of CFTR",
            &cftr,
            false,
        ),
        ("another allele of BTD", "BTD", "", &btd, true),
        (
            "an allele the list sets aside",
            "BTD",
            "",
            &allele("3", 15_645_186, "G", "C"),
            false,
        ),
        (
            "an X-linked gene",
            "DMD",
            "",
            &allele("X", 32_000_001, "A", "C"),
            false,
        ),
        (
            "a gene that is not on the list",
            "NOSUCHGENE",
            "",
            &cftr,
            false,
        ),
    ] {
        assert_eq!(can_pair(gene, named, key), want, "{name}");
    }
}

#[test]
fn a_loaded_list_decides_by_its_own_values() {
    let on = |mode, aside| pairs_on_list("CFTR", mode, "Cystic fibrosis", aside, "Cystic fibrosis");
    assert!(on("AR", false));
    assert!(!on("AR", true), "set aside by the loaded list");
    assert!(!on("XL", false), "not recessive in the loaded list");
}
