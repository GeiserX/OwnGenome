//! Two hits in one recessive gene are held for review. A row whose genotype was
//! never read (`./.`) is no hit, so it must not make a pair with the one real
//! call and take away its carrier finding.

use og_summary::collect::phase::multiple_hit_genes;
use pycompat::json::{Value, loads};

fn hit(pos: u32, genotype: &str, more: &str) -> Value {
    loads(&format!(
        r#"{{"gene":"CFTR","chrom":"chr7","pos":{pos},"ref":"A","alt":"G",
        "significance":"Pathogenic","genotype":"{genotype}"{more}}}"#
    ))
    .expect("valid row")
}

fn pairs(hits: &[Value]) -> bool {
    multiple_hit_genes(hits, None, [], false, |_, _, _| true).contains("CFTR")
}

#[test]
fn a_genotype_that_was_not_read_is_no_second_hit() {
    for genotype in ["./.", ".|.", "./././."] {
        assert!(
            !pairs(&[hit(100, "het", ""), hit(200, genotype, "")]),
            "{genotype}"
        );
        assert!(
            !pairs(&[hit(100, genotype, ""), hit(200, "het", "")]),
            "{genotype} first"
        );
    }
}

/// A reference call on one copy or on both is no hit either.
#[test]
fn a_reference_call_is_no_second_hit() {
    for genotype in ["ref", "0", "0/0", "0|0"] {
        assert!(
            !pairs(&[hit(100, "het", ""), hit(200, genotype, "")]),
            "{genotype}"
        );
    }
}

/// A call with one allele read, or a row that does not give its genotype, can
/// still be the second hit.
#[test]
fn a_partly_read_or_missing_genotype_still_counts() {
    for genotype in ["het", "hom", "0/1", "./1", "1|.", ".", "", "unknown"] {
        assert!(
            pairs(&[hit(100, "het", ""), hit(200, genotype, "")]),
            "{genotype:?}"
        );
    }
}

/// The same allele can be in the summary twice. One read call is enough.
#[test]
fn a_no_call_row_does_not_erase_the_call_of_the_same_allele() {
    assert!(pairs(&[
        hit(100, "het", ""),
        hit(200, "./.", ""),
        hit(200, "het", ""),
    ]));
}

/// The link between a joined allele and its parts stays, whatever row it is on.
#[test]
fn a_no_call_row_keeps_the_link_of_a_joined_allele() {
    let whole = |genotype: &str, more: &str| {
        loads(&format!(
            r#"{{"gene":"CFTR","chrom":"chr7","pos":100,"ref":"TA","alt":"AC",
            "significance":"Pathogenic","genotype":"{genotype}"{more}}}"#
        ))
        .expect("valid row")
    };
    let part = loads(
        r#"{"gene":"CFTR","chrom":"chr7","pos":100,"ref":"T","alt":"A",
        "significance":"Pathogenic","genotype":"het"}"#,
    )
    .expect("valid row");
    let link = r#","combined_allele":"combined allele of chr7:100 T>A + chr7:101 A>C""#;
    assert!(!pairs(&[
        whole("het", ""),
        part.clone(),
        whole("./.", link)
    ]));
    assert!(
        pairs(&[whole("het", ""), part]),
        "the link is what joins them"
    );
}
