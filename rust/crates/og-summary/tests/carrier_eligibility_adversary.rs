//! Offline full-table ClinVar P/LP adversary for `CarrierEligibility`.
//!
//! Sweeps every gene across `assets/acmg_sf.tsv`, `assets/carrier_genes.tsv`,
//! off-list dominant genes, and one-copy-risk genes to prove that zero
//! autosomal-dominant-only or X-linked-dominant genes can be classified as an
//! unaffected autosomal-recessive carrier ("carrier, not affected"), and
//! verifies the harness itself with a synthetic dominant-leak red control.

use og_summary::collect::genes::{
    CarrierEligibility, dominant_off_list_genes, one_copy_risk_genes,
};
use std::collections::BTreeSet;
use std::path::Path;

fn repo_root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .parent()
        .unwrap()
}

struct AcmgRow {
    gene: String,
    inheritance: String,
}

struct CarrierRow {
    gene: String,
    inheritance: String,
    dominant: String,
}

fn load_acmg_rows() -> Vec<AcmgRow> {
    let text = std::fs::read_to_string(repo_root().join("assets/acmg_sf.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .skip(1)
        .map(|line| {
            let cols: Vec<&str> = line.split('\t').collect();
            AcmgRow {
                gene: cols[0].trim().to_owned(),
                inheritance: cols[2].trim().to_owned(),
            }
        })
        .collect()
}

fn load_carrier_rows() -> Vec<CarrierRow> {
    let text = std::fs::read_to_string(repo_root().join("assets/carrier_genes.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .skip(1)
        .map(|line| {
            let cols: Vec<&str> = line.split('\t').collect();
            CarrierRow {
                gene: cols[0].trim().to_owned(),
                inheritance: cols[4].trim().to_owned(),
                dominant: cols.get(8).copied().unwrap_or(".").trim().to_owned(),
            }
        })
        .collect()
}

/// Core adversary sweep: given a classifier `(gene, clinvar_condition) -> CarrierEligibility`,
/// verify that zero autosomal-dominant, semidominant, X-linked-dominant,
/// X-linked, or one-copy-risk genes across all bundled tables can leak as
/// `AutosomalRecessiveCarrier`.
fn run_adversary_sweep<F>(classify: F) -> Result<usize, Vec<String>>
where
    F: Fn(&str, Option<&str>) -> CarrierEligibility,
{
    let acmg = load_acmg_rows();
    let carrier = load_carrier_rows();
    let mut leaks = Vec::new();
    let mut checked = 0usize;

    // 1. Every ACMG SF v3.3 AD/SD gene (whether off-list or dual-mode on carrier_genes).
    for row in &acmg {
        if matches!(row.inheritance.as_str(), "AD" | "SD" | "XL") {
            checked += 1;
            let elig = classify(&row.gene, None);
            if elig.is_unaffected_ar_carrier() {
                leaks.push(format!(
                    "ACMG {} gene {} leaked as AutosomalRecessiveCarrier",
                    row.inheritance, row.gene
                ));
            }
        }
    }

    // 2. Every carrier_genes.tsv row with dominant != "." or inheritance != "AR".
    let risk: BTreeSet<&str> = one_copy_risk_genes().iter().copied().collect();
    for row in &carrier {
        let is_non_ar = row.inheritance != "AR";
        let has_dominant = matches!(row.dominant.as_str(), "AD" | "SD" | "XLD");
        let has_risk = risk.contains(row.gene.as_str());
        if is_non_ar || has_dominant || has_risk {
            checked += 1;
            let elig = classify(&row.gene, None);
            if elig.is_unaffected_ar_carrier() {
                leaks.push(format!(
                    "carrier_genes row {} ({}/{}) leaked as AutosomalRecessiveCarrier",
                    row.gene, row.inheritance, row.dominant
                ));
            }
        } else {
            // Pure AR gene paired with a ClinVar P/LP dominant condition must also be blocked.
            checked += 1;
            let elig = classify(&row.gene, Some("Autosomal dominant hereditary disorder"));
            if elig.is_unaffected_ar_carrier() {
                leaks.push(format!(
                    "AR gene {} with dominant ClinVar condition leaked as AutosomalRecessiveCarrier",
                    row.gene
                ));
            }
        }
    }

    // 3. Every off-list dominant gene overlapping a recessive carrier gene.
    for gene in dominant_off_list_genes() {
        checked += 1;
        let elig = classify(gene, None);
        if elig.is_unaffected_ar_carrier() {
            leaks.push(format!(
                "off-list dominant gene {gene} leaked as AutosomalRecessiveCarrier"
            ));
        }
    }

    if leaks.is_empty() {
        Ok(checked)
    } else {
        Err(leaks)
    }
}

#[test]
fn offline_full_clinvar_plp_adversary_zero_dominant_leaks() {
    let checked = run_adversary_sweep(CarrierEligibility::of_gene)
        .expect("production CarrierEligibility must leak zero dominant genes");
    assert!(
        checked > 3_300,
        "expected full bundled table sweep (>3300 genes), got {checked}"
    );

    // Multi-gene ClinVar overlap fields combining an AR gene with any ACMG AD gene
    // or off-list dominant gene must never classify as unaffected AR carrier.
    for row in load_acmg_rows()
        .into_iter()
        .filter(|r| matches!(r.inheritance.as_str(), "AD" | "SD"))
    {
        let combined = format!("CFTR&{}", row.gene);
        assert!(
            !CarrierEligibility::of_gene_field(&combined, None).is_unaffected_ar_carrier(),
            "combined multi-gene field {combined} leaked as AR carrier"
        );
        // Legacy saved summary rows missing the `dominant` column must still block AD genes.
        assert!(
            !CarrierEligibility::of_saved_row(&row.gene, "AR", None, None)
                .is_unaffected_ar_carrier(),
            "legacy saved row for ACMG {} gene {} leaked as AR carrier",
            row.inheritance,
            row.gene
        );
    }

    for gene in dominant_off_list_genes() {
        let combined = format!("PAH,{gene}");
        assert_eq!(
            CarrierEligibility::of_gene_field(&combined, None),
            CarrierEligibility::DominantNotCarrier,
            "overlapping off-list dominant gene {gene} in {combined}"
        );
    }

    // Positive controls: pure recessive genes without dominant condition remain eligible.
    for ar in ["CFTR", "PAH", "HFE", "GAA", "ATP7B", "BTD"] {
        assert_eq!(
            CarrierEligibility::of_gene(ar, None),
            CarrierEligibility::AutosomalRecessiveCarrier,
            "pure AR control {ar} must remain AutosomalRecessiveCarrier"
        );
    }
}

#[test]
fn adversary_red_control_catches_synthetic_dominant_leak() {
    // Synthetic defective classifier that forgets to block TP53 (an ACMG AD gene).
    let leaky = |gene: &str, cond: Option<&str>| -> CarrierEligibility {
        if gene.eq_ignore_ascii_case("TP53") {
            CarrierEligibility::AutosomalRecessiveCarrier
        } else {
            CarrierEligibility::of_gene(gene, cond)
        }
    };
    let leaks = run_adversary_sweep(leaky)
        .expect_err("adversary harness must fail when a dominant gene leaks");
    assert!(
        leaks.iter().any(|msg| msg.contains("TP53")),
        "expected TP53 leak to be reported, got {leaks:?}"
    );
}
