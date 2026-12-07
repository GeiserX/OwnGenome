//! `og prs format` refuses a score with interaction, haplotype, diplotype or
//! conditional terms. The PGS Catalog gives such terms no single GRCh38
//! position, so a position filter would drop them and the remaining rows
//! would be scored under the original id as if they were the whole model.
//! The fixtures are synthetic, shaped like the GRCh38 file of an HLA-heavy
//! type 1 diabetes score: positional SNP rows plus positionless HLA terms.

use og_steps::prs::{Args, run};
use std::fs;
use std::path::PathBuf;

const COLUMNS: &str = "rsID\teffect_allele\teffect_weight\tis_interaction\tis_haplotype\tinclusion_criteria\thm_chr\thm_pos\n";
const SNPS: &str = "rs1\tA\t0.5\tFalse\tFalse\t\t1\t5\nrs2\tG\t0.3\tFalse\tFalse\t\t1\t6\nrs3\tT\t0.2\tFalse\tFalse\t\t2\t7\n";

/// A folder under the system temp folder, removed on drop.
struct Case(PathBuf);

impl Case {
    fn new(tag: &str, rows: &str) -> Case {
        let d =
            std::env::temp_dir().join(format!("og-prs-interaction-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(d.join("in")).expect("dir");
        fs::write(
            d.join("in/PGS900024_hmPOS_GRCh38.txt"),
            format!("#pgs_id=PGS900024\n#HmPOS_build=GRCh38\n{COLUMNS}{SNPS}{rows}"),
        )
        .expect("score");
        Case(d)
    }

    fn run(&self) -> Result<String, String> {
        let v: Vec<String> = vec![
            "--scores".into(),
            self.0.join("in").display().to_string(),
            "--out".into(),
            self.0.join("pgs").display().to_string(),
            "--alleles".into(),
            self.0.join("alleles.tsv").display().to_string(),
        ];
        let mut out = Vec::new();
        run(&Args::parse(&v)?, &mut out)?;
        Ok(String::from_utf8(out).expect("utf8"))
    }

    fn written(&self) -> bool {
        self.0.join("pgs/PGS900024.txt.gz").exists()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn an_hla_interaction_term_without_a_position_refuses_the_score() {
    let c = Case::new(
        "interaction",
        "\tHLA-DQA1*05:01; HLA-DQB1*02:01_x_HLA-DQA1*03:01; HLA-DQB1*03:02\t3.6\tTrue\tTrue\t\t\t\n",
    );
    let err = c
        .run()
        .expect_err("a score with an interaction term must be refused");
    assert!(err.contains("PGS900024"), "{err}");
    assert!(err.contains("is_interaction=True"), "{err}");
    assert!(!c.written(), "nothing is written for a refused score");
}

#[test]
fn a_haplotype_term_refuses_the_score() {
    let c = Case::new("haplotype", "\tHLA-DRB1*04:01\t1.2\tFalse\tTRUE\t\t\t\n");
    let err = c
        .run()
        .expect_err("a score with a haplotype term must be refused");
    assert!(err.contains("PGS900024"), "{err}");
    assert!(err.contains("is_haplotype=True"), "{err}");
    assert!(!c.written());
}

#[test]
fn a_conditional_row_refuses_the_score() {
    let c = Case::new(
        "condition",
        "\tA\t0.9\tFalse\tFalse\tIncluded if there are no interactions involving this term\t3\t9\n",
    );
    let err = c
        .run()
        .expect_err("a score with a conditional row must be refused");
    assert!(err.contains("PGS900024"), "{err}");
    assert!(err.contains("inclusion_criteria"), "{err}");
    assert!(!c.written());
}

#[test]
fn the_same_columns_all_false_still_score() {
    let c = Case::new("additive", "");
    c.run()
        .expect("an additive score with the flag columns all False");
    assert!(c.written());
}
