//! `og exomiser prepare` and `og exomiser report` (step 48) on a VCF made
//! from consumer-chip data.
//!
//! A chip VCF (`##source=OwnGenome-chip-to-vcf`, FILTER `.`) passes
//! Exomiser's failed-variant filter and has no allele depths for its
//! allele-balance filter, so its genotypes are ranked like sequenced calls.
//! A rare variant called on a genotyping array is often a false positive,
//! so each ranked variant of such a run carries the label the ClinVar
//! screen gives array calls, and the text adds the array note. A
//! sequencing VCF keeps the table and the text as they were.
//!
//! Every input is synthetic: a one-sample VCF header, a two-term HPO list
//! and a one-variant Exomiser variants TSV.

use og_clinvar::ARRAY_REVIEW;
use og_reports::exomiser::{ARRAY_NOTE, CALL_EVIDENCE, NEED, OUT_HEADER, cli};
use std::fs;
use std::path::PathBuf;

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d =
            std::env::temp_dir().join(format!("og-exomiser-array-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn p(&self, n: &str) -> String {
        self.0.join(n).to_str().unwrap().to_owned()
    }
    fn put(&self, n: &str, t: &str) -> String {
        fs::write(self.p(n), t).unwrap();
        self.p(n)
    }
    fn read(&self, n: &str) -> String {
        fs::read_to_string(self.p(n)).unwrap()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn og(verb: &str, args: &[String]) -> (u8, String, String) {
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = cli(Some(verb), args, &mut o, &mut e);
    (
        code,
        String::from_utf8(o).unwrap(),
        String::from_utf8(e).unwrap(),
    )
}

/// A one-sample VCF whose header carries `source` (none when empty).
fn vcf(d: &Dir, source: &str) -> String {
    let mut text = "##fileformat=VCFv4.2\n".to_owned();
    if !source.is_empty() {
        text += source;
        text += "\n";
    }
    text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    text += "chr1\t100\trs1\tA\tG\t.\t.\t.\tGT\t0/1\n";
    d.put("in.vcf", &text)
}

/// One contributing variant of rank 1, in Exomiser 15's column names.
fn variants(d: &Dir) -> String {
    let mut head: Vec<&str> = NEED.to_vec();
    head.push("CONTRIBUTING_VARIANT");
    let cell = |k: &str| match k {
        "#RANK" => "1",
        "GENE_SYMBOL" => "GENEA",
        "MOI" => "AD",
        "P-VALUE" => "0.001",
        "EXOMISER_GENE_COMBINED_SCORE" => "0.95",
        "EXOMISER_GENE_PHENO_SCORE" => "0.8",
        "EXOMISER_GENE_VARIANT_SCORE" => "1.0",
        "CONTRIBUTING_VARIANT" => "1",
        "CONTIG" => "1",
        "START" => "100",
        "REF" => "A",
        "ALT" => "G",
        "GENOTYPE" => "0/1",
        "FUNCTIONAL_CLASS" => "stop_gained",
        "HGVS" => "GENEA:c.1A>G",
        "EXOMISER_ACMG_CLASSIFICATION" => "PATHOGENIC",
        "EXOMISER_ACMG_EVIDENCE" => "PVS1,PM2",
        _ => "",
    };
    let row: Vec<&str> = head.iter().map(|k| cell(k)).collect();
    d.put(
        "variants.tsv",
        &format!("{}\n{}\n", head.join("\t"), row.join("\t")),
    )
}

/// `prepare` then `report` on a VCF with this header source line: the top
/// table, the text file and prepare's stdout.
fn run(tag: &str, source: &str) -> (String, String, String) {
    let d = Dir::new(tag);
    let input = vcf(&d, source);
    let args = |a: &[&str]| a.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
    let (code, prepared, err) = og(
        "prepare",
        &args(&[
            "--hpo",
            "HP:0001156,HP:0001363",
            "--sample",
            "S1",
            "--vcf",
            &input,
            "--out-dir",
            &d.p("out"),
            "--analysis",
            &d.p("a.yml"),
            "--terms",
            &d.p("terms.tsv"),
        ]),
    );
    assert_eq!(code, 0, "{err}");
    let v = variants(&d);
    let (code, _, err) = og(
        "report",
        &args(&[
            "--sample",
            "S1",
            "--variants",
            &v,
            "--terms",
            &d.p("terms.tsv"),
            "--out",
            &d.p("top.tsv"),
            "--text",
            &d.p("words.txt"),
        ]),
    );
    assert_eq!(code, 0, "{err}");
    (d.read("top.tsv"), d.read("words.txt"), prepared)
}

/// The header and the cells of the table's first row, by column.
fn first_row(top: &str) -> Vec<(String, String)> {
    let mut lines = top.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert_eq!(head.len(), row.len(), "{top}");
    head.iter()
        .zip(row)
        .map(|(h, c)| ((*h).to_owned(), c.to_owned()))
        .collect()
}

#[test]
fn a_chip_vcfs_ranked_variants_carry_the_array_label() {
    for (tag, source) in [
        ("source", "##source=OwnGenome-chip-to-vcf"),
        ("pgp", "##PGP_SOURCE=genotyping_array"),
    ] {
        let (top, words, prepared) = run(tag, source);
        let row = first_row(&top);
        assert_eq!(
            row.iter().find(|(h, _)| h == CALL_EVIDENCE),
            Some(&(CALL_EVIDENCE.to_owned(), ARRAY_REVIEW.to_owned())),
            "{top}"
        );
        assert_eq!(
            row.iter().find(|(h, _)| h == "acmg").map(|x| x.1.as_str()),
            Some("PATHOGENIC")
        );
        assert!(
            words.contains(&format!(
                "1:100 A>G heterozygous ({ARRAY_REVIEW}), stop_gained"
            )),
            "{words}"
        );
        assert!(words.contains(ARRAY_NOTE), "{words}");
        assert!(prepared.contains("Genotyping array input"), "{prepared}");
    }
}

#[test]
fn a_sequencing_vcf_keeps_the_table_and_text_unlabelled() {
    let (top, words, prepared) = run("wgs", "##source=DeepVariant");
    assert_eq!(top.lines().next().unwrap(), OUT_HEADER.join("\t"));
    assert!(!top.contains(ARRAY_REVIEW), "{top}");
    assert!(!words.contains(ARRAY_REVIEW), "{words}");
    assert!(!words.contains(ARRAY_NOTE), "{words}");
    assert!(!prepared.contains("array"), "{prepared}");
}
