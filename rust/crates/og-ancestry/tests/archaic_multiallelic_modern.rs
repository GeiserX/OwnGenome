//! `og archaic table` at a multi-allelic 1000 Genomes SNV. Setup reads
//! 1000 Genomes with `-m2 -v snps`, so a record such as A>G,T arrives with
//! one frequency per ALT. The table holds one ALT per row, so the site gets
//! no row, as a site split into two records already did.
//!
//! Before the fix setup dropped those records (`-M2`), and an archaic ALT
//! there got a row with every modern frequency 0: a known modern allele
//! read as one no modern person carries. IBDmix then dropped a
//! heterozygous match (one ALT of 202 fails its allele-count filter) and
//! gave a homozygous match far more support than the real frequency would.

use og_ancestry::archaic::cli;
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-archaic-multi-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn p(d: &Path, f: &str) -> String {
    d.join(f).to_str().unwrap().to_owned()
}

/// `og archaic table` on these modern lines, Altai's calls and no call of
/// the other two: the positions of its rows and their (ALT, Altai, AF_ALL).
fn rows(name: &str, modern: &str, altai: &str) -> Vec<(i64, String, String, String)> {
    let d = dir(name);
    std::fs::write(d.join("modern.tsv"), modern).unwrap();
    std::fs::write(d.join("altai.tsv"), altai).unwrap();
    std::fs::write(d.join("none.tsv"), "").unwrap();
    let args: Vec<String> = [
        "table".to_owned(),
        "--chrom".to_owned(),
        "22".to_owned(),
        "--modern".to_owned(),
        p(&d, "modern.tsv"),
        "--archaic".to_owned(),
        format!("Altai={}", p(&d, "altai.tsv")),
        "--archaic".to_owned(),
        format!("Vindija={}", p(&d, "none.tsv")),
        "--archaic".to_owned(),
        format!("Denisova={}", p(&d, "none.tsv")),
        "--out".to_owned(),
        p(&d, "t.vcf"),
    ]
    .to_vec();
    let mut err = Vec::new();
    let code = cli(&args, &mut Vec::new(), &mut err);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
    let text = std::fs::read_to_string(d.join("t.vcf")).unwrap();
    let _ = std::fs::remove_dir_all(&d);
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let info = |k: &str| {
                c[7].split(';')
                    .find_map(|kv| kv.strip_prefix(&format!("{k}=")))
                    .unwrap()
                    .to_owned()
            };
            (
                c[1].parse().unwrap(),
                c[4].to_owned(),
                info("Altai"),
                info("AF_ALL"),
            )
        })
        .collect()
}

const AFS: &str = "0.2\t0.3\t0.1\t0.2\t0.2\t0.2";

#[test]
fn red_first_a_multi_allelic_modern_site_gets_no_row() {
    // 100: 1000 Genomes A>G,T with G at 20% and T at 1%; Altai is G/G.
    // 200: a site no modern person varies at; Altai is 0/1.
    // 300: a biallelic site; Altai is G/G.
    let modern = format!(
        "100\tA\tG,T\t0.2,0.01\t0.3,0\t0.1,0.02\t0.2,0\t0.2,0.01\t0.2,0.01\n300\tA\tG\t{AFS}\n"
    );
    let altai = "100\tA\tG\t1/1\n200\tC\tT\t0/1\n300\tA\tG\t1/1\n";
    let got = rows("multi", &modern, altai);
    assert_eq!(
        got,
        [
            (200, "T".to_owned(), "1".to_owned(), "0".to_owned()),
            (300, "G".to_owned(), "2".to_owned(), "0.2".to_owned()),
        ],
        "no row at 100, where G is known at 20%"
    );
}

#[test]
fn a_mixed_snv_and_indel_record_is_skipped_as_before() {
    // A>G,AT is not a multi-allelic SNV: skipped, so Altai's G is the
    // archaic-only row it was (the 1000 Genomes indel window masks it).
    let modern = "100\tA\tG,AT\t0.2,0.01\t0.3,0\t0.1,0.02\t0.2,0\t0.2,0.01\t0.2,0.01\n";
    let got = rows("mixed", modern, "100\tA\tG\t1/1\n");
    assert_eq!(got, [(100, "G".to_owned(), "2".to_owned(), "0".to_owned())]);
}
