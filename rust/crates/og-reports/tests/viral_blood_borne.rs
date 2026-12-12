//! An HBV, HIV-1 or HTLV-1 infection can pass to others, also without
//! symptoms, unlike the herpesviruses most adults carry. A row of theirs
//! with reads enough for a call had an empty note, and the report's caveat
//! explained viral DNA away by herpesvirus latency and reagents. Each now says the DNA is not a
//! diagnosis either way and names the clinical test to ask for.

use og_reports::viral::{Files, report};
use std::collections::HashMap;
use std::fmt::Write as _;

const HBV: &str = "NC_003977.2";
const HIV: &str = "NC_001802.1";
const HTLV: &str = "NC_001436.1";
const EBV: &str = "NC_007605.1";
const GENOMES: [(&str, &str, usize); 4] = [
    (HBV, "Hepatitis B virus, complete genome", 3200),
    (HIV, "Human immunodeficiency virus 1, complete genome", 3000),
    (HTLV, "Human T-lymphotropic virus 1, complete genome", 3000),
    (EBV, "Human gammaherpesvirus 4, complete genome", 3000),
];
const COV_HEAD: &str =
    "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n";

fn sequence(len: usize, seed: u32) -> String {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACGT"[(x >> 16) as usize % 4])
        })
        .collect()
}

/// 12 distinct reads of 150 bases on each genome, 20 bases apart in three
/// groups: reads enough for a call.
fn notes(tag: &str) -> HashMap<String, (String, String)> {
    let d = std::env::temp_dir().join(format!("og-viral-blood-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let p = |n: &str| d.join(n).to_string_lossy().into_owned();
    let (mut fa, mut cov, mut dep, mut hits) = (
        String::new(),
        COV_HEAD.to_owned(),
        String::new(),
        "@HD\tVN:1.6\n".to_owned(),
    );
    for (i, (acc, title, len)) in GENOMES.iter().enumerate() {
        let seq = sequence(*len, i as u32 + 1);
        let _ = write!(fa, ">{acc} {title}\n{seq}\n");
        let _ = writeln!(cov, "{acc}\t1\t{len}\t12\t0\t0\t0\t30\t60");
        for q in 1..=*len {
            let _ = writeln!(dep, "{acc}\t{q}\t0");
        }
        for g in 0..3 {
            for j in 0..4 {
                let pos = 1 + g * 1000 + j * 20;
                let _ = writeln!(
                    hits,
                    "r\t0\t{acc}\t{pos}\t60\t150M\t*\t0\t0\t{}\t*",
                    &seq[pos - 1..pos - 1 + 150]
                );
            }
        }
    }
    for (n, text) in [
        ("v.fa", fa),
        ("vcov.tsv", cov),
        ("vdepth.tsv", dep),
        (
            "hcov.tsv",
            format!("{COV_HEAD}chr1\t1\t100000\t1000\t100000\t100\t30\t30\t60\n"),
        ),
        ("hits.sam", hits),
        (
            "idx.tsv",
            "chr1\t100000\t1000\t2\n*\t0\t0\t5000\n".to_owned(),
        ),
    ] {
        std::fs::write(d.join(n), text).unwrap();
    }
    report(
        "S",
        &Files {
            viral_fasta: &p("v.fa"),
            viral_coverage: &p("vcov.tsv"),
            viral_depth: &p("vdepth.tsv"),
            human_coverage: &p("hcov.tsv"),
            viral_hits: &p("hits.sam"),
            idxstats: &p("idx.tsv"),
            out: &p("out.tsv"),
        },
    )
    .unwrap();
    let table = std::fs::read_to_string(d.join("out.tsv")).unwrap();
    std::fs::remove_dir_all(&d).unwrap();
    let mut lines = table.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let head = lines.next().unwrap();
    let col = |k: &str| head.iter().position(|h| *h == k).unwrap();
    let (a, c, n) = (col("accession"), col("call"), col("note"));
    lines
        .map(|r| (r[a].to_owned(), (r[c].to_owned(), r[n].to_owned())))
        .collect()
}

#[test]
fn red_first_hbv_hiv_and_htlv_rows_ask_for_a_clinical_test() {
    let o = notes("all");
    for (acc, test) in [
        (
            HBV,
            "Ask a doctor for a hepatitis B blood test (HBsAg, anti-HBs and total anti-HBc).",
        ),
        (HIV, "Ask a doctor for an HIV antigen/antibody test."),
        (HTLV, "Ask a doctor for an HTLV-1/2 antibody test."),
    ] {
        let (call, note) = &o[acc];
        assert!(
            matches!(call.as_str(), "viral DNA found" | "a few reads"),
            "{acc}: {call}"
        );
        assert!(
            note.contains("can come from an infection or from contamination in the lab"),
            "{acc}: {note}"
        );
        assert!(note.contains("not a diagnosis either way"), "{acc}: {note}");
        assert!(note.ends_with(test), "{acc}: {note}");
    }
    // A herpesvirus gets no such note.
    assert!(!o[EBV].1.contains("Ask a doctor"), "{:?}", o[EBV]);
}
