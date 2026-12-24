//! The synthetic woman of `tests/e2e/mosaic-loy-lox-1.sh`, through the same
//! two commands the case runs: `og dev fixture sex-loss-woman`, then `og qc
//! sex-loss`. The windows here are made up in the shape of the e2e fixture's:
//! one 300 kb chrX slice that reads 3% above a man's one copy, and autosomes
//! whose depth drifts by about 9% between 200 kb stretches. It pins which
//! call each lost share gives on so little of chrX, so the case's
//! expectations fail here first, without Docker.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

fn og(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_og"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "og {args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn windows(out: &mut String, chrom: &str, start: u64, end: u64, depth: f64) {
    for s in (start..end).step_by(500) {
        // Neighbouring windows differ by a few percent, as real ones do.
        let d = depth * (1.0 + 0.04 * ((s / 500 % 5) as f64 - 2.0) / 2.0);
        writeln!(out, "{chrom}\t{s}\t{}\t{d:.2}", s + 500).unwrap();
    }
}

fn man() -> String {
    let mut o = String::new();
    for i in 0..30u64 {
        let level = 30.0 * (1.0 + 0.09 * ((i % 3) as f64 - 1.0));
        let start = 10_000_000 + 200_000 * i;
        windows(&mut o, "chr1", start, start + 200_000, level);
    }
    windows(&mut o, "chrX", 73_700_000, 74_000_000, 15.45);
    windows(&mut o, "chrY", 6_800_000, 7_000_000, 15.0);
    o
}

/// The rows step 33 would hold for a woman who lost one X in `loss`.
fn woman(dir: &Path, loss: &str) -> impl Fn(&str) -> String + use<> {
    for d in ["mosdepth", "vcf", "qc"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    let p = |rel: &str| dir.join(rel).to_str().unwrap().to_owned();
    std::fs::write(dir.join("man.bed"), man()).unwrap();
    og(&[
        "dev",
        "fixture",
        "sex-loss-woman",
        &p("man.bed"),
        dir.to_str().unwrap(),
        "W",
        loss,
    ]);
    let table = p("qc/W_sample_qc.tsv");
    og(&[
        "qc",
        "sex-loss",
        "--table",
        &table,
        "--regions",
        &p("mosdepth/W.regions.bed.gz"),
        "--vcf",
        &p("vcf/W.vcf.gz"),
    ]);
    let rows = std::fs::read_to_string(table).unwrap();
    move |key: &str| {
        rows.lines()
            .find_map(|l| l.strip_prefix(&format!("mosaic_{key}\t")))
            .unwrap_or_else(|| panic!("no mosaic_{key} row:\n{rows}"))
            .to_owned()
    }
}

#[test]
fn one_chrx_slice_detects_a_loss_in_60_percent_of_the_cells_and_not_in_30() {
    let dir: PathBuf =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("mosaic-woman-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let num = |v: String| v.parse::<f64>().unwrap_or(f64::NAN);

    // 30%: the depth range of one slice holds zero.
    let w = woman(&dir, "0.3");
    assert!(num(w("loss_depth_low")) < 0.0, "{}", w("loss_depth_low"));
    assert_eq!(w("call"), "imbalance", "{}", w("reason"));

    // 60%: it does not, and both signals size the loss.
    let w = woman(&dir, "0.6");
    let low = num(w("loss_depth_low"));
    assert!(low > 0.10, "{low}");
    assert_eq!(w("call"), "detected", "{}", w("reason"));
    assert!(w("reason").contains("a share of the cells lost one X"));
    let (depth, af) = (num(w("loss_depth")), num(w("loss_af")));
    assert!((0.50..=0.65).contains(&depth), "depth {depth}");
    assert!((0.50..=0.70).contains(&af), "allele fractions {af}");
    std::fs::remove_dir_all(&dir).unwrap();
}
