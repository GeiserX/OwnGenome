//! The estimate on synthetic mosdepth windows and VCFs: what each case must
//! read, by meaning, and two controls that show the method's corrections
//! matter. The byte-for-byte check against the Python this replaced is the
//! parity harness (`tests/parity`, tool `qc-sex-loss`); the full-precision
//! values below come from CPython 3.15 on the same inputs.

use super::*;
use std::fmt::Write as _;
use std::path::PathBuf;

/// A small deterministic generator (SplitMix64) with a normal draw.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn gauss(&mut self, mu: f64, sigma: f64) -> f64 {
        let u1 = 1.0 - self.uniform();
        let u2 = self.uniform();
        mu + sigma * (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
    fn range(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.next() % (hi - lo + 1)
    }
}

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let p = std::env::temp_dir().join(format!("og-sex-loss-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&p);
        std::fs::create_dir_all(&p).unwrap();
        Dir(p)
    }
    fn put(&self, name: &str, body: &str) -> String {
        let p = self.0.join(name);
        std::fs::write(&p, body).unwrap();
        p.to_str().unwrap().to_owned()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// mosdepth `--by 500` windows over `[start, end)` at `depth` (sd 10%).
fn windows(out: &mut String, chrom: &str, start: u64, end: u64, depth: f64, rng: &mut Rng) {
    let mut s = start - start % 500;
    while s < end {
        let d = if depth > 0.0 {
            rng.gauss(depth, depth * 0.1).max(0.0)
        } else {
            0.0
        };
        let _ = writeln!(out, "{chrom}\t{s}\t{}\t{d:.2}", s + 500);
        s += 500;
    }
}

#[derive(Clone, Copy)]
struct Genome {
    male: bool,
    x_depth: Option<f64>,
    y_depth: f64,
    prefix: &'static str,
    slice_only: bool,
    seed: u64,
}

const MAN: Genome = Genome {
    male: true,
    x_depth: None,
    y_depth: 15.0,
    prefix: "chr",
    slice_only: false,
    seed: 1,
};
const WOMAN: Genome = Genome { male: false, ..MAN };

/// A 30x genome's windows: chr1 and chr2 slices with a gap and a
/// satellite, chrX (PAR1, single-copy, XTR) and for a man every kind of
/// chrY piece.
fn regions(g: Genome) -> String {
    let mut rng = Rng(g.seed);
    let mut o = String::new();
    let c = |n: &str| format!("{}{n}", g.prefix);
    windows(&mut o, &c("1"), 1_000_000, 4_000_000, 30.0, &mut rng);
    windows(&mut o, &c("1"), 4_000_000, 4_100_000, 0.0, &mut rng); // a gap
    windows(&mut o, &c("2"), 5_000_000, 6_000_000, 30.0, &mut rng);
    windows(&mut o, &c("2"), 6_000_000, 6_050_000, 400.0, &mut rng); // a satellite
    if g.slice_only {
        windows(&mut o, &c("Y"), 2_790_000, 2_800_000, 15.0, &mut rng);
        return o;
    }
    let xd = g.x_depth.unwrap_or(if g.male { 15.0 } else { 30.0 });
    windows(&mut o, &c("X"), 1_000_000, 2_000_000, 30.0, &mut rng); // PAR1
    windows(&mut o, &c("X"), 73_200_000, 74_500_000, xd, &mut rng);
    let xtr = if g.male { 30.0 } else { 0.0 };
    windows(&mut o, &c("X"), 89_500_000, 90_500_000, xtr, &mut rng); // XTR
    if g.male {
        let yd = g.y_depth;
        windows(&mut o, &c("Y"), 0, 2_781_479, 0.0, &mut rng); // PAR, masked
        windows(&mut o, &c("Y"), 2_781_479, 3_050_044, yd, &mut rng); // single copy
        windows(&mut o, &c("Y"), 3_050_044, 6_235_111, 15.0, &mut rng); // XTR
        windows(&mut o, &c("Y"), 6_748_713, 7_574_481, yd, &mut rng); // single copy
        windows(&mut o, &c("Y"), 7_574_481, 9_046_914, 60.0, &mut rng); // ampliconic
        windows(&mut o, &c("Y"), 10_316_944, 10_544_039, 900.0, &mut rng); // centromere
        windows(&mut o, &c("Y"), 26_673_214, 56_673_214, 0.0, &mut rng); // heterochromatin
    }
    o
}

/// Depth that drifts: each 200 kb stretch of chr1-22 at its own level (sd
/// 8%); chrY only on 2.78-3.00 Mb, at `y_level` times one copy.
fn drift_regions(y_level: f64) -> String {
    drift_regions_y(y_level, &[(2_781_479, 3_000_000)])
}

/// [`drift_regions`] with chrY's reads on `ys` instead.
fn drift_regions_y(y_level: f64, ys: &[(u64, u64)]) -> String {
    let mut rng = Rng(5);
    let mut o = String::new();
    for (chrom, start) in [("chr1", 1_000_000), ("chr2", 5_000_000)] {
        for s in (start..start + 10_000_000).step_by(200_000) {
            let level = 30.0 * rng.gauss(1.0, 0.08);
            windows(&mut o, chrom, s, s + 200_000, level, &mut rng);
        }
    }
    for &(start, end) in ys {
        windows(&mut o, "chrY", start, end, 15.0 * y_level, &mut rng);
    }
    o
}

/// chrY's reads on 50 kb in each of six 200 kb stretches of its
/// single-copy part.
const Y_SPREAD: &[(u64, u64)] = &[
    (2_800_000, 2_850_000),
    (6_800_000, 6_850_000),
    (7_000_000, 7_050_000),
    (7_200_000, 7_250_000),
    (7_400_000, 7_450_000),
    (11_200_000, 11_250_000),
];

/// Heterozygous SNVs: chr1 at 0.5, chrX at 0.5 ± d; `spread` adds a
/// per-site spread of the true fraction on every chromosome (a noisy
/// library). Then records the estimate must skip.
fn vcf(d: f64, spread: f64, seed: u64) -> String {
    vcf_sites(d, spread, seed, 3000, 600)
}

/// [`vcf`] with `auto` sites on chr1 and `x` on chrX instead.
fn vcf_sites(d: f64, spread: f64, seed: u64, auto: u64, x: u64) -> String {
    let mut rng = Rng(seed);
    let mut o = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    let mut site = |o: &mut String, chrom: &str, pos: u64, p: f64| {
        let n = rng.range(20, 40);
        let p = if spread > 0.0 {
            (p + rng.gauss(0.0, spread)).clamp(0.05, 0.95)
        } else {
            p
        };
        let a = (0..n).filter(|_| rng.uniform() < p).count() as u64;
        let _ = writeln!(
            o,
            "{chrom}\t{pos}\t.\tA\tG\t40\tPASS\t.\tGT:AD:DP\t0/1:{},{a}:{n}",
            n - a
        );
    };
    for i in 0..auto {
        site(&mut o, "chr1", 1_000_000 + 1000 * i, 0.5);
    }
    let mut side = Rng(seed + 100);
    for i in 0..x {
        let p = if side.uniform() < 0.5 {
            0.5 + d
        } else {
            0.5 - d
        };
        site(&mut o, "chrX", 73_200_000 + 1500 * i, p);
    }
    // hom-ALT, not PASS, an indel, PAR1, depth below 10
    o.push_str("chrX\t73100000\t.\tA\tG\t40\tPASS\t.\tGT:AD\t1/1:0,30\n");
    o.push_str("chrX\t73100100\t.\tA\tG\t40\tRefCall\t.\tGT:AD\t0/1:5,25\n");
    o.push_str("chrX\t73100200\t.\tAT\tA\t40\tPASS\t.\tGT:AD\t0/1:5,25\n");
    o.push_str("chrX\t1500000\t.\tA\tG\t40\tPASS\t.\tGT:AD\t0/1:2,28\n");
    o.push_str("chrX\t73100300\t.\tA\tG\t40\tPASS\t.\tGT:AD\t0/1:1,5\n");
    o
}

fn table(inferred: &str, declared: &str) -> Vec<(String, String)> {
    vec![
        ("inferred_sex".to_owned(), inferred.to_owned()),
        ("declared_sex".to_owned(), declared.to_owned()),
    ]
}

struct Row(Vec<(&'static str, String)>);

impl Row {
    fn get(&self, k: &str) -> &str {
        &self.0.iter().find(|(key, _)| *key == k).unwrap().1
    }
    fn num(&self, k: &str) -> f64 {
        self.get(k).parse().unwrap_or(f64::NAN)
    }
    fn near(&self, k: &str, want: f64, tol: f64) -> bool {
        (self.num(k) - want).abs() <= tol
    }
    fn zero_inside(&self) -> bool {
        self.num("mosaic_loss_depth_low") <= 0.0 && 0.0 <= self.num("mosaic_loss_depth_high")
    }
}

impl std::fmt::Debug for Row {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_map()
            .entries(self.0.iter().map(|(k, v)| (k, v)))
            .finish()
    }
}

fn run(t: &[(String, String)], regions: Option<&str>, vcf: Option<&str>) -> Row {
    Row(estimate(t, regions, vcf))
}

#[test]
fn a_man_with_one_y_reads_half_and_no_loss() {
    let d = Dir::new("man");
    let r = run(
        &table("male", "male"),
        Some(&d.put("m.bed", &regions(MAN))),
        None,
    );
    assert!(r.near("mosaic_depth_ratio", 0.5, 0.02), "{r:?}");
    assert!(r.near("mosaic_loss_depth", 0.0, 0.03), "{r:?}");
    assert!(r.zero_inside(), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "not_detected");
    assert!(
        r.get("mosaic_reason").contains(
            "below that the depth estimate cannot tell a loss from noise between libraries"
        )
    );
    assert_eq!(r.get("mosaic_chrom"), "chrY");
    assert_eq!(r.get("mosaic_floor"), "0.100");
    assert_eq!(r.get("mosaic_depth_ratio_expected"), "0.5");
    assert!(r.num("mosaic_depth_blocks") > 100.0, "{r:?}");
    assert_eq!(r.get("mosaic_loss_af"), "");
    assert_eq!(r.get("mosaic_x_het_sites"), "");
}

#[test]
fn drift_along_the_genome_widens_the_range() {
    let d = Dir::new("drift");
    let path = d.put("drift.bed", &drift_regions_y(1.13, Y_SPREAD));
    let r = run(&table("male", "male"), Some(&path), None);
    assert!(r.zero_inside(), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "not_detected");
    // Control: from the blocks alone, without the drift, the range would
    // leave zero out and read a gain.
    let b = depth_blocks(&path, Sex::Male).unwrap();
    let ((ma, sea), (ms, ses)) = (median_se(&b.auto), median_se(&b.sex));
    let f = 1.0 - 2.0 * ms / ma;
    let se_f = 2.0 * ms / ma * ((ses / ms).powi(2) + (sea / ma).powi(2)).sqrt();
    assert!(f + 1.96 * se_f < 0.0, "{f} {se_f}");
}

/// One narrow slice of chrY, at 9x against 30x autosomes, would read as
/// 40% loss of the whole chromosome: it is not estimated. The same depth
/// spread along the chromosome is.
#[test]
fn a_narrow_slice_of_y_is_not_estimated() {
    let d = Dir::new("yslice");
    let slice = d.put(
        "slice.bed",
        &drift_regions_y(0.6, &[(2_800_000, 2_900_000)]),
    );
    let r = run(&table("male", "male"), Some(&slice), None);
    assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
    assert!(
        r.get("mosaic_reason")
            .contains("lie in 1 stretches of 200 kb (needs 5)"),
        "{r:?}"
    );
    let spread = d.put("spread.bed", &drift_regions_y(0.6, Y_SPREAD));
    let r = run(&table("male", "male"), Some(&spread), None);
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
}

/// A whole genome whose chrY single-copy part is in the windows with no
/// reads: depth cannot tell a near-complete loss from no Y or Y reads left
/// out, and the reason says so instead of blaming a sliced BAM.
#[test]
fn a_y_with_no_reads_on_a_whole_genome_names_what_it_may_be() {
    let d = Dir::new("noy");
    let g = Genome {
        y_depth: 0.0,
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("noy.bed", &regions(g))),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("almost no reads"), "{why}");
    assert!(
        why.contains("near-complete loss of chrY") && why.contains("no chrY in the sample"),
        "{why}"
    );
    assert!(!why.contains("too few 10 kb blocks"), "{why}");
}

#[test]
fn a_lost_y_is_detected_and_an_extra_y_is_a_gain() {
    let d = Dir::new("loy");
    let g = Genome {
        y_depth: 10.5,
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("m30.bed", &regions(g))),
        None,
    );
    assert!(r.near("mosaic_loss_depth", 0.30, 0.03), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "detected");
    assert!(r.num("mosaic_loss_depth_low") > 0.10, "{r:?}");
    let g = Genome {
        y_depth: 30.0,
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("xyy.bed", &regions(g))),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "gain");
    assert!(r.near("mosaic_loss_depth", -1.0, 0.05), "{r:?}");
    assert!(r.get("mosaic_reason").contains("47,XYY"));
}

#[test]
fn a_few_percent_more_x_depth_is_no_extra_copy_and_names_only_the_karyotype_of_the_sex() {
    // 8% more chrX depth in a woman: within what a library's GC and
    // mappability bias give a sex chromosome, far from the 50% of 47,XXX.
    let d = Dir::new("x-excess");
    let g = Genome {
        x_depth: Some(30.0 * 1.08),
        ..WOMAN
    };
    let r = run(
        &table("female", "female"),
        Some(&d.put("f108.bed", &regions(g))),
        None,
    );
    assert!(r.near("mosaic_depth_ratio", 1.08, 0.03), "{r:?}");
    assert!(
        r.num("mosaic_loss_depth_high") < -0.10,
        "an excess past the floor: {r:?}"
    );
    assert_eq!(r.get("mosaic_call"), "not_detected", "{r:?}");
    let why = r.get("mosaic_reason");
    // The range may still hold a whole extra copy; only its high end misses the
    // gain threshold, so the reason must not rule one out.
    assert!(
        why.contains("does not establish a near-whole extra copy"),
        "{why}"
    );
    assert!(!why.contains("does not reach"), "{why}");
    assert!(!why.contains("47,"), "{why}");
    // No VCF, so no allele fractions: depth alone cannot see a copy-neutral
    // loss on this negative either.
    assert!(
        why.contains("from depth only: a copy-neutral loss (one X lost and the other copied)"),
        "{why}"
    );

    // A whole extra X: 47,XXX, never 47,XYY.
    let g = Genome {
        x_depth: Some(45.0),
        ..WOMAN
    };
    let r = run(
        &table("female", "female"),
        Some(&d.put("xxx.bed", &regions(g))),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "gain", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("47,XXX"), "{why}");
    assert!(!why.contains("47,XYY"), "{why}");

    // A whole extra Y: 47,XYY, never 47,XXX.
    let g = Genome {
        y_depth: 30.0,
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("xyy.bed", &regions(g))),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "gain", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("47,XYY"), "{why}");
    assert!(!why.contains("47,XXX"), "{why}");
}

#[test]
fn a_woman_reads_from_depth_and_from_allele_fractions() {
    let d = Dir::new("woman");
    let reg = d.put("f.bed", &regions(WOMAN));
    let r = run(
        &table("female", "female"),
        Some(&reg),
        Some(&d.put("f.vcf", &vcf(0.0, 0.0, 2))),
    );
    assert!(r.near("mosaic_depth_ratio", 1.0, 0.03), "{r:?}");
    assert!(r.near("mosaic_loss_depth", 0.0, 0.05), "{r:?}");
    assert!(r.num("mosaic_loss_af") < 0.10, "{r:?}");
    assert_eq!(r.num("mosaic_loss_af_low"), 0.0);
    assert_eq!(r.get("mosaic_x_het_sites"), "600");
    assert_eq!(r.get("mosaic_call"), "not_detected");

    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let g = Genome {
        x_depth: Some(30.0 * 0.85),
        ..WOMAN
    };
    let r = run(
        &table("female", "female"),
        Some(&d.put("f30.bed", &regions(g))),
        Some(&d.put("f30.vcf", &vcf(d30, 0.0, 3))),
    );
    assert!(r.near("mosaic_loss_depth", 0.30, 0.04), "{r:?}");
    assert!(r.near("mosaic_loss_af", 0.30, 0.08), "{r:?}");
    // chrX is read in proximal Xq only, so how far the change runs is not
    // known (a_shift_in_part_of_chrx_is_not_a_whole_x_loss reads it whole).
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");

    let r = run(
        &table("female", "female"),
        Some(&reg),
        Some(&d.put("fcn.vcf", &vcf(d30, 0.0, 4))),
    );
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");
    assert!(r.near("mosaic_loss_depth", 0.0, 0.05), "{r:?}");
}

#[test]
fn an_allele_shift_without_a_depth_loss_leaves_the_copy_state_unresolved() {
    let d = Dir::new("cnloh");
    let reg = d.put("f.bed", &x5_regions([Some(30.0); 5]));
    // One X lost and the other copied in 20% of the cells, at two-copy
    // depth: the allele fraction moves by d = f / 2 = 0.10. Read as one X
    // lost that is 33%; the call is no loss, only a shift whose copy state
    // the depth does not resolve.
    let r = run(
        &table("female", "female"),
        Some(&reg),
        Some(&d.put("cn20.vcf", &x5_vcf([Some(0.10); 5]))),
    );
    assert!(r.near("mosaic_loss_depth", 0.0, 0.05), "{r:?}");
    assert!(r.near("mosaic_loss_af", 1.0 / 3.0, 0.06), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "imbalance", "{r:?}");
    assert!(
        r.get("mosaic_reason").contains("copy state unresolved"),
        "{r:?}"
    );

    // d = 0.05 at two-copy depth: 18% read as one X lost, 10% read as
    // copy-neutral. The copy-neutral reading's low end is not above the
    // floor, so nothing is called.
    let r = run(
        &table("female", "female"),
        Some(&reg),
        Some(&d.put("cn10.vcf", &vcf(0.05, 0.0, 8))),
    );
    assert!(r.num("mosaic_loss_af_low") > 0.10, "{r:?}");
    assert_eq!(r.get("mosaic_call"), "not_detected", "{r:?}");
    assert!(r.get("mosaic_reason").contains("copy-neutral"), "{r:?}");

    // 47,XXX with no depth to read: allele fractions at 1/3 and 2/3
    // (d = 1/6) read as one X lost in half the cells. With no depth the
    // copy state is unresolved, never a loss.
    let r = run(
        &table("female", "female"),
        None,
        Some(&d.put("xxx.vcf", &x5_vcf([Some(1.0 / 6.0); 5]))),
    );
    assert!(r.near("mosaic_loss_af", 0.5, 0.05), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "imbalance", "{r:?}");
    assert!(
        r.get("mosaic_reason").contains("no mosdepth windows"),
        "{r:?}"
    );
}

#[test]
fn a_noisy_library_is_not_read_as_a_shift() {
    let d = Dir::new("noisy");
    let path = d.put("noisy.vcf", &vcf(0.0, 0.06, 6));
    let r = run(
        &table("female", "female"),
        Some(&d.put("f.bed", &regions(WOMAN))),
        Some(&path),
    );
    // 600 noisy sites leave a wide range: the point estimate may sit above
    // the floor, its low end must not.
    assert_eq!(r.get("mosaic_call"), "not_detected");
    assert!(r.num("mosaic_loss_af_low") < 0.10, "{r:?}");
    // Control: against binomial spread alone the same sites would read a loss.
    let h = het_sites(&path).unwrap();
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let xn: Vec<f64> = h.x_n.iter().map(|&n| n as f64).collect();
    let naive = (mean(&h.x_u) - 1.0) / (4.0 * (mean(&xn) - 1.0));
    assert!(naive > 0.0 && af_loss(naive) > 0.10, "{naive}");
}

#[test]
fn nothing_to_read_is_not_estimated_with_the_reason() {
    let d = Dir::new("none");
    let reg = d.put("f.bed", &regions(WOMAN));
    let r = run(&table("unknown", ""), Some(&reg), None);
    assert_eq!(r.get("mosaic_call"), "not_estimated");
    assert!(r.get("mosaic_reason").contains("no sex"));
    let r = run(&table("male", "male"), None, None);
    assert_eq!(r.get("mosaic_call"), "not_estimated");
    assert!(r.get("mosaic_reason").contains("step 16b"));
    let g = Genome {
        slice_only: true,
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("slice.bed", &regions(g))),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "not_estimated");
    assert!(r.get("mosaic_reason").contains("too few 10 kb blocks"));
    let r = run(
        &table("female", "female"),
        None,
        Some(&d.put("p.vcf.gz", "placeholder\n")),
    );
    assert_eq!(r.get("mosaic_call"), "not_estimated");
    assert!(
        r.get("mosaic_reason")
            .contains("allele fractions not estimated")
    );
    let r = run(&table("female", "female"), Some(&reg), None);
    assert_eq!(r.get("mosaic_call"), "not_detected");
    assert!(r.get("mosaic_reason").contains("no VCF"));
    // Depth alone does not see one X lost and the other copied.
    assert!(
        r.get("mosaic_reason").contains(
            "from depth only: a copy-neutral loss (one X lost and the other copied) leaves the \
             depth unchanged and was not assessed"
        ),
        "{}",
        r.get("mosaic_reason")
    );
}

#[test]
fn the_sex_from_the_reads_wins_and_bare_contig_names_work() {
    let d = Dir::new("sex");
    let reg = d.put("m.bed", &regions(MAN));
    let r = run(&table("male", "female"), Some(&reg), None);
    assert_eq!(
        (r.get("mosaic_sex"), r.get("mosaic_sex_from")),
        ("male", "reads")
    );
    let r = run(&table("unknown", "male"), Some(&reg), None);
    assert_eq!(
        (r.get("mosaic_sex"), r.get("mosaic_sex_from")),
        ("male", "declared")
    );
    let g = Genome {
        y_depth: 10.5,
        prefix: "",
        ..MAN
    };
    let r = run(
        &table("male", "male"),
        Some(&d.put("nochr.bed", &regions(g))),
        None,
    );
    assert!(r.near("mosaic_loss_depth", 0.30, 0.03), "{r:?}");
}

#[test]
fn unreadable_inputs_name_the_python_error() {
    let d = Dir::new("errors");
    let t = table("male", "male");
    let r = run(&t, Some("/nonexistent/S.regions.bed.gz"), None);
    assert_eq!(
        r.get("mosaic_reason"),
        "depth not estimated: could not read S.regions.bed.gz: FileNotFoundError: \
         [Errno 2] No such file or directory: '/nonexistent/S.regions.bed.gz'"
    );
    let r = run(
        &t,
        Some(&d.put("short.bed", "chr1\t0\t500\t12\nchr1\t500\n")),
        None,
    );
    assert!(r.get("mosaic_reason").ends_with(
        "could not read short.bed: ValueError: not enough values to unpack (expected 4, got 2)"
    ));
    let r = run(&t, Some(&d.put("int.bed", "chrY\tx\t2790500\t15\n")), None);
    assert!(
        r.get("mosaic_reason")
            .ends_with("ValueError: invalid literal for int() with base 10: 'x'")
    );
    let r = run(&t, Some(&d.put("float.bed", "chr1\t0\t500\tdeep\n")), None);
    assert!(
        r.get("mosaic_reason")
            .ends_with("ValueError: could not convert string to float: 'deep\\n'")
    );
    let r = run(
        &t,
        Some(&d.put("nan.bed", "chr1\t0\t500\t12\nchr1\t500\t1000\tnan\n")),
        None,
    );
    assert!(
        r.get("mosaic_reason")
            .ends_with("ValueError: line 2: a depth of nan, not a finite number")
    );
}

#[test]
fn ratio_is_correctly_rounded() {
    // num / den in CPython, as float.hex(), on random big ints.
    let cases: [(u128, u128, f64); 10] = [
        ((1 << 60) + 1, 3, 3.843_071_682_022_823e17),
        (100_000_000_000_000_000_000, 7, 1.428_571_428_571_428_7e19),
        (463951277996445748708, 2795742298, 0.0),
        (576413965836357413709867874642195916, 1796035749, 0.0),
        (699997782514302555833621942, 531725357, 0.0),
        (723381256811754296, 2503952635, 0.0),
        (14794762486492979, 2301595701, 0.0),
        (10548175869641935, 1703729694, 0.0),
        // A tie: 2**53 + 1 rounds to even.
        ((1 << 54) + 2, 2, 9_007_199_254_740_992.0),
        (25, 15, 25.0 / 15.0),
    ];
    let hex = [
        "",
        "",
        "0x1.351ac234de39fp+37",
        "0x1.097902c916c53p+88",
        "0x1.24505dff67902p+60",
        "0x1.13832fef4688bp+28",
        "0x1.88563709fe4eap+22",
        "0x1.79e1e8af01e66p+22",
        "",
        "",
    ];
    for (i, &(num, den, want)) in cases.iter().enumerate() {
        let want = if hex[i].is_empty() {
            want
        } else {
            from_hex(hex[i])
        };
        assert_eq!(ratio(num, den), want, "{num} / {den}");
    }
}

/// A positive normal float from Python's `float.hex()`.
fn from_hex(s: &str) -> f64 {
    let (mant, exp) = s.trim_start_matches("0x1.").split_once("p+").unwrap();
    let frac = u64::from_str_radix(mant, 16).unwrap();
    let exp: u64 = exp.parse().unwrap();
    f64::from_bits(((exp + 1023) << 52) | frac)
}

#[test]
fn a_read_count_past_32_bits_skips_the_site() {
    assert_eq!(het("GT:AD", "0/1:0,4294967296"), None);
    assert_eq!(
        het("GT:AD", "0/1:1,4294967294"),
        Some((4294967295, ratio(4294967293u128.pow(2), 4294967295)))
    );
    assert_eq!(het("GT:AD", "0|1:5,15"), Some((20, 5.0)));
    assert_eq!(het("GT:AD", "1/1:5,15"), None);
    assert_eq!(het("GT:AD", "0/1:5"), None);
    assert_eq!(het("GT:AD", "0/1:-5,25"), None);
    assert_eq!(het("GT:AD", "0/1:25,-5"), None);
    assert_eq!(het("GT", "0/1"), None);
}

#[test]
fn autosomes_are_one_to_twenty_two_as_python_writes_them() {
    for n in 1..=22 {
        assert!(is_autosome(&n.to_string()));
    }
    for s in ["0", "23", "01", "+1", "X", "", "1 ", "220"] {
        assert!(!is_autosome(s), "{s}");
    }
}

#[test]
fn single_copy_needs_the_whole_window_in_one_piece() {
    assert!(single_copy(SINGLE_COPY_Y, 2_781_479, 2_781_979));
    assert!(!single_copy(SINGLE_COPY_Y, 2_781_478, 2_781_978));
    assert!(!single_copy(SINGLE_COPY_Y, 3_049_800, 3_050_300));
    assert!(!single_copy(SINGLE_COPY_Y, -5, 10));
}

/// CPython 3.15 (`PYTHON_IMAGE`) on the same two files, through the Python
/// this replaced: `af_estimate` and `depth_estimate`, to the last bit. The
/// VCF's seed is one where a naive two-pass float variance moves the last
/// digit of both ends of the range (0.2700004351269259 for 0.27000043512692595,
/// 0.32504770224985213 for 0.3250477022498521), so it fails here.
#[test]
fn the_estimates_match_cpython_to_the_last_bit() {
    let d = Dir::new("bits");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let af = af_estimate(&d.put("af.vcf", &vcf(d30, 0.0, 6)))
        .unwrap()
        .unwrap();
    assert_eq!(
        (af.sites, af.loss, af.low, af.high),
        (
            600,
            0.2994563206373466,
            0.27000043512692595,
            0.3250477022498521
        )
    );
    // The copy-neutral reading of the same low end: 2d = f / (2 - f).
    assert!(
        (af.neutral_low - af.low / (2.0 - af.low)).abs() < 1e-12,
        "{af:?}"
    );
    // The estimate itself, from the blocks: the fixture's chrY is one
    // 220 kb slice, which depth_estimate now refuses as too narrow.
    let blocks = depth_blocks(&d.put("depth.bed", &drift_regions(1.13)), Sex::Male).unwrap();
    let dep = depth_from_blocks(&blocks, Sex::Male).unwrap();
    assert_eq!(
        dep,
        Depth {
            ratio: 0.556056015068381,
            blocks: 22,
            loss: -0.11211203013676196,
            low: -0.24953092365800184,
            high: 0.025306863384477907,
        }
    );
}

#[test]
fn a_table_that_is_not_utf8_names_its_own_line() {
    let d = Dir::new("table-utf8");
    let p = d.0.join("S_sample_qc.tsv");
    std::fs::write(&p, b"key\tvalue\n\n\nsex\t\xff\n").unwrap();
    assert_eq!(
        read_table(p.to_str().unwrap()).unwrap_err(),
        "line 4 is not UTF-8"
    );
}

#[test]
fn the_allele_fraction_estimate_is_called_a_lower_bound() {
    let d = Dir::new("af-lower-bound");
    let bound = "the allele-fraction estimate is a lower bound";
    let guide = "the depth estimate is clearly larger and is the better guide";
    // No loss: the wording is there, depth is not preferred.
    let r = run(
        &table("female", "female"),
        Some(&d.put("f.bed", &regions(WOMAN))),
        Some(&d.put("f.vcf", &vcf(0.0, 0.0, 2))),
    );
    assert!(r.get("mosaic_reason").contains(bound), "{r:?}");
    assert!(!r.get("mosaic_reason").contains(guide), "{r:?}");
    // Depth reads a loss of 0.7; the sites still called 0/1 read 0.4.
    let r = run(
        &table("female", "female"),
        Some(&d.put("f70.bed", &x5_regions([Some(30.0 * 0.65); 5]))),
        Some(&d.put("f40.vcf", &x5_vcf([Some(0.4 / (2.0 * (2.0 - 0.4))); 5]))),
    );
    assert!(r.near("mosaic_loss_depth", 0.70, 0.05), "{r:?}");
    assert!(r.near("mosaic_loss_af", 0.40, 0.08), "{r:?}");
    assert!(r.get("mosaic_reason").contains(bound), "{r:?}");
    assert!(r.get("mosaic_reason").contains(guide), "{r:?}");
    // A man has no allele-fraction estimate, so no such words.
    let r = run(
        &table("male", "male"),
        Some(&d.put("m.bed", &regions(MAN))),
        None,
    );
    assert!(!r.get("mosaic_reason").contains(bound), "{r:?}");
}

#[test]
fn contamination_leaves_a_shift_inconclusive() {
    // DNA from another person moves sex-chromosome depth and allele
    // fractions as a mosaic loss does (an XX sample with 20% XY DNA reads
    // chrX at 0.9 of two copies). With step 33's contamination row at warn,
    // or its confidence uncertain, the shift is not called a loss; the
    // numbers stay.
    let d = Dir::new("contam");
    let reg = d.put(
        "m30.bed",
        &regions(Genome {
            y_depth: 10.5,
            ..MAN
        }),
    );
    let with = |rows: &[(&str, &str)]| {
        let mut t = table("male", "male");
        t.extend(rows.iter().map(|(k, v)| ((*k).to_owned(), (*v).to_owned())));
        t
    };
    let r = run(
        &with(&[("freemix", "0.1200"), ("contamination", "warn")]),
        Some(&reg),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
    assert!(
        r.get("mosaic_reason")
            .contains("contamination (FREEMIX 0.1200)"),
        "{r:?}"
    );
    assert!(r.near("mosaic_loss_depth", 0.30, 0.03), "{r:?}");
    let r = run(
        &with(&[
            ("freemix", "0.0010"),
            ("contamination", "ok"),
            ("contamination_confidence", "uncertain"),
        ]),
        Some(&reg),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
    assert!(
        r.get("mosaic_reason")
            .contains("the contamination estimate is uncertain"),
        "{r:?}"
    );
    // Control: a clean sample keeps the call.
    let r = run(
        &with(&[
            ("freemix", "0.0010"),
            ("contamination", "ok"),
            ("contamination_confidence", "ok"),
        ]),
        Some(&reg),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
    // Another person's DNA lowers the share of sex-chromosome reads, so it
    // cannot make a gain: an extra Y stays a gain.
    let xyy = d.put(
        "xyy.bed",
        &regions(Genome {
            y_depth: 30.0,
            ..MAN
        }),
    );
    let r = run(
        &with(&[("freemix", "0.1200"), ("contamination", "warn")]),
        Some(&xyy),
        None,
    );
    assert_eq!(r.get("mosaic_call"), "gain", "{r:?}");
}

#[test]
fn contamination_leaves_a_shift_of_the_allele_fractions_alone_inconclusive() {
    // Foreign DNA shifts chrX allele fractions too. A woman's shift with no
    // depth loss, or with no depth to read (an exome, whose only positive
    // call this is), is not called an imbalance of her own cells when step
    // 33 flags contamination or cannot settle it. The numbers stay.
    let d = Dir::new("contam-af");
    let vcf = d.put("shift.vcf", &x5_vcf([Some(0.10); 5]));
    let reg = d.put("f.bed", &x5_regions([Some(30.0); 5]));
    let shifted = |rows: &[(&str, &str)], reg: Option<&str>| {
        let mut t = table("female", "female");
        t.extend(rows.iter().map(|(k, v)| ((*k).to_owned(), (*v).to_owned())));
        run(&t, reg, Some(&vcf))
    };
    let warn = [("freemix", "0.1200"), ("contamination", "warn")];
    let uncertain = [
        ("freemix", "0.0010"),
        ("contamination", "ok"),
        ("contamination_confidence", "uncertain"),
    ];
    let clean = [
        ("freemix", "0.0010"),
        ("contamination", "ok"),
        ("contamination_confidence", "ok"),
    ];
    for reg in [Some(reg.as_str()), None] {
        for (rows, cause) in [
            (&warn[..], "possible contamination (FREEMIX 0.1200)"),
            (&uncertain[..], "the contamination estimate is uncertain"),
        ] {
            let r = shifted(rows, reg);
            assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
            let why = r.get("mosaic_reason");
            assert!(
                why.starts_with("inconclusive: chrX allele fractions are shifted")
                    && why.contains(cause)
                    && !why.contains("a loss of one X"),
                "{why}"
            );
            assert!(r.near("mosaic_loss_af", 1.0 / 3.0, 0.06), "{r:?}");
        }
        // Control: a clean sample keeps the call.
        let r = shifted(&clean, reg);
        assert_eq!(r.get("mosaic_call"), "imbalance", "{r:?}");
    }
}

/// Depth and allele fractions of a woman whose chrX depth reads `loss`, with
/// `x` heterozygous chrX sites whose shift reads `af` as one X lost.
fn depth_against_af(name: &str, loss: f64, af: f64, x: u64) -> Row {
    let d = Dir::new(name);
    let shift = af / (2.0 * (2.0 - af));
    run(
        &table("female", "female"),
        Some(&d.put("f.bed", &x5_regions([Some(30.0 * (1.0 - loss / 2.0)); 5]))),
        Some(&d.put("f.vcf", &vcf_sites(shift, 0.0, 3, 10_000, x))),
    )
}

const DISAGREE: &str = "the two disagree and no loss is called";
const GUIDE: &str = "the depth estimate is clearly larger and is the better guide";

/// Depth reads 15% lost, and 10,000 sites that are still heterozygous show
/// no shift: neither a loss nor its absence is called.
#[test]
fn a_small_depth_loss_the_allele_fractions_rule_out_is_inconclusive() {
    for loss in [0.15, 0.30, 0.45] {
        let r = depth_against_af("small-ruled-out", loss, 0.0, 10_000);
        assert!(r.near("mosaic_loss_depth", loss, 0.04), "{r:?}");
        assert!(r.num("mosaic_loss_depth_low") > 0.10, "{r:?}");
        assert!(r.num("mosaic_loss_depth_high") < 0.50, "{r:?}");
        assert!(r.num("mosaic_loss_af_high") < 0.10, "{r:?}");
        assert_eq!(r.get("mosaic_call"), "inconclusive", "{r:?}");
        let why = r.get("mosaic_reason");
        assert!(why.contains(DISAGREE), "{why}");
        assert!(!why.contains(GUIDE), "{why}");
        assert!(!why.contains("a share of the cells lost one X"), "{why}");
    }
}

/// A real small loss moves the sites too: the call stays the depth call.
#[test]
fn a_small_loss_both_signals_show_is_detected() {
    let r = depth_against_af("small-both", 0.15, 0.15, 10_000);
    assert!(r.near("mosaic_loss_af", 0.15, 0.03), "{r:?}");
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
    assert!(!r.get("mosaic_reason").contains(DISAGREE), "{r:?}");
}

/// At a large loss the shifted sites are called homozygous and drop out, so
/// the ones left read low: they are no evidence against the depth.
#[test]
fn a_large_depth_loss_stands_when_the_allele_fractions_run_low() {
    for loss in [0.60, 0.80] {
        let r = depth_against_af("large", loss, 0.03, 10_000);
        assert!(r.near("mosaic_loss_depth", loss, 0.04), "{r:?}");
        assert!(r.num("mosaic_loss_af_high") < 0.10, "{r:?}");
        assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
        assert!(r.get("mosaic_reason").contains(GUIDE), "{r:?}");
    }
    // The depth range must lie under 50% whole: this one holds it.
    let r = depth_against_af("half", 0.505, 0.0, 10_000);
    assert!(r.num("mosaic_loss_depth_low") < 0.50, "{r:?}");
    assert!(r.num("mosaic_loss_depth_high") > 0.50, "{r:?}");
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
}

/// Too few heterozygous sites for an allele-fraction estimate, or enough for
/// one whose range still reaches 10%: the depth call stands.
#[test]
fn a_small_depth_loss_stands_on_too_few_sites_to_rule_it_out() {
    let r = depth_against_af("few", 0.15, 0.0, 99);
    assert_eq!(r.get("mosaic_loss_af"), "", "{r:?}");
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
    let r = depth_against_af("wide", 0.15, 0.0, 150);
    assert!(r.num("mosaic_loss_af_high") >= 0.10, "{r:?}");
    assert_eq!(r.get("mosaic_call"), "detected", "{r:?}");
}

#[test]
fn het_accepts_omitted_trailing_format_fields() {
    // Per VCF 4.2+, trailing missing FORMAT fields (e.g. PS) may be omitted.
    assert!(super::het("GT:AD:GQ:PS", "0/1:15,15").is_some());
    assert!(super::het("GT:AD:GQ:PS", "0/1:15,15:99").is_some());
    assert!(super::het("GT:AD:GQ:PS", "0/1").is_none());
}

/// A woman's windows with chrX read in one stretch of each of
/// [`X_BINS`] (Xp 20.0-21.3 Mb, proximal Xq 73.2-74.5 Mb, distal Xq
/// 130.0-131.3 Mb), each at its own depth; `None` leaves the stretch out.
const X5_STARTS: [u64; 5] = [20_000_000, 40_000_000, 73_200_000, 110_000_000, 145_000_000];

fn x5_regions(depths: [Option<f64>; 5]) -> String {
    let mut rng = Rng(11);
    let mut o = String::new();
    windows(&mut o, "chr1", 1_000_000, 4_000_000, 30.0, &mut rng);
    windows(&mut o, "chr2", 5_000_000, 6_000_000, 30.0, &mut rng);
    for (start, depth) in X5_STARTS.into_iter().zip(depths) {
        if let Some(depth) = depth {
            windows(&mut o, "chrX", start, start + 1_300_000, depth, &mut rng);
        }
    }
    o
}

/// Heterozygous SNVs: 20,000 on chr1 at 0.5, and 3,000 in each of the
/// five chrX stretches of [`x5_regions`] at 0.5 ± that stretch's `d`;
/// `None` leaves the stretch out.
fn x5_vcf(ds: [Option<f64>; 5]) -> String {
    let mut rng = Rng(12);
    let mut side = Rng(13);
    let mut o = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    let mut site = |o: &mut String, chrom: &str, pos: u64, p: f64| {
        let n = rng.range(20, 40);
        let a = (0..n).filter(|_| rng.uniform() < p).count() as u64;
        let _ = writeln!(
            o,
            "{chrom}\t{pos}\t.\tA\tG\t40\tPASS\t.\tGT:AD:DP\t0/1:{},{a}:{n}",
            n - a
        );
    };
    for i in 0..20_000 {
        site(&mut o, "chr1", 1_000_000 + 100 * i, 0.5);
    }
    for (start, d) in X5_STARTS.into_iter().zip(ds) {
        let Some(d) = d else { continue };
        for i in 0..3000 {
            let p = if side.uniform() < 0.5 {
                0.5 + d
            } else {
                0.5 - d
            };
            site(&mut o, "chrX", start + 1 + 400 * i, p);
        }
    }
    o
}

#[test]
fn a_shift_in_part_of_chrx_is_not_a_whole_x_loss() {
    // One X lost in 30% of the cells: depth 0.85 of two copies and allele
    // fractions at 0.5 ± d30 along all of chrX.
    let d = Dir::new("segx");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let whole = run(
        &table("female", "female"),
        Some(&d.put("whole.bed", &x5_regions([Some(25.5); 5]))),
        Some(&d.put("whole.vcf", &x5_vcf([Some(d30); 5]))),
    );
    assert_eq!(whole.get("mosaic_call"), "detected", "{whole:?}");
    assert!(whole.near("mosaic_loss_depth", 0.30, 0.05), "{whole:?}");
    assert!(
        whole.get("mosaic_reason").contains("lost one X"),
        "{whole:?}"
    );
    // Copy-neutral along all of chrX: depth flat, allele fractions shifted.
    let neutral = run(
        &table("female", "female"),
        Some(&d.put("neutral.bed", &x5_regions([Some(30.0); 5]))),
        Some(&d.put("neutral.vcf", &x5_vcf([Some(d30); 5]))),
    );
    assert_eq!(neutral.get("mosaic_call"), "imbalance", "{neutral:?}");
    assert!(
        neutral.get("mosaic_reason").contains("copy-neutral"),
        "{neutral:?}"
    );
    // The same change in distal Xq only, as a deletion there would make it:
    // pooled, the allele fractions read a loss above the floor, but Xp and
    // proximal Xq read none, so it is no loss of a whole X.
    let part = run(
        &table("female", "female"),
        Some(&d.put(
            "part.bed",
            &x5_regions([Some(30.0), Some(30.0), Some(30.0), Some(30.0), Some(25.5)]),
        )),
        Some(&d.put(
            "part.vcf",
            &x5_vcf([Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(d30)]),
        )),
    );
    assert_eq!(part.get("mosaic_call"), "regional", "{part:?}");
    let why = part.get("mosaic_reason");
    assert!(
        why.contains("do not show a shift along the whole X")
            || why.contains("do not show a loss along the whole X"),
        "{why}"
    );
    assert!(why.contains("distal Xq"), "{why}");
    for k in [
        "mosaic_loss_af",
        "mosaic_loss_depth",
        "mosaic_loss_depth_low",
    ] {
        assert_eq!(part.get(k), "", "{k}: {part:?}");
    }
    // Control: the pooled estimate alone reads a loss above the floor.
    let pooled = af_estimate(&d.put(
        "p.vcf",
        &x5_vcf([Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(d30)]),
    ))
    .unwrap()
    .unwrap();
    assert!(pooled.low > FLOOR, "{pooled:?}");
}

#[test]
fn chrx_read_in_one_stretch_only_does_not_resolve_a_whole_x_loss() {
    // A sliced or targeted input with chrX data in distal Xq only, shifted
    // there as one X lost in 30% of the cells: pooled and regional estimates
    // are the same, and nothing shows the change runs along all of chrX.
    let d = Dir::new("onebin");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let r = run(
        &table("female", "female"),
        Some(&d.put("one.bed", &x5_regions([None, None, None, None, Some(25.5)]))),
        Some(&d.put("one.vcf", &x5_vcf([None, None, None, None, Some(d30)]))),
    );
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("distal Xp too little data"), "{why}");
    assert!(why.contains("proximal Xq too little data"), "{why}");
    assert!(!why.contains("lost one X"), "{why}");
    assert!(
        !why.contains("do not show a loss along the whole X"),
        "{why}"
    );
    // The measured shifts stay.
    assert!(r.near("mosaic_loss_depth", 0.30, 0.05), "{r:?}");
    assert!(r.near("mosaic_loss_af", 0.30, 0.08), "{r:?}");
    assert!(r.num("mosaic_loss_depth_low") > FLOOR, "{r:?}");
}

#[test]
fn shifts_of_different_sizes_along_chrx_leave_the_extent_open() {
    // One X lost in 30% of the cells along all of chrX and, on top, in 60%
    // in distal Xq: every stretch is shifted, by different amounts. That is
    // no proof against a whole-X loss, so the call is not regional.
    let d = Dir::new("twosize");
    let dd = |f: f64| f / (2.0 * (2.0 - f));
    let r = run(
        &table("female", "female"),
        Some(&d.put(
            "t.bed",
            &x5_regions([Some(25.5), Some(25.5), Some(25.5), Some(25.5), Some(21.0)]),
        )),
        Some(&d.put(
            "t.vcf",
            &x5_vcf([
                Some(dd(0.3)),
                Some(dd(0.3)),
                Some(dd(0.3)),
                Some(dd(0.3)),
                Some(dd(0.6)),
            ]),
        )),
    );
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");
    assert!(
        !r.get("mosaic_reason")
            .contains("do not show a loss along the whole X"),
        "{r:?}"
    );
    assert!(r.num("mosaic_loss_depth_low") > FLOOR, "{r:?}");
}

#[test]
fn imprecise_stretches_that_read_no_shift_do_not_make_a_whole_x_loss() {
    // Xp and proximal Xq read 0% with ranges so wide (-17% to 17%) that they
    // overlap the pooled 12% to 33%; only distal Xq shows a shift. Nothing
    // shows the change runs along all of chrX, and nothing shows Xp or
    // proximal Xq unshifted (their high ends lie above the floor).
    let pooled = (0.12, 0.33);
    let wide = Some((0.0, -0.17, 0.17));
    let distal = Some((0.29, 0.21, 0.37));
    let e = extent(&[wide, wide, wide, wide, distal], pooled.0, pooled.1);
    let Extent::Unresolved(each) = e else {
        panic!("{e:?}")
    };
    assert!(each.contains("distal Xp 0% (-17% to 17%)"), "{each}");
    assert!(each.contains("distal Xq 29% (21% to 37%)"), "{each}");
    // A stretch whose low end only touches zero shows no shift either.
    let zero = Some((0.2, 0.0, 0.4));
    assert!(matches!(
        extent(&[zero, distal, distal, distal, distal], pooled.0, pooled.1),
        Extent::Unresolved(_)
    ));
    // Control: every stretch shifted, each inside the pooled range.
    assert!(matches!(
        extent(
            &[distal, distal, distal, distal, distal],
            pooled.0,
            pooled.1
        ),
        Extent::Whole
    ));
}

#[test]
fn disjoint_depth_shifts_can_each_overlap_the_pooled_range() {
    let mut bed = String::new();
    let mut stretch = |chrom: &str, start: u64, depth: f64| {
        for s in (start..start + 100_000).step_by(500) {
            writeln!(bed, "{chrom}\t{s}\t{}\t{depth}", s + 500).unwrap();
        }
    };
    // Ten blocks per stretch. The autosomal median is 30 with a little drift.
    for i in 0..20 {
        stretch(
            "chr1",
            1_000_000 + i * 200_000,
            if i % 2 == 0 { 29.7 } else { 30.3 },
        );
    }
    // Hand-worked 95% CIs (autosomal median = 30.0, 200 blocks, drift = 1.4826 * 0.01 = 0.014826):
    //   pooled (50 blocks, median 25.5 => r=0.85, f=0.300):
    //     se_f = 2 * 0.85 * 0.014826 * sqrt(20/50 + 20/200) = 0.01782 => CI [0.2651, 0.3349]
    //   distal Xp (10 blocks, 26.4 => r=0.88, f=0.240):
    //     se_f = 2 * 0.88 * 0.014826 * sqrt(1 + 20/200) = 0.02737 => CI [0.1864, 0.2936] (overlaps pooled)
    //   proximal Xp, proximal Xq, mid Xq (10 blocks each, 25.5 => r=0.85, f=0.300):
    //     se_f = 2 * 0.85 * 0.014826 * sqrt(1.1) = 0.02644 => CI [0.2482, 0.3518] (overlaps pooled)
    //   distal Xq (10 blocks, 24.6 => r=0.82, f=0.360):
    //     se_f = 2 * 0.82 * 0.014826 * sqrt(1.1) = 0.02550 => CI [0.3100, 0.4100] (overlaps pooled)
    // Every stretch overlaps pooled [0.2651, 0.3349], yet distal Xp high (0.2936) < distal Xq low (0.3100),
    // so common_low > common_high and the five stretches share no common value.
    stretch("chrX", 20_000_000, 26.4);
    stretch("chrX", 40_000_000, 25.5);
    stretch("chrX", 73_200_000, 25.5);
    stretch("chrX", 110_000_000, 25.5);
    stretch("chrX", 145_000_000, 24.6);
    let dir = Dir::new("disjoint");
    let path = dir.put("depth.bed", &bed);
    let (pooled, bins) = depth_estimate_bins(&path, Sex::Female).unwrap().unwrap();
    let ranges = bins.map(Option::unwrap);
    assert!(
        ranges
            .iter()
            .all(|&(_, lo, hi)| lo > FLOOR && lo <= pooled.high && hi >= pooled.low)
    );
    assert!(ranges[0].2 < ranges[4].1);
    let result = run(&table("female", "female"), Some(&path), None);
    assert_eq!(result.get("mosaic_call"), "extent_unresolved");
    assert_eq!(result.get("mosaic_loss_depth"), "0.300");
    for shift in [
        "distal Xp 24%",
        "proximal Xq 30%",
        "distal Xq 36%",
        "if it were a loss of a whole X",
    ] {
        assert!(result.get("mosaic_reason").contains(shift));
    }
}

#[test]
fn an_interstitial_deletion_with_intact_ends_is_regional() {
    // 25.5x from 20 Mb to 140 Mb, 30x on both ends (3-20 Mb and 140-155 Mb).
    // Three coarse bins would put the median at 25.5x in every bin; five
    // stretches catch both intact ends and report regional, never detected.
    let mut bed = String::new();
    let mut stretch = |chrom: &str, start: u64, end: u64, depth: f64| {
        for s in (start..end).step_by(500) {
            writeln!(bed, "{chrom}\t{s}\t{}\t{depth}", s + 500).unwrap();
        }
    };
    for i in 0..20 {
        stretch(
            "chr1",
            1_000_000 + i * 200_000,
            1_100_000 + i * 200_000,
            if i % 2 == 0 { 29.8 } else { 30.2 },
        );
    }
    // Hand-worked block counts (10 blocks per 100 kb stretch):
    //   distal Xp (0-25 Mb): 30 intact (6, 12, 18 Mb) vs 10 deleted (22 Mb) => median 30.0x (0%, flat)
    //   proximal Xp (25-58.1 Mb): 50 deleted (28, 34, 40, 46, 52 Mb) => median 25.5x (30%, shifted)
    //   proximal Xq (61-98 Mb): 40 deleted (65, 75, 85, 95 Mb) => median 25.5x (30%, shifted)
    //   mid Xq (98-135 Mb): 40 deleted (105, 115, 125, 132 Mb) => median 25.5x (30%, shifted)
    //   distal Xq (135+ Mb): 10 deleted (137 Mb) vs 30 intact (142, 148, 153 Mb) => median 30.0x (0%, flat)
    //   pooled: 150 deleted vs 60 intact (210 total) => median 25.5x (30%, lo ~28% > 10%)
    for mb in [6, 12, 18] {
        stretch("chrX", mb * 1_000_000, mb * 1_000_000 + 100_000, 30.0);
    }
    for mb in [
        22, 28, 34, 40, 46, 52, 65, 75, 85, 95, 105, 115, 125, 132, 137,
    ] {
        stretch("chrX", mb * 1_000_000, mb * 1_000_000 + 100_000, 25.5);
    }
    for mb in [142, 148, 153] {
        stretch("chrX", mb * 1_000_000, mb * 1_000_000 + 100_000, 30.0);
    }
    let dir = Dir::new("interstitial-x");
    let path = dir.put("depth.bed", &bed);
    let r = run(&table("female", "female"), Some(&path), None);
    assert_eq!(r.get("mosaic_call"), "regional", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("distal Xp 0%"), "{why}");
    assert!(why.contains("distal Xq 0%"), "{why}");
    assert!(why.contains("proximal Xp 30%"), "{why}");
}

#[test]
fn a_regional_shift_is_inconclusive_under_contamination() {
    let d = Dir::new("regional-contam");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let bed = d.put(
        "part.bed",
        &x5_regions([Some(30.0), Some(30.0), Some(30.0), Some(30.0), Some(25.5)]),
    );
    let vcf = d.put(
        "part.vcf",
        &x5_vcf([Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(d30)]),
    );
    let mut t = table("female", "female");
    t.push(("contamination".into(), "warn".into()));
    t.push(("freemix".into(), "0.0800".into()));
    let r = run(&t, Some(&bed), Some(&vcf));
    assert_eq!(r.get("mosaic_call"), "not_estimated", "{r:?}");
    assert!(
        r.get("mosaic_reason").contains("possible contamination"),
        "{r:?}"
    );
}

#[test]
fn allele_only_unresolved_extent_keeps_copy_neutral_and_extra_x_alternatives() {
    let d = Dir::new("af-unresolved-copy-state");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let vcf = d.put("slice.vcf", &x5_vcf([None, None, Some(d30), None, None]));
    let r = run(&table("female", "female"), None, Some(&vcf));
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("copy-neutral"), "{why}");
    assert!(why.contains("extra X"), "{why}");
}

#[test]
fn whole_depth_with_one_stretch_allele_shift_is_extent_unresolved() {
    let d = Dir::new("whole-depth-part-af");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let bed = d.put(
        "whole.bed",
        &x5_regions([Some(25.5), Some(25.5), Some(25.5), Some(25.5), Some(25.5)]),
    );
    let vcf = d.put(
        "part.vcf",
        &x5_vcf([Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(d30)]),
    );
    let r = run(&table("female", "female"), Some(&bed), Some(&vcf));
    assert_eq!(r.get("mosaic_call"), "extent_unresolved", "{r:?}");
    assert!(!r.get("mosaic_loss_depth").is_empty(), "{r:?}");
    assert!(!r.get("mosaic_loss_af").is_empty(), "{r:?}");
    let why = r.get("mosaic_reason");
    assert!(why.contains("allele fractions"), "{why}");
    assert!(
        !why.contains("better guide to the share"),
        "unresolved extent must not recommend a guide to the share: {why}"
    );
}

#[test]
fn contamination_reason_for_regional_and_extent_unresolved_has_no_percentage() {
    let d = Dir::new("contam-regional-unresolved");
    let d30 = 0.3 / (2.0 * (2.0 - 0.3));
    let mut t = table("female", "female");
    t.push(("contamination".into(), "warn".into()));
    t.push(("freemix".into(), "0.0800".into()));

    // 1. Regional allele shift (flat 30x depth, distal Xq shifted) + contamination=warn.
    let flat = d.put(
        "flat.bed",
        &x5_regions([Some(30.0), Some(30.0), Some(30.0), Some(30.0), Some(30.0)]),
    );
    let part = d.put(
        "part.vcf",
        &x5_vcf([Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(d30)]),
    );
    let reg = run(&t, Some(&flat), Some(&part));
    assert_eq!(reg.get("mosaic_call"), "not_estimated", "{reg:?}");
    let reg_why = reg.get("mosaic_reason");
    assert!(reg_why.contains("regional shift"), "{reg_why}");
    assert!(reg_why.contains("possible contamination"), "{reg_why}");
    assert!(
        !reg_why.contains('%'),
        "regional contamination reason must not give a percentage: {reg_why}"
    );

    // 2. Extent-unresolved depth shift (one stretch only, 25.5x) + contamination=warn.
    let one = d.put("one.bed", &x5_regions([None, None, Some(25.5), None, None]));
    let unres = run(&t, Some(&one), None);
    assert_eq!(unres.get("mosaic_call"), "not_estimated", "{unres:?}");
    let unres_why = unres.get("mosaic_reason");
    assert!(unres_why.contains("unknown extent"), "{unres_why}");
    assert!(unres_why.contains("possible contamination"), "{unres_why}");
    assert!(
        !unres_why.contains('%'),
        "extent_unresolved contamination reason must not give a percentage: {unres_why}"
    );
}

#[test]
fn step33_shell_regional_line_uses_qualified_wording() {
    let script =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/33-sample-qc.sh");
    let text = std::fs::read_to_string(&script).unwrap();
    let line = text
        .lines()
        .find(|l| l.trim_start().starts_with("regional)"))
        .expect("regional case in scripts/33-sample-qc.sh");
    assert!(
        line.contains("the data do not show a loss along the whole X"),
        "expected qualified regional wording: {line}"
    );
    assert!(
        !line.contains("not a loss of a whole X"),
        "regional wording must not deny a whole-X loss: {line}"
    );
}
