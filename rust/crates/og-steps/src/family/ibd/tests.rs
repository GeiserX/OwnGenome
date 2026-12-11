use super::*;

fn map(rows: &[(i64, f64)]) -> GeneticMap {
    GeneticMap::from_rows("t.map", rows.to_vec()).unwrap()
}

#[test]
fn dosage_reads_two_biallelic_alleles_only() {
    assert_eq!(dosage("0|0"), 0);
    assert_eq!(dosage("0/1:35"), 1);
    assert_eq!(dosage("1|0"), 1);
    assert_eq!(dosage("1|1"), 2);
    for bad in ["./.", "0|2", "1", "0||1", "0/1/1", "", ".|1", "01"] {
        assert_eq!(dosage(bad), -1, "{bad}");
    }
}

#[test]
fn bisect_is_pythons_on_sorted_and_unsorted_lists() {
    let a = [1, 3, 3, 5];
    assert_eq!((bisect_left(&a, 3), bisect_right(&a, 3)), (1, 3));
    assert_eq!((bisect_left(&a, 0), bisect_right(&a, 9)), (0, 4));
    // Python's own answers on an unsorted list.
    let u = [5, 1, 4, 2, 3];
    assert_eq!((bisect_left(&u, 3), bisect_right(&u, 3)), (2, 2));
}

#[test]
fn map_interpolates_and_holds_flat_outside() {
    let m = map(&[(300, 3.0), (100, 1.0), (200, 1.0)]);
    assert_eq!(m.at(50), 1.0);
    assert_eq!(m.at(150), 1.0);
    assert_eq!(m.at(250), 2.0);
    assert_eq!(m.at(400), 3.0);
    assert!(GeneticMap::from_rows("t.map", vec![(1, 0.0)]).is_err());
}

#[test]
fn union_and_intersect() {
    assert_eq!(
        union(vec![(5, 9), (1, 3), (3, 4), (8, 12)]),
        [(1, 4), (5, 12)]
    );
    assert_eq!(
        intersect(&[(1, 10), (20, 30)], &[(5, 25)]),
        [(5, 10), (20, 25)]
    );
    assert!(intersect(&[(1, 5)], &[(5, 9)]).is_empty());
}

#[test]
fn ibd2_needs_both_haplotypes_of_a_shared() {
    // a1-b1 over 0-100 and a2-b2 over 50-150: both copies over 50-100.
    assert_eq!(ibd2(&[(1, 1, 0, 100), (2, 2, 50, 150)]), [(50, 100)]);
    // a1-b1 and a1-b2: one haplotype of a only, never both copies.
    assert!(ibd2(&[(1, 1, 0, 100), (1, 2, 50, 150)]).is_empty());
    assert_eq!(ibd2(&[(1, 2, 0, 100), (2, 1, 60, 90)]), [(60, 90)]);
}

/// A genetic map with no length: the marker density never stops a join.
const FLAT: &dyn Fn(i64) -> f64 = &|_| 0.0;

/// Ten markers at 10, 20, ... 100; `opp` lists the ones where the two are
/// opposite homozygotes.
fn pair(opp: &[i64]) -> (Vec<i64>, Vec<Dosage>, Vec<Dosage>) {
    let pos: Vec<i64> = (1..=10).map(|i| i * 10).collect();
    let dx = vec![0; 10];
    let dy = pos
        .iter()
        .map(|p| if opp.contains(p) { 2 } else { 0 })
        .collect();
    (pos, dx, dy)
}

#[test]
fn stitch_joins_across_one_opposite_homozygote_not_two() {
    let (pos, dx, dy) = pair(&[50]);
    assert_eq!(
        stitch(&[(20, 40), (60, 90)], &pos, &dx, &dy, FLAT),
        [(10, 100)]
    );
    let (pos2, dx2, dy2) = {
        // Two opposite homozygotes between the stretches.
        let pos: Vec<i64> = vec![10, 20, 30, 40, 45, 50, 60, 70, 80, 90, 100];
        let dy: Vec<Dosage> = pos
            .iter()
            .map(|p| if [45, 50].contains(p) { 2 } else { 0 })
            .collect();
        (pos, vec![0; 11], dy)
    };
    assert_eq!(
        stitch(&[(20, 40), (60, 90)], &pos2, &dx2, &dy2, FLAT),
        [(10, 40), (60, 100)],
        "two opposite homozygotes keep the stretches apart"
    );
    // Reaching the ends: one opposite homozygote before, none after.
    let (pos3, dx3, dy3) = pair(&[10]);
    assert_eq!(stitch(&[(30, 80)], &pos3, &dx3, &dy3, FLAT), [(10, 100)]);
}

#[test]
fn a_gap_with_length_and_no_marker_is_not_crossed_on_a_flat_map() {
    // Markers at 10, 20, ... 100 and a map with no length: no marker lies
    // between 40 and 50, so nothing shows the gap is shared, though it is
    // 0 cM long.
    let (pos, dx, dy) = pair(&[]);
    assert_eq!(
        stitch(&[(20, 40), (50, 90)], &pos, &dx, &dy, FLAT),
        [(10, 40), (50, 100)],
        "a gap with no marker keeps hap-ibd's ends"
    );
    // One marker inside (50) with no opposite homozygote: joined.
    assert_eq!(
        stitch(&[(20, 40), (60, 90)], &pos, &dx, &dy, FLAT),
        [(10, 100)]
    );
}

#[test]
fn stitch_does_not_reach_an_end_across_two() {
    let (pos, dx, dy) = pair(&[10, 20]);
    assert_eq!(stitch(&[(30, 80)], &pos, &dx, &dy, FLAT), [(30, 100)]);
    assert!(stitch(&[], &pos, &dx, &dy, FLAT).is_empty());
}

#[test]
fn degree_tells_siblings_from_parent_and_child() {
    assert_eq!(degree(0.5, 0.0, 1), "first degree (parent-child)");
    assert_eq!(degree(0.5, 0.09, 1), "first degree (parent-child)");
    assert_eq!(degree(0.625, 0.25, 3), "first degree (full siblings)");
    assert_eq!(degree(0.5, 0.10, 3), "first degree (full siblings)");
    assert_eq!(degree(0.8, 0.9, 1), "same person or identical twins");
    assert_eq!(degree(0.05, 0.0, 1), "fourth degree");
    assert_eq!(
        degree(0.01, 0.0, 1),
        "distant or unrelated (short segments only)"
    );
    assert_eq!(degree(0.0, 0.0, 0), "no shared segment");
}

#[test]
fn join_is_os_path_join_for_a_file_name() {
    assert_eq!(join("maps", "chr1.map"), "maps/chr1.map");
    assert_eq!(join("maps/", "chr1.map"), "maps/chr1.map");
    assert_eq!(join("", "chr1.map"), "chr1.map");
}

/// A scratch folder under the target dir's temp, removed on drop.
struct Scratch(std::path::PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = std::env::temp_dir().join(format!("og-ibd-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }
    fn path(&self, p: &str) -> String {
        self.0.join(p).display().to_string()
    }
    fn write(&self, p: &str, text: &str) {
        let f = self.0.join(p);
        std::fs::create_dir_all(f.parent().unwrap()).unwrap();
        std::fs::write(f, text).unwrap();
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn args(d: &Scratch) -> Args {
    args_with(d, &[])
}

fn args_with(d: &Scratch, more: &[&str]) -> Args {
    let mut v: Vec<String> = [
        "--pedigree",
        &d.path("pedigree.tsv"),
        "--chroms",
        &d.path("chroms.txt"),
        "--maps",
        &d.path("maps"),
        "--phased",
        &d.path("phased"),
        "--ibd",
        &d.path("ibd"),
        "--out-dir",
        &d.path("out"),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    v.extend(more.iter().map(|s| (*s).to_owned()));
    super::super::args::parse(&SPEC, &v).ok().unwrap()
}

/// A trio-sized family on one chromosome: A and B share it all.
fn family(d: &Scratch) {
    d.write(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tmale\tB\t.\t.\n",
    );
    d.write("chroms.txt", "chr1\n");
    d.write(
        "maps/chr1.map",
        "chr1\t.\t0.0\t1\nchr1\t.\t10.0\t10000000\n",
    );
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
    );
    // A marker every 10 kb, 100 per cM: enough to read the ends as shared.
    for i in 100..=900 {
        vcf.push_str(&format!(
            "chr1\t{}\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t0|0\n",
            i * 10_000
        ));
    }
    d.write("phased/chr1.vcf.gz", &vcf);
    d.write(
        "ibd/chr1.ibd.gz",
        "B\t1\tA\t2\tchr1\t2000000\t8000000\t6.0\n",
    );
}

fn stop(r: Result<()>) -> Die {
    match r {
        Err(Stop::Die(d)) => d,
        other => panic!("expected a stop, got {other:?}"),
    }
}

use super::super::Stop;

#[test]
fn a_parent_and_child_share_the_whole_chromosome() {
    let d = Scratch::new("pc");
    family(&d);
    run(&args(&d)).unwrap();
    let pairs = std::fs::read_to_string(d.path("out/ibd_pairs.tsv")).unwrap();
    assert_eq!(
        pairs.lines().nth(1).unwrap(),
        "A\tB\tparent-child\t0.500\t1\t8.00\t0.00\t8.00\t8.00\t1.0000\t0.500\tfirst degree (parent-child)"
    );
    let segs = std::fs::read_to_string(d.path("out/ibd_segments.tsv")).unwrap();
    assert_eq!(
        segs.lines().nth(1).unwrap(),
        "A\tB\tchr1\t1000000\t9000000\t8.00\t0.00"
    );
}

/// Beagle fills a missing genotype while it phases, so the phased VCF can
/// hold markers enough where the call had too few. The support for an end
/// is read from the call that went into Beagle (`--called`).
#[test]
fn an_end_needs_markers_the_call_observed_not_beagles_fills() {
    let d = Scratch::new("called");
    family(&d);
    // The call before phasing: B has no genotype before 2 Mb, where the
    // phased VCF gives B 0|0 at every marker.
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
    );
    for i in 100..=900 {
        let b = if i < 200 { "./." } else { "0/0" };
        vcf.push_str(&format!(
            "chr1\t{}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t{b}\n",
            i * 10_000
        ));
    }
    d.write("called/chr1.in.vcf.gz", &vcf);
    // Read from the phased genotypes, the end at 1 Mb is reached.
    run(&args(&d)).unwrap();
    let segs = std::fs::read_to_string(d.path("out/ibd_segments.tsv")).unwrap();
    assert_eq!(
        segs.lines().nth(1).unwrap(),
        "A\tB\tchr1\t1000000\t9000000\t8.00\t0.00"
    );
    // Read from the call, 1 to 2 Mb has no marker B was genotyped at.
    let called = d.path("called");
    run(&args_with(&d, &["--called", &called])).unwrap();
    let segs = std::fs::read_to_string(d.path("out/ibd_segments.tsv")).unwrap();
    assert_eq!(
        segs.lines().nth(1).unwrap(),
        "A\tB\tchr1\t2000000\t9000000\t7.00\t0.00",
        "the start stays at hap-ibd's 2 Mb"
    );
    // A called VCF that lacks a member stops.
    d.write(
        "called/chr1.in.vcf.gz",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\nchr1\t1000000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
    );
    let e = stop(run(&args_with(&d, &["--called", &called])));
    assert!(format!("{e:?}").contains("has no column B"), "{e:?}");
}

#[test]
fn a_missing_input_is_an_error_line_and_exit_2() {
    for gone in [
        "maps/chr1.map",
        "phased/chr1.vcf.gz",
        "ibd/chr1.ibd.gz",
        "chroms.txt",
        "pedigree.tsv",
    ] {
        let d = Scratch::new("gone");
        family(&d);
        std::fs::remove_file(d.path(gone)).unwrap();
        let die = stop(run(&args(&d)));
        assert_eq!(die.code, 2, "{gone}");
        assert!(
            die.lines[0].starts_with(&format!("cannot read {}", d.path(gone))),
            "{gone}: {:?}",
            die.lines
        );
        assert!(
            !Path::new(&d.path("out/ibd_pairs.tsv")).exists(),
            "{gone}: no output"
        );
    }
}

#[test]
fn a_short_record_or_a_listed_twice_chromosome_stops() {
    let d = Scratch::new("short");
    family(&d);
    d.write(
        "phased/chr1.vcf.gz",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\n",
    );
    let die = stop(run(&args(&d)));
    assert!(
        die.lines[0].ends_with("line 2: 1 sample columns, the #CHROM line names 2"),
        "{:?}",
        die.lines
    );
    family(&d);
    d.write("chroms.txt", "chr1\n chr1 \n");
    let die = stop(run(&args(&d)));
    assert!(
        die.lines[0].ends_with("line 2: chr1 is listed twice"),
        "{:?}",
        die.lines
    );
}

#[test]
fn a_phased_record_of_another_chromosome_stops() {
    let d = Scratch::new("otherchrom");
    family(&d);
    d.write(
        "phased/chr1.vcf.gz",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr1\t1000000\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t0|0\nchr2\t5000000\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t0|0\n",
    );
    let die = stop(run(&args(&d)));
    assert!(
        die.lines[0].ends_with("phased/chr1.vcf.gz line 3: chromosome chr2 in the file of chr1"),
        "{:?}",
        die.lines
    );
}

#[test]
fn genetic_map_rejects_non_finite_cm() {
    let d = Scratch::new("nan_cm");
    d.write("nan.map", "1\trs1\t0.0\t100\n1\trs2\tnan\t200\n");
    d.write("inf.map", "1\trs1\t0.0\t100\n1\trs2\tinf\t200\n");
    assert!(
        GeneticMap::read(d.0.join("nan.map").to_str().unwrap()).is_err(),
        "NaN cM must be refused"
    );
    assert!(
        GeneticMap::read(d.0.join("inf.map").to_str().unwrap()).is_err(),
        "Inf cM must be refused"
    );
    let _ = GeneticMap::from_rows(
        "mem",
        vec![
            (100, 1.0),
            (100, f64::NAN),
            (100, 2.0),
            (100, 0.5),
            (100, f64::NAN),
            (100, 3.0),
        ],
    );
}

/// 1 cM per 1,000 bp.
const ONE_CM_PER_KB: &dyn Fn(i64) -> f64 = &|p| p as f64 / 1000.0;

/// Markers every `step` bp over `[from, to]`, both members 0/0 (nothing
/// tells them apart), with no marker inside `holes`.
fn dense(
    from: i64,
    to: i64,
    step: i64,
    holes: &[(i64, i64)],
) -> (Vec<i64>, Vec<Dosage>, Vec<Dosage>) {
    let pos: Vec<i64> = (from..=to)
        .step_by(usize::try_from(step).unwrap())
        .filter(|p| !holes.iter().any(|&(a, b)| a < *p && *p < b))
        .collect();
    let n = pos.len();
    (pos, vec![0; n], vec![0; n])
}

#[test]
fn a_gap_without_markers_is_not_joined_and_a_dense_one_is() {
    // Two stretches either side of a 3 cM gap with no marker in it (a
    // centromere, a hole in the panel): nothing shows the gap is shared.
    let (pos, dx, dy) = dense(0, 10_000, 10, &[(4_000, 7_000)]);
    assert_eq!(
        stitch(
            &[(0, 4_000), (7_000, 10_000)],
            &pos,
            &dx,
            &dy,
            ONE_CM_PER_KB
        ),
        [(0, 4_000), (7_000, 10_000)],
        "a 3 cM gap with no marker keeps hap-ibd's ends"
    );
    // The same gap with 100 markers per cM and no opposite homozygote: a
    // phasing break, joined.
    let (pos, dx, dy) = dense(0, 10_000, 10, &[]);
    assert_eq!(
        stitch(
            &[(0, 4_000), (7_000, 10_000)],
            &pos,
            &dx,
            &dy,
            ONE_CM_PER_KB
        ),
        [(0, 10_000)],
        "a dense gap with no opposite homozygote is joined"
    );
    // 20 markers per cM is too few to show a gap is shared.
    let (pos, dx, dy) = dense(0, 10_000, 50, &[]);
    assert_eq!(
        stitch(
            &[(0, 4_000), (7_000, 10_000)],
            &pos,
            &dx,
            &dy,
            ONE_CM_PER_KB
        ),
        [(0, 4_000), (7_000, 10_000)],
        "a sparse gap is not joined"
    );
}

#[test]
fn an_end_is_reached_only_across_markers_enough() {
    // A stretch from 3 to 7 cM; the chromosome's markers run from 0 to
    // 10 cM, sparse (5 per cM) at both ends.
    let (mut pos, _, _) = dense(0, 3_000, 200, &[]);
    pos.extend(dense(3_010, 6_990, 10, &[]).0);
    pos.extend(dense(7_000, 10_000, 200, &[]).0);
    let n = pos.len();
    let (dx, dy) = (vec![0; n], vec![0; n]);
    assert_eq!(
        stitch(&[(3_000, 7_000)], &pos, &dx, &dy, ONE_CM_PER_KB),
        [(3_000, 7_000)],
        "3 cM of sparse markers at each end are not added"
    );
    let (pos, dx, dy) = dense(0, 10_000, 10, &[]);
    assert_eq!(
        stitch(&[(3_000, 7_000)], &pos, &dx, &dy, ONE_CM_PER_KB),
        [(0, 10_000)],
        "dense ends with no opposite homozygote are reached"
    );
}

/// Red first: a dense cluster at one end of a gap does not stand for a
/// stretch with no marker both members are genotyped at. Each gap below has
/// more markers in all than its 3 cM need (60 per cM), but none in its last
/// 2 cM, or none B is genotyped at there: hap-ibd's ends stay.
#[test]
fn a_dense_cluster_does_not_carry_a_markerless_stretch_of_a_gap() {
    // Markers every 10 bp, every 5 bp from 4,000 to 5,000 (199 there), none
    // from 5,000 to 7,000.
    let cluster = |missing: bool| {
        let mut pos: Vec<i64> = (0..=4_000).step_by(10).collect();
        pos.extend((4_005..5_000).step_by(5));
        pos.extend(
            (5_000..=10_000)
                .step_by(10)
                .filter(|p| missing || *p >= 7_000),
        );
        let n = pos.len();
        let dy: Vec<Dosage> = pos
            .iter()
            .map(|p| if (5_000..7_000).contains(p) { -1 } else { 0 })
            .collect();
        (pos, vec![0; n], dy)
    };
    for (label, missing) in [("no marker", false), ("no genotype of B", true)] {
        let (pos, dx, dy) = cluster(missing);
        assert!(
            joint_markers(&pos, &dx, &dy, 4_000, 7_000) as f64 >= MIN_MARKERS_PER_CM * 3.0,
            "{label}: the gap has markers enough in all"
        );
        assert_eq!(
            stitch(
                &[(0, 4_000), (7_000, 10_000)],
                &pos,
                &dx,
                &dy,
                ONE_CM_PER_KB
            ),
            [(0, 4_000), (7_000, 10_000)],
            "{label}: a 2 cM stretch without a joint marker keeps hap-ibd's ends"
        );
    }
    // An end: 200 markers in its first cM, none in the 2 cM before the
    // stretch.
    let mut pos: Vec<i64> = (0..1_000).step_by(5).collect();
    pos.extend((3_000..=10_000).step_by(10));
    let n = pos.len();
    let (dx, dy) = (vec![0; n], vec![0; n]);
    assert_eq!(
        stitch(&[(3_000, 10_000)], &pos, &dx, &dy, ONE_CM_PER_KB),
        [(3_000, 10_000)],
        "an end past a 2 cM stretch without a marker is not reached"
    );
}
