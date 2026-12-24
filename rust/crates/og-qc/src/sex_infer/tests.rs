use super::*;

const HEAD: &str = "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in";
/// The bin counts of a 30x whole genome.
const WGS: &str = "18602\t9291\t3053\t156808";

/// A `.ped` whose `sex` column says `goleft`.
fn ped(goleft: &str, x: &str, y: &str, bins: &str) -> String {
    format!("{HEAD}\nunknown\tS\t-9\t-9\t{goleft}\t-9\t{x}\t{y}\t{bins}\n")
}

/// `sex assessed` of a `.ped`.
fn read(text: &str) -> String {
    let t = table(&coverage(text, "f.ped", "S").unwrap());
    let row: Vec<&str> = t.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(row.len(), 5, "{t}");
    assert!(row.iter().all(|c| !c.is_empty()), "{t}");
    format!("{} {}", row[0], row[3])
}

#[test]
fn the_copy_numbers_give_the_sex() {
    assert_eq!(read(&ped("1", "0.98", "0.90", WGS)), "male yes");
    assert_eq!(read(&ped("2", "1.97", "0.01", WGS)), "female yes");
    // The tolerance is inclusive, and ends there.
    assert_eq!(read(&ped("1", "0.70", "1.30", WGS)), "male yes");
    assert_eq!(read(&ped("2", "1.70", "0.30", WGS)), "female yes");
    assert_eq!(read(&ped("1", "0.69", "1.00", WGS)), "unknown yes");
    assert_eq!(read(&ped("2", "2.00", "0.31", WGS)), "unknown yes");
}

/// Step 33 calls such a man male too. A chrY that is gone, or all but gone,
/// reads as 45,X does.
#[test]
fn a_man_who_lost_the_y_in_part_of_his_cells_stays_male() {
    for y in ["0.69", "0.50", "0.31"] {
        assert_eq!(read(&ped("1", "1.00", y, WGS)), "male yes", "{y}");
    }
    assert_eq!(read(&ped("1", "1.00", "0.30", WGS)), "unknown yes");
    // Two chrX with the same chrY are no man's.
    assert_eq!(read(&ped("2", "2.00", "0.50", WGS)), "unknown yes");
    let t = table(&coverage(&ped("1", "1.00", "0.50", WGS), "f.ped", "S").unwrap());
    assert!(
        t.contains("loss of Y in blood cells, common with age")
            && t.contains("a 45,X/46,XY mosaic is not excluded"),
        "{t}"
    );
}

/// Reads placed on chrY by mistake, or a little foreign DNA, give a woman some
/// chrY. She stays female up to 0.3 and is never male above it.
#[test]
fn a_woman_with_a_little_chry_is_never_male() {
    for (x, y, want) in [
        ("2.00", "0.05", "female yes"),
        ("1.90", "0.30", "female yes"),
        ("2.00", "0.31", "unknown yes"),
        ("1.71", "0.60", "unknown yes"),
        ("1.50", "0.50", "unknown yes"),
    ] {
        assert_eq!(read(&ped("2", x, y, WGS)), want, "{x} {y}");
    }
}

#[test]
fn only_a_whole_genome_with_a_partial_chry_is_reduced() {
    let reduced = |x, y, bins| reduced_y(&coverage(&ped("1", x, y, bins), "f.ped", "S").unwrap());
    assert!(reduced("1.00", "0.31", WGS) && reduced("1.00", "0.69", WGS));
    assert!(!reduced("1.00", "0.30", WGS) && !reduced("1.00", "0.70", WGS));
    assert!(!reduced("2.00", "0.50", WGS));
    assert!(!reduced("1.00", "0.50", "10\t5\t0\t900"), "a slice");
}

/// A man with 47,XYY has one chrX and a Y: male, with what was measured said.
/// Between one and two chrY nothing fits.
#[test]
fn one_chrx_and_two_chry_are_male() {
    for (x, y, want) in [
        ("1.00", "1.30", "male yes"),
        ("1.00", "1.31", "unknown yes"),
        ("1.00", "1.50", "unknown yes"),
        ("1.00", "1.69", "unknown yes"),
        ("1.00", "1.70", "male yes"),
        ("1.00", "1.95", "male yes"),
        ("0.70", "2.00", "male yes"),
        ("1.30", "2.00", "male yes"),
        ("1.00", "2.30", "male yes"),
        ("1.00", "2.31", "unknown yes"),
        ("1.31", "2.00", "unknown yes"),
        ("1.00", "0.00", "unknown yes"),
        ("2.00", "1.00", "unknown yes"),
        ("2.00", "2.00", "unknown yes"),
    ] {
        assert_eq!(read(&ped("1", x, y, WGS)), want, "{x} {y}");
    }
    let of = |y, bins| coverage(&ped("1", "1.00", y, bins), "f.ped", "S").unwrap();
    let t = table(&of("1.95", WGS));
    for part in [
        "one chrX and about two chrY",
        "fits 47,XYY",
        "only a karyotype can confirm it",
        "go on as male",
        "not been checked on data with two chrY",
    ] {
        assert!(t.contains(part), "{part}: {t}");
    }
    assert!(two_y(&of("1.70", WGS)) && two_y(&of("2.30", WGS)));
    assert!(!two_y(&of("1.30", WGS)) && !two_y(&of("0.50", WGS)));
    assert!(!two_y(&of("2.00", "10\t5\t0\t900")), "a slice");
}

#[test]
fn an_aneuploidy_is_unknown_whatever_golefts_own_column_says() {
    // goleft rounds chrX alone: 45,X is its male, 47,XXY its female.
    assert_eq!(read(&ped("1", "1.01", "0.00", WGS)), "unknown yes");
    assert_eq!(read(&ped("2", "1.98", "0.97", WGS)), "unknown yes");
    // The column is not read at all, not even when it is right or missing.
    assert_eq!(read(&ped("2", "1.00", "1.00", WGS)), "male yes");
    let no_sex = ped("1", "1.00", "1.00", WGS).replace("\tsex\t", "\tother\t");
    assert_eq!(read(&no_sex), "male yes");
}

#[test]
fn a_bam_that_is_no_whole_genome_is_not_assessed() {
    // A slice: too few bins, though its copy numbers read as a man's.
    assert_eq!(read(&ped("1", "1.0", "1.0", "10\t5\t0\t900")), "unknown no");
    // The limit itself: 100,000 covered bins count, 99,999 do not.
    assert_eq!(read(&ped("1", "1.0", "1.0", "0\t0\t0\t100000")), "male yes");
    assert_eq!(
        read(&ped("1", "1.0", "1.0", "0\t0\t0\t99999")),
        "unknown no"
    );
    // Enough bins, but more of them off the median than on it.
    let uneven = "90001\t0\t0\t90000";
    assert_eq!(read(&ped("1", "1.0", "1.0", uneven)), "unknown no");
    let even = "90000\t0\t0\t90000";
    assert_eq!(read(&ped("1", "1.0", "1.0", even)), "male yes");
    // No bin counts at all.
    let bare = "#sample_id\tsex\tCNchrX\tCNchrY\nS\t1\t1.0\t1.0\n";
    assert_eq!(read(bare), "unknown no");
}

#[test]
fn a_missing_copy_number_is_not_assessed() {
    for v in ["-9", "NA", "nan", "inf", ""] {
        assert_eq!(read(&ped("1", "1.0", v, WGS)), "unknown no", "{v:?}");
        assert_eq!(read(&ped("1", v, "1.0", WGS)), "unknown no", "{v:?}");
    }
    let no_y = ped("2", "2.0", "0.0", WGS).replace("CNchrY", "other");
    assert_eq!(read(&no_y), "unknown no");
    // Bare contig names.
    let bare = ped("1", "1.0", "1.0", WGS).replace("CNchr", "CN");
    assert_eq!(read(&bare), "male yes");
}

#[test]
fn one_row_only_and_line_ends_do_not_hide_a_second() {
    let man = ped("1", "1.0", "1.0", WGS);
    assert_eq!(read(&man.replace('\n', "\r\n")), "male yes");
    assert_eq!(read(&format!("{man} \n\n")), "male yes");
    let row = man.lines().nth(1).unwrap();
    let two = format!("{}\r{}\n", man.trim_end(), row.replace("\tS\t", "\t\t"));
    assert_eq!(
        coverage(&two, "f.ped", "S").unwrap_err(),
        "f.ped holds 2 samples (S, ?); this step needs the sex check of S alone: run scripts/16-indexcov.sh S"
    );
    for empty in ["", HEAD] {
        assert_eq!(
            coverage(empty, "f.ped", "S").unwrap_err(),
            "f.ped has no sample row"
        );
    }
}
