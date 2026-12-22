//! `og family check` in a family whose parents are related.
//!
//! somalier does not count a stretch a child of related parents holds
//! twice, so it measures less than the pedigree's relatedness, and a
//! correct family was stopped as a sample swap. Such a pair, and one whose
//! expected value lies beside a limit between two degrees, is judged by its
//! distance from what somalier should measure: a warning when it is near,
//! still a stop when it is far. The numbers are what somalier's own formula
//! gives on simulated genotypes; no real person's data is here.
//!
//! Each case runs `og family` in a child process: this test binary itself,
//! with [`CHILD`] set (see [`child_entry`]).

use std::fs;
use std::process::Command;

const CHILD: &str = "OG_TEST_RV_FAMILY_CHECK_RELATED_CHILD";
const MEMBERS_HEAD: &str = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n";
const PAIRS_HEAD: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n";

/// The parents are first cousins; the grandfather is of the shared line.
/// Grandfather and child: 0.375 in the pedigree, 0.323 for somalier.
const COUSIN_PARENTS: &str = "a\tmale\t\t\t\tyes\tno\n\
b\tfemale\t\t\t\tyes\tno\n\
gf\tmale\ta\tb\t\tyes\tyes\n\
ga\tfemale\ta\tb\t\tyes\tno\n\
gm\tfemale\t\t\t\tyes\tno\n\
gh\tmale\t\t\t\tyes\tno\n\
fa\tmale\tgf\tgm\tmo\tyes\tFAMO\n\
mo\tfemale\tgh\tga\tfa\tyes\tFAMO\n\
kid\tmale\tfa\tmo\t\tyes\tyes\n";

/// One father, two mothers who are sisters: 0.375 for the children.
const THREE_QUARTER: &str = "a\tmale\t\t\t\tyes\tno\n\
b\tfemale\t\t\t\tyes\tno\n\
s1\tfemale\ta\tb\t\tyes\tno\n\
s2\tfemale\ta\tb\t\tyes\tno\n\
dad\tmale\t\t\t\tyes\tno\n\
k1\tmale\tdad\ts1\t\tyes\tyes\n\
k2\tmale\tdad\ts2\t\tyes\tyes\n";

/// The parents are brother and sister. Father and child: 0.75 in the
/// pedigree, 0.571 for somalier.
const SIBLING_PARENTS: &str = "a\tmale\t\t\t\tyes\tno\n\
b\tfemale\t\t\t\tyes\tno\n\
fa\tmale\ta\tb\tmo\tyes\tyes\n\
mo\tfemale\ta\tb\tfa\tyes\tno\n\
kid\tmale\tfa\tmo\t\tyes\tyes\n";

/// Brother and sister married in three generations: somalier should measure
/// so little for the last two that the allowed distance alone reaches 0.
const INBRED_LINE: &str = "a\tmale\t\t\t\tyes\tno\n\
b\tfemale\t\t\t\tyes\tno\n\
c\tmale\ta\tb\t\tyes\tno\n\
d\tfemale\ta\tb\t\tyes\tno\n\
e\tmale\tc\td\t\tyes\tno\n\
f\tfemale\tc\td\t\tyes\tno\n\
g\tmale\te\tf\t\tyes\tno\n\
h\tfemale\te\tf\t\tyes\tno\n\
k1\tmale\tg\th\t\tyes\tyes\n\
k2\tmale\tg\th\t\tyes\tyes\n";

/// Parents not related: grandfather and child, 0.25 both ways.
const OUTBRED: &str = "gf\tmale\t\t\t\tyes\tyes\n\
gm\tfemale\t\t\t\tyes\tno\n\
fa\tmale\tgf\tgm\t\tyes\tno\n\
mo\tfemale\t\t\t\tyes\tno\n\
kid\tmale\tfa\tmo\t\tyes\tyes\n";

/// In the child process only: runs `og family` with the arguments in
/// [`CHILD`] (separated by U+001F) and exits with its code.
#[test]
fn child_entry() {
    let Ok(joined) = std::env::var(CHILD) else {
        return;
    };
    let args: Vec<String> = joined.split('\u{1f}').map(str::to_owned).collect();
    std::process::exit(i32::from(og_steps::family::cli(&args)));
}

/// (exit code, stderr, relationships.tsv) for `pairs`, each
/// (a, b, relatedness, opposite homozygotes of 10,000 sites).
fn check(name: &str, members: &str, pairs: &[(&str, &str, f64, u32)]) -> (i32, String, String) {
    let d = std::env::temp_dir().join(format!("og-family-related-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    let file = |n: &str| d.join(n).to_str().unwrap().to_owned();
    // The father and mother count as sequenced when a pair names them.
    let both = if pairs.iter().any(|p| p.0 == "fa" || p.1 == "fa") {
        "yes"
    } else {
        "no"
    };
    let members = members.replace("FAMO", both);
    fs::write(file("m.tsv"), format!("{MEMBERS_HEAD}{members}")).unwrap();
    let rows: String = pairs
        .iter()
        .map(|(a, b, rel, ibs0)| format!("{a}\t{b}\t{rel:.3}\t{ibs0}\t5000\t10000\n"))
        .collect();
    fs::write(file("p.tsv"), format!("{PAIRS_HEAD}{rows}")).unwrap();
    let args = [
        "check".to_owned(),
        "--members".to_owned(),
        file("m.tsv"),
        "--pairs".to_owned(),
        file("p.tsv"),
        "--out".to_owned(),
        file("rel.tsv"),
    ];
    let res = Command::new(std::env::current_exe().unwrap())
        .args(["child_entry", "--exact", "--nocapture", "--test-threads=1"])
        .env(CHILD, args.join("\u{1f}"))
        .output()
        .unwrap();
    let table = fs::read_to_string(file("rel.tsv")).unwrap_or_default();
    let _ = fs::remove_dir_all(&d);
    (
        res.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&res.stderr).into_owned(),
        table,
    )
}

fn warned(name: &str, members: &str, pair: (&str, &str, f64, u32), text: &str) {
    let (code, err, table) = check(name, members, &[pair]);
    assert_eq!(code, 0, "{name}: {err}");
    assert!(err.contains(text), "{name}: {err}");
    assert!(!err.contains("sample swap"), "{name}: {err}");
    assert!(table.contains("\twarn\t"), "{name}: {table}");
}

fn stopped(name: &str, members: &str, pairs: &[(&str, &str, f64, u32)], text: &str) {
    let (code, err, table) = check(name, members, pairs);
    assert_eq!(code, 1, "{name}: {err}{table}");
    assert!(err.contains(text), "{name}: {err}");
    assert!(err.contains("A sample swap"), "{name}: {err}");
}

#[test]
fn a_grandparent_of_a_child_of_first_cousins_is_a_warning() {
    warned(
        "cousins",
        COUSIN_PARENTS,
        ("gf", "kid", 0.323, 500),
        "WARNING: gf and kid: declared first degree, somalier measures second degree. The parents \
         of kid are related in the pedigree, and that lowers somalier's number (about 0.323 \
         expected, 0.323 measured). This check cannot rule out that a close relative's sample is in \
         this place. Check the samples.\n",
    );
}

#[test]
fn three_quarter_siblings_under_the_limit_are_a_warning() {
    warned(
        "three-quarter",
        THREE_QUARTER,
        ("k1", "k2", 0.340, 400),
        "WARNING: k1 and k2: declared half siblings, somalier measures second degree. The value \
         expected for this pair (0.375) is near the limit between two degrees, so somalier can \
         measure either (0.340 measured). This check cannot rule out that a close relative's sample \
         is in this place. Check the samples.\n",
    );
}

#[test]
fn a_parent_of_a_child_of_full_siblings_is_a_warning() {
    warned(
        "siblings",
        SIBLING_PARENTS,
        ("fa", "kid", 0.571, 0),
        "The parents of kid are related in the pedigree, and that lowers somalier's number (about \
         0.571 expected, 0.571 measured).",
    );
}

/// An unrelated person's sample, and the father's in the child's place.
/// The second measures first degree, the pedigree's own degree, and passed
/// before: somalier should measure 0.323 there, not 0.5.
#[test]
fn a_far_value_in_a_cousin_family_still_stops() {
    let far = |name, rel, ibs0| {
        stopped(
            name,
            COUSIN_PARENTS,
            &[("gf", "kid", rel, ibs0)],
            "gf and kid: declared first degree",
        );
    };
    far("cousin-stranger", 0.004, 1250);
    far("cousin-father", 0.500, 0);
    // One step inside and outside the limit, 0.12 + 0.0625 / 3 from 0.3226.
    warned(
        "cousin-inside",
        COUSIN_PARENTS,
        ("gf", "kid", 0.182, 800),
        "somalier measures second degree",
    );
    far("cousin-outside", 0.181, 800);
}

/// An unrelated person in every kind of pair the limits cannot judge, with
/// what somalier gives them there, and the highest number that still reads
/// as unrelated. Each family here has two sequenced members, no third to help.
#[test]
fn an_unrelated_person_always_stops() {
    for (name, members, a, b, rel) in [
        ("cousins", COUSIN_PARENTS, "gf", "kid", -0.065),
        ("three-quarter", THREE_QUARTER, "k1", "k2", 0.0),
        ("siblings", SIBLING_PARENTS, "fa", "kid", -0.286),
        ("inbred-line", INBRED_LINE, "k1", "k2", -0.6),
    ] {
        for rel in [rel, 0.088] {
            stopped(
                &format!("unrelated-{name}-{rel}"),
                members,
                &[(a, b, rel, 1250)],
                "but somalier measures unrelated",
            );
        }
    }
}

/// The father's own sample again as the child's. Both degrees read "same
/// person", because the pedigree's number is 0.75, and that passed before.
#[test]
fn one_sample_used_twice_in_a_sibling_family_stops() {
    stopped(
        "duplicate",
        SIBLING_PARENTS,
        &[("fa", "kid", 1.0, 0)],
        "fa and kid: declared parent-child, but somalier measures 1.000 (same person), far from \
         the 0.571 this pedigree gives",
    );
}

/// The father's brother in the child's place: near enough to the father in
/// relatedness, but a brother shares no allele at some sites.
/// Two children of full siblings: 0.75 in the pedigree, 0.333 for somalier.
/// Few opposite homozygotes add to the warning and do not replace it.
#[test]
fn few_opposite_homozygotes_do_not_hide_that_the_parents_are_related() {
    let members = SIBLING_PARENTS.replace(
        "fa\tmale\ta\tb\tmo\tyes\tyes",
        "fa\tmale\ta\tb\tmo\tyes\tno",
    ) + "kid2\tmale\tfa\tmo\t\tyes\tyes\n";
    let (code, err, table) = check("few-ibs0", &members, &[("kid", "kid2", 0.333, 80)]);
    assert_eq!(code, 0, "{err}");
    for text in [
        "declared full siblings, somalier measures second degree. The parents of kid and kid2 are \
         related in the pedigree",
        "This check cannot rule out that a close relative's sample is in this place.",
        "Opposite homozygotes are at only 0.8% of sites",
    ] {
        assert!(err.contains(text), "{text}: {err}");
        assert!(table.contains(text), "{text}: {table}");
    }
    assert!(!err.contains("first degree"), "{err}");
}

/// Siblings of parents who are not related keep the text they had.
#[test]
fn few_opposite_homozygotes_in_ordinary_siblings_read_as_before() {
    let members = OUTBRED.replace("gf\tmale\t\t\t\tyes\tyes", "gf\tmale\t\t\t\tyes\tno")
        + "kid2\tmale\tfa\tmo\t\tyes\tyes\n";
    warned(
        "few-ibs0-outbred",
        &members,
        ("kid", "kid2", 0.5, 80),
        "kid and kid2: first degree, but opposite homozygotes at only 0.8% of sites, the pattern \
         of a parent and child, who share an allele at every site (full siblings usually do not). \
         The 1% cut is not validated for siblings across ancestry, marker coverage and related \
         parents: check this pedigree line",
    );
}

/// The limit is 0.0884, and somalier writes three decimals.
#[test]
fn a_value_reads_as_unrelated_up_to_0_088() {
    stopped(
        "reads-unrelated",
        INBRED_LINE,
        &[("k1", "k2", 0.088, 500)],
        "somalier measures unrelated",
    );
    warned(
        "reads-third-degree",
        INBRED_LINE,
        ("k1", "k2", 0.089, 500),
        "somalier measures third degree",
    );
}

#[test]
fn an_uncle_in_the_childs_place_stops() {
    stopped(
        "uncle-sibling-parents",
        SIBLING_PARENTS,
        &[("fa", "kid", 0.498, 310)],
        "opposite homozygotes at 3.1% of sites",
    );
    stopped(
        "uncle-cousin-parents",
        COUSIN_PARENTS,
        &[
            ("gf", "fa", 0.500, 0),
            ("gf", "mo", 0.250, 620),
            ("fa", "mo", 0.125, 930),
            ("gf", "kid", 0.500, 0),
            ("fa", "kid", 0.502, 310),
            ("mo", "kid", 0.126, 930),
        ],
        "kid and mo: declared parent-child (first degree), but somalier measures third degree",
    );
}

/// Half siblings or cousins under a line that says three-quarter siblings.
#[test]
fn three_quarter_siblings_far_under_the_limit_stop() {
    let pair = |rel| [("k1", "k2", rel, 700)];
    let text = "k1 and k2: declared half siblings (first degree), but somalier measures";
    stopped("three-quarter-half", THREE_QUARTER, &pair(0.250), text);
    stopped("three-quarter-cousin", THREE_QUARTER, &pair(0.125), text);
}

/// A family with no related parents keeps the limits it had.
#[test]
fn a_family_without_related_parents_is_judged_as_before() {
    stopped(
        "outbred-low",
        OUTBRED,
        &[("gf", "kid", 0.176, 800)],
        "gf and kid: declared second degree (second degree), but somalier measures third degree",
    );
    let (code, err, table) = check("outbred-ok", OUTBRED, &[("gf", "kid", 0.353, 500)]);
    assert_eq!((code, err.as_str()), (0, ""), "{table}");
    assert!(
        table.contains("\tok\tsecond degree, as declared\n"),
        "{table}"
    );
}
