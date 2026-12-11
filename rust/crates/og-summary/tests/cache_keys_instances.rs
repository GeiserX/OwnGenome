//! The recorded instances of the cache-keys family (docs/design/cache-keys.md,
//! "Recorded instances"): an output of an earlier run or of older code is
//! read as current. Each test is named after its instance. It puts the old
//! output in a sample folder the way a run before the fix left it, with no
//! receipt, and checks that the summary does not show its value as a result.
//! Each producer here changed what it writes, so its `CACHE_RECIPE` starts at
//! 2, and a file with no receipt is older code's. The co-gene instance needs
//! no new number: its outside call was made from another alignment.
//!
//! Each instance has a control: the same kind of file, sealed by its step at
//! its current number from the sample's current alignment, still shows. The
//! controls pass on main. The instance tests fail on main, where readers take
//! any file that is there, and pass once the reader goes through og cache's
//! `require` (rollout `-7-rust-readers`).

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::*;
use og_cache::{Action, Kind, Sealed};
use pycompat::json::{Dump, Value, dumps};

/// The sample's alignment as the run knows it now.
const BAM: &str = "aligned/S_sorted.bam";

/// One recorded instance.
struct Instance {
    /// The instance's name, as recorded.
    name: &'static str,
    /// The step that writes the old file, and its number now.
    producer: (&'static str, &'static str),
    /// The folder the instance needs, around its old file.
    folder: fn(&Sample),
    /// The old file, relative to the sample folder.
    file: &'static str,
    /// Whether the summary shows the old file's value as a result.
    shows: fn(&Value) -> bool,
}

fn text(v: &Value) -> String {
    dumps(v, &Dump::default()).unwrap()
}

/// Every object anywhere in `v` whose `key` is the string `val`.
fn objects<'a>(v: &'a Value, key: &str, val: &str, out: &mut Vec<&'a Value>) {
    match v {
        Value::Object(m) => {
            if matches!(m.get(key), Some(Value::Str(s)) if s == val) {
                out.push(v);
            }
            m.values().for_each(|x| objects(x, key, val, out));
        }
        Value::Array(a) => a.iter().for_each(|x| objects(x, key, val, out)),
        _ => {}
    }
}

fn any_object(v: &Value, key: &str, val: &str, test: impl Fn(&str) -> bool) -> bool {
    let mut found = Vec::new();
    objects(v, key, val, &mut found);
    found.into_iter().any(|o| test(&text(o)))
}

/// Seals `file` as `step`'s output at `recipe`, made from the alignment at
/// `bam` (a path in the folder).
fn seal(d: &Sample, (step, recipe): (&str, &str), file: &str, bam: &str) {
    let sealed = Action::new(step, recipe)
        .input(Kind::Input, "alignment", None, Some(&d.path(bam)), false)
        .output("out", &d.path(file))
        .seal(false);
    assert_eq!(sealed, Ok(Sealed::Sealed), "sealing {file} as step {step}");
}

/// The instance: the old file has no receipt, so it must not show.
fn instance(i: &Instance) {
    let d = Sample::new(&format!("instance-{}", i.name), "S");
    d.put(BAM, "bam B");
    (i.folder)(&d);
    assert!(
        d.path(i.file).is_file(),
        "{}: the folder lacks {}",
        i.name,
        i.file
    );
    let summary = d.collect();
    assert!(
        !(i.shows)(&summary),
        "{}: {} from before step {}'s fix, with no receipt, is shown as a result",
        i.name,
        i.file,
        i.producer.0
    );
}

/// The control: the same file, sealed at the step's current number from the
/// current alignment, shows.
fn control(i: &Instance) {
    let d = Sample::new(&format!("control-{}", i.name), "S");
    d.put(BAM, "bam B");
    (i.folder)(&d);
    seal(&d, i.producer, i.file, BAM);
    assert!(
        (i.shows)(&d.collect()),
        "{}: a current {} must still show",
        i.name,
        i.file
    );
}

// --- step 27 table without Call_source ---------------------------------------------

const STEP27: Instance = Instance {
    name: "step27-call-source",
    producer: ("27", "2"),
    folder: |d| {
        put_bash(d);
        d.put(
            CPIC,
            "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*2/*17\tIntermediate Metabolizer\tnon-normal\n",
        );
    },
    file: CPIC,
    shows: |v| text(v).contains("*2/*17"),
};

#[test]
fn instance_step27_table_without_call_source() {
    instance(&STEP27);
}

#[test]
fn control_step27_table() {
    control(&STEP27);
}

// --- prs-required-loci ---------------------------------------------------------------

const PRS_LOCI: Instance = Instance {
    name: "prs-required-loci",
    producer: ("25", "2"),
    folder: |d| {
        put_bash(d);
        d.put(
            PRS,
            "Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tPercentile\tAncestry_Group\tEffect\n\
             Alzheimer disease\tPGS000334\t1.84\t20\t22\t98.61\tEUR\thigher\n",
        );
    },
    file: PRS,
    shows: |v| any_object(v, "pgs_id", "PGS000334", |o| o.contains("98.61")),
};

#[test]
fn instance_prs_required_loci() {
    instance(&PRS_LOCI);
}

#[test]
fn control_prs_required_loci() {
    control(&PRS_LOCI);
}

// --- kidd-phase ------------------------------------------------------------------------

const KIDD: Instance = Instance {
    name: "kidd-phase",
    producer: ("41", "2"),
    folder: |d| {
        put_bash(d);
        d.put(
            BLOODTYPE,
            "system\tphenotype\tgenotype\tconfidence\tnote\n\
             ABO\tA1\tA1/O.01\thigh\t\n\
             Kidd\tJk(a+b-)\tJK*01/JK*01\thigh\t\n",
        );
    },
    file: BLOODTYPE,
    shows: |v| any_object(v, "system", "Kidd", |o| o.contains("Jk(a+b-)")),
};

#[test]
fn instance_kidd_phase() {
    instance(&KIDD);
}

#[test]
fn control_kidd_phase() {
    control(&KIDD);
}

// --- str-pabpn1 ------------------------------------------------------------------------

const PABPN1: Instance = Instance {
    name: "str-pabpn1",
    producer: ("09b", "2"),
    folder: |d| {
        let rec = |status: &str| {
            format!(
                "{VCF}chr14\t23321472\t.\tG\t<STR9>\t.\tPASS\tEND=23321490;REPID=PABPN1;VARID=PABPN1{status}\tGT:REPCN\t1/1:9/9\n"
            )
        };
        d.put(STR, rec(""));
        d.old(STR);
        d.put(STRANGER, rec(";STR_STATUS=normal"));
    },
    file: STRANGER,
    shows: |v| any_object(v, "locus", "PABPN1", |o| o.contains("\"normal\"")),
};

#[test]
fn instance_str_pabpn1() {
    instance(&PABPN1);
}

#[test]
fn control_str_pabpn1() {
    control(&PABPN1);
}

// --- RFC1 motif verdict from discarded low-MAPQ anchors -------------------------------

const RFC1_ANCHOR: Instance = Instance {
    name: "rfc1-anchor",
    producer: ("09b", "2"),
    folder: |d| {
        put_repeat_sizing(d);
        d.put(
            RFC1,
            "locus\tchrom\tstart\tend\trepeat_reads\tdominant_motif\tdominant_class\tdominant_share\tmotif_shares\tverdict\tnote\n\
             RFC1\tchr4\t39348425\t39348479\t6\tAAGGG\tpathogenic\t1.0\tAAGGG=1.0\tpathogenic_motif\tmotif AAGGG (pathogenic) in 6 of 6 repeat reads\n",
        );
    },
    file: RFC1,
    shows: |v| text(v).contains("\"pathogenic_motif\""),
};

#[test]
fn instance_rfc1_anchor_verdict_on_rebuild() {
    instance(&RFC1_ANCHOR);
}

#[test]
fn control_rfc1_anchor_verdict() {
    control(&RFC1_ANCHOR);
}

// --- Y haplogroup kept after a sample stops being male --------------------------------

const Y_HAPLOGROUP: Instance = Instance {
    name: "y-haplogroup",
    producer: ("37", "2"),
    folder: |d| {
        put_bash(d);
        put_lineage(d);
        d.put(
            "y_haplogroup/S_y_haplogroup.txt",
            "Sample_name\tHg\tHg_marker\tTotal_reads\tValid_markers\tQC-score\tQC-1\tQC-2\tQC-3\n\
             S_sorted\tR-Z2103\tZ2103\t100\t42\t0.97\t1\t1\t0.97\n",
        );
    },
    file: "y_haplogroup/S_y_haplogroup.txt",
    shows: |v| text(v).contains("R-Z2103"),
};

#[test]
fn instance_y_haplogroup_stale_outputs() {
    instance(&Y_HAPLOGROUP);
}

#[test]
fn control_y_haplogroup() {
    control(&Y_HAPLOGROUP);
}

// --- Y tree with duplicate R/R2 votes --------------------------------------------------

const Y_TREE: Instance = Instance {
    name: "ytree-duplicate-votes",
    producer: ("37", "2"),
    folder: |d| {
        put_bash(d);
        put_lineage(d);
        d.put(
            "y_haplogroup/S_y_tree.txt",
            "Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\tAncestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\n\
             S\tR2-M124\t9\t40\t2\t310\t.\t4210\t10\tYFull YTree 14.06.0\tYleaf 4.1.6 tables\t.\n",
        );
    },
    file: "y_haplogroup/S_y_tree.txt",
    shows: |v| text(v).contains("R2-M124"),
};

#[test]
fn instance_ytree_legacy_votes() {
    instance(&Y_TREE);
}

#[test]
fn control_ytree() {
    control(&Y_TREE);
}

// --- paralogs-bedcov: an HBB interval whose depth counted CIGAR deletions -------------
// The old depth policy decides the HBB call either way; the summary lists an
// interval only when it changed, so the old table's row here is a deletion.

const BEDCOV: Instance = Instance {
    name: "paralogs-bedcov",
    producer: ("35", "2"),
    folder: |d| {
        put_bash(d);
        d.put(
            INTERVALS,
            format!(
                "{IV_COLS}HBB_whole\tHBB whole-gene deletion\tchr11\t5225461\t5229395\tcalled\t1\t2\tdeletion\t1.02\t.\n"
            ),
        );
    },
    file: INTERVALS,
    shows: |v| text(v).contains("HBB whole-gene deletion"),
};

#[test]
fn instance_paralogs_bedcov_legacy_tables() {
    instance(&BEDCOV);
}

#[test]
fn control_paralogs_bedcov() {
    control(&BEDCOV);
}

// --- PGx Reference call before the mito indel hold -------------------------------------
// Step 07 made the Reference call; the summary shows it through step 27's
// table. Step 27 refusing step 07's old report is tested in -5-prerequisites;
// here the table made from it before receipts must not show.

const MITO_PGX: Instance = Instance {
    name: "mito-pgx-reference",
    producer: ("27", "2"),
    folder: |d| {
        put_bash(d);
        d.put(
            CPIC,
            "Gene\tDiplotype\tPhenotype\tStatus\nMT-RNR1\tReference\tNormal Risk\tnormal\n",
        );
    },
    file: CPIC,
    shows: |v| any_object(v, "gene", "MT-RNR1", |o| o.contains("Reference")),
};

#[test]
fn instance_mito_rebuilt_report() {
    instance(&MITO_PGX);
}

#[test]
fn control_mito_report() {
    control(&MITO_PGX);
}

// --- co-gene: an outside call made from another alignment ------------------------------

const COGENE: Instance = Instance {
    name: "pgx-cogene",
    producer: ("36", "1"),
    folder: |d| {
        put_bash(d);
        d.put(
            CONSENSUS,
            "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t*2/*41\tyes\tagreed\tCyrius,PyPGx\n",
        );
    },
    file: CONSENSUS,
    shows: |v| text(v).contains("*2/*41"),
};

/// The outside call is sealed from alignment A; the sample's alignment is now B.
#[test]
fn instance_pgx_cogene_stale_outside_call() {
    let i = &COGENE;
    let d = Sample::new("instance-pgx-cogene", "S");
    d.put(BAM, "bam A");
    (i.folder)(&d);
    seal(&d, i.producer, i.file, BAM);
    d.put(BAM, "bam B");
    assert!(
        !(i.shows)(&d.collect()),
        "pgx-cogene: step 36's outside call from another alignment is shown as a result"
    );
}

#[test]
fn control_pgx_cogene() {
    control(&COGENE);
}
