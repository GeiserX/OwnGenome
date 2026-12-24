//! `og str catalog` on the two STRchive files `versions.env` pins, and
//! Stranger on the catalog it builds: what the old
//! `tests/test_str_catalog.py` checked, by meaning, in cargo test.
//!
//! 1. The files: downloaded once into a cache folder (`STRCHIVE_DIR`, else
//!    `<tmp>/pgp-strchive-<version>`) and checked against their sha256; a
//!    copy with one byte flipped fails that check.
//! 2. The converter: one entry per STRchive ExpansionHunter locus (82), no
//!    name twice, every ExpansionHunter LocusId traced to one entry by its
//!    STRchive id; the report's key loci keep their names; the thresholds
//!    of HTT and FMR1; the motif loci; the loci without thresholds
//!    and why; and a planted ExpansionHunter locus with no STRchive record
//!    stops it (exit 2, nothing written).
//! 3. Stranger (`STRANGER_IMAGE`, through docker) on the catalog: HTT 26,
//!    27 and 36 give normal, pre_mutation and full_mutation; SAMD12 and
//!    MUC1 no status; control: Stranger's bundled
//!    GRCh38 catalog does not call HTT 27 pre_mutation.
//! 4. The repeats STRchive leaves out (`assets/str_extra_loci.json`,
//!    `--extra`): merged after STRchive's 82 entries, copied as they are,
//!    with ranges rows and no Stranger thresholds; each region is, in
//!    GRCh38 (NCBI's GRCh38.p14 sequence), a whole run of its motif that
//!    the bases beside it do not continue; controls: an extra catalog
//!    without UGT1A1 is caught, four planted bad entries each stop the
//!    converter, and a region shifted by one base fails the sequence check.
//! 5. The regions that the converter corrects: each one is a whole repeat in
//!    GRCh38 and STRchive's own is not; a release that corrects them itself
//!    is not corrected twice; and only four graded repeats, each with its
//!    reason, have a region of broken units. These run offline,
//!    on the checked-in files.
//!
//! The tests download (GitHub and NCBI) and run docker, so they run where
//! `CI` is set (every CI job) or with `OG_NET_TESTS=1`; elsewhere each says
//! it skipped. In CI a failed download or a missing docker fails the test.
//! What `og str motif` counts on the catalog's motifs is `tests/parity.rs`
//! of og-bam and the e2e case `str-catalog-1-strchive`.

use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

use indexmap::IndexMap;
use og_filters::repeat_regions::{FIXES, Fix};
use og_setup::strchive::motifs_of;
use pycompat::json::{self, Dump, Value};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// Whether the tests that download and run docker run here.
fn online(test: &str) -> bool {
    let on = std::env::var_os("CI").is_some_and(|v| !v.is_empty())
        || std::env::var("OG_NET_TESTS").as_deref() == Ok("1");
    if !on {
        eprintln!(
            "skip: {test} downloads STRchive and runs docker; set OG_NET_TESTS=1 (CI always runs it)"
        );
    }
    on
}

/// A value of versions.env.
fn env(name: &str) -> String {
    let text = std::fs::read_to_string(repo().join("versions.env")).unwrap();
    let prefix = format!("{name}=");
    let line = text
        .lines()
        .find(|l| l.starts_with(&prefix))
        .unwrap_or_else(|| panic!("no {name} line in versions.env"));
    let v = line[prefix.len()..].split('#').next().unwrap().trim();
    v.trim_matches('"').to_owned()
}

fn sha256(path: &Path) -> String {
    for (cmd, args) in [("sha256sum", &[][..]), ("shasum", &["-a", "256"][..])] {
        if let Ok(o) = Command::new(cmd).args(args).arg(path).output()
            && o.status.success()
        {
            let out = String::from_utf8(o.stdout).unwrap();
            return out.split_whitespace().next().unwrap_or_default().to_owned();
        }
    }
    panic!("neither sha256sum nor shasum could hash {}", path.display());
}

/// GET `url` into `dest` with curl, five tries with backoff.
fn download(url: &str, dest: &Path) -> Result<(), String> {
    let o = Command::new("curl")
        .args([
            "-fsSL",
            "--retry",
            "5",
            "--retry-all-errors",
            "--retry-delay",
            "10",
            "--connect-timeout",
            "30",
            "--max-time",
            "120",
            "-o",
        ])
        .arg(dest)
        .arg(url)
        .output()
        .map_err(|e| format!("curl: {e}"))?;
    if o.status.success() {
        Ok(())
    } else {
        Err(format!(
            "curl {url} failed after 5 retries (upstream outage or network error): {}",
            String::from_utf8_lossy(&o.stderr)
        ))
    }
}

/// Decompresses `gz` into `dest` when the pinned parity fixture is checked in.
fn unpack_fixture(gz: &Path, dest: &Path) -> Result<(), String> {
    let out = std::fs::File::create(dest).map_err(|e| format!("create {}: {e}", dest.display()))?;
    let status = Command::new("gzip")
        .args(["-dc"])
        .arg(gz)
        .stdout(out)
        .status()
        .map_err(|e| format!("gzip -dc {}: {e}", gz.display()))?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("gzip -dc {} exited {status}", gz.display()))
    }
}

struct Files {
    release: String,
    eh: String,
    loci: String,
}

/// The release and the two pinned files, downloaded once and checked.
fn files() -> &'static Files {
    static FILES: OnceLock<Files> = OnceLock::new();
    FILES.get_or_init(|| {
        let rel = env("STRCHIVE_VERSION");
        let dir = std::env::var_os("STRCHIVE_DIR").map_or_else(
            || std::env::temp_dir().join(format!("pgp-strchive-{rel}")),
            PathBuf::from,
        );
        std::fs::create_dir_all(&dir).unwrap();
        let mut out = Vec::new();
        for (name, var) in [
            (
                format!("STRchive-disease-loci-{rel}.hg38.expansionhunter.json"),
                "STRCHIVE_EH_SHA256",
            ),
            (format!("STRchive-loci-{rel}.json"), "STRCHIVE_LOCI_SHA256"),
        ] {
            let path = dir.join(&name);
            if !(path.exists() && sha256(&path) == env(var)) {
                let part = dir.join(format!("{name}.part.{}.tmp", std::process::id()));
                let fixture = repo()
                    .join("tests/parity/inputs/str-catalog")
                    .join(format!("{name}.gz"));
                if fixture.is_file() {
                    unpack_fixture(&fixture, &part).unwrap();
                } else {
                    let url = format!(
                        "https://github.com/dashnowlab/STRchive/releases/download/{rel}/{name}"
                    );
                    download(&url, &part).unwrap();
                }
                std::fs::rename(&part, &path).unwrap();
            }
            assert_eq!(
                sha256(&path),
                env(var),
                "{name} does not have the sha256 {var} pins"
            );
            out.push(path.to_string_lossy().into_owned());
        }
        Files {
            release: rel,
            eh: out[0].clone(),
            loci: out[1].clone(),
        }
    })
}

/// A scratch folder of its own for one test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = std::env::temp_dir().join(format!("og-strchive-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn load(path: &str) -> Value {
    json::loads(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn dump(path: &str, v: &Value) {
    std::fs::write(path, json::dumps(v, &Dump::default()).unwrap()).unwrap();
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        other => panic!("not a list: {other:?}"),
    }
}

fn obj(v: &Value) -> &IndexMap<String, Value> {
    match v {
        Value::Object(o) => o,
        other => panic!("not an object: {other:?}"),
    }
}

fn s(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        other => panic!("not text: {other:?}"),
    }
}

fn strs(v: Option<&Value>) -> Option<Vec<&str>> {
    v.map(|v| list(v).iter().map(s).collect())
}

fn int(v: Option<&Value>) -> Option<i128> {
    match v {
        Some(Value::Int(i)) => Some(*i),
        _ => None,
    }
}

/// `og str catalog ARGS` on the pinned files: the exit code.
fn catalog(extra_args: &[&str]) -> u8 {
    let f = files();
    let mut args: Vec<String> = ["--eh", &f.eh, "--loci", &f.loci, "--release", &f.release]
        .iter()
        .map(|a| (*a).to_owned())
        .collect();
    args.extend(extra_args.iter().map(|a| (*a).to_owned()));
    og_setup::strchive::cli(&args)
}

#[test]
fn a_flipped_byte_fails_the_checksum() {
    if !online("a_flipped_byte_fails_the_checksum") {
        return;
    }
    let w = Scratch::new("flip");
    let mut data = std::fs::read(&files().eh).unwrap();
    let mid = data.len() / 2;
    data[mid] ^= 1;
    let bad = w.0.join("flipped.json");
    std::fs::write(&bad, data).unwrap();
    assert_ne!(
        sha256(&bad),
        env("STRCHIVE_EH_SHA256"),
        "control: a copy with one byte flipped fails the sha256 check"
    );
}

#[test]
fn the_converter_on_the_pinned_files() {
    if !online("the_converter_on_the_pinned_files") {
        return;
    }
    let w = Scratch::new("convert");
    let (out, rng) = (w.path("catalog.json"), w.path("str_ranges.tsv"));
    assert_eq!(
        catalog(&["--out", &out, "--ranges", &rng]),
        0,
        "the converter runs on the pinned files"
    );
    let src_v = load(&files().eh);
    let src = list(&src_v);
    let cat_v = load(&out);
    let cat: Vec<&IndexMap<String, Value>> = list(&cat_v).iter().map(obj).collect();
    assert_eq!(
        src.len(),
        82,
        "STRchive's ExpansionHunter catalog has 82 loci"
    );
    assert_eq!(
        cat.len(),
        src.len(),
        "the catalog has one entry per ExpansionHunter locus"
    );

    let mut by_src: HashMap<&str, Vec<&str>> = HashMap::new();
    for e in &cat {
        by_src
            .entry(s(&e["SourceId"]))
            .or_default()
            .push(s(&e["LocusId"]));
    }
    let src_ids: BTreeSet<&str> = src.iter().map(|x| s(&obj(x)["LocusId"])).collect();
    assert!(
        by_src.keys().copied().collect::<BTreeSet<_>>() == src_ids
            && by_src.values().all(|v| v.len() == 1),
        "every ExpansionHunter LocusId has exactly one entry: {:?}",
        by_src
            .iter()
            .filter(|(_, v)| v.len() != 1)
            .collect::<Vec<_>>()
    );
    let names: Vec<&str> = cat
        .iter()
        .flat_map(|e| match e.get("VariantId") {
            Some(Value::Array(a)) => a.iter().map(s).collect(),
            _ => vec![s(&e["LocusId"])],
        })
        .collect();
    let unique: BTreeSet<&str> = names.iter().copied().collect();
    assert_eq!(unique.len(), names.len(), "no variant name twice");

    let by: HashMap<&str, &IndexMap<String, Value>> =
        cat.iter().map(|e| (s(&e["LocusId"]), *e)).collect();
    for k in ["HTT", "FMR1", "C9ORF72", "ATXN1", "DMPK", "RFC1"] {
        assert!(
            by.contains_key(k),
            "the report's key loci and RFC1 keep their names: {k}"
        );
    }
    for k in ["EIEE1_ARX", "PRTS_ARX", "HFG_HOXA13-I"] {
        assert!(
            by.contains_key(k),
            "one gene with two loci keeps STRchive's ids: {k}"
        );
    }
    let htt = by["HTT"];
    assert_eq!(
        (
            int(htt.get("NormalMax")),
            int(htt.get("PathologicMin")),
            strs(htt.get("VariantId"))
        ),
        (Some(26), Some(36), Some(vec!["HTT", "HTT_CCG"])),
        "HTT: normal to 26, pathogenic from 36 (STRchive), the CAG repeat is REPID HTT"
    );
    let fmr1 = by["FMR1"];
    assert_eq!(
        (int(fmr1.get("NormalMax")), int(fmr1.get("PathologicMin"))),
        (Some(44), Some(201)),
        "FMR1: normal to 44, pathogenic from 201"
    );
    let s12 = by["SAMD12"];
    assert_eq!(
        (
            int(s12.get("NormalMax")),
            int(s12.get("PathologicMin")),
            strs(s12.get("BenignMotifs")),
            strs(s12.get("PathogenicMotifs")),
            strs(s12.get("VariantId")),
        ),
        (
            None,
            None,
            Some(vec!["TAAAA"]),
            Some(vec!["TGAAA"]),
            Some(vec!["SAMD12_TAAAA", "SAMD12"])
        ),
        "SAMD12 keeps its motif definitions and variant IDs without size thresholds"
    );
    let rfc1 = by["RFC1"];
    assert_eq!(
        (
            strs(rfc1.get("BenignMotifs")),
            strs(rfc1.get("PathogenicMotifs"))
        ),
        (
            Some(vec!["AAAAG", "AAAGG"]),
            Some(vec!["AAGGG", "ACAGG", "CAGGG"])
        ),
        "RFC1: AAAGG is counted benign, CAGGG pathogenic"
    );
    let motif_loci: BTreeSet<&str> = cat
        .iter()
        .filter(|e| e.contains_key("PathogenicMotifs"))
        .map(|e| s(&e["LocusId"]))
        .collect();
    for k in [
        "RFC1", "SAMD12", "STARD7", "YEATS2", "MARCHF6", "RAPGEF2", "TNRC6A", "RAI1", "BEAN1",
        "DAB1",
    ] {
        assert!(
            motif_loci.contains(k),
            "motif loci: RFC1, the FAME loci, SCA31 and SCA37: {k}"
        );
    }
    let none: BTreeSet<&str> = cat
        .iter()
        .filter(|e| e.contains_key("NoThresholds"))
        .map(|e| s(&e["LocusId"]))
        .collect();
    assert_eq!(
        none.iter().copied().collect::<Vec<_>>(),
        [
            "BEAN1", "CEL", "DIP2B", "DMD", "GOLGA8A", "MARCHF6", "MIR7-2", "MUC1", "NIPA1",
            "PLIN4", "POLG", "RAI1", "RAPGEF2", "SAMD12", "STARD7", "TAF1", "TNRC6A", "TYMS",
            "VWA1", "YEATS2",
        ],
        "no thresholds: unsupported associations, four large reference repeats, missing bounds, and one contraction"
    );
    for (id, evidence) in [
        ("DMD", "Refuted"),
        ("DIP2B", "Disputed"),
        ("NIPA1", "Disputed"),
        ("GOLGA8A", "Provisional"),
    ] {
        assert_eq!(
            by[id].get("Evidence"),
            Some(&Value::Array(vec![Value::Str(evidence.into())]))
        );
        assert!(by[id].contains_key("AssociationType"));
    }
    // A Limited or Provisional link keeps its thresholds and names its tier;
    // a stronger one carries no Evidence field.
    for (id, evidence) in [
        ("ZIC3", "Limited"),
        ("TBX1", "Limited"),
        ("CSNK1E", "Limited"),
        ("EP400", "Provisional"),
    ] {
        assert_eq!(
            by[id].get("Evidence"),
            Some(&Value::Array(vec![Value::Str(evidence.into())])),
            "{id}"
        );
        assert!(by[id].contains_key("PathologicMin"), "{id}");
        assert!(!by[id].contains_key("NoThresholds"), "{id}");
    }
    for id in ["HTT", "PRNP", "ABCD3"] {
        assert!(!by[id].contains_key("Evidence"), "{id}");
    }
    assert!(
        none.iter()
            .all(|k| !by[k].contains_key("NormalMax") && !by[k].contains_key("PathologicMin")),
        "a locus without thresholds has no NormalMax, so Stranger gives it no status"
    );
    let taf1 = by["TAF1"];
    assert!(s(&taf1["NoThresholds"]).contains("outside the disease-associated TAF1 SVA"));
    assert_eq!(s(&taf1["ReferenceRegion"]), "chrX:71453054-71453131");
    assert!(!taf1.contains_key("Disease"));
    assert!(
        cat.iter()
            .filter(|e| e.contains_key("NormalMax"))
            .all(|e| int(e.get("NormalMax")) < int(e.get("PathologicMin"))),
        "every threshold pair is normal below pathogenic"
    );
    assert_eq!(
        htt.get("SourceDisplay").map(s),
        Some(format!("STRchive-{}", files().release).as_str()),
        "the release is in SourceDisplay"
    );

    // Control: a planted ExpansionHunter locus with no STRchive record.
    let mut planted = src.to_vec();
    planted.push(json::loads(r#"{"LocusId": "PLANTED_GENE", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:1000-1030", "VariantType": "Repeat"}"#).unwrap());
    let eh = w.path("planted_eh.json");
    dump(&eh, &Value::Array(planted));
    let (o2, r2) = (w.path("out.json"), w.path("ranges.tsv"));
    let f = files();
    let rc = og_setup::strchive::cli(
        &[
            "--eh",
            &eh,
            "--loci",
            &f.loci,
            "--release",
            &f.release,
            "--out",
            &o2,
            "--ranges",
            &r2,
        ]
        .map(str::to_owned),
    );
    assert!(
        rc == 2 && !Path::new(&o2).exists() && !Path::new(&r2).exists(),
        "control: a planted ExpansionHunter locus with no STRchive record stops the converter (exit 2, no catalog \
         and no ranges table): exit {rc}"
    );
}

// --- The corrected regions ----------------------------------------------------------------

/// GRCh38 at each corrected repeat: the locus, the region and its bases.
const GRCH38: &str = include_str!("../../../../tests/fixtures/strchive-counts/grch38.tsv");

/// `chr1:10-20` as its contig, start and end.
fn span(region: &str) -> (&str, usize, usize) {
    let (chrom, at) = region.split_once(':').unwrap();
    let (start, end) = at.split_once('-').unwrap();
    (chrom, start.parse().unwrap(), end.parse().unwrap())
}

/// Whether the region holds whole units, starts and ends with one, and at
/// least four of five of them are the unit (`N` is any base).
fn whole_repeat(seq: &str, at: (&str, usize, usize), region: &str, unit: &str) -> bool {
    let (chrom, start, end) = span(region);
    assert!(chrom == at.0 && at.1 <= start && end <= at.2, "{region}");
    let bases = &seq.as_bytes()[start - at.1..end - at.1];
    let is = |c: &[u8]| {
        c.iter()
            .zip(unit.bytes())
            .all(|(b, u)| u == b'N' || *b == u)
    };
    let units: Vec<&[u8]> = bases.chunks(unit.len()).collect();
    bases.len().is_multiple_of(unit.len())
        && is(units[0])
        && is(units[units.len() - 1])
        && units.iter().filter(|c| is(c)).count() * 5 >= units.len() * 4
}

#[test]
fn every_corrected_region_is_a_whole_repeat_in_grch38() {
    let rows: Vec<Vec<&str>> = GRCH38
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), FIXES.len());
    for fix in &FIXES {
        let row = rows.iter().find(|r| r[0] == fix.locus).unwrap();
        let sound = |(regions, structure): (&[&str], &str)| {
            let unit = motifs_of(structure)[fix.graded];
            whole_repeat(row[2], span(row[1]), regions[fix.graded], unit)
        };
        assert!(sound(fix.to), "{}: the corrected region", fix.locus);
        // Control: the region that STRchive gives fails the same check.
        assert!(!sound(fix.from), "{}: STRchive's region", fix.locus);
    }
}

/// The catalog that the converter makes of `eh`, by locus name.
fn converted(w: &Scratch, eh: &[Value]) -> IndexMap<String, IndexMap<String, Value>> {
    let (path, out) = (w.path("eh.json"), w.path("out.json"));
    dump(&path, &Value::Array(eh.to_vec()));
    let f = files();
    let args = ["--eh", &path, "--loci", &f.loci, "--release", "t", "--out"];
    let mut args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    args.push(out.clone());
    assert_eq!(og_setup::strchive::cli(&args), 0);
    list(&load(&out))
        .iter()
        .map(|e| (s(&obj(e)["LocusId"]).to_owned(), obj(e).clone()))
        .collect()
}

fn regions(e: &IndexMap<String, Value>) -> Vec<&str> {
    match &e["ReferenceRegion"] {
        Value::Array(a) => a.iter().map(s).collect(),
        one => vec![s(one)],
    }
}

/// STRchive's entries, with each wrong region replaced by what `with` gives.
fn release(eh: &[Value], with: impl Fn(&Fix) -> (Vec<String>, String)) -> Vec<Value> {
    eh.iter()
        .map(|e| {
            let mut e = obj(e).clone();
            if let Some(fix) = FIXES.iter().find(|f| f.id == s(&e["LocusId"])) {
                let (to, structure) = with(fix);
                let mut to: Vec<Value> = to.into_iter().map(Value::Str).collect();
                let to = if to.len() == 1 {
                    to.remove(0)
                } else {
                    Value::Array(to)
                };
                e.insert("ReferenceRegion".into(), to);
                e.insert("LocusStructure".into(), Value::Str(structure));
            }
            Value::Object(e)
        })
        .collect()
}

#[test]
fn the_converter_corrects_each_wrong_region_once() {
    let w = Scratch::new("regions");
    let eh = load(&files().eh);
    let eh = list(&eh);
    for fix in &FIXES {
        let e = obj(eh
            .iter()
            .find(|e| s(&obj(e)["LocusId"]) == fix.id)
            .unwrap_or_else(|| panic!("{} left the release", fix.id)));
        let (at, structure) = (regions(e), s(&e["LocusStructure"]));
        // Red when a new release changes the region: check it, then change or
        // drop the row.
        assert!(
            fix.applies(&at, structure) || fix.done(&at, structure),
            "{}: STRchive gives a new region, {at:?} {structure}",
            fix.id
        );
    }
    let cat = converted(&w, eh);
    let (mut corrected, mut broken) = (0, Vec::new());
    for (locus, e) in &cat {
        let source = e.get("RegionSource").map(s);
        if let Some(fix) = FIXES.iter().find(|f| f.locus == locus) {
            assert_eq!((&regions(e)[..], s(&e["LocusStructure"])), fix.to);
            assert_eq!(source, Some(fix.source));
            corrected += 1;
        } else {
            assert_eq!(source, None, "{locus}");
        }
        // So that a new release cannot bring the fault back at another locus.
        if e.contains_key("PathologicMin") {
            let graded = strs(e.get("VariantId"))
                .and_then(|ids| ids.iter().position(|id| id == locus))
                .unwrap_or(0);
            let (region, unit) = (
                regions(e)[graded],
                motifs_of(s(&e["LocusStructure"]))[graded],
            );
            let (_, start, end) = span(region);
            if !(end - start).is_multiple_of(unit.len()) {
                broken.push(locus.as_str());
            }
        }
    }
    assert_eq!(corrected, FIXES.len());
    broken.sort_unstable();
    // No published region of whole units fits the thresholds of these four:
    // GRCh38 lacks the disease motif at DAB1 and RFC1, the published sizes of
    // TBC1D7 count its whole mixed tract, and EIF4A3's unit varies in length.
    assert_eq!(broken, ["DAB1", "EIF4A3", "RFC1", "TBC1D7"]);

    // A release that corrects them itself is not corrected a second time.
    let owned = |v: &[&str]| v.iter().map(|r| (*r).to_owned()).collect::<Vec<_>>();
    let fixed = release(eh, |f| (owned(f.to.0), f.to.1.to_owned()));
    assert!(converted(&w, &fixed) == cat, "corrected twice");

    // One that gives another region keeps it, and nobody vouches for it.
    let other = |f: &Fix| {
        let (chrom, start, end) = span(f.to.0[0]);
        let mut at = owned(f.to.0);
        at[0] = format!("{chrom}:{start}-{}", end + 100);
        (at, f.to.1.to_owned())
    };
    let cat = converted(&w, &release(eh, other));
    for fix in &FIXES {
        let e = &cat[fix.locus];
        assert_eq!(owned(&regions(e)), other(fix).0, "{}", fix.locus);
        assert!(!e.contains_key("RegionSource"), "{}", fix.locus);
    }
}

#[test]
fn fmr1_and_c9orf72_take_the_corrected_region_and_the_off_target_regions() {
    let w = Scratch::new("both");
    let eh = load(&files().eh);
    let cat = converted(&w, list(&eh));
    let bundled = load(
        repo()
            .join("rust/crates/og-setup/data/eh-v5.0.0-grch38-rarerepeat.json")
            .to_str()
            .unwrap(),
    );
    let bundled = list(&obj(&bundled)["loci"]);
    assert_eq!(bundled.len(), 2);
    let chr = |r: &str| format!("chr{r}");
    for (locus, wrong, right) in [
        (
            "FMR1",
            "chrX:147912049-147912111",
            "chrX:147912050-147912110",
        ),
        (
            "C9ORF72",
            "chr9:27573484-27573546",
            "chr9:27573528-27573546",
        ),
    ] {
        let fix = FIXES.iter().find(|f| f.locus == locus).unwrap();
        // STRchive's export still has the wrong region, so both changes act.
        let from = list(&eh).iter().map(obj);
        let from = from.clone().find(|e| s(&e["LocusId"]) == fix.id).unwrap();
        assert_eq!(regions(from), [wrong]);
        assert_eq!(s(&from["VariantType"]), "Repeat");

        let e = &cat[locus];
        assert_eq!(regions(e), [right]);
        assert_eq!(e.get("RegionSource").map(s), Some(fix.source));
        assert_eq!(s(&e["VariantType"]), "RareRepeat");
        // Region, unit and off-target regions are all those of the one
        // ExpansionHunter entry.
        let theirs = bundled.iter().map(obj);
        let theirs = theirs.clone().find(|b| s(&b["LocusId"]) == locus).unwrap();
        assert_eq!(regions(e), [chr(s(&theirs["ReferenceRegion"]))]);
        assert_eq!(s(&e["LocusStructure"]), s(&theirs["LocusStructure"]));
        let off: Vec<String> = strs(theirs.get("OfftargetRegions"))
            .unwrap()
            .into_iter()
            .map(chr)
            .collect();
        assert!(!off.is_empty());
        assert_eq!(strs(e.get("OfftargetRegions")).unwrap(), off);
    }
}

// --- Stranger on the catalog -------------------------------------------------------------

const FMT: &str = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC";

fn id(flag: &str) -> String {
    let o = Command::new("id").arg(flag).output().unwrap();
    String::from_utf8(o.stdout).unwrap().trim().to_owned()
}

/// STR_STATUS per record id from STRANGER_IMAGE on a VCF of (id, chrom,
/// pos, end, count) records; `catalog` None is the GRCh38 catalog Stranger
/// bundles, as step 9b passes it.
fn stranger(
    dir: &Path,
    catalog: Option<&str>,
    records: &[(&str, &str, u64, u64, u32)],
) -> HashMap<String, String> {
    let smoke = std::fs::read_to_string(repo().join("tests/smoke/stranger_input.vcf.in")).unwrap();
    let mut vcf: String = smoke
        .lines()
        .filter(|l| l.starts_with("##"))
        .map(|l| l.to_owned() + "\n")
        .collect();
    let alts: BTreeSet<u32> = records.iter().map(|r| r.4).collect();
    for a in alts {
        vcf += &format!("##ALT=<ID=STR{a},Description=\"Allele comprised of {a} repeat units\">\n");
    }
    let chroms: BTreeSet<&str> = records.iter().map(|r| r.1).collect();
    for c in chroms {
        vcf += &format!("##contig=<ID={c},length=250000000>\n");
    }
    vcf += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    for (i, (rid, chrom, pos, end, n)) in records.iter().enumerate() {
        vcf += &format!(
            "{chrom}\t{pos}\t{rid}.{i}\tA\t<STR{n}>\t.\tPASS\tSVTYPE=STR;END={end};REF=1;RL=3;RU=CAG;VARID={rid};REPID={rid}\t\
{FMT}\t1/1:SPANNING/SPANNING:{n}/{n}:{n}-{n}/{n}-{n}:20/20:0/0:0/0:30.0\n"
        );
    }
    std::fs::write(dir.join("in.vcf"), vcf).unwrap();
    let mut cmd = Command::new("docker");
    cmd.args([
        "run",
        "--rm",
        "--network",
        "none",
        "-u",
        &format!("{}:{}", id("-u"), id("-g")),
        "-v",
    ])
    .arg(format!("{}:/w", dir.display()))
    .arg(env("STRANGER_IMAGE"));
    match catalog {
        Some(c) => cmd.args(["stranger", "--repeats-file", &format!("/w/{c}"), "/w/in.vcf"]),
        // Stranger's own GRCh38 catalog, the file its package ships.
        None => cmd.args([
            "sh",
            "-c",
            "c=$(find / -xdev -path '*/stranger/resources/variant_catalog_grch38.json' 2>/dev/null | head -n 1); \
             [ -n \"$c\" ] || { echo 'the image ships no GRCh38 catalog of Stranger' >&2; exit 1; }; \
             exec stranger --repeats-file \"$c\" /w/in.vcf",
        ]),
    };
    let o = cmd.output().unwrap_or_else(|e| panic!("docker: {e}"));
    assert!(
        o.status.success(),
        "Stranger runs: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8(o.stdout)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let status = f[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("STR_STATUS="))
                .unwrap_or_default();
            (f[2].to_owned(), status.to_owned())
        })
        .collect()
}

#[test]
fn stranger_grades_with_the_catalog() {
    if !online("stranger_grades_with_the_catalog") {
        return;
    }
    let w = Scratch::new("stranger");
    assert_eq!(
        catalog(&["--out", &w.path("catalog.json")]),
        0,
        "the converter runs on the pinned files"
    );
    // The container runs as the caller and reads the folder.
    assert!(
        Command::new("chmod")
            .args(["755"])
            .arg(&w.0)
            .status()
            .unwrap()
            .success()
    );
    let recs = [
        ("HTT", "chr4", 3074877, 3074933, 26),
        ("HTT", "chr4", 3074877, 3074933, 27),
        ("HTT", "chr4", 3074877, 3074933, 36),
        ("SAMD12", "chr8", 118366913, 118366918, 1),
        ("SAMD12", "chr8", 118366913, 118366918, 2),
        ("MUC1", "chr1", 155188506, 155192239, 60),
    ];
    let got = stranger(&w.0, Some("catalog.json"), &recs);
    let want: HashMap<String, String> = [
        ("HTT.0", "normal"),
        ("HTT.1", "pre_mutation"),
        ("HTT.2", "full_mutation"),
        ("SAMD12.3", ""),
        ("SAMD12.4", ""),
        ("MUC1.5", ""),
    ]
    .iter()
    .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
    .collect();
    assert_eq!(
        got, want,
        "Stranger on the catalog: HTT 26 normal, 27 pre_mutation, 36 full_mutation; SAMD12 and MUC1 no status"
    );
    let bundled = stranger(&w.0, None, &recs[..3]);
    assert_ne!(
        bundled.get("HTT.1").map(String::as_str),
        Some("pre_mutation"),
        "control: Stranger's bundled GRCh38 catalog grades HTT 27 otherwise: {bundled:?}"
    );
}

// --- the extra repeats -------------------------------------------------------------------

/// GRCh38 bases [start, end) (0-based) of chrom, from NCBI (GRCh38.p14,
/// as the no-ALT set's chr2 and chr7).
fn grch38(chrom: &str, start: u64, end: u64) -> String {
    let acc = match chrom {
        "chr2" => "NC_000002.12",
        "chr7" => "NC_000007.14",
        other => panic!("no accession for {other}"),
    };
    let url = format!(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&id={acc}&seq_start={}&seq_stop={end}",
        start + 1
    );
    let w = Scratch::new(&format!("ncbi-{chrom}-{start}"));
    let dest = w.0.join("seq.fa");
    download(&url, &dest).unwrap();
    std::fs::read_to_string(&dest)
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>()
        .to_uppercase()
}

fn region(text: &str) -> (&str, u64, u64) {
    let (chrom, span) = text.split_once(':').unwrap();
    let (a, b) = span.split_once('-').unwrap();
    (chrom, a.parse().unwrap(), b.parse().unwrap())
}

/// Why each region of an extra entry is not a whole run of its motif in
/// GRCh38 (empty when it is).
fn region_errors(entry: &IndexMap<String, Value>, shift: u64) -> Vec<String> {
    let regions: Vec<&str> = match &entry["ReferenceRegion"] {
        Value::Array(a) => a.iter().map(s).collect(),
        v => vec![s(v)],
    };
    let motifs = og_setup::strchive::motifs_of(s(&entry["LocusStructure"]));
    let mut errs = Vec::new();
    for (m, r) in motifs.iter().zip(regions) {
        let (chrom, a, b) = region(r);
        let (a, b) = (a + shift, b + shift);
        let k = m.len();
        let seq = grch38(chrom, a - k as u64, b + k as u64);
        let (left, inner, right) = (&seq[..k], &seq[k..seq.len() - k], &seq[seq.len() - k..]);
        if inner != m.repeat(((b - a) as usize) / k) {
            errs.push(format!("{r}: GRCh38 has {inner}, not {m} repeated"));
        } else if left == *m || right == *m {
            errs.push(format!(
                "{r}: the {m} run goes on past the region ({left}|...|{right})"
            ));
        }
    }
    errs
}

#[test]
fn the_extra_repeats() {
    if !online("the_extra_repeats") {
        return;
    }
    let w = Scratch::new("extra");
    let extra_path = repo()
        .join("assets/str_extra_loci.json")
        .to_string_lossy()
        .into_owned();
    let extra_v = load(&extra_path);
    let extra = list(&extra_v);
    let shape: Vec<(&str, &str)> = extra
        .iter()
        .map(|e| (s(&obj(e)["LocusId"]), s(&obj(e)["LocusStructure"])))
        .collect();
    assert_eq!(
        shape,
        [("CFTR", "(TG)*(T)*"), ("UGT1A1", "(TA)*")],
        "the extra catalog names CFTR (TG and T) and UGT1A1 (TA)"
    );
    let missing = |cat: &Value| -> Vec<String> {
        let have: BTreeSet<&str> = list(cat).iter().map(|e| s(&obj(e)["LocusId"])).collect();
        extra
            .iter()
            .map(|e| s(&obj(e)["LocusId"]))
            .filter(|i| !have.contains(i))
            .map(str::to_owned)
            .collect()
    };

    let (out, rng) = (w.path("catalog.json"), w.path("ranges.tsv"));
    let rc = catalog(&["--out", &out, "--ranges", &rng, "--extra", &extra_path]);
    assert_eq!(rc, 0, "--extra: the converter runs");
    let cat_v = load(&out);
    let cat = list(&cat_v);
    assert_eq!(
        cat.len(),
        82 + extra.len(),
        "--extra: STRchive's 82 entries and the extra loci"
    );
    assert!(
        missing(&cat_v).is_empty(),
        "every extra locus is in the merged catalog"
    );
    let tail = &cat[cat.len() - extra.len()..];
    assert_eq!(tail, extra, "the extra loci are copied as they are, last");
    assert!(
        tail.iter().map(obj).all(|e| !e.contains_key("NormalMax")
            && !e.contains_key("PathologicMin")
            && e.get("NoThresholds").is_some_and(|v| !s(v).is_empty())),
        "no extra locus has Stranger thresholds, each says why"
    );
    let ranges = std::fs::read_to_string(&rng).unwrap();
    let rows: Vec<Vec<&str>> = ranges
        .lines()
        .skip(2)
        .map(|l| l.split('\t').collect())
        .collect();
    let want_tail: Vec<Vec<&str>> = extra
        .iter()
        .map(|e| {
            vec![
                s(&obj(e)["LocusId"]),
                s(&obj(e)["SourceId"]),
                "",
                "",
                "",
                "",
            ]
        })
        .collect();
    let got_tail: Vec<Vec<&str>> = rows[rows.len() - extra.len()..]
        .iter()
        .map(|r| r[..6].to_vec())
        .collect();
    assert!(
        rows.len() == cat.len() && got_tail == want_tail,
        "the ranges table has a row per entry, the extra ones without STRchive ranges: {got_tail:?}"
    );

    // Control: an extra catalog without UGT1A1 gives a merged catalog the
    // missing-locus check flags.
    let short = w.path("short.json");
    dump(
        &short,
        &Value::Array(
            extra
                .iter()
                .filter(|e| s(&obj(e)["LocusId"]) != "UGT1A1")
                .cloned()
                .collect(),
        ),
    );
    catalog(&["--out", &out, "--extra", &short]);
    assert_eq!(
        missing(&load(&out)),
        ["UGT1A1"],
        "control: an extra catalog without UGT1A1 gives a merged catalog the check flags"
    );

    // Controls: four planted bad entries each stop the converter.
    let cftr = obj(&extra[0]).clone();
    let with = |k: &str, v: Value| {
        let mut e = cftr.clone();
        e.insert(k.to_owned(), v);
        Value::Object(e)
    };
    let planted = [
        (
            "no NoThresholds",
            with("NoThresholds", Value::Str(String::new())),
        ),
        (
            "a region that is not a whole number of motifs",
            with(
                "ReferenceRegion",
                Value::Array(vec![
                    Value::Str("chr7:117548606-117548627".into()),
                    Value::Str("chr7:117548627-117548635".into()),
                ]),
            ),
        ),
        (
            "a STRchive locus name",
            with("LocusId", Value::Str("HTT".into())),
        ),
        ("Stranger thresholds", {
            let mut e = cftr.clone();
            e.insert("NormalMax".into(), Value::Int(11));
            e.insert("PathologicMin".into(), Value::Int(13));
            Value::Object(e)
        }),
    ];
    for (desc, bad) in planted {
        let (p, o, g) = (
            w.path("bad.json"),
            w.path("bad_out.json"),
            w.path("bad_ranges.tsv"),
        );
        dump(&p, &Value::Array(vec![bad]));
        let rc = catalog(&["--out", &o, "--ranges", &g, "--extra", &p]);
        assert!(
            rc == 2 && !Path::new(&o).exists() && !Path::new(&g).exists(),
            "control: an extra entry with {desc} stops the converter (exit 2, nothing written): exit {rc}"
        );
    }

    for e in extra.iter().map(obj) {
        let errs = region_errors(e, 0);
        assert!(
            errs.is_empty(),
            "{}: every region is a whole run of its motif in GRCh38: {errs:?}",
            s(&e["LocusId"])
        );
    }
    assert!(
        !region_errors(obj(&extra[1]), 1).is_empty(),
        "control: the UGT1A1 region shifted by one base fails the sequence check"
    );
}

// --- FMR1 and C9ORF72 sized past the fragment ------------------------------------------

/// A `.fai` of GRCh38's primary contigs with UCSC names, less `drop`.
fn fai_without(drop: &str) -> String {
    let mut s = String::new();
    for c in (1..=22)
        .map(|n| n.to_string())
        .chain(["X", "Y", "M"].map(str::to_owned))
    {
        let name = format!("chr{c}");
        if name != drop {
            s.push_str(&format!("{name}\t1000\t6\t60\t61\n"));
        }
    }
    s
}

#[test]
fn fmr1_and_c9orf72_are_rare_repeats_with_off_target_regions() {
    if !online("fmr1_and_c9orf72_are_rare_repeats_with_off_target_regions") {
        return;
    }
    let w = Scratch::new("rare");
    let fai = w.path("ref.fasta.fai");
    std::fs::write(&fai, fai_without("")).unwrap();
    let out = w.path("catalog.json");
    assert_eq!(catalog(&["--out", &out, "--fai", &fai]), 0);
    let cat_v = load(&out);
    let mut rare = Vec::new();
    for e in list(&cat_v).iter().map(obj) {
        let id = s(&e["LocusId"]);
        let types: Vec<&str> = match &e["VariantType"] {
            Value::Array(a) => a.iter().map(s).collect(),
            one => vec![s(one)],
        };
        match types.as_slice() {
            ["RareRepeat"] => {
                let off = strs(e.get("OfftargetRegions")).unwrap_or_default();
                assert!(
                    off.iter().all(|r| r.starts_with("chr")),
                    "{id}: off-target regions take UCSC names"
                );
                rare.push((id.to_owned(), off.len()));
            }
            t if t.iter().all(|t| *t == "Repeat") => assert!(
                !e.contains_key("OfftargetRegions"),
                "{id}: a plain Repeat has no off-target regions"
            ),
            other => panic!("{id}: VariantType {other:?}"),
        }
    }
    assert_eq!(
        rare,
        [("C9ORF72".to_owned(), 75), ("FMR1".to_owned(), 214)],
        "FMR1 and C9ORF72 take the RareRepeat type and off-target regions of ExpansionHunter v5.0.0's bundled catalog"
    );

    // A reference without one of their contigs stops the converter.
    std::fs::write(&fai, fai_without("chr7")).unwrap();
    let out2 = w.path("catalog2.json");
    assert_eq!(catalog(&["--out", &out2, "--fai", &fai]), 2);
    assert!(
        !Path::new(&out2).exists(),
        "nothing is written when an off-target contig is missing"
    );
}
