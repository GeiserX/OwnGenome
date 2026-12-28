//! The export of a sample whose clinical VCF (step 23) or slivar VCF
//! (step 31) lost its `#CHROM` line or its CSQ line. The export reads `summary.json`, not the
//! VCFs: it must name the section that could not be read, as for a file cut
//! inside its gzip data, and it must keep what step 06 found. A hit that
//! counts only by what the clinical VCF says of it is left out by name. The
//! genome and every call are invented.

use std::path::{Path, PathBuf};

use og_facts::build::{Built, Genome, build};
use og_facts::panels::Panels;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};

const FILEFORMAT: &str = "##fileformat=VCFv4.2\n";
const CSQ: &str = "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|MAX_AF\">\n";
const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const CLINICAL: &str = "clinical/S_clinical.vcf.gz";
const SLIVAR: &str = "slivar/S_prioritized.vcf.gz";
/// Step 23's table of the two records of the clinical VCF.
const TABLE: &str = "GENE\tIMPACT\nBRCA2\tHIGH\nBRCA1\tHIGH\n";

const UNREAD: &str = "the clinical VCF (step 23) could not be read, so the variant's effect on the protein is not known";

/// `ACGT`, repeated.
struct Synth;

impl Genome for Synth {
    fn get(&mut self, _: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end).map(|p| b"ACGT"[(p % 4) as usize]).collect())
    }
}

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// A heterozygous call with good evidence, on a base of [`Synth`].
fn call(chrom: &str, pos: u64, info: &str) -> String {
    let base = |p: u64| char::from(b"ACGT"[(p % 4) as usize]);
    let (r, a) = (base(pos - 1), base(pos));
    format!("{chrom}\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\tGT:GQ:DP:AD\t0/1:60:40:20,20\n")
}

/// What is wrong with a VCF.
#[derive(Clone, Copy, PartialEq)]
enum Fault {
    /// Only the `#CHROM` line is gone.
    NoColumns,
    /// Every header line is gone.
    NoHeader,
    /// Only the line that names the fields of VEP's annotation is gone.
    NoCsq,
    /// The gzip data stops at once.
    CutGzip,
    /// No fault: a whole header, and no variant.
    NoVariant,
}

/// The export of a sample folder with that fault in one of its files.
fn export(name: &str, damaged: Option<(&str, Fault)>) -> Built {
    export_with(name, damaged, false)
}

/// [`export`], with step 23's table beside the clinical VCF or without it.
fn export_with(name: &str, damaged: Option<(&str, Fault)>, table: bool) -> Built {
    let dir = std::env::temp_dir().join(format!("og-facts-vcf-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let put = |rel: &str, text: &[u8]| {
        let path = dir.join(rel);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, text).unwrap();
    };
    let clinvar = |gene: &str, condition: &str| {
        format!(
            "GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;\
             CLNDN={condition}"
        )
    };
    // ACMG lists BRCA1 for breast and ovarian cancer. A hit that ClinVar
    // names for another condition counts only when the clinical VCF says that
    // it truncates the protein.
    let hits = [
        ("chr7", 117_559_590, "CFTR", "Cystic_fibrosis"),
        (
            "chr13",
            32_340_300,
            "BRCA2",
            "Hereditary_breast_ovarian_cancer_syndrome",
        ),
        (
            "chr17",
            43_094_464,
            "BRCA1",
            "Fanconi_anemia,_complementation_group_S",
        ),
    ]
    .map(|(chrom, pos, gene, condition)| call(chrom, pos, &clinvar(gene, condition)));
    put(
        "clinvar/S_clinvar_hits.vcf",
        format!("{FILEFORMAT}{COLUMNS}{}", hits.concat()).as_bytes(),
    );
    let records = [
        ("chr13", 32_340_300, "BRCA2"),
        ("chr17", 43_094_464, "BRCA1"),
    ]
    .map(|(chrom, pos, gene)| call(chrom, pos, &format!("CSQ=C|stop_gained|HIGH|{gene}|0.0001")))
    .concat();
    for rel in [CLINICAL, SLIVAR] {
        let text = match damaged.filter(|d| d.0 == rel).map(|d| d.1) {
            None => format!("{FILEFORMAT}{CSQ}{COLUMNS}{records}"),
            Some(Fault::NoColumns) => format!("{FILEFORMAT}{CSQ}{records}"),
            Some(Fault::NoHeader) => records.clone(),
            Some(Fault::NoCsq) => format!("{FILEFORMAT}{COLUMNS}{records}"),
            Some(Fault::NoVariant) => format!("{FILEFORMAT}{CSQ}{COLUMNS}"),
            Some(Fault::CutGzip) => {
                put(rel, &[0x1f, 0x8b]);
                continue;
            }
        };
        put(rel, text.as_bytes());
    }
    if table {
        put("clinical/S_clinical_summary.tsv", TABLE.as_bytes());
    }
    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: dir.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: Group::All,
        tables: repo().join("bin").display().to_string(),
    })
    .unwrap();
    put(
        "summary.json",
        (dumps(&summary, &Dump::default()).unwrap() + "\n").as_bytes(),
    );
    let panels = Panels::load(&repo().join("assets")).unwrap();
    let built = build("S", &dir, &panels, &mut Synth).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    built
}

/// The rows of a list of the export; a list with no row is left out of it.
fn part<'a>(built: &'a Built, key: &str) -> &'a [Value] {
    match &built.doc {
        Value::Object(doc) => match doc.get(key) {
            Some(Value::Array(rows)) => rows,
            None => &[],
            other => panic!("{key}: {other:?}"),
        },
        other => panic!("{other:?}"),
    }
}

/// The rows of `key` whose `name` is not BRCA1, and those whose is.
fn split<'a>(built: &'a Built, key: &str, name: &str) -> (Vec<&'a Value>, Vec<&'a Value>) {
    part(built, key).iter().partition(|row| match row {
        Value::Object(m) => m.get(name) != Some(&Value::Str("BRCA1".into())),
        _ => true,
    })
}

#[test]
fn a_vcf_without_its_header_is_named_and_step_06_findings_stay() {
    let sound = export("sound", None);
    assert_eq!(part(&sound, "facts").len(), 3, "control");
    assert_eq!(sound.warnings, Vec::<String>::new(), "control");
    assert!(!part(&sound, "coverage").is_empty(), "control");
    for fault in [
        Fault::NoColumns,
        Fault::NoHeader,
        Fault::NoCsq,
        Fault::CutGzip,
    ] {
        let slivar = export("slivar", Some((SLIVAR, fault)));
        assert_eq!(slivar.warnings.len(), 1, "{:?}", slivar.warnings);
        assert!(slivar.warnings[0].starts_with("slivar: unreadable result"));
        for key in ["facts", "structural_facts", "coverage"] {
            assert_eq!(part(&slivar, key), part(&sound, key), "{key}");
        }

        let clinical = export("clinical", Some((CLINICAL, fault)));
        let [unreadable, left_out] = clinical.warnings.as_slice() else {
            panic!("{:?}", clinical.warnings)
        };
        assert!(unreadable.starts_with("clinical: unreadable result"));
        assert!(left_out.starts_with("Pathogenic BRCA1 chr17:43094464"));
        // CFTR and BRCA2 stay as they were.
        let (facts, brca1) = split(&clinical, "facts", "gene");
        assert_eq!(facts, split(&sound, "facts", "gene").0);
        assert!(brca1.is_empty(), "{brca1:?}");
        // The coverage map changes for BRCA1 only, and names the hit.
        let (coverage, brca1) = split(&clinical, "coverage", "id");
        assert_eq!(coverage, split(&sound, "coverage", "id").0);
        assert_eq!(brca1.len(), 1);
        let row = format!("{brca1:?}");
        assert!(row.contains("Str(\"partial\")"), "{row}");
        assert!(row.contains("was left out of this file"), "{row}");
        // The reader of that row alone learns the cause.
        assert!(row.contains(UNREAD), "{row}");
    }
    // A sound file that does not hold the hit: the condition is the cause.
    let empty = export("empty", Some((CLINICAL, Fault::NoVariant)));
    let [left_out] = empty.warnings.as_slice() else {
        panic!("{:?}", empty.warnings)
    };
    assert!(left_out.starts_with("Pathogenic BRCA1 chr17:43094464"));
    assert!(!left_out.contains(UNREAD), "{left_out}");
}

/// The clinical section reads step 23's table, so it stays `ok`, and only its
/// ACMG card says that the VCF could not be read. The hits of step 06 keep
/// their place on that list.
#[test]
fn a_clinical_vcf_without_its_header_beside_a_sound_table_keeps_the_acmg_findings() {
    let sound = export_with("table-sound", None, true);
    assert_eq!(part(&sound, "facts").len(), 3, "control");
    assert_eq!(sound.warnings, Vec::<String>::new(), "control");
    let brca2 = |built: &Built| {
        let row = part(built, "facts").iter().find(|row| match row {
            Value::Object(m) => m.get("gene") == Some(&Value::Str("BRCA2".into())),
            _ => false,
        });
        format!("{:?}", row.expect("BRCA2"))
    };
    assert!(brca2(&sound).contains("Str(\"acmg_sf\")"), "control");
    for fault in [Fault::NoColumns, Fault::NoHeader, Fault::CutGzip] {
        let clinical = export_with("table-clinical", Some((CLINICAL, fault)), true);
        assert!(brca2(&clinical).contains("Str(\"acmg_sf\")"));
        let (facts, brca1) = split(&clinical, "facts", "gene");
        assert_eq!(facts, split(&sound, "facts", "gene").0);
        assert!(brca1.is_empty(), "{brca1:?}");
        let [left_out] = clinical.warnings.as_slice() else {
            panic!("{:?}", clinical.warnings)
        };
        assert!(left_out.starts_with("Pathogenic BRCA1 chr17:43094464"));
        assert!(left_out.contains(UNREAD), "{left_out}");
    }
}
