//! `og str scale`: step 9b's record of which catalog sized and which graded
//! a Stranger VCF, and the hold on a grade the two put on different scales.
//!
//! ExpansionHunter's bundled GRCh38 catalog sizes six loci over another repeat
//! unit or span than the thresholds of Stranger's bundled GRCh38 catalog
//! count. The catalog labels describe the source, never compatibility.
//! Check each affected VCF record against the actual grading definition and
//! any supplied sizing definition before allowing a grade.

use pycompat::json::Value;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

/// The header line naming the catalog that sized the counts: `bundled`
/// (ExpansionHunter's own GRCh38 catalog) or `catalog` (the one step 09 ran
/// on).
pub const SIZING: &str = "##og_str_sizing=";
/// The header line naming the catalog whose thresholds graded them:
/// `bundled` (Stranger's GRCh38 catalog) or `catalog` (the one step 09 ran
/// on, or STRANGER_REPEATS).
pub const GRADING: &str = "##og_str_grading=";
/// The INFO flag of a record whose grade is held.
pub const FLAG: &str = "STR_SCALE_MISMATCH";
/// The INFO key that keeps Stranger's held `STR_STATUS`.
pub const HELD: &str = "STR_STATUS_UNSCALED";

/// A locus ExpansionHunter v5.0.0's bundled GRCh38 catalog sizes over another
/// repeat unit or span than Stranger 0.10.2's bundled GRCh38 thresholds
/// count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mismatch {
    pub locus: &'static str,
    /// The unit and reference count in ExpansionHunter's VCF (INFO RU, REF).
    pub unit: &'static str,
    pub reference: u32,
    /// The unit and reference count the thresholds assume.
    pub graded_unit: &'static str,
    pub graded_reference: u32,
}

/// The six loci. Loci whose units differ only by rotation over the same span
/// count alike and are not listed.
/// <https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/variant_catalog/grch38/variant_catalog.json>,
/// <https://github.com/Clinical-Genomics/stranger/blob/v0.10.2/stranger/resources/variant_catalog_grch38.json>
pub const MISMATCH: &[Mismatch] = &[
    m("AFF2", "GCC", 20, "CCG", 15),
    m("ATN1", "CAG", 19, "CAG", 15),
    m("ATXN1", "TGC", 30, "CTG", 29),
    m("ATXN3", "GCT", 11, "CTG", 10),
    m("PABPN1", "GCG", 6, "GCN", 10),
    m("TBP", "GCA", 37, "GCA", 36),
];

const fn m(
    locus: &'static str,
    unit: &'static str,
    reference: u32,
    graded_unit: &'static str,
    graded_reference: u32,
) -> Mismatch {
    Mismatch {
        locus,
        unit,
        reference,
        graded_unit,
        graded_reference,
    }
}

/// The entry of a record sized by ExpansionHunter's bundled catalog at a
/// listed locus: its locus id (VARID, else REPID), RU and REF all match.
pub fn mismatch(
    locus: &str,
    ru: Option<&str>,
    reference: Option<&str>,
) -> Option<&'static Mismatch> {
    MISMATCH.iter().find(|x| {
        x.locus == locus
            && ru == Some(x.unit)
            && reference.and_then(|r| r.parse::<u32>().ok()) == Some(x.reference)
    })
}

/// The record matched its grading definition, even if it resembles one of
/// the bundled sizing records (e.g. TBP).
pub const VERIFIED: &str = "STR_SCALE_VERIFIED";

#[derive(Debug, PartialEq)]
struct Definition<'a> {
    region: &'a str,
    unit: &'a str,
}

fn definition<'a>(catalog: &'a [Value], locus: &str, grading: bool) -> Option<Definition<'a>> {
    let mut entries = catalog.iter().filter_map(|row| {
        let Value::Object(m) = row else { return None };
        matches!(m.get("LocusId"), Some(Value::Str(id)) if id == locus).then_some(m)
    });
    let m = entries.next()?;
    if entries.next().is_some() || (grading && !matches!(m.get("NormalMax"), Some(Value::Int(_)))) {
        return None;
    }
    let (Value::Str(region), Value::Str(structure)) =
        (m.get("ReferenceRegion")?, m.get("LocusStructure")?)
    else {
        return None;
    };
    Some(Definition {
        region: region.trim_start_matches("chr"),
        unit: structure.strip_prefix('(')?.strip_suffix(")*")?,
    })
}

// Stranger 0.10.2 GRCh38. Bash runs the bundled annotator in a separate
// image, so its package resources are not mounted in the scaling task.
fn bundled(entry: &Mismatch) -> Definition<'static> {
    let region = match entry.locus {
        "AFF2" => "X:148500638-148500683",
        "ATN1" => "12:6936728-6936773",
        "ATXN1" => "6:16327635-16327722",
        "ATXN3" => "14:92071010-92071040",
        "PABPN1" => "14:23321472-23321502",
        "TBP" => "6:170561907-170562015",
        _ => unreachable!(),
    };
    Definition {
        region,
        unit: entry.graded_unit,
    }
}

struct Catalogs {
    sizing: Option<Vec<Value>>,
    grading: Option<Vec<Value>>,
}

impl Catalogs {
    fn matches<'a>(
        &self,
        entry: &Mismatch,
        chrom: &str,
        get: impl Fn(&str) -> Option<&'a str>,
    ) -> bool {
        let grade = match &self.grading {
            Some(rows) => {
                let Some(def) = definition(rows, entry.locus, true) else {
                    return false;
                };
                def
            }
            None => bundled(entry),
        };
        if let Some(rows) = &self.sizing
            && definition(rows, entry.locus, false).as_ref() != Some(&grade)
        {
            return false;
        }
        // EH records the actual tract in END and RL. A catalog beside an
        // unrelated VCF cannot certify the sizing, even with identical file names.
        let number = |key| get(key).and_then(|x| x.parse::<u32>().ok());
        let (Some(end), Some(len), Some(reference)) = (number("END"), number("RL"), number("REF"))
        else {
            return false;
        };
        let Some(start) = end.checked_sub(len) else {
            return false;
        };
        grade.region == format!("{}:{start}-{end}", chrom.trim_start_matches("chr"))
            && get("RU") == Some(grade.unit)
            && grade.unit.len() == 3 && reference == len / 3
            // OwnGenome's clinical bands always count the whole GCN tract.
            && (entry.locus != "PABPN1" || (grade.unit == "GCN" && reference == 10 && start == 23321472 && matches!(end, 23321502 | 23321503)))
    }
}

fn load(path: Option<String>) -> Result<Option<Vec<Value>>, String> {
    path.map(|p| {
        let text = std::fs::read_to_string(p).map_err(|_| "cannot read catalog")?;
        // A custom TSV without tract definitions cannot verify these loci.
        Ok(match pycompat::json::loads(&text) {
            Ok(Value::Array(rows)) => rows,
            _ => Vec::new(),
        })
    })
    .transpose()
}

const USAGE: &str =
    "usage: og str scale --vcf FILE --sizing bundled|catalog --grading bundled|catalog [--sizing-file JSON] [--grading-file JSON] [--out FILE]
";

fn which(v: &str, key: &str) -> Result<&'static str, String> {
    match v {
        "bundled" => Ok("bundled"),
        "catalog" => Ok("catalog"),
        _ => Err(format!(
            "argument {key}: invalid choice: '{v}' (choose from 'bundled', 'catalog')"
        )),
    }
}

/// Rewrites one INFO column: `STR_STATUS` becomes [`HELD`] and [`FLAG`] is
/// added. A column already held is left as it is.
fn hold(info: &str) -> String {
    let mut items: Vec<String> = info
        .split(';')
        .filter(|i| *i != VERIFIED && !i.is_empty() && *i != ".")
        .map(|i| match i.strip_prefix("STR_STATUS=") {
            Some(v) => format!("{HELD}={v}"),
            None => i.to_owned(),
        })
        .collect();
    if !items.iter().any(|i| i == FLAG) {
        items.push(FLAG.to_owned());
    }
    items.join(";")
}

/// Check the record, independently of the two source labels.
fn scale(
    input: impl BufRead,
    out: &mut impl Write,
    sizing: &str,
    grading: &str,
    catalogs: &Catalogs,
) -> Result<usize, String> {
    let (mut held, mut header_done) = (0, false);
    for line in input.lines() {
        let line = line.map_err(|e| format!("cannot read the VCF: {e}"))?;
        let w = |out: &mut dyn Write, l: &str| {
            writeln!(out, "{l}").map_err(|e| format!("cannot write: {e}"))
        };
        if let Some(rest) = line.strip_prefix('#') {
            if line.starts_with(&format!("##INFO=<ID={VERIFIED},"))
                || line.starts_with(SIZING)
                || line.starts_with(GRADING)
                || line.starts_with(&format!("##INFO=<ID={FLAG},"))
                || line.starts_with(&format!("##INFO=<ID={HELD},"))
            {
                continue;
            }
            if rest.starts_with("CHROM") {
                w(out, &format!("{SIZING}{sizing}"))?;
                w(out, &format!("{GRADING}{grading}"))?;
                w(
                    out,
                    &format!(
                        "##INFO=<ID={FLAG},Number=0,Type=Flag,Description=\"Sized in another repeat unit or span than the grading thresholds count; the grade is held\">"
                    ),
                )?;
                w(
                    out,
                    &format!(
                        "##INFO=<ID={HELD},Number=.,Type=String,Description=\"Stranger's STR_STATUS from thresholds on another scale than the count, held\">"
                    ),
                )?;
                w(
                    out,
                    &format!(
                        "##INFO=<ID={VERIFIED},Number=0,Type=Flag,Description=\"The sizing and grading repeat definitions agree\">"
                    ),
                )?;
                header_done = true;
            }
            w(out, &line)?;
            continue;
        }
        if !header_done {
            return Err("the VCF has no #CHROM header line".to_owned());
        }
        let mut cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 8 {
            return Err("incomplete VCF record".to_owned());
        }
        let info = cols[7];
        let get = |k: &str| {
            info.split(';')
                .filter_map(|kv| kv.split_once('='))
                .find(|(key, v)| *key == k && !v.is_empty())
                .map(|(_, v)| v)
        };
        let Some(entry) = MISMATCH
            .iter()
            .find(|x| get("VARID") == Some(x.locus) || get("REPID") == Some(x.locus))
        else {
            w(out, &line)?;
            continue;
        };
        let checked;
        if info.split(';').any(|i| i == FLAG) || !catalogs.matches(entry, cols[0], get) {
            checked = hold(info);
            held += 1;
        } else if info.split(';').any(|i| i == VERIFIED) {
            w(out, &line)?;
            continue;
        } else {
            checked = format!("{info};{VERIFIED}");
        }
        cols[7] = &checked;
        w(out, &cols.join("\t"))?;
    }
    if !header_done {
        return Err("the VCF has no #CHROM header line".to_owned());
    }
    Ok(held)
}

/// `og str scale ARGS`: 0 done, 1 a read or write error, 2 usage or a VCF
/// without a header. Messages name the option, never the file.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut usage = |m: &str| {
        let _ = write!(err, "{USAGE}");
        let _ = writeln!(err, "og str scale: error: {m}");
        2
    };
    let (mut vcf, mut dest, mut sizing, mut grading) = (None, None, None, None);
    let (mut sizing_file, mut grading_file) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == "-h" || a == "--help" {
            let _ = write!(out, "{USAGE}");
            return 0;
        }
        let (key, inline) = match a.split_once('=') {
            Some((k, v)) if k.starts_with("--") => (k, Some(v.to_owned())),
            _ => (a.as_str(), None),
        };
        if ![
            "--vcf",
            "--out",
            "--sizing-file",
            "--grading-file",
            "--sizing",
            "--grading",
        ]
        .contains(&key)
        {
            return usage(&format!("unrecognized arguments: {a}"));
        }
        let Some(v) = inline.or_else(|| it.next().cloned()) else {
            return usage(&format!("argument {key}: expected one argument"));
        };
        match key {
            "--vcf" => vcf = Some(v),
            "--sizing-file" => sizing_file = Some(v),
            "--grading-file" => grading_file = Some(v),
            "--out" => dest = Some(v),
            "--sizing" => match which(&v, key) {
                Ok(x) => sizing = Some(x),
                Err(m) => return usage(&m),
            },
            _ => match which(&v, key) {
                Ok(x) => grading = Some(x),
                Err(m) => return usage(&m),
            },
        }
    }
    let (Some(vcf), Some(sizing), Some(grading)) = (vcf, sizing, grading) else {
        return usage("the following arguments are required: --vcf, --sizing, --grading");
    };
    let (Ok(sizing_rows), Ok(grading_rows)) = (load(sizing_file), load(grading_file)) else {
        let _ = writeln!(err, "og str scale: cannot read catalog");
        return 1;
    };
    let catalogs = Catalogs {
        sizing: sizing_rows.or_else(|| (sizing == "catalog").then(Vec::new)),
        grading: grading_rows.or_else(|| (grading == "catalog").then(Vec::new)),
    };
    let dest = dest.unwrap_or_else(|| vcf.clone());
    let input = match std::fs::File::open(Path::new(&vcf)) {
        Ok(f) => BufReader::new(f),
        Err(e) => {
            let _ = writeln!(err, "og str scale: cannot read --vcf: {e}");
            return 1;
        }
    };
    let mut file = match og_io::AtomicFile::create(&dest) {
        Ok(f) => f,
        Err(e) => {
            let _ = writeln!(err, "og str scale: cannot write --out: {e}");
            return 1;
        }
    };
    let held = match scale(input, &mut file, sizing, grading, &catalogs) {
        Ok(n) => n,
        Err(m) => {
            let _ = writeln!(err, "og str scale: --vcf: {m}");
            return if m.starts_with("cannot") { 1 } else { 2 };
        }
    };
    if let Err(e) = file.commit() {
        let _ = writeln!(err, "og str scale: cannot write --out: {e}");
        return 1;
    }
    let _ = writeln!(
        out,
        "Sized with the {sizing} catalog, graded with the {grading} one: {held} grade(s) held (count and thresholds on different scales)"
    );
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &str = concat!("##fileformat=VCFv4.1\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
        chr14\t23321472\t.\tG\t<STR9>\t.\tPASS\tEND=23321490;REF=6;RL=18;RU=GCG;VARID=PABPN1;REPID=PABPN1;STR_STATUS=normal;STR_NORMAL_MAX=10\tGT:REPCN\t",
            "0/1:6/9\n",
            "chr4\t3074876\t.\tC\t<STR20>\t.\tPASS\tEND=3074939;REF=21;RL=63;RU=CAG;VARID=HTT;REPID=HTT;STR_STATUS=normal\tGT:REPCN\t",
            "0/1:17/20\n"
        );

    fn run(vcf: &str, sizing: &str, grading: &str) -> (String, usize) {
        let mut out = Vec::new();
        let n = scale(
            vcf.as_bytes(),
            &mut out,
            sizing,
            grading,
            &Catalogs {
                sizing: None,
                grading: None,
            },
        )
        .unwrap();
        (String::from_utf8(out).unwrap(), n)
    }

    #[test]
    fn the_bundled_pair_holds_a_listed_grade_and_records_both_catalogs() {
        let (out, n) = run(VCF, "bundled", "bundled");
        assert_eq!(n, 1);
        assert!(
            out.contains("##og_str_sizing=bundled\n##og_str_grading=bundled\n"),
            "{out}"
        );
        let pabpn1 = out.lines().find(|l| l.contains("VARID=PABPN1")).unwrap();
        assert!(!pabpn1.contains("STR_STATUS=normal"), "{pabpn1}");
        assert!(
            pabpn1.contains("STR_STATUS_UNSCALED=normal")
                && pabpn1.ends_with(concat!(
                    "STR_NORMAL_MAX=10;STR_SCALE_MISMATCH\tGT:REPCN\t",
                    "0/1:6/9"
                )),
            "{pabpn1}"
        );
        let htt = out.lines().find(|l| l.contains("VARID=HTT")).unwrap();
        assert!(
            htt.contains(";STR_STATUS=normal\t"),
            "HTT keeps its grade: {htt}"
        );
        // A second run changes nothing.
        let (again, n) = run(&out, "bundled", "bundled");
        assert_eq!((again.as_str(), n), (out.as_str(), 1));
    }

    #[test]
    fn source_labels_never_override_the_tract() {
        for (sizing, grading) in [
            ("catalog", "catalog"),
            ("bundled", "catalog"),
            ("catalog", "bundled"),
        ] {
            let (out, n) = run(VCF, sizing, grading);
            assert_eq!(n, 1, "{sizing} {grading}");
            assert!(
                out.contains("STR_STATUS_UNSCALED=normal;STR_NORMAL_MAX=10;STR_SCALE_MISMATCH"),
                "{out}"
            );
            assert!(
                out.contains(&format!("{SIZING}{sizing}\n{GRADING}{grading}\n")),
                "{out}"
            );
        }
        // Another unit or reference count at PABPN1 is not the bundled sizing.
        let gcn = VCF.replace(
            "23321490;REF=6;RL=18;RU=GCG",
            "23321502;REF=10;RL=30;RU=GCN",
        );
        assert_eq!(run(&gcn, "bundled", "bundled").1, 0);
    }

    #[test]
    fn a_vcf_without_a_header_is_refused() {
        let body = VCF.lines().skip(2).collect::<Vec<_>>().join("\n");
        let mut out = Vec::new();
        assert!(
            scale(
                body.as_bytes(),
                &mut out,
                "bundled",
                "bundled",
                &Catalogs {
                    sizing: None,
                    grading: None
                }
            )
            .is_err()
        );
    }

    #[test]
    fn the_command_line_names_options_never_files() {
        let dir = std::env::temp_dir().join(format!("og-str-scale-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vcf = dir.join("SAMPLE_eh_stranger.vcf");
        std::fs::write(&vcf, VCF).unwrap();
        let args = |v: &[&str]| v.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let p = vcf.to_str().unwrap();
        let rc = cli(
            &args(&["--vcf", p, "--sizing", "bundled", "--grading", "bundled"]),
            &mut out,
            &mut err,
        );
        assert_eq!(rc, 0, "{}", String::from_utf8_lossy(&err));
        assert!(
            std::fs::read_to_string(&vcf)
                .unwrap()
                .contains("STR_SCALE_MISMATCH")
        );
        let said = String::from_utf8(out).unwrap();
        assert!(
            said.contains("1 grade(s) held") && !said.contains("SAMPLE"),
            "{said}"
        );
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let missing = dir.join("SAMPLE_missing.vcf");
        let rc = cli(
            &args(&[
                "--vcf",
                missing.to_str().unwrap(),
                "--sizing",
                "bundled",
                "--grading",
                "bundled",
            ]),
            &mut out,
            &mut err,
        );
        let e = String::from_utf8(err).unwrap();
        assert_eq!(rc, 1);
        assert!(e.contains("--vcf") && !e.contains("SAMPLE"), "{e}");
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(
            cli(
                &args(&["--vcf", p, "--sizing", "x", "--grading", "bundled"]),
                &mut out,
                &mut err
            ),
            2
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
