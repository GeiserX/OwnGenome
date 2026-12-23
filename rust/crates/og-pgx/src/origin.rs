//! Which calls a PharmCAT report in `vcf/` was made from.
//!
//! The pipeline writes its report to `pharmcat/` and replaces it on every run.
//! `scripts/07-pharmacogenomics.sh`, run by hand, writes one to `vcf/`, and it
//! stays there when the sample's calls are replaced. Step 07 writes down the
//! files it read in `vcf/<sample>.pharmcat_run.tsv`: kind, name, size, and the
//! sha256 of the first and of the last MiB. A report without that record is
//! compared with the pipeline's, position by position.

use crate::report::{field, list, text, truthy_field};
use pycompat::json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, ErrorKind, Read, Seek, SeekFrom};
use std::path::Path;

/// What is known about the calls behind a report.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Origin {
    /// Made from the calls in `vcf/` now.
    Same,
    /// Made from other calls.
    Other,
    /// No record, and nothing to compare with.
    Unknown,
}

/// What every reader says when no report of these calls is left.
pub const OTHER_CALLS: &str = "The PharmCAT report in vcf/ was made from other calls than the VCF there now. Run steps 07 and 27 again.";
/// What every reader says beside the pipeline's report when it leaves out another one.
pub const LEFT_OUT: &str = "The PharmCAT report in vcf/ was made from other calls than the VCF there now, so the pipeline's report is shown. To use step 07's, run steps 07 and 27 again.";
/// What every reader says beside a report of unknown origin.
pub const NOT_RECORDED: &str = "Origin not recorded: nothing says which calls this PharmCAT report was made from. If the calls in this folder were ever replaced, run steps 07 and 27 again.";

const MIB: u64 = 1 << 20;

/// Size and the sha256 of the first and of the last MiB, as `input_stamp` in
/// `scripts/lib/common.sh` prints them. `None` when there is no such file.
fn stamp(path: &Path) -> io::Result<Option<[String; 3]>> {
    let mut f = match File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e),
    };
    let size = f.metadata()?.len();
    let mut part = |from: u64| -> io::Result<String> {
        f.seek(SeekFrom::Start(from))?;
        let mut bytes = Vec::new();
        (&mut f).take(MIB).read_to_end(&mut bytes)?;
        Ok(Sha256::digest(&bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect())
    };
    let head = part(0)?;
    let tail = part(size.saturating_sub(MIB))?;
    Ok(Some([size.to_string(), head, tail]))
}

/// True when `record`, which step 27 writes after its phenotype table, says that
/// it made the `table` there now from the `report` there now: one line for each,
/// as `input_stamp` in `scripts/lib/common.sh` prints it (name, size, time and
/// the two sums). The name and the time do not count.
pub fn table_is_from(record: &Path, report: &Path, table: &Path) -> bool {
    let Ok(text) = std::fs::read_to_string(record) else {
        return false;
    };
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.split('\t').collect()).collect();
    rows.len() == 2
        && rows.iter().zip([report, table]).all(|(row, file)| {
            row.len() == 5
                && stamp(file)
                    .ok()
                    .flatten()
                    .is_some_and(|now| [row[1], row[3], row[4]] == now)
        })
}

/// The origin of `report`, a file in `<sample_dir>/vcf/`. `pipeline` is the
/// pipeline's own report, when there is one.
pub fn origin(
    sample_dir: &Path,
    sample: &str,
    report: &Path,
    pipeline: Option<&Path>,
) -> io::Result<Origin> {
    let vcf_dir = sample_dir.join("vcf");
    let record = match std::fs::read_to_string(vcf_dir.join(format!("{sample}.pharmcat_run.tsv"))) {
        Ok(text) => text,
        Err(e) if e.kind() == ErrorKind::NotFound => String::new(),
        Err(e) => return Err(e),
    };
    let row = |kind: &str| {
        record
            .lines()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|f| f.len() == 5 && f[0] == kind)
    };
    let holds = |f: &[&str], now: &Option<[String; 3]>| {
        now.as_ref()
            .is_some_and(|n| f[2..].iter().zip(n).all(|(a, b)| a == b))
    };
    // The record says something only about the report written with it.
    if let (Some(vcf), Some(of)) = (row("vcf"), row("report"))
        && holds(&of, &stamp(report)?)
    {
        let mut files = vec![(vcf, format!("{sample}.vcf.gz"))];
        files.extend(row("gvcf").map(|f| (f, format!("{sample}.g.vcf.gz"))));
        for (recorded, name) in files {
            let now = stamp(&vcf_dir.join(name))?;
            // A gVCF that is gone says nothing; the VCF beside it still does.
            if now.is_none() && recorded[0] == "gvcf" {
                continue;
            }
            if !holds(&recorded, &now) {
                return Ok(Origin::Other);
            }
        }
        return Ok(Origin::Same);
    }
    let Some(pipeline) = pipeline else {
        return Ok(Origin::Unknown);
    };
    let (Some(a), Some(b)) = (calls(report)?, calls(pipeline)?) else {
        return Ok(Origin::Unknown);
    };
    let mut shared = 0;
    for (at, call) in &a {
        match b.get(at) {
            Some(other) if other != call => return Ok(Origin::Other),
            Some(_) => shared += 1,
            None => {}
        }
    }
    Ok(if shared == 0 {
        Origin::Unknown
    } else {
        Origin::Same
    })
}

type Calls = BTreeMap<(String, String), Vec<String>>;

/// The genotype PharmCAT read at each position, its alleles in order: step 07
/// and the pipeline may write the same genotype phased or not. `None` when the
/// file is no JSON.
fn calls(report: &Path) -> io::Result<Option<Calls>> {
    let raw = std::fs::read(report)?;
    let Some(data) = String::from_utf8(raw)
        .ok()
        .and_then(|t| pycompat::json::loads(&t).ok())
    else {
        return Ok(None);
    };
    let mut out = Calls::new();
    if let Some(genes) = field(&data, "genes") {
        walk(genes, &mut out);
    }
    Ok(Some(out))
}

/// Genes sit one level down, or two in a report that groups them by source.
fn walk(v: &Value, out: &mut Calls) {
    let Value::Object(m) = v else { return };
    for v in list(v, "variants") {
        if let (Some(chr), Some(pos), Some(call)) = (
            truthy_field(v, "chromosome"),
            truthy_field(v, "position"),
            truthy_field(v, "call"),
        ) {
            let call = text(call);
            let mut alleles: Vec<String> = call.split(['/', '|']).map(str::to_owned).collect();
            alleles.sort_unstable();
            out.insert((text(chr), text(pos)), alleles);
        }
    }
    for v in m.values() {
        walk(v, out);
    }
}
