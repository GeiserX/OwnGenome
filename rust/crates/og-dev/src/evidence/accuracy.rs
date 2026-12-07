//! `og dev evidence accuracy`, `accuracy-measure` and `accuracy-controls`.

use super::{inside, merge, pos, read_fai};
use crate::output::{PendingOutput, input_lines, lines, publish, read_text, resolve_destination};
use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

const ACCURACY_REGIONS: [(&str, &str); 4] = [
    ("*", "All"),
    ("Difficult", "Difficult"),
    ("OutsideDifficult", "Outside difficult"),
    ("TandemRepeats", "Tandem repeats"),
];
const ACCURACY_THRESHOLDS: &str = "benchmark\tregion\tclass\tprecision\trecall\tf1";

#[derive(Clone, Copy)]
struct AccuracyScore {
    precision: f64,
    recall: f64,
    f1: f64,
}

impl AccuracyScore {
    fn from_counts(
        truth_tp: u64,
        query_tp: u64,
        false_negative: u64,
        false_positive: u64,
    ) -> Result<Self, String> {
        let truth_total = truth_tp
            .checked_add(false_negative)
            .ok_or("truth count overflow")?;
        let query_total = query_tp
            .checked_add(false_positive)
            .ok_or("query count overflow")?;
        if truth_total == 0 || query_total == 0 {
            return Err("empty truth or assessed query counts".into());
        }
        let recall = truth_tp as f64 / truth_total as f64;
        let precision = query_tp as f64 / query_total as f64;
        let sum = precision + recall;
        let f1 = if sum > 0.0 {
            2.0 * precision * recall / sum
        } else {
            0.0
        };
        Ok(Self {
            precision,
            recall,
            f1,
        })
    }

    fn metrics(self) -> [(&'static str, f64); 3] {
        [
            ("precision", self.precision),
            ("recall", self.recall),
            ("F1", self.f1),
        ]
    }
}

struct AccuracyRow {
    benchmark: &'static str,
    region: &'static str,
    class: &'static str,
    score: AccuracyScore,
}

fn accuracy_small(path: &str, benchmark: &'static str) -> Result<Vec<AccuracyRow>, String> {
    use pycompat::csv::{DictReader, Quoting};

    let mut scores = BTreeMap::new();
    for row in DictReader::new(crate::smoke::csv_lines(path)?, ',', Quoting::Minimal) {
        let row = row.map_err(|e| format!("{path}: {e}"))?;
        let field = |name| row.get(name).flatten();
        if field("Filter") != Some("PASS")
            || field("Subtype") != Some("*")
            || field("Genotype") != Some("*")
            || field("QQ") != Some("*")
        {
            continue;
        }
        let region = ACCURACY_REGIONS
            .iter()
            .find(|(name, _)| field("Subset") == Some(*name));
        let Some(&(region, _)) = region else { continue };
        let class = match field("Type") {
            Some("SNP") => "SNV",
            Some("INDEL") => "Indel",
            _ => continue,
        };
        let count = |name| {
            field(name)
                .and_then(|value| value.parse::<u64>().ok())
                .ok_or_else(|| format!("{path}: invalid {name} for {region} {class}"))
        };
        let score = AccuracyScore::from_counts(
            count("TRUTH.TP")?,
            count("QUERY.TP")?,
            count("TRUTH.FN")?,
            count("QUERY.FP")?,
        )
        .map_err(|e| format!("{path}: {region} {class}: {e}"))?;
        if scores.insert((region, class), score).is_some() {
            return Err(format!("{path}: duplicate PASS row for {region} {class}"));
        }
    }

    let mut rows = Vec::new();
    for (region, label) in ACCURACY_REGIONS {
        for class in ["SNV", "Indel"] {
            let score = scores
                .remove(&(region, class))
                .ok_or_else(|| format!("{path}: missing PASS row for {region} {class}"))?;
            rows.push(AccuracyRow {
                benchmark,
                region: label,
                class,
                score,
            });
        }
    }
    Ok(rows)
}

fn accuracy_sv(path: &str) -> Result<AccuracyRow, String> {
    use pycompat::json::{Value, loads};

    let Value::Object(summary) =
        loads(&read_text(Path::new(path))?).map_err(|e| format!("{path}: {e}"))?
    else {
        return Err(format!("{path}: expected a Truvari variant summary object"));
    };
    let count = |key| match summary.get(key) {
        Some(Value::Int(n)) => u64::try_from(*n).map_err(|_| format!("{path}: invalid {key}")),
        _ => Err(format!("{path}: missing or invalid {key}")),
    };
    let score = AccuracyScore::from_counts(
        count("TP-base")?,
        count("TP-comp")?,
        count("FN")?,
        count("FP")?,
    )
    .map_err(|e| format!("{path}: {e}"))?;
    Ok(AccuracyRow {
        benchmark: "Q100 v5.0q",
        region: "All",
        class: "SV",
        score,
    })
}

fn accuracy_floors(
    path: &str,
) -> Result<BTreeMap<(String, String, String), AccuracyScore>, String> {
    let data = read_text(Path::new(path))?;
    let mut lines = data.lines();
    if lines.next() != Some(ACCURACY_THRESHOLDS) {
        return Err(format!("{path}: expected the accuracy gate TSV header"));
    }
    let mut floors = BTreeMap::new();
    for (idx, line) in lines.enumerate() {
        let fields: Vec<_> = line.split('\t').collect();
        let [benchmark, region, class, precision, recall, f1] = fields.as_slice() else {
            return Err(format!("{path}: line {} must have six columns", idx + 2));
        };
        let floor = |value: &str| {
            value
                .parse::<f64>()
                .ok()
                .filter(|v| *v > 0.0 && *v <= 1.0)
                .ok_or_else(|| format!("{path}: invalid threshold {value:?} at line {}", idx + 2))
        };
        let score = AccuracyScore {
            precision: floor(precision)?,
            recall: floor(recall)?,
            f1: floor(f1)?,
        };
        let key = (benchmark.to_string(), region.to_string(), class.to_string());
        if floors.insert(key, score).is_some() {
            return Err(format!(
                "{path}: duplicate floor for {benchmark} {region} {class}"
            ));
        }
    }
    Ok(floors)
}

fn accuracy_provenance(
    summary: &str,
    benchmark: &str,
    prefix: &str,
    stratified: bool,
    pins: &str,
) -> Result<(), String> {
    use pycompat::json::{Value, loads};

    let path = format!("{summary}.provenance.json");
    let error = |message: &str| format!("{path}: {message}");
    let Value::Object(record) =
        loads(&read_text(Path::new(&path))?).map_err(|e| error(&e.to_string()))?
    else {
        return Err(error("expected a scoring provenance object"));
    };
    let field = |name| match record.get(name) {
        Some(Value::Str(value)) => Ok(value.as_str()),
        _ => Err(error(&format!("missing or invalid {name}"))),
    };
    if field("benchmark")? != benchmark {
        return Err(error(&format!("expected benchmark {benchmark}")));
    }
    let verify_pin = |name, key: &str| {
        let assignment = format!("{key}=\"");
        let pin = pins
            .lines()
            .filter_map(|line| line.strip_prefix(&assignment)?.split_once('"'))
            .map(|(value, _)| value)
            .collect::<Vec<_>>();
        let [expected] = pin.as_slice() else {
            return Err(error(&format!(
                "expected one pin for {key} in versions.env"
            )));
        };
        if expected.len() != 64
            || !expected.bytes().all(|b| b.is_ascii_hexdigit())
            || field(name)? != *expected
        {
            return Err(error(&format!("{name} does not match the {key} pin")));
        }
        Ok(())
    };
    verify_pin("truth_vcf_sha256", &format!("{prefix}_VCF_SHA256"))?;
    verify_pin("confident_bed_sha256", &format!("{prefix}_BED_SHA256"))?;
    verify_pin("reference_sha256", "HG002_REFERENCE_SHA256")?;
    if stratified {
        verify_pin("difficult_sha256", "HG002_DIFFICULT_SHA256")?;
        verify_pin("outside_difficult_sha256", "HG002_OUTSIDE_DIFFICULT_SHA256")?;
        verify_pin("tandem_repeats_sha256", "TANDEM_REPEATS_SHA256")?;
    }
    let bytes = fs::read(summary).map_err(|e| format!("{summary}: {e}"))?;
    let digest = og_setup::install::keep::sha256_of(&bytes);
    if field("summary_sha256")? != digest {
        return Err(error("summary_sha256 does not match the scored output"));
    }
    Ok(())
}

pub(super) fn accuracy_report(
    paths: &[String],
    gate: Option<&str>,
    versions: &str,
    out: &mut dyn Write,
) -> Result<(), String> {
    let pins = read_text(Path::new(versions))?;
    for (path, benchmark, prefix, stratified) in [
        (&paths[0], "Q100 v5.0q small", "HG002_Q100_SMALL", true),
        (&paths[1], "GIAB v4.2.1 small", "HG002_V421", true),
        (&paths[2], "Q100 v5.0q SV", "HG002_Q100_SV", false),
    ] {
        accuracy_provenance(path, benchmark, prefix, stratified, &pins)?;
    }
    let mut rows = accuracy_small(&paths[0], "Q100 v5.0q")?;
    rows.extend(accuracy_small(&paths[1], "GIAB v4.2.1")?);
    rows.push(accuracy_sv(&paths[2])?);
    let mut failures = Vec::new();
    if let Some(path) = gate {
        let mut floors = accuracy_floors(path)?;
        for row in &rows {
            let key = (row.benchmark.into(), row.region.into(), row.class.into());
            let floor = floors.remove(&key).ok_or_else(|| {
                format!(
                    "{path}: missing floor for {} {} {}",
                    row.benchmark, row.region, row.class
                )
            })?;
            for ((metric, value), (_, min)) in row.score.metrics().into_iter().zip(floor.metrics())
            {
                if value < min {
                    failures.push(format!(
                        "{} {} {} {metric} {value:.6} < {min:.6}",
                        row.benchmark, row.region, row.class,
                    ));
                }
            }
        }
        if let Some(((benchmark, region, class), _)) = floors.first_key_value() {
            return Err(format!(
                "{path}: unexpected floor for {benchmark} {region} {class}"
            ));
        }
    }

    writeln!(
        out,
        "| Benchmark | Region | Class | Precision | Recall | F1 |"
    )
    .and_then(|()| writeln!(out, "|---|---|---|---:|---:|---:|"))
    .map_err(|e| e.to_string())?;
    for row in rows {
        let AccuracyScore {
            precision,
            recall,
            f1,
        } = row.score;
        writeln!(
            out,
            "| {} | {} | {} | {precision:.6} | {recall:.6} | {f1:.6} |",
            row.benchmark, row.region, row.class,
        )
        .map_err(|e| e.to_string())?;
    }
    if failures.is_empty() {
        Ok(())
    } else {
        Err(format!("accuracy gate failed:\n{}", failures.join("\n")))
    }
}

type AccuracySpans = BTreeMap<Vec<u8>, Vec<(u64, u64)>>;
type AccuracySnps = HashMap<Vec<u8>, std::collections::HashSet<(u64, u8, u8, u8)>>;

fn accuracy_vcf(path: &str, f: impl FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
    let mut input = BufReader::new(File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let gzip = input
        .fill_buf()
        .map_err(|e| format!("{path}: {e}"))?
        .starts_with(&[0x1f, 0x8b]);
    input_lines(path, gzip, f)
}

fn accuracy_vcf_fields<'a>(line: &'a [u8], path: &str) -> Result<Vec<&'a [u8]>, String> {
    let fields: Vec<_> = line.split(|&b| b == b'\t').collect();
    if fields.len() < 8 {
        return Err(format!("{path}: expected at least eight VCF columns"));
    }
    Ok(fields)
}

fn accuracy_format<'a>(keys: &[u8], values: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    keys.split(|&b| b == b':')
        .zip(values.split(|&b| b == b':'))
        .find_map(|(name, value)| (name == key).then_some(value))
}

fn accuracy_snp(fields: &[&[u8]], sample: usize, position: u64) -> Option<(u64, u8, u8, u8)> {
    let ([reference], [alternate]) = (fields[3], fields[4]) else {
        return None;
    };
    if !b"ACGT".contains(reference) || !b"ACGT".contains(alternate) || reference == alternate {
        return None;
    }
    let genotype = accuracy_format(fields.get(8)?, fields.get(sample)?, b"GT")?;
    let copies = match genotype {
        b"0/1" | b"1/0" | b"0|1" | b"1|0" => 1,
        b"1/1" | b"1|1" => 2,
        _ => return None,
    };
    Some((position, *reference, *alternate, copies))
}

/// Read decisions for the query sample of hap.py's annotated VCF. Restrict
/// removal candidates to exact diploid SNVs so one removed record represents
/// one true call even when nearby indels use different representations.
fn accuracy_decisions(path: &str) -> Result<(AccuracySnps, u64, u64), String> {
    let mut eligible = AccuracySnps::new();
    let mut sample = None;
    let mut tp = 0u64;
    let mut assessed = 0u64;
    accuracy_vcf(path, |line| {
        if line.starts_with(b"#CHROM\t") {
            let fields = accuracy_vcf_fields(line, path)?;
            sample = fields
                .iter()
                .enumerate()
                .skip(9)
                .find_map(|(idx, &name)| (name == b"QUERY").then_some(idx));
        }
        if line.starts_with(b"#") {
            return Ok(());
        }
        let fields = accuracy_vcf_fields(line, path)?;
        let query = sample.ok_or_else(|| format!("{path}: missing QUERY sample"))?;
        let format = fields
            .get(8)
            .ok_or_else(|| format!("{path}: missing FORMAT"))?;
        let values = fields
            .get(query)
            .ok_or_else(|| format!("{path}: missing QUERY column"))?;
        match accuracy_format(format, values, b"BD") {
            Some(b"TP") => {
                tp += 1;
                assessed += 1;
                let position = pos(fields[1], path)?;
                if let Some(snp) = accuracy_snp(&fields, query, position) {
                    eligible.entry(fields[0].to_vec()).or_default().insert(snp);
                }
            }
            Some(b"FP") => assessed += 1,
            Some(b"UNK" | b"N" | b".") => (),
            decision => return Err(format!("{path}: unexpected QUERY decision {decision:?}")),
        }
        Ok(())
    })?;
    Ok((eligible, tp, assessed))
}

/// Add VCF reference spans to the sites excluded from the false calls.
/// Padding keeps a planted SNV away from the comparison engine's ambiguous
/// alignment around a nearby indel.
fn accuracy_exclude(used: &mut AccuracySpans, fields: &[&[u8]], position: u64) {
    let padding = 20;
    used.entry(fields[0].to_vec()).or_default().push((
        position.saturating_sub(padding),
        position.saturating_add(fields[3].len() as u64 + padding),
    ));
}

struct AccuracyFalseSnv {
    chrom: Vec<u8>,
    position: u64,
    reference: u8,
    alternate: u8,
}

fn accuracy_false_sites(
    bed: &str,
    reference: &str,
    used: AccuracySpans,
    wanted: usize,
) -> Result<Vec<AccuracyFalseSnv>, String> {
    let index = read_fai(&format!("{reference}.fai"))?;
    let fasta = File::open(reference).map_err(|e| format!("{reference}: {e}"))?;
    let mut regions = AccuracySpans::new();
    lines(bed, |line| {
        if line.is_empty() || line.starts_with(b"#") {
            return Ok(());
        }
        let fields: Vec<_> = line.split(|&b| b == b'\t').take(3).collect();
        let [chrom, start, end] = fields.as_slice() else {
            return Err(format!("{bed}: a BED interval needs three columns"));
        };
        let chromosome = index.get(*chrom).ok_or_else(|| {
            format!(
                "{bed}: contig {} absent from {reference}",
                String::from_utf8_lossy(chrom)
            )
        })?;
        let (start, end) = (pos(start, bed)?, pos(end, bed)?);
        if start >= end || end > chromosome.len {
            return Err(format!("{bed}: invalid interval {start}-{end}"));
        }
        regions
            .entry(chrom.to_vec())
            .or_default()
            .push((start + 1, end + 1));
        Ok(())
    })?;
    let regions: AccuracySpans = regions.into_iter().map(|(c, v)| (c, merge(v))).collect();
    let used: AccuracySpans = used.into_iter().map(|(c, v)| (c, merge(v))).collect();
    let bases: u64 = regions
        .values()
        .flatten()
        .map(|&(start, end)| end - start)
        .sum();
    // Oversample the entire confident genome to leave room for rejected sites.
    let mut stride = (bases / (wanted as u64).saturating_mul(4)).max(1);
    let candidates = loop {
        let mut remainder = 0;
        let mut candidates = Vec::new();
        for (chrom, intervals) in &regions {
            let row = &index[chrom];
            for &(start, end) in intervals {
                let len = end - start;
                let first = (stride - remainder) % stride;
                remainder = (remainder + len) % stride;
                for offset in (first..len).step_by(stride as usize) {
                    let p = start + offset;
                    if p - start < 20
                        || end - p <= 20
                        || used.get(chrom).is_some_and(|v| inside(v, p))
                    {
                        continue;
                    }
                    let zero = p - 1;
                    let at = (zero / row.line_bases)
                        .checked_mul(row.line_bytes)
                        .and_then(|i| row.offset.checked_add(i))
                        .and_then(|i| i.checked_add(zero % row.line_bases))
                        .ok_or_else(|| format!("{reference}: invalid FASTA offset"))?;
                    let mut base = [0];
                    fasta
                        .read_exact_at(&mut base, at)
                        .map_err(|e| format!("{reference}: {e}"))?;
                    let reference = base[0].to_ascii_uppercase();
                    let alternate = match reference {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        b'T' => b'A',
                        _ => continue,
                    };
                    candidates.push(AccuracyFalseSnv {
                        chrom: chrom.clone(),
                        position: p,
                        reference,
                        alternate,
                    });
                }
            }
        }
        if candidates.len() >= wanted {
            break candidates;
        }
        if stride == 1 {
            return Err(format!(
                "{bed}: found {} unused sites for {wanted} false calls",
                candidates.len()
            ));
        }
        stride /= 2;
    };
    let available = candidates.len();
    Ok(candidates
        .into_iter()
        .enumerate()
        .filter_map(|(index, record)| {
            ((index + 1) * wanted / available > index * wanted / available).then_some(record)
        })
        .collect())
}

pub(super) fn accuracy_controls(args: &[String], out: &mut dyn Write) -> Result<(), String> {
    let [query, annotation, truth, bed, reference, removed, added] = args else {
        return Err("expected seven accuracy control paths".into());
    };
    // Require different files for the two outputs and all their inputs.
    let output_path = |name: &str| -> Result<PathBuf, String> {
        let p = resolve_destination(Path::new(name))?;
        let parent = p
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let parent = parent.canonicalize().map_err(|e| format!("{name}: {e}"))?;
        Ok(parent.join(p.file_name().ok_or("missing output file name")?))
    };
    let (removed, added) = (output_path(removed)?, output_path(added)?);
    let manifest = removed.with_file_name(ACCURACY_CONTROLS_MANIFEST);
    let fai = format!("{reference}.fai");
    for input in [query.as_str(), annotation, truth, bed, reference, &fai] {
        let path = Path::new(input)
            .canonicalize()
            .map_err(|e| format!("{input}: {e}"))?;
        if path == removed
            || path == added
            || path == manifest
            || removed == added
            || added == manifest
            || removed == manifest
        {
            return Err("control output paths must differ from each other and all inputs".into());
        }
    }
    // The manifest marks a complete pair. Remove the last one before either
    // control changes, so a run that stops half way leaves none to trust.
    match fs::remove_file(&manifest) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(format!("{}: {e}", manifest.display())),
    }

    let (tp_snps, tp, assessed) = accuracy_decisions(annotation)?;
    let to_remove = tp / 100;
    let to_add = usize::try_from(assessed / 100).map_err(|e| e.to_string())?;
    if to_remove == 0 || to_add == 0 {
        return Err("accuracy controls require at least 100 assessed true calls".into());
    }
    let mut used = AccuracySpans::new();
    let mut eligible = 0u64;
    let mut header = false;
    let matches = |fields: &[&[u8]], position| {
        fields[6] == b"PASS"
            && accuracy_snp(fields, 9, position).is_some_and(|snp| {
                tp_snps
                    .get(fields[0])
                    .is_some_and(|snps| snps.contains(&snp))
            })
    };
    accuracy_vcf(query, |line| {
        if line.starts_with(b"#CHROM\t") {
            header = accuracy_vcf_fields(line, query)?.len() == 10;
        }
        if line.starts_with(b"#") {
            return Ok(());
        }
        let fields = accuracy_vcf_fields(line, query)?;
        if !header || fields.len() != 10 {
            return Err(format!("{query}: expected a VCF with exactly one sample"));
        }
        let position = pos(fields[1], query)?;
        eligible += u64::from(matches(&fields, position));
        accuracy_exclude(&mut used, &fields, position);
        Ok(())
    })?;
    if eligible < to_remove {
        return Err(format!(
            "{query}: {eligible} confirmed SNVs for {to_remove} removals"
        ));
    }
    accuracy_vcf(truth, |line| {
        if !line.starts_with(b"#") {
            let fields = accuracy_vcf_fields(line, truth)?;
            accuracy_exclude(&mut used, &fields, pos(fields[1], truth)?);
        }
        Ok(())
    })?;
    let novel = accuracy_false_sites(bed, reference, used, to_add)?;

    let (drop_output, drop_file) = PendingOutput::new(&removed)?;
    let (add_output, add_file) = PendingOutput::new(&added)?;
    let (mut drop_writer, mut add_writer) = (BufWriter::new(drop_file), BufWriter::new(add_file));
    let mut seen = 0u64;
    let mut dropped = 0u64;
    let werr = |e: std::io::Error| e.to_string();
    accuracy_vcf(query, |line| {
        let mut remove = false;
        if !line.starts_with(b"#") {
            let fields = accuracy_vcf_fields(line, query)?;
            if matches(&fields, pos(fields[1], query)?) {
                seen += 1;
                remove = seen * to_remove / eligible > dropped;
                dropped += u64::from(remove);
            }
        }
        if !remove {
            drop_writer
                .write_all(line)
                .and_then(|()| drop_writer.write_all(b"\n"))
                .map_err(werr)?;
        }
        add_writer
            .write_all(line)
            .and_then(|()| add_writer.write_all(b"\n"))
            .map_err(werr)
    })?;
    if dropped != to_remove || seen != eligible {
        return Err(format!(
            "{query}: number of matching records changed while writing controls"
        ));
    }
    for AccuracyFalseSnv {
        chrom,
        position,
        reference,
        alternate,
    } in novel
    {
        let chrom = std::str::from_utf8(&chrom).expect("strict BED reader");
        writeln!(
            add_writer,
            "{chrom}\t{position}\t.\t{}\t{}\t99\tPASS\t.\tGT\t0/1",
            char::from(reference),
            char::from(alternate)
        )
        .map_err(werr)?;
    }
    drop_writer.flush().map_err(werr)?;
    add_writer.flush().map_err(werr)?;
    drop_output.commit()?;
    add_output.commit()?;
    let mut listing = String::new();
    for path in [&removed, &added] {
        listing.push_str(&format_sha256_record(&file_sha256(path)?, path));
    }
    publish(&manifest, listing.as_bytes())?;
    writeln!(out, "Removed {dropped} of {tp} true calls. Added {to_add} false calls to {assessed} assessed calls.").map_err(werr)
}

/// The file `accuracy-controls` writes beside REMOVE.vcf once both controls are in place.
const ACCURACY_CONTROLS_MANIFEST: &str = "accuracy-controls.sha256";

/// Formats one `sha256sum`-compatible checksum line, escaping `\` and line
/// breaks with the leading `\` prefix only when needed so ordinary paths stay
/// byte-identical.
fn format_sha256_record(digest: &str, path: &Path) -> String {
    let display = path.display().to_string();
    if display.contains(['\\', '\n', '\r']) {
        let mut escaped = String::with_capacity(display.len());
        for ch in display.chars() {
            match ch {
                '\\' => escaped.push_str("\\\\"),
                '\n' => escaped.push_str("\\n"),
                '\r' => escaped.push_str("\\r"),
                _ => escaped.push(ch),
            }
        }
        format!("\\{digest}  {escaped}\n")
    } else {
        format!("{digest}  {display}\n")
    }
}

fn file_sha256(path: &Path) -> Result<String, String> {
    use sha2::{Digest, Sha256};
    use std::io::Read;
    let mut file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = vec![0u8; 1 << 16];
    loop {
        let n = file
            .read(&mut buffer)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect())
}
