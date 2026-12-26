//! `og prs sites`: streaming gVCF-to-panel-sites extractor for PRS
//! (`PRS_SCORE_SITES`).
//!
//! Replaces `bcftools convert --gvcf2vcf` (which expands entire multi-kilobase
//! reference blocks base by base before filtering to target positions) with a
//! single streaming pass over the gVCF that fetches reference bases only for
//! requested target positions inside passing reference blocks.
//!
//! Filtering rules (matching `scripts/lib/gvcf-panel-sites.sh`, plus
//! single-site DeepVariant `RefCall` `0/0` support):
//! - Exactly one sample column on `#CHROM` (10 tab-separated columns).
//! - Every kept record has a fully called `GT` matching `^[0-9]+([/|][0-9]+)*$`
//!   (no missing `.` alleles; haploid and phased calls supported) and no failed
//!   `FORMAT/FT` (absent, `.`, or `PASS`).
//! - Standard reference blocks (`ALT` in `{".", "<*>", "<NON_REF>", "<X>"}`,
//!   `FILTER` in `{"PASS", "."}`): require `GT` all `0`, `GQ >= 20`, and
//!   `MIN_DP >= 10` (no fallback to `DP`). Emits one 1-bp record per target
//!   site in `[POS, END]` with the FASTA reference base, `END` stripped from
//!   `INFO`, and unused symbolic `ALT` trimmed to `.`.
//! - Single-site DeepVariant `RefCall` (`FILTER == "RefCall"`, no multi-base
//!   `END > POS`, `REF.len() == 1`): require `GT` all `0`, `GQ >= 20`, and
//!   depth `>= 10` (`MIN_DP` when present in `FORMAT`, else `DP` when `MIN_DP`
//!   is absent from `FORMAT`; explicit `MIN_DP=.` does not fall back), and not
//!   overlapped by any prior non-reference record on the same chromosome (e.g.
//!   a heterozygous deletion spanning `POS`). Emits at `POS` when requested,
//!   trimming unused `ALT` alleles to `.`.
//! - Passing variant calls (non-block `ALT`, `FILTER` in `{"PASS", "."}`):
//!   emitted once at `POS` when `POS` is a target site (matching `bcftools
//!   view -T`), trimming unused `ALT` alleles and remapping `GT` and
//!   `Number=A`/`R`/`G` `FORMAT` fields (non-`END` `INFO` fields are preserved
//!   verbatim).

use og_intervals::fasta::Indexed;
use og_io::{AtomicFile, Lines, Utf8};
use std::collections::HashMap;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Minimum genotype quality for reference blocks and single-site `RefCall`.
pub const MIN_REF_GQ: u64 = 20;
/// Minimum read depth (`MIN_DP`, or `DP` on single-site `RefCall` without
/// `MIN_DP`) for reference calls.
pub const MIN_REF_DP: u64 = 10;

/// Command-line arguments for `og prs sites`.
#[derive(Debug, Default)]
pub struct SitesArgs {
    pub reference: PathBuf,
    pub reference_fai: Option<PathBuf>,
    pub sites: PathBuf,
    pub gvcf: PathBuf,
    pub out: Option<PathBuf>,
}

impl SitesArgs {
    pub fn parse(argv: &[String]) -> Result<SitesArgs, String> {
        let mut a = SitesArgs::default();
        let (mut reference, mut sites, mut gvcf) = (None, None, None);
        let mut it = argv.iter();
        while let Some(arg) = it.next() {
            let (key, inline) = match arg.split_once('=') {
                Some((k, v)) if k.starts_with("--") => (k, Some(v.to_owned())),
                _ => (arg.as_str(), None),
            };
            let mut value = || {
                inline
                    .clone()
                    .or_else(|| it.next().cloned())
                    .ok_or_else(|| format!("argument {key}: expected one argument"))
            };
            match key {
                "--reference" => reference = Some(PathBuf::from(value()?)),
                "--reference-fai" => {
                    a.reference_fai =
                        Some(PathBuf::from(value()?)).filter(|p| !p.as_os_str().is_empty())
                }
                "--sites" => sites = Some(PathBuf::from(value()?)),
                "--gvcf" => gvcf = Some(PathBuf::from(value()?)),
                "--out" => {
                    a.out = Some(PathBuf::from(value()?)).filter(|p| !p.as_os_str().is_empty())
                }
                _ => return Err(format!("unrecognized arguments: {arg}")),
            }
        }
        let missing: Vec<&str> = [
            ("--reference", reference.is_none()),
            ("--sites", sites.is_none()),
            ("--gvcf", gvcf.is_none()),
        ]
        .into_iter()
        .filter_map(|(k, m)| m.then_some(k))
        .collect();
        if !missing.is_empty() {
            return Err(format!(
                "the following arguments are required: {}",
                missing.join(", ")
            ));
        }
        a.reference = reference.unwrap_or_default();
        a.sites = sites.unwrap_or_default();
        a.gvcf = gvcf.unwrap_or_default();
        Ok(a)
    }
}

/// Sorted, deduplicated 1-based target positions per chromosome.
#[derive(Debug, Default)]
pub struct SiteMap {
    by_chrom: HashMap<String, Vec<u64>>,
}

impl SiteMap {
    pub fn from_reader(input: impl BufRead) -> Result<SiteMap, String> {
        let mut by_chrom: HashMap<String, Vec<u64>> = HashMap::new();
        let mut lines = Lines::new(input, Utf8::Strict);
        let mut line = String::new();
        let mut lineno = 0u64;
        while lines
            .read_line(&mut line)
            .map_err(|e| format!("reading sites: {e}"))?
        {
            lineno += 1;
            let trimmed = line.trim_end_matches(['\n', '\r']);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut cols = trimmed.split('\t');
            let Some(chrom) = cols.next().filter(|s| !s.is_empty()) else {
                return Err(format!("sites line {lineno}: missing chromosome"));
            };
            let Some(pos_str) = cols.next() else {
                return Err(format!("sites line {lineno}: missing position"));
            };
            let pos = pos_str
                .parse::<u64>()
                .ok()
                .filter(|&p| p >= 1)
                .ok_or_else(|| format!("sites line {lineno}: invalid position '{pos_str}'"))?;
            by_chrom.entry(chrom.to_owned()).or_default().push(pos);
        }
        for positions in by_chrom.values_mut() {
            positions.sort_unstable();
            positions.dedup();
        }
        Ok(SiteMap { by_chrom })
    }

    pub fn load(path: &Path) -> Result<SiteMap, String> {
        let reader = og_io::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Self::from_reader(reader)
    }

    fn slice_in_range(&self, chrom: &str, start: u64, end: u64) -> &[u64] {
        let Some(positions) = self.by_chrom.get(chrom) else {
            return &[];
        };
        if start > end || positions.is_empty() {
            return &[];
        }
        let lo = positions.partition_point(|&p| p < start);
        let hi = positions.partition_point(|&p| p <= end);
        &positions[lo..hi]
    }

    fn contains(&self, chrom: &str, pos: u64) -> bool {
        self.by_chrom
            .get(chrom)
            .is_some_and(|positions| positions.binary_search(&pos).is_ok())
    }
}

/// Counts of emitted records by class.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct ExtractStats {
    pub records_read: u64,
    pub ref_blocks_emitted: u64,
    pub refcall_emitted: u64,
    pub variants_emitted: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NumberKind {
    /// One value per ALT allele (`Number=A`).
    Alt,
    /// One value per allele including REF (`Number=R`).
    RefAndAlt,
    /// One value per genotype (`Number=G`).
    Genotype,
    Other,
}

fn parse_format_header(line: &str) -> Option<(String, NumberKind)> {
    let body = line.strip_prefix("##FORMAT=<")?.strip_suffix('>')?;
    let mut id = None;
    let mut number = NumberKind::Other;
    for part in body.split(',') {
        if let Some(v) = part.strip_prefix("ID=") {
            id = Some(v.to_owned());
        } else if let Some(v) = part.strip_prefix("Number=") {
            number = match v {
                "A" => NumberKind::Alt,
                "R" => NumberKind::RefAndAlt,
                "G" => NumberKind::Genotype,
                _ => NumberKind::Other,
            };
        }
    }
    id.map(|k| (k, number))
}

fn parse_uint(s: &str) -> Option<u64> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<u64>().ok()
}

fn parse_info_end(info: &str) -> Option<u64> {
    if info == "." || info.is_empty() {
        return None;
    }
    for part in info.split(';') {
        if let Some(val) = part.strip_prefix("END=") {
            return parse_uint(val);
        }
    }
    None
}

fn strip_info_end(info: &str) -> String {
    if info == "." || info.is_empty() {
        return ".".to_owned();
    }
    let kept: Vec<&str> = info
        .split(';')
        .filter(|part| !part.is_empty() && !part.starts_with("END="))
        .collect();
    if kept.is_empty() {
        ".".to_owned()
    } else {
        kept.join(";")
    }
}

fn is_symbolic_placeholder(allele: &str) -> bool {
    matches!(allele, "." | "<*>" | "<NON_REF>" | "<X>")
}

fn is_ref_block_alt(alt_str: &str, alts: &[&str]) -> bool {
    alt_str == "." || (!alts.is_empty() && alts.iter().all(|&a| is_symbolic_placeholder(a)))
}

/// Parsed called genotype preserving allele order and phasing separators.
struct ParsedGt {
    alleles: Vec<usize>,
    seps: Vec<char>,
}

impl ParsedGt {
    fn parse(gt: &str, max_allele: usize) -> Option<ParsedGt> {
        if gt.is_empty() {
            return None;
        }
        let mut alleles = Vec::new();
        let mut seps = Vec::new();
        let mut start = 0usize;
        for (idx, ch) in gt.char_indices() {
            if ch == '/' || ch == '|' {
                let a = parse_uint(&gt[start..idx])? as usize;
                if a > max_allele {
                    return None;
                }
                alleles.push(a);
                seps.push(ch);
                start = idx + 1;
            }
        }
        let a = parse_uint(&gt[start..])? as usize;
        if a > max_allele {
            return None;
        }
        alleles.push(a);
        Some(ParsedGt { alleles, seps })
    }

    fn is_all_ref(&self) -> bool {
        self.alleles.iter().all(|&a| a == 0)
    }

    /// Sorted unique non-zero allele indices used by this genotype.
    fn used_alts(&self) -> Vec<usize> {
        let mut used: Vec<usize> = self.alleles.iter().copied().filter(|&a| a > 0).collect();
        used.sort_unstable();
        used.dedup();
        used
    }

    fn remap(&self, kept_alts: &[usize]) -> String {
        let mut out = String::new();
        for (i, &a) in self.alleles.iter().enumerate() {
            if i > 0 {
                out.push(self.seps[i - 1]);
            }
            if a == 0 {
                out.push('0');
            } else {
                let new_idx = kept_alts
                    .binary_search(&a)
                    .expect("used allele present in kept_alts")
                    + 1;
                out.push_str(&new_idx.to_string());
            }
        }
        out
    }
}

fn trim_format_value(
    kind: NumberKind,
    val: &str,
    n_orig_alts: usize,
    kept_alts: &[usize],
    ploidy: usize,
) -> String {
    if val.is_empty() || val == "." {
        return val.to_owned();
    }
    match kind {
        NumberKind::Other => val.to_owned(),
        NumberKind::Alt => {
            if kept_alts.is_empty() {
                return ".".to_owned();
            }
            let parts: Vec<&str> = val.split(',').collect();
            if parts.len() != n_orig_alts {
                return val.to_owned();
            }
            kept_alts
                .iter()
                .map(|&a| parts[a - 1])
                .collect::<Vec<_>>()
                .join(",")
        }
        NumberKind::RefAndAlt => {
            let parts: Vec<&str> = val.split(',').collect();
            if parts.len() != n_orig_alts + 1 {
                return val.to_owned();
            }
            let mut out = Vec::with_capacity(1 + kept_alts.len());
            out.push(parts[0]);
            for &a in kept_alts {
                out.push(parts[a]);
            }
            out.join(",")
        }
        NumberKind::Genotype => {
            let parts: Vec<&str> = val.split(',').collect();
            let mut kept_all = Vec::with_capacity(1 + kept_alts.len());
            kept_all.push(0usize);
            kept_all.extend_from_slice(kept_alts);
            if ploidy == 2 {
                let n = n_orig_alts + 1;
                if parts.len() != n * (n + 1) / 2 {
                    return val.to_owned();
                }
                let mut out = Vec::with_capacity(kept_all.len() * (kept_all.len() + 1) / 2);
                for (ki, &b) in kept_all.iter().enumerate() {
                    for &a in &kept_all[..=ki] {
                        let idx = b * (b + 1) / 2 + a;
                        out.push(parts[idx]);
                    }
                }
                out.join(",")
            } else if ploidy == 1 {
                if parts.len() != n_orig_alts + 1 {
                    return val.to_owned();
                }
                kept_all
                    .iter()
                    .map(|&a| parts[a])
                    .collect::<Vec<_>>()
                    .join(",")
            } else {
                // No genotype order here for three copies or more: a missing
                // value is valid, a vector of the untrimmed ALTs is not.
                ".".to_owned()
            }
        }
    }
}

fn rewrite_sample(
    format: &str,
    sample: &str,
    gt: &ParsedGt,
    n_orig_alts: usize,
    kept_alts: &[usize],
    format_numbers: &HashMap<String, NumberKind>,
) -> String {
    let trimmed_alts = kept_alts.len() < n_orig_alts;
    if !trimmed_alts {
        return sample.to_owned();
    }
    let keys: Vec<&str> = format.split(':').collect();
    let vals: Vec<&str> = sample.split(':').collect();
    let mut out = Vec::with_capacity(vals.len());
    for (i, &val) in vals.iter().enumerate() {
        let key = keys.get(i).copied().unwrap_or("");
        if key == "GT" {
            out.push(gt.remap(kept_alts));
        } else {
            let kind = format_numbers
                .get(key)
                .copied()
                .unwrap_or(NumberKind::Other);
            out.push(trim_format_value(
                kind,
                val,
                n_orig_alts,
                kept_alts,
                gt.alleles.len(),
            ));
        }
    }
    out.join(":")
}

/// Returns true when the sample's `GT` contains at least one non-zero
/// (non-reference) allele index, including partial genotypes like `./1`.
fn gt_has_nonref_allele(format: &str, sample: &str) -> bool {
    let gt = if format == "GT" || format.starts_with("GT:") {
        sample.split(':').next()
    } else {
        format
            .split(':')
            .zip(sample.split(':'))
            .find_map(|(k, v)| (k == "GT").then_some(v))
    };
    let Some(gt) = gt else {
        return false;
    };
    gt.split(['/', '|'])
        .any(|tok| parse_uint(tok).is_some_and(|a| a > 0))
}

fn format_alt(orig_alts: &[&str], kept_alts: &[usize]) -> String {
    if kept_alts.is_empty() {
        ".".to_owned()
    } else {
        kept_alts
            .iter()
            .map(|&a| orig_alts[a - 1])
            .collect::<Vec<_>>()
            .join(",")
    }
}

/// Streams a single-sample gVCF from `input` and writes eligible records at
/// `sites` to `out` as plain VCF.
pub fn extract_sites_stream<R: BufRead>(
    fasta: &mut Indexed,
    sites: &SiteMap,
    input: R,
    out: &mut dyn Write,
) -> Result<ExtractStats, String> {
    let mut lines = Lines::new(input, Utf8::Strict);
    let mut line = String::new();
    let mut saw_header = false;
    let mut format_numbers: HashMap<String, NumberKind> = HashMap::new();
    let mut stats = ExtractStats::default();
    let mut lineno = 0u64;
    let mut current_chrom = String::new();
    let mut furthest_nonref_end: u64 = 0;

    while lines
        .read_line(&mut line)
        .map_err(|e| format!("reading gVCF: {e}"))?
    {
        lineno += 1;
        let trimmed = line.trim_end_matches(['\n', '\r']);
        if trimmed.starts_with("##") {
            if let Some((id, kind)) = parse_format_header(trimmed) {
                format_numbers.insert(id, kind);
            }
            writeln!(out, "{trimmed}").map_err(|e| format!("writing VCF: {e}"))?;
            continue;
        }
        if trimmed.starts_with("#CHROM") {
            let ncols = trimmed.split('\t').count();
            if ncols != 10 {
                return Err("gVCF site extraction requires exactly one sample".to_owned());
            }
            saw_header = true;
            writeln!(out, "{trimmed}").map_err(|e| format!("writing VCF: {e}"))?;
            continue;
        }
        if !saw_header {
            return Err("gVCF has no #CHROM header line".to_owned());
        }
        if trimmed.is_empty() {
            continue;
        }

        stats.records_read += 1;

        let mut cols = trimmed.split('\t');
        let chrom = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing CHROM"))?;
        if !sites.by_chrom.contains_key(chrom) {
            continue;
        }
        let pos_str = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing POS"))?;
        let id = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing ID"))?;
        let ref_str = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing REF"))?;
        let alt_str = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing ALT"))?;
        let qual = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing QUAL"))?;
        let filter = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing FILTER"))?;
        let info = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing INFO"))?;
        let format = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing FORMAT"))?;
        let sample = cols
            .next()
            .ok_or_else(|| format!("gVCF line {lineno}: missing sample column"))?;
        if cols.next().is_some() {
            return Err("gVCF site extraction requires exactly one sample".to_owned());
        }

        if chrom != current_chrom {
            current_chrom.clear();
            current_chrom.push_str(chrom);
            furthest_nonref_end = 0;
        }

        let pos = parse_uint(pos_str)
            .filter(|&p| p >= 1)
            .ok_or_else(|| format!("gVCF line {lineno}: invalid POS '{pos_str}'"))?;
        let end_val = parse_info_end(info);
        let orig_alts: Vec<&str> = if alt_str == "." {
            Vec::new()
        } else {
            alt_str.split(',').collect()
        };
        let block_alt = is_ref_block_alt(alt_str, &orig_alts);

        // Track the furthest reference end covered by any prior non-ref
        // record on this chromosome (including records outside `sites` or with
        // non-PASS FILTER), so a downstream single-site `RefCall` inside a
        // heterozygous deletion never emits a confident `0/0`.
        if !block_alt && gt_has_nonref_allele(format, sample) {
            let ref_end = pos.saturating_add((ref_str.len() as u64).saturating_sub(1));
            let rec_end = end_val.map_or(ref_end, |e| e.max(ref_end));
            furthest_nonref_end = furthest_nonref_end.max(rec_end);
        }

        let is_pass = matches!(filter, "PASS" | ".");
        let is_refcall = filter == "RefCall";
        if !is_pass && !is_refcall {
            continue;
        }

        // Quick spatial check before parsing remaining FORMAT tags.
        let matching_sites: &[u64] = if is_refcall {
            let has_multibase_end = end_val.is_some_and(|e| e > pos);
            let malformed_end = end_val.is_some_and(|e| e < pos);
            if has_multibase_end
                || malformed_end
                || ref_str.len() != 1
                || pos <= furthest_nonref_end
                || !sites.contains(chrom, pos)
            {
                continue;
            }
            &[]
        } else if block_alt {
            // Reject malformed reference blocks where END < POS (matches bcftools).
            if end_val.is_some_and(|e| e < pos) {
                continue;
            }
            let block_end = end_val.unwrap_or(pos);
            let slice = sites.slice_in_range(chrom, pos, block_end);
            if slice.is_empty() {
                continue;
            }
            slice
        } else {
            // Passing variants match on exact POS only (matches bcftools view -T).
            if !sites.contains(chrom, pos) {
                continue;
            }
            &[]
        };

        // Parse required FORMAT tags.
        let mut gt_str: Option<&str> = None;
        let mut gq_str: Option<&str> = None;
        let mut min_dp_present = false;
        let mut min_dp_str: Option<&str> = None;
        let mut dp_str: Option<&str> = None;
        let mut ft_str: Option<&str> = None;

        for (k, v) in format.split(':').zip(sample.split(':')) {
            match k {
                "GT" => gt_str = Some(v),
                "GQ" => gq_str = Some(v),
                "MIN_DP" => {
                    min_dp_present = true;
                    min_dp_str = Some(v);
                }
                "DP" => dp_str = Some(v),
                "FT" => ft_str = Some(v),
                _ => {}
            }
        }
        // Also detect MIN_DP present in FORMAT even if sample omitted trailing values.
        if !min_dp_present && format.split(':').any(|k| k == "MIN_DP") {
            min_dp_present = true;
        }

        if ft_str.is_some_and(|ft| !matches!(ft, "" | "." | "PASS")) {
            continue;
        }
        let Some(gt) = gt_str.and_then(|s| ParsedGt::parse(s, orig_alts.len())) else {
            continue;
        };

        if is_refcall {
            // Single-site DeepVariant RefCall 0/0 record.
            if !gt.is_all_ref() {
                continue;
            }
            if gq_str.and_then(parse_uint).is_none_or(|g| g < MIN_REF_GQ) {
                continue;
            }
            let depth = if min_dp_present {
                min_dp_str.and_then(parse_uint)
            } else {
                dp_str.and_then(parse_uint)
            };
            if depth.is_none_or(|d| d < MIN_REF_DP) {
                continue;
            }
            let new_sample =
                rewrite_sample(format, sample, &gt, orig_alts.len(), &[], &format_numbers);
            writeln!(
                out,
                "{chrom}\t{pos}\t{id}\t{ref_str}\t.\t{qual}\t{filter}\t{info}\t{format}\t{new_sample}"
            )
            .map_err(|e| format!("writing VCF: {e}"))?;
            stats.refcall_emitted += 1;
        } else if block_alt {
            // Standard reference block: GQ >= 20 and MIN_DP >= 10, no DP fallback.
            if !gt.is_all_ref() {
                continue;
            }
            if gq_str.and_then(parse_uint).is_none_or(|g| g < MIN_REF_GQ) {
                continue;
            }
            if min_dp_str
                .and_then(parse_uint)
                .is_none_or(|d| d < MIN_REF_DP)
            {
                continue;
            }
            let clean_info = strip_info_end(info);
            let new_sample =
                rewrite_sample(format, sample, &gt, orig_alts.len(), &[], &format_numbers);
            for &site_pos in matching_sites {
                let base = fasta
                    .base(chrom, site_pos - 1)
                    .map_err(|e| format!("reading reference at {chrom}:{site_pos}: {e}"))?
                    .ok_or_else(|| format!("reference has no base at {chrom}:{site_pos}"))?;
                let ref_base = char::from(base);
                writeln!(
                    out,
                    "{chrom}\t{site_pos}\t{id}\t{ref_base}\t.\t{qual}\t{filter}\t{clean_info}\t{format}\t{new_sample}"
                )
                .map_err(|e| format!("writing VCF: {e}"))?;
                stats.ref_blocks_emitted += 1;
            }
        } else {
            // Passing variant call: emit once at POS with unused ALT alleles trimmed.
            let kept_alts = gt.used_alts();
            let new_alt = format_alt(&orig_alts, &kept_alts);
            let new_sample = rewrite_sample(
                format,
                sample,
                &gt,
                orig_alts.len(),
                &kept_alts,
                &format_numbers,
            );
            writeln!(
                out,
                "{chrom}\t{pos}\t{id}\t{ref_str}\t{new_alt}\t{qual}\t{filter}\t{info}\t{format}\t{new_sample}"
            )
            .map_err(|e| format!("writing VCF: {e}"))?;
            stats.variants_emitted += 1;
        }
    }

    if !saw_header {
        return Err("gVCF has no #CHROM header line".to_owned());
    }
    Ok(stats)
}

/// Opens the reference FASTA, target sites, and gVCF, then streams extracted
/// sites into `out`.
pub fn extract_sites(args: &SitesArgs, out: &mut dyn Write) -> Result<ExtractStats, String> {
    let mut fasta = match &args.reference_fai {
        Some(fai) => Indexed::with_index(&args.reference, fai),
        None => Indexed::open(&args.reference),
    }
    .map_err(|e| format!("reference {}: {e}", args.reference.display()))?;
    let sites = SiteMap::load(&args.sites)?;
    let input = og_io::bgzf::open(&args.gvcf, og_io::bgzf::workers())
        .map_err(|e| format!("{}: {e}", args.gvcf.display()))?;
    extract_sites_stream(&mut fasta, &sites, input, out)
}

/// Entry point for `og prs sites`. Returns 0 on success, 2 on bad CLI args,
/// 1 on runtime/input error.
pub fn cli(argv: &[String]) -> u8 {
    let args = match SitesArgs::parse(argv) {
        Ok(a) => a,
        Err(msg) => {
            eprintln!("ERROR: og prs sites: {msg}");
            return 2;
        }
    };
    let result = match &args.out {
        Some(path) if path != Path::new("-") => match AtomicFile::create(path) {
            Ok(mut af) => {
                let r = extract_sites(&args, &mut af);
                match r {
                    Ok(stats) => af
                        .commit()
                        .map(|()| stats)
                        .map_err(|e| format!("{}: {e}", path.display())),
                    Err(e) => Err(e),
                }
            }
            Err(e) => Err(format!("{}: {e}", path.display())),
        },
        _ => {
            let stdout = io::stdout();
            let mut writer = BufWriter::with_capacity(1 << 16, stdout.lock());
            let r = extract_sites(&args, &mut writer);
            match r {
                Ok(stats) => writer
                    .flush()
                    .map(|()| stats)
                    .map_err(|e| format!("flushing stdout: {e}")),
                Err(e) => Err(e),
            }
        }
    };
    match result {
        Ok(_) => 0,
        Err(msg) => {
            eprintln!("ERROR: {msg}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    struct TempDir(PathBuf);

    impl TempDir {
        fn new(tag: &str) -> Self {
            TempDir(og_io::scratch::new_dir(&format!("og-prs-sites-{tag}")))
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    fn write_fasta(dir: &Path, name: &str, chrom: &str, seq: &str) -> PathBuf {
        let fa = dir.join(name);
        let body = format!(">{chrom}\n{seq}\n");
        fs::write(&fa, &body).unwrap();
        let offset = chrom.len() + 2;
        let fai = format!(
            "{chrom}\t{}\t{offset}\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        );
        fs::write(fa.with_extension("fa.fai"), fai).unwrap();
        fa
    }

    fn data_rows(vcf: &str) -> Vec<Vec<String>> {
        vcf.lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty())
            .map(|l| l.split('\t').map(str::to_owned).collect())
            .collect()
    }

    #[test]
    fn matches_gvcf_pass_gate_boundary_fixture_exactly() {
        // Exact fixture from tests/e2e/gvcf-pass-gate.sh lines 140-166.
        let dir = TempDir::new("gate");
        let fa = write_fasta(&dir.0, "ref-c.fa", "chr1", &"C".repeat(100));
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites_text: String = (1..=36).map(|p| format!("chr1\t{p}\n")).collect();
        let sites = SiteMap::from_reader(io::Cursor::new(sites_text)).unwrap();

        let gvcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=LowQual,Description=\"Failed call\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Block end\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum block depth\">
##FORMAT=<ID=MED_DP,Number=1,Type=Integer,Description=\"Median block depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC
chr1\t1\t.\tC\t<*>\t.\t.\tEND=3\tGT:GQ:MIN_DP\t0/0:60:0
chr1\t4\t.\tC\t<*>\t.\t.\tEND=6\tGT:GQ:DP:MED_DP\t0/0:60:30:30
chr1\t7\t.\tC\t<*>\t.\t.\tEND=9\tGT:GQ:MIN_DP\t0/0:20:9
chr1\t10\t.\tC\t<*>\t.\t.\tEND=12\tGT:GQ:MIN_DP\t0/0:20:10
chr1\t13\t.\tC\t<*>\t.\t.\tEND=15\tGT:GQ:MIN_DP\t0/0:19:30
chr1\t16\t.\tC\t<*>\t.\t.\tEND=18\tGT:MIN_DP\t0/0:30
chr1\t19\t.\tC\t<*>\t.\t.\tEND=21\tGT:GQ:MIN_DP\t./.:60:30
chr1\t22\t.\tC\tT,<*>\t.\tPASS\t.\tGT:GQ:DP\t0/1:19:1
chr1\t23\t.\tC\t<*>\t.\t.\tEND=24\tGT:GQ:MIN_DP\t0:20:10
chr1\t26\t.\tC\t<*>\t.\t.\t.\tGT:GQ:MIN_DP\t0|0:20:10
chr1\t27\t.\tC\t<*>\t.\tLowQual\tEND=29\tGT:GQ:MIN_DP\t0/0:60:30
chr1\t30\t.\tC\t<*>\t.\t.\tEND=33\tGT:GQ:MIN_DP\t0/0:50:20
chr1\t34\t.\tC\t<*>\t.\t.\t.\tGT:GQ:MIN_DP:DP\t0/0:50:.:30
chr1\t35\t.\tC\t<*>\t.\t.\t.\tGT:GQ:MIN_DP\t1:60:30
chr1\t36\t.\tC\t<*>\t.\t.\t.\tGT:GQ:MIN_DP\t0/.:60:30
";
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        let positions: Vec<&str> = rows.iter().map(|r| r[1].as_str()).collect();
        assert_eq!(
            positions,
            vec![
                "10", "11", "12", "22", "23", "24", "26", "30", "31", "32", "33"
            ]
        );
        assert_eq!(stats.ref_blocks_emitted, 10);
        assert_eq!(stats.variants_emitted, 1);
        assert_eq!(stats.refcall_emitted, 0);

        // Verify trimmed ALT, stripped INFO/END, and preserved FORMAT/SAMPLE.
        let summary: Vec<String> = rows
            .iter()
            .map(|r| format!("{}:{}:{}:{}:{}", r[1], r[3], r[4], r[7], r[9]))
            .collect();
        assert_eq!(
            summary,
            vec![
                "10:C:.:.:0/0:20:10",
                "11:C:.:.:0/0:20:10",
                "12:C:.:.:0/0:20:10",
                "22:C:T:.:0/1:19:1",
                "23:C:.:.:0:20:10",
                "24:C:.:.:0:20:10",
                "26:C:.:.:0|0:20:10",
                "30:C:.:.:0/0:50:20",
                "31:C:.:.:0/0:50:20",
                "32:C:.:.:0/0:50:20",
                "33:C:.:.:0/0:50:20",
            ]
        );
    }

    #[test]
    fn block_endpoint_and_mid_info_end_and_fasta_bases() {
        let dir = TempDir::new("bounds");
        // Distinct bases at positions 1..=20 so we verify exact FASTA lookup.
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", "ACGTACGTACGTACGTACGT");
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites = SiteMap::from_reader(io::Cursor::new("chr1\t5\nchr1\t10\nchr1\t11\n")).unwrap();
        let gvcf = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tA\t<*>\t.\t.\tEND=4\tGT:GQ:MIN_DP\t0/0:40:20
chr1\t5\t.\tA\t<*>\t.\t.\tTAG=1;END=10;TAIL=2\tGT:GQ:MIN_DP\t0/0:40:20
";
        let mut out = Vec::new();
        extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        // Position 5 is first base of second block (END=4 ended 1 bp before 5);
        // position 10 is exact end of second block (mid-INFO END=10);
        // position 11 is 1 bp past END=10 so excluded.
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0][1], "5");
        assert_eq!(rows[0][3], "A");
        assert_eq!(rows[0][7], "TAG=1;TAIL=2");
        assert_eq!(rows[1][1], "10");
        assert_eq!(rows[1][3], "C");
        assert_eq!(rows[1][7], "TAG=1;TAIL=2");
    }

    #[test]
    fn refcall_single_site_dp_fallback_and_rejection_boundaries() {
        let dir = TempDir::new("refcall");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", &"ACGT".repeat(10));
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites_text: String = (1..=10).map(|p| format!("chr1\t{p}\n")).collect();
        let sites = SiteMap::from_reader(io::Cursor::new(sites_text)).unwrap();

        let gvcf = "\
##fileformat=VCFv4.2
##FILTER=<ID=RefCall,Description=\"Reference call\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tA\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:20:10:9,1,0:0.1,0:0,20,40,99,99,99
chr1\t2\t.\tC\tT,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:19:30
chr1\t3\t.\tG\tA,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:9
chr1\t4\t.\tT\tC,<*>\t0\tRefCall\t.\tGT:GQ:MIN_DP:DP\t0/0:40:.:30
chr1\t5\t.\tA\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/1:40:30
chr1\t6\t.\tC\t<*>\t0\tRefCall\tEND=7\tGT:GQ:DP\t0/0:40:30
chr1\t8\t.\tTA\tT,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:30
chr1\t9\t.\tA\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0:25:12
chr1\t10\t.\tC\tG,<*>\t0\tRefCall\t.\tGT:GQ:MIN_DP:DP\t0/0:30:10:15
";
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        let positions: Vec<&str> = rows.iter().map(|r| r[1].as_str()).collect();
        // Kept: 1 (exact GQ=20, DP=10), 9 (haploid 0), 10 (explicit MIN_DP=10).
        // Dropped: 2 (GQ=19), 3 (DP=9), 4 (MIN_DP=.), 5 (0/1), 6 (END=7), 8 (len 2 REF).
        assert_eq!(positions, vec!["1", "9", "10"]);
        assert_eq!(stats.refcall_emitted, 3);
        assert_eq!(rows[0][4], ".");
        assert_eq!(rows[0][6], "RefCall");
        assert_eq!(rows[0][9], "0/0:20:10:9:.:0");
        assert_eq!(rows[1][4], ".");
        assert_eq!(rows[1][9], "0:25:12");
    }

    #[test]
    fn trims_unused_alt_alleles_and_remaps_gt_and_format_fields() {
        let dir = TempDir::new("trim");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", &"A".repeat(100));
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites = SiteMap::from_reader(io::Cursor::new(
            "chr1\t10\nchr1\t20\nchr1\t30\nchr1\t40\nchr1\t50\nchr1\t60\nchr1\t70\nchr1\t80\n",
        ))
        .unwrap();

        let gvcf = "\
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred likelihoods\">
##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample filter\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC
chr1\t10\t.\tA\tG,C\t40\tPASS\t.\tGT:AD:PL\t0/2:10,0,9:30,40,50,0,60,70
chr1\t20\t.\tA\tG,C\t40\tPASS\t.\tGT:AD\t0/0:20,0,0
chr1\t30\t.\tA\tG,C\t40\tPASS\t.\tGT:AD\t2|0:10,0,9
chr1\t40\t.\tA\tG,C\t40\tPASS\t.\tGT:AD\t1/2:0,9,9
chr1\t50\t.\tA\tG,C\t40\tPASS\t.\tGT:AD\t0/1:10,9,0
chr1\t60\t.\tA\tC\t40\tPASS\t.\tGT:AD\t1/1:0,9
chr1\t70\t.\tA\tC\t40\tPASS\t.\tGT:FT\t0/1:LowGQ
chr1\t80\t.\tA\tG,C\t40\tPASS\t.\tGT:AD:PL\t0/0/1:20,9,0:9,0,9,9,9,9,9,9,9,9
";
        let mut out = Vec::new();
        extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        let summary: Vec<String> = rows
            .iter()
            .map(|r| format!("{}:{}:{}:{}", r[1], r[3], r[4], r[9]))
            .collect();
        assert_eq!(
            summary,
            vec![
                "10:A:C:0/1:10,9:30,0,70",
                "20:A:.:0/0:20",
                "30:A:C:1|0:10,9",
                "40:A:G,C:1/2:0,9,9",
                "50:A:G:0/1:10,9",
                "60:A:C:1/1:0,9",
                "80:A:G:0/0/1:20,9:.",
            ]
        );
    }

    #[test]
    fn rejects_zero_or_multiple_samples_and_missing_header() {
        let dir = TempDir::new("samples");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", "ACGTACGTAC");
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites = SiteMap::from_reader(io::Cursor::new("chr1\t1\n")).unwrap();

        let two_samples = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t1\t.\tA\tG\t40\tPASS\t.\tGT\t0/1\t0/0
";
        let err = extract_sites_stream(
            &mut fasta,
            &sites,
            io::Cursor::new(two_samples),
            &mut Vec::new(),
        )
        .unwrap_err();
        assert!(err.contains("exactly one sample"), "{err}");

        let zero_samples = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT
";
        let err = extract_sites_stream(
            &mut fasta,
            &sites,
            io::Cursor::new(zero_samples),
            &mut Vec::new(),
        )
        .unwrap_err();
        assert!(err.contains("exactly one sample"), "{err}");

        let no_header = "##fileformat=VCFv4.2\n";
        let err = extract_sites_stream(
            &mut fasta,
            &sites,
            io::Cursor::new(no_header),
            &mut Vec::new(),
        )
        .unwrap_err();
        assert!(err.contains("#CHROM"), "{err}");
    }

    #[test]
    fn real_hg002_chr20_gvcf_handles_refblocks_and_refcall() {
        let gvcf_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../og-vcf/tests/data/hg002_chr20.g.vcf.gz");
        if !gvcf_path.is_file() {
            return;
        }
        let dir = TempDir::new("hg002");
        let fa = write_fasta(&dir.0, "chr20.fa", "chr20", &"N".repeat(70_000));
        let mut fasta = Indexed::open(&fa).unwrap();
        // Planted targets on real hg002_chr20.g.vcf.gz records:
        // - 60001..60005: refblock GQ=15 MIN_DP=5 -> drop
        // - 60021: ./. NoCall/low -> drop
        // - 60053: DeepVariant RefCall 0/0 GQ=58 DP=13 ALT=A,<*> -> keep
        // - 60343: DeepVariant RefCall 0/0 GQ=25 DP=74 ALT=C,<*> -> keep
        let sites = SiteMap::from_reader(io::Cursor::new(
            "chr20\t60002\nchr20\t60021\nchr20\t60053\nchr20\t60343\n",
        ))
        .unwrap();
        let reader = og_io::bgzf::open(&gvcf_path, og_io::bgzf::workers()).unwrap();
        let mut out = Vec::new();
        let stats = extract_sites_stream(&mut fasta, &sites, reader, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        let positions: Vec<&str> = rows.iter().map(|r| r[1].as_str()).collect();
        assert_eq!(positions, vec!["60053", "60343"]);
        assert_eq!(stats.refcall_emitted, 2);
        assert_eq!(rows[0][3], "C");
        assert_eq!(rows[0][4], ".");
        assert_eq!(rows[0][6], "RefCall");
        assert!(rows[0][9].starts_with("0/0:58:13:11:.:small_model:0"));
    }

    #[test]
    fn refcall_inside_prior_nonref_deletion_is_suppressed() {
        let dir = TempDir::new("del-refcall");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", &"A".repeat(1000));
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites = SiteMap::from_reader(io::Cursor::new(
            "chr1\t731\nchr1\t735\nchr1\t736\nchr1\t803\nchr2\t731\n",
        ))
        .unwrap();

        let gvcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##FILTER=<ID=RefCall,Description=\"Reference call\">\n",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t728\t.\tGTGTCAGA\tG,<*>\t40\tPASS\t.\tGT:GQ:DP\t0/1:40:30\n",
            "chr1\t731\t.\tT\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:15\n",
            "chr1\t735\t.\tA\tC,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:15\n",
            "chr1\t736\t.\tC\tT,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:15\n",
            "chr1\t800\t.\tGTGTCAGA\tG,<*>\t5\tLowQual\t.\tGT:GQ:DP\t0/1:10:15\n",
            "chr1\t803\t.\tT\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:15\n",
            "chr2\t731\t.\tT\tG,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:40:15\n",
        );
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let rows = data_rows(&text);
        let kept: Vec<String> = rows.iter().map(|r| format!("{}:{}", r[0], r[1])).collect();
        // chr1:731 and chr1:735 lie inside the 728..=735 PASS 0/1 deletion -> skipped.
        // chr1:803 lies inside the 800..=807 LowQual 0/1 deletion -> skipped.
        // chr1:736 (past deletion) and chr2:731 (new chrom resets tracker) -> kept.
        assert_eq!(kept, vec!["chr1:736", "chr2:731"]);
        assert_eq!(stats.refcall_emitted, 2);
    }

    #[test]
    fn variant_matches_requested_pos_only_not_ref_span() {
        let dir = TempDir::new("pos-only");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", &"A".repeat(200));
        let mut fasta = Indexed::open(&fa).unwrap();
        // Sites 103 and 104 are inside the deletion at 100..=107, but 100 itself is NOT requested.
        let sites = SiteMap::from_reader(io::Cursor::new("chr1\t103\nchr1\t104\n")).unwrap();
        let gvcf = concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t100\t.\tACGTACGT\tA,<*>\t40\tPASS\t.\tGT:GQ:DP\t0/1:40:30\n",
        );
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(
            data_rows(&text).is_empty(),
            "deletion at unrequested POS 100 must not be emitted"
        );
        assert_eq!(stats.variants_emitted, 0);

        // When POS 100 itself IS requested, it is emitted once.
        let sites_with_100 =
            SiteMap::from_reader(io::Cursor::new("chr1\t100\nchr1\t103\n")).unwrap();
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites_with_100, io::Cursor::new(gvcf), &mut out)
                .unwrap();
        let rows = data_rows(&String::from_utf8(out).unwrap());
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0][1], "100");
        assert_eq!(rows[0][4], "A");
        assert_eq!(stats.variants_emitted, 1);
    }

    #[test]
    fn rejects_malformed_ref_block_with_end_before_pos() {
        let dir = TempDir::new("bad-end");
        let fa = write_fasta(&dir.0, "ref.fa", "chr1", &"C".repeat(50));
        let mut fasta = Indexed::open(&fa).unwrap();
        let sites = SiteMap::from_reader(io::Cursor::new("chr1\t5\nchr1\t10\nchr1\t15\n")).unwrap();
        let gvcf = concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t10\t.\tC\t<*>\t.\t.\tEND=5\tGT:GQ:MIN_DP\t0/0:40:20\n",
            "chr1\t15\t.\tC\t<*>\t.\t.\tEND=15\tGT:GQ:MIN_DP\t0/0:40:20\n",
        );
        let mut out = Vec::new();
        let stats =
            extract_sites_stream(&mut fasta, &sites, io::Cursor::new(gvcf), &mut out).unwrap();
        let rows = data_rows(&String::from_utf8(out).unwrap());
        let positions: Vec<&str> = rows.iter().map(|r| r[1].as_str()).collect();
        assert_eq!(positions, vec!["15"]);
        assert_eq!(stats.ref_blocks_emitted, 1);
    }
}
