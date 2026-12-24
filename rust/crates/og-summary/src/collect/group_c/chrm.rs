//! Step 20's chrM section: the PASS calls and the heteroplasmic ones, the
//! D-loop length-variable tracts counted apart, the annotation table with its ClinVar
//! classes, the confirmed variants of `assets/mito_confirmed.tsv`, the large
//! deletions and the mtDNA copy number. A heteroplasmic call near the
//! origin of the circular reference, or under 10% AF, stays counted and
//! carries a flag that says why it is less reliable. When step 20 called the
//! control region again on the rotated chrM (the `##og_shifted_pass=` line
//! of its calls), no call sits next to a reference end, so none carries the
//! origin flag. A ClinVar pathogenic call counts as the sample's only when
//! Haplocheck's report for these calls says `NO`: a missing, stale, positive
//! or unreadable report leaves its origin unresolved.

use super::util::{Obj, asset_rows, base, cells, lines, opt_s, pairs, round, s, strs, vcf_lines};
use super::{Ctx, Found, Out};
use crate::collect::sections::py_error;
use crate::collect::text::py_max;
use crate::mito::{ANNOT_COLS, CN_COLS, UNRESOLVED_ALLELE_FILTER, allele_filter, min_allele};
use indexmap::IndexMap;
use pycompat::csv::{DictReader, DictRow, Quoting};
use pycompat::json::Value;
use std::collections::HashSet;

/// The D-loop poly-C tracts, rCRS m.303-315 and m.16184-16193.
const POLYC_TRACTS: [(i128, i128); 2] = [(303, 315), (16184, 16193)];
/// The other two length-variable repeats of the D-loop: the AC repeat at
/// m.514-524 (the common m.523-524 AC deletion) and the C run at m.568-573.
/// Only a length change counts there: a base change stays a heteroplasmy.
const LENGTH_REPEATS: [(i128, i128); 2] = [(514, 524), (568, 573)];
/// All four length-variable tracts, in rCRS order, as the reports name them.
const LENGTH_VARIABLE_TRACTS: [(i128, i128); 4] =
    [(303, 315), (514, 524), (568, 573), (16184, 16193)];
/// The two ends of the control region, next to the origin of the circular
/// reference: reads that span the origin align poorly at both edges, unless
/// the shifted-reference pass called them again ([`SHIFTED_MARK`]).
const ORIGIN_EDGE: [(i128, i128); 2] = [(1, 500), (16000, 16569)];
/// The header line `og vcf shift-back` (og-vcf's `shift::MARK`) writes into
/// the chrM calls it merges: the control region came from Mutect2 on chrM
/// rotated by 8000 bp, where the origin lies mid-sequence.
const SHIFTED_MARK: &str = "##og_shifted_pass=";
/// The INFO flag (og-vcf's `shift::LINEAR_PASS`) on a linear-pass call that
/// shift-back keeps in the control region: its edge caveat still holds.
const LINEAR_PASS: &str = "OG_LINEAR_PASS";
/// The rCRS positions where sequence context makes real variants hard to
/// tell from technical artifacts. GATK's mitochondria pipeline and gnomAD
/// filter every call that overlaps one (Laricchia et al. 2022). A call there
/// stays counted and carries a flag.
const ARTIFACT_PRONE: [i128; 6] = [301, 302, 310, 316, 3107, 16182];

/// The FILTER step 20's mask (GATK VariantFiltration --mask) gives a call
/// at one of [`ARTIFACT_PRONE`], GATK's own name for it.
pub const ARTIFACT_PRONE_FILTER: &str = "artifact_prone_site";
const CLINVAR_PLP: [&str; 3] = [
    "Pathogenic",
    "Likely_pathogenic",
    "Pathogenic/Likely_pathogenic",
];
const CLINVAR_BENIGN: [&str; 3] = ["Benign", "Likely_benign", "Benign/Likely_benign"];
/// ClinVar's CLNSIG when no submitter gave a classification: not a benign class, so a record with nothing
/// else is listed when it names a condition.
const CLINVAR_NO_CLASS: &str = "not_provided";
/// ClinVar conditions that are a trait of cultured cells, not a disease.
const CLINVAR_NOT_DISEASE: [&str; 1] = ["Chloramphenicol_resistance"];
/// The reason for a record whose review status says no assertion criteria.
const NOT_COUNTED_ZERO_STAR: &str = "0-star ClinVar record (no assertion criteria): not counted";
/// The reason for every other 0-star row: no status, `no_classification...`
/// or a status this reader does not know, so the reason is not established.
const NOT_COUNTED_NO_STATUS: &str = "no recognized nonzero ClinVar review status: not counted";
const NOT_COUNTED_NOT_DISEASE: &str =
    "a trait of cultured cells, not a disease (ClinVar condition): not counted";

/// Why a ClinVar P/LP row is not counted as a disease signal, if it is not.
fn clinvar_not_counted(r: &DictRow) -> Option<&'static str> {
    let review = r.get("clinvar_review").flatten().unwrap_or("").trim();
    let conditions: Vec<&str> = r
        .get("clinvar_condition")
        .flatten()
        .unwrap_or("")
        .split('|')
        .map(str::trim)
        .filter(|c| !matches!(*c, "" | "." | "not_provided" | "not_specified"))
        .collect();
    if !conditions.is_empty() && conditions.iter().all(|c| CLINVAR_NOT_DISEASE.contains(c)) {
        Some(NOT_COUNTED_NOT_DISEASE)
    } else if og_clinvar::ReviewStatus::parse(review.as_bytes()).stars() == 0 {
        // At least one star (criteria provided, or better) counts. Every
        // other status, an unknown one, or none (`.`) is 0 stars; only the
        // explicit status is named as having no assertion criteria.
        if review.replace(' ', "_") == "no_assertion_criteria_provided" {
            Some(NOT_COUNTED_ZERO_STAR)
        } else {
            Some(NOT_COUNTED_NO_STATUS)
        }
    } else {
        None
    }
}

/// A deletion whose deleted bases start and end this close to a listed
/// one's, but that is not the same deletion, is near it.
const MITO_DEL_TOLERANCE: i128 = 50;
const MITO_DEL_LIST_PCT: f64 = 1.0;
/// Under this many chrM reads (about 9x at 150 bp) an empty eKLIPse table
/// is not assessed: no junction can carry enough split reads.
const MITO_DEL_MIN_CHRM_READS: i128 = 1000;
const HET_LOW: f64 = 0.05;
const HET_HIGH: f64 = 0.95;
/// Under this AF a heteroplasmic call is low level: often somatic or
/// technical, and the range where NuMT reads pass as heteroplasmy.
const LOW_AF: f64 = 0.10;

fn n_chars(x: &str) -> i128 {
    x.chars().count() as i128
}

/// The rCRS positions a chrM allele changes. VCF pads a deletion at the
/// start of a contig with the base after it, as og vcf shift-back writes a
/// deletion of m.1 to m.k (REF `m.1..m.(k+1)`, ALT `m.(k+1)`): there the
/// changed bases end before the padding base. Any other indel is padded
/// with the base before it.
fn mito_span(pos: i128, r: &str, a: &str) -> (i128, i128) {
    if n_chars(r) == n_chars(a) {
        (pos, pos + n_chars(r) - 1)
    } else if pos == 1 && n_chars(a) == 1 && n_chars(r) > 1 && r.ends_with(a) && !r.starts_with(a) {
        (1, n_chars(r) - 1)
    } else {
        (pos + 1, pos + (n_chars(r) - 1).max(1))
    }
}

fn overlaps(regions: &[(i128, i128)], pos: i128, r: &str, a: &str) -> bool {
    let (lo, hi) = mito_span(pos, r, a);
    regions.iter().any(|(a, b)| lo <= *b && hi >= *a)
}

/// Whether a call is in a length-variable tract: any call that touches a
/// poly-C tract, or an indel inside the AC repeat or the m.568-573 C run. A
/// deletion that runs out of the repeat is no length variant of it.
pub fn in_polyc(pos: i128, r: &str, a: &str) -> bool {
    if overlaps(&POLYC_TRACTS, pos, r, a) {
        return true;
    }
    let (pos, r, a) = min_allele(pos, r, a);
    let (lo, hi) = mito_span(pos, &r, &a);
    n_chars(&r) != n_chars(&a) && LENGTH_REPEATS.iter().any(|(a, b)| lo >= *a && hi <= *b)
}

/// Whether the bases an allele changes touch either end of the control
/// region (`ORIGIN_EDGE`). The allele is trimmed first (`min_allele`), so a
/// padded multi-allelic record reads the same as its minimal form.
pub fn at_origin_edge(pos: i128, r: &str, a: &str) -> bool {
    let (pos, r, a) = min_allele(pos, r, a);
    overlaps(&ORIGIN_EDGE, pos, &r, &a)
}

/// Whether the record overlaps an artifact-prone site (`ARTIFACT_PRONE`),
/// as GATK's site mask reads it: the trimmed reference bases, anchor
/// included.
pub fn artifact_prone(pos: i128, r: &str, a: &str) -> bool {
    let (pos, r, _) = min_allele(pos, r, a);
    let end = pos + n_chars(&r) - 1;
    ARTIFACT_PRONE.iter().any(|x| (pos..=end).contains(x))
}

fn low_af(af: f64) -> bool {
    af < LOW_AF
}

fn py_int(x: Option<&str>) -> Result<i128, String> {
    match x {
        None => Err(py_error(
            "TypeError",
            "int() argument must be a string, a bytes-like object or a real number, not 'NoneType'",
        )),
        Some(x) => crate::int(x).map_err(|e| py_error("ValueError", &e)),
    }
}

fn py_float(x: Option<&str>) -> Result<f64, String> {
    match x {
        None => Err(py_error(
            "TypeError",
            "float() argument must be a string or a real number, not 'NoneType'",
        )),
        Some(x) => crate::float(x).map_err(|e| py_error("ValueError", &e)),
    }
}

/// `row[k]`, the column required.
fn col<'a>(r: &'a DictRow, k: &str) -> Result<Option<&'a str>, String> {
    super::util::at(r, k)
}

fn confirmed_fields(k: &DictRow) -> Result<Obj, String> {
    let mut o = Obj::new();
    for (key, c) in [
        ("hgvs", "hgvs"),
        ("gene", "gene"),
        ("disease", "disease"),
        ("clinvar_id", "clinvar_id"),
        ("pmids", "pmids"),
        ("note", "heteroplasmy_note"),
    ] {
        o.put(key, opt_s(col(k, c)?));
    }
    Ok(o)
}

type Confirmed = (IndexMap<(i128, String, String), DictRow>, Vec<DictRow>);

fn mito_confirmed(assets: &str) -> Result<Result<Confirmed, String>, String> {
    let rows = match asset_rows(assets, "mito_confirmed.tsv") {
        Ok(r) => r,
        // A missing assets folder is a note, not an unreadable section.
        Err(e) if e.starts_with("mito_confirmed.tsv is not in ") => return Ok(Err(e)),
        Err(e) => return Err(e),
    };
    let mut snv = IndexMap::new();
    let mut dels = Vec::new();
    for r in rows {
        match col(&r, "kind")? {
            Some("snv") => {
                let key = (
                    py_int(col(&r, "pos")?)?,
                    col(&r, "ref")?.unwrap_or("").to_owned(),
                    col(&r, "alt")?.unwrap_or("").to_owned(),
                );
                snv.insert(key, r);
            }
            Some("deletion") => dels.push(r),
            _ => {}
        }
    }
    Ok(Ok((snv, dels)))
}

fn mito_extended(
    c: &Ctx<'_>,
    records: &[Vec<String>],
    origin_unresolved: bool,
) -> Result<Obj, String> {
    let mut out = Obj::new();
    let (snv, dels) = match mito_confirmed(c.assets)? {
        Ok((snv, dels)) => (Some(snv), dels),
        Err(note) => {
            out.put("confirmed_note", s(&note));
            (None, Vec::new())
        }
    };
    if let Some(snv) = &snv {
        let mut confirmed = Vec::new();
        for r in records {
            if r.len() < 8 {
                continue;
            }
            let (fmt, val): (Vec<&str>, Vec<&str>) = if r.len() > 9 {
                (r[8].split(':').collect(), r[9].split(':').collect())
            } else {
                (Vec::new(), Vec::new())
            };
            let afs: Vec<&str> = match fmt.iter().position(|f| *f == "AF") {
                Some(i) if i < val.len() => val[i].split(',').collect(),
                _ => Vec::new(),
            };
            let pos = py_int(Some(&r[1]))?;
            let alts = r[4].split(',');
            let n_alt = alts.clone().count();
            for (i, alt) in alts.enumerate() {
                if let Some(k) = snv.get(&min_allele(pos, &r[3], alt)) {
                    let filter = allele_filter(&r[6], &r[7], i, n_alt);
                    let mut row = confirmed_fields(k)?
                        .set("pos", Value::Int(py_int(col(k, "pos")?)?))
                        .set("filter", s(filter))
                        .set("af", s(afs.get(i).copied().unwrap_or(".")));
                    if origin_unresolved {
                        row.put("origin_unresolved", Value::Bool(true));
                    }
                    confirmed.push(row.val());
                }
            }
        }
        out.put("confirmed", Value::Array(confirmed));
    }
    let s_ = c.s();
    // eKLIPse needs reads across a deletion's junction: with no or very few
    // chrM reads an empty table is not assessed, not zero deletions.
    let copies = match c.find1(format!("mito/{s_}_mtdna_copies.tsv")) {
        Some(p) => Some(
            pairs(&p.path)?
                .into_iter()
                .collect::<IndexMap<String, String>>(),
        ),
        None => None,
    };
    let few_chrm_reads = copies.as_ref().and_then(|m| {
        let reads = m.get("chrm_reads").and_then(|r| r.parse::<i128>().ok());
        if m.get("reason").map(String::as_str) == Some("no_chrM_reads") {
            Some("no".to_owned())
        } else {
            reads
                .filter(|r| *r < MITO_DEL_MIN_CHRM_READS)
                .map(|r| r.to_string())
        }
    });
    match c.find1(format!("mito/{s_}_chrM_deletions.tsv")) {
        Some(p)
            if few_chrm_reads.is_some() && super::util::table(&p.path, false)?.rows.is_empty() =>
        {
            out.put(
                "deletions_note",
                s(&format!(
                    "not assessed: eKLIPse listed none, but the BAM has {} chrM reads (under {MITO_DEL_MIN_CHRM_READS}), too few to look for large deletions, so this is not a negative result",
                    few_chrm_reads.as_deref().unwrap_or("no")
                )),
            );
        }
        None => out.put(
            "deletions_note",
            s("no deletion table (mito/<id>_chrM_deletions.tsv): step 20 ran before it looked for large deletions, eKLIPse wrote no table (see the step's log), or the Nextflow MITO_DELETIONS task failed (see the Nextflow log)"),
        ),
        Some(p) => {
            let rows = super::util::table(&p.path, false)?.rows;
            let mut listed = Vec::new();
            for r in &rows {
                let bkp5 = py_int(col(r, "bkp5")?)?;
                let bkp3 = py_int(col(r, "bkp3")?)?;
                let length = match col(r, "length")? {
                    Some(".") => Value::Null,
                    x => Value::Int(py_int(x)?),
                };
                let level = py_float(col(r, "level_pct")?)?;
                let (mut known, mut near) = (None, None);
                for k in &dels {
                    // The deleted bases, first and last. A breakpoint at the
                    // i128 limit has none, so it matches no listed deletion.
                    // The 3' end is read only when the 5' end is close.
                    let kp = py_int(col(k, "pos")?)?;
                    let Some(ds) = bkp5.checked_add(1) else {
                        continue;
                    };
                    if ds.abs_diff(kp) > MITO_DEL_TOLERANCE.unsigned_abs() {
                        continue;
                    }
                    let ke = py_int(col(k, "end")?)?;
                    let Some(de) = bkp3.checked_sub(1) else {
                        continue;
                    };
                    if de.abs_diff(ke) > MITO_DEL_TOLERANCE.unsigned_abs() {
                        continue;
                    }
                    // Between direct repeats one deletion can be written at
                    // any shift along the repeat, both ends moving together:
                    // from the left-aligned bases (pos, end) to the
                    // right-aligned ones ClinVar's HGVS names. Only the
                    // same length (4,977 bp for the common deletion, not
                    // one base more or less) at a shift inside that range is
                    // the same deletion; any other, however close, is near.
                    let repeat = col(k, "hgvs")?
                        .and_then(|h| h.strip_prefix("m."))
                        .and_then(|h| h.split('_').next())
                        .and_then(|x| x.parse::<i128>().ok())
                        .and_then(|right| right.checked_sub(kp))
                        .map_or(0, |r| r.max(0));
                    // Both ends are within the tolerance, so the shift fits.
                    let shift = ds - kp;
                    let same_length = match (de.checked_sub(ds), ke.checked_sub(kp)) {
                        (Some(a), Some(b)) => a == b,
                        _ => false,
                    };
                    if same_length && (0..=repeat).contains(&shift) {
                        known = Some(k);
                        break;
                    }
                    near.get_or_insert(k);
                }
                if known.is_some() || near.is_some() || level >= MITO_DEL_LIST_PCT {
                    let mut row = Obj::new()
                        .set("bkp5", Value::Int(bkp5))
                        .set("bkp3", Value::Int(bkp3))
                        .set("length", length)
                        .set("level_pct", Value::Float(level));
                    if let Some(k) = known {
                        // `pos` is the left-aligned first deleted base: with
                        // the right-aligned start of `hgvs` it bounds the
                        // shifts that are the same deletion, so the reports
                        // apply this same test to the row.
                        row.put(
                            "known",
                            confirmed_fields(k)?
                                .set("pos", Value::Int(py_int(col(k, "pos")?)?))
                                .val(),
                        );
                        // Below the list floor a named deletion is a trace:
                        // it builds up with age in healthy tissue (Cortopassi
                        // and Arnheim 1990, doi:10.1093/nar/18.23.6927).
                        if level.is_finite() && level < MITO_DEL_LIST_PCT {
                            row.put("low_level", Value::Bool(true));
                        }
                    } else if let Some(k) = near {
                        // Near a listed deletion but not it: no ClinVar
                        // record, no confirmed name.
                        row.put("near_known", opt_s(col(k, "hgvs")?));
                    }
                    // Whose deletion it is (the sample's, or contamination)
                    // does not depend on whether its breakpoints match. A
                    // near row carries it as `near_origin_unresolved`: a
                    // reader older than `near_known` reads
                    // `origin_unresolved` on a deletion as a catalog one's,
                    // and would call this unnamed deletion disease-associated.
                    if origin_unresolved {
                        if known.is_some() {
                            row.put("origin_unresolved", Value::Bool(true));
                        } else if near.is_some() {
                            row.put("near_origin_unresolved", Value::Bool(true));
                        }
                    }
                    listed.push(row.val());
                }
            }
            out.put(
                "deletions",
                Obj::new()
                    .set("source", s(&p.rel))
                    .set("total", super::util::count(rows.len()))
                    .set("listed", Value::Array(listed))
                    .set("list_floor_pct", Value::Float(MITO_DEL_LIST_PCT))
                    .val(),
            );
        }
    }
    match copies {
        Some(m) => {
            out.put(
                "copies",
                CN_COLS
                    .iter()
                    .fold(Obj::new(), |o, k| {
                        o.set(k, opt_s(m.get(*k).map(String::as_str).filter(|v| *v != ".")))
                    })
                    .val(),
            );
        }
        None => out.put(
            "copies_note",
            s("no copy-number table (mito/<id>_mtdna_copies.tsv): step 20 ran before it counted mtDNA copies, or the Nextflow MITO_DELETIONS task failed (see the Nextflow log)"),
        ),
    }
    Ok(out)
}

fn mtime(p: &str) -> Result<f64, String> {
    pycompat::mtime::mtime(p).map_err(|e| super::util::os_note(&crate::os_error(&e, p)))
}

/// The annotation table's sources and rows eligible to retain, or a note.
fn mito_annotation(c: &Ctx<'_>, vcf: &Found) -> Result<(Obj, Vec<DictRow>), String> {
    let Some(p) = c.find1(format!("mito/{}_chrM_annotated.tsv", c.s())) else {
        return Ok((
            Obj::new().set("note", s("no annotation table (mito/<id>_chrM_annotated.tsv): step 20 ran before it annotated, or the Nextflow MITO_VARIANTS_ANNOTATE task failed (see the Nextflow log)")),
            Vec::new(),
        ));
    };
    if mtime(&p.path)? < mtime(&vcf.path)? {
        return Ok((
            Obj::new().set(
                "note",
                s(&format!(
                    "{} is older than the chrM calls: rerun step 20",
                    p.rel
                )),
            ),
            Vec::new(),
        ));
    }
    let mut sources: IndexMap<String, String> = IndexMap::new();
    let mut body = Vec::new();
    for line in lines(&p.path)? {
        if let Some(rest) = line.strip_prefix("# ") {
            let c: Vec<&str> = rest.split('\t').collect();
            if c.len() >= 3 {
                let v = if c[1] == "not annotated" {
                    format!("not annotated: {}", c[2])
                } else if c[2] != "-" {
                    format!("{} ({})", c[1], c[2])
                } else {
                    c[1].to_owned()
                };
                sources.insert(c[0].to_owned(), v);
            }
        } else if !pycompat::num::py_strip(&line).is_empty() {
            body.push(Ok::<_, std::io::Error>(line + "\n"));
        }
    }
    let rows = DictReader::new(body.into_iter(), '\t', Quoting::Minimal)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| py_error(e.exception(), &e.to_string()))?
        .into_iter()
        .filter(|r| {
            matches!(
                r.get("filter").flatten(),
                Some("PASS" | UNRESOLVED_ALLELE_FILTER | ARTIFACT_PRONE_FILTER)
            )
        })
        .collect();
    let src = |k: &str| opt_s(sources.get(k).map(String::as_str));
    let mut annotation = Obj::new()
        .set("source", s(&p.rel))
        .set("clinvar", src("clinvar"))
        .set("gnomad", src("gnomad"));
    // The NuMT filter marked nothing (no or zero autosomal depth).
    if let Some(numt) = sources.get("numt") {
        annotation.put("numt", s(numt));
    }
    Ok((annotation, rows))
}

/// Whether a CLNDN value names a condition, not only `not_provided` or `not_specified`.
fn names_condition(names: Option<&str>) -> bool {
    names
        .unwrap_or("")
        .split('|')
        .any(|c| !matches!(c, "" | "." | "not_provided" | "not_specified"))
}

fn clinvar_terms(sig: Option<&str>) -> Vec<&str> {
    sig.unwrap_or("")
        .split(['|', ','])
        .filter(|t| !t.is_empty() && *t != ".")
        .collect()
}

/// The value of the `##og_shifted_pass=` line of the chrM calls, if the
/// header has one.
fn shifted_pass(path: &str) -> Result<Option<String>, String> {
    use std::io::BufRead;
    let fail = |e: std::io::Error| {
        format!(
            "{}: {}",
            base(path),
            crate::collect::sections::gzip_message(&e)
        )
    };
    let r = og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(fail)?;
    for line in r.split(b'\n') {
        let line = line.map_err(fail)?;
        if line.first() != Some(&b'#') {
            break;
        }
        if let Some(v) = line.strip_prefix(SHIFTED_MARK.as_bytes()) {
            let v = v.strip_suffix(b"\r").unwrap_or(v);
            return Ok(Some(String::from_utf8_lossy(v).into_owned()));
        }
    }
    Ok(None)
}

/// Why disease-associated calls cannot be attributed to the sample, or
/// `None` when Haplocheck's report for these chrM calls says `NO`. Step 20
/// deletes the report of the calls it replaces, so a missing report, or one
/// older than the calls, is no evidence: the origin stays unresolved until
/// step 12 checks the current calls.
fn contamination_note(c: &Ctx<'_>, vcf: &Found) -> Result<Option<&'static str>, String> {
    let Some(f) = c.find1(format!("mito/{}_haplocheck.txt", c.s())) else {
        return Ok(Some(
            "Haplocheck has not checked these chrM calls (no mito/<id>_haplocheck.txt; run step 12 after step 20). The origin of disease-associated variants is unresolved.",
        ));
    };
    if mtime(&f.path)? < mtime(&vcf.path)? {
        return Ok(Some(
            "The Haplocheck report is older than the chrM calls (rerun step 12 after step 20). The origin of disease-associated variants is unresolved.",
        ));
    }
    Ok(match super::tables::haplocheck(&f.path) {
        Ok((status, _)) if status.eq_ignore_ascii_case("NO") => None,
        Ok((status, _)) if status.eq_ignore_ascii_case("YES") => Some(
            "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved.",
        ),
        Ok(_) => Some(
            "Haplocheck did not determine the contamination status. The origin of disease-associated variants is unresolved.",
        ),
        Err(_) => Some(
            "The Haplocheck report could not be read. The origin of disease-associated variants is unresolved.",
        ),
    })
}

pub fn mito(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("mito/{}_chrM_filtered.vcf.gz", c.s())) else {
        return Ok(None);
    };
    let mut records = Vec::new();
    vcf_lines(&p.path, |l| records.push(cells(l)))?;
    let shifted = shifted_pass(&p.path)?;
    // After the shifted pass no call sits next to a reference end, except a
    // linear-pass call the merge kept where a rotated call crossed the origin.
    // Each of its alleles is kept trimmed (`min_allele`), the form the
    // annotation rows and `at_origin_edge` use, so a padded allele at m.1
    // and its row at m.2 get the same flag.
    let linear_kept: HashSet<_> = records
        .iter()
        .filter(|r| r.len() > 7 && r[7].split(';').any(|k| k == LINEAR_PASS))
        .filter_map(|r| {
            let pos: i128 = r[1].parse().ok()?;
            Some(r[4].split(',').map(move |a| min_allele(pos, &r[3], a)))
        })
        .flatten()
        .collect();
    let edge = |pos: i128, r: &str, a: &str| {
        (shifted.is_none() || linear_kept.contains(&min_allele(pos, r, a)))
            && at_origin_edge(pos, r, a)
    };
    let (mut passed, mut het, mut het_edge, mut het_low) = (0usize, 0usize, 0usize, 0usize);
    let mut het_artifact = 0usize;
    let (mut polyc, mut sites) = (Vec::new(), Vec::new());
    let mut rejected = HashSet::new();
    let mut unresolved_filters = HashSet::new();
    for r in &records {
        // A call that step 20's mask filtered at an artifact-prone site and
        // no other filter rejected is still listed, flagged, so its evidence
        // stays in view; it is never counted as ordinary heteroplasmy. GATK
        // names the mask in each masked ALT's AS_FilterStatus, and in FILTER
        // when every ALT is masked.
        let site_masked = r.len() >= 8 && r[6] == ARTIFACT_PRONE_FILTER;
        if r.len() < 8 || (r[6] != "PASS" && !site_masked) {
            continue;
        }
        let site_filter = if site_masked { "PASS" } else { r[6].as_str() };
        let alts = r[4].split(',');
        let n_alt = alts.clone().count();
        let (passing_alts, nonpassing_alts): (Vec<_>, Vec<_>) = alts
            .enumerate()
            .map(|(i, alt)| (i, alt, allele_filter(site_filter, &r[7], i, n_alt)))
            .partition(|(_, _, filter)| matches!(*filter, "PASS" | ARTIFACT_PRONE_FILTER));
        if !nonpassing_alts.is_empty() {
            let pos = py_int(Some(&r[1]))?;
            for (_, alt, filter) in nonpassing_alts {
                let set = if filter == UNRESOLVED_ALLELE_FILTER {
                    &mut unresolved_filters
                } else {
                    &mut rejected
                };
                set.insert(min_allele(pos, &r[3], alt));
            }
        }
        if passing_alts.is_empty() || r.len() < 10 {
            continue;
        }
        passed += usize::from(
            !site_masked && passing_alts.iter().any(|(_, _, filter)| *filter == "PASS"),
        );
        let fmt: Vec<&str> = r[8].split(':').collect();
        let val: Vec<&str> = r[9].split(':').collect();
        let Some(i) = fmt
            .iter()
            .position(|f| *f == "AF")
            .filter(|i| *i < val.len())
        else {
            continue;
        };
        let fractions: Vec<_> = val[i].split(',').collect();
        let pos = py_int(Some(&r[1]))?;
        // Each passing alternate at its own fraction: a multiallelic site can
        // hold a major and a minor allele, and the minor one is its own call.
        // The poly-C alleles of a site stay one length-heteroplasmy entry.
        let mut polyc_alts: Vec<(&str, f64)> = Vec::new();
        for (j, a, filter) in &passing_alts {
            let Some(af) = fractions
                .get(*j)
                .filter(|x| !matches!(**x, "" | "."))
                .and_then(|x| pycompat::num::parse_float(x).ok())
            else {
                continue;
            };
            if !(HET_LOW..HET_HIGH).contains(&af) {
                continue;
            }
            if in_polyc(pos, &r[3], a) {
                polyc_alts.push((a, af));
                continue;
            }
            // Flagged calls stay counted: the flags say why one is less
            // reliable, they never hide it.
            let at_edge = edge(pos, &r[3], a);
            let low = low_af(af);
            let masked = site_masked || *filter == ARTIFACT_PRONE_FILTER;
            let artifact = masked || artifact_prone(pos, &r[3], a);
            if artifact {
                het_artifact += 1;
            } else {
                het += 1;
                het_edge += usize::from(at_edge);
                het_low += usize::from(low);
            }
            let mut site = Obj::new()
                .set("pos", Value::Int(pos))
                .set("ref", s(&r[3]))
                .set("alt", s(a))
                .set("af", round(af, 3))
                .set("origin_edge", Value::Bool(at_edge))
                .set("low_af", Value::Bool(low));
            // Only when set, so a summary without such a call reads as before.
            if artifact {
                site.put("artifact_prone", Value::Bool(true));
            }
            sites.push(site.val());
        }
        if let Some(af) = py_max(polyc_alts.iter().map(|(_, af)| *af)) {
            let alt = polyc_alts
                .iter()
                .map(|(a, _)| *a)
                .collect::<Vec<_>>()
                .join(",");
            let mut entry = Obj::new()
                .set("variant", s(&format!("{}:{} {}>{alt}", r[0], r[1], r[3])))
                .set("af", round(af, 3));
            // A base change inside the tract (m.16189T>C) is not a length
            // variant: it is listed with the tract calls, as artefact-prone,
            // and named for what it is.
            if polyc_alts.iter().all(|(a, _)| n_chars(a) == n_chars(&r[3])) {
                entry.put("substitution", Value::Bool(true));
            }
            polyc.push(entry.val());
        }
    }
    let contamination_note = contamination_note(c, &p)?;
    let origin_unresolved = contamination_note.is_some();
    let (mut ann, rows) = mito_annotation(c, &p)?;
    let mut listed = Vec::new();
    let mut plp = 0i128;
    let mut unresolved_plp = 0i128;
    for r in &rows {
        let terms = clinvar_terms(r.get("clinvar_significance").flatten());
        let is_plp = terms.iter().any(|t| CLINVAR_PLP.contains(t));
        let not_counted = if is_plp { clinvar_not_counted(r) } else { None };
        let counted = is_plp && not_counted.is_none();
        let pos = py_int(col(r, "pos")?)?;
        let rf = col(r, "ref")?.unwrap_or("");
        let al = col(r, "alt")?.unwrap_or("");
        // Older annotation tables assigned site PASS to every ALT.
        let key = min_allele(pos, rf, al);
        // Filtered by step 20's mask alone: listed as flagged evidence, not
        // counted or attributed like a call that passed.
        let masked = r.get("filter").flatten() == Some(ARTIFACT_PRONE_FILTER);
        if rejected.contains(&key) || (masked && unresolved_filters.contains(&key)) {
            continue;
        }
        let filter_unresolved = unresolved_filters.contains(&key)
            || r.get("filter").flatten() == Some(UNRESOLVED_ALLELE_FILTER);
        if filter_unresolved {
            if !is_plp {
                continue;
            }
            unresolved_plp += i128::from(counted);
        } else {
            plp += i128::from(counted && !origin_unresolved && !masked);
        }
        let af = r
            .get("af")
            .flatten()
            .and_then(|x| pycompat::num::parse_float(x).ok());
        let het_row = af.is_some_and(|af| (HET_LOW..HET_HIGH).contains(&af));
        let classed = terms
            .iter()
            .any(|t| *t != CLINVAR_NO_CLASS && !CLINVAR_BENIGN.contains(t));
        let unclassed = !terms.is_empty()
            && terms.iter().all(|t| *t == CLINVAR_NO_CLASS)
            && names_condition(r.get("clinvar_condition").flatten());
        if is_plp || het_row || classed || unclassed {
            let mut o = Obj::new();
            for k in ANNOT_COLS {
                if k != "chrom" && k != "filter" {
                    o.put(k, opt_s(r.get(k).flatten()));
                }
            }
            // gnomAD's site filter: tables before it was written lack it.
            if let Some(f) = r.get("gnomad_filter").flatten() {
                o.put("gnomad_filter", s(f));
            }
            if filter_unresolved {
                o.put("filter", s(UNRESOLVED_ALLELE_FILTER));
            } else if masked {
                o.put("filter", s(ARTIFACT_PRONE_FILTER));
            }
            // A row left out of the count is no disease signal, so its
            // origin needs no review either.
            if counted && origin_unresolved && !masked {
                o.put("origin_unresolved", Value::Bool(true));
            }
            if let Some(why) = not_counted {
                o.put("clinvar_not_counted", s(why));
            }
            o.put("polyc", Value::Bool(in_polyc(pos, rf, al)));
            o.put("origin_edge", Value::Bool(edge(pos, rf, al)));
            // Low level from the AF alone: a P/LP call under the 5% floor of
            // the heteroplasmy count is less reliable than one at 7%, not
            // more. A homoplasmic or absent AF is not a low-level call.
            o.put("low_af", Value::Bool(af.is_some_and(low_af)));
            if masked || artifact_prone(pos, rf, al) {
                o.put("artifact_prone", Value::Bool(true));
            }
            listed.push(o.val());
        }
    }
    if ann.0.contains_key("source") {
        ann.put("variants", Value::Array(listed));
        // Without a ClinVar file no allele was looked up, so a count of 0
        // would claim a search that did not happen: no count then.
        let looked_up =
            !matches!(ann.0.get("clinvar"), Some(Value::Str(v)) if v.starts_with("not annotated"));
        if looked_up {
            ann.put("clinvar_plp", Value::Int(plp));
        }
        if unresolved_plp > 0 {
            ann.put("clinvar_plp_unresolved_filter", Value::Int(unresolved_plp));
        }
    }
    let mut out = mito_extended(c, &records, origin_unresolved)?;
    if let Some(note) = contamination_note {
        out.put("contamination_note", s(note));
    }
    out.put("pass", super::util::count(passed));
    out.put("heteroplasmic", super::util::count(het));
    out.put("heteroplasmic_sites", Value::Array(sites));
    out.put("heteroplasmy_floor", Value::Float(HET_LOW));
    out.put("polyc_heteroplasmic", Value::Array(polyc));
    out.put(
        "polyc_tracts",
        strs(
            LENGTH_VARIABLE_TRACTS
                .iter()
                .map(|(a, b)| format!("m.{a}-{b}")),
        ),
    );
    out.put("annotation", ann.val());
    out.put("heteroplasmic_origin_edge", super::util::count(het_edge));
    out.put("heteroplasmic_low_af", super::util::count(het_low));
    out.put(
        "origin_edge_regions",
        strs(ORIGIN_EDGE.iter().map(|(a, b)| format!("m.{a}-{b}"))),
    );
    out.put("low_af_ceiling", Value::Float(LOW_AF));
    if het_artifact > 0 {
        out.put(
            "heteroplasmic_artifact_prone",
            super::util::count(het_artifact),
        );
        out.put(
            "artifact_prone_sites",
            strs(ARTIFACT_PRONE.iter().map(|x| format!("m.{x}"))),
        );
    }
    // Only when the pass ran, so a summary without it reads as before.
    if let Some(v) = shifted {
        out.put("shifted_pass", s(&v));
    }
    Ok(Some((p, out.val())))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polyc_span() {
        assert!(in_polyc(302, "A", "AC"));
        assert!(!in_polyc(300, "A", "G"));
        assert!(in_polyc(16189, "T", "C"));
        // The tract's last base is in it, the next base is not; an SNV just
        // before a tract is not, an insertion anchored there is.
        assert!(in_polyc(315, "C", "T"));
        assert!(!in_polyc(316, "C", "T"));
        assert!(!in_polyc(302, "A", "G"));
        // The AC repeat and the m.568-573 C run: indels only.
        assert!(in_polyc(513, "GCA", "G"));
        assert!(in_polyc(513, "G", "GCA"));
        assert!(in_polyc(567, "A", "AC"));
        assert!(in_polyc(567, "AC", "A"));
        assert!(!in_polyc(516, "C", "T"));
        assert!(!in_polyc(570, "C", "T"));
        assert!(!in_polyc(574, "A", "AC"));
        // A padded allele reads as its shortest form, and a deletion that
        // runs out of the repeat is more than a change of its length.
        assert!(in_polyc(513, "GCACACACACACCC", "GCACACACACCC"));
        assert!(!in_polyc(510, "CCAGCA", "C"));
        assert!(!in_polyc(520, "ACACACC", "A"));
    }

    #[test]
    fn indels_in_the_ac_repeat_and_hv3_c_run_are_length_variants() {
        let d = section(
            "chrM\t513\t.\tGCA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t516\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.30\n\
             chrM\t567\t.\tA\tAC\t50\tPASS\t.\tGT:AF\t0/1:0.30\n\
             chrM\t16189\t.\tT\tC\t50\tPASS\t.\tGT:AF\t0/1:0.50\n",
            "",
        );
        // Only the base change at m.516 counts as heteroplasmy.
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(1));
        let sites = items(at(&d, &["heteroplasmic_sites"]));
        assert_eq!(sites.len(), 1);
        assert_eq!(at(&sites[0], &["pos"]), &Value::Int(516));
        let listed: Vec<&Value> = items(at(&d, &["polyc_heteroplasmic"]))
            .iter()
            .map(|x| at(x, &["variant"]))
            .collect();
        assert_eq!(
            listed,
            [
                &s("chrM:513 GCA>G"),
                &s("chrM:567 A>AC"),
                &s("chrM:16189 T>C")
            ]
        );
        assert_eq!(
            at(&d, &["polyc_tracts"]),
            &strs(["m.303-315", "m.514-524", "m.568-573", "m.16184-16193"])
        );
    }

    const HEAD: &str =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    const ANNOT_HEAD: &str = "# clinvar\t2026-10-01\t-\n# gnomad\tv3.1\t-\n\
        chrom\tpos\tref\talt\tfilter\taf\tclinvar_id\tclinvar_significance\tclinvar_review\t\
        clinvar_condition\tgnomad_af_hom\tgnomad_af_het\tgnomad_max_hl\n";

    /// Step 20's section of a sample folder holding these chrM calls and
    /// annotation rows, read with the repository's `assets/`.
    fn section(vcf_body: &str, annot_body: &str) -> Value {
        section_with(HEAD, vcf_body, annot_body)
    }

    const CHECK_NO: &str = "Sample\tContamination Status\tContamination Level\nS\tNO\t0.00\n";

    /// [`section`] with the VCF header `head`, and a current Haplocheck
    /// report that found no contamination.
    fn section_with(head: &str, vcf_body: &str, annot_body: &str) -> Value {
        section_with_check(head, vcf_body, annot_body, Some(CHECK_NO))
    }

    fn section_with_check(
        head: &str,
        vcf_body: &str,
        annot_body: &str,
        check: Option<&str>,
    ) -> Value {
        section_with_check_at(head, vcf_body, annot_body, check, false)
    }

    /// The section with Haplocheck's report `check`, an hour older than the
    /// chrM calls when `stale`.
    fn section_with_check_at(
        head: &str,
        vcf_body: &str,
        annot_body: &str,
        check: Option<&str>,
        stale: bool,
    ) -> Value {
        let d = crate::testutil::Dir::new("chrm-flags");
        d.put_gz("mito/S_chrM_filtered.vcf.gz", &format!("{head}{vcf_body}"));
        if let Some(check) = check {
            d.put("mito/S_haplocheck.txt", check);
            if stale {
                let vcf = d.0.join("mito/S_chrM_filtered.vcf.gz");
                let then = std::fs::metadata(&vcf).unwrap().modified().unwrap()
                    - std::time::Duration::from_secs(3600);
                std::fs::File::options()
                    .write(true)
                    .open(d.0.join("mito/S_haplocheck.txt"))
                    .unwrap()
                    .set_modified(then)
                    .unwrap();
            }
        }
        d.put(
            "mito/S_chrM_annotated.tsv",
            format!("{ANNOT_HEAD}{annot_body}"),
        );
        let index = crate::collect::scan::FolderIndex::walk(&d.0);
        let dir = d.0.display().to_string();
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let c = Ctx {
            sample: "S",
            dir: &dir,
            assets,
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        mito(&c).unwrap().expect("a mito section").1
    }

    fn at<'v>(v: &'v Value, path: &[&str]) -> &'v Value {
        path.iter().fold(v, |v, k| match v {
            Value::Object(m) => m.get(*k).unwrap_or_else(|| panic!("no key {k} in {v:?}")),
            _ => panic!("{k}: not an object: {v:?}"),
        })
    }

    fn items(v: &Value) -> &[Value] {
        match v {
            Value::Array(a) => a,
            _ => panic!("not an array: {v:?}"),
        }
    }

    /// Each passing alternate of a multiallelic site is read at its own
    /// fraction: a minor 0.08 allele beside a 0.90 one is its own low-AF row,
    /// and a 0.06 allele beside a near-homoplasmic 0.96 one is not lost.
    #[test]
    fn each_alternate_of_a_multiallelic_site_keeps_its_own_fraction() {
        let d = section(
            "chrM\t8000\t.\tC\tT,A\t50\tPASS\t.\tGT:AF\t0/1/2:0.90,0.08\n\
             chrM\t9000\t.\tG\tA,C\t50\tPASS\t.\tGT:AF\t0/1/2:0.96,0.06\n",
            "",
        );
        let rows: Vec<(&Value, &Value, &Value, &Value)> = items(at(&d, &["heteroplasmic_sites"]))
            .iter()
            .map(|x| {
                (
                    at(x, &["pos"]),
                    at(x, &["alt"]),
                    at(x, &["af"]),
                    at(x, &["low_af"]),
                )
            })
            .collect();
        let (t, f) = (Value::Bool(true), Value::Bool(false));
        assert_eq!(
            rows,
            [
                (&Value::Int(8000), &s("T"), &Value::Float(0.9), &f),
                (&Value::Int(8000), &s("A"), &Value::Float(0.08), &t),
                (&Value::Int(9000), &s("C"), &Value::Float(0.06), &t),
            ]
        );
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(3));
        assert_eq!(at(&d, &["heteroplasmic_low_af"]), &Value::Int(2));
    }

    /// The annotation table's `# numt` line reaches the summary; without it
    /// there is no `numt` key.
    #[test]
    fn an_inactive_numt_filter_reaches_the_summary() {
        let call = "chrM\t8000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n";
        let d = section(call, &format!("{}\n", crate::mito::NUMT_DEFAULT));
        assert_eq!(
            at(&d, &["annotation", "numt"]),
            &s(
                "NuMT filter used a default depth (no median autosomal depth was given, so it \
                ran at depth 0 and marked no call as a possible NuMT)"
            )
        );
        let d = section(call, "");
        let Value::Object(a) = at(&d, &["annotation"]) else {
            panic!("annotation is not an object")
        };
        assert!(!a.contains_key("numt"));
    }

    /// An empty eKLIPse table, with the copy-number table's chrM read
    /// count beside it.
    fn deletions_with(copies: &str) -> Value {
        let d = crate::testutil::Dir::new("chrm-deletions");
        d.put_gz("mito/S_chrM_filtered.vcf.gz", HEAD);
        d.put("mito/S_haplocheck.txt", CHECK_NO);
        d.put("mito/S_chrM_annotated.tsv", ANNOT_HEAD);
        d.put(
            "mito/S_chrM_deletions.tsv",
            format!("{}\n", crate::mito::DEL_COLS.join("\t")),
        );
        d.put(
            "mito/S_mtdna_copies.tsv",
            format!("metric\tvalue\n{copies}"),
        );
        let index = crate::collect::scan::FolderIndex::walk(&d.0);
        let dir = d.0.display().to_string();
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let c = Ctx {
            sample: "S",
            dir: &dir,
            assets,
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        mito(&c).unwrap().expect("a mito section").1
    }

    /// The deletion section for eKLIPse rows `rows` (bkp5, bkp3, length,
    /// level_pct) with enough chrM reads to read them.
    fn deletions_rows(rows: &[(&str, &str, &str, &str)]) -> Value {
        let d = crate::testutil::Dir::new("chrm-deletion-rows");
        d.put_gz("mito/S_chrM_filtered.vcf.gz", HEAD);
        d.put("mito/S_haplocheck.txt", CHECK_NO);
        d.put("mito/S_chrM_annotated.tsv", ANNOT_HEAD);
        let mut table = format!("{}\n", crate::mito::DEL_COLS.join("\t"));
        for (b5, b3, len, level) in rows {
            table += &format!("{b5}\t{b3}\t{len}\t{level}\t.\t.\t.\t.\t.\t.\t.\n");
        }
        d.put("mito/S_chrM_deletions.tsv", table);
        d.put(
            "mito/S_mtdna_copies.tsv",
            "metric\tvalue\nstatus\tcalled\nreason\t.\nchrm_reads\t250000\n",
        );
        let index = crate::collect::scan::FolderIndex::walk(&d.0);
        let dir = d.0.display().to_string();
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let c = Ctx {
            sample: "S",
            dir: &dir,
            assets,
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        mito(&c).unwrap().expect("a mito section").1
    }

    /// Breakpoints at the i128 limits leave no first or last deleted base
    /// to compare: such a row matches no listed deletion and keeps the
    /// listing decision its level gives it.
    #[test]
    fn breakpoints_at_the_integer_limits_match_no_listed_deletion() {
        let (min, max) = (i128::MIN.to_string(), i128::MAX.to_string());
        let v = deletions_rows(&[
            // Under the list floor and far from the common deletion's 5'
            // end: the 3' end is never read, as before.
            ("0", &min, ".", "0.4"),
            // The 5' end overflows.
            (&max, "13447", ".", "5.0"),
            // The 5' end is the common deletion's, the 3' end overflows.
            ("8469", &min, ".", "5.0"),
            // The same, under the list floor: not listed.
            ("8469", &min, ".", "0.4"),
            // Control: the common deletion is still named.
            ("8469", "13447", "4977", "5.0"),
        ]);
        assert_eq!(at(&v, &["deletions", "total"]), &Value::Int(5));
        let listed = items(at(&v, &["deletions", "listed"]));
        let got: Vec<(&Value, &Value, bool, bool)> = listed
            .iter()
            .map(|r| {
                let Value::Object(m) = r else { panic!("{r:?}") };
                (
                    at(r, &["bkp5"]),
                    at(r, &["bkp3"]),
                    m.contains_key("known"),
                    m.contains_key("near_known"),
                )
            })
            .collect();
        let i = |x: i128| Value::Int(x);
        assert_eq!(
            got,
            [
                (&i(i128::MAX), &i(13447), false, false),
                (&i(8469), &i(i128::MIN), false, false),
                (&i(8469), &i(13447), true, false),
            ]
        );
    }

    #[test]
    fn an_empty_deletion_table_without_chrm_reads_is_not_a_zero() {
        for (copies, reads) in [
            (
                "status\tnot assessed\nreason\tno_chrM_reads\nchrm_reads\t.\n",
                "no",
            ),
            ("status\tcalled\nreason\t.\nchrm_reads\t400\n", "400"),
        ] {
            let v = deletions_with(copies);
            let Value::Object(m) = &v else {
                panic!("{v:?}")
            };
            assert!(!m.contains_key("deletions"), "{v:?}");
            let note = match at(&v, &["deletions_note"]) {
                Value::Str(n) => n.clone(),
                other => panic!("{other:?}"),
            };
            assert!(note.starts_with("not assessed"), "{note}");
            assert!(note.contains(&format!("{reads} chrM reads")), "{note}");
        }
        // Control: enough chrM reads keep the zero.
        let v = deletions_with("status\tcalled\nreason\t.\nchrm_reads\t250000\n");
        assert_eq!(at(&v, &["deletions", "total"]), &Value::Int(0));
    }

    #[test]
    fn origin_edge_call_is_flagged_and_stays_counted() {
        let d = section(
            "chrM\t16\t.\tA\tT\t50\tPASS\t.\tGT:AF\t0/1:0.12\n\
             chrM\t16050\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.30\n\
             chrM\t8000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n",
            "chrM\t16\tA\tT\tPASS\t0.12\t5\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n",
        );
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(3));
        assert_eq!(at(&d, &["heteroplasmic_origin_edge"]), &Value::Int(2));
        assert_eq!(at(&d, &["heteroplasmic_low_af"]), &Value::Int(0));
        let sites = items(at(&d, &["heteroplasmic_sites"]));
        let flags: Vec<(&Value, &Value, &Value)> = sites
            .iter()
            .map(|x| (at(x, &["pos"]), at(x, &["origin_edge"]), at(x, &["low_af"])))
            .collect();
        let (t, f) = (Value::Bool(true), Value::Bool(false));
        assert_eq!(
            flags,
            [
                (&Value::Int(16), &t, &f),
                (&Value::Int(16050), &t, &f),
                (&Value::Int(8000), &f, &f)
            ]
        );
        // The ClinVar class still counts; the listed call carries the flag.
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["origin_edge"]), &t);
        assert_eq!(at(v, &["low_af"]), &f);
        assert_eq!(
            at(&d, &["origin_edge_regions"]),
            &strs(["m.1-500", "m.16000-16569"])
        );
        assert_eq!(at(&d, &["low_af_ceiling"]), &Value::Float(0.10));
    }

    #[test]
    fn after_the_shifted_pass_no_call_is_flagged_at_the_origin() {
        let body = "chrM\t16\t.\tA\tT\t50\tPASS\t.\tGT:AF\t0/1:0.12\n\
             chrM\t16050\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.30\n";
        let annot =
            "chrM\t16\tA\tT\tPASS\t0.12\t5\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n";
        let mark = "chrM:16025-16569 and chrM:1-575 from the rotated chrM";
        let head = format!(
            "##fileformat=VCFv4.2\n{SHIFTED_MARK}{mark}\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        );
        let f = Value::Bool(false);
        let d = section_with(&head, body, annot);
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(2));
        assert_eq!(at(&d, &["heteroplasmic_origin_edge"]), &Value::Int(0));
        for site in items(at(&d, &["heteroplasmic_sites"])) {
            assert_eq!(at(site, &["origin_edge"]), &f, "{site:?}");
        }
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["origin_edge"]), &f);
        assert_eq!(at(&d, &["shifted_pass"]), &s(mark));
        // The same calls without the line: both flagged, and no new key.
        let d = section(body, annot);
        assert_eq!(at(&d, &["heteroplasmic_origin_edge"]), &Value::Int(2));
        match &d {
            Value::Object(m) => assert!(!m.contains_key("shifted_pass")),
            _ => panic!("not an object"),
        }
    }

    #[test]
    fn a_linear_call_kept_by_the_shifted_merge_keeps_its_origin_flag() {
        // shift-back keeps a linear call where a rotated call across the
        // origin was dropped; that call never had the rotated alignment.
        let body = "chrM\t16\t.\tA\tT\t50\tPASS\tOG_LINEAR_PASS\tGT:AF\t0/1:0.12\n\
             chrM\t16050\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.30\n";
        let annot =
            "chrM\t16\tA\tT\tPASS\t0.12\t5\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n";
        let mark = "chrM:16025-16569 and chrM:1-575 from the rotated chrM";
        let head = format!(
            "##fileformat=VCFv4.2\n{SHIFTED_MARK}{mark}\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        );
        let d = section_with(&head, body, annot);
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(2));
        assert_eq!(at(&d, &["heteroplasmic_origin_edge"]), &Value::Int(1));
        let sites = items(at(&d, &["heteroplasmic_sites"]));
        assert_eq!(at(&sites[0], &["origin_edge"]), &Value::Bool(true));
        assert_eq!(at(&sites[1], &["origin_edge"]), &Value::Bool(false));
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["origin_edge"]), &Value::Bool(true));
    }

    #[test]
    fn a_padded_linear_call_and_its_trimmed_row_share_the_origin_flag() {
        // GAT>GACT at m.1 is A>AC at m.2 once trimmed, the form of its row
        // in the annotation list. Both outputs give it the same flag.
        let body = "chrM\t1\t.\tGAT\tGACT\t50\tPASS\tOG_LINEAR_PASS\tGT:AF\t0/1:0.12\n";
        let annot =
            "chrM\t2\tA\tAC\tPASS\t0.12\t5\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n";
        let mark = "chrM:16025-16569 and chrM:1-575 from the rotated chrM";
        let head = format!(
            "##fileformat=VCFv4.2\n{SHIFTED_MARK}{mark}\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        );
        let d = section_with(&head, body, annot);
        let sites = items(at(&d, &["heteroplasmic_sites"]));
        assert_eq!(at(&sites[0], &["origin_edge"]), &Value::Bool(true));
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["origin_edge"]), &Value::Bool(true));
    }

    #[test]
    fn no_clinvar_file_means_no_clinvar_count() {
        let annot = "chrM\t3243\tA\tG\tPASS\t0.3\t.\t.\t.\t.\t0\t0\t0\n";
        let calls = "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.3\n";
        for (clinvar, counted) in [
            ("# clinvar\tnot annotated\tno ClinVar file given\n", false),
            ("# clinvar\t2026-10-01\t-\n", true),
        ] {
            let d = crate::testutil::Dir::new("chrm-no-clinvar");
            d.put_gz("mito/S_chrM_filtered.vcf.gz", &format!("{HEAD}{calls}"));
            d.put("mito/S_haplocheck.txt", CHECK_NO);
            d.put(
                "mito/S_chrM_annotated.tsv",
                format!(
                    "{clinvar}{}{annot}",
                    &ANNOT_HEAD[ANNOT_HEAD.find("# gnomad").unwrap()..]
                ),
            );
            let index = crate::collect::scan::FolderIndex::walk(&d.0);
            let dir = d.0.display().to_string();
            let c = Ctx {
                sample: "S",
                dir: &dir,
                assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"),
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            let v = mito(&c).unwrap().expect("a mito section").1;
            let Value::Object(a) = at(&v, &["annotation"]) else {
                panic!("no annotation")
            };
            assert_eq!(a.contains_key("clinvar_plp"), counted, "{clinvar}: {a:?}");
            if counted {
                assert_eq!(a.get("clinvar_plp"), Some(&Value::Int(0)));
            }
        }
    }

    #[test]
    fn zero_star_and_cell_culture_clinvar_rows_are_listed_but_not_counted() {
        let calls = "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.60\n\
             chrM\t5000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t5001\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t5002\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t5003\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t2939\t.\tC\tA\t50\tPASS\t.\tGT:AF\t0/1:0.30\n";
        // A 1-star disease record; four 0-star ones (no assertion
        // criteria, a status without stars that a denylist would miss,
        // no status (`.`), an empty status); a 1-star cell-culture trait.
        let annot = "chrM\t3243\tA\tG\tPASS\t0.6\t9589\tPathogenic\tcriteria_provided,_single_submitter\tMELAS\t0\t0\t0\n\
             chrM\t5000\tC\tT\tPASS\t0.4\t1\tPathogenic\tno_assertion_criteria_provided\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t5001\tC\tT\tPASS\t0.4\t2\tLikely_pathogenic\tno_classification_for_the_single_variant\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t5002\tC\tT\tPASS\t0.4\t3\tPathogenic\t.\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t5003\tC\tT\tPASS\t0.4\t4\tPathogenic\t\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t2939\tC\tA\tPASS\t0.3\t9627\tPathogenic\tcriteria_provided,_single_submitter\tChloramphenicol_resistance|not_provided\t0\t0\t0\n";
        let field = |d: &Value, k: &str| -> Vec<Option<Value>> {
            items(at(d, &["annotation", "variants"]))
                .iter()
                .map(|v| match v {
                    Value::Object(m) => m.get(k).cloned(),
                    _ => panic!("not an object"),
                })
                .collect()
        };
        let zero = Some(s(NOT_COUNTED_ZERO_STAR));
        let unknown = Some(s(NOT_COUNTED_NO_STATUS));
        let d = section(calls, annot);
        // Only the 1-star disease record is a disease signal.
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
        assert_eq!(
            field(&d, "clinvar_not_counted"),
            [
                None,
                zero,
                unknown.clone(),
                unknown.clone(),
                unknown,
                Some(s(NOT_COUNTED_NOT_DISEASE))
            ]
        );
        // With the origin unresolved (no Haplocheck report), only the
        // counted record asks for review: a row left out of the count must
        // not raise the live view's attention through its origin either.
        let d = section_with_check(HEAD, calls, annot, None);
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(0));
        assert_eq!(
            field(&d, "origin_unresolved"),
            [Some(Value::Bool(true)), None, None, None, None, None]
        );
    }

    #[test]
    fn edge_bounds_are_inclusive() {
        assert!(at_origin_edge(500, "C", "T"));
        assert!(!at_origin_edge(501, "C", "T"));
        assert!(!at_origin_edge(15999, "C", "T"));
        assert!(at_origin_edge(16000, "C", "T"));
        // A deletion anchored before the edge reaches into it.
        assert!(at_origin_edge(15998, "CAT", "C"));
        // A padded insertion reads as its minimal form: AC>ACT at m.499 is
        // C>CT at m.500, an insertion after the edge.
        assert!(!at_origin_edge(500, "C", "CT"));
        assert!(!at_origin_edge(499, "AC", "ACT"));
    }

    #[test]
    fn allele_filter_and_positive_haplocheck_gate_disease_attribution() {
        let mixed = "chrM\t3243\t.\tA\tC,G\t50\tPASS\tAS_FilterStatus=SITE|base_qual\tGT:AF\t1/2:0.08,0.6\n";
        let annot = "chrM\t3243\tA\tG\tPASS\t0.6\t9589\tPathogenic\tcriteria_provided,_single_submitter\tMELAS\t0\t0\t0\n";
        let d = section(mixed, annot);
        let candidate = &items(at(&d, &["confirmed"]))[0];
        assert_eq!(at(candidate, &["filter"]), &s("base_qual"));
        assert_eq!(at(candidate, &["af"]), &s("0.6"));
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(0));
        let called = &items(at(&d, &["heteroplasmic_sites"]))[0];
        assert_eq!(at(called, &["alt"]), &s("C"));
        assert_eq!(at(called, &["af"]), &Value::Float(0.08));

        let passing = mixed.replace("SITE|base_qual", "SITE|SITE");
        for (check, contaminated, unreadable) in [
            // No report for these calls is no evidence of a single origin.
            (None, true, false),
            (Some(CHECK_NO), false, false),
            (
                Some("Sample\tContamination Status\tContamination Level\nS\tYES\t0.10\n"),
                true,
                false,
            ),
            (
                Some("Sample\tContamination Status\tContamination Level\nS\tND\t.\n"),
                true,
                false,
            ),
            (Some("Sample\tunexpected column\nS\tYES\n"), true, true),
        ] {
            let d = section_with_check(HEAD, &passing, annot, check);
            let candidate = &items(at(&d, &["confirmed"]))[0];
            assert_eq!(at(candidate, &["filter"]), &s("PASS"));
            if unreadable {
                assert!(
                    matches!(at(&d, &["contamination_note"]), Value::Str(note) if note.contains("could not be read"))
                );
            }
            assert_eq!(
                at(&d, &["annotation", "clinvar_plp"]),
                &Value::Int(i128::from(!contaminated))
            );
            if contaminated {
                assert_eq!(at(candidate, &["origin_unresolved"]), &Value::Bool(true));
                let listed = &items(at(&d, &["annotation", "variants"]))[0];
                assert_eq!(at(listed, &["origin_unresolved"]), &Value::Bool(true));
            }
        }
    }

    #[test]
    fn mito_review_retains_unresolved_plp_from_current_and_legacy_annotations() {
        let calls = "chrM\t3243\t.\tA\tC,G\t50\tPASS\tAS_FilterStatus=base_qual|.\tGT:AF\t1/2:0.20,0.60\n\
                     chrM\t5000\t.\tC\tT\t50\tPASS\tAS_FilterStatus=SITE\tGT:AF\t0/1:0.30\n";
        for filter in ["unresolved_allele_filter", "PASS"] {
            let annot = format!(
                "chrM\t3243\tA\tC\tPASS\t0.20\t9\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n\
                 chrM\t3243\tA\tG\t{filter}\t0.60\t8\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n\
                 chrM\t5000\tC\tT\tPASS\t0.30\t7\tLikely_pathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n"
            );
            let d = section(calls, &annot);
            let listed = items(at(&d, &["annotation", "variants"]));
            assert_eq!(listed.len(), 2, "{filter}: {listed:?}");
            assert_eq!(at(&listed[0], &["alt"]), &s("G"));
            assert_eq!(at(&listed[0], &["filter"]), &s("unresolved_allele_filter"));
            assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
            assert_eq!(
                at(&d, &["annotation", "clinvar_plp_unresolved_filter"]),
                &Value::Int(1)
            );
            assert_eq!(at(&d, &["pass"]), &Value::Int(1));
            assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(1));
        }
    }

    #[test]
    fn a_missing_or_stale_haplocheck_report_withholds_attribution() {
        let calls = "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.6\n";
        let annot = "chrM\t3243\tA\tG\tPASS\t0.6\t9589\tPathogenic\tcriteria_provided,_single_submitter\tMELAS\t0\t0\t0\n";
        let t = Value::Bool(true);
        for (check, stale, why) in [
            (None, false, "has not checked these chrM calls"),
            (Some(CHECK_NO), true, "older than the chrM calls"),
        ] {
            let d = section_with_check_at(HEAD, calls, annot, check, stale);
            assert!(
                matches!(at(&d, &["contamination_note"]), Value::Str(n) if n.contains(why) && n.contains("unresolved")),
                "{d:?}"
            );
            assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(0));
            let listed = &items(at(&d, &["annotation", "variants"]))[0];
            assert_eq!(at(listed, &["origin_unresolved"]), &t);
            let candidate = &items(at(&d, &["confirmed"]))[0];
            assert_eq!(at(candidate, &["origin_unresolved"]), &t);
        }
        // A current report that says NO attributes the call to the sample.
        let d = section_with_check_at(HEAD, calls, annot, Some(CHECK_NO), false);
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
        match &d {
            Value::Object(m) => assert!(!m.contains_key("contamination_note")),
            _ => panic!("not an object"),
        }
    }

    #[test]
    fn a_no_class_record_that_names_a_disease_is_listed() {
        // Homoplasmic, or under 5%: listed only for their ClinVar record.
        let d = section(
            "chrM\t14864\t.\tT\tC\t50\tPASS\t.\tGT:AF\t1:1.0\n\
             chrM\t1644\t.\tG\tT\t50\tPASS\t.\tGT:AF\t0/1:0.03\n\
             chrM\t263\t.\tA\tG\t50\tPASS\t.\tGT:AF\t1:1.0\n\
             chrM\t9000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t1:0.99\n\
             chrM\t9100\t.\tC\tT\t50\tPASS\t.\tGT:AF\t1:0.99\n",
            "chrM\t14864\tT\tC\tPASS\t1.0\t1\tnot_provided\tno_classification_provided\tMELAS_syndrome\t.\t.\t.\n\
             chrM\t1644\tG\tT\tPASS\t0.03\t2\tnot_provided\tno_classification_provided\tLeigh_syndrome|not_provided\t.\t.\t.\n\
             chrM\t263\tA\tG\tPASS\t1.0\t3\tnot_provided\tno_classification_provided\tnot_provided|not_specified\t.\t.\t.\n\
             chrM\t9000\tC\tT\tPASS\t0.99\t4\tBenign\tcriteria\tMELAS_syndrome\t.\t.\t.\n\
             chrM\t9100\tC\tT\tPASS\t0.99\t5\tLikely_benign|not_provided\tcriteria\tMELAS_syndrome\t.\t.\t.\n",
        );
        let listed: Vec<&Value> = items(at(&d, &["annotation", "variants"]))
            .iter()
            .map(|v| at(v, &["pos"]))
            .collect();
        // With no condition, or with a benign class, a homoplasmic call stays out.
        assert_eq!(listed, [&s("14864"), &s("1644")]);
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(0));
    }

    #[test]
    fn a_listed_call_under_the_heteroplasmy_floor_is_flagged_low_af() {
        // 3% is under the 5% floor of the heteroplasmy count, but a PASS
        // ClinVar P/LP call is listed at any AF: it carries the flag.
        let d = section(
            "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.03\n",
            "chrM\t3243\tA\tG\tPASS\t0.03\t9589\tPathogenic\tcriteria_provided,_single_submitter\tMELAS\t0\t0\t0\n",
        );
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(0));
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
        let listed = items(at(&d, &["annotation", "variants"]));
        assert_eq!(listed.len(), 1);
        assert_eq!(at(&listed[0], &["low_af"]), &Value::Bool(true));
    }

    #[test]
    fn artifact_prone_sites_are_flagged_and_counted_apart() {
        let body = "chrM\t302\t.\tA\tC\t50\tPASS\t.\tGT:AF\t0/1:0.20\n\
             chrM\t8000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
             chrM\t16182\t.\tA\tC\t50\tPASS\t.\tGT:AF\t0/1:0.30\n";
        let annot = "chrM\t16182\tA\tC\tPASS\t0.30\t.\t.\t.\t.\t.\t.\t.\n";
        // After the shifted pass the origin flag is off, so this flag is
        // the only one these calls carry.
        let head = format!(
            "##fileformat=VCFv4.2\n{SHIFTED_MARK}chrM:16025-16569 and chrM:1-575 from the rotated chrM\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        );
        let d = section_with(&head, body, annot);
        // Outside the ordinary heteroplasmic total, still listed and flagged.
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(1));
        assert_eq!(at(&d, &["heteroplasmic_artifact_prone"]), &Value::Int(2));
        assert_eq!(
            at(&d, &["artifact_prone_sites"]),
            &strs(["m.301", "m.302", "m.310", "m.316", "m.3107", "m.16182"])
        );
        let sites = items(at(&d, &["heteroplasmic_sites"]));
        let flagged: Vec<bool> = sites
            .iter()
            .map(|x| matches!(x, Value::Object(m) if m.get("artifact_prone") == Some(&Value::Bool(true))))
            .collect();
        assert_eq!(flagged, [true, false, true]);
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["artifact_prone"]), &Value::Bool(true));
        // Step 20's mask filters them (FILTER artifact_prone_site): the same
        // reading, and a call another filter rejected stays out.
        let masked =
            body.replace(
                "302\t.\tA\tC\t50\tPASS",
                "302\t.\tA\tC\t50\tartifact_prone_site",
            )
            .replace(
                "16182\t.\tA\tC\t50\tPASS",
                "16182\t.\tA\tC\t50\tartifact_prone_site",
            ) + "chrM\t3107\t.\tN\tC\t50\tartifact_prone_site;weak_evidence\t.\tGT:AF\t0/1:0.30\n";
        let m = section_with(&head, &masked, annot);
        assert_eq!(at(&m, &["heteroplasmic"]), &Value::Int(1));
        assert_eq!(at(&m, &["heteroplasmic_artifact_prone"]), &Value::Int(2));
        assert_eq!(at(&m, &["pass"]), &Value::Int(1));
        assert_eq!(
            items(at(&m, &["heteroplasmic_sites"])).len(),
            3,
            "{:?}",
            at(&m, &["heteroplasmic_sites"])
        );
        // GATK's mask reads the reference bases, anchor included.
        assert!(artifact_prone(302, "A", "AC"));
        assert!(artifact_prone(3105, "ACN", "A"));
        assert!(!artifact_prone(317, "C", "T"));
        assert!(!artifact_prone(16181, "C", "T"));
    }

    /// Step 20's own files: GATK 4.7.0.0 VariantFiltration with
    /// `--apply-allele-specific-filters --mask` puts the mask's name in FILTER
    /// (when every ALT is masked) and in each masked ALT's AS_FilterStatus,
    /// and `og mito annotate` copies that filter into its table.
    #[test]
    fn a_masked_call_keeps_its_evidence_from_the_calls_to_the_annotation_list() {
        let d = crate::testutil::Dir::new("chrm-masked-chain");
        let body = [
            // One ALT, masked.
            "302\t.\tA\tC\t.\tartifact_prone_site\tAS_FilterStatus=artifact_prone_site\tGT:AF\t0/1:0.20",
            // Only the deletion reaches m.301: the site stays PASS.
            "300\t.\tAA\tA,TA\t.\tPASS\tAS_FilterStatus=artifact_prone_site|SITE\tGT:AF\t0/1/2:0.11,0.30",
            // The second ALT failed for its own reason too.
            "3107\t.\tN\tC,T\t.\tartifact_prone_site\tAS_FilterStatus=artifact_prone_site|base_qual,artifact_prone_site\tGT:AF\t0/1/2:0.25,0.35",
            // Masked and a possible NuMT.
            "16182\t.\tA\tC\t.\tartifact_prone_site;possible_numt\tAS_FilterStatus=artifact_prone_site,possible_numt\tGT:AF\t0/1:0.40",
            "8000\t.\tC\tT\t.\tPASS\tAS_FilterStatus=SITE\tGT:AF\t0/1:0.45",
        ]
        .map(|r| format!("chrM\t{r}\n"))
        .concat();
        d.put_gz("mito/S_chrM_filtered.vcf.gz", &format!("{HEAD}{body}"));
        d.put("mito/S_haplocheck.txt", CHECK_NO);
        let vcf =
            d.0.join("mito/S_chrM_filtered.vcf.gz")
                .display()
                .to_string();
        let (head, rows) = crate::mito::annotate(&vcf, None, None, false, None).unwrap();
        let mut table = format!("{}\n{}\n", head.join("\n"), ANNOT_COLS.join("\t"));
        for r in &rows {
            table += &format!("{}\n", r.join("\t"));
        }
        d.put("mito/S_chrM_annotated.tsv", table);
        let index = crate::collect::scan::FolderIndex::walk(&d.0);
        let dir = d.0.display().to_string();
        let c = Ctx {
            sample: "S",
            dir: &dir,
            assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"),
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        let v = mito(&c).unwrap().expect("a mito section").1;
        let rows = |list: &[Value]| -> Vec<(String, String, bool)> {
            list.iter()
                .map(|x| {
                    let text = |k: &str| match at(x, &[k]) {
                        Value::Str(t) => t.clone(),
                        Value::Int(i) => i.to_string(),
                        other => panic!("{k}: {other:?}"),
                    };
                    let flag = matches!(x, Value::Object(m) if m.get("artifact_prone") == Some(&Value::Bool(true)));
                    (text("pos"), text("alt"), flag)
                })
                .collect()
        };
        let r = |pos: &str, alt: &str, flag: bool| (pos.to_owned(), alt.to_owned(), flag);
        assert_eq!(
            rows(items(at(&v, &["heteroplasmic_sites"]))),
            [
                r("302", "C", true),
                r("300", "A", true),
                r("300", "TA", false),
                r("3107", "C", true),
                r("8000", "T", false),
            ]
        );
        assert_eq!(at(&v, &["heteroplasmic"]), &Value::Int(2));
        assert_eq!(at(&v, &["heteroplasmic_artifact_prone"]), &Value::Int(3));
        assert_eq!(at(&v, &["pass"]), &Value::Int(2));
        let listed = items(at(&v, &["annotation", "variants"]));
        assert_eq!(
            rows(listed),
            [
                r("302", "C", true),
                r("300", "A", true),
                r("300", "T", false),
                r("3107", "C", true),
                r("8000", "T", false),
            ]
        );
        assert_eq!(at(&listed[0], &["af"]), &s("0.20"));
        assert_eq!(at(&listed[0], &["filter"]), &s("artifact_prone_site"));
        assert!(matches!(&listed[4], Value::Object(m) if !m.contains_key("filter")));
    }

    /// A masked ClinVar P/LP row is listed with its class and its flag, out
    /// of the P/LP count, which holds calls no filter rejected.
    #[test]
    fn a_masked_plp_row_is_listed_and_not_counted() {
        let calls = "chrM\t3107\t.\tN\tC\t50\tartifact_prone_site\tAS_FilterStatus=artifact_prone_site\tGT:AF\t0/1:0.30\n\
             chrM\t3243\t.\tA\tG\t50\tPASS\tAS_FilterStatus=SITE\tGT:AF\t0/1:0.60\n";
        let annot = "chrM\t3107\tN\tC\tartifact_prone_site\t0.30\t5\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n\
             chrM\t302\tA\tC\tartifact_prone_site;weak_evidence\t0.30\t6\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n\
             chrM\t3243\tA\tG\tPASS\t0.60\t9589\tPathogenic\treviewed_by_expert_panel\t.\t.\t.\t.\n";
        for check in [Some(CHECK_NO), None] {
            let d = section_with_check(HEAD, calls, annot, check);
            let listed = items(at(&d, &["annotation", "variants"]));
            assert_eq!(listed.len(), 2, "{listed:?}");
            assert_eq!(at(&listed[0], &["pos"]), &s("3107"));
            assert_eq!(at(&listed[0], &["clinvar_significance"]), &s("Pathogenic"));
            assert_eq!(at(&listed[0], &["artifact_prone"]), &Value::Bool(true));
            // Only a call that passed is a disease-associated observation.
            assert!(
                matches!(&listed[0], Value::Object(m) if !m.contains_key("origin_unresolved")),
                "{listed:?}"
            );
            assert_eq!(
                at(&d, &["annotation", "clinvar_plp"]),
                &Value::Int(i128::from(check.is_some()))
            );
        }
    }

    #[test]
    fn a_call_at_m310_stays_in_the_polyc_list_out_of_both_counts() {
        // m.310 is artifact-prone and inside the m.303-315 poly-C tract. The
        // tract rule runs first, so a substitution there and a masked length
        // call are both tract calls: listed there, in neither count.
        let body = "chrM\t310\t.\tT\tC\t50\tPASS\t.\tGT:AF\t0/1:0.20\n\
             chrM\t310\t.\tT\tTC\t50\tartifact_prone_site\t.\tGT:AF\t0/1:0.30\n";
        let annot = "chrM\t310\tT\tC\tPASS\t0.20\t.\t.\t.\t.\t.\t.\t.\n";
        let d = section(body, annot);
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(0));
        assert!(
            matches!(&d, Value::Object(m) if m.get("heteroplasmic_artifact_prone").is_none()),
            "{d:?}"
        );
        assert!(items(at(&d, &["heteroplasmic_sites"])).is_empty());
        // The mask keeps the masked call out of the PASS count.
        assert_eq!(at(&d, &["pass"]), &Value::Int(1));
        let polyc = items(at(&d, &["polyc_heteroplasmic"]));
        assert_eq!(polyc.len(), 2, "{polyc:?}");
        assert_eq!(at(&polyc[0], &["substitution"]), &Value::Bool(true));
        assert!(matches!(&polyc[1], Value::Object(m) if m.get("substitution").is_none()));
        // The annotation row carries both flags.
        let v = &items(at(&d, &["annotation", "variants"]))[0];
        assert_eq!(at(v, &["polyc"]), &Value::Bool(true));
        assert_eq!(at(v, &["artifact_prone"]), &Value::Bool(true));
    }

    #[test]
    fn low_level_m3243_is_flagged_and_keeps_attention() {
        let d = section(
            "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:AF\t0/1:0.07\n\
             chrM\t9000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t1:0.99\n",
            "chrM\t3243\tA\tG\tPASS\t0.07\t9589\tPathogenic\tcriteria_provided,_single_submitter\tMELAS\t0\t0\t0\n\
             chrM\t9000\tC\tT\tPASS\t0.99\t7\tUncertain_significance\t.\t.\t.\t.\t.\n",
        );
        let (t, f) = (Value::Bool(true), Value::Bool(false));
        assert_eq!(at(&d, &["heteroplasmic"]), &Value::Int(1));
        assert_eq!(at(&d, &["heteroplasmic_low_af"]), &Value::Int(1));
        assert_eq!(at(&d, &["heteroplasmic_origin_edge"]), &Value::Int(0));
        let site = &items(at(&d, &["heteroplasmic_sites"]))[0];
        assert_eq!(
            (at(site, &["low_af"]), at(site, &["origin_edge"])),
            (&t, &f)
        );
        // What draws attention stays: the ClinVar P/LP count and the
        // confirmed variant, with its PASS filter and AF.
        assert_eq!(at(&d, &["annotation", "clinvar_plp"]), &Value::Int(1));
        let conf = items(at(&d, &["confirmed"]));
        assert_eq!(conf.len(), 1);
        assert_eq!(at(&conf[0], &["hgvs"]), &s("m.3243A>G"));
        assert_eq!(at(&conf[0], &["filter"]), &s("PASS"));
        assert_eq!(at(&conf[0], &["af"]), &s("0.07"));
        let listed = items(at(&d, &["annotation", "variants"]));
        assert_eq!(listed.len(), 2);
        assert_eq!(at(&listed[0], &["low_af"]), &t);
        // A homoplasmic call is never low level.
        assert_eq!(at(&listed[1], &["low_af"]), &f);
        assert_eq!(at(&listed[1], &["origin_edge"]), &f);
    }

    #[test]
    fn a_deletion_of_m1_padded_after_it_spans_only_the_deleted_bases() {
        // A deletion of m.1-302, padded with m.303: REF is 303 bases.
        let r = format!("G{}C", "A".repeat(301));
        assert_eq!(mito_span(1, &r, "C"), (1, 302));
        assert!(!in_polyc(1, &r, "C"));
        // m.303 is the padding base, so the call is not poly-C (it spans m.301-302, artifact-prone).
        let body = format!("chrM\t1\t.\t{r}\tC\t50\tPASS\t.\tGT:AF\t0/1:0.20\n");
        let d = section(&body, "");
        assert_eq!(at(&d, &["heteroplasmic_artifact_prone"]), &Value::Int(1));
        // Padded before the deleted bases, as everywhere else, it reaches m.303.
        let left = format!("G{}", "C".repeat(302));
        assert_eq!(mito_span(1, &left, "G"), (2, 303));
        assert!(in_polyc(1, &left, "G"));
    }
}
