//! `og comphet codons`: the SNVs of one codon read together.
//!
//! VEP annotates each record alone. This lists each codon with two or more
//! called SNVs ([`og_vcf::codon`]), calculates what applying only the listed
//! substitutions to the reference codon would give, and reports raw genotypes,
//! per-pair caller `GT`/`PS` phase, and fragment 4-tuples `(both/first/second/
//! neither)` beside it. It never claims which protein the person makes and
//! never changes a VEP annotation.

use std::collections::BTreeSet;
use std::io::Write;

use og_io::AtomicFile;
use og_vcf::codon::{
    CodonRow, ExcludedSnv, Group, ReadQuad, RowVariant, Scan, Status, aa_name, format_caller_phase,
    format_reading, scan_sample, translate, write_table, write_unavailable,
};

use crate::args::Args;
use crate::comphet::{Reads, Var};

/// The population frequency below which a variant is rare, as
/// `og vcf csq-rank` has it.
const RARE_AF: f64 = 0.01;

fn var(s: &Scan, g: &Group, member: usize) -> Var {
    let v = &s.snvs[g.members[member].snv];
    (v.chrom.clone(), v.pos, v.ref_.clone(), v.alt.clone())
}

fn row_variant(s: &Scan, g: &Group, member: usize) -> RowVariant {
    let v = &s.snvs[g.members[member].snv];
    RowVariant {
        chrom: v.chrom.clone(),
        pos: u64::try_from(v.pos).unwrap_or(0),
        ref_: v.ref_.as_bytes()[0],
        alt: v.alt.as_bytes()[0],
    }
}

/// The rare tier of the codon: a copy with every change is at most as common
/// as the rarest of them.
fn tier(s: &Scan, afs: &[Option<f64>]) -> &'static str {
    let lowest = afs.iter().flatten().copied().fold(f64::INFINITY, f64::min);
    if !s.has_frequency {
        "none"
    } else if lowest < RARE_AF {
        "rare"
    } else if afs.iter().any(Option::is_none) {
        "unknown"
    } else {
        "common"
    }
}

fn frequency_cells(s: &Scan, afs: &[Option<f64>]) -> (String, String) {
    let lowest = afs.iter().flatten().copied().reduce(f64::min);
    let lowest_af = lowest.map_or(".".to_owned(), |v| format!("{v}"));
    (lowest_af, tier(s, afs).to_owned())
}

fn read_cells(
    s: &Scan,
    g: &Group,
    members: &[usize],
    reads: Option<&mut Reads>,
    skip: Option<&str>,
) -> Result<(String, String), String> {
    if let Some(why) = skip {
        return Ok((".".to_owned(), why.to_owned()));
    }
    let Some(r) = reads else {
        return Ok((".".to_owned(), "no BAM".to_owned()));
    };
    let chrom = &s.snvs[g.members[members[0]].snv].chrom;
    match *members {
        [a, b] => {
            let (v1, v2) = (var(s, g, a), var(s, g, b));
            match r.pair_quad(&v1, &v2)? {
                Some((both, first_only, second_only, neither)) => {
                    let q = ReadQuad {
                        both,
                        first_only,
                        second_only,
                        neither,
                    };
                    Ok((q.format(), ".".to_owned()))
                }
                None => Ok((".".to_owned(), format!("the BAM has no contig {chrom}"))),
            }
        }
        [a, b, c] => {
            let (v1, v2, v3) = (var(s, g, a), var(s, g, b), var(s, g, c));
            let q12 = r.pair_quad(&v1, &v2)?;
            let q13 = r.pair_quad(&v1, &v3)?;
            let q23 = r.pair_quad(&v2, &v3)?;
            match (q12, q13, q23) {
                (Some(a12), Some(a13), Some(a23)) => {
                    let fmt = |(both, first_only, second_only, neither)| {
                        ReadQuad {
                            both,
                            first_only,
                            second_only,
                            neither,
                        }
                        .format()
                    };
                    Ok((
                        format!("1+2={}, 1+3={}, 2+3={}", fmt(a12), fmt(a13), fmt(a23)),
                        ".".to_owned(),
                    ))
                }
                _ => Ok((".".to_owned(), format!("the BAM has no contig {chrom}"))),
            }
        }
        _ => Ok((".".to_owned(), "unsupported subset size".to_owned())),
    }
}

fn validate_skip(reason: &str) -> Result<(), &'static str> {
    if reason.trim().is_empty() {
        return Err("--skip reason must not be empty or blank");
    }
    if reason.chars().any(char::is_control) {
        return Err("--skip must not contain control characters");
    }
    if reason.trim() == "." {
        return Err("--skip reason must not be '.'");
    }
    Ok(())
}

/// Build all rows for `scan` using `reads` (or `skip`), tagged with `sample`.
pub fn build_rows(
    s: &Scan,
    sample: &str,
    mut reads: Option<&mut Reads>,
    skip: Option<&str>,
) -> Result<Vec<CodonRow>, String> {
    if let Some(why) = skip {
        validate_skip(why).map_err(str::to_owned)?;
    }
    let mut out = Vec::new();
    for g in &s.groups {
        let in_file = g.in_file_note(&s.snvs).to_owned();
        if let Some(reason) = g.not_read_reason(&s.snvs) {
            let indices: Vec<usize> = (0..g.members.len()).collect();
            let afs: Vec<Option<f64>> = indices
                .iter()
                .map(|&m| s.snvs[g.members[m].snv].af)
                .collect();
            let (lowest_af, freq_tier) = frequency_cells(s, &afs);
            out.push(CodonRow {
                sample: sample.to_owned(),
                gene: g.gene.clone(),
                transcript: g.transcript.clone(),
                codon_pos: g.protein_position,
                ref_codon: g.codon,
                ref_aa: ".".to_owned(),
                variants: indices.iter().map(|&m| row_variant(s, g, m)).collect(),
                genotypes: indices
                    .iter()
                    .map(|&m| s.snvs[g.members[m].snv].gt.clone())
                    .collect(),
                phase_sets: indices
                    .iter()
                    .map(|&m| s.snvs[g.members[m].snv].ps.clone())
                    .collect(),
                caller_phase: ".".to_owned(),
                read_counts: ".".to_owned(),
                reads_note: ".".to_owned(),
                combined_codon: ".".to_owned(),
                combined_aa: ".".to_owned(),
                effect: None,
                excluded_in_codon: None,
                lowest_af,
                freq_tier,
                in_file_note: in_file,
                status: Status::NotRead,
                reading: reason.reading().to_owned(),
            });
            continue;
        }

        let Some(ref_aa_byte) = translate(g.codon) else {
            continue;
        };
        let ref_aa = aa_name(ref_aa_byte).to_owned();

        for (members, excluded) in g.subsets(&s.snvs) {
            let combined = g.with(&members);
            let Some(comb_aa_byte) = translate(combined) else {
                continue;
            };
            let Some(effect) = g.effect(&members) else {
                continue;
            };
            let Some(reading) = format_reading(members.len(), g.codon, combined) else {
                continue;
            };
            let pair_inputs: Vec<_> = members
                .iter()
                .map(|&m| {
                    let v = &s.snvs[g.members[m].snv];
                    (&v.gt_parsed, v.ps.as_deref())
                })
                .collect();
            let Some(caller_phase) = format_caller_phase(&pair_inputs) else {
                continue;
            };
            let (read_counts, reads_note) = read_cells(s, g, &members, reads.as_deref_mut(), skip)?;
            let afs: Vec<Option<f64>> = members
                .iter()
                .map(|&m| s.snvs[g.members[m].snv].af)
                .collect();
            let (lowest_af, freq_tier) = frequency_cells(s, &afs);
            let excluded_in_codon = excluded.map(|ex| ExcludedSnv {
                variant: row_variant(s, g, ex),
                gt: s.snvs[g.members[ex].snv].gt.clone(),
            });

            out.push(CodonRow {
                sample: sample.to_owned(),
                gene: g.gene.clone(),
                transcript: g.transcript.clone(),
                codon_pos: g.protein_position,
                ref_codon: g.codon,
                ref_aa: ref_aa.clone(),
                variants: members.iter().map(|&m| row_variant(s, g, m)).collect(),
                genotypes: members
                    .iter()
                    .map(|&m| s.snvs[g.members[m].snv].gt.clone())
                    .collect(),
                phase_sets: members
                    .iter()
                    .map(|&m| s.snvs[g.members[m].snv].ps.clone())
                    .collect(),
                caller_phase,
                read_counts,
                reads_note,
                combined_codon: String::from_utf8_lossy(&combined).into_owned(),
                combined_aa: aa_name(comb_aa_byte).to_owned(),
                effect: Some(effect),
                excluded_in_codon,
                lowest_af,
                freq_tier,
                in_file_note: in_file.clone(),
                status: Status::Conditional,
                reading,
            });
        }
    }
    Ok(out)
}

fn write_atomic(path: &str, rows: Result<&[CodonRow], &str>) -> Result<(), String> {
    let mut f = AtomicFile::create(path).map_err(|e| format!("{path}: {e}"))?;
    match rows {
        Ok(rows) => write_table(&mut f, rows),
        Err(reason) => write_unavailable(&mut f, reason),
    }
    .map_err(|e| format!("{path}: {e}"))?;
    f.commit().map_err(|e| format!("{path}: {e}"))
}

/// `og comphet codons`.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    const USAGE: &str = "usage: og comphet codons --vcf VCF --out OUT --evidence-sample SAMPLE \
                         [--bam BAM] [--skip SKIP]";
    let refuse = |err: &mut dyn Write, e: &str| {
        let _ = writeln!(err, "{USAGE}\nog: error: {e}");
        2
    };
    let a = match Args::parse(
        argv,
        &["--vcf", "--out", "--bam", "--skip", "--evidence-sample"],
        &[],
    ) {
        Ok(a) => a,
        Err(e) => return refuse(err, &e),
    };
    let (vcf, path, sample) = match (
        a.required("--vcf"),
        a.required("--out"),
        a.required("--evidence-sample"),
    ) {
        (Ok(v), Ok(o), Ok(s)) => (v, o, s),
        (Err(e), ..) | (_, Err(e), _) | (.., Err(e)) => return refuse(err, &e),
    };
    let bam = a.get("--bam").filter(|s| !s.is_empty());
    let skip = a.get("--skip");
    if bam.is_some() == skip.is_some() {
        return refuse(err, "give --bam or --skip REASON");
    }
    if sample.trim().is_empty() || sample.chars().any(char::is_control) {
        return refuse(err, "--evidence-sample must not contain control characters");
    }
    if let Err(e) = skip.map_or(Ok(()), validate_skip) {
        return refuse(err, e);
    }
    let run = || -> Result<Result<Vec<CodonRow>, String>, String> {
        let input = og_io::open(vcf).map_err(|e| format!("{vcf}: {e}"))?;
        let s = match scan_sample(input, Some(sample)).map_err(|e| format!("{vcf}: {e}"))? {
            Ok(s) => s,
            Err(why) => {
                write_atomic(path, Err(&why))?;
                return Ok(Err(why));
            }
        };
        let mut reads = bam.map(|b| Reads::open(b, true)).transpose()?;
        let rows = build_rows(&s, sample, reads.as_mut(), skip)?;
        write_atomic(path, Ok(&rows))?;
        Ok(Ok(rows))
    };
    let rows = match run() {
        Ok(Ok(r)) => r,
        Ok(Err(why)) => {
            let _ = writeln!(
                out,
                "NOTE: SNVs that share a codon were not read together: {why}"
            );
            return 0;
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            return 2;
        }
    };
    let codons: BTreeSet<(&str, &str, u64)> = rows
        .iter()
        .map(|r| (r.gene.as_str(), r.transcript.as_str(), r.codon_pos))
        .collect();
    let not_read = rows.iter().filter(|r| r.status == Status::NotRead).count();
    let tail = skip.map_or(String::new(), |s| format!(" ({s})"));
    match writeln!(
        out,
        "SNVs that share a codon: {} codons ({} rows; {} not read){tail}",
        codons.len(),
        rows.len(),
        not_read,
    ) {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            2
        }
    }
}
