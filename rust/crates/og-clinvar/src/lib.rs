//! Step 06's ClinVar screen: what OwnGenome itself decides about a hit.
//!
//! - [`ReviewStatus`]: ClinVar's review status and the one table that
//!   turns it into stars (4 practice guideline, 3 expert panel, 2 multiple
//!   submitters with no conflict, 1 single submitter or conflicting
//!   classifications, 0 anything else).
//! - [`zygosity`], [`combined_note`] and [`CallFloor`]: how a hit's genotype,
//!   its combined-allele tags and its call quality are worded.
//! - [`call_doubt`]: a failed genotype filter or a skewed share of reads, and
//!   [`record_doubt`] for a combined record, which keeps the doubts of its parts.
//! - [`hap`]: the haplotype signature that says two records can be one
//!   allele.
//! - [`join`]: the combined allele of two neighbouring records
//!   (`og clinvar join-adjacent`).
//! - [`hits`]: one row per hit (`og clinvar hits`).
//! - [`sites`]: the always-report list (`og clinvar deep-intronic`).
//! - [`conflicting`]: the conflicting records some labs call pathogenic
//!   (`og clinvar conflicting-subset`, `og clinvar conflicting-hits`).
//! - [`refcheck`]: whether a ClinVar file is on the run's reference build
//!   (`og clinvar ref-check`).

use og_vcf::{Balance, Gt};

pub mod cli;
pub mod conflicting;
pub mod hap;
pub mod hits;
pub mod join;
pub mod refcheck;
pub mod sites;
pub mod text;

/// ClinVar's review status of a record (INFO/CLNREVSTAT).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReviewStatus {
    PracticeGuideline,
    ExpertPanel,
    MultipleNoConflict,
    SingleSubmitter,
    /// Conflicting classifications (ClinVar's name since 2024) or
    /// interpretations (the older name).
    Conflicting,
    /// No assertion criteria, no classification, or a status this table
    /// does not know.
    Other,
}

impl ReviewStatus {
    /// Reads CLNREVSTAT as ClinVar writes it (`_` for spaces).
    pub fn parse(raw: &[u8]) -> ReviewStatus {
        match raw {
            b"practice_guideline" => ReviewStatus::PracticeGuideline,
            b"reviewed_by_expert_panel" => ReviewStatus::ExpertPanel,
            b"criteria_provided,_multiple_submitters,_no_conflicts" => {
                ReviewStatus::MultipleNoConflict
            }
            b"criteria_provided,_single_submitter" => ReviewStatus::SingleSubmitter,
            b"criteria_provided,_conflicting_classifications"
            | b"criteria_provided,_conflicting_interpretations" => ReviewStatus::Conflicting,
            _ => ReviewStatus::Other,
        }
    }

    /// ClinVar's review stars.
    pub fn stars(self) -> u8 {
        match self {
            ReviewStatus::PracticeGuideline => 4,
            ReviewStatus::ExpertPanel => 3,
            ReviewStatus::MultipleNoConflict => 2,
            ReviewStatus::SingleSubmitter | ReviewStatus::Conflicting => 1,
            ReviewStatus::Other => 0,
        }
    }
}

/// Alternate-copy count for a complete diploid biallelic genotype.
/// The separator describes phase and does not change the dosage.
pub fn biallelic_diploid_alt_copies(gt: &[u8]) -> Option<u8> {
    Gt::parse(gt)?.biallelic_diploid_alt_copies()
}

/// A hit's GT in words: `het`, `hom`, `one copy, other copy not called ref
/// (GT)` for one alt allele beside a missing one (the half of a split
/// multiallelic call, never het, which would say the other copy is the
/// reference), or the GT as written.
pub fn zygosity(gt: &[u8]) -> Vec<u8> {
    match biallelic_diploid_alt_copies(gt) {
        Some(1) => b"het".to_vec(),
        Some(2) => b"hom".to_vec(),
        _ if half_call(gt) => [b"one copy, other copy not called ref (", gt, b")"].concat(),
        _ => gt.to_vec(),
    }
}

/// One alternate allele and one missing allele: `1/.`, `./1`, `1|.`.
pub fn half_call(gt: &[u8]) -> bool {
    Gt::parse(gt).is_some_and(
        |g| matches!(g.alleles.as_slice(), [Some(a), None] | [None, Some(a)] if *a > 0),
    )
}

/// The INFO flag of step 06 on a record with a combined-allele tag: in every
/// pair the tag names, one part is a complete hom alt call, so the two ALTs
/// share a copy even when the GT is an unphased het.
pub const SHARED_COPY: &[u8] = b"PGP_SHARED_COPY";

/// The INFO tag of step 06 on a combined record with a part whose call is in
/// doubt: the parts' reasons ([`call_doubt`]), written by `info_text`. The
/// combined record has no allele depths of its own, so its other columns
/// cannot show that a part has too few reads.
pub const PART_DOUBT: &[u8] = b"PGP_PART_DOUBT";

/// `text` as an INFO value: a space is `_`, as in ClinVar's names, and `_`,
/// `%` and every byte an INFO value cannot hold are percent-encoded.
pub(crate) fn info_text(text: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    for b in text.bytes() {
        match b {
            b' ' => out.push(b'_'),
            b'_' | b'%' | b';' | b'=' | b',' => out.extend(format!("%{b:02X}").bytes()),
            b'!'..=b'~' => out.push(b),
            _ => out.extend(format!("%{b:02X}").bytes()),
        }
    }
    out
}

/// The text [`info_text`] wrote.
fn text_of_info(value: &[u8]) -> String {
    let mut out = Vec::with_capacity(value.len());
    let mut rest = value;
    while let Some((&b, after)) = rest.split_first() {
        let code = after
            .get(..2)
            .filter(|_| b == b'%')
            .and_then(|hex| u8::from_str_radix(std::str::from_utf8(hex).ok()?, 16).ok());
        rest = if let Some(code) = code {
            out.push(code);
            &after[2..]
        } else {
            out.push(if b == b'_' { b' ' } else { b });
            after
        };
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Whether a genotype leaves open which copies hold its alternate allele: a
/// separator is not `|` and the alleles differ, whatever the number of copies
/// (`0/1`, VCF 4.4's `/0/1`, `0/0/1`). One that cannot be read shows nothing.
fn open_phase(gt: &[u8]) -> bool {
    Gt::parse(gt)
        .is_none_or(|g| !g.phased && g.alleles.iter().any(|allele| *allele != g.alleles[0]))
}

/// Whether nothing shows that one copy of the gene holds the combined allele
/// of a record made from `joined` (its `PGP_JOINED_FROM`): its parts do not
/// share a copy by [`SHARED_COPY`], and its genotype (as
/// [`hap::note_gt`] gives it) has no phase.
pub fn phase_unresolved(joined: &[u8], shared_copy: bool, gt: &[u8]) -> bool {
    !joined.is_empty() && !shared_copy && open_phase(gt)
}

/// The note on a hit from step 06's combined-allele tags: a combined
/// record, a part of one, or one that may be one allele with another hit;
/// `.` when none. On an unphased het (`0/1`) the first two say the parts
/// may sit on different haplotypes, and the third says the two hits may
/// instead sit on the two copies of the gene. Neither is said of a record
/// with `shared_copy` (its [`SHARED_COPY`] flag): the ALTs share a copy.
pub fn combined_note(
    joined: &[u8],
    part_of: &[u8],
    one: &[u8],
    shared_copy: bool,
    gt: &[u8],
) -> Vec<u8> {
    let may_be_apart = !shared_copy && open_phase(gt);
    let phase: &[u8] = if may_be_apart {
        UNPHASED_PARTS.as_bytes()
    } else {
        b""
    };
    if !joined.is_empty() {
        [COMBINED_OF.as_bytes(), &variants(joined, b" + ")[..], phase].concat()
    } else if !part_of.is_empty() {
        [
            b"part of a combined allele: ",
            &variants(part_of, b", ")[..],
            phase,
        ]
        .concat()
    } else if !one.is_empty() && may_be_apart {
        [
            b"unphased: may be one allele with ",
            &variants(one, b", ")[..],
            b" (check ClinVar for a combined record), or on the other copy of the gene \
              (both copies hit); phasing from reads or parents settles it",
        ]
        .concat()
    } else if !one.is_empty() {
        [
            b"possibly one allele with ",
            &variants(one, b", ")[..],
            b": check ClinVar for a combined record",
        ]
        .concat()
    } else {
        b".".to_vec()
    }
}

/// `chr1:10:C:T|chr1:15:G:A` as `chr1:10 C>T<sep>chr1:15 G>A`.
fn variants(v: &[u8], sep: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, x) in text::split(v, b'|').into_iter().enumerate() {
        if i > 0 {
            out.extend_from_slice(sep);
        }
        let f = text::split(x, b':');
        let g = |k| text::nth(&f, k);
        out.extend([g(1), b":", g(2), b" ", g(3), b">", g(4)].concat());
    }
    out
}

/// Source set by OwnGenome's chip-to-VCF converter, including older
/// files that retained only bcftools' converter command line.
pub fn array_source(header: &str) -> bool {
    matches!(
        header,
        "##source=OwnGenome-chip-to-vcf" | "##PGP_SOURCE=genotyping_array"
    ) || (header.starts_with("##bcftools_convertCommand=convert --tsv2vcf ")
        && header.contains("/raw/")
        && header.contains("_tsv2vcf.tsv"))
}

pub const ARRAY_REVIEW: &str = "Genotyping array call. Confirm with clinical testing";
/// The note on a call whose input VCF header could not be read, so whether
/// it came from a genotyping array is not known.
pub const UNKNOWN_SOURCE_REVIEW: &str = "Call source not known: the header of the input VCF or the PharmCAT report does not say where the call comes from. Confirm with clinical testing if it may be genotyping array data";
/// The `Call_source` values of step 27's phenotypes table. A table without
/// the column has calls from an input VCF not marked as array data.
pub const ARRAY_CALL_SOURCE: &str = "genotyping array";
pub const UNKNOWN_CALL_SOURCE: &str = "unknown";
/// Step 27's `Call_source` for a gene called outside PharmCAT's input VCF
/// (for example CYP2D6, HLA-A, HLA-B or MT-RNR1 from a BAM caller).
pub const OUTSIDE_CALL_SOURCE: &str = "outside call";

/// The note for a `Call_source` value: none for an empty value or an outside
/// call, the array note for array data, and the unknown-source note for
/// anything else.
pub fn call_source_review(source: &str) -> Option<&'static str> {
    match source.trim() {
        "" | OUTSIDE_CALL_SOURCE => None,
        ARRAY_CALL_SOURCE => Some(ARRAY_REVIEW),
        _ => Some(UNKNOWN_SOURCE_REVIEW),
    }
}
pub const MISSING_READ_QUALITY: &str =
    "No genotype quality or read depth. Confirm with clinical testing";

/// A reason to keep a genotype available for review without counting it
/// as a read-supported clinical finding.
pub fn unverified_call(array: bool, has_gq: bool, has_dp: bool) -> Option<&'static str> {
    if array {
        Some(ARRAY_REVIEW)
    } else if !has_gq && !has_dp {
        Some(MISSING_READ_QUALITY)
    } else {
        None
    }
}

/// The share of alternate reads step 23 asks of a call (`og vcf csq-rank`,
/// its default `--het-lo`, `--het-hi` and `--hom-lo`): a call outside it is
/// `weak` there and low confidence here. Whole percentages, compared with read
/// counts as whole numbers: 8 + 20 of 35 reads are 80%, and the sum of the two
/// fractions rounds to less.
pub const HET_BALANCE: [u128; 2] = [20, 80];
pub const HOM_BALANCE: u128 = 80;

/// [`call_doubt`] of a record of step 06's hits: a combined record has the
/// doubts of its parts ([`PART_DOUBT`]).
pub fn record_doubt(info: &[u8], format: &[u8], sample: &[u8]) -> Option<String> {
    let parts = text::info_get(info, PART_DOUBT);
    if parts.is_empty() || text::info_get(info, b"PGP_JOINED_FROM").is_empty() {
        call_doubt(format, sample)
    } else {
        Some(text_of_info(parts))
    }
}

/// Why a call is low confidence whatever its GQ and DP are: the caller
/// failed it for this sample (FORMAT/FT), or its reads (FORMAT/AD) do not
/// split between the alleles as its genotype says. A record without FT or AD
/// gives no doubt of that kind; allele depths that are all 0 do.
pub fn call_doubt(format: &[u8], sample: &[u8]) -> Option<String> {
    let values = text::split(sample, b':');
    let field = |key: &[u8]| {
        text::split(format, b':')
            .into_iter()
            .position(|k| k == key)
            .and_then(|i| values.get(i).copied())
            .unwrap_or(b"")
    };
    let mut why = Vec::new();
    let ft = field(b"FT");
    if !matches!(ft, b"" | b"." | b"PASS") {
        why.push(format!(
            "the caller failed this genotype (FORMAT/FT {})",
            String::from_utf8_lossy(ft)
        ));
    }
    why.extend(Gt::parse(field(b"GT")).and_then(|gt| reads_doubt(&gt, field(b"AD"))));
    (!why.is_empty()).then(|| why.join("; "))
}

/// What the allele depths `ad` say against the alternate alleles `gt` calls:
/// each is judged by its own reads, so reads of an allele the genotype does
/// not name never support it. `None` when they fit, or when the genotype names
/// an allele `ad` has no place for. A missing depth (`.`) counts for the call:
/// the depths `ad` gives are against it only when no value of the missing ones
/// makes them fit ([`best_fit`]).
fn reads_doubt(gt: &Gt, ad: &[u8]) -> Option<String> {
    let given: Vec<Option<u128>> = text::split(ad, b',')
        .into_iter()
        .map(|v| text::is_digits(v).then(|| depth(v)))
        .collect();
    let mut called: Vec<usize> = gt
        .alleles
        .iter()
        .flatten()
        .filter(|a| **a > 0)
        .map(|a| *a as usize)
        .collect();
    called.sort_unstable();
    called.dedup();
    if called.last().is_none_or(|last| *last >= given.len()) {
        return None;
    }
    let depths = best_fit(gt, &called, &given);
    let total: u128 = depths.iter().sum();
    let ad = String::from_utf8_lossy(ad);
    let partial = given.contains(&None);
    let unread = if partial {
        called.iter().all(|a| given[*a] == Some(0))
    } else {
        total == 0
    };
    if unread {
        return Some(format!(
            "the caller counted no read that has the change (FORMAT/AD {ad})"
        ));
    }
    let why = if total > 0 {
        shares_doubt(gt, &called, &depths, total)?
    } else {
        String::new()
    };
    Some(if partial {
        format!(
            "the read depths the caller gives do not fit this genotype, whatever the missing ones are (FORMAT/AD {ad})"
        )
    } else {
        why
    })
}

/// The read count `digits` spells. One past the largest `u64` counts as that.
fn depth(digits: &[u8]) -> u128 {
    let count = std::str::from_utf8(digits).map(str::parse::<u64>);
    u128::from(count.ok().and_then(Result::ok).unwrap_or(u64::MAX))
}

/// `given` with a value for each missing depth, under which the genotype fits
/// when it fits under any. A missing depth the genotype does not ask for is 0.
/// It asks for each called allele and, in a het call, the unchanged one. The
/// smallest depth given to one of those has to be a share of at least `lo`, so
/// it allows `depth / lo` reads at the most, and the missing ones get what is
/// left of that. When none of those is given, any number of reads is allowed.
fn best_fit(gt: &Gt, called: &[usize], given: &[Option<u128>]) -> Vec<u128> {
    let mut depths: Vec<u128> = given.iter().map(|d| d.unwrap_or(0)).collect();
    let total: u128 = depths.iter().sum();
    let unchanged = matches!(gt.balance(), Some(Balance::Het)).then_some(0);
    let (known, missing): (Vec<usize>, Vec<usize>) = called
        .iter()
        .copied()
        .chain(unchanged)
        .partition(|a| given[*a].is_some());
    let Some((first, rest)) = missing.split_first() else {
        return depths;
    };
    match known.iter().map(|a| depths[*a]).min() {
        Some(least) => {
            for a in rest {
                depths[*a] = least;
            }
            let most = 100 * least / HET_BALANCE[0];
            depths[*first] = most.saturating_sub(total + least * rest.len() as u128);
        }
        None => {
            for a in &missing {
                depths[*a] = (10 * total).max(1);
            }
        }
    }
    depths
}

/// Why the shares of the `total` reads do not fit the genotype, from the depth
/// of every allele.
fn shares_doubt(gt: &Gt, called: &[usize], depths: &[u128], total: u128) -> Option<String> {
    let [lo, hi] = HET_BALANCE;
    let below = |reads: u128, limit: u128| 100 * reads < limit * total;
    let percent = |reads: u128| reads as f64 / total as f64 * 100.0;
    let reads = || called.iter().map(|a| depths[*a]);
    let outside = reads().find(|n| below(*n, lo) || 100 * n > hi * total);
    match gt.balance() {
        Some(Balance::Het) => match outside {
            Some(n) => Some(format!(
                "{:.1}% of the reads have the change, and a call of one changed copy needs {lo}% to {hi}%",
                percent(n)
            )),
            None => below(depths[0], lo).then(|| {
                format!(
                    "{:.1}% of the reads have the unchanged allele, and a call of one changed copy needs {lo}%",
                    percent(depths[0])
                )
            }),
        },
        Some(Balance::AllAlt) => {
            let changed = reads().sum();
            if below(changed, HOM_BALANCE) {
                Some(format!(
                    "{:.1}% of the reads have the change, and a call with no unchanged copy needs {HOM_BALANCE}%",
                    percent(changed)
                ))
            } else {
                outside.filter(|_| called.len() > 1).map(|n| {
                    format!(
                        "{:.1}% of the reads have one of the two changes, and a call of two different changes needs {lo}% to {hi}% for each",
                        percent(n)
                    )
                })
            }
        }
        // Half a call, or a number of copies no rule covers.
        None => reads().find(|n| below(*n, lo)).map(|n| {
            format!(
                "{:.1}% of the reads have the change, and a called change needs {lo}%",
                percent(n)
            )
        }),
    }
}

/// How [`combined_note`] starts for a combined record, and how it ends when
/// the parts are on an unphased het.
const COMBINED_OF: &str = "combined allele of ";
const UNPHASED_PARTS: &str = "; unphased, so the parts may sit on different haplotypes";

/// Whether a [`combined_note`] is the one of a combined record: step 06 put
/// the allele together from separate calls, so no read count of its own
/// supports it, whether the parts are phased or not.
pub fn joined_note(note: &str) -> bool {
    note.starts_with(COMBINED_OF)
}

/// Whether a [`combined_note`] is the one of a combined record that no phase
/// supports: nothing shows that one copy of the gene holds that allele.
pub fn unphased_combined(note: &str) -> bool {
    joined_note(note) && note.ends_with(UNPHASED_PARTS)
}

/// Step 06's call floor: a call with a GQ or DP below it is low confidence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CallFloor {
    pub gq: f64,
    pub dp: f64,
}

impl Default for CallFloor {
    fn default() -> Self {
        CallFloor { gq: 30.0, dp: 10.0 }
    }
}

impl CallFloor {
    /// Takes the `GQ=` and `DP=` of a `##PGP_CALL_FLOOR=` header line (the
    /// first of each followed by digits); a value the line lacks stays.
    pub fn read_line(&mut self, line: &[u8]) {
        if let Some(v) = first_number(line, b"GQ=") {
            self.gq = v;
        }
        if let Some(v) = first_number(line, b"DP=") {
            self.dp = v;
        }
    }

    /// True when the GQ or the DP (digits, when the call has one) is below
    /// the floor.
    pub fn low(&self, gq: Option<&[u8]>, dp: Option<&[u8]>) -> bool {
        let below =
            |v: Option<&[u8]>, floor: f64| v.and_then(text::number).is_some_and(|x| x < floor);
        below(gq, self.gq) || below(dp, self.dp)
    }
}

/// The digits after the first `key` that has any.
fn first_number(line: &[u8], key: &[u8]) -> Option<f64> {
    memchr::memmem::find_iter(line, key).find_map(|at| {
        let rest = &line[at + key.len()..];
        let n = rest.iter().take_while(|c| c.is_ascii_digit()).count();
        (n > 0).then(|| text::number(&rest[..n])).flatten()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_review_status_has_its_stars() {
        let table: [(&[u8], u8); 9] = [
            (b"practice_guideline", 4),
            (b"reviewed_by_expert_panel", 3),
            (b"criteria_provided,_multiple_submitters,_no_conflicts", 2),
            (b"criteria_provided,_single_submitter", 1),
            (b"criteria_provided,_conflicting_classifications", 1),
            (b"criteria_provided,_conflicting_interpretations", 1),
            (b"no_assertion_criteria_provided", 0),
            (b"no_classification_provided", 0),
            (b"", 0),
        ];
        for (raw, stars) in table {
            assert_eq!(
                ReviewStatus::parse(raw).stars(),
                stars,
                "{}",
                String::from_utf8_lossy(raw)
            );
        }
    }

    #[test]
    fn genotypes_in_words() {
        assert_eq!(zygosity(b"1|0"), b"het");
        assert_eq!(zygosity(b"1/1"), b"hom");
        assert_eq!(
            zygosity(b"./1"),
            b"one copy, other copy not called ref (./1)"
        );
        assert_eq!(
            zygosity(b"1|."),
            b"one copy, other copy not called ref (1|.)"
        );
        assert_eq!(zygosity(b"0/."), b"0/.");
        assert_eq!(zygosity(b"1/2"), b"1/2");
    }

    #[test]
    fn a_depth_that_is_there_counts_against_the_call_beside_a_missing_one() {
        let no_read =
            |ad: &str| format!("the caller counted no read that has the change (FORMAT/AD {ad})");
        let unfit = |ad: &str| {
            format!(
                "the read depths the caller gives do not fit this genotype, whatever the missing ones are (FORMAT/AD {ad})"
            )
        };
        for (gt, ad, words) in [
            // No read has the called allele.
            ("0/1", "40,0,.", no_read("40,0,.")),
            ("0/1", ".,0", no_read(".,0")),
            ("1/1", ".,0,.", no_read(".,0,.")),
            ("1", ".,0", no_read(".,0")),
            ("./1", ".,0", no_read(".,0")),
            ("1/2", ".,0,20", unfit(".,0,20")),
            // More reads of a third allele only lower the share.
            ("0/1", "20,2,.", unfit("20,2,.")),
            ("0/2", "20,.,2", unfit("20,.,2")),
            ("0/1", "2,20,.", unfit("2,20,.")),
            ("0/1", "0,.", unfit("0,.")),
            ("1/1", "10,20,.", unfit("10,20,.")),
            ("1/.", "30,2,.", unfit("30,2,.")),
            ("0/0/1", "37,3,.", unfit("37,3,.")),
            // The unchanged reads ask for at least 50 reads at the site, and
            // those of the first change for at most 25.
            ("1/2", "10,5,.", unfit("10,5,.")),
            // 2 reads allow 10 at the site, and the missing depth of the same
            // genotype needs 2 or more beside the 8 of another allele.
            ("0/1", ".,2,8", unfit(".,2,8")),
            ("0/1", "2,.,8", unfit("2,.,8")),
            // 6 reads of a third allele ask for 30, the two changes give 20.
            ("1/2", ".,10,10,6", unfit(".,10,10,6")),
        ] {
            let sample = format!("{gt}:{ad}");
            assert_eq!(
                call_doubt(b"GT:AD", sample.as_bytes()),
                Some(words),
                "{sample}"
            );
        }
    }

    const GENOTYPES: [&str; 7] = ["0/1", "0/2", "1/1", "1", "1/2", "1/.", "0/0/1"];

    /// The limits in whole numbers, apart from the code under test: a fifth of
    /// the reads, and four fifths of them.
    fn fits(gt: &str, ad: [u64; 3]) -> bool {
        let total: u64 = ad.iter().sum();
        let fifth = |reads: u64| 5 * reads >= total;
        let four_fifths = |reads: u64| 5 * reads >= 4 * total;
        let one_of_two = |reads: u64| fifth(reads) && 5 * reads <= 4 * total;
        total > 0
            && match gt {
                "0/1" => one_of_two(ad[1]) && fifth(ad[0]),
                "0/2" => one_of_two(ad[2]) && fifth(ad[0]),
                "1/1" | "1" => four_fifths(ad[1]),
                "1/2" => four_fifths(ad[1] + ad[2]) && one_of_two(ad[1]) && one_of_two(ad[2]),
                "1/." | "0/0/1" => fifth(ad[1]),
                _ => unreachable!("{gt}"),
            }
    }

    fn doubted(gt: &str, ad: &[Option<u64>; 3]) -> bool {
        let ad = ad.map(|d| d.map_or(".".to_owned(), |d| d.to_string()));
        call_doubt(b"GT:AD", format!("{gt}:{}", ad.join(",")).as_bytes()).is_some()
    }

    #[test]
    fn a_share_of_reads_on_a_limit_belongs_to_the_call() {
        let mut on_the_limit = 0;
        for (a, b, c) in (0..=30)
            .flat_map(|a| (0..=30).map(move |b| (a, b)))
            .flat_map(|(a, b)| (0..=30).map(move |c| (a, b, c)))
        {
            for gt in GENOTYPES {
                let ad = [a, b, c];
                assert_eq!(doubted(gt, &ad.map(Some)), !fits(gt, ad), "{gt} {ad:?}");
            }
            on_the_limit += usize::from(b * c > 0 && 5 * (b + c) == 4 * (a + b + c));
        }
        assert!(on_the_limit > 200, "{on_the_limit}");
    }

    /// Every value of the missing depths is tried: a call is in doubt exactly
    /// when none of them fits.
    #[test]
    fn missing_depths_put_a_call_in_doubt_only_when_no_value_of_them_fits() {
        let depths = [None, Some(0), Some(1), Some(2), Some(3), Some(5), Some(8)];
        let all = (0..depths.len().pow(3)).map(|i| [i / 49, i / 7 % 7, i % 7].map(|d| depths[d]));
        let mut seen = [0, 0];
        for ad in all {
            // 64 reads outweigh the 16 two known depths can have.
            let values = |i: usize| ad[i].map_or(0..=64, |d| d..=d);
            if !(1..=2).contains(&ad.iter().flatten().count()) {
                continue;
            }
            for gt in GENOTYPES {
                let can_fit =
                    values(0).any(|a| values(1).any(|b| values(2).any(|c| fits(gt, [a, b, c]))));
                assert_eq!(doubted(gt, &ad), !can_fit, "{gt} {ad:?}");
                seen[usize::from(can_fit)] += 1;
            }
        }
        assert!(
            seen.iter().all(|n| *n > 100),
            "both answers come up: {seen:?}"
        );
    }

    #[test]
    fn a_failed_filter_or_a_skewed_share_of_reads_puts_a_call_in_doubt() {
        let doubt = |format: &str, sample: &str| call_doubt(format.as_bytes(), sample.as_bytes());
        for (format, sample) in [
            ("GT:GQ:DP", "0/1:60:40"),
            ("GT:AD:FT", "0/1:20,20:PASS"),
            ("GT:AD:FT", "0|1:20,20:."),
            // Both limits of a het call belong to it.
            ("GT:AD", "0/1:32,8"),
            ("GT:AD", "0/1:8,32"),
            ("GT:AD", "1/1:8,32"),
            ("GT:AD", "1:0,30"),
            // The called allele has its share beside a third one.
            ("GT:AD", "0/2:20,2,18"),
            ("GT:AD", "1/2:1,20,19"),
            // 28 of 35 reads are 80%, however the two changes share them.
            ("GT:AD", "1/2:7,7,21"),
            ("GT:AD", "1/2:7,8,20"),
            ("GT:AD", "1/2:.,8,20,7"),
            ("GT:AD", "1/.:20,18"),
            ("GT:AD", "0/0:0,0"),
            // Nothing to judge: no depth, or none for the called allele.
            ("GT:AD:DP", "0/1:.:40"),
            ("GT:AD", "0/1:.,."),
            ("GT:AD", "0/1"),
            ("GT:AD", "0/2:20,18"),
            // The missing depths can make each of these fit.
            ("GT:AD", "0/1:.,6"),
            ("GT:AD", "0/1:20,."),
            ("GT:AD", "0/1:20,18,."),
            ("GT:AD", "0/1:32,8,."),
            ("GT:AD", "1/1:.,20"),
            ("GT:AD", "1/1:5,20,."),
            ("GT:AD", "1:2,30,."),
            ("GT:AD", "1/2:5,.,20"),
            ("GT:AD", "1/2:4,20,."),
            ("GT:AD", "1/.:30,.,2"),
            ("GT:AD", "0/1:.,2,6"),
            ("GT:AD", "0/1:2,.,6"),
            ("GT:AD", "1/2:6,.,10"),
        ] {
            assert_eq!(doubt(format, sample), None, "{format} {sample}");
        }
        for (format, sample, words) in [
            (
                "GT:GQ:DP:AD",
                "0/1:60:40:34,6",
                "15.0% of the reads have the change, and a call of one changed copy needs 20% to 80%",
            ),
            (
                "GT:AD",
                "0/1:3,37",
                "92.5% of the reads have the change, and a call of one changed copy needs 20% to 80%",
            ),
            (
                "GT:AD",
                "1/1:15,25",
                "62.5% of the reads have the change, and a call with no unchanged copy needs 80%",
            ),
            // Reads of an allele the genotype does not name are no support.
            (
                "GT:AD",
                "0/1:20,2,18",
                "5.0% of the reads have the change, and a call of one changed copy needs 20% to 80%",
            ),
            (
                "GT:AD",
                "1/1:0,2,38",
                "5.0% of the reads have the change, and a call with no unchanged copy needs 80%",
            ),
            (
                "GT:AD",
                "0/1:2,20,18",
                "5.0% of the reads have the unchanged allele, and a call of one changed copy needs 20%",
            ),
            (
                "GT:AD",
                "1/2:0,38,2",
                "95.0% of the reads have one of the two changes, and a call of two different changes needs 20% to 80% for each",
            ),
            (
                "GT:AD",
                "1/.:30,2",
                "6.2% of the reads have the change, and a called change needs 20%",
            ),
            (
                "GT:AD",
                "0/0/1:37,3",
                "7.5% of the reads have the change, and a called change needs 20%",
            ),
            // Depths that are there and are 0 say that no read supports it.
            (
                "GT:AD:DP",
                "0/1:0,0:40",
                "the caller counted no read that has the change (FORMAT/AD 0,0)",
            ),
            (
                "GT:FT",
                "0/1:LowGQ",
                "the caller failed this genotype (FORMAT/FT LowGQ)",
            ),
            (
                "GT:FT:AD",
                "0/1:LowGQ:34,6",
                "the caller failed this genotype (FORMAT/FT LowGQ); 15.0% of the reads have the \
                 change, and a call of one changed copy needs 20% to 80%",
            ),
        ] {
            assert_eq!(
                doubt(format, sample).as_deref(),
                Some(words),
                "{format} {sample}"
            );
        }
    }

    #[test]
    fn a_doubt_goes_through_info_unchanged() {
        for text in [
            "chr1:10 A>G: 15.0% of the reads have the change, and it needs 20% to 80%",
            "FORMAT/FT my_filter;q10=low\tx",
            "%20_%5F",
            "µ",
        ] {
            let value = info_text(text);
            assert!(
                value
                    .iter()
                    .all(|b| b.is_ascii_graphic() && !b";=,".contains(b)),
                "{}",
                String::from_utf8_lossy(&value)
            );
            assert_eq!(text_of_info(&value), text);
        }
        assert_eq!(text_of_info(b"50%_of%2"), "50% of%2");
    }

    #[test]
    fn a_combined_record_has_the_doubts_of_its_parts() {
        let of = |info: &str| record_doubt(info.as_bytes(), b"GT:FT", b"0/1:LowGQ");
        let own = "the caller failed this genotype (FORMAT/FT LowGQ)";
        assert_eq!(of(".").as_deref(), Some(own));
        // Without the parts it was made from, the tag is not the join's.
        assert_eq!(of("PGP_PART_DOUBT=a_b").as_deref(), Some(own));
        let joined = "PGP_JOINED_FROM=c:1:A:G|c:2:A:G";
        assert_eq!(of(joined).as_deref(), Some(own));
        assert_eq!(
            of(&format!("{joined};PGP_PART_DOUBT=c:1_A>G:_a%3B_b")).as_deref(),
            Some("c:1 A>G: a; b")
        );
    }

    #[test]
    fn a_phase_is_what_the_whole_genotype_shows() {
        let joined = b"chr1:10:C:T|chr1:11:G:A";
        for (gt, unresolved) in [
            ("0/1", true),
            ("/0/1", true),
            ("0/0/1", true),
            ("0/0/0/1", true),
            ("0|0/1", true),
            ("x", true),
            ("0|1", false),
            ("0|0|1", false),
            ("1/1", false),
            ("1/1/1", false),
            ("1", false),
        ] {
            assert_eq!(
                phase_unresolved(joined, false, gt.as_bytes()),
                unresolved,
                "{gt}"
            );
            let note = combined_note(joined, b"", b"", false, gt.as_bytes());
            assert_eq!(
                unphased_combined(&String::from_utf8(note).unwrap()),
                unresolved,
                "{gt}"
            );
            assert!(!phase_unresolved(joined, true, gt.as_bytes()), "{gt}");
            assert!(!phase_unresolved(b"", false, gt.as_bytes()), "{gt}");
        }
    }

    #[test]
    fn only_a_combined_record_without_phase_is_unphased() {
        let note = |joined: &str, part: &str, shared, gt: &str| {
            String::from_utf8(combined_note(
                joined.as_bytes(),
                part.as_bytes(),
                b"",
                shared,
                gt.as_bytes(),
            ))
            .unwrap()
        };
        let parts = "chr1:10:C:T|chr1:11:G:A";
        assert!(unphased_combined(&note(parts, "", false, "0/1")));
        for held in [
            note(parts, "", false, "0|1"),
            note(parts, "", false, "1/1"),
            note(parts, "", true, "0/1"),
            note("", "chr1:10:CG:TA", false, "0/1"),
            ".".to_owned(),
        ] {
            assert!(!unphased_combined(&held), "{held}");
        }
    }

    #[test]
    fn notes_say_when_an_unphased_het_may_be_two_haplotypes() {
        let j = b"chr1:10:C:T|chr1:15:G:A";
        assert_eq!(
            combined_note(j, b"", b"", false, b"0/1"),
            b"combined allele of chr1:10 C>T + chr1:15 G>A; unphased, so the parts may sit on different haplotypes"
        );
        assert_eq!(
            combined_note(j, b"", b"", false, b"0|1"),
            b"combined allele of chr1:10 C>T + chr1:15 G>A"
        );
        assert_eq!(
            combined_note(b"", j, b"", false, b"01/1"),
            b"part of a combined allele: chr1:10 C>T, chr1:15 G>A"
        );
        let one = b"chr1:15:G:A";
        assert_eq!(
            combined_note(b"", b"", one, false, b"0/1"),
            b"unphased: may be one allele with chr1:15 G>A (check ClinVar for a combined record), \
              or on the other copy of the gene (both copies hit); phasing from reads or parents \
              settles it"
        );
        assert_eq!(
            combined_note(b"", b"", one, false, b"0|1"),
            b"possibly one allele with chr1:15 G>A: check ClinVar for a combined record"
        );
        assert_eq!(
            combined_note(b"", b"", b"x", false, b"1/1"),
            b"possibly one allele with x: >: check ClinVar for a combined record"
        );
        assert_eq!(combined_note(b"", b"", b"", false, b"0/1"), b".");
    }

    /// A hom alt part sits on every copy, so the ALTs of a hom alt + het pair
    /// share one: no note says they may be apart.
    #[test]
    fn notes_of_a_shared_copy_have_no_phase_caveat() {
        let j = b"chr1:10:C:T|chr1:15:G:A";
        assert_eq!(
            combined_note(j, b"", b"", true, b"0/1"),
            b"combined allele of chr1:10 C>T + chr1:15 G>A"
        );
        assert_eq!(
            combined_note(b"", b"chr1:10:CAAAAG:TAAAAA", b"", true, b"0/1"),
            b"part of a combined allele: chr1:10 CAAAAG>TAAAAA"
        );
        assert_eq!(
            combined_note(b"", b"", b"chr1:15:G:A", true, b"0/1"),
            b"possibly one allele with chr1:15 G>A: check ClinVar for a combined record"
        );
        assert_eq!(combined_note(b"", b"", b"", true, b"0/1"), b".");
    }

    #[test]
    fn the_floor_line_and_low_confidence() {
        let mut f = CallFloor::default();
        f.read_line(b"##PGP_CALL_FLOOR=GQ=x,GQ=20,DP=8,HET_AB=0.2-0.8");
        assert_eq!(f, CallFloor { gq: 20.0, dp: 8.0 });
        assert!(f.low(Some(b"19"), None));
        assert!(!f.low(Some(b"20"), Some(b"8")));
        assert!(f.low(None, Some(b"7")));
        assert!(!f.low(None, None));
    }
}
