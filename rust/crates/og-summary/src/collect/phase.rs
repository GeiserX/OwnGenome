//! The 1.0 allowlist for definitive two-allele wording, and its saved witness.

use super::clinvar::{Condition, Floor};
use super::model::obj;
use super::two_hits::Deletion;
pub use super::two_hits::VKey;
use indexmap::IndexMap;
use og_bam::comphet::{DIFFERENT_CONTIGS_NOTE, PROVENANCE_COLUMN};
use og_clinvar::biallelic_diploid_alt_copies;
use og_vcf::Gt;
use pycompat::json::Value;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub const TWO: &str = "two pathogenic alleles";
pub const HEMI: &str = "one changed copy on the only X chromosome";
pub const UNPHASED: &str =
    "two variants found, phase not determined; confirm with clinical testing";
pub const UNCLEAR: &str = "result unclear; confirm with clinical testing";
const UNCLEAR_VERSION: i128 = 4;
// Definitive calls require the current genotype quality checks. Older
// witnesses cannot show that the calls passed them.
const DOSAGE_VERSION: i128 = 5;
const INDEPENDENT_PAIR_VERSION: i128 = 6;
const READ_BACKED_INDEPENDENT_PAIR_VERSION: i128 = 8;

fn pair_outcome(outcome: &str) -> bool {
    matches!(outcome, "trans" | "unphased")
}

fn assessment_version(outcome: &str) -> i128 {
    match outcome {
        "trans" => READ_BACKED_INDEPENDENT_PAIR_VERSION,
        "unphased" => INDEPENDENT_PAIR_VERSION,
        "hom" | "hemi" => DOSAGE_VERSION,
        _ => UNCLEAR_VERSION,
    }
}
// Indexed evidence distinguishes a haploid ALT from a diploid heterozygote.
const HAPLOID_ALT: u8 = 3;
const PHASE_COLUMNS: [&str; 12] = [
    PROVENANCE_COLUMN,
    "CHROM",
    "POS_1",
    "REF_1",
    "ALT_1",
    "POS_2",
    "REF_2",
    "ALT_2",
    "GENE",
    "CIS_READS",
    "TRANS_READS",
    "PHASE",
];

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Quality<'a> {
    pub gq: Option<i128>,
    pub dp: Option<i128>,
    pub ad: Option<&'a str>,
    pub floor: Floor,
    pub flagged: bool,
}

pub(super) struct Call<'a> {
    pub key: &'a VKey,
    pub gt: &'a str,
    pub quality: Quality<'a>,
    pub disease: &'a Disease,
    pub excluded: bool,
    pub specific: bool,
    pub predicted: bool,
}

#[derive(Default)]
pub(super) struct Disease {
    matched: BTreeSet<String>,
    pub(super) mismatch: bool,
}

impl Disease {
    pub(super) fn of(
        gene: &str,
        conditions: &[Condition],
        matches: impl Fn(&Condition) -> bool,
    ) -> Self {
        let named: Vec<_> = conditions
            .iter()
            .filter(|c| super::acmg::explicit_disease(gene, c))
            .collect();
        let matched: BTreeSet<_> = named
            .iter()
            .filter(|c| matches(c))
            .map(|c| super::carrier::condition_key(gene, &c.name))
            .filter(|name| !name.is_empty())
            .collect();
        let mismatch = !named.is_empty() && !conditions.iter().any(matches);
        Self { matched, mismatch }
    }

    pub(super) fn clear_mismatch(&mut self, gene: &str, name: Option<&str>) {
        self.mismatch = false;
        if let Some(name) = name {
            self.name_also(gene, name);
        }
    }

    /// Adds the identity of `name` (the ACMG name of the gene's disease) to
    /// the names this allele matched, leaving the mismatch as it is.
    pub(super) fn name_also(&mut self, gene: &str, name: &str) {
        let key = super::carrier::condition_key(gene, name);
        if !key.is_empty() {
            self.matched.insert(key);
        }
    }

    fn shares_name(&self, other: &Self) -> bool {
        !self.matched.is_disjoint(&other.matched)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rule {
    Single,
    Recessive,
    Hemizygous,
    SpecificHomozygous,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Genotype {
    Reference,
    Unknown,
    Het,
    Hom,
    Hemi,
    /// A 1/1 call a single-allele rule counts while the evidence that
    /// would tell two copies from one copy beside a deletion is missing.
    HomAsCalled,
}

/// How a counted 1/1 call with unresolved copy number is saved and shown:
/// the caller's genotype, labelled, never "hom".
pub const HOM_AS_CALLED: &str = "1/1 as called (one or two copies)";

impl Genotype {
    pub(super) fn word(self) -> &'static str {
        match self {
            Self::Reference | Self::Unknown => "unknown",
            Self::Het => "het",
            Self::Hom => "hom",
            Self::Hemi => "hemi",
            Self::HomAsCalled => HOM_AS_CALLED,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Witness {
    Hom(String),
    Hemi(String),
    Trans([String; 2]),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Decision {
    Unphased([String; 2]),
    Unclear,
    Definitive(Witness),
}

impl Decision {
    pub(super) fn message(&self) -> &'static str {
        match self {
            Self::Unphased(_) => UNPHASED,
            Self::Unclear => UNCLEAR,
            Self::Definitive(Witness::Hemi(_)) => HEMI,
            Self::Definitive(_) => TWO,
        }
    }

    pub(super) fn record(&self, fields: &mut IndexMap<String, Value>) {
        let (kind, keys) = match self {
            Self::Unphased(keys) => ("unphased", keys.as_slice()),
            Self::Unclear => ("unclear", &[][..]),
            Self::Definitive(Witness::Hom(key)) => ("hom", std::slice::from_ref(key)),
            Self::Definitive(Witness::Hemi(key)) => ("hemi", std::slice::from_ref(key)),
            Self::Definitive(Witness::Trans(keys)) => ("trans", keys.as_slice()),
        };
        fields.insert("interpretation".into(), Value::Str(self.message().into()));
        fields.insert(
            "clinical_assessment".into(),
            obj([
                ("version", Value::Int(assessment_version(kind))),
                ("outcome", Value::Str(kind.into())),
                (
                    "witness",
                    Value::Array(keys.iter().cloned().map(Value::Str).collect()),
                ),
            ]),
        );
    }
}

/// The gap of a sample whose X copies step 16 could not tell, and how it
/// starts when the step says why.
pub(super) const NO_X_MEASUREMENT: &str = "no usable X measurement for the sample";
pub(super) const X_NOT_MEASURED: &str = "the X copies were not measured";

/// The reasons of [`Evidence::gap`] that name nothing of the sample.
const PUBLIC_REASONS: [&str; 13] = [
    NO_X_MEASUREMENT,
    X_NOT_MEASURED,
    "expected output is missing",
    "expected VCF is missing",
    "expected calls are missing",
    "expected table is missing",
    "calls and summary are missing",
    "the expected target has no result",
    "an expected target is missing",
    "the target is missing",
    "the target was not assessed",
    "the producer has no usable output",
    "the expected sources are unknown",
];

/// One of a row's `evidence_notes` for a reader who must not see the sample's
/// name. The file a note names holds that name or an earlier one, and a
/// reader's error can repeat it. So the source stays, the file goes, and a
/// reason that is not one of the known ones is told in general words.
pub(super) fn public_note(note: &str) -> String {
    if note == SINGLE_HOM_NOTE {
        return note.to_owned();
    }
    let Some((source, rest)) = note.split_once(" (") else {
        return "an evidence file could not be used".to_owned();
    };
    let reason = rest.rsplit_once("): ").map_or("", |(_, reason)| reason);
    // What step 16 says after it stays out.
    let reason = match reason.starts_with(X_NOT_MEASURED) {
        true => X_NOT_MEASURED,
        false => reason,
    };
    let known = PUBLIC_REASONS.contains(&reason);
    let step = source.starts_with("SV/CN producer step ");
    match reason {
        r if known => format!("{source}: {r}"),
        r if step => format!("{source}: {}", super::older::public_result(r)),
        _ => format!("{source}: its file could not be read in full"),
    }
}

pub(super) struct Assessment {
    pub rows: Vec<Row>,
}

pub(super) struct Row {
    pub genotype: Genotype,
    pub decision: Option<Decision>,
    pub report: bool,
    evidence_notes: Vec<String>,
}

impl Row {
    pub(super) fn record(&self, fields: &mut IndexMap<String, Value>) {
        if let Some(decision) = &self.decision {
            decision.record(fields);
        }
        if !self.evidence_notes.is_empty() {
            fields.insert(
                "evidence_notes".into(),
                Value::Array(
                    self.evidence_notes
                        .iter()
                        .cloned()
                        .map(Value::Str)
                        .collect(),
                ),
            );
        }
    }
}

#[derive(Clone)]
pub(super) enum Scope {
    All,
    X,
    Phase,
    Region(String, i128, i128),
}

impl Scope {
    fn includes(&self, key: &VKey, trans: bool) -> bool {
        match self {
            Self::All => true,
            Self::X => key.0 == "X",
            Self::Phase => trans,
            Self::Region(contig, start, stop) => {
                chrom(contig) == key.0 && *start <= end(key) && key.1 <= *stop
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Evidence {
    tracked: bool,
    gaps: Vec<(Scope, String)>,
}

impl Evidence {
    pub(super) fn gap(&mut self, scope: Scope, source: &str, file: &str, reason: &str) {
        self.gaps
            .push((scope, format!("{source} ({file}): {reason}")));
    }

    /// All row decoding in a file-backed proof source reports through this
    /// reader. Consumers can select validated records after decoding them.
    pub(super) fn read_rows<T>(
        &mut self,
        scope: Scope,
        source: &str,
        file: &str,
        read: impl FnOnce(&mut super::text::EvidenceRows) -> T,
    ) -> T {
        let mut rows = super::text::EvidenceRows::default();
        let result = read(&mut rows);
        if let Some(reason) = rows.diagnostic() {
            self.gap(scope, source, file, &format!("{reason}. {UNCLEAR}"));
        }
        result
    }

    pub(super) fn read_file<T>(
        &mut self,
        scope: Scope,
        source: &str,
        file: &str,
        read: impl FnOnce(&mut super::text::EvidenceRows) -> Result<T, String>,
    ) -> Option<T> {
        match self.read_rows(scope.clone(), source, file, read) {
            Ok(value) => Some(value),
            Err(reason) => {
                self.gap(scope, source, file, &reason);
                None
            }
        }
    }

    pub(super) fn complete(&self, key: &VKey, trans: bool) -> bool {
        self.tracked
            && !self
                .gaps
                .iter()
                .any(|(scope, _)| scope.includes(key, trans))
    }

    fn notes(&self, key: &VKey, trans: bool) -> Vec<String> {
        let notes: BTreeSet<_> = self
            .gaps
            .iter()
            .filter(|(scope, _)| scope.includes(key, trans))
            .map(|(_, note)| note.as_str())
            .collect();
        notes.into_iter().map(str::to_owned).collect()
    }
}

/// All production inputs that can restrict proof. Programmatic callers of
/// the collectors supply their complete normalized call set directly.
#[derive(Default)]
pub(super) struct Context {
    pub copies: (Option<f64>, Option<f64>),
    par_x: Option<Vec<(i128, i128)>>,
    pub source: SourceSites,
    phase: Vec<ReadPair>,
    pub evidence: Evidence,
    pub extra: Vec<Deletion>,
}

#[derive(Default)]
pub(super) enum SourceSites {
    #[default]
    Supplied,
    Unknown,
    Verified(BTreeMap<VKey, u8>),
}

struct ReadPair {
    gene: String,
    a: VKey,
    b: VKey,
    link: PhaseLink,
}

enum PhaseLink {
    Cis,
    Trans,
    Conflicting,
    Uninformative,
}

impl Context {
    pub(super) fn production(assets: &str) -> Self {
        let mut ctx = Self {
            source: SourceSites::Unknown,
            evidence: Evidence {
                tracked: true,
                ..Evidence::default()
            },
            ..Self::default()
        };
        ctx.par_x = ctx.evidence.read_file(
            Scope::X,
            "Pseudoautosomal regions",
            "par_grch38.bed",
            |rows| read_par_x(assets, rows),
        );
        ctx
    }

    /// A diploid heterozygote in the exact sample callset conflicts with
    /// one measured X copy outside the pseudoautosomal regions.
    pub(super) fn verified_one_copy_x_het(&self, allele: &VKey) -> bool {
        chrom(&allele.0) == "X"
            && self
                .copies
                .0
                .is_some_and(|x| (x - 1.0).abs() <= super::sections::KARYOTYPE_TOL)
            && self.par_x.as_ref().is_some_and(|regions| {
                !regions
                    .iter()
                    .any(|&(start, stop)| start < end(allele) && allele.1 <= stop)
            })
            && matches!(&self.source, SourceSites::Verified(sites) if sites.get(&key(allele)) == Some(&1))
    }

    pub(super) fn load_sites(
        &mut self,
        path: &str,
        sample: &str,
        hits: &[Vec<String>],
        file: &str,
    ) -> Result<(), String> {
        let verified =
            self.evidence
                .read_rows(Scope::All, "Normalized sample sites", file, |rows| {
                    verified_sites(path, sample, hits, rows)
                })?;
        self.source = SourceSites::Verified(verified);
        Ok(())
    }

    pub(super) fn load_phase(
        &mut self,
        path: &str,
        sample: &str,
        file: &str,
    ) -> Result<(), String> {
        let columns = super::text::columns(path).map_err(|e| e.text())?;
        if !columns.iter().any(|column| column == PROVENANCE_COLUMN) {
            return Err(
                "phase output predates the current read quality checks; rerun step 31".into(),
            );
        }
        if !PHASE_COLUMNS
            .iter()
            .all(|name| columns.iter().any(|column| column == name))
        {
            return Err("read-backed phase columns are missing".into());
        }
        self.phase = self
            .evidence
            .read_file(
                Scope::Phase,
                "OwnGenome read-backed phase",
                file,
                |checked| {
                    checked.table(path, &PHASE_COLUMNS, |row| {
                        read_pair(&row, sample).map_err(Into::into)
                    })
                },
            )
            .unwrap_or_default()
            .into_iter()
            .flatten()
            .collect();
        Ok(())
    }
}

fn read_pair(row: &pycompat::csv::DictRow, sample: &str) -> Result<Option<ReadPair>, &'static str> {
    let get = |key| {
        super::text::cell(row, key)
            .filter(|s| !s.is_empty())
            .ok_or("missing phase field")
    };
    if get(PROVENANCE_COLUMN)? != sample {
        return Err("phase row does not belong to this sample");
    }
    let contig = chrom(get("CHROM")?);
    let allele = |p, r, a| -> Result<VKey, &'static str> {
        let pos = get(p)?.parse().map_err(|_| "invalid phase position")?;
        if pos <= 0 || contig.is_empty() {
            return Err("invalid phase position");
        }
        Ok((contig.into(), pos, get(r)?.into(), get(a)?.into()))
    };
    let count = |k| {
        get(k)?
            .parse::<u64>()
            .map_err(|_| "invalid phase read count")
    };
    // Step 31 writes a dot in both count columns, with an unknown phase, for
    // a pair it did not read (a complex allele, two contigs, no BAM). That
    // pair is unassessed; the table is not malformed.
    let link = if get("CIS_READS")? == "." && get("TRANS_READS")? == "." {
        if get("PHASE")? != "unknown" {
            return Err("phase verdict disagrees with its read counts");
        }
        PhaseLink::Uninformative
    } else {
        let (cis, trans) = (count("CIS_READS")?, count("TRANS_READS")?);
        cis.checked_add(trans).ok_or("phase read counts overflow")?;
        let (verdict, _) = og_bam::comphet::verdict(cis, trans);
        if get("PHASE")? != verdict {
            return Err("phase verdict disagrees with its read counts");
        }
        match verdict {
            "cis" => PhaseLink::Cis,
            "trans" => PhaseLink::Trans,
            _ if cis > 0 && trans > 0 => PhaseLink::Conflicting,
            _ => PhaseLink::Uninformative,
        }
    };
    let a = allele("POS_1", "REF_1", "ALT_1")?;
    let b = allele("POS_2", "REF_2", "ALT_2")?;
    let gene = get("GENE")?;
    // Step 31 writes one CHROM column. For a pair on two contigs (such as a
    // chrX/chrY PAR call with the same POS/REF/ALT), rebuilding both alleles
    // under that one contig makes `a == b`. Skip an unbacked cross-contig row
    // instead of rejecting the whole table or keying the second allele under
    // the first contig.
    let cross_contig = matches!(link, PhaseLink::Uninformative)
        && matches!(
            (get("CIS_READS")?, get("TRANS_READS")?),
            (".", ".") | ("0", "0")
        )
        && super::text::cell(row, "DISTANCE").is_none_or(|d| d == ".")
        && super::text::cell(row, "PHASE_NOTE") == Some(DIFFERENT_CONTIGS_NOTE);
    if cross_contig {
        return Ok(None);
    }
    if a == b {
        return Err("a phase row links an allele to itself");
    }
    Ok(Some(ReadPair {
        gene: gene.into(),
        a,
        b,
        link,
    }))
}

/// Step 06's indexed, normalized sample VCF still holds the ALT alleles
/// that ClinVar filtered out and complete reference calls for named alleles.
/// Query each candidate position exactly once.
fn verified_sites(
    path: &str,
    sample: &str,
    hits: &[Vec<String>],
    rows: &mut super::text::EvidenceRows,
) -> Result<BTreeMap<VKey, u8>, String> {
    let mut header = og_io::Lines::new(
        og_io::open(path).map_err(|e| e.to_string())?,
        og_io::Utf8::Replace,
    );
    let mut line = String::new();
    let mut selected = false;
    while header.read_line(&mut line).map_err(|e| e.to_string())? {
        if let Some(names) = line.trim_end().strip_prefix("#CHROM\t") {
            selected = names.split('\t').skip(8).eq([sample]);
            break;
        }
        if !line.starts_with('#') {
            break;
        }
    }
    if !selected {
        return Err("normalized VCF does not hold the exact sample".into());
    }
    // Never the index beside the file: og's own, or one built now.
    let mut index =
        og_io::owned_index::open_or_build(std::path::Path::new(path)).map_err(|e| e.to_string())?;
    let sites: BTreeSet<_> = hits
        .iter()
        .filter_map(|r| Some((r.first()?.as_str(), r.get(1)?.parse::<u64>().ok()?)))
        .collect();
    let mut verified = BTreeMap::new();
    for (contig, pos) in sites.into_iter().filter(|(_, pos)| *pos > 0) {
        let mut alternate = BTreeSet::new();
        let mut complete = BTreeMap::<VKey, BTreeSet<u8>>::new();
        for raw in index.query(contig, pos - 1, pos) {
            rows.row((|| -> Result<(), String> {
                let raw = raw.map_err(|e| e.to_string())?;
                let line = std::str::from_utf8(&raw).map_err(|e| e.to_string())?;
                let fields = super::text::vcf_fields(line.trim_end_matches(['\r', '\n']))?;
                let [ch, at, _, r, alts, _, _, _, fmt, sample] = fields.as_slice() else {
                    return Err("an indexed sample record lacks genotype fields".into());
                };
                if at
                    .parse::<u64>()
                    .map_err(|_| "invalid indexed sample position")?
                    != pos
                {
                    // Tabix can also return a record starting outside the queried site.
                    return Ok(());
                }
                let fmt = super::text::format_map(fmt, sample);
                let gt = fmt.get("GT").ok_or("an indexed sample record has no GT")?;
                let alleles: Vec<_> = alts.split(',').collect();
                let gt = Gt::parse(gt.as_bytes()).ok_or("invalid GT allele index")?;
                let called = gt.alleles.iter().flatten().map(|&a| a as usize);
                if called.clone().any(|i| i > alleles.len()) {
                    return Err("a GT allele index exceeds the ALT list".into());
                }
                let allele_key =
                    |alt: &str| (chrom(ch).into(), i128::from(pos), (*r).into(), alt.into());
                if alleles.len() == 1
                    && let Some(n) = indexed_dosage(&gt)
                {
                    complete
                        .entry(allele_key(alleles[0]))
                        .or_default()
                        .insert(n);
                }
                for a in called.filter(|&a| a > 0) {
                    alternate.insert(allele_key(alleles[a - 1]));
                }
                Ok(())
            })());
        }
        // An explicit reference call for this exact allele can contradict a
        // cached hit. A different ALT alone cannot establish its dosage.
        for (allele, ns) in &complete {
            if ns.len() == 1 && ns.contains(&0) && !alternate.contains(allele) {
                verified.insert(allele.clone(), 0);
            }
        }
        if alternate.len() == 1
            && let Some(allele) = alternate.pop_first()
            && let Some(ns) = complete.get(&allele)
            && ns.len() == 1
            && let Some(&n) = ns.first().filter(|&&n| n > 0)
        {
            verified.insert(allele, n);
        }
    }
    Ok(verified)
}

fn chrom(s: &str) -> &str {
    s.strip_prefix("chr").unwrap_or(s)
}

fn key(k: &VKey) -> VKey {
    (chrom(&k.0).into(), k.1, k.2.clone(), k.3.clone())
}

fn end(k: &VKey) -> i128 {
    k.1.saturating_add(k.2.len().saturating_sub(1) as i128)
}

fn read_par_x(
    assets: &str,
    rows: &mut super::text::EvidenceRows,
) -> Result<Vec<(i128, i128)>, String> {
    let path = crate::join(assets, "par_grch38.bed");
    let mut regions = Vec::new();
    rows.lines(&path, |line| {
        if line.is_empty() || line.starts_with('#') {
            return Ok(());
        }
        let mut fields = line.split('\t');
        let (Some(contig), Some(start), Some(end)) = (fields.next(), fields.next(), fields.next())
        else {
            return Err("a BED row lacks interval fields".into());
        };
        let start = start.parse().map_err(|_| "invalid BED start")?;
        let end = end.parse().map_err(|_| "invalid BED end")?;
        if matches!(contig, "" | ".") || start < 0 || start >= end {
            return Err("invalid reference BED interval".into());
        }
        if chrom(contig) == "X" {
            regions.push((start, end));
        }
        Ok(())
    })?;
    regions.sort_unstable();
    if let [(_, first_end), (second_start, _)] = regions.as_slice()
        && first_end < second_start
    {
        return Ok(regions);
    }
    Err("the reference BED needs two separate X intervals".into())
}

fn diploid_locus(k: &VKey, ctx: &Context) -> bool {
    let c = chrom(&k.0);
    if c.parse::<u8>()
        .is_ok_and(|n| (1..=22).contains(&n) && n.to_string() == c)
    {
        return true;
    }
    non_par_x_with_copies(k, ctx, 2.0)
}

fn non_par_x_with_copies(k: &VKey, ctx: &Context, copies: f64) -> bool {
    chrom(&k.0) == "X"
        && ctx
            .copies
            .0
            .is_some_and(|x| (x - copies).abs() <= super::sections::KARYOTYPE_TOL)
        && ctx
            .par_x
            .as_ref()
            .is_some_and(|regions| !regions.iter().any(|&(a, b)| a < end(k) && k.1 <= b))
}

fn dna(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

/// An SNV, a substitution of 2 to 49 bases (an MNV), or an indel that
/// changes the length by under 50 bases.
fn small(k: &VKey) -> bool {
    dna(&k.2)
        && dna(&k.3)
        && k.2 != k.3
        && ((k.2.len() == k.3.len() && k.2.len() < 50)
            || (k.2.len().abs_diff(k.3.len()) < 50 && k.2.len() != k.3.len()))
}

fn indexed_dosage(gt: &Gt) -> Option<u8> {
    match gt.alleles.as_slice() {
        [Some(0)] => Some(0),
        [Some(1)] => Some(HAPLOID_ALT),
        _ => gt.biallelic_diploid_alt_copies(),
    }
}

pub(super) fn has_alt(gt: &str) -> bool {
    Gt::parse(gt.as_bytes()).is_some_and(|g| g.alleles.iter().flatten().any(|&a| a > 0))
}

fn supported(q: Quality<'_>, copies: u8) -> bool {
    if q.flagged || q.gq.is_none_or(|g| g < q.floor.gq) || q.dp.is_none_or(|d| d < q.floor.dp) {
        return false;
    }
    let Some((r, a)) = q.ad.and_then(|ad| ad.split_once(',')) else {
        return false;
    };
    let (Ok(r), Ok(a)) = (r.parse::<u64>(), a.parse::<u64>()) else {
        return false;
    };
    let Some(total) = r
        .checked_add(a)
        .filter(|&n| n > 0 && i128::from(n) >= q.floor.dp)
    else {
        return false;
    };
    let fraction = a as f64 / total as f64;
    match copies {
        0 => fraction <= 0.2,
        1 => (0.2..=0.8).contains(&fraction),
        _ => fraction >= 0.8,
    }
}

fn overlaps(k: &VKey, d: &Deletion) -> bool {
    chrom(&k.0) == chrom(&d.chrom) && d.start <= end(k) && k.1 <= d.end
}

fn label(k: &VKey) -> String {
    format!("{}:{} {}>{}", k.0, k.1, k.2, k.3)
}

/// The original allele keys of step 06's synthesized combined records.
/// Individually called components can remain distinct observations. Imported
/// phase does not determine which copies carry them.
/// Each combined record, however, reuses the sequence of its named parts.
#[derive(Default)]
pub(super) struct CombinedAlleles {
    parts: BTreeMap<VKey, BTreeSet<VKey>>,
}

impl CombinedAlleles {
    pub(super) fn from_hits(hits: &[Vec<String>]) -> Self {
        let mut combined = Self::default();
        for r in hits {
            let [contig, pos, _, reference, alternate, _, _, info, ..] = r.as_slice() else {
                continue;
            };
            let Ok(pos) = pos.parse() else { continue };
            let allele = (
                chrom(contig).into(),
                pos,
                reference.clone(),
                alternate.clone(),
            );
            let info = super::text::info_map(info);
            if let Some(from) = info.get("PGP_JOINED_FROM") {
                let parts = combined.parts.entry(allele.clone()).or_default();
                parts.extend(
                    from.split('|')
                        .filter_map(Self::decode)
                        .filter(|part| *part != allele),
                );
            }
            if let Some(of) = info.get("PGP_PART_OF") {
                for whole in of
                    .split('|')
                    .filter_map(Self::decode)
                    .filter(|whole| *whole != allele)
                {
                    combined
                        .parts
                        .entry(whole)
                        .or_default()
                        .insert(allele.clone());
                }
            }
        }
        combined
    }

    fn decode(value: &str) -> Option<VKey> {
        let mut fields = value.split(':');
        let (contig, pos, reference, alternate) = (
            chrom(fields.next()?),
            fields.next()?.parse().ok()?,
            fields.next()?,
            fields.next()?,
        );
        if contig.is_empty()
            || pos <= 0
            || reference.is_empty()
            || alternate.is_empty()
            || fields.next().is_some()
        {
            return None;
        }
        Some((contig.into(), pos, reference.into(), alternate.into()))
    }

    // A saved summary keeps the displayed allele labels instead of the
    // original INFO tags. Normalize labels and structured hits identically.
    fn saved_key(chrom: &str, pos: i128, reference: &str, alt: &str) -> Option<VKey> {
        if chrom.is_empty()
            || !(1..=i128::from(u64::MAX)).contains(&pos)
            || reference.is_empty()
            || alt.is_empty()
            || reference.eq_ignore_ascii_case(alt)
        {
            return None;
        }
        let chrom = og_steps::sv::chrom_key(chrom.trim()).to_ascii_uppercase();
        let (pos, r, a) = crate::mito::min_allele(
            pos,
            &reference.to_ascii_uppercase(),
            &alt.to_ascii_uppercase(),
        );
        (dna(&r) && dna(&a)).then_some((chrom, pos, r, a))
    }

    fn saved_label(label: &str) -> Option<VKey> {
        let (chrom, rest) = label.trim().split_once(':')?;
        let (pos, change) = rest.split_once(' ')?;
        let (reference, alt) = change.trim().split_once('>')?;
        Self::saved_key(chrom, pos.parse().ok()?, reference, alt)
    }

    /// Restore either direction of the links in step 06's combined note.
    /// The phase caveat after the semicolon does not change which calls overlap.
    fn add_saved_note(&mut self, allele: &VKey, note: &str) {
        let links = note.split_once(';').map_or(note, |(links, _)| links);
        if let Some(parts) = links.strip_prefix("combined allele of ") {
            self.parts.entry(allele.clone()).or_default().extend(
                parts
                    .split('+')
                    .filter_map(Self::saved_label)
                    .filter(|part| part != allele),
            );
        } else if let Some(wholes) = links.strip_prefix("part of a combined allele: ") {
            for whole in wholes
                .split(',')
                .filter_map(Self::saved_label)
                .filter(|whole| whole != allele)
            {
                self.parts.entry(whole).or_default().insert(allele.clone());
            }
        }
    }

    /// Compare raw VCF call keys using the same normalization as phase assessment.
    pub(super) fn shares_call_sequence(&self, a: &VKey, b: &VKey) -> bool {
        self.shares_sequence(&key(a), &key(b))
    }

    fn shares_sequence(&self, a: &VKey, b: &VKey) -> bool {
        let (parts_a, parts_b) = (self.parts.get(a), self.parts.get(b));
        parts_a.is_some_and(|parts| parts.contains(b))
            || parts_b.is_some_and(|parts| parts.contains(a))
            || parts_a.zip(parts_b).is_some_and(|(a, b)| !a.is_disjoint(b))
    }
}

/// The note on a 1/1 call a single-allele rule counts without the evidence
/// that would tell two copies from one.
pub(super) const SINGLE_HOM_NOTE: &str = "Both copies were called with this allele, but the evidence here cannot tell that from one copy with the allele and the other deleted; either way the allele is present";

/// The sole inference rule. Copy-number and structural records only veto
/// a witness. Only read-backed links establish phase between calls.
pub(super) fn evaluate(
    gene: &str,
    calls: &[Call<'_>],
    records: &[Deletion],
    ctx: &Context,
    rule: Rule,
    combined: &CombinedAlleles,
) -> Assessment {
    let keys: Vec<_> = calls.iter().map(|c| key(c.key)).collect();
    let known: Vec<_> = calls
        .iter()
        .map(|c| biallelic_diploid_alt_copies(c.gt.as_bytes()).filter(|&n| supported(c.quality, n)))
        .collect();
    let mut observed = BTreeMap::<&VKey, BTreeSet<u8>>::new();
    let mut alts = BTreeMap::<(&str, i128), BTreeSet<&VKey>>::new();
    for (i, k) in keys.iter().enumerate() {
        if let Some(n) = known[i] {
            observed.entry(k).or_default().insert(n);
        }
        if has_alt(calls[i].gt) {
            alts.entry((&k.0, k.1)).or_default().insert(k);
        }
    }
    let local: Vec<_> = keys
        .iter()
        .map(|k| {
            records
                .iter()
                .chain(&ctx.extra)
                .filter(|d| d.gene.is_none_or(|g| g == gene) && overlaps(k, d))
                .collect::<Vec<_>>()
        })
        .collect();
    let conflicts: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let dosages = alts
                .get(&(k.0.as_str(), k.1))
                .into_iter()
                .flatten()
                .filter_map(|k| observed.get(k).and_then(|n| n.last().copied()));
            let counts: BTreeSet<_> = local[i]
                .iter()
                .filter_map(|r| {
                    r.remaining.or_else(|| {
                        r.loss
                            .then_some(r.gt.as_deref())
                            .flatten()
                            .and_then(|gt| biallelic_diploid_alt_copies(gt.as_bytes()))
                            .filter(|&n| n > 0)
                            .map(|n| 2 - usize::from(n))
                    })
                })
                .collect();
            observed.get(k).is_some_and(|n| n.len() > 1)
                || dosages.map(u32::from).sum::<u32>() > 2
                || counts.len() > 1
                || counts.contains(&0)
                || (known[i].is_some_and(|n| n > 0) && counts.iter().any(|&n| n != 2))
                || (k.0 == "X"
                    && ctx
                        .copies
                        .0
                        .is_some_and(|x| (0.0..super::sections::KARYOTYPE_TOL).contains(&x)))
        })
        .collect();
    // A component may start at the same position as its composite.
    // Keep the separate-ALT guard for records without shared provenance.
    let only_alternate = |k: &VKey| {
        alts.get(&(k.0.as_str(), k.1)).is_some_and(|site| {
            site.iter()
                .all(|&other| other == k || combined.shares_sequence(k, other))
        })
    };
    let verified: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            only_alternate(k)
                && match &ctx.source {
                    SourceSites::Supplied => true,
                    SourceSites::Unknown => false,
                    SourceSites::Verified(v) => Gt::parse(calls[i].gt.as_bytes())
                        .as_ref()
                        .and_then(indexed_dosage)
                        .is_some_and(|n| n > 0 && v.get(k) == Some(&n)),
                }
        })
        .collect();
    let eligible: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let c = &calls[i];
            !conflicts[i]
                && local[i].is_empty()
                && verified[i]
                && small(k)
                && diploid_locus(k, ctx)
                && !c.excluded
                && !c.predicted
                && !c.disease.mismatch
        })
        .collect();

    let mut decisions = vec![None; calls.len()];
    for (i, call) in calls.iter().enumerate() {
        if eligible[i]
            && ctx.evidence.complete(&keys[i], false)
            && known[i] == Some(2)
            && (rule != Rule::SpecificHomozygous || call.specific)
        {
            // Row A. The witness names exactly this raw small allele.
            decisions[i] = Some(Decision::Definitive(Witness::Hom(label(call.key))));
        }
    }

    let mut annotations = BTreeMap::<&VKey, Vec<usize>>::new();
    for (i, key) in keys.iter().enumerate() {
        // An allele can supply phase evidence even when it cannot witness a
        // two-allele finding. Require genotype support and a verified allele.
        if known[i] == Some(1) && verified[i] && small(key) {
            annotations.entry(key).or_default().push(i);
        }
    }
    let mut graph = vec![Vec::new(); calls.len()];
    let mut disputed = vec![false; calls.len()];
    let mut direct = BTreeSet::new();
    for pair in ctx.phase.iter().filter(|p| p.gene == gene) {
        if combined.shares_sequence(&pair.a, &pair.b) {
            continue;
        }
        let (Some(a_rows), Some(b_rows)) = (annotations.get(&pair.a), annotations.get(&pair.b))
        else {
            continue;
        };
        // The graph describes physical alleles, independent of their annotations.
        let (a, b) = (a_rows[0], b_rows[0]);
        match pair.link {
            PhaseLink::Cis | PhaseLink::Trans => {
                let trans = matches!(pair.link, PhaseLink::Trans);
                graph[a].push((b, trans));
                graph[b].push((a, trans));
                if trans {
                    direct.insert((
                        std::cmp::min(&keys[a], &keys[b]),
                        std::cmp::max(&keys[a], &keys[b]),
                        a,
                        b,
                    ));
                }
            }
            PhaseLink::Conflicting => {
                graph[a].push((b, false));
                graph[b].push((a, false));
                disputed[a] = true;
                disputed[b] = true;
            }
            PhaseLink::Uninformative => (),
        }
    }
    // The root identifies the phase block. Its copy orientation is only
    // comparable with another call in the same block.
    let mut orientation = vec![None; calls.len()];
    for root in 0..calls.len() {
        if orientation[root].is_some() {
            continue;
        }
        orientation[root] = Some((root, false));
        let mut queue = VecDeque::from([root]);
        let mut block = Vec::new();
        let mut conflicting = false;
        while let Some(a) = queue.pop_front() {
            block.push(a);
            conflicting |= disputed[a];
            for &(b, trans) in &graph[a] {
                let (_, copy) = orientation[a].expect("queued allele has a phase block");
                let placed = (root, copy ^ trans);
                if let Some(previous) = orientation[b] {
                    conflicting |= placed != previous;
                } else {
                    orientation[b] = Some(placed);
                    queue.push_back(b);
                }
            }
        }
        if conflicting {
            for i in block {
                disputed[i] = true;
            }
        }
    }
    for rows in annotations.values() {
        if disputed[rows[0]] {
            for &i in rows {
                disputed[i] = true;
            }
        }
    }
    for (_, _, a, b) in direct {
        if rule == Rule::SpecificHomozygous
            || disputed[a]
            || disputed[b]
            || keys[a].1 == keys[b].1
            || !ctx.evidence.complete(&keys[a], true)
            || !ctx.evidence.complete(&keys[b], true)
        {
            continue;
        }
        let a_rows = &annotations[&keys[a]];
        let b_rows = &annotations[&keys[b]];
        for &i in a_rows.iter().filter(|&&i| eligible[i]) {
            for &j in b_rows.iter().filter(|&&j| eligible[j]) {
                if calls[i].disease.shares_name(calls[j].disease) {
                    // Row B. Select a matching pair after checking every annotation.
                    let mut witness = [label(calls[i].key), label(calls[j].key)];
                    witness.sort();
                    let decision = Decision::Definitive(Witness::Trans(witness));
                    decisions[i].get_or_insert_with(|| decision.clone());
                    decisions[j].get_or_insert(decision);
                }
            }
        }
    }
    let alternate_candidates: Vec<_> = calls
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.excluded && !c.predicted && !c.disease.mismatch && has_alt(c.gt))
        .map(|(i, _)| i)
        .collect();
    let independent =
        |i: usize, j: usize| keys[i] != keys[j] && !combined.shares_sequence(&keys[i], &keys[j]);
    let phase_of = |i: usize| {
        annotations
            .get(&keys[i])
            .and_then(|rows| orientation[rows[0]])
    };
    let unphased_pair = |i: usize, j: usize| {
        keys[i].0 == keys[j].0
            && keys[i].1 != keys[j].1
            && independent(i, j)
            && phase_of(i).is_none_or(|left| Some(left) != phase_of(j))
    };
    // Two-variant wording needs two supported sequence calls. An explicit
    // indexed dosage can contradict a het; a missing record, such as for a
    // synthesized combined allele, leaves the original call as supplied.
    let qualifies = |i: usize| {
        let c = &calls[i];
        let contradicted = matches!(&ctx.source, SourceSites::Verified(sites)
            if sites.get(&keys[i]).is_some_and(|&dosage| dosage != 1));
        known[i] == Some(1)
            && !contradicted
            && !conflicts[i]
            && !disputed[i]
            && !c.excluded
            && !c.predicted
            && !c.disease.mismatch
            && diploid_locus(&keys[i], ctx)
            && dna(&keys[i].2)
            && dna(&keys[i].3)
            && keys[i].2 != keys[i].3
            && only_alternate(&keys[i])
    };
    let pair_candidates: BTreeMap<_, _> = keys
        .iter()
        .enumerate()
        .filter(|(i, _)| qualifies(*i))
        .map(|(i, k)| (k, i))
        .collect();
    let rows = calls
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let reference = !has_alt(c.gt) && !conflicts[i];
            let has_independent_pair = alternate_candidates.iter().any(|&j| independent(i, j));
            // A verified ALT on the one measured non-PAR X is hemizygous in
            // every gene: the genotype does not depend on the gene's report
            // rule, which then decides whether it is reported.
            let hemi = matches!(
                Gt::parse(c.gt.as_bytes()).as_ref().and_then(indexed_dosage),
                Some(HAPLOID_ALT | 2)
            ) && supported(c.quality, 2)
                && non_par_x_with_copies(&keys[i], ctx, 1.0)
                && !conflicts[i]
                && !disputed[i]
                && local[i].is_empty()
                && verified[i]
                && ctx.evidence.complete(&keys[i], false)
                && small(&keys[i])
                && !c.excluded
                && !c.predicted
                && !c.disease.mismatch;
            let decision = if reference || c.disease.mismatch {
                None
            } else if hemi {
                Some(Decision::Definitive(Witness::Hemi(label(c.key))))
            } else if conflicts[i] || disputed[i] {
                Some(Decision::Unclear)
            } else {
                decisions[i].take().or_else(|| {
                    if qualifies(i)
                        && let Some(j) = pair_candidates
                            .values()
                            .copied()
                            .find(|&j| unphased_pair(i, j))
                    {
                        let mut variants = [label(c.key), label(calls[j].key)];
                        variants.sort();
                        return Some(Decision::Unphased(variants));
                    }
                    (has_independent_pair
                        || known[i] != Some(1)
                        || !local[i].is_empty()
                        || !diploid_locus(c.key, ctx)
                        || c.excluded)
                        .then_some(Decision::Unclear)
                })
            };
            // One allele is all a single-allele rule needs. A supported 1/1
            // keeps its genotype when missing evidence leaves 1/1 against
            // one copy over a deletion open: either way the allele is there.
            let single_hom = rule == Rule::Single
                && known[i] == Some(2)
                && eligible[i]
                && matches!(decision, Some(Decision::Unclear));
            let genotype = if reference {
                Genotype::Reference
            } else if conflicts[i] || disputed[i] {
                Genotype::Unknown
            } else if hemi {
                Genotype::Hemi
            } else if known[i] == Some(1) {
                Genotype::Het
            } else if single_hom {
                Genotype::HomAsCalled
            } else if matches!(decision, Some(Decision::Definitive(Witness::Hom(_)))) {
                Genotype::Hom
            } else {
                Genotype::Unknown
            };
            let report = !reference
                && !c.excluded
                && !c.disease.mismatch
                && (rule == Rule::Single
                    || hemi
                    || matches!(decision, Some(Decision::Definitive(_)))
                    || (rule != Rule::SpecificHomozygous
                        && matches!(decision, Some(Decision::Unphased(_)))));
            let evidence_notes =
                if matches!(decision, Some(Decision::Unphased(_) | Decision::Unclear))
                    && known[i].is_some_and(|copies| copies > 0)
                    && !c.predicted
                    && !c.excluded
                {
                    let mut notes = ctx
                        .evidence
                        .notes(&keys[i], known[i] == Some(1) && has_independent_pair);
                    if single_hom {
                        notes.push(SINGLE_HOM_NOTE.to_owned());
                    }
                    notes
                } else {
                    Vec::new()
                };
            Row {
                genotype,
                decision,
                report,
                evidence_notes,
            }
        })
        .collect();
    Assessment { rows }
}

fn field<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    if let Value::Object(m) = v {
        m.get(k)
    } else {
        None
    }
}

fn string(v: &Value) -> Option<&str> {
    if let Value::Str(s) = v { Some(s) } else { None }
}

/// The alleles [`multiple_hit_genes`] found, by gene.
#[derive(Debug, Default)]
pub struct MultipleHits<'a>(BTreeMap<&'a str, BTreeSet<VKey>>);

impl MultipleHits<'_> {
    pub fn contains(&self, gene: &str) -> bool {
        self.0.contains_key(gene)
    }

    /// Whether the variant of `row` is one of the gene's alleles. A row whose
    /// variant cannot be read may be one of them, so it counts.
    pub fn holds(&self, gene: &str, row: &Value) -> bool {
        self.0
            .get(gene)
            .is_some_and(|alleles| saved_allele(row).is_none_or(|key| alleles.contains(&key)))
    }

    /// Take out the two variants (`chr1:100 C>T`) a saved assessment is about.
    /// It says nothing of a third variant of the gene.
    pub fn settle(&mut self, gene: &str, witness: &[&str]) {
        if let Some(alleles) = self.0.get_mut(gene) {
            for key in witness
                .iter()
                .filter_map(|v| CombinedAlleles::saved_label(v))
            {
                alleles.remove(&key);
            }
            if alleles.is_empty() {
                self.0.remove(gene);
            }
        }
    }
}

/// The allele of a saved row, from its position or from its label.
fn saved_allele(row: &Value) -> Option<VKey> {
    let text = |key| field(row, key).and_then(string).unwrap_or_default();
    if let Some(Value::Int(pos)) = field(row, "pos") {
        CombinedAlleles::saved_key(text("chrom"), *pos, text("ref"), text("alt"))
    } else {
        CombinedAlleles::saved_label(text("variant"))
    }
}

/// Genes with at least two independent ClinVar P/LP alleles, each with its
/// alleles that `eligible_for_panel` takes. A weak or held second call still
/// needs confirmation. It is never evidence of phase. The same allele may
/// appear in several cards or with different padding.
pub fn multiple_hit_genes<'a>(
    hits: &'a [Value],
    carrier: Option<&'a Value>,
    cards: impl IntoIterator<Item = &'a Value>,
    hide_secondary: bool,
    eligible_for_panel: impl Fn(&str, &str, &VKey) -> bool,
) -> MultipleHits<'a> {
    fn hit_text<'a>(hit: &'a Value, key: &str) -> &'a str {
        field(hit, key).and_then(string).unwrap_or_default()
    }

    fn rows<'a>(card: &'a Value, key: &str) -> &'a [Value] {
        match field(card, key) {
            Some(Value::Array(rows)) => rows,
            _ => &[],
        }
    }

    // One record can supply a condition that another omits. Never let a
    // duplicate with no condition erase a saved mismatch or exclusion.
    let mut combined = CombinedAlleles::default();
    let mut alleles = BTreeMap::<&str, BTreeMap<VKey, bool>>::new();
    let mut add = |row: &'a Value, excluded: bool| {
        let names = hit_text(row, "gene");
        if hide_secondary && crate::secondary_findings::hides_row(row) {
            return;
        }
        let Some(key) = saved_allele(row) else {
            return;
        };
        // A duplicate on another card can be the only row with the link.
        // Save it independently of whether this row supplies a P/LP call.
        combined.add_saved_note(&key, hit_text(row, "combined_allele"));
        // Older P/LP-only lists sometimes omit the classification.
        let significance = hit_text(row, "significance");
        if !significance.is_empty()
            && !significance.split(['|', '/']).any(|class| {
                matches!(
                    class
                        .trim()
                        .replace('_', " ")
                        .to_ascii_lowercase()
                        .trim_end_matches(", low penetrance"),
                    "pathogenic" | "likely pathogenic"
                )
            })
        {
            return;
        }
        if !counts_as_call(row) {
            return;
        }
        for gene in super::genes::symbols(names) {
            let eligible = !excluded
                && field(row, "carrier_condition_mismatch") != Some(&Value::Bool(true))
                && field(row, "carrier_gene_elsewhere") != Some(&Value::Bool(true))
                && field(row, "gene_elsewhere") != Some(&Value::Bool(true))
                && !crate::gene_place::held_for(row, gene)
                && eligible_for_panel(gene, hit_text(row, "clinvar_condition"), &key);
            *alleles
                .entry(gene)
                .or_default()
                .entry(key.clone())
                .or_insert(true) &= eligible;
        }
    };
    for row in hits {
        add(row, false);
    }
    for card in cards {
        for row in rows(card, "clinvar_hits") {
            add(row, false);
        }
        for row in rows(card, "not_reported") {
            if hit_text(row, "source") == "ClinVar" {
                add(row, false);
            }
        }
    }
    if let Some(card) = carrier {
        for group in [
            "carriers",
            "uncertain",
            "hom_or_hemizygous",
            "x_dominant_het",
            "set_aside",
        ] {
            for row in rows(card, group) {
                add(row, group == "set_aside");
            }
        }
    }
    let mut multiple = MultipleHits::default();
    for (gene, mut calls) in alleles {
        calls.retain(|_, eligible| *eligible);
        // The whole shares sequence with each part, but two separate
        // parts can still supply an independent pair.
        let mut keys = calls.keys();
        let mut pair = false;
        while let Some(a) = keys.next() {
            pair |= keys.clone().any(|b| !combined.shares_sequence(a, b));
        }
        if pair {
            multiple.0.insert(gene, calls.into_keys().collect());
        }
    }
    multiple
}

/// Whether a saved hit counts as a call of its variant: not a reference call, not
/// a no-call, and not a row whose reason says that no copy has the variant. A
/// row that does not give its genotype still counts.
pub fn counts_as_call(row: &Value) -> bool {
    let cell = |key: &str| field(row, key).and_then(string).unwrap_or_default();
    let genotype = cell("genotype");
    !matches!(genotype, "ref" | "0" | "0/0" | "0|0")
        && !no_call(genotype)
        && !cell("reason").starts_with("no alt copy called")
}

/// A genotype with no allele read on any copy: `./.`, `.|.`. A lone `.` is a
/// missing value of the summary, which says nothing of the call.
fn no_call(genotype: &str) -> bool {
    genotype.contains(['/', '|']) && genotype.chars().all(|c| matches!(c, '.' | '/' | '|'))
}

/// An observed pair without an assessment cannot establish either dosage or phase.
pub fn multiple_hit_note(gene: &str) -> String {
    let condition = if gene == "MUTYH" {
        "MUTYH-associated polyposis"
    } else {
        "the recessive condition"
    };
    format!(
        "More than one {gene} variant was found. This summary does not show whether the variants are on the same copy or on different copies of the gene. Pathogenic variants on both copies can cause {condition}. A clinical test is needed to confirm the calls and determine which copies carry them."
    )
}

/// A saved pair that needs independent-allele evidence rechecked. Keep its
/// variants visible for review without treating the saved tier as positive.
pub fn saved_pair_needs_review(value: &Value) -> bool {
    let versioned_pair = field(value, "clinical_assessment")
        .and_then(|saved| field(saved, "outcome"))
        .and_then(string)
        .is_some_and(pair_outcome);
    let legacy_pair = ["pair", "two_hit"]
        .iter()
        .any(|k| field(value, k).is_some_and(|v| *v != Value::Null))
        || field(value, "genotype").and_then(string) == Some("het")
            && field(value, "interpretation")
                .and_then(string)
                .is_some_and(|text| matches!(text, TWO | UNPHASED));
    (versioned_pair || legacy_pair)
        && interpretation(value).is_some_and(|(meaning, _)| meaning == UNCLEAR)
}

/// A saved homozygous or hemizygous witness that the decoder rejected.
pub(super) fn saved_dosage_needs_review(value: &Value) -> bool {
    matches!(
        field(value, "clinical_assessment")
            .and_then(|saved| field(saved, "outcome"))
            .and_then(string),
        Some("hom" | "hemi")
    ) && interpretation(value).is_some_and(|(meaning, _)| meaning == UNCLEAR)
}

/// A saved variant label includes a normalized contig, a positive one-based
/// position and two sequence alleles.
fn witness_site(label: &str) -> Option<(&str, i128)> {
    let (location, alleles) = label.split_once(' ')?;
    let (contig, position) = location.rsplit_once(':')?;
    let (reference, alternate) = alleles.split_once('>')?;
    let contig = chrom(contig);
    let position = position.parse().ok()?;
    (!contig.is_empty()
        && position > 0
        && dna(reference)
        && dna(alternate)
        && reference != alternate)
        .then_some((contig, position))
}

/// All presentations decode the same versioned witness. Older summary
/// labels are evidence that a case needs review, never proof.
pub fn interpretation(value: &Value) -> Option<(&'static str, Vec<&str>)> {
    let get = |k| field(value, k).and_then(string);
    if let Some(saved) = field(value, "clinical_assessment")
        && let Some(outcome) = field(saved, "outcome").and_then(string)
        && field(saved, "version") == Some(&Value::Int(assessment_version(outcome)))
        && let Some(Value::Array(keys)) = field(saved, "witness")
        && let Some(witness) = keys.iter().map(string).collect::<Option<Vec<_>>>()
    {
        match outcome {
            "hom"
                if witness.len() == 1
                    && get("variant") == Some(witness[0])
                    && get("genotype") == Some("hom") =>
            {
                return Some((TWO, witness));
            }
            "hemi"
                if witness.len() == 1
                    && witness_site(witness[0]).is_some_and(|(contig, _)| contig == "X")
                    && get("variant") == Some(witness[0])
                    && get("genotype") == Some("hemi") =>
            {
                return Some((HEMI, witness));
            }
            "trans" | "unphased"
                if witness.len() == 2
                    && witness_site(witness[0])
                        .zip(witness_site(witness[1]))
                        .is_some_and(|((a_contig, a_pos), (b_contig, b_pos))| {
                            a_contig == b_contig && a_pos != b_pos
                        })
                    && get("variant").is_some_and(|k| witness.contains(&k))
                    && get("genotype") == Some("het") =>
            {
                let meaning = if outcome == "trans" { TWO } else { UNPHASED };
                return Some((meaning, witness));
            }
            "unclear" if witness.is_empty() => return Some((UNCLEAR, witness)),
            _ => {}
        }
    }
    if get("interpretation") == Some(UNCLEAR) || get("genotype") == Some("hemi") {
        return Some((UNCLEAR, Vec::new()));
    }
    ([
        "interpretation",
        "clinical_assessment",
        "pair",
        "two_hit",
        "verdict",
        "hemizygous",
    ]
    .iter()
    .any(|k| field(value, k).is_some_and(|v| *v != Value::Null))
        || matches!(get("genotype"), Some("hom" | "hemizygous"))
        || get("reason").is_some_and(|why| {
            [
                "biallelic",
                TWO,
                "two variants found",
                "both copies are hit",
                "two changed copies",
            ]
            .iter()
            .any(|phrase| why.to_ascii_lowercase().contains(phrase))
        }))
    .then_some((UNCLEAR, Vec::new()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn joined_row(variant: &str, note: &str) -> Value {
        pycompat::json::loads(&format!(
            r#"{{"gene":"CFTR","variant":"{variant}","significance":"Pathogenic","combined_allele":"{note}"}}"#
        )).unwrap()
    }

    #[test]
    fn joined_allele_needs_an_independent_pair_of_hits() {
        let a = joined_row("chr7:100 T>A", ".");
        let b = joined_row("chr7:101 A>C", ".");
        let other = joined_row("chr7:104 T>A", ".");
        let multiple = |hits: &[Value]| {
            multiple_hit_genes(hits, None, [], false, |_, _, _| true).contains("CFTR")
        };
        for gt in [b"0|1", b"0/1"] {
            let note = og_clinvar::combined_note(b"7:100:T:A|7:101:A:C", b"", b"", false, gt);
            let whole = joined_row("chr7:100 TA>AC", std::str::from_utf8(&note).unwrap());
            assert!(multiple(&[whole.clone(), a.clone(), b.clone()]));
            assert!(multiple(&[whole.clone(), other.clone()]));
            assert!(multiple(&[whole.clone(), a.clone(), other.clone()]));
            assert!(!multiple(&[whole.clone(), b.clone()]));
            assert!(!multiple(&[a.clone(), whole]));
        }
    }

    #[test]
    fn joined_allele_links_survive_padding_and_duplicate_cards() {
        use pycompat::json::loads;
        let first = joined_row("chr7:100 TA>AC", ".");
        let second = joined_row("chr7:100 TAC>AGT", ".");
        let part = joined_row("7:100 T>A", ".");
        let parents =
            og_clinvar::combined_note(b"", b"7:99:GTA:GAC|chr7:100:TAC:AGT", b"", false, b"0/1");
        let saved = joined_row("chr7:99 GT>GA", std::str::from_utf8(&parents).unwrap());
        let mut card = loads(r#"{"carriers":[],"set_aside":[{"gene":"CFTR","variant":"7:150 G>A"}],"uncertain":[{"gene":"CFTR","variant":"7:151 T>C","carrier_condition_mismatch":true}]}"#).unwrap();
        if let Value::Object(fields) = &mut card {
            fields.insert("carriers".into(), Value::Array(vec![saved]));
        }
        let multi = |hits: &[Value]| {
            multiple_hit_genes(hits, Some(&card), [], false, |_, _, _| true).contains("CFTR")
        };
        assert!(!multi(&[second.clone(), part.clone()]));
        assert!(!multi(&[first.clone(), second.clone(), part]));
        assert!(multi(&[first, second, joined_row("chr7:160 T>G", ".")]));
    }

    #[test]
    fn joined_alleles_can_share_a_part_that_has_no_hit_of_its_own() {
        let left = joined_row(
            "7:100 TACA>ACGT",
            "combined allele of 7:100 T>A + 7:101 A>C + 7:103 A>T",
        );
        let right = joined_row(
            "7:103 AG>TC",
            "combined allele of chr7:102 CA>CT + 7:104 G>C; unphased, so the parts may sit on different haplotypes",
        );
        assert!(
            multiple_hit_genes(&[left, right], None, [], false, |_, _, _| true)
                .0
                .is_empty()
        );
    }

    #[test]
    fn mutyh_pair_counts_held_clinvar_alleles_but_not_predictions_or_reference_calls() {
        use pycompat::json::loads;
        let hit = loads(r#"{"gene":"MUTYH","chrom":"chr1","pos":100,"ref":"A","alt":"G","significance":"Pathogenic"}"#).unwrap();
        for (source, reason, expected) in [
            ("ClinVar", "low depth", true),
            ("ClinVar", "no alt copy called (GT 0/0)", false),
            ("VEP", "predicted", false),
        ] {
            let card = loads(&format!(r#"{{"not_reported":[{{"gene":"MUTYH","variant":"1:200 C>T","significance":"Likely_pathogenic","source":"{source}","reason":"{reason}"}}]}}"#)).unwrap();
            let pairs = multiple_hit_genes(
                std::slice::from_ref(&hit),
                None,
                [&card],
                false,
                |_, _, _| true,
            );
            assert_eq!(pairs.contains("MUTYH"), expected, "{source} {reason}");
        }
    }

    #[test]
    fn saved_phase_needs_two_distinct_variants_including_this_row() {
        use pycompat::json::loads;

        let saved = |version: i128, outcome: &str, keys: &str, genotype: &str| {
            loads(&format!(
                r#"{{"variant":"chr1:100 C>T","genotype":"{genotype}","clinical_assessment":{{"version":{version},"outcome":"{outcome}","witness":{keys}}}}}"#
            ))
            .unwrap()
        };
        for keys in [
            "[]",
            r#"["chr1:100 C>T"]"#,
            r#"["chr1:100 C>T", "1:100 C>T"]"#,
            r#"["chr1:100 C>T", "1:100 C>G"]"#,
            r#"["chr1:100 C>T", "chr2:200 A>G"]"#,
            r#"["chr1:100 C>T", "garbage"]"#,
            r#"["chr1:200 A>G", "chr1:300 A>G"]"#,
        ] {
            for outcome in ["unphased", "trans"] {
                assert_eq!(
                    interpretation(&saved(assessment_version(outcome), outcome, keys, "het")),
                    Some((UNCLEAR, Vec::new())),
                    "{outcome}: {keys}"
                );
            }
        }
        let keys = r#"["chr1:100 C>T", "chr1:200 A>G"]"#;
        for (outcome, current, meaning) in [("unphased", 6, UNPHASED), ("trans", 8, TWO)] {
            let pair = saved(current, outcome, keys, "het");
            assert_eq!(
                interpretation(&pair),
                Some((meaning, vec!["chr1:100 C>T", "chr1:200 A>G"]))
            );
            assert!(!saved_pair_needs_review(&pair));
            for version in 4..current {
                let old_pair = saved(version, outcome, keys, "het");
                assert_eq!(interpretation(&old_pair), Some((UNCLEAR, Vec::new())));
                assert!(saved_pair_needs_review(&old_pair));
            }
        }
        for (outcome, variant, meaning) in [
            ("hom", "chr1:100 C>T", TWO),
            ("hemi", "chrX:153750000 C>T", HEMI),
        ] {
            let dosage = |version: i128| {
                let row = format!(
                    r#"{{"variant":"{variant}","genotype":"{outcome}",
                    "clinical_assessment":{{"version":{version},"outcome":"{outcome}","witness":["{variant}"]}}}}"#
                );
                loads(&row).unwrap()
            };
            assert_eq!(interpretation(&dosage(4)), Some((UNCLEAR, Vec::new())));
            assert!(saved_dosage_needs_review(&dosage(4)));
            assert_eq!(interpretation(&dosage(5)), Some((meaning, vec![variant])));
            assert!(!saved_dosage_needs_review(&dosage(5)));
        }
        let old = loads(r#"{"variant":"chr1:100 C>T","pair":"possible two hits"}"#).unwrap();
        assert_eq!(interpretation(&old), Some((UNCLEAR, Vec::new())));
        let old_reason = loads(
            r#"{"variant":"chr1:100 C>T","reason":"two variants found, phase not determined"}"#,
        )
        .unwrap();
        assert_eq!(interpretation(&old_reason), Some((UNCLEAR, Vec::new())));
    }

    #[test]
    fn every_x_linked_gene_reads_a_verified_single_x_call_as_hemizygous() {
        let disease = Disease::default();
        let combined = CombinedAlleles::default();
        let ctx_for = |key: &VKey, dosage: u8, x_copies: f64| Context {
            source: SourceSites::Verified(BTreeMap::from([(key.clone(), dosage)])),
            copies: (Some(x_copies), None),
            par_x: Some(vec![(10_000, 2_781_479), (155_701_382, 156_030_895)]),
            evidence: Evidence {
                tracked: true,
                ..Evidence::default()
            },
            ..Context::default()
        };
        fn call<'a>(key: &'a VKey, gt: &'a str, ad: &'a str, disease: &'a Disease) -> Call<'a> {
            Call {
                key,
                gt,
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some(ad),
                    ..Quality::default()
                },
                disease,
                excluded: false,
                predicted: false,
                specific: false,
            }
        }
        // GLA and OTC (ACMG SF, Single) and DMD (carrier list, Single) in a
        // male: a verified ALT on the one measured X is hemizygous.
        for (gene, pos) in [
            ("GLA", 101_398_000),
            ("OTC", 38_400_000),
            ("DMD", 31_500_000),
        ] {
            let key = ("X".to_owned(), pos, "C".to_owned(), "T".to_owned());
            for (gt, dosage) in [("1", HAPLOID_ALT), ("1/1", 2)] {
                let calls = [call(&key, gt, "0,35", &disease)];
                let ctx = ctx_for(&key, dosage, 1.0);
                let result = evaluate(gene, &calls, &[], &ctx, Rule::Single, &combined);
                assert!(result.rows[0].report, "{gene} {gt}");
                assert_eq!(result.rows[0].genotype.word(), "hemi", "{gene} {gt}");
                assert_eq!(
                    result.rows[0].decision,
                    Some(Decision::Definitive(Witness::Hemi(label(&key)))),
                    "{gene} {gt}"
                );
            }
            // A heterozygous female stays heterozygous.
            let calls = [call(&key, "0/1", "17,18", &disease)];
            let result = evaluate(
                gene,
                &calls,
                &[],
                &ctx_for(&key, 1, 2.0),
                Rule::Single,
                &combined,
            );
            assert_eq!(result.rows[0].genotype.word(), "het", "{gene} female");
            // A 0/1 on one measured X is no hemizygous call.
            let result = evaluate(
                gene,
                &calls,
                &[],
                &ctx_for(&key, 1, 1.0),
                Rule::Single,
                &combined,
            );
            assert_ne!(result.rows[0].genotype.word(), "hemi", "{gene} one-X 0/1");
        }
        // A saved hemizygous witness decodes for any gene on X, and not
        // for a witness off X.
        let saved = |gene: &str, variant: &str| {
            pycompat::json::loads(&format!(
                r#"{{"gene":"{gene}","variant":"{variant}","genotype":"hemi","clinical_assessment":{{"version":5,"outcome":"hemi","witness":["{variant}"]}}}}"#
            ))
            .unwrap()
        };
        assert_eq!(
            interpretation(&saved("GLA", "chrX:101398000 C>T")),
            Some((HEMI, vec!["chrX:101398000 C>T"]))
        );
        assert_eq!(
            interpretation(&saved("GENE7", "chr7:1000 C>T")),
            Some((UNCLEAR, Vec::new()))
        );
    }

    #[test]
    fn abcd1_reports_hemizygous_alternate_calls_on_the_measured_single_x() {
        let key = ("X".to_owned(), 153_750_000, "C".to_owned(), "T".to_owned());
        let disease = Disease::default();
        let combined = CombinedAlleles::default();
        for (gt, source_dosage) in [
            ("1", HAPLOID_ALT),
            ("/1", HAPLOID_ALT),
            ("1/1", 2),
            ("1|1", 2),
            ("/1|1", 2),
        ] {
            let call = Call {
                key: &key,
                gt,
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some("0,35"),
                    ..Quality::default()
                },
                disease: &disease,
                excluded: false,
                predicted: false,
                specific: false,
            };
            let mut ctx = Context {
                source: SourceSites::Verified(BTreeMap::from([(key.clone(), source_dosage)])),
                copies: (Some(1.0), None),
                par_x: Some(vec![(10_000, 2_781_479), (155_701_382, 156_030_895)]),
                evidence: Evidence {
                    tracked: true,
                    ..Evidence::default()
                },
                ..Context::default()
            };
            let calls = [call];
            let result = evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined);
            assert!(result.rows[0].report, "{gt}");
            assert_eq!(result.rows[0].genotype.word(), "hemi");
            assert_eq!(
                result.rows[0].decision,
                Some(Decision::Definitive(Witness::Hemi(label(&key)))),
            );
            ctx.copies.0 = None;
            assert!(
                !evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined).rows[0].report
            );

            ctx.copies.0 = Some(1.0);
            ctx.source = SourceSites::Verified(BTreeMap::from([(key.clone(), 1)]));
            assert!(
                !evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined).rows[0].report
            );
        }
    }

    #[test]
    fn a_verified_homozygous_or_hemizygous_mnv_is_a_definitive_witness() {
        // A caller that emits multi-nucleotide substitutions writes one
        // equal-length record; it is as small a sequence allele as an SNV.
        let disease = Disease::default();
        let combined = CombinedAlleles::default();
        let check = |key: &VKey, gene: &str, rule: Rule, copies: Option<f64>| {
            let call = Call {
                key,
                gt: "1/1",
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some("0,35"),
                    ..Quality::default()
                },
                disease: &disease,
                excluded: false,
                predicted: false,
                specific: false,
            };
            let ctx = Context {
                source: SourceSites::Verified(BTreeMap::from([(key.clone(), 2)])),
                copies: (copies, None),
                par_x: Some(vec![(10_000, 2_781_479), (155_701_382, 156_030_895)]),
                evidence: Evidence {
                    tracked: true,
                    ..Evidence::default()
                },
                ..Context::default()
            };
            evaluate(gene, &[call], &[], &ctx, rule, &combined).rows[0]
                .decision
                .clone()
        };
        for (r, a) in [("CA", "TG"), ("GAA", "TTG")] {
            let key = ("1".to_owned(), 45_331_556, r.to_owned(), a.to_owned());
            assert_eq!(
                check(&key, "MUTYH", Rule::Recessive, Some(2.0)),
                Some(Decision::Definitive(Witness::Hom(label(&key)))),
                "{r}>{a}"
            );
            let key = ("X".to_owned(), 153_750_000, r.to_owned(), a.to_owned());
            assert_eq!(
                check(&key, "ABCD1", Rule::Hemizygous, Some(1.0)),
                Some(Decision::Definitive(Witness::Hemi(label(&key)))),
                "{r}>{a}"
            );
        }
        // A record that is no substitution of DNA bases stays out.
        for (r, a) in [("CA", "CA"), ("CN", "TG")] {
            let key = ("1".to_owned(), 45_331_556, r.to_owned(), a.to_owned());
            assert!(!small(&key), "{r}>{a}");
        }
    }

    #[test]
    fn a_supported_homozygous_call_counts_under_a_single_allele_rule_without_full_evidence() {
        // LDLR is reported on one P/LP allele. Missing copy-number evidence
        // leaves 1/1 against one copy over a deletion open, but either way
        // the allele is there.
        let key = ("19".to_owned(), 11_100_000, "C".to_owned(), "T".to_owned());
        let disease = Disease::default();
        let combined = CombinedAlleles::default();
        let call = Call {
            key: &key,
            gt: "1/1",
            quality: Quality {
                gq: Some(60),
                dp: Some(35),
                ad: Some("0,35"),
                ..Quality::default()
            },
            disease: &disease,
            excluded: false,
            predicted: false,
            specific: false,
        };
        let mut ctx = Context {
            source: SourceSites::Verified(BTreeMap::from([(key.clone(), 2)])),
            evidence: Evidence {
                tracked: true,
                ..Evidence::default()
            },
            ..Context::default()
        };
        ctx.evidence.gap(
            Scope::All,
            "AnnotSV",
            "annotsv/S.tsv",
            "expected output is missing",
        );
        let calls = [call];
        let row = &evaluate("LDLR", &calls, &[], &ctx, Rule::Single, &combined).rows[0];
        assert!(row.report);
        // Counted with the caller's genotype labelled, never as "hom".
        assert!(row.genotype == Genotype::HomAsCalled);
        assert_eq!(row.genotype.word(), HOM_AS_CALLED);
        assert_eq!(row.decision, Some(Decision::Unclear));
        assert!(
            row.evidence_notes.iter().any(|n| n == SINGLE_HOM_NOTE),
            "{:?}",
            row.evidence_notes
        );
        // A recessive gene still needs the evidence for two copies.
        let row = &evaluate("MUTYH", &calls, &[], &ctx, Rule::Recessive, &combined).rows[0];
        assert_eq!(row.genotype.word(), "unknown");
        // With complete evidence the call is a definitive homozygote.
        ctx.evidence = Evidence {
            tracked: true,
            ..Evidence::default()
        };
        let row = &evaluate("LDLR", &calls, &[], &ctx, Rule::Single, &combined).rows[0];
        assert_eq!(
            row.decision,
            Some(Decision::Definitive(Witness::Hom(label(&key))))
        );
        assert!(row.evidence_notes.is_empty());
    }

    #[test]
    fn composite_identity_detects_shared_components_at_both_start_positions() {
        let record = |start: &str, ref_: &str, alt: &str, info: &str| {
            ["chr1", start, ".", ref_, alt, ".", "PASS", info]
                .map(str::to_owned)
                .to_vec()
        };
        let first = record(
            "100",
            "ACT",
            "GCG",
            "PGP_JOINED_FROM=chr1:100:A:G|chr1:102:T:G",
        );
        let combined_key = ("1".into(), 100, "ACT".into(), "GCG".into());
        for (start, reference, alternate, info) in [
            (
                100,
                "ACTAA",
                "GCTAT",
                "PGP_JOINED_FROM=chr1:100:A:G|chr1:104:A:T",
            ),
            (
                102,
                "TAA",
                "GAT",
                "PGP_JOINED_FROM=chr1:102:T:G|chr1:104:A:T",
            ),
        ] {
            let second = record(&start.to_string(), reference, alternate, info);
            let other_key = ("1".into(), start, reference.into(), alternate.into());
            let combined = CombinedAlleles::from_hits(&[first.clone(), second]);
            assert!(combined.shares_sequence(&combined_key, &other_key));
            assert!(combined.shares_sequence(&other_key, &combined_key));
        }
    }

    #[test]
    fn only_sequence_alleles_can_be_an_unphased_witness() {
        let disease = Disease::default();
        for (alternate, reports) in [("<DEL>", false), ("TG", true)] {
            let keys = [
                ("1".into(), 100, "AC".into(), alternate.into()),
                ("1".into(), 200, "C".into(), "T".into()),
            ];
            let calls = keys
                .iter()
                .map(|key| Call {
                    key,
                    gt: "0/1",
                    quality: Quality {
                        gq: Some(60),
                        dp: Some(35),
                        ad: Some("17,18"),
                        ..Quality::default()
                    },
                    disease: &disease,
                    excluded: false,
                    specific: false,
                    predicted: false,
                })
                .collect::<Vec<_>>();
            let mut ctx =
                Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
            ctx.source = SourceSites::Verified(keys.iter().cloned().map(|k| (k, 1)).collect());
            let assessment = evaluate(
                "TEST",
                &calls,
                &[],
                &ctx,
                Rule::Recessive,
                &CombinedAlleles::default(),
            );
            for row in assessment.rows {
                assert_eq!(
                    matches!(row.decision, Some(Decision::Unphased(_))),
                    reports,
                    "{alternate}"
                );
            }
        }
    }

    #[test]
    fn the_gjb2_panel_name_shares_the_specific_dfnb1a_identity() {
        let disease = |name: &str| {
            Disease::of(
                "GJB2",
                &[Condition {
                    name: name.to_owned(),
                    ids: Vec::new(),
                }],
                |_| true,
            )
        };
        let panel = disease("Nonsyndromic hearing loss, recessive (DFNB1A)");
        assert!(panel.shares_name(&disease("Deafness, autosomal recessive 1A")));
        assert!(!panel.shares_name(&disease("Autosomal recessive GJB2-related disorders")));
    }

    #[test]
    fn same_copy_phase_does_not_enter_the_unphased_fallback() {
        let keys = [100, 200, 300].map(|pos| ("1".into(), pos, "C".into(), "T".into()));
        let disease = Disease::default();
        let calls: Vec<_> = keys
            .iter()
            .enumerate()
            .map(|(i, key)| Call {
                key,
                gt: "0/1",
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some("17,18"),
                    ..Quality::default()
                },
                disease: &disease,
                excluded: i == 1, // This call supplies phase only.
                specific: false,
                predicted: false,
            })
            .collect();
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let mut ctx = Context::production(assets);
        ctx.source = SourceSites::Verified(keys.iter().cloned().map(|k| (k, 1)).collect());
        let link = |a: usize, b: usize, phase| ReadPair {
            gene: "TEST".into(),
            a: keys[a].clone(),
            b: keys[b].clone(),
            link: phase,
        };
        let decide = |ctx: &Context| {
            evaluate(
                "TEST",
                &calls,
                &[],
                ctx,
                Rule::Recessive,
                &CombinedAlleles::default(),
            )
        };
        let separate = decide(&ctx);
        for i in [0, 2] {
            assert!(matches!(
                separate.rows[i].decision,
                Some(Decision::Unphased(_))
            ));
        }
        for phase in [
            vec![link(0, 2, PhaseLink::Cis)],
            vec![link(0, 1, PhaseLink::Trans), link(1, 2, PhaseLink::Trans)],
        ] {
            ctx.phase = phase;
            let same_copy = decide(&ctx);
            for i in [0, 2] {
                assert_eq!(same_copy.rows[i].decision, Some(Decision::Unclear));
                assert!(!same_copy.rows[i].report);
            }
        }
    }

    #[test]
    fn an_overlapping_representation_cannot_supply_a_trans_witness() {
        let whole = (
            "1".to_owned(),
            101,
            "GCCAT".to_owned(),
            "ACCATGGG".to_owned(),
        );
        let part = ("1".to_owned(), 105, "T".to_owned(), "TGGG".to_owned());
        let unrelated = ("1".to_owned(), 200, "C".to_owned(), "T".to_owned());
        let combined = CombinedAlleles::from_hits(&[vec![
            "chr1",
            "101",
            ".",
            "GCCAT",
            "ACCATGGG",
            ".",
            "PASS",
            "PGP_JOINED_FROM=chr1:101:G:A|chr1:105:T:TGGG",
            "GT:PS",
            "0|1:7",
        ]
        .into_iter()
        .map(str::to_owned)
        .collect()]);
        let disease = Disease {
            matched: BTreeSet::from(["mutyh associated polyposis".to_owned()]),
            mismatch: false,
        };
        let calls = [&whole, &part, &unrelated].map(|key| Call {
            key,
            gt: "0/1",
            quality: Quality {
                gq: Some(60),
                dp: Some(35),
                ad: Some("17,18"),
                ..Quality::default()
            },
            disease: &disease,
            excluded: false,
            specific: false,
            predicted: false,
        });
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let mut ctx = Context::production(assets);
        ctx.source = SourceSites::Verified(
            [&whole, &part, &unrelated]
                .into_iter()
                .map(|key| ((*key).clone(), 1))
                .collect(),
        );
        let trans = |key: &VKey| ReadPair {
            gene: "MUTYH".into(),
            a: whole.clone(),
            b: key.clone(),
            link: PhaseLink::Trans,
        };
        ctx.phase = vec![trans(&part)];
        let overlapping = evaluate("MUTYH", &calls[..2], &[], &ctx, Rule::Recessive, &combined);
        assert!(overlapping.rows.iter().all(|row| !row.report));
        ctx.phase.push(trans(&unrelated));
        let independent = evaluate("MUTYH", &calls, &[], &ctx, Rule::Recessive, &combined);
        for i in [0, 2] {
            let row = &independent.rows[i];
            assert!(row.report);
            assert_eq!(
                row.decision,
                Some(Decision::Definitive(Witness::Trans([
                    label(&whole),
                    label(&unrelated)
                ])))
            );
        }
    }

    #[test]
    fn an_unread_pair_keeps_read_backed_trans_pairs_in_other_genes() {
        let dir = crate::testutil::Dir::new("phase-unread-pair");
        let header = format!(
            "{PROVENANCE_COLUMN}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tGENE\tCIS_READS\tTRANS_READS\tPHASE\n"
        );
        let trans = "S\tchr1\t45330500\tC\tT\t45331500\tG\tA\tMUTYH\t0\t12\ttrans\n";
        let unread = "S\tchr13\t20189400\tA\tAT\t20189500\tG\tA\tGJB2\t.\t.\tunknown\n";
        let path = dir.put("phase.tsv", format!("{header}{trans}{unread}"));
        let mut ctx = Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
        ctx.load_phase(&path, "S", "phase.tsv").unwrap();
        let key: VKey = ("1".into(), 45_330_500, "C".into(), "T".into());
        assert!(
            ctx.evidence.complete(&key, true),
            "{:?}",
            ctx.evidence.notes(&key, true)
        );
        assert_eq!(ctx.phase.len(), 2);
        assert!(matches!(ctx.phase[0].link, PhaseLink::Trans));
        assert!(matches!(ctx.phase[1].link, PhaseLink::Uninformative));

        // One dot, a dot under a read verdict, or a non-number stays malformed.
        for bad in [
            "S\tchr13\t20189400\tA\tAT\t20189500\tG\tA\tGJB2\t.\t3\tunknown\n",
            "S\tchr13\t20189400\tA\tAT\t20189500\tG\tA\tGJB2\t.\t.\ttrans\n",
            "S\tchr13\t20189400\tA\tAT\t20189500\tG\tA\tGJB2\tx\t.\tunknown\n",
        ] {
            let path = dir.put("bad.tsv", format!("{header}{trans}{bad}"));
            let mut ctx =
                Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
            ctx.load_phase(&path, "S", "bad.tsv").unwrap();
            assert!(!ctx.evidence.complete(&key, true), "{bad}");
            assert_eq!(ctx.phase.len(), 1, "{bad}");
        }
    }

    #[test]
    fn cross_contig_par_pair_does_not_fail_phase_table_as_self_link() {
        let dir = crate::testutil::Dir::new("phase-cross-contig-par");
        let header = format!(
            "{PROVENANCE_COLUMN}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tDISTANCE\tGENE\tCIS_READS\tTRANS_READS\tPHASE\tPHASE_NOTE\n"
        );
        let trans = "S\tchr1\t45330500\tC\tT\t45331500\tG\tA\t1000\tMUTYH\t0\t12\ttrans\t12 of 12 reads or read pairs show the two variants on different copies\n";
        let par_cross_contig = "S\tchrX\t600000\tC\tT\t600000\tC\tT\t.\tSHOX\t0\t0\tunknown\tthe two variants are on different contigs\n";
        let path = dir.put("phase.tsv", format!("{header}{trans}{par_cross_contig}"));
        let mut ctx = Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
        ctx.load_phase(&path, "S", "phase.tsv").unwrap();
        let key: VKey = ("1".into(), 45_330_500, "C".into(), "T".into());
        assert!(
            ctx.evidence.complete(&key, true),
            "{:?}",
            ctx.evidence.notes(&key, true)
        );
        assert_eq!(ctx.phase.len(), 1);
        assert_eq!(ctx.phase[0].gene, "MUTYH");
        assert!(matches!(ctx.phase[0].link, PhaseLink::Trans));

        // True self-links stay rejected: read-backed counts, a non-zero
        // uninformative count, a same-contig note, or a numeric distance.
        for bad in [
            "S\tchrX\t600000\tC\tT\t600000\tC\tT\t0\tSHOX\t0\t12\ttrans\t12 of 12 reads or read pairs show the two variants on different copies\n",
            "S\tchrX\t600000\tC\tT\t600000\tC\tT\t.\tSHOX\t0\t12\ttrans\tthe two variants are on different contigs\n",
            "S\tchrX\t600000\tC\tT\t600000\tC\tT\t.\tSHOX\t1\t0\tunknown\tthe two variants are on different contigs\n",
            "S\tchrX\t600000\tC\tT\t600000\tC\tT\t0\tSHOX\t0\t0\tunknown\tno read or read pair covers both positions\n",
            "S\tchrX\t600000\tC\tT\t600000\tC\tT\t0\tSHOX\t0\t0\tunknown\tthe two variants are on different contigs\n",
        ] {
            let path = dir.put("bad.tsv", format!("{header}{trans}{bad}"));
            let mut ctx =
                Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
            ctx.load_phase(&path, "S", "bad.tsv").unwrap();
            assert!(!ctx.evidence.complete(&key, true), "{bad}");
            assert!(
                ctx.evidence
                    .notes(&key, true)
                    .iter()
                    .any(|note| note.contains("a phase row links an allele to itself")),
                "{bad}: {:?}",
                ctx.evidence.notes(&key, true)
            );
            assert_eq!(ctx.phase.len(), 1, "{bad}");
        }
    }

    /// The records of one VCF row, read the way the callers' files are.
    fn records_of(row: &str) -> Vec<Deletion> {
        let path = std::env::temp_dir().join(format!(
            "og-phase-gene-{}-{:?}.vcf",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::write(
            &path,
            format!(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{row}\tGT\t0/1\n"
            ),
        )
        .unwrap();
        let mut rows = super::super::text::EvidenceRows::default();
        let records =
            super::super::two_hits::read_sv_overlaps(&path.to_string_lossy(), false, &mut rows)
                .unwrap();
        std::fs::remove_file(path).unwrap();
        assert_eq!(rows.diagnostic(), None, "{row}");
        records
    }

    /// The outcome of a verified homozygous variant beside one VCF row.
    fn beside_row(gene: &str, at: (&str, i128), row: &str) -> Option<Decision> {
        let key = (at.0.to_owned(), at.1, "C".to_owned(), "T".to_owned());
        let disease = Disease::default();
        let calls = [Call {
            key: &key,
            gt: "1/1",
            quality: Quality {
                gq: Some(60),
                dp: Some(35),
                ad: Some("0,35"),
                ..Quality::default()
            },
            disease: &disease,
            excluded: false,
            predicted: false,
            specific: false,
        }];
        let ctx = Context {
            source: SourceSites::Verified(BTreeMap::from([(key.clone(), 2)])),
            evidence: Evidence {
                tracked: true,
                ..Evidence::default()
            },
            extra: records_of(row),
            ..Context::default()
        };
        let combined = CombinedAlleles::default();
        evaluate(gene, &calls, &[], &ctx, Rule::Recessive, &combined).rows[0]
            .decision
            .clone()
    }

    fn is_clear(decision: Option<&Decision>) -> bool {
        matches!(decision, Some(Decision::Definitive(Witness::Hom(_))))
    }

    // MUTYH is chr1:45329163-45340893 and TOE1 chr1:45339938-45345623, so
    // 45340000 and 45340500 are in both and 45345000 is in TOE1 only.
    const IN_BOTH: (&str, i128) = ("1", 45_340_000);

    fn check_shared_bases(row: impl Fn(i128) -> String) {
        let toe1_only = row(45_345_000);
        let decision = beside_row("MUTYH", IN_BOTH, &toe1_only);
        assert!(is_clear(decision.as_ref()), "{toe1_only}: {decision:?}");
        let unclear = Some(Decision::Unclear);
        assert_eq!(beside_row("TOE1", IN_BOTH, &toe1_only), unclear);
        let both = row(45_340_500);
        assert_eq!(beside_row("MUTYH", IN_BOTH, &both), unclear);
        assert_eq!(beside_row("TOE1", IN_BOTH, &both), unclear);
        // The broken position itself counts for every gene.
        assert_eq!(beside_row("MUTYH", IN_BOTH, &row(IN_BOTH.1)), unclear);
    }

    #[test]
    fn a_translocation_in_one_gene_leaves_the_gene_that_shares_its_bases_clear() {
        check_shared_bases(|pos| {
            format!("chr7\t8000000\t.\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=chr1;END={pos}")
        });
    }

    #[test]
    fn a_breakend_in_one_gene_leaves_the_gene_that_shares_its_bases_clear() {
        check_shared_bases(|pos| {
            format!(
                "chr7\t8000000\t.\tN\tN[chr1:{pos}[\t.\tPASS\tSVTYPE=BND;CHR2=chr1;POS2={pos};END=8000001"
            )
        });
        check_shared_bases(|pos| {
            format!("chr1\t{pos}\t.\tN\tN[chr7:8000000[\t.\tPASS\tSVTYPE=BND")
        });
    }

    #[test]
    fn a_break_in_one_gene_leaves_a_pair_in_trans_of_the_gene_that_shares_its_bases_clear() {
        // Two heterozygous MUTYH variants on different copies: the first in
        // MUTYH only, the second in the bases MUTYH shares with TOE1.
        let key = |pos| ("1".to_owned(), pos, "C".to_owned(), "T".to_owned());
        let keys = [key(45_331_000), key(IN_BOTH.1)];
        let disease = Disease {
            matched: BTreeSet::from(["mutyh-associated polyposis".to_owned()]),
            ..Disease::default()
        };
        let calls = keys.each_ref().map(|key| Call {
            key,
            gt: "0/1",
            quality: Quality {
                gq: Some(60),
                dp: Some(35),
                ad: Some("17,18"),
                ..Quality::default()
            },
            disease: &disease,
            excluded: false,
            predicted: false,
            specific: false,
        });
        let pair_beside = |row: &str| {
            let ctx = Context {
                source: SourceSites::Verified(keys.iter().map(|k| (k.clone(), 1)).collect()),
                phase: vec![ReadPair {
                    gene: "MUTYH".to_owned(),
                    a: keys[0].clone(),
                    b: keys[1].clone(),
                    link: PhaseLink::Trans,
                }],
                evidence: Evidence {
                    tracked: true,
                    ..Evidence::default()
                },
                extra: records_of(row),
                ..Context::default()
            };
            let combined = CombinedAlleles::default();
            evaluate("MUTYH", &calls, &[], &ctx, Rule::Recessive, &combined)
                .rows
                .into_iter()
                .map(|row| row.decision)
                .collect::<Vec<_>>()
        };
        let in_trans = Some(Decision::Definitive(Witness::Trans([
            label(&keys[0]),
            label(&keys[1]),
        ])));
        // A break in MUTYH takes the proof away: the pair is only possible.
        let unphased = Some(Decision::Unphased([label(&keys[0]), label(&keys[1])]));
        for row in [
            |pos| format!("chr7\t8000000\t.\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=chr1;END={pos}"),
            |pos| format!("chr7\t8000000\t.\tN\tN[chr1:{pos}[\t.\tPASS\tSVTYPE=BND"),
        ] {
            // In TOE1 only, then in MUTYH only, then in both.
            let toe1 = row(45_345_000);
            assert_eq!(
                pair_beside(&toe1),
                [in_trans.clone(), in_trans.clone()],
                "{toe1}"
            );
            for pos in [45_335_000, 45_340_500] {
                let mutyh = row(pos);
                assert_eq!(
                    pair_beside(&mutyh),
                    [unphased.clone(), unphased.clone()],
                    "{mutyh}"
                );
            }
        }
    }

    #[test]
    fn a_break_or_a_deletion_still_reaches_the_findings_it_reached() {
        let unclear = Some(Decision::Unclear);
        let atp7b = ("13", 52_000_000);
        for row in [
            "chr7\t8000000\t.\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=chr13;END=51950110",
            "chr7\t8000000\t.\tN\tN[chr13:51950110[\t.\tPASS\tSVTYPE=BND",
        ] {
            assert_eq!(beside_row("ATP7B", atp7b, row), unclear, "{row}");
            // Another chromosome's finding was clear before and is now.
            assert!(is_clear(beside_row("MUTYH", IN_BOTH, row).as_ref()));
        }
        // A deletion has no gene of its own: it counts where it lies.
        let deletion = "chr1\t45339950\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=45345100";
        assert_eq!(beside_row("MUTYH", IN_BOTH, deletion), unclear);
        assert_eq!(beside_row("TOE1", IN_BOTH, deletion), unclear);
        let beside = "chr1\t45341000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=45345100";
        assert!(is_clear(beside_row("TOE1", IN_BOTH, beside).as_ref()));
    }
}
