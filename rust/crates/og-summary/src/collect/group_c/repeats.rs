//! Step 09 (ExpansionHunter) and 9b (Stranger, the RFC1 and other motif
//! counts): every locus with its counts, how well each allele was sized,
//! Stranger's grade, the intermediate zone, the reduced-penetrance range,
//! and what the counts of CFTR's TG and poly-T tracts and UGT1A1's TA
//! repeat mean.

use super::super::model::State;
use super::util::{
    Obj, asset_rows, bin_rows, cells, count, get_default, s, strs, table, vcf_lines,
};
use super::{Ctx, Out};
use crate::repeat_holds;
use indexmap::IndexMap;
use pycompat::json::Value;

/// The five loci the report names first.
pub const EH_LOCI: [&str; 5] = ["HTT", "FMR1", "C9ORF72", "ATXN1", "DMPK"];
/// Fewer spanning reads than this: a low-confidence size.
const MIN_SPANNING: i128 = 2;
const MOTIF_KEYS: [&str; 7] = [
    "verdict",
    "note",
    "dominant_motif",
    "dominant_class",
    "dominant_share",
    "motif_shares",
    "repeat_reads",
];
/// The repeats STRchive leaves out, read when step 09 sized them.
const EXTRA_SETUP: &str = "STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>";
const LRP12_REVIEW_MIN: i128 = 50;
const LRP12_CITATION: &str = "Hobara et al., PMID 39013564, and Naruse et al., PMID 42788121";
const PRNP_CITATION: &str = "https://www.vallabhminikel.org/publications/goldman-vallabh-2022-genetic-counseling-for-prion-disease.pdf";
const ATXN10_CITATION: &str = "https://www.ncbi.nlm.nih.gov/books/NBK1175/";
const ZFHX3_CITATION: &str = "https://pubmed.ncbi.nlm.nih.gov/38035881/";
const AR_CITATION: &str = "https://www.ncbi.nlm.nih.gov/books/NBK1333/";
/// AR is on the X: ExpansionHunter sizes one copy for a male and two for a
/// female, so the reading of a 36-37 CAG allele follows the copy count.
const AR_ONE_COPY_NOTE: &str = "With one AR copy (as in a male), 36–37 CAG repeats are a reduced-penetrance allele for spinal and bulbar muscular atrophy (SBMA): it may or may not cause the disease; full penetrance starts at 38. A clinical test can confirm the size.";
const AR_TWO_COPIES_NOTE: &str = "With two AR copies (as in a female), 36–37 CAG repeats are a carried reduced-penetrance allele for spinal and bulbar muscular atrophy (SBMA). Females who carry an SBMA allele are usually not affected; a son who inherits it may or may not develop SBMA. A clinical test can confirm the size.";
const TBP_CITATION: &str = "https://www.ncbi.nlm.nih.gov/books/NBK1438/";
const TBP_NOTE: &str = "41–48 repeats have reduced penetrance for spinocerebellar ataxia type 17. The repeat result needs clinical context.";
/// TBP 41-46 beside a STUB1 variant. Magri et al. 2022 found one in 30 of 31
/// ill people with 41-46 repeats, Barbier et al. 2023 in about half of a group
/// with 40-49, and De Winter et al. 2025 describe an ill person without one:
/// the note names all three, so neither a STUB1 variant nor its absence reads
/// as the answer.
const TBP_STUB1_NOTE: &str = "41–48 repeats have reduced penetrance for spinocerebellar ataxia type 17: some people with such a count become ill and others never do. In one study of ill people with 41–46 repeats, nearly all also had a disease-causing variant in a second gene, STUB1. In another group, with 40–49 repeats, about half did. The disease has also been reported without a STUB1 variant, so not finding one does not rule it out. This repeat count alone cannot tell a person's own risk. A clinical test can confirm the size and read STUB1.";
const TBP_STUB1_CITATION: &str =
    "https://www.ncbi.nlm.nih.gov/books/NBK1438/; PMID 34906452, PMID 36422518 and PMID 39950762";
const ATN1_CITATION: &str = "https://www.ncbi.nlm.nih.gov/books/NBK1491/";
const PPP2R2B_CITATION: &str = "https://academic.oup.com/brain/article/140/1/27/2670174";
/// 29-39 is "of questionable significance" here, and no source gives it a
/// penetrance: it stays out of `assets/str_penetrance_ranges.tsv`.
const JPH3_CITATION: &str = "https://www.ncbi.nlm.nih.gov/books/NBK1529/";
/// FRA11B: the expansion breaks the parental chromosome, not the carrier's health.
const CBL_FRA11B_MIN: i128 = 101;
const CBL_CITATION: &str = "https://pubmed.ncbi.nlm.nih.gov/7603564/";
const CBL_NOTE: &str = "The CBL CGG repeat is the FRA11B fragile site. An expansion does not cause Jacobsen syndrome in the person who carries it. In a few families it has been linked to a new 11q deletion in a child, and the evidence is limited. Genetic counselling can discuss what it means for children.";

const TAF1_CITATION: &str = "https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/";
const TAF1_REFERENCE_NOTE: &str = "This reference repeat is outside the disease-associated TAF1 SVA insertion. Step 50 screens the insertion site if it was assessed. A nearby SVA call needs targeted clinical confirmation of the insertion.";
/// HTT 34-35: the catalog counts the CAG run before a fixed CAA
/// interruption, and nothing here checks that the sample has it.
const HTT_CAA_NOTE: &str = "the screen does not check the CAA interruption after the CAG run: when it is lost, a count of 34 or 35 can be 36 or 37 uninterrupted CAGs, in the reduced-penetrance range, so a sequence-aware clinical test settles it when symptoms or family history fit";
const CFTR_R117H: &str = "rs78655421";
const CFTR_SOURCE: &str = "Deignan et al. 2020, PMID 32404922";
const UGT1A1_SOURCE: &str = "Gammal et al. 2016, PMID 26417955";
const STRCHIVE_CITATION: &str = "https://strchive.org/critria/";
const LIMITED_LINK_NOTE: &str = "STRchive rates the evidence for this repeat-disease link as Limited: few reports support it. A count in this range is not an established diagnosis. A genetic counsellor can help interpret it.";
const PROVISIONAL_LINK_NOTE: &str = "STRchive lists this repeat-disease link as Provisional: proposed, but not yet evaluated. A count in this range is not an established diagnosis. A genetic counsellor can help interpret it.";
const HTTLPR_READING: &str = "not tested by any step. CPIC's 2023 SSRI guideline (Bousman et al. 2023, PMID 37032427) found that the data on SLC6A4 do not support its use in antidepressant prescribing, so a result would carry no recommendation.";

/// How well ExpansionHunter sized an allele, worst first; a locus takes
/// the worst of its alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Sizing {
    NoCall,
    FlankingOnly,
    InRepeat,
    LowConfidence,
    Sized,
    Unknown,
}

impl Sizing {
    pub fn word(self) -> &'static str {
        match self {
            Sizing::NoCall => "no_call",
            Sizing::FlankingOnly => "flanking_only",
            Sizing::InRepeat => "in_repeat",
            Sizing::LowConfidence => "low_confidence",
            Sizing::Sized => "sized",
            Sizing::Unknown => "unknown",
        }
    }

    fn of(w: &str) -> Option<Sizing> {
        [
            Sizing::NoCall,
            Sizing::FlankingOnly,
            Sizing::InRepeat,
            Sizing::LowConfidence,
            Sizing::Sized,
            Sizing::Unknown,
        ]
        .into_iter()
        .find(|z| z.word() == w)
    }

    /// Sized well enough to read a count.
    fn read(self) -> bool {
        matches!(self, Sizing::Sized | Sizing::Unknown)
    }
}

fn str_int(x: &str) -> Option<i128> {
    crate::int(x).ok()
}

/// The reads behind one allele: ExpansionHunter's ADSP, ADFL and ADIR.
struct Reads<'a> {
    spanning: &'a str,
    flanking: &'a str,
    in_repeat: &'a str,
}

impl Reads<'_> {
    /// No spanning and no flanking read, and at least one in-repeat read:
    /// the estimate rests on reads made only of repeat, so the allele is
    /// longer than a read, whatever SO says.
    fn in_repeat_only(&self) -> bool {
        let zero = |x: &str| str_int(x) == Some(0);
        zero(self.spanning) && zero(self.flanking) && str_int(self.in_repeat).is_some_and(|n| n > 0)
    }
}

/// Whether ExpansionHunter sized one allele from in-repeat reads alone
/// (`SO` INREPEAT, or in-repeat reads with no spanning or flanking read):
/// the allele is longer than a read, so its count rests on those reads.
/// When both alleles of a call are so sized, the in-repeat reads are shared
/// between them and neither count is the allele's own.
pub fn in_repeat_allele(so: &str, spanning: &str, flanking: &str, in_repeat: &str) -> bool {
    so == "INREPEAT"
        || Reads {
            spanning,
            flanking,
            in_repeat,
        }
        .in_repeat_only()
}

/// One allele's sizing from ExpansionHunter's SO, read counts and REPCI.
fn allele_sizing(
    so: &str,
    reads: &Reads<'_>,
    ci: &str,
    cn: &str,
    path_min: Option<i128>,
) -> Sizing {
    let Some(n) = str_int(cn) else {
        return Sizing::NoCall;
    };
    if reads.in_repeat_only() {
        return Sizing::InRepeat;
    }
    match so {
        "" | "." => return Sizing::Unknown,
        "FLANKING" => return Sizing::FlankingOnly,
        "INREPEAT" => return Sizing::InRepeat,
        _ => {}
    }
    let hi = if ci.is_empty() {
        None
    } else {
        str_int(ci.rsplit('-').next().unwrap_or(ci))
    };
    let few = str_int(reads.spanning).is_some_and(|a| a < MIN_SPANNING);
    let reaches = matches!((path_min, hi), (Some(m), Some(h)) if n < m && m <= h);
    if few || reaches {
        Sizing::LowConfidence
    } else {
        Sizing::Sized
    }
}

/// A per-allele FORMAT value as `n` parts; one value serves every allele.
fn split_n(x: &str, n: usize) -> Vec<String> {
    let parts: Vec<&str> = if x.is_empty() {
        Vec::new()
    } else {
        x.split('/').collect()
    };
    if parts.len() == n {
        parts.into_iter().map(str::to_owned).collect()
    } else if parts.len() == 1 {
        vec![parts[0].to_owned(); n]
    } else {
        vec![String::new(); n]
    }
}

/// `bin/str_intermediate_ranges.tsv` by locus.
fn ranges(c: &Ctx<'_>) -> Result<IndexMap<String, IndexMap<String, String>>, String> {
    let mut out = IndexMap::new();
    for r in bin_rows(&c.table("str_intermediate_ranges.tsv"))? {
        let k = r
            .get("locus")
            .cloned()
            .ok_or_else(|| super::util::key_error("locus"))?;
        out.insert(k, r);
    }
    Ok(out)
}

/// A range of reduced penetrance of `assets/str_penetrance_ranges.tsv`.
struct Penetrance {
    locus: String,
    min: i128,
    max: i128,
    label: String,
    citation: String,
}

/// `assets/str_penetrance_ranges.tsv`. An assets folder without it (a
/// staged copy of some tables) labels nothing; a table that is there but
/// cannot be read, has no row, or has a range whose min is above its max
/// makes the section unreadable.
fn penetrance(c: &Ctx<'_>) -> Result<Vec<Penetrance>, String> {
    const NAME: &str = "str_penetrance_ranges.tsv";
    let rows = match asset_rows(c.assets, NAME) {
        Ok(r) => r,
        Err(e) if e.starts_with(&format!("{NAME} is not in ")) => return Ok(Vec::new()),
        Err(e) => return Err(e),
    };
    let cell = |r: &pycompat::csv::DictRow, k: &str| -> Result<String, String> {
        r.get(k)
            .flatten()
            .map(str::to_owned)
            .ok_or_else(|| super::util::key_error(k))
    };
    let num = |r: &pycompat::csv::DictRow, k: &str| -> Result<i128, String> {
        crate::int(&cell(r, k)?).map_err(|e| super::super::sections::py_error("ValueError", &e))
    };
    // A table with no row (a header alone, whatever its columns) labels
    // nothing, so it is as broken as one with a bad row.
    if rows.is_empty() {
        return Err(super::super::sections::py_error(
            "ValueError",
            &format!("{NAME} has no range"),
        ));
    }
    rows.iter()
        .map(|r| {
            let p = Penetrance {
                locus: cell(r, "locus")?,
                min: num(r, "min")?,
                max: num(r, "max")?,
                label: cell(r, "label")?,
                citation: cell(r, "citation")?,
            };
            if p.min > p.max {
                return Err(super::super::sections::py_error(
                    "ValueError",
                    &format!("{NAME}: {} has min {} above max {}", p.locus, p.min, p.max),
                ));
            }
            Ok(p)
        })
        .collect()
}

fn mtime(p: &str) -> Result<f64, String> {
    pycompat::mtime::mtime(p).map_err(|e| super::util::os_note(&crate::os_error(&e, p)))
}

/// The motif table `name` unless it is older than Stranger's file.
fn motif_table(c: &Ctx<'_>, name: &str, after: &str) -> Result<Option<super::util::Table>, String> {
    let Some(p) = c.find1(format!("expansion_hunter/{}_{name}", c.s())) else {
        return Ok(None);
    };
    if mtime(&p.path)? < mtime(after)? {
        return Ok(None);
    }
    table(&p.path, false).map(Some)
}

fn motif_row(r: &pycompat::csv::DictRow) -> Value {
    MOTIF_KEYS
        .iter()
        .fold(Obj::new(), |o, k| o.set(k, get_default(r, k, ".")))
        .val()
}

/// The entries of the catalog step 09 ran on, from the copy beside its
/// VCF; none for the catalog inside the image, which step 09 does not copy.
fn eh_catalog(c: &Ctx<'_>) -> Vec<Value> {
    c.find1(format!("expansion_hunter/{}_eh_catalog.json", c.s()))
        .map_or_else(Vec::new, |p| catalog_entries(std::path::Path::new(&p.path)))
}

/// The entries of an ExpansionHunter catalog file; none when it is
/// missing or is not a JSON list.
pub fn catalog_entries(path: &std::path::Path) -> Vec<Value> {
    let Ok(text) = std::fs::read(path).map(String::from_utf8) else {
        return Vec::new();
    };
    match text.map(|t| pycompat::json::loads(&t)) {
        Ok(Ok(Value::Array(cat))) => cat,
        _ => Vec::new(),
    }
}

/// `{locus: reason}` of the loci the catalog step 09 ran on gives no
/// thresholds (its NoThresholds field).
fn not_graded(cat: &[Value]) -> IndexMap<String, String> {
    let mut out = IndexMap::new();
    for e in cat {
        let Value::Object(m) = e else { continue };
        let (Some(id), Some(why)) = (m.get("LocusId"), m.get("NoThresholds")) else {
            continue;
        };
        if pycompat::value::truthy(id)
            && pycompat::value::truthy(why)
            && let (Value::Str(id), Ok(why)) = (id, pycompat::value::py_str(why))
        {
            out.insert(id.clone(), why);
        }
    }
    out
}

/// `{locus: note}` of the graded loci whose disease link STRchive rates
/// only Limited or Provisional (the `Evidence` field `og str catalog`
/// keeps on them). Stranger grades them like any other locus.
fn weak_links(cat: &[Value]) -> IndexMap<String, &'static str> {
    let mut out = IndexMap::new();
    for e in cat {
        let Value::Object(m) = e else { continue };
        let (Some(Value::Str(id)), Some(Value::Array(tiers))) =
            (m.get("LocusId"), m.get("Evidence"))
        else {
            continue;
        };
        if m.contains_key("NoThresholds") || tiers.is_empty() {
            continue;
        }
        let note = |t: &Value| match t {
            Value::Str(t) if t == "Limited" => Some(LIMITED_LINK_NOTE),
            Value::Str(t) if t == "Provisional" => Some(PROVISIONAL_LINK_NOTE),
            _ => None,
        };
        if let Some(notes) = tiers.iter().map(note).collect::<Option<Vec<_>>>() {
            // Limited is the firmer of the two: name it when both are given.
            let n = if notes.contains(&LIMITED_LINK_NOTE) {
                LIMITED_LINK_NOTE
            } else {
                PROVISIONAL_LINK_NOTE
            };
            out.insert(id.clone(), n);
        }
    }
    out
}

/// The loci that ExpansionHunter sizes past the fragment length only as a
/// `RareRepeat` with off-target regions, as its bundled catalog has them.
const RARE_REPEAT_LOCI: [&str; 2] = ["FMR1", "C9ORF72"];
/// The note of a record on a catalog that sizes its locus only up to the
/// sequencing fragment, when an allele was not sized from reads that span it.
/// ExpansionHunter can pick the other reads although a few span the allele,
/// so only a count of 0 (`spanning`, ADSP) says that none did. The pipeline
/// measures no fragment length, so it cannot tell whether an estimate sits at
/// the cap: the note says what cannot be excluded, never that the estimate is
/// a lower bound.
fn fragment_limit_note(sizing: &[Sizing], spanning: &[String]) -> Option<String> {
    let capped: Vec<&String> = sizing
        .iter()
        .zip(spanning)
        .filter(|(z, _)| matches!(z, Sizing::InRepeat | Sizing::FlankingOnly))
        .map(|(_, reads)| reads)
        .collect();
    if capped.is_empty() {
        return None;
    }
    let why = if capped.iter().all(|reads| str_int(reads) == Some(0)) {
        "No read spanned this allele"
    } else {
        "ExpansionHunter did not size this allele from reads that span it"
    };
    Some(format!(
        "The repeat catalog step 09 used has no off-target regions for this locus, so ExpansionHunter cannot size an expansion longer than the sequencing fragment. {why}, so a larger expansion cannot be excluded. Rebuild the catalog with setup.sh --strchive-data and re-run steps 09 and 9b, or confirm with a clinical test."
    ))
}
const FRAGMENT_LIMIT_CITATION: &str =
    "https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md";

/// Of FMR1 and C9ORF72, those the catalog step 09 ran on lists as a plain
/// repeat or without off-target regions (STRchive catalogs that older
/// versions of og str catalog wrote, or an EH_CATALOG of the user's):
/// ExpansionHunter sizes them only up to the sequencing fragment.
pub fn fragment_limited(cat: &[Value]) -> Vec<String> {
    let mut out = Vec::new();
    for e in cat {
        let Value::Object(m) = e else { continue };
        let Some(Value::Str(id)) = m.get("LocusId") else {
            continue;
        };
        if !RARE_REPEAT_LOCI.contains(&id.as_str()) {
            continue;
        }
        let rare = m.get("VariantType") == Some(&Value::Str("RareRepeat".to_owned()))
            && matches!(m.get("OfftargetRegions"), Some(Value::Array(a)) if !a.is_empty());
        if !rare {
            out.push(id.clone());
        }
    }
    out
}

/// Clinical interpretation of measured counts where a Stranger size bin is
/// misleading. Both catalogs reach this policy through the same FORMAT fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ClinicalBand {
    status: &'static str,
    note: &'static str,
    citation: &'static str,
}

/// Hatano et al. 2025: 19–20 CAG repeats are an intermediate zone in which
/// SCA6 can manifest, and the other allele's length matters.
const SCA6_CITATION: &str = "https://doi.org/10.1212/NXG.0000000000200245";

fn clinical_band(locus: &str, n: i128) -> Option<ClinicalBand> {
    let (status, note, citation) = match locus {
        "LRP12" if (46..LRP12_REVIEW_MIN).contains(&n) => (
            "uncertain",
            "The significance of 46–49 LRP12 CGG repeats is uncertain. Confirm the repeat size if clinically relevant.",
            LRP12_CITATION,
        ),
        "LRP12" if n >= LRP12_REVIEW_MIN => (
            "uncertain",
            "The repeat count or its interval does not resolve a clinical size range. Confirm with a clinical test.",
            LRP12_CITATION,
        ),
        "ATXN1" if (36..=38).contains(&n) => (
            "intermediate",
            "36–38 repeats are normal if CAT interruptions are present. Without CAT interruptions they are a mutable normal allele that can expand when passed on. This screen does not determine the CAT pattern.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1184/",
        ),
        "ATXN1" if (39..=44).contains(&n) => (
            "uncertain",
            "CAT interruptions can change the meaning of 39–44 repeats. This screen does not determine their pattern.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1184/",
        ),
        "PHOX2B" if (21..=23).contains(&n) => (
            "uncertain",
            "The clinical significance of 21–23 polyalanine repeats is uncertain.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1427/",
        ),
        "PHOX2B" if (24..=25).contains(&n) => (
            "review",
            "24–25 polyalanine repeats are associated with congenital central hypoventilation syndrome, which can present later or with milder symptoms. Confirm with a clinical test.",
            "https://doi.org/10.1186/s13023-020-01460-2",
        ),
        "PABPN1" if n == 11 => (
            "review",
            "An 11-repeat GCN allele can be associated with oculopharyngeal muscular dystrophy. Clinical effects depend on the genotype and can be mild or late-onset.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1126/",
        ),
        "FMR1" if (45..=54).contains(&n) => (
            "intermediate",
            "45–54 CGG repeats are in the intermediate range. Transmission can change repeat length.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "FMR1" if (55..=200).contains(&n) => (
            "review",
            "55–200 CGG repeats are in the premutation size range. Confirm the repeat size and methylation if the result matters clinically.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "FMR1" if n > 200 => (
            "review",
            "More than 200 CGG repeats is in the full-mutation size range. This screen does not measure methylation or exclude mosaicism.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "C9ORF72" if (20..=60).contains(&n) => (
            "uncertain",
            "Smaller C9ORF72 expansions have uncertain clinical significance. Available studies disagree on the meaning of intermediate sizes. Clinical testing can confirm the size.",
            "https://doi.org/10.1002/acn3.51895",
        ),
        "C9ORF72" if n >= 61 => (
            "review",
            "The size estimate is in a range reported with C9ORF72-related ALS and frontotemporal dementia. A clinical assay can confirm the result. A repeat count cannot predict who will develop symptoms.",
            "https://www.ncbi.nlm.nih.gov/books/NBK268647/",
        ),
        "ATXN2" if (33..=34).contains(&n) => (
            "review",
            "33–34 repeats have reduced penetrance for spinocerebellar ataxia type 2. A clinical test can confirm the size and repeat sequence.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1275/",
        ),
        "ATXN7" if (28..=33).contains(&n) => (
            "intermediate",
            "28–33 repeats are mutable normal. They have not been associated with spinocerebellar ataxia type 7, but they can expand into the disease range when passed to a child.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1256/",
        ),
        "ATXN3" if (45..=59).contains(&n) => (
            "review",
            "45–59 repeats are an intermediate range with reduced penetrance for spinocerebellar ataxia type 3. Not every allele in this range causes disease. A clinical test can confirm the size.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1196/",
        ),
        "ATXN10" if (280..=799).contains(&n) => (
            "review",
            "By this estimate the allele is in the range of 280–850 ATTCT repeats, where reduced penetrance for spinocerebellar ataxia type 10 is reported. A short-read size of an allele this long is at best a lower bound, and ATCCT or ATTCC interruptions, which change the risk, are not assessed. A clinical test can confirm the size and the repeat sequence.",
            ATXN10_CITATION,
        ),
        "ATXN7" if (34..=36).contains(&n) => (
            "review",
            "34–36 repeats have reduced penetrance for spinocerebellar ataxia type 7. Clinical testing can confirm the size.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1256/",
        ),
        "CACNA1A" if n == 19 => (
            "review",
            "Sources differ on 19 CAG repeats for spinocerebellar ataxia type 6: some count them as disease-causing, others as an allele of variable effect. A second allele of 19–20 likely increases the risk. A clinical test can confirm the size.",
            SCA6_CITATION,
        ),
        "CACNA1A" if n == 20 => (
            "review",
            "20 CAG repeats have been reported in people with spinocerebellar ataxia type 6, and some sources count 20 as disease-causing, though the catalog's disease range starts at 21. A second allele of 19–20 likely increases the risk. A clinical test can confirm the size.",
            SCA6_CITATION,
        ),
        "TBP" if (41..=48).contains(&n) => ("review", TBP_NOTE, TBP_CITATION),
        "ATN1" if (36..=47).contains(&n) => (
            "review",
            "36–47 CAG repeats have reduced penetrance for dentatorubral-pallidoluysian atrophy (DRPLA) and are usually linked to a milder course. They can expand when passed on. A clinical test can confirm the size.",
            ATN1_CITATION,
        ),
        "PPP2R2B" if (43..=50).contains(&n) => (
            "review",
            "43–50 CAG repeats have been reported in people with spinocerebellar ataxia type 12, with reduced penetrance. There is no agreed diagnostic cutoff. A clinical test can confirm the size.",
            PPP2R2B_CITATION,
        ),
        "FGF14" if (200..=249).contains(&n) => (
            "uncertain",
            "GAA tracts of 200–249 repeats are reported in some people with late-onset ataxia (SCA27B). The evidence is still emerging and depends on repeat purity, which this screen does not establish. A clinical assay can confirm the size and purity.",
            "https://www.ncbi.nlm.nih.gov/books/NBK599589/",
        ),
        "FGF14" if (250..=300).contains(&n) => (
            "review",
            "Pure GAA tracts of 250–300 repeats have reduced penetrance for SCA27B. This screen does not establish repeat purity or exact length. A clinical assay can confirm both.",
            "https://www.ncbi.nlm.nih.gov/books/NBK599589/",
        ),
        "FGF14" if n > 300 => (
            "review",
            "Pure GAA tracts above 300 repeats are associated with SCA27B. This screen does not establish repeat purity or exact length. A clinical assay can confirm both.",
            "https://www.ncbi.nlm.nih.gov/books/NBK599589/",
        ),
        "PRNP" if (5..=8).contains(&n) => (
            "uncertain",
            "The reference has four octapeptide units in this tract, excluding the adjacent nonapeptide. Five to eight units would mean one to four additional octapeptides, of uncertain clinical significance. Targeted PRNP testing can confirm the sequence and number of inserted repeats.",
            PRNP_CITATION,
        ),
        "PRNP" if n >= 9 => (
            "uncertain",
            "The estimate suggests five or more additional octapeptides relative to the four-unit reference tract, but the evidence does not resolve the insertion. Confirm the repeat sequence and size with a clinical PRNP test.",
            PRNP_CITATION,
        ),
        "AR" if (36..=37).contains(&n) => ("review", AR_ONE_COPY_NOTE, AR_CITATION),
        "ZFHX3" if (27..=41).contains(&n) => (
            "intermediate",
            "The estimate is in the catalog's intermediate ZFHX3 size band. The clinical significance depends on the repeat sequence and clinical context.",
            ZFHX3_CITATION,
        ),
        "ZFHX3" if n >= 42 => (
            "review",
            "Short-read estimates of 42 or more GGC repeats have been reported in people with SCA4. Clinical testing can confirm the repeat length and check for interruptions. The estimate alone cannot predict whether symptoms will develop.",
            ZFHX3_CITATION,
        ),
        "JPH3" if (29..=39).contains(&n) => (
            "uncertain",
            "The meaning of 29–39 JPH3 repeats is not known. Huntington disease-like 2 has been reported from 40 repeats, and not in a person with fewer. Such a count might grow when it is passed on, or might cause the disease in some people: neither is settled. A clinical test can confirm the size.",
            JPH3_CITATION,
        ),
        "CBL" if n >= CBL_FRA11B_MIN => ("review", CBL_NOTE, CBL_CITATION),
        _ => return None,
    };
    Some(ClinicalBand {
        status,
        note,
        citation,
    })
}

/// A lower bound at or above this range supports clinical confirmation,
/// even if another allele falls in a less conclusive range.
fn higher_range(locus: &str, lower: i128) -> Option<ClinicalBand> {
    let (boundary, note, citation) = match locus {
        "LRP12" => (
            LRP12_REVIEW_MIN,
            "This reaches the range reported in people with LRP12-related neuromuscular disease. A clinical laboratory can confirm the expansion. Diagnosis also depends on clinical findings.",
            LRP12_CITATION,
        ),
        "ATXN1" => (
            45,
            "This is above the 39–44 range. A clinical test can confirm the expansion and check for CAT interruptions.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1184/",
        ),
        "PHOX2B" => (
            26,
            "This falls in a disease-associated size range and warrants clinical confirmation.",
            "https://doi.org/10.1186/s13023-020-01460-2",
        ),
        "PABPN1" => (
            12,
            "This falls in a disease-associated size range and warrants clinical confirmation.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1126/",
        ),
        "FMR1" => (
            201,
            "This is in the FMR1 full-mutation size range. A clinical test can confirm repeat size, sequence interruptions, methylation and mosaicism.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "C9ORF72" => (
            61,
            "This falls in a size range associated with C9ORF72-related ALS and frontotemporal dementia. There is no validated diagnostic cutoff. Confirm the expansion with a clinical assay.",
            "https://doi.org/10.1002/acn3.51895",
        ),
        "ATXN2" => (
            35,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 2. Confirm the size and repeat sequence clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1275/",
        ),
        // GeneReviews' table of variants: 12-44 normal, 45-59 intermediate,
        // 60-86 full penetrance. The chapter's text says "~60": the smallest
        // full-penetrance allele is not well defined.
        "ATXN3" => (
            60,
            "This is in the full-penetrance size range for spinocerebellar ataxia type 3 (Machado-Joseph disease) and needs a clinical test to confirm it.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1196/",
        ),
        // GeneReviews' ranges overlap: 800 and more is the disease range, and
        // reduced penetrance is reported up to 850.
        "ATXN10" => (
            800,
            "This is in the range of 800 or more ATTCT repeats, which is associated with spinocerebellar ataxia type 10. Reduced penetrance is reported up to 850 repeats. ATCCT or ATTCC interruptions, which change the risk, are not assessed. Confirm the size and the repeat sequence with a clinical test.",
            ATXN10_CITATION,
        ),
        "ATXN7" => (
            37,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 7. Confirm the repeat size clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1256/",
        ),
        "CACNA1A" => (
            21,
            "This is in the size range associated with spinocerebellar ataxia type 6. Confirm the repeat size clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1140/",
        ),
        "TBP" => (
            49,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 17. Confirm the repeat size clinically.",
            TBP_CITATION,
        ),
        "AR" => (
            38,
            "This is above the 36–37 range of reduced penetrance for spinal and bulbar muscular atrophy (SBMA). Confirm the repeat size clinically.",
            AR_CITATION,
        ),
        "ATN1" => (
            48,
            "This is in the range of 48 or more CAG repeats, where DRPLA is reported as fully penetrant. Confirm the repeat size clinically.",
            ATN1_CITATION,
        ),
        "PPP2R2B" => (
            51,
            "This is in the range of 51 or more CAG repeats reported in people with spinocerebellar ataxia type 12. Confirm the repeat size clinically.",
            PPP2R2B_CITATION,
        ),
        "PRNP" => (
            9,
            "This is at least five additional octapeptides relative to the four-unit reference tract, excluding the adjacent nonapeptide. Insertions of this size are associated with inherited prion disease. Confirm the repeat sequence and size with a clinical PRNP test.",
            PRNP_CITATION,
        ),
        "ZFHX3" => (
            46,
            "Short-read estimates in this range have been reported in people with SCA4. Confirm the repeat length and check for interruptions with a clinical test. The estimate alone cannot predict whether symptoms will develop.",
            ZFHX3_CITATION,
        ),
        "JPH3" => (
            40,
            "This is in the range of 40 or more repeats, which is associated with Huntington disease-like 2. Confirm the repeat size with a clinical test.",
            JPH3_CITATION,
        ),
        _ => return None,
    };
    (lower >= boundary).then_some(ClinicalBand {
        status: "action",
        note,
        citation,
    })
}

const PABPN1_SINGLE_GCN11_NOTE: &str = "One allele has 11 GCN repeats and the other is in the normal range. One (GCN)11 allele is carried by about 2% of people, causes autosomal recessive oculopharyngeal muscular dystrophy on both copies, and can modify severity beside a (GCN)12–18 allele. A 10/11 genotype has been reported in some affected people; confirm with clinical testing.";

/// A sized (GCN)11 allele beside a sized allele whose whole interval is at
/// most 10 repeats. Stays in `review` with qualified wording: GeneReviews
/// NBK1126 (Table 3; Richard et al. 2017) lists affected 10/11 heterozygotes
/// alongside the polymorphic, recessive, and modifier roles (Brais et al. 1998,
/// doi:10.1038/ng0298-164).
fn pabpn1_single_gcn11(
    alleles: &[&str],
    intervals: &[String],
    sizing: &[Sizing],
    passed: bool,
    allele_status: &[&str],
) -> bool {
    if !passed || alleles.len() != 2 || intervals.len() != 2 || sizing.len() != 2 {
        return false;
    }
    let normal = |i: usize| {
        sizing[i] == Sizing::Sized
            && str_int(alleles[i]).is_some_and(|n| n <= 10)
            && intervals[i]
                .split_once('-')
                .and_then(|(_, hi)| str_int(hi))
                .is_some_and(|hi| hi <= 10)
    };
    match (alleles[0], alleles[1]) {
        ("11", _) => allele_status.first() == Some(&"review") && normal(1),
        (_, "11") => allele_status.get(1) == Some(&"review") && normal(0),
        _ => false,
    }
}

fn apply_clinical_policy(
    locus: &str,
    alleles: &[&str],
    intervals: &[String],
    sizing: &[Sizing],
    passed: bool,
    item: &mut Obj,
) -> Option<&'static str> {
    let mut most_severe = None::<ClinicalBand>;
    let mut allele_status = Vec::new();
    let mut notes = Vec::new();
    let mut higher_notes = Vec::new();
    let mut higher_citation = None;
    let mut may_act = false;
    for ((allele, interval), size) in alleles.iter().zip(intervals).zip(sizing) {
        let limits = interval.split_once('-').and_then(|(lo, hi)| {
            let (lo, hi) = (str_int(lo)?, str_int(hi)?);
            (lo <= hi).then_some((lo, hi))
        });
        let Some(n) = str_int(allele) else {
            allele_status.push("unresolved");
            continue;
        };
        may_act |= higher_range(locus, limits.map_or(n, |(_, hi)| hi.max(n))).is_some();
        if passed
            && matches!(size, Sizing::Sized | Sizing::InRepeat)
            && let Some((lo, hi)) = limits
            && lo <= n
            && n <= hi
            && let Some(higher) = higher_range(locus, lo)
        {
            let measure = if *size == Sizing::InRepeat {
                format!("In-repeat reads support at least {lo} repeats.")
            } else {
                format!("A sized allele has {n} repeats (estimated interval {lo}–{hi}).")
            };
            let note = format!("{measure} {}", higher.note);
            if !higher_notes.contains(&note) {
                higher_notes.push(note);
            }
            higher_citation = Some(higher.citation);
            allele_status.push(higher.status);
            continue;
        }
        let only_uncertain = "The repeat count or its interval does not resolve a clinical size range. Confirm with a clinical test.";
        let band_at_estimate_or_bounds = clinical_band(locus, n).or_else(|| {
            limits.and_then(|(lo, hi)| clinical_band(locus, lo).or(clinical_band(locus, hi)))
        });
        let Some(mut band) = band_at_estimate_or_bounds.or_else(|| {
            higher_range(locus, n)
                .or_else(|| limits.and_then(|(_, hi)| higher_range(locus, hi)))
                .map(|higher| ClinicalBand {
                    status: "uncertain",
                    note: only_uncertain,
                    citation: higher.citation,
                })
        }) else {
            allele_status.push("unclassified");
            continue;
        };
        if !passed
            || *size != Sizing::Sized
            || !limits.is_some_and(|(lo, hi)| {
                lo <= n
                    && n <= hi
                    && clinical_band(locus, lo) == Some(band)
                    && clinical_band(locus, hi) == Some(band)
            })
        {
            band.status = "uncertain";
            band.note = match locus {
                "CBL" => {
                    "The short-read estimate does not resolve the size of this CBL CGG repeat, the FRA11B fragile site. An expansion does not cause Jacobsen syndrome in the person who carries it. In a few families it has been linked to a new 11q deletion in a child, and the evidence is limited. A clinical test can confirm the size."
                }
                "FGF14" => {
                    "The short-read estimate does not resolve a clinical size range. Confirm both repeat size and GAA purity with a clinical assay before interpreting this FGF14 result."
                }
                "C9ORF72" => {
                    "The repeat estimate does not resolve a size range. Smaller C9ORF72 expansions have uncertain clinical significance, and there is no validated diagnostic cutoff. Confirm with a clinical assay."
                }
                "PRNP" => {
                    "The evidence cannot resolve how many octapeptides are present relative to the four-unit reference tract. Targeted PRNP testing can confirm the repeat sequence and size."
                }
                "ATXN10" => {
                    "Short reads give only a lower bound for an allele this long: it may be in or above the range of 280–850 ATTCT repeats, where reduced penetrance for spinocerebellar ataxia type 10 is reported. ATCCT or ATTCC interruptions, which change the risk, are not assessed. A clinical test can confirm the size and the repeat sequence."
                }
                "ZFHX3" if n >= 42 || limits.is_some_and(|(_, hi)| hi >= 42) => {
                    "This estimate overlaps sizes reported in people with SCA4. Short reads do not resolve the size range or interruption pattern here. Confirm the result with clinical testing."
                }
                _ => only_uncertain,
            };
        }
        if locus == "AR" && alleles.len() == 2 && band.note == AR_ONE_COPY_NOTE {
            band.note = AR_TWO_COPIES_NOTE;
        }
        // One band, 41-48: a count of 46 whose interval reaches 48 is still
        // in it. Only the note depends on the count.
        if locus == "TBP" && (41..=46).contains(&n) && band.note == TBP_NOTE {
            band.note = TBP_STUB1_NOTE;
            band.citation = TBP_STUB1_CITATION;
        }
        allele_status.push(band.status);
        if !notes.contains(&band.note) {
            notes.push(band.note);
        }
        let rank = |s| match s {
            "review" => 3,
            "uncertain" => 2,
            _ => 1,
        };
        if most_severe.is_none_or(|previous| rank(band.status) > rank(previous.status)) {
            most_severe = Some(band);
        }
    }
    let citation = higher_citation.or_else(|| most_severe.map(|band| band.citation))?;
    if locus == "PABPN1"
        && higher_notes.is_empty()
        && pabpn1_single_gcn11(alleles, intervals, sizing, passed, &allele_status)
    {
        item.put("clinical_status", s("review"));
        item.put("clinical_allele_status", s(&allele_status.join("/")));
        item.put("clinical_note", s(PABPN1_SINGLE_GCN11_NOTE));
        item.put("clinical_citation", s(citation));
        return Some("review");
    }
    if locus == "PABPN1"
        && alleles == ["11", "11"]
        && most_severe.is_some_and(|band| band.status == "review")
    {
        notes.push("An 11/11 result is biallelic and merits clinical confirmation.");
    }
    notes.extend(higher_notes.iter().map(String::as_str));
    let status = if higher_notes.is_empty() {
        most_severe?.status
    } else {
        "action"
    };
    // The live page closes such a result with the act results, whatever grade
    // it shows and whatever Stranger's status says.
    if may_act {
        item.put("clinical_may_act", Value::Bool(true));
    }
    item.put("clinical_status", s(status));
    item.put("clinical_allele_status", s(&allele_status.join("/")));
    item.put("clinical_note", s(&notes.join(" ")));
    item.put("clinical_citation", s(citation));
    Some(status)
}

/// Older STRchive catalogs and their existing VCFs may still grade these
/// entries. The source ID identifies the association, independently of the
/// display name in the catalog.
fn withheld_strchive_grade(source_id: &str) -> Option<&'static str> {
    Some(match source_id {
        "DMD_DMD" => "STRchive evidence for this repeat is refuted.",
        "FRA12A_DIP2B" | "ALS_NIPA1" => "STRchive evidence for this repeat is disputed.",
        "aFTLD-U_GOLGA8A" => "STRchive describes this repeat as a risk association.",
        _ => return None,
    })
}

/// The units of a repeat tract that ExpansionHunter's bundled GRCh38 catalog
/// leaves out of its count, while the thresholds count them. The record's
/// unit and its count on the reference say which catalog sized it.
/// PABPN1 is (GCG)6(GCA)3GCG and only the GCG run is counted; ATXN3 starts
/// CAG CAG CAA (interruptions at units 3, 4 and 6: PMID 41155132), read on
/// the other strand. The bundled spans of TBP, ATN1 and ATXN1 hold the same
/// units as STRchive's, and AFF2's is longer than its thresholds need, so
/// none of those can hide an expansion.
///
/// The published counts hold these units. (GCG)7 is the PABPN1 allele of 2% of
/// people now called 11, and (GCG)8 to 13 the dominant range now called 12 to
/// 17 (PMID 9462747). The ATXN3 interruptions, the first at unit 3 of the
/// published count, were typically preserved in 44 patients (PMID 41155132).
fn units_left_out(locus: &str, unit: Option<&str>, reference: Option<&str>) -> i128 {
    match (locus, unit, reference) {
        ("PABPN1", Some("GCG"), Some("6")) => 4,
        ("ATXN3", Some("GCT"), Some("11")) => 3,
        _ => 0,
    }
}

/// Four unrelated people of a series of 30 with OPMD had (GCG)6 and an
/// insertion after it: the count of the GCG run alone is the usual 6.
const PABPN1_PART_CITATION: &str =
    "https://www.ncbi.nlm.nih.gov/books/NBK1126/; PMID 9462747; PMID 16619122";
const PABPN1_PART_HELD: &str = "Not assessed: this run counted only the GCG part of the PABPN1 repeat, 6 of its 10 units on the reference. An expansion can sit in the part that was not counted. The repeat catalog of scripts/setup.sh --strchive-data counts all 10: install it and run steps 9 and 9b again.";
const PABPN1_PART_NOTE: &str = "The count shown leaves out the last 4 units of the PABPN1 repeat. The grade adds them, so 8 here means 12 in all. An expansion inside those 4 units would not show, so a clinical test must settle the size.";
const ATXN3_PART_NOTE: &str = "The count shown leaves out the first 3 units of the ATXN3 repeat. The grade adds them, so 57 here means 60 in all.";

/// Loci where short reads can miss the expansion, and who says so. When the
/// expanded copy gives no usable reads, ExpansionHunter reports the usual one
/// twice. From the `detection` texts of STRchive v2.28.0, read with the
/// GeneReviews chapters and papers they cite. It is a limit of the locus and
/// not of a catalog, so it holds with the bundled one too. Left out: loci
/// where only exome sequencing or the exact size is the problem, and MUC1 and
/// PLIN4, which have no thresholds.
const SHORT_READ_MISSES: [(&str, &str); 12] = [
    ("ATXN7", "https://www.ncbi.nlm.nih.gov/books/NBK1256/"),
    ("CSTB", "https://www.ncbi.nlm.nih.gov/books/NBK1142/"),
    ("DAB1", "https://www.ncbi.nlm.nih.gov/books/NBK541729/"),
    ("EIF4A3", "STRchive; PMID 29112243"),
    ("FGF14", "https://www.ncbi.nlm.nih.gov/books/NBK599589/"),
    ("GIPC1", "STRchive; PMID 32413282"),
    (
        "HFG_HOXA13-I",
        "https://www.ncbi.nlm.nih.gov/books/NBK1423/",
    ),
    (
        "HFG_HOXA13-II",
        "https://www.ncbi.nlm.nih.gov/books/NBK1423/",
    ),
    (
        "HFG_HOXA13-III",
        "https://www.ncbi.nlm.nih.gov/books/NBK1423/",
    ),
    ("LRP12", "STRchive; PMID 40858832"),
    ("PHOX2B", "https://www.ncbi.nlm.nih.gov/books/NBK1427/"),
    ("TCF4", "STRchive; PMID 32735996"),
];
const SHORT_READ_NOTE: &str = "Not assessed: short reads can miss an expansion of this repeat.";

/// One locus as the reports read it.
struct Locus {
    json: Obj,
    locus: String,
    /// The number of counts of a called record on chrX outside the two
    /// pseudoautosomal regions: ExpansionHunter takes it from the sex it was
    /// run with, not from the reads.
    x_copies: Option<usize>,
}

/// GRCh38 chrX pseudoautosomal regions (1-based, inclusive): a repeat there
/// has two copies in every sex.
const PAR_X: [(i128, i128); 2] = [(10_001, 2_781_479), (155_701_383, 156_030_895)];

fn x_nonpar(chrom: &str, pos: &str) -> bool {
    matches!(chrom, "chrX" | "X")
        && str_int(pos).is_some_and(|p| !PAR_X.iter().any(|(a, b)| *a <= p && p <= *b))
}

/// The number of X chromosomes each of the sample's own checks reads, with
/// the word it uses: a karyotype when one is named (`47,XXY` has two X), else
/// the inferred sex. Step 33's table, then step 16's indexcov ped; a check
/// that is missing, unreadable or reads no sex gives nothing. `None` copies:
/// a whole genome whose copy numbers fit no count.
fn checked_x(c: &Ctx<'_>) -> Vec<(Option<usize>, String)> {
    use super::super::sections::{SampleQc, SexCheck, read_tsv};
    let read = |karyotype: Option<&str>, sex: &str| match (karyotype, sex) {
        (Some(k), _) => Some((Some(k.matches('X').count()), k.to_owned())),
        (None, "male") => Some((Some(1), "male".to_owned())),
        (None, "female") => Some((Some(2), "female".to_owned())),
        _ => None,
    };
    let mut seen = Vec::new();
    if let Some(f) = c.find1(format!("qc/{}_sample_qc.tsv", c.s()))
        && let Ok(rows) = read_tsv(&f.path)
        && let Ok(qc) = SampleQc::read(&f.path, &rows)
    {
        let sex = qc.rows.get("inferred_sex").and_then(|v| v.as_deref());
        seen.extend(read(qc.karyotype, sex.unwrap_or("")));
    }
    if let Some(f) = c.find(&[
        "indexcov/indexcov-indexcov.ped".to_owned(),
        "indexcov/*-indexcov.ped".to_owned(),
    ]) && let Ok(cn) = SexCheck::read_sample(
        &f.path,
        Some(c.sample),
        &mut super::super::text::EvidenceRows::default(),
    ) {
        let known = read(cn.karyotype, cn.inferred_sex);
        seen.extend(known.or_else(|| {
            if cn.assessed {
                let copies = format!("chrX {}, chrY {}", cn.cn_chrx, cn.cn_chry);
                return Some((None, copies));
            }
            // A whole genome without a chrY number still counts its chrX.
            let x = cn.cn_chrx.trim().parse::<f64>().ok();
            let x = x.filter(|x| cn.whole_genome && x.is_finite() && *x >= 0.0)?;
            let whole = og_qc::sex_infer::near(x, x.round()).then(|| x.round() as usize);
            Some((whole, format!("chrX {}, no chrY number", cn.cn_chrx.trim())))
        }));
    }
    seen
}

/// Why chrX repeats sized with `copies` counts are not graded; `None` when
/// every check reads that many X chromosomes, or none reads any.
fn chrx_mismatch(copies: usize, checks: &[(Option<usize>, String)]) -> Option<String> {
    const SETTLE: &str = "Settle the sex first, then run step 9 again with it.";
    let (x, _) = checks.iter().find(|(x, _)| *x != Some(copies))?;
    let open = checks.iter().find(|(x, _)| x.is_none());
    let mut names: Vec<String> = Vec::new();
    for (x, name) in checks {
        let Some(x) = x else { continue };
        let said = format!(
            "{name} ({x} X chromosome{})",
            if *x == 1 { "" } else { "s" }
        );
        if !names.contains(&said) {
            names.push(said);
        }
    }
    let (reads, next) = if let Some((_, numbers)) = open {
        (
            format!(
                "the copy numbers of step 16 fit neither one chrX and one chrY nor two chrX and no chrY ({numbers})"
            ),
            SETTLE.to_owned(),
        )
    } else if checks.iter().any(|(other, _)| other != x) {
        (
            format!(
                "the sample's sex checks do not agree: {}",
                names.join(" and ")
            ),
            SETTLE.to_owned(),
        )
    } else {
        let next = match x {
            Some(1) => "Run step 9 again as `male`.".to_owned(),
            Some(2) => "Run step 9 again as `female`.".to_owned(),
            _ => "ExpansionHunter counts at most two copies, so a clinical test is needed here."
                .to_owned(),
        };
        (
            format!("the sample's sex check reads {}", names.join(" and ")),
            next,
        )
    };
    Some(format!(
        "Not assessed: ExpansionHunter was told to look for {} of each repeat on the X chromosome, but {reads}. A count can then hide a copy or join two into one. {next}",
        if copies == 1 {
            "one copy"
        } else {
            "two copies"
        },
    ))
}

const CHRX_HELD_NOTE: &str = "Not assessed: the number of X chromosomes used for this count does not match the sample's sex check.";
const CHRX_REVIEW_NOTE: &str = "A count at this locus is or may be outside the usual range, but the number of X chromosomes used for it does not match the sample's sex check, so its size is not settled. A clinical test can confirm the size.";

/// Holds the grade of a chrX repeat; `chrx_not_assessed` says why. A count in
/// the usual range is not graded. One that was in the list to review stays there as uncertain:
/// the copy that was seen may be real. The thresholds and ranges go, since
/// they were read for the wrong number of copies.
fn hold_chrx(item: &mut Obj, flagged: bool) {
    for k in [
        "clinical_allele_status",
        "penetrance",
        "penetrance_label",
        "penetrance_citation",
        "zone_note",
    ] {
        item.0.shift_remove(k);
    }
    for k in [
        "normal_max",
        "pathologic_min",
        "zone",
        "zone_label",
        "zone_citation",
    ] {
        item.put(k, s(""));
    }
    let (status, note) = if flagged {
        ("uncertain", CHRX_REVIEW_NOTE)
    } else {
        item.put("status", s(""));
        ("not_graded", CHRX_HELD_NOTE)
    };
    item.put("clinical_status", s(status));
    item.put("clinical_note", s(note));
    item.put("clinical_citation", s(""));
}

/// The most repeat units that one flanking or in-repeat read shows at each
/// variant, from the JSON that ExpansionHunter writes beside its VCF: the VCF
/// has only the number of such reads. None without a readable JSON.
fn units_seen(c: &Ctx<'_>) -> Option<IndexMap<String, i128>> {
    let p = c.find1(format!("expansion_hunter/{}_eh.json", c.s()))?;
    let text = String::from_utf8(std::fs::read(&p.path).ok()?).ok()?;
    let Value::Object(doc) = pycompat::json::loads(&text).ok()? else {
        return None;
    };
    let Some(Value::Object(loci)) = doc.get("LocusResults") else {
        return None;
    };
    let mut out = IndexMap::new();
    for locus in loci.values() {
        let Value::Object(locus) = locus else {
            continue;
        };
        let Some(Value::Object(variants)) = locus.get("Variants") else {
            continue;
        };
        for (id, variant) in variants {
            let Value::Object(variant) = variant else {
                continue;
            };
            let mut most = Some(0);
            for k in ["CountsOfFlankingReads", "CountsOfInrepeatReads"] {
                let Some(Value::Str(reads)) = variant.get(k) else {
                    most = None;
                    break;
                };
                most = most_units(reads).and_then(|n| most.map(|m: i128| m.max(n)));
            }
            if let Some(most) = most {
                out.insert(id.clone(), most);
            }
        }
    }
    Some(out)
}

/// The highest size of `(units, reads), (units, reads)`, 0 for `()`.
fn most_units(reads: &str) -> Option<i128> {
    let mut most = 0;
    for pair in reads.split('(').skip(1) {
        let pair = pair.split(')').next()?.trim();
        if !pair.is_empty() {
            most = most.max(str_int(pair.split(',').next()?.trim())?);
        }
    }
    Some(most)
}

/// The sizes of one repeat and the reads behind them, allele by allele.
struct Tract {
    counts: Vec<i128>,
    /// The upper end of each interval, or the count when it has none.
    high: Vec<i128>,
    spanning: Vec<String>,
    /// Flanking and in-repeat reads.
    partial: Vec<bool>,
    normal_max: Option<i128>,
    /// `units_seen` of this repeat.
    seen: Option<i128>,
}

impl Tract {
    fn highest(&self) -> i128 {
        self.high.iter().copied().max().unwrap_or(0)
    }

    fn largest_count(&self) -> i128 {
        self.counts.iter().copied().max().unwrap_or(0)
    }

    /// The alleles that reach `min` by the count or the end of the interval.
    fn reaching(&self, min: i128) -> Vec<usize> {
        (0..self.high.len())
            .filter(|&i| self.high[i] >= min)
            .collect()
    }

    /// Whether the reads show anything of an allele that reaches `min`: a read
    /// spans it, or the count or one read has more units than the normal
    /// range. What is not known counts as shown, so that it is never left out.
    fn shown(&self, min: i128) -> bool {
        let above = |n: i128| self.normal_max.is_none_or(|max| n > max);
        let reaching = self.reaching(min);
        reaching
            .iter()
            .any(|&i| str_int(&self.spanning[i]) != Some(0) || above(self.counts[i]))
            || match self.seen {
                Some(n) => n > 0 && above(n),
                None => reaching.iter().any(|&i| self.partial[i]),
            }
    }
}

/// The recessive loci with a threshold (inheritance in STRchive's loci file).
const RECESSIVE_LOCI: [&str; 8] = [
    "CSTB", "EIF4A3", "FXN", "GLS", "NAXE", "PRDM12", "RFC1", "XYLT1",
];

/// The smallest FGF14 count associated with SCA27B at full penetrance
/// (GeneReviews NBK599589); the catalog's threshold is 320.
const FGF14_DISEASE_MIN: i128 = 301;
/// The smallest combined CTA + CTG count reported in people with SCA8.
const SCA8_DISEASE_MIN: i128 = 54;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    Shown,
    NotShown,
}

/// Whether the two SCA8 tracts together reach the sizes reported in people
/// with the disease, and whether the reads show anything of it. Each tract is
/// read beside the estimate of the other.
fn sca8_reach(cta: Option<&Tract>, ctg: Option<&Tract>) -> Option<Reach> {
    let tracts = [cta, ctg];
    let sum = |of: fn(&Tract) -> i128| tracts.iter().flatten().map(|t| of(t)).sum::<i128>();
    if sum(Tract::highest) < SCA8_DISEASE_MIN {
        return None;
    }
    let estimate = sum(Tract::largest_count);
    let mut alone = tracts.iter().flatten().filter_map(|t| {
        let min = SCA8_DISEASE_MIN - (estimate - t.largest_count());
        (!t.reaching(min).is_empty()).then(|| t.shown(min))
    });
    // None reaches it alone: both are a little uncertain, not unread.
    let shown = alone.next().is_none_or(|first| first || alone.any(|x| x));
    Some(if shown { Reach::Shown } else { Reach::NotShown })
}

/// Align GT calls to repeat estimates by copy. A mismatched field cannot
/// identify which estimate belongs to a called allele.
pub fn repeat_calls(gt: &str, ploidy: usize) -> impl Iterator<Item = bool> + '_ {
    let alleles = gt.split(['/', '|']);
    let aligned = alleles.clone().count() == ploidy;
    alleles.map(move |a| aligned && a.parse::<u32>().is_ok())
}

/// One repeat tract's two point estimates and their intervals.
type RepeatPair = [(u64, u64, u64); 2];

fn sized_pair(counts: &[&str], intervals: &[String], sizing: &[Sizing]) -> Option<RepeatPair> {
    let ([a, b], [a_ci, b_ci], [Sizing::Sized, Sizing::Sized]) = (counts, intervals, sizing) else {
        return None;
    };
    let estimate = |n: &str, interval: &str| {
        let (lo, hi) = interval.split_once('-')?;
        // Each measured tract is bounded by the input repeat count type.
        let [n, lo, hi] = [n, lo, hi].map(|x| x.parse::<u32>().ok().map(u64::from));
        let (n, lo, hi) = (n?, lo?, hi?);
        (lo <= n && n <= hi).then_some((n, lo, hi))
    };
    Some([estimate(a, a_ci)?, estimate(b, b_ci)?])
}

/// The GRCh38 SCA8 tracts in STRchive v2.28.0 and ExpansionHunter 5.0.0.
fn sca8_component_matches_catalog(
    variant: &str,
    chrom: &str,
    pos: &str,
    end: Option<&str>,
    motif: Option<&str>,
) -> bool {
    // ExpansionHunter writes the catalog start as POS (the 1-based left
    // anchor), the catalog end as END, and the reference-oriented unit as RU.
    // STRchive's own CTG interval is one base longer than the corrected one.
    matches!(chrom, "chr13" | "13")
        && matches!(
            (variant, pos, end, motif),
            ("ATXN8OS_CTA", "70139353", Some("70139383"), Some("CTA"))
                | (
                    "ATXN8OS",
                    "70139383",
                    Some("70139428" | "70139429"),
                    Some("CTG")
                )
        )
}

/// SCA8 ranges use CTA + CTG on each allele. ExpansionHunter emits unphased
/// genotypes, so pairing is only determined if one tract has equal counts;
/// otherwise both pairings are graded, and a grade both share stands.
fn sca8_interpretation(cta: Option<RepeatPair>, ctg: Option<RepeatPair>) -> (&'static str, String) {
    let unresolved = || {
        (
            "not_graded",
            "SCA8 interpretation needs the combined CTA and CTG size on each allele. The component calls do not resolve both same-copy totals.".to_owned(),
        )
    };
    let (Some(a), Some(b)) = (cta, ctg) else {
        return unresolved();
    };
    let (equal, other) = if a[0].0 == a[1].0 {
        (a, b)
    } else if b[0].0 == b[1].0 {
        (b, a)
    } else {
        return sca8_both_pairings(a, b);
    };
    // The two interval estimates of the equal-count tract need not be the
    // same. Use their outer bounds for each possible assignment.
    let (lo, hi) = (equal[0].1.min(equal[1].1), equal[0].2.max(equal[1].2));
    let n = equal[0].0;
    let [a, b] = other.map(|e| n + e.0);
    let (status, meaning) = if other.iter().any(|e| e.1 + lo >= 54) {
        (
            "review",
            "A combined size is in a range reported in people with SCA8. Penetrance varies and clinical testing can confirm the result.",
        )
    } else if other.iter().all(|e| e.1 + lo >= 15 && e.2 + hi <= 50) {
        (
            "normal",
            "Both estimated intervals lie within the usual 15–50 combined repeat range.",
        )
    } else {
        (
            "uncertain",
            "The combined intervals do not establish a clear SCA8 size range.",
        )
    };
    (
        status,
        format!("Estimated combined CTA + CTG lengths are {a}/{b} repeats. {meaning}"),
    )
}

/// Both tracts differ between the copies, so which CTA copy sits with which
/// CTG copy is not known. Each pairing gives two combined intervals; a
/// review or normal grade needs both pairings to agree, else uncertain.
fn sca8_both_pairings(a: RepeatPair, b: RepeatPair) -> (&'static str, String) {
    let total = |x: (u64, u64, u64), y: (u64, u64, u64)| (x.0 + y.0, x.1 + y.1, x.2 + y.2);
    let pairings = [
        [total(a[0], b[0]), total(a[1], b[1])],
        [total(a[0], b[1]), total(a[1], b[0])],
    ];
    let named = pairings
        .iter()
        .map(|p| format!("{}/{}", p[0].0.min(p[1].0), p[0].0.max(p[1].0)))
        .collect::<Vec<_>>()
        .join(" or ");
    let (status, meaning) = if pairings.iter().all(|p| p.iter().any(|t| t.1 >= 54)) {
        (
            "review",
            "In both pairings a combined size is in a range reported in people with SCA8. Penetrance varies and clinical testing can confirm the result.",
        )
    } else if pairings
        .iter()
        .all(|p| p.iter().all(|t| t.1 >= 15 && t.2 <= 50))
    {
        (
            "normal",
            "In both pairings the estimated intervals lie within the usual 15–50 combined repeat range.",
        )
    } else {
        (
            "uncertain",
            "The two pairings do not give the same SCA8 size range, so the combined sizes are not graded.",
        )
    };
    (
        status,
        format!(
            "Estimated combined CTA + CTG lengths are {named} repeats: the component calls do not resolve which CTA and CTG copies share a chromosome. {meaning}"
        ),
    )
}

const FLAGGED_FIELDS: &[&str] = &[
    "locus",
    "repeat_count",
    "status",
    "sizing",
    "penetrance",
    "penetrance_label",
    "penetrance_citation",
    "clinical_status",
    "clinical_allele_status",
    "clinical_note",
    "clinical_citation",
    "rfc1_motif",
    "motif",
];

/// Step 09's ExpansionHunter VCF, or Stranger's copy of it with a grade per
/// locus when it is not older than the VCF.
pub fn expansions(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let eh = c.find(&[
        format!("expansion_hunter/{s_}_eh.vcf"),
        format!("expansion_hunter/{s_}.vcf"),
        "expansion_hunter/*_eh.vcf".to_owned(),
    ]);
    let mut st = c.find(&[
        format!("expansion_hunter/{s_}_eh_stranger.vcf"),
        "expansion_hunter/*_eh_stranger.vcf".to_owned(),
    ]);
    let outdated = match (&st, &eh) {
        (Some(a), Some(b)) => mtime(&a.path)? < mtime(&b.path)?,
        _ => false,
    };
    if outdated {
        st = None;
    }
    let Some(p) = st.clone().or(eh) else {
        return Ok(None);
    };
    let ranges = ranges(c)?;
    let penetrance = penetrance(c)?;
    let stp = st.as_ref().map(|f| f.path.as_str());
    let rfc1 = match stp {
        Some(after) => {
            motif_table(c, "rfc1_motif.tsv", after)?.and_then(|t| t.rows.first().map(motif_row))
        }
        None => None,
    };
    let mut motifs: IndexMap<String, Value> = IndexMap::new();
    if let Some(after) = stp
        && let Some(t) = motif_table(c, "str_motifs.tsv", after)?
    {
        for r in &t.rows {
            if let Some(l) = r.get("locus").flatten().filter(|l| !l.is_empty()) {
                motifs.insert(l.to_owned(), motif_row(r));
            }
        }
    }
    let catalog = eh_catalog(c);
    let cat = if st.is_some() { &catalog[..] } else { &[] };
    let ungraded = not_graded(cat);
    let motif_only: std::collections::HashSet<&str> = cat
        .iter()
        .filter_map(|entry| {
            let Value::Object(m) = entry else { return None };
            match (m.get("LocusId"), m.get("MotifOnly")) {
                (Some(Value::Str(id)), Some(Value::Bool(true))) => Some(id.as_str()),
                _ => None,
            }
        })
        .collect();
    let weak = weak_links(cat);
    let limited = fragment_limited(&catalog);
    let seen = units_seen(c);
    let mut records = Vec::new();
    vcf_lines(&p.path, |l| records.push(cells(l)))?;
    let (mut sca8_cta_tract, mut sca8_ctg_tract) = (None, None);
    let (mut loci, mut flagged, mut no_status, mut graded_none) = (
        Vec::<Locus>::new(),
        Vec::new(),
        0,
        IndexMap::<String, String>::new(),
    );
    let mut short_read_held: Vec<String> = Vec::new();
    let mut tested = 0;
    let (mut sca8_cta, mut sca8_ctg) = (Vec::new(), Vec::new());
    let mut sca8_identity_verified = true;
    let (mut strchive, mut wrong_region) = (false, false);
    for r in &records {
        if r.len() < 10 {
            continue;
        }
        tested += 1;
        let info: IndexMap<&str, &str> = r[7]
            .split(';')
            .map(|kv| kv.split_once('=').unwrap_or((kv, "")))
            .collect();
        let get = |k: &str| info.get(k).copied().filter(|v| !v.is_empty());
        let lid = get("REPID")
            .or(get("VARID"))
            .map_or_else(|| format!("{}:{}", r[0], r[1]), str::to_owned);
        let rep = get("VARID").map_or_else(|| lid.clone(), str::to_owned);
        let fmt: Vec<&str> = r[8].split(':').collect();
        let val: Vec<&str> = r[9].split(':').collect();
        let field = |k: &str| {
            fmt.iter()
                .position(|f| *f == k)
                .and_then(|i| val.get(i))
                .copied()
                .unwrap_or("")
        };
        let repcn = field("REPCN");
        let counts: Vec<&str> = repcn.split('/').collect();
        let called = repeat_calls(field("GT"), counts.len()).all(|called| called)
            && counts.iter().all(|n| str_int(n).is_some_and(|v| v >= 0));
        let counts = if called { counts } else { Vec::new() };
        let n = counts.len().max(1);
        let path_min = info.get("STR_PATHOLOGIC_MIN").and_then(|v| str_int(v));
        let cn_list: Vec<&str> = if counts.is_empty() {
            vec!["."]
        } else {
            counts.clone()
        };
        let (sp, fl, ir) = (
            split_n(field("ADSP"), n),
            split_n(field("ADFL"), n),
            split_n(field("ADIR"), n),
        );
        let sources = split_n(field("SO"), n);
        let intervals = split_n(field("REPCI"), n);
        let sized_against = |path_min| {
            sources
                .iter()
                .zip(&intervals)
                .zip(&cn_list)
                .enumerate()
                .map(|(i, ((so, ci), cn))| {
                    let reads = Reads {
                        spanning: &sp[i],
                        flanking: &fl[i],
                        in_repeat: &ir[i],
                    };
                    allele_sizing(so, &reads, ci, cn, path_min)
                })
                .collect::<Vec<Sizing>>()
        };
        let limit_note = limited
            .contains(&rep)
            .then(|| fragment_limit_note(&sized_against(None), &sp))
            .flatten();
        let record = repeat_holds::Record {
            locus: &rep,
            source: get("Source"),
            chrom: &r[0],
            pos: &r[1],
            end: get("END"),
            unit: get("RU"),
        };
        let held = record.held();
        wrong_region |= record.on_wrong_region();
        strchive |= repeat_holds::from_strchive(&rep);
        let mut sizing = sized_against(if held.is_some() {
            None
        } else if rep == "LRP12" {
            Some(LRP12_REVIEW_MIN)
        } else {
            path_min
        });
        // ExpansionHunter's LowDepth (locus depth under 10x or too few
        // reads across a breakend) can miss an expanded allele, whatever the
        // spanning reads of the allele it did see: no allele of a record that
        // failed a filter reads as sized. FILTER `.` means no filter was
        // applied (VCF 4.2, section 1.6.1): the call was never passed, so it
        // is kept with its count but not graded as a passed call either.
        let failed_filter = r[6] != "PASS";
        if failed_filter {
            for z in &mut sizing {
                if z.read() {
                    *z = Sizing::LowConfidence;
                }
            }
        }
        let raw_status: Vec<&str> = if st.is_some() {
            info.get("STR_STATUS")
                .copied()
                .unwrap_or("")
                .split(',')
                .filter(|x| !x.is_empty() && *x != ".")
                .collect()
        } else {
            Vec::new()
        };
        let status = if called { raw_status.as_slice() } else { &[] };
        let worst = sizing.iter().copied().min().unwrap_or(Sizing::NoCall);
        let dots = |k: &str| {
            info.get(k)
                .copied()
                .unwrap_or("")
                .trim_matches('.')
                .to_owned()
        };
        let mut item = Obj::new()
            .set("locus", s(&rep))
            .set("repeat_count", s(if called { repcn } else { "." }))
            .set("status", s(&status.join(",")))
            .set("normal_max", s(&dots("STR_NORMAL_MAX")))
            .set("pathologic_min", s(&dots("STR_PATHOLOGIC_MIN")))
            .set("support", s(field("SO")))
            .set("adsp", s(field("ADSP")))
            .set("ci", s(field("REPCI")))
            .set("sizing", s(worst.word()))
            .set(
                "allele_sizing",
                s(&sizing
                    .iter()
                    .map(|z| z.word())
                    .collect::<Vec<_>>()
                    .join("/")),
            )
            .set("zone", s(""))
            .set("zone_label", s(""))
            .set("zone_citation", s(""));
        if failed_filter {
            item.put("filter", s(if r[6].is_empty() { "." } else { &r[6] }));
        }
        let sized: Vec<i128> = counts
            .iter()
            .zip(&sizing)
            .filter(|(_, z)| z.read())
            .filter_map(|(c, _)| str_int(c))
            .collect();
        if let Some(rng) = ranges.get(&rep) {
            let bound = |k: &str| -> Result<i128, String> {
                let v = rng.get(k).ok_or_else(|| super::util::key_error(k))?;
                crate::int(v).map_err(|e| super::super::sections::py_error("ValueError", &e))
            };
            if !sized.is_empty() {
                let (lo, hi) = (bound("intermediate_min")?, bound("intermediate_max")?);
                if sized.iter().any(|c| lo <= *c && *c <= hi) {
                    let cell =
                        |k: &str| rng.get(k).cloned().ok_or_else(|| super::util::key_error(k));
                    item.put(
                        "zone",
                        s(&format!(
                            "{}-{}",
                            cell("intermediate_min")?,
                            cell("intermediate_max")?
                        )),
                    );
                    item.put("zone_label", s(&cell("label")?));
                    item.put("zone_citation", s(&cell("citation")?));
                    if rep == "HTT" && sized.iter().any(|c| (34..=35).contains(c)) {
                        item.put("zone_note", s(HTT_CAA_NOTE));
                    }
                }
            }
        }
        // Stranger grades a count against two thresholds only, so a count of
        // reduced penetrance reads as plain full_mutation or pre_mutation.
        if let Some(p) = penetrance
            .iter()
            .find(|p| p.locus == rep && sized.iter().any(|c| p.min <= *c && *c <= p.max))
        {
            item.put("penetrance", s(&format!("{}-{}", p.min, p.max)));
            item.put("penetrance_label", s(&p.label));
            item.put("penetrance_citation", s(&p.citation));
        }
        let abnormal = status.iter().any(|x| *x != "normal");
        let sizes: Vec<i128> = counts.iter().filter_map(|n| str_int(n)).collect();
        let tract = Tract {
            high: sizes
                .iter()
                .zip(&intervals)
                .map(|(n, ci)| {
                    let end = ci.split_once('-').and_then(|(_, hi)| str_int(hi));
                    end.map_or(*n, |hi| hi.max(*n))
                })
                .collect(),
            counts: sizes,
            spanning: sp.clone(),
            partial: fl
                .iter()
                .zip(&ir)
                .map(|(f, i)| str_int(f) != Some(0) || str_int(i) != Some(0))
                .collect(),
            normal_max: info.get("STR_NORMAL_MAX").and_then(|v| str_int(v)),
            seen: seen.as_ref().and_then(|m| m.get(&rep).copied()),
        };
        if matches!(rep.as_str(), "ATXN8OS_CTA" | "ATXN8OS") {
            let valid_identity = (lid == rep || lid == "ATXN8OS")
                && sca8_component_matches_catalog(&rep, &r[0], &r[1], get("END"), get("RU"));
            sca8_identity_verified &= valid_identity;
            let measured = if valid_identity
                && r[6] == "PASS"
                && called
                && sources.iter().all(|so| so == "SPANNING")
                && sp
                    .iter()
                    .all(|n| str_int(n).is_some_and(|n| n >= MIN_SPANNING))
            {
                sized_pair(&counts, &intervals, &sized_against(None))
            } else {
                None
            };
            if rep == "ATXN8OS_CTA" {
                sca8_cta.push(measured);
            } else {
                sca8_ctg.push((loci.len(), called, abnormal, measured));
            }
        }
        let taf1_reference =
            matches!(rep.as_str(), "TAF1" | "XDP_TAF1") || get("SourceId") == Some("XDP_TAF1");
        let reference_only = taf1_reference.then_some(TAF1_REFERENCE_NOTE);
        let mut withheld = held.or(reference_only).or_else(|| {
            get("SourceId")
                .filter(|_| get("Source") == Some("STRchive"))
                .and_then(withheld_strchive_grade)
                .or_else(|| {
                    ungraded.get(&lid).map(String::as_str).filter(|why| {
                        why.starts_with("STRchive evidence is")
                            || why.starts_with("STRchive describes a risk association")
                    })
                })
        });
        if taf1_reference {
            item.put("clinical_status", s("not_graded"));
            item.put("clinical_note", s(TAF1_REFERENCE_NOTE));
            item.put("clinical_citation", s(TAF1_CITATION));
        }
        if let Some(why) = held {
            repeat_holds::hold_item(&mut item.0, why);
        }
        let mut clinical_status = None;
        if st.is_some() {
            if let Some(why) = withheld {
                if !taf1_reference && held.is_none() {
                    item.put("clinical_status", s("not_graded"));
                    item.put("clinical_note", s(why));
                    item.put("clinical_citation", s("https://strchive.org/"));
                }
                clinical_status = Some("not_graded");
            } else if matches!(
                rep.as_str(),
                "ATXN1"
                    | "ATXN3"
                    | "ATXN10"
                    | "PHOX2B"
                    | "PABPN1"
                    | "FMR1"
                    | "C9ORF72"
                    | "ATXN2"
                    | "ATXN7"
                    | "CACNA1A"
                    | "TBP"
                    | "FGF14"
                    | "LRP12"
                    | "PRNP"
                    | "ZFHX3"
                    | "AR"
                    | "ATN1"
                    | "PPP2R2B"
                    | "JPH3"
                    | "CBL"
            ) {
                // Stranger's raw cutoff can differ between catalogs. The
                // clinical rules compare the interval with their own boundaries.
                let mut passed = r[6] == "PASS";
                let mut clinical_sizing = sized_against(None);
                // SO=INREPEAT says in-repeat reads sized the allele. A record
                // whose own count of them (ADIR) is under the floor
                // contradicts that, at any graded locus. A record without
                // the count (an older format) is read as before.
                for (i, size) in clinical_sizing.iter_mut().enumerate() {
                    if *size == Sizing::InRepeat
                        && str_int(&ir[i]).is_some_and(|depth| depth < MIN_SPANNING)
                    {
                        *size = Sizing::LowConfidence;
                    }
                }
                if matches!(rep.as_str(), "PRNP" | "ZFHX3") {
                    passed &= called && cn_list.len() == 2;
                    for (i, size) in clinical_sizing.iter_mut().enumerate() {
                        let supported = match *size {
                            Sizing::Sized => {
                                sources[i] == "SPANNING"
                                    && str_int(&sp[i]).is_some_and(|depth| depth >= MIN_SPANNING)
                            }
                            Sizing::InRepeat => {
                                str_int(&ir[i]).is_some_and(|depth| depth >= MIN_SPANNING)
                            }
                            _ => true,
                        };
                        if !supported {
                            *size = Sizing::LowConfidence;
                        }
                    }
                }
                if rep == "PRNP" {
                    // EH's POS is the preceding base. This record is the four
                    // octapeptide units, and the nonapeptide has a separate row.
                    passed &= matches!(r[0].as_str(), "chr20" | "20")
                        && r[1] == "4699397"
                        && get("END") == Some("4699493")
                        && get("REF") == Some("4")
                        && get("RU") == Some("CCTCATGGTGGTGGCTGGGGGCAG");
                }
                // The units left out are in the ranges, so each count and both
                // ends of its interval are graded with them.
                let left_out = units_left_out(&rep, get("RU"), get("REF"));
                let whole = |n: &str| {
                    str_int(n).map_or_else(|| n.to_owned(), |n| (n + left_out).to_string())
                };
                let whole_counts: Vec<String> = cn_list.iter().map(|n| whole(n)).collect();
                let whole_counts: Vec<&str> = whole_counts.iter().map(String::as_str).collect();
                let whole_intervals: Vec<String> = intervals
                    .iter()
                    .map(|ci| match ci.split_once('-') {
                        Some((lo, hi)) => format!("{}-{}", whole(lo), whole(hi)),
                        None => ci.clone(),
                    })
                    .collect();
                clinical_status = apply_clinical_policy(
                    &rep,
                    &whole_counts,
                    &whole_intervals,
                    &clinical_sizing,
                    passed,
                    &mut item,
                );
                if left_out > 0 && called {
                    if rep == "PABPN1" {
                        for k in ["status", "normal_max", "pathologic_min"] {
                            item.put(k, s(""));
                        }
                        item.put("clinical_citation", s(PABPN1_PART_CITATION));
                        if clinical_status.is_none() {
                            item.put("clinical_status", s("not_graded"));
                            item.put("clinical_note", s(PABPN1_PART_HELD));
                            withheld = Some(PABPN1_PART_HELD);
                        }
                    }
                    if clinical_status.is_some()
                        && let Some(Value::Str(note)) = item.0.get("clinical_note")
                    {
                        let part = if rep == "PABPN1" {
                            PABPN1_PART_NOTE
                        } else {
                            ATXN3_PART_NOTE
                        };
                        let note = format!("{note} {part}");
                        item.put("clinical_note", s(&note));
                    }
                }
                // An allele not sized from spanning reads was sized against
                // the fragment: on such a catalog its estimate is capped there.
                // Low confidence in its in-repeat reads does not lift that.
                if clinical_status != Some("action")
                    && let Some(limit) = &limit_note
                {
                    let note = match item.0.get("clinical_note") {
                        Some(Value::Str(n)) if !n.is_empty() => format!("{n} {limit}"),
                        _ => limit.clone(),
                    };
                    item.put("clinical_note", s(&note));
                    if clinical_status.is_none() {
                        item.put("clinical_status", s("uncertain"));
                        item.put("clinical_citation", s(FRAGMENT_LIMIT_CITATION));
                        clinical_status = Some("uncertain");
                    }
                }
            } else if abnormal && let Some(note) = weak.get(&lid) {
                // Stranger's thresholds stand, but a weak disease link
                // cannot make a count in range a diagnosis.
                item.put("clinical_status", s("uncertain"));
                item.put("clinical_note", s(note));
                item.put("clinical_citation", s(STRCHIVE_CITATION));
                clinical_status = Some("uncertain");
            }
        }
        // Without Stranger the row grades nothing, but its estimate has the
        // same limit: the raw row carries the note.
        if st.is_none()
            && let Some(limit) = &limit_note
        {
            item.put("clinical_note", s(limit));
            item.put("clinical_citation", s(FRAGMENT_LIMIT_CITATION));
        }
        // Whatever its grade, a record that reaches the disease range is
        // closed with the act results on the live page; a full mutation in
        // Stranger's status says so already. One copy of a recessive repeat
        // beside a clearly normal one is no act result. SCA8 is read from two
        // records, below.
        let disease_min = if rep == "FGF14" {
            Some(path_min.map_or(FGF14_DISEASE_MIN, |n| n.min(FGF14_DISEASE_MIN)))
        } else {
            path_min
        };
        if withheld.is_none()
            && rep != "ATXN8OS"
            && !status.iter().any(|x| x.contains("full"))
            && let Some(min) = disease_min
            && let reaching = tract.reaching(min)
            && !reaching.is_empty()
        {
            let zone = matches!(item.0.get("zone"), Some(Value::Str(z)) if !z.is_empty());
            let ungraded = match clinical_status {
                None => !abnormal && !zone,
                Some(x) => matches!(x, "normal" | "not_graded"),
            };
            if ungraded && !tract.shown(min) {
                repeat_holds::hold_item(&mut item.0, repeat_holds::NOT_SIZED);
                clinical_status = Some("not_graded");
                withheld = Some(repeat_holds::NOT_SIZED);
            } else if !RECESSIVE_LOCI.contains(&rep.as_str())
                || reaching.len() == tract.counts.len()
            {
                item.put("clinical_may_act", Value::Bool(true));
            }
        }
        // A usual count where short reads can miss the expansion is no
        // negative result. An expansion that was seen keeps its grade.
        if withheld.is_none()
            && clinical_status.is_none()
            && !abnormal
            && !status.is_empty()
            && let Some((_, source)) = SHORT_READ_MISSES.iter().find(|(l, _)| *l == rep)
        {
            for k in ["status", "normal_max", "pathologic_min"] {
                item.put(k, s(""));
            }
            item.put("clinical_status", s("not_graded"));
            item.put("clinical_note", s(SHORT_READ_NOTE));
            item.put("clinical_citation", s(source));
            short_read_held.push(rep.clone());
        }
        // The motif keys follow the clinical keys, in the order of the flagged list.
        if rep == "RFC1" && st.is_some() && abnormal {
            item.put(
                "rfc1_motif",
                rfc1.clone().unwrap_or_else(|| {
                    Obj::new()
                        .set("verdict", s("not_checked"))
                        .set("note", s("no motif count beside Stranger's output (step 9b runs it with the sample's BAM): confirm the flag with repeat-primed PCR"))
                        .val()
                }),
            );
        }
        // A motif-only row is read evidence, never a Stranger flag.
        if rep != "RFC1"
            && let Some(m) = motifs.get(&rep)
            && (abnormal || (status.is_empty() && motif_only.contains(rep.as_str())))
        {
            item.put("motif", m.clone());
        }
        if st.is_some() {
            if let Some(why) = withheld.or_else(|| {
                status
                    .is_empty()
                    .then(|| ungraded.get(&lid))
                    .flatten()
                    .map(String::as_str)
            }) {
                item.put("not_graded", s(why));
                graded_none
                    .entry(lid.clone())
                    .or_insert_with(|| why.to_owned());
            } else if (clinical_status.is_some() || abnormal)
                && !matches!(rep.as_str(), "ATXN8OS" | "ATXN8OS_CTA")
            {
                flagged.push(loci.len());
            } else if raw_status.is_empty() {
                no_status += 1;
            }
        }
        match rep.as_str() {
            "ATXN8OS_CTA" => sca8_cta_tract = Some(tract),
            "ATXN8OS" => sca8_ctg_tract = Some(tract),
            _ => {}
        }
        loci.push(Locus {
            json: item,
            x_copies: (called && x_nonpar(&r[0], &r[1])).then_some(counts.len()),
            locus: rep,
        });
    }
    let cta = match sca8_cta.as_slice() {
        [measurement] if sca8_ctg.len() == 1 => *measurement,
        _ => None,
    };
    for (i, called, abnormal, ctg) in sca8_ctg {
        if !called {
            continue;
        }
        let (mut status, note) = if sca8_identity_verified {
            sca8_interpretation(cta, ctg)
        } else {
            (
                "not_graded",
                "Could not verify the SCA8 CTA and CTG component coordinates and repeat motifs against the GRCh38 catalog.".to_owned(),
            )
        };
        if sca8_identity_verified && status == "not_graded" && abnormal {
            status = "uncertain";
        }
        let item = &mut loci[i].json;
        // Two tracts make one size only when both are the SCA8 ones. Without
        // that, the CTG tract must reach the range by itself.
        let assessed = sca8_identity_verified
            || sca8_ctg_tract
                .as_ref()
                .is_some_and(|t| t.highest() >= SCA8_DISEASE_MIN);
        let reach = assessed
            .then(|| sca8_reach(sca8_cta_tract.as_ref(), sca8_ctg_tract.as_ref()))
            .flatten();
        if let Some(why) = reach {
            if why == Reach::NotShown && status == "not_graded" {
                repeat_holds::hold_item(&mut item.0, repeat_holds::NOT_SIZED);
                if st.is_some() {
                    graded_none.insert("ATXN8OS".to_owned(), repeat_holds::NOT_SIZED.to_owned());
                }
                continue;
            }
            item.put("clinical_may_act", Value::Bool(true));
        }
        item.put("clinical_status", s(status));
        item.put("clinical_note", s(&note));
        item.put(
            "clinical_citation",
            s("https://www.ncbi.nlm.nih.gov/books/NBK1268/"),
        );
        if st.is_some() && matches!(status, "review" | "uncertain") {
            flagged.push(i);
        }
    }
    // Every chrX record has the same number of counts: the ploidy comes from
    // the one sex ExpansionHunter was given.
    let chrx_not_assessed = loci
        .iter()
        .find_map(|l| l.x_copies)
        .and_then(|copies| chrx_mismatch(copies, &checked_x(c)));
    if chrx_not_assessed.is_some() {
        for (i, l) in loci.iter_mut().enumerate() {
            let own_reason = matches!(
                l.json.0.get("clinical_status"),
                Some(Value::Str(x)) if x == "not_graded"
            );
            if l.x_copies.is_some() && !own_reason {
                hold_chrx(&mut l.json, flagged.contains(&i));
            }
        }
    }
    flagged.sort_unstable();
    let flagged = flagged
        .into_iter()
        .map(|i| {
            let mut item = Obj::new();
            for &k in FLAGGED_FIELDS {
                if let Some(v) = loci[i].json.0.get(k) {
                    item.put(k, v.clone());
                }
            }
            item.val()
        })
        .collect();
    let by_unsorted = by_locus(loci.iter().map(|l| (&l.locus, &l.json)));
    loci.sort_by(|a, b| {
        let rank = |l: &str| {
            EH_LOCI
                .iter()
                .position(|k| *k == l)
                .unwrap_or(EH_LOCI.len())
        };
        rank(&a.locus)
            .cmp(&rank(&b.locus))
            .then_with(|| a.locus.cmp(&b.locus))
    });
    let key_loci = EH_LOCI
        .iter()
        .map(|k| {
            Obj::new()
                .set("locus", s(k))
                .set(
                    "repeat_count",
                    by_unsorted
                        .get(*k)
                        .map_or_else(|| s("not in output"), |l| l.repeat_count.clone()),
                )
                .val()
        })
        .collect();
    let word = |l: &Locus, k: &str| match l.json.0.get(k) {
        Some(Value::Str(x)) => x.clone(),
        _ => String::new(),
    };
    let unsized_: Vec<String> = loci
        .iter()
        .filter(|l| {
            !Sizing::of(&word(l, "sizing")).is_some_and(Sizing::read)
                || word(l, "clinical_note") == repeat_holds::NOT_SIZED
        })
        .map(|l| l.locus.clone())
        .collect();
    let intermediate: Vec<String> = loci
        .iter()
        .filter(|l| !word(l, "zone").is_empty())
        .map(|l| l.locus.clone())
        .collect();
    let readings = readings(c, &by_unsorted, State::Ok, State::Missing, None)?;
    let mut out = Obj::new()
        .set("records", count(tested))
        .set("key_loci", Value::Array(key_loci))
        .set(
            "loci",
            Value::Array(loci.into_iter().map(|l| l.json.val()).collect()),
        )
        .set("stranger", Value::Bool(st.is_some()))
        .set("stranger_outdated", Value::Bool(outdated))
        .set("unsized", strs(&unsized_))
        .set("intermediate", strs(&intermediate))
        .set("readings", readings);
    if let Some(why) = chrx_not_assessed {
        out.put("chrx_not_assessed", s(&why));
    }
    if !short_read_held.is_empty() {
        short_read_held.sort_unstable();
        out.put(
            "short_read_not_assessed",
            s(&format!(
                "Not assessed at {}: short reads can miss an expansion of these repeats, so a usual count does not rule one out. If symptoms or family history fit, a clinical test made for the repeat can.",
                short_read_held.join(", ")
            )),
        );
    }
    if st.is_some() {
        out.put("flagged", Value::Array(flagged));
        out.put("no_status", count(no_status));
        out.put(
            "not_graded",
            Value::Object(
                graded_none
                    .iter()
                    .map(|(k, why)| (k.clone(), s(why)))
                    .collect(),
            ),
        );
    }
    // The grades STRchive does not support are withheld above, per record.
    // The reports withhold them by locus name only in a summary without this.
    out.put("withheld_by_source", Value::Bool(true));
    if strchive {
        out.put(repeat_holds::APPLIED, Value::Bool(true));
        if !wrong_region {
            out.put(repeat_holds::CORRECTED, Value::Bool(true));
        }
    }

    Ok(Some((p, out.val())))
}

/// What a reading needs of a locus: its count, how well it and each of its
/// alleles were sized, and ExpansionHunter's interval for each allele.
#[derive(Debug, Clone)]
struct Sized {
    repeat_count: Value,
    sizing: Option<Sizing>,
    /// One word per allele (`sized/sized`).
    allele_sizing: Value,
    /// REPCI, one interval per allele (`7-7/9-9`).
    ci: Value,
    /// SO as the record gives it, one support type per allele
    /// (`SPANNING/SPANNING`).
    support: Value,
    /// ADSP as the record gives it, the spanning reads of each allele
    /// (`8/9`).
    adsp: Value,
}

/// `{locus: l}` over loci in this order, the last of a name kept.
fn by_locus<'a>(loci: impl Iterator<Item = (&'a String, &'a Obj)>) -> IndexMap<String, Sized> {
    loci.map(|(k, o)| {
        let get = |f: &str| o.0.get(f).cloned().unwrap_or(Value::Null);
        let sizing = match get("sizing") {
            Value::Str(w) => Sizing::of(&w),
            _ => None,
        };
        (
            k.clone(),
            Sized {
                repeat_count: get("repeat_count"),
                sizing,
                allele_sizing: get("allele_sizing"),
                ci: get("ci"),
                support: get("support"),
                adsp: get("adsp"),
            },
        )
    })
    .collect()
}

/// The two counts of a record with two copies, each sized by spanning reads
/// to exactly its count, sorted. The CFTR and UGT1A1 readings say what a
/// genotype does not hold ("no 5T copy"), so they need more than a count:
/// a copy with no support type, an interval wider than its count (`5-7`
/// for 7) or no interval could be another length, and one copy on an
/// autosome is not two copies of that length.
///
/// The record must say so itself for each copy: two `SPANNING` support
/// types and two counts of spanning reads, each at least [`MIN_SPANNING`].
/// The general sizing reads one value as every allele's and takes a
/// missing count or an unknown support type as nothing against the call;
/// for a reading that rules a length out, a value the record does not give
/// for a copy is support that copy does not have.
fn counts(item: Option<&Sized>) -> Option<[i128; 2]> {
    let item = item?;
    let (Value::Str(rc), Value::Str(words), Value::Str(ci)) =
        (&item.repeat_count, &item.allele_sizing, &item.ci)
    else {
        return None;
    };
    if !spanning_support(item) {
        return None;
    }
    let c: Vec<i128> = rc.split('/').map(str_int).collect::<Option<_>>()?;
    let [a, b] = c[..] else {
        return None;
    };
    let words: Vec<&str> = words.split('/').collect();
    if words.len() != 2 || words.iter().any(|w| Sizing::of(w) != Some(Sizing::Sized)) {
        return None;
    }
    let exact = |interval: &str, n: i128| {
        interval
            .split_once('-')
            .is_some_and(|(lo, hi)| str_int(lo) == Some(n) && str_int(hi) == Some(n))
    };
    let ci: Vec<&str> = ci.split('/').collect();
    if ci.len() != 2 || !exact(ci[0], a) || !exact(ci[1], b) {
        return None;
    }
    Some(if a <= b { [a, b] } else { [b, a] })
}

fn text_of(v: &Value) -> String {
    match v {
        Value::Str(x) => x.clone(),
        other => pycompat::value::py_str(other).unwrap_or_default(),
    }
}

/// The record gives each of two copies its own `SPANNING` support type and
/// its own count of spanning reads, at least [`MIN_SPANNING`] ([`counts`]).
fn spanning_support(item: &Sized) -> bool {
    let (Value::Str(support), Value::Str(adsp)) = (&item.support, &item.adsp) else {
        return false;
    };
    let support: Vec<&str> = support.split('/').collect();
    let reads: Vec<&str> = adsp.split('/').collect();
    support.len() == 2
        && support.iter().all(|so| *so == "SPANNING")
        && reads.len() == 2
        && reads
            .iter()
            .all(|n| str_int(n).is_some_and(|n| n >= MIN_SPANNING))
}

/// Why [`counts`] does not read a record: its sizing word, or for a record
/// sized by spanning reads, the copy count, the support or the interval
/// that stops it.
fn sizing_text(item: &Sized) -> String {
    // A record that is read has nothing to explain, even when the line is
    // about the other tract of its locus.
    if item.sizing != Some(Sizing::Sized) || counts(Some(item)).is_some() {
        return item.sizing.map_or("None", Sizing::word).to_owned();
    }
    let copies = match &item.repeat_count {
        Value::Str(rc) => rc.split('/').count(),
        _ => 0,
    };
    if copies != 2 {
        return "one copy, not two".to_owned();
    }
    if !spanning_support(item) {
        return "no spanning reads given for each copy".to_owned();
    }
    match &item.ci {
        Value::Str(ci) if !ci.is_empty() => format!("interval {ci}"),
        _ => "no interval".to_owned(),
    }
}

/// What a section state other than ok says about another step's table.
fn other_state(st: State) -> &'static str {
    match st {
        State::Stale => "from an earlier run",
        State::Failed => "its step failed in the last run",
        State::Unreadable => "unreadable",
        State::Missing => "not run",
        State::Ok => "ok",
    }
}

/// R117H's genotype in step 42's traits table: (genotype, why not read,
/// a note on a table of an earlier run).
fn r117h(c: &Ctx<'_>, state: State) -> (Option<String>, String, String) {
    if matches!(state, State::Failed | State::Unreadable) {
        return (
            None,
            format!("step 42's traits table is {}", other_state(state)),
            String::new(),
        );
    }
    let row = c
        .find1(format!("traits/{}_traits.tsv", c.s()))
        .and_then(|p| table(&p.path, false).ok())
        .and_then(|t| {
            t.rows
                .into_iter()
                .find(|r| r.get("rsid").flatten() == Some(CFTR_R117H))
        });
    let called = row.as_ref().map(|r| {
        (
            super::util::or(r, "status", ""),
            super::util::or(r, "genotype", ""),
        )
    });
    match called {
        Some((st, gt)) if st == "called" => (
            Some(gt),
            String::new(),
            if state == State::Stale {
                " (R117H from step 42's traits table of an earlier run)".into()
            } else {
                String::new()
            },
        ),
        _ => (
            None,
            "no step 42 traits row for rs78655421 was called".into(),
            String::new(),
        ),
    }
}

fn a_copies(gt: &str) -> usize {
    gt.split('/').filter(|x| *x == "A").count()
}

fn cftr(c: &Ctx<'_>, by: &IndexMap<String, Sized>, traits: State) -> Value {
    let out = Obj::new()
        .set("locus", s("CFTR"))
        .set("repeat", s("intron 9 (legacy IVS8) TG and poly-T tract"))
        .set("source", s(CFTR_SOURCE));
    let not_sized = |o: Obj, reading: String| {
        o.set("status", s("not_sized"))
            .set("genotype", s("."))
            .set("phase", s("."))
            .set("reading", s(&reading))
            .val()
    };
    let (Some(tg), Some(t)) = (by.get("CFTR_TG"), by.get("CFTR_T")) else {
        return not_sized(
            out,
            format!(
                "not in step 09's output: {EXTRA_SETUP} adds the tract to the catalog (docs/09-str-expansions.md)."
            ),
        );
    };
    let (Some(a), Some(b)) = (counts(Some(tg)), counts(Some(t))) else {
        return not_sized(
            out,
            format!(
                "ExpansionHunter did not size both tracts (TG {}, {}; poly-T {}, {}): not read.",
                text_of(&tg.repeat_count),
                sizing_text(tg),
                text_of(&t.repeat_count),
                sizing_text(t)
            ),
        );
    };
    let pairs: Vec<String> = if a[0] == a[1] || b[0] == b[1] {
        vec![format!("TG{}-{}T/TG{}-{}T", a[0], b[0], a[1], b[1])]
    } else {
        vec![
            format!("TG{}-{}T/TG{}-{}T", a[0], b[0], a[1], b[1]),
            format!("TG{}-{}T/TG{}-{}T", a[1], b[0], a[0], b[1]),
        ]
    };
    let genotype = if pairs.len() == 1 {
        pairs[0].clone()
    } else {
        format!("TG{}/TG{} {}T/{}T", a[0], a[1], b[0], b[1])
    };
    let ints = |x: [i128; 2]| Value::Array(x.iter().map(|v| Value::Int(*v)).collect());
    let out = out
        .set("status", s("read"))
        .set("genotype", s(&genotype))
        .set("pairings", strs(&pairs))
        .set("tg", ints(a))
        .set("poly_t", ints(b));
    let five = b.iter().filter(|n| **n == 5).count();
    let mut other: Vec<i128> = b
        .iter()
        .copied()
        .filter(|n| !matches!(n, 5 | 7 | 9))
        .collect();
    other.sort_unstable();
    other.dedup();
    let odd = if other.is_empty() {
        String::new()
    } else {
        format!(
            " A poly-T length of {} is none of the usual 5T, 7T and 9T.",
            other
                .iter()
                .map(|n| format!("{n}T"))
                .collect::<Vec<_>>()
                .join(", ")
        )
    };
    let (r117, why, note) = r117h(c, traits);
    let r117_text = s(r117.as_deref().filter(|x| !x.is_empty()).unwrap_or("."));
    if five == 0 {
        let mut line = format!(
            "No 5T copy ({}T/{}T): the tract adds no 5T allele of its own. The poly-T length still matters beside R117H, which is milder and of variable penetrance on a 7T or 9T copy and CF-causing with 5T in cis.",
            b[0], b[1]
        );
        match &r117 {
            None => line += &format!(" R117H was not read ({why})."),
            Some(g) if a_copies(g) == 2 => {
                let copies = if b[0] == b[1] {
                    format!("both {}T copies", b[0])
                } else {
                    format!("both copies ({}T and {}T)", b[0], b[1])
                };
                line += &format!(" R117H ({g}) is read: it sits on {copies}.{note}");
            }
            Some(g) if a_copies(g) > 0 => {
                let copies = if b[0] == b[1] {
                    format!("{}T", b[0])
                } else {
                    format!("{}T or {}T", b[0], b[1])
                };
                line += &format!(
                    " R117H ({g}) is read: with no 5T copy it sits on a {copies} copy.{note}"
                );
            }
            Some(_) => line += &format!(" No R117H copy.{note}"),
        }
        return out
            .set("five_t", Value::Bool(false))
            .set("phase", s("not_needed"))
            .set("r117h", r117_text)
            .set("reading", s(&(line + &odd)))
            .val();
    }
    let tg_text = if pairs.len() == 1 {
        let tgs: Vec<i128> = if a[0] == a[1] { vec![a[0]] } else { a.to_vec() };
        format!(
            "{}{}",
            tgs.iter()
                .map(|x| format!("TG{x}"))
                .collect::<Vec<_>>()
                .join(" and "),
            if five == 1 {
                " on the 5T copy"
            } else {
                " on the 5T copies"
            }
        )
    } else {
        format!(
            "TG{} or TG{} on the 5T copy, not told by the counts ({})",
            a[0],
            a[1],
            pairs.join(" or ")
        )
    };
    let line = format!(
        "5T: {five} copy{} with the 5T poly-T tract, {tg_text}. 5T lowers the splicing of exon 10 and is a variable-penetrance allele: with TG12 or TG13 on the same copy it more often causes CBAVD or another CFTR-related disorder when the other copy carries a CF-causing variant.",
        if five > 1 { "s" } else { "" }
    );
    let (phase, text) = match &r117 {
        None => (
            "not_read",
            format!(" R117H was not read ({why}), so whether it sits on the 5T copy is not known."),
        ),
        Some(g) => {
            let n = a_copies(g);
            let (p, t) = if n == 0 {
                (
                    "not_needed",
                    " No R117H copy: the 5T is read on its own.".to_owned(),
                )
            } else if n == 2 || five == 2 {
                (
                    "in_cis",
                    format!(
                        " R117H ({g}) and 5T share a copy: R117H with 5T in cis is a CF-causing allele of variable penetrance."
                    ),
                )
            } else {
                (
                    "unknown",
                    " One R117H copy and one 5T copy: phase unknown. R117H lies 17.6 kb from the tract, farther than a read pair spans, so whether they share a copy (in cis, a CF-causing allele of variable penetrance) or not (in trans) is not read; testing a parent tells them apart.".to_owned(),
                )
            };
            (p, t + &note)
        }
    };
    out.set("five_t", Value::Bool(true))
        .set("phase", s(phase))
        .set("r117h", r117_text)
        .set("reading", s(&(line + &text + &odd)))
        .val()
}

fn ugt1a1_name(n: i128) -> Option<&'static str> {
    match n {
        6 => Some("*36"),
        7 => Some("*1"),
        8 => Some("*28"),
        9 => Some("*37"),
        _ => None,
    }
}

fn ugt1a1(
    by: &IndexMap<String, Sized>,
    cpic: State,
    ugt1a1_row: Option<&super::CpicUgt1a1>,
) -> Value {
    let out = Obj::new()
        .set("locus", s("UGT1A1"))
        .set("repeat", s("promoter TA repeat"))
        .set("source", s(UGT1A1_SOURCE));
    let not_sized = |o: Obj, reading: String| {
        o.set("status", s("not_sized"))
            .set("genotype", s("."))
            .set("pharmcat", s("."))
            .set("agreement", s("not_compared"))
            .set("reading", s(&reading))
            .val()
    };
    let Some(item) = by.get("UGT1A1") else {
        return not_sized(
            out,
            format!(
                "not in step 09's output: {EXTRA_SETUP} adds the repeat to the catalog (docs/09-str-expansions.md). PharmCAT (step 7) still reads UGT1A1 *28."
            ),
        );
    };
    let Some(cn) = counts(Some(item)) else {
        return not_sized(
            out,
            format!(
                "ExpansionHunter did not size the repeat ({}, {}): not read.",
                text_of(&item.repeat_count),
                sizing_text(item)
            ),
        );
    };
    // The genotype is the TA length of each copy. The repeat is only the
    // promoter: a TA6 copy can still carry a coding allele such as *6
    // (rs4148323), so a star name is the promoter allele, not the haplotype.
    let names: Vec<Option<&str>> = cn.iter().map(|n| ugt1a1_name(*n)).collect();
    let dec = names
        .iter()
        .filter(|n| matches!(n, Some("*28" | "*37")))
        .count();
    let genotype = cn
        .iter()
        .map(|n| format!("TA{}", n - 1))
        .collect::<Vec<_>>()
        .join("/");
    let out = out
        .set("status", s("read"))
        .set("genotype", s(&genotype))
        .set(
            "ta_units",
            Value::Array(cn.iter().map(|v| Value::Int(*v)).collect()),
        );
    let units = format!(
        "{}/{} TA units as ExpansionHunter counts them",
        cn[0], cn[1]
    );
    if names.iter().any(Option::is_none) {
        let reading = format!(
            "{genotype} ({units}): a TA length outside TA5 to TA8 is not a named allele here, so its function is not read and it is not compared with PharmCAT (step 7)."
        );
        return out
            .set("pharmcat", s("."))
            .set("agreement", s("not_compared"))
            .set("reading", s(&reading))
            .val();
    }
    let stars = names
        .iter()
        .flatten()
        .copied()
        .collect::<Vec<_>>()
        .join("/");
    let mut reading = format!("{genotype} ({stars} at the promoter, {units}): ");
    reading += &if dec == 0 {
        "no decreased-function TA allele.".to_owned()
    } else {
        format!(
            "{dec} decreased-function allele{} (*28 and *37 are decreased function).",
            if dec > 1 { "s" } else { "" }
        )
    };
    reading += " The repeat does not read coding alleles such as *6, so it does not tell *1 from *6 on a TA6 copy.";
    let (mut pc, mut agreement) = (".".to_owned(), "not_compared");
    let readable = cpic == State::Ok;
    let row = readable.then_some(ugt1a1_row).flatten();
    let incomplete = row.is_some_and(|r| r.incomplete);
    let undocumented = row.is_some_and(|r| r.undocumented);
    if let Some(row) = row
        && !incomplete
        && !undocumented
        && row.status != "not called"
    {
        let d = pycompat::num::py_strip(&row.diplotype);
        pc = if d.is_empty() {
            ".".into()
        } else {
            d.to_owned()
        };
        let alleles: Vec<&str> = pc.split('/').collect();
        if alleles.len() == 2 && !pc.contains("possible") {
            let n = alleles
                .iter()
                .filter(|a| {
                    a.split(['+', ' ', '[', ']'])
                        .any(|x| x == "*28" || x == "*37")
                })
                .count();
            agreement = if n == dec { "agrees" } else { "differs" };
        }
    }
    let source_note = row
        .and_then(|r| og_clinvar::call_source_review(&r.call_source))
        .map_or_else(String::new, |rev| format!(" ({rev})"));
    let old = if cpic == State::Stale && agreement != "not_compared" {
        " (step 27's table is from an earlier run)"
    } else {
        ""
    };
    reading += &match agreement {
        "agrees" => {
            format!(
                " PharmCAT (step 7) called {pc}: the same number of *28 and *37 copies{old}{source_note}."
            )
        }
        "differs" => format!(
            " PharmCAT (step 7) called {pc}, a different number of *28 and *37 copies{old}{source_note}: read the reads at chr2:233760234 before using either."
        ),
        _ if incomplete => {
            " Not compared with PharmCAT because it did not read all defining positions.".to_owned()
        }
        _ if undocumented => {
            " Not compared with PharmCAT because UGT1A1 has an undocumented PharmCAT variation."
                .to_owned()
        }
        _ if !readable => format!(
            " Not compared with PharmCAT (step 27's table is {}).",
            other_state(cpic)
        ),
        _ => " Not compared with PharmCAT (no unambiguous UGT1A1 call from step 27).".to_owned(),
    };
    out.set("pharmcat", s(&pc))
        .set("agreement", s(agreement))
        .set("reading", s(&reading))
        .val()
}

/// What the counts of the extra repeats mean, and the 5-HTTLPR line no
/// step can test.
fn readings(
    c: &Ctx<'_>,
    by: &IndexMap<String, Sized>,
    traits: State,
    cpic: State,
    ugt1a1_row: Option<&super::CpicUgt1a1>,
) -> Result<Value, String> {
    Ok(Value::Array(vec![
        cftr(c, by, traits),
        ugt1a1(by, cpic, ugt1a1_row),
        Obj::new()
            .set("locus", s("SLC6A4"))
            .set("repeat", s("5-HTTLPR promoter length polymorphism"))
            .set("status", s("not_tested"))
            .set("genotype", s("."))
            .set("reading", s(HTTLPR_READING))
            .set("source", s("Bousman et al. 2023, PMID 37032427"))
            .val(),
    ]))
}

/// The post pass: the readings again, with the traits and CPIC states, over
/// the loci as the section lists them. An error is a reading that could
/// not be made; the section's data is then left as it was.
pub fn post(
    c: &Ctx<'_>,
    v: &mut Value,
    traits: State,
    cpic: State,
    ugt1a1_row: Option<&super::CpicUgt1a1>,
) -> Result<(), String> {
    let Value::Object(m) = v else { return Ok(()) };
    let loci: Vec<(String, Obj)> = match m.get("loci") {
        Some(Value::Array(xs)) => xs
            .iter()
            .filter_map(|x| match x {
                Value::Object(o) => match o.get("locus") {
                    Some(Value::Str(l)) => Some((l.clone(), Obj(o.clone()))),
                    _ => None,
                },
                _ => None,
            })
            .collect(),
        _ => return Ok(()),
    };
    let by = by_locus(loci.iter().map(|(k, o)| (k, o)));
    let r = readings(c, &by, traits, cpic, ugt1a1_row)?;
    m.insert("readings".into(), r);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `key_loci` has its own copy of the count, and `hold_saved` takes the
    /// count off `loci` only. A key locus that gets held needs both.
    #[test]
    fn no_key_locus_is_held() {
        for locus in EH_LOCI {
            let why = repeat_holds::Record {
                locus,
                source: Some("STRchive"),
                chrom: "chr1",
                pos: "1",
                end: Some("2"),
                unit: None,
            }
            .held();
            assert_eq!(why, None, "{locus}: hold_saved must clean `key_loci` first");
        }
    }
}
