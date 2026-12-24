//! The drug guidance PharmCAT's report matched to the sample, and the
//! drug lists of a gene.

use crate::report::{GeneCall, field, list, text, truthy_field};
use crate::status::Status;
use pycompat::json::Value;
use pycompat::text::{lower, split, strip};
use std::collections::{BTreeSet, HashMap};

/// Fallback only: the drugs of a gene when the report itself names none
/// (no `drugs` section or `relatedDrugs`). It holds every gene-drug pair the
/// CPIC API's `pair_view` lists at level A or B, not provisional and with a
/// guideline (queried 2026-12-07; MT-RNR1 names the aminoglycosides as one
/// group). Some rows also name drugs other sources (DPWG, FDA labels) tie
/// to the gene. Source: <https://cpicpgx.org/guidelines/>.
pub const STATIC_DRUGS: &[(&str, &str)] = &[
    ("ABCG2", "rosuvastatin"),
    (
        "CACNA1S",
        "desflurane,enflurane,halothane,isoflurane,methoxyflurane,sevoflurane,succinylcholine",
    ),
    ("CFTR", "ivacaftor"),
    ("CYP2B6", "efavirenz,sertraline"),
    (
        "CYP2C19",
        "clopidogrel,voriconazole,escitalopram,citalopram,sertraline,amitriptyline,clomipramine,doxepin,imipramine,trimipramine,lansoprazole,omeprazole,pantoprazole,dexlansoprazole",
    ),
    (
        "CYP2C9",
        "warfarin,phenytoin,flurbiprofen,celecoxib,ibuprofen,lornoxicam,meloxicam,piroxicam,tenoxicam,siponimod,fosphenytoin,fluvastatin",
    ),
    (
        "CYP2D6",
        "codeine,tramadol,hydrocodone,oxycodone,amitriptyline,clomipramine,desipramine,doxepin,imipramine,nortriptyline,trimipramine,fluvoxamine,paroxetine,atomoxetine,ondansetron,tropisetron,tamoxifen,eliglustat,metoprolol,venlafaxine,vortioxetine",
    ),
    ("CYP3A5", "tacrolimus"),
    ("CYP4F2", "warfarin"),
    ("DPYD", "fluorouracil,capecitabine,tegafur"),
    (
        "G6PD",
        "rasburicase,dapsone,chloroquine,primaquine,nitrofurantoin,methylene-blue,pegloticase,tafenoquine,toluidine-blue",
    ),
    // CPIC bases its oxcarbazepine advice on HLA-B*15:02 only.
    ("HLA-A", "carbamazepine"),
    (
        "HLA-B",
        "abacavir,carbamazepine,oxcarbazepine,phenytoin,allopurinol,fosphenytoin",
    ),
    ("IFNL3", "peginterferon-alfa-2a,peginterferon-alfa-2b"),
    ("MT-RNR1", "aminoglycosides"),
    ("NAT2", "hydralazine"),
    ("NUDT15", "azathioprine,mercaptopurine,thioguanine"),
    (
        "RYR1",
        "desflurane,enflurane,halothane,isoflurane,methoxyflurane,sevoflurane,succinylcholine",
    ),
    (
        "SLCO1B1",
        "simvastatin,atorvastatin,rosuvastatin,pravastatin,pitavastatin,fluvastatin,lovastatin",
    ),
    ("TPMT", "azathioprine,mercaptopurine,thioguanine"),
    ("UGT1A1", "atazanavir,belinostat,irinotecan"),
    ("VKORC1", "warfarin"),
];

/// The fallback drugs of `gene`, comma separated.
/// A line shown under a gene's fallback drugs when one of them has no CPIC
/// recommendation: the generic action line points to CPIC.
pub const STATIC_NOTES: &[(&str, &str)] = &[(
    "DPYD",
    "tegafur: CPIC gives no tegafur recommendation; see the DPWG DPYD guideline (https://pmc.ncbi.nlm.nih.gov/articles/PMC7080718/)",
)];

pub fn static_drugs(gene: &str) -> Option<&'static str> {
    STATIC_DRUGS
        .iter()
        .find(|(g, _)| *g == gene)
        .map(|(_, d)| *d)
}

/// A guidance source, in the order they are listed.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Source {
    Cpic,
    Dpwg,
    FdaLabel,
    FdaAssociation,
    /// Any other source, by its key in the report.
    Other(String),
}

impl Source {
    /// The source of a key of the report's `drugs` section.
    pub fn of(key: &str) -> Source {
        if key.starts_with("CPIC") {
            Source::Cpic
        } else if key.starts_with("DPWG") {
            Source::Dpwg
        } else if key.starts_with("FDA Label") {
            Source::FdaLabel
        } else if key.starts_with("FDA PGx") || key == "FDA association" {
            Source::FdaAssociation
        } else if key == "FDA label" {
            // A key spelled as a short name is that source.
            Source::FdaLabel
        } else {
            Source::Other(key.to_owned())
        }
    }

    /// The short name the text uses.
    pub fn name(&self) -> &str {
        match self {
            Source::Cpic => "CPIC",
            Source::Dpwg => "DPWG",
            Source::FdaLabel => "FDA label",
            Source::FdaAssociation => "FDA association",
            Source::Other(k) => k,
        }
    }

    /// The listing order: the four named sources, then every other one.
    fn rank(&self) -> u8 {
        match self {
            Source::Cpic => 0,
            Source::Dpwg => 1,
            Source::FdaLabel => 2,
            Source::FdaAssociation => 3,
            Source::Other(_) => 4,
        }
    }
}

/// One drug annotation of the report, for one gene. PharmCAT lists an
/// annotation for every diplotype the sample may have; `labels` and
/// `phenotype` say which diplotypes of the gene it is for.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Guidance {
    pub drug: String,
    pub source: Source,
    pub class: String,
    /// Population or indication named by PharmCAT, empty when unspecified.
    pub population: String,
    /// The recommendation as plain text, its whitespace collapsed.
    pub rec: String,
    /// The gene's diplotype labels the annotation names.
    pub labels: BTreeSet<String>,
    /// The phenotype the annotation gives the gene, or "".
    pub phenotype: String,
    /// Other genes the recommendation depends on (for example NUDT15 on a
    /// TPMT thiopurine row), with the diplotype labels and phenotype the
    /// annotation gives each one. Filtered by PharmCAT's applicable-implication
    /// rule so non-applicable genes are excluded.
    pub co_genes: Vec<CoGene>,
    /// PharmCAT's caveats on the drug for this source (`messages` of the
    /// drug), as plain text; those PharmCAT ties to another gene are left out.
    pub messages: Vec<String>,
}

/// Another gene a multi-gene annotation depends on, with the diplotype labels
/// and the phenotype it gives that gene.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CoGene {
    pub gene: String,
    pub labels: BTreeSet<String>,
    pub phenotype: String,
}

impl Guidance {
    /// The fields that distinguish recommendations in the report.
    fn shown(&self) -> (&str, &Source, &str, &str, &str) {
        (
            &self.drug,
            &self.source,
            &self.class,
            &self.population,
            &self.rec,
        )
    }
}

/// The guidance of each gene, best source first, then by drug name.
pub type GuidanceMap = HashMap<String, Vec<Guidance>>;

/// `" ".join(s.split())`.
/// CPIC's population codes in words, for a lowercased code. The HLA rows
/// for carbamazepine, oxcarbazepine, phenytoin and fosphenytoin differ only
/// by whether the person has taken the drug: "do not use" for a person who
/// never took it, "cautiously consider" after more than 3 months without a
/// skin reaction (CPIC HLA guideline, Phillips 2017; Karnes 2021). The
/// caller keeps the code itself in brackets after the words.
fn population_words(code: &str) -> Option<&'static str> {
    Some(match code {
        "cbz naive" => "never taken carbamazepine",
        "oxc naive" => "never taken oxcarbazepine",
        "pht naive" => "never taken phenytoin or fosphenytoin",
        "cbz use >3mos" | "cbz use >3 mos" => {
            "taken carbamazepine for more than 3 months without a skin reaction"
        }
        "oxc use >3mos" | "oxc use >3 mos" => {
            "taken oxcarbazepine for more than 3 months without a skin reaction"
        }
        "pht use >3mos" | "pht use >3 mos" => {
            "taken phenytoin or fosphenytoin for more than 3 months without a skin reaction"
        }
        "cbz-no alternatives" => "never taken carbamazepine, and no alternative drug available",
        "child >40kg_adult" => "adults and children over 40 kg",
        "pediatrics" => "children",
        _ => return None,
    })
}

pub fn collapse(s: &str) -> String {
    split(s, None, None).join(" ")
}

/// The report's own `drugs` section, per gene.
pub fn drug_guidance(data: &Value) -> GuidanceMap {
    let mut out: GuidanceMap = HashMap::new();
    let Some(Value::Object(drugs)) = field(data, "drugs") else {
        return out;
    };
    for (src_key, by_drug) in drugs {
        let Value::Object(by_drug) = by_drug else {
            continue;
        };
        let source = Source::of(src_key);
        for (drug_name, rep) in by_drug {
            if !matches!(rep, Value::Object(_)) {
                continue;
            }
            let drug = truthy_field(rep, "name").map_or_else(|| drug_name.clone(), text);
            let messages = drug_messages(rep);
            for gl in list(rep, "guidelines") {
                for ann in list(gl, "annotations") {
                    if !matches!(ann, Value::Object(_)) {
                        continue;
                    }
                    add_annotation(&mut out, ann, &drug, &source, &messages);
                }
            }
        }
    }
    for entries in out.values_mut() {
        // A stable sort: equal keys keep the report's order.
        entries.sort_by_cached_key(|e| (e.source.rank(), lower(&e.drug)));
    }
    out
}

/// The drug's `messages`: (the gene PharmCAT ties each to, or "", the
/// message as plain text), each once.
fn drug_messages(rep: &Value) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    for m in list(rep, "messages") {
        let Some(msg) = truthy_field(m, "message").map(text) else {
            continue;
        };
        let msg = collapse(&decode_entities(&strip_tags(&msg)));
        let gene = field(m, "matches")
            .and_then(|x| truthy_field(x, "gene"))
            .map(text)
            .unwrap_or_default();
        if !msg.is_empty() && !out.iter().any(|(g, t)| *g == gene && *t == msg) {
            out.push((gene, msg));
        }
    }
    out
}

fn add_annotation(
    out: &mut GuidanceMap,
    ann: &Value,
    drug: &str,
    source: &Source,
    messages: &[(String, String)],
) {
    let phen = match truthy_field(ann, "phenotypes") {
        Some(Value::Object(p)) => Some(p),
        _ => None,
    };
    let mut labels: Vec<(String, BTreeSet<String>)> = Vec::new();
    for gt in list(ann, "genotypes") {
        for dp in list(gt, "diplotypes") {
            let Some(gene) = truthy_field(dp, "gene") else {
                continue;
            };
            let gene = text(gene);
            let label = truthy_field(dp, "label").map(text).unwrap_or_default();
            match labels.iter_mut().find(|(g, _)| *g == gene) {
                Some((_, set)) => {
                    set.insert(label);
                }
                None => labels.push((gene, BTreeSet::from([label]))),
            }
        }
    }
    // Strip literal tags before decoding so comparisons stay in the text.
    let rec = truthy_field(ann, "drugRecommendation")
        .map(text)
        .map(|s| collapse(&decode_entities(&strip_tags(&s))))
        .unwrap_or_default();
    let class = truthy_field(ann, "classification")
        .map(text)
        .map(|class| class.trim().to_owned())
        .unwrap_or_default();
    let population = match field(ann, "population") {
        Some(Value::Str(value)) => {
            let value = collapse(&decode_entities(&strip_tags(value)));
            match lower(&value).as_str() {
                "n/a" | "na" | "unspecified" | "not specified" | "unknown" | "-" => String::new(),
                "cvi acs pci" => "cardiovascular indications with ACS and/or PCI".to_owned(),
                "cvi non-acs non-pci" => "cardiovascular indications without ACS or PCI".to_owned(),
                "nvi" => "neurovascular indications".to_owned(),
                code => match population_words(code) {
                    Some(words) => format!("{words} [{value}]"),
                    None => value,
                },
            }
        }
        _ => String::new(),
    };
    let mut genes: Vec<&str> = phen
        .map(|p| p.keys().map(String::as_str).collect())
        .unwrap_or_default();
    for (g, _) in &labels {
        if !genes.contains(&g.as_str()) {
            genes.push(g);
        }
    }
    let phenotype_of = |gene: &str| {
        phen.and_then(|p| p.get(gene))
            .filter(|v| pycompat::value::truthy(v))
            .map(text)
            .unwrap_or_default()
    };
    let labels_of = |gene: &str| {
        labels
            .iter()
            .find(|(g, _)| g == gene)
            .map(|(_, s)| s.clone())
            .unwrap_or_default()
    };
    let mut dependencies: BTreeSet<String> = genes.iter().map(|g| (*g).to_owned()).collect();
    // PharmCAT can list an undetermined diplotype for a gene that has no
    // implication for this recommendation (HLA-A in some carbamazepine rows).
    for (gene, diplotypes) in &labels {
        if diplotypes.iter().all(|label| undetermined_diplotype(label))
            && !has_implication(ann, gene)
        {
            dependencies.remove(gene);
        }
    }
    for gene in &genes {
        if !labels.iter().any(|(g, _)| g == gene)
            && unknown(&phenotype_of(gene))
            && !has_implication(ann, gene)
        {
            dependencies.remove(*gene);
        }
    }
    for gene in &genes {
        let co_genes = genes
            .iter()
            .filter(|other| *other != gene && dependencies.contains(**other))
            .map(|other| CoGene {
                gene: (*other).to_owned(),
                labels: labels_of(other),
                phenotype: phenotype_of(other),
            })
            .collect();
        let entry = Guidance {
            drug: drug.to_owned(),
            source: source.clone(),
            class: class.clone(),
            population: population.clone(),
            rec: rec.clone(),
            labels: labels_of(gene),
            phenotype: phenotype_of(gene),
            co_genes,
            messages: messages
                .iter()
                .filter(|(g, _)| g.is_empty() || g == gene)
                .map(|(_, m)| m.clone())
                .collect(),
        };
        let entries = out.entry((*gene).to_owned()).or_default();
        if !entries.contains(&entry) {
            entries.push(entry);
        }
    }
}

fn undetermined_diplotype(label: &str) -> bool {
    let label = label.trim();
    label.eq_ignore_ascii_case("n/a")
        || label.split('/').all(|allele| {
            matches!(
                lower(allele.trim()).as_str(),
                "unknown" | "undetermined" | "indeterminate" | "no result" | "?"
            )
        })
}

fn has_implication(ann: &Value, gene: &str) -> bool {
    list(ann, "implications").iter().any(|item| {
        let Value::Str(item) = item else {
            return false;
        };
        item.split_once(':').is_some_and(|(name, implication)| {
            let implication = implication.trim();
            name.trim() == gene
                && !implication.is_empty()
                && !implication.eq_ignore_ascii_case("n/a")
        })
    })
}

/// Drops guidance that depends on a withdrawn call from every other gene.
/// For example, CPIC phenytoin guidance under CYP2C9 depends on HLA-B.
/// The withdrawn genes keep their own entries so the report can still name
/// the drugs they affect.
pub fn withdraw_dependent(guidance: &mut GuidanceMap, withdrawn: &BTreeSet<String>) {
    for (gene, entries) in guidance.iter_mut() {
        if withdrawn.contains(gene) {
            continue;
        }
        entries.retain(|e| !e.co_genes.iter().any(|co| withdrawn.contains(&co.gene)));
    }
}

/// A label or phenotype PharmCAT gives a gene it has no result for, such
/// as `Unknown/Unknown`: the recommendation then assumes nothing about it.
fn unknown(value: &str) -> bool {
    let value = lower(strip(value, None));
    value.is_empty()
        || matches!(
            value.as_str(),
            "no result" | "n/a" | "indeterminate" | "undetermined" | "?"
        )
        || value.split('/').all(|part| {
            matches!(
                part.trim(),
                "unknown" | "undetermined" | "indeterminate" | "no result" | "?"
            )
        })
}

/// Why a recommendation does not hold for this sample: each applicable
/// co-gene in `entry.co_genes` whose call in this report does not establish
/// the genotype the recommendation depends on. A thiopurine recommendation
/// is for a TPMT and a NUDT15 genotype together, so it must not stand under
/// TPMT while NUDT15 is incomplete, unresolved, not called or another
/// genotype. An empty list means every applicable co-gene matches.
/// `held` names the applicable co-genes whose outside call the current step
/// 36 table or saved summary does not verify, and why.
pub fn unresolved_co_genes_held(
    entry: &Guidance,
    calls: &[GeneCall],
    held: &HashMap<String, String>,
) -> Vec<String> {
    let mut out = Vec::new();
    // CPIC's warfarin rows name three genes and give no recommendation text:
    // there is nothing to hold, and the drug stays listed with its notes.
    if entry.rec.is_empty() {
        return out;
    }
    for co in &entry.co_genes {
        let gene = &co.gene;
        if let Some(why) = held.get(gene) {
            out.push(format!("{gene}, whose outside call {why}"));
            continue;
        }
        let Some(call) = calls.iter().find(|c| c.gene == *gene) else {
            out.push(format!("{gene}, which this report does not call"));
            continue;
        };
        let labels: BTreeSet<&str> = co
            .labels
            .iter()
            .map(String::as_str)
            .filter(|l| !unknown(l))
            .collect();
        let phenotype = strip(&co.phenotype, None);
        let phenotype = if unknown(phenotype) { "" } else { phenotype };
        let reason = match call.status() {
            Status::NotCalled | Status::Unclear => {
                Some(format!("{gene}, which is not called here"))
            }
            Status::Ambiguous => Some(format!(
                "{gene}, which has more than one possible result here"
            )),
            // Not only Status::Incomplete: a call that already names a changed
            // function is NonNormal, and an unread position can still hide a
            // second changed allele (NUDT15 *1/*2 that is *2/*3).
            _ if call.incomplete() => Some(format!(
                "{gene}, which is incomplete here (positions not read: {})",
                call.unread.join(", ")
            )),
            _ if !labels.is_empty() && !call.labels.is_empty() => (!call.labels.iter().all(|l| labels.contains(l.as_str())))
                .then(|| {
                    format!(
                        "{gene}, which is called {} here, another genotype than the one this recommendation is for",
                        call.diplotype
                    )
                }),
            _ if !phenotype.is_empty() => (!call
                .phenotype
                .split(';')
                .any(|p| lower(strip(p, None)) == lower(phenotype)))
            .then(|| {
                format!(
                    "{gene}, which is {} here, not the {phenotype} this recommendation is for",
                    call.phenotype
                )
            }),
            // The row names a genotype, and the call gives none to compare.
            _ if !labels.is_empty() => Some(format!("{gene}, which has no genotype here")),
            _ => None,
        };
        out.extend(reason);
    }
    out
}

/// Guidance shared by every possible diplotype, and guidance that differs
/// among the possibilities.
pub struct MatchedGuidance<'a> {
    pub common: Vec<&'a Guidance>,
    pub varying: Vec<&'a Guidance>,
}

/// For each drug and source, prefer entries naming the diplotype.
/// Otherwise use entries that match the phenotype and name no diplotype.
fn matching_label<'a>(call: &GeneCall, label: &str, entries: &'a [Guidance]) -> Vec<&'a Guidance> {
    let exact: BTreeSet<_> = entries
        .iter()
        .filter(|e| e.labels.contains(label))
        .map(|e| (&e.source, lower(&e.drug)))
        .collect();
    let called: Vec<&str> = call
        .phenotype
        .split(';')
        .map(|p| strip(p, None))
        .filter(|p| !p.is_empty())
        .collect();
    entries
        .iter()
        .filter(|e| {
            e.labels.contains(label)
                || (e.labels.is_empty()
                    && !e.phenotype.is_empty()
                    && called.contains(&strip(&e.phenotype, None))
                    && !exact.contains(&(&e.source, lower(&e.drug))))
        })
        .collect()
}

/// Recommendations must apply to every diplotype the report could have called.
pub fn matching<'a>(call: &GeneCall, entries: &'a [Guidance]) -> MatchedGuidance<'a> {
    let mut matches = call
        .labels
        .iter()
        .map(|label| matching_label(call, label, entries));
    let first = matches.next().unwrap_or_default();
    if call.labels.len() <= 1 {
        return MatchedGuidance {
            common: first,
            varying: Vec::new(),
        };
    }

    let mut shared: BTreeSet<_> = first.into_iter().map(Guidance::shown).collect();
    let mut applicable = shared.clone();
    for rows in matches {
        let shown: BTreeSet<_> = rows.into_iter().map(Guidance::shown).collect();
        shared.retain(|row| shown.contains(row));
        applicable.extend(shown);
    }
    let (common, varying) = entries
        .iter()
        .filter(|entry| applicable.contains(&entry.shown()))
        .partition(|entry| shared.contains(&entry.shown()));
    MatchedGuidance { common, varying }
}

/// `re.sub(r"<[^>]+>", " ", s)`: each HTML tag becomes a space.
fn strip_tags(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(i) = rest.find('<') {
        let after = &rest[i + 1..];
        match after.find('>') {
            Some(j) if j > 0 => {
                out.push_str(&rest[..i]);
                out.push(' ');
                rest = &after[j + 1..];
            }
            _ => {
                out.push_str(&rest[..=i]);
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// Decode one layer of the five entities PharmCAT uses in recommendations.
fn decode_entities(s: &str) -> String {
    const ENTITIES: [(&str, char); 5] = [
        ("lt;", '<'),
        ("gt;", '>'),
        ("amp;", '&'),
        ("quot;", '"'),
        ("#39;", '\''),
    ];
    let mut parts = s.split('&');
    let mut out = String::with_capacity(s.len());
    out.push_str(parts.next().unwrap_or_default());
    for part in parts {
        let entity = ENTITIES
            .iter()
            .find_map(|(name, decoded)| part.strip_prefix(name).map(|rest| (*decoded, rest)));
        let (decoded, rest) = entity.unwrap_or(('&', part));
        out.push(decoded);
        out.push_str(rest);
    }
    out
}

/// CPIC's NAT2 hydralazine doses (Table 2 of its 2025 guideline) cover
/// oral hydralazine in adults with resistant hypertension; PharmCAT labels
/// them `general`.
const HYDRALAZINE_SCOPE: &str = "        These doses are CPIC's for oral hydralazine in adults with resistant hypertension. \
    CPIC found too little evidence for NAT2-based dosing in heart failure \
    (https://doi.org/10.1002/cpt.70071).";

const RECOMMENDATION_CREDIT: &str = "      Recommendation text from CPIC (https://cpicpgx.org/, CC0 1.0) via PharmCAT. \
    PharmCAT also carries PharmGKB (ClinPGx) content under CC BY-SA 4.0 \
    (https://creativecommons.org/licenses/by-sa/4.0/).";

/// The drugs of a gene: PharmCAT's links, else the fallback table, else
/// those its guidance names; each once.
pub fn gene_drugs(
    gene: &str,
    guidance: &GuidanceMap,
    related: &HashMap<String, Vec<String>>,
) -> Vec<String> {
    let names: Vec<String> = match related.get(gene) {
        Some(r) => r.clone(),
        None => match static_drugs(gene) {
            Some(s) => s.split(',').map(str::to_owned).collect(),
            None => guidance
                .get(gene)
                .map(|g| g.iter().map(|e| e.drug.clone()).collect())
                .unwrap_or_default(),
        },
    };
    let mut out: Vec<String> = Vec::with_capacity(names.len());
    for n in names {
        if !out.contains(&n) {
            out.push(n);
        }
    }
    out
}

impl<'a> MatchedGuidance<'a> {
    /// The common rows, each text once, with what holds it back
    /// ([`unresolved_co_genes_held`]; empty when it applies). Rows that read
    /// the same can depend on different co-gene genotypes: the first that
    /// applies stands for them, and the first of all only when none does.
    pub fn common_rows(
        &self,
        calls: &[GeneCall],
        held: &HashMap<String, String>,
    ) -> Vec<(&'a Guidance, Vec<String>)> {
        let mut rows: Vec<(&'a Guidance, Vec<String>)> = Vec::new();
        for &entry in &self.common {
            let same = rows
                .iter_mut()
                .find(|(row, _)| row.shown() == entry.shown());
            if same.as_ref().is_some_and(|(_, why)| why.is_empty()) {
                continue;
            }
            let why = unresolved_co_genes_held(entry, calls, held);
            match same {
                Some(row) if why.is_empty() => *row = (entry, why),
                Some(_) => {}
                None => rows.push((entry, why)),
            }
        }
        rows
    }

    /// An unscoped row must also be checked against recommendations that
    /// apply to only some of the possible diplotypes.
    pub fn unscoped_conflict(&self, entry: &Guidance) -> bool {
        entry.population.is_empty()
            && self.common.iter().chain(&self.varying).any(|other| {
                other.source == entry.source
                    && other.drug.eq_ignore_ascii_case(&entry.drug)
                    && (other.class != entry.class || other.rec != entry.rec)
            })
    }
}

pub fn varying_guidance_note(entry: &Guidance) -> String {
    format!(
        "{} guidance for {} differs among the possible diplotypes. See the PharmCAT report and the original guidance.",
        entry.source.name(),
        entry.drug,
    )
}

/// PharmCAT's caveats on `drug` from every source of the gene's guidance,
/// best source first, each once.
pub fn drug_notes<'g>(all: &'g [Guidance], drug: &str) -> Vec<&'g str> {
    let mut seen = BTreeSet::new();
    all.iter()
        .filter(|e| e.drug.eq_ignore_ascii_case(drug))
        .flat_map(|e| &e.messages)
        .map(String::as_str)
        .filter(|m| seen.insert(*m))
        .collect()
}

/// The note lines of `drug`, leaving out a note already shown under the same
/// drug: the same caveat on two drugs shows under each.
fn message_lines<'g>(
    all: &'g [Guidance],
    drug: &str,
    shown: &mut BTreeSet<(String, &'g str)>,
) -> Vec<String> {
    drug_notes(all, drug)
        .into_iter()
        .filter(|m| shown.insert((drug.to_lowercase(), m)))
        .map(|m| format!("        PharmCAT note: {m}"))
        .collect()
}

/// The lines that list a gene's medications, best source first: CPIC's
/// matched recommendations with their populations, then drugs other sources name.
pub fn drug_lines(
    call: &GeneCall,
    calls: &[GeneCall],
    guidance: &GuidanceMap,
    related: &HashMap<String, Vec<String>>,
) -> Vec<String> {
    let gene = &call.gene;
    let all = guidance.get(gene).map_or(&[][..], Vec::as_slice);
    let matched = matching(call, all);
    if !matched.common.is_empty() || !matched.varying.is_empty() {
        let entries = &matched.common;
        let mut lines = vec!["    Drugs with guidance in this PharmCAT report:".to_owned()];
        // PharmCAT's caveats on a drug, from every source, each once per drug.
        let mut shown_messages: BTreeSet<(String, &str)> = BTreeSet::new();
        let mut shown_drugs = BTreeSet::new();
        let mut unscoped_drugs = BTreeSet::new();
        let mut held = BTreeSet::new();
        let mut has_recommendation = false;
        for (e, unresolved) in matched.common_rows(calls, &HashMap::new()) {
            if e.source != Source::Cpic {
                continue;
            }
            shown_drugs.insert(e.drug.as_str());
            if matched.unscoped_conflict(e) {
                if unscoped_drugs.insert(e.drug.as_str()) {
                    lines.push(format!(
                        "      - {} [CPIC]: Matching rows differ and this report does not identify every population or indication. See the PharmCAT HTML report and the current CPIC guideline (https://www.clinpgx.org/cpic/guidelines).",
                        e.drug
                    ));
                    lines.extend(message_lines(all, &e.drug, &mut shown_messages));
                }
                continue;
            }
            if !unresolved.is_empty() {
                let line = format!(
                    "      - {} [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on {}. See the PharmCAT HTML report.",
                    e.drug,
                    unresolved.join("; ")
                );
                if held.insert(line.clone()) {
                    lines.push(line);
                    lines.extend(message_lines(all, &e.drug, &mut shown_messages));
                }
                continue;
            }
            let class = if !e.class.is_empty() && e.class != "Unspecified" {
                format!(", {}", e.class)
            } else {
                String::new()
            };
            let mut head = format!("      - {} [CPIC{class}]", e.drug);
            // CPIC's `general` names no indication: printed, it reads as
            // if the row applied to every use of the drug.
            if !e.population.is_empty() && !e.population.eq_ignore_ascii_case("general") {
                head.push_str(&format!(" ({})", e.population));
            }
            if !e.rec.is_empty() {
                // whole: a cut loses dose qualifiers at the end
                head.push_str(": ");
                head.push_str(&e.rec);
                has_recommendation = true;
            }
            lines.push(head);
            if gene == "NAT2" && e.drug.eq_ignore_ascii_case("hydralazine") && !e.rec.is_empty() {
                lines.push(HYDRALAZINE_SCOPE.to_owned());
            }
            lines.extend(message_lines(all, &e.drug, &mut shown_messages));
        }
        if has_recommendation {
            lines.push(RECOMMENDATION_CREDIT.to_owned());
        }
        let others: BTreeSet<&str> = entries
            .iter()
            .filter(|e| e.source != Source::Cpic && !shown_drugs.contains(e.drug.as_str()))
            .map(|e| e.drug.as_str())
            .collect();
        if !others.is_empty() {
            let srcs: BTreeSet<(u8, &str)> = entries
                .iter()
                .filter(|e| e.source != Source::Cpic)
                .map(|e| (e.source.rank(), e.source.name()))
                .collect();
            let srcs: Vec<&str> = srcs.into_iter().map(|(_, n)| n).collect();
            lines.push(format!(
                "      also named by {}: {}",
                srcs.join(", "),
                others.iter().copied().collect::<Vec<_>>().join(", ")
            ));
            for drug in others {
                for note in message_lines(all, drug, &mut shown_messages) {
                    lines.push(note.replacen(
                        "PharmCAT note:",
                        &format!("PharmCAT note on {drug}:"),
                        1,
                    ));
                }
            }
        }
        let mut varying_drugs = BTreeSet::new();
        for entry in &matched.varying {
            if varying_drugs.insert((&entry.source, entry.drug.as_str())) {
                lines.push(format!("      - {}", varying_guidance_note(entry)));
                lines.extend(message_lines(all, &entry.drug, &mut shown_messages));
            }
        }
        return lines;
    }
    if let Some(r) = related.get(gene) {
        return vec![format!(
            "    Drugs PharmCAT links to {gene} (no matched guidance text in the report): {}",
            r.join(", ")
        )];
    }
    if let Some(s) = static_drugs(gene) {
        let mut lines = vec![format!(
            "    Drugs (pipeline fallback table; the report names none): {}",
            s.replace(',', ", ")
        )];
        lines.extend(
            STATIC_NOTES
                .iter()
                .filter(|(g, _)| *g == gene)
                .map(|(_, note)| format!("      {note}")),
        );
        return lines;
    }
    vec![format!(
        "    NOTE: {gene} has a non-normal phenotype but is not in the drug table; see the PharmCAT HTML report."
    )]
}

/// Where the phenotype of a gene came from when [`drug_level_phenotype`]
/// gave it.
pub const INDETERMINATE_NOTE: &str =
    "gene level Indeterminate; phenotype from PharmCAT's drug annotations";

/// The phenotype PharmCAT's drug annotations give a called gene whose only
/// gene-level phenotype is Indeterminate, when they all give the same one.
///
/// PharmCAT can leave a gene Indeterminate at gene level while the
/// annotations of its drugs assign it a phenotype; without this the two
/// levels of one report disagree. Annotations for any of the gene's
/// possible diplotypes are used when there are any, else every annotation
/// of the gene, so diplotypes PharmCAT cannot tell apart must agree. An
/// annotation that says Indeterminate, No Result or n/a disagrees; one with
/// no phenotype for the gene says nothing. Several possible diplotypes must
/// also get the same guidance before this fallback infers their phenotype.
pub fn drug_level_phenotype(call: &GeneCall, guidance: &GuidanceMap) -> Option<String> {
    if !call.called || call.ambiguous() || lower(strip(&call.phenotype, None)) != "indeterminate" {
        return None;
    }
    let entries = guidance.get(&call.gene).map_or(&[][..], Vec::as_slice);
    let per_label: Vec<BTreeSet<_>> = call
        .labels
        .iter()
        .map(|label| {
            entries
                .iter()
                .filter(|e| e.labels.contains(label))
                .map(Guidance::shown)
                .collect()
        })
        .collect();
    if per_label.iter().any(|g| *g != per_label[0]) {
        return None;
    }
    let for_labels: Vec<&Guidance> = entries
        .iter()
        .filter(|e| call.labels.iter().any(|l| e.labels.contains(l)))
        .collect();
    let used: Vec<&Guidance> = if for_labels.is_empty() {
        entries.iter().collect()
    } else {
        for_labels
    };
    let names: BTreeSet<&str> = used
        .iter()
        .map(|e| strip(&e.phenotype, None))
        .filter(|p| !p.is_empty())
        .collect();
    let [name] = names.into_iter().collect::<Vec<_>>()[..] else {
        return None;
    };
    (!matches!(lower(name).as_str(), "indeterminate" | "no result" | "n/a"))
        .then(|| name.to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_hla_a_fallback_names_carbamazepine_only() {
        // CPIC 2017: HLA-A*31:01 guides carbamazepine; its oxcarbazepine
        // recommendation rests on HLA-B*15:02, and evidence for HLA-A*31:01
        // with oxcarbazepine is insufficient.
        assert_eq!(static_drugs("HLA-A"), Some("carbamazepine"));
        assert!(static_drugs("HLA-B").is_some_and(|d| d.split(',').any(|x| x == "oxcarbazepine")));
    }

    #[test]
    fn tags_become_spaces() {
        assert_eq!(strip_tags("a<b>c</b>d"), "a c d");
        assert_eq!(strip_tags("a <> b"), "a <> b");
        assert_eq!(strip_tags("x<a<b>y"), "x y");
        assert_eq!(strip_tags("no close <here"), "no close <here");
    }

    #[test]
    fn sources_rank_cpic_first() {
        let mut s = [
            Source::of("FDA PGx Association"),
            Source::of("CPIC Guideline Annotation"),
            Source::of("DPWG Guideline Annotation"),
            Source::of("FDA Label Annotation"),
        ];
        s.sort_by_key(Source::rank);
        let names: Vec<&str> = s.iter().map(Source::name).collect();
        assert_eq!(names, ["CPIC", "DPWG", "FDA label", "FDA association"]);
        assert_eq!(Source::of("Other").name(), "Other");
    }

    #[test]
    fn a_co_gene_without_a_genotype_or_a_clear_call_does_not_pass_the_check() {
        let entry = |phenotype: &str| Guidance {
            drug: "azathioprine".into(),
            source: Source::of("CPIC Guideline Annotation"),
            class: "Strong".into(),
            population: String::new(),
            rec: "Synthetic joint recommendation.".into(),
            labels: BTreeSet::from(["*1/*3A".to_owned()]),
            phenotype: "Intermediate Metabolizer".into(),
            co_genes: vec![CoGene {
                gene: "NUDT15".into(),
                labels: BTreeSet::from(["*1/*1".to_owned()]),
                phenotype: phenotype.into(),
            }],
            messages: Vec::new(),
        };
        let normal = "Normal Metabolizer";
        let call = |phenotype: &str| {
            GeneCall::single("NUDT15".into(), "*1/*1".into(), phenotype.into(), true)
        };
        let held = |phenotype: &str, c: GeneCall| {
            unresolved_co_genes_held(&entry(phenotype), &[c], &HashMap::new())
        };
        // Control: the genotype the row is for.
        assert!(held(normal, call(normal)).is_empty());
        // No label to compare: the phenotype decides, and with none in the
        // row nothing shows that the genotype is the one it is for.
        let bare = |phenotype: &str| GeneCall {
            labels: Vec::new(),
            ..call(phenotype)
        };
        assert!(held(normal, bare(normal)).is_empty());
        assert_eq!(
            held(normal, bare("Poor Metabolizer")),
            [
                "NUDT15, which is Poor Metabolizer here, not the Normal Metabolizer this recommendation is for"
            ]
        );
        assert_eq!(
            held("", bare(normal)),
            ["NUDT15, which has no genotype here"]
        );
        // An outside call its tool could not settle is no call.
        let unclear = GeneCall {
            outside: true,
            called: false,
            ..call(&format!("{} (step 36)", crate::status::UNCLEAR))
        };
        assert_eq!(unclear.status(), Status::Unclear);
        assert_eq!(held(normal, unclear), ["NUDT15, which is not called here"]);
    }

    fn cyp2c19_drug_lines(drug: &str, diplotype: &str, annotations: &str) -> Vec<String> {
        let json = format!(
            r#"{{"drugs":{{"CPIC Guideline Annotation":{{
                "{drug}":{{"guidelines":[{{"annotations":[{annotations}]}}]}}
            }}}}}}"#
        );
        let report = pycompat::json::loads(&json).unwrap();
        let call = GeneCall::single(
            "CYP2C19".to_owned(),
            diplotype.to_owned(),
            "Rapid Metabolizer".to_owned(),
            true,
        );
        drug_lines(&call, &[], &drug_guidance(&report), &HashMap::new())
    }

    #[test]
    fn possible_diplotypes_keep_only_shared_recommendations() {
        let row = |label: &str, scope: &str, advice: &str| Guidance {
            drug: "voriconazole".to_owned(),
            source: Source::Cpic,
            class: "Moderate".to_owned(),
            population: scope.to_owned(),
            rec: advice.to_owned(),
            labels: BTreeSet::from([label.to_owned()]),
            phenotype: "Rapid Metabolizer".to_owned(),
            co_genes: Vec::new(),
            messages: Vec::new(),
        };
        let guidance = GuidanceMap::from([(
            "CYP2C19".to_owned(),
            vec![
                row("*1/*17", "adults", "Shared adult recommendation."),
                row("*2/*17", "adults", "Shared adult recommendation."),
                row("*1/*17", "pediatrics", "First pediatric recommendation."),
                row("*2/*17", "pediatrics", "Second pediatric recommendation."),
            ],
        )]);
        let mut call = GeneCall::single(
            "CYP2C19".to_owned(),
            "*1/*17".to_owned(),
            "Rapid Metabolizer".to_owned(),
            true,
        );
        call.labels.push("*2/*17".to_owned());
        let lines = drug_lines(&call, &[], &guidance, &HashMap::new()).join("\n");
        assert!(lines.contains("Shared adult recommendation."), "{lines}");
        assert!(!lines.contains("pediatric recommendation."), "{lines}");
        assert!(lines.contains("possible diplotypes"), "{lines}");
    }

    #[test]
    fn an_exact_match_only_takes_precedence_for_its_own_drug_and_source() {
        let mut call = GeneCall::single(
            "CYP2C19".to_owned(),
            "*1/*17".to_owned(),
            "Rapid Metabolizer".to_owned(),
            true,
        );
        call.labels.push("*2/*17".to_owned());
        let row = |drug: &str, source: Source, labels: &[&str], rec: &str| Guidance {
            drug: drug.to_owned(),
            source,
            class: String::new(),
            population: String::new(),
            rec: rec.to_owned(),
            labels: labels.iter().map(|label| (*label).to_owned()).collect(),
            phenotype: "Rapid Metabolizer".to_owned(),
            co_genes: Vec::new(),
            messages: Vec::new(),
        };
        let entries = [
            row("voriconazole", Source::Cpic, &[], "shared CPIC guidance"),
            row(
                "voriconazole",
                Source::Dpwg,
                &["*2/*17"],
                "specific DPWG guidance",
            ),
            row("clopidogrel", Source::Cpic, &[], "general CPIC guidance"),
            row(
                "Clopidogrel",
                Source::Cpic,
                &["*2/*17"],
                "specific CPIC guidance",
            ),
        ];
        let matched = matching(&call, &entries);
        assert_eq!(matched.common, [&entries[0]]);
        assert_eq!(matched.varying, [&entries[1], &entries[2], &entries[3]]);
    }

    #[test]
    fn preserves_adult_and_pediatric_recommendations_for_one_diplotype() {
        let adult = r#"{"population":"adults","classification":"Moderate",
            "drugRecommendation":"Consider an alternative antifungal.",
            "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
        let child = r#"{"population":"pediatrics","classification":"Moderate",
            "drugRecommendation":"Start with the standard dose and monitor trough concentrations.",
            "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
        let other_diplotype = adult.replace("*1/*17", "*17/*17").replace(
            "Consider an alternative antifungal.",
            "An unrelated diplotype should never appear.",
        );
        let lines = cyp2c19_drug_lines(
            "voriconazole",
            "*1/*17",
            &format!("{adult},{child},{adult},{other_diplotype}"),
        );
        assert_eq!(
            &lines[1..lines.len() - 1],
            [
                "      - voriconazole [CPIC, Moderate] (adults): Consider an alternative antifungal.",
                "      - voriconazole [CPIC, Moderate] (children [pediatrics]): Start with the standard dose and monitor trough concentrations.",
            ]
        );
    }

    #[test]
    fn hla_population_codes_read_as_words_with_the_code_kept() {
        let row = |population: &str, class: &str, advice: &str| {
            format!(
                r#"{{"population":"{population}","classification":"{class}",
                "drugRecommendation":"{advice}",
                "genotypes":[{{"diplotypes":[{{"gene":"HLA-B","label":"*15:02/*57:01"}}]}}]}}"#
            )
        };
        let annotations = [
            row("CBZ naive", "Strong", "Do not use carbamazepine."),
            row("CBZ use >3mos ", "Optional", "Cautiously consider use."),
            row(
                "CBZ-no alternatives",
                "Optional",
                "Consider use with monitoring.",
            ),
        ]
        .join(",");
        let json = format!(
            r#"{{"drugs":{{"CPIC Guideline Annotation":{{
                "carbamazepine":{{"guidelines":[{{"annotations":[{annotations}]}}]}}
            }}}}}}"#
        );
        let report = pycompat::json::loads(&json).unwrap();
        let call = GeneCall::single(
            "HLA-B".to_owned(),
            "*15:02/*57:01".to_owned(),
            "*15:02 positive".to_owned(),
            true,
        );
        let lines = drug_lines(&call, &[], &drug_guidance(&report), &HashMap::new());
        assert_eq!(
            &lines[1..lines.len() - 1],
            [
                "      - carbamazepine [CPIC, Strong] (never taken carbamazepine [CBZ naive]): Do not use carbamazepine.",
                "      - carbamazepine [CPIC, Optional] (taken carbamazepine for more than 3 months without a skin reaction [CBZ use >3mos]): Cautiously consider use.",
                "      - carbamazepine [CPIC, Optional] (never taken carbamazepine, and no alternative drug available [CBZ-no alternatives]): Consider use with monitoring.",
            ]
        );
        for (code, words) in [
            (
                "OXC use >3 mos",
                "taken oxcarbazepine for more than 3 months",
            ),
            ("PHT naive", "never taken phenytoin or fosphenytoin"),
            ("child >40kg_adult", "adults and children over 40 kg"),
        ] {
            assert!(
                population_words(&lower(code)).is_some_and(|w| w.starts_with(words)),
                "{code}"
            );
        }
        // An unknown code is printed as it is.
        assert_eq!(population_words("general"), None);
    }

    #[test]
    fn preserves_indications_even_when_the_recommendation_text_is_identical() {
        let acs = r#"{"population":"CVI ACS PCI","classification":"Strong",
            "drugRecommendation":"Use the standard dose if prescribing clopidogrel.",
            "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*17/*17"}]}]}"#;
        let other_cardiovascular = acs
            .replace("CVI ACS PCI", "CVI non-ACS non-PCI")
            .replace("Strong", "No recommendation")
            .replace(
                "Use the standard dose if prescribing clopidogrel.",
                "No recommendation",
            );
        let neurovascular = other_cardiovascular.replace("CVI non-ACS non-PCI", "NVI");
        let lines = cyp2c19_drug_lines(
            "clopidogrel",
            "*17/*17",
            &format!("{acs},{other_cardiovascular},{neurovascular}"),
        );
        assert_eq!(
            &lines[1..lines.len() - 1],
            [
                "      - clopidogrel [CPIC, Strong] (cardiovascular indications with ACS and/or PCI): Use the standard dose if prescribing clopidogrel.",
                "      - clopidogrel [CPIC, No recommendation] (cardiovascular indications without ACS or PCI): No recommendation",
                "      - clopidogrel [CPIC, No recommendation] (neurovascular indications): No recommendation",
            ]
        );
    }

    #[test]
    fn conflicting_unscoped_rows_point_to_full_guidance() {
        let first = r#"{"classification":"Moderate",
            "drugRecommendation":"Consider an alternative antifungal.",
            "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*1/*17"}]}]}"#;
        let second = first.replace(
            "Consider an alternative antifungal.",
            "Start with the standard dose and monitor trough concentrations.",
        );
        let lines = cyp2c19_drug_lines("voriconazole", "*1/*17", &format!("{first},{second}"));
        assert_eq!(lines.len(), 2);
        assert!(lines[1].contains("See the PharmCAT HTML report and the current CPIC guideline"));
        assert!(!lines[1].contains("standard dose"));
    }

    /// CPIC API `pair_view`, queried 2026-12-07: every pair at level A or B,
    /// not provisional, with a guideline. A space in a drug name is a hyphen
    /// in the table.
    const CPIC_PAIRS: &[(&str, &str)] = &[
        ("ABCG2", "rosuvastatin"),
        (
            "CACNA1S",
            "desflurane,enflurane,halothane,isoflurane,methoxyflurane,sevoflurane,succinylcholine",
        ),
        ("CFTR", "ivacaftor"),
        ("CYP2B6", "efavirenz,sertraline"),
        (
            "CYP2C19",
            "amitriptyline,citalopram,clomipramine,clopidogrel,dexlansoprazole,doxepin,escitalopram,imipramine,lansoprazole,omeprazole,pantoprazole,sertraline,trimipramine,voriconazole",
        ),
        (
            "CYP2C9",
            "celecoxib,flurbiprofen,fluvastatin,fosphenytoin,ibuprofen,lornoxicam,meloxicam,phenytoin,piroxicam,tenoxicam,warfarin",
        ),
        (
            "CYP2D6",
            "amitriptyline,atomoxetine,clomipramine,codeine,desipramine,doxepin,fluvoxamine,hydrocodone,imipramine,metoprolol,nortriptyline,ondansetron,paroxetine,tamoxifen,tramadol,trimipramine,tropisetron,venlafaxine,vortioxetine",
        ),
        ("CYP3A5", "tacrolimus"),
        ("CYP4F2", "warfarin"),
        ("DPYD", "capecitabine,fluorouracil"),
        (
            "G6PD",
            "dapsone,methylene-blue,nitrofurantoin,pegloticase,primaquine,rasburicase,tafenoquine,toluidine-blue",
        ),
        ("HLA-A", "carbamazepine"),
        (
            "HLA-B",
            "abacavir,allopurinol,carbamazepine,fosphenytoin,oxcarbazepine,phenytoin",
        ),
        ("MT-RNR1", "aminoglycosides"),
        ("NAT2", "hydralazine"),
        ("NUDT15", "azathioprine,mercaptopurine,thioguanine"),
        (
            "RYR1",
            "desflurane,enflurane,halothane,isoflurane,methoxyflurane,sevoflurane,succinylcholine",
        ),
        (
            "SLCO1B1",
            "atorvastatin,fluvastatin,lovastatin,pitavastatin,pravastatin,rosuvastatin,simvastatin",
        ),
        ("TPMT", "azathioprine,mercaptopurine,thioguanine"),
        ("UGT1A1", "atazanavir"),
        ("VKORC1", "warfarin"),
    ];

    #[test]
    fn the_static_table_holds_every_current_cpic_pair() {
        let mut missing = Vec::new();
        for (gene, drugs) in CPIC_PAIRS {
            let have: Vec<&str> = static_drugs(gene).unwrap_or("").split(',').collect();
            for d in drugs.split(',').filter(|d| !d.is_empty()) {
                if !have.contains(&d) {
                    missing.push(format!("{gene}-{d}"));
                }
            }
        }
        assert!(missing.is_empty(), "missing CPIC pairs: {missing:?}");
    }

    #[test]
    fn the_static_table_has_every_gene_once() {
        let mut genes: Vec<&str> = STATIC_DRUGS.iter().map(|(g, _)| *g).collect();
        let n = genes.len();
        genes.dedup();
        assert_eq!(genes.len(), n);
        assert!(genes.is_sorted());
    }
}
