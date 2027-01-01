//! The drug guidance PharmCAT's report matched to the sample, and the
//! drug lists of a gene.

use crate::report::{GeneCall, canonical_gene, field, list, text, truthy_field};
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
    /// The annotation's complete genotypes, each the (gene, diplotype label)
    /// pairs PharmCAT lists together, sorted by gene. `labels` and the
    /// co-genes' labels are these merged per gene, which loses which label
    /// goes with which: an annotation for (A, X) and (B, Y) is not one for
    /// (A, Y).
    pub tuples: BTreeSet<Vec<(String, String)>>,
    /// All original canonical genes named by the annotation (`genes ∪ implied`)
    /// before unknown/undetermined dependencies are pruned.
    pub participants: BTreeSet<String>,
    /// PharmCAT's caveats on the drug for this source (`messages` of the
    /// drug), as plain text; those PharmCAT ties to another gene are left out.
    pub messages: Vec<String>,
    /// Scoped messages `(canonical_gene_or_empty, text)` retained for filtering
    /// undocumented co-gene notes across consumers.
    pub scoped_messages: Vec<(String, String)>,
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
    pub fn shown(&self) -> (&str, &Source, &str, &str, &str) {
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
        // The gene under its one name, as the entries are keyed.
        let gene = field(m, "matches")
            .and_then(|x| truthy_field(x, "gene"))
            .map(|gene| canonical_gene(&text(gene)))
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
    // A gene is named in its one form ([`canonical_gene`]) wherever the
    // annotation names it: in the phenotypes, in the genotypes and in the
    // implications. The entries are keyed by that form, as the calls are,
    // so an annotation keyed `cyp2d6` is an annotation of CYP2D6 and is
    // held or released with CYP2D6's call.
    let phen: Vec<(String, &Value)> = match truthy_field(ann, "phenotypes") {
        Some(Value::Object(p)) => p.iter().map(|(k, v)| (canonical_gene(k), v)).collect(),
        _ => Vec::new(),
    };
    // Two spellings of one gene with phenotypes that differ say nothing
    // that can be read for the gene: the annotation gives no entry.
    if phen
        .iter()
        .any(|(gene, value)| phen.iter().any(|(g, v)| g == gene && v != value))
    {
        return;
    }
    let mut labels: Vec<(String, BTreeSet<String>)> = Vec::new();
    let mut tuples: BTreeSet<Vec<(String, String)>> = BTreeSet::new();
    for gt in list(ann, "genotypes") {
        let mut tuple: Vec<(String, String)> = Vec::new();
        for dp in list(gt, "diplotypes") {
            let Some(gene) = truthy_field(dp, "gene") else {
                continue;
            };
            let gene = canonical_gene(&text(gene));
            let label = truthy_field(dp, "label").map(text).unwrap_or_default();
            tuple.push((gene.clone(), label.clone()));
            match labels.iter_mut().find(|(g, _)| *g == gene) {
                Some((_, set)) => {
                    set.insert(label);
                }
                None => labels.push((gene, BTreeSet::from([label]))),
            }
        }
        if !tuple.is_empty() {
            tuple.sort();
            tuples.insert(tuple);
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
    let mut genes: Vec<&str> = Vec::new();
    for g in phen
        .iter()
        .map(|(g, _)| g)
        .chain(labels.iter().map(|(g, _)| g))
    {
        if !genes.contains(&g.as_str()) {
            genes.push(g);
        }
    }
    let phenotype_of = |gene: &str| {
        phen.iter()
            .find(|(g, _)| g == gene)
            .map(|(_, v)| *v)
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
    // A gene the annotation names only in its implications. The
    // recommendation rests on that gene's result too, with no genotype and
    // no phenotype to check it against, so it is a dependency of the other
    // genes' entries (and holds them: `unresolved_co_genes_held`). It gets
    // no entry of its own, which would match any call of it.
    let implied: Vec<String> = implication_genes(ann)
        .into_iter()
        .filter(|g| !genes.contains(&g.as_str()))
        .collect();
    let participants: BTreeSet<String> = genes
        .iter()
        .map(|g| (*g).to_owned())
        .chain(implied.iter().cloned())
        .collect();
    let mut dependencies = participants.clone();
    // PharmCAT can list an undetermined diplotype for a gene that has no
    // implication for this recommendation (HLA-A in some carbamazepine rows).
    // A gene the annotation gives a phenotype stays a dependency: the
    // recommendation is then for that phenotype, whatever the genotype says.
    for (gene, diplotypes) in &labels {
        if diplotypes.iter().all(|label| undetermined_diplotype(label))
            && unknown(&phenotype_of(gene))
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
            .copied()
            .chain(implied.iter().map(String::as_str))
            .filter(|other| other != gene && dependencies.contains(*other))
            .map(|other| CoGene {
                gene: other.to_owned(),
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
            tuples: tuples.clone(),
            participants: participants.clone(),
            messages: messages
                .iter()
                .filter(|(g, _)| g.is_empty() || g == gene)
                .map(|(_, m)| m.clone())
                .collect(),
            scoped_messages: messages
                .iter()
                .filter(|(g, _)| g.is_empty() || g == gene)
                .cloned()
                .collect(),
        };
        let entries = out.entry((*gene).to_owned()).or_default();
        if !entries.contains(&entry) {
            entries.push(entry);
        }
    }
}

/// A label that names a diplotype PharmCAT did not determine: every
/// allele of it names none, by the report reader's one rule
/// ([`crate::report::unnamed_label`]). A label of nothing is no label.
fn undetermined_diplotype(label: &str) -> bool {
    !label.trim().is_empty() && crate::report::unnamed_label(label)
}

/// The genes an annotation's implications name with a real implication
/// (`"CYP2D6: Reduced metabolism"`), in their order. A name is a gene
/// symbol: capital letters, digits, `-` and `/`, starting with a letter,
/// and then words of letters only (`CYP2C cluster`). An implication with
/// other text before its colon names no gene.
///
/// The symbol is looked for in the name as PharmCAT writes a gene, in
/// capitals, when the name is a gene in another case: a gene this reader
/// has a drug list for or that step 36 passes on (`cyp2d6`, `Hla-B`), or
/// a one-word name with a digit in it (`cyp3a4`). Read by its case alone,
/// `cyp2d6: ...` named no gene, and a recommendation that rests on a
/// withdrawn CYP2D6 was given under its other gene. A word of ordinary
/// text before the colon (`Note`, `Other considerations`) is no gene in
/// either case.
fn implication_genes(ann: &Value) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for item in list(ann, "implications") {
        let Value::Str(item) = item else { continue };
        let Some((name, _)) = item.split_once(':') else {
            continue;
        };
        let name = name.trim();
        let canonical = canonical_gene(name);
        let known = STATIC_DRUGS.iter().any(|(gene, _)| *gene == canonical)
            || crate::report::STEP36_GENES.contains(&canonical.as_str())
            || canonical == "CYP2C cluster"
            || (!name.contains(' ') && name.bytes().any(|b| b.is_ascii_digit()));
        // The spelling the symbol is looked for in: PharmCAT's own for a
        // gene in another case, else the name as written.
        let written = if known { canonical.as_str() } else { name };
        let mut words = written.split(' ');
        let symbol = words.next().is_some_and(|first| {
            first.starts_with(|c: char| c.is_ascii_uppercase())
                && first
                    .chars()
                    .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || matches!(c, '-' | '/'))
        }) && words
            .all(|w| !w.is_empty() && w.chars().all(|c| c.is_ascii_alphabetic()));
        let name = canonical;
        if symbol && has_implication(ann, &name) && !out.contains(&name) {
            out.push(name);
        }
    }
    out
}

fn has_implication(ann: &Value, gene: &str) -> bool {
    list(ann, "implications").iter().any(|item| {
        let Value::Str(item) = item else {
            return false;
        };
        item.split_once(':').is_some_and(|(name, implication)| {
            let implication = implication.trim();
            canonical_gene(name) == canonical_gene(gene)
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
    crate::report::unnamed_label(value)
}

/// Why a recommendation does not hold for this sample: each applicable
/// co-gene in `entry.co_genes` whose call in this report does not establish
/// the genotype the recommendation depends on. A thiopurine recommendation
/// is for a TPMT and a NUDT15 genotype together, so it must not stand under
/// TPMT while NUDT15 is incomplete, unresolved, not called or another
/// genotype. An empty list means every applicable co-gene matches.
/// `held` names the genes whose result something outside this report does
/// not stand behind (the current step 36 table for an outside call, the
/// saved summary's own row for the gene), each with why, worded to follow
/// the gene's name: `whose outside call ...`, `which the saved summary ...`.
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
            out.push(format!("{gene}, {why}"));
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
            // One allele has no name, so the genotype is not known: a row
            // that names the same text (`*1/Unknown`) is for no genotype.
            _ if call.partial() => Some(format!(
                "{gene}, of which PharmCAT could not call one allele here"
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
            // The recommendation depends on the gene (it has an implication
            // for it) and gives no genotype and no known phenotype of it:
            // nothing shows that this sample's call is the one it is for.
            _ => Some(format!(
                "{gene}, for which this recommendation names no genotype and no phenotype to check the call against"
            )),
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
    /// The gene the guidance was matched for, with its possible diplotypes
    /// and the positions of its own call that were not read.
    gene: String,
    labels: Vec<String>,
    unread: Vec<String>,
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
///
/// A call with an allele PharmCAT could not name ([`GeneCall::partial`])
/// matches nothing: its genotype is not known, so a row for the same text
/// or for the phenotype beside it is not the sample's.
pub fn matching<'a>(call: &GeneCall, entries: &'a [Guidance]) -> MatchedGuidance<'a> {
    let entries = if call.partial() { &[][..] } else { entries };
    let mut matches = call
        .labels
        .iter()
        .map(|label| matching_label(call, label, entries));
    let first = matches.next().unwrap_or_default();
    let matched = |common, varying| MatchedGuidance {
        common,
        varying,
        gene: call.gene.clone(),
        labels: call.labels.clone(),
        unread: if call.incomplete() {
            call.unread.clone()
        } else {
            Vec::new()
        },
    };
    if call.labels.len() <= 1 {
        return matched(first, Vec::new());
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
    matched(common, varying)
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
    /// The common rows, each text once, with what holds it back (empty when
    /// it applies). Rows that read the same can depend on different co-gene
    /// genotypes: for each combination of the possible diplotypes of the
    /// gene and of its co-genes, the first row for it that applies stands
    /// for them. The text is given only when every combination has such a
    /// row; otherwise the first row that does not apply is returned with
    /// its reasons.
    pub fn common_rows(
        &self,
        calls: &[GeneCall],
        held: &HashMap<String, String>,
    ) -> Vec<(&'a Guidance, Vec<String>)> {
        let mut rows: Vec<(&'a Guidance, Vec<String>)> = Vec::new();
        for &entry in &self.common {
            if rows.iter().any(|(row, _)| row.shown() == entry.shown()) {
                continue;
            }
            let same: Vec<&'a Guidance> = self
                .common
                .iter()
                .copied()
                .filter(|e| e.shown() == entry.shown())
                .collect();
            rows.push(self.resolve(&same, calls, held));
        }
        rows
    }

    /// One row for the rows that read the same ([`Self::common_rows`]).
    fn resolve(
        &self,
        same: &[&'a Guidance],
        calls: &[GeneCall],
        held: &HashMap<String, String>,
    ) -> (&'a Guidance, Vec<String>) {
        let labels: Vec<Option<&str>> = if self.labels.is_empty() {
            vec![None]
        } else {
            self.labels.iter().map(|l| Some(l.as_str())).collect()
        };
        // A co-gene with several possible diplotypes of one phenotype is
        // taken one diplotype at a time, so that the rows are checked
        // against each combination the sample may have. (Different
        // phenotypes make the co-gene ambiguous, which holds every row.)
        let mut several: Vec<&GeneCall> = Vec::new();
        for co in same.iter().flat_map(|e| &e.co_genes) {
            if let Some(call) = calls.iter().find(|c| c.gene == co.gene)
                && call.labels.len() > 1
                && !call.ambiguous()
                && !several.iter().any(|c| c.gene == call.gene)
            {
                several.push(call);
            }
        }
        let mut narrowed: Vec<Vec<GeneCall>> = vec![Vec::new()];
        for call in several {
            narrowed = narrowed
                .iter()
                .flat_map(|done| {
                    call.labels.iter().map(move |label| {
                        let mut next = done.clone();
                        next.push(GeneCall {
                            labels: vec![label.clone()],
                            ..call.clone()
                        });
                        next
                    })
                })
                .collect();
        }
        let mut shown = None;
        for label in labels {
            for co_calls in &narrowed {
                // The narrowed calls come first: a gene is looked up by name.
                let all: Vec<GeneCall>;
                let calls = if co_calls.is_empty() {
                    calls
                } else {
                    all = co_calls.iter().chain(calls).cloned().collect();
                    &all
                };
                let mut first_held = None;
                let mut applies = None;
                for &entry in same
                    .iter()
                    .filter(|e| label.is_none_or(|l| e.labels.is_empty() || e.labels.contains(l)))
                {
                    let why = self.unresolved(entry, label, calls, held);
                    if why.is_empty() {
                        applies = Some(entry);
                        break;
                    }
                    first_held.get_or_insert((entry, why));
                }
                match (applies, first_held) {
                    (Some(entry), _) => {
                        shown.get_or_insert(entry);
                    }
                    (None, Some(row)) => return row,
                    (None, None) => {}
                }
            }
        }
        (shown.unwrap_or(same[0]), Vec::new())
    }

    /// Why `entry` does not hold for the gene's possible diplotype `label`:
    /// the gene's own call when a recommendation for a combined genotype
    /// rests on it and one of its positions was not read, each co-gene
    /// whose call does not establish its part ([`unresolved_co_genes_held`]),
    /// and then a combination of genotypes the annotation does not list.
    ///
    /// A recommendation for the gene alone is not held by an unread
    /// position here: a call that already names a changed function keeps
    /// its drug list ([`GeneCall::incomplete`]). A recommendation for two
    /// genes together is for one exact pair, so it is held under both genes
    /// while either call is incomplete.
    fn unresolved(
        &self,
        entry: &Guidance,
        label: Option<&str>,
        calls: &[GeneCall],
        held: &HashMap<String, String>,
    ) -> Vec<String> {
        let mut why = Vec::new();
        let combined = !entry.rec.is_empty() && !entry.co_genes.is_empty();
        if combined && let Some(held) = held.get(&self.gene) {
            why.push(format!("{}'s own result, {held}", self.gene));
        } else if combined && !self.unread.is_empty() {
            why.push(format!(
                "{}'s own call, which is incomplete here (positions not read: {})",
                self.gene,
                self.unread.join(", ")
            ));
        }
        why.extend(unresolved_co_genes_held(entry, calls, held));
        if why.is_empty() && combined {
            why.extend(self.unlisted_combination(entry, label, calls));
        }
        why
    }

    /// A combination of the gene's diplotype `label` with the co-genes'
    /// possible diplotypes that none of the annotation's genotypes lists.
    /// One genotype must name every gene of the combination with that
    /// diplotype: a genotype that leaves out a gene another genotype of the
    /// annotation names, or names it with no result, is for fewer genes and
    /// does not stand for the pair. (A gene the recommendation does not
    /// depend on is not a co-gene, so it is not in the combination. A gene
    /// no genotype of the annotation names has only the annotation's
    /// phenotype to go by, which [`unresolved_co_genes_held`] has compared
    /// with the call before this runs.)
    fn unlisted_combination(
        &self,
        entry: &Guidance,
        label: Option<&str>,
        calls: &[GeneCall],
    ) -> Option<String> {
        if entry.tuples.is_empty() {
            return None;
        }
        let own: Vec<(&str, &str)> = label.map(|l| (self.gene.as_str(), l)).into_iter().collect();
        let mut combinations = vec![own];
        for co in &entry.co_genes {
            let Some(call) = calls.iter().find(|c| c.gene == co.gene) else {
                continue;
            };
            if call.labels.is_empty() {
                continue;
            }
            combinations = combinations
                .iter()
                .flat_map(|combination| {
                    call.labels.iter().map(|l| {
                        let mut next = combination.clone();
                        next.push((co.gene.as_str(), l.as_str()));
                        next
                    })
                })
                .collect();
        }
        let named: BTreeSet<&str> = entry
            .tuples
            .iter()
            .flatten()
            .map(|(gene, _)| gene.as_str())
            .collect();
        let listed = |combination: &[(&str, &str)]| {
            entry.tuples.iter().any(|tuple| {
                combination
                    .iter()
                    .filter(|(gene, _)| named.contains(gene))
                    .all(|(gene, label)| tuple.iter().any(|(g, l)| g == gene && l == label))
            })
        };
        let unlisted = combinations.iter().find(|c| !listed(c))?;
        let pairs: Vec<String> = unlisted.iter().map(|(g, l)| format!("{g} {l}")).collect();
        Some(format!(
            "{}, a combination of genotypes this recommendation does not list",
            pairs.join(" with ")
        ))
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

/// Sorted canonical genes in `entry.participants` that were held for an
/// undocumented PharmCAT variation.
pub fn undocumented_participants(entry: &Guidance, calls: &[GeneCall]) -> Vec<String> {
    let mut out: Vec<String> = entry
        .participants
        .iter()
        .filter(|g| {
            calls
                .iter()
                .any(|c| c.undocumented && c.gene.eq_ignore_ascii_case(g))
        })
        .cloned()
        .collect();
    out.sort();
    out.dedup();
    out
}

/// Partition of a gene's annotations after filtering out any entry that depends
/// on an undocumented-held gene and stripping unsafe/unscoped messages from
/// blocked `(drug, source)` pairs.
pub struct FilteredGuidance<'a> {
    pub surviving: Vec<Guidance>,
    pub held_by_undoc: Vec<(&'a Guidance, Vec<String>)>,
    pub blocked_drug_sources: BTreeSet<(String, Source)>,
}

/// `(lowercase drug, source)` pairs where ANY annotation across the entire
/// report involves an undocumented gene. Computed before pruning or selecting
/// a gene so unscoped drug-level messages cannot leak through a separate clean
/// annotation of the same `(drug, source)`.
pub fn blocked_drug_sources<'a>(
    all_entries: impl IntoIterator<Item = &'a Guidance>,
    calls: &[GeneCall],
) -> BTreeSet<(String, Source)> {
    let mut blocked = BTreeSet::new();
    for entry in all_entries {
        if !undocumented_participants(entry, calls).is_empty() {
            blocked.insert((lower(&entry.drug), entry.source.clone()));
        }
    }
    blocked
}

/// Computes `(drug, source)` pairs implicated by any undocumented gene on the
/// original guidance map before `withdraw_dependent` can drop an annotation,
/// and strips unscoped drug-level messages for those pairs from both message
/// representations on every remaining entry. Clean gene-scoped notes survive.
pub fn strip_blocked_unscoped_messages(guidance: &mut GuidanceMap, calls: &[GeneCall]) {
    let blocked = blocked_drug_sources(guidance.values().flatten(), calls);
    if blocked.is_empty() {
        return;
    }
    let undoc_genes: BTreeSet<String> = calls
        .iter()
        .filter(|c| c.undocumented)
        .map(|c| c.gene.to_ascii_uppercase())
        .collect();
    for entries in guidance.values_mut() {
        for entry in entries {
            if blocked.contains(&(lower(&entry.drug), entry.source.clone())) {
                entry.scoped_messages.retain(|(mg, _)| {
                    !mg.is_empty() && !undoc_genes.contains(&mg.to_ascii_uppercase())
                });
                entry.messages = entry
                    .scoped_messages
                    .iter()
                    .map(|(_, m)| m.clone())
                    .collect();
            }
        }
    }
}

/// Shared pre-filter used by both `og-pgx` and `og-facts` before grouping,
/// `drug_level_phenotype`, `matching()`, `unscoped_conflict`, `others`,
/// `varying`, and `drug_notes`.
pub fn filter_undocumented<'a>(
    entries: &'a [Guidance],
    all_guidance: &GuidanceMap,
    calls: &[GeneCall],
) -> FilteredGuidance<'a> {
    let undoc_genes: BTreeSet<String> = calls
        .iter()
        .filter(|c| c.undocumented)
        .map(|c| c.gene.to_ascii_uppercase())
        .collect();
    let mut held_by_undoc = Vec::new();
    let mut blocked_drug_sources = blocked_drug_sources(all_guidance.values().flatten(), calls);
    for entry in entries {
        let held = undocumented_participants(entry, calls);
        if !held.is_empty() {
            blocked_drug_sources.insert((lower(&entry.drug), entry.source.clone()));
            held_by_undoc.push((entry, held));
        }
    }
    let mut surviving = Vec::new();
    for entry in entries {
        if !undocumented_participants(entry, calls).is_empty() {
            continue;
        }
        let mut clean = entry.clone();
        let blocked = blocked_drug_sources.contains(&(lower(&entry.drug), entry.source.clone()));
        clean.scoped_messages.retain(|(mg, _)| {
            if mg.is_empty() {
                !blocked
            } else {
                !undoc_genes.contains(&mg.to_ascii_uppercase())
            }
        });
        clean.messages = clean
            .scoped_messages
            .iter()
            .map(|(_, m)| m.clone())
            .collect();
        surviving.push(clean);
    }
    FilteredGuidance {
        surviving,
        held_by_undoc,
        blocked_drug_sources,
    }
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

/// The co-genes whose calls back a CPIC recommendation that [`drug_lines`]
/// actually shows for `call` (not withheld for an unresolved co-gene or
/// unscoped conflict or an undocumented variation, and empty for partial calls).
pub fn shown_co_genes<'a>(
    call: &GeneCall,
    calls: &'a [GeneCall],
    guidance: &GuidanceMap,
) -> Vec<&'a GeneCall> {
    if call.partial() {
        return Vec::new();
    }
    let all = guidance.get(&call.gene).map_or(&[][..], Vec::as_slice);
    let filtered = filter_undocumented(all, guidance, calls);
    let matched = matching(call, &filtered.surviving);
    let mut out: Vec<&'a GeneCall> = Vec::new();
    for (e, unresolved) in matched.common_rows(calls, &HashMap::new()) {
        if e.source != Source::Cpic || matched.unscoped_conflict(e) || !unresolved.is_empty() {
            continue;
        }
        for co in &e.co_genes {
            if let Some(other) = calls.iter().find(|c| c.gene == co.gene)
                && !out.iter().any(|seen| seen.gene == other.gene)
            {
                out.push(other);
            }
        }
    }
    out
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
    // The genotype of a call with an allele PharmCAT could not name is not
    // known: no recommendation and no drug list is given as the sample's.
    if call.partial() {
        return vec![format!(
            "    Drug guidance: not given here. {} of {gene}, so no recommendation for a genotype is this sample's. Confirm with clinical testing.",
            crate::report::ONE_ALLELE_UNNAMED
        )];
    }
    let all = guidance.get(gene).map_or(&[][..], Vec::as_slice);
    let filtered = filter_undocumented(all, guidance, calls);
    let surviving = &filtered.surviving;
    let matched = matching(call, surviving);
    if !matched.common.is_empty()
        || !matched.varying.is_empty()
        || !filtered.held_by_undoc.is_empty()
    {
        let entries = &matched.common;
        let mut lines = vec!["    Drugs with guidance in this PharmCAT report:".to_owned()];
        // PharmCAT's caveats on a drug, from surviving non-held rows only.
        let mut shown_messages: BTreeSet<(String, &str)> = BTreeSet::new();
        let mut shown_drugs = BTreeSet::new();
        let mut unscoped_drugs = BTreeSet::new();
        let mut held = BTreeSet::new();
        let mut has_recommendation = false;
        // Undocumented co-gene holds are emitted BEFORE unscoped_conflict, with neutral
        // wording and zero drug messages.
        for (e, undoc_genes) in &filtered.held_by_undoc {
            if e.source != Source::Cpic {
                continue;
            }
            let line = format!(
                "      - {} [CPIC]: Guidance withheld because {} has an undocumented PharmCAT variation.",
                e.drug,
                undoc_genes.join(", ")
            );
            if held.insert(line.clone()) {
                lines.push(line);
            }
        }
        for (e, unresolved) in matched.common_rows(calls, &HashMap::new()) {
            if e.source != Source::Cpic {
                continue;
            }
            shown_drugs.insert(e.drug.as_str());
            if !unresolved.is_empty() {
                let line = format!(
                    "      - {} [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on {}. Confirm with clinical testing.",
                    e.drug,
                    unresolved.join("; ")
                );
                if held.insert(line.clone()) {
                    lines.push(line);
                    lines.extend(message_lines(surviving, &e.drug, &mut shown_messages));
                }
                continue;
            }
            if matched.unscoped_conflict(e) {
                if unscoped_drugs.insert(e.drug.as_str()) {
                    lines.push(format!(
                        "      - {} [CPIC]: Matching rows differ and this report does not identify every population or indication. Confirm with the current CPIC guideline (https://www.clinpgx.org/cpic/guidelines).",
                        e.drug
                    ));
                    lines.extend(message_lines(surviving, &e.drug, &mut shown_messages));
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
            lines.extend(message_lines(surviving, &e.drug, &mut shown_messages));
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
                for note in message_lines(surviving, drug, &mut shown_messages) {
                    lines.push(note.replacen(
                        "PharmCAT note:",
                        &format!("PharmCAT note on {drug}:"),
                        1,
                    ));
                }
            }
        }
        // Also report non-CPIC withheld rows when no surviving row covers the drug.
        for (e, undoc_genes) in &filtered.held_by_undoc {
            if e.source == Source::Cpic
                || shown_drugs.contains(e.drug.as_str())
                || entries
                    .iter()
                    .any(|s| s.source == e.source && s.drug.eq_ignore_ascii_case(&e.drug))
            {
                continue;
            }
            let line = format!(
                "      - {} [{}]: Guidance withheld because {} has an undocumented PharmCAT variation.",
                e.drug,
                e.source.name(),
                undoc_genes.join(", ")
            );
            if held.insert(line.clone()) {
                lines.push(line);
            }
        }
        let mut varying_drugs = BTreeSet::new();
        for entry in &matched.varying {
            if varying_drugs.insert((&entry.source, entry.drug.as_str())) {
                lines.push(format!("      - {}", varying_guidance_note(entry)));
                lines.extend(message_lines(surviving, &entry.drug, &mut shown_messages));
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
        "    NOTE: {gene} has a non-normal phenotype but is not in the drug table; confirm with clinical testing and current CPIC guidelines."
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
/// A partial call has no genotype to infer a phenotype for.
pub fn drug_level_phenotype(call: &GeneCall, guidance: &GuidanceMap) -> Option<String> {
    drug_level_phenotype_for(call, &[], guidance)
}

pub fn drug_level_phenotype_for(
    call: &GeneCall,
    calls: &[GeneCall],
    guidance: &GuidanceMap,
) -> Option<String> {
    if !call.called
        || call.undocumented
        || call.partial()
        || call.ambiguous()
        || lower(strip(&call.phenotype, None)) != "indeterminate"
    {
        return None;
    }
    let raw_entries = guidance.get(&call.gene).map_or(&[][..], Vec::as_slice);
    let filtered = filter_undocumented(raw_entries, guidance, calls);
    let entries = filtered.surviving.as_slice();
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
    fn a_partial_call_cannot_inherit_a_phenotype_from_drug_annotations() {
        let report = pycompat::json::loads(
            r#"{"drugs":{"CPIC Guideline Annotation":{"clopidogrel":{"guidelines":[{"annotations":[{
                "classification":"Strong","drugRecommendation":"Synthetic recommendation.",
                "phenotypes":{"CYP2C19":"Intermediate Metabolizer"},
                "genotypes":[{"diplotypes":[{"gene":"CYP2C19","label":"*2/Unknown"}]}]
            }]}]}}}}"#,
        )
        .unwrap();
        let guidance = drug_guidance(&report);
        let call = |pair: &str| {
            GeneCall::single("CYP2C19".into(), pair.into(), "Indeterminate".into(), true)
        };
        assert_eq!(
            drug_level_phenotype(&call("*2/*38"), &guidance).as_deref(),
            Some("Intermediate Metabolizer")
        );
        let partial = call("*2/Unknown");
        assert!(partial.partial());
        assert_eq!(drug_level_phenotype(&partial, &guidance), None);
    }

    #[test]
    fn the_hla_a_fallback_names_carbamazepine_only() {
        // CPIC 2017: HLA-A*31:01 guides carbamazepine; its oxcarbazepine
        // recommendation rests on HLA-B*15:02, and evidence for HLA-A*31:01
        // with oxcarbazepine is insufficient.
        assert_eq!(static_drugs("HLA-A"), Some("carbamazepine"));
        assert!(static_drugs("HLA-B").is_some_and(|d| d.split(',').any(|x| x == "oxcarbazepine")));
    }

    #[test]
    fn an_implication_names_its_gene_only_with_a_gene_symbol_and_a_real_implication() {
        let ann = |implications: &str| {
            pycompat::json::loads(&format!(r#"{{"implications": {implications}}}"#)).unwrap()
        };
        let genes = |implications: &str| implication_genes(&ann(implications));
        assert_eq!(
            genes(
                r#"["CYP2D6: impaired", " HLA-B : positive", "CYP2D6: again",
                    "MT-RNR1: x", "IFNL3/4: x", "CYP2C cluster: x"]"#
            ),
            ["CYP2D6", "HLA-B", "MT-RNR1", "IFNL3/4", "CYP2C cluster"]
        );
        // A gene in another case is the gene.
        assert_eq!(
            genes(
                r#"["cyp2d6: impaired", "Hla-B: x", "cyp3a4: x", "tpmt: x", "cyp2c cluster: x"]"#
            ),
            ["CYP2D6", "HLA-B", "CYP3A4", "TPMT", "CYP2C cluster"]
        );
        // No implication, no gene, or other text before the colon.
        for none in [
            r#"["CYP2D6: ", "CYP2D6: n/a", "CYP2D6: N/A"]"#,
            r#"["CYP2D6 impaired", ": impaired", "Note: read this", "see CYP2D6: x"]"#,
            r#"["2D6: impaired", "CYP2D6  x: impaired", "note: read this"]"#,
            r#"["Other considerations: x", "cyp2d6 poor: x", "see cyp2d6: x"]"#,
            r#"[7, null, {"CYP2D6": "impaired"}]"#,
            r#""CYP2D6: impaired""#,
            "null",
        ] {
            assert!(genes(none).is_empty(), "{none}: {:?}", genes(none));
        }
    }

    /// A gene the annotation names only in its implications is a dependency
    /// of the other gene's entry, with nothing to check it against, and
    /// gets no entry of its own.
    #[test]
    fn a_gene_named_only_in_the_implications_is_a_dependency_without_an_entry() {
        let report = |implications: &str| {
            pycompat::json::loads(&format!(
                r#"{{"drugs": {{"CPIC Guideline Annotation": {{"amitriptyline": {{
                    "name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Strong", {implications}
                    "drugRecommendation": "Synthetic joint recommendation.",
                    "phenotypes": {{"CYP2C19": "Poor Metabolizer"}},
                    "genotypes": [{{"diplotypes": [{{"gene": "CYP2C19", "label": "*2/*2"}}]}}]
                    }}]}}]}}}}}}}}"#
            ))
            .unwrap()
        };
        let co_genes = |implications: &str| -> Vec<(String, Vec<String>)> {
            drug_guidance(&report(implications))
                .into_iter()
                .map(|(gene, entries)| {
                    let co = entries
                        .iter()
                        .flat_map(|e| e.co_genes.iter().map(|c| c.gene.clone()))
                        .collect();
                    (gene, co)
                })
                .collect()
        };
        let own = |co: &[&str]| {
            vec![(
                "CYP2C19".to_owned(),
                co.iter().map(|g| (*g).to_owned()).collect::<Vec<_>>(),
            )]
        };
        // The control: no implication for another gene, no dependency.
        assert_eq!(co_genes(""), own(&[]));
        assert_eq!(
            co_genes(r#""implications": ["CYP2C19: impaired"],"#),
            own(&[])
        );
        assert_eq!(
            co_genes(r#""implications": ["CYP2D6: n/a", "CYP2C19: impaired"],"#),
            own(&[])
        );
        assert_eq!(
            co_genes(r#""implications": ["CYP2D6: impaired", "CYP2C19: impaired"],"#),
            own(&["CYP2D6"])
        );
        // The dependency holds the entry whatever the gene's call is: the
        // annotation gives nothing to compare the call with.
        let data = report(r#""implications": ["CYP2D6: impaired"],"#);
        let guidance = drug_guidance(&data);
        let entry = &guidance.iter().find(|(g, _)| *g == "CYP2C19").unwrap().1[0];
        for call in [
            GeneCall::single(
                "CYP2D6".into(),
                "*4/*4".into(),
                "Poor Metabolizer".into(),
                true,
            ),
            GeneCall::single(
                "CYP2D6".into(),
                "Unknown/Unknown".into(),
                "No Result".into(),
                false,
            ),
        ] {
            assert!(
                !unresolved_co_genes_held(entry, &[call], &HashMap::new()).is_empty(),
                "{entry:?}"
            );
        }
        assert!(!unresolved_co_genes_held(entry, &[], &HashMap::new()).is_empty());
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
            participants: BTreeSet::from(["NUDT15".to_owned()]),
            tuples: BTreeSet::new(),
            messages: Vec::new(),
            scoped_messages: Vec::new(),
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
            source: crate::report::CallSource::Outside,
            called: false,
            ..call(&format!("{} (step 36)", crate::status::UNCLEAR))
        };
        assert_eq!(unclear.status(), Status::Unclear);
        assert_eq!(held(normal, unclear), ["NUDT15, which is not called here"]);
    }

    const A: &str = "*1/*3A";
    const B: &str = "*1/*3C";
    const X: &str = "*1/*2";
    const Y: &str = "*1/*3";

    /// A report whose azathioprine annotations each list the (TPMT, NUDT15)
    /// genotype pairs given, all with one recommendation. An empty NUDT15
    /// label makes a genotype that names TPMT alone.
    fn paired(annotations: &[&[(&str, &str)]]) -> GuidanceMap {
        let annotations: Vec<String> = annotations
            .iter()
            .map(|pairs| {
                let genotypes: Vec<String> = pairs
                    .iter()
                    .map(|(tpmt, nudt15)| {
                        let nudt15 = if nudt15.is_empty() {
                            String::new()
                        } else {
                            format!(r#",{{"gene":"NUDT15","label":"{nudt15}"}}"#)
                        };
                        format!(
                            r#"{{"diplotypes":[{{"gene":"TPMT","label":"{tpmt}"}}{nudt15}]}}"#
                        )
                    })
                    .collect();
                format!(
                    r#"{{"classification":"Strong","drugRecommendation":"Synthetic paired recommendation.",
                    "phenotypes":{{"TPMT":"Intermediate Metabolizer","NUDT15":"Intermediate Metabolizer"}},
                    "genotypes":[{}]}}"#,
                    genotypes.join(",")
                )
            })
            .collect();
        let json = format!(
            r#"{{"drugs":{{"CPIC Guideline Annotation":{{
                "azathioprine":{{"guidelines":[{{"annotations":[{}]}}]}}
            }}}}}}"#,
            annotations.join(",")
        );
        drug_guidance(&pycompat::json::loads(&json).unwrap())
    }

    /// Whether the paired recommendation is given under TPMT and under
    /// NUDT15 for a sample with these possible diplotypes of each.
    fn given(guidance: &GuidanceMap, tpmt: &[&str], nudt15: &[&str]) -> (bool, bool) {
        let call = |gene: &str, labels: &[&str]| GeneCall {
            labels: labels.iter().map(|l| (*l).to_owned()).collect(),
            ..GeneCall::single(
                gene.to_owned(),
                labels[0].to_owned(),
                "Intermediate Metabolizer".to_owned(),
                true,
            )
        };
        let calls = [call("TPMT", tpmt), call("NUDT15", nudt15)];
        let under = |own: &GeneCall| {
            let rows = matching(own, &guidance[&own.gene]).common_rows(&calls, &HashMap::new());
            assert!(rows.len() <= 1, "{rows:?}");
            rows.iter().any(|(_, why)| why.is_empty())
        };
        (under(&calls[0]), under(&calls[1]))
    }

    #[test]
    fn a_combined_recommendation_is_for_the_genotype_pairs_its_annotation_lists() {
        // One annotation for (A, X) and (B, Y): not for (A, Y) or (B, X).
        for pairs in [[(A, X), (B, Y)], [(B, Y), (A, X)]] {
            let guidance = paired(&[&pairs]);
            for (tpmt, nudt15, listed) in [(A, X, true), (B, Y, true), (A, Y, false), (B, X, false)]
            {
                assert_eq!(
                    given(&guidance, &[tpmt], &[nudt15]),
                    (listed, listed),
                    "TPMT {tpmt} with NUDT15 {nudt15}"
                );
            }
        }
        // A sample whose two genes each have two possible diplotypes needs
        // all four pairs, in one annotation or in several.
        let all = [(A, X), (A, Y), (B, X), (B, Y)];
        for guidance in [
            paired(&[&all]),
            paired(&[&all[..2], &all[2..]]),
            paired(&[&all[..1], &all[1..2], &all[2..3], &all[3..]]),
        ] {
            assert_eq!(given(&guidance, &[A, B], &[X, Y]), (true, true));
            assert_eq!(given(&guidance, &[B], &[Y, X]), (true, true));
        }
        let guidance = paired(&[&[(A, X), (B, Y)]]);
        assert_eq!(given(&guidance, &[A, B], &[X, Y]), (false, false));
        assert_eq!(given(&guidance, &[A, B], &[X]), (false, false));
    }

    #[test]
    fn a_genotype_that_leaves_a_gene_out_does_not_stand_for_the_pair() {
        // (A, X) is listed in full. B is listed with no NUDT15, or with
        // NUDT15 without a result: that is not (B, X), and not (B, Y).
        for partial in [(B, ""), (B, "Unknown/Unknown")] {
            for pairs in [[(A, X), partial], [partial, (A, X)]] {
                let guidance = paired(&[&pairs]);
                let what = format!("{pairs:?}");
                assert_eq!(given(&guidance, &[A], &[X]), (true, true), "{what}");
                assert_eq!(given(&guidance, &[B], &[X]), (false, false), "{what}");
                assert_eq!(given(&guidance, &[B], &[Y]), (false, false), "{what}");
                assert_eq!(given(&guidance, &[A, B], &[X]), (false, false), "{what}");
            }
        }
        // A genotype that names NUDT15 with no result, alone: the annotation
        // still gives NUDT15 a phenotype, so it is for the pair, and it
        // lists no genotype of the pair.
        let guidance = paired(&[&[(B, "Unknown/Unknown")]]);
        assert_eq!(given(&guidance, &[B], &[X]), (false, false));
        // The control, an annotation whose genotypes never name NUDT15: only
        // its phenotype speaks for the gene, and the call has that phenotype.
        let guidance = paired(&[&[(B, "")]]);
        assert_eq!(given(&guidance, &[B], &[X]), (true, true));
        assert_eq!(given(&guidance, &[A], &[X]), (false, false));
    }

    #[test]
    fn a_row_for_one_possible_diplotype_does_not_stand_for_the_others() {
        // Two annotations with the same words: one for (A, X), one for
        // (B, Y). A sample that is A or B, with NUDT15 X, has the pair
        // (B, X), which neither lists: the (A, X) row must not release it.
        for annotations in [[[(A, X)], [(B, Y)]], [[(B, Y)], [(A, X)]]] {
            let guidance = paired(&[&annotations[0], &annotations[1]]);
            assert_eq!(given(&guidance, &[A, B], &[X]), (false, false));
            assert_eq!(given(&guidance, &[B, A], &[X]), (false, false));
            // The controls: each listed pair alone.
            assert_eq!(given(&guidance, &[A], &[X]), (true, true));
            assert_eq!(given(&guidance, &[B], &[Y]), (true, true));
        }
        // The same words for (A, X) and (B, X), in one annotation or in
        // two: the sample that is A or B with X gets them either way.
        for guidance in [
            paired(&[&[(A, X), (B, X)]]),
            paired(&[&[(A, X)], &[(B, X)]]),
        ] {
            assert_eq!(given(&guidance, &[A, B], &[X]), (true, true));
        }
    }

    #[test]
    fn a_changed_gene_with_an_unread_position_keeps_only_its_own_recommendations() {
        let json = r#"{"drugs":{"CPIC Guideline Annotation":{
            "azathioprine":{"guidelines":[{"annotations":[{"classification":"Strong",
                "drugRecommendation":"For the pair.",
                "phenotypes":{"TPMT":"Intermediate Metabolizer","NUDT15":"Intermediate Metabolizer"},
                "genotypes":[{"diplotypes":[{"gene":"TPMT","label":"*1/*3A"},{"gene":"NUDT15","label":"*1/*2"}]}]}]}]},
            "thioguanine":{"guidelines":[{"annotations":[{"classification":"Strong",
                "drugRecommendation":"For NUDT15 alone.",
                "phenotypes":{"NUDT15":"Intermediate Metabolizer"},
                "genotypes":[{"diplotypes":[{"gene":"NUDT15","label":"*1/*2"}]}]}]}]}
        }}}"#;
        let guidance = drug_guidance(&pycompat::json::loads(json).unwrap());
        let im = "Intermediate Metabolizer";
        let tpmt = GeneCall::single("TPMT".into(), "*1/*3A".into(), im.into(), true);
        let read = GeneCall::single("NUDT15".into(), "*1/*2".into(), im.into(), true);
        let unread = GeneCall {
            unread: vec!["rs116855232".to_owned()],
            ..read.clone()
        };
        let rows = |nudt15: &GeneCall| -> Vec<(String, Vec<String>)> {
            matching(nudt15, &guidance["NUDT15"])
                .common_rows(&[tpmt.clone(), nudt15.clone()], &HashMap::new())
                .into_iter()
                .map(|(row, why)| (row.rec.clone(), why))
                .collect()
        };
        assert_eq!(
            rows(&read),
            [
                ("For the pair.".to_owned(), Vec::new()),
                ("For NUDT15 alone.".to_owned(), Vec::new())
            ]
        );
        assert_eq!(
            rows(&unread),
            [
                (
                    "For the pair.".to_owned(),
                    vec![
                        "NUDT15's own call, which is incomplete here (positions not read: rs116855232)"
                            .to_owned()
                    ]
                ),
                ("For NUDT15 alone.".to_owned(), Vec::new())
            ]
        );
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
            participants: BTreeSet::new(),
            tuples: BTreeSet::new(),
            messages: Vec::new(),
            scoped_messages: Vec::new(),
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
            participants: BTreeSet::new(),
            tuples: BTreeSet::new(),
            messages: Vec::new(),
            scoped_messages: Vec::new(),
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
        assert!(lines[1].contains("Confirm with the current CPIC guideline"));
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
