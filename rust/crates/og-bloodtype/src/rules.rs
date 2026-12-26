//! The rules: from the sites to one row per blood group system.
//!
//! Read phase for the Duffy GATA box and for null variants that share a
//! phase set. Confidence depends on the genotype evidence and the limits
//! of the assay. BAM depth describes coverage and does not supply a genotype.

use crate::Error;
use crate::genotypes::{Genotyped, MIN_DEPTH, Site, Status};
use crate::markers::Regions;
use og_cn::catalog::{CallRule, Locus};
use og_cn::engine::{self, AssessError, Means, Reason, Sex};
use pycompat::fmt::fixed;
use std::collections::HashMap;
use std::sync::LazyLock;

/// The exons an RHD-CE(3-7)-D hybrid takes from RHCE.
pub const RHD_HYBRID_EXONS: [i64; 5] = [3, 4, 5, 6, 7];
pub const NOT_DETERMINED: &str = "not determined";
pub const NOT_ASSESSED: &str = "not assessed";

/// The note of a null system whose null variants phase leaves on one copy
/// or on both.
const POSSIBLE_LOSS: &str = "possible loss of the antigen: phase does not resolve whether null variants affect one chromosome or both";

/// The note of one SMIM1 null copy: the antigen reads present, but weak.
const VEL_ONE_NULL: &str = "one SMIM1 null copy: Vel expression is often weak and some serology types it Vel-negative; the SMIM1 expression variant rs1175550 is not read; the confidence is capped at medium for the expression, not the genotype";

/// The note of a system read from null rows, while the antigen reads present.
const NULL_LIMIT: &str = "a null allele the table does not hold (one of two or more variants, or a large deletion) goes unseen";
/// The note of a red cell system read from its antigen markers with no null
/// rows in the table: a null or variant allele can sit behind an intact marker.
fn marker_limit(system: &str) -> Option<&'static str> {
    match system {
        "RhCE" => Some(
            "a prediction from c.307C>T and c.676G>C alone: RHCE null and variant alleles (for example Rhnull, D--, RHCE*CeN) are not read",
        ),
        "MNS" | "Lutheran" | "Diego" | "Colton" => Some(
            "a prediction from the antigen markers alone: null and variant alleles are not read",
        ),
        // The alleles of `DOMBROCK_HIGH`: "looked for", since a site can have
        // no call, and the row then says that antigen is not read.
        "Dombrock" => Some(
            "a prediction from the antigen markers: of the variant alleles only Hy- (c.323G>T) and Jo(a-) (c.350C>T) are looked for; null alleles (Gy(a-)) and other variant alleles (for example DOYA-, DOMR-, DOLG-) are not read",
        ),
        _ => None,
    }
}

/// A two-allele site: its label and its phenotype template, where
/// `{antigen}` is replaced by `+` or `-`. The antigen names are the marker
/// table's `ref_means` and `alt_means`. A third antigen read at another site
/// (Kpc at KEL c.842) shows only when the genome carries it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pair {
    pub label: String,
    pub template: String,
}

/// HPA-7 to -35 (HPA-15 has its own line): one site each, the a antigen on
/// the reference allele and the low-prevalence b antigen on the alternative.
pub const HPA_RARE: [&str; 28] = [
    "HPA7_1297",
    "HPA8_1984",
    "HPA9_2602",
    "HPA10_263",
    "HPA11_1976",
    "HPA12_119",
    "HPA13_2483",
    "HPA14_1909",
    "HPA16_497",
    "HPA17_662",
    "HPA18_2235",
    "HPA19_487",
    "HPA20_1949",
    "HPA21_1960",
    "HPA22_584",
    "HPA23_1942",
    "HPA24_1508",
    "HPA25_3347",
    "HPA26_1818",
    "HPA27_2614",
    "HPA28_2311",
    "HPA29_98",
    "HPA30_2511",
    "HPA31_368",
    "HPA32_521",
    "HPA33_1373",
    "HPA34_349",
    "HPA35_1514",
];

/// The number of an `HPA<k>_<pos>` name.
fn hpa_number(name: &str) -> &str {
    name[3..].split('_').next().unwrap_or_default()
}

/// Every two-allele site, by marker name, in the order the rules list them.
pub static PAIRS: LazyLock<Vec<(String, Pair)>> = LazyLock::new(|| {
    let fixed: [(&str, &str, &str); 22] = [
        ("RHCE_307", "C/c", "C{C}c{c}"),
        ("RHCE_676", "E/e", "E{E}e{e}"),
        ("KEL_578", "K/k", "K{K}k{k}"),
        ("KEL_841", "Kp", "Kp(a{Kpa}b{Kpb}c{Kpc})"),
        ("KEL_1790", "Js", "Js(a{Jsa}b{Jsb})"),
        ("JK_838", "Jk", "Jk(a{Jka}b{Jkb})"),
        ("GYPA_59", "M/N", "M{M}N{N}"),
        ("GYPB_143", "S/s", "S{S}s{s}"),
        ("LU_230", "Lu", "Lu(a{Lua}b{Lub})"),
        ("DI_2561", "Di", "Di(a{Dia}b{Dib})"),
        ("DO_793", "Do", "Do(a{Doa}b{Dob})"),
        ("CO_134", "Co", "Co(a{Coa}b{Cob})"),
        ("HPA1_176", "HPA-1", "HPA-1(a{1a}b{1b})"),
        ("HPA2_482", "HPA-2", "HPA-2(a{2a}b{2b})"),
        ("HPA3_2621", "HPA-3", "HPA-3(a{3a}b{3b})"),
        ("HPA4_506", "HPA-4", "HPA-4(a{4a}b{4b})"),
        ("HPA5_1600", "HPA-5", "HPA-5(a{5a}b{5b})"),
        ("HPA6_1544", "HPA-6", "HPA-6(a{6a}b{6b})"),
        ("HPA15_2108", "HPA-15", "HPA-15(a{15a}b{15b})"),
        ("HNA3_461", "HNA-3", "HNA-3(a{3a}b{3b})"),
        ("HNA4_230", "HNA-4", "HNA-4(a{4a}b{4b})"),
        ("HNA5_2372", "HNA-5", "HNA-5(a{5a}b{5b})"),
    ];
    let mut out: Vec<(String, Pair)> = fixed
        .iter()
        .map(|(n, l, t)| {
            (
                (*n).to_owned(),
                Pair {
                    label: (*l).to_owned(),
                    template: (*t).to_owned(),
                },
            )
        })
        .collect();
    for n in HPA_RARE {
        let k = hpa_number(n);
        out.push((
            n.to_owned(),
            Pair {
                label: format!("HPA-{k}"),
                template: format!("HPA-{k}(a{{{k}a}}b{{{k}b}})"),
            },
        ));
    }
    out
});

/// The two-allele site called `name`.
pub fn pair(name: &str) -> Option<&'static Pair> {
    PAIRS.iter().find(|(n, _)| n == name).map(|(_, p)| p)
}

/// A system read from its null rows alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NullSystem {
    pub system: &'static str,
    /// The phenotype with the antigen.
    pub plus: &'static str,
    /// The phenotype without it.
    pub minus: &'static str,
    /// The allele label of a working copy.
    pub ok: &'static str,
    /// The allele label of a null copy.
    pub null: &'static str,
}

pub const NULL_SYSTEMS: [NullSystem; 5] = [
    NullSystem {
        system: "Vel",
        plus: "Vel+",
        minus: "Vel-",
        ok: "Vel",
        null: "null",
    },
    NullSystem {
        system: "Langereis",
        plus: "Lan+",
        minus: "Lan-",
        ok: "Lan",
        null: "null",
    },
    NullSystem {
        system: "Junior",
        plus: "Jr(a+)",
        minus: "Jr(a-)",
        ok: "Jra",
        null: "null",
    },
    NullSystem {
        system: "H",
        plus: "H+",
        minus: "H-",
        ok: "H",
        null: "h",
    },
    NullSystem {
        system: "Secretor",
        plus: "secretor",
        minus: "non-secretor",
        ok: "Se",
        null: "se",
    },
];

fn null_system(system: &str) -> Option<&'static NullSystem> {
    NULL_SYSTEMS.iter().find(|s| s.system == system)
}

/// Systems with two-allele sites whose null rows silence a chromosome.
pub const NULL_HOSTS: [&str; 2] = ["Kell", "Kidd"];

/// HNA-1 (FCGR3B): FCGR3B*01 (HNA-1a) and *02 (HNA-1b) differ at c.108,
/// c.114, c.194, c.244 and c.316; *03 (HNA-1c) is *02 with c.233C>A and
/// carries HNA-1b as well. GRCh38 carries the *02 base at four of the five
/// and the *01 base at c.194, so the call counts HNA-1a on the four and only
/// checks c.194.
pub const HNA1_SITES: [&str; 4] = ["FCGR3B_108", "FCGR3B_114", "FCGR3B_244", "FCGR3B_316"];

/// ABCG2 c.421C>A (p.Gln141Lys, rs2231142), ISBT ABCG2*01W.01: a weak Jra
/// allele, Jr(a+w), on about 30% of East Asian and 10% of European
/// chromosomes. The Junior row reads it beside the null rows when the
/// marker table has it (a table without it reads as before).
pub const JR_WEAK: &str = "JR_421";

/// The sites the special rules (ABO, RhD, Duffy, HNA-1, Kell's Kpc,
/// Dombrock's Hy and Jo(a), and Kidd's weak allele) read by name.
pub const SPECIAL_SITES: [&str; 21] = [
    "ABO_261",
    "ABO_802",
    "ABO_803",
    "ABO_796",
    "ABO_1061",
    "ABO_804",
    "RHD_PSI_DUP",
    "RHD_PSI_609",
    "FY_125",
    "FY_GATA",
    "FY_265",
    "FCGR3B_108",
    "FCGR3B_114",
    "FCGR3B_244",
    "FCGR3B_316",
    "FCGR3B_194",
    "FCGR3B_233",
    "DO_323",
    "DO_350",
    "KEL_842",
    "JK_130",
];

/// Dombrock's high-prevalence antigens read beside Do(a)/Do(b): the site,
/// the antigen and the phenotype without it. Hy is lost on DO*B with ART4
/// c.323G>T, Jo(a) on DO*A with c.350C>T; both alleles are found mostly in
/// people of African ancestry.
const DOMBROCK_HIGH: [(&str, &str, &str); 2] =
    [("DO_323", "Hy", "Hy-"), ("DO_350", "Joa", "Jo(a-)")];

/// KEL c.842G>A (Kpc), in the codon of c.841C>T (Kpa): a copy with it
/// carries Kpc and neither Kpa nor Kpb. It is read with `KEL_841`.
const KPC_SITE: &str = "KEL_842";

/// A system and its two-allele sites (`None` for ABO, RhD, Duffy, HNA-1
/// and the systems read from null rows alone).
pub type System = (String, Option<Vec<&'static str>>);

/// The systems in their base order (the report then lists first the ones
/// that lack a high-prevalence antigen).
pub static SYSTEMS: LazyLock<Vec<System>> = LazyLock::new(|| {
    let s = |name: &str, sites: &[&'static str]| (name.to_owned(), Some(sites.to_vec()));
    let none = |name: &str| (name.to_owned(), None);
    let mut out = vec![
        none("ABO"),
        none("RhD"),
        s("RhCE", &["RHCE_307", "RHCE_676"]),
        s("Kell", &["KEL_578", "KEL_841", "KEL_1790"]),
        none("Duffy"),
        s("Kidd", &["JK_838"]),
        s("MNS", &["GYPA_59", "GYPB_143"]),
        s("Lutheran", &["LU_230"]),
        s("Diego", &["DI_2561"]),
        s("Dombrock", &["DO_793"]),
        s("Colton", &["CO_134"]),
        none("Vel"),
        none("Langereis"),
        none("Junior"),
        none("H"),
        none("Secretor"),
        s("HPA-1", &["HPA1_176"]),
        s("HPA-2", &["HPA2_482"]),
        s("HPA-3", &["HPA3_2621"]),
        s("HPA-4", &["HPA4_506"]),
        s("HPA-5", &["HPA5_1600"]),
        s("HPA-6", &["HPA6_1544"]),
    ];
    let rare = |below: bool| {
        HPA_RARE
            .iter()
            .filter(move |n| {
                let k: u32 = hpa_number(n).parse().unwrap_or(0);
                if below { k < 15 } else { k > 15 }
            })
            .map(|n| (format!("HPA-{}", hpa_number(n)), Some(vec![*n])))
    };
    out.extend(rare(true));
    out.push(s("HPA-15", &["HPA15_2108"]));
    out.extend(rare(false));
    out.extend([
        none("HNA-1"),
        s("HNA-3", &["HNA3_461"]),
        s("HNA-4", &["HNA4_230"]),
        s("HNA-5", &["HNA5_2372"]),
    ]);
    out
});

/// One row of the table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub system: String,
    pub phenotype: String,
    pub genotype: String,
    pub confidence: &'static str,
    pub note: String,
    /// The high-prevalence antigens the person lacks: such a row is listed first.
    pub lacks_high: Vec<String>,
}

impl Row {
    fn new(
        system: &str,
        phenotype: impl Into<String>,
        genotype: impl Into<String>,
        confidence: &'static str,
        note: impl Into<String>,
    ) -> Row {
        Row {
            system: system.to_owned(),
            phenotype: phenotype.into(),
            genotype: genotype.into(),
            confidence,
            note: note.into(),
            lacks_high: Vec::new(),
        }
    }

    fn not_determined(system: &str, note: impl Into<String>) -> Row {
        Row::new(system, NOT_DETERMINED, ".", NOT_DETERMINED, note)
    }

    fn not_assessed(system: &str, note: impl Into<String>) -> Row {
        Row::new(system, NOT_ASSESSED, ".", NOT_ASSESSED, note)
    }

    fn add_note(&mut self, part: &str) {
        self.note = join_parts([self.note.as_str(), part]);
    }

    /// Says that the call at `s` needs confirmation, once per row.
    fn add_confirm(&mut self, s: &Site) {
        if let Some(note) = s.unverified.map(confirm_note)
            && !self.note.contains(&note)
        {
            self.add_note(&note);
        }
    }
}

/// `"; ".join(x for x in parts if x)`.
fn join_parts<'a>(parts: impl IntoIterator<Item = &'a str>) -> String {
    parts
        .into_iter()
        .filter(|p| !p.is_empty())
        .collect::<Vec<_>>()
        .join("; ")
}

/// `[x] * n`, empty for n <= 0.
fn rep(x: &str, n: i64) -> impl Iterator<Item = &str> {
    std::iter::repeat_n(x, usize::try_from(n).unwrap_or(0))
}

fn sign(present: bool) -> &'static str {
    if present { "+" } else { "-" }
}

fn status_part(s: &Site) -> String {
    if s.stray > 0 && s.n.is_some() && !s.row.is_null() {
        return stray_part(s);
    }
    let base = format!("{}: {}", s.row.hgvs, s.status.as_str());
    if s.note.is_empty() {
        base
    } else {
        format!("{base} ({})", s.note)
    }
}

fn is_stray(s: &Site) -> bool {
    s.note.starts_with("another allele")
}

/// Why a two-allele site with a copy of another ALT is not determined: the
/// marker ALT copies it saw, the REF copy when one was called, and the other
/// allele. A call has two copies (a haploid call is no call), so the REF
/// copies are what the marker ALT and the other ALT leave.
fn stray_part(s: &Site) -> String {
    let n = s.n.unwrap_or(0);
    let r = 2 - n - s.stray;
    if r > 0 {
        format!(
            "{}: {} x{n}, {} x{r} and {}, so the other copy is not determined",
            s.row.hgvs, s.row.alt_means, s.row.ref_means, s.note
        )
    } else {
        format!(
            "{}: {} x{n} and {}, so {} is not determined",
            s.row.hgvs, s.row.alt_means, s.note, s.row.ref_means
        )
    }
}

/// Confidence from the sites a call used: low for a caveat, a stray
/// allele, a weak call or a call that needs confirmation (an array call or
/// one with no read quality), else high. Another ALT at a null row's position is not that null
/// allele and leaves the antigens read, so it is only named in the note.
fn level_of(used: &[&Site]) -> &'static str {
    for s in used {
        if !s.row.caveat.is_empty()
            || (is_stray(s) && !s.row.is_null())
            || !s.weak.is_empty()
            || s.unverified.is_some()
        {
            return "low";
        }
    }
    "high"
}

fn weak_note(s: &Site) -> String {
    format!("{}: weak call ({})", s.row.hgvs, s.weak)
}

fn confirm_note(why: &str) -> String {
    format!("{why}: confirm by serology or a clinical genotyping lab")
}

fn notes_of(used: &[&Site], extra: Vec<String>) -> String {
    let mut out = extra;
    for s in used {
        if !s.row.caveat.is_empty() && !out.contains(&s.row.caveat) {
            out.push(s.row.caveat.clone());
        }
        if is_stray(s) {
            out.push(format!("{}: {}", s.row.hgvs, s.note));
        }
        if !s.weak.is_empty() {
            out.push(weak_note(s));
        }
        if let Some(why) = s.unverified {
            let note = confirm_note(why);
            if !out.contains(&note) {
                out.push(note);
            }
        }
    }
    out.join("; ")
}

fn unknown(system: &str, missing: &[&Site], extra: &str) -> Row {
    let why = missing
        .iter()
        .map(|s| status_part(s))
        .collect::<Vec<_>>()
        .join("; ");
    Row::not_determined(system, join_parts([extra, why.as_str()]))
}

/// The copies left of each antigen of a two-allele site, alt first.
type Left = Vec<(String, i64)>;

fn count(left: &Left, antigen: &str) -> i64 {
    left.iter()
        .rev()
        .find(|(a, _)| a == antigen)
        .map_or(0, |(_, c)| *c)
}

fn site_left(s: &Site, n: i64) -> Left {
    vec![
        (s.row.alt_means.clone(), n),
        (s.row.ref_means.clone(), 2 - n),
    ]
}

/// (phenotype part, genotype part) of one two-allele site, or `None`.
/// `left` holds the antigens' copies after null copies took theirs (default:
/// the site's own).
fn pair_part(name: &str, s: &Site, left: Option<&Left>) -> Option<(String, String)> {
    let own;
    let left = match (left, s.n) {
        (Some(l), _) => l,
        // A copy of another ALT is neither antigen of the pair as the table
        // reads it: the reference antigen is not determined.
        (None, Some(_)) if s.stray > 0 => return None,
        (None, Some(n)) => {
            own = site_left(s, n);
            &own
        }
        (None, None) => return None,
    };
    let (alt, rf) = (&s.row.alt_means, &s.row.ref_means);
    let mut antigens: Vec<&str> = vec![alt, rf];
    for (a, _) in left {
        if !antigens.contains(&a.as_str()) {
            antigens.push(a);
        }
    }
    let mut pheno = pair(name)
        .expect("a two-allele site has a template")
        .template
        .clone();
    let mut alleles: Vec<&str> = Vec::new();
    for (i, a) in antigens.iter().enumerate() {
        let c = count(left, a);
        // A third antigen (Kpc) shows only when the genome carries it.
        if i < 2 || c > 0 {
            pheno = pheno.replace(&format!("{{{a}}}"), sign(c > 0));
        }
        alleles.extend(rep(a, c));
    }
    // Drop each antigen left unshown, with the letter before it: `c{Kpc}`.
    while let Some(i) = pheno.find('{') {
        let j = i + pheno[i..].find('}').expect("a closed antigen name");
        pheno.replace_range(i.saturating_sub(1)..=j, "");
    }
    alleles.sort_unstable();
    let pad = 2 - alleles.len() as i64;
    alleles.extend(rep("null", pad));
    Some((pheno, alleles.join("/")))
}

fn null_rows<'a>(system: &str, sites: &'a Genotyped) -> Vec<&'a Site> {
    sites
        .values()
        .filter(|s| s.row.system == system && s.row.is_null())
        .collect()
}

/// A system's null rows read together.
struct NullCopies<'a> {
    /// One marker site per established null copy, at most two copies.
    copies: Vec<&'a Site>,
    /// More than one null marker is present but their phase does not resolve how many copies.
    ambiguous_phase: bool,
    /// The null sites with copies.
    found: Vec<&'a Site>,
    /// The null sites not determined.
    missing: Vec<&'a Site>,
    extra: Vec<String>,
}

fn null_copies<'a>(nulls: &[&'a Site]) -> NullCopies<'a> {
    let missing: Vec<&Site> = nulls.iter().copied().filter(|s| s.n.is_none()).collect();
    let found: Vec<&Site> = nulls
        .iter()
        .copied()
        .filter(|s| s.n.is_some_and(|n| n != 0))
        .collect();
    let mut extra = Vec::new();
    if !found.is_empty() {
        let list: Vec<String> = found
            .iter()
            .map(|s| format!("{} x{}", s.row.hgvs, s.n.unwrap_or(0)))
            .collect();
        extra.push(format!(
            "null allele{}: {}",
            if found.len() > 1 { "s" } else { "" },
            list.join(", ")
        ));
    }
    let mut copies = Vec::new();
    let mut ambiguous_phase = false;
    if let Some(s) = found.iter().copied().find(|s| s.n == Some(2)) {
        copies.extend([s, s]);
    } else if let Some(&first) = found.first() {
        copies.push(first);
        if found.len() > 1 {
            let mut by_block = HashMap::new();
            for s in &found {
                if let Some(p) = &s.phase
                    && p.alt_on[0] != p.alt_on[1]
                {
                    let seen = by_block.entry(&p.block).or_insert([None, None]);
                    let hap = if p.alt_on[0] { 0 } else { 1 };
                    if let Some(other) = seen[1 - hap] {
                        copies = vec![other, *s];
                        break;
                    }
                    seen[hap] = Some(*s);
                }
            }
            if copies.len() == 2 {
                extra.push("phase places null variants on both chromosomes".to_owned());
            } else if first.phase.as_ref().is_some_and(|p| {
                p.alt_on[0] != p.alt_on[1] && found.iter().all(|s| s.phase.as_ref() == Some(p))
            }) {
                extra.push("phase places the null variants on the same chromosome".to_owned());
            } else {
                ambiguous_phase = true;
                extra.push(POSSIBLE_LOSS.to_owned());
            }
        }
    }
    if !missing.is_empty() {
        let first: Vec<String> = missing
            .iter()
            .take(3)
            .map(|s| format!("{}: {}", s.row.hgvs, s.status.as_str()))
            .collect();
        extra.push(format!(
            "{} null row{} not determined ({}{})",
            missing.len(),
            if missing.len() > 1 { "s" } else { "" },
            first.join("; "),
            if missing.len() > 3 { "; ..." } else { "" }
        ));
    }
    NullCopies {
        copies,
        ambiguous_phase,
        found,
        missing,
        extra,
    }
}

/// Incomplete null evidence lowers confidence if one or both copies could
/// still express an antigen.
fn null_confidence(used: &[&Site], nc: &NullCopies<'_>) -> &'static str {
    let conf = level_of(used);
    if conf == "high" && nc.copies.len() < 2 && !nc.missing.is_empty() {
        return "medium";
    }
    conf
}

fn hp_prefix(system: &str) -> String {
    if system.starts_with("HPA-") || system.starts_with("HNA-") {
        format!("{}-", system.split('-').next().unwrap_or_default())
    } else {
        String::new()
    }
}

/// Marks the row with the high-prevalence antigens it lacks (the table's
/// `high_prevalence` column), which [`predict`] lists first.
fn with_lacks(mut row: Row, lacks: &[String], used: &[&Site]) -> Row {
    let hp: Vec<&str> = used
        .iter()
        .map(|s| s.row.high_prevalence.as_str())
        .filter(|h| !h.is_empty())
        .collect();
    let mut gone: Vec<String> = Vec::new();
    for a in lacks {
        if !gone.contains(a) && hp.contains(&a.as_str()) {
            gone.push(a.clone());
        }
    }
    if !gone.is_empty() {
        let prefix = hp_prefix(&row.system);
        let names: Vec<String> = gone.iter().map(|a| format!("{prefix}{a}")).collect();
        row.add_note(&format!(
            "lacks {}, carried by most people (high prevalence)",
            names.join(", ")
        ));
        row.lacks_high = gone;
    }
    row
}

/// What lacking HPA-1a means beyond the shared platelet text: only an
/// HPA-1a-negative person can make anti-HPA-1a, so an HPA-1a/1a person who
/// lacks HPA-1b never gets it.
const HPA1A_MEANING: &str = "HPA-1a is the platelet antigen most often behind FNAIT in white populations: an HPA-1a-negative (HPA-1b/1b) mother can make anti-HPA-1a against an HPA-1a-positive baby";

/// The table's meaning column for the antigens the person lacks, as a note
/// part: `lacks HPA-1a: <meaning>`. Only rows with a meaning (HPA, HNA) give one.
/// HNA-5b is left out: ISBT defines HNA-5a (ITGAL*01) as the HNA-5 antigen,
/// and no antibody against the c.2372C allele's product is established, so
/// lacking it carries no antibody risk to name.
fn meaning(system: &str, lacks: &[String], used: &[&Site]) -> Vec<String> {
    let text = used
        .iter()
        .map(|s| s.row.meaning.as_str())
        .find(|m| !m.is_empty())
        .unwrap_or_default();
    let lacks: Vec<&String> = lacks
        .iter()
        .filter(|a| !(system == "HNA-5" && a.as_str() == "5b"))
        .collect();
    if text.is_empty() || lacks.is_empty() {
        return Vec::new();
    }
    let prefix = format!("{}-", system.split('-').next().unwrap_or_default());
    let names: Vec<String> = lacks.iter().map(|a| format!("{prefix}{a}")).collect();
    let text = if system == "HPA-1" && lacks.iter().any(|a| a.as_str() == "1a") {
        format!("{HPA1A_MEANING}; {text}")
    } else {
        text.to_owned()
    };
    vec![format!("lacks {}: {text}", names.join(", "))]
}

/// What KEL c.842 (Kpc) adds to the Kp site.
#[derive(Default)]
struct KpC<'a> {
    /// The c.842 site, when its call was read.
    site: Option<&'a Site>,
    /// c.842 has no call: a copy read as Kpb may carry Kpc.
    unread: bool,
    /// c.841 and c.842 leave a copy with both changes (more than two copies
    /// together, or one phase set that puts both on one copy): no Kp reading.
    clash: bool,
    /// One copy of each change, and phase does not show that they sit on
    /// opposite copies: both can sit on one, which then carries neither.
    unphased: bool,
    note: Option<String>,
}

/// Moves the Kpc copies of c.842 (`c`) out of the Kpb copies `l` holds for
/// c.841 (`kp`, with `n` copies of Kpa).
fn with_kpc<'a>(l: &mut Left, kp: &Site, n: i64, c: &'a Site) -> KpC<'a> {
    let Some(m) = c.n else {
        return KpC {
            unread: true,
            note: Some(format!("{} not read; {}", c.row.alt_means, status_part(c))),
            ..KpC::default()
        };
    };
    if n + m > 2 {
        return KpC {
            site: Some(c),
            clash: true,
            note: Some(format!(
                "{} x{n} and {} x{m} make more than two copies (a copy with both reads a stop codon)",
                kp.row.hgvs, c.row.hgvs
            )),
            ..KpC::default()
        };
    }
    // Phase as `null_copies` reads it: one phase set, the same haplotype.
    if n == 1 && m == 1 && kp.phase.is_some() && kp.phase == c.phase {
        return KpC {
            site: Some(c),
            clash: true,
            note: Some(format!(
                "phase places {} and {} on the same copy, which then reads a stop codon and carries neither {} nor {}",
                kp.row.hgvs, c.row.hgvs, kp.row.alt_means, c.row.alt_means
            )),
            ..KpC::default()
        };
    }
    if let Some(b) = l.iter_mut().find(|(a, _)| *a == c.row.ref_means) {
        b.1 -= m;
    }
    l.push((c.row.alt_means.clone(), m));
    // One phase set, the ALT on opposite haplotypes.
    let opposite = matches!(
        (&kp.phase, &c.phase),
        (Some(a), Some(b)) if a.block.is_some() && a.block == b.block && a.alt_on != b.alt_on
    );
    let unphased = n == 1 && m == 1 && !opposite;
    KpC {
        site: Some(c),
        unphased,
        note: unphased.then(|| {
            format!(
                "phase does not show that {} and {} sit on opposite copies: on one copy they would read a stop codon there, with neither {} nor {}, and the other copy would carry {}",
                kp.row.hgvs, c.row.hgvs, kp.row.alt_means, c.row.alt_means, kp.row.ref_means
            )
        }),
        ..KpC::default()
    }
}

/// What two null copies of a red-cell system mean: the person can make an
/// antibody to the high-prevalence antigen they lack. What that means for
/// blood use is the lab caveat's to say (LAB_TYPE_CAVEAT).
fn null_antibody(antigen: &str) -> String {
    format!(
        "a person who lacks {antigen} can make anti-{antigen}: a lab confirms the type by serology"
    )
}

fn system_pairs(system: &str, names: &[&str], sites: &Genotyped) -> Row {
    let (mut parts, mut genos) = (Vec::new(), Vec::new());
    let (mut used, mut missing): (Vec<&Site>, Vec<&Site>) = (Vec::new(), Vec::new());
    let nulls = null_rows(system, sites);
    let nc = null_copies(&nulls);
    if nc.ambiguous_phase {
        return unknown(system, &[], &nc.extra.join("; "));
    }
    let n = nc.copies.len();
    // What each null copy silences: one allele at every site, the one of its
    // null_on column first (the chromosome the ISBT table finds it on), else
    // the other.
    let mut left: Vec<(&str, Left)> = Vec::new();
    let mut kp = KpC::default();
    for &name in names {
        if let Some(n) = sites[name].n
            && sites[name].stray == 0
        {
            let mut l = site_left(&sites[name], n);
            if name == "KEL_841" {
                kp = with_kpc(&mut l, &sites[name], n, site(sites, KPC_SITE));
                if kp.clash {
                    continue;
                }
            }
            left.push((name, l));
        }
    }
    let mut phased_null: Vec<String> = Vec::new();
    let mut unphased_null_het = false;
    for &x in &nc.copies {
        let prefer: Vec<&str> = x.row.null_on.split_whitespace().collect();
        for (name, cnt) in &mut left {
            let s = &sites[*name];
            let r = &s.row;
            // With one null copy against a heterozygous antigen marker, read-backed
            // phase in the same phase set says which antigen copy the null silences;
            // without it, fall back to the ISBT null_on prior and cap confidence.
            let phased_pick = if n == 1
                && s.n == Some(1)
                && count(cnt, &r.ref_means) > 0
                && count(cnt, &r.alt_means) > 0
            {
                match (&x.phase, &s.phase) {
                    (Some(px), Some(ps)) if px.block.is_some() && px.block == ps.block => {
                        let silenced = if px.alt_on == ps.alt_on {
                            r.alt_means.clone()
                        } else {
                            r.ref_means.clone()
                        };
                        phased_null.push(format!(
                            "phase places {} on the {} copy",
                            x.row.hgvs, silenced
                        ));
                        Some(silenced)
                    }
                    _ => {
                        unphased_null_het = true;
                        None
                    }
                }
            } else {
                None
            };
            let pick = phased_pick
                .or_else(|| {
                    prefer
                        .iter()
                        .find(|a| count(cnt, a) > 0)
                        .map(|a| (*a).to_owned())
                })
                .or_else(|| {
                    [&r.ref_means, &r.alt_means]
                        .into_iter()
                        .find(|a| count(cnt, a) > 0)
                        .cloned()
                })
                .or_else(|| cnt.iter().find(|(_, c)| *c > 0).map(|(a, _)| a.clone()))
                .expect("a site holds two copies, more than the null copies take");
            if let Some(c) = cnt.iter_mut().rev().find(|(a, _)| *a == pick) {
                c.1 -= 1;
            }
        }
    }
    // Two null copies silence both chromosomes: a pair site with no call
    // still lacks both antigens.
    if n >= 2 {
        for &name in names {
            if !left.iter().any(|(n, _)| *n == name) {
                let r = &sites[name].row;
                left.push((
                    name,
                    vec![(r.alt_means.clone(), 0), (r.ref_means.clone(), 0)],
                ));
            }
        }
    }
    let left_of = |name: &str| left.iter().find(|(n, _)| *n == name).map(|(_, l)| l);
    for &name in names {
        let s = &sites[name];
        // Two null copies silence Kp too, wherever its changes sit.
        let part = if kp.clash && n < 2 && name == "KEL_841" {
            None
        } else {
            pair_part(name, s, left_of(name))
        };
        match part {
            None => {
                let label = &pair(name).expect("a two-allele site").label;
                parts.push(format!("{label} {NOT_DETERMINED}"));
                missing.push(s);
            }
            Some((p, g)) => {
                parts.push(p);
                genos.push(g);
                used.push(s);
            }
        }
    }
    if used.is_empty() {
        return unknown(system, &missing, "");
    }
    let mut used_all = used.clone();
    used_all.extend(kp.site);
    used_all.extend(nulls.iter().copied().filter(|s| s.n.is_some()));
    let mut conf = if missing.is_empty() {
        null_confidence(&used_all, &nc)
    } else {
        "low"
    };
    if kp.unread && conf == "high" {
        conf = "medium";
    }
    // Without read-backed phase between one null copy and a heterozygous
    // antigen marker, placing the null on the ISBT prior cannot be high confidence.
    if unphased_null_het && conf == "high" {
        conf = "medium";
    }
    // Another arrangement changes which antigen is present.
    if kp.unphased && n < 2 {
        conf = "low";
    }
    let mut extra: Vec<String> = missing.iter().map(|s| status_part(s)).collect();
    if !(kp.unphased && n >= 2) {
        extra.extend(kp.note);
    }
    extra.extend(nc.extra.iter().cloned());
    extra.extend(phased_null.iter().cloned());
    let placed: Vec<&Site> = nc
        .found
        .iter()
        .copied()
        .filter(|s| !s.row.null_on.is_empty())
        .collect();
    let on = |s: &Site| {
        s.row
            .null_on
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(", ")
    };
    if phased_null.is_empty() || unphased_null_het {
        if placed.len() == 1 {
            extra.push(format!(
                "each null copy is placed with {} first, the alleles the ISBT table finds it with (phase relative to antigen markers is not read)",
                on(placed[0])
            ));
        } else if !placed.is_empty() {
            let each: Vec<String> = placed
                .iter()
                .map(|s| format!("{}: {}", s.row.hgvs, on(s)))
                .collect();
            extra.push(format!(
                "each null copy is placed with the alleles the ISBT table finds it with first ({}; phase relative to antigen markers is not read)",
                each.join("; ")
            ));
        }
    }
    let mut lacks: Vec<String> = Vec::new();
    for &name in names {
        if let Some(l) = left_of(name) {
            lacks.extend(l.iter().filter(|(_, c)| *c == 0).map(|(a, _)| a.clone()));
        }
    }
    if n >= 2 {
        let antigen = &nc.found[0].row.ref_means;
        lacks.push(antigen.clone());
        extra.insert(
            0,
            format!("two null copies: no {system} antigen on the red cells ({antigen}-)"),
        );
        extra.insert(1, null_antibody(antigen));
    }
    let geno = if n >= 2 && missing.is_empty() {
        "null/null".to_owned()
    } else {
        genos.join(" ")
    };
    if !nulls.is_empty() && n < 2 {
        extra.push(NULL_LIMIT.to_owned());
    }
    if nulls.is_empty()
        && let Some(limit) = marker_limit(system)
    {
        extra.push(limit.to_owned());
    }
    extra.extend(meaning(system, &lacks, &used));
    let row = Row::new(
        system,
        parts.join(" "),
        geno,
        conf,
        notes_of(&used_all, extra),
    );
    with_lacks(row, &lacks, &used_all)
}

/// Dombrock's row with Hy and Jo(a) read: two copies of an allele that
/// loses one give `Hy-` or `Jo(a-)` after the Do(a)/Do(b) phenotype, and
/// the row lacks a high-prevalence antigen; one copy is named in the note.
/// Such red cells type Do(b) or Do(a) weakly.
fn dombrock(mut row: Row, sites: &Genotyped) -> Row {
    let shown = row.phenotype != NOT_DETERMINED && row.phenotype != NOT_ASSESSED;
    let (mut lacks, mut used) = (Vec::new(), Vec::new());
    for (name, antigen, minus) in DOMBROCK_HIGH {
        let s = site(sites, name);
        match s.n {
            Some(2) => {
                if shown {
                    row.phenotype.push_str(&format!(" {minus}"));
                }
                row.add_note(&format!(
                    "{} on both copies: {minus} (Do(a) or Do(b) reads weak on such cells)",
                    s.row.hgvs
                ));
                if !s.weak.is_empty() {
                    row.add_note(&weak_note(s));
                }
                row.add_confirm(s);
                // A row that is not determined has no prediction to lower.
                if shown && level_of(&[s]) == "low" {
                    row.confidence = "low";
                }
                lacks.push(antigen.to_owned());
                used.push(s);
            }
            Some(1) => row.add_note(&format!("one copy of {} ({minus} needs two)", s.row.hgvs)),
            Some(_) => {}
            None => row.add_note(&format!("{antigen} not read; {}", status_part(s))),
        }
    }
    if lacks.is_empty() {
        row
    } else {
        with_lacks(row, &lacks, &used)
    }
}

/// A system read from its null rows alone (Vel, Langereis, Junior, H, secretor).
fn system_null(ns: &NullSystem, sites: &Genotyped) -> Row {
    let nulls = null_rows(ns.system, sites);
    let nc = null_copies(&nulls);
    let used: Vec<&Site> = nulls.iter().copied().filter(|s| s.n.is_some()).collect();
    if used.is_empty() {
        let first: Vec<&Site> = nc.missing.iter().copied().take(3).collect();
        return unknown(
            ns.system,
            &first,
            &format!("no null row of {} was determined", ns.system),
        );
    }
    let n = nc.copies.len() as i64;
    if nc.ambiguous_phase || (n < 2 && !nc.missing.is_empty()) {
        return unknown(ns.system, &[], &nc.extra.join("; "));
    }
    let mut used = used;
    let mut extra = nc.extra.clone();
    // One SMIM1 null copy often makes weak Vel (Vel+w), which some
    // serology types as Vel-negative.
    let vel_weak = ns.system == "Vel" && n == 1;
    let mut phenotype = if n >= 2 {
        ns.minus
    } else if vel_weak {
        "Vel+ (often weak, Vel+w)"
    } else {
        ns.plus
    };
    let mut cap = vel_weak;
    if ns.system == "Junior"
        && n < 2
        && let Some(w) = sites.get(JR_WEAK)
    {
        let (p, c) = junior_weak(w, n, &mut used, &mut extra);
        (phenotype, cap) = (p.unwrap_or(phenotype), c);
    }
    let mut conf = null_confidence(&used, &nc);
    if cap && conf == "high" {
        conf = "medium";
    }
    let lacks = if n >= 2 {
        vec![nulls[0].row.ref_means.clone()]
    } else {
        Vec::new()
    };
    if n < 2 {
        extra.push(NULL_LIMIT.to_owned());
    } else if !matches!(ns.system, "H" | "Secretor") {
        // H- is named in the ABO row (see bombay); a non-secretor lacks no
        // red-cell antigen.
        extra.push(null_antibody(&nulls[0].row.ref_means));
    }
    if vel_weak {
        extra.push(VEL_ONE_NULL.to_owned());
    }
    let geno: Vec<&str> = rep(ns.ok, 2 - n).chain(rep(ns.null, n)).collect();
    let row = Row::new(
        ns.system,
        phenotype,
        geno.join("/"),
        conf,
        notes_of(&used, extra),
    );
    with_lacks(row, &lacks, &used)
}

/// The weak Jra allele beside `n` null copies (0 or 1): the phenotype when
/// it may leave only weak Jra, whether to cap the confidence at medium, and
/// a note. The c.1714A>C weak allele is not in the table.
fn junior_weak<'a>(
    w: &'a Site,
    n: i64,
    used: &mut Vec<&'a Site>,
    extra: &mut Vec<String>,
) -> (Option<&'static str>, bool) {
    const NAME: &str = "ABCG2 c.421C>A (p.Gln141Lys), a weak Jra allele common in East Asians";
    let Some(k) = w.n else {
        extra.push(format!("{NAME}: not read ({})", w.status.as_str()));
        return (None, false);
    };
    used.push(w);
    if k >= 2 {
        extra.push(format!(
            "{NAME}, on both copies: the red cells may type Jr(a+w), weaker than Jr(a+)"
        ));
        (Some("Jr(a+w) possible"), true)
    } else if k == 1 && n == 1 {
        extra.push(format!(
            "{NAME}, on one copy and a null allele on the other unless both sit on one chromosome (phase not read): the red cells may type Jr(a+w), or weaker"
        ));
        (Some("Jr(a+w) possible"), true)
    } else if k == 1 {
        extra.push(format!("{NAME}, on one copy; the other copy makes Jra"));
        (None, false)
    } else {
        (None, false)
    }
}

fn site<'a>(sites: &'a Genotyped, name: &str) -> &'a Site {
    &sites[name]
}

fn system_hna1(sites: &Genotyped) -> Row {
    let mut used: Vec<&Site> = HNA1_SITES.iter().map(|n| site(sites, n)).collect();
    // A copy of another ALT is neither HNA-1a's nor HNA-1b's allele.
    let missing: Vec<&Site> = used
        .iter()
        .copied()
        .filter(|s| s.n.is_none() || s.stray > 0)
        .collect();
    if !missing.is_empty() {
        return unknown("HNA-1", &missing, "");
    }
    let counts: Vec<i64> = used.iter().filter_map(|s| s.n).collect();
    if counts.iter().any(|c| *c != counts[0]) {
        let list: Vec<String> = used
            .iter()
            .map(|s| format!("{} x{}", s.row.hgvs, s.n.unwrap_or(0)))
            .collect();
        return unknown(
            "HNA-1",
            &[],
            &format!(
                "the FCGR3B markers do not agree on HNA-1a or HNA-1b ({}): an FCGR3A read placed on FCGR3B, an extra FCGR3B copy, or a rare allele; {}",
                list.join(", "),
                used[0].row.caveat
            ),
        );
    }
    let n_a = counts[0];
    let n_b = 2 - n_a;
    let (s233, s194) = (site(sites, "FCGR3B_233"), site(sites, "FCGR3B_194"));
    let mut extra = Vec::new();
    let n_c = s233.n;
    match n_c {
        None => extra.push(format!(
            "HNA-1c not determined ({}: {})",
            s233.row.hgvs,
            s233.status.as_str()
        )),
        Some(_) => used.push(s233),
    }
    if let Some(n194) = s194.n
        && 2 - n194 != n_a
    {
        extra.push(format!(
            "{} (x{n194}) does not match the other FCGR3B markers",
            s194.row.hgvs
        ));
    }
    let has_c = n_c.is_some_and(|c| c != 0);
    if has_c && n_c.unwrap_or(0) > n_b {
        extra.push(
            "HNA-1c with no HNA-1b allele left for it: often an extra FCGR3B copy carrying FCGR3B*03"
                .to_owned(),
        );
    }
    let n_c2 = n_c.unwrap_or(0).min(n_b);
    // Without c.233 an HNA-1b allele may be *02 or *03 (*03 is *02 with c.233C>A).
    let b_allele = if n_c.is_some() {
        "FCGR3B*02"
    } else {
        "FCGR3B*02 or *03"
    };
    let alleles: Vec<&str> = rep("FCGR3B*01", n_a)
        .chain(rep(b_allele, n_b - n_c2))
        .chain(rep("FCGR3B*03", n_c2))
        .collect();
    let c_txt = n_c.map_or(String::new(), |c| format!("c{}", sign(c > 0)));
    let has_b = n_b > 0 || has_c;
    let lacks: Vec<String> = [("1a", n_a > 0), ("1b", has_b), ("1c", has_c)]
        .into_iter()
        .filter(|(x, has)| !(*has || (*x == "1c" && n_c.is_none())))
        .map(|(x, _)| x.to_owned())
        .collect();
    extra.extend(meaning("HNA-1", &lacks, &used));
    // HNA-1c beyond the HNA-1b alleles: two copies cannot carry it, so the
    // genotype names the likely extra FCGR3B*03 copy instead of hiding it.
    let mut genotype = alleles.join("/");
    for _ in n_c2..n_c.unwrap_or(0) {
        genotype.push_str(" + FCGR3B*03 (extra copy?)");
    }
    Row::new(
        "HNA-1",
        format!("HNA-1(a{}b{}{c_txt})", sign(n_a > 0), sign(has_b)),
        genotype,
        level_of(&used),
        notes_of(&used, extra),
    )
}

fn system_abo(sites: &Genotyped) -> Row {
    let need: Vec<&Site> = ["ABO_261", "ABO_802", "ABO_803"]
        .iter()
        .map(|n| site(sites, n))
        .collect();
    let missing: Vec<&Site> = need.iter().copied().filter(|s| s.n.is_none()).collect();
    if !missing.is_empty() {
        return unknown("ABO", &missing, "");
    }
    // A copy of another ALT at c.261, c.802 or c.803 is none of the alleles
    // the rule counts, so no allele is read from what the marker copies
    // leave (a B copy in trans with it is not an A1/B): the note keeps the
    // copies seen.
    let stray: Vec<&Site> = need.iter().copied().filter(|s| s.stray > 0).collect();
    if !stray.is_empty() {
        return unknown("ABO", &stray, "");
    }
    let [n_func, n_o2, n_b] = [0, 1, 2].map(|i| need[i].n.unwrap_or(0));
    let non_o = n_func - n_o2;
    if non_o < 0 || n_b > non_o {
        return unknown(
            "ABO",
            &[],
            &format!(
                "the markers do not add up to two ABO alleles (c.261 insertion x{n_func}, c.802G>A x{n_o2}, c.803G>C x{n_b})"
            ),
        );
    }
    // Read-backed phase in one phase set: ABO_261 ALT is the functional c.261
    // insertion (REF is c.261delG). When c.803G>C or c.802G>A sits on the
    // opposite haplotype from the c.261 insertion, it is in cis with c.261delG
    // (a hybrid O allele), leaving the functional copy as A rather than B or O.
    let same_hap = |a: &Site, b: &Site| match (&a.phase, &b.phase) {
        (Some(pa), Some(pb)) if pa.block.is_some() && pa.block == pb.block => {
            Some(pa.alt_on == pb.alt_on)
        }
        _ => None,
    };
    if n_func == 1 && n_b == 1 && same_hap(need[0], need[2]) == Some(false) {
        return unknown(
            "ABO",
            &[],
            "phase places c.803G>C on the c.261delG copy (a hybrid O allele), not on the functional copy; serological typing decides",
        );
    }
    if n_func == 1 && n_o2 == 1 && same_hap(need[0], need[1]) == Some(false) {
        return unknown(
            "ABO",
            &[],
            "phase places c.802G>A on the c.261delG copy, not on the functional copy; serological typing decides",
        );
    }
    if n_o2 == 1 && n_b == 1 && same_hap(need[1], need[2]) == Some(true) {
        return unknown(
            "ABO",
            &[],
            "phase places c.802G>A and c.803G>C on the same copy; serological typing decides",
        );
    }
    let n_a = non_o - n_b;
    // B.01 carries both c.796C>A and c.803G>C. A called c.796 that disagrees
    // with c.803 is the pattern of cis-AB alleles (cisAB.01 and .02 carry
    // c.803G>C alone; cisAB.04 and .05 c.796C>A alone) and of B(A): such a
    // person can carry A and B on one allele, so neither A nor B is predicted.
    let s796 = site(sites, "ABO_796");
    if let Some(n796) = s796.n
        && n796 != n_b
    {
        let weak: Vec<String> = [s796, need[2]]
            .iter()
            .filter(|s| !s.weak.is_empty())
            .map(|s| format!("{}: weak call ({})", s.row.hgvs, s.weak))
            .collect();
        return unknown(
            "ABO",
            &[],
            &join_parts([
                format!(
                    "c.796C>A (x{n796}) and c.803G>C (x{n_b}) disagree: a cis-AB or B(A) allele, which can make A and B together, or another rare A or B allele these five markers cannot resolve; serological typing decides"
                )
                .as_str(),
                weak.join("; ").as_str(),
            ]),
        );
    }
    let (mut used, mut extra) = (need.clone(), Vec::new());
    // c.804dupG, a frameshift, leaves an allele that keeps c.261 with no
    // transferase: ABO*O.03 with c.1061delC (group O), ABO*AEL.01 without
    // it (Ael, which routine serology types as O).
    let s804 = site(sites, "ABO_804");
    let n_dup = s804.n.unwrap_or(0);
    if n_dup > n_a {
        return unknown(
            "ABO",
            &[],
            &format!(
                "the markers do not add up to two ABO alleles (c.804dupG x{n_dup}, but {n_a} c.261 insertion{} without c.802G>A or c.803G>C)",
                if n_a == 1 { "" } else { "s" }
            ),
        );
    }
    if n_dup != 0 {
        used.push(s804);
    }
    let n_a_left = n_a - n_dup;
    let mut alleles: Vec<&str> = Vec::new();
    let mut dup_alleles: Vec<&str> = Vec::new();
    let mut a_label = "";
    let mut a2_rests_on_804 = false;
    let a_of = |n_a2: Option<i64>, alleles: &mut Vec<&str>| match n_a2 {
        _ if n_a_left == 0 => "",
        Some(n_a2) => {
            alleles.extend(rep("A1", n_a_left - n_a2).chain(rep("A2", n_a2)));
            if n_a_left > n_a2 { "A1" } else { "A2" }
        }
        None => {
            alleles.extend(rep("A", n_a_left));
            "A"
        }
    };
    if n_a != 0 {
        let s1061 = site(sites, "ABO_1061");
        let what = if n_a_left != 0 {
            "A1 or A2"
        } else {
            "ABO*O.03 or ABO*AEL.01"
        };
        match s1061.n {
            None => {
                a_label = a_of(None, &mut alleles);
                dup_alleles.extend(rep("O.03 or AEL.01", n_dup));
                extra.push(format!(
                    "{what} not determined ({}: {})",
                    s1061.row.hgvs,
                    s1061.status.as_str()
                ));
            }
            // A copy of another ALT at c.1061 is not the A1 reference
            // allele: A1 or A2 is not read from the copies it leaves.
            Some(_) if s1061.stray > 0 => {
                a_label = a_of(None, &mut alleles);
                dup_alleles.extend(rep("O.03 or AEL.01", n_dup));
                extra.push(format!("{what} not determined ({})", stray_part(s1061)));
            }
            Some(n1061) => {
                // A1 or A2 only: c.1061delC's caveat goes to the note, not to
                // the confidence of the group.
                if !s1061.row.caveat.is_empty() {
                    extra.push(format!(
                        "{what} rests on {}, {}",
                        s1061.row.hgvs, s1061.row.caveat
                    ));
                }
                if !s1061.weak.is_empty() {
                    // Named here, not through `used`, so the caveat is not
                    // repeated; any A allele already reads low.
                    extra.push(format!("{}: weak call ({})", s1061.row.hgvs, s1061.weak));
                }
                // The c.1061delC copies on the A alleles and on the
                // c.804dupG alleles; None when phase is needed and missing.
                let (a2, o3) = if n_dup == 0 {
                    // A deletional O allele can also carry c.1061delC (ABO*O.01.22).
                    let a2 = match (&need[0].phase, &s1061.phase) {
                        (Some(p), Some(q)) if n_func == 1 && n1061 == 1 && p.block == q.block => {
                            Some(i64::from(p.alt_on == q.alt_on))
                        }
                        _ if n_func == 1 && n1061 == 1 => None,
                        _ => Some(n1061.min(n_a)),
                    };
                    (a2, Some(0))
                } else {
                    // The other alleles that could carry c.1061delC: the A
                    // alleles left and a deletional O (ABO*O.01.22).
                    let others = n_a_left + (2 - n_func);
                    if n1061 == 0 {
                        (Some(0), Some(0))
                    } else if others == 0 {
                        (Some(0), Some(n1061.min(n_dup)))
                    } else if n1061 >= n_dup + others {
                        (Some(n_a_left), Some(n_dup))
                    } else {
                        // One copy, on the c.804dupG allele or the other one.
                        match (&s804.phase, &s1061.phase) {
                            (Some(p), Some(q)) if n_dup == 1 && p.block == q.block => {
                                let same = p.alt_on == q.alt_on;
                                (Some(i64::from(!same).min(n_a_left)), Some(i64::from(same)))
                            }
                            _ => (None, None),
                        }
                    }
                };
                if n_dup == 0 && s804.n.is_none() && a2.is_some_and(|k| k > 0) {
                    // c.1061delC alone is not A2: ABO*O.03 carries it too.
                    a_label = a_of(None, &mut alleles);
                    extra.push(format!(
                        "A1 or A2 not determined: c.1061delC is also on ABO*O.03, a group O allele told apart by {} ({})",
                        s804.row.hgvs,
                        s804.status.as_str()
                    ));
                } else if n_a_left != 0 && s804.stray > 0 {
                    // Another ALT at c.804 is neither the duplication nor
                    // the reference base an A1 or A2 allele has there.
                    a_label = a_of(None, &mut alleles);
                    extra.push(format!("A1 or A2 not determined ({})", stray_part(s804)));
                    if o3.is_none() {
                        extra.push("ABO*O.03 or ABO*AEL.01 not determined: without shared phase of c.804dupG and c.1061delC, c.1061delC could be on either allele".to_owned());
                    }
                } else {
                    a_label = a_of(a2, &mut alleles);
                    if n_dup == 0 && a2.is_some_and(|k| k > 0) {
                        // A2 and not ABO*O.03: c.804's reference call says so.
                        a2_rests_on_804 = true;
                        if !s804.weak.is_empty() {
                            extra.push(weak_note(s804));
                        }
                    }
                    if a_label == "A1" {
                        // c.1061delC marks the common A2 allele (A2.01) only:
                        // the ISBT table lists rarer A2 alleles without it.
                        extra.push(format!(
                            "A1 is read from the absence of {}, so a rarer A2 allele without it also reads A1",
                            s1061.row.hgvs
                        ));
                    }
                    if a2.is_none() && n_dup == 0 {
                        extra.push("A1 or A2 not determined: without shared phase c.1061delC could be on a deletional O allele such as ABO*O.01.22".to_owned());
                    } else if a2.is_none() || o3.is_none() {
                        extra.push(format!("{what} not determined: without shared phase of c.804dupG and c.1061delC, c.1061delC could be on either allele"));
                    }
                }
                match o3 {
                    Some(k) => dup_alleles.extend(rep("O.03", k).chain(rep("AEL.01", n_dup - k))),
                    None => dup_alleles.extend(rep("O.03 or AEL.01", n_dup)),
                }
            }
        }
    }
    alleles.extend(
        rep("B", n_b)
            .chain(dup_alleles)
            .chain(rep("O.01", 2 - n_func))
            .chain(rep("O.02", n_o2)),
    );
    if s796.n.is_some() {
        used.push(s796);
    }
    let mut low = false;
    // c.796C>A is B's second marker: without it the c.796/c.803 check
    // cannot run, so a B rests on c.803G>C alone.
    let b_alone = n_b != 0 && s796.n.is_none();
    if b_alone {
        extra.push(format!(
            "{}: {}: B read from c.803G>C alone",
            s796.row.hgvs,
            s796.status.as_str()
        ));
    }
    let mut pheno = format!("{a_label}{}", if n_b != 0 { "B" } else { "" });
    if pheno.is_empty() {
        pheno = "O".to_owned();
    }
    if n_dup != 0 {
        low = true;
        extra.push(format!(
            "c.804dupG (x{n_dup}), a frameshift, leaves no A transferase: ABO*O.03 (with c.1061delC) is group O, and ABO*AEL.01 (without it) makes so little A antigen (Ael) that routine serology types it as O; confirm the group by serology"
        ));
    }
    if n_a_left != 0 {
        // A is what is left of a functional allele with neither c.802G>A
        // nor c.803G>C: no variant shows it.
        low = true;
        extra.push(
            "an A allele is read from a c.261 insertion with neither c.802G>A nor c.803G>C, so an O allele that keeps c.261 (a non-deletional O) or a weak A subgroup also reads A"
                .to_owned(),
        );
    }
    if n_o2 != 0 {
        // ISBT lists c.802G>A on ABO*AW.08 too: its other variants
        // (c.220C>T, c.488C>T among them) are not in the table.
        extra.push(
            "c.802G>A is also carried by ABO*AW.08, a rare weak A allele these variants cannot tell from O.02"
                .to_owned(),
        );
    }
    extra.push(
        "ABO alleles outside these six variants (weak A and B subgroups, cis-AB, O alleles other than O.01, O.02 and O.03) are not assessed"
            .to_owned(),
    );
    let conf = match if low { "low" } else { level_of(&used) } {
        "high" if b_alone => "medium",
        c => c,
    };
    if n_b != 0 && n_a_left != 0 {
        extra.push("A and B on different chromosomes assumed (no phase)".to_owned());
    }
    let mut row = Row::new(
        "ABO",
        pheno,
        alleles.join("/"),
        conf,
        notes_of(&used, extra),
    );
    if n_a != 0 {
        // A1 or A2 rests on c.1061delC, which `used` leaves out.
        row.add_confirm(site(sites, "ABO_1061"));
    }
    if a2_rests_on_804 {
        row.add_confirm(s804);
    }
    row
}

/// True for orientations that agree with every pair of heterozygous calls in
/// a shared phase set. A call without PS has no phase (see `genotypes`).
fn duffy_orientation(sites: [&Site; 3], alleles: [[bool; 2]; 3]) -> bool {
    [(0, 1), (0, 2), (1, 2)]
        .into_iter()
        .all(|(i, j)| match (&sites[i].phase, &sites[j].phase) {
            (Some(p), Some(q))
                if sites[i].n == Some(1) && sites[j].n == Some(1) && p.block == q.block =>
            {
                (alleles[i] == alleles[j]) == (p.alt_on == q.alt_on)
            }
            _ => true,
        })
}

fn duffy_prediction([b, gata, weak]: [[bool; 2]; 3]) -> (String, String) {
    // Sorting by these indices keeps Fya before Fyb and expressed before silent.
    const LABELS: [&str; 8] = [
        "FY*A",
        "FY*A weak",
        "FY*A GATA",
        "FY*A GATA c.265T",
        "FY*B",
        "FY*X",
        "FY*B GATA",
        "FY*B GATA c.265T",
    ];
    let mut levels = [0; 2];
    let mut calls = [0, 1].map(|i| {
        let antigen = usize::from(b[i]);
        if !gata[i] {
            levels[antigen] = levels[antigen].max(if weak[i] { 1 } else { 2 });
        }
        4 * antigen + 2 * usize::from(gata[i]) + usize::from(weak[i])
    });
    calls.sort_unstable();
    let [a, b] = levels.map(|level| ["-", "+w", "+"][level]);
    (format!("Fy(a{a}b{b})"), calls.map(|i| LABELS[i]).join("/"))
}

fn system_duffy(sites: &Genotyped) -> Row {
    let (s125, sg, s265) = (
        site(sites, "FY_125"),
        site(sites, "FY_GATA"),
        site(sites, "FY_265"),
    );
    let missing: Vec<&Site> = [s125, sg].into_iter().filter(|s| s.n.is_none()).collect();
    if !missing.is_empty() {
        return unknown("Duffy", &missing, "");
    }
    // A copy of another ALT is neither allele the rule reads at the site.
    let stray: Vec<&Site> = [s125, sg, s265]
        .into_iter()
        .filter(|s| s.stray > 0)
        .collect();
    if !stray.is_empty() {
        return unknown("Duffy", &stray, "");
    }
    let sites = [s125, sg, s265];
    let mut predictions = Vec::new();
    // Enumerate compatible orientations for distinct phase sets and homozygotes.
    for mask in 0..8 {
        let alleles = std::array::from_fn(|i| match sites[i].n {
            Some(1) => {
                let first = mask & (1 << i) != 0;
                [first, !first]
            }
            Some(2) => [true; 2],
            _ => [false; 2],
        });
        if duffy_orientation(sites, alleles) {
            let gata_on_fyb =
                (s125.n == Some(1) && sg.n == Some(1)).then_some(alleles[0] == alleles[1]);
            let prediction = (duffy_prediction(alleles), gata_on_fyb);
            if !predictions.contains(&prediction) {
                predictions.push(prediction);
            }
        }
    }
    // Prefer the conventional Fyb promoter orientation among compatible predictions.
    let primary = predictions
        .iter()
        .position(|(_, gata_on_fyb)| *gata_on_fyb == Some(true))
        .unwrap_or(0);
    let ((mut phenotype, genotype), gata_on_fyb) = predictions.remove(primary);
    // Arrangements that change which antigen is on the red cells, not only
    // a weak label: the phenotype names them, so a reader of that column
    // alone sees that phase decides it.
    let present = |p: &str| p.replace("+w", "+");
    let opposite: Vec<String> = predictions
        .iter()
        .filter(|((p, _), _)| present(p) != present(&phenotype))
        .map(|((p, g), on_fyb)| {
            let on = match on_fyb {
                Some(true) => ", if the GATA change is on FY*B",
                Some(false) => ", if the GATA change is on FY*A",
                None => "",
            };
            format!("{p}, {g}{on}")
        })
        .collect();
    let alternatives: Vec<String> = predictions
        .into_iter()
        .map(|((p, g), _)| format!("{p} ({g})"))
        .collect();
    let mut extra = Vec::new();
    if sg.n.is_some_and(|n| n != 0) {
        let promoter = "c.-67T>C (GATA box) stops Duffy expression on red cells only";
        if let Some(gata_on_fyb) = gata_on_fyb {
            let antigen = if gata_on_fyb { "Fyb" } else { "Fya" };
            if matches!((&s125.phase, &sg.phase), (Some(p), Some(q)) if p.block == q.block) {
                extra.push(format!(
                    "{promoter}; the VCF's phase puts it on the {antigen} chromosome"
                ));
            } else {
                let allele = if genotype.split('/').any(|allele| allele == "FY*B GATA") {
                    " (FY*02N.01)"
                } else {
                    ""
                };
                extra.push(format!(
                    "{promoter}; without shared phase the primary prediction puts it on {antigen}{allele}"
                ));
            }
        } else {
            extra.push(promoter.to_owned());
        }
    }
    if !alternatives.is_empty() {
        extra.push(format!(
            "phase unresolved, possible alternative: {}",
            alternatives.join(" or ")
        ));
    }
    let used = sites
        .into_iter()
        .filter(|s| s.n.is_some())
        .collect::<Vec<_>>();
    let mut confidence = level_of(&used);
    // c.265C>T makes Fya or Fyb weak. Without its genotype the copies count
    // as not weak, which only holds when no copy is expressed at all.
    let weak_unread = s265.n.is_none() && sg.n != Some(2);
    if weak_unread {
        extra.push(format!(
            "{} has no genotype: a weak Fya or Fyb allele (such as FY*X) is not ruled out",
            s265.row.hgvs
        ));
    }
    if weak_unread && confidence == "high" {
        confidence = "medium";
    }
    if !alternatives.is_empty() {
        // A weak label needs resolved phase. Keep all possible weak states in
        // the note and leave the primary prediction's presence/absence visible.
        if phenotype.contains("+w") {
            extra.push(format!("primary phase could give {phenotype}"));
            phenotype = phenotype.replace("+w", "+");
        }
        if confidence == "high" {
            confidence = "medium";
        }
    }
    if !opposite.is_empty() {
        phenotype = format!("{phenotype}; phase not read: {}", opposite.join(" or "));
        if matches!(confidence, "high" | "medium") {
            confidence = "low";
        }
    }
    Row::new(
        "Duffy",
        phenotype,
        genotype,
        confidence,
        notes_of(&used, extra),
    )
}

/// RhD's depth reading: the RHD row of the catalog, assessed once.
#[derive(Debug, Clone, PartialEq)]
pub enum RhdDepth {
    /// No BAM was given.
    NoBam,
    /// A control segment has no read while the others are covered.
    Broken(String),
    /// No depth over the row's segments (the BAM has no such contig).
    NoData,
    /// Too little depth beside RHD: the flank depth.
    LowFlank(f64),
    /// The gene's copies, the copies of each exon, the flank depth.
    Copies {
        copies: f64,
        exons: Vec<(i64, f64)>,
        flank: f64,
    },
}

impl RhdDepth {
    /// The flank depth, where one was measured.
    fn flank(&self) -> Option<f64> {
        match self {
            RhdDepth::LowFlank(f) | RhdDepth::Copies { flank: f, .. } => Some(*f),
            _ => None,
        }
    }
}

/// Assesses the RHD row on the bedcov means (`og_cn::engine::assess`).
pub fn rhd_depth(row: &Locus, regions: &Regions, depth: Option<&HashMap<String, f64>>) -> RhdDepth {
    let Some(depth) = depth else {
        return RhdDepth::NoBam;
    };
    let m: Means = regions
        .keys()
        .filter_map(|n| depth.get(n).map(|d| (n.clone(), *d)))
        .collect();
    let b = match engine::assess(row, &m, None, Sex::Unknown) {
        Ok(b) => b,
        Err(AssessError::BrokenControl(e) | AssessError::NeedsMapq1(e)) => {
            return RhdDepth::Broken(e);
        }
    };
    let flank = b.control_depth.unwrap_or(0.0);
    match (b.reason, b.estimate) {
        (Some(Reason::NoData), _) => RhdDepth::NoData,
        (Some(Reason::LowControlDepth), _) | (_, None) => RhdDepth::LowFlank(flank),
        (_, Some(copies)) => {
            let scale = row.depth().scale;
            let exons = row
                .details
                .iter()
                .filter_map(|s| {
                    let d = m.get(&s.name)?;
                    let e = s.name.strip_prefix("RHD_EX")?.parse().ok()?;
                    Some((e, scale * 2.0 / 2.0 * d / flank))
                })
                .collect();
            RhdDepth::Copies {
                copies,
                exons,
                flank,
            }
        }
    }
}

/// The RHD row's minimum flank depth, written as the old constant was (`10`).
fn min_flank(row: &Locus) -> String {
    let v = row.depth().min_control;
    if v == v.trunc() {
        format!("{}", v as i64)
    } else {
        pycompat::fmt::repr(v)
    }
}

fn system_rhd(sites: &Genotyped, rhd: &RhdDepth, row: &Locus) -> Result<Row, Error> {
    let (copies, exons) = match rhd {
        RhdDepth::NoBam => {
            return Ok(Row::not_determined(
                "RhD",
                "needs the BAM: the common RhD-negative allele (RHD*01N.01) deletes the whole RHD gene, which a VCF does not show",
            ));
        }
        RhdDepth::Broken(e) => return Ok(Row::not_determined("RhD", e.clone())),
        RhdDepth::NoData => {
            return Ok(Row::not_determined(
                "RhD",
                format!(
                    "no read depth over RHD and its flanks (the BAM has no {} contig)",
                    row.chrom
                ),
            ));
        }
        RhdDepth::LowFlank(f) => {
            return Ok(Row::not_determined(
                "RhD",
                format!(
                    "too few reads beside RHD ({}x) for a copy number (at least {}x)",
                    pycompat::fmt::fixed_below(*f, 1, row.depth().min_control),
                    min_flank(row)
                ),
            ));
        }
        RhdDepth::Copies { copies, exons, .. } => (*copies, exons),
    };
    let CallRule::Cut(cuts) = &row.call else {
        return Err(Error(format!(
            "the RHD row of the catalog calls by {:?}, not by cut points",
            row.call
        )));
    };
    let call = engine::cut_copies(copies, cuts);
    let total_copies = if copies > 2.5 {
        copies.round() as i64
    } else {
        call
    };
    let (sd, s609) = (site(sites, "RHD_PSI_DUP"), site(sites, "RHD_PSI_609"));
    let pseudogene_markers = [sd, s609];
    let reliable = |s: &Site| s.n.is_some() && s.weak.is_empty() && !is_stray(s);
    let (mut used, mut extra): (Vec<&Site>, Vec<String>) = (Vec::new(), Vec::new());
    let mut n_psi = 0;
    let mut pseudogene_unknown = false;
    let mut psi_multi_mode: Option<&'static str> = None;
    let mut psi_near_boundary = false;
    if call == 0 {
        // No RHD left: the pseudogene markers have nothing to say.
    } else if let (Some(a), Some(b)) = (sd.n, s609.n)
        && pseudogene_markers.into_iter().all(reliable)
    {
        used.extend([sd, s609]);
        if a != b {
            n_psi = a.min(b).min(total_copies);
            pseudogene_unknown = true;
            extra.push("RHD pseudogene marker dosages disagree".to_owned());
        } else if copies > 2.5 && a > 0 && (sd.ad_conflict || s609.ad_conflict) {
            pseudogene_unknown = true;
            extra.push(
                "records at one RHD pseudogene marker give different allele depths".to_owned(),
            );
        } else if copies > 2.5 && a > 0 {
            let tc = total_copies as f64;
            let ad_est = |s: &Site| -> Option<(i64, f64)> {
                let (r, alt) = s.ad?;
                let tot = r.saturating_add(alt);
                if tot <= 0 {
                    return None;
                }
                let raw = tc * alt as f64 / tot as f64;
                Some(((raw.round() as i64).clamp(0, total_copies), raw))
            };
            let boundary = tc - 0.5;
            match (ad_est(sd), ad_est(s609)) {
                (Some((ea, ra)), Some((eb, rb))) => {
                    if (ea == total_copies) != (eb == total_copies) {
                        pseudogene_unknown = true;
                        extra.push(
                            "RHD pseudogene marker allele depths disagree on whether an intact RHD copy remains"
                                .to_owned(),
                        );
                    } else {
                        let (r1, a1) = sd.ad.unwrap();
                        let (r2, a2) = s609.ad.unwrap();
                        let alt_sum = a1.saturating_add(a2);
                        let tot_sum = r1.saturating_add(a1).saturating_add(r2).saturating_add(a2);
                        let raw = tc * alt_sum as f64 / tot_sum as f64;
                        n_psi = (raw.round() as i64).clamp(0, total_copies);
                        psi_multi_mode = Some("ad");
                        psi_near_boundary = (raw - boundary).abs() < 0.25
                            || (ra - boundary).abs() < 0.2
                            || (rb - boundary).abs() < 0.2;
                    }
                }
                (Some((e, raw)), None) | (None, Some((e, raw))) => {
                    n_psi = e;
                    psi_multi_mode = Some("ad");
                    psi_near_boundary = (raw - boundary).abs() < 0.25;
                }
                (None, None) => {
                    if a == 2 {
                        n_psi = total_copies;
                        psi_multi_mode = Some("hom_no_ad");
                    } else {
                        n_psi = 1;
                        psi_multi_mode = Some("het_no_ad");
                    }
                }
            }
        } else {
            n_psi = a.min(b).min(call);
        }
    } else {
        pseudogene_unknown = true;
        used.extend(pseudogene_markers.into_iter().filter(|s| s.n.is_some()));
        let missing: Vec<String> = pseudogene_markers
            .into_iter()
            .filter(|s| s.n.is_none())
            .map(|s| format!("{}: {}", s.row.hgvs, s.status.as_str()))
            .collect();
        if missing.is_empty() {
            extra.push("RHD pseudogene (RHD*08N.01) marker calls are inconclusive".to_owned());
        } else {
            extra.push(format!(
                "RHD pseudogene (RHD*08N.01) not checked: {}",
                missing.join("; ")
            ));
        }
    }
    let exon = |e: i64| exons.iter().find(|(x, _)| *x == e).map(|(_, c)| *c);
    let hybrid: Vec<i64> = RHD_HYBRID_EXONS
        .into_iter()
        .filter(|e| call >= 1 && exon(*e).unwrap_or(1.0) < 0.5)
        .collect();
    let mut sorted: Vec<(i64, f64)> = Vec::new();
    for &(e, c) in exons {
        // A repeated exon keeps its last value, at its first place, as a dict does.
        match sorted.iter_mut().find(|(x, _)| *x == e) {
            Some(slot) => slot.1 = c,
            None => sorted.push((e, c)),
        }
    }
    sorted.sort_by_key(|(e, _)| *e);
    let exon_txt: Vec<String> = sorted
        .iter()
        .map(|(e, c)| format!("exon {e} {}", fixed(*c, 2)))
        .collect();
    let intact = (total_copies - n_psi).max(0);
    let geno: Vec<&str> = rep("RHD", (call - n_psi).max(0))
        .chain(rep("RHD*08N.01", n_psi.min(call)))
        .chain(rep("RHD deleted", 2 - call))
        .collect();
    let c2 = fixed(copies, 2);
    // Read depth counts RHD copies; it does not say which chromosome
    // carries each. Two slots are written only up to two copies, and a
    // two-copy call says its phase is not resolved: one copy on each
    // chromosome and a duplication opposite a deletion read the same.
    let basis = if pseudogene_unknown {
        format!("RHD copies by read depth {c2}")
    } else if copies > 2.5 {
        let psi = match psi_multi_mode {
            None => String::new(),
            Some("ad") if n_psi == total_copies => {
                format!(", all {total_copies} with the RHD*08N.01 markers by allele depth")
            }
            Some("ad") => {
                format!(", about {n_psi} with the RHD*08N.01 markers by allele depth")
            }
            Some("hom_no_ad") => "; the RHD*08N.01 markers are homozygous".to_owned(),
            Some("het_no_ad") => "; the RHD*08N.01 markers are heterozygous".to_owned(),
            Some(_) => String::new(),
        };
        format!(
            "{total_copies} RHD copies by read depth ({c2}){psi}; which chromosome carries each copy is not known"
        )
    } else if call == 2 {
        format!(
            "{} (RHD copies by read depth {c2}, phase not resolved)",
            geno.join("/")
        )
    } else {
        format!("{} (RHD copies by read depth {c2})", geno.join("/"))
    };
    if !hybrid.is_empty() {
        let list: Vec<String> = hybrid.iter().map(i64::to_string).collect();
        return Ok(Row::new(
            "RhD",
            NOT_DETERMINED,
            basis,
            NOT_DETERMINED,
            format!(
                "RHD exon{} {} without RHD reads while the gene has {c2} copies: the pattern of an RHD-RHCE hybrid gene (such as RHD*03N.01) or a partial deletion. Copies per exon: {}",
                if hybrid.len() > 1 { "s" } else { "" },
                list.join(", "),
                exon_txt.join(", ")
            ),
        ));
    }
    if pseudogene_unknown {
        return Ok(Row::new(
            "RhD",
            NOT_DETERMINED,
            basis,
            NOT_DETERMINED,
            notes_of(&used, extra),
        ));
    }
    let margin = cuts
        .iter()
        .map(|c| (copies - c).abs())
        .fold(f64::INFINITY, f64::min);
    let mut conf = if !used.is_empty() {
        level_of(&used)
    } else {
        "high"
    };
    if margin < 0.2 {
        conf = "low";
        extra.push(format!(
            "read depth {c2} copies is near a copy-number boundary"
        ));
    }
    if copies > 2.5 {
        extra.push(format!("read depth gives {c2} RHD copies, more than two"));
        if let Some(mode) = psi_multi_mode {
            if psi_near_boundary {
                conf = "low";
                extra.push(
                    "RHD*08N.01 allele depth is near the boundary between an intact copy remaining and all copies carrying the pseudogene"
                        .to_owned(),
                );
            } else if conf == "high" {
                conf = "medium";
            }
            if matches!(mode, "hom_no_ad" | "het_no_ad") {
                extra.push(
                    "allele depth (AD) was not present at the RHD*08N.01 markers to count pseudogene copies among more than two RHD copies"
                        .to_owned(),
                );
            }
        }
    }
    if call == 2 && copies <= 2.5 {
        extra.push(
            "read depth counts RHD copies, not which chromosome carries them: two copies are usually one on each chromosome, but a duplication on one with a deletion on the other gives the same count, so it does not show whether every child inherits an RHD copy"
                .to_owned(),
        );
    }
    extra.push("weak and partial D (RHD missense alleles) are not assessed".to_owned());
    if intact > 0 {
        extra.push(
            "an RHD gene that is there reads D+: RHD null alleles other than RHD*08N.01, RHD-CE-D hybrids that keep exons 3 to 7, and DEL alleles are not assessed"
                .to_owned(),
        );
    }
    Ok(Row::new(
        "RhD",
        if intact > 0 { "D+" } else { "D-" },
        basis,
        conf,
        notes_of(&used, extra),
    ))
}

/// SLC14A1 c.130G>A weakens the Kidd antigen on its chromosome: JK*01W.01
/// on Jka, JK*02W.04 on Jkb. The antigen it weakens reads `+w` when every
/// copy of it carries c.130A; when phase cannot say which antigen that is,
/// the note says so and confidence is at most medium.
fn kidd_weak(row: &mut Row, sites: &Genotyped) {
    if matches!(row.phenotype.as_str(), NOT_DETERMINED | NOT_ASSESSED) {
        return;
    }
    let expressed: Vec<String> = row
        .genotype
        .split('/')
        .filter(|a| *a == "Jka" || *a == "Jkb")
        .map(str::to_owned)
        .collect();
    if expressed.is_empty() {
        return;
    }
    let s = site(sites, "JK_130");
    let Some(n) = s.n else {
        row.add_note(&format!(
            "{} (weak Jka or Jkb) not determined ({}): a weak antigen is not ruled out",
            s.row.hgvs,
            s.status.as_str()
        ));
        return;
    };
    if level_of(&[s]) == "low" {
        row.confidence = "low";
        // The row can already say this of c.838 (an array call, for one).
        let why = notes_of(&[s], Vec::new());
        if !row.note.contains(&why) {
            row.add_note(&why);
        }
    }
    if n == 0 {
        return;
    }
    let tail = "a weak antigen can type negative with some anti-sera";
    let allele = |a: &str| if a == "Jka" { "JK*01W.01" } else { "JK*02W.04" };
    let has = |a: &str| expressed.iter().any(|x| x == a);
    // The antigens whose every copy carries c.130A, or None when phase
    // cannot tell.
    let weak: Option<Vec<&str>> = if n >= 2 {
        Some(["Jka", "Jkb"].into_iter().filter(|a| has(a)).collect())
    } else if expressed.len() == 2 && expressed[0] == expressed[1] {
        Some(Vec::new())
    } else if expressed.len() == 2 {
        let s838 = site(sites, "JK_838");
        match (&s838.phase, &s.phase) {
            (Some(p), Some(q)) if s838.n == Some(1) && p.block == q.block => {
                Some(vec![if p.alt_on == q.alt_on { "Jkb" } else { "Jka" }])
            }
            _ => None,
        }
    } else {
        None
    };
    match weak {
        Some(weak) if weak.is_empty() => row.add_note(&format!(
            "{} x1: one of the two {} copies carries it ({}), the other expresses {} normally",
            s.row.hgvs,
            expressed[0],
            allele(&expressed[0]),
            expressed[0]
        )),
        Some(weak) => {
            let mark = |a: &str| {
                if !has(a) {
                    "-"
                } else if weak.contains(&a) {
                    "+w"
                } else {
                    "+"
                }
            };
            row.phenotype = format!("Jk(a{}b{})", mark("Jka"), mark("Jkb"));
            let named: Vec<String> = weak
                .iter()
                .map(|a| format!("{a} ({})", allele(a)))
                .collect();
            row.add_note(&format!(
                "{} x{n} weakens {}: {tail}",
                s.row.hgvs,
                named.join(" and ")
            ));
        }
        None => {
            let which = if expressed.len() == 2 {
                "Jka (JK*01W.01) or Jkb (JK*02W.04)".to_owned()
            } else {
                format!(
                    "{} ({}), or sits on the null copy",
                    expressed[0],
                    allele(&expressed[0])
                )
            };
            row.add_note(&format!(
                "{} x1 weakens the antigen on its chromosome, and phase does not say which: it weakens {which}; {tail}",
                s.row.hgvs
            ));
            if row.confidence == "high" {
                row.confidence = "medium";
            }
        }
    }
}

/// H on red cells needs FUT1: without it (two FUT1 null copies) the ABO
/// alleles make no A or B there. Names Bombay or para-Bombay from the
/// secretor row, and says so in the ABO row.
fn bombay(rows: &mut [Row]) {
    let at = |rows: &[Row], s: &str| rows.iter().position(|r| r.system == s);
    let (Some(h), Some(se), Some(abo)) = (at(rows, "H"), at(rows, "Secretor"), at(rows, "ABO"))
    else {
        return;
    };
    let (hs, ss) = (
        null_system("H").expect("H"),
        null_system("Secretor").expect("Secretor"),
    );
    if rows[h].phenotype == NOT_DETERMINED {
        // Red-cell A and B are made on H: an ABO phenotype read while H is
        // not determined does not exclude Bombay or para-Bombay.
        if rows[abo].phenotype != NOT_DETERMINED && rows[abo].phenotype != NOT_ASSESSED {
            rows[abo].add_note(if rows[h].note.contains(POSSIBLE_LOSS) {
                "H (FUT1) status not determined: two or more FUT1 null variants were found and phase does not show whether they are on one chromosome or both; red-cell A and B expression needs H, so Bombay or para-Bombay is not excluded"
            } else {
                "H (FUT1) status not determined: red-cell A and B expression needs H, so Bombay or para-Bombay is not excluded"
            });
        }
        return;
    }
    if rows[h].phenotype != hs.minus {
        return;
    }
    let (h_label, abo_label, note) = if rows[se].phenotype == ss.minus {
        (
            "H- (Bombay, Oh)",
            "Oh (Bombay)",
            "H deficiency prevents red-cell A and B expression even when the ABO genotype encodes those antigens; Bombay (Oh) people have naturally occurring anti-H in their plasma. Forward typing reads them as group O: a lab confirms Bombay by serology (reverse typing, anti-H)",
        )
    } else if rows[se].phenotype == ss.plus {
        (
            "H- (para-Bombay)",
            "Para-Bombay",
            "FUT2 can make H in secretions; red cells can carry little or no H, A or B antigen",
        )
    } else {
        (
            "H-",
            "H-deficient (Bombay subtype not determined)",
            "H deficiency affects red-cell A and B expression; secretor status is unresolved. If this is Bombay (Oh, a non-secretor), the plasma holds naturally occurring anti-H, and forward typing reads it as group O",
        )
    };
    let evidence = [
        rows[h].confidence,
        rows[se].confidence,
        rows[abo].confidence,
    ];
    let conf = if h_label == "H-" || evidence.contains(&NOT_DETERMINED) {
        NOT_DETERMINED
    } else if evidence.contains(&"low") {
        "low"
    } else if evidence.contains(&"medium") {
        "medium"
    } else {
        "high"
    };
    rows[h].phenotype = h_label.to_owned();
    rows[abo].phenotype = abo_label.to_owned();
    rows[abo].confidence = conf;
    rows[abo].add_note(note);
}

/// Every site a rule reads by name, missing from the marker table.
fn missing_sites(sites: &Genotyped) -> Vec<&'static str> {
    let named = SYSTEMS
        .iter()
        .flat_map(|(_, n)| n.iter().flatten().copied())
        .chain(SPECIAL_SITES);
    let mut out: Vec<&'static str> = named.filter(|n| !sites.contains_key(*n)).collect();
    out.dedup();
    out
}

/// Every site a system's row reads (none for RhD, read from depth).
fn system_sites<'a>(system: &str, names: Option<&[&str]>, sites: &'a Genotyped) -> Vec<&'a Site> {
    let named: &[&str] = match system {
        "ABO" => &[
            "ABO_261", "ABO_802", "ABO_803", "ABO_796", "ABO_1061", "ABO_804",
        ],
        "Duffy" => &["FY_125", "FY_GATA", "FY_265"],
        "Kidd" => &["JK_838", "JK_130"],
        "HNA-1" => &[
            "FCGR3B_108",
            "FCGR3B_114",
            "FCGR3B_244",
            "FCGR3B_316",
            "FCGR3B_194",
            "FCGR3B_233",
        ],
        "RhD" => return Vec::new(),
        "Junior" if sites.contains_key(JR_WEAK) => &[JR_WEAK],
        "Dombrock" => &["DO_793", "DO_323", "DO_350"],
        "Kell" => &["KEL_578", "KEL_841", "KEL_1790", KPC_SITE],
        _ => names.unwrap_or_default(),
    };
    let mut out: Vec<&Site> = named.iter().map(|n| site(sites, n)).collect();
    if names.is_some() || null_system(system).is_some() {
        out.extend(null_rows(system, sites));
    }
    out
}

/// A system with neither genotype nor coverage evidence is not assessed.
fn no_record(system: &str, names: Option<&[&str]>, sites: &Genotyped) -> Option<Row> {
    let used = system_sites(system, names, sites);
    if used.is_empty() || used.iter().any(|s| s.status != Status::Absent) {
        return None;
    }
    let mut chroms: Vec<&str> = Vec::new();
    for s in &used {
        if !chroms.contains(&s.row.chrom.as_str()) {
            chroms.push(&s.row.chrom);
        }
    }
    Some(Row::not_assessed(
        system,
        format!(
            "no VCF record or BAM depth at any of its {} site{} on {}",
            used.len(),
            if used.len() > 1 { "s" } else { "" },
            chroms.join(", ")
        ),
    ))
}

/// One row per system: the systems that lack a high-prevalence antigen
/// first, each list in the base order of [`SYSTEMS`].
pub fn predict(sites: &Genotyped, rhd: &RhdDepth, rhd_row: &Locus) -> Result<Vec<Row>, Error> {
    let gone = missing_sites(sites);
    if !gone.is_empty() {
        return Err(Error(format!(
            "the marker table has no row {}: the rules read it",
            gone.join(", ")
        )));
    }
    let mut rows = Vec::with_capacity(SYSTEMS.len());
    for (system, names) in SYSTEMS.iter() {
        if let Some(row) = no_record(system, names.as_deref(), sites) {
            rows.push(row);
            continue;
        }
        rows.push(match (system.as_str(), names) {
            ("ABO", _) => system_abo(sites),
            ("RhD", _) => system_rhd(sites, rhd, rhd_row)?,
            ("Duffy", _) => system_duffy(sites),
            ("HNA-1", _) => system_hna1(sites),
            ("Dombrock", Some(names)) => dombrock(system_pairs("Dombrock", names, sites), sites),
            (s, Some(names)) => system_pairs(s, names, sites),
            (s, None) => system_null(null_system(s).expect("a system read from null rows"), sites),
        });
    }
    if let Some(se) = rows.iter_mut().find(|r| r.system == "Secretor")
        && se.phenotype != NOT_DETERMINED
        && se.phenotype != NOT_ASSESSED
    {
        se.add_note(
            "weak secretor alleles (such as FUT2 c.418A>T, also written c.385A>T) and a deletion of the whole FUT2 gene are not assessed",
        );
    }
    // C- is read from RHCE c.307 alone: an RHD-CE-D hybrid at the RHD locus
    // can still put a partial C on the red cells.
    if let Some(rhce) = rows.iter_mut().find(|r| r.system == "RhCE")
        && rhce.phenotype.starts_with("C-")
    {
        rhce.add_note(
            "C- is read from RHCE alone: partial C from an RHD-CE-D hybrid gene (such as RHD*DIIIa-CE(4-7)-D) is not assessed",
        );
    }
    if let Some(kidd) = rows.iter_mut().find(|r| r.system == "Kidd") {
        kidd_weak(kidd, sites);
    }
    bombay(&mut rows);
    let (mut first, rest): (Vec<Row>, Vec<Row>) =
        rows.into_iter().partition(|r| !r.lacks_high.is_empty());
    first.extend(rest);
    Ok(first)
}

/// The evidence table's rows: one per site, then one per RhD depth region,
/// in the column order of [`crate::EVIDENCE_HEADER`].
pub fn evidence_rows(
    sites: &Genotyped,
    regions: &Regions,
    depth: Option<&HashMap<String, f64>>,
    rhd: &RhdDepth,
) -> Vec<[String; 12]> {
    let dot = |x: Option<String>| x.unwrap_or_else(|| ".".to_owned());
    let mut out = Vec::with_capacity(sites.len() + regions.len());
    for s in sites.values() {
        let r = &s.row;
        out.push([
            r.system.clone(),
            r.name.clone(),
            r.hgvs.clone(),
            r.rsid.clone(),
            r.chrom.clone(),
            r.pos.to_string(),
            r.ref_.clone(),
            r.alt.clone(),
            s.status.as_str().to_owned(),
            dot(s.n.map(|n| n.to_string())),
            dot(s.depth.map(|d| pycompat::fmt::fixed_below(d, 1, MIN_DEPTH))),
            join_parts([s.note.as_str(), s.weak.as_str()]),
        ]);
    }
    let flank = rhd.flank().filter(|f| *f != 0.0);
    for (name, r) in regions {
        let d = depth.and_then(|m| m.get(name).copied());
        let cpy = match (d, flank) {
            (Some(d), Some(f)) if !name.starts_with("RHD_FLANK") => Some(fixed(2.0 * d / f, 2)),
            _ => None,
        };
        let note = if cpy.is_some() {
            "copies = 2 x depth / flank depth"
        } else {
            ""
        };
        out.push([
            "RhD".to_owned(),
            name.clone(),
            r.label.clone(),
            String::new(),
            r.chrom.clone(),
            format!("{}-{}", r.start + 1, r.end),
            String::new(),
            String::new(),
            if d.is_some() { "depth" } else { "no depth" }.to_owned(),
            dot(cpy),
            dot(d.map(|d| fixed(d, 1))),
            note.to_owned(),
        ]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn systems_in_report_order() {
        let names: Vec<&str> = SYSTEMS.iter().map(|(s, _)| s.as_str()).collect();
        assert_eq!(names.len(), 55);
        assert_eq!(&names[..3], ["ABO", "RhD", "RhCE"]);
        let at = |s: &str| names.iter().position(|n| *n == s).unwrap();
        assert!(at("HPA-14") < at("HPA-15") && at("HPA-15") < at("HPA-16"));
        assert_eq!(
            &names[names.len() - 4..],
            ["HNA-1", "HNA-3", "HNA-4", "HNA-5"]
        );
    }

    #[test]
    fn rare_hpa_templates() {
        assert_eq!(pair("HPA21_1960").unwrap().template, "HPA-21(a{21a}b{21b})");
        assert_eq!(pair("HPA21_1960").unwrap().label, "HPA-21");
    }

    #[test]
    fn join_skips_empty_parts() {
        assert_eq!(join_parts(["", "a", "", "b"]), "a; b");
    }

    #[test]
    fn bombay_keeps_the_confidence_limit_of_the_retained_abo_genotype() {
        let h = null_system("H").unwrap();
        let secretor = null_system("Secretor").unwrap();
        for (secretor_phenotype, abo_phenotype) in [
            (secretor.minus, "Oh (Bombay)"),
            (secretor.plus, "Para-Bombay"),
        ] {
            for confidence in ["low", "medium", "high", NOT_DETERMINED] {
                let mut rows = [
                    Row::new("H", h.minus, "h/h", "high", ""),
                    Row::new("Secretor", secretor_phenotype, ".", "high", ""),
                    Row::new("ABO", "A", "A1/O.01", confidence, ""),
                ];
                bombay(&mut rows);
                assert_eq!(rows[2].phenotype, abo_phenotype);
                assert_eq!(rows[2].genotype, "A1/O.01");
                assert_eq!(rows[2].confidence, confidence);
            }
        }
    }

    /// An ABO phenotype read while H is not determined says Bombay is not
    /// excluded, and names unresolved FUT1 null phase when that is why; a
    /// determined H adds nothing.
    #[test]
    fn abo_says_bombay_is_not_excluded_when_h_is_not_determined() {
        let h = null_system("H").unwrap();
        let secretor = null_system("Secretor").unwrap();
        let rows = |h_row: Row, abo: &str| {
            let mut rows = [
                h_row,
                Row::new("Secretor", secretor.plus, ".", "high", ""),
                Row::new("ABO", abo, "O.01/O.01", "high", "abo note"),
            ];
            bombay(&mut rows);
            rows
        };
        let phase = Row::not_determined("H", format!("null alleles: a x1, b x1; {POSSIBLE_LOSS}"));
        let r = rows(phase, "O");
        assert_eq!((&r[2].phenotype[..], r[2].confidence), ("O", "high"));
        assert_eq!(
            r[2].note,
            "abo note; H (FUT1) status not determined: two or more FUT1 null variants were found \
             and phase does not show whether they are on one chromosome or both; red-cell A and B \
             expression needs H, so Bombay or para-Bombay is not excluded"
        );
        let r = rows(Row::not_determined("H", "FUT1 c.1051G>T: no call"), "A");
        assert_eq!(
            r[2].note,
            "abo note; H (FUT1) status not determined: red-cell A and B expression needs H, so \
             Bombay or para-Bombay is not excluded"
        );
        let r = rows(Row::new("H", h.plus, "H/H", "high", ""), "O");
        assert_eq!(r[2].note, "abo note");
        // An ABO row that is not read itself gets no note.
        let r = rows(Row::not_determined("H", ""), NOT_DETERMINED);
        assert_eq!(r[2].note, "abo note");
    }

    #[test]
    fn rhd_confidence_margin_uses_catalog_cutpoints() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let cat = crate::catalog(Some(root.join("bin/cn_loci.tsv").to_str().unwrap())).unwrap();
        let mut rhd = cat.loci["RHD"].clone();
        rhd.call = CallRule::Cut(vec![0.8, 1.8]);
        let markers = crate::markers::read_markers(
            root.join("assets/bloodtype_markers.tsv").to_str().unwrap(),
        )
        .unwrap();
        let mut sites = Genotyped::new();
        for id in ["RHD_PSI_DUP", "RHD_PSI_609"] {
            let row = markers[id].clone();
            sites.insert(
                id.to_owned(),
                Site {
                    row,
                    status: crate::genotypes::Status::Called,
                    n: Some(0),
                    depth: None,
                    note: String::new(),
                    weak: String::new(),
                    phase: None,
                    unverified: None,
                    stray: 0,
                    ad: None,
                    ad_conflict: false,
                },
            );
        }
        let depth = RhdDepth::Copies {
            copies: 0.85,
            flank: 30.0,
            exons: vec![],
        };
        let row = system_rhd(&sites, &depth, &rhd).unwrap();
        assert_eq!(row.confidence, "low", "0.85 is within 0.2 of cutpoint 0.8");
        assert!(
            row.note.contains("near a copy-number boundary"),
            "{}",
            row.note
        );
    }
}
