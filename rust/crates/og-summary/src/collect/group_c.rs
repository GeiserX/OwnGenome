//! Group c of `og summary collect`: copy number, HLA, polygenic scores,
//! structural variants, repeats, telomeres, runs of homozygosity,
//! haplogroups, the step tables of the opt-in steps, chrM, traits with the
//! APOL1 G2 deletion, and the couple screen.
//!
//! Each section is read on its own, and an error stays in its section. The
//! three parts of the Python collector's post pass that change these
//! sections' data run here too, after every section is read: the repeat
//! readings with the traits and CPIC states, Locityper's primary calls, and
//! the chrY filter of CNVpytor's count for a declared female. What they
//! need from group b (the CPIC state, pypgx and Cyrius) comes in
//! [`Others`]; `--only c` reads none of it, so it is empty there. A part
//! that fails makes only its own section unreadable.

mod chrm;
mod cn;
pub use cn::{
    LEGACY_SMN_READING, cyp21a2_called, cyp21a2_contradiction, dosage_called,
    legacy_smn1_marker_message, marker_counts_fit, metric_table_called, paraphase_detail,
    parascopy_called, smn_reading, smn1_marker_message,
};
mod hla;
pub use hla::{hla_typed_genes, kir_typed_genes, quality as t1k_quality, saved_t1k_rows_conflict};
mod optin;
mod repeats;
pub use repeats::{catalog_entries, fragment_limited};
pub use repeats::{in_repeat_allele, repeat_calls};
pub mod roh;
mod sv;
mod tables;
pub use tables::{haplogroup_called, kiv2_estimated, rhd_determined};
mod traits;
pub mod util;

pub use optin::normalize_mei_site_status;
pub(in crate::collect) use sv::annotsv_row_is_withheld;
pub use sv::{
    AnnotsvScreen, AnnotsvStatus, CLASS_SCOPE, EARLIER_RUN, NO_STATUS, SAVED_WITHOUT_STATUS,
    annotsv_screen, annotsv_status, annotsv_unavailable, annotsv_unclassified, prune_saved_annotsv,
    saved_annotsv_has_withheld_spans,
};
pub use tables::ONE_PARTNER_NOT_ASSESSED;

use super::model::{Spec, State};

use super::scan::FolderIndex;
use super::sections::Data;
use pycompat::json::Value;

/// The sections of group c, in summary.json's order.
pub const GROUP_C: [Spec; 32] = [
    spec("couple", "Couple carrier screen", "39"),
    spec(
        "parascopy",
        "SMN1/SMN2 copy number (Parascopy, short reads)",
        "35",
    ),
    spec("paralogs", "Paralog genes (Paraphase, PacBio HiFi)", "35b"),
    spec("hla", "HLA typing (T1K)", "08"),
    spec("prs", "Polygenic risk scores", "25"),
    spec("ancestry_fine", "Fine-grained ancestry", "26b"),
    spec("manta", "Structural variants (Manta)", "04"),
    spec("delly", "Structural variants (Delly)", "19"),
    spec("cnvpytor", "Copy number (CNVpytor)", "18"),
    spec("sv_consensus", "SV consensus merge", "22"),
    spec(
        "annotsv",
        "Structural variants, class 4 and 5 (AnnotSV)",
        "05",
    ),
    spec("expansions", "Repeat expansions (ExpansionHunter)", "09"),
    spec("telomere", "Telomere content (TelomereHunter)", "10"),
    spec("roh", "Runs of homozygosity", "11"),
    spec("haplogroup", "Mitochondrial haplogroup", "12"),
    spec("y_haplogroup", "Y-chromosome haplogroup (Yleaf)", "37"),
    spec("y_tree", "Y placement on the pinned YFull tree", "37"),
    spec("y_str", "Y-STR markers (HipSTR)", "45"),
    spec(
        "consumer_export",
        "Raw-data export (23andMe v5 layout)",
        "40",
    ),
    spec("bloodtype", "Blood groups (predicted)", "41"),
    spec("lpa", "Lp(a): LPA KIV-2 repeat count", "46"),
    spec("vntyper", "MUC1 VNTR frameshifts (VNtyper)", "52"),
    spec("locityper", "Locityper second opinion at hard loci", "53"),
    spec("mito", "Mitochondrial variants", "20"),
    spec("traits", "Traits panel", "42"),
    spec("archaic", "Archaic ancestry (IBDmix)", "43"),
    spec("ancient", "Ancient populations (AADR PCA)", "44"),
    spec("viral", "Viral DNA in the unmapped reads", "47"),
    spec("exomiser", "Symptom-driven ranking (Exomiser)", "48"),
    spec("chip", "Clonal haematopoiesis (CHIP)", "49"),
    spec("mei", "Mobile element insertions (MEGAnE)", "50"),
    spec("mosaic", "Mosaic chromosomal alterations (MoChA)", "51"),
];

const fn spec(key: &'static str, title: &'static str, step: &'static str) -> Spec {
    Spec { key, title, step }
}

/// A file a section found: its path and its path relative to the folder.
#[derive(Debug, Clone)]
pub struct Found {
    pub path: String,
    pub rel: String,
}

/// What a reader sees: the sample, its folder, the assets and one walk of
/// the folder.
pub struct Ctx<'a> {
    pub sample: &'a str,
    pub dir: &'a str,
    pub assets: &'a str,
    /// The folder of `hla_alleles.tsv` and `str_intermediate_ranges.tsv`.
    pub tables: &'a str,
    pub index: &'a FolderIndex,
    pub secondary_findings: bool,
}

impl Ctx<'_> {
    /// The sample name as a file pattern matches it literally.
    pub fn s(&self) -> String {
        pycompat::mtime::escape(self.sample)
    }

    /// `first_existing(d, patterns)`.
    pub fn find(&self, pats: &[String]) -> Option<Found> {
        self.index.first(pats).map(|rel| Found {
            path: crate::join(self.dir, rel),
            rel: rel.to_owned(),
        })
    }

    /// `first_existing` of one pattern.
    pub fn find1(&self, pat: String) -> Option<Found> {
        self.find(&[pat])
    }

    /// `os.path.join(d, rel)`.
    pub fn path(&self, rel: &str) -> String {
        crate::join(self.dir, rel)
    }

    /// `os.path.join(os.path.dirname(found), name)` when it is a file.
    pub fn beside(&self, f: &Found, name: &str) -> Option<Found> {
        let dir = |p: &str| p.rsplit_once('/').map_or(String::new(), |x| x.0.to_owned());
        let path = crate::join(&dir(&f.path), name);
        self.index.is_file(&path).then(|| Found {
            rel: crate::join(&dir(&f.rel), name),
            path,
        })
    }

    /// A section without its file: not there, or set aside as `KIND.refused-family/NAME`
    /// because the relationship check refused the family (`family_results_aside` of
    /// scripts/lib/family-check.sh). NAME is a pattern.
    pub fn refused_family(&self, kind: &str, name: &str) -> Out {
        match self.find1(format!("{kind}.refused-family/{name}")) {
            Some(_) => Err(super::REFUSED_FAMILY.to_owned()),
            None => Ok(None),
        }
    }

    /// The same for a result that is still in its place: the Nextflow pipeline
    /// moves none, and step 39 run by hand after a refusal writes a new one.
    /// An error when a family folder beside the sample's holds all `people`
    /// and its check refused them. Another family that accepts them does not
    /// change that; the live site has the same rule.
    pub fn not_refused(&self, people: &[String]) -> Result<(), String> {
        self.no_refused_family(|family| people.iter().all(|p| family.contains_key(p)))
    }

    /// The same for a couple table with no finding, which names no partner:
    /// an error when the pedigree of a refused family gives the sample one.
    pub fn partner_not_refused(&self) -> Result<(), String> {
        self.no_refused_family(|family| og_pedigree::layout::has_partner(family, self.sample))
    }

    fn no_refused_family(
        &self,
        concerns: impl Fn(&og_pedigree::layout::People) -> bool,
    ) -> Result<(), String> {
        let folder = std::path::absolute(self.dir).ok();
        let Some(folders) = folder
            .as_deref()
            .and_then(std::path::Path::parent)
            .and_then(|root| std::fs::read_dir(root).ok())
        else {
            return Ok(());
        };
        let refused = |d: &std::path::Path| {
            og_pedigree::run_mark::refused_people(d).is_some_and(|family| concerns(&family))
        };
        if folders.flatten().any(|e| refused(&e.path())) {
            return Err(super::REFUSED_FAMILY.to_owned());
        }
        Ok(())
    }

    /// A table of the `bin/` folder ([`util::default_tables`]).
    pub fn table(&self, name: &str) -> String {
        crate::join(self.tables, name)
    }

    /// `assets/<name>`.
    pub fn asset(&self, name: &str) -> String {
        crate::join(self.assets, name)
    }
}

/// What a section reader gives: the file, its data, and for the sections
/// the post pass reads, what it needs, typed.
pub type Out = Result<Option<(Found, Value)>, String>;

/// The states and data of group b the post pass reads. Empty under
/// `--only c`, which reads no group b section.
#[derive(Debug, Default, Clone)]
pub struct Others {
    pub cpic: Option<State>,
    pub traits: Option<State>,
    /// pypgx's CYP2D6 call and its section state, when that section is ok
    /// or stale.
    pub pypgx: Option<(State, String)>,
    /// Cyrius's genotype and Filter (either may be absent), when that
    /// section is ok or stale.
    pub cyrius: Option<(State, Option<String>, Option<String>)>,
}

/// Reads every section of group c, in [`GROUP_C`] order.
pub fn read_all(c: &Ctx<'_>) -> Vec<Out> {
    let readers: [fn(&Ctx<'_>) -> Out; 32] = [
        tables::couple,
        cn::parascopy,
        cn::paralogs,
        hla::hla,
        tables::prs,
        tables::ancestry_fine,
        sv::manta,
        sv::delly,
        sv::cnvpytor,
        sv::sv_consensus,
        sv::annotsv,
        repeats::expansions,
        tables::telomere,
        roh::section,
        tables::haplogroup,
        tables::y_haplogroup,
        tables::y_tree,
        tables::y_str,
        tables::consumer_export,
        tables::bloodtype,
        tables::lpa,
        optin::vntyper,
        optin::locityper,
        chrm::mito,
        traits::traits,
        tables::archaic,
        tables::ancient,
        optin::viral,
        optin::exomiser,
        optin::chip,
        optin::mei,
        optin::mosaic,
    ];
    // One reader at a time: a run's peak memory is then the biggest single
    // section, not the sum of all of them. The sample VCF, the one input
    // that takes time, is read on its own thread meanwhile (`read_a`). In
    // the og binary a reader that panics ends og at once (the panic hook,
    // og_render::chapters::abort_outside_guarded, aborts outside og report
    // render's guarded sections), so no summary is written from a cut read;
    // the catch below turns a panic into that section's error only where no
    // such hook is set, as in the cargo tests, or inside a guarded call, as
    // og live serve's in-process collect.
    readers
        .iter()
        .map(|r| {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| r(c)))
                .unwrap_or_else(|_| Err("internal error: the reader stopped".to_owned()))
        })
        .collect()
}

/// The post pass over the read sections (`sections` in [`GROUP_C`]
/// order, each with its state and data): the repeat readings with the
/// traits and CPIC states, each Locityper locus's primary call, and the
/// chrY filter of CNVpytor's count. Each part runs on its own: one that
/// returns an error is returned as its section's key and why, and the
/// others still run. The parts read with defaults, so a row of an
/// unexpected shape is no error. A panic is not caught: it ends og with an
/// error.
pub fn post(
    c: &Ctx<'_>,
    sections: &mut [(Spec, State, Option<&mut Data>)],
    others: &Others,
    declared_sex: Option<&str>,
) -> Vec<(&'static str, String)> {
    let state = |key: &str, secs: &[(Spec, State, Option<&mut Data>)]| {
        secs.iter()
            .find(|(s, ..)| s.key == key)
            .map_or(State::Missing, |x| x.1)
    };
    let traits_state = others.traits.unwrap_or_else(|| state("traits", sections));
    let cpic_state = others.cpic.unwrap_or(State::Ok);
    let hla_state = state("hla", sections);
    let hla_data = sections
        .iter()
        .find(|(s, ..)| s.key == "hla")
        .and_then(|x| x.2.as_deref())
        .and_then(json)
        .cloned();
    let mut failed = Vec::new();
    for (spec, st, data) in sections.iter_mut() {
        let live = matches!(st, State::Ok | State::Stale);
        let Some(Data::Json(v)) = data.as_deref_mut() else {
            continue;
        };
        let part = || -> Result<(), String> {
            match spec.key {
                "expansions" if live => repeats::post(c, v, traits_state, cpic_state)
                    .map_err(|e| format!("the repeat readings could not be made: {e}")),
                "locityper" if live => {
                    optin::locityper_post(v, hla_state, hla_data.as_ref(), others);
                    Ok(())
                }
                "cnvpytor" => {
                    sv::cnvpytor_sex_filter(v, declared_sex);
                    Ok(())
                }
                _ => Ok(()),
            }
        };
        failed.extend(contain(spec.key, part));
    }
    failed
}

/// Runs one part of the post pass: `None` when it went through, else its
/// section's key and the error it returned.
pub fn contain(
    key: &'static str,
    part: impl FnOnce() -> Result<(), String>,
) -> Option<(&'static str, String)> {
    part().err().map(|e| (key, e))
}

fn json(d: &Data) -> Option<&Value> {
    match d {
        Data::Json(v) => Some(v),
        _ => None,
    }
}

#[cfg(test)]
mod tests;
