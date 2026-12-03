//! The 3D genome explorer's document, `explore.json`: the layers the 2D
//! map does not draw yet, built on request from the run folder like the
//! map document (`README.md` holds the format), and windows of the
//! reference genome (`seq`).
//!
//! The explorer shows only what the map would show. Every row a finding
//! could come from carries a veil tag from [`veil`], which starts from the
//! map's own veil (`og_map::veil`), so a result the page keeps closed never
//! shows here either.

pub mod doc;
pub mod genes;
pub mod input;
pub mod lineage;
pub mod mito;
pub mod pgx;
pub mod repeats;
pub mod seq;
pub mod share;
pub mod sv;
pub mod vcf;
pub mod veil;

pub use og_map::{BuildError, Layer, State};

use og_map::reference::Reference;
use std::path::{Path, PathBuf};

/// The document format version.
pub const VERSION: u32 = 1;

/// Every path under GENOME_DIR the explorer reads, as written in
/// `assets/output_contract.tsv` (`{sample}` is the run, `{family}` a
/// family folder).
pub const INPUT_PATHS: &[&str] = &[
    sv::PATH,
    repeats::PATHS[0],
    repeats::PATHS[1],
    pgx::REPORT_PATH,
    mito::PATH,
    lineage::PAINT_PATH,
    input::SUMMARY_PATH,
    share::PAIRS_PATH,
    share::SEGMENTS_PATH,
    share::MEMBER_PATHS[0],
    share::MEMBER_PATHS[1],
];

/// One `og explore build` request.
#[derive(Debug, Clone)]
pub struct Request<'a> {
    /// GENOME_DIR: one folder per run, and the family folders.
    pub root: &'a Path,
    pub run: &'a str,
    /// The repository's `assets/`.
    pub assets: &'a Path,
    /// The og tree hash: the code that builds the document.
    pub made_by: &'a str,
    /// `{"results": ..., "summary": ...}` from stdin.
    pub stdin: &'a [u8],
}

impl Request<'_> {
    fn check(&self) -> Result<(), BuildError> {
        if !og_map::valid_run(self.run) {
            return Err(BuildError::Usage(format!("not a run name: {:?}", self.run)));
        }
        if !self.root.join(self.run).is_dir() {
            return Err(BuildError::NoMap(format!(
                "no explorer for this run: no folder {} under the root",
                self.run
            )));
        }
        Ok(())
    }

    /// Every file the document depends on, present or not.
    pub fn inputs(&self) -> Vec<PathBuf> {
        let at = |p: &str| self.root.join(p.replace("{sample}", self.run));
        let dir = self.root.join(self.run);
        let mut v = vec![
            self.assets.join(og_map::reference::BAND_FILE),
            og_map::genes::locate(self.root)
                .map_or_else(|_| self.root.join("reference"), |i| i.gtf),
            // The secondary-findings choice decides what is withheld.
            dir.join(og_runlog::files::PREFERENCE),
            dir.join("logs/run_status.tsv"),
            at(input::SUMMARY_PATH),
            at(sv::PATH),
            at(repeats::PATHS[0]),
            at(repeats::PATHS[1]),
            at(pgx::REPORT_PATH),
            at(mito::PATH),
            at(lineage::PAINT_PATH),
        ];
        v.extend(share::inputs(self.root, self.run));
        v
    }

    /// The person's secondary-findings choice, as the live site reads it:
    /// a choice that cannot be read counts as off, and so does one whose
    /// file leads out of the run's folder ([`contained`]). Each file is
    /// checked only when the choice is read from it, in the reader's order:
    /// the saved choice first, then `logs/run_status.tsv` only without one.
    pub fn secondary(&self) -> bool {
        let dir = self.root.join(self.run);
        let escapes = |f: &str| {
            let p = dir.join(f);
            std::fs::symlink_metadata(&p).is_ok() && !contained(self.root, self.run, &p)
        };
        if escapes(og_runlog::files::PREFERENCE) {
            return false;
        }
        match og_runlog::files::saved_secondary_findings(&dir) {
            Ok(Some(saved)) => return saved,
            Ok(None) => {}
            Err(_) => return false,
        }
        !escapes("logs/run_status.tsv")
            && og_runlog::files::secondary_findings_enabled(&dir).unwrap_or(false)
    }

    /// The stamp of this request's inputs.
    pub fn stamp(&self) -> String {
        self.stamp_with(self.secondary())
    }

    /// The stamp with the choice `secondary` resolved: the choice itself is
    /// stamped, not only its files, so a changed choice is never answered
    /// with a document built for the other one.
    fn stamp_with(&self, secondary: bool) -> String {
        let mut input = Vec::with_capacity(self.stdin.len() + 16);
        input.extend_from_slice(if secondary {
            b"secondary=true\n"
        } else {
            b"secondary=false\n"
        });
        input.extend_from_slice(self.stdin);
        og_map::stamp::stamp(VERSION, self.made_by, &input, &self.inputs())
    }
}

/// One person's explorer document, in memory.
#[derive(Debug, Clone)]
pub struct Model {
    pub run: String,
    pub stamp: String,
    pub made_by: String,
    pub veil: veil::Veil,
    pub sv: sv::Sv,
    pub str_: repeats::Repeats,
    pub pgx: pgx::Pgx,
    pub mito: mito::Mito,
    pub haplo: lineage::Haplo,
    pub ancestry: lineage::Ancestry,
    pub paint: lineage::Paint,
    pub share: share::Share,
}

/// Builds the model of `req`.
pub fn build(req: &Request<'_>) -> Result<Model, BuildError> {
    req.check()?;
    let secondary = req.secondary();
    build_with_stamp(req, req.stamp_with(secondary), secondary)
}

/// Builds with the choice read once: the stamp and the document use the same.
fn build_with_stamp(
    req: &Request<'_>,
    stamp: String,
    secondary: bool,
) -> Result<Model, BuildError> {
    let reference = Reference::load(req.assets).map_err(|e| BuildError::Internal(e.to_string()))?;
    let inp =
        input::Input::read(req.root, req.run, req.stdin, secondary).map_err(BuildError::Usage)?;
    let veil = veil::Veil::new(&inp.facts.findings, req.root, req.run, &reference);
    let genes = genes::GeneIndex::load(req.root);
    let ctx = Ctx {
        root: req.root,
        run: req.run,
        reference: &reference,
        summary: inp.summary.as_ref(),
        summary_note: inp.summary_note.as_deref(),
        genes: genes.as_ref(),
        secondary: inp.secondary,
        sex: inp.facts.sex,
        veil: &veil,
    };
    Ok(Model {
        run: req.run.to_owned(),
        stamp,
        made_by: req.made_by.to_owned(),
        sv: sv::read(&ctx),
        str_: repeats::read(&ctx),
        pgx: pgx::read(&ctx),
        mito: mito::read(&ctx),
        haplo: lineage::haplo(&ctx),
        ancestry: lineage::ancestry(&ctx),
        paint: lineage::paint(&ctx),
        share: share::read(&ctx),
        veil,
    })
}

/// What every layer reader gets.
#[derive(Debug, Clone, Copy)]
pub struct Ctx<'a> {
    pub root: &'a Path,
    pub run: &'a str,
    pub reference: &'a Reference,
    /// The run's summary (`og summary collect`), when there is one the
    /// secondary-findings choice allows.
    pub summary: Option<&'a pycompat::json::Value>,
    /// Why there is no summary, when there is none.
    pub summary_note: Option<&'a str>,
    /// The installed GENCODE genes, if any.
    pub genes: Option<&'a genes::GeneIndex>,
    /// The person's secondary-findings choice: false withholds every row
    /// that names, or lies on, a gene reported only as a secondary finding.
    pub secondary: bool,
    /// The person's sex as the map reads it: a male has one copy of chrX
    /// outside the pseudoautosomal regions.
    pub sex: og_map::facts::Sex,
    pub veil: &'a veil::Veil,
}

/// True when `path`, links followed, stays inside the run's folder and the
/// root: the check the live site makes before it sends a run's file
/// (`og_live::server`, `inside` of both), so a link from one run's file to
/// another run's is never read.
pub fn contained(root: &Path, run: &str, path: &Path) -> bool {
    og_live::family::inside(path, &root.join(run)) && og_live::family::inside(path, root)
}

impl Ctx<'_> {
    /// A run file of the contract: `Ok(Some)` when it is a file inside the
    /// run's folder ([`contained`]), `Ok(None)` when it is not there, and
    /// `Err` with why when it is there but leads out of the folder.
    pub fn file(&self, path: &str) -> Result<Option<PathBuf>, String> {
        let abs = self.abs(path);
        if std::fs::symlink_metadata(&abs).is_err() {
            return Ok(None);
        }
        if !contained(self.root, self.run, &abs) {
            return Err(format!(
                "{} leads out of the run's folder, so it is not read",
                self.rel(path)
            ));
        }
        Ok(abs.is_file().then_some(abs))
    }

    /// `{sample}` of a contract path made this run's, relative to the root.
    pub fn rel(&self, path: &str) -> String {
        path.replace("{sample}", self.run)
    }

    /// The same, absolute.
    pub fn abs(&self, path: &str) -> PathBuf {
        self.root.join(self.rel(path))
    }

    /// True when a row naming `genes` is withheld with the secondary findings.
    pub fn withheld(&self, genes: &str) -> bool {
        !self.secondary && og_summary::secondary_findings::hides(genes)
    }
}

/// The document's bytes: from the cache under `cache_dir` when its stamp is
/// there, else built and stored. A cache that cannot be written is reported
/// on stderr and the document is still returned.
pub fn build_cached(req: &Request<'_>, cache_dir: &Path) -> Result<Vec<u8>, BuildError> {
    req.check()?;
    let secondary = req.secondary();
    let stamp = req.stamp_with(secondary);
    let path = og_map::stamp::cache_path(cache_dir, req.run, &stamp);
    if let Some(doc) = og_map::stamp::lookup(&path) {
        return Ok(doc);
    }
    let model = build_with_stamp(req, stamp, secondary)?;
    let doc = doc::write(&model).map_err(|e| BuildError::Internal(e.to_string()))?;
    if let Err(e) = og_map::stamp::store(&path, &doc) {
        eprintln!("og explore build: the cache was not written: {e}");
    }
    Ok(doc)
}

/// A layer that read nothing: `missing`, with why.
pub fn missing(step: &'static str, name: &'static str, source: String, note: String) -> Layer {
    let mut l = Layer::new(step, name);
    l.source = source;
    l.note = Some(note);
    l
}

/// A layer whose input could not be read: `unreadable`, with `file:line: reason`.
pub fn unreadable(step: &'static str, name: &'static str, source: String, note: String) -> Layer {
    let mut l = missing(step, name, source, note);
    l.state = State::Unreadable;
    l
}
