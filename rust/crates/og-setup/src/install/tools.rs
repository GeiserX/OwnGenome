//! The reference-derived data and the tool installs og runs:
//! `--masked-reference`, `--megane-kmers`, `--locityper-data`,
//! `--bwa-index`, `--cyrius`, `--parascopy-data`, `--yleaf-data` and
//! `--pypgx-data`. Each does what its bash function in scripts/setup.sh
//! does: the same downloads (through [`Run::fetch`]), the same containers
//! with the same arguments ([`RunIn`]), the same files and stamps, the same
//! messages and the same exit status. tests/setup/ab.sh compares the trees
//! they leave with bash's; tests/tools.rs holds the checks against the
//! shell's own code.
//!
//! Three things are not containers: the masked reference is written by og
//! in process (og-intervals' mask_fasta, which `og setup mask-fasta` ran in
//! OG_IMAGE), so it no longer needs og's Linux build; the archives of
//! Parascopy and Yleaf are unpacked by the host's `tar`, and the PyPGx bundle
//! is cloned by the host's `git`, as setup.sh did. MEGAnE's k-mer set is
//! still built by og in OG_IMAGE under `--memory 6g`, after the check that
//! the engine has that memory (docker's `{{.MemTotal}}`, podman's
//! `{{.Host.MemTotal}}`).
//!
//! A folder setup.sh made with `mktemp -d` and removed in an EXIT trap (the
//! BWA index's and the PyPGx bundle's stage) is held here as a
//! [`lock::Lock`]: a unique new folder, removed when the installer returns
//! and when SIGINT, SIGTERM or SIGHUP ends og, as the trap did.

use super::keep::{self, cat, dirname, newer, sha256_of};
use super::{Ported, Run, nonempty, sha256};
use crate::child;
use crate::engine::{self, Place, RunIn};
use crate::images::{self, Engine};
use crate::lock;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// The flags this module runs. The six that build what they install from
/// the reference or install a tool are tied to the files they write in
/// tests/tools.rs; Parascopy and Yleaf unpack what they download.
pub const PORTED: &[Ported] = &[
    Ported::made("masked-reference", "tests/tools.rs"),
    Ported::made("megane-kmers", "tests/tools.rs"),
    Ported::made("locityper-data", "tests/tools.rs"),
    Ported::made("bwa-index", "tests/tools.rs"),
    Ported::made("cyrius", "tests/tools.rs"),
    Ported::downloaded("parascopy-data"),
    Ported::downloaded("yleaf-data"),
    Ported::made("pypgx-data", "tests/tools.rs"),
];

/// Parascopy's two archives of Zenodo record PARASCOPY_DATA_RECORD (the
/// `{part}` of row parascopy_data) and each one's md5; setup.sh holds the
/// same list in PARASCOPY_FILES while it has its bash installer
/// (tests/tools.rs compares them).
pub const PARASCOPY_FILES: [(&str, &str); 2] = [
    ("GRCh38", "a95bf674f43317d3a4c1b8ddbb140945"),
    ("models_GRCh38_1KGP", "244110d8fa883cf11334527ec2383498"),
];

/// The memory MEGAnE's k-mer build runs under, in GB (`--memory 6g`), and
/// below which the engine is refused.
pub const MEGANE_NEED_GB: u64 = 6;

/// The script `bash -c` runs in LOCITYPER_IMAGE to read the panel over the
/// loci (its arguments: the panel URL, the local .tbi, the output, the
/// regions), as setup.sh spelled it.
pub const LOCITYPER_PANEL_SCRIPT: &str = "\n        url=$1 idx=$2 out=$3; shift 3\n        tabix -h \"${url}##idx##${idx}\" \"$@\" | bgzip > \"${out}.part\"\n        tabix -f -p vcf \"${out}.part\"\n        mv \"${out}.part.tbi\" \"${out}.tbi\"; mv \"${out}.part\" \"$out\"";

/// The script `bash -c` runs in LOCITYPER_IMAGE to make the index of a panel
/// that is already here (its argument: the panel).
const LOCITYPER_INDEX_SCRIPT: &str = "tabix -f -p vcf \"$1\"";

/// The script `bash -c` runs in LOCITYPER_IMAGE to build the database (its
/// arguments: the folder, the reference, the loci, the threads, the log).
pub const LOCITYPER_BUILD_SCRIPT: &str = "\n        locityper target -d \"$1/db.part\" -r \"$2\" -j \"$1/counts.jf\" -v \"$1/panel.vcf.gz\" -g GRCh38 -L \"$3\" -@ \"$4\" > \"$5\" 2>&1\n        locityper augment -d \"$1/db.part\" -@ \"$4\" >> \"$5\" 2>&1";

/// Runs KEY when it is one of [`PORTED`]; its exit status.
pub fn run(key: &str, r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    Some(match key {
        "masked-reference" => masked_reference(r, out, err),
        "megane-kmers" => {
            if ensure(r, "MEGANE_IMAGE", "50", out, err) {
                megane_kmers(r, out, err)
            } else {
                1
            }
        }
        "locityper-data" => locityper_data(r, out, err),
        "bwa-index" => bwa_index(r, out, err),
        "cyrius" => {
            if r.vars.get("SETUP_EVERYTHING_SCOPE") != Some("row") {
                let _ = writeln!(out, "  {}", crate::components::CYRIUS_TERMS);
            }
            if ensure(r, "PYTHON_IMAGE", "21", out, err) {
                cyrius(r, out, err)
            } else {
                1
            }
        }
        "parascopy-data" => match parascopy_data(r, out, err) {
            0 => u8::from(!ensure(r, "PARASCOPY_IMAGE", "35", out, err)),
            rc => rc,
        },
        "yleaf-data" => match yleaf_data(r, out, err) {
            0 => u8::from(!ensure(r, "YLEAF_IMAGE", "37", out, err)),
            rc => rc,
        },
        "pypgx-data" => pypgx_data(r, out, err),
        _ => return None,
    })
}

// --- shell helpers, each as setup.sh's line did it ---------------------------------

fn p(s: &str) -> PathBuf {
    PathBuf::from(s)
}

fn show(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

/// An OS error as coreutils prints it: without Rust's " (os error N)".
fn os(e: &std::io::Error) -> String {
    let s = e.to_string();
    match s.find(" (os error ") {
        Some(i) => s[..i].to_owned(),
        None => s,
    }
}

/// `basename PATH`.
pub fn basename(path: &str) -> String {
    let t = path.trim_end_matches('/');
    if t.is_empty() {
        return if path.is_empty() {
            String::new()
        } else {
            "/".to_owned()
        };
    }
    t.rsplit('/').next().unwrap_or(t).to_owned()
}

/// `${S%.*}`: S without its last '.' and what follows it (S itself when it
/// has no '.').
pub fn strip_ext(s: &str) -> &str {
    s.rfind('.').map_or(s, |i| &s[..i])
}

/// `${S#PREFIX/}`.
fn strip_dir<'a>(s: &'a str, dir: &str) -> &'a str {
    s.strip_prefix(dir)
        .and_then(|r| r.strip_prefix('/'))
        .unwrap_or(s)
}

// The shell tools of keep.rs, the one copy every install module uses, with
// this module's paths.

/// `rm -rf -- PATH` ([`keep::rm_rf`]): true when nothing is left; rm's
/// message on ERR when something stays.
fn rm_rf(path: &Path, err: &mut dyn Write) -> bool {
    keep::rm_rf(&[&show(path)], err)
}

/// Remove a generated file or symlink. Leave directories and their contents alone.
fn remove_file(path: &Path, err: &mut dyn Write) -> bool {
    match std::fs::remove_file(path) {
        Ok(()) => true,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => true,
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot remove {}: {e}", path.display());
            false
        }
    }
}

fn nonempty_file(path: &Path) -> bool {
    std::fs::metadata(path).is_ok_and(|m| m.is_file() && m.len() > 0)
}

/// `mkdir -p -- DIR` ([`keep::mkdir_p`]).
fn mkdir(dir: &Path, err: &mut dyn Write) -> bool {
    keep::mkdir_p(&show(dir), err)
}

/// `mv -- FROM TO` ([`keep::mv`]): what setup.sh's mv did, and its message
/// on ERR when it fails.
fn mv(from: &Path, to: &Path, err: &mut dyn Write) -> bool {
    keep::mv(&show(from), &show(to), err)
}

/// `cp FROM TO`: the file's bytes, and its mode less the umask (077), as
/// cp gives a new file.
fn cp(from: &Path, to: &Path, err: &mut dyn Write) -> bool {
    use std::os::unix::fs::PermissionsExt;
    let r = std::fs::copy(from, to).and_then(|_| {
        let mode = std::fs::metadata(from)?.permissions().mode() & 0o700;
        std::fs::set_permissions(to, std::fs::Permissions::from_mode(mode))
    });
    match r {
        Ok(()) => true,
        Err(e) => {
            let _ = writeln!(
                err,
                "cp: cannot copy '{}' to '{}': {}",
                show(from),
                show(to),
                os(&e)
            );
            false
        }
    }
}

/// `printf '%s\n' TEXT > FILE`, with the shell's message on ERR.
fn write_line(f: &Path, text: &str, err: &mut dyn Write) -> bool {
    match std::fs::write(f, format!("{text}\n")) {
        Ok(()) => true,
        Err(e) => {
            let _ = writeln!(err, "{}: {}", show(f), os(&e));
            false
        }
    }
}

/// The files in DIR whose name starts with PREFIX (`DIR/PREFIX*`).
fn starting_with(dir: &Path, prefix: &str) -> Vec<PathBuf> {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return Vec::new();
    };
    let mut v: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().starts_with(prefix))
        .map(|e| e.path())
        .collect();
    v.sort();
    v
}

/// A program of the host, its output on the terminal; true when it exits 0.
fn host(prog: &str, args: &[&str], out: &mut dyn Write) -> bool {
    let _ = out.flush();
    let _ = std::io::stdout().flush();
    child::status(Command::new(prog).args(args).stdin(Stdio::null())).is_ok_and(|s| s.success())
}

/// `run_in [--net] --rw DIR... REST`: the engine's exit code.
fn run_in(
    r: &Run,
    net: bool,
    rw: &[&str],
    rest: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    let _ = out.flush();
    let ri = RunIn {
        net,
        root: false,
        rw: rw.iter().map(|d| (*d).to_owned()).collect(),
    };
    let e = Engine::from_vars(&r.vars);
    match ri.run(&e.cmd, &Place::from_vars(&r.vars), rest) {
        Ok(c) => c,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            1
        }
    }
}

/// `$(run_in ... REST)`: the exit code and stdout without its trailing
/// newlines; stderr goes to the terminal.
fn run_in_capture(
    r: &Run,
    rw: &[&str],
    rest: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> (i32, String) {
    let _ = out.flush();
    let _ = std::io::stdout().flush();
    let ri = RunIn {
        net: false,
        root: false,
        rw: rw.iter().map(|d| (*d).to_owned()).collect(),
    };
    let e = Engine::from_vars(&r.vars);
    let (argv, name) = match ri.managed_argv(&Place::from_vars(&r.vars), rest) {
        Ok(a) => a,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return (1, String::new());
        }
    };
    match child::container_output(
        Command::new(&e.cmd)
            .args(&argv)
            .stdin(Stdio::inherit())
            .stderr(Stdio::inherit()),
        name,
    ) {
        Ok(o) => (
            o.status.code().unwrap_or(1),
            String::from_utf8_lossy(&o.stdout)
                .trim_end_matches('\n')
                .to_owned(),
        ),
        Err(_) => (1, String::new()),
    }
}

/// `cpath HOST`, or its message on ERR.
fn cpath(r: &Run, host: &str, err: &mut dyn Write) -> Option<String> {
    match engine::cpath(&r.genome, r.vars.nonempty("OG_DOWNLOADS"), host) {
        Ok(c) => Some(c),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// `cpath HOST` where HOST is inside the install folder by construction.
fn c(r: &Run, host: &str) -> String {
    engine::cpath(&r.genome, r.vars.nonempty("OG_DOWNLOADS"), host).unwrap_or_default()
}

/// `ensure_image VAR STEP`.
fn ensure(r: &Run, var: &str, step: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let _ = out.flush();
    images::ensure_image(
        &Engine::from_vars(&r.vars),
        &r.version(var),
        step,
        &r.vars,
        out,
        err,
    )
}

/// `source_of ID --part PART FIELD` (path or url) of common.sh; its error
/// goes to ERR.
fn source_part(
    r: &Run,
    id: &str,
    part: Option<&str>,
    field: &str,
    err: &mut dyn Write,
) -> Option<String> {
    let got = (|| -> Result<String, String> {
        let ctx = r.ctx()?;
        let s = crate::fetch::Sources::read(&ctx.root)?;
        let row = s.get(id)?;
        match field {
            "path" => Ok(ctx.path(row, part)?.to_string_lossy().into_owned()),
            "url" => ctx.url(row, part),
            f => Err(format!("ERROR: unknown field {f}")),
        }
    })();
    match got {
        Ok(v) => Some(v),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// The lock of an installer, or `None` after `ERROR: ...` on ERR.
fn hold(path: &Path, out: &mut dyn Write, err: &mut dyn Write) -> Option<lock::Lock> {
    match lock::acquire(path, out) {
        Ok(l) => Some(l),
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            None
        }
    }
}

struct ToolStage {
    path: PathBuf,
    _owner: std::fs::File,
}

impl Drop for ToolStage {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
        lock::unregister_cleanup(&self.path);
    }
}

/// `mktemp -d DIR/PREFIX.XXXXXX`, held: a new folder removed when the
/// guard drops and when a signal ends og (an EXIT trap's `rm -rf`).
/// `None` after mktemp's message on ERR.
fn stage(dir: &Path, prefix: &str, err: &mut dyn Write) -> Option<(ToolStage, PathBuf)> {
    const CHARS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    let mut seed = u64::from(std::process::id())
        ^ std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos() as u64);
    for _ in 0..100 {
        let mut name = format!("{prefix}.");
        for _ in 0..6 {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            name.push(CHARS[(seed >> 33) as usize % CHARS.len()] as char);
        }
        let path = dir.join(&name);
        match lock::create_cleanup_dir(&path) {
            Ok(owner) => {
                return Some((
                    ToolStage {
                        path: path.clone(),
                        _owner: owner,
                    },
                    path,
                ));
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                let _ = writeln!(
                    err,
                    "mktemp: failed to create directory via template '{}/{prefix}.XXXXXX': {}",
                    show(dir),
                    os(&e)
                );
                return None;
            }
        }
    }
    let _ = writeln!(
        err,
        "mktemp: failed to create directory via template '{}/{prefix}.XXXXXX': File exists",
        show(dir)
    );
    None
}

/// need_og WHAT: og's Linux build in bin/.og, made when it is missing or
/// stale (`rust/og.sh check --required || rust/og.sh install`); when that
/// fails, the warning that og WHAT.
fn need_og(r: &Run, what: &str, out: &mut dyn Write) -> bool {
    let og_sh = r.root.join("rust/og.sh");
    let _ = out.flush();
    let quiet = child::status(
        Command::new(&og_sh)
            .args(["check", "--required"])
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null()),
    )
    .is_ok_and(|s| s.success());
    if quiet || host(&show(&og_sh), &["install"], out) {
        return true;
    }
    let _ = writeln!(
        out,
        "[WARN] Could not build og, which {what}: run {} --og and look at its error.",
        r.script
    );
    false
}

// --- --cyrius -----------------------------------------------------------------------

/// install_cyrius: Cyrius CYRIUS_VERSION in `tools/cyrius-<v>`, installed by
/// pip in PYTHON_IMAGE from scripts/cyrius-constraints.txt, hash-locked;
/// INSTALLED names the image and the lock file's sha256.
pub fn cyrius(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let v = r.version("CYRIUS_VERSION");
    let img = r.version("PYTHON_IMAGE");
    let dest = format!("{}/tools/cyrius-{v}", r.genome);
    let part = format!("{dest}.part");
    let lock = show(&r.root.join("scripts/cyrius-constraints.txt"));
    let stamp = format!("python={img} lock={}", sha256(&p(&lock)));
    if cat(&p(&format!("{dest}/INSTALLED"))) == stamp {
        let _ = writeln!(out, "[OK] Cyrius {v} (step 21) already installed: {dest}");
        return 0;
    }
    let _ = writeln!(
        out,
        "Installing Cyrius {v} from {lock} (hash-locked) into {dest}"
    );
    if !rm_rf(&p(&part), err) || !mkdir(&p(&part), err) {
        return 1;
    }
    // net: pip installs the locked wheels from PyPI, each checked by its
    // hash (a package install, not a data source).
    let rest: Vec<String> = [
        "-v",
        &format!("{lock}:/lock.txt:ro"),
        &img,
        "pip",
        "install",
        "--no-cache-dir",
        "--disable-pip-version-check",
        "-q",
        "--require-hashes",
        "--no-deps",
        "--only-binary",
        ":all:",
        "--target",
        &c(r, &part),
        "-r",
        "/lock.txt",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let tools = format!("{}/tools", r.genome);
    if run_in(r, true, &[&tools], &rest, out, err) != 0 {
        rm_rf(&p(&part), err);
        let _ = writeln!(
            out,
            "[WARN] Could not install Cyrius. Step 21 needs it; run: {} --cyrius {}",
            r.script, r.genome
        );
        return 1;
    }
    if !write_line(&p(&format!("{part}/INSTALLED")), &stamp, err)
        || !rm_rf(&p(&dest), err)
        || !mv(&p(&part), &p(&dest), err)
    {
        return 1;
    }
    let _ = writeln!(out, "[OK] Cyrius {v} (step 21): {dest}");
    0
}

// --- --parascopy-data ---------------------------------------------------------------

/// install_parascopy_data: Parascopy's GRCh38 homology table and the model
/// parameters of 1000 Genomes populations (step 35), two Zenodo archives
/// each checked against its md5 ([`PARASCOPY_FILES`]), unpacked by the
/// host's tar into `reference/parascopy-<v>`, moved into place once whole.
pub fn parascopy_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    parascopy_data_with(r, &PARASCOPY_FILES, out, err)
}

fn parascopy_data_with(
    r: &Run,
    files: &[(&str, &str)],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let v = r.version("PARASCOPY_DATA_VERSION");
    let dest = format!("{}/reference/parascopy-{v}", r.genome);
    let part = format!("{dest}.part");
    if nonempty(&p(&format!("{dest}/homology_table/GRCh38.bed.gz")))
        && nonempty(&p(&format!("{dest}/models_GRCh38_1KGP/EUR/SMN1.gz")))
    {
        let _ = writeln!(
            out,
            "[OK] Parascopy {v} homology table and models (step 35) already present."
        );
        return 0;
    }
    let urls = |err: &mut dyn Write, part_name: &str| -> Option<(String, String)> {
        let url = source_part(r, "parascopy_data", Some(part_name), "url", err)?;
        let raw = source_part(r, "parascopy_data", Some(part_name), "path", err)?;
        Some((url, raw))
    };
    for &(name, md5) in files {
        let Some((url, raw)) = urls(err, name) else {
            return 1;
        };
        let old = p(&format!("{part}/{}", basename(&raw)));
        keep::adopt(
            r,
            &show(&old),
            &raw,
            Some(&keep::Check {
                url: &url,
                sum: Some(("md5", md5)),
            }),
            out,
            err,
        );
        // adopt leaves the file where it is when it cannot move it, and the
        // folder it is in is emptied next.
        if super::panels::has_md5(&old, md5) {
            let _ = writeln!(
                out,
                "[WARN] Could not move {} to {raw}; it is not deleted. Once that folder can be written, run: {} --parascopy-data {}",
                show(&old),
                r.script,
                r.genome
            );
            return 1;
        }
    }
    if !rm_rf(&p(&part), err) || !mkdir(&p(&part), err) {
        return 1;
    }
    for &(name, md5) in files {
        let Some((url, raw)) = urls(err, name) else {
            return 1;
        };
        if !r.fetch(&url, &p(&raw), "md5", md5, err)
            || !host("tar", &["-xzf", &raw, "-C", &part], out)
        {
            rm_rf(&p(&part), err);
            let _ = writeln!(
                out,
                "[WARN] Could not install Parascopy's data. Step 35 needs it; run: {} --parascopy-data {}",
                r.script, r.genome
            );
            return 1;
        }
        keep::done_with(r, &[&raw], out, err);
    }
    // Not kept: the older install, replaced.
    if !rm_rf(&p(&dest), err) || !mv(&p(&part), &p(&dest), err) {
        return 1;
    }
    let _ = writeln!(
        out,
        "[OK] Parascopy {v} homology table and models (step 35): {dest}"
    );
    0
}

// --- --yleaf-data -------------------------------------------------------------------

/// An installed Yleaf data folder of another release whose marker positions
/// and tree are the pinned ones of this release, the newest name first.
fn same_yleaf_data(r: &Run, dest: &str) -> Option<PathBuf> {
    let pins = [
        (
            "hg38/new_positions.txt",
            r.version("YLEAF_POSITIONS_SHA256"),
        ),
        (
            "hg_prediction_tables/tree.json",
            r.version("YLEAF_TREE_SHA256"),
        ),
    ];
    starting_with(&p(&format!("{}/reference", r.genome)), "yleaf-")
        .into_iter()
        .rev()
        .filter(|d| *d != p(dest) && d.extension().is_none_or(|x| x != "part"))
        .find(|d| {
            pins.iter().all(|(file, pin)| {
                let f = d.join("data").join(file);
                nonempty_file(&f) && sha256(&f) == *pin
            })
        })
}

/// Make DEST from the data folder of OLD, through PART. The older install
/// stays whole for a checkout that still names it. False, with the reason on
/// ERR, when it cannot be done: the caller then downloads.
fn take_over(
    old: &Path,
    part: &Path,
    dest: &Path,
    link: fn(&Path, &Path) -> std::io::Result<()>,
    err: &mut dyn Write,
) -> bool {
    if !rm_rf(part, err) {
        return false;
    }
    if let Err(e) = link_tree(&old.join("data"), &part.join("data"), link) {
        let _ = writeln!(err, "[WARN] Could not reuse {}: {}", show(old), os(&e));
        rm_rf(part, err);
        return false;
    }
    rm_rf(dest, err) && mv(part, dest, err)
}

/// `cp -rlL FROM TO`: the folders new, each file a hard link, or a copy when
/// it is a symlink or cannot be linked (another file system).
fn link_tree(
    from: &Path,
    to: &Path,
    link: fn(&Path, &Path) -> std::io::Result<()>,
) -> std::io::Result<()> {
    std::fs::create_dir_all(to)?;
    for entry in std::fs::read_dir(from)? {
        let entry = entry?;
        let (src, dst) = (entry.path(), to.join(entry.file_name()));
        if std::fs::metadata(&src)?.is_dir() {
            link_tree(&src, &dst, link)?;
        } else if entry.file_type()?.is_symlink() || link(&src, &dst).is_err() {
            std::fs::copy(&src, &dst)?;
        }
    }
    Ok(())
}

/// install_yleaf_data: the hg38 and hg_prediction_tables folders of
/// yleaf/data in Yleaf YLEAF_DATA_VERSION's tag archive (step 37), or of an
/// older install with the same tables (`same_yleaf_data`), then the
/// current Y tree beside them in data/ytree: YFull's tree, Yleaf's two SNP
/// tables and the chrY strict mask, each at its pin. A failed download of
/// the current tree is a warning, not a failure. version.txt names every
/// pin, and re-pinning the tree keeps the mask and position tables that
/// still match their own pins.
pub fn yleaf_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let v = r.version("YLEAF_DATA_VERSION");
    let dest = format!("{}/reference/yleaf-{v}", r.genome);
    let part = format!("{dest}.part");
    let tables = |d: &str| {
        nonempty(&p(&format!("{d}/data/hg38/new_positions.txt")))
            && nonempty(&p(&format!("{d}/data/hg_prediction_tables/tree.json")))
    };
    if tables(&dest) {
        let _ = writeln!(
            out,
            "[OK] Yleaf {v} marker tables (step 37) already present."
        );
    } else if let Some(old) = same_yleaf_data(r, &dest).filter(|old| {
        take_over(
            old,
            &p(&part),
            &p(&dest),
            |a, b| std::fs::hard_link(a, b),
            err,
        )
    }) {
        let _ = writeln!(
            out,
            "[OK] Yleaf {v} marker tables and trees (step 37): {dest}/data, the same tables as {}, so nothing was downloaded",
            show(&old)
        );
    } else {
        let Some(url) = source_part(r, "yleaf_data", None, "url", err) else {
            return 1;
        };
        let Some(tgz) = source_part(r, "yleaf_data", None, "path", err) else {
            return 1;
        };
        let sha = r.version("YLEAF_DATA_SHA256");
        keep::adopt(
            r,
            &format!("{dest}.tar.gz"),
            &tgz,
            Some(&keep::Check {
                url: &url,
                sum: Some(("sha256", &sha)),
            }),
            out,
            err,
        );
        if !r.fetch(&url, &p(&tgz), "sha256", &sha, err) {
            let _ = writeln!(out, "[WARN] Could not download Yleaf {v}.");
            return 1;
        }
        if !rm_rf(&p(&part), err) || !mkdir(&p(&part), err) {
            return 1;
        }
        let top = format!("Yleaf-{v}/yleaf/data");
        // tar's exit status is not read: the two files below are.
        host(
            "tar",
            &[
                "-xzf",
                &tgz,
                "-C",
                &part,
                "--strip-components",
                "2",
                &format!("{top}/hg38"),
                &format!("{top}/hg_prediction_tables"),
            ],
            out,
        );
        if !tables(&part) {
            let _ = writeln!(
                out,
                "[WARN] The Yleaf {v} archive has no yleaf/data/hg38/new_positions.txt or hg_prediction_tables/tree.json."
            );
            rm_rf(&p(&part), err);
            return 1;
        }
        keep::done_with(r, &[&tgz], out, err);
        // Not kept: the older install, replaced.
        if !rm_rf(&p(&dest), err) || !mv(&p(&part), &p(&dest), err) {
            return 1;
        }
        let _ = writeln!(
            out,
            "[OK] Yleaf {v} marker tables and trees (step 37): {dest}/data"
        );
    }

    let yt = format!("{dest}/data/ytree");
    let ytp = format!("{yt}.part");
    let label = format!("YFull YTree {} (CC BY 4.0)", r.version("YTREE_VERSION"));
    let mut urls = Vec::new();
    for id in [
        "y_callable_mask",
        "ytree",
        "ytree_ftdna_positions",
        "ytree_yfull_positions",
    ] {
        let Some(u) = source_part(r, id, None, "url", err) else {
            return 1;
        };
        urls.push(u);
    }
    let [mask_url, tree_url, ftdna_url, yfull_url] = &urls[..] else {
        return 1;
    };
    let mask_sha = r.version("YCALLABLE_MASK_SHA256");
    let mask = p(&format!("{yt}/callable_mask_chrY.fasta.gz"));
    let want = format!(
        "tree\t{label}\npositions\tYleaf {} GRCh38 SNP tables (GPL-3.0)\npins\t{} {} {} {} {} {} {}",
        r.version("YTREE_POSITIONS_VERSION"),
        r.version("YTREE_COMMIT"),
        r.version("YTREE_SHA256"),
        r.version("YTREE_POSITIONS_COMMIT"),
        r.version("YTREE_FTDNA_SHA256"),
        r.version("YTREE_YFULL_SHA256"),
        r.version("YCALLABLE_MASK_RELEASE"),
        mask_sha
    );
    let version_txt = p(&format!("{yt}/version.txt"));
    if nonempty(&version_txt) && cat(&version_txt) == want {
        if nonempty(&mask) && sha256(&mask) == mask_sha {
            let _ = writeln!(
                out,
                "[OK] Current Y tree ({label}, step 37) already present."
            );
            return 0;
        }
        // The tables are current but the mask is missing or fails its
        // sha256: fetch it alone. Without it step 37 skips the private SNP list.
        let _ = writeln!(
            out,
            "[WARN] {} is missing or fails its sha256; downloading it again.",
            show(&mask)
        );
        // Not kept: an installed mask that fails its sha256.
        if !rm_rf(&mask, err) {
            return 1;
        }
        if r.fetch(mask_url, &mask, "sha256", &mask_sha, err) {
            let _ = writeln!(
                out,
                "[OK] Current Y tree ({label}, step 37) present, chrY callable mask downloaded again."
            );
        } else {
            let _ = writeln!(
                out,
                "[WARN] Could not download the chrY callable mask; step 37 will skip the private SNP list. Run this again to retry."
            );
        }
        return 0;
    }
    let tree_dir = p(&yt);
    let staging_dir = p(&ytp);
    if !rm_rf(&staging_dir, err) || !mkdir(&staging_dir, err) {
        return 1;
    }
    let auxiliary = [
        (
            "positions_ftdna_hg38.txt",
            ftdna_url,
            r.version("YTREE_FTDNA_SHA256"),
        ),
        (
            "positions_yfull_hg38.txt",
            yfull_url,
            r.version("YTREE_YFULL_SHA256"),
        ),
        ("callable_mask_chrY.fasta.gz", mask_url, mask_sha),
    ];
    // Hard-link regular files that still match their own pins (and copy
    // symlink targets into regular files so removing tree_dir never leaves
    // a dangling link), keeping them even if the download cannot be repeated.
    let mut retained = Vec::new();
    let mut retained_symlinks = Vec::new();
    for (file, _, pin) in &auxiliary {
        let from = tree_dir.join(file);
        if !from.is_file() || sha256(&from) != *pin {
            continue;
        }
        let to = staging_dir.join(file);
        let is_symlink = std::fs::symlink_metadata(&from).is_ok_and(|m| m.file_type().is_symlink());
        let staged = if is_symlink {
            std::fs::copy(&from, &to).map(|_| ())
        } else {
            std::fs::hard_link(&from, &to)
        };
        if let Err(e) = staged {
            let (cmd, verb) = if is_symlink {
                ("cp", "copy")
            } else {
                ("ln", "link")
            };
            let _ = writeln!(
                err,
                "{cmd}: cannot {verb} '{}' to '{}': {}",
                show(&from),
                show(&to),
                os(&e)
            );
            return 1;
        }
        if is_symlink {
            if sha256(&to) != *pin {
                let _ = remove_file(&to, err);
                continue;
            }
            retained_symlinks.push(*file);
        }
        retained.push(*file);
    }
    let got = r.fetch(
        tree_url,
        &staging_dir.join("current_tree.json"),
        "sha256",
        &r.version("YTREE_SHA256"),
        err,
    ) && auxiliary.iter().all(|(file, url, pin)| {
        retained.contains(file) || r.fetch(url, &staging_dir.join(file), "sha256", pin, err)
    });
    if !got {
        // Yleaf's own data still works. Remove the stale tree and version
        // marker, but leave the valid files for the next download attempt.
        let _ = writeln!(
            out,
            "[WARN] Could not download the current Y tree ({label}); step 37 will place the sample on Yleaf's tree only. Run this again to retry."
        );
        // Replace any retained symlink with its staged regular copy before
        // deleting staging_dir and tree_dir's non-retained entries (which may
        // include the symlink's target directory, e.g. releases/).
        for file in &retained_symlinks {
            let staged = staging_dir.join(file);
            let live = tree_dir.join(file);
            if !mv(&staged, &live, err) {
                retained.retain(|f| f != file);
            }
        }
        rm_rf(&staging_dir, err);
        if let Ok(entries) = std::fs::read_dir(&tree_dir) {
            for entry in entries.filter_map(Result::ok) {
                let name = entry.file_name();
                if !retained.iter().any(|file| name == *file) {
                    rm_rf(&entry.path(), err);
                }
            }
        }
        return 0;
    }
    if !write_line(&staging_dir.join("version.txt"), &want, err)
        || !rm_rf(&tree_dir, err)
        || !mv(&staging_dir, &tree_dir, err)
    {
        return 1;
    }
    let _ = writeln!(
        out,
        "[OK] Current Y tree ({label}) and Yleaf {}'s SNP positions (step 37): {yt}",
        r.version("YTREE_POSITIONS_VERSION")
    );
    0
}

// --- --masked-reference -------------------------------------------------------------

/// The masked reference of REF and its two companions: the FASTA, its
/// dictionary (`${dest%.*}.dict`), and the GRC's list beside them.
pub fn masked_paths(reference: &str, exclusions_url: &str) -> (String, String, String) {
    let dest = format!("{}_maskedGRC.fasta", strip_ext(reference));
    let dir = dirname(&dest);
    let dict = format!("{}.dict", strip_ext(&dest));
    let bed = format!(
        "{dir}/{}",
        exclusions_url.rsplit('/').next().unwrap_or(exclusions_url)
    );
    (dest, dict, bed)
}

/// What `og setup mask-fasta SRC BED DEST` did, in process: the summary
/// line, or the message it printed (paths named as the command named them).
fn mask_in_process(src: &str, bed: &str, part: &str) -> Result<String, String> {
    use og_intervals::{BedError, MaskError, Rows, mask_fasta};
    let (src_n, bed_n, part_n) = (basename(src), basename(bed), basename(part));
    let fail = |what: &str, e: &dyn std::fmt::Display| format!("og setup mask-fasta: {what}: {e}");
    let rows = og_io::open(bed)
        .map_err(BedError::Io)
        .and_then(Rows::read)
        .map_err(|e| fail(&bed_n, &e))?;
    let input = std::fs::File::open(src)
        .map(|f| std::io::BufReader::with_capacity(1 << 20, f))
        .map_err(|e| fail(&src_n, &e))?;
    let mut o = og_io::AtomicFile::create(part).map_err(|e| fail(&part_n, &e))?;
    let summary = match mask_fasta(input, &rows, &mut o) {
        Ok(s) => s,
        Err(MaskError::Io(e)) => return Err(fail(&format!("{src_n} -> {part_n}"), &e)),
        Err(e) => return Err(fail(&src_n, &e)),
    };
    o.commit().map_err(|e| fail(&part_n, &e))?;
    Ok(summary.to_string())
}

/// install_masked_reference: REF_FASTA with the false duplications of
/// GRCh38 (GRC_EXCLUSIONS_URL, sha256 checked) set to N, beside it as
/// `<REF without extension>_maskedGRC.fasta`, which must have
/// MASKED_REF_SHA256 or GRC_MASKED_REF_SHA256 or is deleted; then its .fai
/// and .dict by samtools in SAMTOOLS_IMAGE.
pub fn masked_reference(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let src = r.vars.get("REF_FASTA").unwrap_or("").to_owned();
    if src.ends_with(".gz") {
        let _ = writeln!(
            out,
            "[WARN] --masked-reference needs an unpacked FASTA; REF_FASTA is {src}."
        );
        return 1;
    }
    if src.contains("_maskedGRC.") {
        let _ = writeln!(
            out,
            "[WARN] REF_FASTA ({src}) is already a masked reference. Unset it, so the mask is built from the default reference."
        );
        return 1;
    }
    let url = r.version("GRC_EXCLUSIONS_URL");
    let (dest, dict, bed) = masked_paths(&src, &url);
    let dir = dirname(&dest);
    let fai = format!("{dest}.fai");
    let part = format!("{dest}.part");
    let want = r
        .vars
        .nonempty("MASKED_REF_SHA256")
        .map(str::to_owned)
        .unwrap_or_else(|| r.version("GRC_MASKED_REF_SHA256"));
    if nonempty(&p(&dest)) && nonempty(&p(&fai)) && nonempty(&p(&dict)) && sha256(&p(&dest)) == want
    {
        let _ = writeln!(
            out,
            "[OK] Masked reference already present (sha256 matches): {dest}"
        );
    } else {
        for f in [src.clone(), format!("{src}.fai")] {
            if !nonempty(&p(&f)) {
                let _ = writeln!(
                    out,
                    "[WARN] {f} is missing: install the reference first ({} {}).",
                    r.script, r.genome
                );
                return 1;
            }
        }
        let bed_sha = r.version("GRC_EXCLUSIONS_SHA256");
        let have_bed = nonempty(&p(&bed)) && sha256(&p(&bed)) == bed_sha;
        if !have_bed && !r.fetch(&url, &p(&bed), "sha256", &bed_sha, err) {
            let _ = writeln!(
                out,
                "[WARN] Could not download the GRC's list of false duplications ({url})."
            );
            return 1;
        }
        // Only the partial output goes now: a masked reference already
        // there stays until its replacement has passed the sha256 check.
        rm_rf(&p(&part), err);
        let _ = writeln!(
            out,
            "Masking the false duplications of {} (under a minute for GRCh38)...",
            basename(&src)
        );
        let log = match mask_in_process(&src, &bed, &part) {
            Ok(l) => l,
            Err(m) => {
                let _ = writeln!(err, "{m}");
                rm_rf(&p(&part), err);
                let _ = writeln!(out, "[WARN] Could not write the masked reference.");
                return 1;
            }
        };
        let _ = writeln!(out, "  {log}");
        let got = sha256(&p(&part));
        if got != want {
            rm_rf(&p(&part), err);
            let _ = writeln!(
                out,
                "[WARN] The masked reference has sha256 {got}, not {want}: {} is not the file it is pinned for (NCBI's no-ALT analysis set). Removed it.",
                basename(&src)
            );
            return 1;
        }
        if !mv(&p(&part), &p(&dest), err) {
            return 1;
        }
        rm_rf(&p(&fai), err);
        rm_rf(&p(&dict), err);
        // The index and the dictionary go next to the FASTA, so its folder
        // is writable here.
        let img = r.version("SAMTOOLS_IMAGE");
        let s = |a: &[&str]| -> Vec<String> { a.iter().map(|x| (*x).to_owned()).collect() };
        let indexed = run_in(
            r,
            false,
            &[&dir],
            &s(&[&img, "samtools", "faidx", &c(r, &dest)]),
            out,
            err,
        ) == 0
            && run_in(
                r,
                false,
                &[&dir],
                &s(&[&img, "samtools", "dict", "-o", &c(r, &dict), &c(r, &dest)]),
                out,
                err,
            ) == 0;
        if !indexed {
            rm_rf(&p(&fai), err);
            rm_rf(&p(&dict), err);
            let _ = writeln!(
                out,
                "[WARN] Could not index the masked reference. Kept the FASTA (its sha256 matches) and removed its partial index; run setup again."
            );
            return 1;
        }
        let _ = writeln!(out, "[OK] Masked reference (sha256 matches): {dest}");
    }
    let _ = writeln!(
        out,
        "  Use it for a sample by realigning it (docs/realignment.md#the-masked-reference):"
    );
    let _ = writeln!(
        out,
        "    export REF_FASTA={}   # bash steps; the Nextflow run takes --reference {}",
        super::shell_quote(strip_dir(&dest, &r.genome)),
        super::shell_quote(&dest)
    );
    0
}

// --- --megane-kmers -----------------------------------------------------------------

/// megane_kmers_path: where step 50 reads MEGAnE's k-mer set of REF,
/// MEGANE_KERS overriding it (relative to the install folder G when it is
/// not absolute): reference/megane/<REF's name without extension>.mk.
pub fn megane_kmers_path(reference: &str, megane_kmers: Option<&str>, g: &str) -> String {
    let n = basename(reference);
    let n = n.strip_suffix(".gz").unwrap_or(&n);
    let n = strip_ext(n);
    let path = match megane_kmers.filter(|m| !m.is_empty()) {
        Some(m) => m.to_owned(),
        None => format!("{g}/reference/megane/{n}.mk"),
    };
    if path.starts_with('/') {
        path
    } else {
        format!("{g}/{path}")
    }
}

/// The engine's memory in whole GB (bytes / 1e9, cut down), as setup.sh
/// reads it: docker's `info --format {{.MemTotal}}`, and podman's
/// `{{.Host.MemTotal}}` when that is not a number; `None` when neither
/// answers with one. ASK runs `ENGINE info --format FIELD` and gives its
/// stdout when it exits 0.
pub fn engine_mem_gb(ask: &dyn Fn(&str) -> Option<String>) -> Option<u64> {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let mut have = ask("{{.MemTotal}}").unwrap_or_default();
    if !digits(&have) {
        have = ask("{{.Host.MemTotal}}").unwrap_or_default();
    }
    // awk '$1 ~ /^[0-9]+$/ { printf "%d", $1 / 1e9 }', line by line.
    let mut s = String::new();
    for line in have.split('\n') {
        if let Some(f) = line.split_whitespace().next()
            && digits(f)
        {
            let n: f64 = f.parse().unwrap_or(0.0);
            s.push_str(&format!("{}", (n / 1e9).trunc() as i64));
        }
    }
    s.parse().ok()
}

/// install_megane_kmers: MEGAnE's k-mer set of the reference (step 50),
/// built by og (`og setup megane-kmers`) in OG_IMAGE with bin/ mounted,
/// under `--memory 6g`; one newer than the reference is kept. An engine
/// with less memory (and more than 0) is refused before og runs.
pub fn megane_kmers(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let reference = r.vars.get("REF_FASTA").unwrap_or("").to_owned();
    let mk = megane_kmers_path(&reference, r.vars.nonempty("MEGANE_KMERS"), &r.genome);
    let dir = dirname(&mk);
    let stem = mk.strip_suffix(".mk").unwrap_or(&mk).to_owned();
    let mi = format!("{stem}.mi");
    if !nonempty(&p(&reference)) || !nonempty(&p(&format!("{reference}.fai"))) {
        let _ = writeln!(
            out,
            "[WARN] Step 50's k-mer set is built from the reference, and {reference} (with its .fai) is not there yet: run ./scripts/setup.sh {} first.",
            r.genome
        );
        return 1;
    }
    if nonempty_file(&p(&mk)) && nonempty_file(&p(&mi)) && newer(&p(&mk), &p(&reference)) {
        let _ = writeln!(out, "[OK] MEGAnE k-mer set (step 50) already present: {mk}");
        return 0;
    }
    let e = Engine::from_vars(&r.vars);
    let have = engine_mem_gb(&|field| {
        let (ok, s) = e.capture(&["info", "--format", field]);
        ok.then_some(s)
    });
    if let Some(have) = have
        && have > 0
        && have < MEGANE_NEED_GB
    {
        let _ = writeln!(
            out,
            "[WARN] MEGAnE's k-mer set needs about {MEGANE_NEED_GB} GB of RAM and {} has {have} GB.",
            e.cmd
        );
        let _ = writeln!(
            out,
            "       Build it on a machine with more memory (./scripts/setup.sh --megane-kmers <genome_dir> there) and copy {}/ here.",
            strip_dir(&dir, &r.genome)
        );
        return 1;
    }
    if !need_og(r, "builds MEGAnE's k-mer set", out) {
        return 1;
    }
    if !mkdir(&p(&dir), err) {
        return 1;
    }
    let _ = writeln!(
        out,
        "Building MEGAnE's k-mer set of {} (step 50; a few minutes, about 5 GB of RAM)...",
        basename(&reference)
    );
    // og writes each file under a hidden temporary name and renames it at
    // the end; a build killed on the way leaves that file behind.
    if !remove_file(&p(&mk), err) || !remove_file(&p(&mi), err) {
        return 1;
    }
    for prefix in [
        format!(".{}.tmp-", basename(&mk)),
        format!(".{}.mi.tmp-", basename(&stem)),
    ] {
        for f in starting_with(&p(&dir), &prefix) {
            if !f.is_dir() && !remove_file(&f, err) {
                return 1;
            }
        }
    }
    let bin = format!("{}:/pgp-bin:ro", show(&r.root.join("bin")));
    let mem = format!("{MEGANE_NEED_GB}g");
    let rest: Vec<String> = [
        "-v",
        &bin,
        "--memory",
        &mem,
        &r.version("OG_IMAGE"),
        "/pgp-bin/og",
        "setup",
        "megane-kmers",
        "--fa",
        &c(r, &reference),
        "--out",
        &c(r, &dir),
        "--prefix",
        &basename(&stem),
        "--mem",
        "5",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let (rc, log) = run_in_capture(r, &[&dir], &rest, out, err);
    if rc != 0 || !nonempty_file(&p(&mk)) || !nonempty_file(&p(&mi)) {
        remove_file(&p(&mk), err);
        remove_file(&p(&mi), err);
        let _ = writeln!(
            out,
            "[WARN] Could not build MEGAnE's k-mer set (step 50); og's error is above."
        );
        return 1;
    }
    let _ = writeln!(out, "  {log}");
    let _ = writeln!(
        out,
        "[OK] MEGAnE k-mer set (step 50, {} repeated 32-mers): {mk}",
        cat(&p(&mi))
    );
    0
}

// --- --locityper-data ---------------------------------------------------------------

/// awk's number of a string (`keep::awk_number`), after blanks, tabs and
/// newlines only: what this installer's own parser skipped.
pub fn awk_num(s: &str) -> f64 {
    keep::awk_number_after(b" \t\n", s.as_bytes())
}

/// The records of TEXT as awk reads them: split at '\n', a last line with
/// no newline still a record.
fn records(text: &str) -> Vec<&str> {
    let mut v: Vec<&str> = text.split('\n').collect();
    if text.ends_with('\n') || text.is_empty() {
        v.pop();
    }
    v
}

/// The first row of LOCI (named NAME) that is not chrom, start, end, name
/// (tab separated) with a whole-number start below its end inside a contig
/// of FAI, as `NAME:LINE`; `None` when every row is one. Comment lines
/// (`#`) and empty lines are skipped. setup.sh's awk, in Rust.
pub fn bad_locus(fai: &str, loci: &str, name: &str) -> Option<String> {
    let mut len: std::collections::HashMap<&str, &str> = std::collections::HashMap::new();
    for rec in records(fai) {
        let mut f = rec.split('\t');
        let chrom = f.next().unwrap_or("");
        len.insert(chrom, f.next().unwrap_or(""));
    }
    let whole = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    for (i, rec) in records(loci).iter().enumerate() {
        if rec.starts_with('#') || rec.is_empty() {
            continue;
        }
        let f: Vec<&str> = rec.split('\t').collect();
        let bad = f.len() < 4
            || !whole(f[1])
            || !whole(f[2])
            || f[3].is_empty()
            || awk_num(f[1]) >= awk_num(f[2])
            || !len.contains_key(f[0])
            || awk_num(f[2]) > awk_num(len[f[0]]);
        if bad {
            return Some(format!("{name}:{}", i + 1));
        }
    }
    None
}

/// The rows of LOCI as setup.sh keeps them in loci.bed: no comments, no
/// empty lines, the first four columns.
pub fn kept_loci(loci: &str) -> Vec<String> {
    records(loci)
        .into_iter()
        .filter(|r| !r.starts_with('#') && !r.is_empty())
        .map(|r| {
            let mut f: Vec<&str> = r.split('\t').collect();
            f.resize(4, "");
            f[..4].join("\t")
        })
        .collect()
}

/// jellyfish's hash size for a reference: the sum of its .fai's lengths
/// (the second column), never below 10M (`printf "%.0f"` of awk's sum).
pub fn jellyfish_size(fai: &str) -> String {
    let n: f64 = records(fai)
        .iter()
        .map(|r| r.split_whitespace().nth(1).map_or(0.0, awk_num))
        .sum();
    let n = if n < 10_000_000.0 { 10_000_000.0 } else { n };
    format!("{n:.0}")
}

/// The bases read either side of a locus, the room Locityper's locus
/// extension needs.
const PANEL_ROOM: u64 = 250_000;

/// The loci step 53 ships with.
const LOCITYPER_LOCI: &str = "assets/locityper_loci.bed";

/// The SHA-256 of the panel's haplotypes at each shipped locus.
pub const LOCITYPER_PANEL_PINS: &str = "assets/locityper_panel_sha256.tsv";

/// Where a row (of a locus list, or of [`LOCITYPER_PANEL_PINS`] after its
/// index column) lies: chrom, start and end as numbers, so `0100` is `100`.
fn place<'a>(f: &[&'a str]) -> Option<(&'a str, u64, u64)> {
    Some((
        *f.first()?,
        f.get(1)?.parse().ok()?,
        f.get(2)?.parse().ok()?,
    ))
}

/// The digest PINS holds for the locus at AT of the panel whose index has
/// the sha256 TBI_SHA.
fn pin_at<'a>(pins: &'a str, tbi_sha: &str, at: (&str, u64, u64)) -> Option<&'a str> {
    pins.lines().find_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f.len() == 7 && f[0] == tbi_sha && place(&f[1..]) == Some(at)).then(|| f[6])
    })
}

/// The loci of LOCI (kept rows) that lie where a shipped one does, whatever
/// their name and whichever list they came from, and have no digest in PINS.
fn shipped_without_pin(loci: &[String], shipped: &[String], pins: &str, tbi: &str) -> Vec<String> {
    let at =
        |l: &str| place(&l.split('\t').collect::<Vec<_>>()).map(|(c, a, b)| (c.to_owned(), a, b));
    let ours: Vec<_> = shipped.iter().filter_map(|l| at(l)).collect();
    loci.iter()
        .filter(|l| {
            at(l)
                .is_some_and(|w| ours.contains(&w) && pin_at(pins, tbi, (&w.0, w.1, w.2)).is_none())
        })
        .map(|l| l.split('\t').nth(3).unwrap_or_default().to_owned())
        .collect()
}

/// Checks PANEL, the records read around LOCI (kept rows), against the rows
/// of PINS (the text of [`LOCITYPER_PANEL_PINS`]) for the panel whose index
/// has the sha256 TBI_SHA. A locus is its chrom, start and end, whatever its
/// name. Returns the names of the loci with no pin; `Err` says what does not
/// match. With no pinned locus the panel is not read.
pub fn check_panel(
    panel: &Path,
    loci: &[String],
    pins: &str,
    tbi_sha: &str,
) -> Result<Vec<String>, String> {
    use sha2::{Digest, Sha256};
    struct Locus<'a> {
        name: &'a str,
        chrom: &'a str,
        from: u64,
        to: u64,
        pin: Option<&'a str>,
        hash: Sha256,
    }
    let mut want = Vec::new();
    for l in loci {
        let f: Vec<&str> = l.split('\t').collect();
        let (&[_, _, _, name], Some((chrom, start, end))) = (f.as_slice(), place(&f)) else {
            return Err(format!("{l}: not a locus"));
        };
        want.push(Locus {
            name,
            chrom,
            from: start.saturating_sub(PANEL_ROOM),
            to: end.saturating_add(PANEL_ROOM),
            pin: pin_at(pins, tbi_sha, (chrom, start, end)),
            hash: Sha256::new(),
        });
    }
    let unpinned: Vec<String> = want
        .iter()
        .filter(|w| w.pin.is_none())
        .map(|w| w.name.to_owned())
        .collect();
    if unpinned.len() == want.len() {
        return Ok(unpinned);
    }
    let unreadable = |e: std::io::Error| format!("{}: {}", panel.display(), os(&e));
    let mut input = og_io::open(panel).map_err(unreadable)?;
    let (mut line, mut names) = (Vec::new(), false);
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line).map_err(unreadable)? == 0 {
            break;
        }
        if line.starts_with(b"##") {
            continue;
        }
        if line.starts_with(b"#") {
            names = true;
            want.iter_mut().for_each(|w| w.hash.update(&line));
            continue;
        }
        let mut f = line.splitn(5, |b| *b == b'\t');
        let mut next = || f.next().map(String::from_utf8_lossy);
        let (Some(chrom), Some(pos), Some(_), Some(bases)) = (next(), next(), next(), next())
        else {
            return Err("it holds a line that is no VCF record".to_owned());
        };
        // VCF counts from 1; a record covers its reference bases.
        let Some(start) = pos.parse::<u64>().ok().and_then(|n| n.checked_sub(1)) else {
            return Err(format!("it holds a record at {chrom}:{pos}"));
        };
        let end = start + bases.len() as u64;
        let mut near = false;
        for w in &mut want {
            if w.chrom == chrom && start < w.to && end > w.from {
                w.hash.update(&line);
                near = true;
            }
        }
        if !near {
            return Err(format!(
                "it holds a record away from the loci, {chrom}:{pos}"
            ));
        }
    }
    if !names {
        return Err("it has no line of sample names".to_owned());
    }
    for w in want {
        let Some(pin) = w.pin else { continue };
        let got: String = w
            .hash
            .finalize()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        if got != pin {
            return Err(format!("{} has sha256 {got}, not {pin}", w.name));
        }
    }
    Ok(unpinned)
}

/// The loci of LOCI (kept rows) 250 kb either side, merged where they meet
/// (sorted by contig name, then start), as `chrom:start-end` words, each
/// followed by a space: the regions setup.sh's awk | sort | awk | tr gave.
pub fn panel_regions(loci: &[String]) -> String {
    let mut iv: Vec<(String, f64, f64)> = loci
        .iter()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let s = (awk_num(f.get(1).unwrap_or(&"")) - PANEL_ROOM as f64).max(0.0);
            let e = awk_num(f.get(2).unwrap_or(&"")) + PANEL_ROOM as f64;
            ((*f.first().unwrap_or(&"")).to_owned(), s, e)
        })
        .collect();
    iv.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()).then(a.1.total_cmp(&b.1)));
    let mut s = String::new();
    let mut cur: Option<(String, f64, f64)> = None;
    for (chrom, a, b) in iv {
        match &mut cur {
            Some((c, _, e)) if *c == chrom && a <= *e => {
                if b > *e {
                    *e = b;
                }
            }
            _ => {
                if let Some((c, cs, ce)) = cur.take() {
                    s.push_str(&format!("{c}:{}-{} ", cs + 1.0, ce));
                }
                cur = Some((chrom, a, b));
            }
        }
    }
    if let Some((c, cs, ce)) = cur {
        s.push_str(&format!("{c}:{}-{} ", cs + 1.0, ce));
    }
    s
}

/// install_locityper_data: Locityper's database for step 53 in
/// `reference/locityper-<panel>` (LOCITYPER_DATA): jellyfish's k-mer counts
/// of the reference (counts.jf, counts.stamp), the HPRC panel over the loci
/// read by tabix over https through its pinned .tbi (kept in the downloads
/// folder by the regions) and checked locus by locus against
/// [`LOCITYPER_PANEL_PINS`], `locityper target` and `augment` into db/, the
/// loci in loci.bed; DONE names the inputs, so a changed one builds again.
pub fn locityper_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let pv = r.version("LOCITYPER_PANEL_VERSION");
    let mut dir = r
        .vars
        .nonempty("LOCITYPER_DATA")
        .map(str::to_owned)
        .unwrap_or_else(|| format!("{}/reference/locityper-{pv}", r.genome));
    if !dir.starts_with('/') {
        dir = format!("{}/{dir}", r.genome);
    }
    let loci = r
        .vars
        .nonempty("LOCITYPER_LOCI")
        .map(str::to_owned)
        .unwrap_or_else(|| show(&r.root.join(LOCITYPER_LOCI)));
    if cpath(r, &dir, err).is_none() {
        return 1;
    }
    let reference = r.vars.get("REF_FASTA").unwrap_or("").to_owned();
    let fai = format!("{reference}.fai");
    if !nonempty(&p(&reference)) || !nonempty(&p(&fai)) {
        let _ = writeln!(
            out,
            "[WARN] Step 53's database is built from the reference, and {reference} (with its .fai) is not there yet: run ./scripts/setup.sh {} first.",
            r.genome
        );
        return 1;
    }
    if !nonempty(&p(&loci)) {
        let _ = writeln!(out, "[WARN] {loci} is not a file");
        return 1;
    }
    let _ = writeln!(
        out,
        "Building Locityper's database (step 53, panel {pv}) in {dir}"
    );
    if !ensure(r, "LOCITYPER_IMAGE", "53", out, err) {
        return 1;
    }
    if !mkdir(&p(&dir), err) {
        return 1;
    }
    let Some(_held) = hold(&p(&dir).join(".setup.lock"), out, err) else {
        return 1;
    };
    let read =
        |f: &str| String::from_utf8_lossy(&std::fs::read(f).unwrap_or_default()).into_owned();
    let (fai_text, loci_text) = (read(&fai), read(&loci));
    if let Some(bad) = bad_locus(&fai_text, &loci_text, &loci) {
        let _ = writeln!(
            out,
            "[WARN] {bad}: want chrom, start, end, name (tab separated), start below end, inside a contig of {reference}"
        );
        return 1;
    }
    let kept = kept_loci(&loci_text);
    let new = format!("{dir}/loci.bed.new");
    let body: String = kept.iter().map(|l| format!("{l}\n")).collect();
    if let Err(e) = std::fs::write(&new, &body) {
        let _ = writeln!(err, "{new}: {}", os(&e));
        return 1;
    }
    let n = kept.len();
    if n == 0 {
        rm_rf(&p(&new), err);
        let _ = writeln!(out, "[WARN] {loci} lists no locus");
        return 1;
    }
    let img = r.version("LOCITYPER_IMAGE");
    let tbi_sha = r.version("LOCITYPER_PANEL_TBI_SHA256");
    // The reference's .fai and its sequence (a new FASTA with the same
    // contigs is a new reference too).
    let jstamp = format!(
        "fai={} fasta={} image={img}",
        sha256(&p(&fai)),
        sha256(&p(&reference))
    );
    let stamp = format!("{jstamp} panel={tbi_sha} loci={}", sha256(&p(&new)));
    let at = |name: &str| p(&format!("{dir}/{name}"));
    // The haplotypes of a shipped locus are pinned, whichever list names it;
    // a list of the user's own can hold loci nobody published a digest for.
    let shipped = kept_loci(&read(&show(&r.root.join(LOCITYPER_LOCI))));
    let pins = read(&show(&r.root.join(LOCITYPER_PANEL_PINS)));
    let bare = shipped_without_pin(&kept, &shipped, &pins, &tbi_sha);
    let verify = |panel: &Path| {
        if shipped.is_empty() {
            return Err(format!("{LOCITYPER_LOCI} lists no locus"));
        }
        if !bare.is_empty() {
            return Err(format!(
                "{LOCITYPER_PANEL_PINS} has no digest for {}",
                bare.join(" ")
            ));
        }
        if !nonempty(panel) {
            return Err(format!("{} is missing or empty", show(panel)));
        }
        check_panel(panel, &kept, &pins, &tbi_sha)
    };
    // What a check passed for want of a digest is said each time, not only
    // when the panel is read from the server.
    let note = |unpinned: &[String], out: &mut dyn Write| {
        if !unpinned.is_empty() {
            let _ = writeln!(
                out,
                "[NOTE] No published sha256 for {}: the haplotypes there are taken as the server sent them.",
                unpinned.join(" ")
            );
        }
    };
    let mut built = cat(&at("DONE")) == stamp
        && at("db").is_dir()
        && nonempty(&at("counts.jf"))
        && nonempty(&at("loci.bed"));
    // The database is made of the panel records kept beside it, so without
    // them nothing shows which haplotypes it holds.
    if built {
        match verify(&at("panel.vcf.gz")) {
            Ok(unpinned) => note(&unpinned, out),
            Err(why) => {
                let _ = writeln!(
                    out,
                    "[WARN] Nothing shows that {dir} was built from the published panel haplotypes ({why}); building it again."
                );
                built = false;
            }
        }
    }
    if built {
        rm_rf(&p(&new), err);
        let _ = writeln!(
            out,
            "[OK] Locityper's database (step 53, {n} loci) already built: {dir}"
        );
        return 0;
    }
    if !rm_rf(&at("DONE"), err) {
        return 1;
    }
    let threads = r.vars.nonempty("THREADS").unwrap_or("8").to_owned();
    let s = |a: &[&str]| -> Vec<String> { a.iter().map(|x| (*x).to_owned()).collect() };
    if !nonempty(&at("counts.jf")) || cat(&at("counts.stamp")) != jstamp {
        let _ = writeln!(
            out,
            "  k-mer counts of {} (jellyfish, several GB of RAM for GRCh38)...",
            basename(&reference)
        );
        rm_rf(&at("counts.jf"), err);
        rm_rf(&at("counts.stamp"), err);
        // The hash holds one entry per distinct k-mer, at most one per base,
        // so it is sized to the reference's length, never below 10M.
        let hsize = jellyfish_size(&fai_text);
        let counted = run_in(
            r,
            false,
            &[&dir],
            &s(&[
                &img,
                "jellyfish",
                "count",
                "--canonical",
                "--lower-count",
                "2",
                "--out-counter-len",
                "2",
                "--mer-len",
                "25",
                "--threads",
                &threads,
                "--size",
                &hsize,
                "--output",
                &c(r, &format!("{dir}/counts.jf.part")),
                &c(r, &reference),
            ]),
            out,
            err,
        ) == 0;
        if !counted {
            rm_rf(&at("counts.jf.part"), err);
            let _ = writeln!(
                out,
                "[WARN] jellyfish could not count the reference's k-mers"
            );
            return 1;
        }
        if !mv(&at("counts.jf.part"), &at("counts.jf"), err)
            || !write_line(&at("counts.stamp"), &jstamp, err)
        {
            return 1;
        }
    }

    let url = r.version("LOCITYPER_PANEL_URL");
    let regions = panel_regions(&kept);
    let trimmed = regions.strip_suffix(' ').unwrap_or(&regions);
    // What the regions read: kept in the downloads folder by the panel URL,
    // its pin and the regions (with its sha256 beside it), so a rerun over
    // the same loci reads nothing again.
    let key = sha256_of(format!("{url} {tbi_sha} {trimmed}\n").as_bytes());
    let dl = r.vars.nonempty("OG_DOWNLOADS").unwrap_or("").to_owned();
    let saved = format!("{dl}/locityper-{pv}/panel-{}.vcf.gz", &key[..16]);
    let (saved_tbi, saved_sha) = (format!("{saved}.tbi"), format!("{saved}.sha256"));
    // The digests of a panel file and of its index, as kept beside a saved copy.
    let sums = |vcf: &str, tbi: &str| format!("{}\n{}", sha256(&p(vcf)), sha256(&p(tbi)));
    // The checks read this folder's own copy, which the database is built
    // from: another install can replace the saved one at any time.
    let part = format!("{dir}/panel.vcf.gz.part");
    let part_tbi = format!("{part}.tbi");
    let index = |panel: &str, out: &mut dyn Write, err: &mut dyn Write| {
        let script = [
            "bash",
            "-euo",
            "pipefail",
            "-c",
            LOCITYPER_INDEX_SCRIPT,
            "_",
        ];
        let mut rest = s(&[&img]);
        rest.extend(s(&script));
        rest.push(c(r, panel));
        run_in(r, false, &[&dir], &rest, out, err) == 0
    };
    let mut keep = nonempty(&p(&saved)) && cp(&p(&saved), &p(&part), err);
    let record = cat(&p(&saved_sha));
    // OwnGenome 1.0.1 and older kept the digest of the panel file alone, so
    // nothing says which index was saved with it: it is made again.
    let no_index = keep && record == sha256(&p(&part));
    if keep && !no_index {
        keep = nonempty(&p(&saved_tbi))
            && cp(&p(&saved_tbi), &p(&part_tbi), err)
            && sums(&part, &part_tbi) == record;
        if !keep {
            let _ = writeln!(
                out,
                "[WARN] The copy in {saved} does not match its record; reading the panel again."
            );
        }
    }
    if keep {
        match verify(&p(&part)) {
            Ok(_) if no_index && !index(&part, out, err) => {
                let _ = writeln!(
                    out,
                    "[WARN] Could not make the index of {saved} again; reading the panel again."
                );
                keep = false;
            }
            Ok(unpinned) => {
                // The earlier record stays until the new one is complete, so
                // a write that fails leaves a copy the next run can use.
                let new_sha = format!("{saved_sha}.part");
                if no_index
                    && !(cp(&p(&part_tbi), &p(&saved_tbi), err)
                        && write_line(&p(&new_sha), &sums(&part, &part_tbi), err)
                        && keep::rename_atomic(&new_sha, &saved_sha, err))
                {
                    rm_rf(&p(&new_sha), err);
                    let _ = writeln!(
                        out,
                        "[WARN] Could not keep the new index of {saved}; the next run makes it again."
                    );
                }
                let _ = writeln!(
                    out,
                    "  The panel's haplotypes over these loci are already in {saved} (sha256 matches); not read again."
                );
                note(&unpinned, out);
            }
            Err(why) => {
                let _ = writeln!(
                    out,
                    "[WARN] {saved} does not hold the published haplotypes ({why}); reading them again."
                );
                keep = false;
            }
        }
    }
    if keep {
        if !(mv(&p(&part_tbi), &at("panel.vcf.gz.tbi"), err)
            && mv(&p(&part), &at("panel.vcf.gz"), err))
        {
            return 1;
        }
    } else {
        rm_rf(&p(&part), err);
        rm_rf(&p(&part_tbi), err);
        // What a failed read leaves behind: the marker of an earlier database
        // is gone by now, and step 53 stops without it.
        let earlier = |out: &mut dyn Write| {
            if at("db").is_dir() {
                let _ = writeln!(
                    out,
                    "  Step 53 cannot use the earlier database in {dir} until that run has built a new one."
                );
            }
        };
        if !r.fetch(
            &format!("{url}.tbi"),
            &at("panel.remote.tbi"),
            "sha256",
            &tbi_sha,
            err,
        ) {
            let _ = writeln!(
                out,
                "[WARN] Could not download the panel's index; run: {} --locityper-data {}",
                r.script, r.genome
            );
            earlier(out);
            return 1;
        }
        let _ = writeln!(out, "  The panel's haplotypes over {trimmed}...");
        // net: the regions of the loci only, saved below.
        let mut rest = s(&[
            &img,
            "bash",
            "-euo",
            "pipefail",
            "-c",
            LOCITYPER_PANEL_SCRIPT,
            "_",
            &url,
            &c(r, &format!("{dir}/panel.remote.tbi")),
            &c(r, &format!("{dir}/panel.vcf.gz")),
        ]);
        rest.extend(regions.split_whitespace().map(str::to_owned));
        if run_in(r, true, &[&dir], &rest, out, err) != 0 {
            rm_rf(&p(&part), err);
            rm_rf(&p(&part_tbi), err);
            let _ = writeln!(
                out,
                "[WARN] Could not read the panel over https; run: {} --locityper-data {}",
                r.script, r.genome
            );
            earlier(out);
            return 1;
        }
        match verify(&at("panel.vcf.gz")) {
            Err(why) => {
                rm_rf(&at("panel.vcf.gz"), err);
                rm_rf(&at("panel.vcf.gz.tbi"), err);
                let _ = writeln!(
                    out,
                    "[WARN] The panel's haplotypes are not the published ones ({why}); they were removed and no database was built. Try again later: {} --locityper-data {}",
                    r.script, r.genome
                );
                return 1;
            }
            Ok(unpinned) => note(&unpinned, out),
        }
        if r.vars.nonempty("SETUP_KEEP_DOWNLOADS").unwrap_or("true") != "false" {
            // The errors go to the terminal, as the shell's do; only the
            // warning below says what they mean.
            let kept = mkdir(&p(&dirname(&saved)), err)
                && cp(&at("panel.vcf.gz"), &p(&format!("{saved}.part")), err)
                && cp(&at("panel.vcf.gz.tbi"), &p(&saved_tbi), err)
                && write_line(
                    &p(&saved_sha),
                    &sums(&format!("{saved}.part"), &saved_tbi),
                    err,
                )
                && mv(&p(&format!("{saved}.part")), &p(&saved), err);
            if !kept {
                let _ = writeln!(
                    out,
                    "[WARN] Could not keep the panel's haplotypes in {saved}; the next run reads them again."
                );
            }
        }
    }

    let _ = writeln!(
        out,
        "  locityper target and augment on {n} loci (the pairwise alignments take the longest)..."
    );
    rm_rf(&at("db"), err);
    rm_rf(&at("db.part"), err);
    let made = run_in(
        r,
        false,
        &[&dir],
        &s(&[
            &img,
            "bash",
            "-euo",
            "pipefail",
            "-c",
            LOCITYPER_BUILD_SCRIPT,
            "_",
            &c(r, &dir),
            &c(r, &reference),
            &c(r, &new),
            &threads,
            &c(r, &format!("{dir}/build.log")),
        ]),
        out,
        err,
    ) == 0;
    if !made {
        let _ = writeln!(
            out,
            "[WARN] Locityper could not build the database; the last lines of {dir}/build.log:"
        );
        host("tail", &["-n", "20", &format!("{dir}/build.log")], out);
        return 1;
    }
    let missing: Vec<String> = kept
        .iter()
        .map(|l| l.split('\t').nth(3).unwrap_or("").to_owned())
        .filter(|name| !p(&format!("{dir}/db.part/loci/{name}/success")).exists())
        .collect();
    if !missing.is_empty() {
        let _ = writeln!(
            out,
            "[WARN] Locityper built no database for: {} (see {dir}/build.log)",
            missing.join(" ")
        );
        return 1;
    }
    if !mv(&at("db.part"), &at("db"), err)
        || !mv(&p(&new), &at("loci.bed"), err)
        || !write_line(&at("DONE"), &stamp, err)
    {
        return 1;
    }
    let _ = out.flush();
    let du = child::output(Command::new("du").args(["-sh", &dir]).stdin(Stdio::null()))
        .map(|o| {
            String::from_utf8_lossy(&o.stdout)
                .split('\t')
                .next()
                .unwrap_or("")
                .trim_end_matches('\n')
                .to_owned()
        })
        .unwrap_or_default();
    let _ = writeln!(
        out,
        "[OK] Locityper's database (step 53, {n} loci, panel {pv}): {dir} ({du})"
    );
    0
}

// --- --bwa-index --------------------------------------------------------------------

/// The five files of a classic BWA index, by extension after the
/// reference's name.
pub const BWA_INDEX_EXTS: [&str; 5] = ["amb", "ann", "bwt", "pac", "sa"];

/// The order the index's files are moved beside the reference: `.sa`
/// last, so a half-moved index never has all five and never looks complete
/// (setup.sh's `for ext in amb ann bwt pac sa`).
pub const BWA_PUBLISH_ORDER: [&str; 5] = ["amb", "ann", "bwt", "pac", "sa"];

/// has_bwa_index PREFIX: the five files of a classic BWA index, not empty.
fn has_bwa_index(prefix: &str) -> bool {
    BWA_INDEX_EXTS
        .iter()
        .all(|ext| nonempty_file(&p(&format!("{prefix}.{ext}"))))
}

/// install_bwa_index: the classic BWA index of the reference for GRIDSS
/// (step 04b), under its lock, built by `bwa index` in BWA_IMAGE into a
/// hidden stage beside the reference, then moved beside it with `.sa` last,
/// so a half-moved index never looks complete.
pub fn bwa_index(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let reference = r.vars.get("REF_FASTA").unwrap_or("").to_owned();
    let dir = dirname(&reference);
    if !nonempty(&p(&reference)) {
        let _ = writeln!(err, "ERROR: install the reference first: {reference}");
        return 1;
    }
    let lock_path = p(&dir).join(format!(".{}.bwa-index.lock", basename(&reference)));
    let Some(_held) = hold(&lock_path, out, err) else {
        return 1;
    };
    if has_bwa_index(&reference) {
        let _ = writeln!(out, "[OK] Classic BWA index already present: {reference}");
        return 0;
    }
    for ext in BWA_PUBLISH_ORDER {
        let destination = format!("{reference}.{ext}");
        if Path::new(&destination).is_dir() {
            let _ = writeln!(
                err,
                "ERROR: {destination} is a directory; move it aside before rebuilding the index."
            );
            return 1;
        }
    }
    if !ensure(r, "BWA_IMAGE", "04b", out, err) {
        return 1;
    }
    let Some((_stage, st)) = stage(&p(&dir), ".bwa-index", err) else {
        return 1;
    };
    let prefix = format!("{}/index", show(&st));
    let _ = writeln!(
        out,
        "Building the classic BWA index for GRIDSS (about 5 GB on disk and 5.4 GB RAM)..."
    );
    let rest: Vec<String> = [
        r.version("BWA_IMAGE"),
        "bwa".into(),
        "index".into(),
        "-p".into(),
        c(r, &prefix),
        c(r, &reference),
    ]
    .to_vec();
    if run_in(r, false, &[&show(&st)], &rest, out, err) != 0 {
        return 1;
    }
    if !has_bwa_index(&prefix) {
        let _ = writeln!(err, "ERROR: bwa index did not write all five files.");
        return 1;
    }
    // Publish .sa last so a partial move cannot look complete to GRIDSS.
    if !remove_file(&p(&format!("{reference}.sa")), err) {
        return 1;
    }
    for ext in BWA_PUBLISH_ORDER {
        if !keep::rename_atomic(
            &format!("{prefix}.{ext}"),
            &format!("{reference}.{ext}"),
            err,
        ) {
            return 1;
        }
    }
    let _ = writeln!(out, "[OK] Classic BWA index: {reference}");
    0
}

// --- --pypgx-data -------------------------------------------------------------------

/// The host's git (PATH as the install's environment has it). It never asks
/// for a login. GitHub asks for one when a repository was deleted, renamed or
/// made private, and git reads the answer from the terminal. The kernel stops
/// it there, because og's children are in the background of the terminal, and
/// setup hangs. An empty GIT_ASKPASS also turns off core.askPass and
/// SSH_ASKPASS, whose window would wait for an answer.
fn host_git(r: &Run) -> Command {
    let mut cmd = Command::new("git");
    cmd.stdin(Stdio::null())
        .env("GIT_TERMINAL_PROMPT", "0")
        .env("GIT_ASKPASS", "");
    if let Some(path) = r.vars.get("PATH") {
        cmd.env("PATH", path);
    }
    cmd
}

/// `git ARGS` of the host: its stdout without trailing newlines when it
/// exits 0.
fn git(r: &Run, args: &[&str], quiet: bool, out: &mut dyn Write) -> Option<String> {
    let _ = out.flush();
    let _ = std::io::stdout().flush();
    let mut cmd = host_git(r);
    cmd.args(args);
    if quiet {
        cmd.stderr(Stdio::null());
    }
    let o = child::output(&mut cmd).ok()?;
    o.status.success().then(|| {
        String::from_utf8_lossy(&o.stdout)
            .trim_end_matches('\n')
            .to_owned()
    })
}

/// install_pypgx_data: the upstream PyPGx bundle (step 32) in
/// reference/pypgx-bundle, under its lock: the tag PYPGX_BUNDLE_VERSION
/// cloned by the host's git into a hidden stage, refused unless its commit
/// is PYPGX_BUNDLE_COMMIT. A bundle there at the pinned commit is kept; one
/// at another commit is refused (moved aside by hand).
pub fn pypgx_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = format!("{}/reference", r.genome);
    let dest = format!("{dir}/pypgx-bundle");
    let v = r.version("PYPGX_BUNDLE_VERSION");
    let commit = r.version("PYPGX_BUNDLE_COMMIT");
    if !mkdir(&p(&dir), err) {
        return 1;
    }
    let Some(_held) = hold(&p(&dir).join(".pypgx-bundle.setup.lock"), out, err) else {
        return 1;
    };
    if p(&dest).is_dir() {
        let safe = format!("safe.directory={dest}");
        let head = git(
            r,
            &["-c", &safe, "-C", &dest, "rev-parse", "HEAD"],
            true,
            out,
        );
        if head.as_deref() == Some(commit.as_str()) {
            return 0;
        }
        let _ = writeln!(
            err,
            "ERROR: move the existing PyPGx bundle aside before installing {v}: {dest}"
        );
        return 1;
    }
    let Some((_stage, st)) = stage(&p(&dir), ".pypgx", err) else {
        return 1;
    };
    let bundle = format!("{}/bundle", show(&st));
    let url = r.version("PYPGX_BUNDLE_URL");
    let _ = out.flush();
    let mut clone = host_git(r);
    clone.args(["clone", "--depth", "1", "--branch", &v, &url, &bundle]);
    let _ = std::io::stdout().flush();
    if !child::status(&mut clone).is_ok_and(|s| s.success()) {
        let _ = writeln!(
            err,
            "ERROR: git could not clone the PyPGx bundle {v} from {url}. If git could not read a username above, the server asked for a login: the repository may have been deleted, renamed or made private."
        );
        return 1;
    }
    let head = git(r, &["-C", &bundle, "rev-parse", "HEAD"], false, out).unwrap_or_default();
    if head != commit {
        let _ = writeln!(
            err,
            "ERROR: PyPGx bundle tag {v} differs from its pinned commit."
        );
        return 1;
    }
    if !mv(&p(&bundle), &p(&dest), err) {
        return 1;
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generated_output_cleanup_leaves_directories_intact() {
        let (_scratch, dir) = stage(
            &std::env::temp_dir(),
            "og-tools-output",
            &mut std::io::sink(),
        )
        .unwrap();
        let output = dir.join("reference.sa");
        std::fs::create_dir(&output).unwrap();
        std::fs::write(output.join("keep"), "user data").unwrap();
        let mut err = Vec::new();
        assert!(!nonempty_file(&output));
        assert!(!remove_file(&output, &mut err));
        assert!(String::from_utf8_lossy(&err).contains("reference.sa"));
        assert_eq!(std::fs::read(output.join("keep")).unwrap(), b"user data");

        let link = dir.join("reference.mk");
        std::os::unix::fs::symlink(&output, &link).unwrap();
        assert!(remove_file(&link, &mut err));
        assert!(remove_file(&link, &mut err));
        assert!(output.join("keep").is_file());
    }

    #[test]
    fn paths_are_cut_as_the_shell_cuts_them() {
        assert_eq!(dirname("/a/b/c.fa"), "/a/b");
        assert_eq!(dirname("c.fa"), ".");
        assert_eq!(dirname("/c.fa"), "/");
        assert_eq!(basename("/a/b/c.fa"), "c.fa");
        assert_eq!(strip_ext("/a.b/ref"), "/a");
        assert_eq!(strip_ext("/g/ref.fasta"), "/g/ref");
        assert_eq!(strip_dir("/g/reference/x", "/g"), "reference/x");
        assert_eq!(strip_dir("/other/x", "/g"), "/other/x");
    }

    #[test]
    fn a_held_stage_goes_when_dropped() {
        let d = std::env::temp_dir().join(format!("og-tools-stage-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let (guard, st) = stage(&d, ".pypgx", &mut std::io::sink()).unwrap();
        let name = st.file_name().unwrap().to_string_lossy().into_owned();
        assert!(
            name.starts_with(".pypgx.") && name.len() == ".pypgx.".len() + 6,
            "{name}"
        );
        assert!(st.is_dir());
        drop(guard);
        assert!(!st.exists());
        let _ = std::fs::remove_dir_all(&d);
    }

    fn md5_hex(bytes: &[u8]) -> String {
        use md5::Md5;
        use sha2::Digest;
        let mut h = Md5::new();
        h.update(bytes);
        h.finalize().iter().map(|b| format!("{b:02x}")).collect()
    }

    fn is_root() -> bool {
        let o = Command::new("id").arg("-u").output().unwrap();
        String::from_utf8_lossy(&o.stdout).trim() == "0"
    }

    fn repo_root() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../..")
            .canonicalize()
            .unwrap()
    }

    #[test]
    fn parascopy_data_fails_when_staging_or_publish_fails() {
        use std::os::unix::fs::PermissionsExt;
        if is_root() {
            eprintln!("skipped: root bypasses mode 500 directory permissions");
            return;
        }
        let d =
            std::env::temp_dir().join(format!("og-tools-parascopy-fail-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();

        let sr = d.join("root");
        std::fs::create_dir_all(sr.join("assets")).unwrap();
        std::fs::create_dir_all(sr.join("scripts")).unwrap();
        std::fs::copy(repo_root().join("versions.env"), sr.join("versions.env")).unwrap();

        let fixture = d.join("fixture");
        std::fs::create_dir_all(&fixture).unwrap();
        let v_env = std::fs::read_to_string(sr.join("versions.env")).unwrap();
        let v = v_env
            .lines()
            .find_map(|l| l.strip_prefix("PARASCOPY_DATA_VERSION="))
            .unwrap()
            .trim_matches('"')
            .to_owned();
        let make_tgz = |name: &str, rel_file: &str, body: &str| -> (PathBuf, String) {
            let stage = d.join(format!("tgz-{name}"));
            let target = stage.join(rel_file);
            std::fs::create_dir_all(target.parent().unwrap()).unwrap();
            std::fs::write(&target, body).unwrap();
            let out = fixture.join(format!("{name}_v{v}.tar.gz"));
            let st = Command::new("tar")
                .args(["-czf", &show(&out), "-C", &show(&stage), "."])
                .status()
                .unwrap();
            assert!(st.success(), "tar failed for {name}");
            let md5 = md5_hex(&std::fs::read(&out).unwrap());
            (out, md5)
        };
        let (_, m1) = make_tgz("GRCh38", "homology_table/GRCh38.bed.gz", "bed\n");
        let (_, m2) = make_tgz(
            "models_GRCh38_1KGP",
            "models_GRCh38_1KGP/EUR/SMN1.gz",
            "smn1\n",
        );

        let tsv = format!(
            "id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
             parascopy_data\tparascopy-data\t35\tdownloads/parascopy/{{part}}_v${{PARASCOPY_DATA_VERSION}}.tar.gz\tGRCh38 models_GRCh38_1KGP\tfile://{}/{{part}}_v${{PARASCOPY_DATA_VERSION}}.tar.gz\tmd5\t-\t100\tMIT\treference/parascopy-${{PARASCOPY_DATA_VERSION}}/homology_table/GRCh38.bed.gz reference/parascopy-${{PARASCOPY_DATA_VERSION}}/models_GRCh38_1KGP/EUR/SMN1.gz\n",
            fixture.display()
        );
        std::fs::write(sr.join("assets/data-sources.tsv"), tsv).unwrap();

        let mut env = std::collections::BTreeMap::new();
        env.insert("PARASCOPY_DATA_VERSION".to_owned(), v.to_owned());
        env.insert("PARASCOPY_DATA_RECORD".to_owned(), "1".to_owned());

        // Case 1: old dest cannot be removed, so publishing fails.
        let g1 = d.join("g1");
        let locked_dest = g1.join(format!("reference/parascopy-{v}/locked"));
        std::fs::create_dir_all(&locked_dest).unwrap();
        std::fs::write(locked_dest.join("hold"), "x").unwrap();
        std::fs::set_permissions(&locked_dest, std::fs::Permissions::from_mode(0o500)).unwrap();

        let (mut out, mut err) = (Vec::new(), Vec::new());
        let run = Run::new(
            &sr,
            crate::install::Vars::from_map(env.clone()),
            "setup.sh",
            &show(&g1),
            true,
            &mut err,
        )
        .unwrap();
        let rc = parascopy_data_with(
            &run,
            &[("GRCh38", &m1), ("models_GRCh38_1KGP", &m2)],
            &mut out,
            &mut err,
        );
        std::fs::set_permissions(&locked_dest, std::fs::Permissions::from_mode(0o700)).unwrap();
        let out_s = String::from_utf8_lossy(&out);
        let err_s = String::from_utf8_lossy(&err);
        assert_eq!(
            rc, 1,
            "expected failure when dest cannot be replaced; out={out_s} err={err_s}"
        );
        assert!(
            !out_s.contains("[OK]"),
            "must not print [OK] on publish failure: {out_s}"
        );
        assert!(
            err_s.contains("rm:") || err_s.contains("mv:"),
            "expected rm/mv error on stderr, got: {err_s}"
        );

        // Case 2: stale .part cannot be cleared before fetching.
        let g2 = d.join("g2");
        let locked_part = g2.join(format!("reference/parascopy-{v}.part/locked"));
        std::fs::create_dir_all(&locked_part).unwrap();
        std::fs::write(locked_part.join("hold"), "x").unwrap();
        std::fs::set_permissions(&locked_part, std::fs::Permissions::from_mode(0o500)).unwrap();

        let (mut out2, mut err2) = (Vec::new(), Vec::new());
        let run2 = Run::new(
            &sr,
            crate::install::Vars::from_map(env.clone()),
            "setup.sh",
            &show(&g2),
            true,
            &mut err2,
        )
        .unwrap();
        let rc2 = parascopy_data_with(
            &run2,
            &[("GRCh38", &m1), ("models_GRCh38_1KGP", &m2)],
            &mut out2,
            &mut err2,
        );
        std::fs::set_permissions(&locked_part, std::fs::Permissions::from_mode(0o700)).unwrap();
        let out2_s = String::from_utf8_lossy(&out2);
        let err2_s = String::from_utf8_lossy(&err2);
        assert_eq!(
            rc2, 1,
            "expected failure when .part cannot be cleared; out={out2_s} err={err2_s}"
        );
        assert!(
            !out2_s.contains("[OK]"),
            "must not print [OK] on staging failure: {out2_s}"
        );
        assert!(
            err2_s.contains("rm:") || err2_s.contains("mkdir:"),
            "expected rm/mkdir error on stderr, got: {err2_s}"
        );
        assert!(
            !g2.join("downloads").exists(),
            "must abort before fetching when .part fails"
        );

        // Case 3: an older setup left both archives in .part, and they cannot
        // move to the downloads folder: they stay, and the run fails.
        let g3 = d.join("g3");
        let part = g3.join(format!("reference/parascopy-{v}.part"));
        std::fs::create_dir_all(&part).unwrap();
        let names = ["GRCh38", "models_GRCh38_1KGP"].map(|n| format!("{n}_v{v}.tar.gz"));
        for n in &names {
            std::fs::copy(fixture.join(n), part.join(n)).unwrap();
        }
        std::fs::write(g3.join("downloads"), "a file, not a folder").unwrap();
        let install = || {
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let run = Run::new(
                &sr,
                crate::install::Vars::from_map(env.clone()),
                "setup.sh",
                &show(&g3),
                true,
                &mut err,
            )
            .unwrap();
            let files = [("GRCh38", &*m1), ("models_GRCh38_1KGP", &*m2)];
            let rc = parascopy_data_with(&run, &files, &mut out, &mut err);
            (rc, String::from_utf8(out).unwrap())
        };
        let (rc3, out3) = install();
        assert_eq!(rc3, 1, "{out3}");
        for n in &names {
            assert!(part.join(n).is_file(), "{n} was deleted: {out3}");
        }
        assert!(out3.contains("is not deleted"), "{out3}");
        // Once the folder can be made, the same archives are used.
        std::fs::remove_file(g3.join("downloads")).unwrap();
        std::fs::remove_dir_all(&fixture).unwrap();
        let (rc4, out4) = install();
        assert_eq!(rc4, 0, "{out4}");
        assert!(!part.exists());

        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn yleaf_data_keeps_pinned_files_on_tree_repin_and_filesystem_error() {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};
        let d = std::env::temp_dir().join(format!("og-tools-yleaf-fail-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();

        let sr = d.join("root");
        std::fs::create_dir_all(sr.join("assets")).unwrap();
        std::fs::create_dir_all(sr.join("scripts")).unwrap();

        let fixture = d.join("fixture");
        std::fs::create_dir_all(&fixture).unwrap();
        let mask_bytes = b"good-chry-mask-data\n";
        let tree_bytes = b"{\"tree\":\"new\"}\n";
        let ftdna_bytes = b"ftdna-pos\n";
        let yfull_bytes = b"yfull-pos\n";
        std::fs::write(fixture.join("mask.fasta.gz"), mask_bytes).unwrap();
        std::fs::write(fixture.join("current_tree.json"), tree_bytes).unwrap();
        std::fs::write(fixture.join("positions_ftdna_hg38.txt"), ftdna_bytes).unwrap();
        std::fs::write(fixture.join("positions_yfull_hg38.txt"), yfull_bytes).unwrap();

        let mask_sha = sha256_of(mask_bytes);
        let tree_sha = sha256_of(tree_bytes);
        let ftdna_sha = sha256_of(ftdna_bytes);
        let yfull_sha = sha256_of(yfull_bytes);

        let v_text = std::fs::read_to_string(repo_root().join("versions.env")).unwrap();
        let new_versions: String = v_text
            .lines()
            .map(|l| {
                if l.starts_with("YCALLABLE_MASK_SHA256=") {
                    format!("YCALLABLE_MASK_SHA256=\"{mask_sha}\"\n")
                } else if l.starts_with("YTREE_SHA256=") {
                    format!("YTREE_SHA256=\"{tree_sha}\"\n")
                } else if l.starts_with("YTREE_FTDNA_SHA256=") {
                    format!("YTREE_FTDNA_SHA256=\"{ftdna_sha}\"\n")
                } else if l.starts_with("YTREE_YFULL_SHA256=") {
                    format!("YTREE_YFULL_SHA256=\"{yfull_sha}\"\n")
                } else {
                    format!("{l}\n")
                }
            })
            .collect();
        std::fs::write(sr.join("versions.env"), new_versions).unwrap();

        let tsv = format!(
            "id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n\
             yleaf_data\tyleaf-data\t37\tdownloads/yleaf-${{YLEAF_DATA_VERSION}}.tar.gz\t\tfile://{0}/yleaf.tar.gz\tsha256\t${{YLEAF_DATA_SHA256}}\t10\tGPL\treference/yleaf-${{YLEAF_DATA_VERSION}}/data/hg38/new_positions.txt reference/yleaf-${{YLEAF_DATA_VERSION}}/data/hg_prediction_tables/tree.json\n\
             ytree\tyleaf-data\t37\treference/yleaf-${{YLEAF_DATA_VERSION}}/data/ytree/current_tree.json\t\tfile://{0}/current_tree.json\tsha256\t${{YTREE_SHA256}}\t10\tCC\t-\n\
             ytree_ftdna_positions\tyleaf-data\t37\treference/yleaf-${{YLEAF_DATA_VERSION}}/data/ytree/positions_ftdna_hg38.txt\t\tfile://{0}/positions_ftdna_hg38.txt\tsha256\t${{YTREE_FTDNA_SHA256}}\t10\tGPL\t-\n\
             ytree_yfull_positions\tyleaf-data\t37\treference/yleaf-${{YLEAF_DATA_VERSION}}/data/ytree/positions_yfull_hg38.txt\t\tfile://{0}/positions_yfull_hg38.txt\tsha256\t${{YTREE_YFULL_SHA256}}\t10\tGPL\t-\n\
             y_callable_mask\tyleaf-data\t37\treference/yleaf-${{YLEAF_DATA_VERSION}}/data/ytree/callable_mask_chrY.fasta.gz\t\tfile://{0}/mask.fasta.gz\tsha256\t${{YCALLABLE_MASK_SHA256}}\t10\tOpen\t-\n",
            fixture.display()
        );
        std::fs::write(sr.join("assets/data-sources.tsv"), tsv).unwrap();

        let setup_yleaf_base = |g: &Path, v: &str| -> (PathBuf, PathBuf, PathBuf) {
            let dest = g.join(format!("reference/yleaf-{v}"));
            std::fs::create_dir_all(dest.join("data/hg38")).unwrap();
            std::fs::create_dir_all(dest.join("data/hg_prediction_tables")).unwrap();
            std::fs::write(dest.join("data/hg38/new_positions.txt"), "pos\n").unwrap();
            std::fs::write(dest.join("data/hg_prediction_tables/tree.json"), "{}\n").unwrap();
            let yt = dest.join("data/ytree");
            std::fs::create_dir_all(&yt).unwrap();
            let mask = yt.join("callable_mask_chrY.fasta.gz");
            std::fs::write(&mask, mask_bytes).unwrap();
            (dest, yt, mask)
        };

        let yleaf_v = v_text
            .lines()
            .find_map(|l| l.strip_prefix("YLEAF_DATA_VERSION="))
            .unwrap()
            .trim_matches('"')
            .to_owned();
        let env = std::collections::BTreeMap::from([("FETCH_TRIES".to_owned(), "1".to_owned())]);

        let genome = d.join("repin");
        let (_dest, yt, mask) = setup_yleaf_base(&genome, &yleaf_v);
        let ftdna = yt.join("positions_ftdna_hg38.txt");
        let yfull = yt.join("positions_yfull_hg38.txt");
        std::fs::write(&ftdna, ftdna_bytes).unwrap();
        std::fs::write(&yfull, yfull_bytes).unwrap();
        let version = yt.join("version.txt");
        std::fs::write(&version, "stale\n").unwrap();
        let pinned = [&mask, &ftdna, &yfull];
        let inodes = pinned.map(|file| std::fs::metadata(file).unwrap().ino());
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let run = Run::new(
            &sr,
            crate::install::Vars::from_map(env.clone()),
            "setup.sh",
            &show(&genome),
            true,
            &mut err,
        )
        .unwrap();

        assert_eq!(yleaf_data(&run, &mut out, &mut err), 0);
        assert_eq!(
            std::fs::read(yt.join("current_tree.json")).unwrap(),
            tree_bytes
        );
        assert!(cat(&version).starts_with("tree\tYFull YTree "));
        assert_eq!(
            pinned.map(|file| std::fs::metadata(file).unwrap().ino()),
            inodes,
            "a tree re-pin must retain the installed files that match their pins"
        );

        // An unavailable new tree leaves usable pinned files for the next
        // attempt. With no version marker, the stale tree stays inactive.
        let tree_source = fixture.join("current_tree.json");
        std::fs::remove_file(&tree_source).unwrap();
        std::fs::write(&version, "stale\n").unwrap();
        std::fs::write(&yfull, "wrong pin\n").unwrap();
        assert_eq!(yleaf_data(&run, &mut out, &mut err), 0);
        assert!(!version.exists());
        assert!(!yt.join("current_tree.json").exists());
        assert!(!yfull.exists());
        assert_eq!(std::fs::metadata(&mask).unwrap().ino(), inodes[0]);
        assert_eq!(std::fs::metadata(&ftdna).unwrap().ino(), inodes[1]);
        std::fs::write(&tree_source, tree_bytes).unwrap();

        if is_root() {
            eprintln!("skipped permission cases: root bypasses mode 500 directory permissions");
            std::fs::remove_dir_all(&d).unwrap();
            return;
        }

        // Case 1: ytree.part has an unremovable directory at the staged mask path.
        let g1 = d.join("g1");
        let (_dest1, yt1, mask1) = setup_yleaf_base(&g1, &yleaf_v);
        let ytp_mask_dir = yt1
            .with_extension("part")
            .join("callable_mask_chrY.fasta.gz");
        std::fs::create_dir_all(&ytp_mask_dir).unwrap();
        std::fs::write(ytp_mask_dir.join("hold"), "x").unwrap();
        std::fs::set_permissions(&ytp_mask_dir, std::fs::Permissions::from_mode(0o500)).unwrap();

        let (mut out1, mut err1) = (Vec::new(), Vec::new());
        let run1 = Run::new(
            &sr,
            crate::install::Vars::from_map(env.clone()),
            "setup.sh",
            &show(&g1),
            true,
            &mut err1,
        )
        .unwrap();
        let rc1 = yleaf_data(&run1, &mut out1, &mut err1);
        let _ = std::fs::set_permissions(&ytp_mask_dir, std::fs::Permissions::from_mode(0o700));
        let _ = std::fs::set_permissions(&mask1, std::fs::Permissions::from_mode(0o700));
        let out1_s = String::from_utf8_lossy(&out1);
        let err1_s = String::from_utf8_lossy(&err1);
        assert_eq!(
            rc1, 1,
            "expected failure when ytree.part cannot be staged; out={out1_s} err={err1_s}"
        );
        assert!(
            !out1_s.contains("[OK] Current Y tree"),
            "must not print [OK] Current Y tree on staging failure: {out1_s}"
        );
        assert!(
            err1_s.contains("rm:") || err1_s.contains("ln:") || err1_s.contains("mkdir:"),
            "expected fs error on stderr, got: {err1_s}"
        );
        assert!(
            mask1.is_file() && std::fs::read(&mask1).unwrap() == mask_bytes,
            "good chrY mask must not be deleted when staging fails"
        );

        // Case 2: publishing yt fails (old yt has an unremovable subdir).
        let g2 = d.join("g2");
        let (_dest2, yt2, _mask2) = setup_yleaf_base(&g2, &yleaf_v);
        let locked_yt = yt2.join("locked");
        std::fs::create_dir_all(&locked_yt).unwrap();
        std::fs::write(locked_yt.join("hold"), "x").unwrap();
        std::fs::set_permissions(&locked_yt, std::fs::Permissions::from_mode(0o500)).unwrap();

        let (mut out2, mut err2) = (Vec::new(), Vec::new());
        let run2 = Run::new(
            &sr,
            crate::install::Vars::from_map(env.clone()),
            "setup.sh",
            &show(&g2),
            true,
            &mut err2,
        )
        .unwrap();
        let rc2 = yleaf_data(&run2, &mut out2, &mut err2);
        std::fs::set_permissions(&locked_yt, std::fs::Permissions::from_mode(0o700)).unwrap();
        let out2_s = String::from_utf8_lossy(&out2);
        let err2_s = String::from_utf8_lossy(&err2);
        assert_eq!(
            rc2, 1,
            "expected failure when old ytree cannot be replaced; out={out2_s} err={err2_s}"
        );
        assert!(
            !out2_s.contains("[OK] Current Y tree"),
            "must not print [OK] Current Y tree on publish failure: {out2_s}"
        );
        assert!(
            err2_s.contains("rm:") || err2_s.contains("mv:"),
            "expected rm/mv error on stderr, got: {err2_s}"
        );
        let staged_mask2 = yt2
            .with_extension("part")
            .join("callable_mask_chrY.fasta.gz");
        assert!(
            staged_mask2.is_file() && std::fs::read(&staged_mask2).unwrap() == mask_bytes,
            "staged chrY mask must remain in ytree.part when publish fails"
        );

        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn yleaf_data_takes_over_an_older_install_with_the_same_tables() {
        use std::os::unix::fs::MetadataExt;
        let d = std::env::temp_dir().join(format!("og-tools-yleaf-same-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        let sr = d.join("root");
        std::fs::create_dir_all(sr.join("assets")).unwrap();
        let (positions, tree, mask) = (b"positions\n", b"{}\n", b"mask\n");
        // The release archive is there to download; the current tree's
        // sources are not.
        let top = d.join("Yleaf-9.0.1/yleaf/data");
        for sub in ["hg38", "hg_prediction_tables"] {
            std::fs::create_dir_all(top.join(sub)).unwrap();
        }
        std::fs::write(top.join("hg38/new_positions.txt"), positions).unwrap();
        std::fs::write(top.join("hg_prediction_tables/tree.json"), tree).unwrap();
        let tgz = d.join("v9.0.1.tar.gz");
        let packed = Command::new("tar")
            .arg("-czf")
            .arg(&tgz)
            .arg("-C")
            .arg(&d)
            .arg("Yleaf-9.0.1")
            .status()
            .unwrap();
        assert!(packed.success());
        let sources = std::fs::read_to_string(repo_root().join("assets/data-sources.tsv")).unwrap();
        std::fs::write(
            sr.join("assets/data-sources.tsv"),
            sources
                .replace(
                    "https://github.com/genid/Yleaf/archive/refs/tags/",
                    &format!("file://{}/", d.display()),
                )
                .replace("https://", &format!("file://{}/none/", d.display())),
        )
        .unwrap();
        let versions: String = std::fs::read_to_string(repo_root().join("versions.env"))
            .unwrap()
            .lines()
            .map(|l| {
                let key = l.split('=').next().unwrap_or("");
                let value = match key {
                    "YLEAF_DATA_VERSION" => "9.0.1".to_owned(),
                    "YLEAF_DATA_SHA256" => sha256(&tgz),
                    "YLEAF_POSITIONS_SHA256" => sha256_of(positions),
                    "YLEAF_TREE_SHA256" => sha256_of(tree),
                    "YCALLABLE_MASK_SHA256" => sha256_of(mask),
                    _ => return format!("{l}\n"),
                };
                format!("{key}=\"{value}\"\n")
            })
            .collect();
        std::fs::write(sr.join("versions.env"), versions).unwrap();

        let older = |name: &str, folder: &str, positions_now: &[u8], tree_now: &[u8]| {
            let old = d.join(name).join("reference").join(folder);
            let data = old.join("data");
            for sub in ["hg38", "hg_prediction_tables/major_tables", "ytree"] {
                std::fs::create_dir_all(data.join(sub)).unwrap();
            }
            std::fs::write(data.join("hg38/new_positions.txt"), positions_now).unwrap();
            std::fs::write(data.join("hg_prediction_tables/tree.json"), tree_now).unwrap();
            std::fs::write(data.join("hg_prediction_tables/major_tables/A.txt"), "A\n").unwrap();
            std::fs::write(data.join("mask-target"), mask).unwrap();
            std::os::unix::fs::symlink(
                "../mask-target",
                data.join("ytree/callable_mask_chrY.fasta.gz"),
            )
            .unwrap();
            old
        };
        let install = |name: &str| {
            let genome = d.join(name);
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let env = std::collections::BTreeMap::from([("FETCH_TRIES".into(), "1".into())]);
            let vars = crate::install::Vars::from_map(env);
            let run = Run::new(&sr, vars, "setup.sh", &show(&genome), true, &mut err).unwrap();
            let rc = yleaf_data(&run, &mut out, &mut err);
            let text = String::from_utf8_lossy(&[out, err].concat()).into_owned();
            assert_eq!(rc, 0, "{name}: {text}");
            (text, genome.join("reference/yleaf-9.0.1"))
        };
        let files = [
            "data/hg38/new_positions.txt",
            "data/hg_prediction_tables/tree.json",
            "data/hg_prediction_tables/major_tables/A.txt",
        ];
        let inodes =
            |folder: &Path| files.map(|f| std::fs::metadata(folder.join(f)).unwrap().ino());

        let old = older("same", "yleaf-9.0.0", positions, tree);
        let (text, new) = install("same");
        assert!(text.contains("so nothing was downloaded"), "{text}");
        assert_eq!(inodes(&old), inodes(&new), "one file in both folders");
        // The chrY mask came along too, as a file of its own.
        let new_mask = new.join("data/ytree/callable_mask_chrY.fasta.gz");
        assert!(std::fs::symlink_metadata(&new_mask).unwrap().is_file());
        assert_eq!(std::fs::read(&new_mask).unwrap(), mask);

        // A second run finds the new folder and leaves it as it is.
        let (text, _) = install("same");
        assert!(
            text.contains("Yleaf 9.0.1 marker tables (step 37) already present"),
            "{text}"
        );
        assert_eq!(inodes(&old), inodes(&new));

        // One different file, or a folder an install left half done: the
        // archive is downloaded and nothing of the older folder is linked.
        for (name, folder, positions_now, tree_now) in [
            (
                "tree",
                "yleaf-9.0.0",
                &positions[..],
                &b"{\"other\":1}\n"[..],
            ),
            ("positions", "yleaf-9.0.0", &b"other\n"[..], &tree[..]),
            ("half", "yleaf-9.0.0.part", &positions[..], &tree[..]),
        ] {
            let old = older(name, folder, positions_now, tree_now);
            let (text, new) = install(name);
            assert!(!text.contains("nothing was downloaded"), "{name}: {text}");
            for (file, want) in [(files[0], &positions[..]), (files[1], &tree[..])] {
                assert_eq!(std::fs::read(new.join(file)).unwrap(), want, "{name}");
                let [a, b] = [&old, &new].map(|x| std::fs::metadata(x.join(file)).unwrap().ino());
                assert_ne!(a, b, "{name}: {file} must not be linked");
            }
            assert!(!new.join(files[2]).exists(), "{name}");
        }

        // On another file system a hard link fails: the files are copied.
        let old = older("far", "yleaf-9.0.0", positions, tree);
        let (part, new) = (d.join("far/new.part"), d.join("far/new"));
        let mut err = Vec::new();
        let refuse = |_: &Path, _: &Path| Err(std::io::ErrorKind::CrossesDevices.into());
        assert!(take_over(&old, &part, &new, refuse, &mut err));
        for (i, file) in files.iter().enumerate() {
            let [a, b] = [&old, &new].map(|x| std::fs::read(x.join(file)).unwrap());
            assert_eq!(a, b, "{file}");
            assert_ne!(inodes(&old)[i], inodes(&new)[i], "{file} is a copy");
        }
        assert!(err.is_empty() && !part.exists());

        // A folder that can be neither linked nor copied is not an error
        // for the install: it downloads.
        let old = older("broken", "yleaf-9.0.0", positions, tree);
        std::os::unix::fs::symlink("nowhere", old.join("data/hg38/dangling")).unwrap();
        let (text, new) = install("broken");
        assert!(text.contains("[WARN] Could not reuse"), "{text}");
        assert!(!text.contains("nothing was downloaded"), "{text}");
        assert_eq!(std::fs::read(new.join(files[1])).unwrap(), tree);
        std::fs::remove_dir_all(&d).unwrap();
    }
}
