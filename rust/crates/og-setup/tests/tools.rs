//! The installers of install/tools.rs: the awk programs of
//! `--locityper-data` against awk itself, the engine memory check of
//! `--megane-kmers` against docker's and podman's `info`, and whole runs of
//! og's installers through a fake engine or git on the paths a test machine
//! cannot reach (an engine too small, a PyPGx tag at another commit).

use og_setup::install::{self, Run, Vars, tools};
use std::collections::BTreeMap;
use std::fs;
use std::ops::Deref;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;

struct Scratch(PathBuf);

impl Deref for Scratch {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Scratch {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

fn scratch(name: &str) -> Scratch {
    let d = std::env::temp_dir().join(format!("og-setup-tools-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    Scratch(d.canonicalize().unwrap())
}

fn write_exe(path: &Path, body: &str) {
    og_io::write_executable_script(path, body, 0o755).unwrap();
}

/// `awk PROGRAM FILES...` with AWK_ARGS before the program: its stdout.
fn awk(args: &[&str], program: &str, files: &[&Path]) -> String {
    let o = Command::new("awk")
        .args(args)
        .arg(program)
        .args(files)
        .output()
        .unwrap();
    String::from_utf8_lossy(&o.stdout).into_owned()
}

// --- what og holds against setup.sh's text ------------------------------------------

const AWK_BAD: &str = r#"NR == FNR {len[$1] = $2; next}
    !/^#/ && NF && (NF < 4 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $4 == "" || $2 + 0 >= $3 + 0 || !($1 in len) || $3 + 0 > len[$1] + 0) {
      print FILENAME ":" FNR; exit}"#;
const AWK_SIZE: &str = r#"{n += $2} END {n = n < 10000000 ? 10000000 : n; printf "%.0f", n}"#;
const AWK_KEEP: &str = r#"!/^#/ && NF {print $1, $2, $3, $4}"#;
const AWK_PAD: &str = r#"{s = $2 - 250000; if (s < 0) s = 0; print $1, s, $3 + 250000}"#;
const AWK_MERGE: &str = r#"$1 == c && $2 <= e {if ($3 > e) e = $3; next} {if (c != "") print c ":" s + 1 "-" e; c = $1; s = $2; e = $3}
                  END {if (c != "") print c ":" s + 1 "-" e}"#;

fn fais() -> Vec<(&'static str, String)> {
    let grch38: [(&str, u64); 25] = [
        ("chr1", 248_956_422),
        ("chr2", 242_193_529),
        ("chr3", 198_295_559),
        ("chr4", 190_214_555),
        ("chr5", 181_538_259),
        ("chr6", 170_805_979),
        ("chr7", 159_345_973),
        ("chr8", 145_138_636),
        ("chr9", 138_394_717),
        ("chr10", 133_797_422),
        ("chr11", 135_086_622),
        ("chr12", 133_275_309),
        ("chr13", 114_364_328),
        ("chr14", 107_043_718),
        ("chr15", 101_991_189),
        ("chr16", 90_338_345),
        ("chr17", 83_257_441),
        ("chr18", 80_373_285),
        ("chr19", 58_617_616),
        ("chr20", 64_444_167),
        ("chr21", 46_709_983),
        ("chr22", 50_818_468),
        ("chrX", 156_040_895),
        ("chrY", 57_227_415),
        ("chrM", 16_569),
    ];
    let fai = |rows: &[(&str, u64)]| -> String {
        rows.iter()
            .map(|(c, n)| format!("{c}\t{n}\t6\t60\t61\n"))
            .collect()
    };
    vec![
        ("GRCh38", fai(&grch38)),
        (
            "235Mb",
            fai(&[
                ("chr20", 64_444_167),
                ("chr21", 46_709_983),
                ("chr1", 123_845_850),
            ]),
        ),
        ("floor", fai(&[("chr1", 1_000_000)])),
        (
            "one line, no newline",
            "chr1\t2500000000\t6\t60\t61".to_owned(),
        ),
    ]
}

#[test]
fn jellyfish_s_hash_size_is_awk_s() {
    let d = scratch("hsize");
    for (name, text) in fais() {
        let f = d.join("ref.fai");
        fs::write(&f, &text).unwrap();
        let want = awk(&[], AWK_SIZE, &[&f]);
        assert_eq!(tools::jellyfish_size(&text), want, "{name}");
    }
    let total = tools::jellyfish_size(&fais()[0].1);
    assert_eq!(total, "3088286401", "GRCh38's primary contigs");
    assert_eq!(tools::jellyfish_size(&fais()[1].1), "235000000");
}

#[test]
fn the_loci_check_refuses_the_rows_awk_refuses() {
    let d = scratch("loci");
    let fai = d.join("ref.fai");
    fs::write(&fai, "chr1\t1000\t6\t60\t61\nchr2\t500\t6\t60\t61\n").unwrap();
    let head = "# a comment\n\nchr1\t10\t20\tGOOD\n";
    let bad_rows = [
        ("three columns", "chr1\t10\t20\n"),
        ("start not a number", "chr1\tx\t20\tA\n"),
        ("end not a number", "chr1\t10\t2e1\tA\n"),
        ("no name", "chr1\t10\t20\t\n"),
        ("start not below end", "chr1\t20\t20\tA\n"),
        ("contig not in the reference", "chr3\t10\t20\tA\n"),
        ("end beyond the contig", "chr2\t10\t501\tA\n"),
        ("a negative start", "chr1\t-1\t20\tA\n"),
        ("spaces, not tabs", "chr1 10 20 A\n"),
    ];
    let fai_text = fs::read_to_string(&fai).unwrap();
    let mut refused = 0;
    for (what, row) in bad_rows {
        let loci = d.join("loci.bed");
        let text = format!("{head}{row}chr1\t30\t40\tLATER\n");
        fs::write(&loci, &text).unwrap();
        let want = awk(&["-F\t"], AWK_BAD, &[&fai, &loci]);
        let name = loci.to_string_lossy().into_owned();
        let got = tools::bad_locus(&fai_text, &text, &name).unwrap_or_default();
        assert_eq!(got, want.trim_end_matches('\n'), "{what}");
        assert_eq!(
            got,
            format!("{name}:4"),
            "{what}: awk and og both name row 4"
        );
        refused += 1;
    }
    assert!(refused >= 6);
    // Good rows, an end equal to the contig's length, comments and blank
    // lines: nothing refused by either.
    let loci = d.join("good.bed");
    let text = format!("{head}chr2\t0\t500\tEDGE\n# x\tq\n\nchr1\t1\t2\tB\textra\n");
    fs::write(&loci, &text).unwrap();
    assert_eq!(awk(&["-F\t"], AWK_BAD, &[&fai, &loci]), "");
    assert_eq!(tools::bad_locus(&fai_text, &text, "good.bed"), None);
    // The rows kept in loci.bed are awk's.
    let kept = awk(&["-F\t", "-v", "OFS=\t"], AWK_KEEP, &[&loci]);
    let og: String = tools::kept_loci(&text)
        .iter()
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(og, kept);
}

#[test]
fn the_panel_regions_are_the_shell_pipelines() {
    let d = scratch("regions");
    let loci = d.join("loci.bed.new");
    // Out of order, overlapping once padded, on several contigs, one start
    // under 250 kb, two rows with the same start.
    let text = "chr2\t1000000\t1000100\tA\nchr10\t5000000\t5000100\tB\nchr1\t100\t200\tC\nchr2\t1400000\t1400100\tD\nchr2\t3000000\t3000100\tE\nchrX\t200000\t200500\tF\nchr2\t3000000\t3200000\tG\nchr10\t1000\t2000\tH\n";
    fs::write(&loci, text).unwrap();
    let pipeline = format!(
        "awk -F'\\t' -v OFS='\\t' '{AWK_PAD}' \"$1\" | sort -k1,1 -k2,2n | awk -F'\\t' '{AWK_MERGE}' | tr '\\n' ' '"
    );
    let o = Command::new("bash")
        .args(["-c", &pipeline, "_"])
        .arg(&loci)
        .output()
        .unwrap();
    let want = String::from_utf8_lossy(&o.stdout).into_owned();
    let kept = tools::kept_loci(text);
    assert_eq!(tools::panel_regions(&kept), want);
    assert!(want.contains("chr2:750001-1650100 "), "{want}");
}

// --- the memory check of --megane-kmers -------------------------------------------------

/// An engine's answers to `info --format FIELD`: docker's (a number at
/// .MemTotal) or podman's (a template error there, the number at
/// .Host.MemTotal).
fn docker_info(bytes: &'static str) -> impl Fn(&str) -> Option<String> {
    move |f: &str| (f == "{{.MemTotal}}").then(|| bytes.to_owned())
}

fn podman_info(bytes: &'static str) -> impl Fn(&str) -> Option<String> {
    move |f: &str| (f == "{{.Host.MemTotal}}").then(|| bytes.to_owned())
}

#[test]
fn the_engine_memory_is_read_from_docker_and_from_podman() {
    assert_eq!(tools::engine_mem_gb(&docker_info("17179869184")), Some(17));
    assert_eq!(tools::engine_mem_gb(&podman_info("2147483648")), Some(2));
    // Docker Desktop and colima answer in bytes of the VM; 999 MB is 0 GB,
    // which the check reads as "unknown" and lets through.
    assert_eq!(tools::engine_mem_gb(&docker_info("999000000")), Some(0));
    // A podman that answers .MemTotal with no number (exit 0) is asked .Host.
    let odd = |f: &str| {
        Some(if f == "{{.MemTotal}}" {
            "<no value>".to_owned()
        } else {
            "8000000000".to_owned()
        })
    };
    assert_eq!(tools::engine_mem_gb(&odd), Some(8));
    assert_eq!(tools::engine_mem_gb(&|_: &str| None), None);
}

/// A container engine for the whole runs: `info --format` answers as
/// docker (FIELD .MemTotal) or podman (.Host.MemTotal) with BYTES; every
/// other call succeeds and prints nothing; each call is logged to LOG.
fn stub_engine(dir: &Path, name: &str, field: &str, bytes: &str) -> PathBuf {
    let other = if field == "{{.MemTotal}}" {
        "{{.Host.MemTotal}}"
    } else {
        "{{.MemTotal}}"
    };
    let path = dir.join(name);
    write_exe(
        &path,
        &format!(
            "#!/usr/bin/env bash\nprintf '%s\\n' \"$*\" >> \"${{0}}.log\"\nif [ \"$1\" = info ]; then\n  case \"$*\" in\n    *'{field}'*) echo {bytes}; exit 0 ;;\n    *'{other}'*) echo 'Error: template: info:1:2: cannot evaluate field' >&2; exit 125 ;;\n  esac\nfi\nexit 0\n"
        ),
    );
    path
}

/// The environment a run starts with.
fn base_env(g: &Path, extra: &[(&str, String)]) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    m.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    m.insert("HOME".to_owned(), std::env::var("HOME").unwrap_or_default());
    m.insert("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned());
    m.insert("SETUP_DISK_CHECK".to_owned(), "false".to_owned());
    m.insert("OG".to_owned(), "/usr/bin/true".to_owned());
    m.insert("FETCH_TRIES".to_owned(), "1".to_owned());
    for (k, v) in extra {
        m.insert((*k).to_owned(), v.clone());
    }
    m
}

/// og's installer KEY on G: exit code, stdout, stderr.
fn og_side(key: &str, g: &Path, env: &BTreeMap<String, String>) -> (u8, String, String) {
    og_side_in(&root(), key, g, env)
}

/// og's installer KEY with the checkout ROOT (its versions.env).
fn og_side_in(
    root: &Path,
    key: &str,
    g: &Path,
    env: &BTreeMap<String, String>,
) -> (u8, String, String) {
    let script = root.join("scripts/setup.sh").to_string_lossy().into_owned();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let run = Run::new(
        root,
        Vars::from_map(env.clone()),
        &script,
        &g.to_string_lossy(),
        true,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new exited {c}: {}", String::from_utf8_lossy(&err)));
    let code = install::tools::run(key, &run, &mut out, &mut err).unwrap();
    (
        code,
        String::from_utf8_lossy(&out).into_owned(),
        String::from_utf8_lossy(&err).into_owned(),
    )
}

/// A reference of one tiny contig, with its .fai.
fn tiny_reference(g: &Path) {
    let r = g.join("reference");
    fs::create_dir_all(&r).unwrap();
    fs::set_permissions(&r, fs::Permissions::from_mode(0o700)).unwrap();
    for (name, body) in [
        ("GRCh38_no_alt_analysis_set.fasta", ">chr1\nACGT\n"),
        ("GRCh38_no_alt_analysis_set.fasta.fai", "chr1\t4\t6\t4\t5\n"),
    ] {
        let file = r.join(name);
        fs::write(&file, body).unwrap();
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600)).unwrap();
    }
}

#[test]
fn an_engine_too_small_for_megane_is_refused_with_a_diagnostic() {
    for (engine, field) in [
        ("docker", "{{.MemTotal}}"),
        ("podman", "{{.Host.MemTotal}}"),
    ] {
        let d = scratch(&format!("megane-{engine}"));
        let stub = stub_engine(&d, engine, field, "2147483648");
        let g = d.join("og");
        tiny_reference(&g);
        let env = base_env(
            &g,
            &[("CONTAINER_ENGINE", stub.to_string_lossy().into_owned())],
        );
        let (code, out, _) = og_side("megane-kmers", &g, &env);
        assert!(
            !g.join("reference/megane").exists(),
            "{engine}: the refusal made reference/megane"
        );
        assert_eq!(code, 1, "{engine}");
        let stub_s = stub.to_string_lossy().into_owned();
        assert!(
            out.contains(&format!(
                "[WARN] MEGAnE's k-mer set needs about 6 GB of RAM and {stub_s} has 2 GB."
            )),
            "{engine}: {out}"
        );
    }
}

// --- --pypgx-data and the host's git ---------------------------------------------------

/// A git that clones by writing COMMIT into the clone's `commit` file and
/// answers `rev-parse HEAD` from it (setup-everything's fake git): `-C`
/// alone only for the fresh clone in setup's stage, and an installed bundle
/// only with `-c safe.directory=<it>`, as git asks of a folder another user
/// may own.
fn fake_git(dir: &Path, commit: &str) -> String {
    let bin = dir.join("bin");
    fs::create_dir_all(&bin).unwrap();
    write_exe(
        &bin.join("git"),
        &format!(
            r#"#!/usr/bin/env bash
set -eu
case "$1" in
  clone) dest=${{@: -1}}; mkdir -p "$dest"; printf '%s\n' '{commit}' > "$dest/commit" ;;
  -C) [[ "$2" = */.pypgx.*/bundle ]] && [ "$3 $4" = 'rev-parse HEAD' ] || exit 1; cat "$2/commit" ;;
  -c) [ "$2" = "safe.directory=$4" ] && [ "$3 $5 $6" = '-C rev-parse HEAD' ] || exit 1; cat "$4/commit" ;;
  *) exit 1 ;;
esac
"#
        ),
    );
    format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    )
}

fn pin(k: &str) -> String {
    let t = fs::read_to_string(root().join("versions.env")).unwrap();
    og_setup::fetch::versions_pins(&t).get(k).cloned().unwrap()
}

/// `--pypgx-data` on a G seeded by SEED, with a fake git cloning COMMIT:
/// (code, stdout, stderr), then G.
fn pypgx(d: &Path, commit: &str, seed: &dyn Fn(&Path)) -> ((u8, String, String), PathBuf) {
    let path = fake_git(d, commit);
    let g = d.join("og");
    fs::create_dir_all(&g).unwrap();
    seed(&g);
    let env = base_env(&g, &[("PATH", path)]);
    (og_side("pypgx-data", &g, &env), g)
}

fn leftovers(g: &Path) -> Vec<String> {
    fs::read_dir(g.join("reference"))
        .map(|rd| {
            rd.filter_map(Result::ok)
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.starts_with(".pypgx.") || n.ends_with(".setup.lock"))
                .collect()
        })
        .unwrap_or_default()
}

#[test]
fn a_pypgx_tag_at_another_commit_is_refused_with_a_diagnostic() {
    let d = scratch("pypgx-wrong");
    let ((code, _, err), g) = pypgx(&d, "0000000000000000000000000000000000000000", &|_| {});
    assert_eq!(code, 1);
    assert!(
        err.contains(&format!(
            "ERROR: PyPGx bundle tag {} differs from its pinned commit.",
            pin("PYPGX_BUNDLE_VERSION")
        )),
        "{err}"
    );
    assert!(!g.join("reference/pypgx-bundle").exists());
    assert!(leftovers(&g).is_empty(), "{:?}", leftovers(&g));
}

/// A server that asks for a login: git must fail, not wait for an answer.
/// The two variables turn off its question on the terminal and in a window.
#[test]
fn a_pypgx_source_that_asks_for_a_login_is_an_error_that_names_it() {
    let d = scratch("pypgx-login");
    let path = fake_git(&d, "");
    let seen = d.join("seen");
    write_exe(
        &d.join("bin/git"),
        &format!(
            "#!/usr/bin/env bash\nprintf '%s|%s' \"${{GIT_TERMINAL_PROMPT-unset}}\" \"${{GIT_ASKPASS-unset}}\" > '{}'\nexit 128\n",
            seen.display()
        ),
    );
    let g = d.join("og");
    fs::create_dir_all(&g).unwrap();
    let (code, _, err) = og_side("pypgx-data", &g, &base_env(&g, &[("PATH", path)]));
    assert_eq!(code, 1);
    assert_eq!(fs::read_to_string(&seen).unwrap(), "0|");
    assert!(
        err.contains(&format!(
            "ERROR: git could not clone the PyPGx bundle {} from {}.",
            pin("PYPGX_BUNDLE_VERSION"),
            pin("PYPGX_BUNDLE_URL")
        )),
        "{err}"
    );
    assert!(!g.join("reference/pypgx-bundle").exists());
    assert!(leftovers(&g).is_empty(), "{:?}", leftovers(&g));
}

#[test]
fn the_pinned_pypgx_tag_installs_once_and_another_bundle_is_left_alone() {
    let commit = pin("PYPGX_BUNDLE_COMMIT");
    let d = scratch("pypgx-right");
    let (got, g) = pypgx(&d, &commit, &|_| {});
    assert_eq!(got.0, 0, "{got:?}");
    let c = fs::read_to_string(g.join("reference/pypgx-bundle/commit")).unwrap();
    assert_eq!(c.trim_end(), commit);
    assert!(leftovers(&g).is_empty(), "{:?}", leftovers(&g));

    // A bundle there at the pin: kept, nothing said. One at another
    // commit: refused, kept.
    for (there, want_code) in [
        (commit.as_str(), 0u8),
        ("1111111111111111111111111111111111111111", 1),
    ] {
        let d = scratch("pypgx-there");
        let seed = |g: &Path| {
            let b = g.join("reference/pypgx-bundle");
            fs::create_dir_all(&b).unwrap();
            fs::write(b.join("commit"), format!("{there}\n")).unwrap();
        };
        let (got, g) = pypgx(&d, &commit, &seed);
        assert_eq!(got.0, want_code, "{there}: {got:?}");
        let c = fs::read_to_string(g.join("reference/pypgx-bundle/commit")).unwrap();
        assert_eq!(c.trim_end(), there);
    }
}

// --- whole runs through a fake container engine ---------------------------------------

/// A container engine that does what the containers of these installers
/// would write, in the host folders the call mounts: jellyfish's
/// `--output`, pip's `--target` (Cyrius), `bwa index -p`'s five files, the
/// panel read (`tabix -h ... | bgzip`, with the regions it was given in the
/// file) and locityper target/augment (a `success` for each locus of the
/// loci file, and the log). Every call is logged to NAME.log; any other
/// call succeeds and prints nothing. JELLYFISH_EMPTY makes jellyfish exit 0
/// and write nothing.
fn fake_engine(dir: &Path, name: &str, jellyfish_empty: bool) -> (PathBuf, PathBuf) {
    fs::create_dir_all(dir).unwrap();
    let log = dir.join(format!("{name}.log"));
    let path = dir.join(name);
    let body = r#"#!/usr/bin/env bash
set -u
printf '%s\n' "$*" >> "${0}.log"
[ "${1:-}" = run ] || exit 0
shift
maps=()
while [ $# -gt 0 ]; do
  case $1 in
    --rm) shift ;;
    --network | --hostname | --user | --name | -e) shift 2 ;;
    -v) maps+=("$2"); shift 2 ;;
    -*) echo "fake engine: unknown option $1" >&2; exit 125 ;;
    *) break ;;
  esac
done
shift # the image
host() {
  local best="" h="" m c
  for m in "${maps[@]}"; do
    c=${m#*:}; c=${c%%:*}
    case "$1" in "$c" | "$c"/*) if [ ${#c} -gt ${#best} ]; then best=$c h=${m%%:*}; fi ;; esac
  done
  [ -n "$best" ] || { echo "fake engine: no mount holds $1" >&2; exit 125; }
  printf '%s%s' "$h" "${1#"$best"}"
}
case $1 in
  jellyfish)
    @EMPTY@
    while [ $# -gt 1 ]; do
      if [ "$1" = --output ]; then f=$(host "$2"); printf 'k-mer counts\n' > "$f"; fi
      shift
    done ;;
  pip)
    while [ $# -gt 1 ]; do
      if [ "$1" = --target ]; then t=$(host "$2"); mkdir -p "$t/cyrius"; printf 'cyrius\n' > "$t/cyrius/__init__.py"; fi
      shift
    done ;;
  bwa)
    p=$(host "$4")
    for e in amb ann bwt pac sa; do printf 'index %s\n' "$e" > "$p.$e"; done ;;
  bash)
    case $5 in
      *'tabix -h'*)
        out=$(host "$9"); shift 9
        # NAME.offline: no network.
        [ ! -e "${0}.offline" ] || { echo "fake engine: no network" >&2; exit 1; }
        # NAME.panel is what the server sends, when a test wrote one.
        if [ -f "${0}.panel" ]; then cat "${0}.panel" > "$out"; else printf 'panel over %s\n' "$*" > "$out"; fi
        printf 'panel index\n' > "$out.tbi" ;;
      'tabix -f -p vcf "$1"') printf 'panel index\n' > "$(host "$7").tbi" ;;
      *'locityper target'*)
        d=$(host "$7"); loci=$(host "$9"); log=$(host "${11}")
        while IFS=$'\t' read -r _ _ _ name; do
          mkdir -p "$d/db.part/loci/$name"; : > "$d/db.part/loci/$name/success"
        done < "$loci"
        printf 'target and augment\n' > "$log" ;;
      *) echo "fake engine: unknown script" >&2; exit 125 ;;
    esac ;;
  *) echo "fake engine: unknown command $1" >&2; exit 125 ;;
esac
exit 0
"#
    .replace("@EMPTY@", if jellyfish_empty { "exit 0" } else { ":" });
    write_exe(&path, &body);
    (path, log)
}

/// Every entry under DIR, sorted, as `path kind mode bytes-sha256`, with
/// G (and the folders in MASK) written as their names. Idle kernel lock
/// files are ignored, as they are by og dev install-manifest.
fn tree(dir: &Path, mask: &[(&Path, &str)]) -> Vec<String> {
    fn walk(d: &Path, base: &Path, rows: &mut Vec<String>) {
        let mut entries: Vec<_> = fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().path())
            .collect();
        entries.sort();
        for p in entries {
            let rel = p.strip_prefix(base).unwrap().to_string_lossy().into_owned();
            let m = fs::symlink_metadata(&p).unwrap();
            let name = p.file_name().unwrap().to_string_lossy();
            if m.is_file() && m.len() == 0 && name.starts_with('.') && name.ends_with(".lock.flock")
            {
                continue;
            }
            let mode = m.permissions().mode() & 0o7777;
            if m.file_type().is_symlink() {
                rows.push(format!("{rel} -> {}", fs::read_link(&p).unwrap().display()));
            } else if m.is_dir() {
                rows.push(format!("{rel}/ {mode:o}"));
                walk(&p, base, rows);
            } else {
                let bytes = fs::read(&p).unwrap();
                rows.push(format!(
                    "{rel} {mode:o} {}",
                    install::keep::sha256_of(&bytes)
                ));
            }
        }
    }
    let mut rows = Vec::new();
    walk(dir, dir, &mut rows);
    rows.into_iter().map(|r| masked(&r, mask)).collect()
}

fn masked(s: &str, mask: &[(&Path, &str)]) -> String {
    const CONTAINER_PROBE: &str = "ps --all --quiet --filter name=og-setup-";
    if let Some(name) = s.strip_prefix(CONTAINER_PROBE)
        && name.split('-').count() == 3
        && name
            .split('-')
            .all(|part| !part.is_empty() && part.bytes().all(|b| b.is_ascii_digit()))
    {
        return format!("{CONTAINER_PROBE}NAME");
    }
    let mut s = s.to_owned();
    if let Some(start) = s.find(" --name og-setup-") {
        let end = start + " --name og-setup-".len();
        let end = s[end..].find(' ').map_or(s.len(), |space| end + space);
        s.replace_range(start..end, "");
    }
    for (p, name) in mask {
        s = s.replace(&*p.to_string_lossy(), name);
    }
    s
}

/// The (code, stdout, stderr) of a run with the folders in MASK named, and
/// the size `du` gave the Locityper folder masked (two filesystems may
/// count the same files' blocks apart).
fn said(got: (u8, String, String), mask: &[(&Path, &str)]) -> (u8, String, String) {
    let du = |s: String| -> String {
        s.lines()
            .map(
                |l| match (l.starts_with("[OK] Locityper's database"), l.rfind(" (")) {
                    (true, Some(i)) if l.ends_with(')') && !l[i..].contains("step") => {
                        format!("{} (DU)", &l[..i])
                    }
                    _ => l.to_owned(),
                },
            )
            .map(|l| l + "\n")
            .collect()
    };
    (
        got.0,
        du(masked(&got.1, mask)),
        // fetch's own line for a download already there: og's fetch prints
        // it, bash's goes through the stand-in og (fetch_og), which is
        // silent. Both are og setup fetch's code, compared with each other
        // by tests/fake-docker/setup-port-core.sh.
        masked(&got.2, mask)
            .lines()
            .filter(|l| !l.ends_with(" is already here and matches its sha256; not downloaded."))
            .map(|l| format!("{l}\n"))
            .collect(),
    )
}

/// A checkout that is this one but for versions.env, whose Locityper panel
/// is FIXTURE's panel.vcf.gz (a file:// URL) with the sha256 of the .tbi
/// there: scripts/ is copied, so setup.sh reads the new versions.env and
/// finds the checkout (PGP_ROOT) here; every other entry links to this one.
fn standin_root(d: &Path, fixture: &Path) -> PathBuf {
    let sr = d.join("checkout");
    fs::create_dir_all(&sr).unwrap();
    for e in fs::read_dir(root()).unwrap() {
        let e = e.unwrap();
        let name = e.file_name();
        if name == "scripts" || name == "versions.env" {
            continue;
        }
        std::os::unix::fs::symlink(e.path(), sr.join(&name)).unwrap();
    }
    let st = Command::new("cp")
        .arg("-R")
        .arg(root().join("scripts"))
        .arg(sr.join("scripts"))
        .status()
        .unwrap();
    assert!(st.success());
    fs::create_dir_all(fixture).unwrap();
    fs::write(fixture.join("panel.vcf.gz"), "fixture panel\n").unwrap();
    fs::write(fixture.join("panel.vcf.gz.tbi"), "fixture panel index\n").unwrap();
    let tbi_sha = install::keep::sha256_of(b"fixture panel index\n");
    let url = format!("file://{}/panel.vcf.gz", fixture.display());
    let text = fs::read_to_string(root().join("versions.env")).unwrap();
    let mut swapped = 0;
    let new: String = text
        .lines()
        .map(|l| {
            if l.starts_with("LOCITYPER_PANEL_URL=") {
                swapped += 1;
                format!("LOCITYPER_PANEL_URL=\"{url}\"\n")
            } else if l.starts_with("LOCITYPER_PANEL_TBI_SHA256=") {
                swapped += 1;
                format!("LOCITYPER_PANEL_TBI_SHA256=\"{tbi_sha}\"\n")
            } else {
                format!("{l}\n")
            }
        })
        .collect();
    assert_eq!(
        swapped, 2,
        "versions.env no longer pins the panel's URL and .tbi"
    );
    fs::write(sr.join("versions.env"), new).unwrap();
    sr
}

/// The engine calls logged in LOG since line FROM, with MASK applied.
fn calls(log: &Path, from: usize, mask: &[(&Path, &str)]) -> Vec<String> {
    fs::read_to_string(log)
        .unwrap_or_default()
        .lines()
        .skip(from)
        .map(|l| masked(l, mask))
        .collect()
}

fn lines(log: &Path) -> usize {
    fs::read_to_string(log).map_or(0, |t| t.lines().count())
}

/// The og setup.sh's bash calls for its downloads (`fetch` is `og setup
/// fetch`, the code og's installers call in process; this crate's tests
/// have no og binary to hand bash): for a file:// URL with a sha256, a
/// DEST that matches is kept, else the file is copied to DEST once its
/// sha256 matches, as fetch does. Anything else it is asked fails loudly.
fn fetch_og(dir: &Path) -> PathBuf {
    fs::create_dir_all(dir).unwrap();
    let path = dir.join("og");
    write_exe(
        &path,
        r#"#!/usr/bin/env bash
set -u
[ "${1:-} ${2:-} ${5:-}" = "setup fetch sha256" ] && [ $# -eq 6 ] && [[ $3 == file://* ]] \
  || { echo "stand-in og: not a file:// fetch with a sha256: $*" >&2; exit 1; }
sum() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
src=${3#file://} dest=$4 want=$6
if [ -s "$dest" ] && [ "$(sum "$dest")" = "$want" ]; then exit 0; fi
[ "$(sum "$src")" = "$want" ] || { echo "stand-in og: $3 does not match its sha256" >&2; exit 1; }
cp "$src" "${dest}.part" && mv -f "${dest}.part" "$dest"
"#,
    );
    path
}

/// One side of a whole run: the install folder G, the engine and its log.
struct Side {
    g: PathBuf,
    engine: PathBuf,
    log: PathBuf,
    og: PathBuf,
}

impl Side {
    fn new(d: &Path, name: &str, jellyfish_empty: bool) -> Side {
        let g = d.join(name);
        tiny_reference(&g);
        let (engine, log) =
            fake_engine(&d.join(format!("{name}-engine")), "docker", jellyfish_empty);
        let og = fetch_og(&d.join(format!("{name}-og")));
        Side { g, engine, log, og }
    }

    fn env(&self, extra: &[(&str, String)]) -> BTreeMap<String, String> {
        let mut x = vec![
            (
                "CONTAINER_ENGINE",
                self.engine.to_string_lossy().into_owned(),
            ),
            ("OG", self.og.to_string_lossy().into_owned()),
        ];
        x.extend(extra.iter().cloned());
        base_env(&self.g, &x)
    }
}

/// og's installer for FLAG, with ROOT's versions.env, on SIDE's G with
/// SIDE's engine: what it said and the engine calls it made, with G named G.
fn run_on(
    root: &Path,
    flag: &str,
    side: &Side,
    extra: &[(&str, String)],
) -> ((u8, String, String), Vec<String>) {
    let from = lines(&side.log);
    let env = side.env(extra);
    let got = og_side_in(root, flag.trim_start_matches('-'), &side.g, &env);
    let mask: [(&Path, &str); 1] = [(&side.g, "G")];
    (said(got, &mask), calls(&side.log, from, &mask))
}

fn tree_of(side: &Side) -> Vec<String> {
    tree(&side.g, &[(&side.g, "G")])
}

fn no_container_ran(calls: &[String]) -> bool {
    !calls.iter().any(|c| c.starts_with("run "))
}

/// The Locityper database, built from a tiny reference with the panel read
/// through the fake engine: the [OK] line, the container calls and the
/// files the table names. A rerun finds it built and changes nothing, and
/// once DONE is gone a rebuild from its k-mer counts and saved panel,
/// running neither jellyfish nor the panel read again, leaves the same
/// tree byte for byte (DONE and counts.stamp included).
#[test]
fn a_locityper_database_is_built_stamped_and_reused() {
    let d = scratch("locityper");
    let fixture = d.join("fixture");
    let sr = standin_root(&d, &fixture);
    let loci = d.join("loci.bed");
    fs::write(
        &loci,
        "# chrom start end name\nchr1\t0\t2\tL1\nchr1\t1\t4\tL2\n",
    )
    .unwrap();
    let extra = [("LOCITYPER_LOCI", loci.to_string_lossy().into_owned())];
    let og = Side::new(&d, "og", false);

    let (got, c) = run_on(&sr, "--locityper-data", &og, &extra);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1
            .contains("[OK] Locityper's database (step 53, 2 loci, panel "),
        "{}",
        got.1
    );
    for want in ["jellyfish count", "tabix -h", "locityper target"] {
        assert!(c.iter().any(|x| x.contains(want)), "no {want} call: {c:?}");
    }
    let dir = og.g.join(format!(
        "reference/locityper-{}",
        pin("LOCITYPER_PANEL_VERSION")
    ));
    for stamp in ["DONE", "counts.stamp"] {
        assert!(dir.join(stamp).is_file(), "no {stamp}");
    }
    let built = tree_of(&og);
    let installed_paths = ["DONE", "counts.jf", "loci.bed", "db"]
        .map(|name| dir.join(name).to_string_lossy().into_owned());
    assert_eq!(table_paths("--locityper-data", &og.g), installed_paths);
    for path in installed_paths {
        assert!(
            Path::new(&path).exists(),
            "{path} is not there after the install"
        );
    }

    // A second run finds the database built.
    let (got, c) = run_on(&sr, "--locityper-data", &og, &extra);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1
            .contains("[OK] Locityper's database (step 53, 2 loci) already built: "),
        "{}",
        got.1
    );
    assert!(
        no_container_ran(&c),
        "a container ran on a built database: {c:?}"
    );
    assert_eq!(tree_of(&og), built, "a rerun changed the tree");

    // DONE gone: a rebuild from the counts and the saved panel.
    fs::remove_file(dir.join("DONE")).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &extra);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1.contains("sha256 matches); not read again."),
        "{}",
        got.1
    );
    assert!(
        !c.iter()
            .any(|x| x.contains("jellyfish") || x.contains("tabix -h")),
        "the rebuild counted k-mers or read the panel again: {c:?}"
    );
    assert!(c.iter().any(|x| x.contains("locityper target")), "{c:?}");
    assert_eq!(tree_of(&og), built, "the rebuild differs from the build");
}

/// Two loci whose 250 kb surroundings overlap and one on another contig, and
/// a panel of four records around them.
const PANEL_LOCI: [&str; 3] = [
    "chr1\t1000000\t1000100\tA",
    "chr1\t1400000\t1400100\tB",
    "chr2\t0\t50\tC",
];
const PANEL: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG1\tHG2\n\
    chr1\t749999\t.\tACG\tA\t.\t.\t.\tGT\t0|1\t0|0\n\
    chr1\t1200000\t.\tG\tT\t.\t.\t.\tGT\t1|1\t0|1\n\
    chr1\t1650000\t.\tC\tG\t.\t.\t.\tGT\t0|0\t0|1\n\
    chr2\t7\t.\tT\tC\t.\t.\t.\tGT\t0|1\t1|1\n";

/// The rows assets/locityper_panel_sha256.tsv would hold for PANEL_LOCI: the
/// records of each locus are listed by hand, not by the code under test.
fn panel_pins(tbi_sha: &str) -> String {
    let l: Vec<&str> = PANEL.split_inclusive('\n').collect();
    let mut rows = "panel_index\tchrom\tstart\tend\tlocus\trecords\tsha256\n".to_owned();
    for (locus, records) in PANEL_LOCI.iter().zip([&[2, 3][..], &[3, 4], &[5]]) {
        let body: String = std::iter::once(&1).chain(records).map(|i| l[*i]).collect();
        rows += &format!(
            "{tbi_sha}\t{locus}\t{}\t{}\n",
            records.len(),
            install::keep::sha256_of(body.as_bytes())
        );
    }
    rows
}

/// Every record and the sample names count, locus by locus.
#[test]
fn a_locus_whose_haplotypes_are_not_the_published_ones_is_refused() {
    let d = scratch("locityper-pins");
    let loci = PANEL_LOCI.map(str::to_owned);
    let pins = panel_pins("IDX");
    let check = |text: &str, loci: &[String], idx: &str| {
        let f = d.join("panel.vcf");
        fs::write(&f, text).unwrap();
        tools::check_panel(&f, loci, &pins, idx)
    };
    assert_eq!(check(PANEL, &loci, "IDX"), Ok(vec![]));
    for (what, from, to, says) in [
        (
            "a changed genotype",
            "0|0\t0|1\nchr2",
            "0|0\t1|1\nchr2",
            "B has sha256",
        ),
        (
            "a changed base",
            "chr2\t7\t.\tT\tC",
            "chr2\t7\t.\tT\tG",
            "C has sha256",
        ),
        (
            "a record shared by two loci",
            "\tG\tT\t",
            "\tG\tA\t",
            "A has sha256",
        ),
        ("renamed samples", "HG1\tHG2", "HG2\tHG1", "A has sha256"),
        (
            "a missing record",
            "chr2\t7\t.\tT\tC\t.\t.\t.\tGT\t0|1\t1|1\n",
            "",
            "C has sha256",
        ),
        (
            "an added record",
            "chr2\t7\t",
            "chr2\t6\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|1\nchr2\t7\t",
            "C has sha256",
        ),
        (
            "a record away from the loci",
            "chr2\t7\t",
            "chr2\t900000\t",
            "away from the loci, chr2:900000",
        ),
        (
            "no sample names",
            "#CHROM",
            "##CHROM",
            "no line of sample names",
        ),
        (
            "a cut record",
            "chr2\t7\t.\tT\tC\t.\t.\t.\tGT\t0|1\t1|1",
            "chr2\t7",
            "no VCF record",
        ),
    ] {
        let text = PANEL.replacen(from, to, 1);
        assert_ne!(text, PANEL, "{what}");
        let e = check(&text, &loci, "IDX").unwrap_err();
        assert!(e.contains(says), "{what}: {e}");
    }
    // Another panel's rows, or another locus, pin nothing here; one pinned
    // locus among others is still checked.
    assert_eq!(check(PANEL, &loci, "OTHER").unwrap(), ["A", "B", "C"]);
    let mut own = loci.to_vec();
    own[0] = "chr1\t1000000\t1000101\tA".to_owned();
    assert_eq!(check(PANEL, &own, "IDX").unwrap(), ["A"]);
    assert!(check(&PANEL.replacen("\tT\tC\t", "\tT\tG\t", 1), &own, "IDX").is_err());
}

/// Each shipped locus has a digest for the panel versions.env pins.
#[test]
fn every_shipped_locus_has_a_digest_of_the_pinned_panel() {
    let read = |f: &str| fs::read_to_string(root().join(f)).unwrap();
    let tbi = pin("LOCITYPER_PANEL_TBI_SHA256");
    let row = |l: &str| l.split('\t').take(4).collect::<Vec<_>>().join("\t");
    let want: Vec<String> = tools::kept_loci(&read("assets/locityper_loci.bed"));
    let got: Vec<String> = read(tools::LOCITYPER_PANEL_PINS)
        .lines()
        .filter_map(|l| l.strip_prefix(&format!("{tbi}\t")))
        .map(|l| {
            let sha = l.rsplit('\t').next().unwrap();
            assert!(
                sha.len() == 64 && sha.bytes().all(|b| b.is_ascii_hexdigit()),
                "{l}"
            );
            row(l)
        })
        .collect();
    assert_eq!(want.len(), 5);
    assert_eq!(got, want);
}

/// A checkout whose shipped loci are PANEL_LOCI with their digests, and an
/// install folder with contigs long enough for them.
struct Pinned {
    root: PathBuf,
    side: Side,
    /// The checkout's table of digests.
    pins: PathBuf,
    /// What the server sends.
    sent: PathBuf,
    /// Step 53's folder.
    dir: PathBuf,
}

fn pinned(d: &Path) -> Pinned {
    let sr = standin_root(d, &d.join("fixture"));
    // This checkout's assets, with the made-up loci and their digests.
    fs::remove_file(sr.join("assets")).unwrap();
    fs::create_dir(sr.join("assets")).unwrap();
    for e in fs::read_dir(root().join("assets")).unwrap() {
        let e = e.unwrap();
        if !e.file_name().to_string_lossy().starts_with("locityper_") {
            std::os::unix::fs::symlink(e.path(), sr.join("assets").join(e.file_name())).unwrap();
        }
    }
    let tbi = install::keep::sha256_of(b"fixture panel index\n");
    let pins = sr.join(tools::LOCITYPER_PANEL_PINS);
    fs::write(
        sr.join("assets/locityper_loci.bed"),
        PANEL_LOCI.join("\n") + "\n",
    )
    .unwrap();
    fs::write(&pins, panel_pins(&tbi)).unwrap();
    let side = Side::new(d, "og", false);
    let fai = side
        .g
        .join("reference/GRCh38_no_alt_analysis_set.fasta.fai");
    fs::write(&fai, "chr1\t2000000\t6\t60\t61\nchr2\t2000000\t6\t60\t61\n").unwrap();
    let sent = PathBuf::from(format!("{}.panel", side.engine.display()));
    fs::write(&sent, PANEL).unwrap();
    let dir = side.g.join(format!(
        "reference/locityper-{}",
        pin("LOCITYPER_PANEL_VERSION")
    ));
    Pinned {
        root: sr,
        side,
        pins,
        sent,
        dir,
    }
}

/// A finished database whose panel is gone or empty shows nothing of the
/// haplotypes it was built from: it is built again, not taken on DONE.
#[test]
fn a_locityper_database_without_its_panel_is_built_again() {
    let d = scratch("locityper-no-panel");
    let t = pinned(&d);
    let run = |env: &[(&str, String)]| run_on(&t.root, "--locityper-data", &t.side, env);
    let own = d.join("own.bed");
    fs::write(&own, "chr1\t100\t200\tMINE\n").unwrap();
    for env in [
        vec![],
        vec![("LOCITYPER_LOCI", own.to_string_lossy().into_owned())],
    ] {
        let (got, _) = run(&env);
        assert_eq!(got.0, 0, "{got:?}");
        let (got, c) = run(&env);
        assert!(got.0 == 0 && no_container_ran(&c), "control: {got:?} {c:?}");
        let panel = t.dir.join("panel.vcf.gz");
        for what in ["missing", "empty"] {
            fs::remove_file(&panel).unwrap();
            if what == "empty" {
                fs::write(&panel, "").unwrap();
            }
            let (got, c) = run(&env);
            assert_eq!(got.0, 0, "{what}: {got:?}");
            assert!(got.1.contains("is missing or empty"), "{what}: {}", got.1);
            assert!(
                c.iter().any(|x| x.contains("locityper target")),
                "{what}: the old database was kept: {c:?}"
            );
            assert_eq!(fs::read_to_string(&panel).unwrap(), PANEL, "{what}");
        }
    }
}

/// A shipped locus needs its digest whichever list names it: LOCITYPER_LOCI
/// set to the shipped rows, under another name or spelling, does not turn
/// the check off.
#[test]
fn a_shipped_locus_in_a_list_of_ones_own_still_needs_its_digest() {
    let d = scratch("locityper-shipped-by-env");
    let t = pinned(&d);
    let run = |loci: &str| {
        let own = d.join("own.bed");
        fs::write(&own, loci).unwrap();
        let env = [("LOCITYPER_LOCI", own.to_string_lossy().into_owned())];
        run_on(&t.root, "--locityper-data", &t.side, &env)
    };
    let digests = fs::read_to_string(&t.pins).unwrap();
    // What the server sends around chr2's locus alone.
    let chr2: String = PANEL
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("chr1"))
        .collect();
    for (what, loci) in [
        ("the shipped rows", PANEL_LOCI.join("\n") + "\n"),
        ("another name", "chr2\t0\t50\tMINE\n".to_owned()),
        ("leading zeros", "chr2\t00\t050\tMINE\n".to_owned()),
        (
            "beside one of the user's own",
            "chr1\t100\t200\tOWN\nchr2\t0\t50\tC\n".to_owned(),
        ),
    ] {
        let all = loci.contains("chr1\t1000000");
        fs::write(&t.sent, if all { PANEL } else { &chr2 }).unwrap();
        fs::write(&t.pins, "").unwrap();
        let (got, c) = run(&loci);
        assert_eq!(got.0, 1, "{what}: {got:?}");
        assert!(got.1.contains("has no digest for "), "{what}: {}", got.1);
        assert!(!c.iter().any(|x| x.contains("locityper target")), "{what}");
        assert!(!t.dir.join("DONE").exists(), "{what}");
        // Control: with the digests the same list builds, and other bases do not.
        fs::write(&t.pins, &digests).unwrap();
        let (got, _) = run(&loci);
        assert_eq!(got.0, 0, "{what}: {got:?}");
        fs::remove_file(t.dir.join("DONE")).unwrap();
    }
    fs::remove_dir_all(t.side.g.join("downloads")).unwrap();
    fs::write(&t.sent, chr2.replacen("\tT\tC\t", "\tT\tG\t", 1)).unwrap();
    let (got, _) = run("chr2\t00\t050\tMINE\n");
    assert_eq!(got.0, 1, "{got:?}");
    assert!(got.1.contains("MINE has sha256 "), "{}", got.1);
}

/// Another install replaces the saved panel, and the checksums beside it,
/// while this one runs: the database is still built from what was checked.
#[test]
fn a_saved_panel_replaced_after_its_check_is_not_built_from() {
    /// Writes TAMPERED over the saved copy once it was called good.
    struct Swap {
        said: Vec<u8>,
        saved: PathBuf,
        tampered: String,
        done: bool,
    }
    impl std::io::Write for Swap {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            self.said.extend_from_slice(b);
            if !self.done && String::from_utf8_lossy(&self.said).contains("not read again") {
                self.done = true;
                fs::write(&self.saved, &self.tampered)?;
                fs::write(
                    format!("{}.sha256", self.saved.display()),
                    format!(
                        "{}\n{}\n",
                        install::keep::sha256_of(self.tampered.as_bytes()),
                        install::keep::sha256_of(b"panel index\n")
                    ),
                )?;
            }
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let d = scratch("locityper-replaced");
    let t = pinned(&d);
    let (got, _) = run_on(&t.root, "--locityper-data", &t.side, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    fs::remove_file(t.dir.join("DONE")).unwrap();
    let mut out = Swap {
        said: Vec::new(),
        saved: walk_for(&t.side.g, "panel-", ".vcf.gz"),
        tampered: PANEL.replacen("\tT\tC\t", "\tT\tG\t", 1),
        done: false,
    };
    let mut err = Vec::new();
    let script = t
        .root
        .join("scripts/setup.sh")
        .to_string_lossy()
        .into_owned();
    let run = Run::new(
        &t.root,
        Vars::from_map(t.side.env(&[])),
        &script,
        &t.side.g.to_string_lossy(),
        true,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new exited {c}"));
    let code = install::tools::run("locityper-data", &run, &mut out, &mut err).unwrap();
    assert!(out.done, "{}", String::from_utf8_lossy(&out.said));
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
    assert!(t.dir.join("DONE").exists());
    assert_eq!(
        fs::read_to_string(t.dir.join("panel.vcf.gz")).unwrap(),
        PANEL,
        "the database was built from records nobody checked"
    );
}

/// A locus with no published digest is named on every run: when the panel is
/// read, when the saved copy is used, and when the database is there.
#[test]
fn a_locus_without_a_digest_is_named_on_every_run() {
    let d = scratch("locityper-unpinned");
    let t = pinned(&d);
    let own = d.join("own.bed");
    // A end moved by one base: the regions read stay the same.
    let loci = PANEL_LOCI.join("\n").replace("1000100\tA", "1000101\tA") + "\n";
    fs::write(&own, loci).unwrap();
    let note = "[NOTE] No published sha256 for A: ";
    let env = [("LOCITYPER_LOCI", own.to_string_lossy().into_owned())];
    let (got, _) = run_on(&t.root, "--locityper-data", &t.side, &[]);
    assert!(got.0 == 0 && !got.1.contains("[NOTE]"), "control: {got:?}");
    for (what, says) in [
        ("the saved copy", "not read again"),
        ("the database", "already built"),
    ] {
        let (got, _) = run_on(&t.root, "--locityper-data", &t.side, &env);
        assert!(got.0 == 0 && got.1.contains(says), "{what}: {got:?}");
        assert_eq!(got.1.matches(note).count(), 1, "{what}: {}", got.1);
    }
    fs::remove_file(t.dir.join("DONE")).unwrap();
    fs::remove_dir_all(t.side.g.join("downloads")).unwrap();
    let (got, c) = run_on(&t.root, "--locityper-data", &t.side, &env);
    assert!(c.iter().any(|x| x.contains("tabix -h")), "{c:?}");
    assert_eq!(got.1.matches(note).count(), 1, "{}", got.1);
}

/// The install itself: a tampered locus builds nothing and leaves nothing
/// behind, the published one builds, and a saved copy or a finished database
/// that no longer holds the published haplotypes is not reused.
#[test]
fn a_tampered_locityper_panel_builds_no_database() {
    let d = scratch("locityper-tampered");
    let Pinned {
        root: sr,
        side: og,
        pins,
        sent,
        dir,
    } = pinned(&d);
    let tampered = PANEL.replacen("\tT\tC\t", "\tT\tG\t", 1);
    let read_again = |c: &[String]| c.iter().any(|x| x.contains("tabix -h"));

    // Red: the server sends another base at locus C.
    fs::write(&sent, &tampered).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert_eq!(got.0, 1, "{got:?}");
    assert!(
        got.1.contains("not the published ones (C has sha256 "),
        "{}",
        got.1
    );
    assert!(!c.iter().any(|x| x.contains("locityper target")), "{c:?}");
    for f in ["DONE", "db", "panel.vcf.gz", "panel.vcf.gz.tbi"] {
        assert!(!dir.join(f).exists(), "{f} was left");
    }
    assert!(
        !tree_of(&og).iter().any(|l| l.contains("panel-")),
        "a copy was saved: {:?}",
        tree_of(&og)
    );

    // Green: the published haplotypes.
    fs::write(&sent, PANEL).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        read_again(&c) && !got.1.contains("[NOTE] No published sha256"),
        "{got:?}"
    );
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert!(got.0 == 0 && no_container_ran(&c), "{got:?} {c:?}");

    // A saved copy with other bases, whose own checksums fit it.
    let saved = walk_for(&og.g, "panel-", ".vcf.gz");
    let sums = |vcf: &str| {
        format!(
            "{}\n{}\n",
            install::keep::sha256_of(vcf.as_bytes()),
            install::keep::sha256_of(b"panel index\n")
        )
    };
    let beside = PathBuf::from(format!("{}.sha256", saved.display()));
    assert_eq!(fs::read_to_string(&beside).unwrap(), sums(PANEL));
    fs::write(&saved, &tampered).unwrap();
    fs::write(&beside, sums(&tampered)).unwrap();
    fs::remove_file(dir.join("DONE")).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1.contains("does not hold the published haplotypes"),
        "{}",
        got.1
    );
    assert!(read_again(&c), "{c:?}");
    assert_eq!(
        fs::read_to_string(&saved).unwrap(),
        PANEL,
        "the copy was not replaced"
    );

    // A saved index that is not the one saved: the copy is not used either.
    fs::write(format!("{}.tbi", saved.display()), "another index\n").unwrap();
    fs::remove_file(dir.join("DONE")).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert!(got.0 == 0 && read_again(&c), "{got:?} {c:?}");

    // A finished database made of other haplotypes is built again.
    fs::write(dir.join("panel.vcf.gz"), &tampered).unwrap();
    let (got, c) = run_on(&sr, "--locityper-data", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(got.1.contains("building it again"), "{}", got.1);
    assert!(c.iter().any(|x| x.contains("locityper target")), "{c:?}");
    assert_eq!(fs::read_to_string(dir.join("panel.vcf.gz")).unwrap(), PANEL);

    // The shipped list never builds without its digests; a list of the
    // user's own does, and says which locus has none.
    fs::write(&pins, "").unwrap();
    fs::remove_file(dir.join("DONE")).unwrap();
    let (got, _) = run_on(&sr, "--locityper-data", &og, &[]);
    assert_eq!(got.0, 1, "{got:?}");
    assert!(got.1.contains("has no digest for A B C"), "{}", got.1);
    assert!(!dir.join("DONE").exists());
    let own = d.join("own.bed");
    fs::write(&own, "chr1\t1000000\t1000101\tMINE\n").unwrap();
    let extra = [("LOCITYPER_LOCI", own.to_string_lossy().into_owned())];
    let (got, _) = run_on(&sr, "--locityper-data", &og, &extra);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1.contains("[NOTE] No published sha256 for MINE:"),
        "{}",
        got.1
    );
}

/// A panel copy OwnGenome 1.0.1 saved, whose record is the sha256 of the
/// panel alone, is used with the network off when the panel matches the
/// record and the published haplotypes. Its index, of which nothing is
/// recorded, is made again. Any other copy is refused, and the message says
/// that step 53 cannot use the earlier database.
#[test]
fn a_panel_saved_by_an_earlier_release_needs_no_network() {
    let d = scratch("locityper-old-record");
    let t = pinned(&d);
    let run = || run_on(&t.root, "--locityper-data", &t.side, &[]);
    let sha = |s: &str| install::keep::sha256_of(s.as_bytes());
    let calls = |c: &[String], what: &str| c.iter().filter(|x| x.contains(what)).count();
    let remote_tbi = d.join("fixture/panel.vcf.gz.tbi");
    let offline = PathBuf::from(format!("{}.offline", t.side.engine.display()));
    let earlier = "Step 53 cannot use the earlier database in G/reference/locityper-";

    // No network and no earlier database: nothing to say about one.
    fs::write(&offline, "").unwrap();
    let (got, _) = run();
    assert_eq!(got.0, 1, "{got:?}");
    assert!(got.1.contains("Could not read the panel over https"));
    assert!(!got.1.contains(earlier), "{}", got.1);
    fs::remove_file(&offline).unwrap();
    let (got, _) = run();
    assert_eq!(got.0, 0, "{got:?}");

    let saved = walk_for(&t.side.g, "panel-", ".vcf.gz");
    let saved_tbi = PathBuf::from(format!("{}.tbi", saved.display()));
    let record = PathBuf::from(format!("{}.sha256", saved.display()));
    let new_record = format!("{}\n{}\n", sha(PANEL), sha("panel index\n"));
    let tampered = PANEL.replacen("\tT\tC\t", "\tT\tG\t", 1);
    // What needs a rebuild with neither the panel nor its index to be had.
    let cut_off = || {
        fs::write(&offline, "").unwrap();
        fs::remove_file(&remote_tbi).unwrap();
        for f in ["DONE", "panel.remote.tbi"] {
            let _ = fs::remove_file(t.dir.join(f));
        }
    };
    let online = || {
        fs::remove_file(&offline).unwrap();
        fs::write(&remote_tbi, "fixture panel index\n").unwrap();
    };

    // The earlier record, beside an index that is not the panel's or is gone.
    for index in [Some("another index\n"), None] {
        fs::write(&record, sha(PANEL) + "\n").unwrap();
        match index {
            Some(text) => fs::write(&saved_tbi, text).unwrap(),
            None => fs::remove_file(&saved_tbi).unwrap(),
        }
        cut_off();
        let (got, c) = run();
        assert_eq!(got.0, 0, "{index:?}: {got:?}");
        assert!(got.1.contains("not read again"), "{index:?}: {}", got.1);
        assert_eq!(calls(&c, "tabix -h"), 0, "{index:?}: {c:?}");
        assert_eq!(calls(&c, "tabix -f -p vcf"), 1, "{index:?}: {c:?}");
        assert!(
            c.iter()
                .filter(|x| x.contains("tabix"))
                .all(|x| x.contains("--network none")),
            "{index:?}: {c:?}"
        );
        for f in [t.dir.join("panel.vcf.gz.tbi"), saved_tbi.clone()] {
            assert_eq!(fs::read_to_string(&f).unwrap(), "panel index\n");
        }
        assert_eq!(fs::read_to_string(&record).unwrap(), new_record);
        // With the new record the index is not made a second time.
        fs::remove_file(t.dir.join("DONE")).unwrap();
        let (got, c) = run();
        assert!(got.0 == 0 && calls(&c, "tabix") == 0, "{got:?} {c:?}");
        online();
    }

    // Refused: a panel that is not the one of its record, and one that is
    // but holds other haplotypes than the published ones.
    for (what, of, says) in [
        ("another panel", PANEL, "does not match its record"),
        (
            "other haplotypes",
            tampered.as_str(),
            "does not hold the published haplotypes",
        ),
    ] {
        fs::write(&saved, &tampered).unwrap();
        fs::write(&record, sha(of) + "\n").unwrap();
        cut_off();
        // First without the server's index, then with it but no records.
        for warning in [
            "Could not download the panel's index",
            "Could not read the panel over https",
        ] {
            let (got, c) = run();
            assert_eq!(got.0, 1, "{what}: {got:?}");
            for text in [says, warning, earlier] {
                assert!(got.1.contains(text), "{what}, no {text:?}: {}", got.1);
            }
            assert_eq!(calls(&c, "tabix -f -p vcf \"$1\""), 0, "{what}: {c:?}");
            assert_eq!(calls(&c, "locityper target"), 0, "{what}: {c:?}");
            assert!(!t.dir.join("DONE").exists(), "{what}");
            fs::write(&remote_tbi, "fixture panel index\n").unwrap();
        }
        online();
        let (got, _) = run();
        assert_eq!(got.0, 0, "{what}: {got:?}");
        assert_eq!(fs::read_to_string(&record).unwrap(), new_record, "{what}");
    }
}

/// The record of a panel copy an earlier release saved is replaced whole: a
/// new record that cannot be written leaves the earlier one, and the next
/// run, with the network off, makes the index and the record again.
#[test]
fn a_new_panel_record_that_cannot_be_written_leaves_the_earlier_one() {
    let d = scratch("locityper-record-write");
    let t = pinned(&d);
    let run = || run_on(&t.root, "--locityper-data", &t.side, &[]);
    let (got, _) = run();
    assert_eq!(got.0, 0, "{got:?}");
    let saved = walk_for(&t.side.g, "panel-", ".vcf.gz");
    let record = PathBuf::from(format!("{}.sha256", saved.display()));
    let part = PathBuf::from(format!("{}.part", record.display()));
    let new_record = fs::read_to_string(&record).unwrap();
    let earlier = install::keep::sha256_of(PANEL.as_bytes()) + "\n";
    fs::write(&record, &earlier).unwrap();
    // The earlier record under a second name: a write in place shows there.
    let linked = d.join("linked-record");
    fs::hard_link(&record, &linked).unwrap();
    fs::write(format!("{}.offline", t.side.engine.display()), "").unwrap();

    // A folder where the new record is written first: the write fails.
    fs::create_dir(&part).unwrap();
    fs::remove_file(t.dir.join("DONE")).unwrap();
    let (got, _) = run();
    assert_eq!(got.0, 0, "{got:?}");
    assert!(got.1.contains("Could not keep the new index"), "{}", got.1);
    assert_eq!(fs::read_to_string(&record).unwrap(), earlier);
    assert!(!part.exists());

    fs::remove_file(t.dir.join("DONE")).unwrap();
    let (got, c) = run();
    assert_eq!(got.0, 0, "{got:?}");
    assert!(got.1.contains("not read again"), "{}", got.1);
    assert!(c.iter().any(|x| x.contains("tabix -f -p vcf")), "{c:?}");
    assert_eq!(fs::read_to_string(&record).unwrap(), new_record);
    assert_eq!(fs::read_to_string(&linked).unwrap(), earlier);
    assert!(!part.exists());
}

/// The one file under DIR whose name starts with HEAD and ends with TAIL.
fn walk_for(dir: &Path, head: &str, tail: &str) -> PathBuf {
    let (mut todo, mut hits) = (vec![dir.to_path_buf()], Vec::new());
    while let Some(d) = todo.pop() {
        for e in fs::read_dir(d).unwrap() {
            let path = e.unwrap().path();
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            if path.is_dir() {
                todo.push(path);
            } else if name.starts_with(head) && name.ends_with(tail) {
                hits.push(path);
            }
        }
    }
    assert_eq!(hits.len(), 1, "{hits:?}");
    hits.remove(0)
}

/// The database folder is writable and its parent is not: the build still
/// runs, since its lock lives inside the folder.
#[test]
fn a_locityper_database_builds_when_only_its_folder_is_writable() {
    let d = scratch("locityper-ro-parent");
    let fixture = d.join("fixture");
    let sr = standin_root(&d, &fixture);
    let loci = d.join("loci.bed");
    fs::write(&loci, "chr1\t0\t2\tL1\n").unwrap();
    let extra = [("LOCITYPER_LOCI", loci.to_string_lossy().into_owned())];
    let og = Side::new(&d, "og", false);
    let dir = og.g.join(format!(
        "reference/locityper-{}",
        pin("LOCITYPER_PANEL_VERSION")
    ));
    fs::create_dir_all(&dir).unwrap();
    let parent = dir.parent().unwrap().to_path_buf();
    let mode = fs::metadata(&parent).unwrap().permissions().mode();
    fs::set_permissions(&parent, fs::Permissions::from_mode(0o555)).unwrap();
    let (got, _) = run_on(&sr, "--locityper-data", &og, &extra);
    fs::set_permissions(&parent, fs::Permissions::from_mode(mode)).unwrap();
    assert_eq!(got.0, 0, "{got:?}");
    assert!(dir.join("DONE").is_file(), "{got:?}");
}

/// jellyfish that exits 0 and writes no counts: the install stops with
/// mv's own message.
#[test]
fn counts_jellyfish_did_not_write_stop_the_install() {
    let d = scratch("locityper-empty");
    let fixture = d.join("fixture");
    let sr = standin_root(&d, &fixture);
    let loci = d.join("loci.bed");
    fs::write(&loci, "chr1\t0\t2\tL1\n").unwrap();
    let extra = [("LOCITYPER_LOCI", loci.to_string_lossy().into_owned())];
    let og = Side::new(&d, "og", true);
    let (got, _) = run_on(&sr, "--locityper-data", &og, &extra);
    assert_ne!(got.0, 0);
    assert!(
        // The host's mv words it: coreutils `cannot stat 'X'`, BSD `rename X to Y`.
        got.2.starts_with("mv: ") && got.2.contains("/counts.jf.part"),
        "{:?}",
        got.2
    );
}

/// The BWA index through the fake engine: built, the table's five files
/// there, and a rerun that finds it.
#[test]
fn a_bwa_index_is_built_and_found() {
    let d = scratch("bwa");
    let og = Side::new(&d, "og", false);
    let (got, c) = run_on(&root(), "--bwa-index", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(c.iter().any(|x| x.contains(" bwa index -p ")), "{c:?}");
    for f in table_paths("--bwa-index", &og.g) {
        assert!(Path::new(&f).exists(), "{f} is not there after the install");
    }
    let (got, c) = run_on(&root(), "--bwa-index", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(
        got.1.contains("[OK] Classic BWA index already present: "),
        "{}",
        got.1
    );
    assert!(no_container_ran(&c), "{c:?}");
}

/// The new index appears complete only after .sa is published. If an
/// index path is a directory, refuse the rebuild before removing old files.
#[test]
fn the_bwa_index_publishes_sa_last_and_refuses_directory_targets() {
    assert_eq!(tools::BWA_PUBLISH_ORDER.last(), Some(&"sa"));
    let mut sorted = tools::BWA_PUBLISH_ORDER;
    sorted.sort_unstable();
    let mut exts = tools::BWA_INDEX_EXTS;
    exts.sort_unstable();
    assert_eq!(
        sorted, exts,
        "the publish order moves the five files, each once"
    );
    let d = scratch("bwa-order");
    let s = Side::new(&d, "blocked", false);
    let reference = s.g.join("reference/GRCh38_no_alt_analysis_set.fasta");
    let with = |ext: &str| PathBuf::from(format!("{}.{ext}", reference.display()));
    fs::create_dir_all(with("pac")).unwrap();
    fs::write(with("pac").join("keep"), "user data").unwrap();
    fs::write(with("sa"), "original sa").unwrap();
    let (got, calls) = run_on(&root(), "--bwa-index", &s, &[]);
    assert_eq!(got.0, 1, "{got:?}");
    assert!(got.2.contains(".pac is a directory"), "{got:?}");
    assert!(no_container_ran(&calls), "{calls:?}");
    for ext in ["amb", "ann", "bwt"] {
        assert!(
            !with(ext).exists(),
            "{ext} was published despite a blocked path"
        );
    }
    assert_eq!(fs::read(with("sa")).unwrap(), b"original sa");
    assert_eq!(fs::read(with("pac").join("keep")).unwrap(), b"user data");
}

/// Cyrius through the fake engine's pip: installed, INSTALLED where the
/// table says, and a rerun that finds it.
#[test]
fn cyrius_is_installed_and_found() {
    let d = scratch("cyrius");
    let og = Side::new(&d, "og", false);
    let (got, c) = run_on(&root(), "--cyrius", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(c.iter().any(|x| x.contains(" pip install ")), "{c:?}");
    let paths = table_paths("--cyrius", &og.g);
    assert_eq!(
        paths,
        [format!(
            "{}/tools/cyrius-{}/INSTALLED",
            og.g.display(),
            pin("CYRIUS_VERSION")
        )]
    );
    for f in paths {
        assert!(Path::new(&f).exists(), "{f} is not there after the install");
    }
    let (got, c) = run_on(&root(), "--cyrius", &og, &[]);
    assert_eq!(got.0, 0, "{got:?}");
    assert!(got.1.contains(") already installed: "), "{}", got.1);
    assert!(no_container_ran(&c), "{c:?}");
}

// --- paths ---------------------------------------------------------------------------

#[test]
fn the_masked_reference_lies_beside_its_source() {
    let url = "https://example.invalid/x/GCA_exclusions.bed";
    assert_eq!(
        tools::masked_paths("/g/reference/GRCh38_no_alt_analysis_set.fasta", url),
        (
            "/g/reference/GRCh38_no_alt_analysis_set_maskedGRC.fasta".to_owned(),
            "/g/reference/GRCh38_no_alt_analysis_set_maskedGRC.dict".to_owned(),
            "/g/reference/GCA_exclusions.bed".to_owned(),
        )
    );
    // `${src%.*}` cuts at the last '.', even one in a folder name.
    assert_eq!(
        tools::masked_paths("/g/ref.d/chr21", url).0,
        "/g/ref_maskedGRC.fasta"
    );
}

// --- what the table says the built installers install -------------------------------

/// The installed paths components.rs gives FLAG, under /g with the
/// default reference.
fn table_paths(flag: &str, g: &Path) -> Vec<String> {
    let gs = g.to_string_lossy().into_owned();
    let ctx = og_setup::fetch::Ctx::new(
        &root(),
        Box::new(move |k| (k == "GENOME_DIR").then(|| gs.clone())),
    )
    .unwrap();
    let reference = g.join("reference/GRCh38_no_alt_analysis_set.fasta");
    og_setup::components::by_flag(flag)
        .unwrap()
        .installed_paths(&ctx, g, &reference)
        .unwrap()
        .into_iter()
        .map(|p| p.to_string_lossy().into_owned())
        .collect()
}

/// No download writes what these installers install (tests/core.rs leaves
/// them out for that), so the table's paths are tied here to the files
/// each installer writes: the names its own code builds, or the files a
/// whole run left.
#[test]
fn the_built_installers_name_the_files_they_write() {
    let g = Path::new("/g");
    let reference = "/g/reference/GRCh38_no_alt_analysis_set.fasta";
    // --masked-reference: the masked FASTA, its .fai and its .dict.
    let (dest, dict, _) = tools::masked_paths(reference, &pin("GRC_EXCLUSIONS_URL"));
    assert_eq!(
        table_paths("--masked-reference", g),
        [dest.clone(), format!("{dest}.fai"), dict]
    );
    // --megane-kmers: the .mk where megane_kmers_path puts it, and its .mi.
    let mk = tools::megane_kmers_path(reference, None, "/g");
    let mi = format!("{}.mi", mk.strip_suffix(".mk").unwrap());
    assert_eq!(table_paths("--megane-kmers", g), [mk, mi]);
    // --bwa-index: the five files an index needs to count as there.
    let bwa: Vec<String> = tools::BWA_INDEX_EXTS
        .iter()
        .map(|e| format!("{reference}.{e}"))
        .collect();
    assert_eq!(table_paths("--bwa-index", g), bwa);
    // --pypgx-data: the bundle a run at the pinned tag leaves.
    let d = scratch("pypgx-table");
    let ((code, _, err), g) = pypgx(&d, &pin("PYPGX_BUNDLE_COMMIT"), &|_| {});
    assert_eq!(code, 0, "{err}");
    for f in table_paths("--pypgx-data", &g) {
        assert!(Path::new(&f).exists(), "{f} is not there after the install");
    }
}
