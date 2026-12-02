//! og's panel installers (install/panels.rs) against the bash they replace
//! in scripts/setup.sh: every stamp and DONE file built from the same inputs
//! as setup.sh's own line builds it, every host stage (awk, sort, cut) on
//! the same input as setup.sh's command, the container programs and URLs
//! as setup.sh spells them, and plink2's memory on both branches. Each
//! compare has a planted control: one character changed in setup.sh's line
//! must make it differ, so a compare that cannot fail is caught.
//!
//! The bash side runs from this checkout's setup.sh and common.sh; these
//! tests go once setup.sh is a wrapper.

use og_setup::install::panels as p;
use og_setup::install::{self, Run, Vars};
use std::collections::BTreeMap;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-setup-panels-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

fn setup_text() -> String {
    fs::read_to_string(root().join("scripts/setup.sh")).unwrap()
}

/// The line of setup.sh that starts with START (indentation aside), with
/// the lines a trailing backslash continues; every line that starts so
/// must be the same.
fn line(start: &str) -> String {
    let t = setup_text();
    let lines: Vec<&str> = t.lines().collect();
    let mut found: Vec<String> = Vec::new();
    for (i, l) in lines.iter().enumerate() {
        if !l.trim_start().starts_with(start) {
            continue;
        }
        let mut s = l.trim_start().to_owned();
        let mut j = i;
        while s.ends_with('\\') {
            j += 1;
            s.push('\n');
            s.push_str(lines[j]);
        }
        found.push(s);
    }
    assert!(!found.is_empty(), "setup.sh has no line starting {start:?}");
    assert!(
        found.iter().all(|f| *f == found[0]),
        "setup.sh's lines starting {start:?} differ: {found:?}"
    );
    found.swap_remove(0)
}

/// The text of setup.sh between the first START and the END after it
/// (START included, END not).
fn between(start: &str, end: &str) -> String {
    let t = setup_text();
    let a = t
        .find(start)
        .unwrap_or_else(|| panic!("setup.sh lacks {start:?}"));
    let b = a + t[a..]
        .find(end)
        .unwrap_or_else(|| panic!("setup.sh lacks {end:?} after {start:?}"));
    t[a..b].to_owned()
}

/// The function NAME of FILE, from `NAME() {` to the `}` that closes it.
fn func_in(file: &str, name: &str) -> String {
    let t = fs::read_to_string(root().join(file)).unwrap();
    let head = format!("\n{name}() {{\n");
    let a = t
        .find(&head)
        .unwrap_or_else(|| panic!("{file} has no {name}"))
        + 1;
    let b = a + t[a..].find("\n}\n").unwrap() + 3;
    t[a..b].to_owned()
}

fn func(name: &str) -> String {
    func_in("scripts/setup.sh", name)
}

/// The awks to compare with: awk, and gawk and mawk where installed.
fn awks() -> Vec<String> {
    let mut v = vec!["awk".to_owned()];
    for a in ["gawk", "mawk"] {
        if Command::new("sh")
            .args(["-c", &format!("command -v {a}")])
            .stdout(Stdio::null())
            .status()
            .is_ok_and(|s| s.success())
        {
            v.push(a.to_owned());
        }
    }
    v
}

/// bash -c SCRIPT _ ARGS... after `set -euo pipefail` and common.sh, with
/// awk the AWK given: its stdout and exit code.
fn bash_rc(script: &str, awk: &str, args: &[&str]) -> (String, i32) {
    let full = format!(
        "set -euo pipefail\n. {}/scripts/lib/common.sh\nawk() {{ command {awk} \"$@\"; }}\n{script}",
        root().display()
    );
    let o = Command::new("bash")
        .arg("-c")
        .arg(full)
        .arg("_")
        .args(args)
        .stdin(Stdio::null())
        .output()
        .unwrap();
    (
        String::from_utf8_lossy(&o.stdout).into_owned(),
        o.status.code().unwrap_or(255),
    )
}

fn bash(script: &str, args: &[&str]) -> String {
    let (out, rc) = bash_rc(script, "awk", args);
    assert_eq!(rc, 0, "bash failed on:\n{script}");
    out
}

/// SCRIPT gives WANT, and with FROM changed to TO in it (FROM must be in
/// it) it gives something else: the planted control.
fn same_and_red(script: &str, from: &str, to: &str, args: &[&str], want: &str) {
    assert_eq!(
        bash(script, args),
        want,
        "og and setup.sh differ:\n{script}"
    );
    assert!(
        script.contains(from),
        "the planted change {from:?} is not in:\n{script}"
    );
    let planted = script.replacen(from, to, 1);
    assert_ne!(
        bash(&planted, args),
        want,
        "control: setup.sh's line with {from:?} changed to {to:?} still gives og's value"
    );
}

fn write(f: &Path, bytes: &[u8]) {
    fs::create_dir_all(f.parent().unwrap()).unwrap();
    fs::write(f, bytes).unwrap();
}

fn s(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

// --- Stamps and DONE files -----------------------------------------------------------

#[test]
fn fine_panel_stamp_is_setup_sh_s() {
    let d = scratch("pstamp");
    write(&d.join("panel/keep.txt"), b"HG00096\nHG00097\n");
    let keep = install::sha256(&d.join("panel/keep.txt"));
    let l = line("pstamp=\"pins=");
    let script = format!(
        "dir=$1 rstamp=$2 thin=$3 ANCESTRY_FINE_PANEL_SHA256=$4 BCFTOOLS_HTTPS_IMAGE=$5\n{l}\nprintf %s \"$pstamp\""
    );
    for rstamp in ["", "0f3c"] {
        let args = [
            s(&d),
            rstamp.to_owned(),
            "200bp".into(),
            "ab12".into(),
            "img:1".into(),
        ];
        let a: Vec<&str> = args.iter().map(String::as_str).collect();
        let want = p::fine_panel_stamp("ab12", rstamp, "200bp", &keep, "img:1");
        same_and_red(&script, " thin=${thin}", " thim=${thin}", &a, &want);
    }
}

#[test]
fn fine_model_stamp_is_setup_sh_s() {
    let d = scratch("mstamp");
    write(&d.join("panel/sites.tsv"), b"chr22\t100\tA\tC\n");
    write(&d.join("samples.tsv"), b"sample\tpopulation\n");
    let want = p::fine_model_stamp(
        &install::sha256(&d.join("panel/sites.tsv")),
        &install::sha256(&d.join("samples.tsv")),
    );
    let l = line("mstamp=\"panel=");
    let script = format!("dir=$1\n{l}\nprintf %s \"$mstamp\"");
    same_and_red(&script, "freqs=og-1", "freqs=og-2", &[&s(&d)], &want);
}

#[test]
fn fine_maps_stamp_is_setup_sh_s() {
    let l = line("local gstamp=\"map=");
    let script = format!(
        "f() {{ local chroms=$1\n{l}\nprintf %s \"$gstamp\"; }}\nANCESTRY_FINE_MAP_SHA256=$2 f \"$1\""
    );
    for chroms in ["chr21 chr22 ", "chr1 ", ""] {
        let want = p::fine_maps_stamp("9a9a", chroms);
        same_and_red(
            &script,
            "chroms=${chroms% }",
            "chromz=${chroms% }",
            &[chroms, "9a9a"],
            &want,
        );
    }
    // og's own: the full list, as a whole panel names it.
    assert_eq!(
        p::fine_maps_stamp("x", &p::all_chroms(true)),
        format!(
            "map=x chroms={}",
            (1..=22)
                .map(|c| format!("chr{c}"))
                .collect::<Vec<_>>()
                .join(" ")
        )
    );
}

#[test]
fn mocha_stamp_is_setup_sh_s() {
    let l = line("stamp=\"manifest=");
    let script = format!(
        "MOCHA_PANEL_MANIFEST_SHA256=$1 rstamp=$2 MOCHA_IMAGE=$3\n{l}\nprintf %s \"$stamp\""
    );
    for rstamp in ["all", "77ee"] {
        let want = p::mocha_stamp("m1", rstamp, "mocha:2");
        same_and_red(&script, "cnp=1", "cnp=2", &["m1", rstamp, "mocha:2"], &want);
    }
}

#[test]
fn archaic_stamps_are_setup_sh_s() {
    let l = line("stamp=\"data=");
    let legacy = line("local legacy=");
    let script = format!(
        "f() {{ ARCHAIC_DATA_VERSION=$1 rstamp=$2 BCFTOOLS_IMAGE=$3 PICARD_IMAGE=$4\n\
         ARCHAIC_STRICT_MASK_SHA256=s1 ARCHAIC_SEGDUPS_SHA256=s2\n\
         ARCHAIC_FILTERBED_SHA256_ALTAI='1:a 2:b' ARCHAIC_FILTERBED_SHA256_VINDIJA='1:c' ARCHAIC_FILTERBED_SHA256_DENISOVA='1:d'\n\
         {l}\n{legacy}\nprintf '%s\\n%s' \"$stamp\" \"$legacy\"; }}\n{}\n{}\nf \"$@\"",
        line("ARCHAIC_TABLE_FORMAT="),
        line("ARCHAIC_TABLE_PYTHON_SHA256=")
    );
    let masks = p::archaic_masks(["s1", "s2", "1:a 2:b", "1:c", "1:d"]);
    for rstamp in ["all", "c0ffee"] {
        let stamp = p::archaic_stamp(
            "v2",
            rstamp,
            "bcf:1",
            "pic:3",
            &masks,
            p::ARCHAIC_TABLE_FORMAT,
        );
        let want = format!("{stamp}\n{}", p::archaic_legacy(&stamp));
        let args = ["v2", rstamp, "bcf:1", "pic:3"];
        same_and_red(&script, "masks=", "maskz=", &args, &want);
        same_and_red(&script, "picard=", "picarb=", &args, &want);
        // The masks' digest is of the five pins one per line, newline last.
        same_and_red(
            &script,
            "%s\\n%s\\n%s\\n%s\\n%s\\n",
            "%s\\n%s\\n%s\\n%s\\n%s",
            &args,
            &want,
        );
        // The legacy stamp keeps everything before code= and names the Python's sha256.
        same_and_red(&script, "% code=*}", "%code=*}", &args, &want);
    }
    assert!(line("ARCHAIC_TABLE_FORMAT=").ends_with(&format!("={}", p::ARCHAIC_TABLE_FORMAT)));
    assert!(
        line("ARCHAIC_TABLE_PYTHON_SHA256=")
            .ends_with(&format!("={}", p::ARCHAIC_TABLE_PYTHON_SHA256))
    );
}

#[test]
fn ancient_done_and_parameter_files_are_setup_sh_s() {
    let d = scratch("ancient");
    write(&d.join("sites_grch38.tsv"), b"chrom\tpos\n1\t2\n1\t3\n");
    let l = line("printf 'release\\t%s\\nsites_grch38\\t%s\\nbuilt\\t%s\\n'");
    let l = l.replace("> \"${part}/DONE\"", "");
    let script = format!("date() {{ echo 2026-11-28; }}\npart=$1 AADR_VERSION=v66.p1\n{l}");
    let want = p::ancient_done("v66.p1", 3, "2026-11-28");
    same_and_red(
        &script,
        "sites_grch38\\t",
        "sites_grch37\\t",
        &[&s(&d)],
        &want,
    );
    assert_eq!(
        want,
        "release\tv66.p1\nsites_grch38\t2\nbuilt\t2026-11-28\n"
    );

    let par = func("ancient_smartpca_par");
    let script = format!("{par}\nTHREADS=$6 ancient_smartpca_par \"$@\"");
    for t in ["8", "3"] {
        let args = [
            "/r/aadr.geno",
            "/r/aadr.snp",
            "/p/panel.ind",
            "/p/poplist.txt",
            "/p/panel",
            t,
        ];
        let want = p::smartpca_par(args[0], args[1], args[2], args[3], args[4], t);
        same_and_red(&script, "numoutevec: 10", "numoutevec: 11", &args, &want);
    }
    let conv = line("printf '%s\\n' \"genotypename: ${R}/aadr.geno\"")
        .replace("> \"${part}/convertf.par\"", "");
    let script = format!("R=$1 P=$2\n{conv}");
    let want = p::convertf_par("/genome/x/raw", "/genome/x/.part");
    same_and_red(
        &script,
        "EIGENSTRAT",
        "EIGENSTRAX",
        &["/genome/x/raw", "/genome/x/.part"],
        &want,
    );
}

#[test]
fn utc_day_is_date_s() {
    for secs in [
        0u64,
        951_782_400,
        951_868_799,
        1_764_288_000,
        4_102_444_800,
        1_709_251_199,
    ] {
        let d = Command::new("date")
            .args(["-u", "-d", &format!("@{secs}"), "+%Y-%m-%d"])
            .output()
            .ok()
            .filter(|o| o.status.success())
            .or_else(|| {
                Command::new("date")
                    .args(["-u", "-r", &secs.to_string(), "+%Y-%m-%d"])
                    .output()
                    .ok()
            })
            .unwrap();
        assert_eq!(
            p::utc_day(secs),
            String::from_utf8_lossy(&d.stdout).trim(),
            "{secs}"
        );
    }
}

// --- plink2's memory, both branches --------------------------------------------------

/// setup.sh's memory block, reading MEMINFO in place of /proc/meminfo and a
/// sysctl that prints MEMSIZE (or fails when it is empty).
fn mem_script() -> String {
    let block = between(
        "  if [ -r /proc/meminfo ]; then\n    mem_mb=",
        "  [ -n \"$prefix\" ]",
    );
    format!(
        "sysctl() {{ [ -n \"$MEMSIZE\" ] || return 1; printf '%s\\n' \"$MEMSIZE\"; }}\nMEMINFO=$1 MEMSIZE=$2\n{}\nprintf %s \"$mem_mb\"",
        block.replace("/proc/meminfo", "\"$MEMINFO\"")
    )
}

#[test]
fn plink_memory_is_setup_sh_s_on_linux_and_macos() {
    let d = scratch("mem");
    let script = mem_script();
    assert!(script.contains("-le 8000"), "{script}");
    // Linux: /proc/meminfo.
    for (total, rest) in [
        ("16384000", ""),
        ("8000000", ""),
        ("10923000", ""),
        ("10924000", ""),
        ("2048", ""),
        ("8000000", "MemTotal:       4000000 kB\n"),
    ] {
        let t =
            format!("MemFree:         123 kB\nMemTotal:       {total} kB\n{rest}SwapTotal: 0 kB\n");
        let f = d.join("meminfo snapshot");
        write(&f, t.as_bytes());
        for awk in awks() {
            let (got, rc) = bash_rc(&script, &awk, &[&s(&f), ""]);
            assert_eq!(rc, 0);
            assert_eq!(
                got,
                p::plink_mem_mb(Some(&t), None),
                "{awk}, MemTotal {total}"
            );
        }
    }
    let none = d.join("no-meminfo");
    write(&none, b"MemFree: 1 kB\n");
    assert_eq!(
        bash(&script, &[&s(&none), ""]),
        p::plink_mem_mb(Some("MemFree: 1 kB\n"), None)
    );
    // macOS: no /proc/meminfo, hw.memsize, or 16 GiB when sysctl does not answer.
    let absent = s(&d.join("absent"));
    for memsize in ["8589934592", "17179869184", "11184811000", "4294967296", ""] {
        let want = p::plink_mem_mb(None, (!memsize.is_empty()).then_some(memsize));
        assert_eq!(
            bash(&script, &[&absent, memsize]),
            want,
            "hw.memsize {memsize:?}"
        );
    }
    assert_eq!(p::plink_mem_mb(None, Some("8589934592")), "6144");
    assert_eq!(
        p::plink_mem_mb(Some("MemTotal: 8000000 kB\n"), None),
        "5859"
    );
    // The control: three fifths in place of three quarters on each branch.
    let planted = script
        .replace("* 3 / 4 / 1024", "* 3 / 5 / 1024")
        .replace("* 3 / 4 / 1048576", "* 3 / 5 / 1048576");
    assert_ne!(planted, script);
    let f = d.join("meminfo");
    write(&f, b"MemTotal: 8000000 kB\n");
    assert_ne!(
        bash(&planted, &[&s(&f), ""]),
        p::plink_mem_mb(Some("MemTotal: 8000000 kB\n"), None)
    );
    assert_ne!(bash(&planted, &[&absent, "8589934592"]), "6144");
}

// --- Host stages ---------------------------------------------------------------------

/// setup.sh's awk and sort of the panel's .pvar files into its site list.
fn sites_script() -> String {
    let cmd = between(
        "awk -F'\\t' -v OFS='\\t' '\n          /^##/",
        "> \"${sites}.part\"",
    );
    format!("tmp=$1\n{cmd}")
}

#[test]
fn ancestry_sites_are_setup_sh_s() {
    let d = scratch("sites");
    let pvars = [
        "##fileformat=PVARv1.0\n##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tINFO\n\
         chr1\t300\trs1\tA\tC\t.\nchr1\t20\trs2\tG\tT\t.\nchr1\t100\trs3\tA\tC,G\t.\n\
         chr1\t100\trs4\tAT\tA\t.\nchr1\t100\trs5\ta\tc\t.\nchr1\t100\trs6\tC\tA\t.\n\
         chr1\t100\trs7\tC\tG\t.\nchr1\t100\trs8\tN\tA\t.\nchr10\t5\trs9\tA\tG\t.\n",
        "#CHROM\tPOS\tID\tREF\tALT\n2\t7\trs10\tT\tC\n2\t7\trs10\tT\tC\n10\t5\trs9\tA\tG\nchr2\t1000000\t.\tG\tA\n2\t99\t.\tA\tT",
        "##x\n#CHROM\tID\tPOS\tALT\tREF\n22\tr\t50\tA\tG\nchr22\tr\t9\tC\tT\n",
    ];
    let mut texts = Vec::new();
    for (i, t) in pvars.iter().enumerate() {
        write(&d.join(format!("common_{}.pvar", i + 1)), t.as_bytes());
        texts.push((*t).to_owned());
    }
    let want = String::from_utf8(p::ancestry_sites(&texts)).unwrap();
    assert!(
        want.starts_with("chr1\t20\tG\tT\nchr1\t100\tC\tA\n"),
        "{want}"
    );
    assert_eq!(want.matches("chr2\t7\tT\tC\n").count(), 1, "{want}");
    let script = sites_script();
    for awk in awks() {
        let (got, rc) = bash_rc(&script, &awk, &[&s(&d)]);
        assert_eq!(rc, 0, "{awk}");
        assert_eq!(got, want, "{awk}");
    }
    // The control: without -u the repeated site stays twice.
    let planted = script.replacen("sort -u", "sort", 1);
    assert_ne!(planted, script);
    assert_ne!(bash(&planted, &[&s(&d)]), want);
}

/// setup.sh's exclusion list of chrC (segmental duplications and indel
/// neighbourhoods), before gzip.
fn exclude_script() -> String {
    let cmd = between(
        "{ awk -v c=\"$c\" 'BEGIN {OFS = \"\\t\"} $2 == \"chr\" c",
        "| gzip -c > \"${dir}/exclude/chr${c}.bed.gz\"",
    );
    format!("dir=$1 wk=$2 c=$3\n{cmd}")
}

#[test]
fn archaic_exclusion_list_is_setup_sh_s() {
    let d = scratch("exclude");
    let seg = "585\tchr21\t9000\t9500\tx\n585\tchr21\t300\t800\tx\n585\tchr21_gl\t1\t2\tx\n\
               585\tchr22\t10\t20\tx\n585\tchr21\t300\t700\tx\n9\tchr21\t50\t60\n";
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut gz, seg.as_bytes()).unwrap();
    write(&d.join("segdups_hg19.txt.gz"), &gz.finish().unwrap());
    let indels = "3\tAT\tA\n1000\tA\tATTT,AT\n290\tACGTA\tA\n5000\tA\t\n100\tG\tGA,GAA,GAAAA\n";
    write(&d.join("wk/indels.tsv"), indels.as_bytes());
    let script = exclude_script();
    for c in ["21", "22"] {
        let want = String::from_utf8(p::archaic_exclude(seg, indels, c)).unwrap();
        for awk in awks() {
            let (got, rc) = bash_rc(&script, &awk, &[&s(&d), &s(&d.join("wk")), c]);
            assert_eq!(rc, 0, "{awk}");
            assert_eq!(got, want, "{awk} chr{c}");
        }
    }
    let want = String::from_utf8(p::archaic_exclude(seg, indels, "21")).unwrap();
    assert!(want.starts_with("21\t0\t10\n21\t50\t60\n"), "{want}");
    // The controls: 4 bp in place of 5 past the allele, and no numeric sort.
    for (from, to) in [
        ("$1 + 5 + n", "$1 + 4 + n"),
        ("-k2,2n -k3,3n", "-k2,2 -k3,3"),
    ] {
        let planted = script.replacen(from, to, 1);
        assert_ne!(planted, script, "{from}");
        assert_ne!(
            bash(&planted, &[&s(&d), &s(&d.join("wk")), "21"]),
            want,
            "{from}"
        );
    }
}

#[test]
fn region_chromosomes_are_setup_sh_s() {
    let d = scratch("regions");
    let bed = "chr22\t1\t2\nchr20 5 6\nchr21\t1\t2\nchr22\t9\t10\nchrX\t1\t2\nchr1_KI270706v1_random\t1\t2\n\
               chr23\t1\t2\nchr02\t1\t2\n  chr9\t1\t2\nchr3\r\n22\t1\t2\n1\t3\t4\n10\t1\t1\n01\t1\t1\n\n";
    write(&d.join("regions.bed"), bed.as_bytes());
    let fine = format!(
        "dir=$1\n{}\nprintf %s \"$chroms\"",
        line("chroms=$(awk '$1 ~ /^chr([")
    );
    let arch = format!(
        "dir=$1\n{}\nprintf %s \"$chroms\"",
        line("chroms=$(awk '$1 ~ /^([")
    );
    for awk in awks() {
        assert_eq!(
            bash_rc(&fine, &awk, &[&s(&d)]).0,
            p::regions_chroms(bed, true),
            "{awk}"
        );
        assert_eq!(
            bash_rc(&arch, &awk, &[&s(&d)]).0,
            p::regions_chroms(bed, false),
            "{awk}"
        );
    }
    assert_eq!(p::regions_chroms(bed, true), "chr9 chr20 chr21 chr22 ");
    assert_eq!(p::regions_chroms(bed, false), "1 10 22 ");
    // The control: sorted as text, chr9 comes last.
    assert_ne!(
        bash(&fine.replacen("sort -un", "sort -u", 1), &[&s(&d)]),
        p::regions_chroms(bed, true)
    );
    // With no regions: every autosome, as setup.sh's seq lists them.
    let all = bash(
        "for c in $(seq 1 22); do chroms+=\"chr${c} \"; done\nprintf %s \"$chroms\"",
        &[],
    );
    assert_eq!(all, p::all_chroms(true));
    assert_eq!(
        bash(
            &format!("{}\nprintf %s \"$chroms\"", line("chroms=$(seq 1 22 | tr")),
            &[]
        ),
        p::all_chroms(false)
    );
}

#[test]
fn sample_tables_are_setup_sh_s() {
    let d = scratch("samples");
    let t = "sample\tpopulation\tcontinent\tregion\treference\tpaint\n\
             A\tp1\tEUR\tr1\t1\t1\nB\tp1\tEUR\tr1\t0\t1\nC\tp2\tAFR\tr2\t1.0\t0\n\
             D\tp2\tAFR\tr2\t 1\t01\nE\tp3\tEAS\tr3\tx\t1\n\nF\tp3\n G\tp\tc\tr\t+1\t1e0\n";
    write(&d.join("samples.tsv"), t.as_bytes());
    let keep = line("awk -F'\\t' 'NR > 1 {print $1}' \"${dir}/samples.tsv\"")
        .replace("> \"${dir}/panel/keep.txt\"", "");
    let refs =
        line("awk -F'\\t' 'NR > 1 && $5 == 1 {print $1}'").replace("> \"${tmp}/ref.txt\"", "");
    let paint = line("awk -F'\\t' -v OFS='\\t' 'NR > 1 && $6 == 1 {print $1, $3}'")
        .replace("> \"${tmp}/paint_map.tsv\"", "");
    for awk in awks() {
        let run = |l: &str| bash_rc(&format!("dir=$1\n{l}"), &awk, &[&s(&d)]).0;
        assert_eq!(run(&keep), p::tsv_select(t, None, &[1]), "{awk} keep");
        assert_eq!(
            run(&refs),
            p::tsv_select(t, Some((5, "1")), &[1]),
            "{awk} ref.txt"
        );
        assert_eq!(
            run(&paint),
            p::tsv_select(t, Some((6, "1")), &[1, 3]),
            "{awk} paint_map"
        );
    }
    assert_eq!(p::tsv_select(t, Some((5, "1")), &[1]), "A\nC\nD\n G\n");
}

#[test]
fn small_host_reads_are_setup_sh_s() {
    let d = scratch("reads");
    // MoChA's manifest: the md5 of a file by its name.
    let m = "a.vcf.gz 111\na.vcf.gz.tbi 222\nb.vcf.gz\t333\n  a.vcf.gz   444 x\n";
    write(&d.join("manifest.txt"), m.as_bytes());
    let l = format!(
        "dir=$1 f=$2 e=$3\n{}\nprintf %s \"$md5\"",
        line("md5=$(awk -v n=")
    );
    for awk in awks() {
        for (f, e) in [
            ("a.vcf.gz", ""),
            ("a.vcf.gz", ".tbi"),
            ("b.vcf.gz", ""),
            ("c", ""),
        ] {
            let got = bash_rc(&l, &awk, &[&s(&d), f, e]).0;
            assert_eq!(got, p::field2_of(m, &format!("{f}{e}")), "{awk} {f}{e}");
        }
    }
    // The archaic regions and strict mask of one chromosome.
    let bed = "21\t1\t2\n22\t5\t6\n21.0\t7\t8\n 21 9 10\nchr21\t1\t2\n021\tx\n";
    write(&d.join("regions.bed"), bed.as_bytes());
    let strict = "chr21\t1\t9\nchr2\t1\t2\nchr21 4 5\nchr211\t1\t1\n";
    write(&d.join("strict_GRCh38.bed"), strict.as_bytes());
    let r = format!(
        "dir=$1 wk=$1/wk c=$2 regions=x\nmkdir -p \"$wk\"\n{}\ncat \"${{wk}}/regions.bed\"",
        line("if [ -n \"$regions\" ]; then awk -v c=")
    );
    let st = format!(
        "dir=$1 wk=$1/wk c=$2\nmkdir -p \"$wk\"\n{}\ncat \"${{wk}}/strict.bed\"",
        line("awk -v c=\"chr${c}\" '$1 == c'")
    );
    for awk in awks() {
        assert_eq!(
            bash_rc(&r, &awk, &[&s(&d), "21"]).0,
            p::lines_where_first(bed, "21"),
            "{awk}"
        );
        assert_eq!(
            bash_rc(&st, &awk, &[&s(&d), "21"]).0,
            p::lines_where_first(strict, "chr21"),
            "{awk}"
        );
    }
    assert_eq!(
        p::lines_where_first(bed, "21"),
        "21\t1\t2\n21.0\t7\t8\n 21 9 10\n021\tx\n"
    );
    // cut -f1,2, and awk's line count.
    let pos = b"chr1\t1\tA\tC\nchr2\t2\nchr3\nchr4\t4\tG";
    write(&d.join("sites"), pos);
    assert_eq!(
        bash("cut -f1,2 \"$1\"", &[&s(&d.join("sites"))]).as_bytes(),
        p::cut_12(pos)
    );
    for body in [&b""[..], b"a\n", b"a\nb", b"\n\n"] {
        write(&d.join("n"), body);
        let got = bash("awk 'END {print NR + 0}' \"$1\"", &[&s(&d.join("n"))]);
        assert_eq!(got.trim(), p::awk_nr(body).to_string());
    }
    assert!(setup_text().contains("| awk 'END {print NR + 0}')"));
    assert!(setup_text().contains("| awk 'END {print NR - 1}')"));
}

#[test]
fn fine_pin_line_is_setup_sh_s() {
    let a = between("| tr -d '\\r' \\\n        | awk -v c=", ") && break");
    let script = format!("c=$1\nprintf '%s' \"$2\" | {}", &a[2..]);
    let heads = [
        "HTTP/2 200\r\nx-goog-hash: md5=abc\r\nx-goog-hash: crc32c=Zz9w==\r\ncontent-length: 1234\r\n\r\n",
        "HTTP/1.1 200 OK\nX-Goog-Hash: crc32c=AAAA\nContent-Length: 5\nContent-Length: 6\n",
        "HTTP/2 200\ncontent-length: 5\n",
        "HTTP/2 200\nx-goog-hash: crc32c=AAAA\n",
        "",
    ];
    for awk in awks() {
        for h in heads {
            let (got, rc) = bash_rc(&script, &awk, &["7", h]);
            match p::fine_pin_line("chr7", &h.replace('\r', "")) {
                Some(l) => assert_eq!((got, rc), (format!("{l}\n"), 0), "{awk} {h:?}"),
                None => assert_eq!(rc, 1, "{awk} {h:?}"),
            }
        }
    }
    let incomplete =
        "HTTP/1.1 103 Early Hints\nx-goog-hash: crc32c=AAAA\n\nHTTP/2 200\ncontent-length: 5\n";
    for awk in awks() {
        assert_eq!(bash_rc(&script, &awk, &["7", incomplete]).1, 1);
    }
    assert_eq!(p::fine_pin_line("chr7", incomplete), None);
    assert_eq!(
        p::fine_pin_line("chr7", &heads[0].replace('\r', "")).unwrap(),
        "chr7\tZz9w==\t1234"
    );
}

#[test]
fn filterbed_pin_and_dictionary_are_setup_sh_s() {
    let f = func("archaic_filterbed_sha");
    let script =
        format!("{f}\nARCHAIC_FILTERBED_SHA256_ALTAI=$1\narchaic_filterbed_sha Altai \"$2\"");
    let list = "1:aa 2:bb\n21:cc:dd 22:ee";
    for c in ["1", "2", "21", "22"] {
        assert_eq!(
            bash(&script, &[list, c]),
            p::filterbed_sha(list, c).unwrap(),
            "{c}"
        );
    }
    assert_eq!(bash_rc(&script, "awk", &[list, "3"]).1, 1);
    assert_eq!(p::filterbed_sha(list, "3"), None);
    let common = fs::read_to_string(root().join("scripts/lib/common.sh")).unwrap();
    let a = common.find("  REF_DICT=\"${REF_FASTA%.gz}\"").unwrap();
    let b = a + common[a..].find("\n  REF_FASTA_C=").unwrap();
    let dict = format!("REF_FASTA=$1\n{}\nprintf %s \"$REF_DICT\"", &common[a..b]);
    for fasta in [
        "/g/ref/GRCh38.fasta",
        "/g/ref/x.fa.gz",
        "/g/r.d/noext",
        "/g/a.b.c",
        "/g/ref/x.gz",
    ] {
        assert_eq!(bash(&dict, &[fasta]), p::ref_dict(fasta), "{fasta}");
    }
}

#[test]
fn consumer_table_digest_is_common_sh_s() {
    let d = scratch("digest");
    let mut a = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut a, b"#rsid\tchrom\npart one\n").unwrap();
    let mut b = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    std::io::Write::write_all(&mut b, b"part two\n").unwrap();
    let mut both = a.finish().unwrap();
    both.extend(b.finish().unwrap());
    write(&d.join("t.tsv.gz"), &both);
    let got = bash("consumer_sites_digest \"$1\"", &[&s(&d.join("t.tsv.gz"))]);
    assert_eq!(got.trim(), p::gunzip_sha256(&d.join("t.tsv.gz")));
    assert_eq!(
        got.trim(),
        p::sha256_of(b"#rsid\tchrom\npart one\npart two\n")
    );
}

// --- What og runs, as setup.sh spells it --------------------------------------------

#[test]
fn container_programs_are_setup_sh_s() {
    let t = setup_text();
    for prog in p::SHELL_PROGRAMS {
        assert!(!prog.is_empty());
        assert!(
            t.contains(&format!("'{prog}'")),
            "setup.sh does not run:\n{prog}"
        );
        // The control: one character more is not in setup.sh.
        assert!(!t.contains(&format!("'{prog} '")), "control for:\n{prog}");
    }
}

#[test]
fn urls_are_setup_sh_s() {
    let t = setup_text();
    for (k, v) in [
        ("HG19_TO_HG38_CHAIN_URL", p::HG19_TO_HG38_CHAIN_URL),
        ("ANCESTRY_FINE_META_URL", p::ANCESTRY_FINE_META_URL),
        ("ANCESTRY_FINE_MAP_URL", p::ANCESTRY_FINE_MAP_URL),
        (
            "ANCESTRY_FINE_MAP_MIRROR_URL",
            p::ANCESTRY_FINE_MAP_MIRROR_URL,
        ),
        ("ARCHAIC_URL", p::ARCHAIC_URL),
        ("ARCHAIC_FILTERBED_URL", p::ARCHAIC_FILTERBED_URL),
        ("ARCHAIC_1KG_SITES_URL", p::ARCHAIC_1KG_SITES_URL),
        ("ARCHAIC_STRICT_MASK_URL", p::ARCHAIC_STRICT_MASK_URL),
        ("ARCHAIC_SEGDUPS_URL", p::ARCHAIC_SEGDUPS_URL),
        ("ARCHAIC_CHAIN_URL", p::ARCHAIC_CHAIN_URL),
    ] {
        assert!(
            t.contains(&format!("\n{k}={v}\n")),
            "setup.sh's {k} is not {v}"
        );
        assert!(!t.contains(&format!("\n{k}={v}x\n")));
    }
}

#[test]
fn archaic_liftover_memory_is_setup_sh_s() {
    let f = func("install_archaic");
    for arg in [
        p::ARCHAIC_LIFTOVER_XMX,
        p::ARCHAIC_LIFTOVER_MAX_RECORDS_IN_RAM,
    ] {
        assert!(f.contains(arg), "install_archaic does not pass {arg}");
        assert!(
            !f.contains(&format!("{arg}x")),
            "control for {arg} did not fail"
        );
    }
    assert!(!f.contains("-Xmx8g"), "install_archaic still passes -Xmx8g");
}

/// The sha256 of each setup.sh function panels.rs was written from. A
/// change to one of them (a fix that lands in setup.sh) must be ported to
/// panels.rs, which runs these installers now: this test names the one
/// that changed. Update its sha256 here once panels.rs does the same.
const PORTED_FROM: [(&str, &str); 11] = [
    (
        "install_ancestry_panel",
        "cbc98df8c3934d12dcbf6c9317d1b68d4fed87e10c2eeb4e382b98f423272ffb",
    ),
    (
        "ancestry_fine_pins",
        "de89ab26917816cadd41f2accaad0d2c326794f3639b0e8a93a93a22795c7994",
    ),
    (
        "install_fine_maps",
        "e4bc33c682ad05314b1bcb97ae7af53a10bd11d304596afe92e2408352ced06a",
    ),
    (
        "install_ancestry_fine_panel",
        "435d5aa45cab41c948431eb2db2780f6adf5315920669336cb15cb66d8ce67c6",
    ),
    (
        "install_mocha_data",
        "d3cdc0db9bd6874ae95b88cc081ca804955330b7cd0943b4645799a2e0b9856f",
    ),
    (
        "install_ancient_panel",
        "7031b0821db8ce6b5429067ec52f86bd0645549d61ae15bd8231c8f1a6189d5d",
    ),
    (
        "ancient_smartpca_par",
        "2b5999442ba324c597751377958dad33eecf57c95d27dc0cee32996a950c71d0",
    ),
    (
        "archaic_filterbed_sha",
        "8e8c68ee9ea27dfb309141503b8899f835c25635c51563d92311b9f8e1f955f4",
    ),
    (
        "install_archaic",
        "7fd17dcc0aa7e3571a54a6bbbfa60a3f1f488bd20d6ac7d49c853011c478c0e4",
    ),
    (
        "install_consumer_sites",
        "025be273a0047fd480c0dbaf3522d5273338b74c5d51ea98e73673fab5e9df5c",
    ),
    (
        "consumer_sites_pin_check",
        "491a5358780a1a224598e32619cf4999b459edf20bdc0335c0ccd5462898bf46",
    ),
];

#[test]
fn setup_sh_s_panel_functions_are_the_ones_ported() {
    let mut changed = Vec::new();
    for (name, want) in PORTED_FROM {
        let got = p::sha256_of(func(name).as_bytes());
        if got != want {
            changed.push(format!("{name} {got}"));
        }
    }
    assert!(
        changed.is_empty(),
        "scripts/setup.sh changed these functions since rust/crates/og-setup/src/install/panels.rs \
         was written from them; og runs them now, so port the change there and then update \
         PORTED_FROM (name and new sha256): {changed:#?}"
    );
    // The control: one character more in a function is another sha256.
    let f = func("install_archaic");
    assert_ne!(p::sha256_of(format!("{f} ").as_bytes()), PORTED_FROM[8].1);
}

#[test]
fn every_panel_flag_is_ported_and_a_row() {
    for k in p::PORTED.iter().map(|x| x.key) {
        assert!(install::ported(k), "{k}");
        assert!(og_setup::components::by_key(k).is_some(), "{k}");
        assert!(install::OPT_IN.contains(&k), "{k}");
    }
    assert_eq!(p::PORTED.len(), 6);
}

/// The installed paths of each installer here that builds what it
/// installs (a `made` row of [`p::PORTED`]), as its row of the component
/// table names them, and the test of this file that builds each one from
/// the setup.sh line that writes it. A row that names another path, or a
/// test that is gone, fails here.
const MADE: [(&str, &[(&str, &str)]); 5] = [
    (
        "ancestry-fine-panel",
        &[
            (
                "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/panel/DONE",
                "fine_panel_stamp_is_setup_sh_s",
            ),
            (
                "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/model/DONE",
                "fine_model_stamp_is_setup_sh_s",
            ),
        ],
    ),
    (
        "mocha-data",
        &[(
            "reference/mocha-${MOCHA_PANEL_VERSION}/DONE",
            "mocha_stamp_is_setup_sh_s",
        )],
    ),
    (
        "ancient-panel",
        &[(
            "reference/ancient/aadr_${AADR_VERSION}/DONE",
            "ancient_done_and_parameter_files_are_setup_sh_s",
        )],
    ),
    (
        "archaic",
        &[(
            "reference/archaic/${ARCHAIC_DATA_VERSION}/DONE",
            "archaic_stamps_are_setup_sh_s",
        )],
    ),
    // The table's rows are og consumer build-sites' own; the installer
    // keeps it only when its digest is the pin, which this test compares.
    (
        "consumer-sites",
        &[(
            "reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz",
            "consumer_table_digest_is_common_sh_s",
        )],
    ),
];

#[test]
fn each_made_panel_row_installs_what_a_test_here_builds() {
    let this =
        fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/panels.rs")).unwrap();
    let made: Vec<&str> = p::PORTED
        .iter()
        .filter(|x| matches!(x.paths, install::Paths::Made { .. }))
        .map(|x| x.key)
        .collect();
    assert_eq!(made, MADE.map(|m| m.0), "the made rows of p::PORTED");
    for (key, paths) in MADE {
        let row = og_setup::components::by_key(key).unwrap();
        let want: Vec<&str> = paths.iter().map(|x| x.0).collect();
        assert_eq!(row.installed, want.as_slice(), "{key}'s installed paths");
        for (_, test) in paths {
            assert!(
                this.contains(&format!("#[test]\nfn {test}() {{")),
                "{key}: no test {test} here"
            );
        }
    }
}

// --- install_fine_maps, with a stand-in og ------------------------------------------

/// A checkout with this one's versions.env and data-sources table, a
/// rust/og.sh that exits with OG_SH_RC, and an og that notes its call and
/// writes each map it is asked for (or fails with OG_RC).
fn fake_checkout(name: &str, og_sh_rc: i32) -> (PathBuf, PathBuf) {
    let d = scratch(name);
    let r = d.join("checkout");
    fs::create_dir_all(r.join("rust")).unwrap();
    fs::create_dir_all(r.join("assets")).unwrap();
    fs::copy(root().join("versions.env"), r.join("versions.env")).unwrap();
    fs::copy(
        root().join("assets/data-sources.tsv"),
        r.join("assets/data-sources.tsv"),
    )
    .unwrap();
    let og_sh = r.join("rust/og.sh");
    write(&og_sh, format!("#!/bin/sh\nexit {og_sh_rc}\n").as_bytes());
    fs::set_permissions(&og_sh, fs::Permissions::from_mode(0o755)).unwrap();
    let og = d.join("og");
    write(
        &og,
        br#"#!/bin/bash
printf '%s\n' "$*" >> "$(dirname "$0")/og.calls"
[ "${1:-} ${2:-}" = "setup genetic-map" ] || exit 9
shift 2
zip= out=
while [ $# -gt 0 ]; do case $1 in --zip) zip=$2; shift 2 ;; --out) out=$2; shift 2 ;; *) break ;; esac; done
[ -s "$zip" ] || exit 3
for c in "$@"; do printf 'map of %s\n' "$c" > "${out}/${c}.map"; done
"#,
    );
    fs::set_permissions(&og, fs::Permissions::from_mode(0o755)).unwrap();
    (r, d)
}

fn run_in(checkout: &Path, og: &Path, genome: &Path) -> Run {
    let mut v = BTreeMap::new();
    v.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    let mut r = Run::new(
        checkout,
        Vars::from_map(v),
        "scripts/setup.sh",
        &s(genome),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r.og = og.to_path_buf();
    r
}

fn calls(d: &Path) -> String {
    fs::read_to_string(d.join("og.calls")).unwrap_or_default()
}

#[test]
fn fine_maps_are_rewritten_unless_done_names_them() {
    let (checkout, d) = fake_checkout("maps", 0);
    let g = d.join("genome");
    let dir = g.join("reference/ancestry_fine/x");
    let maps = dir.join("maps");
    write(&maps.join("plink.GRCh38.map.zip"), b"zip");
    let r = run_in(&checkout, &d.join("og"), &g);
    let pin = r.version("ANCESTRY_FINE_MAP_SHA256");
    let chroms = "chr21 chr22 ";
    let go = || {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let rc = p::fine_maps(&r, &dir, chroms, &mut out, &mut err);
        (rc, String::from_utf8(out).unwrap())
    };
    // 1. An install from before og: chr21 whole, chr22 cut short, no DONE.
    write(&maps.join("chr21.map"), b"map of chr21\n");
    write(&maps.join("chr22.map"), b"ma");
    assert_eq!(go().0, Ok(()));
    assert_eq!(
        fs::read_to_string(maps.join("chr22.map")).unwrap(),
        "map of chr22\n"
    );
    assert_eq!(
        cat(&maps.join("DONE")),
        format!("map={pin} chroms=chr21 chr22\n")
    );
    assert_eq!(calls(&d).lines().count(), 1);
    assert!(calls(&d).contains(&format!(
        "--zip {} --out {} chr21 chr22",
        s(&maps.join("plink.GRCh38.map.zip")),
        s(&maps)
    )));
    // 2. With DONE in place og runs no more, and a byte planted stays.
    fs::write(maps.join("chr21.map"), b"map of chr21\nx").unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 1);
    assert!(
        fs::read_to_string(maps.join("chr21.map"))
            .unwrap()
            .ends_with('x')
    );
    // 3. A DONE of other chromosomes counts as none.
    fs::write(maps.join("DONE"), format!("map={pin} chroms=chr21\n")).unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 2);
    assert_eq!(
        fs::read_to_string(maps.join("chr21.map")).unwrap(),
        "map of chr21\n"
    );
    // 3b. A map removed under a matching DONE is written again.
    fs::remove_file(maps.join("chr22.map")).unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 3);
    // 4. An older install's .rfmix.map stays and does not make it run again.
    write(&maps.join("chr21.rfmix.map"), b"old\n");
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 3);
    assert_eq!(cat(&maps.join("chr21.rfmix.map")), "old\n");
    // og failing: the warning, no DONE.
    fs::remove_file(maps.join("DONE")).unwrap();
    fs::remove_file(maps.join("plink.GRCh38.map.zip")).unwrap();
    let (rc, out) = go();
    assert_eq!(rc, Err(1));
    assert!(
        out.ends_with("[WARN] Could not unpack the genetic map\n"),
        "{out}"
    );
    assert!(!maps.join("DONE").exists());
}

#[test]
fn fine_maps_without_og_warn_as_need_og_does() {
    let (checkout, d) = fake_checkout("maps-no-og", 1);
    let g = d.join("genome");
    let dir = g.join("reference/ancestry_fine/x");
    write(&dir.join("maps/DONE"), b"stale\n");
    let r = run_in(&checkout, &d.join("og"), &g);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(p::fine_maps(&r, &dir, "chr22 ", &mut out, &mut err), Err(1));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "[WARN] Could not build og, which unpacks the genetic map: run scripts/setup.sh --og and look at its error.\n"
    );
    assert!(
        !dir.join("maps/DONE").exists(),
        "the stale DONE goes first, as in setup.sh"
    );
    assert_eq!(calls(&d), "");
}

fn cat(f: &Path) -> String {
    fs::read_to_string(f).unwrap_or_default()
}

// --- cp ---------------------------------------------------------------------------

/// og's `cp SRC DEST` gives DEST the mode the host's cp gives it under this
/// process's umask: a new DEST has SRC's mode less the umask, an existing
/// one keeps its own. The source is 0666 so that a copy of its mode as it
/// is (`fs::copy`, which made ANCESTRY_FINE_REGIONS's regions.bed 0644
/// where bash's was 0600) differs under any umask that clears a bit.
#[test]
fn cp_gives_the_mode_the_host_s_cp_gives() {
    let d = scratch("cp");
    let src = d.join("src.bed");
    write(&src, b"chr22\t0\t10\n");
    fs::set_permissions(&src, fs::Permissions::from_mode(0o666)).unwrap();
    let umask = Command::new("sh").args(["-c", "umask"]).output().unwrap();
    let umask = u32::from_str_radix(String::from_utf8_lossy(&umask.stdout).trim(), 8).unwrap();
    assert_ne!(
        umask & 0o666,
        0,
        "the test needs a umask that clears a bit of 0666"
    );
    let mode = |f: &Path| fs::metadata(f).unwrap().permissions().mode() & 0o7777;
    for existing in [None, Some(0o600)] {
        let (ours, theirs) = (d.join("ours.bed"), d.join("theirs.bed"));
        for f in [&ours, &theirs] {
            let _ = fs::remove_file(f);
            if let Some(m) = existing {
                write(f, b"old content that is longer than the new one\n");
                fs::set_permissions(f, fs::Permissions::from_mode(m)).unwrap();
            }
        }
        p::cp_file(&src, &ours).unwrap();
        assert!(
            Command::new("cp")
                .arg(&src)
                .arg(&theirs)
                .status()
                .unwrap()
                .success()
        );
        assert_eq!(mode(&ours), mode(&theirs), "existing {existing:?}");
        assert_eq!(fs::read(&ours).unwrap(), fs::read(&theirs).unwrap());
        // The check can fail: fs::copy gives the source's mode.
        fs::copy(&src, &ours).unwrap();
        assert_ne!(
            mode(&ours),
            mode(&theirs),
            "existing {existing:?}: the control is not red"
        );
    }
    let _ = fs::remove_dir_all(&d);
}

// --- ancestry_fine_pins, with a stand-in bucket ------------------------------------

/// A local HTTP server in place of gnomAD's bucket: each HEAD of a panel
/// file `chrN` gets a 200 with crc32c `CN==` and size 1000 + N, except the
/// first tries that MISSES names (N, tries, how): `Header` is a 200 without
/// the x-goog-hash line, which the bucket gave chr11 once on a real
/// install, and `Forbidden` a 403, which curl --retry does not retry
/// either. Its URL and the count of HEADs per chromosome.
#[derive(Clone, Copy)]
enum Miss {
    Header,
    Forbidden,
    Unavailable,
}

type Counts = std::sync::Arc<std::sync::Mutex<BTreeMap<u32, u32>>>;

fn bucket(misses: &[(u32, u32, Miss)]) -> (String, Counts) {
    use std::io::{BufRead, BufReader, Write as _};
    let l = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}", l.local_addr().unwrap());
    let counts: Counts = Default::default();
    let (seen, misses) = (counts.clone(), misses.to_vec());
    std::thread::spawn(move || {
        for s in l.incoming() {
            let Ok(mut s) = s else { continue };
            let mut first = String::new();
            let mut r = BufReader::new(s.try_clone().unwrap());
            if r.read_line(&mut first).is_err() {
                continue;
            }
            let mut h = String::new();
            while r.read_line(&mut h).is_ok_and(|n| n > 0) && h != "\r\n" {
                h.clear();
            }
            let c: u32 = first
                .split("_chr")
                .nth(1)
                .and_then(|t| t.split('.').next())
                .and_then(|n| n.parse().ok())
                .unwrap_or(0);
            let n = {
                let mut m = seen.lock().unwrap();
                let e = m.entry(c).or_insert(0);
                *e += 1;
                *e
            };
            let miss = misses
                .iter()
                .find(|(mc, tries, _)| *mc == c && n <= *tries)
                .map(|m| m.2);
            let reply = match miss {
                Some(Miss::Forbidden) => {
                    "HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n".to_owned()
                }
                Some(Miss::Unavailable) => {
                    "HTTP/1.1 503 Service Unavailable\r\nContent-Length: 0\r\n".to_owned()
                }
                Some(Miss::Header) => {
                    format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n", 1000 + c)
                }
                None => format!(
                    "HTTP/1.1 200 OK\r\nx-goog-hash: md5=x\r\nx-goog-hash: crc32c=C{c}==\r\nContent-Length: {}\r\n",
                    1000 + c
                ),
            };
            let _ = s.write_all(format!("{reply}Connection: close\r\n\r\n").as_bytes());
        }
    });
    (url, counts)
}

/// The pins.tsv lines of chromosomes 1 to LAST the stand-in bucket gives.
fn pins_to(last: u32) -> String {
    (1..=last)
        .map(|c| format!("chr{c}\tC{c}==\t{}\n", 1000 + c))
        .collect()
}

/// setup.sh's ancestry_fine_pins against a stand-in bucket at URL, without
/// its pause between tries: its stdout and exit code.
fn bash_pins(url: &str) -> (String, i32) {
    let f = func("ancestry_fine_pins").replace("sleep 5", "sleep 0");
    let script = format!(
        "{f}BUCKET=$1\nsource_of() {{ printf '%s/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf' \"$BUCKET\" \"$3\"; }}\n\
         ancestry_fine_pins"
    );
    bash_rc(&script, "awk", &[url])
}

/// og's fine_pins against a stand-in bucket at URL, without its pause
/// between tries: success, pins.tsv and the error text.
fn og_pins(name: &str, url: &str) -> (bool, String, String) {
    let (checkout, d) = fake_checkout(name, 0);
    let t = checkout.join("assets/data-sources.tsv");
    let gnomad = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2";
    let table = fs::read_to_string(&t).unwrap();
    assert!(table.contains(gnomad));
    fs::write(&t, table.replace(gnomad, url)).unwrap();
    let r = run_in(&checkout, &d.join("og"), &d.join("genome"));
    let pins = d.join("pins.tsv");
    let mut err = Vec::new();
    let ok = p::fine_pins_with(&r, &pins, std::time::Duration::ZERO, &mut err);
    (ok, cat(&pins), String::from_utf8(err).unwrap())
}

/// A HEAD that misses once (no crc32c, or a 403) is asked again, by og and
/// by setup.sh, and the pins are the bucket's.
#[test]
fn fine_pins_ask_again_after_one_miss() {
    let once = [(11, 1, Miss::Header), (3, 1, Miss::Forbidden)];
    let (url, counts) = bucket(&once);
    let (out, rc) = bash_pins(&url);
    assert_eq!((out.as_str(), rc), (pins_to(22).as_str(), 0), "setup.sh");
    let c = counts.lock().unwrap().clone();
    assert_eq!(
        (c[&11], c[&3], c[&12]),
        (2, 2, 1),
        "setup.sh's HEADs per chromosome"
    );
    let (url, counts) = bucket(&once);
    let (ok, pins, err) = og_pins("pins-once", &url);
    assert!(ok, "og: {err}");
    assert_eq!(pins, pins_to(22), "og");
    let c = counts.lock().unwrap().clone();
    assert_eq!(
        (c[&11], c[&3], c[&12]),
        (2, 2, 1),
        "og's HEADs per chromosome"
    );
    // The pause setup.sh takes between two tries is the one this test drops.
    assert!(func("ancestry_fine_pins").contains("sleep 5"));
}

/// A file whose HEAD always misses is asked 3 times, and then the install
/// stops with the error that names it, by og and by setup.sh.
#[test]
fn fine_pins_stop_after_three_misses() {
    let always = [(11, u32::MAX, Miss::Unavailable)];
    let (url, counts) = bucket(&always);
    let (out, rc) = bash_pins(&url);
    assert_eq!((out.as_str(), rc), (pins_to(10).as_str(), 1), "setup.sh");
    let c = counts.lock().unwrap().clone();
    assert_eq!((c[&11], c.get(&12)), (3, None), "setup.sh's HEADs");
    let (url, counts) = bucket(&always);
    let (ok, pins, err) = og_pins("pins-always", &url);
    assert!(!ok);
    assert_eq!(pins, pins_to(10), "og");
    assert_eq!(
        err,
        format!(
            "ERROR: no crc32c or size for the panel's chr11 file \
             ({url}/hgdp1kgp_chr11.filtered.SNV_INDEL.phased.shapeit5.bcf)\n"
        )
    );
    let c = counts.lock().unwrap().clone();
    assert_eq!((c[&11], c.get(&12)), (3, None), "og's HEADs");
}

// --- Round 1 review fixes: red-first regression tests -------------------------------

/// Finding 1: an interrupted fine-panel build can leave chrN.vcf.gz.part.tbi
/// with an mtime equal to or newer than the rewritten chrN.vcf.gz.part. Pinned
/// bcftools 1.25 refuses `bcftools index -t` without `-f` in that case, so the
/// recipe must remove the stale staged index first.
#[test]
fn fine_panel_retry_clears_stale_staged_tbi() {
    let d = scratch("fine-stale-tbi");
    let bin = d.join("bin");
    let panel = d.join("panel");
    fs::create_dir_all(&bin).unwrap();
    fs::create_dir_all(&panel).unwrap();
    let bcftools = bin.join("bcftools");
    write(
        &bcftools,
        br#"#!/bin/bash
set -euo pipefail
sub=${1:-}
shift || true
case "$sub" in
  view)
    if [[ " $* " == *" -q "* ]]; then cat >/dev/null; fi
    printf '##fileformat=VCFv4.2\n'
    ;;

  annotate)
    cat >/dev/null
    printf '##fileformat=VCFv4.2\n'
    ;;
  +prune)
    cat >/dev/null
    out=""
    while [ $# -gt 0 ]; do
      if [ "$1" = "-o" ]; then out=$2; shift 2; else shift; fi
    done
    [ -n "$out" ] || exit 2
    printf 'VCFDATA\n' > "$out"
    ;;
  index)
    force=0
    target=""
    while [ $# -gt 0 ]; do
      case "$1" in
        -f) force=1; shift ;;
        -t|-c) shift ;;
        *) target=$1; shift ;;
      esac
    done
    tbi="${target}.tbi"
    if [ "$force" = 0 ] && [ -e "$tbi" ] && [ ! "$target" -nt "$tbi" ]; then
      echo "[E::vcf_index] the index file exists. Please use '-f' to overwrite." >&2
      exit 1
    fi
    printf 'VALID_TBI\n' > "$tbi"
    ;;
  *)
    exit 9
    ;;
esac
"#,
    );
    fs::set_permissions(&bcftools, fs::Permissions::from_mode(0o755)).unwrap();

    let in_bcf = d.join("chr22.bcf");
    let keep = d.join("keep.txt");
    let out_vcf = panel.join("chr22.vcf.gz");
    let stale_tbi = panel.join("chr22.vcf.gz.part.tbi");
    write(&in_bcf, b"bcf\n");
    write(&keep, b"S1\n");
    write(&stale_tbi, b"STALE_TBI\n");
    let status = Command::new("touch")
        .args(["-t", "209901010000", &s(&stale_tbi)])
        .status()
        .unwrap();
    assert!(status.success(), "touch -t failed");

    let path = format!("{}:{}", s(&bin), std::env::var("PATH").unwrap_or_default());
    let res = Command::new("bash")
        .args([
            "-euo",
            "pipefail",
            "-c",
            p::FINE_PANEL_SH,
            "_",
            &s(&in_bcf),
            &s(&keep),
            &s(&out_vcf),
            "",
            "2kb",
        ])
        .env("PATH", path)
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "FINE_PANEL_SH failed with stale .part.tbi: stderr={}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert_eq!(cat(&out_vcf), "VCFDATA\n");
    assert_eq!(cat(&panel.join("chr22.vcf.gz.tbi")), "VALID_TBI\n");
    assert!(
        !stale_tbi.exists(),
        "stale staged index should not remain after publish"
    );

    // Control: without clearing the stale staged .part.tbi, pinned bcftools 1.25 refuses.
    let without_rm = p::FINE_PANEL_SH.replace("            rm -f \"$3.part.tbi\"\n", "");
    assert_ne!(
        without_rm,
        p::FINE_PANEL_SH,
        "FINE_PANEL_SH must clear $3.part.tbi"
    );
    write(&stale_tbi, b"STALE_TBI\n");
    let status = Command::new("touch")
        .args(["-t", "209901010000", &s(&stale_tbi)])
        .status()
        .unwrap();
    assert!(status.success(), "touch -t failed");
    let ctrl = Command::new("bash")
        .args([
            "-euo",
            "pipefail",
            "-c",
            &without_rm,
            "_",
            &s(&in_bcf),
            &s(&keep),
            &s(&out_vcf),
            "",
            "2kb",
        ])
        .env(
            "PATH",
            format!("{}:{}", s(&bin), std::env::var("PATH").unwrap_or_default()),
        )
        .output()
        .unwrap();
    assert!(
        !ctrl.status.success(),
        "control without rm -f must fail against stale .part.tbi"
    );
    assert!(
        String::from_utf8_lossy(&ctrl.stderr).contains("[E::vcf_index]"),
        "expected bcftools vcf_index error, got: {}",
        String::from_utf8_lossy(&ctrl.stderr)
    );
}

/// Finding 2: archaic setup must not leave a truncated final .tbi on an
/// interrupted index build, and must validate and repair a pre-existing
/// nonempty truncated .tbi on retry.
#[test]
fn archaic_sites_index_recovers_truncated_tbi_and_publishes_atomically() {
    let (checkout, d) = fake_checkout("archaic-tbi", 0);
    let g = d.join("genome");
    let v = {
        let ver = fs::read_to_string(checkout.join("versions.env")).unwrap();
        ver.lines()
            .find_map(|l| l.strip_prefix("ARCHAIC_DATA_VERSION="))
            .unwrap()
            .trim_matches('"')
            .to_owned()
    };
    let dir = g.join(format!("reference/archaic/{v}"));
    let adl = g.join(format!("downloads/archaic-{v}"));
    fs::create_dir_all(&dir).unwrap();
    fs::create_dir_all(&adl).unwrap();
    fs::create_dir_all(g.join("reference/liftover")).unwrap();
    let fasta = g.join("reference/GRCh38_no_alt_analysis_set.fna");
    write(&fasta, b">chr22\nACGT\n");
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.fna.fai"),
        b"chr22\t4\t7\t4\t5\n",
    );
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.dict"),
        b"@HD\tVN:1.6\n",
    );

    fs::create_dir_all(dir.join("md5")).unwrap();
    for gname in ["Altai", "Vindija33.19", "Denisova"] {
        write(&dir.join(format!("md5/{gname}.txt")), b"md5list\n");
    }
    let chain = dir.join("hg19ToHg38.over.chain.gz");
    let strict = dir.join("strict_GRCh38.bed");
    let segdups = dir.join("segdups_hg19.txt.gz");
    let sites = adl.join("1kg_sites.vcf.gz");
    write(&chain, b"chain\n");
    write(&strict, b"chr22\t0\t10\n");
    write(&segdups, b"seg\n");
    write(&sites, b"SITES_VCF\n");

    let md5_out = Command::new("bash")
        .args([
            "-c",
            "if command -v md5sum >/dev/null 2>&1; then md5sum \"$1\" | cut -d' ' -f1; else md5 -q \"$1\"; fi",
            "_",
            &s(&sites),
        ])
        .output()
        .unwrap();
    assert!(md5_out.status.success());
    let sites_md5 = String::from_utf8(md5_out.stdout).unwrap().trim().to_owned();

    let mut ver = String::new();
    for l in fs::read_to_string(checkout.join("versions.env"))
        .unwrap()
        .lines()
    {
        if l.starts_with("ARCHAIC_1KG_SITES_MD5=")
            || l.starts_with("ARCHAIC_CHAIN_SHA256=")
            || l.starts_with("ARCHAIC_STRICT_MASK_SHA256=")
            || l.starts_with("ARCHAIC_SEGDUPS_SHA256=")
            || l.starts_with("ARCHAIC_ALTAI_MD5SUMS_SHA256=")
            || l.starts_with("ARCHAIC_VINDIJA_MD5SUMS_SHA256=")
            || l.starts_with("ARCHAIC_DENISOVA_MD5SUMS_SHA256=")
        {
            continue;
        }
        ver.push_str(l);
        ver.push('\n');
    }
    ver.push_str(&format!("ARCHAIC_1KG_SITES_MD5=\"{sites_md5}\"\n"));
    ver.push_str(&format!(
        "ARCHAIC_CHAIN_SHA256=\"{}\"\n",
        p::sha256_of(b"chain\n")
    ));
    ver.push_str(&format!(
        "ARCHAIC_STRICT_MASK_SHA256=\"{}\"\n",
        p::sha256_of(b"chr22\t0\t10\n")
    ));
    ver.push_str(&format!(
        "ARCHAIC_SEGDUPS_SHA256=\"{}\"\n",
        p::sha256_of(b"seg\n")
    ));
    let md5list_sha = p::sha256_of(b"md5list\n");
    for k in [
        "ARCHAIC_ALTAI_MD5SUMS_SHA256",
        "ARCHAIC_VINDIJA_MD5SUMS_SHA256",
        "ARCHAIC_DENISOVA_MD5SUMS_SHA256",
    ] {
        ver.push_str(&format!("{k}=\"{md5list_sha}\"\n"));
    }
    write(&checkout.join("versions.env"), ver.as_bytes());

    let regions = d.join("regions.bed");
    write(&regions, b"22\t0\t1000\n");

    let bin = d.join("fake-bin");
    fs::create_dir_all(&bin).unwrap();
    let fail_flag = d.join("fail-index");
    let fake_bcftools = bin.join("bcftools");
    write(
        &fake_bcftools,
        format!(
            r#"#!/bin/bash
set -euo pipefail
[ "${{1:-}}" = "index" ] || exit 9
shift
out="" target="" check=0
while [ $# -gt 0 ]; do
  case "$1" in
    -s) check=1; shift ;;
    -o) out=$2; shift 2 ;;
    -t|-f) shift ;;
    *) target=$1; shift ;;
  esac
done
if [ "$check" = 1 ]; then
  [ -f "${{target}}.tbi" ] && [ "$(cat "${{target}}.tbi")" = "VALID_TBI" ]
  exit $?
fi
dest=${{out:-${{target}}.tbi}}
if [ -f "{fail_flag}" ]; then
  printf 'PARTIAL' > "$dest"
  exit 1
fi
printf 'VALID_TBI' > "$dest"
"#,
            fail_flag = s(&fail_flag),
        )
        .as_bytes(),
    );
    fs::set_permissions(&fake_bcftools, fs::Permissions::from_mode(0o755)).unwrap();

    let engine = d.join("docker");
    write(
        &engine,
        format!(
            r#"#!/bin/bash
set -euo pipefail
printf '%s\n' "$*" >> "{calls}"
if [ "${{1:-}}" = "image" ] && [ "${{2:-}}" = "inspect" ]; then exit 0; fi
[ "${{1:-}}" = "run" ] || exit 0
shift
while [ $# -gt 0 ]; do
  case "$1" in
    --rm) shift ;;
    --network|--hostname|--user|-e|-v|--cpus|--memory|-w) shift 2 ;;
    -*) shift ;;
    *) break ;;
  esac
done
img=$1; shift
export PATH="{bin}:$PATH"
map() {{
  case "$1" in
    /genome*) printf '%s%s' "{g}" "${{1#/genome}}" ;;
    *) printf '%s' "$1" ;;
  esac
}}
if [ "${{1:-}}" = "bcftools" ]; then
  args=()
  for a in "$@"; do args+=("$(map "$a")"); done
  exec "${{args[@]}}"
fi
if [ "${{1:-}}" = "bash" ] && [ "${{4:-}}" = "-c" ]; then
  script=$5
  case "$script" in
    *indels.tsv*) exit 77 ;;
    *bcftools\ index*)
      shift 6
      args=()
      for a in "$@"; do args+=("$(map "$a")"); done
      exec bash -euo pipefail -c "$script" _ "${{args[@]}}"
      ;;
  esac
fi
exit 0
"#,
            calls = s(&d.join("docker.calls")),
            bin = s(&bin),
            g = s(&g),
        )
        .as_bytes(),
    );
    fs::set_permissions(&engine, fs::Permissions::from_mode(0o755)).unwrap();

    let make_run = || {
        let mut vars = BTreeMap::new();
        vars.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
        vars.insert("CONTAINER_ENGINE".to_owned(), s(&engine));
        vars.insert("ARCHAIC_REGIONS".to_owned(), s(&regions));
        vars.insert("REF_FASTA".to_owned(), s(&fasta));
        let mut r = Run::new(
            &checkout,
            Vars::from_map(vars),
            "scripts/setup.sh",
            &s(&g),
            true,
            &mut std::io::sink(),
        )
        .unwrap();
        r.og = d.join("og");
        r
    };

    let sites_tbi = adl.join("1kg_sites.vcf.gz.tbi");
    let sites_part = adl.join("1kg_sites.vcf.gz.tbi.part");

    // 1. Interrupted indexing must not leave a truncated final .tbi.
    write(&fail_flag, b"1");
    let r1 = make_run();
    let rc1 = p::run("archaic", &r1, &mut Vec::new(), &mut Vec::new());
    let _ = fs::remove_file(&fail_flag);
    assert_eq!(rc1, Some(1));
    assert!(
        !sites_tbi.exists(),
        "interrupted archaic indexing left final .tbi behind: {:?}",
        fs::read_to_string(&sites_tbi).ok()
    );

    // 2. A pre-existing nonempty truncated .tbi must be detected and atomically replaced.
    write(&sites_tbi, b"TRUNCATED");
    let r2 = make_run();
    let rc2 = p::run("archaic", &r2, &mut Vec::new(), &mut Vec::new());
    assert_eq!(rc2, Some(1), "stopped at ARCHAIC_MODERN_SH after indexing");
    assert_eq!(
        cat(&sites_tbi),
        "VALID_TBI",
        "pre-existing truncated .tbi was not validated and rebuilt"
    );
    assert!(
        !sites_part.exists(),
        "staged .tbi.part should be renamed away after publish"
    );
    let logged = cat(&d.join("docker.calls"));
    assert!(
        logged.contains("bcftools index -s "),
        "archaic did not validate existing .tbi with bcftools index -s:\n{logged}"
    );
}

/// Finding 3: consumer build-sites and ancient select/lift/align must run in
/// OG_IMAGE with Bash's container CPU/memory caps (4/4g, 1/4g, 1/2g).
#[test]
fn consumer_and_ancient_og_calls_preserve_container_caps() {
    let (checkout, d) = fake_checkout("container-caps", 0);
    let g = d.join("genome");
    fs::create_dir_all(g.join("reference/consumer")).unwrap();
    fs::create_dir_all(g.join("reference/liftover")).unwrap();
    fs::create_dir_all(g.join("downloads")).unwrap();
    let fasta = g.join("reference/GRCh38_no_alt_analysis_set.fna");
    write(&fasta, b">chr22\nACGT\n");
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.fna.fai"),
        b"chr22\t4\t7\t4\t5\n",
    );

    let tpl = g.join("reference/consumer/23andme_v5_hg19_ref.txt.gz");
    let chain = g.join("reference/liftover/hg19ToHg38.over.chain.gz");
    let dbsnp_build = {
        let ver = fs::read_to_string(checkout.join("versions.env")).unwrap();
        ver.lines()
            .find_map(|l| l.strip_prefix("CONSUMER_DBSNP_BUILD="))
            .unwrap()
            .trim_matches('"')
            .to_owned()
    };
    let db = g.join(format!("downloads/dbsnp_{dbsnp_build}_GRCh38.vcf.gz"));
    write(&tpl, b"tpl\n");
    write(&chain, b"chain\n");
    write(&db, b"dbsnp\n");
    let db_md5_out = Command::new("bash")
        .args([
            "-c",
            "if command -v md5sum >/dev/null 2>&1; then md5sum \"$1\" | cut -d' ' -f1; else md5 -q \"$1\"; fi",
            "_",
            &s(&db),
        ])
        .output()
        .unwrap();
    assert!(db_md5_out.status.success());
    let db_md5 = String::from_utf8(db_md5_out.stdout)
        .unwrap()
        .trim()
        .to_owned();

    let mut ver = String::new();
    for l in fs::read_to_string(checkout.join("versions.env"))
        .unwrap()
        .lines()
    {
        if l.starts_with("CONSUMER_SITES_SHA256=")
            || l.starts_with("CONSUMER_DBSNP_MD5=")
            || l.starts_with("HG19_TO_HG38_CHAIN_SHA256=")
        {
            continue;
        }
        ver.push_str(l);
        ver.push('\n');
    }
    ver.push_str(&format!(
        "CONSUMER_SITES_SHA256=\"{}\"\n",
        p::sha256_of(b"tpl\n")
    ));
    ver.push_str(&format!("CONSUMER_DBSNP_MD5=\"{db_md5}\"\n"));
    ver.push_str(&format!(
        "HG19_TO_HG38_CHAIN_SHA256=\"{}\"\n",
        p::sha256_of(b"chain\n")
    ));
    write(&checkout.join("versions.env"), ver.as_bytes());

    let engine = d.join("docker");
    let calls_file = d.join("docker.calls");
    write(
        &engine,
        format!(
            r#"#!/bin/bash
set -euo pipefail
printf '%s\n' "$*" >> "{calls}"
if [ "${{1:-}}" = "image" ] && [ "${{2:-}}" = "inspect" ]; then exit 0; fi
case "$*" in
  *"consumer build-sites"*) exit 1 ;;
  *"ancient align"*) exit 1 ;;
esac
exit 0
"#,
            calls = s(&calls_file),
        )
        .as_bytes(),
    );
    fs::set_permissions(&engine, fs::Permissions::from_mode(0o755)).unwrap();

    // 1. consumer-sites must invoke docker with --cpus 4 --memory 4g and /pgp-bin/og consumer build-sites.
    let mut vars = BTreeMap::new();
    vars.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    vars.insert("CONTAINER_ENGINE".to_owned(), s(&engine));
    vars.insert("REF_FASTA".to_owned(), s(&fasta));
    let mut r = Run::new(
        &checkout,
        Vars::from_map(vars.clone()),
        "scripts/setup.sh",
        &s(&g),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r.og = d.join("og");
    let _ = p::run("consumer-sites", &r, &mut Vec::new(), &mut Vec::new());

    // 2. ancient-panel must invoke docker with --cpus 1 --memory 4g for select+lift and --cpus 1 --memory 2g for align.
    let src = d.join("ancient-src");
    fs::create_dir_all(&src).unwrap();
    for ext in ["anno", "ind", "snp", "geno"] {
        write(&src.join(format!("aadr.{ext}")), b"x\n");
    }
    vars.insert("ANCIENT_SOURCE_DIR".to_owned(), s(&src));
    vars.insert("ANCIENT_CHAIN".to_owned(), s(&chain));
    let mut r2 = Run::new(
        &checkout,
        Vars::from_map(vars),
        "scripts/setup.sh",
        &s(&g),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r2.og = d.join("og");
    let _ = p::run("ancient-panel", &r2, &mut Vec::new(), &mut Vec::new());

    let logged = cat(&calls_file);
    assert!(
        logged.lines().any(|l| l.contains("--cpus 4 --memory 4g")
            && l.contains("/pgp-bin/og consumer build-sites")),
        "consumer-sites did not run in container with --cpus 4 --memory 4g:\n{logged}"
    );
    assert!(
        logged.contains("--cpus 1 --memory 4g")
            && logged.contains("/pgp-bin/og ancient select")
            && logged.contains("/pgp-bin/og ancient lift"),
        "ancient select/lift did not run in container with --cpus 1 --memory 4g:
{logged}"
    );
    assert!(
        logged
            .lines()
            .any(|l| l.contains("--cpus 1 --memory 2g") && l.contains("/pgp-bin/og ancient align")),
        "ancient align did not run in container with --cpus 1 --memory 2g:
{logged}"
    );
    let cs = func("install_consumer_sites");
    assert!(cs.contains(&format!(
        "--cpus {} --memory {} \"$OG_IMAGE\"",
        p::CONSUMER_BUILD_CPUS,
        p::CONSUMER_BUILD_MEMORY
    )));
    let ap = func("install_ancient_panel");
    assert!(ap.contains(&format!(
        "--cpus {} --memory {} \"$OG_IMAGE\"",
        p::ANCIENT_SELECT_LIFT_CPUS,
        p::ANCIENT_SELECT_LIFT_MEMORY
    )));
    assert!(ap.contains(&format!(
        "--cpus {} --memory {} \"$OG_IMAGE\"",
        p::ANCIENT_ALIGN_CPUS,
        p::ANCIENT_ALIGN_MEMORY
    )));
}
