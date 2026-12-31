//! What every reader shows of a couple screen and a family ranking, for each
//! state the files of step 38's relationship check can be in: the report and
//! its search index (`og report render`, `og report index query`), `og live
//! results`, the live site with every file it serves, and `og mcp`, each as a
//! process of its own. The people, their genes and folders are invented.
//!
//! - A check that is not whole, or did not pass: neither result is in any
//!   answer, each reader says why, and the saved HTML report is closed. A
//!   person in no family keeps the ranking everywhere.
//! - A new summary beside an older report and index, as loose files and in
//!   one publication: the older ones give nothing away.
//! - A report made without the family part opens while the person is held, and
//!   says so once the check has passed. It has nothing of another family that
//!   is held only later.
//! - A ranking whose PED is missing, empty or another one's stays held.
//!
//! The name of a folder that cannot be read is in the output of each `og`,
//! once, and in no answer about results.

use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpStream;
use std::os::unix::fs::{PermissionsExt, symlink};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::OnceLock;
use std::time::{Duration, Instant, SystemTime};

const OG: &str = env!("CARGO_BIN_EXE_og");
const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");
const A: &str = "ANA1";
const B: &str = "BRU2";
const K: &str = "KID3";
/// In no family here.
const C: &str = "CLE4";
const FAMILY: &str = "famroja";
/// Only in the couple screen, only in the ranking of K, only in that of C.
const COUPLE: &str = "GENECPL";
const RANKED: &str = "GENERANK";
const OWN: &str = "GENEOWN";

const REFUSED: &str =
    "not shown: the relationship check (step 38) refused the family this result came from";
const NOT_FINISHED: &str = "not shown: the family's relationship check (step 38) is not finished";
const PASSED: &str = "The family check has passed since this report was made. Make a new report to see the family results.";
const CLOSED: &str = "The saved report is closed, because it shows a result that the family check (step 38) holds back.";
const NEW_REPORT: &str = "Make a new report with scripts/24-html-report.sh SAMPLE;";
const TEXT_CLOSED: &str = "The text report stays closed while the family is held.";
const FILE_HELD: &str = "This file is held back until the family check (step 38) has passed.";

#[derive(Clone, Copy, PartialEq, Debug)]
enum Want {
    Shown,
    Refused,
    NotFinished,
    /// The same for everyone: the folder cannot be read.
    Folder,
}

fn put(p: impl AsRef<Path>, text: &str) {
    let p = p.as_ref();
    fs::create_dir_all(p.parent().unwrap()).unwrap();
    fs::write(p, text).unwrap();
}

fn edit(p: impl AsRef<Path>, change: impl Fn(&str) -> String) {
    let p = p.as_ref();
    put(p, &change(&fs::read_to_string(p).unwrap()));
}

fn mode(p: impl AsRef<Path>, mode: u32) {
    fs::set_permissions(p, fs::Permissions::from_mode(mode)).unwrap();
}

/// `members.tsv` of the run `run`; without `mark` as v1.0.1 wrote it.
fn members(f: &Path, run: &str, mark: bool) {
    let mut t = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced".to_owned();
    t += if mark { "\trun\n" } else { "\n" };
    for (s, sex, father, mother, partner) in [
        (A, "female", "", "", B),
        (B, "male", "", "", A),
        (K, "male", B, A, ""),
    ] {
        t += &format!("{s}\t{sex}\t{father}\t{mother}\t{partner}\tyes\tyes");
        t += &if mark {
            format!("\t{run}\n")
        } else {
            "\n".into()
        };
    }
    put(f.join("members.tsv"), &t);
}

/// The check's files, with this verdict for A and K and for A's sex.
fn check(f: &Path, pair: &str, sex: &str, marked: bool) {
    let mark = og_io::sha256_file(f.join("members.tsv")).unwrap();
    let end = |t: &str| {
        if marked {
            format!("\t{t}\n")
        } else {
            "\n".to_owned()
        }
    };
    let mut t = "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0\tibs0_rate\tibs2\tsites\tverdict\treason".to_owned();
    t += &end("run");
    for (a, b, v) in [(A, B, "ok"), (A, K, pair), (B, K, "ok")] {
        t += &format!(
            "{a}\t{b}\tx\t0.5\t0.0\t1\t0.0001\t1\t14000\t{v}\tr{}",
            end(&mark)
        );
    }
    put(f.join("relationships.tsv"), &t);
    if marked {
        let mut t = "sample\tverdict\treason\trun\n".to_owned();
        for (s, v) in [(A, sex), (B, "ok"), (K, "ok")] {
            t += &format!("{s}\t{v}\tr\t{mark}\n");
        }
        put(f.join("sex_check.tsv"), &t);
    }
    let says = if pair == "ok" && sex == "ok" {
        "Text."
    } else {
        "**Refused.** x"
    };
    let last = if marked {
        format!("\n<!-- family run: {mark} -->\n")
    } else {
        String::new()
    };
    put(
        f.join("family_report.md"),
        &format!("# Family\n\n{says}\n{last}"),
    );
}

const FILES: [&str; 4] = [
    "members.tsv",
    "relationships.tsv",
    "sex_check.tsv",
    "family_report.md",
];

/// Step 38 runs again: the files of the run before are in `previous/`.
fn again(f: &Path, files: &[&str]) {
    let old = f.join("previous/20260101T000000Z-1");
    fs::create_dir_all(&old).unwrap();
    for n in files {
        fs::rename(f.join(n), old.join(n)).unwrap();
    }
    members(f, "r2", true);
}

fn without(p: PathBuf, part: &str) {
    edit(p, |t| {
        t.lines()
            .filter(|l| !l.contains(part))
            .map(|l| format!("{l}\n"))
            .collect()
    });
}

type Change = fn(&Path);
fn cases() -> Vec<(&'static str, Want, Change)> {
    use Want::{Folder, NotFinished, Refused, Shown};
    const PAIRS: &str = "relationships.tsv";
    const SEXES: &str = "sex_check.tsv";
    vec![
        ("passed", Shown, |f| check(f, "ok", "ok", true)),
        ("passed, beside earlier files that refused", Shown, |f| {
            again(f, &FILES);
            check(f, "ok", "ok", true);
        }),
        ("never checked: an empty folder", Shown, |f| {
            fs::remove_dir_all(f).unwrap();
            fs::create_dir(f).unwrap();
        }),
        ("never checked: a pedigree alone", Shown, |f| {
            fs::remove_dir_all(f).unwrap();
            put(
                f.join("pedigree.tsv"),
                "sample\tsex\tfather\tmother\tpartner\nANA1\tfemale\t\t\tBRU2\nBRU2\tmale\t\t\tANA1\n",
            );
        }),
        ("a folder of v1.0.1, no disagreement", Shown, |f| {
            fs::remove_file(f.join(SEXES)).unwrap();
            members(f, "", false);
            check(f, "ok", "ok", false);
        }),
        ("refused", Refused, |_| {}),
        ("refused for a sex", Refused, |f| {
            check(f, "ok", "mismatch", true)
        }),
        ("refused, without its report", Refused, |f| {
            fs::remove_file(f.join("family_report.md")).unwrap()
        }),
        ("step 38 runs again after a refusal", NotFinished, |f| {
            again(f, &FILES)
        }),
        ("step 38 runs again after a pass", NotFinished, |f| {
            check(f, "ok", "ok", true);
            again(f, &FILES);
        }),
        ("the pipeline runs again", NotFinished, |f| {
            again(f, &FILES[1..])
        }),
        ("a folder of v1.0.1, a pair disagrees", NotFinished, |f| {
            fs::remove_file(f.join(SEXES)).unwrap();
            members(f, "", false);
            check(f, "mismatch", "ok", false);
        }),
        ("a folder of v1.0.1 without members", NotFinished, |f| {
            fs::remove_file(f.join(SEXES)).unwrap();
            members(f, "", false);
            check(f, "ok", "ok", false);
            fs::remove_file(f.join("members.tsv")).unwrap();
            put(
                f.join("pedigree.tsv"),
                "sample\tsex\tfather\tmother\tpartner\nANA1\tfemale\t\t\tBRU2\nBRU2\tmale\t\t\tANA1\nKID3\tmale\tBRU2\tANA1\t\n",
            );
        }),
        ("pairs cannot be read", NotFinished, |f| {
            mode(f.join(PAIRS), 0o000)
        }),
        ("the refused pair is lost", NotFinished, |f| {
            without(f.join(PAIRS), "ANA1\tKID3")
        }),
        ("the sexes deleted", NotFinished, |f| {
            fs::remove_file(f.join(SEXES)).unwrap()
        }),
        ("members changed by hand", NotFinished, |f| {
            edit(f.join("members.tsv"), |t| format!("{t}\n"))
        }),
        ("another family holds one of them", Refused, |f| {
            check(f, "ok", "ok", true);
            let other = f.with_file_name("famverde");
            let kid = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\nKID3\tmale\t\t\t\tyes\tyes\tr\nANA1\tfemale\t\t\t\tyes\tyes\tr\n";
            put(other.join("members.tsv"), kid);
            let mark = og_io::sha256_file(other.join("members.tsv")).unwrap();
            put(
                other.join(PAIRS),
                &format!(
                    "sample_a\tsample_b\tverdict\treason\trun\nKID3\tANA1\tmismatch\tr\t{mark}\n"
                ),
            );
            put(
                other.join(SEXES),
                &format!(
                    "sample\tverdict\treason\trun\nKID3\tok\tr\t{mark}\nANA1\tok\tr\t{mark}\n"
                ),
            );
        }),
        ("the folder cannot be read", Folder, |f| mode(f, 0o000)),
    ]
}

fn ranking(gene: &str) -> String {
    format!(
        "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease\n\
         1\t{gene}\tAD\t0.99\t0.98\tchr1:5 A>G\t0/1:0/0:0/0\tmissense_variant\tp.X\tPATHOGENIC\tD\n"
    )
}

/// The results folder: a couple screen for A and B, a ranking for K made with
/// the family, and one for C alone.
fn results(root: &Path) {
    let couple = format!(
        "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n\
         {COUPLE}\tCondition\tshared\t1 in 4\t{A}\tc.1A>G\t{B}\tc.2A>G\twhy\n"
    );
    for s in [A, B] {
        put(
            root.join(format!("{s}/couple/{s}_couple_carrier.tsv")),
            &couple,
        );
    }
    for (s, gene) in [(K, RANKED), (C, OWN)] {
        put(
            root.join(format!("{s}/exomiser/{s}_exomiser_top.tsv")),
            &ranking(gene),
        );
    }
    put(
        root.join(format!("{K}/exomiser/{K}_exomiser.ped")),
        &format!("f\t{K}\t{B}\t{A}\t1\t2\nf\t{B}\t0\t0\t1\t1\nf\t{A}\t0\t0\t2\t1\n"),
    );
    put(
        root.join(format!("{K}/exomiser.refused-family/{K}_exomiser_top.tsv")),
        &ranking(RANKED),
    );
    symlink(
        format!("exomiser/{K}_exomiser_top.tsv"),
        root.join(format!("{K}/linked.tsv")),
    )
    .unwrap();
    for s in [A, B, K, C] {
        put(
            root.join(format!("{s}/logs/run_status.tsv")),
            "meta\tstarted_utc\t2026-01-01 00:00 UTC\nmeta\tcommand\tcd /d && /x/scripts/run-all.sh S1 male\nmeta\tfinished_utc\t2026-01-02 00:00 UTC\nstep\t39\tok\n",
        );
    }
}

/// What one `og` said, and what it wrote to the terminal.
struct Said {
    text: String,
    output: String,
}

fn og(args: &[&str]) -> Said {
    let done = Command::new(OG).args(args).output().unwrap();
    let output = String::from_utf8_lossy(&done.stderr).into_owned();
    assert!(done.status.success(), "{args:?}: {output}");
    Said {
        text: String::from_utf8_lossy(&done.stdout).into_owned(),
        output,
    }
}

fn path(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// The files that a report step makes, in `out`, under the names a sample's
/// folder has them; `more` goes to the command.
fn render(root: &Path, s: &str, out: &Path, more: &[&str]) -> Said {
    fs::create_dir_all(out).unwrap();
    let file = |n: &str| out.join(n);
    let dir = root.join(s);
    let assets = Path::new(REPO).join("assets");
    let (json, txt, html, index) = (
        file("summary.json"),
        file(&format!("{s}_report.txt")),
        file(&format!("{s}_report.html")),
        file(&format!("{s}_search_index.json")),
    );
    let mut args = vec![
        "report",
        "render",
        "--sample",
        s,
        "--sample-dir",
        path(&dir),
    ];
    args.extend(["--assets", path(&assets), "--json", path(&json)]);
    args.extend(["-o", path(&txt), "-o", path(&html)]);
    args.extend(["--search-index", path(&index)]);
    args.extend(more);
    let done = og(&args);
    // The site gives a file only when the report links it.
    let links: String = [
        format!("{s}_report.html"),
        format!("{s}_search_index.json"),
        format!("couple/{s}_couple_carrier.tsv"),
        format!("exomiser/{s}_exomiser_top.tsv"),
        format!("exomiser.refused-family/{s}_exomiser_top.tsv"),
        "linked.tsv".to_owned(),
    ]
    .iter()
    .map(|l| format!("<a href=\"{l}\">file</a>"))
    .collect();
    let page = fs::read_to_string(&html).unwrap();
    assert_eq!(page.matches("</body>").count(), 1);
    put(&html, &page.replace("</body>", &format!("{links}</body>")));
    let text = [json, txt, html, index].map(|f| fs::read_to_string(f).unwrap());
    Said {
        text: text.concat(),
        output: done.output,
    }
}

struct Site {
    child: Child,
    err: PathBuf,
    port: u16,
}

impl Drop for Site {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Site {
    fn start(work: &Path, root: &Path) -> Site {
        let err = work.join("site.err");
        let child = Command::new(OG)
            .args([
                "live",
                "serve",
                "--port",
                "0",
                "--ingest-port",
                "0",
                "--quiet",
            ])
            .arg("--root")
            .arg(root)
            .arg("--state-dir")
            .arg(work.join("state"))
            .arg("--assets")
            .arg(Path::new(REPO).join("assets/live"))
            .arg("--steps")
            .arg(Path::new(REPO).join("assets/steps.tsv"))
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(fs::File::create(&err).unwrap())
            .spawn()
            .unwrap();
        let mut site = Site {
            child,
            err,
            port: 0,
        };
        let end = Instant::now() + Duration::from_secs(60);
        while site.port == 0 {
            let text = site.output();
            assert!(Instant::now() < end, "the site never listened: {text}");
            site.port = text
                .split_inclusive('\n')
                .filter(|l| l.ends_with('\n'))
                .find_map(|l| l.strip_prefix("og live serve: browser "))
                .and_then(|l| l.split_whitespace().next())
                .and_then(|u| u.trim_end_matches('/').rsplit_once(':')?.1.parse().ok())
                .unwrap_or(0);
            std::thread::sleep(Duration::from_millis(30));
        }
        site
    }

    fn output(&self) -> String {
        fs::read_to_string(&self.err).unwrap_or_default()
    }

    fn get(&self, path: &str) -> String {
        let mut s = TcpStream::connect(("127.0.0.1", self.port)).unwrap();
        s.set_read_timeout(Some(Duration::from_secs(60))).unwrap();
        write!(
            s,
            "GET {path} HTTP/1.1\r\nHost: 127.0.0.1:{}\r\nConnection: close\r\n\r\n",
            self.port
        )
        .unwrap();
        let mut all = Vec::new();
        s.read_to_end(&mut all).unwrap();
        String::from_utf8_lossy(&all).into_owned()
    }

    /// Every answer that could show a result, by its path.
    fn all(&self, family: &str) -> BTreeMap<String, String> {
        let mut paths = vec!["/runs.json".to_owned(), "/".to_owned()];
        for s in [A, K, C] {
            for f in [
                "",
                "results.json",
                "state.json",
                "snapshot.json",
                "report.html",
            ] {
                paths.push(format!("/runs/{s}/{f}"));
            }
            for f in ["report.html", "search_index.json"] {
                paths.push(format!("/runs/{s}/{s}_{f}"));
            }
        }
        paths.extend(FILES_OF.map(|(p, _)| p.to_owned()));
        for f in ["family.json", "state.json"] {
            paths.push(format!("/runs/{family}/{f}"));
        }
        for e in ["tsv", "md"] {
            paths.push(format!("/family/{family}/couple_{A}_{B}.{e}"));
        }
        paths
            .into_iter()
            .map(|p| (p.clone(), self.get(&p)))
            .collect()
    }
}

/// The raw files of the two results, with a gene of each.
const FILES_OF: [(&str, &str); 4] = [
    ("/runs/ANA1/couple/ANA1_couple_carrier.tsv", COUPLE),
    ("/runs/KID3/exomiser/KID3_exomiser_top.tsv", RANKED),
    (
        "/runs/KID3/exomiser.refused-family/KID3_exomiser_top.tsv",
        RANKED,
    ),
    ("/runs/KID3/linked.tsv", RANKED),
];

fn mcp(work: &Path, root: &Path) -> Said {
    mcp_of(work, root, &[(A, "couple"), (K, "ranking")])
}

fn mcp_of(work: &Path, root: &Path, samples: &[(&str, &str)]) -> Said {
    let mut text = String::new();
    let mut output = String::new();
    for (s, kind) in samples {
        let cfg = work.join(format!("mcp-{kind}.json"));
        let state = work.join(format!("mcp-state-{kind}"));
        fs::create_dir_all(&state).unwrap();
        mode(&state, 0o700);
        let config = serde_json::json!({
            "genome_dir": root, "state_dir": state, "share": "findings", "acknowledge_disclosure": true,
            "samples": {"one": s}, "open": {"one": ["act", "sensitive"]},
        });
        put(&cfg, &config.to_string());
        mode(&cfg, 0o600);
        let mut child = Command::new(OG)
            .args(["mcp", "--config"])
            .arg(&cfg)
            .arg("--assets")
            .arg(Path::new(REPO).join("assets"))
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut to = child.stdin.take().unwrap();
        let mut from = BufReader::new(child.stdout.take().unwrap());
        // Its own answers and output: another server's do not count for it.
        let (mut answers, mut said) = (String::new(), String::new());
        // a server that stopped is seen by its missing answers below
        let ask = |to: &mut std::process::ChildStdin, v: serde_json::Value| {
            let _ = writeln!(to, "{v}");
        };
        ask(
            &mut to,
            serde_json::json!({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
            "protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "t", "version": "1"}}}),
        );
        ask(
            &mut to,
            serde_json::json!({"jsonrpc": "2.0", "method": "notifications/initialized"}),
        );
        from.read_line(&mut answers).unwrap();
        for (id, tool, args) in [
            (2, "og_findings", serde_json::json!({"limit": 50})),
            (3, "og_status", serde_json::json!({})),
            (4, "og_findings", serde_json::json!({"limit": 50})),
        ] {
            ask(
                &mut to,
                serde_json::json!({"jsonrpc": "2.0", "id": id, "method": "tools/call",
                "params": {"name": tool, "arguments": args}}),
            );
            from.read_line(&mut answers).unwrap();
        }
        drop(to);
        child
            .stderr
            .take()
            .unwrap()
            .read_to_string(&mut said)
            .unwrap();
        let status = child.wait().unwrap();
        let replies: Vec<serde_json::Value> = answers
            .lines()
            .map(|l| serde_json::from_str(l).unwrap())
            .collect();
        let ids: Vec<_> = replies.iter().map(|r| r["id"].as_i64()).collect();
        assert_eq!(ids, [1, 2, 3, 4].map(Some), "{s}: {answers}{said}");
        // An error has its question's id too, as a reply or inside a result.
        for r in &replies {
            let good = r["result"].is_object() && r["error"].is_null();
            assert!(good && r["result"]["isError"] != true, "{s}: {r}{said}");
        }
        assert!(status.success(), "{s}: {status}: {said}");
        text += &answers;
        output += &said;
    }
    Said { text, output }
}

fn plain(t: &str) -> String {
    t.replace("&#x27;", "'")
        .replace("&#39;", "'")
        .replace("\\u0027", "'")
}

/// What the commands say of the saved files of a sample: `og live results`
/// and `og report index query`.
fn commands(root: &Path, s: &str, gene: &str) -> Said {
    let summary = root.join(s).join("summary.json");
    let index = root.join(s).join(format!("{s}_search_index.json"));
    let results = og(&["live", "results", path(&summary)]);
    let found = og(&["report", "index", "query", "--index", path(&index), gene]);
    // The answer repeats the question.
    let hit = if found.text.contains(&format!("{gene} is in ")) {
        "A HIT"
    } else {
        ""
    };
    Said {
        text: format!("{}\n{hit}", results.text),
        output: results.output + &found.output,
    }
}

/// What is wrong with the answers for `want`.
fn problems(
    want: Want,
    new: &[(&str, Said)],
    said: &[(&str, Said)],
    site: &BTreeMap<String, String>,
    mcp: &str,
) -> Vec<String> {
    let mut bad = Vec::new();
    let mut expect = |what: &str, ok: bool| {
        if !ok {
            bad.push(what.to_owned());
        }
    };
    let any = |t: &str| [REFUSED, NOT_FINISHED].iter().any(|n| t.contains(n));
    // C is in no family: held only while a folder is closed.
    let of = |s: &str| {
        if s == C && want != Want::Folder {
            Want::Shown
        } else {
            want
        }
    };
    let gene = |s: &str| match s {
        A => COUPLE,
        K => RANKED,
        _ => OWN,
    };
    let words = |text: &str, want: Want| match want {
        Want::Shown => !any(text),
        Want::Refused => text.contains(REFUSED),
        Want::NotFinished | Want::Folder => text.contains(NOT_FINISHED),
    };
    for (s, said) in new {
        let (text, want) = (plain(&said.text), of(s));
        expect(
            &format!("new report of {s}: result"),
            text.contains(gene(s)) == (want == Want::Shown),
        );
        expect(&format!("new report of {s}: words"), words(&text, want));
    }
    for (s, said) in said {
        let (text, want) = (plain(&said.text), of(s));
        expect(
            &format!("og live results of {s}"),
            text.contains(gene(s)) == (want == Want::Shown),
        );
        if *s != A {
            expect(
                &format!("og report index query of {s}"),
                text.contains("A HIT") == (want == Want::Shown),
            );
        }
    }
    for (path, answer) in site {
        let text = plain(answer);
        let s = path.split('/').nth(2).unwrap_or("");
        let has = [COUPLE, RANKED].iter().any(|g| text.contains(g));
        if want != Want::Shown {
            expect(&format!("{path}: it shows a held result"), !has);
        }
        let person = [A, K, C].contains(&s);
        let shown = of(s) == Want::Shown;
        let status = |code: &str| answer.starts_with(&format!("HTTP/1.1 {code} "));
        if FILES_OF.iter().any(|(p, _)| p == path) {
            expect(
                &format!("{path}: the file"),
                if shown {
                    status("200") && has
                } else {
                    status("404") && text.contains(FILE_HELD)
                },
            );
        } else if person && path.ends_with("report.html") {
            expect(
                &format!("{path}: the saved report"),
                if shown {
                    status("200") && text.contains(gene(s))
                } else {
                    status("409") && text.contains(CLOSED)
                },
            );
        } else if person && path.ends_with("search_index.json") {
            expect(&format!("{path}: status"), status("200"));
            if s != A {
                expect(&format!("{path}: ranking"), text.contains(gene(s)) == shown);
            }
        } else if person && (path.ends_with("results.json") || path.ends_with("snapshot.json")) {
            expect(&format!("{path}: result"), text.contains(gene(s)) == shown);
            expect(&format!("{path}: words"), words(&text, of(s)));
        } else if person && path.ends_with('/') {
            expect(
                &format!("{path}: the sentence on the page"),
                text.contains(CLOSED) != shown,
            );
        }
    }
    let text = plain(mcp);
    // The ranking is a finding of og mcp; its couple screen is only counted.
    expect(
        "mcp: result",
        text.contains(RANKED) == (want == Want::Shown),
    );
    expect("mcp: words", words(&text, want));
    bad
}

/// A file, folder or link of [`base`].
enum Entry {
    Dir(u32),
    File(Vec<u8>, u32, SystemTime),
    Link(PathBuf),
}

/// What is in `dir`, a folder before the entries in it, by the path from `root`.
fn read_tree(root: &Path, dir: &Path, all: &mut Vec<(PathBuf, Entry)>) {
    for e in fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        let of = fs::symlink_metadata(&p).unwrap();
        let mode = of.permissions().mode() & 0o7777;
        let entry = if of.is_symlink() {
            Entry::Link(fs::read_link(&p).unwrap())
        } else if of.is_dir() {
            Entry::Dir(mode)
        } else {
            Entry::File(fs::read(&p).unwrap(), mode, of.modified().unwrap())
        };
        all.push((p.strip_prefix(root).unwrap().to_owned(), entry));
        if of.is_dir() {
            read_tree(root, &p, all);
        }
    }
}

/// The results of a family that passed and the reports made then. They are made
/// once and kept in memory, so no case can change what the next one gets.
fn base() -> &'static [(PathBuf, Entry)] {
    static BASE: OnceLock<Vec<(PathBuf, Entry)>> = OnceLock::new();
    BASE.get_or_init(|| {
        let root = std::env::temp_dir().join(format!("og-family-files-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        results(&root);
        members(&root.join(FAMILY), "r1", true);
        check(&root.join(FAMILY), "ok", "ok", true);
        for s in [A, B, K, C] {
            render(&root, s, &root.join(s), &[]);
        }
        let mut all = Vec::new();
        read_tree(&root, &root, &mut all);
        fs::remove_dir_all(&root).unwrap();
        all
    })
}

/// A fresh folder for a case, with [`base`] in it: each file with its mode and
/// its time, which say what is newer.
fn start(name: &str) -> (PathBuf, PathBuf) {
    let work = std::env::temp_dir().join(format!("og-family-files-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&work);
    let root = work.join("genomes");
    fs::create_dir_all(&root).unwrap();
    for (name, entry) in base() {
        let p = root.join(name);
        match entry {
            Entry::Dir(bits) => {
                fs::create_dir(&p).unwrap();
                mode(&p, *bits);
            }
            Entry::File(bytes, bits, time) => {
                fs::write(&p, bytes).unwrap();
                mode(&p, *bits);
                let file = fs::File::options().write(true).open(&p).unwrap();
                file.set_modified(*time).unwrap();
            }
            Entry::Link(to) => symlink(to, &p).unwrap(),
        }
    }
    (work, root)
}

fn one(i: usize, name: &str, want: Want, change: Change) -> Vec<String> {
    let (work, root) = start(&i.to_string());
    let f = root.join(FAMILY);
    let couple =
        fs::read_to_string(root.join(format!("{A}/couple/{A}_couple_carrier.tsv"))).unwrap();
    check(&f, "mismatch", "ok", true);
    change(&f);
    if f.join("members.tsv").exists() {
        put(f.join(format!("couple_{A}_{B}.tsv")), &couple);
        put(f.join(format!("couple_{A}_{B}.md")), COUPLE);
    }
    // another family of the site, whose own check passed
    let other = root.join("famazul");
    if want == Want::Folder {
        members(&other, "r1", true);
        check(&other, "ok", "ok", true);
        put(other.join(format!("couple_{A}_{B}.tsv")), &couple);
        put(other.join(format!("couple_{A}_{B}.md")), COUPLE);
    }
    let site = Site::start(&work, &root);
    let look = |want: Want| {
        let new: Vec<(&str, Said)> = [A, K, C]
            .map(|s| (s, render(&root, s, &work.join("new"), &[])))
            .into();
        let said: Vec<(&str, Said)> = [(A, COUPLE), (K, RANKED), (C, OWN)]
            .map(|(s, gene)| (s, commands(&root, s, gene)))
            .into();
        let page = if want == Want::Folder {
            "famazul"
        } else {
            FAMILY
        };
        site.all(page);
        let answers = site.all(page);
        let mcp = mcp(&work, &root);
        let mut bad = problems(want, &new, &said, &answers, &mcp.text);
        let named = format!("/{FAMILY} cannot be read");
        if want == Want::Folder {
            let texts = new.iter().chain(&said).map(|(s, r)| (*s, &r.text));
            for (what, text) in texts.chain([("mcp", &mcp.text)]) {
                if text.contains(FAMILY) {
                    bad.push(format!("{what} names the folder"));
                }
            }
            for (path, text) in &answers {
                if text.contains(FAMILY) {
                    bad.push(format!("{path} names the folder"));
                }
            }
            for (what, text, times) in [
                ("og report", &new[0].1.output, 1),
                ("og live", &site.output(), 1),
                ("og mcp, two starts", &mcp.output, 2),
            ] {
                let n = text.matches(&named).count();
                if n != times {
                    bad.push(format!(
                        "the output of {what} names the folder {n} times: {text}"
                    ));
                }
            }
        } else if new.iter().any(|(_, r)| r.output.contains(&named)) {
            bad.push("a readable folder is named in the output".into());
        }
        bad
    };
    let mut bad = look(want);
    // The way out: step 38 ends, and the check passes.
    let _ = Command::new("chmod").args(["-R", "u+rwX"]).arg(&f).status();
    let _ = fs::remove_dir_all(root.join("famverde"));
    members(&f, "r9", true);
    check(&f, "ok", "ok", true);
    for (when, files) in [
        ("after a new check", ""),
        ("and without the files before", "previous"),
    ] {
        if !files.is_empty() {
            let _ = fs::remove_dir_all(f.join(files));
        }
        bad.extend(
            look(Want::Shown)
                .into_iter()
                .map(|p| format!("{when}: {p}")),
        );
    }
    drop(site);
    let _ = fs::remove_dir_all(&work);
    bad.into_iter().map(|p| format!("{name}: {p}")).collect()
}

#[test]
fn every_reader_follows_the_files_of_the_relationship_check() {
    let probe = std::env::temp_dir().join(format!("og-family-probe-{}", std::process::id()));
    fs::write(&probe, "x").unwrap();
    mode(&probe, 0o000);
    let root_user = fs::read(&probe).is_ok();
    let _ = fs::remove_file(&probe);
    let list: Vec<_> = cases()
        .into_iter()
        .enumerate()
        .filter(|(_, (name, ..))| !(root_user && name.contains("cannot be read")))
        .collect();
    if root_user {
        eprintln!("[SKIP] this user reads a mode 000 file: the cases that cannot be read");
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let bad = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                while let Some((i, (name, want, change))) =
                    list.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed))
                {
                    let found = one(*i, name, *want, *change);
                    eprintln!(
                        "CASE {name}: {}",
                        if found.is_empty() { "ok" } else { "RED" }
                    );
                    bad.lock().unwrap().extend(found);
                }
            });
        }
    });
    let bad = bad.into_inner().unwrap();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The files of a publication or of a folder, by their names in it.
fn answers_of(site: &Site, s: &str) -> Vec<(String, String)> {
    [
        "",
        "results.json",
        "state.json",
        "snapshot.json",
        "report.html",
        &format!("{s}_report.html"),
        &format!("{s}_search_index.json"),
    ]
    .iter()
    .map(|f| format!("/runs/{s}/{f}"))
    .chain(["/runs.json".into(), "/".into()])
    .map(|p| (p.clone(), plain(&site.get(&p))))
    .collect()
}

/// A summary made while the check refuses, beside the report and the index of
/// before, with one time in all of them: as loose files, and saved together in
/// one publication. The summary has nothing left to take out, and the others
/// still hold the ranking.
#[test]
fn a_newer_summary_does_not_open_an_older_report_or_index() {
    for published in [false, true] {
        let (work, root) = start(&format!("mix-{published}"));
        let (dir, f) = (root.join(K), root.join(FAMILY));
        if published {
            og(&["report", "publish", "start", path(&dir), "run-1"]);
            render(&root, K, &dir, &["--run-id", "run-1"]);
        }
        let time = |file: &Path| {
            let t = fs::read_to_string(file).unwrap();
            let i = t.find("\"generated_utc\"").unwrap();
            t[i..].split('"').nth(3).unwrap().to_owned()
        };
        let index = dir.join(format!("{K}_search_index.json"));
        let old = time(&index);
        check(&f, "mismatch", "ok", true);
        let new = work.join("new");
        let mut more = vec![];
        if published {
            more.extend(["--run-id", "run-1"]);
        }
        let held = render(&root, K, &new, &more);
        assert!(!held.text.contains(RANKED) && held.text.contains(REFUSED));
        let summary = new.join("summary.json");
        let now = time(&summary);
        edit(&summary, |t| t.replace(&now, &old));
        if published {
            let stage = work.join("stage");
            fs::create_dir(&stage).unwrap();
            for n in ["report.html", "report.txt", "search_index.json"] {
                let n = format!("{K}_{n}");
                fs::copy(dir.join(&n), stage.join(&n)).unwrap();
            }
            fs::copy(&summary, stage.join("summary.json")).unwrap();
            let args = [
                "report",
                "publish",
                "report",
                path(&dir),
                "run-1",
                path(&stage),
                "--results-root",
                path(&root),
            ];
            // While the person is held, the publisher does not save an older page.
            let done = Command::new(OG).args(args).output().unwrap();
            assert_eq!(done.status.code(), Some(3), "{done:?}");
            // It can stand in a publication of before.
            check(&f, "ok", "ok", true);
            og(&args);
            check(&f, "mismatch", "ok", true);
            let saved = fs::read_to_string(dir.join("logs/run_snapshot.json")).unwrap();
            assert!(saved.contains(RANKED), "the mix is in one publication");
        } else {
            fs::copy(&summary, dir.join("summary.json")).unwrap();
        }
        for f in [index.clone(), dir.join(format!("{K}_report.html"))] {
            assert!(
                fs::read_to_string(&f).unwrap().contains(RANKED),
                "the old file still has it: {}",
                f.display()
            );
        }
        let site = Site::start(&work, &root);
        for (path, text) in answers_of(&site, K) {
            assert!(!text.contains(RANKED), "{published} {path}: {text}");
            if path.ends_with("report.html") {
                assert!(text.contains(CLOSED), "{published} {path}: {text}");
            }
        }
        assert!(!commands(&root, K, RANKED).text.contains("A HIT"));
        // C's own files are as they were.
        let own = answers_of(&site, C);
        let index = own.iter().find(|(p, _)| p.ends_with("search_index.json"));
        assert!(index.unwrap().1.contains(OWN));
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// A report saved without the family part, as loose files and in a
/// publication. When the check has passed, every reader says that a new report
/// shows the family results, and a new report does.
#[test]
fn a_report_made_without_the_family_part_says_when_the_check_has_passed() {
    for published in [false, true] {
        let (work, root) = start(&format!("later-{published}"));
        let f = root.join(FAMILY);
        check(&f, "mismatch", "ok", true);
        for s in [A, K] {
            let (dir, stage) = (root.join(s), work.join(format!("stage-{s}")));
            if published {
                og(&["report", "publish", "start", path(&dir), "run-1"]);
                render(&root, s, &stage, &["--run-id", "run-1"]);
                let args = [
                    "report",
                    "publish",
                    "report",
                    path(&dir),
                    "run-1",
                    path(&stage),
                ];
                og(&[&args[..], &["--results-root", path(&root)]].concat());
            } else {
                render(&root, s, &dir, &[]);
            }
        }
        let site = Site::start(&work, &root);
        for s in [A, K] {
            for (path, text) in answers_of(&site, s) {
                assert!(!text.contains(PASSED), "{path}: {text}");
                assert!(!text.contains(CLOSED), "{published} {path}: {text}");
                if path.ends_with("report.html") {
                    assert!(text.contains(REFUSED), "{published} {path}: {text}");
                }
            }
        }
        let new = work.join("new");
        render(&root, K, &new, &[]);
        members(&f, "r2", true);
        check(&f, "ok", "ok", true);
        for s in [A, K] {
            for (path, text) in answers_of(&site, s) {
                assert!(!text.contains(REFUSED), "{published} {path}: {text}");
                assert!(!text.contains(CLOSED), "{published} {path}: {text}");
                let says = ["results.json", "snapshot.json", "report.html"];
                if says.iter().any(|e| path.ends_with(e)) {
                    assert!(text.contains(PASSED), "{published} {path}: {text}");
                }
            }
            let summary = root.join(s).join("summary.json");
            let text = og(&["live", "results", path(&summary)]).text;
            assert!(text.contains(PASSED), "{text}");
        }
        let text = mcp(&work, &root).text;
        assert!(text.contains(PASSED) && !text.contains(REFUSED), "{text}");
        assert!(render(&root, K, &new, &[]).text.contains(RANKED));
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// C shares a family folder with someone whom another folder holds, so the
/// ranking of C is held. The couple of C is in a third family. A report made
/// now has neither. Then the third family is held as well: that report still
/// opens, and nothing of the couple is in any answer.
#[test]
fn a_report_made_while_one_family_is_held_shows_nothing_of_the_next() {
    const NEXT: &str = "GENENEXT";
    const LINE: &str = r#"<meta name="owngenome-family-results" content="none">"#;
    for published in [false, true] {
        let (work, root) = start(&format!("next-{published}"));
        fs::remove_dir_all(root.join(FAMILY)).unwrap();
        let list = |name: &str, people: [&str; 2]| {
            let [a, b] = people;
            put(
                root.join(name).join("pedigree.tsv"),
                &format!(
                    "sample\tsex\tfather\tmother\tpartner\n{a}\tfemale\t\t\t{b}\n{b}\tmale\t\t\t{a}\n"
                ),
            );
        };
        // A report of a check without its tables: the check is not whole.
        let hold = |name: &str| put(root.join(name).join("family_report.md"), "# Family\n");
        list("uno", ["DAN5", "EVA6"]);
        list("dos", [C, "DAN5"]);
        list("tres", [C, "FEL7"]);
        let dir = root.join(C);
        put(
            dir.join(format!("couple/{C}_couple_carrier.tsv")),
            &format!(
                "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n\
                 {NEXT}\tCondition\tshared\t1 in 4\t{C}\tc.1A>G\tFEL7\tc.2A>G\twhy\n"
            ),
        );
        let save = |id: &str| {
            if !published {
                render(&root, C, &dir, &[]);
                return;
            }
            let stage = work.join(format!("stage-{id}"));
            og(&["report", "publish", "start", path(&dir), id]);
            render(&root, C, &stage, &["--run-id", id]);
            og(&[
                "report",
                "publish",
                "report",
                path(&dir),
                id,
                path(&stage),
                "--results-root",
                path(&root),
            ]);
        };
        let page = || fs::read_to_string(dir.join(format!("{C}_report.html"))).unwrap();
        save("run-1");
        assert!(page().contains(NEXT) && page().contains(OWN), "control");
        assert!(!page().contains(LINE), "nobody is held");
        let site = Site::start(&work, &root);
        let report = |site: &Site| site.get(&format!("/runs/{C}/report.html"));
        assert!(report(&site).contains(NEXT), "control");
        // The ranking alone is held by it. The couple's own file is not.
        let raw = |kind: &str, end: &str| site.get(&format!("/runs/{C}/{kind}/{C}_{end}.tsv"));
        let couple = || raw("couple", "couple_carrier");
        hold("uno");
        assert!(couple().contains(NEXT), "{published}: before a new report");
        assert!(raw("exomiser", "exomiser_top").contains(FILE_HELD));
        assert!(report(&site).contains(CLOSED), "the older report closes");
        assert!(!report(&site).contains(TEXT_CLOSED), "a new one opens");
        save("run-2");
        assert!(page().contains(LINE));
        assert!(!page().contains(NEXT) && !page().contains(OWN));
        assert!(report(&site).starts_with("HTTP/1.1 200 "));
        assert!(!report(&site).contains(CLOSED));
        let live = site.get(&format!("/runs/{C}/results.json"));
        assert!(live.contains(NEXT), "the couple itself is not held yet");
        assert!(couple().contains(NEXT), "{published}: nor its file");
        hold("tres");
        let file = couple();
        assert!(
            file.contains(FILE_HELD) && !file.contains(NEXT),
            "{published}: {file}"
        );
        for (path, text) in answers_of(&site, C) {
            for gene in [NEXT, OWN] {
                assert!(!text.contains(gene), "{published} {path}: {gene}: {text}");
            }
            if path.ends_with("report.html") {
                assert!(text.contains(NOT_FINISHED), "{published} {path}: {text}");
                assert!(!text.contains(CLOSED), "{published} {path}: {text}");
            }
        }
        let text = site.get(&format!("/runs/{C}/{C}_report.txt"));
        assert!(text.contains(CLOSED), "the text report has no such line");
        assert!(text.contains(NEW_REPORT) && text.contains(TEXT_CLOSED));
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// The ranking and its PED are two files, and a run can stop between them. The
/// PED decides nothing: whatever it says, the ranking of a person whose family
/// is held is held.
#[test]
fn the_ped_of_a_ranking_does_not_release_it() {
    let (work, root) = start("ped");
    let f = root.join(FAMILY);
    let ped = root.join(format!("{K}/exomiser/{K}_exomiser.ped"));
    let site = Site::start(&work, &root);
    for (name, text) in [
        ("empty: one person's run", Some("")),
        ("of other people", Some("f\tX\t0\t0\t1\t2\n")),
        ("missing", None),
    ] {
        match text {
            Some(t) => put(&ped, t),
            None => fs::remove_file(&ped).unwrap(),
        }
        check(&f, "mismatch", "ok", true);
        let new = render(&root, K, &root.join(K), &[]).text;
        assert!(!new.contains(RANKED) && new.contains(REFUSED), "{name}");
        let raw = site.get(FILES_OF[1].0);
        assert!(raw.contains(FILE_HELD) && !raw.contains(RANKED), "{name}");
        check(&f, "ok", "ok", true);
        let new = render(&root, K, &root.join(K), &[]).text;
        assert!(new.contains(RANKED), "{name}: the way out");
        assert!(site.get(FILES_OF[1].0).contains(RANKED), "{name}");
    }
    drop(site);
    let _ = fs::remove_dir_all(&work);
}

/// One whole check of a family of these two, with this verdict for the pair.
fn family_of_two(d: &Path, [a, b]: [&str; 2], verdict: &str) {
    let mut t = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\n".to_owned();
    for s in [a, b] {
        t += &format!("{s}\tunknown\t\t\t\tyes\tyes\tr\n");
    }
    put(d.join("members.tsv"), &t);
    let mark = og_io::sha256_file(d.join("members.tsv")).unwrap();
    put(
        d.join("relationships.tsv"),
        &format!("sample_a\tsample_b\tverdict\treason\trun\n{a}\t{b}\t{verdict}\tr\t{mark}\n"),
    );
    put(
        d.join("sex_check.tsv"),
        &format!("sample\tverdict\treason\trun\n{a}\tok\tr\t{mark}\n{b}\tok\tr\t{mark}\n"),
    );
}

/// Renders the reports of `s` and publishes them as one run; `change` can
/// edit the files in between.
fn publish(work: &Path, root: &Path, s: &str, change: impl Fn(&Path)) {
    let (dir, stage) = (root.join(s), work.join(format!("stage-{s}")));
    og(&["report", "publish", "start", path(&dir), "run-1"]);
    render(root, s, &stage, &["--run-id", "run-1"]);
    change(&stage);
    let args = ["report", "publish", "report", path(&dir), "run-1"];
    let more = [path(&stage), "--results-root", path(root)];
    og(&[&args[..], &more].concat());
}

/// A results folder that was renamed: the saved summary and the report's files
/// have the old name. A check that names either one holds the ranking, on
/// every address of the site, in `og mcp` and in a report made again.
#[test]
fn a_renamed_folder_is_held_by_its_old_and_its_new_name() {
    const NEW: &str = "KIDNEW";
    for (case, holder) in [("old", K), ("new", NEW)] {
        let (work, root) = start(&format!("renamed-{case}"));
        fs::remove_dir_all(root.join(FAMILY)).unwrap();
        publish(&work, &root, K, |_| ());
        let dir = root.join(NEW);
        fs::rename(root.join(K), &dir).unwrap();
        let site = Site::start(&work, &root);
        let raw = format!("/runs/{NEW}/exomiser/{K}_exomiser_top.tsv");
        let results = format!("/runs/{NEW}/results.json");
        let pages = [
            format!("/runs/{NEW}/report.html"),
            format!("/runs/{NEW}/{K}_report.html"),
        ];
        let made = |out: &str| {
            let out = work.join(format!("{out}.html"));
            og(&[
                "report",
                "render",
                "--summary",
                path(&dir.join("summary.json")),
                "--sample-dir",
                path(&dir),
                "-o",
                path(&out),
            ]);
            fs::read_to_string(out).unwrap()
        };
        let asked = || mcp_of(&work, &root, &[(NEW, "ranking")]).text;
        let open = |when: &str| {
            for p in [&raw, &results, &pages[0], &pages[1]] {
                let text = site.get(p);
                assert!(text.starts_with("HTTP/1.1 200 "), "{when}: {case} {p}");
                assert!(text.contains(RANKED), "{when}: {case} {p}");
            }
            assert!(asked().contains(RANKED), "{when}: {case} og mcp");
            assert!(made("open").contains(RANKED), "{when}: {case} render");
        };
        open("control");
        put(
            root.join("famnew/pedigree.tsv"),
            &format!("sample\tsex\tfather\tmother\tpartner\n{holder}\tmale\t\t\t\n"),
        );
        put(root.join("famnew/relationships.tsv"), "not whole");
        let mut answers = answers_of(&site, NEW);
        let file = site.get(&raw);
        assert!(file.contains(FILE_HELD), "{case}: {file}");
        answers.push((raw.clone(), file));
        for p in &pages {
            let text = site.get(p);
            assert!(text.starts_with("HTTP/1.1 409 "), "{case} {p}: {text}");
            assert!(text.contains(CLOSED), "{case} {p}: {text}");
        }
        for (what, text) in [("og mcp", asked()), ("render", made("held"))] {
            let text = plain(&text);
            assert!(text.contains(NOT_FINISHED), "{case} {what}: {text}");
            answers.push((what.to_owned(), text));
        }
        for (path, text) in answers {
            assert!(!text.contains(RANKED), "{case} {path}: {text}");
        }
        family_of_two(&root.join("famnew"), [holder, "GUS8"], "ok");
        open("the check has passed");
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// Only the partner of A is held, by a family that does not name A. The saved
/// summary says who the partner is, also after A's folder got a new name. The
/// couple's own file is held with the rest, and A's ranking is not.
#[test]
fn the_couple_file_of_a_person_whose_partner_is_held_is_held() {
    const NEW: &str = "ANANEW";
    for renamed in [false, true] {
        let (work, root) = start(&format!("partner-{renamed}"));
        fs::remove_dir_all(root.join(FAMILY)).unwrap();
        put(
            root.join(format!("{A}/exomiser/{A}_exomiser_top.tsv")),
            &ranking(RANKED),
        );
        publish(&work, &root, A, |_| ());
        let name = if renamed { NEW } else { A };
        if renamed {
            fs::rename(root.join(A), root.join(NEW)).unwrap();
        }
        let site = Site::start(&work, &root);
        let couple = format!("/runs/{name}/couple/{A}_couple_carrier.tsv");
        let ranked = format!("/runs/{name}/exomiser/{A}_exomiser_top.tsv");
        let results = format!("/runs/{name}/results.json");
        let open = |when: &str| {
            for (p, gene) in [(&couple, COUPLE), (&results, COUPLE), (&ranked, RANKED)] {
                assert!(site.get(p).contains(gene), "{when}: {renamed} {p}");
            }
        };
        open("control");
        let other = root.join("famverde");
        family_of_two(&other, [B, C], "mismatch");
        let file = site.get(&couple);
        assert!(file.starts_with("HTTP/1.1 404 "), "{renamed}: {file}");
        assert!(file.contains(FILE_HELD) && !file.contains(COUPLE));
        for (path, text) in answers_of(&site, name) {
            assert!(!text.contains(COUPLE), "{renamed} {path}: {text}");
        }
        for p in [&ranked, &results] {
            assert!(site.get(p).contains(RANKED), "{renamed}: the ranking {p}");
        }
        family_of_two(&other, [B, C], "ok");
        open("the check has passed");
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// The summary made while A's partner is held does not say who that is. The
/// report of before beside it still shows the couple, so it stays closed, in
/// the folder and in a publication, until nobody is held. A report made
/// without the couple opens.
#[test]
fn an_older_report_beside_a_summary_without_the_partner_stays_closed() {
    for published in [false, true] {
        let (work, root) = start(&format!("lost-{published}"));
        fs::remove_dir_all(root.join(FAMILY)).unwrap();
        let (dir, other) = (root.join(A), root.join("famverde"));
        if published {
            publish(&work, &root, A, |_| ());
        }
        let page = dir.join(format!("{A}_report.html"));
        assert!(
            fs::read_to_string(&page).unwrap().contains(COUPLE),
            "control"
        );
        family_of_two(&other, [B, C], "mismatch");
        let new = work.join("new");
        let id = ["--run-id", "run-1"];
        render(&root, A, &new, if published { &id } else { &[] });
        let summary = fs::read_to_string(new.join("summary.json")).unwrap();
        assert!(!summary.contains(COUPLE) && !summary.contains(B));
        let save = |stage: &Path| {
            Command::new(OG)
                .args(["report", "publish", "report", path(&dir), "run-1"])
                .args([path(stage), "--results-root", path(&root)])
                .output()
                .unwrap()
                .status
                .code()
        };
        if published {
            let mixed = work.join("mixed");
            fs::create_dir(&mixed).unwrap();
            for f in ["report.html", "report.txt", "search_index.json"] {
                let f = format!("{A}_{f}");
                fs::copy(dir.join(&f), mixed.join(&f)).unwrap();
            }
            put(mixed.join("summary.json"), &summary);
            assert_eq!(save(&mixed), Some(3), "the publisher saves no such mix");
            family_of_two(&other, [B, C], "ok");
            assert_eq!(save(&mixed), Some(0));
            family_of_two(&other, [B, C], "mismatch");
        } else {
            put(dir.join("summary.json"), &summary);
        }
        assert!(fs::read_to_string(&page).unwrap().contains(COUPLE));
        let site = Site::start(&work, &root);
        let pages = ["report.html".to_owned(), format!("{A}_report.html")];
        let pages = pages.map(|p| format!("/runs/{A}/{p}"));
        let txt = format!("/runs/{A}/{A}_report.txt");
        for p in &pages {
            let text = site.get(p);
            assert!(text.starts_with("HTTP/1.1 409 "), "{published} {p}: {text}");
        }
        assert!(site.get(&txt).contains(TEXT_CLOSED), "{published}");
        assert!(site.get(FILES_OF[0].0).contains(FILE_HELD), "{published}");
        for (p, text) in answers_of(&site, A) {
            assert!(!text.contains(COUPLE), "{published} {p}: {text}");
            assert!(!text.contains(B) || p == "/" || p == "/runs.json", "{p}");
        }
        // The way out: the partner's family has passed.
        family_of_two(&other, [B, C], "ok");
        for p in &pages {
            assert!(site.get(p).contains(COUPLE), "{published} {p}: it passed");
        }
        // The summary is saved again at this time, beside the same reports. A
        // has passed in a family of their own, so its note is another one now.
        // It still does not name the partner.
        family_of_two(&root.join("famazul"), [A, K], "ok");
        let again = work.join("again");
        fs::create_dir(&again).unwrap();
        for f in ["report.html", "report.txt", "search_index.json"] {
            let f = format!("{A}_{f}");
            fs::copy(dir.join(&f), again.join(&f)).unwrap();
        }
        let (old, json) = (new.join("summary.json"), again.join("summary.json"));
        let elsewhere = work.join("elsewhere.html");
        let args = ["report", "render", "--summary", path(&old), "--sample-dir"];
        let more = [path(&dir), "--json", path(&json), "-o", path(&elsewhere)];
        og(&[&args[..], &more].concat());
        let saved = fs::read_to_string(&json).unwrap();
        assert!(saved.contains(PASSED) && !saved.contains(REFUSED));
        assert!(!saved.contains(B) && !saved.contains(COUPLE));
        if published {
            assert_eq!(save(&again), Some(0), "nobody is held");
        } else {
            put(dir.join("summary.json"), &saved);
        }
        for p in &pages {
            assert!(site.get(p).contains(COUPLE), "{published} {p}: control");
        }
        family_of_two(&other, [B, C], "mismatch");
        for p in &pages {
            let text = site.get(p);
            assert!(text.contains(CLOSED), "{published} {p}: {text}");
        }
        assert!(site.get(&txt).contains(TEXT_CLOSED), "{published}");
        if published {
            assert_eq!(save(&again), Some(3), "nor such a mix");
        }
        // A page that was made without the couple.
        if published {
            assert_eq!(save(&new), Some(0));
        } else {
            fs::copy(new.join(format!("{A}_report.html")), &page).unwrap();
        }
        for p in &pages {
            let text = site.get(p);
            assert!(text.starts_with("HTTP/1.1 200 "), "{published} {p}: {text}");
            assert!(plain(&text).contains(REFUSED) && !text.contains(COUPLE));
        }
        assert!(site.get(&txt).contains(TEXT_CLOSED), "{published}");
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// A couple of A's has left the family, so A's couple screen is held and A's
/// ranking is not. An entry of A's saved index that names no section can be of
/// the couple: no address of the site gives it, nor does the command. An index
/// that is no JSON is not given at all.
#[test]
fn an_index_entry_without_a_section_goes_with_a_held_couple() {
    const OLD: &str = "GENEOLD";
    let plant = |file: &Path| {
        let text = fs::read_to_string(file).unwrap();
        let mut index: serde_json::Value = serde_json::from_str(&text).unwrap();
        for (i, item) in [
            serde_json::json!({"title": "x"}),
            serde_json::json!({"title": "x", "section": ""}),
            serde_json::json!({"title": "x", "section": "of no report"}),
        ]
        .into_iter()
        .enumerate()
        {
            index["terms"][format!("{OLD}{i}")] = serde_json::json!([item]);
        }
        put(file, &index.to_string());
    };
    for published in [false, true] {
        let (work, root) = start(&format!("index-{published}"));
        let dir = root.join(A);
        put(
            dir.join(format!("exomiser/{A}_exomiser_top.tsv")),
            &ranking(RANKED),
        );
        let name = format!("{A}_search_index.json");
        let index = dir.join(&name);
        if published {
            publish(&work, &root, A, |stage| plant(&stage.join(&name)));
        } else {
            render(&root, A, &dir, &[]);
            plant(&index);
        }
        let site = Site::start(&work, &root);
        let address = format!("/runs/{A}/{name}");
        let snapshot = format!("/runs/{A}/snapshot.json");
        let hits = || {
            (0..3)
                .filter(|i| {
                    commands(&root, A, &format!("{OLD}{i}"))
                        .text
                        .contains("A HIT")
                })
                .count()
        };
        let open = |when: &str| {
            for p in [&address, &snapshot] {
                assert!(site.get(p).contains(OLD), "{when}: {published} {p}");
            }
            assert_eq!(hits(), 3, "{when}: {published}");
        };
        open("control");
        let left = root.join(FAMILY).join(format!("couple_{A}_XEN7.tsv"));
        put(&left, "x");
        for (path, text) in answers_of(&site, A) {
            assert!(!text.contains(OLD), "{published} {path}: {text}");
        }
        assert_eq!(hits(), 0, "{published}");
        // What is not held stays: A's own ranking, and all of C.
        for p in [&address, &snapshot] {
            assert!(site.get(p).contains(RANKED), "{published} {p}");
        }
        assert!(commands(&root, A, RANKED).text.contains("A HIT"));
        let own = format!("/runs/{C}/{C}_search_index.json");
        assert!(site.get(&own).contains(OWN));
        if !published {
            let whole = fs::read_to_string(&index).unwrap();
            let query = || {
                let args = ["report", "index", "query", "--index"];
                let done = Command::new(OG)
                    .args(args)
                    .args([path(&index), &format!("{OLD}0")])
                    .output()
                    .unwrap();
                (done.status.success(), done.stdout)
            };
            put(&index, &whole[..whole.len() - 1]);
            let text = site.get(&address);
            assert!(text.starts_with("HTTP/1.1 404 "), "{text}");
            assert!(!text.contains(OLD) && !site.get(&snapshot).contains(OLD));
            assert_eq!(query(), (false, Vec::new()));
            put(&index, &whole);
        }
        fs::remove_file(&left).unwrap();
        open("the couple's file is gone");
        drop(site);
        let _ = fs::remove_dir_all(&work);
    }
}

/// `og report render --summary` for a copy somewhere else, as the publisher
/// asks it: the family folders are those of `--results-root`, and `--json`
/// writes the summary without the held part. A detached record stays as it is.
#[test]
fn a_saved_summary_is_rendered_without_what_is_held_now() {
    let (work, root) = start("again");
    check(&root.join(FAMILY), "mismatch", "ok", true);
    let copy = work.join("task").join(K);
    fs::create_dir_all(&copy).unwrap();
    let saved = root.join(K).join("summary.json");
    let out = work.join("out");
    fs::create_dir(&out).unwrap();
    let run = |more: &[&str]| {
        let (txt, json) = (out.join("r.txt"), out.join("s.json"));
        let base = [
            "report",
            "render",
            "--summary",
            path(&saved),
            "-o",
            path(&txt),
        ];
        let mut args = base.to_vec();
        args.extend(more);
        if more[0] != "--detached" {
            args.extend(["--json", path(&json)]);
        }
        og(&args);
        let json = fs::read_to_string(json).unwrap_or_default();
        fs::read_to_string(txt).unwrap() + &json
    };
    assert!(run(&["--detached"]).contains(RANKED));
    let own = root.join(K);
    let text = run(&["--sample-dir", path(&own)]);
    assert!(!text.contains(RANKED) && text.contains(REFUSED), "{text}");
    let text = run(&["--sample-dir", path(&copy), "--results-root", path(&root)]);
    assert!(!text.contains(RANKED) && text.contains(REFUSED), "{text}");
    let text = run(&["--sample-dir", path(&copy)]);
    assert!(text.contains(RANKED), "control: no family beside the copy");
    // Collecting asks the families beside the sample's own folder, so another
    // folder for them is refused before anything is written.
    let task = work.join("collect").join(K);
    put(
        task.join(format!("exomiser/{K}_exomiser_top.tsv")),
        &ranking(RANKED),
    );
    let (json, html) = (out.join("two.json"), out.join("two.html"));
    let more: [&[&str]; 2] = [&["--json", path(&json)], &[]];
    for more in more {
        let done = Command::new(OG)
            .args(["report", "render", "--sample", K, "--sample-dir"])
            .args([path(&task), "--results-root", path(&root)])
            .args(["-o", path(&html)])
            .args(more)
            .output()
            .unwrap();
        assert_eq!(done.status.code(), Some(2), "{done:?}");
        let says = String::from_utf8_lossy(&done.stderr).into_owned();
        assert!(
            says.contains("--results-root goes with --summary"),
            "{says}"
        );
        assert!(!json.exists() && !html.exists() && !task.join("summary.json").exists());
    }
    // A folder of all results that is not there says nothing about a family.
    for root in [work.join("none"), saved.clone()] {
        let (txt, json) = (out.join("no.txt"), out.join("no.json"));
        let done = Command::new(OG)
            .args(["report", "render", "--summary", path(&saved)])
            .args(["--sample-dir", path(&copy), "--results-root", path(&root)])
            .args(["-o", path(&txt), "--json", path(&json)])
            .output()
            .unwrap();
        assert_eq!(done.status.code(), Some(2), "{done:?}");
        let says = String::from_utf8_lossy(&done.stderr).into_owned();
        assert!(says.contains("is not a readable folder"), "{says}");
        assert!(!txt.exists() && !json.exists());
    }
    assert!(
        fs::read_to_string(&saved).unwrap().contains(RANKED),
        "the source is not changed"
    );
    let _ = fs::remove_dir_all(&work);
}

/// Step 48 checks a family again without a new run of step 38, so the refusal
/// of the check before is still in the folder when the next one passes.
#[test]
fn a_check_that_passes_after_a_refusal_opens_the_results_again() {
    let (work, root) = start("checked-again");
    let f = root.join(FAMILY);
    let samples = work.join("family.samples.tsv");
    let mut t = "#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n".to_owned();
    for (s, het, depth) in [(A, 150, "0.1"), (B, 0, "15"), (K, 0, "15")] {
        t += &format!("f\t{s}\t30\t0.01\t350\t{het}\t200\t40\t{depth}\n");
    }
    put(&samples, &t);
    // the relatedness of the mother and the child, as somalier measures it
    let checked = |relatedness: &str, ibs0: u32| {
        let pairs = work.join("family.pairs.tsv");
        put(
            &pairs,
            &format!(
                "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n{A}\t{B}\t0.0\t1000\t5000\t14000\n\
                 {A}\t{K}\t{relatedness}\t{ibs0}\t5000\t14000\n{B}\t{K}\t0.5\t0\t5000\t14000\n"
            ),
        );
        let done = Command::new(OG)
            .args(["family", "check", "--members"])
            .arg(f.join("members.tsv"))
            .arg("--pairs")
            .arg(&pairs)
            .arg("--samples")
            .arg(&samples)
            .arg("--out")
            .arg(f.join("relationships.tsv"))
            .arg("--sex-out")
            .arg(f.join("sex_check.tsv"))
            .arg("--refused-report")
            .arg(f.join("family_report.md"))
            .output()
            .unwrap();
        done.status.code().unwrap()
    };
    let look = |want: Want| {
        let new: Vec<(&str, Said)> = [A, K, C]
            .map(|s| (s, render(&root, s, &work.join("new"), &[])))
            .into();
        let said: Vec<(&str, Said)> = [(A, COUPLE), (K, RANKED), (C, OWN)]
            .map(|(s, gene)| (s, commands(&root, s, gene)))
            .into();
        let mcp = mcp(&work, &root);
        let mut bad = problems(want, &new, &said, &BTreeMap::new(), &mcp.text);
        // The page alone: `render` gives the summary, the text and the index with it.
        for (s, gene) in [(A, COUPLE), (K, RANKED)] {
            let page = fs::read_to_string(work.join(format!("new/{s}_report.html"))).unwrap();
            if page.contains(gene) != (want == Want::Shown) {
                bad.push(format!("the new HTML report of {s}: result"));
            }
        }
        bad
    };
    assert_eq!(checked("0.0", 1000), 1, "the mother is not the child's");
    assert_eq!(look(Want::Refused), Vec::<String>::new(), "refused");
    assert_eq!(checked("0.5", 0), 0, "the right samples");
    assert_eq!(look(Want::Shown), Vec::<String>::new(), "passed");
    let _ = fs::remove_dir_all(&work);
}
