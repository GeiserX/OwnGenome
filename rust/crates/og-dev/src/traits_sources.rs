//! `og dev traits-sources`: the sources of the curated traits panel
//! (`assets/traits.tsv`, step 42) against the reference and the public
//! records it was curated from.
//!
//! ```text
//! og dev traits-sources [--table TABLE] [--fasta FASTA [--min-fasta-rows N]] [--online]
//! ```
//!
//! - `--fasta` reads each row's base from FASTA through its `.fai` and
//!   names every row whose `ref` differs. Rows on a contig the FASTA lacks
//!   are not checked; fewer than `--min-fasta-rows` (default 1) checked rows
//!   is a failure, so a FASTA with none of the table's contigs cannot pass.
//! - `--online` looks every PubMed id up in PubMed (NCBI E-utilities) and
//!   every rsID up in dbSNP (NCBI Variation Services), with curl: an id
//!   that does not resolve, an rsID that is merged or withdrawn, or one
//!   whose GRCh38 position, reference base or alleles differ from the row
//!   is a failure. A 429, a 5xx or no answer is retried with a backoff
//!   that honours Retry-After, up to three minutes of waiting per run; if
//!   NCBI is still unavailable the failure says so, with the status.
//!
//! Exit 0 when every check passed, 1 when one failed, 2 for a refused
//! command line. The table's schema is `og traits check`'s to judge; run it
//! first. This was the `--fasta` and `--online` part of
//! `tests/test_traits_table.py`.

use std::collections::BTreeSet;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::time::Duration;

use pycompat::json::{Value, loads};
use pycompat::value::truthy;

const USAGE: &str = "usage: og dev traits-sources [--table TABLE] [--fasta FASTA [--min-fasta-rows N]] [--online]\n";
const TABLE: &str = "assets/traits.tsv";
const PUBMED: &str =
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=";
const DBSNP: &str = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/";

/// One row of the table: the columns these checks read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub chrom: String,
    pub pos: u64,
    pub rsid: String,
    pub ref_: String,
    pub alt: String,
    pub pmids: String,
}

/// The rows of a traits table: `#` lines and blank lines skipped, the
/// first other line the header.
fn read_table(text: &str) -> Result<Vec<Row>, String> {
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.starts_with('#') && !l.trim().is_empty());
    let Some((_, header)) = lines.next() else {
        return Err("no header line".into());
    };
    let header: Vec<&str> = header.split('\t').collect();
    let col = |name: &str| {
        header
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| format!("no {name} column"))
    };
    let [chrom, pos, rsid, ref_, alt, pmids] =
        ["chrom", "pos", "rsid", "ref", "alt", "pmids"].map(col);
    let (chrom, pos, rsid, ref_, alt, pmids) = (chrom?, pos?, rsid?, ref_?, alt?, pmids?);
    lines
        .map(|(i, l)| {
            let c: Vec<&str> = l.split('\t').collect();
            let get = |k: usize| c.get(k).copied().unwrap_or("").to_owned();
            Ok(Row {
                chrom: get(chrom),
                pos: get(pos)
                    .parse()
                    .map_err(|_| format!("line {}: pos '{}' is not a number", i + 1, get(pos)))?,
                rsid: get(rsid),
                ref_: get(ref_),
                alt: get(alt),
                pmids: get(pmids),
            })
        })
        .collect()
}

/// (problems, rows checked) of the reference bases against FASTA, read
/// through its `.fai`.
fn fasta_errors(fasta: &Path, rows: &[Row]) -> Result<(Vec<String>, usize), String> {
    let fai_path = format!("{}.fai", fasta.display());
    let fai = std::fs::read_to_string(&fai_path).map_err(|e| format!("{fai_path}: {e}"))?;
    let mut index = std::collections::HashMap::new();
    for l in fai.lines().filter(|l| !l.is_empty()) {
        let c: Vec<&str> = l.split('\t').collect();
        let num = |k: usize| -> Result<u64, String> {
            c.get(k)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| format!("{fai_path}: not a .fai line: {l}"))
        };
        index.insert(c[0], (num(1)?, num(2)?, num(3)?, num(4)?));
    }
    let mut fh = std::fs::File::open(fasta).map_err(|e| format!("{}: {e}", fasta.display()))?;
    let (mut errs, mut checked) = (Vec::new(), 0);
    for r in rows {
        let Some(&(length, offset, bases, width)) = index.get(r.chrom.as_str()) else {
            continue;
        };
        checked += 1;
        let i = r.pos.checked_sub(1).ok_or("pos 0")?;
        let got = if i >= length || bases == 0 {
            "past the end of the contig".to_owned()
        } else {
            let mut b = [0u8];
            fh.seek(SeekFrom::Start(offset + (i / bases) * width + i % bases))
                .and_then(|_| fh.read_exact(&mut b))
                .map_err(|e| format!("{}: {e}", fasta.display()))?;
            (b[0].to_ascii_uppercase() as char).to_string()
        };
        if got != r.ref_ {
            errs.push(format!(
                "{} {}:{}: table ref {}, FASTA {got}",
                r.rsid, r.chrom, r.pos, r.ref_
            ));
        }
    }
    Ok((errs, checked))
}

fn field<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(key),
        _ => None,
    }
}

fn text(v: Option<&Value>) -> String {
    match v {
        Some(Value::Str(s)) => s.clone(),
        Some(Value::Int(i)) => i.to_string(),
        Some(Value::Null) | None => String::new(),
        Some(other) => format!("{other:?}"),
    }
}

/// The sorted, distinct PubMed ids of the table.
pub fn pmids(rows: &[Row]) -> Vec<String> {
    let ids: BTreeSet<(u64, String)> = rows
        .iter()
        .flat_map(|r| r.pmids.split(','))
        .map(str::trim)
        .filter(|p| !p.is_empty())
        .map(|p| (p.parse().unwrap_or(u64::MAX), p.to_owned()))
        .collect();
    ids.into_iter().map(|(_, p)| p).collect()
}

/// The PubMed ids that do not resolve in an esummary answer.
fn pubmed_errors(answer: &Value, ids: &[String]) -> Vec<String> {
    let result = field(answer, "result");
    ids.iter()
        .filter_map(|p| {
            let rec = result.and_then(|r| field(r, p));
            let error = rec.and_then(|r| field(r, "error"));
            let titled = rec.and_then(|r| field(r, "title")).is_some_and(truthy);
            (error.is_some() || !titled).then(|| {
                let why = if error.is_some() {
                    text(error)
                } else {
                    "no record".into()
                };
                format!("PMID {p} does not resolve in PubMed ({why})")
            })
        })
        .collect()
}

/// `NC_000001` to `NC_000022` as `chr1` to `chr22`.
fn contig(seq_id: &str) -> String {
    let acc = seq_id.split('.').next().unwrap_or(seq_id);
    acc.strip_prefix("NC_0000")
        .and_then(|n| n.parse::<u32>().ok())
        .filter(|n| (1..=22).contains(n) && acc.len() == 9)
        .map_or_else(|| seq_id.to_owned(), |n| format!("chr{n}"))
}

/// What is wrong with a row against its dbSNP record, if anything.
fn dbsnp_error(r: &Row, snp: &Value) -> Option<String> {
    let Some(psd) = field(snp, "primary_snapshot_data").filter(|v| truthy(v)) else {
        return Some(format!(
            "{}: not a current dbSNP record (merged or withdrawn)",
            r.rsid
        ));
    };
    let placements = match field(psd, "placements_with_allele") {
        Some(Value::Array(a)) => a.as_slice(),
        _ => &[],
    };
    let grch38 = |pl: &&Value| {
        let first = match field(pl, "placement_annot")
            .and_then(|a| field(a, "seq_id_traits_by_assembly"))
        {
            Some(Value::Array(t)) => t.first(),
            _ => None,
        };
        field(pl, "is_ptlp").is_some_and(truthy)
            && first
                .and_then(|t| field(t, "assembly_name"))
                .is_some_and(|n| matches!(n, Value::Str(s) if s.starts_with("GRCh38")))
    };
    let Some(place) = placements.iter().find(grch38) else {
        return Some(format!("{}: no GRCh38 placement in dbSNP", r.rsid));
    };
    let spdi: Vec<&Value> = match field(place, "alleles") {
        Some(Value::Array(a)) => a
            .iter()
            .filter_map(|a| field(a, "allele").and_then(|x| field(x, "spdi")))
            .collect(),
        _ => vec![],
    };
    let Some(first) = spdi.first() else {
        return Some(format!("{}: no allele in dbSNP's GRCh38 placement", r.rsid));
    };
    let chrom = contig(&text(field(place, "seq_id")));
    let pos = match field(first, "position") {
        Some(Value::Int(p)) => p + 1,
        _ => return Some(format!("{}: dbSNP's allele has no position", r.rsid)),
    };
    let ref_ = text(field(first, "deleted_sequence"));
    let alts: BTreeSet<String> = spdi
        .iter()
        .map(|s| {
            (
                text(field(s, "deleted_sequence")),
                text(field(s, "inserted_sequence")),
            )
        })
        .filter(|(d, i)| d != i)
        .map(|(_, i)| i)
        .collect();
    if (chrom.as_str(), pos, ref_.as_str())
        != (r.chrom.as_str(), i128::from(r.pos), r.ref_.as_str())
    {
        Some(format!(
            "{}: table {}:{} {}, dbSNP GRCh38 {chrom}:{pos} {ref_}",
            r.rsid, r.chrom, r.pos, r.ref_
        ))
    } else if !alts.contains(&r.alt) {
        Some(format!(
            "{}: alt {} is not one of dbSNP's alleles {alts:?}",
            r.rsid, r.alt
        ))
    } else {
        None
    }
}

/// A JSON answer by HTTP GET.
pub type Fetch<'a> = dyn FnMut(&str) -> Result<Value, String> + 'a;

/// Problems with the sources: PubMed ids that do not resolve, and rsIDs
/// whose GRCh38 placement, reference base or alleles differ from dbSNP's.
/// `pause` is the wait between two dbSNP requests (NCBI allows three a
/// second without a key).
fn online_errors(
    rows: &[Row],
    get: &mut Fetch<'_>,
    pause: Duration,
    out: &mut dyn Write,
) -> Vec<String> {
    let ids = pmids(rows);
    let mut errs = match get(&format!("{PUBMED}{}", ids.join(","))) {
        Ok(answer) => pubmed_errors(&answer, &ids),
        Err(e) => vec![format!("lookup failed: {e}")],
    };
    let _ = writeln!(out, "  {} PubMed ids looked up", ids.len());
    for r in rows {
        if !errs
            .last()
            .is_some_and(|e| e.contains("waiting limit reached"))
        {
            std::thread::sleep(pause);
        }
        let id = r.rsid.strip_prefix("rs").unwrap_or(&r.rsid);
        match get(&format!("{DBSNP}{id}")) {
            Ok(snp) => errs.extend(dbsnp_error(r, &snp)),
            Err(e) => errs.push(format!("{}: dbSNP lookup failed: {e}", r.rsid)),
        }
    }
    let _ = writeln!(out, "  {} rsIDs looked up in dbSNP", rows.len());
    let down = errs.iter().filter(|e| e.contains(UNAVAILABLE)).count();
    if down > 0 {
        errs.insert(
            0,
            format!(
                "{UNAVAILABLE}: {down} of {} lookups got no answer after retries \
                 (NCBI outage, not a table error); rerun when NCBI answers",
                rows.len() + 1
            ),
        );
    }
    errs
}

/// The longest `--online` waits for NCBI over the whole run. A short
/// outage is waited out; a long one still ends the run in minutes.
const NCBI_WAIT: Duration = Duration::from_secs(180);
/// The longest one curl GET may take before timing out.
const CURL_MAX_TIME: Duration = Duration::from_secs(60);
/// Tries per request while NCBI answers 429 or 5xx, or does not answer.
const NCBI_TRIES: u32 = 6;
/// How each error starts when NCBI stayed unavailable after the retries.
const UNAVAILABLE: &str = "NCBI unavailable";

/// One GET: the HTTP status, the Retry-After seconds and the body, or an
/// error when no HTTP answer came (a timeout, a refused connection).
type Answer = Result<(u16, Option<u64>, String), String>;

/// GET `url` once with curl, capped at `max_time`. `extra` goes before the URL (tests only).
fn curl_answer(url: &str, max_time: Duration, extra: &[&str]) -> Answer {
    let secs = max_time.min(CURL_MAX_TIME).as_secs_f64().max(0.001);
    let timeout = format!("{secs:.3}");
    let o = std::process::Command::new("curl")
        .args(["-sS", "-D", "-", "--max-time", &timeout])
        .args(extra)
        .arg(url)
        .output()
        .map_err(|e| format!("curl: {e}"))?;
    if !o.status.success() {
        let e = String::from_utf8_lossy(&o.stderr).trim().to_owned();
        return Err(if e.is_empty() {
            format!("curl: {}", o.status)
        } else {
            e
        });
    }
    split_answer(&String::from_utf8_lossy(&o.stdout))
}

/// Split curl's `-D -` output into the last header block's status and
/// Retry-After (seconds only), and the body.
fn split_answer(raw: &str) -> Answer {
    let (mut head, mut rest) = (None, raw);
    while rest.starts_with("HTTP/") {
        let (h, body) = rest
            .split_once("\r\n\r\n")
            .or_else(|| rest.split_once("\n\n"))
            .unwrap_or((rest, ""));
        (head, rest) = (Some(h), body);
    }
    let head = head.ok_or("no HTTP status in curl's answer")?;
    let status = head
        .split_whitespace()
        .nth(1)
        .and_then(|c| c.parse().ok())
        .ok_or_else(|| {
            format!(
                "bad HTTP status line: {}",
                head.lines().next().unwrap_or("")
            )
        })?;
    let retry_after = head.lines().find_map(|l| {
        let (k, v) = l.split_once(':')?;
        k.trim()
            .eq_ignore_ascii_case("retry-after")
            .then(|| v.trim().parse().ok())?
    });
    Ok((status, retry_after, rest.to_owned()))
}

/// A JSON fetch that retries `get` on 429, 5xx and no answer, waiting 2,
/// 4, 8, 16 then 32 s, or the Retry-After seconds, within one shared
/// `wait` deadline covering both request time and backoff across every
/// request it makes. Each request's timeout is capped by the remaining
/// time; once the deadline expires, no further requests are dispatched.
/// Any other 4xx and a body that is not JSON fail at once. After the
/// retries or deadline the error starts with [`UNAVAILABLE`].
fn retrying<'a>(
    mut get: impl FnMut(&str, Duration) -> Answer + 'a,
    mut sleep: impl FnMut(Duration) + 'a,
    mut elapsed: impl FnMut() -> Duration + 'a,
    wait: Duration,
) -> impl FnMut(&str) -> Result<Value, String> + 'a {
    move |url| {
        let mut tries = 0;
        loop {
            let rem = wait.saturating_sub(elapsed());
            if rem.is_zero() {
                return Err(format!(
                    "{UNAVAILABLE}: waiting limit reached before request ({url})"
                ));
            }
            tries += 1;
            let (why, after) = match get(url, rem.min(CURL_MAX_TIME)) {
                Ok((200..=299, _, body)) => {
                    return loads(&body).map_err(|e| format!("{url}: not JSON: {e:?}"));
                }
                Ok((code @ (429 | 500..=599), after, _)) => (format!("HTTP {code}"), after),
                Ok((code, _, _)) => return Err(format!("{url}: HTTP {code}")),
                Err(e) => (e, None),
            };
            let rem = wait.saturating_sub(elapsed());
            let delay = after.map_or(Duration::from_secs(1 << tries), Duration::from_secs);
            if tries == NCBI_TRIES || rem.is_zero() || delay >= rem {
                return Err(format!(
                    "{UNAVAILABLE}: {why} on {tries} {} ({url})",
                    if tries == 1 { "try" } else { "tries" }
                ));
            }
            sleep(delay);
        }
    }
}

struct Opts {
    table: String,
    fasta: Option<String>,
    min_fasta_rows: usize,
    online: bool,
}

fn parse(args: &[String]) -> Result<Opts, String> {
    let mut o = Opts {
        table: TABLE.into(),
        fasta: None,
        min_fasta_rows: 1,
        online: false,
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = |name: &str| {
            it.next()
                .cloned()
                .ok_or_else(|| format!("argument {name}: expected one argument"))
        };
        match a.as_str() {
            "--table" => o.table = value("--table")?,
            "--fasta" => o.fasta = Some(value("--fasta")?),
            "--min-fasta-rows" => {
                let v = value("--min-fasta-rows")?;
                o.min_fasta_rows = v
                    .parse()
                    .map_err(|_| format!("argument --min-fasta-rows: invalid int value: '{v}'"))?;
            }
            "--online" => o.online = true,
            other => return Err(format!("unrecognized arguments: {other}")),
        }
    }
    if o.fasta.is_none() && !o.online {
        return Err("nothing to check: give --fasta, --online or both".into());
    }
    Ok(o)
}

/// `og dev traits-sources ARGS`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        let _ = out.write_all(USAGE.as_bytes());
        return 0;
    }
    let o = match parse(args) {
        Ok(o) => o,
        Err(e) => {
            let _ = writeln!(err, "{USAGE}og dev traits-sources: error: {e}");
            return 2;
        }
    };
    let rows = match std::fs::read_to_string(&o.table)
        .map_err(|e| e.to_string())
        .and_then(|t| read_table(&t))
    {
        Ok(r) => r,
        Err(e) => {
            let _ = writeln!(err, "ERROR: {}: {e}", o.table);
            return 1;
        }
    };
    let mut fails = 0usize;
    let mut check = |out: &mut dyn Write, desc: &str, problems: &[String]| {
        if problems.is_empty() {
            let _ = writeln!(out, "[PASS] {desc}");
        } else {
            fails += 1;
            let _ = writeln!(out, "[FAIL] {desc}");
            for p in problems {
                let _ = writeln!(out, "  {p}");
            }
        }
    };
    if let Some(fasta) = &o.fasta {
        match fasta_errors(Path::new(fasta), &rows) {
            Ok((errs, n)) => {
                let _ = writeln!(
                    out,
                    "  ref checked against {fasta}: {n} rows (the others are on contigs it lacks)"
                );
                check(
                    out,
                    &format!("every reference base matches the FASTA ({n} rows checked)"),
                    &errs,
                );
                let few = (n < o.min_fasta_rows)
                    .then(|| format!("only {n} rows were checked"))
                    .into_iter()
                    .collect::<Vec<_>>();
                check(
                    out,
                    &format!(
                        "at least {} rows were checked against the FASTA",
                        o.min_fasta_rows
                    ),
                    &few,
                );
            }
            Err(e) => check(out, "the FASTA could be read", &[e]),
        }
    }
    if o.online {
        let start = std::time::Instant::now();
        let mut get = retrying(
            |u, timeout| curl_answer(u, timeout, &[]),
            std::thread::sleep,
            move || start.elapsed(),
            NCBI_WAIT,
        );
        let errs = online_errors(&rows, &mut get, Duration::from_millis(400), out);
        check(
            out,
            "every PMID resolves and every rsID matches dbSNP's GRCh38 record",
            &errs,
        );
    }
    let _ = writeln!(
        out,
        "\nRESULT: {}",
        if fails == 0 {
            "ALL PASS".to_owned()
        } else {
            format!("{fails} FAILED")
        }
    );
    u8::from(fails > 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

    fn shipped() -> Vec<Row> {
        read_table(&std::fs::read_to_string(format!("{REPO}/{TABLE}")).unwrap()).unwrap()
    }

    fn scratch(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-traits-sources-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// The test FASTA's chr2 length, and where the lactase row's base sits
    /// in it: line 3, column 5, so the check must use the .fai's line width.
    const LEN: u64 = 150;
    const POS: u64 = 125;

    /// A 150-base chr2 (60 bases a line, as its .fai says), N everywhere but
    /// the lactase row's base at POS, and the lactase row moved to POS. No
    /// test writes a chromosome; the e2e case traits-panel-1 checks the real
    /// coordinates against the real reference.
    fn lactase_fasta(d: &Path) -> (PathBuf, Row) {
        let lct = shipped()
            .into_iter()
            .find(|r| r.rsid == "rs4988235")
            .unwrap();
        let lct = Row { pos: POS, ..lct };
        let mut seq = vec![b'N'; usize::try_from(LEN).unwrap()];
        seq[usize::try_from(POS - 1).unwrap()] = lct.ref_.as_bytes()[0];
        let body: Vec<u8> = seq
            .chunks(60)
            .flat_map(|c| c.iter().copied().chain([b'\n']))
            .collect();
        let fa = d.join("ref.fasta");
        std::fs::write(&fa, [b">chr2\n".as_slice(), &body].concat()).unwrap();
        std::fs::write(d.join("ref.fasta.fai"), format!("chr2\t{LEN}\t6\t60\t61\n")).unwrap();
        (fa, lct)
    }

    #[test]
    fn the_test_fasta_is_small() {
        let d = scratch("small");
        let (fa, _) = lactase_fasta(&d);
        let size = std::fs::metadata(&fa).unwrap().len();
        assert!(size < 4096, "{size} bytes");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn fasta_check_reads_exactly_the_row_position_and_stops_at_the_contig_end() {
        let d = scratch("exact");
        let (fa, lct) = lactase_fasta(&d);
        let at = |pos: u64| Row { pos, ..lct.clone() };
        let want = |pos: u64, got: &str| {
            vec![format!(
                "rs4988235 chr2:{pos}: table ref {}, FASTA {got}",
                lct.ref_
            )]
        };
        // One base either side holds N: an offset off by one fails.
        for pos in [POS - 1, POS + 1] {
            assert_eq!(fasta_errors(&fa, &[at(pos)]).unwrap(), (want(pos, "N"), 1));
        }
        // The last base reads; one past the declared contig does not.
        assert_eq!(fasta_errors(&fa, &[at(LEN)]).unwrap(), (want(LEN, "N"), 1));
        assert_eq!(
            fasta_errors(&fa, &[at(LEN + 1)]).unwrap(),
            (want(LEN + 1, "past the end of the contig"), 1)
        );
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn the_shipped_table_reads() {
        let rows = shipped();
        assert!(rows.len() >= 30, "{}", rows.len());
        assert!(
            rows.iter()
                .all(|r| r.rsid.starts_with("rs") && !r.pmids.is_empty())
        );
    }

    #[test]
    fn fasta_check_the_right_base_passes() {
        let d = scratch("right");
        let (fa, lct) = lactase_fasta(&d);
        assert_eq!(fasta_errors(&fa, &[lct]).unwrap(), (vec![], 1));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn fasta_check_control_a_planted_wrong_base_fails_naming_the_row() {
        let d = scratch("wrong");
        let (fa, lct) = lactase_fasta(&d);
        let other = ["A", "C", "G", "T"]
            .into_iter()
            .find(|b| *b != lct.ref_)
            .unwrap();
        let wrong = Row {
            ref_: other.into(),
            ..lct.clone()
        };
        let (errs, n) = fasta_errors(&fa, &[wrong]).unwrap();
        assert_eq!(n, 1);
        assert_eq!(
            errs,
            [format!(
                "rs4988235 chr2:{}: table ref {other}, FASTA {}",
                lct.pos, lct.ref_
            )]
        );
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn fasta_check_a_row_on_a_contig_the_fasta_lacks_is_not_checked() {
        let d = scratch("contig");
        let (fa, _) = lactase_fasta(&d);
        let other = shipped().into_iter().find(|r| r.chrom != "chr2").unwrap();
        assert_eq!(fasta_errors(&fa, &[other]).unwrap(), (vec![], 0));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn the_command_line_fails_on_a_wrong_base_and_too_few_rows() {
        let d = scratch("cli");
        let (fa, lct) = lactase_fasta(&d);
        let fa = fa.to_string_lossy().into_owned();
        // The shipped table without its other chr2 rows: one row on the
        // FASTA's contig, moved to the test FASTA's POS, every other row on a
        // contig it lacks. With `wrong`, the lactase row's ref is that base.
        let pos = POS.to_string();
        let text = std::fs::read_to_string(format!("{REPO}/{TABLE}")).unwrap();
        let write = |name: &str, wrong: Option<&str>| {
            let kept: String = text
                .lines()
                .filter_map(|l| {
                    let mut c: Vec<&str> = l.split('\t').collect();
                    let lactase = c.get(2) == Some(&"rs4988235");
                    if c.first() == Some(&"chr2") && !lactase {
                        return None;
                    }
                    if lactase {
                        c[1] = &pos;
                    }
                    if let (true, Some(w)) = (lactase, wrong) {
                        c[4] = w;
                    }
                    Some(c.join("\t") + "\n")
                })
                .collect();
            let p = d.join(name);
            std::fs::write(&p, kept).unwrap();
            p.to_string_lossy().into_owned()
        };
        let table = write("one.tsv", None);
        let run = |args: &[&str]| {
            let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let code = cli(&args, &mut out, &mut err);
            (
                code,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        };
        let (code, out, _) = run(&["--table", &table, "--fasta", &fa]);
        assert_eq!(code, 0, "{out}");
        assert!(
            out.contains(&format!("ref checked against {fa}: 1 rows")),
            "{out}"
        );
        let (code, out, _) = run(&["--table", &table, "--fasta", &fa, "--min-fasta-rows", "2"]);
        assert_eq!(code, 1, "{out}");
        assert!(out.contains("only 1 rows were checked"), "{out}");
        let wrong = if lct.ref_ == "C" { "T" } else { "C" };
        let planted = write("planted.tsv", Some(wrong));
        let (code, out, _) = run(&["--table", &planted, "--fasta", &fa]);
        assert_eq!(code, 1, "{out}");
        assert!(
            out.contains(&format!(
                "rs4988235 chr2:{}: table ref {wrong}, FASTA {}",
                lct.pos, lct.ref_
            )),
            "{out}"
        );
        assert!(out.contains("RESULT: 1 FAILED"), "{out}");
        let (code, _, err) = run(&["--table", &table]);
        assert_eq!(code, 2);
        assert!(err.contains("nothing to check"), "{err}");
        let (code, _, err) = run(&["--fasta", &fa, "--bogus"]);
        assert_eq!(code, 2);
        assert!(err.contains("unrecognized arguments: --bogus"), "{err}");
        let _ = std::fs::remove_dir_all(&d);
    }

    fn row(chrom: &str, pos: u64, ref_: &str, alt: &str) -> Row {
        Row {
            chrom: chrom.into(),
            pos,
            rsid: "rs1801133".into(),
            ref_: ref_.into(),
            alt: alt.into(),
            pmids: "7647779".into(),
        }
    }

    /// A dbSNP refsnp answer with one GRCh38 placement (0-based position)
    /// and one GRCh37 placement before it.
    fn snp(seq_id: &str, pos0: i64, del: &str, ins: &[&str]) -> Value {
        snp_on("GRCh38.p14", seq_id, pos0, del, ins)
    }

    fn snp_on(assembly: &str, seq_id: &str, pos0: i64, del: &str, ins: &[&str]) -> Value {
        let alleles: Vec<String> = [del]
            .iter()
            .chain(ins)
            .map(|i| {
                format!(
                    r#"{{"allele": {{"spdi": {{"seq_id": "{seq_id}", "position": {pos0}, "deleted_sequence": "{del}", "inserted_sequence": "{i}"}}}}}}"#
                )
            })
            .collect();
        loads(&format!(
            r#"{{"primary_snapshot_data": {{"placements_with_allele": [
              {{"seq_id": "NC_000001.10", "is_ptlp": false, "placement_annot": {{"seq_id_traits_by_assembly": [{{"assembly_name": "GRCh37.p13"}}]}}, "alleles": []}},
              {{"seq_id": "{seq_id}", "is_ptlp": true, "placement_annot": {{"seq_id_traits_by_assembly": [{{"assembly_name": "{assembly}"}}]}}, "alleles": [{}]}}]}}}}"#,
            alleles.join(", ")
        ))
        .unwrap()
    }

    #[test]
    fn dbsnp_a_matching_record_passes() {
        let s = snp("NC_000001.11", 11_796_320, "G", &["A"]);
        assert_eq!(dbsnp_error(&row("chr1", 11_796_321, "G", "A"), &s), None);
    }

    #[test]
    fn dbsnp_controls_another_position_base_or_allele_fails() {
        let s = snp("NC_000001.11", 11_796_320, "G", &["A"]);
        assert_eq!(
            dbsnp_error(&row("chr1", 11_796_322, "G", "A"), &s).as_deref(),
            Some("rs1801133: table chr1:11796322 G, dbSNP GRCh38 chr1:11796321 G")
        );
        assert!(dbsnp_error(&row("chr1", 11_796_321, "C", "A"), &s).is_some());
        assert_eq!(
            dbsnp_error(&row("chr1", 11_796_321, "G", "T"), &s).as_deref(),
            Some("rs1801133: alt T is not one of dbSNP's alleles {\"A\"}")
        );
        let merged = loads(r#"{"merged_snapshot_data": {}}"#).unwrap();
        assert_eq!(
            dbsnp_error(&row("chr1", 1, "G", "A"), &merged).as_deref(),
            Some("rs1801133: not a current dbSNP record (merged or withdrawn)")
        );
        let only37 = snp_on("GRCh37.p13", "NC_000001.10", 11_856_377, "G", &["A"]);
        assert_eq!(
            dbsnp_error(&row("chr1", 1, "G", "A"), &only37).as_deref(),
            Some("rs1801133: no GRCh38 placement in dbSNP")
        );
    }

    #[test]
    fn contigs_are_named_as_the_table_names_them() {
        assert_eq!(contig("NC_000001.11"), "chr1");
        assert_eq!(contig("NC_000022.11"), "chr22");
        assert_eq!(contig("NC_000023.11"), "NC_000023.11");
        assert_eq!(contig("NT_187361.1"), "NT_187361.1");
    }

    #[test]
    fn pubmed_an_id_without_a_record_or_with_an_error_fails() {
        let answer = loads(
            r#"{"result": {"uids": ["7647779", "99999999"], "7647779": {"title": "A candidate genetic risk factor"},
                "99999999": {"uid": "99999999", "error": "cannot get document summary"}}}"#,
        )
        .unwrap();
        let ids = vec!["7647779".to_owned(), "99999999".into(), "123".into()];
        assert_eq!(
            pubmed_errors(&answer, &ids),
            [
                "PMID 99999999 does not resolve in PubMed (cannot get document summary)",
                "PMID 123 does not resolve in PubMed (no record)"
            ]
        );
    }

    #[test]
    fn online_asks_pubmed_once_and_dbsnp_per_row() {
        let rows = vec![
            row("chr1", 11_796_321, "G", "A"),
            Row {
                rsid: "rs671".into(),
                pmids: "99999999,7647779".into(),
                ..row("chr12", 111_803_962, "G", "A")
            },
        ];
        let mut asked = Vec::new();
        let mut get = |url: &str| -> Result<Value, String> {
            asked.push(url.to_owned());
            if url.starts_with(PUBMED) {
                return loads(r#"{"result": {"7647779": {"title": "t"}}}"#)
                    .map_err(|e| format!("{e:?}"));
            }
            if url.ends_with("/671") {
                return Err("timeout".into());
            }
            Ok(snp("NC_000001.11", 11_796_320, "G", &["A"]))
        };
        let mut out = Vec::new();
        let errs = online_errors(&rows, &mut get, Duration::ZERO, &mut out);
        assert_eq!(
            errs,
            [
                "PMID 99999999 does not resolve in PubMed (no record)",
                "rs671: dbSNP lookup failed: timeout"
            ]
        );
        assert_eq!(asked[0], format!("{PUBMED}7647779,99999999"));
        assert_eq!(
            &asked[1..],
            [format!("{DBSNP}1801133"), format!("{DBSNP}671")]
        );
        let out = String::from_utf8(out).unwrap();
        assert!(
            out.contains("2 PubMed ids looked up") && out.contains("2 rsIDs looked up in dbSNP")
        );
    }

    /// `retrying` over scripted answers: the URLs asked, the waits slept
    /// and the result of each request.
    fn scripted(
        answers: &[Answer],
        urls: &[&str],
        wait: Duration,
    ) -> (usize, Vec<u64>, Vec<Result<Value, String>>) {
        let (mut asked, mut slept) = (0, Vec::new());
        let clock = std::cell::Cell::new(Duration::ZERO);
        let results = {
            let mut next = answers.iter().cloned();
            let mut get = retrying(
                |_, _| {
                    asked += 1;
                    next.next().expect("asked more often than scripted")
                },
                |d: Duration| {
                    slept.push(d.as_secs());
                    clock.set(clock.get() + d);
                },
                || clock.get(),
                wait,
            );
            urls.iter().map(|u| get(u)).collect()
        };
        (asked, slept, results)
    }

    fn http(code: u16, after: Option<u64>, body: &str) -> Answer {
        Ok((code, after, body.to_owned()))
    }

    #[test]
    fn ncbi_502_502_200_waits_and_passes() {
        let a = [
            http(502, None, ""),
            http(502, None, ""),
            http(200, None, "{\"a\": 1}"),
        ];
        let (asked, slept, r) = scripted(&a, &["u"], NCBI_WAIT);
        assert_eq!((asked, slept), (3, vec![2, 4]));
        assert!(r[0].is_ok(), "{r:?}");
    }

    #[test]
    fn ncbi_always_502_fails_saying_ncbi_was_unavailable() {
        let a = vec![http(502, None, "<html>Bad Gateway</html>"); 6];
        let (asked, slept, r) = scripted(&a, &["u"], NCBI_WAIT);
        assert_eq!((asked, slept), (6, vec![2, 4, 8, 16, 32]));
        assert_eq!(
            r[0].as_ref().unwrap_err(),
            "NCBI unavailable: HTTP 502 on 6 tries (u)"
        );
    }

    #[test]
    fn ncbi_404_and_other_4xx_fail_at_once() {
        for code in [400, 403, 404, 410] {
            let (asked, slept, r) = scripted(&[http(code, None, "")], &["u"], NCBI_WAIT);
            assert_eq!((asked, slept.len()), (1, 0), "HTTP {code}");
            assert_eq!(r[0].as_ref().unwrap_err(), &format!("u: HTTP {code}"));
        }
    }

    #[test]
    fn ncbi_a_200_that_is_not_json_fails_at_once() {
        let (asked, _, r) = scripted(&[http(200, None, "<html>")], &["u"], NCBI_WAIT);
        assert_eq!(asked, 1);
        assert!(
            r[0].as_ref().unwrap_err().starts_with("u: not JSON"),
            "{r:?}"
        );
    }

    #[test]
    fn ncbi_429_and_timeouts_retry_and_retry_after_is_honoured() {
        let a = [
            http(429, Some(7), ""),
            Err("curl: (28) Operation timed out".into()),
            http(503, Some(0), ""),
            http(200, None, "{}"),
        ];
        let (asked, slept, r) = scripted(&a, &["u"], NCBI_WAIT);
        assert_eq!((asked, slept), (4, vec![7, 4, 0]));
        assert!(r[0].is_ok(), "{r:?}");
    }

    #[test]
    fn ncbi_waits_at_most_the_budget_across_all_requests() {
        // A Retry-After past what is left ends the request at once.
        let (asked, slept, r) = scripted(&[http(503, Some(600), "")], &["u"], NCBI_WAIT);
        assert_eq!((asked, slept.len()), (1, 0));
        assert_eq!(
            r[0].as_ref().unwrap_err(),
            "NCBI unavailable: HTTP 503 on 1 try (u)"
        );
        // 10 s of budget: the first request sleeps 2 and 4, then the 8 s
        // wait does not fit; the second has 4 s left and stops after 2.
        let a = vec![http(500, None, ""); 5];
        let (asked, slept, r) = scripted(&a, &["u", "v"], Duration::from_secs(10));
        assert_eq!((asked, slept), (5, vec![2, 4, 2]));
        assert_eq!(
            r[0].as_ref().unwrap_err(),
            "NCBI unavailable: HTTP 500 on 3 tries (u)"
        );
        assert_eq!(
            r[1].as_ref().unwrap_err(),
            "NCBI unavailable: HTTP 500 on 2 tries (v)"
        );
    }

    #[test]
    fn online_names_an_ncbi_outage_first() {
        let rows = vec![row("chr1", 11_796_321, "G", "A")];
        let mut get = |_: &str| -> Result<Value, String> {
            Err(format!("{UNAVAILABLE}: HTTP 502 on 6 tries (x)"))
        };
        let errs = online_errors(&rows, &mut get, Duration::ZERO, &mut Vec::new());
        assert_eq!(
            errs,
            [
                "NCBI unavailable: 2 of 2 lookups got no answer after retries (NCBI outage, not a table error); rerun when NCBI answers",
                "lookup failed: NCBI unavailable: HTTP 502 on 6 tries (x)",
                "rs1801133: dbSNP lookup failed: NCBI unavailable: HTTP 502 on 6 tries (x)",
            ]
        );
    }

    /// Real curl against a local server that answers `codes` in turn,
    /// through `retrying` with recorded (not slept) waits. Returns the
    /// statuses served, the waits and the result.
    fn stub(codes: &[u16]) -> (Vec<u16>, Vec<u64>, Result<Value, String>) {
        use std::io::{BufRead, BufReader};
        use std::net::TcpListener;
        use std::sync::atomic::{AtomicBool, Ordering};
        let server = TcpListener::bind("127.0.0.1:0").unwrap();
        server.set_nonblocking(true).unwrap();
        let url = format!(
            "http://{}/variation/v0/refsnp/4988235",
            server.local_addr().unwrap()
        );
        let (stop, mut slept) = (AtomicBool::new(false), Vec::new());
        let (served, result) = std::thread::scope(|scope| {
            let worker = scope.spawn(|| {
                // Past the script every request gets a 599, so a client
                // that asks too often or too rarely fails, never hangs.
                let mut served = Vec::new();
                while !stop.load(Ordering::Relaxed) {
                    let mut stream = match server.accept() {
                        Ok((stream, _)) => stream,
                        Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                            std::thread::sleep(Duration::from_millis(5));
                            continue;
                        }
                        Err(e) => panic!("HTTP stub: {e}"),
                    };
                    // macOS: the accepted socket inherits O_NONBLOCK.
                    stream.set_nonblocking(false).unwrap();
                    stream.set_read_timeout(Some(Duration::from_secs(5))).unwrap();
                    let mut reader = BufReader::new(&stream);
                    let mut line = String::new();
                    while reader.read_line(&mut line).unwrap() > 0 && line != "\r\n" {
                        line.clear();
                    }
                    let code = codes.get(served.len()).copied().unwrap_or(599);
                    let body = if code == 200 {
                        "{\"refsnp_id\": \"4988235\"}"
                    } else {
                        "<html>Bad Gateway</html>"
                    };
                    write!(
                        stream,
                        "HTTP/1.1 {code} Stub\r\nRetry-After: 1\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                        body.len()
                    )
                    .unwrap();
                    served.push(code);
                }
                served
            });
            let clock = std::cell::Cell::new(Duration::ZERO);
            let result = retrying(
                |u, timeout| curl_answer(u, timeout, &["--noproxy", "*", "--max-time", "5"]),
                |d: Duration| {
                    slept.push(d.as_secs());
                    clock.set(clock.get() + d);
                },
                || clock.get(),
                NCBI_WAIT,
            )(&url);
            stop.store(true, Ordering::Relaxed);
            (worker.join().unwrap(), result)
        });
        (served, slept, result.map_err(|e| e.replace(&url, "URL")))
    }

    #[test]
    fn curl_stub_502_502_200_passes() {
        let (served, slept, r) = stub(&[502, 502, 200]);
        assert_eq!((served, slept), (vec![502, 502, 200], vec![1, 1]));
        assert_eq!(text(field(&r.unwrap(), "refsnp_id")), "4988235");
    }

    #[test]
    fn curl_stub_all_502_fails_saying_ncbi_was_unavailable() {
        let (served, _, r) = stub(&[502; 6]);
        assert_eq!(served, [502; 6]);
        assert_eq!(
            r.unwrap_err(),
            "NCBI unavailable: HTTP 502 on 6 tries (URL)"
        );
    }

    #[test]
    fn curl_stub_404_fails_at_once() {
        let (served, slept, r) = stub(&[404]);
        assert_eq!((served, slept.len()), (vec![404], 0));
        assert_eq!(r.unwrap_err(), "URL: HTTP 404");
    }

    #[test]
    fn split_answer_reads_the_last_header_block() {
        let raw =
            "HTTP/1.1 200 Connection established\r\n\r\nHTTP/2 503\r\nretry-after: 12\r\n\r\n{}";
        assert_eq!(split_answer(raw), Ok((503, Some(12), "{}".to_owned())));
        assert_eq!(
            split_answer("HTTP/2 200\r\nRetry-After: Wed, 21 Oct 2026 07:28:00 GMT\r\n\r\n{}"),
            Ok((200, None, "{}".to_owned()))
        );
        assert!(split_answer("{}").is_err());
    }

    #[test]
    fn ncbi_deadline_counts_request_time_and_stops_dispatching() {
        let mut asked = 0usize;
        let start = std::time::Instant::now();
        let mut get = retrying(
            |_, _| {
                asked += 1;
                std::thread::sleep(Duration::from_millis(40));
                Err("curl: (28) Operation timed out".into())
            },
            |_| {},
            move || start.elapsed(),
            Duration::from_millis(30),
        );
        let r1 = get("u");
        let r2 = get("v");
        assert!(r1.unwrap_err().starts_with(UNAVAILABLE));
        assert!(r2.unwrap_err().starts_with(UNAVAILABLE));
        drop(get);
        assert_eq!(
            asked, 1,
            "second request must not be dispatched after deadline"
        );
    }

    #[test]
    fn ncbi_deadline_caps_timeout_and_keeps_earlier_successes() {
        let clock = std::cell::Cell::new(Duration::ZERO);
        let mut seen_timeouts = Vec::new();
        let mut calls = 0usize;
        let mut get = retrying(
            |url, timeout| {
                calls += 1;
                seen_timeouts.push(timeout);
                if url.contains("esummary") {
                    clock.set(clock.get() + Duration::from_secs(10));
                    http(
                        200,
                        None,
                        r#"{"result": {"uids": ["7647779"], "7647779": {"uid": "7647779", "title": "ok"}}}"#,
                    )
                } else {
                    clock.set(clock.get() + timeout);
                    Err("curl: (28) Operation timed out".into())
                }
            },
            |d| clock.set(clock.get() + d),
            || clock.get(),
            NCBI_WAIT,
        );
        let rows = vec![
            row("chr1", 11_796_321, "G", "A"),
            Row {
                chrom: "chr12".into(),
                pos: 111_803_962,
                rsid: "rs671".into(),
                ref_: "G".into(),
                alt: "A".into(),
                pmids: "7647779".into(),
            },
        ];
        let errs = online_errors(&rows, &mut get, Duration::ZERO, &mut Vec::new());
        drop(get);
        // PubMed succeeded in 10 s (timeout 60 s); first dbSNP timed out across
        // 60 s (+2 s sleep), 60 s (+4 s sleep), then 44 s capped by remaining
        // budget (180 - 136 = 44 s), exhausting the 180 s deadline. Second row
        // was never dispatched.
        assert_eq!(
            seen_timeouts,
            vec![
                Duration::from_secs(60),
                Duration::from_secs(60),
                Duration::from_secs(60),
                Duration::from_secs(44),
            ]
        );
        assert_eq!(calls, 4);
        // PubMed error is absent (kept usable); both dbSNP rows are reported unavailable.
        assert_eq!(errs.len(), 3, "{errs:?}");
        assert!(
            errs[0].starts_with("NCBI unavailable: 2 of 3 lookups"),
            "{errs:?}"
        );
        assert!(
            errs[1].contains("rs1801133") && errs[1].contains(UNAVAILABLE),
            "{errs:?}"
        );
        assert!(
            errs[2].contains("rs671") && errs[2].contains("waiting limit reached"),
            "{errs:?}"
        );
    }
}
