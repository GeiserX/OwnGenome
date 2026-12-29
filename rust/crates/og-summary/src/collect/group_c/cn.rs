//! Step 35 (Parascopy and the depth counts, short reads) and step 35b
//! (Paraphase, PacBio HiFi): SMN1 and SMN2 at exon 7 with the SMA reading,
//! the HBA, CYP21A2, interval and gene-dosage tables, every other catalog
//! locus, and the Paraphase genes with SMN1 from both tools.

use super::util::{
    Obj, Table, asset_rows, at, base, columns, count, isdigit, lines, opt_s, or, or_dot, pairs, s,
    strs, table,
};
use super::{Ctx, Found, Out};
use og_cn::markers::{MARKERS, Status};
use og_cn::smn::SMN1_EXON7;
use pycompat::csv::DictRow;
use pycompat::json::Value;

/// SMN2 exon 7, c.840 (the base that tells SMN2 from SMN1), GRCh38 1-based.
pub const SMN2_EXON7: (&str, i64) = ("chr5", 70_076_526);

/// Tables in paralogs/ that other parts of steps 35 and 35b write, not
/// catalog rows.
const NOT_CATALOG_TABLES: [&str; 2] = ["hba", "paraphase"];
/// The columns of a Parascopy copy-number table.
const PARASCOPY_COLUMNS: [&str; 9] = [
    "chrom",
    "start",
    "end",
    "agCN",
    "agCN_filter",
    "agCN_qual",
    "psCN",
    "psCN_qual",
    "psCN_filter",
];
const NO_SMN_TABLE: &str = "no SMN1 table (step 35 wrote no SMN copy-number table)";
const MARKER_FIELDS: [&str; 8] = [
    "marker",
    "rsid",
    "status",
    "alt_reads",
    "depth",
    "fraction",
    "copies",
    "message",
];
const DOSAGE_COLUMNS: [&str; 6] = ["locus", "status", "copies", "estimate", "reason", "reading"];
const INTERVAL_COLUMNS: [&str; 9] = [
    "locus", "name", "chrom", "start", "end", "status", "copies", "expected", "change",
];

/// A copy number read at one position from a Parascopy table.
#[derive(Debug, Clone, PartialEq)]
pub struct CnAt {
    pub cn: Option<i128>,
    pub text: String,
    pub agcn: String,
    pub agcn_qual: String,
    pub agcn_filter: String,
}

impl CnAt {
    fn none(text: &str) -> CnAt {
        CnAt {
            cn: None,
            text: text.to_owned(),
            agcn: ".".into(),
            agcn_qual: ".".into(),
            agcn_filter: ".".into(),
        }
    }

    fn json(&self) -> Value {
        Obj::new()
            .set("cn", cn(self.cn))
            .set("text", s(&self.text))
            .set("agcn", s(&self.agcn))
            .set("agcn_qual", s(&self.agcn_qual))
            .set("agcn_filter", s(&self.agcn_filter))
            .val()
    }
}

fn cn(x: Option<i128>) -> Value {
    x.map_or(Value::Null, Value::Int)
}

/// The region of a row and its homologous regions, 1-based closed; `None`
/// for a row without a whole start and end.
fn regions(get: &dyn Fn(&str) -> Option<String>) -> Option<Vec<(String, i128, i128)>> {
    let chrom = get("chrom")?;
    let start = crate::int(&get("start")?).ok()?;
    let end = crate::int(&get("end")?).ok()?;
    let mut out = vec![(chrom, start + 1, end)];
    let homologous = get("homologous_regions").filter(|h| !h.is_empty());
    for h in homologous.as_deref().unwrap_or("*").split(',') {
        if let Some(r) = region(pycompat::num::py_strip(h)) {
            out.push(r);
        }
    }
    Some(out)
}

/// `^([^:]+):(\d+)-(\d+)` at the start of a text.
fn region(h: &str) -> Option<(String, i128, i128)> {
    let (c, rest) = h.split_once(':')?;
    if c.is_empty() {
        return None;
    }
    let digits = |x: &str| -> Option<(i128, usize)> {
        let n = x.bytes().take_while(u8::is_ascii_digit).count();
        (n > 0)
            .then(|| (x[..n].parse().ok(), n))
            .and_then(|(v, n)| Some((v?, n)))
    };
    let (b, n) = digits(rest)?;
    let rest = rest[n..].strip_prefix('-')?;
    let (e, _) = digits(rest)?;
    Some((c.to_owned(), b, e))
}

/// The paralog-specific copy number (psCN) of the rows, or of their
/// homologous regions, that hold a position, with the rows' aggregate
/// value (agCN). `cn` is `None` unless the filter is PASS, the quality 20
/// or more and the value a whole number (Parascopy's threshold). Rows that
/// give the position different readings resolve nothing, whatever their
/// order: the rule of `og_cn::smn`, which the SMN1 marker table reads by.
fn cn_at_rows<'r>(
    rows: impl Iterator<Item = &'r dyn Fn(&str) -> Option<String>>,
    chrom: &str,
    pos: i64,
    nothing: &str,
) -> CnAt {
    let pos = i128::from(pos);
    let mut found: Vec<(f64, CnAt)> = Vec::new();
    for get in rows {
        let Some(regs) = regions(get) else { continue };
        let Some(idx) = regs
            .iter()
            .position(|(c, b, e)| c == chrom && *b <= pos && pos <= *e)
        else {
            continue;
        };
        let val = |k: &str| get(k).filter(|v| !v.is_empty());
        let cns = val("psCN").unwrap_or_default();
        let quals = val("psCN_qual").unwrap_or_default();
        let cns: Vec<&str> = cns.split(',').collect();
        let quals: Vec<&str> = quals.split(',').collect();
        let cn_txt = cns.get(idx).copied().unwrap_or("?");
        let q_txt = quals.get(idx).copied().unwrap_or("*");
        let filt = val("psCN_filter").unwrap_or_else(|| ".".into());
        let q = pycompat::num::parse_float(q_txt).ok();
        let ok = filt == "PASS" && q.is_some_and(|q| q >= 20.0) && isdigit(cn_txt);
        found.push((
            q.unwrap_or(f64::NAN),
            CnAt {
                cn: if ok { crate::int(cn_txt).ok() } else { None },
                text: format!(
                    "{cn_txt} (quality {q_txt}, filter {filt}){}",
                    if ok { "" } else { ", not resolved" }
                ),
                agcn: val("agCN").unwrap_or_else(|| ".".into()),
                agcn_qual: val("agCN_qual").unwrap_or_else(|| ".".into()),
                agcn_filter: val("agCN_filter").unwrap_or_else(|| ".".into()),
            },
        ));
    }
    let readings: Vec<(Option<i128>, f64, String)> = found
        .iter()
        .map(|(q, r)| (r.cn, *q, r.text.clone()))
        .collect();
    let Some((cn, text)) = og_cn::smn::agreed(&readings) else {
        return CnAt::none(nothing);
    };
    // The aggregate value of the same rows: one value, shown with its
    // lowest quality, or nothing when the rows differ.
    let total = |r: &CnAt| pycompat::num::parse_float(&r.agcn_qual).unwrap_or(f64::NAN);
    let first = &found[0].1;
    let same_total = found
        .iter()
        .all(|(_, r)| r.agcn == first.agcn && r.agcn_filter == first.agcn_filter);
    let (agcn, agcn_qual, agcn_filter) = if same_total {
        let low = found
            .iter()
            .map(|(_, r)| r)
            .min_by(|a, b| {
                total(a)
                    .total_cmp(&total(b))
                    .then_with(|| a.agcn_qual.cmp(&b.agcn_qual))
            })
            .expect("at least one row");
        (
            low.agcn.clone(),
            low.agcn_qual.clone(),
            low.agcn_filter.clone(),
        )
    } else {
        (".".to_owned(), ".".to_owned(), "rows disagree".to_owned())
    };
    CnAt {
        cn,
        text,
        agcn,
        agcn_qual,
        agcn_filter,
    }
}

/// `parascopy_cn_at`: over the rows of step 35's table.
/// A lookup of a row's cell by column.
type Getter<'a> = Box<dyn Fn(&str) -> Option<String> + 'a>;

pub fn parascopy_cn_at(rows: &[DictRow], chrom: &str, pos: i64) -> CnAt {
    let getters: Vec<Getter<'_>> = rows
        .iter()
        .map(|r| {
            Box::new(move |k: &str| r.get(k).flatten().map(str::to_owned))
                as Box<dyn Fn(&str) -> Option<String>>
        })
        .collect();
    cn_at_rows(
        getters
            .iter()
            .map(|g| g.as_ref() as &dyn Fn(&str) -> Option<String>),
        chrom,
        pos,
        "no row covers exon 7",
    )
}

/// `paraphase_report.parascopy_smn1`: SMN1 at exon 7 from step 35's SMN
/// table read line by line, each line zipped with the header.
pub fn parascopy_smn1(path: &str) -> Result<(Option<i128>, String), String> {
    let ls = lines(path)?;
    let mut it = ls.iter();
    let header: Vec<&str> = it.next().map_or_else(Vec::new, |h| h.split('\t').collect());
    let rows: Vec<std::collections::HashMap<&str, &str>> = it
        .map(|l| header.iter().copied().zip(l.split('\t')).collect())
        .collect();
    let getters: Vec<Getter<'_>> = rows
        .iter()
        .map(|r| {
            Box::new(move |k: &str| r.get(k).map(|v| (*v).to_owned()))
                as Box<dyn Fn(&str) -> Option<String>>
        })
        .collect();
    let r = cn_at_rows(
        getters
            .iter()
            .map(|g| g.as_ref() as &dyn Fn(&str) -> Option<String>),
        SMN1_EXON7.0,
        SMN1_EXON7.1,
        "no row covers SMN1 exon 7",
    );
    Ok((r.cn, r.text))
}

/// What the SMN table's reading at SMN1 exon 7 means for SMA, in one line.
fn smn1_reading(smn1: &CnAt) -> String {
    if smn1.cn.is_none() && smn1.text.starts_with(og_cn::smn::DISAGREE) {
        return "SMN1 not resolved (rows of step 35's table disagree over exon 7): no carrier reading"
            .into();
    }
    smn_reading(smn1.cn)
}

/// Words an older step 35 or 35b wrote for two or more SMN1 copies: a
/// non-carrier result that copy number cannot give.
pub const LEGACY_SMN_READING: &str = "not a carrier by copy number";

/// Step 35b's detail of a gene with today's words. A table or a summary
/// written while two or more SMN1 copies read "not a carrier by copy number"
/// says what step 35 says of the same count; the rest of the detail stays.
pub fn paraphase_detail(detail: &str) -> String {
    detail.replace(
        LEGACY_SMN_READING,
        "reduced carrier risk by copy number, not a non-carrier result",
    )
}

/// What an SMN1 copy number means for SMA, in one line.
pub fn smn_reading(smn1: Option<i128>) -> String {
    match smn1 {
        None => {
            "SMN1 not resolved (quality under 20 or filter not PASS): no carrier reading".into()
        }
        Some(0) => "no SMN1 copy: the pattern of spinal muscular atrophy (SMA) itself".into(),
        Some(1) => "one SMN1 copy: the pattern of an SMA carrier".into(),
        Some(2) => "two SMN1 copies: reduced carrier risk by copy number, not a non-carrier result; small variants inside SMN1 and both copies on one chromosome (2+0, a silent carrier) are not assessed".into(),
        Some(n) => format!("{n} SMN1 copies: reduced carrier risk by copy number, not a non-carrier result; small variants inside SMN1 and all copies on one chromosome ({n}+0) are not assessed"),
    }
}

/// A copy-aware marker table (metric, value) beside a count; a table that
/// is not there or has no known status reads as not assessed, with the
/// reason in its message.
pub(super) fn read_marker_table(
    path: &str,
    step: &str,
    key: &str,
    index: &super::super::scan::FolderIndex,
) -> Value {
    let m = MARKERS
        .iter()
        .find(|m| m.key == key)
        .expect("a marker of og-cn");
    let statuses = [
        Status::Present,
        Status::NotSeen,
        Status::Uncertain,
        Status::TooLittleDepth,
        Status::NotAssessed,
    ]
    .map(Status::as_str);
    let mut out: indexmap::IndexMap<&str, String> =
        MARKER_FIELDS.iter().map(|k| (*k, ".".to_owned())).collect();
    out.insert("marker", m.name.to_owned());
    out.insert("rsid", m.dbsnp.0.to_owned());
    out.insert("status", "not assessed".to_owned());
    let name = base(path);
    let done = |out: indexmap::IndexMap<&str, String>| {
        Value::Object(
            out.into_iter()
                .map(|(k, v)| (k.to_owned(), s(&v)))
                .collect(),
        )
    };
    if !index.is_file(path) {
        out.insert(
            "message",
            format!(
                "{}: not assessed, step {step} wrote no {name} (a run from before this reader, or the check did not run).",
                m.name
            ),
        );
        return done(out);
    }
    let kv: std::collections::HashMap<String, String> =
        pairs(path).unwrap_or_default().into_iter().collect();
    if !kv
        .get("status")
        .is_some_and(|v| statuses.contains(&v.as_str()))
    {
        out.insert(
            "message",
            format!(
                "{}: not assessed, {name} has no status row ({}).",
                m.name,
                statuses.join(", ")
            ),
        );
        return done(out);
    }
    for k in MARKER_FIELDS {
        if let Some(v) = kv.get(k).filter(|v| !v.is_empty()) {
            out.insert(k, v.clone());
        }
    }
    // The SMN1 message is rebuilt from the stored counts and psCN, so a
    // table from an older step 35, whose message read a risk direction
    // from the pooled reads, reads with today's wording.
    if key == "SMN1_27134" {
        let field = |k: &str| kv.get(k).map_or("", String::as_str);
        // A table that says why there is no reading keeps its reason.
        let kept = field("status") == Status::NotAssessed.as_str()
            && !field("message").is_empty()
            && !legacy_smn1_marker_message(field("message"));
        // Counts that cannot belong to the status leave no reading.
        if !marker_counts_fit(field("status"), field("alt_reads"), field("depth")) {
            out.insert("status", Status::NotAssessed.as_str().to_owned());
        }
        if !kept
            && let Some(msg) = smn1_marker_message(
                field("status"),
                field("alt_reads"),
                field("depth"),
                field("copies"),
                field("agcn"),
                field("smn1_pscn"),
            )
        {
            out.insert("message", msg);
        }
    }
    done(out)
}

/// Whether an SMN1 marker message is one of an older step 35 that read a
/// risk of 2+0, or the promise of one, from reads that pool SMN1 and SMN2.
pub fn legacy_smn1_marker_message(message: &str) -> bool {
    [
        "this marker goes with a higher chance",
        "and no marker, the chance of 2+0 is lower",
        "the marker would refine the chance of 2+0",
    ]
    .iter()
    .any(|w| message.contains(w))
}

/// Whether a stored marker reading's counts can belong to its status
/// ([`og_cn::markers::counts_fit`]); true for a status no step writes.
pub fn marker_counts_fit(status: &str, alt_reads: &str, depth: &str) -> bool {
    Status::parse(status).is_none_or(|st| og_cn::markers::counts_fit(st, alt_reads, depth))
}

/// The message of a stored SMN1 marker reading, built as step 35 builds it
/// today ([`og_cn::markers::smn1_message`]) from its status, counts, agCN
/// and SMN1 psCN text; `None` for a status step 35 does not write. A reading
/// stored by an older version, whose message gave a risk direction the
/// pooled reads cannot give, reads with today's wording. Counts that are
/// missing or cannot belong to the status read as not assessed.
pub fn smn1_marker_message(
    status: &str,
    alt_reads: &str,
    depth: &str,
    copies: &str,
    agcn: &str,
    smn1_pscn: &str,
) -> Option<String> {
    let status = Status::parse(status)?;
    if !og_cn::markers::counts_fit(status, alt_reads, depth) {
        return Some(og_cn::markers::smn1_no_counts_message());
    }
    let or_dot = |v: &str| if v.is_empty() { "." } else { v }.to_owned();
    let pscn_text = if smn1_pscn.is_empty() || smn1_pscn == "." {
        "not recorded with the marker reading"
    } else {
        smn1_pscn
    };
    Some(og_cn::markers::smn1_message(
        status,
        &or_dot(alt_reads),
        &or_dot(depth),
        &or_dot(copies),
        agcn.parse().ok(),
        og_cn::smn::pscn_of_text(pscn_text),
        pscn_text,
    ))
}

/// `{table: path}` of step 35's catalog tables (`<s>_<table>_copy_number.tsv`).
fn parascopy_tables(c: &Ctx<'_>) -> Vec<(String, Found)> {
    let pat = format!("paralogs/{}_*_copy_number.tsv", c.s());
    let skip = c.sample.chars().count() + 1;
    c.index
        .all(&pat)
        .into_iter()
        .filter_map(|rel| {
            let b = base(rel);
            let n = b.chars().count();
            let name: String = b
                .chars()
                .skip(skip)
                .take(n.saturating_sub(skip + "_copy_number.tsv".len()))
                .collect();
            (!NOT_CATALOG_TABLES.contains(&name.as_str())).then(|| {
                (
                    name,
                    Found {
                        path: c.path(rel),
                        rel: rel.to_owned(),
                    },
                )
            })
        })
        .collect()
}

/// A table whose header must hold `need`.
fn has_all(cols: &[String], need: &[&str]) -> bool {
    need.iter().all(|k| cols.iter().any(|c| c == k))
}

/// The first `agCN_filter` that starts with "not assessed".
fn not_assessed(rows: &[DictRow]) -> Result<Option<String>, String> {
    for r in rows {
        if r.get("agCN_filter")
            .flatten()
            .is_some_and(|f| f.starts_with("not assessed"))
        {
            return Ok(at(r, "agCN_filter")?.map(str::to_owned));
        }
    }
    Ok(None)
}

/// Step 35 (Parascopy, short reads): SMN1 and SMN2 at exon 7, their
/// aggregate copy number and the SMA reading; the HBA, interval, CYP21A2
/// and dosage tables; and every other catalog table, one locus each.
pub fn parascopy(c: &Ctx<'_>) -> Out {
    let sm = c.sample;
    let tables = parascopy_tables(c);
    let direct = |name: &str| {
        let rel = format!("paralogs/{sm}_{name}");
        Found {
            path: c.path(&rel),
            rel,
        }
    };
    let hp = direct("hba_copy_number.tsv");
    let ip = direct("cn_intervals.tsv");
    let cp = direct("cyp21a2_psv.tsv");
    let dp = direct("cn_dosage.tsv");
    let smn = tables.iter().find(|(n, _)| n == "smn").map(|x| x.1.clone());
    let Some(p) = smn
        .clone()
        .or_else(|| tables.first().map(|x| x.1.clone()))
        .or_else(|| {
            [&hp, &ip, &cp, &dp]
                .into_iter()
                .find(|f| c.index.is_file(&f.path))
                .cloned()
        })
    else {
        return Ok(None);
    };
    let (smn1, smn2, reading, nrows) = match &smn {
        Some(f) => {
            let t = table(&f.path, false)?;
            if !has_all(&columns(&f.path)?, &PARASCOPY_COLUMNS) {
                return Err(format!(
                    "{} lacks the chrom, start, end, agCN, agCN_filter, agCN_qual, psCN, psCN_qual or psCN_filter column",
                    base(&f.path)
                ));
            }
            let smn1 = parascopy_cn_at(&t.rows, SMN1_EXON7.0, SMN1_EXON7.1);
            let smn2 = parascopy_cn_at(&t.rows, SMN2_EXON7.0, SMN2_EXON7.1);
            let reading = match not_assessed(&t.rows)? {
                Some(na) => format!("SMN1 and SMN2 {na}: no carrier reading"),
                None if smn1.text == "no row covers exon 7" => {
                    "no row of step 35's table covers SMN1 exon 7: no carrier reading".into()
                }
                None => smn1_reading(&smn1),
            };
            (smn1, smn2, reading, t.rows.len())
        }
        None => (
            CnAt::none(NO_SMN_TABLE),
            CnAt::none(NO_SMN_TABLE),
            format!("{NO_SMN_TABLE}: no carrier reading"),
            0,
        ),
    };
    let others: Vec<&(String, Found)> = tables.iter().filter(|(n, _)| n != "smn").collect();
    let mut catalog: indexmap::IndexMap<String, DictRow> = indexmap::IndexMap::new();
    if !others.is_empty() {
        for r in asset_rows(c.assets, "paralog_loci.tsv")? {
            let k = at(&r, "table")?.unwrap_or("None").to_owned();
            catalog.insert(k, r);
        }
    }
    let mut order: Vec<&(String, Found)> = others;
    order.sort_by(|a, b| {
        let key = |n: &str| catalog.get_index_of(n).unwrap_or(catalog.len());
        key(&a.0).cmp(&key(&b.0)).then_with(|| a.0.cmp(&b.0))
    });
    let mut loci = Vec::new();
    for (n, f) in order {
        loci.push(parascopy_locus(n, &f.path, catalog.get(n))?);
    }
    let opt = |f: &Found, read: fn(&str) -> Result<Value, String>| -> Result<Value, String> {
        if c.index.is_file(&f.path) {
            read(&f.path)
        } else {
            Ok(Value::Null)
        }
    };
    let data = Obj::new()
        .set("smn1", smn1.json())
        .set(
            "smn2",
            Obj::new()
                .set("cn", cn(smn2.cn))
                .set("text", s(&smn2.text))
                .val(),
        )
        .set("agcn", s(&smn1.agcn))
        .set("agcn_qual", s(&smn1.agcn_qual))
        .set("agcn_filter", s(&smn1.agcn_filter))
        .set(
            "smn1_marker",
            read_marker_table(
                &c.path(&format!("paralogs/{sm}_smn1_marker.tsv")),
                "35",
                "SMN1_27134",
                c.index,
            ),
        )
        .set("rows", count(nrows))
        .set("hba", opt(&hp, read_hba)?)
        .set("cn_intervals", opt(&ip, read_cn_intervals)?)
        .set("cyp21a2", opt(&cp, read_cyp21a2)?)
        .set("dosage", opt(&dp, read_cn_dosage)?)
        .set("reading", s(&reading))
        .set("loci", Value::Array(loci));
    Ok(Some((p, data.val())))
}

/// One catalog table that is not SMN1's: the locus's aggregate copy number
/// per region of its profile, the catalog's genes, tag and reading.
fn parascopy_locus(name: &str, path: &str, row: Option<&DictRow>) -> Result<Value, String> {
    let cat =
        |k: &str, default: &str| row.map_or_else(|| default.to_owned(), |r| or(r, k, default));
    let out = Obj::new()
        .set("table", s(name))
        .set("genes", s(&cat("genes", name)))
        .set("tag", s(&cat("tag", ".")))
        .set("reading", s(&cat("reading", ".")));
    let t = table(path, false)?;
    let with = |o: Obj, status: &str, cnv: Value, text: &str| {
        o.set("status", s(status))
            .set("cn", cnv)
            .set("text", s(text))
            .val()
    };
    if !has_all(&t.head, &PARASCOPY_COLUMNS) {
        let text = format!("unreadable: {} lacks the copy-number columns", base(path));
        return Ok(with(out, "unreadable", Value::Null, &text));
    }
    if let Some(na) = not_assessed(&t.rows)? {
        return Ok(with(out, "not assessed", Value::Null, &na));
    }
    struct Reg {
        chrom: Option<String>,
        start: Option<String>,
        end: Option<String>,
        cn: String,
        qual: String,
        filter: String,
        ok: bool,
    }
    let regs: Vec<Reg> = t
        .rows
        .iter()
        .map(|r| {
            let get = |k: &str| r.get(k).flatten().map(str::to_owned);
            let q = pycompat::num::parse_float(&or(r, "agCN_qual", "")).ok();
            let cnv = or_dot(r, "agCN");
            let ok = isdigit(&cnv)
                && r.get("agCN_filter").flatten() == Some("PASS")
                && q.is_some_and(|q| q >= 20.0);
            Reg {
                chrom: get("chrom"),
                start: get("start"),
                end: get("end"),
                cn: cnv,
                qual: or_dot(r, "agCN_qual"),
                filter: or_dot(r, "agCN_filter"),
                ok,
            }
        })
        .collect();
    if regs.is_empty() {
        return Ok(with(
            out,
            "not assessed",
            Value::Null,
            "not assessed: the table has no region row",
        ));
    }
    let values: std::collections::HashSet<&str> = regs
        .iter()
        .filter(|r| r.ok)
        .map(|r| r.cn.as_str())
        .collect();
    if values.len() == 1 && regs.iter().all(|r| r.ok) {
        let n = crate::int(values.into_iter().next().unwrap_or_default())
            .map_err(|e| super::super::sections::py_error("ValueError", &e))?;
        let mut min = f64::INFINITY;
        for r in &regs {
            min = min.min(
                crate::float(&r.qual)
                    .map_err(|e| super::super::sections::py_error("ValueError", &e))?,
            );
        }
        let text = format!(
            "{n} ({} region(s), quality {} or more, filter PASS)",
            regs.len(),
            pycompat::fmt::general(min, 6)
        );
        return Ok(with(out, "called", Value::Int(n), &text));
    }
    let none = |x: &Option<String>| x.clone().unwrap_or_else(|| "None".into());
    let text = regs
        .iter()
        .map(|r| {
            let b = match &r.start {
                Some(b) if isdigit(b) => {
                    crate::int(b).map_or_else(|_| b.clone(), |v| (v + 1).to_string())
                }
                b => none(b),
            };
            format!(
                "{}:{b}-{} {} (quality {}, filter {})",
                none(&r.chrom),
                none(&r.end),
                r.cn,
                r.qual,
                r.filter
            )
        })
        .collect::<Vec<_>>()
        .join("; ");
    let called = regs.iter().any(|r| r.ok);
    let text = format!(
        "{text}{}",
        if !called {
            ": no region with a whole copy number, filter PASS and quality 20 or more"
        } else if values.len() > 1 {
            ": agCN differs between the regions of the locus, so there is no one count for it; read each region's count with the reading"
        } else {
            ""
        }
    );
    // Some regions passed and some did not: the count is not the whole locus's.
    let out = if called && regs.iter().any(|r| !r.ok) {
        out.set("partly_called", Value::Bool(true))
    } else {
        out
    };
    // A called region keeps the catalog's reading: it says what a count
    // means, and a partial deletion (one region lower) is the case
    // Parascopy's regions are there to show.
    let out = if called {
        out
    } else {
        out.set("reading", s("."))
    };
    Ok(with(
        out,
        if called { "called" } else { "not resolved" },
        Value::Null,
        &text,
    ))
}

/// The genes that step 35's table of a catalog locus has a result for:
/// `None` for every gene of the locus, whose copies it counts together.
/// SMN1 and SMN2 each need a copy number of their own at exon 7.
pub fn parascopy_called(path: &str) -> Result<Option<Vec<&'static str>>, String> {
    if base(path).ends_with("_smn_copy_number.tsv") {
        let t = table(path, false)?;
        if !has_all(&t.head, &PARASCOPY_COLUMNS) {
            return Err(format!("{} lacks the copy-number columns", base(path)));
        }
        return Ok(Some(
            [("SMN1", SMN1_EXON7), ("SMN2", SMN2_EXON7)]
                .into_iter()
                .filter(|(_, at)| parascopy_cn_at(&t.rows, at.0, at.1).cn.is_some())
                .map(|(gene, _)| gene)
                .collect(),
        ));
    }
    let locus = parascopy_locus("", path, None)?;
    match get_str(&locus, "status") {
        "called" => Ok(None),
        "unreadable" => Err(get_str(&locus, "text").to_owned()),
        _ => Ok(Some(Vec::new())),
    }
}

fn get_str<'a>(v: &'a Value, key: &str) -> &'a str {
    match v {
        Value::Object(m) => match m.get(key) {
            Some(Value::Str(x)) => x,
            _ => "",
        },
        _ => "",
    }
}

/// Whether step 35's table of metrics (HBA, CYP21A2) has a count.
pub fn metric_table_called(path: &str) -> Result<bool, String> {
    match pairs(path)?.iter().find(|(k, _)| k == "status") {
        Some((_, v)) if v == "called" => Ok(true),
        Some((_, v)) if v == "not assessed" => Ok(false),
        _ => Err(format!("{} has no status row", base(path))),
    }
}

/// [`metric_table_called`] for the CYP21A2 table: a called result that
/// contradicts itself is not assessed in its section, so it is no call.
pub fn cyp21a2_called(path: &str) -> Result<bool, String> {
    Ok(metric_table_called(path)? && get_str(&read_cyp21a2(path)?, "status") == "called")
}

/// Whether step 35's gene-dosage table has a count for a locus.
pub fn dosage_called(path: &str, locus: &str) -> Result<bool, String> {
    let Value::Array(rows) = read_cn_dosage(path)? else {
        return Ok(false);
    };
    Ok(rows
        .iter()
        .any(|r| get_str(r, "locus") == locus && get_str(r, "status") == "called"))
}

/// Step 35's interval table: the rows with a deletion or a duplication, and
/// a count of the rows by status.
fn read_cn_intervals(path: &str) -> Result<Value, String> {
    let t = table(path, false)?;
    if !has_all(&t.head, &INTERVAL_COLUMNS) {
        return Err(format!(
            "{} lacks the locus, name, status, copies, expected or change column",
            base(path)
        ));
    }
    short_row(path, &t, &INTERVAL_COLUMNS)?;
    let mut by: indexmap::IndexMap<String, i128> = indexmap::IndexMap::new();
    let mut changes = Vec::new();
    let mut nested = Vec::new();
    for r in &t.rows {
        let cell = |k: &str| r.get(k).flatten().unwrap_or_default().to_owned();
        *by.entry(cell("status")).or_default() += 1;
        // A larger row og cn did not report because a smaller row inside it
        // holds the change (`explained_by:`, or `outside_<why>:` when the rest of
        // it could not say, and that row's locus).
        let reason = r.get("reason").flatten().unwrap_or_default();
        if let Some((why, inner)) = reason
            .split_once(':')
            .filter(|(w, _)| *w == "explained_by" || w.starts_with("outside_"))
        {
            let keep = ["locus", "name", "chrom", "start", "end"];
            nested.push(
                keep.iter()
                    .fold(Obj::new(), |o, k| o.set(k, s(&cell(k))))
                    .set("why", s(why))
                    .set("inner", s(inner))
                    .val(),
            );
        }
        if matches!(cell("change").as_str(), "deletion" | "duplication") {
            let keep = [
                "locus", "name", "chrom", "start", "end", "copies", "expected", "change",
            ];
            changes.push(
                keep.iter()
                    .fold(Obj::new(), |o, k| o.set(k, s(&cell(k))))
                    .val(),
            );
        }
    }
    let out = Obj::new()
        .set("rows", count(t.rows.len()))
        .set(
            "by_status",
            Value::Object(by.into_iter().map(|(k, v)| (k, Value::Int(v))).collect()),
        )
        .set("changes", Value::Array(changes));
    // Only a table with such a row carries the key.
    Ok(if nested.is_empty() {
        out
    } else {
        out.set("nested", Value::Array(nested))
    }
    .val())
}

/// Step 35's gene-dosage table: one entry per locus, in the table's order.
fn read_cn_dosage(path: &str) -> Result<Value, String> {
    if !has_all(&columns(path)?, &DOSAGE_COLUMNS) {
        return Err(format!(
            "{} lacks the {} or reading column",
            base(path),
            DOSAGE_COLUMNS[..5].join(", ")
        ));
    }
    let t = table(path, false)?;
    short_row(path, &t, &DOSAGE_COLUMNS)?;
    Ok(Value::Array(
        t.rows
            .iter()
            .map(|r| super::util::dots(r, &DOSAGE_COLUMNS))
            .collect(),
    ))
}

/// A row cut short of a column makes the table unreadable.
fn short_row(path: &str, t: &Table, cols: &[&str]) -> Result<(), String> {
    match t
        .rows
        .iter()
        .position(|r| cols.iter().any(|k| !matches!(r.get(k), Some(Some(_)))))
    {
        Some(i) => Err(format!("{} line {} lacks a field", base(path), i + 2)),
        None => Ok(()),
    }
}

/// Step 35's HBA table (metric, value), and its CYP21A2 table the same way;
/// a table without a status row reads as not assessed.
fn read_hba(path: &str) -> Result<Value, String> {
    let mut out: indexmap::IndexMap<String, Value> = indexmap::IndexMap::new();
    for l in lines(path)? {
        if let Some((k, v)) = l.split_once('\t')
            && k != "metric"
        {
            out.insert(k.to_owned(), s(v));
        }
    }
    let ok =
        matches!(out.get("status"), Some(Value::Str(v)) if v == "called" || v == "not assessed");
    if !ok {
        return Ok(Obj::new()
            .set("status", s("not assessed"))
            .set(
                "message",
                s(&format!("not assessed: {} has no status row", base(path))),
            )
            .val());
    }
    Ok(Value::Object(out))
}

/// Why a called CYP21A2 result contradicts itself: fewer gene copies than
/// the usual two beside the finding `none`. Step 35 no longer writes such a
/// result (the screen is then not assessed, `between_counts`), so a table
/// that holds one is from an earlier run. `copies` and `finding` are the
/// table's `cyp21a2_copies` and `finding` cells.
pub fn cyp21a2_contradiction(copies: &str, finding: &str) -> Option<String> {
    let n: i64 = copies.trim().parse().ok()?;
    (finding.trim() == "none" && n < 2).then(|| {
        format!(
            "the saved result gives {n} CYP21A2 cop{} beside the finding none, which contradict each other: run step 35 again",
            if n == 1 { "y" } else { "ies" }
        )
    })
}

/// Step 35's CYP21A2 table ([`read_hba`]'s layout). A called result that
/// contradicts itself ([`cyp21a2_contradiction`]) is not assessed here: one
/// copy must never reach a report beside "no finding".
fn read_cyp21a2(path: &str) -> Result<Value, String> {
    let read = read_hba(path)?;
    let Value::Object(cells) = &read else {
        return Ok(read);
    };
    let cell = |k: &str| match cells.get(k) {
        Some(Value::Str(v)) => v.as_str(),
        _ => "",
    };
    if cell("status") != "called" {
        return Ok(read);
    }
    let Some(why) = cyp21a2_contradiction(cell("cyp21a2_copies"), cell("finding")) else {
        return Ok(read);
    };
    Ok(Obj::new()
        .set("status", s("not assessed"))
        .set("cyp21a2_copies", s("."))
        .set("reason", s("between_counts"))
        .set("message", s(&format!("not assessed: {why}")))
        .val())
}

/// The Paraphase regions shown gene by gene, in the order of
/// assets/paraphase_genes.tsv.
fn paralog_regions(assets: &str) -> Result<Vec<String>, String> {
    let mut out: Vec<String> = Vec::new();
    for r in asset_rows(assets, "paraphase_genes.tsv")? {
        let g = at(&r, "region")?.unwrap_or("None").to_owned();
        if !out.contains(&g) {
            out.push(g);
        }
    }
    Ok(out)
}

/// Step 35b (Paraphase, PacBio HiFi): the genes of the catalog regions, a
/// count of the other regions, the variant rows per region, and SMN1
/// beside step 35's Parascopy call.
pub fn paralogs(c: &Ctx<'_>) -> Out {
    let s_ = c.sample;
    let Some(p) = c.find1(format!("paralogs/{}_paraphase_copy_number.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    if !t.rows.is_empty() && !has_all(&t.head, &["region", "gene", "copy_number", "status"]) {
        return Err(format!(
            "{} lacks the region, gene, copy_number or status column",
            base(&p.path)
        ));
    }
    let regions = paralog_regions(c.assets)?;
    let region_of = |r: &DictRow| r.get("region").flatten().map(str::to_owned);
    let mut genes: Vec<(usize, Value, Option<String>, Option<String>)> = Vec::new();
    let mut others = 0;
    let mut others_called = 0;
    for r in &t.rows {
        let reg = region_of(r);
        match reg
            .as_ref()
            .and_then(|g| regions.iter().position(|x| x == g))
        {
            Some(i) => {
                let cell = |k: &str| opt_s(r.get(k).flatten());
                genes.push((
                    i,
                    Obj::new()
                        .set("region", cell("region"))
                        .set("gene", cell("gene"))
                        .set("copy_number", cell("copy_number"))
                        .set("status", cell("status"))
                        .set("detail", s(&paraphase_detail(&or_dot(r, "detail"))))
                        .val(),
                    r.get("gene").flatten().map(str::to_owned),
                    r.get("copy_number").flatten().map(str::to_owned),
                ));
            }
            None => {
                others += 1;
                if r.get("status").flatten() == Some("called") {
                    others_called += 1;
                }
            }
        }
    }
    genes.sort_by_key(|g| g.0);
    let mut variants: indexmap::IndexMap<String, i128> = indexmap::IndexMap::new();
    if let Some(vp) = c.beside(&p, &format!("{s_}_paraphase_variants.tsv")) {
        for r in table(&vp.path, false)?.rows {
            let k = match r.get("region") {
                None => String::new(),
                Some(None) => "null".into(),
                Some(Some(v)) => v.to_owned(),
            };
            *variants.entry(k).or_default() += 1;
        }
    }
    let smn1 = genes
        .iter()
        .find(|g| g.2.as_deref() == Some("SMN1"))
        .and_then(|g| g.3.clone())
        .filter(|x| isdigit(x))
        .and_then(|x| crate::int(&x).ok());
    let parascopy = match c.beside(&p, &format!("{s_}_smn_copy_number.tsv")) {
        Some(pp) => Some(parascopy_smn1(&pp.path)?),
        None => None,
    };
    let agree = match (smn1, &parascopy) {
        (Some(a), Some((Some(b), _))) => s(if a == *b { "agree" } else { "disagree" }),
        _ => Value::Null,
    };
    let parascopy_json = parascopy.map_or(Value::Null, |(n, text)| {
        Obj::new().set("cn", cn(n)).set("text", s(&text)).val()
    });
    let data = Obj::new()
        .set(
            "genes",
            Value::Array(genes.into_iter().map(|g| g.1).collect()),
        )
        .set("other_regions", count(others))
        .set("other_regions_called", count(others_called))
        .set(
            "variants",
            Value::Object(
                variants
                    .into_iter()
                    .map(|(k, v)| (k, Value::Int(v)))
                    .collect(),
            ),
        )
        .set(
            "smn1",
            Obj::new()
                .set("paraphase", cn(smn1))
                .set("parascopy", parascopy_json)
                .set("agree", agree)
                .val(),
        );
    let _ = strs::<[&str; 0], &str>;
    Ok(Some((p, data.val())))
}

#[cfg(test)]
mod tests {
    use super::read_cn_intervals;
    use pycompat::json::Value;

    const HEAD: &str =
        "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\n";

    fn read(tag: &str, rows: &str) -> Value {
        let p =
            std::env::temp_dir().join(format!("og-summary-iv-{}-{tag}.tsv", std::process::id()));
        std::fs::write(&p, format!("{HEAD}{rows}")).unwrap();
        let v = read_cn_intervals(p.to_str().unwrap()).unwrap();
        let _ = std::fs::remove_file(&p);
        v
    }

    fn key<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
        match v {
            Value::Object(o) => o.get(k),
            _ => None,
        }
    }

    /// The SMN table's reading at SMN1 exon 7, from rows given in this order.
    fn exon7(rows: &[&str]) -> super::CnAt {
        const COLS: [&str; 11] = [
            "chrom",
            "start",
            "end",
            "locus",
            "agCN_filter",
            "agCN",
            "agCN_qual",
            "psCN_filter",
            "psCN",
            "psCN_qual",
            "homologous_regions",
        ];
        let maps: Vec<std::collections::HashMap<&str, &str>> = rows
            .iter()
            .map(|l| COLS.iter().copied().zip(l.split('\t')).collect())
            .collect();
        let getters: Vec<super::Getter<'_>> = maps
            .iter()
            .map(|r| {
                Box::new(move |k: &str| r.get(k).map(|v| (*v).to_owned()))
                    as Box<dyn Fn(&str) -> Option<String>>
            })
            .collect();
        super::cn_at_rows(
            getters
                .iter()
                .map(|g| g.as_ref() as &dyn Fn(&str) -> Option<String>),
            "chr5",
            70_951_946,
            "no row covers exon 7",
        )
    }

    /// Two rows of the SMN table that cover exon 7 and give different
    /// counts: neither stands, whichever comes first. This is the rule of
    /// `og_cn::smn`, so the marker table and this section read the same.
    #[test]
    fn rows_that_disagree_over_exon_7_are_not_resolved_in_either_order() {
        let one =
            "chr5\t70951000\t70953000\tSMN1\tPASS\t4\t30\tPASS\t1,3\t40,40\tchr5:70075000-70078000";
        let two =
            "chr5\t70951900\t70953000\tSMN1\tPASS\t3\t30\tPASS\t2,2\t40,40\tchr5:70076000-70078000";
        for rows in [[one, two], [two, one]] {
            let r = exon7(&rows);
            assert_eq!(r.cn, None, "{r:?}");
            assert_eq!(
                r.text,
                "not resolved: the rows of the SMN table over this position disagree (1 (quality 40, filter PASS); 2 (quality 40, filter PASS))"
            );
            assert_eq!(
                (
                    r.agcn.as_str(),
                    r.agcn_qual.as_str(),
                    r.agcn_filter.as_str()
                ),
                (".", ".", "rows disagree")
            );
            assert_eq!(
                super::smn1_reading(&r),
                "SMN1 not resolved (rows of step 35's table disagree over exon 7): no carrier reading"
            );
        }
        // Rows that agree give their count, with the lower quality shown.
        let same =
            "chr5\t70951900\t70953000\tSMN1\tPASS\t4\t25\tPASS\t1,3\t25,40\tchr5:70076000-70078000";
        for rows in [[one, same], [same, one]] {
            let r = exon7(&rows);
            assert_eq!(r.cn, Some(1), "{r:?}");
            assert_eq!(r.text, "1 (quality 25, filter PASS)");
            assert_eq!(
                (
                    r.agcn.as_str(),
                    r.agcn_qual.as_str(),
                    r.agcn_filter.as_str()
                ),
                ("4", "25", "PASS")
            );
        }
        // One row, and no row, read as before.
        let r = exon7(&[one]);
        assert_eq!(
            (r.cn, r.text.as_str()),
            (Some(1), "1 (quality 40, filter PASS)")
        );
        assert_eq!(exon7(&[]).text, "no row covers exon 7");
    }

    /// A CYP21A2 table of an earlier step 35 can hold one gene copy beside
    /// the finding `none`. The summary keeps neither: the screen reads as
    /// not assessed, with the reason and what to run.
    #[test]
    fn a_saved_cyp21a2_result_with_one_copy_and_no_finding_is_not_assessed() {
        use super::{cyp21a2_contradiction, read_cyp21a2};
        for (copies, finding) in [
            ("2", "none"),
            ("3", "none"),
            ("1", "deletion"),
            (".", "none"),
            ("", "none"),
        ] {
            assert_eq!(
                cyp21a2_contradiction(copies, finding),
                None,
                "{copies} {finding}"
            );
        }
        assert_eq!(
            cyp21a2_contradiction("1", "none").unwrap(),
            "the saved result gives 1 CYP21A2 copy beside the finding none, which contradict each other: run step 35 again"
        );
        assert!(
            cyp21a2_contradiction(" 0 ", " none")
                .unwrap()
                .starts_with("the saved result gives 0 CYP21A2 copies beside")
        );
        let table = |tag: &str, status: &str, copies: &str, finding: &str| {
            let p = std::env::temp_dir().join(format!(
                "og-summary-cyp21a2-{}-{tag}.tsv",
                std::process::id()
            ));
            std::fs::write(
                &p,
                format!(
                    "metric\tvalue\nstatus\t{status}\ncyp21a2_copies\t{copies}\nmodule_total\t3\n\
                     expected_total\t4\nfinding\t{finding}\nreading\tno sign of a conversion\n"
                ),
            )
            .unwrap();
            let v = read_cyp21a2(p.to_str().unwrap()).unwrap();
            let _ = std::fs::remove_file(&p);
            v
        };
        let text = |v: &Value, k: &str| match key(v, k) {
            Some(Value::Str(s)) => Some(s.clone()),
            _ => None,
        };
        let held = table("one-none", "called", "1", "none");
        assert_eq!(text(&held, "status").as_deref(), Some("not assessed"));
        assert_eq!(text(&held, "cyp21a2_copies").as_deref(), Some("."));
        assert_eq!(text(&held, "reason").as_deref(), Some("between_counts"));
        assert_eq!(
            text(&held, "message").as_deref(),
            Some(
                "not assessed: the saved result gives 1 CYP21A2 copy beside the finding none, which contradict each other: run step 35 again"
            )
        );
        // Neither the finding nor the reading of the contradicting result
        // is kept.
        assert!(key(&held, "finding").is_none() && key(&held, "reading").is_none());
        // The controls: two copies without a finding, one copy with one,
        // and a table that is not assessed already.
        for (tag, status, copies, finding) in [
            ("two-none", "called", "2", "none"),
            ("one-deletion", "called", "1", "deletion"),
            ("not-assessed", "not assessed", "1", "none"),
        ] {
            let v = table(tag, status, copies, finding);
            assert_eq!(text(&v, "status").as_deref(), Some(status), "{tag}");
            assert_eq!(text(&v, "cyp21a2_copies").as_deref(), Some(copies), "{tag}");
            assert_eq!(text(&v, "finding").as_deref(), Some(finding), "{tag}");
        }
    }

    #[test]
    fn a_row_explained_by_a_smaller_row_is_listed_apart_from_the_changes() {
        let v = read(
            "nested",
            "D-F\tD-F region\tchr22\t100\t200\tcalled\t1\t2\tdeletion\t1.00\t.\n\
             D-G\tD-G region\tchr22\t100\t300\tnot assessed\t.\t2\t.\t1.27\texplained_by:D-F\n",
        );
        let Some(Value::Array(changes)) = key(&v, "changes") else {
            panic!("{v:?}")
        };
        assert_eq!(changes.len(), 1);
        let Some(Value::Array(nested)) = key(&v, "nested") else {
            panic!("{v:?}")
        };
        assert_eq!(nested.len(), 1);
        assert_eq!(key(&nested[0], "locus"), Some(&Value::Str("D-G".into())));
        assert_eq!(
            key(&nested[0], "why"),
            Some(&Value::Str("explained_by".into()))
        );
        assert_eq!(key(&nested[0], "inner"), Some(&Value::Str("D-F".into())));
        // A row the rest of which could not say is listed with its reason.
        let v = read(
            "unresolved",
            "D-F\tD-F region\tchr22\t100\t200\tcalled\t1\t2\tdeletion\t1.00\t.\n\
             D-G\tD-G region\tchr22\t100\t300\tnot assessed\t.\t2\t.\t1.27\toutside_between_counts:D-F\n",
        );
        let Some(Value::Array(nested)) = key(&v, "nested") else {
            panic!("{v:?}")
        };
        assert_eq!(
            key(&nested[0], "why"),
            Some(&Value::Str("outside_between_counts".into()))
        );
        assert_eq!(key(&nested[0], "inner"), Some(&Value::Str("D-F".into())));
        // A table without such a row has no `nested` key.
        let v = read(
            "flat",
            "D-F\tD-F region\tchr22\t100\t200\tcalled\t1\t2\tdeletion\t1.00\t.\n",
        );
        assert_eq!(key(&v, "nested"), None);
    }
}

#[cfg(test)]
mod smn1_marker_counts_tests {
    use super::{marker_counts_fit, smn1_marker_message};

    /// A stored reading whose counts are missing, zero or impossible is not
    /// worded as a reading of ". of . reads" or "0 of 0 reads".
    #[test]
    fn a_stored_reading_without_usable_counts_is_not_assessed() {
        let two = "2 (quality 33, filter PASS)";
        for (status, alt, depth) in [
            ("present", "", ""),
            ("present", ".", "."),
            ("present", "5", ""),
            ("present", "0", "0"),
            ("present", "9", "4"),
            ("present", "0", "40"),
            ("not seen", "10", "40"),
            ("not seen", "", ""),
            ("not seen", "0", "0"),
            ("uncertain", ".", "40"),
            ("too little depth", "", ""),
        ] {
            let msg = smn1_marker_message(status, alt, depth, "0.5", "4", two).unwrap();
            assert!(
                msg.contains("not assessed, the stored reading has no usable read counts")
                    && msg.contains("does not prove 2+0")
                    && !msg.contains("reads carry G"),
                "{status} {alt}/{depth}: {msg}"
            );
            assert!(!marker_counts_fit(status, alt, depth), "{status}");
        }
        // Control: counts that belong to the status are worded as before. No
        // read at all is a true `too little depth`.
        for (status, alt, depth) in [
            ("present", "5", "40"),
            ("not seen", "0", "31"),
            ("too little depth", "0", "0"),
        ] {
            let msg = smn1_marker_message(status, alt, depth, ".", "4", two).unwrap();
            assert!(
                msg.contains(&format!("{status}, {alt} of {depth} reads carry G")),
                "{msg}"
            );
            assert!(marker_counts_fit(status, alt, depth), "{status}");
        }
        assert_eq!(smn1_marker_message("maybe", "5", "40", ".", "4", two), None);
    }
}

#[cfg(test)]
mod smn_reading_tests {
    use super::{paraphase_detail, smn_reading};

    /// The old words of step 35b go; what follows them stays, and so does a
    /// detail that never held them.
    #[test]
    fn an_older_paraphase_detail_reads_as_step_35_does() {
        let tail =
            "; a 2+0 carrier (both SMN1 copies on one chromosome) is not ruled out; counted twice";
        assert_eq!(
            paraphase_detail(&format!("not a carrier by copy number{tail}")),
            format!("reduced carrier risk by copy number, not a non-carrier result{tail}")
        );
        for same in [".", "", "genotype -a/aa (3 alpha-globin genes)"] {
            assert_eq!(paraphase_detail(same), same);
        }
    }

    /// Two or more SMN1 copies lower the carrier risk; they do not make a
    /// non-carrier. Small variants inside SMN1 and the copies' phase stay
    /// open, at two copies and at three.
    #[test]
    fn two_or_more_copies_read_as_reduced_risk_with_what_is_not_assessed() {
        for (n, phase) in [(2, "2+0"), (3, "3+0"), (4, "4+0")] {
            let r = smn_reading(Some(n));
            assert!(!r.contains("not a carrier by copy number"), "{r}");
            assert!(r.contains("reduced carrier risk by copy number"), "{r}");
            assert!(r.contains("small variants inside SMN1"), "{r}");
            assert!(r.contains(phase) && r.contains("not assessed"), "{r}");
        }
    }
}
