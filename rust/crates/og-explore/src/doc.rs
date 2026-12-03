//! The explorer document, version 1: columnar JSON in one gzip member,
//! written as `og_map::doc` writes the map (`json.dumps(doc,
//! separators=(",", ":"))`, keys in the order of `README.md`, gzip mtime 0
//! and no file name), so the same input always gives the same bytes.

use crate::mito::{LEN, RCRS};
use crate::share;
use crate::veil::cell;
use crate::{Layer, Model};
use flate2::{Compression, GzBuilder};
use indexmap::IndexMap;
use og_map::doc::obj;
use og_map::reference::CHROMS;
use pycompat::json::{self, Dump, Value};
use std::io::{self, Write};

fn int(x: impl Into<i128>) -> Value {
    Value::Int(x.into())
}

fn s(x: &str) -> Value {
    Value::Str(x.to_owned())
}

fn opt_s(x: Option<&str>) -> Value {
    x.map_or(Value::Null, s)
}

fn opt_i(x: Option<u64>) -> Value {
    x.map_or(Value::Null, int)
}

fn opt_f(x: Option<f64>) -> Value {
    x.map_or(Value::Null, Value::Float)
}

fn col<T>(rows: &[T], f: impl Fn(&T) -> Value) -> Value {
    Value::Array(rows.iter().map(f).collect())
}

/// A layer entry, as the map writes one (`og_map::doc`).
fn layer(l: &Layer) -> Value {
    let mut m: IndexMap<String, Value> = IndexMap::new();
    m.insert("state".into(), s(l.state.word()));
    m.insert("step".into(), s(l.step));
    m.insert("step_name".into(), s(l.step_name));
    m.insert("source".into(), s(&l.source));
    if let Some(n) = &l.note {
        m.insert("note".into(), s(n));
    }
    m.insert("count".into(), int(l.count as u64));
    if let Some((all, kept)) = l.totals {
        m.insert(
            "totals".into(),
            obj([("all", int(all as u64)), ("kept", int(kept as u64))]),
        );
    }
    m.insert("caveat".into(), s(&l.caveat));
    if let Some(e) = &l.empty {
        m.insert("empty".into(), s(e));
    }
    Value::Object(m)
}

fn sv(m: &Model) -> Value {
    let r = &m.sv.rows;
    obj([
        ("chrom", col(r, |x| s(CHROMS[x.chrom]))),
        ("s", col(r, |x| int(x.s))),
        ("e", col(r, |x| int(x.e))),
        ("type", col(r, |x| s(&x.kind))),
        ("len", col(r, |x| opt_i(x.len))),
        ("chrom2", col(r, |x| opt_s(x.chrom2.as_deref()))),
        ("pos2", col(r, |x| opt_i(x.pos2))),
        ("gene", col(r, |x| opt_s(x.gene.as_deref()))),
        ("n_genes", col(r, |x| int(x.n_genes as u64))),
        ("class", col(r, |x| opt_s(x.class.as_deref()))),
        ("zyg", col(r, |x| s(x.zyg))),
        ("step", col(r, |x| s(x.step))),
        ("veil", col(r, |x| int(cell(x.veil)))),
    ])
}

fn repeats(m: &Model) -> Value {
    let r = &m.str_.rows;
    obj([
        ("locus", col(r, |x| s(&x.locus))),
        ("gene", col(r, |x| opt_s(x.gene.as_deref()))),
        ("chrom", col(r, |x| s(CHROMS[x.chrom]))),
        ("s", col(r, |x| int(x.s))),
        ("e", col(r, |x| int(x.e))),
        ("unit", col(r, |x| s(&x.unit))),
        ("ref", col(r, |x| opt_i(x.ref_units))),
        ("a1", col(r, |x| opt_i(x.a1))),
        ("a2", col(r, |x| opt_i(x.a2))),
        ("normal_max", col(r, |x| opt_i(x.normal_max))),
        ("path_min", col(r, |x| opt_i(x.path_min))),
        ("status", col(r, |x| opt_s(x.status.as_deref()))),
        ("veil", col(r, |x| int(cell(x.veil)))),
    ])
}

fn pgx(m: &Model) -> Value {
    let r = &m.pgx.rows;
    obj([
        ("gene", col(r, |x| s(&x.gene))),
        ("chrom", col(r, |x| opt_s(x.chrom))),
        ("s", col(r, |x| opt_i(x.s))),
        ("e", col(r, |x| opt_i(x.e))),
        ("diplotype", col(r, |x| s(&x.diplotype))),
        ("phenotype", col(r, |x| s(&x.phenotype))),
        ("status", col(r, |x| s(&x.status))),
        (
            "drugs",
            col(r, |x| Value::Array(x.drugs.iter().map(|d| s(d)).collect())),
        ),
        ("veil", col(r, |x| int(cell(x.veil)))),
    ])
}

fn mito(m: &Model) -> Value {
    let r = &m.mito.rows;
    let g = &*RCRS;
    obj([
        ("len", int(LEN)),
        ("haplogroup", opt_s(m.mito.haplogroup.as_deref())),
        (
            "genes",
            obj([
                ("name", col(g, |x| s(&x.name))),
                ("s", col(g, |x| int(x.s))),
                ("e", col(g, |x| int(x.e))),
                ("strand", col(g, |x| s(&x.strand.to_string()))),
                ("kind", col(g, |x| s(&x.kind))),
            ]),
        ),
        (
            "variants",
            obj([
                ("pos", col(r, |x| int(x.pos))),
                ("ref", col(r, |x| s(&x.reference))),
                ("alt", col(r, |x| s(&x.alt))),
                ("af", col(r, |x| opt_f(x.af))),
                ("dp", col(r, |x| opt_i(x.depth))),
                ("gene", col(r, |x| opt_s(x.gene.as_deref()))),
                ("veil", col(r, |x| int(cell(x.veil)))),
            ]),
        ),
    ])
}

fn haplo(m: &Model) -> Value {
    let one = |g: &Option<crate::lineage::Group>| match g {
        Some(g) => obj([
            ("name", s(&g.name)),
            ("step", s(g.step)),
            ("source", s(&g.source)),
        ]),
        None => Value::Null,
    };
    obj([("mt", one(&m.haplo.mt)), ("y", one(&m.haplo.y))])
}

fn ancestry(m: &Model) -> Value {
    let r = &m.ancestry.shares;
    obj([
        (
            "shares",
            obj([
                ("level", col(r, |x| s(x.level))),
                ("code", col(r, |x| s(&x.code))),
                ("group", col(r, |x| s(&x.group))),
                ("fraction", col(r, |x| opt_f(x.fraction))),
                ("low", col(r, |x| opt_f(x.low))),
                ("high", col(r, |x| opt_f(x.high))),
            ]),
        ),
        (
            "placement",
            m.ancestry.placement.clone().unwrap_or(Value::Null),
        ),
    ])
}

fn paint(m: &Model) -> Value {
    let r = &m.paint.rows;
    obj([
        ("chrom", col(r, |x| s(CHROMS[x.chrom]))),
        ("s", col(r, |x| int(x.s))),
        ("e", col(r, |x| int(x.e))),
        ("hap", col(r, |x| int(x.hap))),
        ("code", col(r, |x| s(&x.code))),
    ])
}

fn share(m: &Model) -> Value {
    let p = &m.share.pairs;
    let mut per: IndexMap<String, Value> = IndexMap::new();
    for pair in p {
        let seg = &pair.segments;
        let chroms = share::per_chrom(seg);
        per.insert(
            pair.other.clone(),
            obj([
                (
                    "chroms",
                    obj([
                        ("chrom", col(&chroms, |x| s(CHROMS[x.0]))),
                        ("bp", col(&chroms, |x| int(x.1))),
                        ("cm", col(&chroms, |x| Value::Float(x.2))),
                        ("ibd2_cm", col(&chroms, |x| Value::Float(x.3))),
                    ]),
                ),
                (
                    "segments",
                    obj([
                        ("chrom", col(seg, |x| s(CHROMS[x.chrom]))),
                        ("s", col(seg, |x| int(x.s))),
                        ("e", col(seg, |x| int(x.e))),
                        ("cm", col(seg, |x| Value::Float(x.cm))),
                        ("ibd2_cm", col(seg, |x| Value::Float(x.ibd2_cm))),
                    ]),
                ),
            ]),
        );
    }
    obj([
        (
            "pairs",
            obj([
                ("other", col(p, |x| s(&x.other))),
                ("family", col(p, |x| s(&x.family))),
                ("declared", col(p, |x| opt_s(x.declared.as_deref()))),
                ("relatedness", col(p, |x| opt_f(x.relatedness))),
                ("degree", col(p, |x| opt_s(x.degree.as_deref()))),
                ("shared_fraction", col(p, |x| opt_f(x.shared_fraction))),
                ("shared_cm", col(p, |x| opt_f(x.shared_cm))),
                ("ibd2_cm", col(p, |x| opt_f(x.ibd2_cm))),
                ("longest_cm", col(p, |x| opt_f(x.longest_cm))),
                ("segments", col(p, |x| opt_i(x.n_segments))),
                ("has_segments", col(p, |x| Value::Bool(x.has_segments))),
            ]),
        ),
        ("per", Value::Object(per)),
    ])
}

/// The document as a JSON value.
pub fn to_value(m: &Model) -> Value {
    obj([
        ("v", int(crate::VERSION)),
        ("build", s("GRCh38")),
        ("kind", s("explore")),
        ("run", s(&m.run)),
        ("stamp", s(&m.stamp)),
        ("made_by", s(&m.made_by)),
        (
            "layers",
            obj([
                ("sv", layer(&m.sv.layer)),
                ("str", layer(&m.str_.layer)),
                ("pgx", layer(&m.pgx.layer)),
                ("mito", layer(&m.mito.layer)),
                ("haplo", layer(&m.haplo.layer)),
                ("ancestry", layer(&m.ancestry.layer)),
                ("paint", layer(&m.paint.layer)),
                ("share", layer(&m.share.layer)),
            ]),
        ),
        ("sv", sv(m)),
        ("str", repeats(m)),
        ("pgx", pgx(m)),
        ("mito", mito(m)),
        ("haplo", haplo(m)),
        ("ancestry", ancestry(m)),
        ("paint", paint(m)),
        ("share", share(m)),
        (
            "dict",
            obj([
                (
                    "veil",
                    Value::Array(m.veil.ids.iter().map(|x| s(x)).collect()),
                ),
                (
                    "gate",
                    Value::Array(m.veil.gated.iter().map(|g| Value::Bool(*g)).collect()),
                ),
            ]),
        ),
    ])
}

/// The JSON text of the document.
pub fn json_text(m: &Model) -> io::Result<String> {
    let opts = Dump {
        separators: Some((",", ":")),
        ..Dump::default()
    };
    json::dumps(&to_value(m), &opts).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// The document's bytes: the JSON in one gzip member with mtime 0.
pub fn write(m: &Model) -> io::Result<Vec<u8>> {
    let text = json_text(m)?;
    let mut gz = GzBuilder::new()
        .mtime(0)
        .write(Vec::with_capacity(text.len() / 4), Compression::best());
    gz.write_all(text.as_bytes())?;
    gz.finish()
}
