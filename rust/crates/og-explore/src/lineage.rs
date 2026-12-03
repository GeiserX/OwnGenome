//! Lineage: the haplogroups, the ancestry fractions and the painting.
//!
//! - `haplo`: the mt haplogroup (step 12) and the Y haplogroup (step 37),
//!   from the summary.
//! - `ancestry`: the global fractions as the run's steps wrote them: step
//!   26b's continental and regional shares with their bootstrap range, and
//!   step 25's placement on the reference panel. From the summary; nothing
//!   is recomputed.
//! - `paint`: the local ancestry only where a step painted it: step 26b's
//!   `ancestry_fine/<run>_painting.bed` (chromosome, start, end, haplotype
//!   1 or 2, continental group). No other method is applied.
//!
//! None of these can be a finding's source, so they carry no veil tag.

use crate::input::{self, get, list, num, text};
use crate::{Ctx, Layer, State};
use og_map::reference::chrom_index;
use pycompat::json::Value;
use std::io::BufRead;

/// Step 26b's painting under GENOME_DIR. A row of the contract.
pub const PAINT_PATH: &str = "{sample}/ancestry_fine/{sample}_painting.bed";

/// A haplogroup and the step that placed it.
#[derive(Debug, Clone, PartialEq)]
pub struct Group {
    pub name: String,
    pub step: &'static str,
    /// The file it was read from, relative to GENOME_DIR.
    pub source: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Haplo {
    pub layer: Layer,
    pub mt: Option<Group>,
    pub y: Option<Group>,
}

fn why_none(ctx: &Ctx<'_>, why: String) -> String {
    if why.is_empty() {
        ctx.summary_note.unwrap_or("no summary").to_owned()
    } else {
        why
    }
}

/// Reads the haplogroups.
pub fn haplo(ctx: &Ctx<'_>) -> Haplo {
    let one = |key: &str, step: &'static str| -> Result<Group, String> {
        let (source, data) = input::section(ctx.summary, key)?;
        let name =
            text(data, "haplogroup").ok_or_else(|| format!("the {key} section names none"))?;
        Ok(Group {
            name: name.to_owned(),
            step,
            source: format!("{}/{source}", ctx.run),
        })
    };
    let mt = one("haplogroup", "12");
    let y = one("y_haplogroup", "37");
    let mut layer = Layer::new("12", "Haplogroups");
    layer.caveat = "A haplogroup is a branch of the maternal (mt) or paternal (Y) tree: it \
         tells about one line of ancestors among thousands."
        .to_owned();
    layer.source = ctx.rel("{sample}/mito/{sample}_haplogroup.txt");
    match (&mt, &y) {
        (Err(a), Err(_)) => {
            layer.note = Some(why_none(ctx, a.clone()));
        }
        _ => {
            layer.state = State::Ok;
            let n = usize::from(mt.is_ok()) + usize::from(y.is_ok());
            layer.count = n;
            layer.totals = Some((n, n));
            layer.empty = Some("No haplogroup was placed.".to_owned());
            if let Err(why) = &y {
                layer.note = Some(format!("no Y haplogroup: {}", why_none(ctx, why.clone())));
            }
        }
    }
    Haplo {
        layer,
        mt: mt.ok(),
        y: y.ok(),
    }
}

/// One share of the global ancestry.
#[derive(Debug, Clone, PartialEq)]
pub struct Share {
    /// `continent` or `region`.
    pub level: &'static str,
    pub code: String,
    pub group: String,
    pub fraction: Option<f64>,
    pub low: Option<f64>,
    pub high: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Ancestry {
    pub layer: Layer,
    pub shares: Vec<Share>,
    /// Step 25's placement on the panel, as the summary gives it
    /// (`population`, `panel`, `low_confidence`, `mixed`, `second_population`).
    pub placement: Option<Value>,
}

/// Reads the global ancestry.
pub fn ancestry(ctx: &Ctx<'_>) -> Ancestry {
    let fine = input::section(ctx.summary, "ancestry_fine");
    let mut shares = Vec::new();
    if let Ok((_, data)) = &fine {
        for level in ["continent", "region"] {
            for r in list(data, level) {
                let (Some(code), Some(group)) = (text(r, "code"), text(r, "group")) else {
                    continue;
                };
                shares.push(Share {
                    level,
                    code: code.to_owned(),
                    group: group.to_owned(),
                    fraction: num(r, "fraction"),
                    low: num(r, "low"),
                    high: num(r, "high"),
                });
            }
        }
    }
    let placement = input::section(ctx.summary, "prs")
        .ok()
        .and_then(|(_, d)| get(d, "ancestry"))
        .filter(|v| matches!(v, Value::Object(o) if !o.is_empty()))
        .cloned();
    let mut layer = Layer::new("26b", "Ancestry");
    layer.caveat = "Shares of reference groups, not a nationality or an identity; groups the \
         panel lacks cannot be found."
        .to_owned();
    layer.source = ctx.rel("{sample}/ancestry_fine/{sample}_ancestry_fine.tsv");
    if let Ok((source, _)) = &fine {
        layer.source = format!("{}/{source}", ctx.run);
    }
    if fine.is_err() && placement.is_none() {
        let why = fine.err().unwrap_or_default();
        layer.note = Some(why_none(ctx, why));
    } else {
        layer.state = State::Ok;
        layer.count = shares.len();
        layer.totals = Some((shares.len(), shares.len()));
        layer.empty = Some("No ancestry share was written.".to_owned());
        if let Err(why) = fine {
            layer.note = Some(format!(
                "no fine-grained shares (step 26b): {}",
                why_none(ctx, why)
            ));
        }
    }
    Ancestry {
        layer,
        shares,
        placement,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Stretch {
    pub chrom: usize,
    pub s: u64,
    pub e: u64,
    /// 1 or 2.
    pub hap: u8,
    pub code: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Paint {
    pub layer: Layer,
    pub rows: Vec<Stretch>,
}

/// Parses the painting BED: rows on the map's chromosomes and the rows read.
pub fn parse_paint(input: impl BufRead, name: &str) -> Result<(Vec<Stretch>, usize), String> {
    let mut rows = Vec::new();
    let mut all = 0usize;
    for (i, line) in input.lines().enumerate() {
        let at = |why: String| format!("{name}:{}: {why}", i + 1);
        let line = line.map_err(|e| at(e.to_string()))?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            return Err(at(format!("expected 5 columns, found {}", f.len())));
        }
        let int = |x: &str, what: &str| {
            x.parse::<u64>()
                .map_err(|_| at(format!("{what} is not a whole number: {x:?}")))
        };
        let (s, e) = (int(f[1], "start")?, int(f[2], "end")?);
        if e <= s {
            return Err(at(format!("end {e} is not after start {s}")));
        }
        let hap = match f[3] {
            "1" => 1,
            "2" => 2,
            x => return Err(at(format!("haplotype is not 1 or 2: {x:?}"))),
        };
        all += 1;
        let Some(chrom) = chrom_index(f[0]) else {
            continue;
        };
        rows.push(Stretch {
            chrom,
            s,
            e,
            hap,
            code: f[4].to_owned(),
        });
    }
    rows.sort_by(|a, b| (a.chrom, a.hap, a.s, a.e).cmp(&(b.chrom, b.hap, b.s, b.e)));
    Ok((rows, all))
}

/// Reads the painting.
pub fn paint(ctx: &Ctx<'_>) -> Paint {
    let (step, name) = ("26b", "Ancestry painting");
    let rel = ctx.rel(PAINT_PATH);
    let caveat = "Each stretch is the continental group the model found likeliest for that \
         stretch of one copy; short stretches and the edges between groups are the least sure."
        .to_owned();
    let found = match ctx.file(PAINT_PATH) {
        Ok(f) => f,
        Err(note) => {
            let mut l = crate::unreadable(step, name, rel, note);
            l.caveat = caveat;
            return Paint {
                layer: l,
                rows: Vec::new(),
            };
        }
    };
    let Some(abs) = found else {
        let mut l = crate::missing(
            step,
            name,
            rel,
            "step 26b has not painted this genome (it runs only with its panel)".to_owned(),
        );
        l.caveat = caveat;
        return Paint {
            layer: l,
            rows: Vec::new(),
        };
    };
    let file = abs
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    match og_io::open(&abs)
        .map_err(|e| format!("{file}: {e}"))
        .and_then(|i| parse_paint(i, &file))
    {
        Ok((rows, all)) => {
            let mut layer = Layer::new(step, name);
            layer.state = State::Ok;
            layer.source = rel;
            layer.caveat = caveat;
            layer.count = rows.len();
            layer.totals = Some((all, rows.len()));
            layer.empty = Some("The painting holds no stretch.".to_owned());
            Paint { layer, rows }
        }
        Err(note) => {
            let mut l = crate::unreadable(step, name, rel, note);
            l.caveat = caveat;
            Paint {
                layer: l,
                rows: Vec::new(),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn painting_rows() {
        let text = "#chrom\tstart\tend\thap\tgroup\nchr2\t0\t500\t2\tAFR\nchr1\t10\t20\t1\tWEA\nchrM\t0\t9\t1\tWEA\n";
        let (rows, all) = parse_paint(text.as_bytes(), "p.bed").unwrap();
        assert_eq!(all, 3);
        assert_eq!(rows.len(), 2);
        assert_eq!(
            (rows[0].chrom, rows[0].hap, rows[0].code.as_str()),
            (0, 1, "WEA")
        );
        assert!(parse_paint("chr1\t5\t5\t1\tX\n".as_bytes(), "p.bed").is_err());
        assert!(parse_paint("chr1\t5\t6\t3\tX\n".as_bytes(), "p.bed").is_err());
    }
}
