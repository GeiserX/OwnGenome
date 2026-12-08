//! `og dev evidence y-bench`: the Y haplogroup benchmark.

use crate::output::{lines, publish, read_text};
use std::collections::{BTreeSet, HashMap};
use std::io::Write;
use std::path::Path;

/// The current YFull tree as `y-bench` reads it: each branch's parent and
/// depth, its id, and the branches every id and every SNP name sits on.
struct YTree {
    /// The parent's index; the root's is `usize::MAX`.
    parent: Vec<usize>,
    depth: Vec<u32>,
    ids: Vec<String>,
    by_id: HashMap<String, Vec<usize>>,
    by_snp: HashMap<String, Vec<usize>>,
}

fn read_ytree(path: &str) -> Result<YTree, String> {
    use pycompat::json::{self, Value};
    let text = read_text(Path::new(path))?;
    let root = json::loads(&text).map_err(|e| format!("{path}: {e}"))?;
    let mut t = YTree {
        parent: Vec::new(),
        depth: Vec::new(),
        ids: Vec::new(),
        by_id: HashMap::new(),
        by_snp: HashMap::new(),
    };
    let mut stack: Vec<(&Value, usize, u32)> = vec![(&root, usize::MAX, 0)];
    while let Some((v, parent, depth)) = stack.pop() {
        let Value::Object(m) = v else {
            return Err(format!("{path}: a branch is not a JSON object"));
        };
        let text_of = |key: &str| match m.get(key) {
            Some(Value::Str(s)) => Ok(s.trim()),
            None | Some(Value::Null) => Ok(""),
            Some(_) => Err(format!("{path}: a branch's '{key}' is not text")),
        };
        let i = t.parent.len();
        let id = text_of("id")?.to_owned();
        for name in text_of("snps")?.split([',', '/']).map(str::trim) {
            if !name.is_empty() {
                let at = t.by_snp.entry(name.to_owned()).or_default();
                if at.last() != Some(&i) {
                    at.push(i);
                }
            }
        }
        if !id.is_empty() {
            t.by_id.entry(id.clone()).or_default().push(i);
        }
        t.parent.push(parent);
        t.depth.push(depth);
        t.ids.push(id);
        match m.get("children") {
            Some(Value::Array(kids)) => {
                for k in kids.iter().rev() {
                    stack.push((k, i, depth + 1));
                }
            }
            None | Some(Value::Null) => {}
            Some(_) => return Err(format!("{path}: a branch's 'children' is not a list")),
        }
    }
    if t.parent.len() < 2 {
        return Err(format!("{path}: the tree has no branch below its root"));
    }
    Ok(t)
}

/// A branch name without Yleaf's marks: `R-M269*(xR-L23)` is `R-M269`.
fn bare(name: &str) -> &str {
    name.split(['*', '(']).next().unwrap_or("").trim()
}

/// The SNP of a name written `<clade>-<SNP>` (`R1b-DF27` is `DF27`), or the
/// whole name when it has no dash.
fn snp_of(name: &str) -> &str {
    name.split_once('-').map_or(name, |(_, snp)| snp)
}

impl YTree {
    fn one(v: Option<&Vec<usize>>) -> Option<usize> {
        v.filter(|v| v.len() == 1).map(|v| v[0])
    }

    /// The branch a published call names: the one branch that carries its
    /// SNP. A SNP name YFull gives to two branches (a recurrent mutation,
    /// `M356` on `C-K98` and `T-Y31540`) is settled by the clade letter of
    /// the published name (`C5-M356` is in C), never by anything else. A
    /// published call is the truth, so a SNP the tree does not have, or one
    /// the letter does not settle, is an error, never a guess.
    fn published(&self, name: &str) -> Result<usize, String> {
        let n = bare(name);
        let snp = snp_of(n);
        let Some(at) = self.by_snp.get(snp) else {
            return Err(format!(
                "published call '{name}': SNP {snp} is on no branch of the tree"
            ));
        };
        if let [one] = at[..] {
            return Ok(one);
        }
        let letter = n.chars().next();
        let same: Vec<usize> = at
            .iter()
            .copied()
            .filter(|&i| self.ids[i].chars().next() == letter)
            .collect();
        match same[..] {
            [one] => Ok(one),
            _ => Err(format!(
                "published call '{name}': SNP {snp} is on {} branches of the tree, {} of them in clade {}",
                at.len(),
                same.len(),
                letter.unwrap_or('?')
            )),
        }
    }

    /// The branch a tool's call names: its id on the tree, else the one
    /// branch carrying the SNP after the dash (a branch renamed since the
    /// tool's tree). `Ok(None)` is no call; `Err` a name the tree cannot place.
    fn call(&self, name: &str) -> Result<Option<usize>, ()> {
        let n = bare(name);
        if n.is_empty() || n == "NA" || n == "." {
            return Ok(None);
        }
        Self::one(self.by_id.get(n))
            .or_else(|| Self::one(self.by_snp.get(snp_of(n))))
            .map(Some)
            .ok_or(())
    }

    fn is_ancestor(&self, a: usize, mut b: usize) -> bool {
        while b != usize::MAX && self.depth[b] > self.depth[a] {
            b = self.parent[b];
        }
        b == a
    }

    fn common(&self, mut a: usize, mut b: usize) -> usize {
        while a != b {
            if self.depth[a] >= self.depth[b] {
                a = self.parent[a];
            } else {
                b = self.parent[b];
            }
        }
        a
    }
}

/// What a tool's call is, against the published branch.
const RESULTS: [&str; 7] = [
    "exact",
    "below",
    "ancestor",
    "sibling",
    "wrong",
    "no_call",
    "unknown_name",
];

/// One of [`RESULTS`]: the published branch itself, a branch below it
/// (the same line, placed deeper than the published call went), one above
/// it only, a branch that splits off at the published branch's parent, one
/// that splits off higher, no call, or a name the tree cannot place.
fn classify(t: &YTree, truth: usize, call: Result<Option<usize>, ()>) -> (usize, Option<usize>) {
    let c = match call {
        Err(()) => return (6, None),
        Ok(None) => return (5, None),
        Ok(Some(c)) => c,
    };
    let r = if c == truth {
        0
    } else if t.is_ancestor(truth, c) {
        1
    } else if t.is_ancestor(c, truth) {
        2
    } else if t.common(truth, c) == t.parent[truth] {
        3
    } else {
        4
    };
    (r, Some(c))
}

/// `og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN`: places every
/// published and every tool call of CALLS on the tree, writes one row per
/// call to OUT and one line per tool to `out`, and fails when a tool puts
/// fewer than MIN of its men on the published branch or below it.
pub(super) fn y_bench(
    tree: &str,
    calls: &str,
    out: &str,
    min: &str,
    w: &mut dyn Write,
) -> Result<(), String> {
    let min: f64 = min
        .parse()
        .ok()
        .filter(|m: &f64| (0.0..=1.0).contains(m))
        .ok_or_else(|| format!("MIN '{min}' is not a share from 0 to 1"))?;
    let t = read_ytree(tree)?;
    let mut rows: Vec<[String; 4]> = Vec::new();
    let mut first = true;
    lines(calls, |line| {
        let line = std::str::from_utf8(line).map_err(|e| format!("{calls}: {e}"))?;
        let f: Vec<&str> = line.split('\t').collect();
        if std::mem::take(&mut first) {
            return if f == ["sample", "published", "tool", "call"] {
                Ok(())
            } else {
                Err(format!(
                    "{calls}: the header is not sample, published, tool, call"
                ))
            };
        }
        let [s, p, tool, c] = f[..] else {
            return Err(format!("{calls}: a row has {} columns, not 4", f.len()));
        };
        if s.is_empty() || p.is_empty() || tool.is_empty() {
            return Err(format!(
                "{calls}: a row has no sample, published call or tool"
            ));
        }
        rows.push([s, p, tool, c].map(str::to_owned));
        Ok(())
    })?;
    if rows.is_empty() {
        return Err(format!("{calls}: no calls"));
    }
    let mut seen = BTreeSet::new();
    let mut tools: Vec<String> = Vec::new();
    let mut counts: HashMap<String, [u64; 7]> = HashMap::new();
    let mut text = String::from(
        "sample\tpublished\ttool\tcall\tpublished_branch\tcall_branch\tresult\tlevels\n",
    );
    for [s, p, tool, c] in &rows {
        if !seen.insert((s.clone(), tool.clone())) {
            return Err(format!("{calls}: two calls of {tool} for {s}"));
        }
        let truth = t.published(p)?;
        let (r, at) = classify(&t, truth, t.call(c));
        if !counts.contains_key(tool) {
            tools.push(tool.clone());
        }
        counts.entry(tool.clone()).or_default()[r] += 1;
        let (branch, levels) = at.map_or((".".to_owned(), ".".to_owned()), |a| {
            let d = i64::from(t.depth[a]) - i64::from(t.depth[truth]);
            (t.ids[a].clone(), format!("{d:+}"))
        });
        text += &format!(
            "{s}\t{p}\t{tool}\t{c}\t{}\t{branch}\t{}\t{levels}\n",
            t.ids[truth], RESULTS[r]
        );
    }
    publish(Path::new(out), text.as_bytes())?;
    let _ = writeln!(
        w,
        "| Tool | Men | Exact | Below | Ancestor only | Sibling | Wrong | No call | Unknown name | Published branch or below |\n|---|---|---|---|---|---|---|---|---|---|"
    );
    let mut short = Vec::new();
    for tool in &tools {
        let n = counts[tool];
        let men: u64 = n.iter().sum();
        let share = (n[0] + n[1]) as f64 / men as f64;
        let cells: Vec<String> = n.iter().map(u64::to_string).collect();
        let _ = writeln!(
            w,
            "| {tool} | {men} | {} | {} of {men} ({:.1}%) |",
            cells.join(" | "),
            n[0] + n[1],
            share * 100.0
        );
        if share < min {
            short.push(format!("{tool} {:.3}", share));
        }
    }
    if short.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "y-bench gate: under {min} on the published branch or below: {}",
            short.join(", ")
        ))
    }
}
