//! The receipt: `<output>.ogkey`, written beside each output a step seals.
//!
//! It holds the step, its recipe (with its `CACHE_RECIPE` number, images and
//! og identity in the clear, so a reader can tell output of older code), its
//! settings, the id of every input by
//! role, the lineage (each role the output depends on through any chain of
//! steps, with its id), the digest of every output and the key. It holds no
//! path, sample name or genotype. The key is the SHA-256 of a canonical text
//! of the format, step, recipe, settings and inputs, so it never depends on
//! how JSON orders or spaces its fields. The `sum` covers the rest the same
//! way (the lineage, the outputs, `self` and the legacy marks), so a receipt
//! damaged or edited in any field is no receipt.

use crate::action::ABSENT;
use crate::digest::{FileDigest, is_mark, is_sha256, sha256_hex};
use serde_json::{Map, Value};
use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

/// The `format` of every receipt this code writes and reads.
pub const FORMAT: &str = "og-receipt-1";

/// The suffix of a receipt beside its output.
pub const SUFFIX: &str = ".ogkey";

/// A receipt, as written beside the output named by `this`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Receipt {
    pub step: String,
    /// The step's `CACHE_RECIPE` number.
    pub cache_recipe: u64,
    pub images: Vec<String>,
    /// og's identity, for a step whose output og computes.
    pub og: Option<String>,
    /// [`recipe_hash`] of the three above.
    pub recipe: String,
    pub params: BTreeMap<String, String>,
    /// Every input by role: its id, or None for an optional input that is absent.
    pub inputs: BTreeMap<String, Option<String>>,
    /// The [`mark`](crate::digest::mark) of an alignment in `inputs`, taken
    /// with the full read the seal made. Only on a disk with no memo.
    pub marks: BTreeMap<String, String>,
    pub lineage: BTreeMap<String, String>,
    pub outputs: BTreeMap<String, FileDigest>,
    pub key: String,
    /// The role of the output this receipt sits beside.
    pub this: String,
    /// Written for an output made before receipts existed (docs/design/cache-keys.md).
    pub adopted: bool,
    /// Made from a legacy input: an adopted output, one made from one, or a
    /// prerequisite from before receipts. No better proven than that input.
    pub legacy: bool,
}

/// Where the receipt of `output` lives: the same path with [`SUFFIX`]. The
/// receipt of a folder is beside it, also when its path ends with a slash.
pub fn receipt_path(output: &Path) -> PathBuf {
    let mut s = OsString::from(output.components().as_path().as_os_str());
    s.push(SUFFIX);
    PathBuf::from(s)
}

/// Tabs, newlines and backslashes escaped, so each canonical line splits
/// one way only.
fn esc(s: &str) -> String {
    s.replace('\\', "\\\\")
        .replace('\t', "\\t")
        .replace('\n', "\\n")
}

/// The key of a step run: the SHA-256 of the canonical text of its format,
/// step, recipe, settings and inputs.
pub fn compute_key(
    step: &str,
    recipe: &str,
    params: &BTreeMap<String, String>,
    inputs: &BTreeMap<String, Option<String>>,
) -> String {
    let mut s = format!("format\t{FORMAT}\nstep\t{}\nrecipe\t{recipe}\n", esc(step));
    for (k, v) in params {
        s.push_str(&format!("param\t{}\t{}\n", esc(k), esc(v)));
    }
    for (k, v) in inputs {
        s.push_str(&format!(
            "input\t{}\t{}\n",
            esc(k),
            v.as_deref().unwrap_or("-")
        ));
    }
    sha256_hex(s.as_bytes())
}

/// Whether `lineage` holds each of `inputs` under its own role with the same
/// id ([`ABSENT`] for an optional one that is absent), as every seal writes it.
fn names_its_inputs(
    lineage: &BTreeMap<String, String>,
    inputs: &BTreeMap<String, Option<String>>,
) -> bool {
    inputs
        .iter()
        .all(|(k, id)| lineage.get(k).map(String::as_str) == Some(id.as_deref().unwrap_or(ABSENT)))
}

/// The recipe of a step: its `CACHE_RECIPE` number, its pinned images and,
/// for a step whose output og computes, og's identity.
pub fn recipe_hash(number: u64, images: &[String], og: Option<&str>) -> String {
    let images = sorted_images(images);
    let mut s = format!("cache_recipe\t{number}\n");
    for i in &images {
        s.push_str(&format!("image\t{}\n", esc(i)));
    }
    if let Some(og) = og {
        s.push_str(&format!("og\t{}\n", esc(og)));
    }
    sha256_hex(s.as_bytes())
}

/// Images sorted and without repeats, as the recipe counts them.
pub fn sorted_images(images: &[String]) -> Vec<String> {
    let mut images = images.to_vec();
    images.sort();
    images.dedup();
    images
}

impl Receipt {
    /// Whether the output is legacy: adopted, or made from a legacy input.
    pub fn is_legacy(&self) -> bool {
        self.adopted || self.legacy
    }

    /// The SHA-256 of the canonical text of the whole receipt: its key (which
    /// covers the step, recipe, settings and inputs) and every other field.
    fn sum(&self) -> String {
        let mut s = format!("format\t{FORMAT}\nkey\t{}\n", self.key);
        for (k, v) in &self.lineage {
            s.push_str(&format!("lineage\t{}\t{}\n", esc(k), esc(v)));
        }
        for (k, d) in &self.outputs {
            s.push_str(&format!("output\t{}\t{}\t{}\n", esc(k), d.sha256, d.size));
        }
        s.push_str(&format!(
            "self\t{}\nadopted\t{}\nlegacy\t{}\n",
            esc(&self.this),
            self.adopted,
            self.legacy
        ));
        // A receipt with no marks has the sum it had before there were any.
        for (k, v) in &self.marks {
            s.push_str(&format!("mark\t{}\t{}\n", esc(k), esc(v)));
        }
        sha256_hex(s.as_bytes())
    }

    pub fn to_json(&self) -> String {
        let strings = |m: &BTreeMap<String, String>| {
            Value::Object(
                m.iter()
                    .map(|(k, v)| (k.clone(), Value::String(v.clone())))
                    .collect::<Map<_, _>>(),
            )
        };
        let mut o = Map::new();
        o.insert("format".into(), Value::String(FORMAT.into()));
        o.insert("step".into(), Value::String(self.step.clone()));
        o.insert("cache_recipe".into(), Value::from(self.cache_recipe));
        o.insert(
            "images".into(),
            Value::Array(self.images.iter().cloned().map(Value::String).collect()),
        );
        if let Some(og) = &self.og {
            o.insert("og".into(), Value::String(og.clone()));
        }
        o.insert("recipe".into(), Value::String(self.recipe.clone()));
        o.insert("params".into(), strings(&self.params));
        o.insert(
            "inputs".into(),
            Value::Object(
                self.inputs
                    .iter()
                    .map(|(k, v)| (k.clone(), v.clone().map_or(Value::Null, Value::String)))
                    .collect(),
            ),
        );
        if !self.marks.is_empty() {
            o.insert("marks".into(), strings(&self.marks));
        }
        o.insert("lineage".into(), strings(&self.lineage));
        o.insert(
            "outputs".into(),
            Value::Object(
                self.outputs
                    .iter()
                    .map(|(k, d)| {
                        let mut e = Map::new();
                        e.insert("sha256".into(), Value::String(d.sha256.clone()));
                        e.insert("size".into(), Value::from(d.size));
                        (k.clone(), Value::Object(e))
                    })
                    .collect(),
            ),
        );
        o.insert("self".into(), Value::String(self.this.clone()));
        if self.is_legacy() {
            o.insert("legacy_policy".into(), Value::from(2));
        }
        if self.adopted {
            o.insert("adopted".into(), Value::Bool(true));
        }
        if self.legacy {
            o.insert("legacy".into(), Value::Bool(true));
        }
        o.insert("key".into(), Value::String(self.key.clone()));
        o.insert("sum".into(), Value::String(self.sum()));
        let mut text = serde_json::to_string_pretty(&Value::Object(o)).unwrap_or_default();
        text.push('\n');
        text
    }

    /// A receipt from its text; None when it is not one this code writes.
    pub fn parse(text: &str) -> Option<Receipt> {
        let v: Value = serde_json::from_str(text).ok()?;
        let o = v.as_object()?;
        if o.get("format")?.as_str()? != FORMAT {
            return None;
        }
        let s = |k: &str| o.get(k).and_then(Value::as_str).map(str::to_owned);
        let strings = |k: &str| -> Option<BTreeMap<String, String>> {
            o.get(k)?
                .as_object()?
                .iter()
                .map(|(k, v)| Some((k.clone(), v.as_str()?.to_owned())))
                .collect()
        };
        let inputs = o
            .get("inputs")?
            .as_object()?
            .iter()
            .map(|(k, v)| match v {
                Value::Null => Some((k.clone(), None)),
                Value::String(s) => Some((k.clone(), Some(s.clone()))),
                _ => None,
            })
            .collect::<Option<BTreeMap<_, _>>>()?;
        let outputs = o
            .get("outputs")?
            .as_object()?
            .iter()
            .map(|(k, v)| {
                let sha256 = v.get("sha256")?.as_str()?.to_owned();
                let size = v.get("size")?.as_u64()?;
                is_sha256(&sha256).then(|| (k.clone(), FileDigest { sha256, size }))
            })
            .collect::<Option<BTreeMap<_, _>>>()?;
        let images = o
            .get("images")?
            .as_array()?
            .iter()
            .map(|v| v.as_str().map(str::to_owned))
            .collect::<Option<Vec<_>>>()?;
        let og = match o.get("og") {
            None => None,
            Some(v) => Some(v.as_str()?.to_owned()),
        };
        // A mark is absent or a boolean; anything else is damage, not "no".
        let mark = |k: &str| match o.get(k) {
            None => Some(false),
            Some(v) => v.as_bool(),
        };
        let r = Receipt {
            step: s("step")?,
            cache_recipe: o.get("cache_recipe")?.as_u64()?,
            images,
            og,
            recipe: s("recipe")?,
            params: strings("params")?,
            inputs,
            marks: match o.get("marks") {
                None => BTreeMap::new(),
                Some(_) => strings("marks")?,
            },
            lineage: strings("lineage")?,
            outputs,
            key: s("key")?,
            this: s("self")?,
            adopted: mark("adopted")?,
            legacy: mark("legacy")?,
        };
        if r.is_legacy() && o.get("legacy_policy")?.as_u64()? != 2 {
            return None;
        }
        // The key must be the key of what the receipt says, the recipe the
        // hash of its number, images and og, the sum that of the whole, and
        // the lineage must name every input; a receipt edited by hand is no
        // receipt.
        let key = compute_key(&r.step, &r.recipe, &r.params, &r.inputs);
        let recipe = recipe_hash(r.cache_recipe, &r.images, r.og.as_deref());
        (r.key == key
            && r.recipe == recipe
            && s("sum")? == r.sum()
            && names_its_inputs(&r.lineage, &r.inputs)
            && r.marks
                .iter()
                .all(|(k, m)| is_mark(m) && matches!(r.inputs.get(k), Some(Some(_))))
            && r.outputs.contains_key(&r.this))
        .then_some(r)
    }

    /// The receipt beside `output`: None when there is none or it does not
    /// parse as one.
    pub fn read(output: &Path) -> io::Result<Option<Receipt>> {
        match fs::read_to_string(receipt_path(output)) {
            Ok(text) => Ok(Receipt::parse(&text)),
            Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
            Err(e) if e.kind() == io::ErrorKind::InvalidData => Ok(None),
            Err(e) => Err(e),
        }
    }

    /// Writes this receipt beside `output`, atomically.
    pub fn write(&self, output: &Path) -> io::Result<()> {
        og_io::write_atomic(receipt_path(output), self.to_json().as_bytes())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Receipt {
        let mut inputs = BTreeMap::new();
        inputs.insert("alignment".to_owned(), Some("sha256:ab".to_owned()));
        inputs.insert("pon".to_owned(), None);
        let mut params = BTreeMap::new();
        params.insert("intervals".to_owned(), "chip".to_owned());
        let recipe = recipe_hash(1, &[], None);
        let key = compute_key("29", &recipe, &params, &inputs);
        let mut outputs = BTreeMap::new();
        outputs.insert(
            "vcf".to_owned(),
            FileDigest {
                sha256: sha256_hex(b"x"),
                size: 1,
            },
        );
        Receipt {
            step: "29".into(),
            cache_recipe: 1,
            images: Vec::new(),
            og: None,
            recipe,
            params,
            inputs,
            marks: BTreeMap::new(),
            lineage: BTreeMap::from([
                ("alignment".to_owned(), "sha256:ab".to_owned()),
                ("pon".to_owned(), ABSENT.to_owned()),
                ("reads".to_owned(), "sha256:cd".to_owned()),
            ]),
            outputs,
            key,
            this: "vcf".into(),
            adopted: false,
            legacy: false,
        }
    }

    #[test]
    fn round_trips_and_refuses_an_edited_receipt() {
        let r = sample();
        assert_eq!(Receipt::parse(&r.to_json()), Some(r.clone()));
        let edited = r.to_json().replace("\"chip\"", "\"genome\"");
        assert_eq!(Receipt::parse(&edited), None);
        assert_eq!(Receipt::parse("{}"), None);
        // A number edited to pass as the current recipe: the recipe hash
        // no longer matches it.
        let raised = r
            .to_json()
            .replace("\"cache_recipe\": 1", "\"cache_recipe\": 2");
        assert_ne!(raised, r.to_json());
        assert_eq!(Receipt::parse(&raised), None);
    }

    #[test]
    fn damage_in_any_field_is_no_receipt() {
        let mut r = sample();
        r.legacy = true;
        let text = r.to_json();
        assert_eq!(Receipt::parse(&text), Some(r.clone()));
        let edit = |f: &dyn Fn(&mut Map<String, Value>)| {
            let mut v: Value = serde_json::from_str(&text).unwrap();
            f(v.as_object_mut().unwrap());
            let t = v.to_string();
            assert_ne!(v, serde_json::from_str::<Value>(&text).unwrap());
            Receipt::parse(&t)
        };
        let set = |k: &'static str, v: Value| edit(&move |o| drop(o.insert(k.into(), v.clone())));
        // A source gone from the lineage, or another id there.
        for role in ["alignment", "pon", "reads"] {
            assert_eq!(
                edit(&|o| drop(o["lineage"].as_object_mut().unwrap().remove(role))),
                None
            );
            assert_eq!(
                edit(&|o| o["lineage"][role] = "sha256:ee".into()),
                None,
                "{role}"
            );
        }
        // The marks: gone, turned off, or no boolean.
        assert_eq!(edit(&|o| drop(o.remove("legacy"))), None);
        for v in [false.into(), "true".into(), 1.into(), Value::Null] {
            assert_eq!(set("legacy", v), None);
        }
        for v in [Value::from("yes"), Value::Null, true.into()] {
            assert_eq!(set("adopted", v), None);
        }
        assert_eq!(edit(&|o| o["outputs"]["vcf"]["size"] = 2.into()), None);
        assert_eq!(edit(&|o| drop(o.remove("sum"))), None);
        // The lineage must name the inputs even when the sum fits it.
        r.lineage.remove("alignment");
        assert_eq!(Receipt::parse(&r.to_json()), None);
        // Spacing and the order of the fields say nothing.
        let compact = serde_json::from_str::<Value>(&text).unwrap().to_string();
        assert!(Receipt::parse(&compact).is_some());
    }

    #[test]
    fn an_absent_input_differs_from_any_file() {
        let p = BTreeMap::new();
        let mut a = BTreeMap::new();
        a.insert("pon".to_owned(), None);
        let mut b = BTreeMap::new();
        b.insert(
            "pon".to_owned(),
            Some(format!("sha256:{}", sha256_hex(b""))),
        );
        assert_ne!(
            compute_key("29", "r", &p, &a),
            compute_key("29", "r", &p, &b)
        );
        assert_ne!(
            compute_key("29", "r", &p, &a),
            compute_key("29", "r", &p, &BTreeMap::new())
        );
    }

    #[test]
    fn the_recipe_ignores_image_order_and_counts_og_only_when_asked() {
        let i = vec!["b@sha256:2".to_owned(), "a@sha256:1".to_owned()];
        let j = vec!["a@sha256:1".to_owned(), "b@sha256:2".to_owned()];
        assert_eq!(recipe_hash(1, &i, None), recipe_hash(1, &j, None));
        assert_ne!(recipe_hash(1, &i, None), recipe_hash(2, &i, None));
        assert_ne!(recipe_hash(1, &i, None), recipe_hash(1, &i, Some("t")));
    }

    #[test]
    fn a_mark_is_under_the_sum_and_a_receipt_without_one_keeps_its_old_sum() {
        let plain = sample().to_json();
        assert!(!plain.contains("marks"));
        assert!(
            plain.contains("65ffbb33bb1d67f02f918c4ae7aedd11337cbd800a07532111cec8ef022da87a"),
            "the receipts already on disk stay valid"
        );
        let ends = format!("{} {}", sha256_hex(b"a"), sha256_hex(b"b"));
        let mut r = sample();
        r.marks
            .insert("alignment".into(), format!("70 12.000000005 {ends}"));
        let text = r.to_json();
        assert_eq!(Receipt::parse(&text), Some(r.clone()));
        // Another size, the marks gone, and marks put into a plain receipt.
        let mut v: Value = serde_json::from_str(&text).unwrap();
        v["marks"]["alignment"] = Value::String(format!("71 12.000000005 {ends}"));
        assert_eq!(Receipt::parse(&v.to_string()), None);
        v.as_object_mut().unwrap().remove("marks");
        assert_eq!(Receipt::parse(&v.to_string()), None);
        let mut v: Value = serde_json::from_str(&plain).unwrap();
        v["marks"] = serde_json::json!({"alignment": format!("70 12.000000005 {ends}")});
        assert_eq!(Receipt::parse(&v.to_string()), None);
        // Damage with a sum that fits it is still no receipt.
        for (role, mark) in [
            ("alignment", "70 12.000000005 ab cd".to_owned()),
            ("alignment", format!("70 12.5 {ends}")),
            ("pon", format!("70 12.000000005 {ends}")),
            ("other", format!("70 12.000000005 {ends}")),
        ] {
            let mut r = sample();
            r.marks.insert(role.into(), mark.clone());
            assert_eq!(Receipt::parse(&r.to_json()), None, "{role}: {mark}");
        }
    }
}
