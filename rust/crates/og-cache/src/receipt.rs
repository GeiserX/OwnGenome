//! The receipt: `<output>.ogkey`, written beside each output a step seals.
//!
//! It holds the step, its recipe (with its `CACHE_RECIPE` number, images and
//! og identity in the clear, so a reader can tell output of older code), its
//! settings, the id of every input by
//! role, the lineage (each role the output depends on through any chain of
//! steps, with its id), the digest of every output and the key. It holds no
//! path, sample name or genotype. The key is the SHA-256 of a canonical text
//! of the format, step, recipe, settings and inputs, so it never depends on
//! how JSON orders or spaces its fields.

use crate::digest::{FileDigest, is_sha256, sha256_hex};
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

/// Where the receipt of `output` lives: the same path with [`SUFFIX`].
pub fn receipt_path(output: &Path) -> PathBuf {
    let mut s = OsString::from(output.as_os_str());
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

    /// The id of the output this receipt sits beside: one per step run and
    /// output role, whatever bytes a run wrote (a tool that stamps a date
    /// gives new bytes but the same id).
    pub fn output_id(&self) -> String {
        format!(
            "out:{}",
            sha256_hex(format!("{}\t{}", self.key, self.this).as_bytes())
        )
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
        if self.adopted {
            o.insert("adopted".into(), Value::Bool(true));
        }
        if self.legacy {
            o.insert("legacy".into(), Value::Bool(true));
        }
        o.insert("key".into(), Value::String(self.key.clone()));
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
        let r = Receipt {
            step: s("step")?,
            cache_recipe: o.get("cache_recipe")?.as_u64()?,
            images,
            og,
            recipe: s("recipe")?,
            params: strings("params")?,
            inputs,
            lineage: strings("lineage")?,
            outputs,
            key: s("key")?,
            this: s("self")?,
            adopted: o.get("adopted").and_then(Value::as_bool).unwrap_or(false),
            legacy: o.get("legacy").and_then(Value::as_bool).unwrap_or(false),
        };
        // The key must be the key of what the receipt says, and the recipe
        // the hash of its number, images and og; a receipt edited by hand is
        // no receipt.
        let key = compute_key(&r.step, &r.recipe, &r.params, &r.inputs);
        let recipe = recipe_hash(r.cache_recipe, &r.images, r.og.as_deref());
        (r.key == key && r.recipe == recipe && r.outputs.contains_key(&r.this)).then_some(r)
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
            lineage: BTreeMap::new(),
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
}
