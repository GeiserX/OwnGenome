//! The links between step 06's hits after some of them are withheld.
//!
//! [`crate::join::tag_near`] words each hit by the hits beside it: a part of a
//! combined record is named as no other hit's possible allele, for one. So a
//! hit that stays can tell of one that does not, by the allele it names and by
//! the links it lacks. [`relink`] gives the hits that stay the links they have
//! among themselves.

use std::collections::HashSet;

use crate::join::{WINDOW, tag};
use crate::text::{info_add, info_flag, info_get, info_without, nth, split};
use crate::{PART_DOUBT, SHARED_COPY, info_text, part_doubt_where, text_of_info};

const LINKS: [&[u8]; 4] = [
    b"PGP_ONE_ALLELE",
    b"PGP_PART_OF",
    SHARED_COPY,
    b"PGP_NEIGHBOUR",
];

const JOINED_FROM: &[u8] = b"PGP_JOINED_FROM";

/// The `CHROM:POS:REF:ALT` keys of a tag.
fn keys(info: &str, tag: &[u8]) -> Vec<String> {
    split(info_get(info.as_bytes(), tag), b'|')
        .into_iter()
        .filter(|k| !k.is_empty())
        .map(|k| String::from_utf8_lossy(k).into_owned())
        .collect()
}

/// The first four fields of a key or of a neighbour entry.
fn allele(entry: &str) -> Option<(&str, u64, &str, &str)> {
    let mut f = entry.split(':');
    Some((f.next()?, f.next()?.parse().ok()?, f.next()?, f.next()?))
}

fn key_of(entry: &str) -> String {
    entry.splitn(5, ':').take(4).collect::<Vec<_>>().join(":")
}

/// The INFO of a combined record without the names of its parts in `gone`. The
/// record stays one: with no part left to name, its tag holds `.`.
fn without_parts(info: &[u8], gone: &HashSet<String>) -> Vec<u8> {
    let text = String::from_utf8_lossy(info);
    let mut parts = keys(&text, JOINED_FROM);
    parts.retain(|k| !gone.contains(k));
    if parts.is_empty() {
        parts.push(".".to_owned());
    }
    let doubt = part_doubt_where(
        &text_of_info(info_get(info, PART_DOUBT)),
        |chrom, first, last| {
            !gone.iter().filter_map(|k| allele(k)).any(|(c, p, r, _)| {
                (c, p, p.saturating_add((r.len() as u64).saturating_sub(1))) == (chrom, first, last)
            })
        },
    );
    let mut out = info_without(info, &[JOINED_FROM, PART_DOUBT]);
    out = info_add(
        &out,
        &[JOINED_FROM, b"=", parts.join("|").as_bytes()].concat(),
    );
    if !doubt.is_empty() {
        out = info_add(&out, &[PART_DOUBT, b"=", &info_text(&doubt)].concat());
    }
    out
}

/// The INFO of each record of `records` (VCF rows by column) that `kept` marks,
/// in order, with no link to a record that it does not mark or to an allele
/// that `show` (chromosome, first and last base of its REF) closes.
/// Nothing says that a link was taken out. A combined record that stays names
/// none of its parts that do not, neither as a part nor as a doubt.
pub fn relink(
    records: &[Vec<String>],
    kept: &[bool],
    show: &dyn Fn(&str, u64, u64) -> bool,
) -> Vec<String> {
    let cell = |r: &[String], i: usize| r.get(i).cloned().unwrap_or_default();
    let key = |r: &[String]| [0, 1, 3, 4].map(|i| cell(r, i)).join(":");
    let (stay, gone): (Vec<_>, Vec<_>) = records.iter().zip(kept).partition(|(_, kept)| **kept);
    let gone: HashSet<String> = gone.iter().map(|(r, _)| key(r)).collect();
    let open = |k: &str| {
        allele(k).is_some_and(|(chrom, first, reference, _)| {
            let last = first.saturating_add((reference.len() as u64).saturating_sub(1));
            show(chrom, first, last)
        })
    };
    // A record can go by its gene alone, from a place that `show` lets through.
    let closed = |k: &String| gone.contains(k) || !open(k);
    let near_closed = |e: &String| closed(&key_of(e));
    let unnamed = |info: &str| keys(info, JOINED_FROM).iter().any(|k| gone.contains(k));
    let infos = stay.iter().map(|(r, _)| cell(r, 7));
    let linked = |info: &str| {
        let links = [&b"PGP_ONE_ALLELE"[..], b"PGP_PART_OF"];
        links.iter().flat_map(|t| keys(info, t)).collect::<Vec<_>>()
    };
    let touched = infos.clone().any(|info| {
        linked(&info).iter().any(closed)
            || keys(&info, b"PGP_NEIGHBOUR").iter().any(near_closed)
            || unnamed(&info)
    });
    if !touched {
        return infos.collect();
    }
    let text: String = stay.iter().map(|(r, _)| r.join("\t") + "\n").collect();
    let mut tagged = Vec::new();
    if tag(text.as_bytes(), WINDOW, &mut tagged).is_err() {
        tagged.clear();
    }
    let tagged: Vec<&[u8]> = split(&tagged, b'\n');
    stay.iter()
        .enumerate()
        .map(|(i, (record, _))| {
            let old = cell(record, 7);
            let new = nth(&split(nth(&tagged, i + 1), b'\t'), 8);
            let new = String::from_utf8_lossy(new);
            let before = linked(&old);
            let near = keys(&old, b"PGP_NEIGHBOUR");
            // Named by both tags: the records of that call disagree.
            let disputed = |k: &String| before.contains(k) && near.iter().any(|e| key_of(e) == *k);
            let mut info = info_without(old.as_bytes(), &LINKS);
            let mut named = Vec::new();
            for tag in [&b"PGP_PART_OF"[..], b"PGP_ONE_ALLELE"] {
                let links: Vec<String> = keys(&new, tag).into_iter().filter(|k| open(k)).collect();
                if !links.is_empty() {
                    let item = [tag, b"=", links.join("|").as_bytes()].concat();
                    info = info_add(&info, &item);
                    named.extend(links);
                }
            }
            if unnamed(&old) {
                info = without_parts(&info, &gone);
            }
            let joined = !info_get(old.as_bytes(), JOINED_FROM).is_empty();
            let shared = if joined || named == before {
                info_flag(old.as_bytes(), SHARED_COPY)
            } else {
                !named.is_empty()
                    && info_flag(new.as_bytes(), SHARED_COPY)
                    && !named.iter().any(disputed)
            };
            if shared {
                info = info_add(&info, SHARED_COPY);
            }
            let beside: Vec<String> = near
                .iter()
                .filter(|e| !near_closed(e))
                .filter(|e| {
                    let k = key_of(e);
                    !named.contains(&k) || before.contains(&k)
                })
                .cloned()
                .collect();
            if !beside.is_empty() {
                let item = [&b"PGP_NEIGHBOUR="[..], beside.join("|").as_bytes()].concat();
                info = info_add(&info, &item);
            }
            String::from_utf8_lossy(&info).into_owned()
        })
        .collect()
}
