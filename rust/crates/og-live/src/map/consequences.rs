//! An explicit local scan of the step 13 VCF. A single worker per live
//! server keeps only requested, visible, unambiguous SNVs in memory.
//! No coordinate sidecar is opened, generated or exposed to the client.
use super::mane::{Change, Fields};
use crate::server::Req;
use crate::state::{get, lock, obj, s};
use pycompat::json::Value;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, Read};
use std::os::unix::fs::MetadataExt;
use std::path::Path;
use std::sync::{Arc, Mutex};

type Targets = HashMap<String, String>;
type Hits = HashMap<String, Change>;

fn text<'a>(v: &'a Value, name: &str) -> Option<&'a str> {
    match get(v, name)? {
        Value::Str(t) => Some(t),
        _ => None,
    }
}

fn targets(doc: &Value, requested: &str) -> Targets {
    let keys: HashSet<_> = requested.lines().collect();
    let mut out = Targets::new();
    let Some(Value::Array(rows)) = get(doc, "findings") else {
        return out;
    };
    for row in rows {
        let (Some(id), Some(gene), Some(viewer)) =
            (text(row, "id"), text(row, "gene"), text(row, "viewer"))
        else {
            continue;
        };
        if !keys.contains(id) || gene.is_empty() || text(row, "gate").is_some() {
            continue;
        }
        let parts: Vec<_> = id.split('-').collect();
        let ["variant", chrom, pos, a, b] = parts.as_slice() else {
            continue;
        };
        let chrom = chrom.to_ascii_uppercase();
        if !(matches!(chrom.as_str(), "X" | "Y")
            || chrom.parse::<u8>().is_ok_and(|c| (1..=22).contains(&c)))
            || !pos.parse::<u32>().is_ok_and(|v| v > 0)
            || a == b
            || ![a, b].iter().all(|v| v.len() == 1 && "acgt".contains(**v))
            || viewer.strip_prefix("chr").unwrap_or(viewer) != format!("{chrom}:{pos}")
        {
            continue;
        }
        out.insert(id.to_owned(), gene.to_owned());
    }
    out
}

fn scan(mut input: impl BufRead, wanted: &Targets) -> Option<Hits> {
    let mut fields = None;
    let mut seen = HashSet::new();
    let mut hits = Hits::new();
    let mut line = Vec::new();
    let positions: HashSet<_> = wanted.keys().filter_map(|k| k.split('-').nth(2)).collect();
    let mut columns = false;
    let mut assembly = false;
    const MAX_LINE: u64 = 16 * 1024 * 1024;
    loop {
        line.clear();
        let n = input
            .by_ref()
            .take(MAX_LINE)
            .read_until(b'\n', &mut line)
            .ok()?;
        if n == 0 {
            break;
        }
        if n as u64 == MAX_LINE || !line.ends_with(b"\n") {
            return None;
        }
        if line.starts_with(b"#") {
            if columns {
                return None;
            }
            if line.starts_with(b"##VEP=") {
                let mut words = std::str::from_utf8(&line)
                    .ok()?
                    .split(|c: char| !c.is_ascii_alphanumeric());
                if assembly
                    || !words.clone().any(|v| v == "GRCh38")
                    || words.any(|v| v == "GRCh37" || v == "hg19")
                {
                    return None;
                }
                assembly = true;
            }
            if line.starts_with(b"##INFO=<ID=CSQ,") {
                if fields.is_some() {
                    return None;
                }
                let header = std::str::from_utf8(&line)
                    .ok()?
                    .split_once("Format: ")?
                    .1
                    .split_once('"')?
                    .0;
                fields = Some(Fields::new(header)?);
            }
            if line.starts_with(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO") {
                columns = true
            }
            continue;
        }
        if !columns {
            return None;
        }
        let mut pieces = line.split(|b| *b == b'\t');
        let chrom = std::str::from_utf8(pieces.next()?).ok()?;
        let pos = std::str::from_utf8(pieces.next()?).ok()?;
        if !positions.contains(pos) {
            continue;
        }
        let [reference] = pieces.nth(1)? else {
            continue;
        };
        let [alt] = pieces.next()? else { continue };
        let id = format!(
            "variant-{}-{pos}-{}-{}",
            chrom.strip_prefix("chr").unwrap_or(chrom),
            *reference as char,
            *alt as char
        )
        .to_ascii_lowercase();
        let Some(gene) = wanted.get(&id) else {
            continue;
        };
        if !seen.insert(id.clone()) {
            hits.remove(&id);
            continue;
        }
        if !matches!(pieces.nth(1)?, b"PASS" | b".") {
            continue;
        }
        let mut entries = std::str::from_utf8(pieces.next()?)
            .ok()?
            .trim_end()
            .split(';')
            .filter_map(|e| e.strip_prefix("CSQ="));
        if let Some(csq) = entries.next()
            && entries.next().is_none()
            && let Some(change) = fields.as_ref()?.unique(
                csq,
                gene,
                reference.to_ascii_uppercase(),
                alt.to_ascii_uppercase(),
            )
        {
            hits.insert(id, change);
        }
    }
    (assembly && columns && fields.is_some()).then_some(hits)
}

#[derive(PartialEq, Eq)]
struct Identity {
    run: String,
    requested: Targets,
    file: (u64, u64, u64, i64, i64, i64, i64),
}

fn source(root: &Path, run: &str) -> Option<(File, std::fs::Metadata)> {
    use rustix::fs::{Mode, OFlags, openat};
    let flags = OFlags::RDONLY | OFlags::CLOEXEC | OFlags::NOFOLLOW | OFlags::NONBLOCK;
    let mut dir = File::open(root).ok()?;
    for part in [run, "vep"] {
        dir = File::from(openat(&dir, part, flags | OFlags::DIRECTORY, Mode::empty()).ok()?);
    }
    let file = File::from(openat(&dir, format!("{run}_vep.vcf.gz"), flags, Mode::empty()).ok()?);
    let meta = file.metadata().ok()?;
    meta.is_file().then_some((file, meta))
}

#[derive(Clone)]
enum State {
    Scanning,
    Complete(Arc<Hits>),
    Failed,
}

type Slots = std::collections::VecDeque<(Identity, State)>;

// Keep completed reports across tab changes, but only decompress one VCF
// at a time. A lookup during another run's scan may retry on its next poll.
#[derive(Default)]
pub(crate) struct Cache(Arc<Mutex<Slots>>);

impl Cache {
    fn lookup(&self, key: Identity, file: File) -> State {
        self.lookup_with(key, move |requested| {
            og_io::reader(file)
                .ok()
                .and_then(|input| scan(input, requested))
        })
    }

    fn lookup_with(
        &self,
        key: Identity,
        read: impl FnOnce(&Targets) -> Option<Hits> + Send + std::panic::UnwindSafe + 'static,
    ) -> State {
        let mut slots = lock(&self.0);
        if let Some(i) = slots.iter().position(|(saved, _)| *saved == key) {
            let entry = slots.remove(i).expect("index under lock");
            // Report a failed attempt once. The next explicit request may retry.
            if matches!(entry.1, State::Failed) {
                return State::Failed;
            }
            let state = entry.1.clone();
            slots.push_back(entry);
            return state;
        }
        if slots.iter().any(|(_, s)| matches!(s, State::Scanning)) {
            return State::Scanning;
        }
        if slots.len() >= 8 {
            slots.pop_front();
        }
        let requested = key.requested.clone();
        let job = self.0.clone();
        slots.push_back((key, State::Scanning));
        if std::thread::Builder::new()
            .name("report-mane".into())
            .spawn(move || {
                // Publish a failure even on unwind so other runs can start.
                let result = std::panic::catch_unwind(|| read(&requested)).ok().flatten();
                let mut slots = lock(&job);
                if let Some((_, state)) =
                    slots.iter_mut().find(|(_, s)| matches!(s, State::Scanning))
                {
                    *state = result.map_or(State::Failed, |hits| State::Complete(Arc::new(hits)));
                }
            })
            .is_err()
        {
            slots.pop_back();
            return State::Failed;
        }
        State::Scanning
    }
}

fn checked(root: &Path, change: &Change, rebuild: &mut bool) -> Option<Value> {
    let doc = super::local_trace(root, &change.protein)?;
    let model = pycompat::json::loads(std::str::from_utf8(&doc).ok()?).ok()?;
    if text(&model, "transcript").is_none() {
        *rebuild = true;
        return None;
    }
    change
        .agrees(
            text(&model, "transcript")?,
            text(&model, "protein")?,
            text(&model, "sequence")?,
        )
        .then(|| {
            obj([
                ("hgvs", s(&change.hgvs)),
                ("transcript", s(&change.transcript)),
                ("coding", s(&change.coding)),
                ("codons", s(&change.codons)),
            ])
        })
}

pub(crate) fn serve(req: &mut Req<'_>, name: &str) -> io::Result<()> {
    let refuse = |req: &mut Req<'_>, status| {
        req.log("map", name, "consequences", status);
        req.deny(status, None)
    };
    let Some(run) = req.live.run(name).filter(|v| !v.is_family()) else {
        return refuse(req, 404);
    };
    let Some(n) = req
        .header("content-length")
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|n| (1..=65536).contains(n))
    else {
        return refuse(req, 400);
    };
    let payload = req.read_body(n)?;
    let Ok(requested) = std::str::from_utf8(&payload) else {
        return refuse(req, 400);
    };
    let Some((hash, ids)) = requested.split_once('\n') else {
        return refuse(req, 400);
    };
    let Ok(snapshot) = crate::snapshot::Snapshot::read(req.live, &run) else {
        return refuse(req, 409);
    };
    if snapshot.active || snapshot.projection_hash != hash {
        return refuse(req, 409);
    }
    let wanted = targets(&snapshot.results, ids);
    if wanted.is_empty() || wanted.len() > 512 {
        return refuse(req, 404);
    }
    let root = &req.live.root;
    let Some((file, m)) = source(root, name) else {
        return refuse(req, 404);
    };
    let key = Identity {
        run: name.into(),
        requested: wanted,
        file: (
            m.dev(),
            m.ino(),
            m.len(),
            m.mtime(),
            m.mtime_nsec(),
            m.ctime(),
            m.ctime_nsec(),
        ),
    };
    let result = match req.live.mane.lookup(key, file) {
        State::Scanning => obj([("state", s("preparing"))]),
        State::Failed => return refuse(req, 404),
        State::Complete(hits) => {
            let mut rebuild = false;
            let changes = hits
                .iter()
                .filter_map(|(id, v)| Some((id.clone(), checked(root, v, &mut rebuild)?)))
                .collect();
            let mut result = obj([("state", s("ready")), ("changes", Value::Object(changes))]);
            if rebuild && let Value::Object(o) = &mut result {
                o.insert("rebuild".into(), Value::Bool(true));
            }
            result
        }
    };
    req.log("map", name, "consequences", 200);
    req.send_json(&result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;
    const HEADER: &str = "##VEP=VEP assembly=GRCh38\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|SYMBOL|Feature|MANE_SELECT|HGVSc|HGVSp|ENSP|Protein_position|Amino_acids|Codons|STRAND\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    const ROW: &str = "chr2\t123\t.\tG\tA\t.\tPASS\tCSQ=A|missense_variant|EXAMPLE|ENST00000000001|NM_000001.2|ENST00000000001.3:c.5G>A|ENSP00000000001.4:p.Cys2Tyr|ENSP00000000001|2|C/Y|tGt/tAt|1\n";

    #[test]
    fn scan_intersects_requested_rows_and_drops_duplicates() {
        let wanted = Targets::from([("variant-2-123-g-a".into(), "EXAMPLE".into())]);
        let run = |r: &str| {
            scan(Cursor::new(format!("{HEADER}{r}")), &wanted)
                .unwrap()
                .len()
        };
        assert_eq!(run(ROW), 1);
        assert!(
            scan(
                Cursor::new(format!("{HEADER}{ROW}").replace("GRCh38", "GRCh37")),
                &wanted
            )
            .is_none()
        );
        assert_eq!(run(&ROW.repeat(2)), 0);
        for (a, b) in [
            ("chr2", "chr3"),
            ("123", "124"),
            ("\tA\t", "\tC\t"),
            ("PASS", "FAIL"),
            ("EXAMPLE", "OTHER"),
        ] {
            assert_eq!(run(&ROW.replace(a, b)), 0);
        }
    }

    #[test]
    fn only_requested_exact_placed_alleles_from_the_snapshot() {
        let doc=pycompat::json::loads(r#"{"findings":[{"id":"variant-2-123-g-a","gene":"EXAMPLE","viewer":"chr2:123"},{"id":"variant-2-124-g-a","gene":"EXAMPLE","viewer":"chr2:124"},{"id":"variant-2-125-g-a","gene":"EXAMPLE","viewer":"chr2:126"}]}"#).unwrap();
        let wanted = targets(
            &doc,
            "variant-2-123-g-a\nvariant-2-125-g-a\nvariant-2-126-g-a",
        );
        assert_eq!(wanted.len(), 1);
        assert_eq!(wanted["variant-2-123-g-a"], "EXAMPLE");
    }

    #[test]
    fn scan_accepts_soft_masked_lowercase_vcf_alleles() {
        let wanted = Targets::from([("variant-2-123-g-a".into(), "EXAMPLE".into())]);
        let soft_ref = ROW.replace("\tG\tA\t", "\tg\tA\t");
        assert_eq!(
            scan(Cursor::new(format!("{HEADER}{soft_ref}")), &wanted)
                .unwrap()
                .len(),
            1
        );
        let soft_both = ROW
            .replace("\tG\tA\t", "\tg\ta\t")
            .replace("CSQ=A|", "CSQ=a|");
        assert_eq!(
            scan(Cursor::new(format!("{HEADER}{soft_both}")), &wanted)
                .unwrap()
                .len(),
            1
        );
    }
    fn key(run: &str) -> Identity {
        Identity {
            run: run.into(),
            requested: Targets::new(),
            file: (1, 2, 3, 4, 5, 6, 7),
        }
    }

    fn wait(cache: &Cache, run: &str) -> State {
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
        loop {
            let state = cache.lookup_with(key(run), |_| panic!("unexpected new scan"));
            if !matches!(state, State::Scanning) {
                return state;
            }
            assert!(std::time::Instant::now() < deadline, "worker stayed busy");
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
    }

    #[test]
    fn completed_scans_are_not_lost_when_another_run_polls() {
        let cache = Cache::default();
        for run in ["first", "second"] {
            assert!(matches!(
                cache.lookup_with(key(run), |_| Some(Hits::new())),
                State::Scanning
            ));
            assert!(matches!(wait(&cache, run), State::Complete(_)));
        }
        assert!(matches!(wait(&cache, "first"), State::Complete(_)));
    }

    #[test]
    fn a_temporary_read_error_can_be_retried() {
        let cache = Cache::default();
        cache.lookup_with(key("first"), |_| None);
        assert!(matches!(wait(&cache, "first"), State::Failed));
        assert!(matches!(
            cache.lookup_with(key("first"), |_| Some(Hits::new())),
            State::Scanning
        ));
        assert!(matches!(wait(&cache, "first"), State::Complete(_)));
    }

    #[test]
    fn a_worker_panic_releases_the_scanner() {
        let cache = Cache::default();
        cache.lookup_with(key("first"), |_| panic!("planted worker panic"));
        assert!(matches!(wait(&cache, "first"), State::Failed));
        cache.lookup_with(key("second"), |_| Some(Hits::new()));
        assert!(matches!(wait(&cache, "second"), State::Complete(_)));
    }
}
