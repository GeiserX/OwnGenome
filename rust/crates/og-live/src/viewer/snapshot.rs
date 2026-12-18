//! The one way the viewer builds the index of a VCF: [`build`].
//!
//! The index, the block digests and the generation all come from one
//! forward read of the open file through a [`Fused`] reader. It hashes each
//! byte before the parser can see it, reads no further than the file's size
//! at the open, and its first empty read is final: a read that finds data
//! past that size, or after an empty read (a writer put bytes back after a
//! cut), is an error, and the build is unsettled. The parser reaches the bytes only
//! through [`index_of`], which takes a `Fused` by value, so no file reaches
//! it. The index is then a function of the hashed bytes, and the generation
//! names those bytes.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZero;
use std::os::unix::fs::FileExt;
use std::sync::Arc;

use sha2::{Digest, Sha256};

use super::{BLOCK, Index, Opened, generation, key};

/// What one read of a VCF gave, when the file held still for it.
pub(super) struct Snapshot {
    pub(super) generation: String,
    pub(super) digests: Vec<[u8; 32]>,
    /// [`Index::Built`] or [`Index::Refused`]; never unsettled.
    pub(super) index: Index,
    /// The open file had the same key at the end of the read as at the
    /// open, and the read consumed its size at the open: the build may be
    /// kept.
    pub(super) still: bool,
}

/// Why a read gave no snapshot (the file changed while it was read, or a
/// read failed), and the generation of the bytes it hashed, if it sealed
/// them.
pub(super) struct Unsettled {
    pub(super) why: String,
    pub(super) generation: String,
}

const AFTER_END: &str = "the file gave more bytes after its end";
const GREW: &str = "the file grew while it was read";
const CHANGED: &str = "it changed while it was read";

/// A forward-only reader of a file from its first byte. It hashes each
/// [`BLOCK`] of the bytes it gives before it gives them, and it reads by
/// position, so it never seeks and no other reader of the file moves it.
/// It reads no further than `limit`, the size at the open; there, one more
/// real read must find nothing. Its first empty read ends it for good: a
/// later read that finds data, or one past `limit`, is an error, and so is
/// every read after that. A writer that appends faster than the parser
/// reads cannot keep it from ending.
pub(super) struct Fused<'a> {
    file: &'a File,
    limit: u64,
    at: u64,
    hasher: Sha256,
    in_block: u64,
    digests: Vec<[u8; 32]>,
    ended: bool,
    broken: Option<&'static str>,
    /// The bytes it gives are recorded for the harness.
    #[cfg(test)]
    tap: bool,
}

impl<'a> Fused<'a> {
    fn new(file: &'a File, limit: u64) -> Self {
        Fused {
            file,
            limit,
            at: 0,
            hasher: Sha256::new(),
            in_block: 0,
            digests: Vec::new(),
            ended: false,
            broken: None,
            #[cfg(test)]
            tap: false,
        }
    }

    /// Seals the digests and gives them, how many bytes were read, and
    /// whether the read ended. With `drain`, it first reads on to the end.
    fn seal(mut self, drain: bool) -> io::Result<(Vec<[u8; 32]>, u64, bool)> {
        if drain {
            io::copy(&mut self, &mut io::sink())?;
        }
        if let Some(why) = self.broken {
            return Err(io::Error::other(why));
        }
        if self.in_block > 0 {
            self.digests.push(self.hasher.finalize().into());
        }
        Ok((self.digests, self.at, self.ended))
    }
}

impl Read for Fused<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if let Some(why) = self.broken {
            return Err(io::Error::other(why));
        }
        if buf.is_empty() {
            return Ok(0);
        }
        // Up to the limit; at it, the whole buffer, so a real read tells
        // the end from more bytes.
        let cap = match self.limit.checked_sub(self.at) {
            Some(left) if left > 0 => buf.len().min(usize::try_from(left).unwrap_or(usize::MAX)),
            _ => buf.len(),
        };
        let n = self.file.read_at(&mut buf[..cap], self.at)?;
        if n > 0 && (self.ended || self.at >= self.limit) {
            let why = if self.ended { AFTER_END } else { GREW };
            self.broken = Some(why);
            return Err(io::Error::other(why));
        }
        self.ended |= n == 0;
        let mut rest = &buf[..n];
        while !rest.is_empty() {
            let take = rest.len().min((BLOCK - self.in_block) as usize);
            self.hasher.update(&rest[..take]);
            self.in_block += take as u64;
            rest = &rest[take..];
            if self.in_block == BLOCK {
                self.digests.push(self.hasher.finalize_reset().into());
                self.in_block = 0;
            }
        }
        self.at += n as u64;
        #[cfg(test)]
        {
            if self.tap {
                tests::tap(&buf[..n]);
            }
            super::tests::during_build(self.at);
            tests::act(self.at);
        }
        Ok(n)
    }
}

/// The parser's only way to the bytes of a VCF: it takes the fused reader
/// by value, so it cannot read the file around it. The index as BGZF, and
/// the reader back.
fn index_of(input: Fused<'_>) -> (io::Result<Vec<u8>>, Fused<'_>) {
    let mut input = BufReader::new(input);
    let built = og_io::tabix_write::build_decimal(&mut input).and_then(|idx| {
        let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN)?;
        idx.write_to(&mut w)?;
        w.finish()
    });
    (built, input.into_inner())
}

/// The snapshot of the open VCF `o`: one forward read of it through a
/// [`Fused`] reader. An index is given only when the read ended and the
/// bytes it read equal the file's size at the open and at the end. A
/// refusal is given only when the file held still and a second fused read
/// gives the same digests, so a refusal of bytes a write tore is not
/// given.
pub(super) fn build(o: &Opened) -> Result<Snapshot, Unsettled> {
    let now = || o.file.metadata().map(|m| key(&m));
    #[allow(unused_mut)]
    let mut fused = Fused::new(&o.file, o.key.size());
    #[cfg(test)]
    {
        fused.tap = true;
    }
    let (built, fused) = index_of(fused);
    #[cfg(test)]
    super::tests::after_parse();
    // The digests end where the parser stopped; only a refusal reads the
    // rest, to serve the file whole.
    let (digests, read, ended) = fused.seal(built.is_err()).map_err(|e| Unsettled {
        why: e.to_string(),
        generation: String::new(),
    })?;
    let generation = generation(read, &digests);
    let unsettled = |why: String, generation: String| Err(Unsettled { why, generation });
    // The answers are cut to the size at the open, so the bytes read must
    // equal it, and the size at the end.
    let whole = ended && read == o.key.size() && matches!(now(), Ok(k) if k.size() == read);
    let still = matches!(now(), Ok(k) if k == o.key) && read == o.key.size();
    let index = match built {
        Ok(b) if whole => Index::Built(Arc::new(b)),
        Ok(_) => return unsettled(CHANGED.into(), generation),
        Err(_) if !still => return unsettled(CHANGED.into(), generation),
        Err(e)
            if matches!(
                e.kind(),
                io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof
            ) =>
        {
            // A second read must give the same bytes: a write the key
            // missed may have torn the first.
            match Fused::new(&o.file, o.key.size()).seal(true) {
                Ok((again, n, _)) if (&again, n) == (&digests, read) => {
                    Index::Refused(e.to_string())
                }
                _ => return unsettled(CHANGED.into(), generation),
            }
        }
        Err(e) => return unsettled(e.to_string(), generation),
    };
    Ok(Snapshot {
        generation,
        digests,
        index,
        still,
    })
}

#[cfg(test)]
pub(super) mod tests {
    //! The adversarial writer: at each read of a build it cuts, restores,
    //! grows, shrinks or overwrites the file, and every build must be
    //! unsettled or give the generation and index of a stable build of the
    //! very bytes it read.

    use super::super::open_vcf;
    use super::*;
    use std::cell::RefCell;
    use std::fs;
    use std::io::Write;
    use std::path::{Path, PathBuf};

    /// An act of the writer, run after each read with the bytes read so far.
    type Writer = Box<dyn FnMut(u64)>;
    thread_local! {
        static TAP: RefCell<Option<Vec<u8>>> = const { RefCell::new(None) };
        static ACT: RefCell<Option<Writer>> = RefCell::new(None);
    }

    pub(super) fn tap(bytes: &[u8]) {
        TAP.with(|t| {
            if let Some(v) = t.borrow_mut().as_mut() {
                v.extend_from_slice(bytes);
            }
        });
    }

    pub(super) fn act(at: u64) {
        ACT.with(|h| {
            if let Some(f) = h.borrow_mut().as_mut() {
                f(at);
            }
        });
    }

    fn bgzf(text: &str) -> Vec<u8> {
        let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap()
    }

    /// A synthetic VCF of several BGZF parts, each cut inside a line: one
    /// cut falls just after the first digit of a POS. The parts, in order.
    fn parts() -> Vec<Vec<u8>> {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut filler = |n: usize, contig: &str, from: u64| -> String {
            let mut s = String::new();
            for i in 0..n as u64 {
                let mut info = String::new();
                for _ in 0..4 {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    info.push_str(&format!("{x:016x}"));
                }
                s.push_str(&format!(
                    "{contig}\t{}\t.\tA\tG\t50\tPASS\tX={info}\n",
                    from + 7 * i
                ));
            }
            s
        };
        // The cut record is the first of its sequence and the next records
        // are of another, so the two halves of a cut line parse as two
        // sorted records: a wrong index, not a refusal.
        let head = "##fileformat=VCFv4.2\n##contig=<ID=c0,length=1000000>\n\
                    ##contig=<ID=c1,length=1000000>\n##contig=<ID=c2,length=1000000>\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        vec![
            bgzf(&format!("{head}{}c1\t1", filler(400, "c0", 100))),
            bgzf(&format!(
                "23456\t7\tA\tG\t50\tPASS\t.\n{}c2\t",
                filler(400, "c2", 10_000)
            )),
            bgzf(&format!(
                "40000\t.\tA\tG\t50\tPASS\t.\n{}",
                filler(400, "c2", 50_000)
            )),
        ]
    }

    fn put(path: &Path, bytes: &[u8]) {
        fs::write(path, bytes).unwrap();
    }

    /// The build of `path` through [`build`], and the bytes it read.
    fn snap(path: &Path) -> (Result<Snapshot, Unsettled>, Vec<u8>) {
        let o = open_vcf(path).unwrap();
        TAP.with(|t| *t.borrow_mut() = Some(Vec::new()));
        let got = build(&o);
        let read = TAP.with(|t| t.borrow_mut().take()).unwrap();
        (got, read)
    }

    fn same(a: &Index, b: &Index) -> bool {
        match (a, b) {
            (Index::Built(x), Index::Built(y)) => x == y,
            (Index::Refused(x), Index::Refused(y)) => x == y,
            _ => false,
        }
    }

    #[derive(Clone, Copy, Debug)]
    enum Act {
        /// Cuts the file to this length.
        Cut(u64),
        /// Puts the whole original file back.
        Restore,
        /// Appends a valid part.
        Grow,
        /// Drops the last byte.
        Shrink,
        /// Turns 16 bytes from this offset into their complement.
        Overwrite(u64),
    }

    fn apply(path: &Path, whole: &[u8], extra: &[u8], a: Act) {
        let f = fs::OpenOptions::new()
            .read(true)
            .write(true)
            .open(path)
            .unwrap();
        match a {
            Act::Cut(n) => f.set_len(n).unwrap(),
            Act::Restore => {
                f.write_all_at(whole, 0).unwrap();
                f.set_len(whole.len() as u64).unwrap();
            }
            Act::Grow => {
                let n = f.metadata().unwrap().len();
                f.write_all_at(extra, n).unwrap();
            }
            Act::Shrink => {
                let n = f.metadata().unwrap().len();
                f.set_len(n.saturating_sub(1)).unwrap();
            }
            Act::Overwrite(at) => {
                let mut b = vec![0; 16];
                let n = f.read_at(&mut b, at).unwrap();
                let b: Vec<u8> = b[..n].iter().map(|c| !c).collect();
                f.write_all_at(&b, at).unwrap();
            }
        }
    }

    fn scratch() -> PathBuf {
        let dir = std::env::temp_dir().join(format!("og-live-fused-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn an_adversarial_writer_never_gets_an_index_of_bytes_it_did_not_read() {
        const SEED: u64 = 0x0f15_ed06;
        const CASES: usize = 1500;
        let dir = scratch();
        let (path, stable) = (dir.join("S.vcf.gz"), dir.join("stable.vcf.gz"));
        let p = parts();
        let whole = p.concat();
        let extra = bgzf("c2\t900000\t.\tA\tG\t50\tPASS\t.\n");
        let mut cuts = vec![0, 1, 28];
        let mut end = 0;
        for part in &p {
            end += part.len() as u64;
            cuts.extend([end - 28, end - 1, end]);
        }
        // The stable build of the whole file: the control.
        put(&path, &whole);
        let (control, _) = snap(&path);
        let control = control.unwrap_or_else(|u| panic!("control unsettled: {}", u.why));
        assert!(matches!(control.index, Index::Built(_)));
        // How many reads a stable build makes, so the acts cover each.
        let reads = std::rc::Rc::new(std::cell::Cell::new(0u32));
        let r = reads.clone();
        ACT.with(|h| *h.borrow_mut() = Some(Box::new(move |_| r.set(r.get() + 1))));
        let _ = snap(&path);
        let reads = reads.get() + 2;
        let mut acts = vec![Act::Restore, Act::Grow, Act::Shrink];
        acts.extend(cuts.iter().map(|&c| Act::Cut(c)));
        acts.extend((0..whole.len() as u64).step_by(4099).map(Act::Overwrite));
        // Every case: an act at one read, and maybe a second at a later one.
        let mut all = Vec::new();
        for k in 0..reads {
            for &a in &acts {
                all.push((k, a, None));
                for k2 in k + 1..reads {
                    all.push((k, a, Some((k2, Act::Restore))));
                }
            }
        }
        // The cut inside a line, put back at each later read, always runs.
        let mut cases: Vec<_> = all
            .iter()
            .filter(|(_, a, b)| matches!(a, Act::Cut(_)) && b.is_some())
            .copied()
            .collect();
        let mut x = SEED;
        let mut rest = all;
        while cases.len() < CASES && !rest.is_empty() {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let i = (x % rest.len() as u64) as usize;
            cases.push(rest.swap_remove(i));
        }
        let (mut ok, mut unsettled) = (0, 0);
        for (n, &(k, a, then)) in cases.iter().enumerate() {
            put(&path, &whole);
            let (w, e) = (path.clone(), extra.clone());
            let whole2 = whole.clone();
            let mut i = 0;
            ACT.with(|h| {
                *h.borrow_mut() = Some(Box::new(move |_| {
                    if i == k {
                        apply(&w, &whole2, &e, a);
                    }
                    if let Some((k2, b)) = then
                        && i == k2
                    {
                        apply(&w, &whole2, &e, b);
                    }
                    i += 1;
                }))
            });
            let (got, read) = snap(&path);
            ACT.with(|h| *h.borrow_mut() = None);
            let case = format!("seed {SEED:#x} case {n}: act {a:?} at read {k}, then {then:?}");
            let Ok(s) = got else {
                unsettled += 1;
                continue;
            };
            ok += 1;
            put(&stable, &read);
            let (want, again) = snap(&stable);
            let want =
                want.unwrap_or_else(|u| panic!("{case}: the stable build is unsettled: {}", u.why));
            assert_eq!(again, read, "{case}: the stable build read other bytes");
            assert_eq!(s.generation, want.generation, "{case}: generation");
            assert_eq!(s.digests, want.digests, "{case}: digests");
            assert!(
                same(&s.index, &want.index),
                "{case}: an index that is not the index of the bytes read"
            );
        }
        eprintln!("{} cases: {ok} settled, {unsettled} unsettled", cases.len());
        assert!(
            ok > 0 && unsettled > 0,
            "{ok} settled, {unsettled} unsettled"
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    fn scratch_named(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("og-snap-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// A writer that appends at every read cannot keep the read going: it
    /// stops at the size at the open, finds more there, and is unsettled.
    #[test]
    fn a_read_stops_at_the_size_at_the_open() {
        let dir = scratch_named("grow");
        let path = dir.join("v.vcf.gz");
        let whole: Vec<u8> = parts().concat();
        put(&path, &whole);
        let more = parts().pop().unwrap();
        let w = path.clone();
        let grown = std::rc::Rc::new(std::cell::Cell::new(0u32));
        let g = grown.clone();
        ACT.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |_| {
                let mut f = fs::OpenOptions::new().append(true).open(&w).unwrap();
                f.write_all(&more).unwrap();
                g.set(g.get() + 1);
            }))
        });
        let (got, read) = snap(&path);
        ACT.with(|h| *h.borrow_mut() = None);
        let Err(u) = got else {
            panic!("a build of a file that grew at every read was kept")
        };
        assert_eq!(u.why, GREW);
        assert_eq!(read, whole, "the read ends at the size at the open");
        assert!(grown.get() > 1);
        fs::remove_dir_all(&dir).unwrap();
    }

    /// POS and INFO/END are read in base 10, as igv.js reads them: a
    /// zero-padded `020000` is 20000, not octal 8192.
    #[test]
    fn a_zero_padded_position_is_decimal() {
        let dir = scratch_named("decimal");
        let path = dir.join("v.vcf.gz");
        let text = "##fileformat=VCFv4.2\n##contig=<ID=c1,length=100000>\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    c1\t020000\t.\tA\tG\t50\tPASS\tEND=020001\n";
        let bytes = bgzf(text);
        put(&path, &bytes);
        let (got, _) = snap(&path);
        let Ok(Snapshot {
            index: Index::Built(built),
            ..
        }) = got
        else {
            panic!("no index")
        };
        let as_tbi = |idx: og_io::tabix_write::Index| {
            let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
            idx.write_to(&mut w).unwrap();
            w.finish().unwrap()
        };
        let decimal = as_tbi(og_io::tabix_write::build_decimal(&bytes[..]).unwrap());
        let octal = as_tbi(og_io::tabix_write::build(&bytes[..]).unwrap());
        assert_ne!(decimal, octal, "the control: the bases give other bins");
        assert_eq!(*built, decimal);
        fs::remove_dir_all(&dir).unwrap();
    }
}
