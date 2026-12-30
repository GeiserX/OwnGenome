//! Recover paired primary reads from collated SAM. No diagnostics include read names or bases.
use crate::fetch::{Kind, digest};
use flate2::read::MultiGzDecoder;
use pycompat::json::{Value, loads};
use std::collections::{HashMap, VecDeque};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

fn require(ok: bool, message: &str) -> io::Result<()> {
    if ok {
        Ok(())
    } else {
        Err(io::Error::other(message))
    }
}

#[derive(Default)]
pub struct Group {
    original: String,
    /// The fields of its `@RG` line after the ID.
    rg: String,
    pub library: usize,
    pub primary: u64,
    pub failed: u64,
}

pub fn groups(header: &str, sample: &str) -> io::Result<Vec<Group>> {
    require(
        !matches!(sample, "" | "." | "..")
            && !sample.starts_with('-')
            && sample
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b)),
        "invalid sample",
    )?;
    let mut libraries = HashMap::new();
    let mut result = Vec::new();
    for row in header.lines().filter(|s| s.starts_with("@RG\t")) {
        let mut fields = HashMap::new();
        for field in row.split('\t').skip(1) {
            let (k, v) = field
                .split_once(':')
                .ok_or_else(|| io::Error::other("invalid RG"))?;
            require(fields.insert(k, v).is_none(), "duplicate RG field")?;
        }
        let original = fields.get("ID").copied().unwrap_or_default();
        let mut rg = format!("SM:{sample}");
        for key in ["ID", "LB", "PU", "PL"] {
            if let Some(v) = fields.get(key) {
                let allow_spaces = matches!(key, "LB" | "PU");
                require(
                    !v.trim().is_empty()
                        && v.bytes().all(|b| {
                            (b.is_ascii_graphic() && b != b'\\') || (allow_spaces && b == b' ')
                        }),
                    "invalid RG value",
                )?;
                if key != "ID" {
                    rg.push_str(&format!("\\t{key}:{v}"));
                }
            }
        }
        require(!original.is_empty(), "missing RG ID")?;
        let next = libraries.len();
        let library = *libraries.entry(fields.get("LB").copied()).or_insert(next);
        result.push(Group {
            original: original.into(),
            rg,
            library,
            ..Group::default()
        });
    }
    if result.is_empty() {
        result.push(Group {
            rg: format!("SM:{sample}"),
            ..Group::default()
        });
    }
    Ok(result)
}

fn name(index: usize) -> String {
    format!("g{index:02}")
}

fn fastq(dir: &Path) -> Command {
    let mut command = Command::new("samtools");
    command.current_dir(dir).args([
        "fastq",
        "-F",
        "0xB00",
        "-n",
        "-1",
        "R1.fq.gz",
        "-2",
        "R2.fq.gz",
        "-s",
        "singleton.fq",
        "-0",
        "other.fq",
        "-",
    ]);
    command
}

// At most one fastq process. A single group streams directly. For more groups
// keep a bounded number of append buffers and drain the partitions in order.
struct Partitions {
    open: VecDeque<(usize, BufWriter<File>)>,
    paths: Vec<PathBuf>,
}

impl Partitions {
    fn append(&mut self, index: usize, line: &str) -> io::Result<()> {
        let pos = self.open.iter().position(|(i, _)| *i == index);
        let writer = if let Some(pos) = pos {
            self.open.remove(pos).unwrap().1
        } else {
            if self.open.len() >= 16 {
                self.open.pop_front().unwrap().1.flush()?;
            }
            BufWriter::new(OpenOptions::new().append(true).open(&self.paths[index])?)
        };
        self.open.push_back((index, writer));
        writeln!(self.open.back_mut().unwrap().1, "{line}")
    }
}

pub fn inspect(
    reader: impl BufRead,
    groups: &mut [Group],
    mut emit: impl FnMut(usize, &str) -> io::Result<()>,
) -> io::Result<()> {
    let mut ids = HashMap::new();
    for (i, g) in groups.iter().enumerate() {
        require(
            ids.insert(g.original.clone(), i).is_none(),
            "duplicate RG ID",
        )?;
    }
    let mut last = String::new();
    let mut ends = 0;
    let mut pair = (0, false);
    for line in reader.lines() {
        let line = line?;
        let mut f = line.split('\t');
        let name = f.next().unwrap_or_default();
        let flag = number(f.next())?;
        if flag & 0x900 != 0 {
            continue;
        }
        let cigar = f.nth(3).unwrap_or_default();
        let seq = f.nth(3).unwrap_or_default();
        let qual = f.next().unwrap_or_default();
        require(
            !name.is_empty()
                && name != "*"
                && name.bytes().all(|c| c.is_ascii_graphic() && c != b'@')
                && !name.ends_with("/1")
                && !name.ends_with("/2"),
            "ambiguous read name",
        )?;
        require(
            !seq.is_empty()
                && seq != "*"
                && qual != "*"
                && qual.len() == seq.len()
                && !cigar.contains('H'),
            "missing bases, qualities or hard-clipped primary",
        )?;
        let mut rg = None;
        for tag in f.filter(|t| t.starts_with("RG:")) {
            require(
                rg.is_none() && tag.starts_with("RG:Z:") && tag.len() > 5,
                "invalid RG link",
            )?;
            rg = Some(&tag[5..]);
        }
        let i = *ids
            .get(rg.unwrap_or_default())
            .ok_or_else(|| io::Error::other("unknown RG link"))?;
        let qc = flag & 0x200 != 0;
        let end = flag & 0xc0;
        let g = &mut groups[i];
        g.primary += 1;
        g.failed += u64::from(qc);
        require(
            flag & 1 != 0 && matches!(end, 64 | 128),
            "unpaired primary or ambiguous end",
        )?;
        if last != name {
            require(last.is_empty() || ends == 192, "missing mate")?;
            last.clear();
            last.push_str(name);
            ends = 0;
            pair = (i, qc);
        }
        require(ends & end == 0, "duplicate primary end")?;
        require(pair == (i, qc), "mixed mate RG or asymmetric QC failure")?;
        ends |= end;
        emit(i, &line)?;
    }
    require(ends == 192, "missing mate or empty input")
}

fn number(field: Option<&str>) -> io::Result<u64> {
    field
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| io::Error::other("missing or invalid count or flag"))
}

fn record(input: &mut impl BufRead) -> io::Result<Option<String>> {
    let mut name = String::new();
    if input.read_line(&mut name)? == 0 {
        return Ok(None);
    }
    let mut seq = String::new();
    let mut plus = String::new();
    let mut qual = String::new();
    input.read_line(&mut seq)?;
    input.read_line(&mut plus)?;
    input.read_line(&mut qual)?;
    require(
        name.starts_with('@')
            && name.trim_end().len() > 1
            && seq.len() > 1
            && plus.starts_with('+')
            && seq.len() == qual.len()
            && qual.ends_with('\n'),
        "invalid or incomplete FASTQ",
    )?;
    Ok(Some(name))
}

fn pairs(dir: &Path) -> io::Result<u64> {
    let open = |file: &str| -> io::Result<_> {
        Ok(BufReader::new(MultiGzDecoder::new(File::open(
            dir.join(file),
        )?)))
    };
    let mut left = open("R1.fq.gz")?;
    let mut right = open("R2.fq.gz")?;
    let mut n = 0;
    loop {
        let name = record(&mut left)?;
        require(name == record(&mut right)?, "mates differ in name or count")?;
        if name.is_none() {
            break;
        }
        n += 1;
    }
    require(n > 0, "empty FASTQ pair")?;
    Ok(n)
}

fn extras(dir: &Path, file: &str) -> io::Result<u64> {
    let mut input = BufReader::new(File::open(dir.join(file))?);
    let mut count = 0;
    while record(&mut input)?.is_some() {
        count += 1;
    }
    Ok(count)
}

/// The first line after the header belongs to the first name group.
pub fn route(
    mut input: impl BufRead,
    root: &Path,
    sample: &str,
    out: &mut dyn Write,
) -> io::Result<()> {
    let mut header = String::new();
    while input.fill_buf()?.first() == Some(&b'@') {
        input.read_line(&mut header)?;
    }
    let mut groups = groups(&header, sample)?;
    let mut partitions = Partitions {
        open: VecDeque::new(),
        paths: Vec::new(),
    };
    for i in 0..groups.len() {
        let dir = root.join(name(i));
        fs::create_dir(&dir)?;
        if groups.len() > 1 {
            let path = dir.join("spill.sam");
            fs::write(&path, &header)?;
            partitions.paths.push(path);
        }
    }
    let checked = if groups.len() == 1 {
        let (mut child, ticket) = crate::child::spawn_piped(&mut fastq(&root.join("g00")))?;
        let mut stream = BufWriter::new(child.stdin.take().unwrap());
        let result = stream
            .write_all(header.as_bytes())
            .and_then(|_| inspect(input, &mut groups, |_, line| writeln!(stream, "{line}")))
            .and_then(|_| stream.flush());
        drop(stream);
        let status = ticket.wait(&mut child)?;
        result.and_then(|_| require(status.success(), "samtools fastq failed"))
    } else {
        inspect(input, &mut groups, |i, line| partitions.append(i, line))
    };
    let checked = checked.and_then(|_| {
        require(
            groups.iter().any(|g| g.primary > g.failed),
            "no read group has retained pairs",
        )
    });
    if let Err(e) = checked {
        let p: u64 = groups.iter().map(|g| g.primary).sum();
        let q: u64 = groups.iter().map(|g| g.failed).sum();
        return Err(io::Error::other(format!(
            "{e} (P={p}, Q={q}). Supply complete paired FASTQs."
        )));
    }
    for (_, mut writer) in partitions.open {
        writer.flush()?;
    }
    // A group without retained pairs has nothing to align. The reads that failed QC
    // in it are counted with the first group that is kept, so the totals downstream
    // still are those of the source. The kept groups are numbered without a gap.
    let split = groups.len() > 1;
    let mut kept = Vec::new();
    let (mut primary, mut failed) = (0, 0);
    for (i, g) in groups.into_iter().enumerate() {
        let from = root.join(name(i));
        if g.primary == g.failed {
            primary += g.primary;
            failed += g.failed;
            fs::remove_dir_all(from)?;
            continue;
        }
        if i != kept.len() {
            fs::rename(from, root.join(name(kept.len())))?;
        }
        kept.push(g);
    }
    kept[0].primary += primary;
    kept[0].failed += failed;
    for (i, g) in kept.iter().enumerate() {
        let id = name(i);
        let dir = root.join(&id);
        if split {
            let path = dir.join("spill.sam");
            require(
                crate::child::status_with_stdin(&mut fastq(&dir), File::open(&path)?.into())?
                    .success(),
                "samtools fastq failed",
            )?;
            fs::remove_file(path)?;
        }
        let singleton = extras(&dir, "singleton.fq")?;
        let other = extras(&dir, "other.fq")?;
        let n = pairs(&dir)?;
        if singleton != 0 || other != 0 || g.primary - g.failed != 2 * n {
            return Err(io::Error::other(format!(
                "P={}, Q={}, R1=R2={n}, singleton={singleton}, other={other}. Supply complete paired FASTQs.",
                g.primary, g.failed
            )));
        }
        write!(
            out,
            "{id}\t{}\t@RG\\tID:{id}\\t{}\t{}\t{}\t{}\t{}\t{singleton}\t{other}",
            g.library,
            g.rg,
            format_args!("{}:{}", g.original.len(), g.original),
            g.primary,
            g.failed,
            n
        )?;
        for mate in ["R1.fq.gz", "R2.fq.gz"] {
            write!(
                out,
                "\t{id}/{mate}\t{}",
                digest(Kind::Sha256, &dir.join(mate))?
            )?;
        }
        writeln!(out)?;
    }
    Ok(())
}

fn field<'a>(v: &'a Value, key: &str) -> io::Result<&'a Value> {
    if let Value::Object(map) = v
        && let Some(value) = map.get(key)
    {
        return Ok(value);
    }
    Err(io::Error::other("incomplete fastp JSON"))
}

pub fn trimmed(dir: &Path, raw: u64) -> io::Result<u64> {
    let json = loads(&fs::read_to_string(dir.join("fastp.json"))?).map_err(io::Error::other)?;
    let summary = field(&json, "summary")?;
    let kept = pairs(dir)?;
    require(kept <= raw, "fastp gained pairs")?;
    for (stage, count) in [("before_filtering", raw), ("after_filtering", kept)] {
        require(
            field(field(summary, stage)?, "total_reads")? == &Value::Int(2 * i128::from(count)),
            "fastp JSON and FASTQ counts disagree",
        )?;
    }
    Ok(kept)
}

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let result = match args {
        [op, dir, sample] if op == "route" => {
            route(io::stdin().lock(), Path::new(dir), sample, out)
        }
        [op, dir, n] if op == "trimmed" => number(Some(n))
            .and_then(|raw| trimmed(Path::new(dir), raw))
            .and_then(|n| writeln!(out, "{n}")),
        _ => Err(io::Error::other(
            "expected realign route DIR SAMPLE or realign trimmed DIR RAW_PAIRS",
        )),
    };
    if let Err(e) = result {
        let _ = writeln!(err, "ERROR: {e}");
        return 1;
    }
    0
}
