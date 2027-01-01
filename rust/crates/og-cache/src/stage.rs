//! A staged token binds the input token to directories created for this run.
//! Tokens cross processes. A per-directory nonce distinguishes a recreated
//! folder even on filesystems that immediately recycle inode numbers.
use crate::action::Refused;
use crate::digest::sha256_hex;
use std::collections::BTreeSet;
use std::fs;
use std::io::{self, Read};
use std::os::unix::fs::MetadataExt;
use std::path::PathBuf;

const MARK: &str = ".owngenome-stage-id";

pub(super) fn refused() -> Refused {
    Refused("ERROR: a fresh seal needs staging prepared by the token. Run the step again.".into())
}

pub(super) fn valid(name: &str) -> bool {
    !matches!(name, "" | "." | "..") && !name.contains('/')
}

fn proof(dirs: &BTreeSet<PathBuf>, input: &str) -> io::Result<String> {
    let mut bytes = input.as_bytes().to_vec();
    for d in dirs {
        let m = fs::symlink_metadata(d)?;
        let mark = d.join(MARK);
        if !m.is_dir() || !fs::symlink_metadata(&mark)?.is_file() {
            return Err(io::Error::other("invalid staging"));
        }
        bytes.extend_from_slice(d.as_os_str().as_encoded_bytes());
        bytes.push(0);
        bytes.extend(m.dev().to_le_bytes());
        bytes.extend(m.ino().to_le_bytes());
        let mut nonce = [0; 32];
        fs::File::open(mark)?.read_exact(&mut nonce)?;
        bytes.extend(nonce);
    }
    Ok(sha256_hex(&bytes))
}

pub(super) fn prepare(dirs: &BTreeSet<PathBuf>, input: &str) -> Result<String, Refused> {
    let mut created = Vec::new();
    let mut create = || -> io::Result<String> {
        let mut random = fs::File::open("/dev/urandom")?;
        for d in dirs {
            if let Some(parent) = d.parent() {
                fs::create_dir_all(parent)?;
            }
            // Never clear a caller-supplied directory, even an empty one.
            fs::create_dir(d)?;
            created.push(d);
            let mut nonce = [0; 32];
            random.read_exact(&mut nonce)?;
            fs::write(d.join(MARK), nonce)?;
        }
        Ok(format!("{input}.{}", proof(dirs, input)?))
    };
    create().map_err(|error| {
        for d in created {
            let _ = fs::remove_file(d.join(MARK));
            let _ = fs::remove_dir(d);
        }
        Refused(format!("ERROR: cannot prepare fresh staging: {error}"))
    })
}

/// Validate the whole set before touching even one folder. Consume the
/// markers before publishing so they can never be published as sidecars.
pub(super) fn claim<'a>(dirs: &BTreeSet<PathBuf>, token: &'a str) -> Result<&'a str, Refused> {
    let (input, expected) = token.split_once('.').ok_or_else(refused)?;
    if proof(dirs, input).map_err(|_| refused())? != expected {
        return Err(refused());
    }
    for d in dirs {
        fs::remove_file(d.join(MARK)).map_err(|_| refused())?;
    }
    Ok(input)
}
