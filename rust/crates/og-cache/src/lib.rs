//! `og cache`: one receipt and one check for every place OwnGenome reuses
//! earlier work (docs/design/cache-keys.md).
//!
//! - [`mod@digest`]: a file's SHA-256 over all its bytes, with a memo keyed on
//!   (device, inode, size, mtime, ctime) and no path.
//! - [`receipt`]: `<output>.ogkey`, the record of what an output was made
//!   from, and the key.
//! - [`action`]: a step run by role; `hit` says whether its outputs are
//!   current. A fresh seal needs a token taken with staging. Both refuse
//!   inputs that disagree.
//! - [`upgrade`]: upgrade stamps and optional shipped asset digests from
//!   before the release checkout.
//! - [`cli`]: `og cache hit|seal|recipe|digest|id|verify`, for the step
//!   scripts and Nextflow.

pub mod action;
pub mod cli;
pub mod digest;
pub mod receipt;
mod stage;
pub mod upgrade;
pub mod verify;

pub use action::{Action, Hit, Kind, Refused, Sealed, identify};
pub use digest::{FileDigest, Memo, cache_dir, digest};
pub use receipt::{Receipt, receipt_path};
