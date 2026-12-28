//! `og cache`: one receipt and one check for every place OwnGenome reuses
//! earlier work (docs/design/cache-keys.md).
//!
//! - [`mod@digest`]: a file's SHA-256 over all its bytes, with a memo keyed on
//!   (device, inode, size, mtime, ctime) and no path.
//! - [`receipt`]: `<output>.ogkey`, the record of what an output was made
//!   from, and the key.
//! - [`action`]: a step run by role; `hit` says whether its outputs are
//!   current and gives the token `seal` needs to record them; both refuse
//!   inputs that disagree.
//! - [`upgrade`]: upgrade stamps and shipped asset digests, recorded
//!   together when the first action observes its inputs.
//! - [`cli`]: `og cache hit|seal|recipe|digest|id|verify`, for the step
//!   scripts and Nextflow.

pub mod action;
pub mod cli;
pub mod digest;
pub mod receipt;
pub mod upgrade;
pub mod verify;

pub use action::{Action, Hit, Kind, Refused, Sealed, identify};
pub use digest::{FileDigest, Memo, cache_dir, digest};
pub use receipt::{Receipt, receipt_path};
