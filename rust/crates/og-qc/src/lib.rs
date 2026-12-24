//! Sample quality checks of steps 16 and 33.
//!
//! - [`sex_infer`]: `og qc infer-sex`, the sex goleft indexcov's chrX and chrY
//!   copy numbers say (steps 16, 37 and 45, and the INDEXCOV process).
//! - [`sex_loss`]: `og qc sex-loss`, the share of cells that lost the Y (a
//!   man) or one X (a woman), from mosdepth's windows and the VCF's allele
//!   fractions, added as `mosaic_*` rows to the step's key/value table.

pub mod sex_infer;
pub mod sex_loss;
