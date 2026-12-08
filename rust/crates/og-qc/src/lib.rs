//! Sample quality checks of step 33.
//!
//! - [`sex_loss`]: `og qc sex-loss`, the share of cells that lost the Y (a
//!   man) or one X (a woman), from mosdepth's windows and the VCF's allele
//!   fractions, added as `mosaic_*` rows to the step's key/value table.
//! - [`sex_infer`]: `og qc infer-sex`, the sex of a sample from its VCF alone
//!   (somalier's chrX rule, checked against chrY), so a run needs no
//!   declared sex.

pub mod sex_infer;
pub mod sex_loss;
