//! The step 16b cutoff and the percentage shown for its measurements.

use pycompat::fmt::{fixed, round};
use std::cmp::Ordering;

const MIN_NUMERATOR: u128 = 9;
const MIN_DENOMINATOR: u128 = 10;

/// The cutoff carried in summary.json.
pub const CALLABLE_SHARE: f64 = MIN_NUMERATOR as f64 / MIN_DENOMINATOR as f64;

#[derive(Clone, Copy)]
pub(crate) struct CallableBases {
    callable: u64,
    total: u64,
}

impl CallableBases {
    pub(crate) fn new(callable: i128, total: i128) -> Option<Self> {
        let callable = u64::try_from(callable).ok()?;
        let total = u64::try_from(total).ok()?;
        (callable <= total).then_some(Self { callable, total })
    }

    /// Empty intervals are unread. Widen the products before comparing them.
    pub(crate) fn is_read(self) -> bool {
        self.total != 0
            && u128::from(self.callable) * MIN_DENOMINATOR >= u128::from(self.total) * MIN_NUMERATOR
    }

    /// Rank the original fractions, treating an empty interval as zero.
    pub(crate) fn compare_share(self, other: Self) -> Ordering {
        let left = u128::from(self.callable) * u128::from(other.total.max(1));
        let right = u128::from(other.callable) * u128::from(self.total.max(1));
        left.cmp(&right)
    }

    /// Keep the existing wire precision unless rounding loses the exact
    /// verdict. A share just below the cutoff needs more digits.
    pub(crate) fn summary_share(self) -> f64 {
        let read = self.is_read();
        let share = self.callable as f64 / self.total.max(1) as f64;
        let rounded = round(share, 4).unwrap_or(share);
        if !read && rounded == CALLABLE_SHARE {
            share.min(CALLABLE_SHARE.next_down())
        } else {
            rounded
        }
    }
}

/// Format a saved share as a percentage without changing which side of the
/// cutoff it shows. Use ordinary rounding unless it would cross the cutoff.
pub fn format_percent(share: f64, min_share: f64, decimals: usize) -> String {
    let rounded = fixed(share * 100.0, decimals);
    let Ok(shown) = rounded.parse::<f64>() else {
        return rounded;
    };
    // Divide the printed percentage back to a fraction. Multiplying the
    // cutoff to a percent can introduce a false boundary near 55%, for example.
    let adjustment = match (share < min_share, shown / 100.0 < min_share) {
        (true, false) => -1.0,
        (false, true) => 1.0,
        _ => return rounded,
    };
    fixed(
        shown + adjustment * 10.0_f64.powi(-(decimals as i32)),
        decimals,
    )
}
