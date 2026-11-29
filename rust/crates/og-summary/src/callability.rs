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

    /// Keep the existing wire precision unless rounding would change the
    /// cutoff verdict or hide a nonzero callable-base count.
    pub(crate) fn summary_share(self) -> f64 {
        let read = self.is_read();
        let share = self.callable as f64 / self.total.max(1) as f64;
        let rounded = round(share, 4).unwrap_or(share);
        if self.callable != 0 && rounded == 0.0 {
            share
        } else if !read && rounded == CALLABLE_SHARE {
            share.min(CALLABLE_SHARE.next_down())
        } else {
            rounded
        }
    }
}

/// Read the zero/nonzero count distinction from the wire share. The
/// collector preserves it even when rounding would erase a positive count.
pub fn has_callable_bases(share: f64) -> bool {
    share > 0.0
}

/// Format a saved share as a percentage without changing which side of the
/// cutoff it shows. Use ordinary rounding unless it would cross the cutoff.
pub fn format_percent(share: f64, min_share: f64, decimals: usize) -> String {
    let rounded = fixed(share * 100.0, decimals);
    // Convert the displayed decimal to a share in one parse. Dividing a
    // parsed float by 100 would make 87.6% compare below the saved 0.876.
    let Ok(shown_share) = format!("{rounded}e-2").parse::<f64>() else {
        return rounded;
    };
    let adjustment = match (share < min_share, shown_share < min_share) {
        (true, false) => -1.0,
        (false, true) => 1.0,
        _ => return rounded,
    };
    let Ok(shown) = rounded.parse::<f64>() else {
        return rounded;
    };
    fixed(
        shown + adjustment * 10.0_f64.powi(-(decimals as i32)),
        decimals,
    )
}

/// State the saved cutoff as a percent with all its decimal digits.
pub fn format_cutoff(min_share: f64) -> String {
    let saved = min_share.to_string();
    let Some(fraction) = saved.strip_prefix("0.") else {
        return format_percent(min_share, min_share, 0);
    };
    let digits = format!("{fraction:0<2}");
    let (whole, rest) = digits.split_at(2);
    let whole = whole.trim_start_matches('0');
    let whole = if whole.is_empty() { "0" } else { whole };
    if rest.is_empty() {
        whole.to_owned()
    } else {
        format!("{whole}.{rest}")
    }
}
