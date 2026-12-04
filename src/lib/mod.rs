//! `chumlib` — hybrid selection bait evaluation library.
#![warn(missing_docs)]

pub mod bait;
pub mod blast;
mod error;
pub mod intervals;
pub mod mappability;
pub mod metrics;
pub mod repbase;
pub mod rnafold;
pub mod score;
pub mod sequence;

pub use bait::{BaitEvaluator, EvaluatorConfig, write_group_metrics_tsv, write_metrics_tsv};
pub use error::{Error, Result};
pub use intervals::{Bait, Target};
pub use metrics::{BaitGroupMetric, BaitMetric};

/// Skip the current test if any of the named tools are absent from `$PATH`.
///
/// Accepts one or more tool names; skips if **any** are missing.
///
/// ```ignore
/// skip_if_missing!("blastn");
/// skip_if_missing!("bgzip", "tabix");
/// ```
#[cfg(test)]
macro_rules! skip_if_missing {
    ($($tool:literal),+ $(,)?) => {
        if $( ::which::which($tool).is_err() )||+ {
            return;
        }
    };
}
#[cfg(test)]
pub(crate) use skip_if_missing;
