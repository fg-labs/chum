//! `chumlib` — hybrid selection bait evaluation library.
#![warn(missing_docs)]

pub mod blast;
mod error;
pub mod evaluator;
pub mod intervals;
pub mod mappability;
pub mod metrics;
pub mod repbase;
pub mod rnafold;
pub mod score;
pub mod sequence;
pub mod targets;

pub use blast::{Aligner, BlastHitFormat6, BlastnAligner};
pub use error::{Error, Result};
pub use evaluator::{BaitEvaluator, BaitEvaluatorBuilder};
pub use intervals::{Bait, Target};
pub use metrics::{BaitGroupMetric, BaitMetric, write_group_metrics_tsv, write_metrics_tsv};
pub use rnafold::{FoldResult, Folder, ParFile, RnaFold};
pub use score::{DefaultScorer, Scorer};
pub use targets::{assign_targets, group_by_target};

/// Return `true` when an executable named `program` is on `$PATH`.
pub(crate) fn on_path(program: &str) -> bool {
    std::env::var_os("PATH").is_some_and(|paths| {
        std::env::split_paths(&paths).any(|dir| is_executable(&dir.join(program)))
    })
}

#[cfg(unix)]
fn is_executable(path: &std::path::Path) -> bool {
    use std::os::unix::fs::PermissionsExt;
    path.metadata()
        .is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0)
}

#[cfg(not(unix))]
fn is_executable(path: &std::path::Path) -> bool {
    path.is_file() || path.with_extension("exe").is_file()
}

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
        if $( !$crate::on_path($tool) )||+ {
            return;
        }
    };
}
#[cfg(test)]
pub(crate) use skip_if_missing;
