//! *In silico* evaluation of hybrid selection (capture) baits.
//!
//! The `chumlib` crate computes per-bait quality metrics ([`BaitMetric`]) and per-target
//! aggregates ([`BaitGroupMetric`]) for baits held in memory. It powers the
//! `chum` command-line tool; build with `default-features = false` to use it as
//! a library without the CLI dependencies.
//!
//! A [`BaitEvaluator`] is built once from optional components and reused:
//!
//! | Component            | Builder method                                     | Metrics                           |
//! |----------------------|----------------------------------------------------|-----------------------------------|
//! | Bait sequence        | (on the [`Bait`])                                  | GC content, masking, homopolymers |
//! | [`Reference`] FASTA  | [`reference`](BaitEvaluatorBuilder::reference)     | sequences for baits without one   |
//! | Mappability bedGraph | [`mappability`](BaitEvaluatorBuilder::mappability) | per-base mappability summary      |
//! | RepBase BED          | [`repbase`](BaitEvaluatorBuilder::repbase)         | overlapping repeat names          |
//! | [`Aligner`]          | [`aligner`](BaitEvaluatorBuilder::aligner)         | BLAST hit counts and off-targets  |
//! | [`Folder`]           | [`folder`](BaitEvaluatorBuilder::folder)           | minimum free energy and structure |
//! | [`Scorer`]           | [`scorer`](BaitEvaluatorBuilder::scorer)           | `bait_score` ([`DefaultScorer`])  |
//!
//! The default aligner and folder, [`BlastnAligner`] and [`RnaFold`], run the
//! `blastn` and `RNAfold` programs. Implement [`Aligner`] or [`Folder`] to use
//! other backends, and [`Scorer`] (or pass a closure) to replace the score.
//!
//! # Example
//!
//! Evaluate baits in memory, assign them to targets and aggregate per target:
//!
//! ```
//! use chumlib::{
//!     Bait, BaitEvaluator, FoldResult, Folder, Result, Target, assign_targets, group_by_target,
//! };
//!
//! /// A stand-in for an in-process folding library.
//! struct Unstructured;
//!
//! impl Folder for Unstructured {
//!     fn fold(&self, sequence: &str) -> Result<FoldResult> {
//!         Ok(FoldResult { structure: ".".repeat(sequence.len()), min_free_energy: 0.0 })
//!     }
//!
//!     fn temperature(&self) -> f64 {
//!         65.0
//!     }
//! }
//!
//! let evaluator = BaitEvaluator::builder()
//!     .folder(Unstructured)
//!     .threads(2)
//!     .build()?;
//!
//! let mut minus = Bait::with_sequence("chr1", 1_100, 1_160, "bait-2", "ACGTTGCA".repeat(15));
//! minus.strand = Some('-');
//! let baits = vec![
//!     Bait::with_sequence("chr1", 1_000, 1_060, "bait-1", "GATTACAGC".repeat(10)),
//!     minus,
//! ];
//!
//! let mut metrics = evaluator.evaluate_all(&baits)?;
//! assert_eq!(metrics[0].bait_name, "bait-1");
//! assert_eq!(metrics[1].strand.as_deref(), Some("-"));
//! assert!(metrics.iter().all(|m| m.bait_score.is_some()));
//!
//! let targets = vec![Target::new("chr1", 1_020, 1_140, "exon-1")];
//! assign_targets(&mut metrics, &targets);
//! let groups = group_by_target(&metrics, &targets, 0);
//! assert_eq!(groups[0].num_baits, 2);
//! # Ok::<(), chumlib::Error>(())
//! ```
//!
//! With every component configured from files and the default subprocess backends:
//!
//! ```no_run
//! use chumlib::{BaitEvaluator, BlastnAligner, ParFile, Reference, RnaFold};
//!
//! let evaluator = BaitEvaluator::builder()
//!     .reference(Reference::open("hs38.fa")?)
//!     .mappability("k36.umap.bedgraph.gz")
//!     .repbase("hs38_rmsk.bed.gz")
//!     .aligner(BlastnAligner::new("hs38", Some("/data/blast".into()))?.with_threads(2))
//!     .folder(RnaFold::spawn(65.0, ParFile::DnaMathews2004)?)
//!     .threads(8)
//!     .build()?;
//! # Ok::<(), chumlib::Error>(())
//! ```
//!
//! # Features
//!
//! - `cli` (default): the dependencies of the `chum` binary. Library users can
//!   disable it with `default-features = false`.
#![warn(missing_docs)]

pub mod blast;
mod error;
pub mod evaluator;
pub mod intervals;
mod mappability;
pub mod metrics;
pub mod reference;
mod repbase;
pub mod rnafold;
pub mod score;
pub mod sequence;
pub mod targets;

pub use blast::{Aligner, BlastHitFormat6, BlastnAligner};
pub use error::{Error, Result};
pub use evaluator::{BaitEvaluator, BaitEvaluatorBuilder};
pub use intervals::{Bait, Target};
pub use metrics::{BaitGroupMetric, BaitMetric, write_group_metrics_tsv, write_metrics_tsv};
pub use reference::Reference;
pub use rnafold::{FoldResult, Folder, ParFile, RnaFold};
pub use score::{DefaultScorer, Scorer};
pub use targets::{assign_targets, group_by_target};

/// Log target of library warnings, kept stable so `RUST_LOG` filters keep working.
pub(crate) const LOG_TARGET: &str = "chumlib::bait";

/// Return `true` when an executable named `program` is on `$PATH`.
pub(crate) fn on_path(program: &str) -> bool {
    std::env::var_os("PATH").is_some_and(|paths| {
        std::env::split_paths(&paths).any(|dir| is_executable(&dir.join(program)))
    })
}

#[cfg(unix)]
fn is_executable(path: &std::path::Path) -> bool {
    path.is_file() && rustix::fs::access(path, rustix::fs::Access::EXEC_OK).is_ok()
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

#[cfg(test)]
mod path_tests {
    #[cfg(unix)]
    #[test]
    fn test_is_executable_requires_execute_access() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::TempDir::new().unwrap();
        let tool = dir.path().join("tool");
        std::fs::write(&tool, "#!/bin/sh\n").unwrap();
        std::fs::set_permissions(&tool, std::fs::Permissions::from_mode(0o644)).unwrap();
        assert!(!super::is_executable(&tool));
        std::fs::set_permissions(&tool, std::fs::Permissions::from_mode(0o755)).unwrap();
        assert!(super::is_executable(&tool));
        assert!(!super::is_executable(dir.path()));
    }
}
