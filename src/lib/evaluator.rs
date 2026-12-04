//! The [`BaitEvaluator`], which computes [`BaitMetric`]s for in-memory baits.

use std::borrow::Cow;
use std::collections::HashSet;
use std::path::{Path, PathBuf};

use log::warn;
use rayon::prelude::*;

use crate::blast::{self, Aligner};
use crate::error::{Error, Result, ResultExt};
use crate::intervals::Bait;
use crate::mappability::MappabilityReader;
use crate::metrics::{self, BaitMetric};
use crate::reference::Reference;
use crate::repbase::RepBaseReader;
use crate::rnafold::Folder;
use crate::score::{DefaultScorer, Scorer};
use crate::sequence;

/// The number of baits per batch unless set with [`BaitEvaluatorBuilder::batch_size`].
pub const DEFAULT_BATCH_SIZE: usize = 50;

/// Configures and builds a [`BaitEvaluator`].
///
/// Every component is optional. Without any, the evaluator still reports
/// positional fields and, for baits with a sequence, sequence composition.
pub struct BaitEvaluatorBuilder {
    reference: Option<Reference>,
    mappability: Option<PathBuf>,
    repbase: Option<PathBuf>,
    aligner: Option<Box<dyn Aligner>>,
    folder: Option<Box<dyn Folder>>,
    scorer: Box<dyn Scorer>,
    threads: usize,
    batch_size: usize,
}

impl Default for BaitEvaluatorBuilder {
    fn default() -> Self {
        BaitEvaluatorBuilder {
            reference: None,
            mappability: None,
            repbase: None,
            aligner: None,
            folder: None,
            scorer: Box::new(DefaultScorer),
            threads: 1,
            batch_size: DEFAULT_BATCH_SIZE,
        }
    }
}

impl std::fmt::Debug for BaitEvaluatorBuilder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BaitEvaluatorBuilder")
            .field("reference", &self.reference.as_ref().map(|r| r.path()))
            .field("mappability", &self.mappability)
            .field("repbase", &self.repbase)
            .field("aligner", &self.aligner.is_some())
            .field("folder", &self.folder.is_some())
            .field("threads", &self.threads)
            .field("batch_size", &self.batch_size)
            .finish()
    }
}

impl BaitEvaluatorBuilder {
    /// Fetch sequences for baits that lack one from `reference`.
    ///
    /// Minus-strand baits receive the reverse complement of the reference. Baits
    /// whose region cannot be read are evaluated without a sequence, with a warning.
    pub fn reference(mut self, reference: Reference) -> Self {
        self.reference = Some(reference);
        self
    }

    /// Report mappability from this bgzip-compressed, tabix-indexed bedGraph.
    pub fn mappability(mut self, path: impl Into<PathBuf>) -> Self {
        self.mappability = Some(path.into());
        self
    }

    /// Report overlapping repeats from this bgzip-compressed, tabix-indexed RepBase BED.
    pub fn repbase(mut self, path: impl Into<PathBuf>) -> Self {
        self.repbase = Some(path.into());
        self
    }

    /// Report alignment specificity with `aligner`, such as a [`BlastnAligner`](crate::BlastnAligner).
    pub fn aligner(mut self, aligner: impl Aligner + 'static) -> Self {
        self.aligner = Some(Box::new(aligner));
        self
    }

    /// Report secondary structure with `folder`, such as an [`RnaFold`](crate::RnaFold).
    pub fn folder(mut self, folder: impl Folder + 'static) -> Self {
        self.folder = Some(Box::new(folder));
        self
    }

    /// Compute `bait_score` with `scorer` instead of the [`DefaultScorer`].
    pub fn scorer(mut self, scorer: impl Scorer + 'static) -> Self {
        self.scorer = Box::new(scorer);
        self
    }

    /// Evaluate batches on this many worker threads; 0 or 1 evaluates serially.
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    /// Evaluate this many baits per batch, which is also the number aligned per aligner call.
    pub fn batch_size(mut self, batch_size: usize) -> Self {
        self.batch_size = batch_size;
        self
    }

    /// Open every configured resource and build the evaluator.
    pub fn build(self) -> Result<BaitEvaluator> {
        if self.batch_size == 0 {
            return Err(Error::InvalidConfig(
                "batch size must be greater than 0".to_string(),
            ));
        }

        let mappability = match &self.mappability {
            Some(path) => Some(
                MappabilityReader::new(path)
                    .context_with(|| format!("Cannot load mappability: {}", path.display()))?,
            ),
            None => None,
        };

        let repbase = match &self.repbase {
            Some(path) => Some(
                RepBaseReader::new(path)
                    .context_with(|| format!("Cannot load RepBase: {}", path.display()))?,
            ),
            None => None,
        };

        let pool = if self.threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(self.threads)
                    .build()
                    .map_err(|e| {
                        Error::InvalidConfig(format!("cannot build a thread pool: {e}"))
                    })?,
            )
        } else {
            None
        };

        Ok(BaitEvaluator {
            reference: self.reference,
            mappability,
            repbase,
            aligner: self.aligner,
            folder: self.folder,
            scorer: self.scorer,
            batch_size: self.batch_size,
            pool,
        })
    }
}

/// Computes per-bait metrics from a set of optional, pre-loaded components.
///
/// Build one with [`BaitEvaluator::builder`] and reuse it across calls: indexes
/// are opened, subprocesses started and the thread pool created once. The
/// evaluator is `Send + Sync`, so it can be shared between threads.
///
/// ```
/// use chumlib::{Bait, BaitEvaluator};
///
/// let evaluator = BaitEvaluator::builder().build()?;
/// let bait = Bait::with_sequence("chr1", 100, 112, "bait-1", "ACGTGCGCAAAT");
/// let metric = evaluator.evaluate(&bait)?;
/// assert_eq!(metric.gc_content, Some(0.5));
/// # Ok::<(), chumlib::Error>(())
/// ```
pub struct BaitEvaluator {
    reference: Option<Reference>,
    mappability: Option<MappabilityReader>,
    repbase: Option<RepBaseReader>,
    aligner: Option<Box<dyn Aligner>>,
    folder: Option<Box<dyn Folder>>,
    scorer: Box<dyn Scorer>,
    batch_size: usize,
    pool: Option<rayon::ThreadPool>,
}

impl std::fmt::Debug for BaitEvaluator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BaitEvaluator")
            .field("reference", &self.reference.as_ref().map(|r| r.path()))
            .field("mappability", &self.mappability.as_ref().map(|m| m.path()))
            .field("repbase", &self.repbase.as_ref().map(|r| r.path()))
            .field("aligner", &self.aligner.is_some())
            .field("folder", &self.folder.is_some())
            .field(
                "threads",
                &self.pool.as_ref().map_or(1, |p| p.current_num_threads()),
            )
            .field("batch_size", &self.batch_size)
            .finish()
    }
}

impl BaitEvaluator {
    /// Start configuring an evaluator.
    pub fn builder() -> BaitEvaluatorBuilder {
        BaitEvaluatorBuilder::default()
    }

    /// Evaluate one bait with every configured component.
    ///
    /// Fails like [`evaluate_all`](Self::evaluate_all) for invalid coordinates or a
    /// contig missing from an index. To evaluate many baits, prefer `evaluate_all`,
    /// which batches alignment and runs batches in parallel.
    pub fn evaluate(&self, bait: &Bait) -> Result<BaitMetric> {
        let baits = std::slice::from_ref(bait);
        validate_coordinates(baits)?;
        self.validate_contigs(baits)?;
        let baits = self.with_sequences(baits)?;
        let mut metrics = self.evaluate_batch(&baits)?;
        Ok(metrics.remove(0))
    }

    /// Evaluate `baits` and return one metric per bait, in input order.
    ///
    /// Bait coordinates, and bait contigs against the mappability and RepBase
    /// indexes, are checked first so bad input fails before any work is done.
    pub fn evaluate_all(&self, baits: &[Bait]) -> Result<Vec<BaitMetric>> {
        self.evaluate_all_with_progress(baits, |_| {})
    }

    /// Like [`evaluate_all`](Self::evaluate_all), calling `progress` with the size of each finished batch.
    ///
    /// With more than one thread, `progress` is called from the worker threads.
    pub fn evaluate_all_with_progress<F>(
        &self,
        baits: &[Bait],
        progress: F,
    ) -> Result<Vec<BaitMetric>>
    where
        F: Fn(usize) + Sync,
    {
        validate_coordinates(baits)?;
        self.validate_contigs(baits)?;
        let baits = self.with_sequences(baits)?;

        let run = |chunk: &[Bait]| -> Result<Vec<BaitMetric>> {
            let metrics = self.evaluate_batch(chunk)?;
            progress(chunk.len());
            Ok(metrics)
        };

        let mut all = Vec::with_capacity(baits.len());
        match &self.pool {
            None => {
                for chunk in baits.chunks(self.batch_size) {
                    all.extend(run(chunk)?);
                }
            }
            Some(pool) => {
                let chunks: Vec<&[Bait]> = baits.chunks(self.batch_size).collect();
                let results: Vec<Result<Vec<BaitMetric>>> =
                    pool.install(|| chunks.par_iter().map(|chunk| run(chunk)).collect());
                for result in results {
                    all.extend(result?);
                }
            }
        }
        Ok(all)
    }

    /// Check that every located bait's contig is in the mappability and RepBase indexes.
    ///
    /// Catches a missing contig or a naming mismatch (e.g. `chr1` vs `1`) up front.
    /// Unlocated baits are skipped; their location comes from the alignment top hit.
    pub fn validate_contigs(&self, baits: &[Bait]) -> Result<()> {
        if self.mappability.is_none() && self.repbase.is_none() {
            return Ok(());
        }
        let mut contigs: Vec<&str> = baits
            .iter()
            .filter(|b| b.is_located())
            .map(|b| b.chrom.as_str())
            .collect();
        contigs.sort_unstable();
        contigs.dedup();
        if contigs.is_empty() {
            return Ok(());
        }

        let check = |index: &'static str, path: &Path, names: &HashSet<String>| -> Result<()> {
            let missing: Vec<String> = contigs
                .iter()
                .filter(|c| !names.contains(**c))
                .map(|c| c.to_string())
                .collect();
            if missing.is_empty() {
                Ok(())
            } else {
                Err(Error::MissingContigs {
                    index,
                    path: path.to_path_buf(),
                    contigs: missing,
                })
            }
        };

        if let Some(mi) = &self.mappability {
            check("mappability", mi.path(), mi.reference_names()?)?;
        }
        if let Some(rb) = &self.repbase {
            check("RepBase", rb.path(), rb.reference_names()?)?;
        }
        Ok(())
    }

    /// Return `baits` with sequences fetched from the reference for those that lack one.
    fn with_sequences<'a>(&self, baits: &'a [Bait]) -> Result<Cow<'a, [Bait]>> {
        let Some(reference) = &self.reference else {
            return Ok(Cow::Borrowed(baits));
        };
        if baits.iter().all(|b| b.sequence.is_some()) {
            return Ok(Cow::Borrowed(baits));
        }
        let mut owned = baits.to_vec();
        for bait in owned.iter_mut().filter(|b| b.sequence.is_none()) {
            match reference.fetch(bait) {
                Ok(seq) => bait.sequence = Some(seq),
                Err(Error::Io { .. }) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(Cow::Owned(owned))
    }

    fn evaluate_batch(&self, baits: &[Bait]) -> Result<Vec<BaitMetric>> {
        let mut metrics = baits
            .iter()
            .map(|b| self.measure(b))
            .collect::<Result<Vec<_>>>()?;
        if let Some(aligner) = &self.aligner {
            self.apply_alignment(aligner.as_ref(), baits, &mut metrics)?;
        }
        for metric in &mut metrics {
            metric.bait_score = self.scorer.score(metric);
        }
        Ok(metrics)
    }

    /// Compute every metric except alignment and score.
    fn measure(&self, bait: &Bait) -> Result<BaitMetric> {
        let mut metric =
            BaitMetric::from_position(bait.name.clone(), &bait.chrom, bait.start, bait.end);
        metric.strand = bait.strand.map(|c| c.to_string());

        if let Some(seq) = &bait.sequence {
            metric.gc_content = Some(sequence::gc_content(seq));
            metric.masked_bases = Some(sequence::masked_bases(seq));
            metric.homopolymers_size_3_or_greater =
                Some(sequence::homopolymers_size_3_or_greater(seq));
            metric.longest_homopolymer_size = Some(sequence::longest_homopolymer_size(seq));
            metric.sequence = Some(seq.to_ascii_uppercase());
        } else if self.reference.is_some() {
            warn!(
                target: crate::LOG_TARGET,
                "Bait '{}' has no sequence loaded; sequence metrics skipped",
                bait.name
            );
        }

        if bait.is_located() {
            self.apply_positional(&mut metric, bait)?;
        }

        if let Some(folder) = &self.folder
            && let Some(seq) = &bait.sequence
        {
            let result = folder.fold(seq)?;
            metric.min_free_energy = Some(result.min_free_energy);
            metric.folding_structure = Some(result.structure);
            metric.oligo_fold_temperature = Some(folder.temperature());
            metric.oligo_fold_param_file = folder.parameter_name().map(str::to_string);
        }

        Ok(metric)
    }

    /// Apply RepBase and mappability metrics for the bait's genomic location.
    fn apply_positional(&self, metric: &mut BaitMetric, bait: &Bait) -> Result<()> {
        if let Some(rb) = &self.repbase {
            metrics::apply_repbase(metric, rb.overlapping_features(bait)?);
        }
        if let Some(mi) = &self.mappability {
            metrics::apply_mappability(metric, &mi.scores_for_bait(bait)?);
        }
        Ok(())
    }

    /// Align a batch and apply alignment metrics.
    ///
    /// Unlocated baits take their location from the top hit, which is then used
    /// for RepBase, mappability and target assignment.
    fn apply_alignment(
        &self,
        aligner: &dyn Aligner,
        baits: &[Bait],
        metrics: &mut [BaitMetric],
    ) -> Result<()> {
        let sequences = baits
            .iter()
            .map(|b| {
                b.sequence
                    .as_deref()
                    .ok_or_else(|| Error::MissingSequence(b.name.clone()))
            })
            .collect::<Result<Vec<&str>>>()?;
        let mut hit_batches = aligner.align_batch(&sequences)?;
        if hit_batches.len() != baits.len() {
            return Err(Error::InvalidConfig(format!(
                "aligner returned hits for {} sequences but {} were queried",
                hit_batches.len(),
                baits.len()
            )));
        }

        for ((metric, bait), hits) in metrics.iter_mut().zip(baits).zip(&mut hit_batches) {
            blast::sort_hits(hits);
            metrics::apply_blast_hits(metric, bait, hits);

            if metric.strand.is_none()
                && let Some(top) = hits.first()
            {
                let strand = if top.sstart <= top.send { "+" } else { "-" };
                metric.strand = Some(strand.to_string());
            }

            if !bait.is_located()
                && let Some(top) = hits.first()
            {
                let proxy = Bait::new(
                    &top.sseqid,
                    u64::from(top.sstart.min(top.send)).saturating_sub(1),
                    u64::from(top.sstart.max(top.send)),
                    &bait.name,
                );
                if let Some(rb) = &self.repbase {
                    let features = rb.overlapping_features(&proxy).context_with(|| {
                        format!(
                            "RepBase lookup failed for BLAST top-hit contig '{}'",
                            proxy.chrom
                        )
                    })?;
                    metrics::apply_repbase(metric, features);
                }
                if let Some(mi) = &self.mappability {
                    let scores = mi.scores_for_bait(&proxy).context_with(|| {
                        format!(
                            "mappability lookup failed for BLAST top-hit contig '{}'",
                            proxy.chrom
                        )
                    })?;
                    metrics::apply_mappability(metric, &scores);
                }
                metric.blast_proxy_bait = Some(proxy);
            }
        }
        Ok(())
    }
}

/// Reject baits whose end precedes their start, whose length does not fit a `u32`, or whose
/// one-based start does not fit a `u64`.
fn validate_coordinates(baits: &[Bait]) -> Result<()> {
    for bait in baits {
        match bait.end.checked_sub(bait.start) {
            Some(len) if u32::try_from(len).is_ok() && bait.start.checked_add(1).is_some() => {}
            _ => {
                return Err(Error::InvalidInput(format!(
                    "Bait '{}' has invalid coordinates {}:{}-{}",
                    bait.name, bait.chrom, bait.start, bait.end
                )));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::blast::{BlastHitFormat6, BlastnAligner};
    use crate::rnafold::{FoldResult, ParFile, RnaFold};
    use crate::skip_if_missing;

    fn data(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name)
    }

    fn reference_fixture() -> Reference {
        Reference::open(data("blast/hs38DH-chr3:129530791-129531030.fa")).unwrap()
    }

    fn blast_fixture() -> BlastnAligner {
        BlastnAligner::unchecked("hs38DH-chr3:129530791-129531030", Some(data("blast")))
    }

    /// First 60 bp of the `test-contig` sequence in the bundled BLAST test FASTA.
    const TEST_SEQ_60: &str = "CTAGCTACCCTCTCCCTGTCTAGGGGGGAGTGCACCCTCCTTAGGCAGTGGGGTCTGTGC";

    fn hit(sseqid: &str, sstart: u32, send: u32, evalue: f64, pident: f64) -> BlastHitFormat6 {
        BlastHitFormat6 {
            qseqid: "q".to_string(),
            sseqid: sseqid.to_string(),
            pident,
            length: send.abs_diff(sstart) + 1,
            mismatch: 0,
            gapopen: 0,
            qstart: 1,
            qend: send.abs_diff(sstart) + 1,
            sstart,
            send,
            evalue,
            bitscore: 100.0,
        }
    }

    /// Returns the same hits for every query, deliberately unsorted.
    struct FixedAligner(Vec<BlastHitFormat6>);

    impl Aligner for FixedAligner {
        fn align_batch(&self, sequences: &[&str]) -> Result<Vec<Vec<BlastHitFormat6>>> {
            Ok(sequences.iter().map(|_| self.0.clone()).collect())
        }
    }

    struct WrongLengthAligner;

    impl Aligner for WrongLengthAligner {
        fn align_batch(&self, _: &[&str]) -> Result<Vec<Vec<BlastHitFormat6>>> {
            Ok(vec![])
        }
    }

    /// Folds every sequence into an unpaired structure with a fixed energy.
    struct FlatFolder;

    impl Folder for FlatFolder {
        fn fold(&self, sequence: &str) -> Result<FoldResult> {
            Ok(FoldResult {
                structure: ".".repeat(sequence.len()),
                min_free_energy: -1.5,
            })
        }

        fn temperature(&self) -> f64 {
            37.0
        }

        fn parameter_name(&self) -> Option<&str> {
            Some("flat")
        }
    }

    struct FailingFolder;

    impl Folder for FailingFolder {
        fn fold(&self, _: &str) -> Result<FoldResult> {
            Err(Error::backend("fold failed"))
        }

        fn temperature(&self) -> f64 {
            65.0
        }
    }

    fn many_baits(n: u64) -> Vec<Bait> {
        (0..n)
            .map(|i| Bait::with_sequence("chr1", i * 10, i * 10 + 8, format!("b{i}"), "ACGTACGG"))
            .collect()
    }

    #[test]
    fn test_builder_defaults_build() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let s = format!("{evaluator:?}");
        assert!(s.contains("BaitEvaluator"));
        assert!(s.contains("batch_size: 50"));
    }

    #[test]
    fn test_builder_rejects_zero_batch_size() {
        let err = BaitEvaluator::builder().batch_size(0).build().unwrap_err();
        assert!(matches!(err, Error::InvalidConfig(_)));
    }

    #[test]
    fn test_builder_rejects_missing_mappability() {
        let err = BaitEvaluator::builder()
            .mappability("/nonexistent/map.bedgraph.gz")
            .build()
            .unwrap_err();
        assert!(err.to_string().contains("Cannot load mappability"));
    }

    #[test]
    fn test_evaluate_with_sequence_populates_sequence_metrics() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let bait = Bait::with_sequence("chr1", 0, 12, "b1", "GCGCACGTTTTT");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert!(metric.gc_content.is_some());
        assert!(metric.masked_bases.is_some());
        assert!(metric.homopolymers_size_3_or_greater.is_some());
        assert!(metric.longest_homopolymer_size.is_some());
        assert_eq!(metric.sequence.as_deref(), Some("GCGCACGTTTTT"));
    }

    #[test]
    fn test_evaluate_without_sequence_leaves_sequence_metrics_empty() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let metric = evaluator
            .evaluate(&Bait::new("chr1", 0, 100, "b1"))
            .unwrap();
        assert!(metric.gc_content.is_none());
        assert!(metric.masked_bases.is_none());
        assert!(metric.homopolymers_size_3_or_greater.is_none());
        assert!(metric.longest_homopolymer_size.is_none());
        assert!(metric.bait_score.is_none());
    }

    #[test]
    fn test_evaluate_propagates_strand_from_bait() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let mut bait = Bait::new("chr1", 0, 100, "b1");
        bait.strand = Some('+');
        let metric = evaluator.evaluate(&bait).unwrap();
        assert_eq!(metric.strand.as_deref(), Some("+"));
    }

    #[test]
    fn test_evaluate_sequence_is_uppercased() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let bait = Bait::with_sequence("chr1", 0, 6, "b", "acgtnn");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert_eq!(metric.sequence.as_deref(), Some("ACGTNN"));
    }

    #[test]
    fn test_evaluate_fetches_sequence_from_reference() {
        let evaluator = BaitEvaluator::builder()
            .reference(reference_fixture())
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::new("test-contig", 0, 30, "b"))
            .unwrap();
        let seq = metric.sequence.expect("sequence should be fetched");
        assert_eq!(seq.len(), 30);
        assert_eq!(&seq[..4], "CTAG");
    }

    #[test]
    fn test_evaluate_keeps_existing_sequence_over_reference() {
        let evaluator = BaitEvaluator::builder()
            .reference(reference_fixture())
            .build()
            .unwrap();
        let bait = Bait::with_sequence("test-contig", 0, 4, "b", "AAAA");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert_eq!(metric.sequence.as_deref(), Some("AAAA"));
    }

    #[test]
    fn test_evaluate_minus_strand_reverse_complements_reference() {
        let evaluator = BaitEvaluator::builder()
            .reference(reference_fixture())
            .build()
            .unwrap();
        let fwd = evaluator
            .evaluate(&Bait::new("test-contig", 0, 10, "fwd"))
            .unwrap();
        let mut rev_bait = Bait::new("test-contig", 0, 10, "rev");
        rev_bait.strand = Some('-');
        let rev = evaluator.evaluate(&rev_bait).unwrap();
        assert_eq!(
            rev.sequence.unwrap(),
            sequence::reverse_complement(&fwd.sequence.unwrap()).unwrap()
        );
    }

    #[test]
    fn test_evaluate_unknown_reference_contig_leaves_sequence_none() {
        let evaluator = BaitEvaluator::builder()
            .reference(reference_fixture())
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::new("nonexistent_chrom_xyz", 0, 10, "b"))
            .unwrap();
        assert!(metric.sequence.is_none());
        assert!(metric.gc_content.is_none());
    }

    #[test]
    fn test_evaluate_with_repbase_populates_features() {
        // Bait [50,150) overlaps L1 [0,100) and Alu [50,100) in the fixture.
        let evaluator = BaitEvaluator::builder()
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::new("chr1", 50, 150, "b"))
            .unwrap();
        assert_eq!(metric.rep_base_features.as_deref(), Some("Alu,L1"));
    }

    #[test]
    fn test_evaluate_with_mappability_populates_scores() {
        // The fixture assigns 0.75 to chr1:0-200, covering the whole bait.
        let evaluator = BaitEvaluator::builder()
            .mappability(data("mappability.bedgraph.gz"))
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::new("chr1", 50, 150, "b"))
            .unwrap();
        assert!((metric.mean_mappability.unwrap() - 0.75).abs() < 1e-9);
    }

    #[test]
    fn test_evaluate_skips_positional_metrics_for_unlocated_bait() {
        let evaluator = BaitEvaluator::builder()
            .mappability(data("mappability.bedgraph.gz"))
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        let bait = Bait::with_sequence("unknown", 0, 8, "b", "ACGTACGT");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert!(metric.mean_mappability.is_none());
        assert!(metric.rep_base_features.is_none());
    }

    #[test]
    fn test_validate_contigs_missing_contig_errors() {
        let evaluator = BaitEvaluator::builder()
            .mappability(data("mappability.bedgraph.gz"))
            .build()
            .unwrap();
        let err = evaluator
            .validate_contigs(&[Bait::new("chr2", 0, 100, "b")])
            .unwrap_err();
        assert!(matches!(err, Error::MissingContigs { ref contigs, .. } if contigs == &["chr2"]));
        assert!(err.to_string().contains("mappability"));
    }

    #[test]
    fn test_validate_contigs_present_contig_ok() {
        let evaluator = BaitEvaluator::builder()
            .mappability(data("mappability.bedgraph.gz"))
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        assert!(
            evaluator
                .validate_contigs(&[Bait::new("chr1", 0, 100, "b")])
                .is_ok()
        );
    }

    #[test]
    fn test_validate_contigs_skips_unlocated_baits() {
        let evaluator = BaitEvaluator::builder()
            .mappability(data("mappability.bedgraph.gz"))
            .build()
            .unwrap();
        assert!(
            evaluator
                .validate_contigs(&[Bait::new("unknown", 0, 100, "b")])
                .is_ok()
        );
    }

    #[test]
    fn test_validate_contigs_no_index_is_ok() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        assert!(
            evaluator
                .validate_contigs(&[Bait::new("whatever", 0, 100, "b")])
                .is_ok()
        );
    }

    #[test]
    fn test_evaluate_all_fails_fast_on_missing_contig() {
        let evaluator = BaitEvaluator::builder()
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        let err = evaluator
            .evaluate_all(&[Bait::new("chr2", 0, 100, "b")])
            .unwrap_err();
        assert!(matches!(
            err,
            Error::MissingContigs {
                index: "RepBase",
                ..
            }
        ));
    }

    #[test]
    fn test_evaluate_rejects_missing_contig_like_evaluate_all() {
        let evaluator = BaitEvaluator::builder()
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        let err = evaluator
            .evaluate(&Bait::new("chr2", 0, 100, "b"))
            .unwrap_err();
        assert!(matches!(
            err,
            Error::MissingContigs {
                index: "RepBase",
                ..
            }
        ));
    }

    #[test]
    fn test_evaluate_rejects_reversed_coordinates() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let err = evaluator
            .evaluate(&Bait::new("chr1", 10, 9, "b"))
            .unwrap_err();
        assert!(matches!(err, Error::InvalidInput(_)));
        let err = evaluator
            .evaluate_all(&[Bait::new("chr1", 0, u64::from(u32::MAX) + 1, "b")])
            .unwrap_err();
        assert!(matches!(err, Error::InvalidInput(_)));
        let err = evaluator
            .evaluate(&Bait::new("chr1", u64::MAX, u64::MAX, "b"))
            .unwrap_err();
        assert!(matches!(err, Error::InvalidInput(_)));
    }

    #[test]
    fn test_evaluate_accepts_zero_length_bait() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        let metric = evaluator.evaluate(&Bait::new("chr1", 5, 5, "b")).unwrap();
        assert_eq!(metric.bait_length, 0);
    }

    #[test]
    fn test_aligner_keeps_colons_in_proxy_contig() {
        let evaluator = BaitEvaluator::builder()
            .aligner(FixedAligner(vec![hit(
                "HLA-A*01:01:01:01",
                101,
                108,
                1e-9,
                100.0,
            )]))
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("unknown", 0, 8, "b", "ACGTACGT"))
            .unwrap();
        let proxy = metric.blast_proxy_bait.expect("proxy location");
        assert_eq!(
            (proxy.chrom.as_str(), proxy.start, proxy.end),
            ("HLA-A*01:01:01:01", 100, 108)
        );
    }

    #[test]
    fn test_evaluate_all_empty_returns_empty() {
        let evaluator = BaitEvaluator::builder().build().unwrap();
        assert!(evaluator.evaluate_all(&[]).unwrap().is_empty());
    }

    #[test]
    fn test_evaluate_all_preserves_order_serial_and_parallel() {
        let baits = many_baits(23);
        let serial = BaitEvaluator::builder()
            .batch_size(4)
            .build()
            .unwrap()
            .evaluate_all(&baits)
            .unwrap();
        let parallel = BaitEvaluator::builder()
            .threads(3)
            .batch_size(4)
            .build()
            .unwrap()
            .evaluate_all(&baits)
            .unwrap();
        assert_eq!(serial, parallel);
        let names: Vec<&str> = serial.iter().map(|m| m.bait_name.as_str()).collect();
        let expected: Vec<String> = (0..23).map(|i| format!("b{i}")).collect();
        assert_eq!(names, expected);
    }

    #[test]
    fn test_evaluate_all_reports_progress_per_batch() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let evaluator = BaitEvaluator::builder()
            .threads(2)
            .batch_size(5)
            .build()
            .unwrap();
        let seen = AtomicUsize::new(0);
        let calls = AtomicUsize::new(0);
        evaluator
            .evaluate_all_with_progress(&many_baits(12), |n| {
                seen.fetch_add(n, Ordering::Relaxed);
                calls.fetch_add(1, Ordering::Relaxed);
            })
            .unwrap();
        assert_eq!(seen.into_inner(), 12);
        assert_eq!(calls.into_inner(), 3);
    }

    #[test]
    fn test_custom_folder_populates_fold_fields() {
        let evaluator = BaitEvaluator::builder().folder(FlatFolder).build().unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 4, "b", "ACGT"))
            .unwrap();
        assert_eq!(metric.min_free_energy, Some(-1.5));
        assert_eq!(metric.folding_structure.as_deref(), Some("...."));
        assert_eq!(metric.oligo_fold_temperature, Some(37.0));
        assert_eq!(metric.oligo_fold_param_file.as_deref(), Some("flat"));
    }

    #[test]
    fn test_custom_folder_error_propagates() {
        let evaluator = BaitEvaluator::builder()
            .folder(FailingFolder)
            .build()
            .unwrap();
        let err = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 4, "b", "ACGT"))
            .unwrap_err();
        assert!(matches!(err, Error::Backend(_)));
        assert_eq!(err.to_string(), "fold failed");
    }

    #[test]
    fn test_custom_scorer_replaces_default() {
        let evaluator = BaitEvaluator::builder()
            .scorer(|m: &BaitMetric| m.gc_content.map(|gc| 1.0 - gc))
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 4, "b", "GGGA"))
            .unwrap();
        assert_eq!(metric.bait_score, Some(0.25));
    }

    #[test]
    fn test_custom_aligner_hits_are_sorted_and_applied() {
        let aligner = FixedAligner(vec![
            hit("chr2", 500, 507, 1e-2, 90.0),
            hit("chr1", 1, 8, 1e-9, 100.0),
        ]);
        let evaluator = BaitEvaluator::builder().aligner(aligner).build().unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 8, "b", "ACGTACGT"))
            .unwrap();
        assert_eq!(metric.blast_hits, Some(2));
        assert_eq!(metric.blast_top_hit_interval.as_deref(), Some("chr1:1-8"));
        assert_eq!(metric.blast_top_hit_matches, Some(true));
        assert_eq!(
            metric.blast_second_hit_interval.as_deref(),
            Some("chr2:500-507")
        );
        assert_eq!(metric.strand.as_deref(), Some("+"));
    }

    #[test]
    fn test_custom_aligner_minus_strand_top_hit_sets_strand() {
        let evaluator = BaitEvaluator::builder()
            .aligner(FixedAligner(vec![hit("chr1", 8, 1, 1e-9, 100.0)]))
            .build()
            .unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 8, "b", "ACGTACGT"))
            .unwrap();
        assert_eq!(metric.strand.as_deref(), Some("-"));
    }

    #[test]
    fn test_aligner_preserves_existing_strand() {
        let evaluator = BaitEvaluator::builder()
            .aligner(FixedAligner(vec![hit("chr1", 8, 1, 1e-9, 100.0)]))
            .build()
            .unwrap();
        let mut bait = Bait::with_sequence("chr1", 0, 8, "b", "ACGTACGT");
        bait.strand = Some('+');
        assert_eq!(
            evaluator.evaluate(&bait).unwrap().strand.as_deref(),
            Some("+")
        );
    }

    #[test]
    fn test_aligner_locates_unlocated_bait_for_positional_metrics() {
        let evaluator = BaitEvaluator::builder()
            .aligner(FixedAligner(vec![hit("chr1", 51, 150, 1e-9, 100.0)]))
            .mappability(data("mappability.bedgraph.gz"))
            .repbase(data("repbase.bed.gz"))
            .build()
            .unwrap();
        let bait = Bait::with_sequence("unknown", 0, 8, "b", "ACGTACGT");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert_eq!(metric.interval, "unknown:1-8");
        assert_eq!(metric.rep_base_features.as_deref(), Some("Alu,L1"));
        assert!((metric.mean_mappability.unwrap() - 0.75).abs() < 1e-9);
        let proxy = metric.blast_proxy_bait.expect("proxy location");
        assert_eq!(
            (proxy.chrom.as_str(), proxy.start, proxy.end),
            ("chr1", 50, 150)
        );
    }

    #[test]
    fn test_aligner_requires_sequences() {
        let evaluator = BaitEvaluator::builder()
            .aligner(FixedAligner(vec![]))
            .build()
            .unwrap();
        let err = evaluator
            .evaluate(&Bait::new("chr1", 0, 8, "no-seq"))
            .unwrap_err();
        assert!(matches!(err, Error::MissingSequence(ref name) if name == "no-seq"));
    }

    #[test]
    fn test_aligner_with_wrong_result_count_errors() {
        let evaluator = BaitEvaluator::builder()
            .aligner(WrongLengthAligner)
            .build()
            .unwrap();
        let err = evaluator
            .evaluate(&Bait::with_sequence("chr1", 0, 4, "b", "ACGT"))
            .unwrap_err();
        assert!(matches!(err, Error::InvalidConfig(_)));
    }

    #[test]
    fn test_score_uses_alignment_metrics() {
        let mut bait = Bait::with_sequence("chr1", 0, 8, "b", "ACGTACGC");
        bait.strand = Some('+');
        let without = BaitEvaluator::builder()
            .folder(FlatFolder)
            .build()
            .unwrap()
            .evaluate(&bait)
            .unwrap();
        let many_hits: Vec<BlastHitFormat6> = (0..100)
            .map(|i| hit("chr1", i * 10 + 1, i * 10 + 8, 1e-9, 100.0))
            .collect();
        let with = BaitEvaluator::builder()
            .folder(FlatFolder)
            .aligner(FixedAligner(many_hits))
            .build()
            .unwrap()
            .evaluate(&bait)
            .unwrap();
        assert!(without.bait_score.unwrap() > 0.0);
        assert_eq!(with.bait_score, Some(0.0));
    }

    #[test]
    fn test_blastn_aligner_populates_blast_fields() {
        skip_if_missing!("blastn");
        let evaluator = BaitEvaluator::builder()
            .aligner(blast_fixture())
            .build()
            .unwrap();
        let bait = Bait::with_sequence("test-contig", 0, 60, "b0", TEST_SEQ_60);
        let metric = evaluator.evaluate(&bait).unwrap();
        assert!(metric.blast_hits.is_some());
        assert_eq!(
            metric.blast_top_hit_interval.as_deref(),
            Some("test-contig:1-60")
        );
        assert_eq!(metric.strand.as_deref(), Some("+"));
    }

    #[test]
    fn test_blastn_aligner_reverse_complement_sets_minus_strand() {
        skip_if_missing!("blastn");
        let evaluator = BaitEvaluator::builder()
            .aligner(blast_fixture())
            .build()
            .unwrap();
        let rc = sequence::reverse_complement(TEST_SEQ_60).unwrap();
        let metric = evaluator
            .evaluate(&Bait::with_sequence("test-contig", 0, 60, "b0", rc))
            .unwrap();
        assert_eq!(metric.strand.as_deref(), Some("-"));
    }

    #[test]
    fn test_blastn_aligner_locates_unlocated_bait() {
        skip_if_missing!("blastn");
        let evaluator = BaitEvaluator::builder()
            .aligner(blast_fixture())
            .build()
            .unwrap();
        let bait = Bait::with_sequence("unknown", 0, 60, "b0", TEST_SEQ_60);
        let metric = evaluator.evaluate(&bait).unwrap();
        assert_eq!(metric.blast_proxy_bait.unwrap().chrom, "test-contig");
    }

    #[test]
    fn test_rnafold_populates_fold_fields() {
        skip_if_missing!("RNAfold");
        let evaluator = BaitEvaluator::builder()
            .folder(RnaFold::spawn(65.0, ParFile::DnaMathews2004).unwrap())
            .build()
            .unwrap();
        let bait = Bait::with_sequence("chr1", 0, 16, "b", "GCGCGCTTTTGCGCGC");
        let metric = evaluator.evaluate(&bait).unwrap();
        assert!(metric.min_free_energy.is_some());
        assert!(metric.folding_structure.is_some());
        assert_eq!(metric.oligo_fold_temperature, Some(65.0));
        assert_eq!(
            metric.oligo_fold_param_file.as_deref(),
            Some("dna_mathews2004.par")
        );
    }

    #[test]
    fn test_rnafold_spawn_errors_when_not_on_path() {
        if crate::on_path("RNAfold") {
            return;
        }
        let err = RnaFold::spawn(65.0, ParFile::DnaMathews2004).unwrap_err();
        assert!(matches!(err, Error::ToolNotFound(ref t) if t == "RNAfold"));
    }

    #[test]
    fn test_evaluator_is_send_and_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<BaitEvaluator>();
    }
}
