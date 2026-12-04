//! Relate evaluated baits to target intervals.
//!
//! Baits without genomic coordinates (FASTA input without a `chrom:start-end`
//! token) are placed at their alignment top hit when one is available.

use std::collections::{HashMap, HashSet};

use log::warn;
use rust_lapper::{Interval, Lapper};

use crate::intervals::{self, Bait, Target};
use crate::metrics::{BaitGroupMetric, BaitMetric};

/// Fill `target_name`, `target_interval` and `target_centering` on each metric that overlaps a target.
///
/// A bait overlapping several targets lists all of them, comma-separated, and
/// reports its best centering. Targets are not padded here; padding applies only
/// to [`group_by_target`]. Earlier target fields are cleared first, and
/// `bait_score` is not changed.
pub fn assign_targets(metrics: &mut [BaitMetric], targets: &[Target]) {
    let lappers = index_by_chrom(
        targets
            .iter()
            .enumerate()
            .map(|(i, t)| (t.chrom.as_str(), t.start, t.end, i)),
    );

    for metric in metrics.iter_mut() {
        metric.target_name = None;
        metric.target_interval = None;
        metric.target_centering = None;
        let bait = located_bait(metric);
        let Some(lapper) = lappers.get(bait.chrom.as_str()) else {
            continue;
        };
        let hits: Vec<&Interval<u64, usize>> = lapper.find(bait.start, bait.end).collect();
        if hits.is_empty() {
            continue;
        }
        let mut names = Vec::with_capacity(hits.len());
        let mut target_intervals = Vec::with_capacity(hits.len());
        let mut best_centering: f64 = 0.0;
        for hit in &hits {
            let target = &targets[hit.val];
            names.push(target.name.clone());
            target_intervals.push(format!(
                "{}:{}-{}",
                target.chrom,
                target.start + 1,
                target.end
            ));
            best_centering = best_centering.max(intervals::target_centering(&bait, target));
        }
        metric.target_name = Some(names.join(","));
        metric.target_interval = Some(target_intervals.join(","));
        metric.target_centering = Some(best_centering);
    }
}

/// Aggregate the metrics of the baits overlapping each target, padded by `padding` bases on both sides.
///
/// Returns one [`BaitGroupMetric`] per target, in target order. Targets without
/// baits and baits without targets are logged as warnings.
pub fn group_by_target(
    metrics: &[BaitMetric],
    targets: &[Target],
    padding: u32,
) -> Vec<BaitGroupMetric> {
    let located: Vec<Bait> = metrics.iter().map(located_bait).collect();
    let lappers = index_by_chrom(
        located
            .iter()
            .enumerate()
            .map(|(i, b)| (b.chrom.as_str(), b.start, b.end, i)),
    );

    let mut seen_baits: HashSet<usize> = HashSet::new();
    let group_metrics: Vec<BaitGroupMetric> = targets
        .iter()
        .map(|target| {
            let padded = target.padded(padding);
            let overlapping_ivs: Vec<usize> = lappers
                .get(padded.chrom.as_str())
                .map(|l| l.find(padded.start, padded.end).map(|iv| iv.val).collect())
                .unwrap_or_default();
            let overlapping_refs: Vec<&BaitMetric> =
                overlapping_ivs.iter().map(|&i| &metrics[i]).collect();

            if overlapping_refs.is_empty() {
                warn!(
                    target: crate::LOG_TARGET,
                    "Target {} (padding = {}bp) has no overlapping baits.",
                    target.name, padding
                );
            }
            seen_baits.extend(&overlapping_ivs);

            let target_interval = format!("{}:{}-{}", target.chrom, target.start + 1, target.end);
            BaitGroupMetric::build(
                target.name.clone(),
                target_interval,
                target.len() as u32,
                padding,
                &overlapping_refs,
            )
        })
        .collect();

    if seen_baits.is_empty() {
        warn!(target: crate::LOG_TARGET, "No baits overlapped with any targets.");
    }
    for (i, m) in metrics.iter().enumerate() {
        if !seen_baits.contains(&i) {
            warn!(
                target: crate::LOG_TARGET,
                "Bait with name '{}' was not assigned to any target.",
                m.bait_name
            );
        }
    }

    group_metrics
}

/// The metric's genomic location, or its alignment top hit when the bait is unlocated.
fn located_bait(metric: &BaitMetric) -> Bait {
    let own = || Bait::new(&metric.chrom, metric.start, metric.end, &metric.bait_name);
    if metric.chrom != intervals::UNLOCATED_CHROM {
        return own();
    }
    metric
        .blast_proxy_bait
        .clone()
        .or_else(|| metric.top_hit_bait())
        .unwrap_or_else(own)
}

fn index_by_chrom<'a>(
    intervals: impl Iterator<Item = (&'a str, u64, u64, usize)>,
) -> HashMap<&'a str, Lapper<u64, usize>> {
    let mut by_chrom: HashMap<&str, Vec<Interval<u64, usize>>> = HashMap::new();
    for (chrom, start, stop, val) in intervals {
        by_chrom
            .entry(chrom)
            .or_default()
            .push(Interval { start, stop, val });
    }
    by_chrom
        .into_iter()
        .map(|(c, ivs)| (c, Lapper::new(ivs)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn metric(name: &str, chrom: &str, start: u64, end: u64) -> BaitMetric {
        BaitMetric::from_position(name.to_string(), chrom, start, end)
    }

    #[test]
    fn test_assign_targets_sets_name_and_centering() {
        let mut metrics = vec![metric("b1", "chr1", 150, 270)];
        assign_targets(&mut metrics, &[Target::new("chr1", 100, 300, "target1")]);
        assert_eq!(metrics[0].target_name.as_deref(), Some("target1"));
        assert_eq!(metrics[0].target_interval.as_deref(), Some("chr1:101-300"));
        assert!((metrics[0].target_centering.unwrap() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_assign_targets_different_chrom_leaves_fields_empty() {
        let mut metrics = vec![metric("b", "chr2", 0, 100)];
        assign_targets(&mut metrics, &[Target::new("chr1", 0, 100, "t")]);
        assert!(metrics[0].target_name.is_none());
        assert!(metrics[0].target_centering.is_none());
    }

    #[test]
    fn test_assign_targets_multiple_targets_uses_best_centering() {
        let mut metrics = vec![metric("b", "chr1", 100, 200)];
        let targets = [
            Target::new("chr1", 80, 220, "big"),
            Target::new("chr1", 110, 130, "small"),
        ];
        assign_targets(&mut metrics, &targets);
        let mut names: Vec<&str> = metrics[0]
            .target_name
            .as_deref()
            .unwrap()
            .split(',')
            .collect();
        names.sort_unstable();
        assert_eq!(names, ["big", "small"]);
        assert_eq!(metrics[0].target_centering, Some(1.0));
    }

    #[test]
    fn test_assign_targets_clears_previous_assignment() {
        let mut metrics = vec![metric("b", "chr1", 100, 200)];
        assign_targets(&mut metrics, &[Target::new("chr1", 100, 200, "old")]);
        assign_targets(&mut metrics, &[Target::new("chr1", 500, 600, "new")]);
        assert!(metrics[0].target_name.is_none());
        assert!(metrics[0].target_interval.is_none());
        assert!(metrics[0].target_centering.is_none());
    }

    #[test]
    fn test_assign_targets_uses_top_hit_for_unlocated_bait() {
        let mut m = metric("b", "unknown", 0, 100);
        m.blast_top_hit_interval = Some("chr1:101-200".to_string());
        let mut metrics = vec![m];
        assign_targets(&mut metrics, &[Target::new("chr1", 100, 200, "t1")]);
        assert_eq!(metrics[0].target_name.as_deref(), Some("t1"));
        assert_eq!(metrics[0].interval, "unknown:1-100");
    }

    #[test]
    fn test_group_by_target_no_overlap_has_zero_baits() {
        let metrics = [metric("b", "chr1", 500, 600)];
        let groups = group_by_target(&metrics, &[Target::new("chr1", 0, 100, "lonely")], 0);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].num_baits, 0);
    }

    #[test]
    fn test_group_by_target_counts_overlapping_bait() {
        let mut m = metric("b", "chr1", 50, 150);
        m.gc_content = Some(0.50);
        let groups = group_by_target(&[m], &[Target::new("chr1", 100, 200, "t1")], 0);
        assert_eq!(groups[0].num_baits, 1);
        assert_eq!(groups[0].gc_content_max_of_baits, Some(0.50));
        assert_eq!(groups[0].target_interval, "chr1:101-200");
    }

    #[test]
    fn test_group_by_target_padding_extends_window() {
        let metrics = [metric("b", "chr1", 0, 50)];
        let targets = [Target::new("chr1", 100, 200, "t1")];
        assert_eq!(group_by_target(&metrics, &targets, 0)[0].num_baits, 0);
        assert_eq!(group_by_target(&metrics, &targets, 60)[0].num_baits, 1);
    }

    #[test]
    fn test_group_by_target_multiple_targets() {
        let metrics = [metric("b1", "chr1", 10, 50), metric("b2", "chr1", 110, 150)];
        let targets = [
            Target::new("chr1", 0, 100, "t1"),
            Target::new("chr1", 100, 200, "t2"),
        ];
        let groups = group_by_target(&metrics, &targets, 0);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].num_baits, 1);
        assert_eq!(groups[1].num_baits, 1);
    }

    #[test]
    fn test_group_by_target_uses_proxy_for_unlocated_bait() {
        let mut m = metric("b", "unknown", 0, 100);
        m.blast_proxy_bait = Some(Bait::new("chr1", 100, 200, "b"));
        let groups = group_by_target(&[m], &[Target::new("chr1", 120, 180, "t1")], 0);
        assert_eq!(groups[0].num_baits, 1);
    }
}
