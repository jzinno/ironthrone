use std::collections::HashMap;

use crate::types::{BarcodeCounts, CollapseStats, CountKey, CountTable};

fn hamming_within(a: &[u8], b: &[u8], max_distance: usize) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut dist = 0usize;
    for (x, y) in a.iter().zip(b.iter()) {
        if x != y {
            dist += 1;
            if dist > max_distance {
                return false;
            }
        }
    }
    true
}

pub fn collapse_counts(raw_counts: CountTable, max_distance: usize) -> (CountTable, CollapseStats) {
    let mut by_barcode: BarcodeCounts = HashMap::new();
    for (key, count) in raw_counts {
        let umi_map = by_barcode.entry(key.barcode).or_default();
        let target_map = umi_map.entry(key.umi).or_default();
        *target_map.entry(key.target).or_insert(0) += count;
    }

    let mut collapsed: CountTable = HashMap::with_capacity(2048);
    let mut stats = CollapseStats::default();

    for (barcode, umi_map) in by_barcode {
        stats.barcodes += 1;

        let mut umi_ids: Vec<Vec<u8>> = umi_map.keys().cloned().collect();
        umi_ids.sort();

        stats.umis_before += umi_ids.len() as u64;
        if umi_ids.is_empty() {
            continue;
        }

        let total_reads: Vec<u64> = umi_ids
            .iter()
            .map(|umi| umi_map.get(umi).expect("UMI key must exist").values().sum())
            .collect();

        let mut seen = vec![false; umi_ids.len()];
        for i in 0..umi_ids.len() {
            if seen[i] {
                continue;
            }

            let mut stack = vec![i];
            let mut component = Vec::new();
            while let Some(idx) = stack.pop() {
                if seen[idx] {
                    continue;
                }
                seen[idx] = true;
                component.push(idx);

                for j in 0..umi_ids.len() {
                    if seen[j] {
                        continue;
                    }
                    if hamming_within(&umi_ids[idx], &umi_ids[j], max_distance) {
                        stack.push(j);
                    }
                }
            }

            stats.umis_after += 1;
            if component.len() > 1 {
                stats.components_collapsed += 1;
            }

            let mut representative = component[0];
            for &idx in &component[1..] {
                if total_reads[idx] > total_reads[representative]
                    || (total_reads[idx] == total_reads[representative]
                        && umi_ids[idx] < umi_ids[representative])
                {
                    representative = idx;
                }
            }

            let rep_umi = umi_ids[representative].clone();
            let mut merged_targets: HashMap<Vec<u8>, u64> = HashMap::new();
            for &idx in &component {
                for (target, count) in umi_map
                    .get(&umi_ids[idx])
                    .expect("UMI key must exist during merge")
                {
                    *merged_targets.entry(target.clone()).or_insert(0) += *count;
                }
            }

            for (target, count) in merged_targets {
                let key = CountKey {
                    barcode: barcode.clone(),
                    umi: rep_umi.clone(),
                    target,
                };
                *collapsed.entry(key).or_insert(0) += count;
            }
        }
    }

    stats.merged_umis = stats.umis_before.saturating_sub(stats.umis_after);
    (collapsed, stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    type CountTuple<'a> = (&'a [u8], &'a [u8], &'a [u8], u64);

    fn make_counts(items: &[CountTuple<'_>]) -> CountTable {
        let mut out = HashMap::new();
        for (barcode, umi, target, count) in items {
            out.insert(
                CountKey {
                    barcode: (*barcode).to_vec(),
                    umi: (*umi).to_vec(),
                    target: (*target).to_vec(),
                },
                *count,
            );
        }
        out
    }

    fn count_for(counts: &CountTable, barcode: &[u8], umi: &[u8], target: &[u8]) -> u64 {
        counts
            .get(&CountKey {
                barcode: barcode.to_vec(),
                umi: umi.to_vec(),
                target: target.to_vec(),
            })
            .copied()
            .unwrap_or(0)
    }

    #[test]
    fn collapse_merges_near_umis_within_barcode() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 2),
            (b"BC1", b"AAAT", b"WT", 3),
            (b"BC1", b"CCCC", b"MUT", 1),
            (b"BC2", b"AAAA", b"WT", 2),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 1);

        assert_eq!(stats.barcodes, 2);
        assert_eq!(stats.umis_before, 4);
        assert_eq!(stats.umis_after, 3);
        assert_eq!(stats.merged_umis, 1);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"WT"), 5);
        assert_eq!(count_for(&collapsed, b"BC1", b"CCCC", b"MUT"), 1);
        assert_eq!(count_for(&collapsed, b"BC2", b"AAAA", b"WT"), 2);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAA", b"WT"), 0);
    }

    #[test]
    fn collapse_preserves_target_breakdown() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 8),
            (b"BC1", b"AAAA", b"MUT", 2),
            (b"BC1", b"AAAT", b"WT", 2),
            (b"BC1", b"AAAT", b"MUT", 16),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 1);

        assert_eq!(stats.umis_before, 2);
        assert_eq!(stats.umis_after, 1);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"WT"), 10);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"MUT"), 18);
    }
}
