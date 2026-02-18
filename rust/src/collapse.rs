use std::collections::HashMap;

use crate::types::{BarcodeCounts, CollapseStats, CountKey, CountTable};

fn is_canonical_umi(umi: &[u8]) -> bool {
    umi.iter().all(|b| matches!(*b, b'A' | b'C' | b'G' | b'T'))
}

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

fn hamming_ambiguous_to_canonical(
    ambiguous: &[u8],
    canonical: &[u8],
    max_distance: usize,
) -> Option<usize> {
    if ambiguous.len() != canonical.len() {
        return None;
    }
    let mut dist = 0usize;
    for (a, c) in ambiguous.iter().zip(canonical.iter()) {
        match *a {
            b'A' | b'C' | b'G' | b'T' => {
                if a != c {
                    dist += 1;
                    if dist > max_distance {
                        return None;
                    }
                }
            }
            _ => {
                // N/ambiguous bases are treated as wildcards for assignment.
            }
        }
    }
    Some(dist)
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
        let canonical_flags: Vec<bool> = umi_ids.iter().map(|u| is_canonical_umi(u)).collect();

        stats.umis_before += umi_ids.len() as u64;
        if umi_ids.is_empty() {
            continue;
        }

        let total_reads: Vec<u64> = umi_ids
            .iter()
            .map(|umi| umi_map.get(umi).expect("UMI key must exist").values().sum())
            .collect();

        let mut seen = vec![false; umi_ids.len()];
        let mut components: Vec<Vec<usize>> = Vec::new();

        // First, build connected components only among canonical UMIs.
        for i in 0..umi_ids.len() {
            if seen[i] || !canonical_flags[i] {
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
                    if seen[j] || !canonical_flags[j] {
                        continue;
                    }
                    if hamming_within(&umi_ids[idx], &umi_ids[j], max_distance) {
                        stack.push(j);
                    }
                }
            }
            components.push(component);
        }

        // Then, try to attach ambiguous UMIs to a unique best canonical component.
        for i in 0..umi_ids.len() {
            if seen[i] || canonical_flags[i] {
                continue;
            }
            let mut best_dist = usize::MAX;
            let mut best_component: Option<usize> = None;
            let mut tied = false;

            for (component_idx, component) in components.iter().enumerate() {
                let mut component_min: Option<usize> = None;
                for &idx in component {
                    if !canonical_flags[idx] {
                        continue;
                    }
                    if let Some(d) =
                        hamming_ambiguous_to_canonical(&umi_ids[i], &umi_ids[idx], max_distance)
                    {
                        component_min = Some(component_min.map_or(d, |m| m.min(d)));
                    }
                }

                if let Some(d) = component_min {
                    if d < best_dist {
                        best_dist = d;
                        best_component = Some(component_idx);
                        tied = false;
                    } else if d == best_dist {
                        tied = true;
                    }
                }
            }

            seen[i] = true;
            if let Some(component_idx) = best_component {
                if !tied {
                    components[component_idx].push(i);
                } else {
                    components.push(vec![i]);
                }
            } else {
                components.push(vec![i]);
            }
        }

        for component in components {
            stats.umis_after += 1;
            if component.len() > 1 {
                stats.components_collapsed += 1;
            }

            // Prefer canonical representative when available.
            let mut representative_candidates: Vec<usize> = component
                .iter()
                .copied()
                .filter(|idx| canonical_flags[*idx])
                .collect();
            if representative_candidates.is_empty() {
                representative_candidates = component.clone();
            }

            let mut representative = representative_candidates[0];
            for &idx in &representative_candidates[1..] {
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

    #[test]
    fn collapse_merges_n_umis_into_canonical_when_unique() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 2),
            (b"BC1", b"AAAT", b"WT", 3),
            (b"BC1", b"AAAN", b"WT", 20),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 1);

        assert_eq!(stats.umis_before, 3);
        assert_eq!(stats.umis_after, 1);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"WT"), 25);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAN", b"WT"), 0);
    }

    #[test]
    fn collapse_keeps_ambiguous_singleton_when_assignment_is_tied() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 2),
            (b"BC1", b"CCCC", b"WT", 3),
            (b"BC1", b"NNNN", b"WT", 5),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 0);

        assert_eq!(stats.umis_before, 3);
        assert_eq!(stats.umis_after, 3);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAA", b"WT"), 2);
        assert_eq!(count_for(&collapsed, b"BC1", b"CCCC", b"WT"), 3);
        assert_eq!(count_for(&collapsed, b"BC1", b"NNNN", b"WT"), 5);
    }
}
