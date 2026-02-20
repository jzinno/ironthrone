# UMI Collapsing Implementation Options

## Scope
This document proposes concrete implementation strategies for UMI collapsing in the Rust tool, aligned with `docs/spec/umi-collapsing-semantics.md`.

It focuses on:
- algorithm choices,
- practical tradeoffs,
- recommended rollout strategy,
- and what to expose as user-facing configuration.

## Shared Preconditions
All options below assume:
- collapsing is performed independently per `cell_barcode` group,
- each observed UMI has per-allele evidence counts,
- downstream calls are computed from collapsed molecular units.

## Option 1: Graph Connected Components (Distance Threshold)
### Idea
- Build a graph where each node is a UMI.
- Add an edge when distance(UMI_i, UMI_j) <= threshold.
- Collapse each connected component into one molecule unit.

### Pros
- Simple and deterministic.
- Easy to explain and test.
- Mirrors intuitive "all similar UMIs are one family" behavior.

### Cons
- Can over-collapse via chaining (A~B, B~C, but A far from C).
- Sensitive to threshold choice.
- Pairwise comparison is expensive for large UMI sets.

### Complexity
- Naive: O(n^2 * L) per group (`n` UMIs, length `L`).
- Can improve with neighborhood indexing for Hamming distance.

### Best fit
- v1 implementation when groups are moderate size and interpretability is priority.

## Option 2: Directional / Abundance-Aware Collapse
### Idea
- Treat high-count UMIs as candidate parents.
- Collapse lower-count UMIs into a parent only if:
1. distance <= threshold, and
2. abundance relationship supports error model (e.g., child count << parent count).

### Pros
- Reduces over-collapse of distinct true molecules.
- Better matches PCR/sequencing error assumptions.
- More robust in high-depth or high-complexity groups.

### Cons
- Additional parameters (abundance ratio, min parent support).
- Slightly harder to reason about than plain components.

### Complexity
- Similar base complexity to graph approaches, plus ordering by abundance.

### Best fit
- v2 default once baseline behavior is validated.

## Option 3: Probabilistic Assignment (Likelihood/Bayesian)
### Idea
- Model each observed UMI as generated from latent true UMIs with an error process.
- Infer posterior assignment of reads/UMIs to latent molecules.

### Pros
- Most principled.
- Can integrate base quality/error rates directly.
- Potentially best accuracy in noisy data.

### Cons
- High implementation complexity.
- More difficult tuning and explainability.
- Higher runtime and validation burden.

### Best fit
- Research/advanced mode, not initial production default.

## Distance Metric Choices
### Hamming distance
- Recommended default for fixed-length UMIs.
- Fast and interpretable.
- Rejects indels by design.

### Levenshtein distance
- Handles indels.
- Slower and may merge artifacts in fixed-length chemistries.
- Should be opt-in when chemistry/quality warrants it.

## Recommended Parameter Surface
- `--umi-collapse` (off|connected|directional)
- `--umi-distance-metric` (hamming|levenshtein)
- `--umi-max-distance` (integer)
- `--umi-min-reads` (minimum WT+MUT reads per collapsed molecule)
- `--umi-molecule-call-threshold` (fraction for WT/MUT molecule call)
- `--umi-cell-call-policy` (strict|allow-mixed|na)
- directional-only:
- `--umi-parent-min-reads`
- `--umi-child-parent-ratio-max`

## Output / Diagnostics Additions
Recommended supplemental outputs:
- per-cell-barcode `umi_before`, `umi_after`, `num_merges`
- component size histogram
- counts of molecule calls (`WT`, `MUT`, `AMB`)
- counts of final cell calls (`WT`, `MUT`, `NA`)
- optional provenance table:
- `(cell_barcode, representative_umi, member_umi, target, member_count)`

## Recommendation
### Phase A (ship first)
- Implement Option 1 (connected components) with Hamming distance.
- Keep collapse behind a flag (`--umi-collapse connected`).
- Emit diagnostics to evaluate over-collapse risk.

### Phase B (promote default)
- Add Option 2 (directional/abundance-aware).
- Run side-by-side on benchmark datasets.
- Promote directional to default if it improves stability without loss of sensitivity.

### Phase C (optional advanced)
- Prototype Option 3 only if Phase B still shows systematic failure modes.

## Validation Plan
- Unit tests:
- distance and component formation
- deterministic representative selection
- conservation of evidence counts after merge
- Integration tests:
- synthetic cases (clear merge, no merge, chain-overcollapse trap)
- real-sample smoke tests with fixed expected call summaries
- Regression metrics:
- percentage of cells changing call pre/post-collapse
- NA-rate shifts
- merge-rate distribution by depth

## Decision Criteria for Default Strategy
Choose the default that:
- preserves expected biological concordance,
- minimizes unstable call flips across technical replicates,
- keeps NA inflation controlled,
- and remains fast enough for production-scale runs.
