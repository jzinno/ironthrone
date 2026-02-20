# UMI Collapsing Semantics

## Purpose
Define the biological and computational semantics for UMI collapsing in IronThrone, independent of any legacy implementation details.

This document describes:
- what the data means,
- what "correct" collapsing behavior means,
- what decisions must be configurable,
- and what outputs a good solution should provide.

## Problem Statement
Amplicon sequencing produces multiple reads per underlying molecule. UMIs are intended to distinguish molecules, but sequencing/PCR errors can create observed UMIs that differ by one or a few bases from a true UMI.

If each observed UMI is treated as independent, molecule counts and downstream genotype calls can be biased.

Goal: infer molecule-level evidence by collapsing likely error-derived UMIs while preserving true biological molecules.

## Semantic Model
### Core entities
- `cell_barcode`: identifies a cell.
- `target`: identifies locus/assay context (for GoT-like assays, typically the assayed site or amplicon-specific target code).
- `umi`: molecular identifier observed in reads.
- `allele evidence`: read support for states such as `WT`, `MUT`, and optionally `AMB/OTHER`.

### Grouping scope
Collapsing must occur **within** each independent `cell_barcode` group:
- required: `cell_barcode`
- never across different cell barcodes
- target labels are evidence channels, not collapse boundaries

## Intended Behavior
### 1. Build per-UMI evidence
For each `(cell_barcode, target, umi)`, aggregate raw read-level evidence into counts per allele category.

### 2. Identify candidate UMI collisions
Within a `cell_barcode` group, identify UMIs sufficiently similar under a configured distance model.

Minimum requirement:
- support edit distance thresholding (`max_distance`)
- support fixed-length UMI-safe distance mode (e.g., Hamming) for speed/interpretability

### 3. Collapse only when justified
A good solution should collapse UMIs when similarity and abundance patterns are consistent with technical error, while avoiding over-collapse of true molecules.

Semantic intent:
- merge likely error-derived UMIs into a representative molecule record
- preserve clearly distinct high-confidence molecules

### 4. Recompute molecule-level allele evidence
After collapse, merged UMI groups become molecular units. Their allele evidence is the sum of member evidence, retaining per-target breakdown.

### 5. Make downstream calls from collapsed molecules
Any genotype/status call should be derived from collapsed molecular units, not raw observed UMIs.

## Calling Semantics (Recommended)
Two-level decision model:

1. **Molecule-level call**
For each collapsed UMI unit:
- call `WT` if WT fraction exceeds threshold
- call `MUT` if MUT fraction exceeds threshold
- otherwise `AMB`

2. **Cell-level call (per target)**
From molecule-level calls:
- `WT` if only WT molecules pass filters
- `MUT` if only MUT molecules pass filters
- `NA` (or `AMB`) if mixed or insufficient evidence

Exact thresholds and tie behavior must be explicit and configurable.

## Required Configurability
- UMI distance metric and threshold
- minimum supporting reads per molecule (post-collapse)
- allele-fraction threshold for molecule-level call
- minimum molecules required for cell-level call
- explicit tie/mixed-policy (`NA` vs `AMB`, etc.)

## Invariants
- Deterministic: same input + params => same output.
- Locality: collapse decisions are independent across `cell_barcode` groups.
- Conservation: total read evidence in a group is conserved by collapse (redistributed, not lost).
- Traceability: each collapsed unit can be mapped back to original UMIs.

## Observability and Auditability
A good solution should emit diagnostics that allow users to understand behavior:
- number of UMIs before/after collapse per group
- number of merges performed
- size distribution of collapsed components
- counts of cell-level calls (`WT`, `MUT`, `NA/AMB`)
- optional per-group provenance (representative UMI and members)

## Non-goals
- Inferring absolute molecular truth in all edge cases.
- Cross-cell error correction.
- Implicitly hardcoding assay-specific thresholds without user control.

## Acceptance Criteria
A solution is semantically acceptable if it:
- reduces obvious error-split UMIs in realistic data,
- preserves distinct molecules when distance/abundance do not support merging,
- produces stable and explainable genotype outcomes,
- and provides enough diagnostics for users to tune thresholds confidently.

## Worked Example (Conceptual)
Given one `cell_barcode` with two near-identical UMIs and one distant UMI:
- near-identical pair is merged,
- allele evidence is summed in the merged molecule,
- molecule calls are recomputed,
- final cell call is based on collapsed molecule calls.

This avoids overcounting technical UMI variants as independent molecules.
