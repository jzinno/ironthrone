# IronThrone Genotyping Spec (Two-Tier, UMI-First)

## Goal
Build a robust genotyper for collapsed IronThrone data that:

1. Calls or discards each UMI based on evidence quality.
2. Calls each cell genotype from UMI-level calls (including heterozygous calls like `TGC/TTC`).
3. Uses population-wide signal to separate real alleles from noise/artifacts.

This document is intentionally not tied to legacy IronThrone output formatting.

## Scope And Inputs
- Primary input: `<prefix>.collapsed.tsv` with columns:
  - `barcode`, `umi`, `target`, `count`
- Assumption: one genomic locus per run (single assay target region), potentially multiple observed alleles (`target` strings).
- Optional future inputs:
  - Per-read/per-base qualities (not currently in collapsed TSV)
  - Control/background samples for error calibration

## Design Principles
- UMI is the atomic molecule-level unit for genotype evidence.
- Genotype calls should be probabilistic and quality-scored, not threshold-only.
- Ambiguous molecules/cells should remain `NA` instead of forced calls.
- Heterozygous calls are first-class (`A/B`).
- All thresholds must be configurable and reported in outputs.

## Prior Art And Rationale
- UMI error correction should be network-aware, not naive exact-match only ([UMI-tools](https://pmc.ncbi.nlm.nih.gov/articles/PMC5340976/), [methods doc](https://umi-tools.readthedocs.io/en/latest/the_methods.html)).
- Consensus at molecule level should model sequencing/PCR error and support read/base-level filtering ([fgbio CallMolecularConsensusReads](https://fulcrumgenomics.github.io/fgbio/tools/latest/CallMolecularConsensusReads.html), [FilterConsensusReads](https://fulcrumgenomics.github.io/fgbio/tools/develop/FilterConsensusReads.html)).
- UMI-aware variant evidence benefits from explicit background-error modeling (Binomial/Beta-binomial family) ([smCounter2](https://academic.oup.com/bioinformatics/article/35/8/1299/5091498)).
- Single-cell genotype models should explicitly consider dropout/coverage asymmetry rather than assuming bulk-like behavior ([Monovar](https://pmc.ncbi.nlm.nih.gov/articles/PMC4887298/)).
- Standard genotype calling is likelihood/posterior based and should emit confidence (GQ-like) ([GATK genotype likelihood overview](https://gatk.broadinstitute.org/hc/en-us/articles/360035890511-Assigning-per-sample-genotypes-HaplotypeCaller), [cellsnp-lite genotyping model summary](https://cellsnp-lite.readthedocs.io/en/latest/main/manual.html)).

## Two-Tier System

### Tier 1: UMI Allele Consensus (Call Or Discard UMIs)
For each `(barcode, umi)`:

1. Aggregate allele counts:
   - `c_a` for each allele `a` (from `target`)
   - `n = sum_a c_a`
2. Apply minimum evidence gate:
   - If `n < min_umi_reads`: `UMI_NO_CALL`.
3. Compute per-UMI allele confidence:
   - Baseline model: multinomial with estimated background error rates.
   - Practical approximation for MVP: major-allele fraction + minimum margin over runner-up.
4. UMI classification:
   - `UMI_CALL(allele=a)` if posterior/confidence passes threshold.
   - `UMI_AMBIG` otherwise.

Recommended default gates (to tune):
- `min_umi_reads = 2`
- `min_major_frac = 0.8`
- `min_major_minus_second = 2 reads` or posterior equivalent

Notes:
- With current collapsed input, confidence is from count composition only (no base qualities).
- If future parse preserves base qualities/read-level tags, upgrade Tier 1 to full read-level consensus likelihood.

### Tier 2: Cell Genotype Calling From UMI Calls
For each `barcode`:

1. Use only callable UMIs from Tier 1 (`UMI_CALL`), track discarded/ambiguous UMIs.
2. Candidate allele set:
   - Derived from population-level confident UMIs (see next section), optionally plus user-specified expected alleles.
3. Build genotype candidates:
   - Homozygous: `A/A`
   - Heterozygous: `A/B` for `A != B`
4. Compute genotype likelihoods from UMI allele counts:
   - Core model: Dirichlet-multinomial or multinomial with error matrix.
   - Heterozygous imbalance model: allow non-50:50 via Beta prior.
   - Dropout-aware heterozygous likelihood:
     - mixture of balanced-het and single-allele dropout components.
5. Posterior + call:
   - `GT = argmax P(G|D)`
   - emit confidence (`GQ`-like phred score from posterior gap)
   - call `NA` when confidence below threshold or coverage insufficient.

Recommended default gates (to tune):
- `min_cell_callable_umis = 2` (or 3 for strict mode)
- `min_genotype_posterior = 0.9` (strict: 0.95)
- `min_gq = 20`

## Population-Level Allele Discovery And Error Calibration
Use all cells jointly before final per-cell genotype:

1. Seed alleles from high-confidence UMIs only.
2. Keep alleles satisfying both:
   - `global_umi_support >= min_global_umis`
   - `cells_with_support >= min_cells`
3. Estimate background miscall rates from:
   - low-confidence/non-major observations at high-confidence UMIs
   - optionally by substitution class if data supports it
4. Recompute UMI and cell posteriors using calibrated error parameters.

Why:
- Reduces spurious low-support alleles.
- Stabilizes heterozygous calls by separating true minor alleles from noise.

## Handling Ambiguity And Edge Cases
- No confident UMIs for a cell: `GT=NA` with reason `NO_CALLABLE_UMIS`.
- Multiple near-equal genotype posteriors: `GT=NA` with reason `LOW_POSTERIOR_SEPARATION`.
- Strong non-modeled allele mass: `GT=NA` with reason `HIGH_OTHER_ALLELE_FRACTION`.
- Keep full diagnostics (never silently drop evidence).

## Output Specification

### 1) UMI-level calls
`<prefix>.genotype.umi_calls.tsv`

Columns:
- `barcode`, `umi`
- `total_reads`
- `allele_counts_json` (or fixed columns for known alleles)
- `umi_call` (`ALLELE`, `UMI_AMBIG`, `UMI_NO_CALL`)
- `called_allele`
- `umi_posterior`
- `umi_q`
- `drop_reason`

### 2) Cell-level calls
`<prefix>.genotype.cell_calls.tsv`

Columns:
- `barcode`
- `callable_umi_count`, `ambig_umi_count`, `nocall_umi_count`
- `allele_umi_counts_json`
- `gt` (e.g. `TGC/TGC`, `TGC/TTC`, `TTC/TTC`, `NA`)
- `gq`
- `gt_posterior`
- `second_best_gt`
- `second_best_posterior`
- `call_reason`

### 3) Run summary
`<prefix>.genotype.summary.tsv`

Includes:
- total barcodes, total UMIs
- UMI call-rate and discard breakdown
- allele discovery table
- genotype distribution
- threshold/config values

## CLI Sketch
Add a new subcommand:

`ironthrone genotype --input <collapsed.tsv> --output-prefix <prefix> [options]`

Core options:
- `--min-umi-reads`
- `--min-major-frac`
- `--min-cell-callable-umis`
- `--min-genotype-posterior`
- `--min-gq`
- `--expected-alleles TGC,TTC` (optional override/assist)
- `--min-global-umis`
- `--min-cells`

## Implementation Plan

### Phase 1 (MVP, fast)
1. Implement Tier 1 deterministic UMI calling from counts.
2. Implement Tier 2 genotype likelihood using multinomial + simple error matrix.
3. Emit UMI/cell/summary TSVs and diagnostic plots.
4. Add tests with synthetic truth tables:
   - clear hom-ref, clear hom-alt, clear het, low-depth, high-noise, conflicting UMIs.

### Phase 2 (Probabilistic upgrade)
1. Add population-level allele discovery and iterative calibration.
2. Add dropout-aware heterozygous mixture likelihood.
3. Add posterior-based `GQ` calibration and stricter `NA` semantics.

### Phase 3 (Data-model upgrade)
1. Optionally preserve richer evidence during parse/collapse:
   - per-UMI read-depth distribution
   - optional quality summaries
2. Replace heuristic Tier 1 with read-level consensus likelihood where available.

## Validation Plan
- Synthetic simulation grid:
  - varying UMI depth, allele balance, error rate, dropout, rare-artifact burden
- Backtest on smoke dataset and larger internal datasets
- Metrics:
  - UMI precision/recall (where truth exists)
  - cell genotype concordance vs orthogonal truth
  - NA rate vs error rate tradeoff
  - heterozygous sensitivity/specificity

## Non-Goals (For Now)
- Joint multi-locus phasing.
- CNV-aware genotype priors.
- Somatic subclone phylogeny inference.
