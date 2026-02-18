# Genotyping (`modules/python/genotype.py`)

`modules/python/genotype.py` is a two-tier caller:
1. Call each `(barcode, umi)` to a single allele (or ambiguous/no-call).
2. Use callable UMIs per barcode to infer a diploid genotype.

It is designed for collapsed molecule-level input (`barcode, umi, target, count`) and produces three TSV outputs.

## Prerequisites

- Python `>=3.12`
- Python packages:
  - `pandas>=2.2.0`
  - `numpy>=2.0.0`
  - `scipy>=1.13.0`

Input file requirements:
- Tab-delimited TSV (optionally `.gz`), with columns:
  - `barcode`
  - `umi`
  - `target` (allele sequence or allele ID)
  - `count` (read count)
- Rows with non-numeric `count` are coerced to `0` and dropped (same as `count <= 0` rows).
- `barcode`, `umi`, and `target` are uppercased before processing.

## Invocation

Recommended direct run:

```bash
uv run modules/python/genotype.py \
  --input sample.collapsed.tsv \
  --output-prefix sample
```

If dependencies are already installed in your Python environment:

```bash
python modules/python/genotype.py \
  --input sample.collapsed.tsv \
  --output-prefix sample
```

In the pipeline (`modules/python/main.nf`), it is invoked as:

```bash
uv run modules/python/genotype.py --input <collapsed> --output-prefix <collapsed.simpleName>
```

## Output files

Given `--output-prefix <prefix>`, the script writes:

1. `<prefix>.genotype.umi_calls.tsv`
2. `<prefix>.genotype.cell_calls.tsv`
3. `<prefix>.genotype.summary.tsv`

If `--output-prefix` is omitted, prefix is derived from input basename by stripping common suffixes in this order:
- `.gz`, `.tsv`, `.txt`
- `.parsed`, `.collapsed`, `.called`, `.calls`

Example: `myrun.collapsed.tsv.gz` -> prefix `myrun`.

If the filtered input is empty (after dropping `count <= 0`), all three output files are still written with headers (summary contains `input` key only).

## Two-tier algorithm overview

### Stage 0: Candidate allele discovery (global)

Candidate alleles are discovered before any UMI or cell call.

For each UMI, a strict provisional major-allele vote is counted only if:
- total reads >= `--discovery-min-umi-reads`
- major fraction >= `--discovery-min-major-frac`
- major margin (top - second) >= `--discovery-min-major-margin`

Per allele, discovery requires:
- provisional UMI support >= `--min-global-umis`
- provisional cell support >= `--min-global-cells`
- provisional UMI fraction >= `--min-global-umi-fraction`
  - this fraction filter is skipped only when total provisional support is zero

Then:
- any `--expected-alleles` are force-included
- if nothing is discovered, fallback keeps top 1-2 alleles by global read support
- list is ranked and optionally capped by `--max-candidate-alleles`
  - expected alleles are retained first during capping

### Tier 1: UMI calling

For each `(barcode, umi)`:
- Build counts for candidate alleles (`modeled_reads`) and pooled non-candidate reads (`other_reads`).
- Evaluate one hypothesis per candidate allele, plus an `OTHER` observation category in the likelihood.
- Convert log-likelihoods to posterior probabilities via softmax.
- Best posterior is reported as `umi_posterior`; `umi_q = -10*log10(1 - posterior)` (capped at 200).

UMI state output:
- `ALLELE`: passed all filters and has `called_allele`
- `UMI_AMBIG`: modeled but failed one post-model quality gate
- `UMI_NO_CALL`: failed an early gate (or no candidates)

### Tier 2: Cell diploid genotyping

Per barcode:
- Only UMIs with `umi_call = ALLELE` contribute evidence.
- Build genotype hypotheses from candidate alleles:
  - homozygous (`A/A`)
  - heterozygous pairwise (`A/B`)
- Compute posterior over hypotheses from callable UMI allele counts.
- Best posterior -> `gt_posterior`; genotype quality -> `gq`.

Cell call:
- `gt=<allele/allele>` and `call_reason=PASS` if posterior and GQ pass thresholds
- otherwise `gt=NA` with a failure reason

## Key parameters and defaults

### Core I/O

| Parameter | Default | Notes |
|---|---:|---|
| `--input` | required | Collapsed TSV with `barcode,umi,target,count`. |
| `--output-prefix` | derived from input basename | Controls output filenames. |
| `--expected-alleles` | none | Comma-separated; force-included in candidate list. |

### Tier 1 (UMI) filters/model

| Parameter | Default |
|---|---:|
| `--min-umi-reads` | `1` |
| `--min-major-frac` | `0.8` |
| `--min-major-margin` | `0` |
| `--min-umi-posterior` | `0.9` |
| `--max-umi-other-frac` | `0.2` |
| `--other-dominance-threshold` | `0.8` |
| `--umi-error-rate` | `0.02` |

### Candidate discovery

| Parameter | Default |
|---|---:|
| `--discovery-min-umi-reads` | `4` |
| `--discovery-min-major-frac` | `0.95` |
| `--discovery-min-major-margin` | `3` |
| `--min-global-umis` | `3` |
| `--min-global-cells` | `2` |
| `--min-global-umi-fraction` | `0.002` |
| `--max-candidate-alleles` | `3` |

### Tier 2 (cell genotype)

| Parameter | Default |
|---|---:|
| `--min-cell-callable-umis` | `2` |
| `--min-genotype-posterior` | `0.6` |
| `--min-gq` | `3.0` |
| `--cell-error-rate` | `0.05` |

## Interpreting UMI calls and drop reasons

### `umi_call` values

- `ALLELE`: accepted call; `called_allele` populated.
- `UMI_AMBIG`: candidate-modeled but failed at least one post-model check.
- `UMI_NO_CALL`: rejected before model acceptance checks.

### `drop_reason` values (UMI-level)

Pre-model gates (returned as `UMI_NO_CALL`):
- `LOW_TOTAL_READS`: `total_reads < min_umi_reads`
- `LOW_MODELED_READS`: reads within candidate alleles are too low
- `OTHER_DOMINANT`: non-candidate reads dominate (`other_frac >= other_dominance_threshold`)
- `NO_CANDIDATE_ALLELES`: no discovered/forced candidate alleles

Post-model checks (returned as `UMI_AMBIG`):
- `LOW_POSTERIOR`: best UMI posterior below threshold
- `LOW_MAJOR_FRAC`: major fraction among candidate reads below threshold
- `LOW_MAJOR_MARGIN`: top-minus-second candidate count below threshold
- `HIGH_OTHER_FRAC`: `other_frac` above `max_umi_other_frac`
- `MODEL_MAJOR_DISAGREE`: model-best allele differs from empirical top candidate allele

Pass case:
- `PASS`: accepted `ALLELE` call

Important: when multiple post-model checks fail, only the first failing reason is recorded (in this fixed order: posterior, major fraction, major margin, other fraction, model-major agreement).

## Interpreting cell calls and reasons

### `gt` field

- `A/A` or `A/B`: passing genotype call.
- `NA`: no passing genotype.

### `call_reason` values (cell-level)

- `PASS`: genotype accepted.
- `LOW_CALLABLE_UMIS`: not enough `ALLELE` UMIs for the barcode.
- `LOW_POSTERIOR`: best genotype posterior below threshold.
- `LOW_GQ`: posterior passed but GQ did not.
- `NO_CANDIDATE_ALLELES`: no candidate allele set available.

If both posterior and GQ would fail, `LOW_POSTERIOR` takes precedence.

## Output schema highlights

### `<prefix>.genotype.umi_calls.tsv`

One row per `(barcode, umi)`. Key columns:
- read accounting: `total_reads`, `modeled_reads`, `other_reads`, `other_frac`
- dominance metrics: `top_allele`, `top_count`, `second_allele`, `second_count`, `major_frac`, `major_margin`
- call fields: `umi_call`, `called_allele`, `umi_posterior`, `umi_q`, `drop_reason`
- provenance/debug: `candidate_alleles`, `all_allele_counts`, `modeled_allele_counts`, `unexpected_alleles_present`

### `<prefix>.genotype.cell_calls.tsv`

One row per barcode. Key columns:
- UMI counts: `total_umi_count`, `callable_umi_count`, `ambig_umi_count`, `nocall_umi_count`
- evidence: `allele_umi_counts`
- genotype: `gt`, `gq`, `gt_posterior`, `second_best_gt`, `second_best_posterior`, `call_reason`

### `<prefix>.genotype.summary.tsv`

Two columns: `key`, `value`. Contains:
- input + selected candidate alleles
- parameter values used for run
- counts by UMI call class and drop reason
- counts by cell genotype and call reason
- per-allele discovery/support statistics

## Practical tuning guidance

Use these patterns when diagnostics in `summary.tsv` and call files show issues.

### Too few candidate alleles / expected alleles missing

- Provide `--expected-alleles` (comma-separated) for known panel alleles.
- Relax discovery strictness:
  - lower `--discovery-min-major-frac`
  - lower `--discovery-min-major-margin`
  - lower `--min-global-umis` / `--min-global-cells`
- Increase `--max-candidate-alleles` when truly multi-allelic.

### Many `LOW_MODELED_READS`, `OTHER_DOMINANT`, or `HIGH_OTHER_FRAC`

- Candidate set may be too narrow:
  - increase `--max-candidate-alleles`
  - add `--expected-alleles`
  - relax discovery thresholds so real alleles enter the model
- If off-target/background is real and you want stricter behavior, lower `--max-umi-other-frac` or `--other-dominance-threshold`.

### Too many ambiguous/no UMI calls from weak evidence

- Increase stringency:
  - raise `--min-umi-reads`
  - raise `--min-major-frac`
  - raise `--min-major-margin`
  - raise `--min-umi-posterior`

### Many cells with `LOW_CALLABLE_UMIS`

- Relax upstream UMI filters (if sensitivity is the goal), or:
  - lower `--min-cell-callable-umis`
- Also check candidate discovery settings; too narrow candidate space reduces callable UMIs.

### Many cells with `LOW_POSTERIOR` or `LOW_GQ`

- For more sensitivity:
  - lower `--min-genotype-posterior`
  - lower `--min-gq`
- For more specificity (fewer but higher-confidence calls), increase those thresholds.
- `--cell-error-rate` shapes how strongly discordant UMI evidence is penalized; tune only with validation data.
