[![Docker Build](https://github.com/jzinno/ironthrone/actions/workflows/docker-build.yml/badge.svg)](https://github.com/jzinno/ironthrone/actions/workflows/docker-build.yml)
# IronThrone

IronThrone is a single-cell GoT-style pipeline for:
- parsing paired FASTQs into molecule-level counts,
- collapsing likely error-derived UMIs,
- and running experimental cell genotyping from collapsed UMIs.

## Requirements
- [Rust](https://rust-lang.org/tools/install/) for the `ironthrone` CLI
- [`uv`](https://docs.astral.sh/uv/getting-started/installation/) for the Python genotyper

## Install
Install the CLI from this repo:

```bash
cargo install --path rust
```

Then:

```bash
ironthrone --help
```

## Assumptions
Current parser expects:
- `R1` layout: `[cell_barcode][UMI]`
- `R2` layout: `[primer][constant_region][target]`
- one barcode whitelist file
- primer must match exactly at start of `R2`
- constant region is configured by length (`--constant`)

## CLI overview
Subcommands:
- `run`: parse + collapse in one command
- `parse`: FASTQ -> `<prefix>.parsed.tsv`
- `collapse`: parsed TSV -> `<prefix>.collapsed.tsv`

Common run:

```bash
ironthrone run \
  --r1 test/test.R1.fastq.gz \
  --r2 test/test.R2.fastq.gz \
  --whitelist barcodes/example-subset-10Xv3-barcodes.txt \
  --primer CGCCCCATCTTCATCATCACTGAGTACA \
  --constant 11 \
  --umi-max-distance 1 \
  --report-unmatched \
  --report-collapse
```

Output prefix:
- set explicitly with `-o/--output-prefix`
- otherwise derived from the input filename (for example `test.R1.fastq.gz` -> `test`)

## Output format
Parsed and collapsed files are plain TSV (not compressed):
- `<prefix>.parsed.tsv`
- `<prefix>.collapsed.tsv`

Schema:
- `barcode`
- `umi`
- `target`
- `count`

## UMI collapsing behavior
- Collapse happens within each cell barcode.
- Canonical UMIs (`A/C/G/T`) are grouped by Hamming distance.
- UMIs containing ambiguous bases (for example `N`) are attached to a unique best canonical component when possible.
- If ambiguous assignment is tied across components, the UMI is kept separate.

## Experimental genotyper
Run:

```bash
uv run modules/python/genotype.py \
  --input test.collapsed.tsv \
  --output-prefix test
```

It uses a two-tier approach:
1. Discover candidate alleles and call/discard each UMI.
2. Call diploid cell genotypes (`A/A`, `A/B`, or `NA`) from callable UMI allele counts.

Outputs:
- `<prefix>.genotype.umi_calls.tsv`
- `<prefix>.genotype.cell_calls.tsv`
- `<prefix>.genotype.summary.tsv`

## Nextflow

A simple Nextflow pipeline is included for parse/collapse and genotyping under `workflows/`.

This runs `FastP` for adapter trimming, `IronThrone` for parse/collapse, and `Genotype` for genotyping.

```bash
nextflow run workflows/ironthrone.nf
```

The pipeline is configured in `nextflow.config`.

### Test profile

To dry run the pipeline, use the `test` profile:

```bash
nextflow run workflows/ironthrone.nf -profile test
```
