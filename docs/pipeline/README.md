# IronThrone Nextflow Pipeline

This document covers the current Nextflow pipeline implementation in this repository:

- Workflow entrypoint: `workflows/ironthrone.nf`
- Config: `nextflow.config`
- Modules: `modules/fastp`, `modules/ironthrone`, `modules/python`, `modules/multiqc`

## Current Status

The pipeline is under active development. As currently committed, `workflows/ironthrone.nf` supports both single-sample inputs and CSV-driven multi-sample runs.

MultiQC input aggregation is implemented, but the collected file list currently includes only `FastP` JSON outputs. Everything below describes the behavior of the current files and identifies known limitations explicitly.

## Workflow Structure

High-level flow:

1. `FastP` trims paired FASTQs.
2. `IronThrone` parses + UMI-collapses trimmed reads and emits R1 barcode/UMI counts.
3. `Genotype` calls UMI and cell genotypes from collapsed TSV.
4. `IronQC` creates sequencing saturation QC from `FastP` JSON + R1 barcode/UMI counts + collapsed mapped counts (including a barcode-rank panel in the HTML dashboard).
5. `MultiQC` builds a report from a collected file list (currently populated only with `FastP` JSON output).

Logical graph:

```mermaid
flowchart TD
  inputs["params.sample_sheet or params.input_r1 + params.input_r2"] --> fastp["FastP"]
  fastp --> trimmed["trimmed R1/R2"]
  trimmed --> ironthrone["IronThrone"]
  fastp --> fastp_json["FastP JSON"]
  ironthrone --> r1_counts["R1 UMI counts"]
  ironthrone --> collapsed["collapsed TSV"]
  fastp_json --> ironqc["IronQC"]
  r1_counts --> ironqc
  collapsed --> ironqc
  fastp_json --> collect["collect file list"]
  collect --> multiqc["MultiQC"]
  collapsed --> genotype["Genotype"]
```

## Module Reference

### `FastP` (`modules/fastp/main.nf`)

- Input: paired FASTQ files (`R1`, `R2`)
- Key behavior:
  - infers output prefix from `R1` filename
  - runs `fastp` with overrepresentation analysis, poly-X trimming, average quality threshold `20`
- Published to: `${params.out}/${meta.id}/fastp` (symlink mode)
- Outputs:
  - `*.R1.fastp.fastq.gz`, `*.R2.fastp.fastq.gz` (emitted as `trimmed`)
  - `*.json` (emitted as `json`)
  - `*.fastp.html`
  - `*.fastp.failed.fastq.gz`

### `IronThrone` (`modules/ironthrone/main.nf`)

- Input: trimmed FASTQ pair from `FastP`
- Runs:
  - `ironthrone run --r1 ... --r2 ... --whitelist ... --primer ... --primer-distance-mode ... --primer-max-distance ... --constant ... --barcode-max-distance ... --umi-max-distance ... --report-unmatched --report-collapse`
- Published to: `${params.out}/${meta.id}/ironthrone` (symlink mode)
- Outputs:
  - `<prefix>.parsed.tsv` (emitted as `parsed`)
  - `<prefix>.collapsed.tsv` (emitted as `collapsed`)
  - `<prefix>.r1_umi_counts.tsv` (emitted as `r1_umi_counts`)

### `Genotype` (`modules/python/main.nf`)

- Input: collapsed TSV from `IronThrone`
- Runs:
  - `uv run modules/python/genotype.py --input <collapsed> --output-prefix <prefix>`
- Published to: `${params.out}/${meta.id}/genotypes` (symlink mode)
- Outputs:
  - `<prefix>.genotype.umi_calls.tsv` (emitted as `umi_calls`)
  - `<prefix>.genotype.cell_calls.tsv` (emitted as `cell_calls`)
  - `<prefix>.genotype.summary.tsv` (emitted as `summary`)

### `IronQC` (`modules/python/main.nf`)

- Inputs:
  - `FastP` JSON report
  - `IronThrone` R1 barcode/UMI counts TSV
  - `IronThrone` collapsed TSV
- Runs:
  - `uv run modules/python/ironqc.py --umi-counts <r1_umi_counts> --collapsed <collapsed> --fastp-json <fastp_json> --output-prefix <prefix>`
- Published to: `${params.out}/${meta.id}/qc` (symlink mode)
- Outputs:
  - `<prefix>.qc.ironqc.png` (emitted as `ironqc_plot`)
  - `<prefix>.qc.ironqc.tsv` (emitted as `ironqc_table`)
  - `<prefix>.qc.ironqc.summary.tsv` (emitted as `ironqc_summary`)
  - `<prefix>.qc.ironqc.html` (emitted as `ironqc_dashboard`; includes saturation + barcode-rank panels)

### `MultiQC` (`modules/multiqc/main.nf`)

- Input: a text file containing one path per line
- Runs:
  - `uv run --with multiqc multiqc --config modules/multiqc/multiqc.yaml --file-list <file> --filename ironthrone.multiqc.html`
- Published to: `${params.out}/multiqc` (symlink mode)
- Output:
  - `ironthrone.multiqc.html`

## Parameters (`nextflow.config`)

Current `params` block:

| Parameter | Default | Used by | Notes |
|---|---|---|---|
| `sample_sheet` | `null` | workflow input selection | Optional CSV with columns `sample`, `r1`, `r2`, `barcodes`; takes precedence over single-sample params |
| `input_r1` | `${projectDir}/../test/test.R1.fastq.gz` | `FastP` | Paired-end R1 input |
| `input_r2` | `${projectDir}/../test/test.R2.fastq.gz` | `FastP` | Paired-end R2 input |
| `barcodes` | `${projectDir}/../barcodes/example-subset-10Xv3-barcodes.txt` | `IronThrone` | Whitelist passed as `--whitelist` |
| `primer` | `CGCCCCATCTTCATCATCACTGAGTACA` | `IronThrone` | Passed as `--primer` |
| `primer_distance_mode` | `hamming` | `IronThrone` | Passed as `--primer-distance-mode` (`hamming` or `levenshtein`) |
| `primer_max_distance` | `0` | `IronThrone` | Passed as `--primer-max-distance` |
| `constant_len` | `11` | `IronThrone` | Passed as `--constant` |
| `barcode_max_distance` | `1` | `IronThrone` | Passed as `--barcode-max-distance` |
| `umi_max_distance` | `1` | `IronThrone` | Passed as `--umi-max-distance` |
| `sample` | `test` | workflow input selection | Used as `meta.id` when running in single-sample mode |
| `out` | `output` | all modules | Root publish directory |

Notes:

- Genotyper tuning arguments (for `genotype.py`) are not currently exposed in `nextflow.config`.
- `report`, `timeline`, and `dag` outputs are enabled by default and written to launch directory:
  - `nextflow-report.html`
  - `timeline.html`
  - `flowchart.html`

## Profiles

### `standard`

Intended for SLURM + Singularity execution.

- Executor:
  - global queue size `196`
  - `process.executor = 'slurm'`
  - queue routing: `gpu` if accelerator requested, `bigmem` if memory > 100 GB, else `cpu`
- Container runtime:
  - Singularity enabled with auto-mounts
  - image: `docker://ghcr.io/jzinno/ironthrone:latest`
  - cache dir: `${HOME}/.singularity/singularity_images_nextflow`
  - bind options currently mount `${projectDir}/..`, enable `--writable-tmpfs`, and set a per-task `UV_CACHE_DIR` (with `--nv` when GPU is requested)
- Retry/cache behavior:
  - retries on selected exit codes, `maxRetries = 2`, `cache = 'lenient'`
- Label resources:
  - `small`: `cpus=1`, memory scales as `4.GB * task.attempt`
  - `trim`: `cpus=4`, memory scales as `2.GB * task.attempt`

### `test`

Intended for smoke/stub validation.

- local executor
- minimal resources (`cpus=1`, `memory=1 GB`, `time=1h`)
- Singularity disabled
- typically used with `-stub-run` for wiring checks (for example in CI)

### No Profile Specified

If you run without `-profile`, Nextflow uses default behavior plus values from the `params` block and reporting sections. In this mode, required tools must be available in your runtime environment.

## Outputs

With default `--out output`, module publish paths are:

```text
output/
  <sample>/
    fastp/
      *.R1.fastp.fastq.gz
      *.R2.fastp.fastq.gz
      *.json
      *.fastp.html
      *.fastp.failed.fastq.gz
    ironthrone/
      *.parsed.tsv
      *.collapsed.tsv
      *.r1_umi_counts.tsv
    genotypes/
      *.genotype.umi_calls.tsv
      *.genotype.cell_calls.tsv
      *.genotype.summary.tsv
    qc/
      *.qc.ironqc.png
      *.qc.ironqc.tsv
      *.qc.ironqc.summary.tsv
      *.qc.ironqc.html
  multiqc/
    ironthrone.multiqc.html
```

All module outputs are published as symlinks (`publishDir mode: symlink`).

## Running Locally

From repository root:

```bash
nextflow run workflows/ironthrone.nf \
  --input_r1 test/test.R1.fastq.gz \
  --input_r2 test/test.R2.fastq.gz \
  --barcodes barcodes/example-subset-10Xv3-barcodes.txt \
  --sample test \
  --out output
```

Local runtime requirements (no container profile):

- Nextflow `>=22.10.4`
- `fastp` in `PATH`
- `ironthrone` in `PATH`
- `uv` in `PATH` (used for Python genotyper and MultiQC)

## Stub and Smoke Usage

Nextflow stub smoke run:

```bash
nextflow run workflows/ironthrone.nf -profile test
```

What this does:

- Executes process `stub` blocks (creates placeholder files)
- Validates channel wiring and publish locations
- Does not validate biological correctness or tool behavior

Repository CLI smoke script (non-Nextflow):

```bash
bash smoke.sh
```

This calls `rust/target/release/ironthrone run ...` directly and is useful for quick parser/collapse checks after building the Rust binary.

## Current Limitations and WIP Notes

1. Genotyper thresholds/options are currently hardcoded to `genotype.py` defaults in the module invocation; they are not exposed as pipeline params yet.
2. MultiQC input collection is currently wired only from `FastP.out.json`; additional pipeline artifacts are not yet added to the file list.
