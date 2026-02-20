# IronThrone Rust CLI

`ironthrone` parses paired GoT FASTQs into molecule counts, then optionally collapses likely error-derived UMIs.

- Binary crate: `rust/`
- Command: `ironthrone`

## Install and Build

### Prerequisites

- Rust toolchain (for `cargo`)

### Install as a command

```bash
cargo install --path rust
ironthrone --help
```

### Build locally (without install)

```bash
cargo build --release --manifest-path rust/Cargo.toml
./rust/target/release/ironthrone --help
```

### Run from source

```bash
cargo run --manifest-path rust/Cargo.toml -- --help
```

## Command Overview

`ironthrone` has three subcommands:

- `run`: parse + collapse in one invocation
- `parse`: FASTQ -> parsed count TSV
- `collapse`: parsed count TSV -> collapsed count TSV

All output files are uncompressed TSV.

## Read Layout and Parsing Semantics

Parser assumptions:

- `R1` layout: `[barcode][UMI]`
- `R2` layout: `[primer][constant region][target]`
- Barcode length is inferred from whitelist entry length.
- Primer matching at beginning of `R2` allows up to `--primer-max-distance` mismatches (default `0`, exact).
- Constant region is skipped by length only (`--constant`); sequence is not validated.
- Sequences are uppercased before matching/counting.

If `R1` and `R2` have different record counts, parsing fails immediately.

## Subcommands

### `run`

End-to-end parse + collapse.

```bash
ironthrone run \
  --r1 test/test.R1.fastq.gz \
  --r2 test/test.R2.fastq.gz \
  --whitelist barcodes/example-subset-10Xv3-barcodes.txt \
  --primer CGCCCCATCTTCATCATCACTGAGTACA \
  --primer-max-distance 0 \
  --constant 11 \
  --barcode-max-distance 1 \
  --emit-r1-umi-counts \
  --umi-max-distance 1 \
  --report-unmatched \
  --report-collapse
```

Arguments:

- `--r1 <PATH>`: required, `R1` FASTQ (plain or `.gz`)
- `--r2 <PATH>`: required, `R2` FASTQ (plain or `.gz`)
- `--whitelist <PATH>`: required, barcode whitelist text (or `.gz`)
- `--primer <SEQ>`: required, expected prefix of `R2`
- `--primer-max-distance <N>`: default `0`
- `--constant <N>`: required, number of bases after primer before target
- `--umi-len <N>`: default `12`
- `--target-len <N>`: default `3`
- `--barcode-max-distance <N>`: default `1`
- `--emit-r1-umi-counts`: optionally write `<prefix>.r1_umi_counts.tsv` (barcode/UMI read counts from `R1`, then UMI-collapsed with `--umi-max-distance`)
- `--umi-max-distance <N>`: default `1`
- `-o, --output-prefix <PREFIX>`: default derived from `--r1`
- `--report-unmatched`: print per-drop parse categories to stderr
- `--report-collapse`: print extra collapse diagnostics to stderr

Outputs:

- `<prefix>.parsed.tsv`
- `<prefix>.collapsed.tsv`
- `<prefix>.r1_umi_counts.tsv` (only when `--emit-r1-umi-counts` is set)

### `parse`

FASTQ parsing only.

```bash
ironthrone parse \
  --r1 test/test.R1.fastq.gz \
  --r2 test/test.R2.fastq.gz \
  --whitelist barcodes/example-subset-10Xv3-barcodes.txt \
  --primer CGCCCCATCTTCATCATCACTGAGTACA \
  --primer-max-distance 0 \
  --constant 11 \
  --barcode-max-distance 1 \
  --emit-r1-umi-counts \
  --report-unmatched
```

Arguments:

- Same parse-related args as `run` (`--r1`, `--r2`, `--whitelist`, `--primer`, `--primer-max-distance`, `--constant`, `--umi-len`, `--target-len`, `--barcode-max-distance`, `--emit-r1-umi-counts`)
- `--umi-max-distance <N>`: default `1`, used to UMI-collapse emitted `r1_umi_counts` when `--emit-r1-umi-counts` is set
- `-o, --output-prefix <PREFIX>`: default derived from `--r1`
- `--report-unmatched`: print per-drop parse categories

Output:

- `<prefix>.parsed.tsv`
- `<prefix>.r1_umi_counts.tsv` (only when `--emit-r1-umi-counts` is set)

### `collapse`

Collapse pre-parsed molecule counts.

```bash
ironthrone collapse \
  --input sample.parsed.tsv \
  --umi-max-distance 1 \
  --report-collapse
```

Arguments:

- `--input <PATH>`: required parsed TSV (`barcode,umi,target,count`), `.gz` accepted
- `--umi-max-distance <N>`: default `1`
- `-o, --output-prefix <PREFIX>`: default derived from `--input`
- `--report-collapse`: print additional diagnostics

Output:

- `<prefix>.collapsed.tsv`

## Output Prefix Derivation

If `--output-prefix` is omitted, basename-derived prefix logic strips common suffixes (case-insensitive), including:

- Compression/data suffixes like `.gz`, `.fastq`, `.fq`, `.tsv`, `.txt`
- Stage/read suffixes like `.parsed`, `.collapsed`, `.r1`, `_r1`, `-r1`, `.r2`, `_r2`, `-r2`

Examples:

- `test.R1.fastq.gz` -> `test`
- `/tmp/sample.parsed.tsv` -> `sample`

## Input and Output Schemas

### Whitelist file (`--whitelist`)

- One barcode per line (first whitespace-delimited token is used).
- Empty lines are ignored.
- Case-insensitive input (entries uppercased internally).
- All barcodes must be the same length.
- The file may be plain text or `.gz`.

### Parsed and Collapsed TSV schema

Both `*.parsed.tsv` and `*.collapsed.tsv` use:

| column | type | meaning |
|---|---|---|
| `barcode` | string | corrected cell barcode |
| `umi` | string | UMI sequence |
| `target` | string | parsed target subsequence from `R2` |
| `count` | uint64 | number of reads supporting `(barcode, umi, target)` |

Notes:

- Header line is `barcode\tumi\ttarget\tcount`.
- Rows are sorted lexicographically by `barcode`, `umi`, `target`.
- `collapse --input` accepts this same schema with or without header.
- Duplicate rows in input TSV are summed during read-in.

### Optional R1 barcode/UMI count TSV schema (`--emit-r1-umi-counts`)

When enabled on `parse` or `run`, the CLI also writes:

- `<prefix>.r1_umi_counts.tsv`

Columns:

| column | type | meaning |
|---|---|---|
| `barcode` | string | corrected barcode from `R1` |
| `umi` | string | UMI from `R1` |
| `count` | uint64 | number of read pairs with this collapsed `(barcode, umi)` key from `R1` |

Notes:

- Raw count is incremented after successful `R1` parse + whitelist correction.
- Raw count is incremented even if `R2` later fails (for example primer mismatch or short read).
- Final emitted table is UMI-collapsed with the same `--umi-max-distance` logic used by collapse.
- Rows are sorted by `barcode`, then `umi`.

## Barcode Correction Behavior (`parse` / `run`)

For each read pair:

1. Parse `R1` into raw barcode + UMI.
2. Barcode matching:
   - Exact whitelist hit is accepted immediately.
   - Otherwise search edit distance `1..=--barcode-max-distance`.
   - If exactly one whitelist barcode is found at the first distance that yields matches, use it.
   - If multiple barcodes are found at that distance, drop read as `barcode_ambiguous`.
   - If no match within max edits, drop read as `barcode_no_match`.
3. Parse `R2`:
   - Require minimum length `len(primer) + constant + target_len`.
   - Require primer Hamming distance `<= --primer-max-distance` at the prefix.
   - Extract `target` as the next `target_len` bases after primer + constant.
4. If `--emit-r1-umi-counts` is set, increment raw count for `(barcode, umi)` before `R2` checks.
5. Increment count for tuple `(barcode, umi, target)` after `R2` passes.
6. If `--emit-r1-umi-counts` is set, UMI-collapse the `R1` barcode/UMI table using `--umi-max-distance` before writing.

Drop categories:

- `r1_too_short`
- `r2_too_short`
- `barcode_no_match`
- `barcode_ambiguous`
- `primer_mismatch`

## UMI Collapse Behavior (`collapse` / `run`)

Collapsing is performed independently per barcode.

Definitions:

- Canonical UMI: contains only `A/C/G/T`.
- Ambiguous UMI: contains any other base (for example `N`).

Algorithm:

1. Build connected components among canonical UMIs where edge condition is Hamming distance `<= --umi-max-distance`.
2. For each ambiguous UMI, try to assign it to the unique closest canonical component:
   - Non-`ACGT` bases are treated as wildcards (they do not add mismatch distance).
   - If one component is uniquely best, attach to it.
   - If best distance is tied across components, keep as its own singleton component.
   - If no component is within distance threshold, keep as singleton.
3. Choose one representative UMI per component:
   - Prefer canonical representative when available.
   - Pick highest total read support across targets.
   - Break ties by lexicographically smallest UMI.
4. Merge counts by target within each component into representative UMI.

Important consequence:

- Canonical collapse uses connected components (transitive). If `A` is close to `B`, and `B` is close to `C`, all may collapse together even if `A` and `C` are farther than threshold.

## Stderr Reporting

`parse`/`run` always emit parse summary:

```text
[parse] read_pairs=<n> matched=<n> dropped=<n> yield=<pct>
```

With `--report-unmatched`, category counts are emitted:

```text
barcode_no_match   <count>
barcode_ambiguous  <count>
primer_mismatch    <count>
...
```

`collapse`/`run` always emit collapse summary:

```text
[collapse] barcodes=<n> umi_before=<n> umi_after=<n> merged=<n> reduction=<pct> max_distance=<n>
```

With `--report-collapse`, extra diagnostic:

```text
components_collapsed  <count>
```

Both stages print output file paths:

```text
[output] <path>
```

## End-to-End Example

Command:

```bash
ironthrone run \
  --r1 test/test.R1.fastq.gz \
  --r2 test/test.R2.fastq.gz \
  --whitelist barcodes/example-subset-10Xv3-barcodes.txt \
  --primer CGCCCCATCTTCATCATCACTGAGTACA \
  --primer-max-distance 0 \
  --constant 11 \
  --barcode-max-distance 1 \
  --umi-max-distance 1 \
  --report-unmatched \
  --report-collapse \
  --output-prefix test
```

Produces:

- `test.parsed.tsv`
- `test.collapsed.tsv`

The bundled test dataset in this repo currently yields parse/collapse logs in this shape:

```text
[parse] read_pairs=... matched=... dropped=... yield=...%
[output] test.parsed.tsv
[collapse] barcodes=... umi_before=... umi_after=... merged=... reduction=...% max_distance=1
[output] test.collapsed.tsv
```

## Troubleshooting

- `Error: Failed to open file '...'`: verify path and permissions.
- `Error: [whitelist:...] file contained no barcodes`: whitelist was empty/blank.
- `Error: [whitelist:...] entries must have uniform length`: mixed barcode lengths are not allowed.
- `Error: R1 and R2 have different number of records`: paired FASTQs are out of sync/truncated.
- High `primer_mismatch`: primer sequence likely wrong for this assay/library orientation or `--primer-max-distance` is too strict.
- High `barcode_no_match`: whitelist mismatch or `--barcode-max-distance` too strict.
- Non-zero `barcode_ambiguous`: a read barcode maps equally well to multiple whitelist entries at the same edit distance.
- A gzipped input was treated as plain text: ensure filename ends with lowercase `.gz`.
- `collapse` parse errors like `expected 4 tab-separated columns` or `invalid count`: input is not valid `barcode,umi,target,count` TSV.
- Unexpected prefix name: pass `-o/--output-prefix` explicitly to avoid automatic suffix stripping behavior.
