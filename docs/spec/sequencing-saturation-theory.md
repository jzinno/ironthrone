# Sequencing Saturation Theory for IronThrone

## Purpose

Define a rigorous, implementation-ready theory of sequencing saturation for IronThrone QC, aligned with 10x conventions where possible and explicit about where our current inputs differ.

Scope:

- Assay context: single-target genotyping (effectively one "gene-like" feature).
- Available inputs today:
  - `output/ironthrone/<sample>.r1_umi_counts.tsv` with `(barcode, umi, count)`.
  - `output/fastp/<sample>.json` with `summary.before_filtering.total_reads`.
- Desired question: if we sequence deeper, how much additional molecule-level information should we expect?

## 10x Semantics (Reference Baseline)

10x Cell Ranger defines sequencing saturation as:

$$
\mathrm{Saturation} = 1 - \frac{n_{\mathrm{deduped}}}{n_{\mathrm{reads}}}
$$

Where:

- $n_{\mathrm{deduped}}$: number of unique `(valid cell barcode, valid UMI, gene)` combinations among confidently mapped reads.
- $n_{\mathrm{reads}}$: total confidently mapped reads with valid cell barcode and valid UMI.

The Cell Ranger web summary also includes a sequencing saturation curve over reduced depth; the right-most point is the full depth of the run.

For IronThrone one-target data, replace `(cell barcode, UMI, gene)` with `(cell barcode, UMI, target)`; with one effective target this becomes `(cell barcode, UMI)`.

## Statistical Framing

### Molecule Key and Multiplicity

Let each distinct molecule key be indexed by $i = 1, \dots, M$.

- Key definition in our current pipeline: $i \equiv (barcode, umi)$.
- Observed read multiplicity for key $i$: $c_i \ge 1$.
- Total reads carrying usable barcode+UMI:
$$
N_{\mathrm{umi}}=\sum_{i=1}^{M} c_i
$$
- Optional non-UMI read count (reads that will not create new keys under this definition):
$$
N_{\mathrm{non}}=\max(0, N_{\mathrm{total}}-N_{\mathrm{umi}})
$$
where $N_{\mathrm{total}}$ is fastp pre-filter total reads.

### Downsampling Model A: Bernoulli (Independent Keep Probability)

Assume each read is kept independently with probability $f \in [0,1]$.

For key $i$, downsampled count is $\mathrm{Binomial}(c_i,f)$, so:

$$
\Pr(i\ \mathrm{seen\ at\ depth}\ f)=1-(1-f)^{c_i}
$$

Expected number of unique keys observed at depth $f$:

$$
U(f)=\sum_{i=1}^{M}\left[1-(1-f)^{c_i}\right]
$$

This is exactly the closed-form expectation used by the current IronThrone `IronQC`.

### Downsampling Model B: Fixed-Size Without Replacement (Hypergeometric)

If subsampling is exactly $n$ reads from $N$ without replacement, then:

$$
\Pr(i\ \mathrm{seen})=1-\frac{\binom{N-c_i}{n}}{\binom{N}{n}}
$$

$$
U_n=\sum_{i=1}^{M}\left(1-\frac{\binom{N-c_i}{n}}{\binom{N}{n}}\right)
$$

This is more exact for strict fixed-size downsampling. In practice, Bernoulli and fixed-size curves are typically very close at realistic depths.

### Histogram Acceleration

Define $h_k = \#\{i : c_i = k\}$. Then:

$$
U(f)=\sum_{k\ge1} h_k \left[1-(1-f)^k\right]
$$

This reduces runtime from $O(M \cdot |F|)$ to $O(K \cdot |F|)$, where $K$ is the number of distinct multiplicities and $F$ is the number of depth points.

## Saturation Metrics

### 10x-Like (UMI-Read Denominator)

Define expected UMI-bearing reads at fraction $f$:

$$
R_{\mathrm{umi}}(f)=f\,N_{\mathrm{umi}}
$$

Then:

$$
S_{\mathrm{umi}}(f)=1-\frac{U(f)}{R_{\mathrm{umi}}(f)}
$$

Interpretation:

- "Among UMI-bearing reads, what fraction are expected to be non-unique at this depth?"
- This is closest to 10x semantics given our current data.

### Total-Reads Denominator (Conservative, Includes Non-UMI Reads)

$$
R_{\mathrm{total}}(f)=f\,(N_{\mathrm{umi}}+N_{\mathrm{non}})
$$

$$
S_{\mathrm{total}}(f)=1-\frac{U(f)}{R_{\mathrm{total}}(f)}
$$

Interpretation:

- Conservative from a sequencing-cost perspective.
- If many reads do not produce usable barcode+UMI keys, $S_{\mathrm{total}}$ increases relative to $S_{\mathrm{umi}}$.

## Marginal Yield ("Will More Sequencing Help?")

The expected additional unique keys per incremental fraction $df$:

$$
\frac{dU}{df}=\sum_{i=1}^{M} c_i(1-f)^{c_i-1}
$$

Per additional UMI-bearing read:

$$
\frac{dU}{dR_{\mathrm{umi}}}=\frac{1}{N_{\mathrm{umi}}}\frac{dU}{df}
$$

Reads per additional unique key:

$$
\rho_{\mathrm{umi}}(f)=\left(\frac{dU}{dR_{\mathrm{umi}}}\right)^{-1}
$$

At $f \to 1$, only singleton keys contribute:

$$
\left.\frac{dU}{df}\right|_{f=1}=h_1,\quad
\left.\frac{dU}{dR_{\mathrm{umi}}}\right|_{f=1}=\frac{h_1}{N_{\mathrm{umi}}}
$$

So $h_1/N_{\mathrm{umi}}$ is the local "new information probability" at full depth under this model.

## One-Target Genotyping Interpretation

In standard scRNA-seq, deduplication key is `(cell, UMI, gene)`. In this assay:

- We effectively have one gene-like locus (one target class per assay objective).
- Therefore `(cell, UMI)` is a practical key for saturation.
- If multiple target alleles are used as separate biological features, key can be upgraded to `(cell, UMI, target)` with the same equations.

This means our saturation curve is directly "molecule discovery saturation" for genotyping evidence.

## Interpolation vs Extrapolation

### Interpolation (0 to observed depth)

Closed-form Bernoulli expectation is strong for interpolation:

- No Monte Carlo variance.
- Fast with multiplicity histogram.
- Exact under the Bernoulli downsampling assumption.

### Extrapolation (beyond observed depth)

Beyond observed depth requires unseen-species/library-complexity models. Relevant families:

- Good-Turing / Good-Toulmin estimators.
- Rational-function Good-Toulmin approximations (`preseq lc_extrap`).

These methods are useful when asking what happens past current depth, but require stronger assumptions and have wider uncertainty than interpolation.

## Bias Sources and Assumption Breaks

1. UMI errors inflate apparent unique molecules if uncorrected.
2. Barcode correction errors can merge/split molecule keys.
3. Read-quality and mapping filters change denominator semantics.
4. Non-random sampling (amplicon bias, PCR jackpots) breaks equal-probability assumptions.
5. UMI-space collisions (finite barcode space) can undercount true molecules.

Practical consequence:

- Report both curve values and assumptions.
- Prefer $S_{\mathrm{umi}}$ for 10x-like comparability.
- Keep $S_{\mathrm{total}}$ for sequencing-cost perspective.

## IronThrone Recommendation

For current pipeline state:

1. Use closed-form Bernoulli with multiplicity histogram from `r1_umi_counts`.
2. Report both:
   - `sequencing_saturation_umi_reads` (primary, 10x-like proxy),
   - `sequencing_saturation_total_reads` (secondary).
3. Display depth axis in total reads (in millions) for planning.
4. Include summary metrics:
   - observed UMI reads,
   - inferred non-UMI reads,
   - observed unique keys,
   - full-depth saturation values for both denominators.

Future upgrade to be even closer to 10x:

1. Restrict denominator to confidently mapped, valid barcode+UMI reads in called cells.
2. If needed, define key as `(barcode, UMI, target)` for multi-target assays.
3. Add optional empirical downsampling checks to validate model fit.

## References

1. 10x Genomics KB: sequencing saturation definition and formula.
   https://kb.10xgenomics.com/hc/en-us/articles/115003646912-How-is-sequencing-saturation-calculated
2. 10x Cell Ranger web summary docs: sequencing saturation and median-genes depth curves; right-most point is full depth.
   https://www.10xgenomics.com/support/software/cell-ranger/8.0/analysis/outputs/cr-outputs-web-summary-count
3. 10x Technical Note (CG000329): sequencing metric definitions and barcode-rank interpretation.
   https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000329_TechnicalNote_InterpretingCellRangerWebSummaryFiles_RevA.pdf
4. Kivioja et al. (2012). Counting absolute numbers of molecules using UMIs.
   https://doi.org/10.1038/nmeth.1778
5. Smith, Heger, Sudbery (2017). UMI-tools and UMI error modeling.
   https://doi.org/10.1101/gr.209601.116
   https://pmc.ncbi.nlm.nih.gov/articles/PMC5340976/
6. Good (1953). Population frequencies and unseen mass estimation.
   https://doi.org/10.1093/biomet/40.3-4.237
7. Good & Toulmin (1956). New species under increased sampling.
   https://doi.org/10.1093/biomet/43.1-2.45
8. Daley & Smith (2013). preseq and library complexity prediction.
   https://doi.org/10.1038/nmeth.2375
9. preseq documentation (c_curve hypergeometric interpolation; lc_extrap Good-Toulmin approximation).
   https://preseq.readthedocs.io/
10. Orlitsky, Suresh, Wu (2016). Modern unseen-species estimation guarantees across sampling models.
    https://doi.org/10.1073/pnas.1607774113
    https://pmc.ncbi.nlm.nih.gov/articles/PMC5127330/
11. Zhang, Ntranos, Tse (2020). Sequencing-depth tradeoff under fixed budget for scRNA-seq.
    https://doi.org/10.1038/s41467-020-14482-y
12. Samtools `view` subsampling semantics (`--subsample`, template-level behavior, seed).
    https://www.htslib.org/doc/samtools-view.html
13. Samtools `markdup` estimated library size assumptions and caveats.
    https://www.htslib.org/doc/samtools-markdup.html
