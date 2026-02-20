# Current Genotyping Implementation (Python)

This document describes the exact behavior of `modules/python/genotype.py` as implemented today.

It is an algorithm/implementation reference, not a desired-future design doc.

## 1) Inputs, Outputs, And Core Objects

Input TSV (required columns):
- `barcode`
- `umi`
- `target`
- `count`

Primary outputs:
- `<prefix>.genotype.umi_calls.tsv`
- `<prefix>.genotype.cell_calls.tsv`
- `<prefix>.genotype.summary.tsv`

Internal aggregation unit:
- UMI-level evidence is aggregated over `(barcode, umi, target)`.

## 2) Notation

Let:
- $a \in \mathcal{A}$ be an observed allele (`target`) in the run.
- $(b,u)$ denote one barcode/UMI pair.
- $c_{b,u,a}$ be read count for allele $a$ at $(b,u)$.
- $n_{b,u} = \sum_{a \in \mathcal{A}} c_{b,u,a}$.

Candidate allele set:
- $\mathcal{C} \subseteq \mathcal{A}$ is discovered globally before UMI/cell calling.

For a fixed UMI $(b,u)$:
- modeled counts: $m_{b,u,a} = c_{b,u,a}$ for $a \in \mathcal{C}$.
- modeled depth: $M_{b,u} = \sum_{a \in \mathcal{C}} m_{b,u,a}$.
- other depth: $o_{b,u} = n_{b,u} - M_{b,u}$.
- other fraction: $f^{other}_{b,u} = o_{b,u}/n_{b,u}$ (if $n_{b,u}>0$).

## 3) Preprocessing

The script:
- uppercases `barcode`, `umi`, and `target`.
- coerces `count` to integer.
- drops rows with `count <= 0`.

Then it builds a pivoted UMI table keyed by `(barcode, umi)` with one count column per observed allele.

## 4) Global Candidate Allele Discovery

Candidate discovery is done first, using strict provisional UMI support.

### 4.1 Provisional UMI support rule

For each UMI $(b,u)$, compute:
- major allele $\hat{a}_{b,u} = \arg\max_{a \in \mathcal{A}} c_{b,u,a}$ (ties lexicographic).
- top count $t_{b,u}$ and second count $s_{b,u}$.
- major fraction:
  $$
  f^{major}_{b,u} = \frac{t_{b,u}}{n_{b,u}}
  $$
- major margin:
  $$
  \Delta_{b,u} = t_{b,u} - s_{b,u}
  $$

UMI $(b,u)$ contributes provisional support to $\hat{a}_{b,u}$ if:
- $n_{b,u} \ge \texttt{discovery\_min\_umi\_reads}$
- $f^{major}_{b,u} \ge \texttt{discovery\_min\_major\_frac}$
- $\Delta_{b,u} \ge \texttt{discovery\_min\_major\_margin}$

### 4.2 Per-allele global support stats

For each allele $a$:
- provisional UMI support count $P_a$
- provisional barcode support count $B_a$
- provisional support fraction:
  $$
  q_a = \frac{P_a}{\sum_{x \in \mathcal{A}} P_x}
  $$
  (defined as $0$ if denominator is $0$)

### 4.3 Discovery set

Initial discovered set:
$$
\mathcal{D}_0 = \left\{a \in \mathcal{A}:
P_a \ge U_{min},
B_a \ge C_{min},
q_a \ge q_{min}
\right\}
$$

If total provisional support is $0$, the $q_a$ filter is bypassed.

Then add forced alleles from `--expected-alleles`:
$$
\mathcal{D} = \mathcal{D}_0 \cup \mathcal{E}
$$

Fallback when $\mathcal{D}$ is empty:
- keep top 1-2 alleles by global read support.

### 4.4 Ranking and truncation

Discovered alleles are ranked by:
1. global read count (descending)
2. provisional UMI support (descending)
3. provisional barcode support (descending)
4. lexicographic allele

Then capped at `--max-candidate-alleles`, but forced expected alleles are retained first.

Final ranked candidate set is $\mathcal{C}$.

## 5) Tier 1: UMI Calling

For each UMI $(b,u)$, the script evaluates hypotheses:
- $H_j$: the true allele is candidate $j \in \mathcal{C}$.

### 5.1 UMI likelihood model

Let $K = |\mathcal{C}|$ and define one extra `OTHER` category, so total categories are $K+1$.

UMI error rate is $\epsilon_u$.

Under hypothesis $H_j$:
- probability of candidate $j$: $1-\epsilon_u$
- probability of every other category (other candidates and `OTHER`): $\epsilon_u/K$

If count vector is:
$$
\mathbf{x}_{b,u} = [m_{b,u,a_1}, \dots, m_{b,u,a_K}, o_{b,u}]
$$
then:
$$
\log \mathcal{L}(H_j \mid \mathbf{x}_{b,u})
= \sum_i x_i \log p_i(H_j)
$$

Posteriors are computed by softmax over log-likelihoods:
$$
\Pr(H_j \mid \mathbf{x}_{b,u})
=
\frac{\exp(\log \mathcal{L}_j - \max_h \log \mathcal{L}_h)}
{\sum_h \exp(\log \mathcal{L}_h - \max_h \log \mathcal{L}_h)}
$$

Best-allele posterior:
$$
p^*_{b,u} = \max_j \Pr(H_j \mid \mathbf{x}_{b,u})
$$

UMI quality score:
$$
Q_{umi} = -10 \log_{10}(1 - p^*_{b,u})
$$
with cap at `200` for $p^*=1$.

### 5.2 UMI decision gates

Order matters. For each UMI:

1. `LOW_TOTAL_READS` if $n_{b,u} < \texttt{min\_umi\_reads}$.
2. `LOW_MODELED_READS` if $M_{b,u} < \texttt{min\_umi\_reads}$.
3. `OTHER_DOMINANT` if $f^{other}_{b,u} \ge \texttt{other\_dominance\_threshold}$.
4. `NO_CANDIDATE_ALLELES` if $\mathcal{C}$ is empty.
5. Otherwise compute posterior and enforce pass checks:
   - $p^*_{b,u} \ge \texttt{min\_umi\_posterior}$
   - $f^{major}_{b,u} \ge \texttt{min\_major\_frac}$
   - $\Delta_{b,u} \ge \texttt{min\_major\_margin}$
   - $f^{other}_{b,u} \le \texttt{max\_umi\_other\_frac}$
   - model top allele equals empirical top allele

If all pass:
- `umi_call = ALLELE`, emit `called_allele`.

If any fail:
- `umi_call = UMI_AMBIG`, `drop_reason = first failed check`.

Early-gate failures are `UMI_NO_CALL`.

## 6) Tier 2: Cell Diploid Genotyping

Only UMI rows with `umi_call = ALLELE` contribute genotype evidence.

For barcode $b$, define callable UMI allele counts:
$$
u_{b,a} = \#\{u: \text{UMI }(b,u)\text{ is ALLELE-called as }a\}
$$

Callable UMI depth:
$$
U_b = \sum_{a \in \mathcal{C}} u_{b,a}
$$

If $U_b < \texttt{min\_cell\_callable\_umis}$, cell is `NA` with `LOW_CALLABLE_UMIS`.

### 6.1 Genotype hypothesis set

Given candidate alleles $\mathcal{C}$:
- homozygous hypotheses: $a/a$ for each $a \in \mathcal{C}$
- heterozygous hypotheses: $a/b$ for each unordered pair $a \ne b$

### 6.2 Genotype likelihood model

Cell error rate is $\epsilon_c$, with $K=|\mathcal{C}|$.

For homozygous $a/a$:
$$
P(o \mid a/a)=
\begin{cases}
1-\epsilon_c, & o=a\\
\epsilon_c/(K-1), & o\ne a
\end{cases}
$$

For heterozygous $a/b$:
$$
P(o \mid a/b)=\frac{1}{2}P(o\mid a)+\frac{1}{2}P(o\mid b)
$$

Genotype log-likelihood:
$$
\log \mathcal{L}(g \mid \mathbf{u}_b)
= \sum_{a \in \mathcal{C}} u_{b,a}\log P(a\mid g)
$$

Posterior over all genotype hypotheses is softmax of these log-likelihoods (uniform implicit prior).

Best genotype posterior:
$$
p^*_b = \max_g \Pr(g \mid \mathbf{u}_b)
$$

Genotype quality:
$$
GQ_b = -10\log_{10}(1-p^*_b)
$$
with same cap at `200` for $p^*_b=1$.

### 6.3 Cell call rule

If candidate set is empty:
- `NA`, `NO_CANDIDATE_ALLELES`.

Else if callable UMIs too low:
- `NA`, `LOW_CALLABLE_UMIS`.

Else compute posteriors and:
- PASS if
  - $p^*_b \ge \texttt{min\_genotype\_posterior}$
  - $GQ_b \ge \texttt{min\_gq}$
- otherwise `NA` with:
  - `LOW_POSTERIOR` if posterior threshold fails
  - else `LOW_GQ`

`second_best_gt` and `second_best_posterior` are also emitted.

## 7) Current Default Parameters

Current defaults in `modules/python/genotype.py`:

### UMI call defaults
- `min_umi_reads = 1`
- `min_major_frac = 0.8`
- `min_major_margin = 0`
- `min_umi_posterior = 0.9`
- `max_umi_other_frac = 0.2`
- `other_dominance_threshold = 0.8`
- `umi_error_rate = 0.02`

### Candidate discovery defaults
- `discovery_min_umi_reads = 4`
- `discovery_min_major_frac = 0.95`
- `discovery_min_major_margin = 3`
- `min_global_umis = 3`
- `min_global_cells = 2`
- `min_global_umi_fraction = 0.002`
- `max_candidate_alleles = 3`

### Cell genotype defaults
- `min_cell_callable_umis = 2`
- `min_genotype_posterior = 0.6`
- `min_gq = 3.0`
- `cell_error_rate = 0.05`

## 8) Practical Interpretation

With current defaults:
- Single-read UMIs are allowed past the first gate.
- Candidate allele space is intentionally narrow (`max_candidate_alleles=3`) to avoid over-diluting cell posterior mass.
- Cell calling is tuned for higher sensitivity than the original strict defaults.

Main failure modes visible in outputs:
- `UMI_NO_CALL` due `LOW_MODELED_READS` (reads land outside candidate set).
- `LOW_CALLABLE_UMIS` at cell level when too few UMIs survive Tier 1.
- `LOW_POSTERIOR` for cells where evidence is spread across several genotype hypotheses.

## 9) Review: Strengths And Limitations

This section summarizes a code/model review of `modules/python/genotype.py` as it stands.

### 9.1 What is principled and pragmatic today

- Two-tier design is appropriate:
  - molecule-level denoising first (UMIs), then cell-level diploid inference.
- Candidate allele discovery before genotyping is practical and helps control hypothesis explosion.
- Probabilistic scoring (posterior, `umi_q`, `gq`) is better than threshold-only majority vote.
- Outputs include explicit drop/call reasons, which is operationally useful.
- Numeric implementation uses stable log-space math (`logsumexp`) and matrix likelihood evaluation.

### 9.2 Current limitations (severity-ranked)

High severity:
- UMI posterior uses a pooled `OTHER` bucket and symmetric miscall to all non-called categories.
  - This is pragmatic but not a calibrated background-error model.
  - Off-candidate noise is mostly controlled by hard gates (`max_umi_other_frac`, `other_dominance_threshold`), not by a rich likelihood.
- Defaults allow singleton UMIs to pass Tier 1 (`min_umi_reads=1`, `min_major_margin=0`).
  - This materially increases sensitivity but can inflate false-positive molecule evidence.
- Cell genotype likelihood does not model allelic dropout explicitly.
  - Hets are modeled as balanced 50:50 mixtures plus symmetric error, which is often violated in single-cell assays.

Medium severity:
- Hard cap on candidate alleles (`max_candidate_alleles`) can exclude real low-abundance alleles and push them into `OTHER`.
- `UMI_AMBIG` evidence is dropped from cell likelihood instead of being down-weighted probabilistically.
- `gq` is computed as $-10\log_{10}(1-p^*)$, which is not identical to standard best-vs-second genotype quality semantics used in VCF pipelines.
- No automated test suite currently guards model behavior and threshold regressions.

## 10) Pragmatic Path To A More Principled Model

Near-term (high impact, low/medium complexity):
- Add synthetic tests for:
  - homozygous, heterozygous, dropout, and noisy-tail scenarios.
- Add assay profiles (strict/sensitive presets) so users can switch defaults intentionally.
- Report calibration diagnostics:
  - posterior histogram for PASS calls
  - PASS rate vs callable UMI depth

Model upgrades (medium complexity):
- Add dropout-aware heterozygous likelihood (e.g., mixture model with dropout component).
- Replace pooled-`OTHER` approximation with explicit background error model (or per-substitution error classes).
- Optionally incorporate ambiguous UMI evidence via soft weighting instead of hard exclusion.

Longer-term:
- Calibrate priors/error rates from controls or iterative EM-style estimation on large cohorts.
- Align genotype confidence output with standard conventions when interoperability with variant tools is needed.
