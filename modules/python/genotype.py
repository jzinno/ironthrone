#!/usr/bin/env python3
# /// script
# dependencies = [
#   "pandas>=2.2.0",
#   "numpy>=2.0.0",
#   "scipy>=1.13.0",
# ]
# requires-python = ">=3.12"
# ///

from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.special import logsumexp


def derive_prefix(path: str) -> str:
    name = Path(path).name
    lower = name.lower()
    for suffix in [".gz", ".tsv", ".txt"]:
        if lower.endswith(suffix):
            name = name[: -len(suffix)]
            lower = name.lower()
    for suffix in [".parsed", ".collapsed", ".called", ".calls"]:
        if lower.endswith(suffix):
            name = name[: -len(suffix)]
            lower = name.lower()
    return name or "ironthrone"


def parse_csv_list(value: str | None) -> list[str]:
    if value is None:
        return []
    return [item.strip().upper() for item in value.split(",") if item.strip()]


def clamp_error_rate(x: float) -> float:
    return min(max(x, 1e-9), 0.499999)


def softmax_from_log_vector(log_liks: np.ndarray) -> np.ndarray:
    if log_liks.size == 0:
        return np.array([], dtype=np.float64)
    log_z = float(logsumexp(log_liks))
    return np.exp(log_liks - log_z)


def posterior_to_q(posterior: float) -> float:
    capped = min(max(posterior, 0.0), 1.0)
    if capped >= 1.0:
        return 200.0
    return -10.0 * math.log10(max(1.0 - capped, 1e-20))


def choose_top_two(alleles: list[str], counts: list[int]) -> tuple[str, int, str, int]:
    ranked = sorted(zip(alleles, counts), key=lambda x: (-x[1], x[0]))
    top_allele, top_count = ranked[0]
    if len(ranked) > 1:
        second_allele, second_count = ranked[1]
    else:
        second_allele, second_count = "", 0
    return top_allele, int(top_count), second_allele, int(second_count)


def json_counts(counts: dict[str, int]) -> str:
    return json.dumps(dict(sorted(counts.items())), separators=(",", ":"), sort_keys=True)


def build_umi_hypothesis_log_prob_matrix(candidate_alleles: list[str], umi_error_rate: float) -> np.ndarray:
    # Categories are [candidate alleles..., OTHER]; one hypothesis per candidate allele.
    if not candidate_alleles:
        return np.zeros((0, 0), dtype=np.float64)
    err = clamp_error_rate(umi_error_rate)
    n_categories = len(candidate_alleles) + 1
    p_correct = 1.0 - err
    p_other = err / (n_categories - 1)
    log_p_correct = math.log(max(p_correct, 1e-300))
    log_p_other = math.log(max(p_other, 1e-300))
    out = np.full((len(candidate_alleles), n_categories), log_p_other, dtype=np.float64)
    diag = np.arange(len(candidate_alleles))
    out[diag, diag] = log_p_correct
    return out


def build_genotype_hypothesis_log_prob_matrix(
    candidate_alleles: list[str], cell_error_rate: float
) -> tuple[list[str], np.ndarray]:
    hypotheses = build_genotype_hypotheses(candidate_alleles)
    if not hypotheses:
        return [], np.zeros((0, 0), dtype=np.float64)

    err = clamp_error_rate(cell_error_rate)
    n = len(candidate_alleles)
    labels = [label for label, _, _ in hypotheses]
    allele_to_idx = {allele: i for i, allele in enumerate(candidate_alleles)}
    probs = np.zeros((len(hypotheses), n), dtype=np.float64)

    if n == 1:
        probs[:, 0] = 1.0
    else:
        err_other = err / (n - 1)
        for row_idx, (_, a, b) in enumerate(hypotheses):
            if a == b:
                probs[row_idx, :] = err_other
                probs[row_idx, allele_to_idx[a]] = 1.0 - err
            else:
                ia = allele_to_idx[a]
                ib = allele_to_idx[b]
                probs[row_idx, :] = err_other
                probs[row_idx, ia] = 0.5 * ((1.0 - err) + err_other)
                probs[row_idx, ib] = 0.5 * ((1.0 - err) + err_other)

    log_probs = np.log(np.clip(probs, 1e-300, None))
    return labels, log_probs


def discover_candidate_alleles(
    umi_pivot: pd.DataFrame,
    allele_cols: list[str],
    expected_alleles: list[str],
    discovery_min_umi_reads: int,
    discovery_min_major_frac: float,
    discovery_min_major_margin: int,
    min_global_umis: int,
    min_global_cells: int,
    min_global_umi_fraction: float,
    max_candidate_alleles: int,
) -> tuple[list[str], pd.DataFrame]:
    global_reads = {allele: int(umi_pivot[allele].sum()) for allele in allele_cols}
    provisional_umi_support: Counter[str] = Counter()
    provisional_cell_support: defaultdict[str, set[str]] = defaultdict(set)

    for row in umi_pivot.itertuples(index=False):
        barcode = str(getattr(row, "barcode"))
        counts = [int(getattr(row, allele)) for allele in allele_cols]
        total = sum(counts)
        if total < discovery_min_umi_reads:
            continue

        top_allele, top_count, _, second_count = choose_top_two(allele_cols, counts)
        major_frac = top_count / total if total > 0 else 0.0
        major_margin = top_count - second_count
        if major_frac >= discovery_min_major_frac and major_margin >= discovery_min_major_margin:
            provisional_umi_support[top_allele] += 1
            provisional_cell_support[top_allele].add(barcode)

    expected_set = set(expected_alleles)
    total_provisional = int(sum(provisional_umi_support.values()))
    discovered = {
        allele
        for allele in allele_cols
        if provisional_umi_support[allele] >= min_global_umis
        and len(provisional_cell_support[allele]) >= min_global_cells
        and (total_provisional == 0 or (provisional_umi_support[allele] / total_provisional) >= min_global_umi_fraction)
    }
    discovered.update(expected_set)

    if not discovered and allele_cols:
        # Fallback for sparse data: keep top one or two globally supported alleles.
        sorted_global = sorted(allele_cols, key=lambda a: (-global_reads[a], a))
        discovered.update(sorted_global[: min(2, len(sorted_global))])

    rank = sorted(
        discovered,
        key=lambda a: (
            -global_reads.get(a, 0),
            -provisional_umi_support[a],
            -len(provisional_cell_support[a]),
            a,
        ),
    )
    if max_candidate_alleles > 0 and len(rank) > max_candidate_alleles:
        forced = [a for a in rank if a in expected_set]
        not_forced = [a for a in rank if a not in expected_set]
        keep_n = max(0, max_candidate_alleles - len(forced))
        rank = forced + not_forced[:keep_n]
        discovered = set(rank)

    candidate_alleles = rank

    allele_stats_rows = []
    for allele in sorted(allele_cols, key=lambda a: (-global_reads[a], a)):
        allele_stats_rows.append(
            {
                "allele": allele,
                "global_reads": global_reads[allele],
                "provisional_umi_support": int(provisional_umi_support[allele]),
                "provisional_cell_support": int(len(provisional_cell_support[allele])),
                "discovered": int(allele in discovered),
                "forced_expected": int(allele in expected_set),
                "provisional_umi_fraction": (
                    provisional_umi_support[allele] / total_provisional if total_provisional > 0 else 0.0
                ),
            }
        )
    allele_stats = pd.DataFrame(allele_stats_rows)
    return candidate_alleles, allele_stats


def call_umis(
    umi_pivot: pd.DataFrame,
    allele_cols: list[str],
    candidate_alleles: list[str],
    min_umi_reads: int,
    min_major_frac: float,
    min_major_margin: int,
    min_umi_posterior: float,
    max_umi_other_frac: float,
    other_dominance_threshold: float,
    umi_error_rate: float,
) -> pd.DataFrame:
    candidate_set = set(candidate_alleles)
    umi_hyp_labels = candidate_alleles
    umi_hyp_log_prob_matrix = build_umi_hypothesis_log_prob_matrix(candidate_alleles, umi_error_rate)

    rows: list[dict[str, Any]] = []
    for row in umi_pivot.itertuples(index=False):
        barcode = str(getattr(row, "barcode"))
        umi = str(getattr(row, "umi"))
        all_counts = {allele: int(getattr(row, allele)) for allele in allele_cols}
        total_reads = int(sum(all_counts.values()))

        modeled_counts = {allele: all_counts.get(allele, 0) for allele in candidate_alleles}
        modeled_reads = int(sum(modeled_counts.values()))
        other_reads = int(total_reads - modeled_reads)
        other_frac = (other_reads / total_reads) if total_reads > 0 else 0.0

        top_allele = ""
        top_count = 0
        second_allele = ""
        second_count = 0
        major_frac = 0.0
        major_margin = 0

        if candidate_alleles:
            top_allele, top_count, second_allele, second_count = choose_top_two(
                candidate_alleles, [modeled_counts[a] for a in candidate_alleles]
            )
            if modeled_reads > 0:
                major_frac = top_count / modeled_reads
            major_margin = top_count - second_count

        umi_call = "UMI_NO_CALL"
        called_allele = ""
        umi_posterior = 0.0
        umi_q = 0.0
        drop_reason = "NO_CANDIDATE_ALLELES"

        if total_reads < min_umi_reads:
            drop_reason = "LOW_TOTAL_READS"
        elif modeled_reads < min_umi_reads:
            drop_reason = "LOW_MODELED_READS"
        elif other_frac >= other_dominance_threshold:
            drop_reason = "OTHER_DOMINANT"
        elif not candidate_alleles:
            drop_reason = "NO_CANDIDATE_ALLELES"
        else:
            count_vec = np.array(
                [modeled_counts[a] for a in candidate_alleles] + [other_reads],
                dtype=np.float64,
            )
            log_liks = umi_hyp_log_prob_matrix @ count_vec
            posteriors = softmax_from_log_vector(log_liks)
            ranked_idx = sorted(
                range(len(umi_hyp_labels)),
                key=lambda i: (-float(posteriors[i]), umi_hyp_labels[i]),
            )
            best_idx = ranked_idx[0]
            called_allele = umi_hyp_labels[best_idx]
            umi_posterior = float(posteriors[best_idx])
            umi_q = posterior_to_q(umi_posterior)

            pass_checks = [
                (umi_posterior >= min_umi_posterior, "LOW_POSTERIOR"),
                (major_frac >= min_major_frac, "LOW_MAJOR_FRAC"),
                (major_margin >= min_major_margin, "LOW_MAJOR_MARGIN"),
                (other_frac <= max_umi_other_frac, "HIGH_OTHER_FRAC"),
                (called_allele == top_allele, "MODEL_MAJOR_DISAGREE"),
            ]
            failed = [reason for ok, reason in pass_checks if not ok]
            if failed:
                umi_call = "UMI_AMBIG"
                drop_reason = failed[0]
            else:
                umi_call = "ALLELE"
                drop_reason = "PASS"

        rows.append(
            {
                "barcode": barcode,
                "umi": umi,
                "total_reads": total_reads,
                "modeled_reads": modeled_reads,
                "other_reads": other_reads,
                "other_frac": round(other_frac, 6),
                "top_allele": top_allele,
                "top_count": top_count,
                "second_allele": second_allele,
                "second_count": second_count,
                "major_frac": round(major_frac, 6),
                "major_margin": major_margin,
                "umi_call": umi_call,
                "called_allele": called_allele if umi_call == "ALLELE" else "",
                "umi_posterior": round(umi_posterior, 6),
                "umi_q": round(umi_q, 3),
                "drop_reason": drop_reason,
                "candidate_alleles": ";".join(candidate_alleles),
                "all_allele_counts": json_counts(all_counts),
                "modeled_allele_counts": json_counts(modeled_counts),
                "unexpected_alleles_present": int(any(a not in candidate_set and c > 0 for a, c in all_counts.items())),
            }
        )

    umi_calls = pd.DataFrame(rows)
    return umi_calls.sort_values(["barcode", "umi"]).reset_index(drop=True)


def build_genotype_hypotheses(alleles: list[str]) -> list[tuple[str, str, str]]:
    hyps: list[tuple[str, str, str]] = []
    for a in alleles:
        hyps.append((f"{a}/{a}", a, a))
    for a, b in combinations(alleles, 2):
        hyps.append((f"{a}/{b}", a, b))
    return hyps


def call_cells(
    umi_calls: pd.DataFrame,
    candidate_alleles: list[str],
    min_cell_callable_umis: int,
    min_genotype_posterior: float,
    min_gq: float,
    cell_error_rate: float,
) -> pd.DataFrame:
    barcodes = sorted(umi_calls["barcode"].astype(str).unique().tolist())
    state_counts = umi_calls.groupby(["barcode", "umi_call"]).size().unstack(fill_value=0)
    callable_df = umi_calls[umi_calls["umi_call"] == "ALLELE"].copy()
    callable_allele_counts = callable_df.groupby(["barcode", "called_allele"]).size().unstack(fill_value=0)

    hyp_labels, hyp_log_prob_matrix = build_genotype_hypothesis_log_prob_matrix(candidate_alleles, cell_error_rate)
    rows: list[dict[str, Any]] = []

    for barcode in barcodes:
        n_allele = int(state_counts.at[barcode, "ALLELE"]) if "ALLELE" in state_counts.columns else 0
        n_ambig = int(state_counts.at[barcode, "UMI_AMBIG"]) if "UMI_AMBIG" in state_counts.columns else 0
        n_nocall = int(state_counts.at[barcode, "UMI_NO_CALL"]) if "UMI_NO_CALL" in state_counts.columns else 0
        n_umi_total = n_allele + n_ambig + n_nocall

        allele_umi_counts = {
            allele: int(callable_allele_counts.at[barcode, allele])
            if barcode in callable_allele_counts.index and allele in callable_allele_counts.columns
            else 0
            for allele in candidate_alleles
        }
        callable_umi_count = int(sum(allele_umi_counts.values()))

        gt = "NA"
        gt_posterior = 0.0
        second_best_gt = ""
        second_best_posterior = 0.0
        gq = 0.0
        call_reason = "NO_CANDIDATE_ALLELES"

        if not candidate_alleles:
            call_reason = "NO_CANDIDATE_ALLELES"
        elif callable_umi_count < min_cell_callable_umis:
            call_reason = "LOW_CALLABLE_UMIS"
        else:
            count_vec = np.array([allele_umi_counts[a] for a in candidate_alleles], dtype=np.float64)
            log_liks = hyp_log_prob_matrix @ count_vec
            posteriors = softmax_from_log_vector(log_liks)
            ranked_idx = sorted(
                range(len(hyp_labels)),
                key=lambda i: (-float(posteriors[i]), hyp_labels[i]),
            )
            best_idx = ranked_idx[0]
            best_gt = hyp_labels[best_idx]
            best_post = float(posteriors[best_idx])
            if len(ranked_idx) > 1:
                second_idx = ranked_idx[1]
                second_best_gt = hyp_labels[second_idx]
                second_best_post = float(posteriors[second_idx])
            else:
                second_best_gt, second_best_post = "", 0.0

            gq = posterior_to_q(best_post)
            if best_post >= min_genotype_posterior and gq >= min_gq:
                gt = best_gt
                call_reason = "PASS"
            elif best_post < min_genotype_posterior:
                call_reason = "LOW_POSTERIOR"
            else:
                call_reason = "LOW_GQ"

            gt_posterior = best_post
            second_best_posterior = second_best_post

        rows.append(
            {
                "barcode": barcode,
                "total_umi_count": n_umi_total,
                "callable_umi_count": callable_umi_count,
                "ambig_umi_count": n_ambig,
                "nocall_umi_count": n_nocall,
                "allele_umi_counts": json_counts(allele_umi_counts),
                "gt": gt,
                "gq": round(gq, 3),
                "gt_posterior": round(gt_posterior, 6),
                "second_best_gt": second_best_gt,
                "second_best_posterior": round(second_best_posterior, 6),
                "call_reason": call_reason,
            }
        )

    return pd.DataFrame(rows).sort_values("barcode").reset_index(drop=True)


def build_summary(
    input_path: str,
    candidate_alleles: list[str],
    allele_stats: pd.DataFrame,
    umi_calls: pd.DataFrame,
    cell_calls: pd.DataFrame,
    args: argparse.Namespace,
) -> pd.DataFrame:
    rows: list[tuple[str, str]] = [
        ("input", input_path),
        ("candidate_alleles", ",".join(candidate_alleles)),
        ("n_candidate_alleles", str(len(candidate_alleles))),
        ("n_umis", str(len(umi_calls))),
        ("n_cells", str(len(cell_calls))),
        ("discovery_min_umi_reads", str(args.discovery_min_umi_reads)),
        ("discovery_min_major_frac", str(args.discovery_min_major_frac)),
        ("discovery_min_major_margin", str(args.discovery_min_major_margin)),
        ("min_global_umi_fraction", str(args.min_global_umi_fraction)),
        ("max_candidate_alleles", str(args.max_candidate_alleles)),
        ("min_umi_reads", str(args.min_umi_reads)),
        ("min_major_frac", str(args.min_major_frac)),
        ("min_major_margin", str(args.min_major_margin)),
        ("min_umi_posterior", str(args.min_umi_posterior)),
        ("max_umi_other_frac", str(args.max_umi_other_frac)),
        ("other_dominance_threshold", str(args.other_dominance_threshold)),
        ("umi_error_rate", str(args.umi_error_rate)),
        ("min_global_umis", str(args.min_global_umis)),
        ("min_global_cells", str(args.min_global_cells)),
        ("min_cell_callable_umis", str(args.min_cell_callable_umis)),
        ("min_genotype_posterior", str(args.min_genotype_posterior)),
        ("min_gq", str(args.min_gq)),
        ("cell_error_rate", str(args.cell_error_rate)),
    ]

    umi_call_counts = umi_calls["umi_call"].value_counts().sort_index()
    for call, count in umi_call_counts.items():
        rows.append((f"umi_calls.{call}", str(int(count))))

    umi_drop_counts = umi_calls["drop_reason"].value_counts().sort_index()
    for reason, count in umi_drop_counts.items():
        rows.append((f"umi_drop_reason.{reason}", str(int(count))))

    gt_counts = cell_calls["gt"].value_counts().sort_index()
    for gt, count in gt_counts.items():
        rows.append((f"cell_gt.{gt}", str(int(count))))

    call_reason_counts = cell_calls["call_reason"].value_counts().sort_index()
    for reason, count in call_reason_counts.items():
        rows.append((f"cell_call_reason.{reason}", str(int(count))))

    for r in allele_stats.itertuples(index=False):
        allele = str(r.allele)
        rows.append((f"allele.{allele}.global_reads", str(int(r.global_reads))))
        rows.append(
            (
                f"allele.{allele}.provisional_umi_support",
                str(int(r.provisional_umi_support)),
            )
        )
        rows.append(
            (
                f"allele.{allele}.provisional_cell_support",
                str(int(r.provisional_cell_support)),
            )
        )
        rows.append(
            (
                f"allele.{allele}.provisional_umi_fraction",
                f"{float(r.provisional_umi_fraction):.8f}",
            )
        )
        rows.append((f"allele.{allele}.discovered", str(int(r.discovered))))
        rows.append((f"allele.{allele}.forced_expected", str(int(r.forced_expected))))

    return pd.DataFrame(rows, columns=["key", "value"])


def main() -> None:
    ap = argparse.ArgumentParser(description="Two-tier IronThrone genotyper: UMI consensus then diploid cell genotype.")
    ap.add_argument("--input", required=True, help="Input collapsed TSV: barcode,umi,target,count")
    ap.add_argument(
        "-o",
        "--output-prefix",
        default=None,
        help="Output prefix (default: derived from input basename)",
    )
    ap.add_argument(
        "--expected-alleles",
        default=None,
        help="Comma-separated alleles that must be considered (e.g. TGC,TTC)",
    )

    # Tier 1 (UMI)
    ap.add_argument("--min-umi-reads", type=int, default=1)
    ap.add_argument("--min-major-frac", type=float, default=0.8)
    ap.add_argument("--min-major-margin", type=int, default=0)
    ap.add_argument("--min-umi-posterior", type=float, default=0.9)
    ap.add_argument("--max-umi-other-frac", type=float, default=0.2)
    ap.add_argument("--other-dominance-threshold", type=float, default=0.8)
    ap.add_argument("--umi-error-rate", type=float, default=0.02)

    # Population-level allele discovery
    ap.add_argument("--discovery-min-umi-reads", type=int, default=4)
    ap.add_argument("--discovery-min-major-frac", type=float, default=0.95)
    ap.add_argument("--discovery-min-major-margin", type=int, default=3)
    ap.add_argument("--min-global-umis", type=int, default=3)
    ap.add_argument("--min-global-cells", type=int, default=2)
    ap.add_argument("--min-global-umi-fraction", type=float, default=0.002)
    ap.add_argument("--max-candidate-alleles", type=int, default=3)

    # Tier 2 (cell genotype)
    ap.add_argument("--min-cell-callable-umis", type=int, default=2)
    ap.add_argument("--min-genotype-posterior", type=float, default=0.6)
    ap.add_argument("--min-gq", type=float, default=3.0)
    ap.add_argument("--cell-error-rate", type=float, default=0.05)

    args = ap.parse_args()

    prefix = args.output_prefix or derive_prefix(args.input)
    umi_out = f"{prefix}.genotype.umi_calls.tsv"
    cell_out = f"{prefix}.genotype.cell_calls.tsv"
    summary_out = f"{prefix}.genotype.summary.tsv"

    raw = pd.read_csv(args.input, sep="\t")
    required = {"barcode", "umi", "target", "count"}
    missing = required - set(raw.columns)
    if missing:
        raise ValueError(f"missing required columns: {sorted(missing)}")

    df = raw[["barcode", "umi", "target", "count"]].copy()
    df["barcode"] = df["barcode"].astype(str).str.upper()
    df["umi"] = df["umi"].astype(str).str.upper()
    df["target"] = df["target"].astype(str).str.upper()
    df["count"] = pd.to_numeric(df["count"], errors="coerce").fillna(0).astype(int)
    df = df[df["count"] > 0].copy()

    if df.empty:
        empty_umi = pd.DataFrame(
            columns=[
                "barcode",
                "umi",
                "total_reads",
                "modeled_reads",
                "other_reads",
                "other_frac",
                "top_allele",
                "top_count",
                "second_allele",
                "second_count",
                "major_frac",
                "major_margin",
                "umi_call",
                "called_allele",
                "umi_posterior",
                "umi_q",
                "drop_reason",
                "candidate_alleles",
                "all_allele_counts",
                "modeled_allele_counts",
                "unexpected_alleles_present",
            ]
        )
        empty_cell = pd.DataFrame(
            columns=[
                "barcode",
                "total_umi_count",
                "callable_umi_count",
                "ambig_umi_count",
                "nocall_umi_count",
                "allele_umi_counts",
                "gt",
                "gq",
                "gt_posterior",
                "second_best_gt",
                "second_best_posterior",
                "call_reason",
            ]
        )
        empty_summary = pd.DataFrame([("input", args.input)], columns=["key", "value"])
        empty_umi.to_csv(umi_out, sep="\t", index=False)
        empty_cell.to_csv(cell_out, sep="\t", index=False)
        empty_summary.to_csv(summary_out, sep="\t", index=False)
        print("input:", args.input)
        print("candidate_alleles:")
        print("wrote:", umi_out)
        print("wrote:", cell_out)
        print("wrote:", summary_out)
        return

    grouped = df.groupby(["barcode", "umi", "target"], as_index=False)["count"].sum()
    umi_pivot = grouped.pivot_table(
        index=["barcode", "umi"], columns="target", values="count", aggfunc="sum", fill_value=0
    ).reset_index()
    umi_pivot.columns.name = None

    allele_cols = [c for c in umi_pivot.columns if c not in {"barcode", "umi"}]
    allele_cols = sorted(allele_cols)
    expected_alleles = parse_csv_list(args.expected_alleles)

    candidate_alleles, allele_stats = discover_candidate_alleles(
        umi_pivot=umi_pivot,
        allele_cols=allele_cols,
        expected_alleles=expected_alleles,
        discovery_min_umi_reads=args.discovery_min_umi_reads,
        discovery_min_major_frac=args.discovery_min_major_frac,
        discovery_min_major_margin=args.discovery_min_major_margin,
        min_global_umis=args.min_global_umis,
        min_global_cells=args.min_global_cells,
        min_global_umi_fraction=args.min_global_umi_fraction,
        max_candidate_alleles=args.max_candidate_alleles,
    )

    umi_calls = call_umis(
        umi_pivot=umi_pivot,
        allele_cols=allele_cols,
        candidate_alleles=candidate_alleles,
        min_umi_reads=args.min_umi_reads,
        min_major_frac=args.min_major_frac,
        min_major_margin=args.min_major_margin,
        min_umi_posterior=args.min_umi_posterior,
        max_umi_other_frac=args.max_umi_other_frac,
        other_dominance_threshold=args.other_dominance_threshold,
        umi_error_rate=args.umi_error_rate,
    )
    cell_calls = call_cells(
        umi_calls=umi_calls,
        candidate_alleles=candidate_alleles,
        min_cell_callable_umis=args.min_cell_callable_umis,
        min_genotype_posterior=args.min_genotype_posterior,
        min_gq=args.min_gq,
        cell_error_rate=args.cell_error_rate,
    )
    summary = build_summary(
        input_path=args.input,
        candidate_alleles=candidate_alleles,
        allele_stats=allele_stats,
        umi_calls=umi_calls,
        cell_calls=cell_calls,
        args=args,
    )

    umi_calls.to_csv(umi_out, sep="\t", index=False)
    cell_calls.to_csv(cell_out, sep="\t", index=False)
    summary.to_csv(summary_out, sep="\t", index=False)

    print("input:", args.input)
    print("candidate_alleles:", ",".join(candidate_alleles))
    print("wrote:", umi_out)
    print("wrote:", cell_out)
    print("wrote:", summary_out)


if __name__ == "__main__":
    main()
