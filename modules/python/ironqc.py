#!/usr/bin/env python3
# /// script
# dependencies = [
#   "matplotlib>=3.8.0",
#   "numpy>=2.0.0",
#   "plotly>=5.24.0",
# ]
# requires-python = ">=3.12"
# ///

from __future__ import annotations

import argparse
import csv
import html
import json
from collections import defaultdict

import numpy as np


def read_fastp_total_reads(path: str) -> tuple[int, int, bool]:
    with open(path, "rt", encoding="utf-8") as handle:
        payload = json.load(handle)
    try:
        summary = payload["summary"]
        before_filtering = summary["before_filtering"]
        value = before_filtering["total_reads"]
    except Exception as err:
        raise ValueError(f"Could not read summary.before_filtering.total_reads from {path}") from err
    total_reads_raw = int(value)
    if total_reads_raw <= 0:
        raise ValueError(f"Invalid total_reads in {path}: {total_reads_raw}")

    sequencing = str(summary.get("sequencing", "")).strip().lower()
    read2_mean_length = before_filtering.get("read2_mean_length")
    has_read2 = False
    if read2_mean_length is not None:
        try:
            has_read2 = float(read2_mean_length) > 0
        except Exception:
            has_read2 = False
    is_paired = "paired" in sequencing or has_read2
    if is_paired:
        if total_reads_raw % 2 != 0:
            raise ValueError(f"Expected even total_reads for paired-end fastp JSON in {path}, got {total_reads_raw}")
        total_reads = total_reads_raw // 2
    else:
        total_reads = total_reads_raw
    return total_reads, total_reads_raw, is_paired


def read_grouped_counts(path: str, key_columns: tuple[str, ...], count_column: str = "count") -> np.ndarray:
    by_key: dict[tuple[str, ...], int] = defaultdict(int)
    with open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Input file has no header: {path}")
        field_map = {name.strip().lower(): name for name in reader.fieldnames}
        needed = list(key_columns) + [count_column]
        missing = sorted(col for col in needed if col not in field_map)
        if missing:
            raise ValueError(f"Missing required columns in {path}: {', '.join(missing)}")

        key_cols = [field_map[col] for col in key_columns]
        count_col = field_map[count_column]
        for line_no, row in enumerate(reader, start=2):
            count_raw = str(row.get(count_col, "")).strip()
            key_values_raw = [str(row.get(col, "")).strip() for col in key_cols]
            if not any(key_values_raw) and not count_raw:
                continue
            if any(not value for value in key_values_raw) or not count_raw:
                raise ValueError(f"Invalid row at {path}:{line_no}")
            try:
                count = int(count_raw)
            except ValueError as err:
                raise ValueError(f"Invalid count '{count_raw}' at {path}:{line_no}") from err
            if count <= 0:
                continue
            key = tuple(value.upper() for value in key_values_raw)
            by_key[key] += count
    if not by_key:
        return np.array([], dtype=np.int64)
    return np.fromiter(by_key.values(), dtype=np.int64)


def read_primed_counts_and_barcode_rank(path: str) -> tuple[np.ndarray, list[tuple[str, int]]]:
    by_barcode_umi: dict[tuple[str, str], int] = defaultdict(int)
    barcode_to_umis: dict[str, set[str]] = defaultdict(set)

    with open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Input file has no header: {path}")

        field_map = {name.strip().lower(): name for name in reader.fieldnames}
        missing = sorted(col for col in ["barcode", "umi", "count"] if col not in field_map)
        if missing:
            raise ValueError(f"Missing required columns in {path}: {', '.join(missing)}")

        barcode_col = field_map["barcode"]
        umi_col = field_map["umi"]
        count_col = field_map["count"]

        for line_no, row in enumerate(reader, start=2):
            barcode = str(row.get(barcode_col, "")).strip().upper()
            umi = str(row.get(umi_col, "")).strip().upper()
            count_raw = str(row.get(count_col, "")).strip()

            if not barcode and not umi and not count_raw:
                continue
            if not barcode or not umi or not count_raw:
                raise ValueError(f"Invalid barcode/UMI/count at {path}:{line_no}")

            try:
                count = int(count_raw)
            except ValueError as err:
                raise ValueError(f"Invalid count '{count_raw}' at {path}:{line_no}") from err
            if count <= 0:
                continue

            by_barcode_umi[(barcode, umi)] += count
            barcode_to_umis[barcode].add(umi)

    if not by_barcode_umi:
        return np.array([], dtype=np.int64), []

    counts = np.fromiter(by_barcode_umi.values(), dtype=np.int64)
    ranked = sorted(
        ((barcode, len(umis)) for barcode, umis in barcode_to_umis.items()),
        key=lambda item: (-item[1], item[0]),
    )
    return counts, ranked


def build_multiplicity_histogram(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if counts.size == 0:
        return np.array([], dtype=np.float64), np.array([], dtype=np.float64)
    max_k = int(counts.max())
    hist = np.bincount(counts, minlength=max_k + 1).astype(np.float64)
    ks = np.arange(1, hist.shape[0], dtype=np.float64)
    hk = hist[1:]
    return ks, hk


def expected_unique_curve_from_histogram(ks: np.ndarray, hk: np.ndarray, fracs: np.ndarray) -> np.ndarray:
    # U(f) = sum_k h_k * (1 - (1 - f)^k), where h_k is the multiplicity histogram.
    if hk.size == 0:
        return np.zeros_like(fracs, dtype=np.float64)

    with np.errstate(divide="ignore"):
        log1mf = np.log1p(-fracs)[:, None]
        pow_term = np.exp(log1mf * ks[None, :])

    unique_expected = (hk[None, :] * (1.0 - pow_term)).sum(axis=1)
    unique_expected[0] = 0.0
    return unique_expected


def expected_marginal_unique_per_fraction(ks: np.ndarray, hk: np.ndarray, fracs: np.ndarray) -> np.ndarray:
    # dU/df = sum_k h_k * k * (1 - f)^(k - 1)
    if hk.size == 0:
        return np.zeros_like(fracs, dtype=np.float64)

    with np.errstate(divide="ignore", invalid="ignore"):
        log1mf = np.log1p(-fracs)[:, None]
        pow_term = np.exp(log1mf * (ks[None, :] - 1.0))

    # When k == 1, (1-f)^(k-1) == 1, including at f == 1.
    singleton_mask = ks == 1.0
    if np.any(singleton_mask):
        pow_term[:, singleton_mask] = 1.0

    return (hk[None, :] * ks[None, :] * pow_term).sum(axis=1)


def format_metric(value: float, decimals: int = 6) -> str:
    if np.isfinite(value):
        return f"{value:.{decimals}f}"
    return "NA"


def format_millions(value: int, decimals: int = 3) -> str:
    return f"{value / 1_000_000.0:.{decimals}f}M"


def format_percent(numerator: int, denominator: int, decimals: int = 2) -> str:
    if denominator <= 0:
        return "NA"
    return f"{(100.0 * numerator / denominator):.{decimals}f}%"


def build_fraction_grid(points: int) -> np.ndarray:
    n = max(points, 2)
    return np.linspace(0.0, 1.0, n, dtype=np.float64)


def write_curve_table(
    path: str,
    fracs: np.ndarray,
    reads_total: np.ndarray,
    reads_r1_umi: np.ndarray,
    reads_primed: np.ndarray,
    expected_umis_primed: np.ndarray,
    saturation_total_reads: np.ndarray,
    saturation_primed_reads: np.ndarray,
    saturation_r1_umi_proxy: np.ndarray,
    new_umis_per_million_total_reads: np.ndarray,
    new_umis_per_million_primed_reads: np.ndarray,
    reads_per_new_umi_total_reads: np.ndarray,
    reads_per_new_umi_primed_reads: np.ndarray,
) -> None:
    with open(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "fraction",
                "reads_total",
                "reads_with_barcode_umi_r1",
                "reads_primed",
                "expected_unique_umis_primed",
                "sequencing_saturation_total_reads",
                "sequencing_saturation_primed_reads",
                "sequencing_saturation_r1_umi_reads_proxy",
                "expected_new_umis_per_million_total_reads",
                "expected_new_umis_per_million_primed_reads",
                "expected_total_reads_per_new_umi",
                "expected_primed_reads_per_new_umi",
            ]
        )
        for (
            frac,
            r_total,
            r_r1,
            r_primed,
            exp_u,
            sat_total,
            sat_primed,
            sat_r1_proxy,
            per_m_total,
            per_m_primed,
            reads_per_new_total,
            reads_per_new_primed,
        ) in zip(
            fracs,
            reads_total,
            reads_r1_umi,
            reads_primed,
            expected_umis_primed,
            saturation_total_reads,
            saturation_primed_reads,
            saturation_r1_umi_proxy,
            new_umis_per_million_total_reads,
            new_umis_per_million_primed_reads,
            reads_per_new_umi_total_reads,
            reads_per_new_umi_primed_reads,
        ):
            writer.writerow(
                [
                    f"{frac:.8f}",
                    int(round(float(r_total))),
                    int(round(float(r_r1))),
                    int(round(float(r_primed))),
                    f"{float(exp_u):.6f}",
                    f"{float(sat_total):.8f}",
                    f"{float(sat_primed):.8f}",
                    f"{float(sat_r1_proxy):.8f}",
                    format_metric(float(per_m_total), decimals=6),
                    format_metric(float(per_m_primed), decimals=6),
                    format_metric(float(reads_per_new_total), decimals=4),
                    format_metric(float(reads_per_new_primed), decimals=4),
                ]
            )


def write_summary_table(
    path: str,
    total_reads: int,
    fastp_total_reads_raw: int,
    fastp_is_paired: bool,
    observed_r1_umi_reads: int,
    observed_primed_reads: int,
    inferred_non_umi_reads: int,
    inferred_not_primed_reads: int,
    unique_r1_umis: int,
    unique_primed_umis: int,
    expected_full_depth: float,
    saturation_total_full_depth: float,
    saturation_primed_full_depth: float,
    saturation_r1_proxy_full_depth: float,
    singleton_primed_umis: int,
    full_depth_new_umis_per_million_total_reads: float,
    full_depth_new_umis_per_million_primed_reads: float,
    full_depth_total_reads_per_new_umi: float,
    full_depth_primed_reads_per_new_umi: float,
) -> None:
    with open(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerow(["total_reads_before_filtering", total_reads])
        writer.writerow(["total_reads_before_filtering_m", f"{total_reads / 1_000_000.0:.4f}m"])
        writer.writerow(["fastp_total_reads_before_filtering_raw", fastp_total_reads_raw])
        writer.writerow(["fastp_total_reads_before_filtering_raw_m", f"{fastp_total_reads_raw / 1_000_000.0:.4f}m"])
        writer.writerow(["fastp_total_reads_raw_was_paired_end", "true" if fastp_is_paired else "false"])
        writer.writerow(["observed_reads_with_barcode_umi_r1", observed_r1_umi_reads])
        writer.writerow(["observed_reads_with_barcode_umi_r1_m", f"{observed_r1_umi_reads / 1_000_000.0:.4f}m"])
        writer.writerow(["observed_reads_primed", observed_primed_reads])
        writer.writerow(["observed_reads_primed_m", f"{observed_primed_reads / 1_000_000.0:.4f}m"])
        writer.writerow(["inferred_reads_without_barcode_umi", inferred_non_umi_reads])
        writer.writerow(["inferred_reads_without_barcode_umi_m", f"{inferred_non_umi_reads / 1_000_000.0:.4f}m"])
        writer.writerow(
            [
                "inferred_reads_not_primed_or_without_umi",
                inferred_not_primed_reads,
            ]
        )
        writer.writerow(
            [
                "inferred_reads_not_primed_or_without_umi_m",
                f"{inferred_not_primed_reads / 1_000_000.0:.4f}m",
            ]
        )
        writer.writerow(["observed_unique_barcode_umis_r1", unique_r1_umis])
        writer.writerow(["observed_unique_barcode_umis_primed", unique_primed_umis])
        writer.writerow(["singleton_barcode_umis_primed", singleton_primed_umis])
        writer.writerow(["expected_unique_primed_at_full_depth", f"{expected_full_depth:.6f}"])
        writer.writerow(["sequencing_saturation_total_reads_at_full_depth", f"{saturation_total_full_depth:.8f}"])
        writer.writerow(
            [
                "sequencing_saturation_primed_reads_at_full_depth",
                f"{saturation_primed_full_depth:.8f}",
            ]
        )
        writer.writerow(
            [
                "sequencing_saturation_r1_umi_reads_proxy_at_full_depth",
                f"{saturation_r1_proxy_full_depth:.8f}",
            ]
        )
        writer.writerow(
            [
                "expected_new_umis_per_million_total_reads_at_full_depth",
                format_metric(full_depth_new_umis_per_million_total_reads, decimals=6),
            ]
        )
        writer.writerow(
            [
                "expected_new_umis_per_million_primed_reads_at_full_depth",
                format_metric(full_depth_new_umis_per_million_primed_reads, decimals=6),
            ]
        )
        writer.writerow(
            [
                "expected_total_reads_per_new_umi_at_full_depth",
                format_metric(full_depth_total_reads_per_new_umi, decimals=4),
            ]
        )
        writer.writerow(
            [
                "expected_primed_reads_per_new_umi_at_full_depth",
                format_metric(full_depth_primed_reads_per_new_umi, decimals=4),
            ]
        )


def plot_curve(
    output_image: str,
    reads_total: np.ndarray,
    expected_umis_primed: np.ndarray,
    saturation_total_reads: np.ndarray,
    saturation_primed_reads: np.ndarray,
    saturation_r1_proxy: np.ndarray,
    observed_primed_reads: int,
    total_reads: int,
    title: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, MultipleLocator

    fig, (ax_top, ax_bottom) = plt.subplots(
        2,
        1,
        figsize=(6.5, 6.5),
        dpi=200,
        sharex=True,
        gridspec_kw={"height_ratios": [2.0, 1.0]},
    )

    ax_top.plot(reads_total, expected_umis_primed, color="#2F6F7E", linewidth=1.8)
    ax_top.set_ylabel("Expected Unique UMIs (Primed)")
    ax_top.grid(True, linestyle=":", linewidth=0.5, alpha=0.7)
    ax_top.set_title(title)

    sat_total_pct = saturation_total_reads * 100.0
    sat_primed_pct = saturation_primed_reads * 100.0
    sat_r1_pct = saturation_r1_proxy * 100.0
    ax_bottom.plot(reads_total, sat_total_pct, color="#B75D4A", linewidth=1.8, label="Total-Reads Denominator")
    ax_bottom.plot(
        reads_total,
        sat_primed_pct,
        color="#4B5563",
        linewidth=1.4,
        linestyle="--",
        label="Primed-Reads Denominator (10x-like)",
    )
    ax_bottom.plot(
        reads_total,
        sat_r1_pct,
        color="#9CA3AF",
        linewidth=1.2,
        linestyle=":",
        label="R1-UMI Denominator (proxy)",
    )
    ax_bottom.set_xlabel("Total Reads Sequenced (m)")
    ax_bottom.set_ylabel("Saturation (%)")
    ax_bottom.grid(True, linestyle=":", linewidth=0.5, alpha=0.7)
    ymax = max(float(np.max(sat_total_pct)), float(np.max(sat_primed_pct)), float(np.max(sat_r1_pct)), 5.0)
    ax_bottom.set_ylim(bottom=0.0, top=ymax * 1.05)
    ax_bottom.legend(loc="lower right", fontsize=7)

    if observed_primed_reads > 0:
        ax_top.axvline(observed_primed_reads, color="#6B7280", linestyle="--", linewidth=1.0)
        ax_bottom.axvline(observed_primed_reads, color="#6B7280", linestyle="--", linewidth=1.0)
    if total_reads > 0:
        ax_top.axvline(total_reads, color="#374151", linestyle="-.", linewidth=1.0)
        ax_bottom.axvline(total_reads, color="#374151", linestyle="-.", linewidth=1.0)

    million_fmt = FuncFormatter(lambda x, _: f"{int(x / 1_000_000)}m")
    comma_fmt = FuncFormatter(lambda x, _: f"{int(x):,}" if x >= 0 else f"{x:,}")
    ax_bottom.xaxis.set_major_locator(MultipleLocator(1_000_000))
    ax_bottom.xaxis.set_major_formatter(million_fmt)
    ax_top.yaxis.set_major_formatter(comma_fmt)

    fig.tight_layout()
    fig.savefig(output_image)
    plt.close(fig)


def write_html_dashboard(
    output_html: str,
    title: str,
    reads_total: np.ndarray,
    expected_umis_primed: np.ndarray,
    saturation_total_reads: np.ndarray,
    saturation_primed_reads: np.ndarray,
    saturation_r1_proxy: np.ndarray,
    new_umis_per_million_total_reads: np.ndarray,
    new_umis_per_million_primed_reads: np.ndarray,
    total_reads: int,
    fastp_total_reads_raw: int,
    fastp_is_paired: bool,
    observed_r1_umi_reads: int,
    observed_primed_reads: int,
    unique_primed_umis: int,
    barcode_ranks: np.ndarray,
    barcode_umi_counts: np.ndarray,
) -> None:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=4,
        cols=1,
        shared_xaxes=False,
        vertical_spacing=0.07,
        row_heights=[0.24, 0.24, 0.24, 0.28],
        subplot_titles=(
            "Expected Unique UMIs (Primed)",
            "Sequencing Saturation",
            "Marginal Yield",
            "Barcode Rank (Primed)",
        ),
    )

    sat_total_pct = saturation_total_reads * 100.0
    sat_primed_pct = saturation_primed_reads * 100.0
    sat_r1_pct = saturation_r1_proxy * 100.0
    marginal_total_for_plot = np.where(new_umis_per_million_total_reads > 0.0, new_umis_per_million_total_reads, np.nan)
    marginal_primed_for_plot = np.where(
        new_umis_per_million_primed_reads > 0.0,
        new_umis_per_million_primed_reads,
        np.nan,
    )

    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=expected_umis_primed,
            mode="lines",
            name="Expected unique UMIs (primed)",
            line={"color": "#2F6F7E", "width": 2.4},
        ),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=sat_total_pct,
            mode="lines",
            name="Saturation: total reads",
            line={"color": "#B75D4A", "width": 2.2},
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=sat_primed_pct,
            mode="lines",
            name="Saturation: primed (10x-like)",
            line={"color": "#4B5563", "width": 2.0, "dash": "dash"},
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=sat_r1_pct,
            mode="lines",
            name="Saturation: R1 UMI proxy",
            line={"color": "#9CA3AF", "width": 1.8, "dash": "dot"},
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=marginal_total_for_plot,
            mode="lines",
            name="New UMIs / 1m total reads",
            line={"color": "#B75D4A", "width": 2.2},
        ),
        row=3,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=reads_total,
            y=marginal_primed_for_plot,
            mode="lines",
            name="New UMIs / 1m primed reads",
            line={"color": "#2F6F7E", "width": 2.0, "dash": "dash"},
        ),
        row=3,
        col=1,
    )
    if barcode_ranks.size > 0 and barcode_umi_counts.size > 0:
        fig.add_trace(
            go.Scatter(
                x=barcode_ranks,
                y=barcode_umi_counts,
                mode="lines",
                name="Barcode rank: UMIs per barcode",
                line={"color": "#2F6F7E", "width": 2.0},
            ),
            row=4,
            col=1,
        )

    if observed_primed_reads > 0:
        for row_idx in (1, 2, 3):
            fig.add_vline(
                x=observed_primed_reads,
                line_width=1.0,
                line_dash="dash",
                line_color="#6B7280",
                row=row_idx,
                col=1,
            )
    if total_reads > 0:
        for row_idx in (1, 2, 3):
            fig.add_vline(
                x=total_reads,
                line_width=1.0,
                line_dash="dashdot",
                line_color="#374151",
                row=row_idx,
                col=1,
            )

    max_reads = float(np.max(reads_total)) if reads_total.size else 0.0
    tickvals = np.arange(0.0, max_reads + 1_000_000.0, 1_000_000.0, dtype=np.float64)
    if tickvals.size == 0:
        tickvals = np.array([0.0], dtype=np.float64)
    ticktext = [f"{int(v / 1_000_000)}m" for v in tickvals]
    for row_idx in (1, 2, 3):
        fig.update_xaxes(
            row=row_idx,
            col=1,
            tickmode="array",
            tickvals=tickvals.tolist(),
            ticktext=ticktext,
        )
    fig.update_yaxes(title_text="Expected unique UMIs", row=1, col=1, separatethousands=True)
    fig.update_yaxes(title_text="Saturation (%)", row=2, col=1)
    fig.update_yaxes(title_text="New UMIs / 1m reads (log)", row=3, col=1, type="log")
    fig.update_xaxes(title_text="Total reads sequenced (m)", row=3, col=1)
    fig.update_xaxes(
        title_text="Barcode rank (log)",
        row=4,
        col=1,
        type="log",
    )
    fig.update_yaxes(
        title_text="UMIs / barcode (log)",
        row=4,
        col=1,
        type="log",
    )

    fig.update_layout(
        title=None,
        template="plotly_white",
        height=1560,
        width=1100,
        legend={
            "orientation": "h",
            "yanchor": "bottom",
            "y": 1.08,
            "xanchor": "center",
            "x": 0.5,
            "font": {"size": 14},
        },
        margin={"l": 70, "r": 30, "t": 110, "b": 70},
    )

    cards = [
        ("Total reads", format_millions(total_reads)),
        (
            "R1 barcode+UMI reads",
            (f"{format_millions(observed_r1_umi_reads)} ({format_percent(observed_r1_umi_reads, total_reads)} yield)"),
        ),
        (
            "Primed reads",
            (f"{format_millions(observed_primed_reads)} ({format_percent(observed_primed_reads, total_reads)} yield)"),
        ),
        (
            "Unique primed barcode+UMIs",
            f"{unique_primed_umis:,}",
        ),
    ]
    if fastp_is_paired:
        cards.append(("fastp raw reads (R1+R2)", format_millions(fastp_total_reads_raw)))
    cards_html = "".join(
        (
            "<div class='card'>"
            f"<div class='card-label'>{html.escape(label)}</div>"
            f"<div class='card-value'>{html.escape(value)}</div>"
            "</div>"
        )
        for label, value in cards
    )
    fig_html = fig.to_html(full_html=False, include_plotlyjs=True, config={"displaylogo": False, "responsive": True})

    with open(output_html, "wt", encoding="utf-8") as handle:
        handle.write(
            f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>{html.escape(title)}</title>
  <style>
    body {{
      margin: 0;
      font-family: "IBM Plex Sans", "Segoe UI", sans-serif;
      background: linear-gradient(180deg, #f6f7f9 0%, #ffffff 100%);
      color: #111827;
      transition: background 180ms ease, color 180ms ease;
    }}
    .wrap {{
      max-width: 1200px;
      margin: 0 auto;
      padding: 18px 18px 28px 18px;
    }}
    .topbar {{
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 12px;
      margin-bottom: 10px;
    }}
    .theme-toggle {{
      display: inline-flex;
      align-items: center;
      gap: 9px;
      font-size: 12px;
      color: #111827;
      user-select: none;
      cursor: pointer;
    }}
    .theme-toggle input {{
      position: absolute;
      width: 0;
      height: 0;
      opacity: 0;
      pointer-events: none;
    }}
    .theme-toggle .switch {{
      position: relative;
      width: 44px;
      height: 22px;
      border-radius: 999px;
      background: #ffffff;
      border: 1px solid currentColor;
      transition: background 160ms ease, border-color 160ms ease;
      flex: none;
    }}
    .theme-toggle:hover .switch {{
      border-color: currentColor;
    }}
    .theme-toggle .switch::after {{
      content: "";
      position: absolute;
      top: 2px;
      left: 2px;
      width: 16px;
      height: 16px;
      border-radius: 50%;
      background: currentColor;
      border: 1px solid currentColor;
      transition: transform 170ms ease;
    }}
    .theme-toggle input:checked + .switch {{
      background: #ffffff;
      border-color: currentColor;
    }}
    .theme-toggle input:checked + .switch::after {{
      transform: translateX(22px);
    }}
    .theme-toggle input:focus-visible + .switch {{
      outline: 1px solid #2563eb;
      outline-offset: 2px;
    }}
    .theme-toggle .theme-label {{
      font-weight: 500;
      letter-spacing: 0.01em;
    }}
    .cards {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
      gap: 10px;
      margin-bottom: 12px;
    }}
    .dash-title {{
      font-size: 22px;
      font-weight: 600;
      letter-spacing: -0.02em;
      margin: 2px;
      color: #111827;
    }}
    .card {{
      background: #ffffff;
      border: 1px solid #e5e7eb;
      border-radius: 10px;
      padding: 10px 12px;
      box-shadow: 0 2px 8px rgba(15, 23, 42, 0.05);
    }}
    .card-label {{
      font-size: 12px;
      color: #6b7280;
      margin-bottom: 3px;
    }}
    .card-value {{
      font-size: 18px;
      font-weight: 600;
      color: #111827;
      letter-spacing: -0.02em;
    }}
    .figure {{
      background: #ffffff;
      border: 1px solid #e5e7eb;
      border-radius: 12px;
      padding: 8px;
      box-shadow: 0 2px 8px rgba(15, 23, 42, 0.05);
    }}
    .figure .plotly-graph-div {{
      margin-left: auto !important;
      margin-right: auto !important;
    }}
    body.dark {{
      background: #080808;
      color: #e7e7e7;
    }}
    body.dark .dash-title {{
      color: #f5f5f5;
    }}
    body.dark .theme-toggle {{
      color: #f5f5f5;
    }}
    body.dark .theme-toggle .switch {{
      background: #080808;
      border-color: currentColor;
    }}
    body.dark .theme-toggle:hover .switch {{
      border-color: currentColor;
    }}
    body.dark .theme-toggle input:checked + .switch {{
      background: #080808;
      border-color: currentColor;
    }}
    body.dark .theme-toggle .switch::after {{
      background: currentColor;
      border-color: currentColor;
    }}
    body.dark .theme-toggle input:focus-visible + .switch {{
      outline: 1px solid #93c5fd;
    }}
    body.dark .card,
    body.dark .figure {{
      background: #111112;
      border-color: #2f2f33;
      box-shadow: none;
    }}
    body.dark .figure {{
      background: #0b0b0c;
    }}
    body.dark .card-label {{
      color: #a3a3a3;
    }}
    body.dark .card-value {{
      color: #f2f2f2;
    }}
  </style>
</head>
<body>
  <div class="wrap">
    <div class="topbar">
      <div class="dash-title">{html.escape(title)}</div>
      <label class="theme-toggle" for="theme-toggle">
        <input type="checkbox" id="theme-toggle" />
        <span class="switch" aria-hidden="true"></span>
        <span class="theme-label">Dark mode</span>
      </label>
    </div>
    <div class="cards">{cards_html}</div>
    <div class="figure">{fig_html}</div>
  </div>
  <script>
    (function () {{
      var themeToggle = document.getElementById("theme-toggle");
      var plotEl = document.querySelector(".plotly-graph-div");
      var storageKey = "ironthrone_ironqc_theme";

      function applyTheme(dark) {{
        document.body.classList.toggle("dark", dark);
        if (plotEl && window.Plotly) {{
          Plotly.relayout(plotEl, dark ? {{
            "paper_bgcolor": "#0b0b0c",
            "plot_bgcolor": "#0b0b0c",
            "font.color": "#e5e7eb",
            "legend.font.color": "#e5e7eb",
            "xaxis.gridcolor": "#2a2a2d",
            "xaxis.zerolinecolor": "#3b3b40",
            "xaxis.linecolor": "#3b3b40",
            "xaxis2.gridcolor": "#2a2a2d",
            "xaxis2.zerolinecolor": "#3b3b40",
            "xaxis2.linecolor": "#3b3b40",
            "xaxis3.gridcolor": "#2a2a2d",
            "xaxis3.zerolinecolor": "#3b3b40",
            "xaxis3.linecolor": "#3b3b40",
            "xaxis4.gridcolor": "#2a2a2d",
            "xaxis4.zerolinecolor": "#3b3b40",
            "xaxis4.linecolor": "#3b3b40",
            "yaxis.gridcolor": "#2a2a2d",
            "yaxis.zerolinecolor": "#3b3b40",
            "yaxis.linecolor": "#3b3b40",
            "yaxis2.gridcolor": "#2a2a2d",
            "yaxis2.zerolinecolor": "#3b3b40",
            "yaxis2.linecolor": "#3b3b40",
            "yaxis3.gridcolor": "#2a2a2d",
            "yaxis3.zerolinecolor": "#3b3b40",
            "yaxis3.linecolor": "#3b3b40",
            "yaxis4.gridcolor": "#2a2a2d",
            "yaxis4.zerolinecolor": "#3b3b40",
            "yaxis4.linecolor": "#3b3b40",
            "annotations[0].font.color": "#e5e7eb",
            "annotations[1].font.color": "#e5e7eb",
            "annotations[2].font.color": "#e5e7eb",
            "annotations[3].font.color": "#e5e7eb"
          }} : {{
            "paper_bgcolor": "#ffffff",
            "plot_bgcolor": "#ffffff",
            "font.color": "#2a3f5f",
            "legend.font.color": "#2a3f5f",
            "xaxis.gridcolor": "#EBF0F8",
            "xaxis.zerolinecolor": "#EBF0F8",
            "xaxis.linecolor": "#EBF0F8",
            "xaxis2.gridcolor": "#EBF0F8",
            "xaxis2.zerolinecolor": "#EBF0F8",
            "xaxis2.linecolor": "#EBF0F8",
            "xaxis3.gridcolor": "#EBF0F8",
            "xaxis3.zerolinecolor": "#EBF0F8",
            "xaxis3.linecolor": "#EBF0F8",
            "xaxis4.gridcolor": "#EBF0F8",
            "xaxis4.zerolinecolor": "#EBF0F8",
            "xaxis4.linecolor": "#EBF0F8",
            "yaxis.gridcolor": "#EBF0F8",
            "yaxis.zerolinecolor": "#EBF0F8",
            "yaxis.linecolor": "#EBF0F8",
            "yaxis2.gridcolor": "#EBF0F8",
            "yaxis2.zerolinecolor": "#EBF0F8",
            "yaxis2.linecolor": "#EBF0F8",
            "yaxis3.gridcolor": "#EBF0F8",
            "yaxis3.zerolinecolor": "#EBF0F8",
            "yaxis3.linecolor": "#EBF0F8",
            "yaxis4.gridcolor": "#EBF0F8",
            "yaxis4.zerolinecolor": "#EBF0F8",
            "yaxis4.linecolor": "#EBF0F8",
            "annotations[0].font.color": "#2a3f5f",
            "annotations[1].font.color": "#2a3f5f",
            "annotations[2].font.color": "#2a3f5f",
            "annotations[3].font.color": "#2a3f5f"
          }});
        }}
      }}

      var saved = localStorage.getItem(storageKey);
      var dark = saved === "dark";
      themeToggle.checked = dark;
      applyTheme(dark);

      themeToggle.addEventListener("change", function () {{
        var nowDark = themeToggle.checked;
        localStorage.setItem(storageKey, nowDark ? "dark" : "light");
        applyTheme(nowDark);
      }});
    }})();
  </script>
</body>
</html>
"""
        )


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Generate IronQC from total reads, R1 barcode/UMI counts, and collapsed primed reads."
    )
    ap.add_argument("--umi-counts", required=True, help="Input TSV with barcode,umi,count from parse stage.")
    ap.add_argument(
        "--collapsed",
        required=True,
        help="Input collapsed TSV with barcode,umi,target,count used for primed-read saturation.",
    )
    ap.add_argument("--fastp-json", required=True, help="Input fastp JSON report.")
    ap.add_argument("--output-prefix", required=True, help="Output prefix.")
    ap.add_argument(
        "--output-image",
        default=None,
        help="Output image path (default: <prefix>.qc.ironqc.png).",
    )
    ap.add_argument(
        "--output-table",
        default=None,
        help="Output curve table path (default: <prefix>.qc.ironqc.tsv).",
    )
    ap.add_argument(
        "--output-summary",
        default=None,
        help="Output summary table path (default: <prefix>.qc.ironqc.summary.tsv).",
    )
    ap.add_argument(
        "--output-html",
        default=None,
        help="Output standalone HTML dashboard (default: <prefix>.qc.ironqc.html).",
    )
    ap.add_argument("--points", type=int, default=200, help="Number of curve points (default: 200).")
    ap.add_argument("--title", default="IronQC Sequencing Saturation Curve", help="Plot title.")
    return ap.parse_args()


def main() -> int:
    args = parse_args()
    prefix = args.output_prefix
    output_image = args.output_image or f"{prefix}.qc.ironqc.png"
    output_table = args.output_table or f"{prefix}.qc.ironqc.tsv"
    output_summary = args.output_summary or f"{prefix}.qc.ironqc.summary.tsv"
    output_html = args.output_html or f"{prefix}.qc.ironqc.html"

    r1_umi_counts = read_grouped_counts(args.umi_counts, ("barcode", "umi"))
    if r1_umi_counts.size == 0:
        raise ValueError(f"No barcode/UMI counts found in {args.umi_counts}")
    primed_counts, barcode_ranked = read_primed_counts_and_barcode_rank(args.collapsed)
    barcode_ranks = np.arange(1, len(barcode_ranked) + 1, dtype=np.int64)
    barcode_umi_counts = np.array([umi_count for _, umi_count in barcode_ranked], dtype=np.int64)

    observed_r1_umi_reads = int(r1_umi_counts.sum())
    unique_r1_umis = int(r1_umi_counts.size)
    observed_primed_reads = int(primed_counts.sum())
    unique_primed_umis = int(primed_counts.size)

    total_reads, fastp_total_reads_raw, fastp_is_paired = read_fastp_total_reads(args.fastp_json)

    inferred_non_umi_reads = max(total_reads - observed_r1_umi_reads, 0)
    inferred_not_primed_reads = max(total_reads - observed_primed_reads, 0)

    fracs = build_fraction_grid(args.points)
    ks, hk = build_multiplicity_histogram(primed_counts)
    expected_umis = expected_unique_curve_from_histogram(ks, hk, fracs)
    dU_df = expected_marginal_unique_per_fraction(ks, hk, fracs)
    reads_total = fracs * float(total_reads)
    reads_r1_umi = fracs * float(observed_r1_umi_reads)
    reads_primed = fracs * float(observed_primed_reads)

    saturation_total_reads = np.zeros_like(fracs, dtype=np.float64)
    saturation_primed_reads = np.zeros_like(fracs, dtype=np.float64)
    saturation_r1_proxy = np.zeros_like(fracs, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        mask_total = reads_total > 0
        mask_primed = reads_primed > 0
        mask_r1 = reads_r1_umi > 0
        saturation_total_reads[mask_total] = 1.0 - (expected_umis[mask_total] / reads_total[mask_total])
        saturation_primed_reads[mask_primed] = 1.0 - (expected_umis[mask_primed] / reads_primed[mask_primed])
        saturation_r1_proxy[mask_r1] = 1.0 - (expected_umis[mask_r1] / reads_r1_umi[mask_r1])
    saturation_total_reads = np.clip(saturation_total_reads, 0.0, 1.0)
    saturation_primed_reads = np.clip(saturation_primed_reads, 0.0, 1.0)
    saturation_r1_proxy = np.clip(saturation_r1_proxy, 0.0, 1.0)

    if total_reads > 0:
        dU_dR_total = dU_df / float(total_reads)
    else:
        dU_dR_total = np.zeros_like(fracs, dtype=np.float64)
    if observed_primed_reads > 0:
        dU_dR_primed = dU_df / float(observed_primed_reads)
    else:
        dU_dR_primed = np.zeros_like(fracs, dtype=np.float64)

    new_umis_per_million_total_reads = dU_dR_total * 1_000_000.0
    new_umis_per_million_primed_reads = dU_dR_primed * 1_000_000.0

    reads_per_new_umi_total_reads = np.full_like(fracs, np.inf, dtype=np.float64)
    reads_per_new_umi_primed_reads = np.full_like(fracs, np.inf, dtype=np.float64)
    positive_total = dU_dR_total > 0.0
    positive_primed = dU_dR_primed > 0.0
    reads_per_new_umi_total_reads[positive_total] = 1.0 / dU_dR_total[positive_total]
    reads_per_new_umi_primed_reads[positive_primed] = 1.0 / dU_dR_primed[positive_primed]

    singleton_primed_umis = int(np.count_nonzero(primed_counts == 1))
    expected_full_depth = float(expected_umis[-1])
    saturation_total_full_depth = float(saturation_total_reads[-1])
    saturation_primed_full_depth = float(saturation_primed_reads[-1])
    saturation_r1_proxy_full_depth = float(saturation_r1_proxy[-1])
    full_depth_new_umis_per_million_total_reads = float(new_umis_per_million_total_reads[-1])
    full_depth_new_umis_per_million_primed_reads = float(new_umis_per_million_primed_reads[-1])
    full_depth_total_reads_per_new_umi = float(reads_per_new_umi_total_reads[-1])
    full_depth_primed_reads_per_new_umi = float(reads_per_new_umi_primed_reads[-1])

    write_curve_table(
        output_table,
        fracs,
        reads_total,
        reads_r1_umi,
        reads_primed,
        expected_umis,
        saturation_total_reads,
        saturation_primed_reads,
        saturation_r1_proxy,
        new_umis_per_million_total_reads,
        new_umis_per_million_primed_reads,
        reads_per_new_umi_total_reads,
        reads_per_new_umi_primed_reads,
    )
    write_summary_table(
        output_summary,
        total_reads,
        fastp_total_reads_raw,
        fastp_is_paired,
        observed_r1_umi_reads,
        observed_primed_reads,
        inferred_non_umi_reads,
        inferred_not_primed_reads,
        unique_r1_umis,
        unique_primed_umis,
        expected_full_depth,
        saturation_total_full_depth,
        saturation_primed_full_depth,
        saturation_r1_proxy_full_depth,
        singleton_primed_umis,
        full_depth_new_umis_per_million_total_reads,
        full_depth_new_umis_per_million_primed_reads,
        full_depth_total_reads_per_new_umi,
        full_depth_primed_reads_per_new_umi,
    )
    plot_curve(
        output_image,
        reads_total,
        expected_umis,
        saturation_total_reads,
        saturation_primed_reads,
        saturation_r1_proxy,
        observed_primed_reads,
        total_reads,
        args.title,
    )
    write_html_dashboard(
        output_html=output_html,
        title=args.title,
        reads_total=reads_total,
        expected_umis_primed=expected_umis,
        saturation_total_reads=saturation_total_reads,
        saturation_primed_reads=saturation_primed_reads,
        saturation_r1_proxy=saturation_r1_proxy,
        new_umis_per_million_total_reads=new_umis_per_million_total_reads,
        new_umis_per_million_primed_reads=new_umis_per_million_primed_reads,
        total_reads=total_reads,
        fastp_total_reads_raw=fastp_total_reads_raw,
        fastp_is_paired=fastp_is_paired,
        observed_r1_umi_reads=observed_r1_umi_reads,
        observed_primed_reads=observed_primed_reads,
        unique_primed_umis=unique_primed_umis,
        barcode_ranks=barcode_ranks,
        barcode_umi_counts=barcode_umi_counts,
    )

    print(
        f"[qc] observed_r1_umi_reads={observed_r1_umi_reads} ({observed_r1_umi_reads / 1_000_000.0:.3f}m) "
        f"unique_r1_umis={unique_r1_umis}"
    )
    print(
        f"[qc] observed_primed_reads={observed_primed_reads} "
        f"({observed_primed_reads / 1_000_000.0:.3f}m) "
        f"unique_primed_umis={unique_primed_umis}"
    )
    print(f"[qc] inferred_non_umi_reads={inferred_non_umi_reads} ({inferred_non_umi_reads / 1_000_000.0:.3f}m)")
    print(
        "[qc] inferred_reads_not_primed_or_without_umi="
        f"{inferred_not_primed_reads} ({inferred_not_primed_reads / 1_000_000.0:.3f}m)"
    )
    print(f"[qc] total_reads_before_filtering={total_reads} ({total_reads / 1_000_000.0:.3f}m)")
    print(
        "[qc] fastp_total_reads_before_filtering_raw="
        f"{fastp_total_reads_raw} ({fastp_total_reads_raw / 1_000_000.0:.3f}m) "
        f"paired_end={str(fastp_is_paired).lower()}"
    )
    print(f"[output] {output_table}")
    print(f"[output] {output_summary}")
    print(f"[output] {output_image}")
    print(f"[output] {output_html}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
