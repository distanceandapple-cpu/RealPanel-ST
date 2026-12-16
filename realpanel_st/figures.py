"""Regenerate manuscript Figures 1–6 directly from the RealPanel-ST Hugging Face dataset."""

from __future__ import annotations

from itertools import product
from pathlib import Path
from typing import Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

from .data import load_dataframe

METHODS = ["Tangram", "Ridge", "kNN", "SpaGE", "stPlus", "SpaLSTF"]
COL = dict(zip(METHODS, ["#075c93", "#8d6a26", "#b54120", "#127c68", "#703e9b", "#787c84"]))
MARK = dict(zip(METHODS, ["o", "s", "^", "D", "v", "P"]))
GRADES = {
    1: ("Diagnostic only", "#d9dde0"),
    2: ("One-donor regional evidence", "#f0c783"),
    3: ("Two-donor regional exploration", "#88b8d2"),
    4: ("Joint-QC-passed pair", "#5ab6a4"),
}
SCOPES = ["DLPFC Br6432 → Br5314", "DLPFC Br5314 → Br6432", "Pancreas HG1 → HG2"]
RETENTION = ["4.3%", "21.6%", "50%", "75%", "100%"]


def _configure_style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": "#1c2a34",
            "axes.edgecolor": "#5c6a74",
            "text.color": "#1c2a34",
            "xtick.color": "#283842",
            "ytick.color": "#283842",
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )


def _finish(fig, out_dir: Path, number: int):
    for suffix in ("png", "pdf"):
        fig.savefig(out_dir / f"figure_{number}.{suffix}", dpi=320)
    plt.close(fig)


def _panel(ax, letter: str, title: str):
    ax.set_title(f"{letter}   {title}", loc="left", fontsize=11, weight="bold", pad=9)


def _bars(ax, xpos, val, low, high, color, marker="o", size=23):
    ax.vlines(xpos, low, high, color=color, alpha=0.8, linewidth=1)
    ax.scatter(xpos, val, c=color, marker=marker, s=size, zorder=3, edgecolors="white", linewidths=0.45)


def _method_handles():
    return [Line2D([0], [0], color=COL[m], marker=MARK[m], linewidth=1.5, markersize=5, label=m) for m in METHODS]


def _figure_1(records: pd.DataFrame, out_dir: Path):
    fig = plt.figure(figsize=(10.7, 6.3), layout="constrained")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.0])
    ax = fig.add_subplot(gs[0])
    diagram = fig.add_subplot(gs[1])
    _panel(ax, "A", "Registered cohorts and separate CRC pairing")
    ax.set(xlim=(0, 5), ylim=(15.4, -0.7))
    ax.axis("off")
    for x, name in zip([0.04, 2.88, 3.79, 4.53], ["Cohort", "T3a cases", "Methods", "T3b tier"]):
        ax.text(x, -0.12, name, fontsize=8.3, weight="bold", ha="left" if x < 1 else "center")
    for i, row in enumerate(records.itertuples(index=False)):
        y = i + 0.7 + (0.67 if i == 13 else 0)
        if i == 13:
            ax.axhline(y - 0.54, color="#b0bdc4", lw=0.9)
        if i % 2 == 0:
            ax.axhspan(y - 0.42, y + 0.42, color="#f2f5f6", zorder=0)
        ax.text(0.04, y, row.display_name, va="center", fontsize=8.6, weight="bold" if i == 13 else "normal")
        ax.text(2.88, y, str(int(row.t3a_cases)) if i < 13 else "—", ha="center", va="center")
        ax.text(3.79, y, int(row.common_methods), ha="center", va="center")
        ax.scatter(4.53, y, c=GRADES[int(row.t3b_tier)][1], s=235, marker="s", edgecolor="#c1cbd1", linewidth=0.4)
        ax.text(4.53, y, int(row.t3b_tier), ha="center", va="center", fontsize=8)
    _panel(diagram, "B", "T0–T3 protocol and scored references")
    diagram.set(xlim=(0, 1), ylim=(0, 1))
    diagram.axis("off")
    lines = [
        ("T0 / T1 / T2  ·  Controlled WTS", "Random list / actual list / count perturbation\nScore on hidden WTS targets.", "#e7f2f8"),
        ("T3a  ·  Measured targeted replay", "Restrict a broad targeted assay to its input panel.\nScore on hidden targets measured in that assay.", "#e4f2ec"),
        ("T3b  ·  Paired regional transfer", "Run real targeted input on matched regions.\nScore on hidden WTS targets.", "#f8efe0"),
        ("T3c  ·  Input diagnostics", "Compare simulated and measured input statistics.\nNo prediction performance endpoint.", "#edf0f2"),
    ]
    for i, (title, desc, fill) in enumerate(lines):
        top = 0.955 - 0.24 * i
        diagram.add_patch(FancyBboxPatch((0.008, top - 0.176), 0.973, 0.176, boxstyle="round,pad=0.009", facecolor=fill, edgecolor="none"))
        diagram.text(0.04, top - 0.045, title, fontsize=10.1, weight="bold", va="center")
        diagram.text(0.04, top - 0.090, desc, fontsize=8.8, va="top", linespacing=1.42)
    _finish(fig, out_dir, 1)


def _figures_2_3(depth_curves: pd.DataFrame, depth_margins: pd.DataFrame, out_dir: Path):
    fig, grid = plt.subplots(3, 3, figsize=(11.5, 7.1), sharey="row", layout="constrained", gridspec_kw={"height_ratios": [1.7, 0.88, 1.13]})
    fig.get_layout_engine().set(rect=(0, 0.058, 1, 0.935))
    for j, scope in enumerate(SCOPES):
        scores = depth_curves.loc[depth_curves["direction"] == scope]
        leads = depth_margins.loc[depth_margins["direction"] == scope].sort_values("total")
        a, b, c = grid[:, j]
        x = np.arange(5)
        _panel(a, "ABC"[j], scope)
        for method in METHODS:
            s = scores[(scores.rule == "uniform") & (scores.method == method)].sort_values("total")
            a.plot(x, s.score, color=COL[method], marker=MARK[method], markersize=4, lw=1.4)
        for k, lead in enumerate(leads.itertuples(index=False)):
            color = COL[lead.first]
            a.scatter(k, lead.first_score, facecolors="none", edgecolors=color, linewidths=1.2, s=94, zorder=4)
            b.bar(k, lead.first_frequency * 100, color=color, alpha=0.82, width=0.63)
            b.text(k, lead.first_frequency * 100 + 3, f"{lead.first_frequency:.0%}", ha="center", fontsize=7.0)
            marker = "*" if bool(lead.distinguishable_from_all) else ("D" if lead.pairwise_lo > 0 else "o")
            _bars(c, k, lead.margin, lead.pairwise_lo, lead.pairwise_hi, color, marker, 72 if marker == "*" else 29)
        b.set(ylim=(0, 117), yticks=[0, 50, 100])
        c.set(ylim=(-0.009, 0.020))
        c.axhline(0, color="#66737c", linestyle="--", lw=0.8)
        a.set(ylim=(0, 0.19))
        a.grid(axis="y", alpha=0.2)
        for ax in (a, b, c):
            ax.set_xlim(-0.55, 4.55)
            ax.set_xticks(x, RETENTION if ax is c else [""] * 5)
        c.set_xlabel("Fraction of full visible counts")
    grid[0, 0].set_ylabel("Mean spatial Spearman")
    grid[1, 0].set_ylabel("First in resamples (%)")
    grid[2, 0].set_ylabel("Top-two score gap")
    fig.legend(handles=_method_handles(), ncol=6, loc="lower center", bbox_to_anchor=(0.50, 0.006))
    _finish(fig, out_dir, 2)

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.0), sharey=True, layout="constrained")
    fig.get_layout_engine().set(rect=(0, 0.095, 1, 0.89))
    for j, (ax, scope) in enumerate(zip(axes, SCOPES)):
        scores = depth_curves.loc[depth_curves["direction"] == scope]
        _panel(ax, "ABC"[j], scope)
        ax.axhline(0, color="#687781", linestyle="--", lw=0.8)
        sub = scores[(scores.rule == "position") & (scores.total < scores.total.max())].copy()
        for i, method in enumerate(METHODS):
            small = sub[sub.method == method].sort_values("total")
            x = np.arange(4) + (i - 2.5) * 0.12
            _bars(ax, x, small.delta_vs_uniform, small.delta_lo, small.delta_hi, COL[method], MARK[method], 25)
        pos = int((sub.delta_vs_uniform > 0).sum())
        neg = int((sub.delta_vs_uniform < 0).sum())
        ax.text(0.5, 0.075, f"{neg}/24 negative   ·   {pos}/24 positive", transform=ax.transAxes, ha="center", fontsize=8, bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
        ax.set(xticks=np.arange(4), xticklabels=RETENTION[:4], ylim=(-0.029, 0.008), xlabel="Fraction of full visible counts")
    axes[0].set_ylabel("Spatial Spearman change\n(position-only minus uniform)")
    fig.legend(handles=_method_handles(), ncol=6, loc="lower center", bbox_to_anchor=(0.50, 0.006))
    _finish(fig, out_dir, 3)


def _figures_4_5(cases: pd.DataFrame, cohort: pd.DataFrame, aggregate: pd.DataFrame, contrib: pd.DataFrame, out_dir: Path):
    c_t3a = contrib.query("endpoint == 'T3a' and scope == 'all_historical' and estimator == 'cohort_equal'")
    signs = np.asarray(list(product([-1, 1], repeat=len(c_t3a))))
    null = signs @ c_t3a.contribution.to_numpy(dtype=np.float64)
    observed = float(c_t3a.contribution.sum())

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.8, 4.35), layout="constrained", gridspec_kw={"width_ratios": [1.25, 1]})
    _panel(ax, "A", "Measured replay case losses")
    values = cases.sort_values("T0_minus_T1").reset_index(drop=True)
    for i, row in enumerate(values.itertuples(index=False)):
        ax.plot([row.T0_loss, row.T1_loss], [i, i], color="#a2adb4", linewidth=1, zorder=1)
    ax.scatter(values.T0_loss, range(len(values)), s=27, facecolor="white", edgecolor="#a23f35", linewidth=1.0, label="T0")
    ax.scatter(values.T1_loss, range(len(values)), s=16, c="#0d6f82", marker="s", label="T1")
    ax.set(xlabel="Regret in spatial Spearman units", ylabel="Assay–patient case (sorted by Δ)", yticks=[0, 6, 13, 20, 27], yticklabels=[1, 7, 14, 21, 28])
    ax.legend(loc="center right")
    _panel(bx, "B", "Nine-source sign-flip null")
    bins = np.linspace(-0.0155, 0.0155, 32)
    bx.hist(null, bins=bins, color="#87bcca", edgecolor="white")
    bx.axvline(observed, color="#a23f35", linewidth=2.1)
    bx.text(0.98, 0.95, "Observed Δ = −0.000010\n512/512 as or more extreme\nHolm-adjusted P = 1.000", transform=bx.transAxes, ha="right", va="top", fontsize=8, bbox={"facecolor": "white", "edgecolor": "none", "pad": 2.0})
    bx.set(xlabel="Cohort-equal T0 minus T1 regret", ylabel="Sign configurations")
    _finish(fig, out_dir, 4)

    fig, axes = plt.subplots(1, 2, figsize=(10.7, 4.4), sharex=True, layout="constrained", gridspec_kw={"width_ratios": [1.2, 1]})
    ax, bx = axes
    _panel(ax, "A", "Seven cohorts with nonzero point estimates")
    nonzero = cohort[cohort.nonzero.astype(bool)].sort_values("T0_minus_T1")
    y = np.arange(len(nonzero))
    for i, row in enumerate(nonzero.itertuples(index=False)):
        col = "#127c68" if row.T0_minus_T1 > 0 else "#b54120"
        ax.hlines(i, row.lo, row.hi, color=col, lw=1.35)
        ax.scatter(row.T0_minus_T1, i, c=col, s=37, zorder=3, edgecolor="white", linewidth=0.45)
    ax.set(yticks=y, yticklabels=nonzero.display.tolist(), ylim=(-0.6, 6.6))
    _panel(bx, "B", "Weighting and pancreas influence")
    labs = ["All 13 cohorts\n28 cases", "Separate-source subset\n6 cohorts, 12 cases", "Subset without pancreas\n5 cohorts, 11 cases"]
    for i, row in enumerate(aggregate.itertuples(index=False)):
        bx.hlines(-i, row.lo, row.hi, color="#126c90", lw=1.4)
        bx.scatter(row.T0_minus_T1, -i, color="#126c90", s=40, zorder=3, edgecolor="white", linewidth=0.45)
    bx.set(yticks=[0, -1, -2], yticklabels=labs, ylim=(-2.55, 0.55))
    for axis in axes:
        axis.axvline(0, color="#647681", lw=0.8, linestyle="--")
        axis.set(xlim=(-0.055, 0.112), xlabel="T0 minus T1 regret")
        axis.xaxis.grid(alpha=0.2)
    _finish(fig, out_dir, 5)


def _figure_6(records: pd.DataFrame, h4_gene: pd.DataFrame, h4_sum: pd.DataFrame, out_dir: Path):
    summary = h4_sum.query("method == 'depth_shift_0' and endpoint == 'logCP10k'")
    data = h4_gene.query("method == 'depth_shift_0' and endpoint == 'logCP10k'")
    fig = plt.figure(figsize=(10.8, 4.8), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.06, 1.25])
    ax = fig.add_subplot(gs[:, 0])
    _panel(ax, "A", "T3b pairing evidence by tier")
    heights = [int((records.t3b_tier == tier).sum()) for tier in GRADES]
    keys = list(GRADES)
    ax.barh(keys, heights, height=0.55, color=[GRADES[k][1] for k in keys])
    ax.set(yticks=keys, yticklabels=[v[0] for v in GRADES.values()], xlim=(0, 7.9), xticks=range(0, 8, 2), xlabel="Cohorts in each tier")
    for tier, number in zip(keys, heights):
        ax.text(number + 0.12, tier, f"{number}" + (" (CRC)" if tier == 4 else ""), va="center", fontsize=9)
    bx = fig.add_subplot(gs[0, 1])
    cx = fig.add_subplot(gs[1, 1], sharex=bx, sharey=bx)
    for i, (axis, row) in enumerate(zip((bx, cx), summary.itertuples(index=False))):
        v = data.loc[data.donor == row.donor, "rho"].to_numpy(dtype=np.float64)
        edges = np.linspace(-1.025, 1.025, 31)
        axis.hist(v[v <= 0], bins=edges, color="#c1815e", edgecolor="white", linewidth=0.4)
        axis.hist(v[v > 0], bins=edges, color="#71b3b1", edgecolor="white", linewidth=0.4)
        axis.axvline(0, color="#647681", lw=0.8, linestyle="--")
        axis.axvline(row.median, color="#0c5c66", lw=1.7)
        _panel(axis, "BC"[i], f"{row.donor} same-donor section repeat")
        axis.text(0.025, 0.92, f"{200 - int(row.nonpositive)}/200 positive\nMedian {row.median:.3f}", transform=axis.transAxes, va="top", fontsize=8)
        axis.set(ylabel="Targets", xlim=(-1.025, 1.025))
    bx.tick_params(labelbottom=False)
    cx.set_xlabel("Spearman across six cortical depth bands")
    _finish(fig, out_dir, 6)


def generate_figures(output_dir: Path, data_root: Optional[str | Path] = None, cache_dir: Optional[str] = None) -> list[str]:
    """Generate manuscript Figures 1–6 (PNG + PDF) from the RealPanel-ST dataset."""
    _configure_style()
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cohorts = load_dataframe("cohorts", root=data_root, cache_dir=cache_dir)
    depth_curves = load_dataframe("depth_curves", root=data_root, cache_dir=cache_dir)
    depth_margins = load_dataframe("depth_winner_margins", root=data_root, cache_dir=cache_dir)
    cases = load_dataframe("expected_replay_cases_28", root=data_root, cache_dir=cache_dir)
    cohort13 = load_dataframe("expected_cohort_regret_13", root=data_root, cache_dir=cache_dir)
    scope_sum = load_dataframe("expected_scope_regret_summary", root=data_root, cache_dir=cache_dir)
    contrib = load_dataframe("expected_source_group_contributions", root=data_root, cache_dir=cache_dir)
    h4_gene = load_dataframe("h4_per_gene", root=data_root, cache_dir=cache_dir)
    h4_sum = load_dataframe("h4_repeat_summary", root=data_root, cache_dir=cache_dir)

    _figure_1(cohorts, out_dir)
    _figures_2_3(depth_curves, depth_margins, out_dir)
    _figures_4_5(cases, cohort13, scope_sum, contrib, out_dir)
    _figure_6(cohorts, h4_gene, h4_sum, out_dir)

    generated = sorted(p.name for p in out_dir.glob("figure_*.*"))
    print(f"PASS: generated {len(generated)} figure files ({', '.join(generated)}) in {out_dir}")
    return generated
