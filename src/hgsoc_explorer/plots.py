"""Matplotlib figures (SVG-friendly; no binary raster output)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .survival import median_survival

_COLOURS = ["#2563eb", "#dc2626", "#059669", "#d97706", "#7c3aed", "#0891b2"]


def expression_plot(df: pd.DataFrame, gene: str, group_col: str, seed: int = 42):
    """Box plot with jittered individual samples, expression by group."""
    work = df[[group_col, gene]].dropna()
    labels = sorted(work[group_col].astype(str).unique())
    data = [work.loc[work[group_col].astype(str) == label, gene].to_numpy()
            for label in labels]
    rng = np.random.default_rng(seed)

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ax.boxplot(data, patch_artist=True, medianprops={"color": "black"},
               boxprops={"facecolor": "#dbeafe", "edgecolor": "#1e3a8a"})
    for i, values in enumerate(data, start=1):
        jitter = rng.normal(0, 0.06, size=len(values))
        ax.scatter(np.full(len(values), i) + jitter, values, s=18,
                   color=_COLOURS[(i - 1) % len(_COLOURS)], alpha=0.75,
                   edgecolors="white", linewidths=0.4, zorder=3)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels([f"{label}\n(n={len(v)})" for label, v in zip(labels, data)])
    ax.set_xlabel(group_col)
    ax.set_ylabel(f"{gene} expression (log2 TPM/FPKM)")
    ax.set_title(f"{gene} expression by {group_col}")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    return fig


def kaplan_meier_plot(km_by_group: dict, gene: str, median_value: float):
    """Step plot of KM curves with 95% CI bands, one entry per group."""
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    for i, (label, km) in enumerate(km_by_group.items()):
        colour = _COLOURS[i % len(_COLOURS)]
        med = median_survival(km)
        med_text = f"{med:.1f} mo" if np.isfinite(med) else "not reached"
        ax.step(km["time"], km["survival"], where="post", color=colour,
                linewidth=2, label=f"{label} (median OS: {med_text})")
        ax.fill_between(km["time"], km["ci_lower"], km["ci_upper"],
                        step="post", color=colour, alpha=0.15)
    ax.set_xlabel("Overall survival (months)")
    ax.set_ylabel("Survival probability")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(
        f"Overall survival by {gene} expression "
        f"(median split at {median_value:.2f} log2 units)"
    )
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, loc="lower left")
    fig.tight_layout()
    return fig


def mutation_frequency_plot(frequency: pd.DataFrame, top_n: int = 15):
    """Horizontal bar chart of the most frequently mutated genes."""
    top = frequency.head(top_n).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.5, max(3.2, 0.42 * len(top))))
    ax.barh(top["gene"], 100 * top["frequency"], color="#2563eb", alpha=0.85)
    for i, (pct, n) in enumerate(zip(100 * top["frequency"],
                                     top["n_mutated_samples"])):
        ax.text(pct + 0.6, i, f"{pct:.1f}% (n={int(n)})", va="center", fontsize=9)
    ax.set_xlabel("Samples with >=1 variant in gene (%)")
    ax.set_title("Mutation frequency by gene")
    ax.set_xlim(0, max(100 * top["frequency"].max() * 1.25, 10))
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    return fig
