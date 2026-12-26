"""Expression group comparisons and mutation frequencies."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def _group_summary(values: np.ndarray) -> dict:
    return {
        "n": int(len(values)),
        "median": float(np.median(values)),
        "q1": float(np.percentile(values, 25)),
        "q3": float(np.percentile(values, 75)),
        "mean": float(np.mean(values)),
        "sd": float(np.std(values, ddof=1)) if len(values) > 1 else 0.0,
    }


def expression_by_group(df: pd.DataFrame, gene: str, group_col: str) -> dict:
    """Compare one gene's expression across groups.

    Two groups: Mann-Whitney U test with rank-biserial correlation as the
    effect size (positive when the first group tends to have higher
    expression; magnitude 0 = no separation, 1 = complete separation).

    Three or more groups: Kruskal-Wallis test with epsilon-squared as the
    effect size. No multiple-testing correction is applied because a
    single gene is tested at a time; see the README caveats.
    """
    if gene not in df.columns:
        raise ValueError(f"Gene '{gene}' is not present in the expression data.")
    if group_col not in df.columns:
        raise ValueError(f"Grouping column '{group_col}' is not present in the data.")

    work = df[[group_col, gene]].dropna()
    grouped = {
        str(label): values.to_numpy(dtype=float)
        for label, values in work.groupby(group_col)[gene]
    }
    grouped = {label: v for label, v in grouped.items() if len(v) > 0}
    if len(grouped) < 2:
        raise ValueError(
            f"At least two non-empty groups are required in '{group_col}'."
        )

    summaries = {label: _group_summary(v) for label, v in grouped.items()}
    labels = list(grouped)

    if len(labels) == 2:
        x, y = grouped[labels[0]], grouped[labels[1]]
        result = stats.mannwhitneyu(x, y, alternative="two-sided")
        effect = 2.0 * result.statistic / (len(x) * len(y)) - 1.0
        return {
            "gene": gene,
            "group_col": group_col,
            "test": "Mann-Whitney U",
            "statistic": float(result.statistic),
            "p_value": float(result.pvalue),
            "effect_size_name": "rank-biserial correlation",
            "effect_size": float(effect),
            "summaries": summaries,
        }

    result = stats.kruskal(*grouped.values())
    n_total = sum(len(v) for v in grouped.values())
    k = len(labels)
    epsilon_sq = (result.statistic - k + 1) / (n_total - k) if n_total > k else 0.0
    return {
        "gene": gene,
        "group_col": group_col,
        "test": "Kruskal-Wallis",
        "statistic": float(result.statistic),
        "p_value": float(result.pvalue),
        "effect_size_name": "epsilon-squared",
        "effect_size": float(np.clip(epsilon_sq, 0.0, 1.0)),
        "summaries": summaries,
    }


def median_split(values) -> tuple[np.ndarray, float]:
    """Split values into 'Low' (<= median) and 'High' (> median).

    Median splits are convenient for display but discard information and
    can be unstable when many values tie at the median; the README and UI
    state this explicitly.
    """
    values = np.asarray(values, dtype=float)
    if np.all(np.isnan(values)):
        raise ValueError("Cannot median-split a gene with no expression values.")
    median = float(np.nanmedian(values))
    labels = np.where(values > median, "High", "Low")
    if len(np.unique(labels[~np.isnan(values)])) < 2:
        raise ValueError(
            "Median split produced a single group (too many tied values at "
            "the median); survival comparison is not possible for this gene."
        )
    return labels, median


def mutation_frequency(mutations: pd.DataFrame, total_samples: int) -> pd.DataFrame:
    """Per-gene mutated-sample frequency.

    A sample with several variants in the same gene counts once. The
    denominator is the number of samples in the cohort, supplied by the
    caller, not the number of samples appearing in the mutation file.
    """
    if total_samples <= 0:
        raise ValueError("total_samples must be a positive integer.")
    if mutations.empty:
        return pd.DataFrame(
            columns=["gene", "n_mutated_samples", "n_variant_rows", "frequency"]
        )
    grouped = mutations.groupby("gene").agg(
        n_mutated_samples=("sample_id", "nunique"),
        n_variant_rows=("sample_id", "size"),
    ).reset_index()
    grouped["frequency"] = grouped["n_mutated_samples"] / total_samples
    return grouped.sort_values(
        ["frequency", "gene"], ascending=[False, True]
    ).reset_index(drop=True)
