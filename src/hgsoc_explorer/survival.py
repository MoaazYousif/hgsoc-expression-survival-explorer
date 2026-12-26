"""Survival analysis: Kaplan-Meier, log-rank test, optional Cox model.

The Kaplan-Meier estimator and the log-rank test are implemented directly
(no lifelines dependency) so their behaviour is transparent and unit-tested
against hand-checkable cases. A Cox proportional-hazards model is offered
only when the optional ``lifelines`` package is installed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def _validate_survival_inputs(times, events) -> tuple[np.ndarray, np.ndarray]:
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=float)
    if times.shape != events.shape or times.ndim != 1:
        raise ValueError("times and events must be one-dimensional arrays of equal length.")
    if len(times) == 0:
        raise ValueError("At least one observation is required.")
    if np.isnan(times).any() or np.isnan(events).any():
        raise ValueError("times and events must not contain missing values.")
    if (times < 0).any():
        raise ValueError("Survival times must not be negative.")
    if not set(np.unique(events)).issubset({0.0, 1.0}):
        raise ValueError("events must be coded 0 (censored) or 1 (event).")
    return times, events.astype(int)


def kaplan_meier(times, events) -> pd.DataFrame:
    """Kaplan-Meier product-limit estimator with Greenwood standard errors.

    Convention: an individual censored at time *t* is still at risk at *t*
    (censoring is assumed to occur just after any events at *t*), which is
    the standard convention used by lifelines and R's ``survfit``.

    Returns a DataFrame with one row at time 0 and one row per distinct
    event time: ``time, at_risk, events, censored, survival, std_err,
    ci_lower, ci_upper``. Confidence intervals use the log-log transform.
    """
    times, events = _validate_survival_inputs(times, events)

    rows = [
        {
            "time": 0.0,
            "at_risk": int(len(times)),
            "events": 0,
            "censored": 0,
            "survival": 1.0,
            "std_err": 0.0,
            "ci_lower": 1.0,
            "ci_upper": 1.0,
        }
    ]
    survival = 1.0
    greenwood_sum = 0.0
    for t in np.sort(np.unique(times[events == 1])):
        at_risk = int(np.sum(times >= t))
        d = int(np.sum((times == t) & (events == 1)))
        censored = int(np.sum((times == t) & (events == 0)))
        if at_risk > d:
            greenwood_sum += d / (at_risk * (at_risk - d))
        survival *= 1.0 - d / at_risk
        if survival <= 0.0:
            std_err, ci_lower, ci_upper = 0.0, 0.0, 0.0
        else:
            std_err = float(survival * np.sqrt(greenwood_sum))
            # Log-log transformed 95% CI (keeps bounds inside [0, 1]).
            theta = np.log(-np.log(survival))
            se_theta = np.sqrt(greenwood_sum) / abs(np.log(survival))
            ci_lower = float(np.exp(-np.exp(theta + 1.96 * se_theta)))
            ci_upper = float(np.exp(-np.exp(theta - 1.96 * se_theta)))
        rows.append(
            {
                "time": float(t),
                "at_risk": at_risk,
                "events": d,
                "censored": censored,
                "survival": float(survival),
                "std_err": float(std_err),
                "ci_lower": ci_lower,
                "ci_upper": ci_upper,
            }
        )
    return pd.DataFrame(rows)


def median_survival(km: pd.DataFrame) -> float:
    """First time at which the KM curve falls to <= 0.5 (inf if never)."""
    below = km.loc[km["survival"] <= 0.5, "time"]
    return float(below.iloc[0]) if len(below) else float("inf")


def logrank_test(times, events, groups) -> dict:
    """Two-group log-rank test.

    Returns the chi-square statistic (1 df), p-value, and observed/expected
    event counts per group.
    """
    times, events = _validate_survival_inputs(times, events)
    groups = np.asarray(groups)
    if groups.shape != times.shape:
        raise ValueError("groups must have the same length as times and events.")
    labels = np.unique(groups)
    if len(labels) != 2:
        raise ValueError("The log-rank test requires exactly two groups.")
    if events.sum() == 0:
        raise ValueError("The log-rank test requires at least one event.")

    observed = {label: 0.0 for label in labels}
    expected = {label: 0.0 for label in labels}
    variance = 0.0
    for t in np.sort(np.unique(times[events == 1])):
        at_risk_total = np.sum(times >= t)
        events_total = np.sum((times == t) & (events == 1))
        if at_risk_total <= 1:
            # No information about group differences remains; still count
            # the event in observed/expected so totals stay consistent.
            for label in labels:
                d_g = np.sum((times == t) & (events == 1) & (groups == label))
                n_g = np.sum((times >= t) & (groups == label))
                observed[label] += d_g
                expected[label] += events_total * n_g / at_risk_total
            continue
        for label in labels:
            d_g = np.sum((times == t) & (events == 1) & (groups == label))
            n_g = np.sum((times >= t) & (groups == label))
            observed[label] += d_g
            expected[label] += events_total * n_g / at_risk_total
        n1 = np.sum((times >= t) & (groups == labels[0]))
        n2 = at_risk_total - n1
        variance += (
            n1 * n2 * events_total * (at_risk_total - events_total)
            / (at_risk_total**2 * (at_risk_total - 1))
        )

    diff = observed[labels[0]] - expected[labels[0]]
    if variance <= 0:
        statistic, p_value = 0.0, 1.0
    else:
        statistic = float(diff**2 / variance)
        p_value = float(stats.chi2.sf(statistic, df=1))
    return {
        "statistic": statistic,
        "p_value": p_value,
        "observed": {str(k): float(v) for k, v in observed.items()},
        "expected": {str(k): float(v) for k, v in expected.items()},
        "groups": [str(labels[0]), str(labels[1])],
    }


def cox_model(
    df: pd.DataFrame,
    duration_col: str = "os_months",
    event_col: str = "os_event",
    covariates: tuple = ("expression_high", "age", "stage"),
) -> pd.DataFrame:
    """Fit a Cox proportional-hazards model via lifelines (optional).

    Categorical covariates are one-hot encoded (first level dropped).
    Raises ``ImportError`` with an actionable message if lifelines is not
    installed; callers should guard on this.
    """
    try:
        from lifelines import CoxPHFitter
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ImportError(
            "Cox modelling requires the optional 'lifelines' package "
            "(pip install lifelines)."
        ) from exc

    columns = [duration_col, event_col, *covariates]
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(f"Cox model input is missing column(s): {', '.join(missing)}.")
    data = df[columns].copy()
    data = pd.get_dummies(data, columns=[c for c in covariates if data[c].dtype == object],
                            drop_first=True, dtype=float)
    for column in data.columns:
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data = data.dropna()
    # Drop constant columns, which make the partial likelihood degenerate.
    varying = [c for c in data.columns
               if c in (duration_col, event_col) or data[c].nunique() > 1]
    data = data[varying]
    if data.shape[1] <= 2:
        raise ValueError("No varying covariates remain for the Cox model.")

    fitter = CoxPHFitter()
    fitter.fit(data, duration_col=duration_col, event_col=event_col)
    summary = fitter.summary.reset_index().rename(columns={"covariate": "term"})
    keep = ["term", "coef", "exp(coef)", "se(coef)", "z", "p",
            "exp(coef) lower 95%", "exp(coef) upper 95%"]
    return summary[[c for c in keep if c in summary.columns]]
