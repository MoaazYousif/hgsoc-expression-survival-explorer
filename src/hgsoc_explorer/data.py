"""Input loading and validation.

Documented input schemas
------------------------
Expression CSV
    ``sample_id`` plus one numeric column per gene. Values are expected to
    already be on a log2 scale (for example log2 TPM or log2 FPKM); this
    package does not normalise raw counts.

Clinical CSV
    ``sample_id, stage, age, os_months, os_event, group`` where
    ``os_event`` is 1 for death and 0 for censoring at ``os_months``.

Mutations CSV (optional)
    ``sample_id, gene, variant_classification`` with one row per called
    variant. A sample may appear several times.
"""

from __future__ import annotations

import os
from typing import IO, Tuple, Union

import numpy as np
import pandas as pd

Source = Union[str, os.PathLike, IO, pd.DataFrame]

CLINICAL_COLUMNS = ["sample_id", "stage", "age", "os_months", "os_event", "group"]
MUTATION_COLUMNS = ["sample_id", "gene", "variant_classification"]


def _read(source: Source) -> pd.DataFrame:
    if isinstance(source, pd.DataFrame):
        return source.copy()
    return pd.read_csv(source)


def _require_columns(df: pd.DataFrame, required: list, label: str) -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"{label} data is missing required column(s): {', '.join(missing)}. "
            f"Expected columns: {', '.join(required)}."
        )


def _check_sample_ids(df: pd.DataFrame, label: str) -> pd.DataFrame:
    df = df.copy()
    df["sample_id"] = df["sample_id"].astype(str).str.strip()
    if (df["sample_id"] == "").any() or df["sample_id"].isin(["nan", "None"]).any():
        raise ValueError(f"{label} data contains empty sample_id values.")
    duplicated = df.loc[df["sample_id"].duplicated(), "sample_id"].unique()
    if len(duplicated):
        raise ValueError(
            f"{label} data contains duplicate sample_id value(s): "
            f"{', '.join(map(str, duplicated[:5]))}."
        )
    return df


def load_expression(source: Source) -> pd.DataFrame:
    """Load and validate an expression table (sample_id + gene columns)."""
    df = _read(source)
    _require_columns(df, ["sample_id"], "Expression")
    gene_columns = [c for c in df.columns if c != "sample_id"]
    if not gene_columns:
        raise ValueError(
            "Expression data must contain at least one gene column besides sample_id."
        )
    if df.empty:
        raise ValueError("Expression data contains no samples.")
    df = _check_sample_ids(df, "Expression")
    for gene in gene_columns:
        numeric = pd.to_numeric(df[gene], errors="coerce")
        bad = numeric.isna() & df[gene].notna()
        if bad.any():
            raise ValueError(
                f"Expression column '{gene}' contains non-numeric values; "
                "expression values must be numeric (log2 TPM/FPKM expected)."
            )
        df[gene] = numeric.astype(float)
    return df


def load_clinical(source: Source) -> pd.DataFrame:
    """Load and validate a clinical table."""
    df = _read(source)
    _require_columns(df, CLINICAL_COLUMNS, "Clinical")
    if df.empty:
        raise ValueError("Clinical data contains no samples.")
    df = _check_sample_ids(df, "Clinical")

    for column in ("age", "os_months"):
        numeric = pd.to_numeric(df[column], errors="coerce")
        if numeric.isna().any():
            raise ValueError(f"Clinical column '{column}' must be numeric with no missing values.")
        df[column] = numeric.astype(float)
    if (df["os_months"] < 0).any():
        raise ValueError("Clinical column 'os_months' must not contain negative values.")
    if (df["age"] < 0).any():
        raise ValueError("Clinical column 'age' must not contain negative values.")

    events = pd.to_numeric(df["os_event"], errors="coerce")
    if events.isna().any() or not set(events.unique()).issubset({0, 1}):
        raise ValueError(
            "Clinical column 'os_event' must contain only 0 (censored) and 1 (death)."
        )
    df["os_event"] = events.astype(int)

    for column in ("stage", "group"):
        values = df[column].astype(str).str.strip()
        if (values == "").any() or values.isin(["nan", "None"]).any():
            raise ValueError(f"Clinical column '{column}' contains empty values.")
        df[column] = values
    return df


def load_mutations(source: Source) -> pd.DataFrame:
    """Load and validate a mutations table (one row per variant call)."""
    df = _read(source)
    _require_columns(df, MUTATION_COLUMNS, "Mutations")
    df = df[MUTATION_COLUMNS].copy()
    for column in MUTATION_COLUMNS:
        values = df[column].astype(str).str.strip()
        if (values == "").any() or values.isin(["nan", "None"]).any():
            raise ValueError(f"Mutations column '{column}' contains empty values.")
        df[column] = values
    return df


def align_cohort(
    expression: pd.DataFrame, clinical: pd.DataFrame
) -> Tuple[pd.DataFrame, dict]:
    """Inner-join expression and clinical tables on ``sample_id``.

    Returns the merged frame and a small report of how many samples were
    dropped from each side, so the UI can surface mismatches instead of
    silently analysing a subset.
    """
    merged = clinical.merge(expression, on="sample_id", how="inner")
    report = {
        "n_clinical": int(len(clinical)),
        "n_expression": int(len(expression)),
        "n_matched": int(len(merged)),
        "n_clinical_unmatched": int(len(clinical) - len(merged)),
        "n_expression_unmatched": int(len(expression) - len(merged)),
    }
    if merged.empty:
        raise ValueError(
            "No sample_id values are shared between the expression and "
            "clinical tables; check that both files use identical sample IDs."
        )
    return merged, report


def gene_columns(expression: pd.DataFrame) -> list:
    """Return the gene columns of a validated expression table."""
    return [c for c in expression.columns if c != "sample_id"]


def require_gene(df: pd.DataFrame, gene: str) -> np.ndarray:
    if gene not in df.columns:
        raise ValueError(f"Gene '{gene}' is not present in the expression data.")
    values = pd.to_numeric(df[gene], errors="coerce").to_numpy(dtype=float)
    if np.all(np.isnan(values)):
        raise ValueError(f"Gene '{gene}' has no non-missing expression values.")
    return values
