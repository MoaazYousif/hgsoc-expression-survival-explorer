"""Core analysis package for the HGSOC Expression & Survival Explorer.

The package is deliberately independent of Streamlit so that every
statistical routine can be unit-tested headlessly.
"""

from .data import (
    align_cohort,
    load_clinical,
    load_expression,
    load_mutations,
)
from .stats import expression_by_group, median_split, mutation_frequency
from .survival import kaplan_meier, logrank_test, median_survival

__version__ = "0.1.0"

__all__ = [
    "align_cohort",
    "expression_by_group",
    "kaplan_meier",
    "load_clinical",
    "load_expression",
    "load_mutations",
    "logrank_test",
    "median_split",
    "median_survival",
    "mutation_frequency",
    "__version__",
]
