import numpy as np
import pandas as pd
import pytest

from hgsoc_explorer.stats import (
    expression_by_group,
    median_split,
    mutation_frequency,
)


def test_mann_whitney_direction_and_effect_size():
    df = pd.DataFrame({
        "stage": ["I"] * 5 + ["IV"] * 5,
        "GENE": [1, 2, 3, 4, 5, 10, 11, 12, 13, 14],
    })
    result = expression_by_group(df, "GENE", "stage")
    assert result["test"] == "Mann-Whitney U"
    assert result["p_value"] < 0.05
    # First group (I) is entirely below the second: rank-biserial = -1.
    assert result["effect_size"] == pytest.approx(-1.0)
    assert result["summaries"]["I"]["median"] == 3
    assert result["summaries"]["IV"]["median"] == 12


def test_kruskal_wallis_three_groups():
    df = pd.DataFrame({
        "group": ["A"] * 6 + ["B"] * 6 + ["C"] * 6,
        "GENE": list(range(6)) + list(range(10, 16)) + list(range(20, 26)),
    })
    result = expression_by_group(df, "GENE", "group")
    assert result["test"] == "Kruskal-Wallis"
    assert result["p_value"] < 0.01
    assert 0 < result["effect_size"] <= 1


def test_expression_by_group_errors():
    df = pd.DataFrame({"group": ["A", "A"], "GENE": [1.0, 2.0]})
    with pytest.raises(ValueError):
        expression_by_group(df, "MISSING", "group")
    with pytest.raises(ValueError):
        expression_by_group(df, "GENE", "group")  # only one group


def test_median_split_labels_and_median():
    labels, median = median_split([1, 2, 3, 4, 100])
    assert median == 3
    assert list(labels) == ["Low", "Low", "Low", "High", "High"]


def test_median_split_all_tied_raises():
    with pytest.raises(ValueError):
        median_split([5, 5, 5, 5])


def test_mutation_frequency_counts_samples_once():
    mutations = pd.DataFrame({
        "sample_id": ["S1", "S1", "S2", "S3"],
        "gene": ["TP53", "TP53", "TP53", "BRCA1"],
        "variant_classification": ["Missense_Mutation"] * 4,
    })
    freq = mutation_frequency(mutations, total_samples=10)
    tp53 = freq.loc[freq["gene"] == "TP53"].iloc[0]
    assert tp53["n_mutated_samples"] == 2
    assert tp53["n_variant_rows"] == 3
    assert tp53["frequency"] == pytest.approx(0.2)
    assert freq.iloc[0]["gene"] == "TP53"  # sorted by frequency


def test_mutation_frequency_rejects_bad_denominator():
    with pytest.raises(ValueError):
        mutation_frequency(pd.DataFrame(columns=["sample_id", "gene"]), 0)
