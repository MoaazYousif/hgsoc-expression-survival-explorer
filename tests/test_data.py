import pandas as pd
import pytest

from hgsoc_explorer.data import (
    align_cohort,
    load_clinical,
    load_expression,
    load_mutations,
)

EXPRESSION = pd.DataFrame({
    "sample_id": ["S1", "S2", "S3"],
    "CCNE1": [5.1, 6.2, 7.3],
    "TP53": [6.0, 6.1, 5.9],
})
CLINICAL = pd.DataFrame({
    "sample_id": ["S1", "S2", "S4"],
    "stage": ["III", "IV", "II"],
    "age": [55, 62, 48],
    "os_months": [20.0, 8.5, 40.0],
    "os_event": [1, 1, 0],
    "group": ["A", "B", "A"],
})


def test_loaders_accept_valid_frames():
    assert len(load_expression(EXPRESSION)) == 3
    clinical = load_clinical(CLINICAL)
    assert clinical["os_event"].dtype.kind == "i"
    mutations = load_mutations(pd.DataFrame({
        "sample_id": ["S1"], "gene": ["TP53"],
        "variant_classification": ["Missense_Mutation"],
    }))
    assert len(mutations) == 1


def test_align_cohort_reports_unmatched():
    merged, report = align_cohort(
        load_expression(EXPRESSION), load_clinical(CLINICAL))
    assert len(merged) == 2
    assert report["n_matched"] == 2
    assert report["n_clinical_unmatched"] == 1
    assert report["n_expression_unmatched"] == 1


def test_align_cohort_no_overlap_raises():
    other = CLINICAL.assign(sample_id=["X1", "X2", "X3"])
    with pytest.raises(ValueError, match="No sample_id"):
        align_cohort(load_expression(EXPRESSION), load_clinical(other))


def test_expression_validation_errors():
    with pytest.raises(ValueError, match="duplicate"):
        load_expression(EXPRESSION.assign(sample_id=["S1", "S1", "S3"]))
    with pytest.raises(ValueError, match="at least one gene"):
        load_expression(pd.DataFrame({"sample_id": ["S1"]}))
    with pytest.raises(ValueError, match="non-numeric"):
        load_expression(EXPRESSION.assign(CCNE1=["high", 6.2, 7.3]))
    with pytest.raises(ValueError, match="missing required"):
        load_expression(pd.DataFrame({"CCNE1": [1.0]}))


def test_clinical_validation_errors():
    with pytest.raises(ValueError, match="missing required"):
        load_clinical(CLINICAL.drop(columns=["stage"]))
    with pytest.raises(ValueError, match="os_event"):
        load_clinical(CLINICAL.assign(os_event=[1, 2, 0]))
    with pytest.raises(ValueError, match="negative"):
        load_clinical(CLINICAL.assign(os_months=[20.0, -1.0, 40.0]))
    with pytest.raises(ValueError, match="duplicate"):
        load_clinical(CLINICAL.assign(sample_id=["S1", "S1", "S4"]))


def test_mutations_validation_errors():
    with pytest.raises(ValueError, match="missing required"):
        load_mutations(pd.DataFrame({"sample_id": ["S1"], "gene": ["TP53"]}))
    with pytest.raises(ValueError, match="empty"):
        load_mutations(pd.DataFrame({
            "sample_id": ["S1"], "gene": [""],
            "variant_classification": ["Missense_Mutation"],
        }))
