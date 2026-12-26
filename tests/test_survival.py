import numpy as np
import pytest

from hgsoc_explorer.survival import kaplan_meier, logrank_test, median_survival


def test_kaplan_meier_hand_checkable():
    # 4 patients: deaths at 1, 2 and 4 months; one censored at 3.
    # t=1: 4 at risk, 1 death  -> S = 3/4 = 0.75
    # t=2: 3 at risk, 1 death  -> S = 0.75 * 2/3 = 0.50
    # t=4: 1 at risk (censored patient has left), 1 death -> S = 0
    km = kaplan_meier(times=[1, 2, 3, 4], events=[1, 1, 0, 1])
    assert list(km["time"]) == [0.0, 1.0, 2.0, 4.0]
    assert list(km["at_risk"]) == [4, 4, 3, 1]
    assert list(km["events"]) == [0, 1, 1, 1]
    assert np.allclose(km["survival"], [1.0, 0.75, 0.50, 0.0])
    assert median_survival(km) == 2.0


def test_kaplan_meier_censored_at_event_time_still_at_risk():
    # Censoring at t=2 counts as at risk for the death at t=2.
    km = kaplan_meier(times=[2, 2, 5], events=[1, 0, 1])
    row = km.loc[km["time"] == 2.0].iloc[0]
    assert row["at_risk"] == 3
    assert row["censored"] == 1
    assert row["survival"] == pytest.approx(2 / 3)


def test_kaplan_meier_no_events_stays_at_one():
    km = kaplan_meier(times=[3, 6, 9], events=[0, 0, 0])
    assert len(km) == 1
    assert km.iloc[0]["survival"] == 1.0
    assert median_survival(km) == float("inf")


def test_kaplan_meier_confidence_interval_bounds():
    rng = np.random.default_rng(0)
    times = rng.exponential(20, 60)
    events = rng.integers(0, 2, 60)
    km = kaplan_meier(times, events)
    assert (km["ci_lower"] <= km["survival"]).all()
    assert (km["survival"] <= km["ci_upper"]).all()
    assert (km["ci_lower"] >= 0).all() and (km["ci_upper"] <= 1).all()


def test_kaplan_meier_rejects_invalid_inputs():
    with pytest.raises(ValueError):
        kaplan_meier(times=[1, -2], events=[1, 1])
    with pytest.raises(ValueError):
        kaplan_meier(times=[1, 2], events=[1, 2])
    with pytest.raises(ValueError):
        kaplan_meier(times=[], events=[])


def test_logrank_detects_separable_groups():
    # Group A dies early, group B dies late: strong separation.
    times = [1, 2, 3, 4, 5, 20, 22, 24, 26, 28]
    events = [1] * 10
    groups = ["A"] * 5 + ["B"] * 5
    result = logrank_test(times, events, groups)
    assert result["p_value"] < 0.01
    assert result["observed"]["A"] == 5
    assert result["observed"]["A"] > result["expected"]["A"]


def test_logrank_identical_groups_not_significant():
    times = [2, 4, 6, 8, 2, 4, 6, 8]
    events = [1, 1, 0, 1, 1, 1, 0, 1]
    groups = ["A"] * 4 + ["B"] * 4
    result = logrank_test(times, events, groups)
    assert result["statistic"] == pytest.approx(0.0, abs=1e-9)
    assert result["p_value"] == pytest.approx(1.0)


def test_logrank_requires_two_groups_and_events():
    with pytest.raises(ValueError):
        logrank_test([1, 2, 3], [1, 1, 1], ["A", "B", "C"])
    with pytest.raises(ValueError):
        logrank_test([1, 2], [0, 0], ["A", "B"])
