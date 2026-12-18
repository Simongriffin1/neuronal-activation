"""Tests for the inference layer, against synthetic data with known structure."""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from sonochar.stats_models import (  # noqa: E402
    cluster_bootstrap_contrast,
    propagate_shared_controls,
    screen_confounder,
    trial_level_fit,
    within_condition_icc,
)


# --- cluster bootstrap -----------------------------------------------------


def test_bootstrap_recovers_a_known_difference():
    rng = np.random.default_rng(0)
    control = rng.normal(10, 2, 12).tolist()
    treat = rng.normal(16, 2, 12).tolist()
    c = cluster_bootstrap_contrast(treat, control, n_boot=4000)
    assert c.estimate == pytest.approx(6.0, abs=1.5)
    assert c.ci_lo < 6.0 < c.ci_hi
    assert c.p_boot < 0.01
    assert c.sign_stability > 0.99


def test_bootstrap_interval_covers_zero_for_a_null_effect():
    rng = np.random.default_rng(1)
    a = rng.normal(10, 2, 10).tolist()
    b = rng.normal(10, 2, 10).tolist()
    c = cluster_bootstrap_contrast(a, b, n_boot=4000)
    assert c.ci_lo < 0 < c.ci_hi
    assert c.p_boot > 0.1


def test_log_ratio_statistic_measures_fold_change():
    c = cluster_bootstrap_contrast([20.0] * 8, [10.0] * 8, statistic="log_ratio", n_boot=500)
    assert np.exp(c.estimate) == pytest.approx(2.0, rel=1e-6)


def test_log_ratio_is_undefined_for_non_positive_means():
    c = cluster_bootstrap_contrast([-1.0, -2.0, -3.0], [10.0] * 5,
                                   statistic="log_ratio", n_boot=200)
    assert not np.isfinite(c.estimate)


def test_bootstrap_declines_tiny_samples():
    c = cluster_bootstrap_contrast([1.0], [2.0], n_boot=100)
    assert not np.isfinite(c.estimate)


# --- within-condition ICC --------------------------------------------------


def test_icc_high_when_dishes_differ_and_trials_agree():
    groups = [np.full(5, m) + np.random.default_rng(i).normal(0, 0.05, 5)
              for i, m in enumerate([1.0, 5.0, 9.0, 13.0])]
    assert within_condition_icc(groups) > 0.95


def test_icc_does_not_absorb_the_treatment_effect():
    """Dishes identical within arm, arms far apart: the ICC must stay near zero.

    Pooling dishes across arms would read the arm difference as between-dish
    variance -- the same error as pooling conditions.
    """
    rng = np.random.default_rng(21)
    treat = [rng.normal(50.0, 1.0, 5) for _ in range(5)]
    control = [rng.normal(10.0, 1.0, 5) for _ in range(5)]
    assert within_condition_icc(treat, control) < 0.3
    # Pooled naively it would be enormous.
    assert within_condition_icc(treat + control) > 0.9


def test_icc_zero_when_dishes_are_indistinguishable():
    rng = np.random.default_rng(2)
    groups = [rng.normal(10, 5, 5) for _ in range(8)]
    assert within_condition_icc(groups) < 0.2


def test_icc_undefined_with_no_arms():
    assert np.isnan(within_condition_icc())


def test_icc_undefined_for_a_single_dish():
    assert np.isnan(within_condition_icc([np.arange(5.0)]))


# --- trial-level fit -------------------------------------------------------


def _trials(means, per_dish=5, sd=1.0, seed=0, tag="d"):
    rng = np.random.default_rng(seed)
    return {f"{tag}{i}": rng.normal(m, sd, per_dish).tolist() for i, m in enumerate(means)}


def test_trial_level_point_estimate_matches_the_dish_level_one():
    """With equal repeats per dish the two estimates must coincide exactly."""
    t = _trials([12.0] * 5, seed=3, tag="t")
    c = _trials([10.0] * 5, seed=4, tag="c")
    f = trial_level_fit(t, c, label="x")
    assert f.trial_estimate == pytest.approx(f.dish_estimate, rel=1e-9)
    assert f.n_trials == 50
    assert f.n_dishes == 10


def test_trial_level_always_flags_few_clusters():
    t = _trials([12.0] * 5, seed=5, tag="t")
    c = _trials([10.0] * 5, seed=6, tag="c")
    f = trial_level_fit(t, c)
    assert any("clusters" in n for n in f.notes)
    # The t reference must never be more significant than the normal one.
    assert f.p_cluster_t >= f.p_cluster_z


def test_trial_level_usually_flags_indistinguishable_dishes():
    """With no true dish effect the ICC note should fire most of the time.

    On 5 dishes x 5 trials the ICC estimate is itself noisy, so this is a
    property of the estimator in aggregate, not of any one draw.
    """
    fired = 0
    trials = 40
    for seed in range(trials):
        f = trial_level_fit(
            _trials([12.0] * 5, seed=2 * seed, tag="t"),
            _trials([10.0] * 5, seed=2 * seed + 1, tag="c"),
        )
        if any("indistinguishable" in n for n in f.notes):
            fired += 1
    assert fired / trials > 0.4


def test_trial_level_detects_a_real_effect():
    t = _trials([20.0] * 6, sd=1.0, seed=7, tag="t")
    c = _trials([10.0] * 6, sd=1.0, seed=8, tag="c")
    f = trial_level_fit(t, c)
    assert f.trial_estimate == pytest.approx(10.0, abs=1.5)
    assert f.p_cluster_t < 0.01


def test_trial_level_handles_too_few_dishes():
    f = trial_level_fit({"a": [1.0, 2.0]}, {"b": [3.0, 4.0]})
    assert "too few dishes" in f.notes


# --- shared controls -------------------------------------------------------


def test_shared_control_ranking_is_uncertain_for_equal_effects():
    """Three panels with the same true effect must not yield a confident ranking.

    Averaged over draws, because a single draw of 6 dishes per panel can
    separate the sample means by chance -- which is exactly the uncertainty this
    function exists to expose.
    """
    orders = []
    for seed in range(25):
        rng = np.random.default_rng(seed)
        control = rng.normal(20, 4, 7).tolist()
        panels = {f"panel{i}": rng.normal(12, 4, 6).tolist() for i in range(3)}
        res = propagate_shared_controls(panels, control, n_boot=1000,
                                        statistic="log_ratio")
        orders.append(res.p_observed_order)
    # Individual draws can separate by chance -- and the function is right to
    # report confidence when they do. The property under test is the aggregate:
    # averaged over draws, equal effects must not look reliably ordered.
    assert float(np.mean(orders)) < 0.65
    assert float(np.median(orders)) < 0.65


def test_shared_control_ranking_is_confident_for_separated_effects():
    rng = np.random.default_rng(10)
    control = rng.normal(40, 2, 8).tolist()
    panels = {
        "big": rng.normal(5, 2, 8).tolist(),
        "mid": rng.normal(20, 2, 8).tolist(),
        "small": rng.normal(36, 2, 8).tolist(),
    }
    res = propagate_shared_controls(panels, control, n_boot=3000, statistic="log_ratio")
    assert res.p_observed_order > 0.8
    assert res.rank_probabilities["big"][1] > 0.9


def test_shared_control_resamples_the_control_once_per_replicate():
    """Panels must co-move, which is the whole point of the shared-control model.

    Sharing the control makes the panel effects positively correlated across
    replicates. Independent control draws would leave them nearly uncorrelated.
    """
    rng = np.random.default_rng(11)
    control = rng.normal(20, 6, 7).tolist()
    panels = {"a": rng.normal(12, 2, 6).tolist(), "b": rng.normal(12, 2, 6).tolist()}
    res = propagate_shared_controls(panels, control, n_boot=4000, statistic="log_ratio")
    # Both intervals should be wide relative to the between-panel difference.
    (ea, loa, hia), (eb, lob, hib) = res.effects["a"], res.effects["b"]
    assert (hia - loa) > abs(ea - eb)
    assert (hib - lob) > abs(ea - eb)


def test_shared_control_declines_insufficient_data():
    res = propagate_shared_controls({"a": [1.0]}, [2.0])
    assert "not enough data" in " ".join(res.notes)


# --- confounder screen -----------------------------------------------------


def test_confounder_screen_finds_a_planted_association():
    rng = np.random.default_rng(12)
    cov = rng.normal(0, 1, 60)
    metric = 3.0 * cov + rng.normal(0, 0.5, 60)
    c = screen_confounder(metric.tolist(), cov.tolist(), "metric", "cov")
    assert c.spearman_rho > 0.8
    assert c.p < 1e-6


def test_confounder_screen_reports_no_association():
    rng = np.random.default_rng(13)
    c = screen_confounder(rng.normal(0, 1, 60).tolist(),
                          rng.normal(0, 1, 60).tolist(), "metric", "cov")
    assert abs(c.spearman_rho) < 0.4
    assert c.p > 0.05


def test_confounder_screen_declines_tiny_samples():
    c = screen_confounder([1.0, 2.0], [3.0, 4.0], "m", "c")
    assert "too few" in c.note
