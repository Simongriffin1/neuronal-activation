"""Tests for the characterisation layer: metrics, detection, dose-response, variance.

Fixtures are synthetic traces with known ground truth, built in the deposit's
layout. Nothing here uses real data.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from sonochar.archive import STIM_TIMES_5, Trace  # noqa: E402
from sonochar.baseline import baseline_profile  # noqa: E402
from sonochar.characterize import (  # noqa: E402
    MIN_AUC_FOR_RATIO,
    dish_profile,
    variance_components,
)
from sonochar.detect import response_test  # noqa: E402
from sonochar.doseresp import detection_threshold, fit_dose_response, hill  # noqa: E402
from sonochar.metrics import stimulus_responses  # noqa: E402

FS = 100.0
N = 12000


def make_trace(
    amplitude=10.0, tau=1.0, noise=0.1, seed=0, events=(), key="Fig7/x.mat", var="fdata1"
) -> Trace:
    """A 120 s, 100 Hz trace with a known response to each of the 5 stimuli."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    f = rng.normal(0.0, noise, N)
    for onset in STIM_TIMES_5:
        m = t >= onset
        f[m] += amplitude * np.exp(-(t[m] - onset) / tau)
    for et, ea in events:                      # spontaneous bursts
        m = t >= et
        f[m] += ea * np.exp(-(t[m] - et) / tau)
    return Trace(source_file=key, variable=var, t=t, f=f)


# --- metrics ---------------------------------------------------------------


def test_metrics_recover_known_amplitude_and_shape():
    tr = make_trace(amplitude=10.0, tau=1.0, noise=0.05)
    rs = stimulus_responses(tr)
    assert len(rs) == 5
    for r in rs:
        assert r.peak == pytest.approx(10.0, abs=0.3)
        assert r.peak_time == pytest.approx(0.0, abs=0.1)
        # Integral of A*exp(-t/tau) over 0..5 s with tau = 1 is ~A*(1-e^-5).
        assert r.auc == pytest.approx(10.0 * (1 - np.exp(-5.0)), rel=0.1)
        assert r.responded
        # Decay to 1/e of peak takes exactly tau.
        assert r.recovery_1e == pytest.approx(1.0, abs=0.15)


def test_latency_tracks_a_delayed_response():
    rng = np.random.default_rng(3)
    t = np.arange(N) / FS
    f = rng.normal(0.0, 0.05, N)
    delay = 0.75
    for onset in STIM_TIMES_5:
        m = t >= onset + delay
        f[m] += 10.0 * np.exp(-(t[m] - onset - delay) / 1.0)
    tr = Trace("Fig7/x.mat", "fdata1", t, f)
    lat = [r.onset_threshold for r in stimulus_responses(tr)]
    assert np.allclose(lat, delay, atol=0.1)


def test_non_responder_is_not_flagged():
    tr = make_trace(amplitude=0.0, noise=0.1, seed=7)
    rs = stimulus_responses(tr)
    assert sum(r.responded for r in rs) == 0


def test_naive_peak_criterion_fires_on_pure_noise():
    """Why MIN_SUSTAINED_S exists.

    "Peak over the window exceeds baseline + 3 SD" compares the maximum of ~500
    samples against a 3-sigma bound, which Gaussian noise clears roughly half
    the time. The sustained criterion must not.
    """
    naive_hits = sustained_hits = total = 0
    for seed in range(40):
        rs = stimulus_responses(make_trace(amplitude=0.0, noise=0.1, seed=100 + seed))
        naive_hits += sum(r.responded_naive for r in rs)
        sustained_hits += sum(r.responded for r in rs)
        total += len(rs)
    assert naive_hits / total > 0.25      # the artefact is large
    assert sustained_hits / total < 0.05  # and the fix removes it


# --- dish profile ----------------------------------------------------------


def test_dish_profile_reports_perfect_repeatability_for_identical_trials():
    tr = make_trace(amplitude=10.0, noise=0.01, seed=1)
    p = dish_profile(tr)
    assert p.n_stimuli == 5
    assert p.response_probability == 1.0
    assert p.trial_cv < 0.05            # identical responses
    assert abs(p.rundown_per_stim) < 0.02


def test_dish_profile_detects_rundown():
    rng = np.random.default_rng(2)
    t = np.arange(N) / FS
    f = rng.normal(0.0, 0.05, N)
    for i, onset in enumerate(STIM_TIMES_5):
        m = t >= onset
        f[m] += (10.0 - 2.0 * i) * np.exp(-(t[m] - onset) / 1.0)   # fades each trial
    p = dish_profile(Trace("Fig7/x.mat", "fdata1", t, f))
    assert p.rundown_per_stim < -0.2    # clearly negative
    assert p.trial_cv > 0.2


def test_ratio_metrics_undefined_near_zero_mean():
    """CV and rundown must not explode on a dish that is not responding."""
    p = dish_profile(make_trace(amplitude=0.0, noise=0.1, seed=11))
    assert p.mean_auc < MIN_AUC_FOR_RATIO
    assert np.isnan(p.trial_cv)
    assert np.isnan(p.rundown_per_stim)


# --- baseline --------------------------------------------------------------


def test_baseline_profile_counts_spontaneous_events():
    tr = make_trace(amplitude=10.0, noise=0.05, seed=4,
                    events=[(5.0, 8.0), (10.0, 8.0), (15.0, 8.0)])
    bp = baseline_profile(tr)
    assert bp is not None
    assert bp.n_events == 3
    assert bp.event_rate_per_min == pytest.approx(3 / 17 * 60, rel=0.1)


def test_baseline_profile_quiet_dish_has_no_events():
    bp = baseline_profile(make_trace(amplitude=10.0, noise=0.02, seed=5))
    assert bp is not None and bp.n_events == 0


# --- time-locked detection -------------------------------------------------


def test_timelocked_detector_finds_a_real_response():
    tr = make_trace(amplitude=10.0, noise=0.1, seed=6)
    rt = response_test(tr)
    assert rt is not None
    assert rt.n_stimuli == 5
    assert rt.n_null_windows > 10
    assert rt.response_probability == 1.0
    assert rt.z_vs_null > 3
    # The null must not contain the responses it is a null for.
    assert abs(rt.null_auc_mean) < 0.5 * rt.stim_auc_mean


def test_timelocked_detector_rejects_a_sham_with_spontaneous_bursts():
    """The failure mode this module exists for: bursts but no stimulus response.

    The naive threshold flags these windows; the within-dish null should not,
    because bursts of the same size occur throughout the recording.
    """
    rng = np.random.default_rng(8)
    t = np.arange(N) / FS
    f = rng.normal(0.0, 0.1, N)
    for et in np.arange(3.0, 119.0, 7.0):      # regular spontaneous bursts
        m = t >= et
        f[m] += 12.0 * np.exp(-(t[m] - et) / 1.0)
    tr = Trace("Fig7/sham.mat", "fdata1", t, f)

    naive = stimulus_responses(tr)
    naive_rate = float(np.mean([r.responded for r in naive]))
    rt = response_test(tr)

    assert naive_rate > 0.0                     # naive detector is fooled
    assert rt is not None
    assert rt.response_probability <= 0.2       # time-locked test is not


# --- variance components ---------------------------------------------------


def test_icc_is_high_when_dishes_differ_and_trials_agree():
    traces = [make_trace(amplitude=a, noise=0.01, seed=i, var=f"fdata{i}")
              for i, a in enumerate([5.0, 10.0, 20.0, 40.0])]
    rs = [r for tr in traces for r in stimulus_responses(tr)]
    vc = variance_components(rs)
    assert vc.n_dishes == 4 and vc.n_trials == 20
    assert vc.icc > 0.9


def test_icc_is_low_when_trials_vary_within_dish():
    rng = np.random.default_rng(12)
    traces = []
    for i in range(6):
        t = np.arange(N) / FS
        f = rng.normal(0.0, 0.05, N)
        for onset in STIM_TIMES_5:              # same dish mean, wild trial spread
            m = t >= onset
            f[m] += rng.uniform(1.0, 40.0) * np.exp(-(t[m] - onset) / 1.0)
        traces.append(Trace("Fig7/x.mat", f"fdata{i}", t, f))
    vc = variance_components([r for tr in traces for r in stimulus_responses(tr)])
    assert vc.icc < 0.3
    assert vc.effective_n > vc.n_dishes         # trials carry extra information


# --- dose-response ---------------------------------------------------------


def test_hill_fit_recovers_a_known_i50():
    xs = [0.0, 3.0, 6.0, 9.0, 12.0, 15.0]
    rng = np.random.default_rng(13)
    groups = [
        (hill(np.full(5, x), 0.0, 100.0, 6.0, 2.0) + rng.normal(0, 2, 5)).tolist()
        for x in xs
    ]
    fit = fit_dose_response(xs, groups, label="synthetic", n_boot=200)
    assert fit.converged
    assert fit.i50 == pytest.approx(6.0, rel=0.3)
    assert fit.r2 > 0.9
    assert fit.spearman_rho > 0.8


def test_non_monotone_series_is_flagged_not_silently_fitted():
    xs = [0.0, 3.0, 6.0, 9.0, 12.0, 15.0]
    groups = [[10.0, 11.0, 9.0] for _ in xs]      # flat: no dose dependence
    fit = fit_dose_response(xs, groups, label="flat", n_boot=100)
    assert any("not monotone" in n or "no response range" in n for n in fit.notes)


def test_detection_threshold_brackets_the_first_separating_intensity():
    xs = [0.0, 3.0, 6.0, 9.0, 12.0, 15.0]
    rng = np.random.default_rng(14)
    control = [rng.normal(10, 1, 6).tolist() for _ in xs]
    construct = [
        rng.normal(10 if x < 9 else 30, 1, 6).tolist() for x in xs
    ]
    thr = detection_threshold(xs, construct, control, label="t")
    assert thr.at_or_above == 9.0
    assert thr.below == 6.0
    assert "between 6 and 9" in thr.describe()


def test_detection_threshold_reports_no_separation():
    """With identical distributions, separation should be found at chance only.

    Averaged over seeds the false-positive rate must sit near alpha; this guards
    against a one-sided test that drifts systematically positive.
    """
    xs = [0.0, 3.0, 6.0]
    found = 0
    trials = 60
    for seed in range(trials):
        rng = np.random.default_rng(seed)
        a = [rng.normal(10, 1, 6).tolist() for _ in xs]
        b = [rng.normal(10, 1, 6).tolist() for _ in xs]
        if detection_threshold(xs, a, b, label="t").at_or_above is not None:
            found += 1
    # Three intensities examined per trial, so the per-trial rate is ~1-(1-a)^3.
    assert found / trials < 0.25


def _delayed_trace(noise: float, seed: int, delay: float = 0.75,
                   amplitude: float = 10.0, rise: float = 0.15) -> Trace:
    """Synthetic dish with a known onset, so an estimator's bias is measurable."""
    rng = np.random.default_rng(seed)
    t = np.arange(N) / FS
    f = rng.normal(0.0, noise, N)
    for onset in STIM_TIMES_5:
        m = t >= onset + delay
        dt = t[m] - onset - delay
        f[m] += amplitude * (1.0 - np.exp(-dt / rise)) * np.exp(-dt / 1.0)
    return Trace("Fig7/x.mat", "fdata1", t, f)


def test_fractional_onset_does_not_scale_with_noise():
    """The confounder fix of docs/report.md section 5.

    ``onset_threshold`` crosses baseline + 3 SD, so its threshold grows with the
    dish's noise and the estimate drifts later in a noisier dish. ``onset_frac``
    crosses a fixed fraction of the trial's own peak, so it must not.
    """
    noises = [0.05, 0.2, 0.5, 1.0]
    thr, frac = [], []
    for i, noise in enumerate(noises):
        rs = stimulus_responses(_delayed_trace(noise, seed=100 + i))
        rs = [r for r in rs if r.responded]
        assert rs, f"no response detected at noise={noise}"
        thr.append(float(np.nanmean([r.onset_threshold for r in rs])))
        frac.append(float(np.nanmean([r.onset_frac for r in rs])))

    # The threshold estimator is pulled later as noise grows.
    assert thr[-1] - thr[0] > 0.04
    # The fractional estimator stays put, and near the true onset. The 20% point
    # of a 150 ms rise sits ~35 ms after onset, so it is early by construction.
    assert max(frac) - min(frac) < 0.04
    assert all(abs(x - 0.75) < 0.12 for x in frac)


def test_fractional_onset_tracks_a_real_delay_difference():
    """It must still see a genuine kinetic difference, not just be stable."""
    fast = stimulus_responses(_delayed_trace(0.3, seed=11, delay=0.40))
    slow = stimulus_responses(_delayed_trace(0.3, seed=12, delay=0.90))
    fm = float(np.nanmean([r.onset_frac for r in fast if r.responded]))
    sm = float(np.nanmean([r.onset_frac for r in slow if r.responded]))
    assert sm - fm == pytest.approx(0.5, abs=0.1)
