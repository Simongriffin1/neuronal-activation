"""Per-stimulus response metrics.

Everything here is computed **per stimulus**, not per dish. Dish-level summaries
are built by aggregating these, which keeps the trial structure available for
the repeat-within-dish analysis (see docs/analysis-plan.md section 2).

Two conventions are implemented side by side:

``paper``
    Yoo et al.'s own definitions, transcribed from the Methods, so that
    reproduction is a genuine check rather than a curve-fit to the figures:

        "Intensities during 500 ms before the onset of ultrasound stimulation
        were averaged, and this average was used as a baseline to calculate the
        area under the curve response to stimulation. Calcium signals within a
        time window between 0 s (onset of ultrasound) to 5 s were used for the
        calculation of area under the curve."

        "To calculate calcium response delay, calcium signal was fitted using
        sigmoid fitting method (4-parameter logistic regression, R-square >0.95),
        then 0.2% increase in the magnitude was set as onset time."

``robust``
    Alternatives used to test whether a published conclusion depends on the
    convention: a longer pre-stimulus baseline, and a threshold-crossing latency
    that needs no curve fit.

The Methods do not state whether the published per-dish value is the response to
the first stimulus or the mean over all five. :func:`aggregate_dish` therefore
offers both, and the reproduction script reports both.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Literal

import numpy as np
from scipy.optimize import curve_fit

from .archive import Trace

#: Pre-stimulus baseline window, seconds before onset (Methods: 500 ms).
PAPER_BASELINE_S = 0.5
#: Response integration window, seconds after onset (Methods: 0-5 s).
PAPER_RESPONSE_S = 5.0
#: Fractional rise defining onset (Methods: "0.2% increase in the magnitude").
PAPER_ONSET_FRACTION = 0.002
#: Minimum R-square for a 4PL fit to be accepted (Methods: "R-square >0.95").
PAPER_MIN_R2 = 0.95

#: Threshold, in baseline SDs, for calling a sample part of a response.
RESPONSE_SD_THRESHOLD = 3.0

#: Fraction of the trial's own peak that defines a noise-independent onset.
#:
#: ``onset_threshold`` crosses baseline + 3 SD, so its threshold *scales with the
#: dish's noise*: a noisier dish takes longer to cross, which manufactured the
#: rho = +0.33 association between latency and baseline SD reported in
#: docs/hypothesis-tests.md section 4. Crossing a fixed fraction of the trial's
#: own peak removes that scaling: the threshold is set by the response, not by
#: the noise. It is still a biased estimator when SNR is low -- noise displaces
#: the apparent peak -- but the bias no longer tracks the noise level, which is
#: what a between-arm latency comparison needs.
ONSET_PEAK_FRACTION = 0.2

#: Smoothing applied before the fractional-onset search, seconds. A calcium
#: transient rises over hundreds of ms, so 100 ms of smoothing costs no real
#: timing information and stops one sample from setting the crossing.
ONSET_SMOOTH_S = 0.1

#: Seconds the signal must stay above that threshold for the excursion to count.
#:
#: Without this, "peak in the window exceeds baseline + 3 SD" is a comparison of
#: the *maximum* of ~500 samples against a 3-sigma bound, which pure Gaussian
#: noise clears about 48% of the time (tests/test_characterization.py). That is
#: a multiple-comparisons artefact, not a property of the biology, and it is the
#: larger part of why the naive criterion flags 40-80% of 0 W/cm2 sham stimuli.
#: A real calcium transient is sustained over hundreds of milliseconds; a noise
#: spike is one sample wide.
MIN_SUSTAINED_S = 0.15


@dataclass(frozen=True)
class StimulusResponse:
    """Metrics for one ultrasound stimulus delivered to one dish."""

    trace_key: str
    stim_index: int
    stim_time: float

    baseline_mean: float
    baseline_sd: float

    peak: float               # max baseline-subtracted dF/F in the window, percent
    peak_time: float          # seconds after onset
    auc: float                # percent * seconds, baseline-subtracted
    snr: float                # peak / baseline SD

    onset_4pl: float          # seconds after onset; NaN if the fit was rejected
    onset_threshold: float    # seconds after onset; NaN if never crossed
    onset_frac: float         # seconds after onset, 20% of this trial's peak
    r2_4pl: float

    recovery_1e: float        # seconds from peak to 1/e of peak; NaN if no recovery
    recovery_baseline: float  # seconds from peak back within baseline + 2 SD

    responded: bool           # sustained excursion above baseline + 3 SD
    responded_naive: bool     # peak alone exceeds baseline + 3 SD (see MIN_SUSTAINED_S)
    fit_rejected: bool


def _four_param_logistic(t, bottom, top, t_half, slope):
    # Clipped so a steep fit cannot overflow; exp(+-700) already saturates the
    # logistic to its asymptotes in double precision.
    z = np.clip(-slope * (np.asarray(t, dtype=float) - t_half), -700.0, 700.0)
    return bottom + (top - bottom) / (1.0 + np.exp(z))


def _fit_4pl(t: np.ndarray, y: np.ndarray) -> tuple[np.ndarray | None, float]:
    """Fit a 4-parameter logistic. Returns (params, r_squared); params None on failure."""
    if t.size < 8 or not np.all(np.isfinite(y)):
        return None, float("nan")
    span = float(y.max() - y.min())
    if span <= 0:
        return None, float("nan")
    p0 = [float(y[0]), float(y.max()), float(t[int(np.argmax(y))] * 0.5), 5.0]
    bounds = (
        [y.min() - span, y.min(), t[0], 1e-3],
        [y.max(), y.max() + span, t[-1], 1e3],
    )
    try:
        params, _ = curve_fit(_four_param_logistic, t, y, p0=p0, bounds=bounds, maxfev=20000)
    except Exception:
        return None, float("nan")
    resid = y - _four_param_logistic(t, *params)
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1.0 - float((resid**2).sum()) / ss_tot if ss_tot > 0 else float("nan")
    return params, r2


def _moving_average(y: np.ndarray, n: int) -> np.ndarray:
    """Centred moving average, edge-padded, for the fractional-onset search."""
    if n <= 1 or y.size < n:
        return y.astype(float)
    pad = n // 2
    padded = np.concatenate([np.full(pad, y[0]), y.astype(float), np.full(pad, y[-1])])
    kern = np.ones(n) / n
    sm = np.convolve(padded, kern, mode="same")
    return sm[pad:pad + y.size]


def _fractional_onset(rt: np.ndarray, ry: np.ndarray, k_peak: int,
                      peak: float, dt: float) -> float:
    """Time at which the rising phase first reaches a fixed fraction of its peak.

    Searched backwards from the peak so that an earlier, unrelated excursion in
    the same window cannot claim the onset, and linearly interpolated between
    samples. Returns NaN when the peak is not positive or the rise is shorter
    than two samples.
    """
    if not np.isfinite(peak) or peak <= 0 or k_peak < 1:
        return float("nan")
    n = max(int(round(ONSET_SMOOTH_S / dt)), 1) if dt > 0 else 1
    sm = _moving_average(ry[:k_peak + 1], n)
    target = ONSET_PEAK_FRACTION * peak
    below = np.flatnonzero(sm < target)
    if below.size == 0:
        return float(rt[0])
    j = int(below[-1])
    if j >= k_peak:
        return float(rt[k_peak])
    y0, y1 = sm[j], sm[j + 1]
    if y1 == y0:
        return float(rt[j + 1])
    frac = (target - y0) / (y1 - y0)
    return float(rt[j] + frac * (rt[j + 1] - rt[j]))


def _sustained_runs(mask: np.ndarray, min_samples: int) -> np.ndarray:
    """Indices where ``mask`` is True for at least ``min_samples`` in a row."""
    if mask.size == 0 or min_samples <= 1:
        return np.flatnonzero(mask)
    padded = np.concatenate(([False], mask, [False]))
    edges = np.flatnonzero(padded[1:] != padded[:-1])
    starts, ends = edges[0::2], edges[1::2]
    keep = (ends - starts) >= min_samples
    if not keep.any():
        return np.array([], dtype=int)
    return np.concatenate([np.arange(s, e) for s, e in zip(starts[keep], ends[keep])])


def _time_base(tr: Trace, assumed_fs: float = 100.0) -> np.ndarray:
    """The trace's own time base, or a reconstructed one when it is broken."""
    return tr.t if tr.time_base_is_valid() else tr.reconstructed_time(assumed_fs)


def stimulus_responses(
    tr: Trace,
    convention: Literal["paper", "robust"] = "paper",
    response_window_s: float = PAPER_RESPONSE_S,
) -> list[StimulusResponse]:
    """Metrics for every stimulus in one dish recording.

    Returns an empty list for recordings with no stimulus protocol (the
    spontaneous-activity records).
    """
    stim_times = tr.stim_times()
    if not stim_times:
        return []

    baseline_s = PAPER_BASELINE_S if convention == "paper" else 5.0
    t = _time_base(tr)
    f = tr.f
    out: list[StimulusResponse] = []

    for i, onset in enumerate(stim_times):
        bm = (t >= onset - baseline_s) & (t < onset)
        rm = (t >= onset) & (t <= onset + response_window_s)
        if bm.sum() < 5 or rm.sum() < 10:
            continue

        bvals = f[bm]
        b_mean = float(np.mean(bvals))
        # The paper's 500 ms baseline is only ~50 samples at 100 Hz, so its SD is
        # noisy. Use a 5 s window for the SD (noise scale) regardless of
        # convention, while keeping the paper's 500 ms mean as the offset.
        sdm = (t >= onset - 5.0) & (t < onset)
        b_sd = float(np.std(f[sdm], ddof=1)) if sdm.sum() > 5 else float(np.std(bvals, ddof=1))

        rt = t[rm] - onset
        ry = f[rm] - b_mean

        k_peak = int(np.argmax(ry))
        peak = float(ry[k_peak])
        peak_time = float(rt[k_peak])
        auc = float(np.trapezoid(ry, rt))
        snr = peak / b_sd if b_sd > 0 else float("nan")

        # Naive criterion, kept only so the report can quantify how badly it
        # fails; never used to gate anything downstream.
        responded_naive = bool(b_sd > 0 and peak > RESPONSE_SD_THRESHOLD * b_sd)

        # Sustained criterion: the signal must hold above threshold long enough
        # to be a calcium transient rather than a noise sample.
        dt = float(np.median(np.diff(rt))) if rt.size > 1 else 0.01
        min_samples = max(int(round(MIN_SUSTAINED_S / dt)), 1) if dt > 0 else 1
        above = _sustained_runs(ry > RESPONSE_SD_THRESHOLD * b_sd, min_samples) \
            if b_sd > 0 else np.array([], dtype=int)
        responded = bool(above.size > 0)

        # --- onset by 4PL fit, the paper's method ---------------------------
        # Fit over onset -> peak, the monotone rising phase the 4PL describes.
        rise = slice(0, max(k_peak + 1, 8))
        params, r2 = _fit_4pl(rt[rise], ry[rise])
        fit_rejected = params is None or not np.isfinite(r2) or r2 < PAPER_MIN_R2
        onset_4pl = float("nan")
        if not fit_rejected:
            bottom, top, t_half, slope = params
            target = bottom + PAPER_ONSET_FRACTION * (top - bottom)
            # Invert the logistic at the 0.2% level.
            frac = PAPER_ONSET_FRACTION
            if 0.0 < frac < 1.0 and slope > 0:
                onset_4pl = float(t_half + np.log(frac / (1.0 - frac)) / slope)
                if not (rt[0] - 1.0 <= onset_4pl <= rt[-1]):
                    onset_4pl = float("nan")
            _ = target

        # --- onset by threshold crossing, needing no fit ---------------------
        # Onset is the start of the first *sustained* excursion, so a single
        # noise sample early in the window cannot set the latency.
        onset_threshold = float(rt[above[0]]) if above.size else float("nan")

        # --- onset relative to the trial's own peak --------------------------
        # Primary estimator for any between-arm latency comparison, because its
        # threshold does not scale with the dish's noise. Only defined for a
        # trial that produced a sustained response.
        onset_frac = _fractional_onset(rt, ry, k_peak, peak, dt) if responded else float("nan")

        # --- recovery --------------------------------------------------------
        recovery_1e = float("nan")
        recovery_baseline = float("nan")
        if responded and peak > 0:
            tail_y, tail_t = ry[k_peak:], rt[k_peak:]
            below_1e = np.flatnonzero(tail_y <= peak / np.e)
            if below_1e.size:
                recovery_1e = float(tail_t[below_1e[0]] - peak_time)
            below_base = np.flatnonzero(tail_y <= 2.0 * b_sd)
            if below_base.size:
                recovery_baseline = float(tail_t[below_base[0]] - peak_time)

        out.append(
            StimulusResponse(
                trace_key=tr.key, stim_index=i, stim_time=float(onset),
                baseline_mean=b_mean, baseline_sd=b_sd,
                peak=peak, peak_time=peak_time, auc=auc, snr=snr,
                onset_4pl=onset_4pl, onset_threshold=onset_threshold,
                onset_frac=onset_frac, r2_4pl=float(r2),
                recovery_1e=recovery_1e, recovery_baseline=recovery_baseline,
                responded=responded, responded_naive=responded_naive,
                fit_rejected=bool(fit_rejected),
            )
        )
    return out


def archive_responses(traces: list[Trace], **kw) -> list[StimulusResponse]:
    out: list[StimulusResponse] = []
    for tr in traces:
        out.extend(stimulus_responses(tr, **kw))
    return out


# ---------------------------------------------------------------------------
# Dish-level aggregation
# ---------------------------------------------------------------------------

#: How a dish's single value is derived from its 5 or 10 stimulus responses.
#: The Methods do not say which the published figures use, so both are reported.
DishRule = Literal["first", "mean"]


def aggregate_dish(
    responses: list[StimulusResponse],
    metric: str = "auc",
    rule: DishRule = "mean",
) -> dict[str, float]:
    """Collapse per-stimulus metrics to one value per dish trace."""
    per_dish: dict[str, list[tuple[int, float]]] = {}
    for r in responses:
        v = getattr(r, metric)
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            continue
        per_dish.setdefault(r.trace_key, []).append((r.stim_index, float(v)))

    out: dict[str, float] = {}
    for key, pairs in per_dish.items():
        pairs.sort()
        vals = [v for _, v in pairs]
        out[key] = vals[0] if rule == "first" else float(np.mean(vals))
    return out


def responses_to_rows(responses: list[StimulusResponse]) -> list[dict]:
    return [asdict(r) for r in responses]
