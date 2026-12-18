"""Baseline and spontaneous-activity measures.

These answer the question the amplitude metrics cannot: *does expressing the
construct disturb the neuron's normal behaviour?* A construct that triples the
ultrasound response while doubling spontaneous firing is not obviously a better
actuator, and nothing in the response-magnitude metrics would say so.

Two windows are available in this archive:

- the **pre-stimulus window** of every stimulated recording (0 to ~19.4 s), which
  is free of ultrasound by construction and present on all 422 dishes;
- the **0 W/cm2 sham condition** of Fig 7, which is a full-length recording with
  the stimulus sequence delivered at zero intensity. That gives a direct
  false-positive rate: how often the response detector fires when there is no
  stimulus. It is the closest thing the deposit has to a specificity control.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from .archive import Trace

#: Pre-stimulus window, seconds. Starts at 2 s to skip any shutter transient and
#: ends before the first stimulus at 19.3749 s.
PRESTIM_WINDOW = (2.0, 19.0)

#: An event must stand this many baseline SDs above the local signal to count.
EVENT_PROMINENCE_SD = 3.0
#: Floor on prominence in dF/F percent, so very quiet dishes do not report
#: events built out of digitisation noise.
EVENT_PROMINENCE_FLOOR = 0.5


@dataclass(frozen=True)
class BaselineProfile:
    """Spontaneous activity and noise characteristics of one dish, pre-stimulus."""

    trace_key: str
    window_s: float
    mean: float
    sd: float
    #: Peak-to-peak excursion, a drift- and burst-sensitive range measure.
    ptp: float
    #: Robust noise estimate: median absolute deviation scaled to an SD.
    mad_sd: float
    #: Linear slope over the window, dF/F percent per second.
    drift: float
    n_events: int
    event_rate_per_min: float
    #: Largest spontaneous excursion above the window median, percent dF/F.
    max_excursion: float


def _window(tr: Trace, window: tuple[float, float], assumed_fs: float = 100.0):
    t = tr.t if tr.time_base_is_valid() else tr.reconstructed_time(assumed_fs)
    lo, hi = window
    m = (t >= lo) & (t < hi) & np.isfinite(tr.f)
    return t[m], tr.f[m]


def baseline_profile(
    tr: Trace, window: tuple[float, float] = PRESTIM_WINDOW
) -> BaselineProfile | None:
    """Characterise one dish's pre-stimulus activity. None if the window is too short."""
    t, y = _window(tr, window)
    if y.size < 100:
        return None

    med = float(np.median(y))
    sd = float(np.std(y, ddof=1))
    mad = float(np.median(np.abs(y - med)))
    mad_sd = 1.4826 * mad
    drift = float(np.polyfit(t - t.mean(), y, 1)[0])

    prominence = max(EVENT_PROMINENCE_SD * mad_sd, EVENT_PROMINENCE_FLOOR)
    peaks, _ = find_peaks(y, prominence=prominence)
    span = float(t[-1] - t[0])

    return BaselineProfile(
        trace_key=tr.key,
        window_s=span,
        mean=float(np.mean(y)),
        sd=sd,
        ptp=float(np.ptp(y)),
        mad_sd=mad_sd,
        drift=drift,
        n_events=int(peaks.size),
        event_rate_per_min=float(peaks.size / span * 60.0) if span > 0 else float("nan"),
        max_excursion=float(np.max(y) - med),
    )


def baseline_profiles(traces: list[Trace], **kw) -> list[BaselineProfile]:
    out = []
    for tr in traces:
        p = baseline_profile(tr, **kw)
        if p is not None:
            out.append(p)
    return out


@dataclass(frozen=True)
class ShamResult:
    """False-positive rate from a 0 W/cm2 sham condition."""

    condition_file: str
    n_dishes: int
    n_sham_stimuli: int
    n_flagged: int
    #: Fraction of sham stimuli the response detector called a response.
    false_positive_rate: float
    #: Mean AUC measured in the sham windows -- should be near zero.
    mean_sham_auc: float


def sham_false_positive_rate(responses: list, condition_file: str) -> ShamResult:
    """How often the detector fires on a sham (0 W/cm2) stimulus.

    ``responses`` are :class:`~sonochar.metrics.StimulusResponse` objects from the
    sham condition only. A non-zero rate is expected: cortical cultures burst
    spontaneously, and a 5 s window after each sham onset will sometimes contain
    a burst. The rate is the detector's specificity floor, and any
    response-probability figure for a real intensity must be read against it.
    """
    if not responses:
        return ShamResult(condition_file, 0, 0, 0, float("nan"), float("nan"))
    flagged = sum(1 for r in responses if r.responded)
    return ShamResult(
        condition_file=condition_file,
        n_dishes=len({r.trace_key for r in responses}),
        n_sham_stimuli=len(responses),
        n_flagged=flagged,
        false_positive_rate=flagged / len(responses),
        mean_sham_auc=float(np.mean([r.auc for r in responses])),
    )
