"""Time-locked response detection, with a within-dish null.

Why this module exists
----------------------
The obvious responder criterion -- "peak in the 5 s after onset exceeds baseline
+ 3 SD" -- is unusable on these recordings, and the deposit proves it. Applied to
the Fig 7 **0 W/cm2 sham** condition, where no ultrasound is delivered at all, it
flags 40-80% of sham stimuli as responses (``reports/characterization.json``,
``sham_specificity``). Primary cortical cultures burst spontaneously several
times a minute, so a 5 s window placed anywhere often contains a burst. A
criterion with a 40-80% false-positive rate cannot support a statement about
response probability, reliability or selectivity, which are three of the ten
metrics this project set out to quantify.

The fix is to stop asking "did something happen after the stimulus?" and start
asking "did more happen after the stimulus than happens at a comparable moment
in the same recording?" Each dish supplies its own null: windows of identical
length drawn from the parts of its own trace that are not stimulus-locked. That
controls for the dish's own burst rate, noise level and drift, none of which a
fixed SD threshold accounts for.

This is a per-dish, self-controlled test. It needs no untreated control dish,
which matters because dish identity is not recoverable across condition files.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .archive import Trace
from .metrics import PAPER_BASELINE_S, PAPER_RESPONSE_S, _time_base

#: Seconds after a stimulus onset that are excluded from the null pool, so the
#: null is not contaminated by the responses being tested. Covers the response
#: window plus a recovery margin.
NULL_EXCLUSION_S = 10.0
#: Seconds at the start of a recording excluded from the null pool.
NULL_LEADIN_S = 1.0


@dataclass(frozen=True)
class ResponseTest:
    """Time-locked response detection for one dish against its own null."""

    trace_key: str
    n_stimuli: int
    n_null_windows: int

    #: Mean AUC in the stimulus windows.
    stim_auc_mean: float
    #: Mean and SD of AUC in the null windows from the same recording.
    null_auc_mean: float
    null_auc_sd: float

    #: Per-stimulus one-sided empirical p: fraction of null windows whose AUC
    #: equals or exceeds that stimulus's AUC.
    stim_p: tuple[float, ...]
    #: Stimuli significant at ``alpha`` against the within-dish null.
    n_significant: int
    #: Time-locked response probability: significant stimuli / stimuli tested.
    response_probability: float
    #: Standardised effect: (stim mean - null mean) / null SD.
    z_vs_null: float
    alpha: float


def _window_auc(t: np.ndarray, f: np.ndarray, start: float, length: float,
                baseline_s: float) -> float | None:
    """Baseline-subtracted AUC for one window, using the same convention as the paper."""
    bm = (t >= start - baseline_s) & (t < start)
    rm = (t >= start) & (t <= start + length)
    if bm.sum() < 5 or rm.sum() < 10:
        return None
    b = float(np.mean(f[bm]))
    return float(np.trapezoid(f[rm] - b, t[rm] - start))


def null_window_starts(
    tr: Trace,
    length: float = PAPER_RESPONSE_S,
    baseline_s: float = PAPER_BASELINE_S,
    step: float = 1.0,
) -> list[float]:
    """Candidate start times for null windows: everywhere not stimulus-locked."""
    t = _time_base(tr)
    if t.size < 2:
        return []
    stim = tr.stim_times()
    lo = float(t[0]) + NULL_LEADIN_S + baseline_s
    hi = float(t[-1]) - length
    starts: list[float] = []
    s = lo
    while s <= hi:
        # A null window must not *overlap* a stimulus, so the exclusion zone
        # extends a full window length before each onset as well as a recovery
        # margin after it. Excluding only [onset - baseline, onset + margin]
        # lets a window starting just before an onset swallow the response it
        # is meant to be a null for, which inflates the null mean and SD and
        # destroys the test's sensitivity.
        if all(
            not (onset - baseline_s - length <= s <= onset + NULL_EXCLUSION_S)
            for onset in stim
        ):
            starts.append(s)
        s += step
    return starts


def response_test(
    tr: Trace,
    alpha: float = 0.05,
    length: float = PAPER_RESPONSE_S,
    baseline_s: float = PAPER_BASELINE_S,
) -> ResponseTest | None:
    """Test each stimulus of one dish against windows from its own recording."""
    stim = tr.stim_times()
    if not stim:
        return None
    t, f = _time_base(tr), tr.f

    null_aucs = [
        a for s in null_window_starts(tr, length, baseline_s)
        if (a := _window_auc(t, f, s, length, baseline_s)) is not None
    ]
    stim_aucs = [
        a for onset in stim
        if (a := _window_auc(t, f, float(onset), length, baseline_s)) is not None
    ]
    if not stim_aucs or len(null_aucs) < 10:
        return None

    null = np.asarray(null_aucs, dtype=float)
    # Empirical one-sided p with the usual +1 correction, so p is never zero.
    ps = tuple(
        float((np.sum(null >= a) + 1) / (null.size + 1)) for a in stim_aucs
    )
    n_sig = int(sum(p < alpha for p in ps))
    null_sd = float(null.std(ddof=1))

    return ResponseTest(
        trace_key=tr.key,
        n_stimuli=len(stim_aucs),
        n_null_windows=int(null.size),
        stim_auc_mean=float(np.mean(stim_aucs)),
        null_auc_mean=float(null.mean()),
        null_auc_sd=null_sd,
        stim_p=ps,
        n_significant=n_sig,
        response_probability=n_sig / len(stim_aucs),
        z_vs_null=(float(np.mean(stim_aucs)) - float(null.mean())) / null_sd
        if null_sd > 0 else float("nan"),
        alpha=alpha,
    )


def response_tests(traces: list[Trace], **kw) -> list[ResponseTest]:
    out = []
    for tr in traces:
        r = response_test(tr, **kw)
        if r is not None:
            out.append(r)
    return out


@dataclass(frozen=True)
class DetectorComparison:
    """Side-by-side specificity of three detectors on the same stimuli."""

    label: str
    n_stimuli: int
    #: "peak in the window exceeds baseline + 3 SD" -- the obvious criterion.
    naive_rate: float
    #: The same threshold, but requiring a sustained excursion.
    sustained_rate: float
    #: Time-locked test against windows from the dish's own recording.
    timelocked_rate: float


def compare_detectors(
    traces: list[Trace], naive_responses: list, label: str = "", alpha: float = 0.05
) -> DetectorComparison:
    """Rate at which each detector calls a response, on the same stimuli.

    Run on a sham condition, both rates are false-positive rates.
    """
    naive_rate = (
        float(np.mean([r.responded_naive for r in naive_responses]))
        if naive_responses else float("nan")
    )
    sustained_rate = (
        float(np.mean([r.responded for r in naive_responses]))
        if naive_responses else float("nan")
    )
    tests = response_tests(traces, alpha=alpha)
    tl = (
        float(np.mean([t.response_probability for t in tests])) if tests else float("nan")
    )
    return DetectorComparison(label, len(naive_responses), naive_rate, sustained_rate, tl)
