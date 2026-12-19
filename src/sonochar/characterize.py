"""Per-construct characterisation: the scorecard.

Brings the per-stimulus metrics, baseline measures and dose-response fits
together into one profile per construct, so that two constructs can be compared
on more than response magnitude.

The repeatability and variance-decomposition parts use the one hierarchy this
archive genuinely supports -- **stimulus repeats nested in dish** (see
docs/analysis-plan.md section 2). Each dish contributes 5 or 10 successive
responses, which the published analyses collapse into a single number.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
from scipy import stats

from .archive import Trace
from .baseline import BaselineProfile, baseline_profile
from .metrics import StimulusResponse, stimulus_responses

#: Minimum mean AUC (percent dF/F x seconds) for a ratio metric -- coefficient
#: of variation, fractional rundown -- to be defined. Below this the dish is not
#: responding and a ratio about its mean is noise divided by noise.
MIN_AUC_FOR_RATIO = 2.0


@dataclass(frozen=True)
class DishProfile:
    """Every metric for one dish, summarised over its stimulus repeats."""

    trace_key: str
    n_stimuli: int

    mean_auc: float
    mean_peak: float
    mean_latency: float
    mean_latency_frac: float
    mean_recovery: float
    mean_snr: float

    #: Fraction of this dish's stimuli that produced a detected response.
    response_probability: float
    #: Coefficient of variation of AUC across this dish's stimulus repeats.
    trial_cv: float
    #: OLS slope of AUC against stimulus index, as a fraction of the dish's mean
    #: AUC per stimulus. Negative means the response runs down with repetition.
    rundown_per_stim: float

    baseline_sd: float
    baseline_event_rate: float
    baseline_drift: float

    qc_flags: tuple[str, ...] = ()


def _safe_mean(vals: list[float]) -> float:
    v = [x for x in vals if np.isfinite(x)]
    return float(np.mean(v)) if v else float("nan")


def dish_profile(tr: Trace, responses: list[StimulusResponse] | None = None) -> DishProfile | None:
    """Summarise one dish. None if it has no analysable stimuli."""
    rs = responses if responses is not None else stimulus_responses(tr)
    if not rs:
        return None
    rs = sorted(rs, key=lambda r: r.stim_index)

    aucs = np.array([r.auc for r in rs], dtype=float)
    finite = np.isfinite(aucs)
    mean_auc = float(aucs[finite].mean()) if finite.any() else float("nan")

    # A coefficient of variation is only meaningful about a mean that is clearly
    # non-zero. Dishes at 0 W/cm2, and non-responders generally, have mean AUC
    # near zero, where CV and fractional rundown diverge without saying anything
    # about repeatability. Both are left undefined there rather than reported as
    # enormous numbers that would dominate any median or plot.
    cv_defined = bool(
        finite.sum() > 1
        and np.isfinite(mean_auc)
        and mean_auc > max(MIN_AUC_FOR_RATIO, 2.0 * float(np.std(aucs[finite], ddof=1))
                           / max(np.sqrt(finite.sum()), 1.0))
    )

    trial_cv = float("nan")
    if cv_defined:
        trial_cv = float(np.std(aucs[finite], ddof=1) / mean_auc)

    rundown = float("nan")
    if cv_defined and finite.sum() > 2:
        idx = np.arange(len(aucs))[finite]
        slope = float(np.polyfit(idx, aucs[finite], 1)[0])
        rundown = slope / mean_auc

    bp: BaselineProfile | None = baseline_profile(tr)

    return DishProfile(
        trace_key=tr.key,
        n_stimuli=len(rs),
        mean_auc=mean_auc,
        mean_peak=_safe_mean([r.peak for r in rs]),
        mean_latency=_safe_mean([r.onset_threshold for r in rs]),
        mean_latency_frac=_safe_mean([r.onset_frac for r in rs]),
        mean_recovery=_safe_mean([r.recovery_1e for r in rs]),
        mean_snr=_safe_mean([r.snr for r in rs]),
        response_probability=float(np.mean([r.responded for r in rs])),
        trial_cv=trial_cv,
        rundown_per_stim=rundown,
        baseline_sd=bp.mad_sd if bp else float("nan"),
        baseline_event_rate=bp.event_rate_per_min if bp else float("nan"),
        baseline_drift=bp.drift if bp else float("nan"),
    )


# ---------------------------------------------------------------------------
# Variance decomposition across the one real hierarchy
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class VarianceComponents:
    """One-way random-effects decomposition of trial-level AUC.

    ``icc`` is the fraction of total variance lying *between* dishes. It decides
    whether the dish is the right unit of analysis:

    - high ICC: dishes differ systematically, trials within a dish agree, so one
      value per dish loses little and dish-level n is the honest n;
    - low ICC: most variance is trial-to-trial within a dish, so collapsing to
      one value per dish discards most of the information, and dish-level error
      bars understate what repeated stimulation could resolve.
    """

    n_dishes: int
    n_trials: int
    between_dish_var: float
    within_dish_var: float
    icc: float
    #: Effective n if trials were treated as independent, after design effect.
    effective_n: float


def variance_components(responses: list[StimulusResponse], metric: str = "auc") -> VarianceComponents:
    by_dish: dict[str, list[float]] = defaultdict(list)
    for r in responses:
        v = getattr(r, metric)
        if np.isfinite(v):
            by_dish[r.trace_key].append(float(v))
    groups = [np.asarray(v) for v in by_dish.values() if len(v) > 1]
    n_dishes = len(groups)
    n_trials = int(sum(g.size for g in groups))
    if n_dishes < 2:
        return VarianceComponents(n_dishes, n_trials, float("nan"), float("nan"),
                                  float("nan"), float("nan"))

    grand = float(np.mean(np.concatenate(groups)))
    k = n_trials / n_dishes  # average trials per dish
    ms_between = float(
        sum(g.size * (g.mean() - grand) ** 2 for g in groups) / (n_dishes - 1)
    )
    ss_within = float(sum(((g - g.mean()) ** 2).sum() for g in groups))
    df_within = n_trials - n_dishes
    ms_within = ss_within / df_within if df_within > 0 else float("nan")

    between = max((ms_between - ms_within) / k, 0.0) if np.isfinite(ms_within) else float("nan")
    total = between + ms_within
    icc = between / total if total and np.isfinite(total) else float("nan")
    design_effect = 1.0 + (k - 1.0) * icc if np.isfinite(icc) else float("nan")
    eff_n = n_trials / design_effect if design_effect and np.isfinite(design_effect) else float("nan")

    return VarianceComponents(n_dishes, n_trials, between, ms_within, icc, eff_n)


# ---------------------------------------------------------------------------
# Construct-level scorecard
# ---------------------------------------------------------------------------


@dataclass
class ConstructProfile:
    """Everything known about one construct at one stimulus intensity."""

    construct: str
    intensity: float | None
    condition_file: str
    n_dishes: int

    mean_auc: float
    sem_auc: float
    #: Coefficient of variation of dish mean AUC -- dish-to-dish consistency.
    dish_cv: float

    mean_latency: float
    mean_latency_frac: float
    mean_recovery: float
    mean_snr: float
    response_probability: float

    #: Median of the per-dish trial CV: consistency across repeats within a dish.
    median_trial_cv: float
    #: Median per-dish rundown: negative means response fades with repetition.
    median_rundown: float

    baseline_event_rate: float
    baseline_sd: float

    variance: VarianceComponents | None = None
    dishes: list[DishProfile] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _med(vals: list[float]) -> float:
    v = [x for x in vals if np.isfinite(x)]
    return float(np.median(v)) if v else float("nan")


def construct_profile(
    traces: list[Trace],
    construct: str,
    condition_file: str,
    intensity: float | None = None,
) -> ConstructProfile:
    """Profile one condition: all dishes of one construct at one intensity."""
    per_dish: list[DishProfile] = []
    all_responses: list[StimulusResponse] = []
    for tr in traces:
        rs = stimulus_responses(tr)
        all_responses.extend(rs)
        p = dish_profile(tr, rs)
        if p is not None:
            per_dish.append(p)

    aucs = [d.mean_auc for d in per_dish if np.isfinite(d.mean_auc)]
    mean_auc = float(np.mean(aucs)) if aucs else float("nan")
    sem_auc = float(stats.sem(aucs)) if len(aucs) > 1 else float("nan")
    dish_cv = (
        float(np.std(aucs, ddof=1) / mean_auc)
        if len(aucs) > 1 and np.isfinite(mean_auc) and mean_auc > MIN_AUC_FOR_RATIO
        else float("nan")
    )

    prof = ConstructProfile(
        construct=construct,
        intensity=intensity,
        condition_file=condition_file,
        n_dishes=len(per_dish),
        mean_auc=mean_auc,
        sem_auc=sem_auc,
        dish_cv=dish_cv,
        mean_latency=_med([d.mean_latency for d in per_dish]),
        mean_latency_frac=_med([d.mean_latency_frac for d in per_dish]),
        mean_recovery=_med([d.mean_recovery for d in per_dish]),
        mean_snr=_med([d.mean_snr for d in per_dish]),
        response_probability=_safe_mean([d.response_probability for d in per_dish]),
        median_trial_cv=_med([d.trial_cv for d in per_dish]),
        median_rundown=_med([d.rundown_per_stim for d in per_dish]),
        baseline_event_rate=_med([d.baseline_event_rate for d in per_dish]),
        baseline_sd=_med([d.baseline_sd for d in per_dish]),
        variance=variance_components(all_responses) if all_responses else None,
        dishes=per_dish,
    )
    if len(per_dish) < 3:
        prof.notes.append(f"only {len(per_dish)} dishes; summary statistics are fragile")
    return prof
