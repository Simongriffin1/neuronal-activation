"""Dose-response fitting and activation-threshold estimation.

Fig 7 is the only part of the archive with a dose axis and matched controls at
every point, so it is the only place an activation threshold can be estimated.
Two threshold definitions are offered because they answer different questions:

``I50``
    The intensity giving half the fitted maximum response. A sensitivity
    parameter -- what most papers mean by "threshold" -- but it is a property of
    the whole fitted curve and is poorly determined when the series does not
    saturate. None of the Fig 7 series clearly saturates by 15 W/cm2, so I50 is
    reported with a bootstrap interval and should be read as a lower bound on
    sensitivity rather than a point value.

``I_detect``
    The lowest intensity at which the response is distinguishable from the
    matched control. Model-free, bounded by the intensities actually tested, and
    closer to what an experimenter needs: the stimulus you must deliver to get a
    usable response. Reported as an interval between tested points, never
    interpolated beyond them.

Dish identity is not recoverable across intensity files (see
docs/analysis-plan.md section 3), so curves are fitted to dish values pooled per
intensity and resampled by dish within intensity. No per-dish curve is fitted.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit


def hill(x, bottom, emax, i50, n):
    """Three-parameter Hill function with a floor, in intensity units."""
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(x > 0, x**n / (i50**n + x**n), 0.0)
    return bottom + emax * frac


@dataclass
class DoseResponseFit:
    label: str
    intensities: tuple[float, ...]
    means: tuple[float, ...]
    sems: tuple[float, ...]
    n: tuple[int, ...]

    bottom: float = float("nan")
    emax: float = float("nan")
    i50: float = float("nan")
    hill_n: float = float("nan")
    r2: float = float("nan")
    converged: bool = False
    #: Percentile bootstrap interval on I50, or (nan, nan) if unavailable.
    i50_ci: tuple[float, float] = (float("nan"), float("nan"))
    #: Fraction of bootstrap replicates whose I50 fell inside the tested range.
    i50_identifiable: float = float("nan")
    #: Monotonicity of the observed means: Spearman rho against intensity.
    spearman_rho: float = float("nan")
    spearman_p: float = float("nan")
    notes: list[str] = field(default_factory=list)


def fit_dose_response(
    intensities: list[float],
    groups: list[list[float]],
    label: str = "",
    n_boot: int = 2000,
    seed: int = 0,
) -> DoseResponseFit:
    """Fit a Hill curve to per-intensity dish values.

    ``groups[i]`` holds the dish-level values measured at ``intensities[i]``.
    """
    means = tuple(float(np.mean(g)) if g else float("nan") for g in groups)
    sems = tuple(float(stats.sem(g)) if len(g) > 1 else float("nan") for g in groups)
    ns = tuple(len(g) for g in groups)
    fit = DoseResponseFit(label, tuple(float(i) for i in intensities), means, sems, ns)

    # Monotonicity first: a Hill fit to a non-monotone series is meaningless, and
    # saying so is more useful than reporting its parameters.
    xs = np.concatenate([[i] * len(g) for i, g in zip(intensities, groups) if g])
    ys = np.concatenate([g for g in groups if g])
    if xs.size >= 4:
        rho, p = stats.spearmanr(xs, ys)
        fit.spearman_rho, fit.spearman_p = float(rho), float(p)
        if rho < 0.3:
            fit.notes.append("series is not monotone in intensity; Hill parameters unreliable")

    lo, hi = float(min(intensities)), float(max(intensities))
    span = float(np.nanmax(means) - np.nanmin(means)) if np.isfinite(means).any() else 0.0
    if xs.size < 6 or span <= 0:
        fit.notes.append("too few points or no response range to fit")
        return fit

    def _fit(x, y):
        p0 = [float(np.min(y)), span, 0.5 * (lo + hi) or 1.0, 2.0]
        bounds = ([np.min(y) - span, 1e-6, 1e-3, 0.2],
                  [np.max(y), 10 * span + 1e-6, 10 * hi, 12.0])
        params, _ = curve_fit(hill, x, y, p0=p0, bounds=bounds, maxfev=40000)
        return params

    try:
        params = _fit(xs, ys)
    except Exception:
        fit.notes.append("Hill fit did not converge")
        return fit

    fit.bottom, fit.emax, fit.i50, fit.hill_n = (float(v) for v in params)
    resid = ys - hill(xs, *params)
    ss_tot = float(((ys - ys.mean()) ** 2).sum())
    fit.r2 = 1.0 - float((resid**2).sum()) / ss_tot if ss_tot > 0 else float("nan")
    fit.converged = True

    # Bootstrap I50 by resampling dishes within each intensity, which respects
    # the only grouping the deposit actually records.
    rng = np.random.default_rng(seed)
    boots: list[float] = []
    for _ in range(n_boot):
        bx, by = [], []
        for i, g in zip(intensities, groups):
            if not g:
                continue
            draw = rng.choice(np.asarray(g), size=len(g), replace=True)
            bx.extend([i] * len(g))
            by.extend(draw.tolist())
        try:
            bp = _fit(np.asarray(bx), np.asarray(by))
            boots.append(float(bp[2]))
        except Exception:
            continue
    if len(boots) >= 100:
        arr = np.asarray(boots)
        fit.i50_ci = (float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5)))
        fit.i50_identifiable = float(np.mean((arr >= lo) & (arr <= hi)))
        if fit.i50_identifiable < 0.8:
            fit.notes.append(
                "I50 falls outside the tested intensity range in "
                f"{100 * (1 - fit.i50_identifiable):.0f}% of bootstrap replicates; "
                "treat it as a lower bound on sensitivity, not a point estimate"
            )
    else:
        fit.notes.append("bootstrap did not converge often enough for an interval")
    return fit


@dataclass(frozen=True)
class DetectionThreshold:
    """Lowest tested intensity at which construct and control separate."""

    label: str
    #: Highest intensity with no detectable separation, or None if the lowest tested separates.
    below: float | None
    #: Lowest intensity with detectable separation, or None if none does.
    at_or_above: float | None
    #: Per-intensity one-sided p-values, construct > control.
    p_by_intensity: dict[float, float]
    alpha: float

    def describe(self) -> str:
        if self.at_or_above is None:
            return f"no separation from control at any intensity up to the maximum tested"
        if self.below is None:
            return f"<= {self.at_or_above:g} W/cm2 (lowest tested intensity already separates)"
        return f"between {self.below:g} and {self.at_or_above:g} W/cm2"


def detection_threshold(
    intensities: list[float],
    construct: list[list[float]],
    control: list[list[float]],
    label: str = "",
    alpha: float = 0.05,
) -> DetectionThreshold:
    """Find the lowest intensity where the construct separates from its control.

    Uses a one-sided Welch t-test per intensity. No multiplicity correction is
    applied here -- the quantity of interest is the first crossing, and the
    report states how many intensities were examined so the reader can discount
    accordingly.
    """
    pvals: dict[float, float] = {}
    for i, (c, w) in zip(intensities, zip(construct, control)):
        if len(c) < 2 or len(w) < 2:
            pvals[float(i)] = float("nan")
            continue
        r = stats.ttest_ind(c, w, equal_var=False, alternative="greater")
        pvals[float(i)] = float(r.pvalue)

    ordered = sorted(pvals)
    first = None
    for i in ordered:
        p = pvals[i]
        if np.isfinite(p) and p < alpha:
            first = i
            break
    below = None
    if first is not None:
        lower = [i for i in ordered if i < first]
        below = lower[-1] if lower else None
    return DetectionThreshold(label, below, first, pvals, alpha)
