"""Inference that respects the structure the deposit actually has.

Three tools, each answering a question the Day 3 results raised.

:func:`cluster_bootstrap_contrast`
    Effect sizes and intervals that resample **dishes**, not stimulus repeats.
    With ICC = 0.088 (docs/characterization.md section 2) most of the variance is
    within dish, so resampling trials would give intervals far too narrow. The
    dish is the independent unit even though it is not where the variance lives.

:func:`trial_level_fit`
    A variance-components estimate of a condition contrast that uses all 5-10
    repeats per dish instead of collapsing them, and reports the gain in
    precision over the dish-level estimate. This is the concrete consequence of
    a low ICC: the trial layer carries information the published summary throws
    away.

:func:`propagate_shared_controls`
    Day 1 section 5 found that one set of 7 control dishes serves the TRPP1,
    TRPP2 and TRPM4 comparisons identically. Panel-by-panel p-values treat those
    as independent tests. This resamples the *shared control set* once per
    replicate, so the correlated control error propagates into any quantity
    built across panels -- in particular Fig 5h's ranking of channel contributions.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats


# ---------------------------------------------------------------------------
# Cluster bootstrap over dishes
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Contrast:
    """A construct-vs-control contrast with a dish-level bootstrap interval."""

    label: str
    n_treat: int
    n_control: int
    estimate: float
    ci_lo: float
    ci_hi: float
    #: Two-sided bootstrap p: how often a replicate crosses zero, doubled.
    p_boot: float
    #: Share of replicates with the same sign as the point estimate.
    sign_stability: float
    statistic: str
    n_replicates: int


def _difference(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.mean(a) - np.mean(b))


def _log_ratio(a: np.ndarray, b: np.ndarray) -> float:
    ma, mb = float(np.mean(a)), float(np.mean(b))
    if ma <= 0 or mb <= 0:
        return float("nan")
    return float(np.log(ma / mb))


STATISTICS = {"difference": _difference, "log_ratio": _log_ratio}


def cluster_bootstrap_contrast(
    treat: list[float],
    control: list[float],
    label: str = "",
    statistic: str = "difference",
    n_boot: int = 10000,
    seed: int = 0,
) -> Contrast:
    """Bootstrap a treatment-control contrast by resampling dishes with replacement.

    Each element of ``treat`` / ``control`` is one dish's value. Resampling is at
    that level, which is the only level the deposit establishes as independent.
    """
    fn = STATISTICS[statistic]
    a, b = np.asarray(treat, dtype=float), np.asarray(control, dtype=float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if a.size < 2 or b.size < 2:
        return Contrast(label, a.size, b.size, float("nan"), float("nan"),
                        float("nan"), float("nan"), float("nan"), statistic, 0)

    point = fn(a, b)
    rng = np.random.default_rng(seed)
    reps = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        reps[i] = fn(rng.choice(a, a.size, replace=True), rng.choice(b, b.size, replace=True))
    reps = reps[np.isfinite(reps)]
    if reps.size < 100:
        return Contrast(label, a.size, b.size, point, float("nan"), float("nan"),
                        float("nan"), float("nan"), statistic, int(reps.size))

    lo, hi = (float(np.percentile(reps, 2.5)), float(np.percentile(reps, 97.5)))
    # Two-sided bootstrap p from the proportion on the far side of zero.
    frac = float(np.mean(reps <= 0.0)) if point > 0 else float(np.mean(reps >= 0.0))
    p_boot = min(1.0, 2.0 * max(frac, 1.0 / (reps.size + 1)))
    sign = float(np.mean(np.sign(reps) == np.sign(point)))

    return Contrast(label, int(a.size), int(b.size), point, lo, hi, p_boot, sign,
                    statistic, int(reps.size))


# ---------------------------------------------------------------------------
# Trial-level estimate vs dish-level estimate
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TrialLevelFit:
    """A contrast estimated from every repeat, against the dish-collapsed one.

    ``p_cluster_t`` is the one to read. Cluster-robust standard errors are
    asymptotic in the number of *clusters*, and these comparisons have 7-10
    dishes. With that few clusters the normal reference is anti-conservative, so
    a t(G-1) reference is reported alongside and is the honest figure.
    """

    label: str
    n_dishes: int
    n_dishes_treat: int
    n_dishes_control: int
    n_trials: int

    #: Dish-collapsed two-sample estimate -- what the paper computes.
    dish_estimate: float
    dish_se: float
    dish_p: float

    #: Trial-level OLS with standard errors clustered by dish.
    trial_estimate: float
    trial_se: float
    #: p against a normal reference (anti-conservative with few clusters).
    p_cluster_z: float
    #: p against t(G-1) -- the defensible one.
    p_cluster_t: float

    #: trial_se / dish_se. Below 1 means the trial layer tightened the interval.
    se_ratio: float
    #: Between-dish variance share *within this condition*.
    icc_within: float
    notes: list[str] = field(default_factory=list)


def _arm_components(groups: list[np.ndarray]) -> tuple[float, float, float, int] | None:
    """(MS between, MS within, repeats per dish, n dishes) for dishes of ONE arm."""
    usable = [g for g in groups if g.size > 1]
    if len(usable) < 2:
        return None
    n_d, n_t = len(usable), sum(g.size for g in usable)
    k = n_t / n_d
    grand = float(np.mean(np.concatenate(usable)))
    ms_b = float(sum(g.size * (g.mean() - grand) ** 2 for g in usable) / (n_d - 1))
    df_w = n_t - n_d
    if df_w <= 0:
        return None
    ms_w = float(sum(((g - g.mean()) ** 2).sum() for g in usable) / df_w)
    return ms_b, ms_w, k, n_d


def within_condition_icc(*arms: list[np.ndarray]) -> float:
    """Between-dish share of variance, computed WITHIN arm and pooled across arms.

    Each argument is one arm's list of per-dish trial arrays. Arms are kept
    separate on purpose: pooling dishes across arms would put the treatment
    effect itself into the between-dish term, which is the same error as pooling
    conditions. Passing a single arm gives that arm's ICC.
    """
    comps = [c for c in (_arm_components(a) for a in arms if a) if c is not None]
    if not comps:
        return float("nan")
    # Pool the mean squares by their degrees of freedom, then solve once.
    between_terms, within_terms, weights = [], [], []
    for ms_b, ms_w, k, n_d in comps:
        between_terms.append(max((ms_b - ms_w) / k, 0.0))
        within_terms.append(ms_w)
        weights.append(n_d - 1)
    w = np.asarray(weights, dtype=float)
    between = float(np.average(between_terms, weights=w))
    within = float(np.average(within_terms, weights=w))
    total = between + within
    return float(between / total) if total > 0 else float("nan")


def trial_level_fit(
    treat_trials: dict[str, list[float]],
    control_trials: dict[str, list[float]],
    label: str = "",
) -> TrialLevelFit:
    """Compare a dish-collapsed contrast with a trial-level, dish-clustered one.

    ``treat_trials`` maps dish key -> that dish's per-stimulus values.

    A mixed model with a dish random intercept is the textbook choice here and
    **cannot be fitted on these data**: the random-effects covariance is singular
    in every Fig 7 condition because the between-dish variance is estimated at
    zero. Cluster-robust OLS is the right fallback -- it uses every repeat, makes
    no assumption that dish effects are drawn from a distribution, and only
    requires that dishes be independent of one another.
    """
    tg = {k: np.asarray([v for v in vals if np.isfinite(v)], float)
          for k, vals in treat_trials.items()}
    cg = {k: np.asarray([v for v in vals if np.isfinite(v)], float)
          for k, vals in control_trials.items()}
    tg = {k: v for k, v in tg.items() if v.size}
    cg = {k: v for k, v in cg.items() if v.size}
    notes: list[str] = []

    t_means = np.array([g.mean() for g in tg.values()])
    c_means = np.array([g.mean() for g in cg.values()])
    nan = float("nan")
    if t_means.size < 2 or c_means.size < 2:
        return TrialLevelFit(label, 0, t_means.size, c_means.size, 0, nan, nan, nan,
                             nan, nan, nan, nan, nan, nan, ["too few dishes"])

    dish_est = float(t_means.mean() - c_means.mean())
    dish_se = float(np.sqrt(t_means.var(ddof=1) / t_means.size
                            + c_means.var(ddof=1) / c_means.size))
    dish_p = float(stats.ttest_ind(t_means, c_means, equal_var=True).pvalue)

    # Trial-level OLS: auc ~ treated, with a cluster-robust covariance by dish.
    y, x, cluster = [], [], []
    for cid, (k, g) in enumerate(list(tg.items()) + list(cg.items())):
        treated = 1.0 if k in tg else 0.0
        y.extend(g.tolist())
        x.extend([treated] * g.size)
        cluster.extend([cid] * g.size)
    y = np.asarray(y)
    X = np.column_stack([np.ones(y.size), np.asarray(x)])
    cluster = np.asarray(cluster)

    xtx_inv = np.linalg.pinv(X.T @ X)
    beta = xtx_inv @ X.T @ y
    resid = y - X @ beta
    meat = np.zeros((2, 2))
    for c in np.unique(cluster):
        m = cluster == c
        u = X[m].T @ resid[m]
        meat += np.outer(u, u)
    G = int(np.unique(cluster).size)
    n, p_ = y.size, 2
    # Standard finite-sample correction for cluster-robust covariance.
    adj = (G / (G - 1.0)) * ((n - 1.0) / (n - p_))
    cov = adj * (xtx_inv @ meat @ xtx_inv)
    trial_est = float(beta[1])
    trial_se = float(np.sqrt(cov[1, 1]))
    tstat = trial_est / trial_se if trial_se > 0 else nan
    p_z = float(2 * stats.norm.sf(abs(tstat))) if np.isfinite(tstat) else nan
    p_t = float(2 * stats.t.sf(abs(tstat), df=G - 1)) if np.isfinite(tstat) else nan

    icc = within_condition_icc(list(tg.values()), list(cg.values()))
    if np.isfinite(icc) and icc < 0.05:
        notes.append(
            "between-dish variance within this condition is ~zero: dishes are "
            "statistically indistinguishable and a dish random intercept is not "
            "identifiable"
        )
    if G < 30:
        notes.append(f"only {G} clusters; read p_cluster_t, not p_cluster_z")

    return TrialLevelFit(
        label=label, n_dishes=G, n_dishes_treat=int(t_means.size),
        n_dishes_control=int(c_means.size), n_trials=int(y.size),
        dish_estimate=dish_est, dish_se=dish_se, dish_p=dish_p,
        trial_estimate=trial_est, trial_se=trial_se,
        p_cluster_z=p_z, p_cluster_t=p_t,
        se_ratio=float(trial_se / dish_se) if dish_se else nan,
        icc_within=icc, notes=notes,
    )


# ---------------------------------------------------------------------------
# Shared controls across panels
# ---------------------------------------------------------------------------


@dataclass
class SharedControlResult:
    """Per-panel effects recomputed with the shared control resampled once."""

    control_label: str
    n_control_dishes: int
    n_replicates: int
    #: panel -> (point estimate, ci_lo, ci_hi) for the normalised effect.
    effects: dict[str, tuple[float, float, float]] = field(default_factory=dict)
    #: panel -> probability that panel holds each rank, 1 = largest effect.
    rank_probabilities: dict[str, dict[int, float]] = field(default_factory=dict)
    #: Probability the observed rank order is reproduced exactly.
    p_observed_order: float = float("nan")
    notes: list[str] = field(default_factory=list)


def propagate_shared_controls(
    panels: dict[str, list[float]],
    shared_control: list[float],
    n_boot: int = 10000,
    seed: int = 0,
    statistic: str = "log_ratio",
) -> SharedControlResult:
    """Rank panel effects with the shared control's error propagated once.

    Each replicate resamples ``shared_control`` **once** and reuses it for every
    panel, which is what the data structure implies: those dishes are literally
    the same recordings in every panel. Resampling the control independently per
    panel -- the implicit assumption of panel-by-panel t-tests -- understates how
    much the panels move together.
    """
    fn = STATISTICS[statistic]
    ctrl = np.asarray([v for v in shared_control if np.isfinite(v)], float)
    arms = {k: np.asarray([v for v in vals if np.isfinite(v)], float) for k, vals in panels.items()}
    arms = {k: v for k, v in arms.items() if v.size >= 2}
    res = SharedControlResult(control_label="shared", n_control_dishes=int(ctrl.size),
                              n_replicates=0)
    if ctrl.size < 2 or len(arms) < 2:
        res.notes.append("not enough data to propagate")
        return res

    point = {k: fn(v, ctrl) for k, v in arms.items()}
    rng = np.random.default_rng(seed)
    reps: dict[str, list[float]] = {k: [] for k in arms}
    orders: list[tuple[str, ...]] = []

    for _ in range(n_boot):
        c = rng.choice(ctrl, ctrl.size, replace=True)      # resampled ONCE
        vals = {}
        for k, v in arms.items():
            vals[k] = fn(rng.choice(v, v.size, replace=True), c)
        if any(not np.isfinite(x) for x in vals.values()):
            continue
        for k, x in vals.items():
            reps[k].append(x)
        # Rank 1 = largest magnitude effect.
        orders.append(tuple(sorted(vals, key=lambda kk: -abs(vals[kk]))))

    res.n_replicates = len(orders)
    if res.n_replicates < 100:
        res.notes.append("bootstrap produced too few usable replicates")
        return res

    for k in arms:
        arr = np.asarray(reps[k])
        res.effects[k] = (float(point[k]), float(np.percentile(arr, 2.5)),
                          float(np.percentile(arr, 97.5)))

    n_panels = len(arms)
    for k in arms:
        counts = {r: 0 for r in range(1, n_panels + 1)}
        for order in orders:
            counts[order.index(k) + 1] += 1
        res.rank_probabilities[k] = {r: c / res.n_replicates for r, c in counts.items()}

    observed = tuple(sorted(point, key=lambda kk: -abs(point[kk])))
    res.p_observed_order = float(sum(o == observed for o in orders) / res.n_replicates)
    return res


# ---------------------------------------------------------------------------
# Confounder screening
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ConfounderCheck:
    """Association between a response metric and a nuisance variable."""

    metric: str
    covariate: str
    n: int
    spearman_rho: float
    p: float
    #: Partial correlation of metric with condition, controlling for covariate.
    note: str = ""


def screen_confounder(
    metric_values: list[float], covariate_values: list[float], metric: str, covariate: str
) -> ConfounderCheck:
    """Is a response metric associated with a recording nuisance variable?"""
    a = np.asarray(metric_values, float)
    b = np.asarray(covariate_values, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 8:
        return ConfounderCheck(metric, covariate, int(m.sum()), float("nan"),
                               float("nan"), "too few paired observations")
    rho, p = stats.spearmanr(a[m], b[m])
    return ConfounderCheck(metric, covariate, int(m.sum()), float(rho), float(p))
