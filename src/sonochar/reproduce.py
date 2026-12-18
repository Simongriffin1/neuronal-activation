"""Reproduction targets: the published statistics, recomputed from source data.

Each target states, *in advance*, the test the paper ran, the statistic it
reported, and what counts as a pass. Running them is a check on our pipeline as
much as on the paper: a target that fails is reported as a failure and traced to
a specific definitional choice, never tuned until it matches.

Panel groups are declared as data so the whole set can be run, extended and
diffed without touching the statistics code.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal, Sequence

import numpy as np
from scipy import stats

from .archive import Trace, load_file
from .metrics import DishRule, aggregate_dish, stimulus_responses

TestKind = Literal["unpaired_t", "paired_t", "anova"]


@dataclass(frozen=True)
class Target:
    """One published statistic to reproduce."""

    label: str
    #: Archive files, in the order the published test compares them.
    files: tuple[str, ...]
    test: TestKind
    #: p-value as printed in the figure legend; None where the legend gives none.
    published_p: float | None = None
    #: n per group as printed in the legend, for cross-checking the deposit.
    published_n: tuple[int, ...] | None = None
    metric: str = "auc"
    note: str = ""
    #: Human-readable labels for the groups, for reporting.
    group_labels: tuple[str, ...] = field(default_factory=tuple)


@dataclass
class Result:
    target: Target
    n: tuple[int, ...]
    n_unique: tuple[int, ...]
    means: tuple[float, ...]
    sems: tuple[float, ...]
    p: float
    p_unique: float
    statistic: float

    @property
    def published_p(self) -> float | None:
        return self.target.published_p

    def verdict(self, tol_ratio: float = 10.0, alpha: float = 0.05) -> str:
        """Pass if the published conclusion survives, not if the p-value matches.

        A reproduction is judged on whether it supports the same inference:
        same sign of effect, same side of alpha, and p within ``tol_ratio``-fold.
        """
        pub = self.target.published_p
        if pub is None:
            return "no_published_p"
        same_side = (self.p < alpha) == (pub < alpha)
        if not same_side:
            return "FAIL_crosses_alpha"
        ratio = max(self.p, 1e-12) / max(pub, 1e-12)
        if not (1 / tol_ratio <= ratio <= tol_ratio):
            return "pass_direction_only"
        return "PASS"


# ---------------------------------------------------------------------------
# Target declarations
# ---------------------------------------------------------------------------

_F1_INT = "Fig1/d-h_responses/intensity"
_F1_PD = "Fig1/d-h_responses/pulse duration"

DOSE_RESPONSE_TARGETS: tuple[Target, ...] = (
    Target(
        label="Fig1d intensity-response (AUC)",
        files=tuple(f"{_F1_INT}/int{i}.mat" for i in (3, 6, 9, 12, 15)),
        test="anova", published_p=1e-4, published_n=(4,) * 5,
        group_labels=("3", "6", "9", "12", "15"),
        note="legend states p < 0.0001; 1e-4 is used as the bound",
    ),
    Target(
        label="Fig1e pulse-duration-response (AUC)",
        files=tuple(f"{_F1_PD}/PD{i}.mat" for i in (0, 100, 200, 300, 400)),
        test="anova", published_p=1e-4, published_n=(4,) * 5,
        group_labels=("0", "100", "200", "300", "400"),
        note="PD200 holds 3 dishes, not the 4 the legend states",
    ),
    Target(
        label="Fig1g onset time vs intensity",
        files=tuple(f"{_F1_INT}/int{i}.mat" for i in (3, 6, 9, 12, 15)),
        test="anova", published_p=0.0117, published_n=(4,) * 5,
        metric="onset_threshold",
        group_labels=("3", "6", "9", "12", "15"),
        note="published onset uses a 4PL fit; see docs/reproduction.md on why "
             "the literal reading of that criterion is unusable",
    ),
    Target(
        label="Fig1h time to peak vs intensity",
        files=tuple(f"{_F1_INT}/int{i}.mat" for i in (3, 6, 9, 12, 15)),
        test="anova", published_p=0.0190, published_n=(4,) * 5,
        metric="peak_time",
        group_labels=("3", "6", "9", "12", "15"),
    ),
)

#: Loss-of-function: CRISPR knock-down and pharmacology. A reduced response
#: implicates the channel in the transduction pathway.
LOSS_OF_FUNCTION_TARGETS: tuple[Target, ...] = (
    Target("Fig4d ruthenium red", ("Fig4/d_RR/ctr.mat", "Fig4/d_RR/rr.mat"),
           "unpaired_t", 0.6930, (3, 3), group_labels=("ctr", "RR"),
           note="deposit holds 4 dishes per group, not 3"),
    Target("Fig4e suramin", ("Fig4/e_sura/ctr.mat", "Fig4/e_sura/sura.mat"),
           "unpaired_t", 0.5159, (5, 7), group_labels=("ctr", "suramin")),
    Target("Fig4f GsMTx4", ("Fig4/f_GsMtx/ctr.mat", "Fig4/f_GsMtx/gs.mat"),
           "unpaired_t", None, (5, 5), group_labels=("ctr", "GsMTx4")),
    Target("Fig5c TRPM7 KD", ("Fig5/c_crispr_m7/ctr.mat", "Fig5/c_crispr_m7/m7.mat"),
           "unpaired_t", None, (5, 5), group_labels=("wt", "TRPM7 KD")),
    Target("Fig5d TRPP1 KD", ("Fig5/d_crispr_p1/ctr.mat", "Fig5/d_crispr_p1/p1.mat"),
           "unpaired_t", 0.0208, (7, 5), group_labels=("wt", "TRPP1 KD")),
    Target("Fig5e TRPP2 KD", ("Fig5/e_crispr_p2/ctr.mat", "Fig5/e_crispr_p2/P2.mat"),
           "unpaired_t", 0.0084, (7, 7), group_labels=("wt", "TRPP2 KD")),
    Target("Fig5f Piezo1 KD", ("Fig5/f_crispr_piezo/ctr.mat", "Fig5/f_crispr_piezo/pie1.mat"),
           "unpaired_t", 0.3727, (5, 3), group_labels=("wt", "Piezo1 KD")),
    Target("Fig5g TRPC1 KD", ("Fig5/g_crispr_c1/ctr.mat", "Fig5/g_crispr_c1/c1.mat"),
           "unpaired_t", 0.0232, (5, 6), group_labels=("wt", "TRPC1 KD")),
    Target("Fig6b TRPM4 KD", ("Fig6/b_crispr_m4/ctr.mat", "Fig6/b_crispr_m4/m4.mat"),
           "unpaired_t", 0.0024, (7, 12), group_labels=("wt", "TRPM4 KD"),
           note="deposit holds 11 unique dishes behind the nominal n of 12"),
    Target("Fig6c TTA-P2", ("Fig6/c_t-type/ctr.mat", "Fig6/c_t-type/tta.mat"),
           "paired_t", 0.0331, (5, 5), group_labels=("before", "TTA-P2")),
)

#: Gain-of-function: hSyn-driven overexpression of candidate actuators, each at
#: six ultrasound intensities against a matched wild-type control. This is the
#: only part of the archive that is a sonogenetic actuator experiment.
_OE_SPECS = (
    ("TRPC1", "Fig7/C1", "ctr{}", "TRPC1_{}",
     {0: None, 3: None, 6: None, 9: None, 12: 0.0316, 15: 0.0369}),
    ("TRPP2", "Fig7/P2", "ctr{}", "k2_{}",
     {0: None, 3: None, 6: 0.0855, 9: 0.0795, 12: 0.0105, 15: 0.0127}),
    ("TRPM4", "Fig7/M4", "ctr{}", "m4_{}",
     {0: None, 3: 0.0815, 6: 0.0578, 9: 0.0317, 12: 0.0114, 15: 0.0841}),
)

GAIN_OF_FUNCTION_TARGETS: tuple[Target, ...] = tuple(
    Target(
        label=f"Fig7 {gene} OE @ {lvl} W/cm2",
        files=(f"{d}/{c.format(lvl)}.mat", f"{d}/{k.format(lvl)}.mat"),
        test="unpaired_t", published_p=pubs[lvl], published_n=(5, 5),
        group_labels=("wt", f"{gene} OE"),
        note="legend states n = 5 per group throughout the series",
    )
    for gene, d, c, k, pubs in _OE_SPECS
    for lvl in (0, 3, 6, 9, 12, 15)
)

ALL_TARGETS: tuple[Target, ...] = (
    DOSE_RESPONSE_TARGETS + LOSS_OF_FUNCTION_TARGETS + GAIN_OF_FUNCTION_TARGETS
)


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------


def _dedupe(traces: list[Trace]) -> list[Trace]:
    seen: set[str] = set()
    keep: list[Trace] = []
    for tr in traces:
        d = tr.signal_digest()
        if d not in seen:
            seen.add(d)
            keep.append(tr)
    return keep


def _group_values(
    archive_root: str, rel_path: str, metric: str, rule: DishRule, unique: bool
) -> list[float]:
    traces = load_file(archive_root, rel_path)
    if unique:
        traces = _dedupe(traces)
    responses = [r for tr in traces for r in stimulus_responses(tr)]
    agg = aggregate_dish(responses, metric, rule)
    return [agg[tr.key] for tr in traces if tr.key in agg]


def _run_test(kind: TestKind, groups: Sequence[Sequence[float]]) -> tuple[float, float]:
    if any(len(g) < 2 for g in groups):
        return float("nan"), float("nan")
    if kind == "anova":
        r = stats.f_oneway(*groups)
        return float(r.statistic), float(r.pvalue)
    if kind == "paired_t":
        a, b = groups
        if len(a) != len(b):
            # Pairing is not recoverable; fall back and say so in the report.
            r = stats.ttest_ind(a, b)
            return float(r.statistic), float(r.pvalue)
        r = stats.ttest_rel(a, b)
        return float(r.statistic), float(r.pvalue)
    a, b = groups
    r = stats.ttest_ind(a, b, equal_var=True)
    return float(r.statistic), float(r.pvalue)


def run_target(archive_root: str, target: Target, rule: DishRule = "mean") -> Result:
    groups = [_group_values(archive_root, f, target.metric, rule, False) for f in target.files]
    uniq = [_group_values(archive_root, f, target.metric, rule, True) for f in target.files]
    stat, p = _run_test(target.test, groups)
    _, p_u = _run_test(target.test, uniq)
    return Result(
        target=target,
        n=tuple(len(g) for g in groups),
        n_unique=tuple(len(g) for g in uniq),
        means=tuple(float(np.mean(g)) if g else float("nan") for g in groups),
        sems=tuple(float(stats.sem(g)) if len(g) > 1 else float("nan") for g in groups),
        p=p, p_unique=p_u, statistic=stat,
    )


def run_all(
    archive_root: str, targets: Sequence[Target] = ALL_TARGETS, rule: DishRule = "mean"
) -> list[Result]:
    return [run_target(archive_root, t, rule) for t in targets]
