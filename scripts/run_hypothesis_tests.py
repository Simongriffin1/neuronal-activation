#!/usr/bin/env python3
"""Day 4 deliverable: formal tests, confounders and sensitivity analyses.

Usage:
    python scripts/run_hypothesis_tests.py <archive_root> [--out reports/]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from dataclasses import asdict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from sonochar.archive import load_file  # noqa: E402
from sonochar.characterize import dish_profile  # noqa: E402
from sonochar.detect import response_test  # noqa: E402
from sonochar.metrics import stimulus_responses  # noqa: E402
from sonochar.stats_models import (  # noqa: E402
    cluster_bootstrap_contrast,
    propagate_shared_controls,
    screen_confounder,
    trial_level_fit,
)

INTENSITIES = [3, 6, 9, 12, 15]
OE_SERIES = {
    "TRPC1": ("Fig7/C1", "ctr{}", "TRPC1_{}"),
    "TRPP2": ("Fig7/P2", "ctr{}", "k2_{}"),
    "TRPM4": ("Fig7/M4", "ctr{}", "m4_{}"),
}

#: Knock-down panels that share one control set (docs/data-inventory.md section 5).
SHARED_CONTROL_PANELS = {
    "TRPP1 KD": "Fig5/d_crispr_p1/p1.mat",
    "TRPP2 KD": "Fig5/e_crispr_p2/P2.mat",
    "TRPM4 KD": "Fig6/b_crispr_m4/m4.mat",
}
SHARED_CONTROL_FILE = "Fig5/e_crispr_p2/ctr.mat"


def _arm(root, rel):
    """Return (dish AUC means, {dish: per-trial AUCs}, dish profiles, time-locked P)."""
    traces = load_file(root, rel)
    means, trials, profiles, probs = [], {}, [], []
    for tr in traces:
        rs = stimulus_responses(tr)
        if not rs:
            continue
        p = dish_profile(tr, rs)
        if p is None:
            continue
        profiles.append(p)
        means.append(p.mean_auc)
        trials[tr.key] = [r.auc for r in rs]
        t = response_test(tr)
        if t is not None:
            probs.append(t.response_probability)
    return means, trials, profiles, probs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="reports")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    root = args.archive_root
    out: dict = {}

    # ---------------------------------------------------------------- H2
    print("### H2: does amplitude gain buy reliability?\n")
    print("Dish-level cluster bootstrap, 10,000 replicates, per construct x intensity.\n")
    print(f"{'construct':9s} {'I':>3s} {'amp log-ratio [95% CI]':>28s} "
          f"{'reliability diff [95% CI]':>29s}")
    print("-" * 76)
    h2_rows = []
    amp_eff, rel_eff = [], []
    for gene, (d, cs, ks) in OE_SERIES.items():
        for lvl in INTENSITIES:
            wt_m, wt_t, _, wt_p = _arm(root, f"{d}/{cs.format(lvl)}.mat")
            oe_m, oe_t, _, oe_p = _arm(root, f"{d}/{ks.format(lvl)}.mat")
            amp = cluster_bootstrap_contrast(oe_m, wt_m, f"{gene}@{lvl} amplitude",
                                             statistic="log_ratio")
            rel = cluster_bootstrap_contrast(oe_p, wt_p, f"{gene}@{lvl} reliability",
                                             statistic="difference")
            h2_rows.append({"gene": gene, "intensity": lvl,
                            "amplitude": asdict(amp), "reliability": asdict(rel)})
            if np.isfinite(amp.estimate):
                amp_eff.append(amp.estimate)
            if np.isfinite(rel.estimate):
                rel_eff.append(rel.estimate)
            print(f"{gene:9s} {lvl:3d} "
                  f"{amp.estimate:+8.3f} [{amp.ci_lo:+6.3f},{amp.ci_hi:+6.3f}]   "
                  f"{rel.estimate:+9.3f} [{rel.ci_lo:+6.3f},{rel.ci_hi:+6.3f}]")

    # Pooled test: is the mean reliability change different from zero, and is it
    # what the mean amplitude change would predict if the two were one property?
    amp_arr, rel_arr = np.asarray(amp_eff), np.asarray(rel_eff)
    pooled = {
        "n_pairs": int(amp_arr.size),
        "mean_log_amplitude_ratio": float(amp_arr.mean()),
        "mean_fold_amplitude": float(np.exp(amp_arr.mean())),
        "amplitude_t_p": float(stats.ttest_1samp(amp_arr, 0.0).pvalue),
        "mean_reliability_diff": float(rel_arr.mean()),
        "reliability_ci": [
            float(np.percentile(_boot_mean(rel_arr), 2.5)),
            float(np.percentile(_boot_mean(rel_arr), 97.5)),
        ],
        "reliability_t_p": float(stats.ttest_1samp(rel_arr, 0.0).pvalue),
        "n_amplitude_up_reliability_down": int(((amp_arr > 0) & (rel_arr < 0)).sum()),
    }
    rho, prho = stats.spearmanr(amp_arr, rel_arr)
    pooled["spearman_rho"] = float(rho)
    pooled["spearman_p"] = float(prho)
    out["h2"] = {"per_condition": h2_rows, "pooled": pooled}

    print(f"\n  pooled over {pooled['n_pairs']} construct x intensity pairs:")
    print(f"    amplitude: {pooled['mean_fold_amplitude']:.2f}x mean fold change "
          f"(log-ratio p = {pooled['amplitude_t_p']:.2g})")
    print(f"    reliability: {pooled['mean_reliability_diff']:+.3f} "
          f"[{pooled['reliability_ci'][0]:+.3f}, {pooled['reliability_ci'][1]:+.3f}] "
          f"(p = {pooled['reliability_t_p']:.2f})")
    print(f"    amplitude up while reliability down: "
          f"{pooled['n_amplitude_up_reliability_down']}/{pooled['n_pairs']}")
    print(f"    correlation of the two gains: rho = {rho:+.3f} (p = {prho:.2f})")

    # ------------------------------------------------- trial-level model
    print("\n\n### Trial-level vs dish-level precision\n")
    print("    A dish random intercept is not identifiable here, so the trial-level")
    print("    model is OLS with standard errors clustered by dish. With under 10")
    print("    clusters, p(t) is the honest figure and p(z) is anti-conservative.\n")
    print(f"{'construct':9s} {'I':>3s} {'dish':>6s} {'trl':>5s} {'ICCw':>6s} "
          f"{'dish p':>8s} {'p(z)':>8s} {'p(t)':>8s} {'SEratio':>8s}")
    print("-" * 70)
    tl_rows = []
    for gene, (d, cs, ks) in OE_SERIES.items():
        for lvl in INTENSITIES:
            _, wt_t, _, _ = _arm(root, f"{d}/{cs.format(lvl)}.mat")
            _, oe_t, _, _ = _arm(root, f"{d}/{ks.format(lvl)}.mat")
            f = trial_level_fit(oe_t, wt_t, label=f"{gene}@{lvl}")
            tl_rows.append(asdict(f))
            print(f"{gene:9s} {lvl:3d} {f.n_dishes_treat:2d}v{f.n_dishes_control:<3d} "
                  f"{f.n_trials:5d} {f.icc_within:6.3f} {f.dish_p:8.4f} "
                  f"{f.p_cluster_z:8.4f} {f.p_cluster_t:8.4f} {f.se_ratio:8.2f}")
    ratios = [r["se_ratio"] for r in tl_rows if np.isfinite(r["se_ratio"])]
    iccs = [r["icc_within"] for r in tl_rows if np.isfinite(r["icc_within"])]
    agree_z = sum(1 for r in tl_rows
                  if np.isfinite(r["dish_p"]) and (r["dish_p"] < 0.05) == (r["p_cluster_z"] < 0.05))
    agree_t = sum(1 for r in tl_rows
                  if np.isfinite(r["dish_p"]) and (r["dish_p"] < 0.05) == (r["p_cluster_t"] < 0.05))
    out["trial_level"] = {
        "per_condition": tl_rows,
        "median_se_ratio": float(np.median(ratios)) if ratios else None,
        "median_icc_within": float(np.median(iccs)) if iccs else None,
        "n_conditions_icc_below_0.05": int(sum(1 for i in iccs if i < 0.05)),
        "agreement_with_dish_level_z": agree_z,
        "agreement_with_dish_level_t": agree_t,
        "n_conditions": len(tl_rows),
    }
    print(f"\n  median within-condition ICC: {np.median(iccs):.3f} "
          f"({sum(1 for i in iccs if i < 0.05)}/{len(iccs)} conditions below 0.05)")
    print(f"  median SE ratio (trial / dish): {np.median(ratios):.2f}")
    print(f"  same conclusion as the dish-level test at alpha=0.05: "
          f"{agree_t}/{len(tl_rows)} using t(G-1), {agree_z}/{len(tl_rows)} using z")

    # --------------------------------------------- shared control ranking
    print("\n\n### Fig 5h channel ranking with the shared control propagated\n")
    ctrl_m, _, _, _ = _arm(root, SHARED_CONTROL_FILE)
    panels = {}
    for label, rel in SHARED_CONTROL_PANELS.items():
        m, _, _, _ = _arm(root, rel)
        panels[label] = m
    sc = propagate_shared_controls(panels, ctrl_m)
    out["shared_controls"] = {
        "control_file": SHARED_CONTROL_FILE,
        "n_control_dishes": sc.n_control_dishes,
        "n_replicates": sc.n_replicates,
        "effects": {k: list(v) for k, v in sc.effects.items()},
        "rank_probabilities": sc.rank_probabilities,
        "p_observed_order": sc.p_observed_order,
        "notes": sc.notes,
    }
    print(f"  shared control: {SHARED_CONTROL_FILE} ({sc.n_control_dishes} dishes)")
    print(f"  {'panel':11s} {'log-ratio vs control [95% CI]':>32s}   rank probabilities")
    for k, (e, lo, hi) in sorted(sc.effects.items(), key=lambda kv: kv[1][0]):
        rp = " ".join(f"{r}:{p:.2f}" for r, p in sorted(sc.rank_probabilities[k].items()))
        print(f"  {k:11s} {e:+10.3f} [{lo:+6.3f}, {hi:+6.3f}]        {rp}")
    print(f"\n  probability the observed rank order is reproduced: {sc.p_observed_order:.2f}")

    # ------------------------------------------------------- confounders
    print("\n\n### Confounder screen (all Fig 7 dishes)\n")
    prof_all = []
    for gene, (d, cs, ks) in OE_SERIES.items():
        for lvl in [0] + INTENSITIES:
            for stem in (cs, ks):
                _, _, profs, _ = _arm(root, f"{d}/{stem.format(lvl)}.mat")
                prof_all.extend(profs)
    checks = []
    for metric in ("mean_auc", "mean_latency", "mean_recovery"):
        for cov in ("baseline_sd", "baseline_event_rate", "baseline_drift"):
            c = screen_confounder([getattr(p, metric) for p in prof_all],
                                  [getattr(p, cov) for p in prof_all], metric, cov)
            checks.append(asdict(c))
            flag = " <-- associated" if np.isfinite(c.p) and c.p < 0.01 else ""
            print(f"  {metric:14s} vs {cov:20s} n={c.n:4d} "
                  f"rho={c.spearman_rho:+.3f} p={c.p:.2g}{flag}")
    out["confounders"] = checks

    with open(os.path.join(args.out, "hypothesis_tests.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"\nwrote {os.path.join(args.out, 'hypothesis_tests.json')}")
    return 0


def _boot_mean(arr, n_boot=10000, seed=0):
    rng = np.random.default_rng(seed)
    return np.array([rng.choice(arr, arr.size, replace=True).mean() for _ in range(n_boot)])


if __name__ == "__main__":
    raise SystemExit(main())
