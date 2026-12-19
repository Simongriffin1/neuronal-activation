#!/usr/bin/env python3
"""Day 6: how large does the prospective experiment have to be?

Powered from the measured variance of this archive rather than a guess, because
the two headline metrics have *different* variance structures and an experiment
sized for one is mis-sized for the other:

``amplitude`` (mean AUC per dish)
    Within a condition the dish random intercept is estimated at zero
    (docs/hypothesis-tests.md section 3), so trials within a dish are nearly
    independent and the dish-level CV is modest.

``reliability`` (fraction of stimuli producing a time-locked response)
    Dishes differ a great deal. Subtracting the binomial sampling variance that
    5 trials must produce leaves a between-dish SD of ~0.25, which no number of
    extra stimuli per dish can average away.

Reads the exported bundle (app/analysis.json), so run scripts/export_app_data.py
first. Writes reports/power.json.

Usage:
    python scripts/run_power.py [--bundle app/analysis.json] [--out reports/]
"""

from __future__ import annotations

import argparse
import json
import os

import numpy as np
from scipy import stats

ALPHA = 0.05
REPS = 6000
TARGET = 0.80


def between_dish_reliability_sd(bundle: dict, intensities=(9, 12, 15)) -> dict:
    """Between-dish SD of response probability, with binomial noise removed."""
    obs, binom, k = [], [], 0
    for c in bundle["conditions"]:
        if c["intensity"] not in intensities or not c["panel"].endswith("OE"):
            continue
        v = [bundle["dishes"][i]["timelocked"]["response_probability"]
             for i in c["dish_ids"] if bundle["dishes"][i].get("timelocked")]
        n_trials = max(len(bundle["dishes"][i]["stimuli"]) for i in c["dish_ids"])
        if len(v) < 3 or not n_trials:
            continue
        v = np.asarray(v, float)
        obs.append(float(v.var(ddof=1)))
        binom.append(float(np.mean(v * (1 - v)) / n_trials))
        k += 1
    excess = max(float(np.mean(obs)) - float(np.mean(binom)), 0.0)
    return {
        "n_conditions": k,
        "observed_variance": round(float(np.mean(obs)), 4),
        "binomial_variance": round(float(np.mean(binom)), 4),
        "between_dish_sd": round(float(np.sqrt(excess)), 3),
    }


def dish_cv_of_auc(bundle: dict, intensities=(9, 12, 15)) -> float:
    cvs = []
    for c in bundle["conditions"]:
        if c["intensity"] not in intensities or c["arm"] != "treated":
            continue
        v = [bundle["dishes"][i]["summary"]["mean_auc"] for i in c["dish_ids"]
             if bundle["dishes"][i]["summary"]["mean_auc"] is not None]
        if len(v) > 2 and np.mean(v) > 5:
            cvs.append(float(np.std(v, ddof=1) / np.mean(v)))
    return round(float(np.median(cvs)), 3)


def power_reliability(n, n_trials, delta, sd_dish, base=0.5, rng=None, reps=REPS):
    rng = rng or np.random.default_rng(0)
    hits = 0
    for _ in range(reps):
        a = np.clip(rng.normal(base + delta, sd_dish, n), 0.01, 0.99)
        b = np.clip(rng.normal(base, sd_dish, n), 0.01, 0.99)
        ha = rng.binomial(n_trials, a) / n_trials
        hb = rng.binomial(n_trials, b) / n_trials
        if ha.std() + hb.std() <= 0:
            continue
        if stats.ttest_ind(ha, hb, equal_var=False).pvalue < ALPHA:
            hits += 1
    return hits / reps


def power_amplitude(n, fold, cv, rng=None, reps=REPS):
    rng = rng or np.random.default_rng(0)
    s = np.sqrt(np.log(1 + cv ** 2))
    hits = 0
    for _ in range(reps):
        a = rng.lognormal(np.log(fold), s, n)
        b = rng.lognormal(0.0, s, n)
        if stats.ttest_ind(np.log(a), np.log(b), equal_var=False).pvalue < ALPHA:
            hits += 1
    return hits / reps


def first_n_reaching(fn, target=TARGET, ns=range(4, 201, 2)):
    for n in ns:
        if fn(n) >= target:
            return int(n)
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=os.path.join("app", "analysis.json"))
    ap.add_argument("--out", default="reports")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    with open(args.bundle) as fh:
        bundle = json.load(fh)
    rng = np.random.default_rng(1)

    rel = between_dish_reliability_sd(bundle)
    cv = dish_cv_of_auc(bundle)
    sd = rel["between_dish_sd"]
    print(f"between-dish SD of reliability : {sd}  "
          f"(observed var {rel['observed_variance']} - binomial {rel['binomial_variance']}, "
          f"{rel['n_conditions']} conditions)")
    print(f"dish-level CV of mean AUC      : {cv}\n")

    out = {"inputs": {"reliability": rel, "auc_dish_cv": cv, "alpha": ALPHA,
                      "replicates": REPS},
           "reliability_grid": [], "amplitude_grid": [], "n_for_80_percent": {}}

    print("Power, reliability difference (dish-level Welch t-test)")
    header = [8, 12, 16, 24, 32, 48]
    print("  delta  trials  " + "  ".join(f"n={n:<3d}" for n in header))
    for delta in (0.10, 0.15, 0.20):
        for nt in (5, 20):
            row = [round(power_reliability(n, nt, delta, sd, rng=rng), 2) for n in header]
            out["reliability_grid"].append({"delta": delta, "trials_per_dish": nt,
                                            "n_dishes": header, "power": row})
            print(f"  {delta:.2f}   {nt:3d}    " + "  ".join(f"{p:<5.2f}" for p in row))

    print("\nPower, amplitude fold change (log-scale t-test)")
    header_a = [6, 8, 12, 16, 24]
    print("  fold   " + "  ".join(f"n={n:<3d}" for n in header_a))
    for fold in (1.3, 1.5, 2.0):
        row = [round(power_amplitude(n, fold, cv, rng=rng), 2) for n in header_a]
        out["amplitude_grid"].append({"fold": fold, "n_dishes": header_a, "power": row})
        print(f"  {fold:.1f}x   " + "  ".join(f"{p:<5.2f}" for p in row))

    print("\nDishes per arm for 80% power")
    for delta in (0.15, 0.20):
        for nt in (5, 20):
            n = first_n_reaching(lambda n: power_reliability(n, nt, delta, sd, rng=rng,
                                                             reps=2500))
            out["n_for_80_percent"][f"reliability_delta_{delta}_trials_{nt}"] = n
            print(f"  reliability delta {delta:.2f}, {nt:2d} trials/dish : {n}")
    for fold in (1.3, 1.5):
        n = first_n_reaching(lambda n: power_amplitude(n, fold, cv, rng=rng, reps=2500))
        out["n_for_80_percent"][f"amplitude_fold_{fold}"] = n
        print(f"  amplitude {fold:.1f}x                        : {n}")

    path = os.path.join(args.out, "power.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"\nwrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
