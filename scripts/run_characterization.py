#!/usr/bin/env python3
"""Day 3 deliverable: characterise the Fig 7 candidate actuators.

Builds a per-construct scorecard across all ten metrics the deposit supports,
plus dose-response fits, detection thresholds and a variance decomposition over
stimulus repeats within dish.

Usage:
    python scripts/run_characterization.py <archive_root> [--out reports/]
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import warnings
from dataclasses import asdict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np  # noqa: E402

from sonochar.archive import load_file  # noqa: E402
from sonochar.baseline import sham_false_positive_rate  # noqa: E402
from sonochar.characterize import construct_profile, variance_components  # noqa: E402
from sonochar.detect import compare_detectors, response_tests  # noqa: E402
from sonochar.doseresp import detection_threshold, fit_dose_response  # noqa: E402
from sonochar.metrics import stimulus_responses  # noqa: E402

INTENSITIES = [0, 3, 6, 9, 12, 15]

#: Fig 7 overexpression series: construct -> (directory, control stem, construct stem).
#: Fig S11 adds TRPV1, the paper's negative control, but as a single pair rather
#: than a series, so it is handled separately below.
OE_SERIES = {
    "TRPC1": ("Fig7/C1", "ctr{}", "TRPC1_{}"),
    "TRPP2": ("Fig7/P2", "ctr{}", "k2_{}"),
    "TRPM4": ("Fig7/M4", "ctr{}", "m4_{}"),
}

#: Single-intensity comparisons, for context alongside the series.
SINGLE_PAIRS = {
    "TRPV1 OE (Fig S11, negative control)": ("FigS11/ctr.mat", "FigS11/v1.mat"),
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="reports")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    root = args.archive_root

    profiles = []
    rows = []
    dose_fits = []
    thresholds = []
    shams = []

    for gene, (d, ctr_stem, kd_stem) in OE_SERIES.items():
        wt_groups, oe_groups = [], []
        for lvl in INTENSITIES:
            for arm, stem in (("wt", ctr_stem), (f"{gene} OE", kd_stem)):
                rel = f"{d}/{stem.format(lvl)}.mat"
                traces = load_file(root, rel)
                p = construct_profile(traces, arm, rel, intensity=float(lvl))
                profiles.append(p)
                tl = response_tests(traces)
                row = _row(gene, p)
                row["timelocked_response_probability"] = _r(
                    float(np.mean([x.response_probability for x in tl])) if tl else float("nan")
                )
                row["z_vs_within_dish_null"] = _r(
                    float(np.median([x.z_vs_null for x in tl])) if tl else float("nan")
                )
                rows.append(row)
                vals = [x.mean_auc for x in p.dishes if np.isfinite(x.mean_auc)]
                (wt_groups if arm == "wt" else oe_groups).append(vals)

            # Sham specificity: the 0 W/cm2 condition is a no-stimulus control.
            if lvl == 0:
                for arm, stem in (("wt", ctr_stem), (f"{gene} OE", kd_stem)):
                    rel = f"{d}/{stem.format(lvl)}.mat"
                    rs = [r for tr in load_file(root, rel) for r in stimulus_responses(tr)]
                    s = sham_false_positive_rate(rs, rel)
                    shams.append({"gene": gene, "arm": arm, **asdict(s)})

        for arm, groups in ((f"{gene} OE", oe_groups), ("wt", wt_groups)):
            fit = fit_dose_response(
                [float(i) for i in INTENSITIES], groups, label=f"{gene}:{arm}"
            )
            dose_fits.append(_fit_row(fit))
        thresholds.append(
            _thr_row(detection_threshold(
                [float(i) for i in INTENSITIES], oe_groups, wt_groups, label=gene
            ))
        )

    for label, (ctr_rel, oe_rel) in SINGLE_PAIRS.items():
        for arm, rel in (("wt", ctr_rel), (label, oe_rel)):
            p = construct_profile(load_file(root, rel), arm, rel, intensity=None)
            profiles.append(p)
            rows.append(_row(label, p))

    # --- detector specificity: naive threshold vs time-locked null --------
    detectors = []
    for gene, (d, ctr_stem, kd_stem) in OE_SERIES.items():
        for lvl in INTENSITIES:
            for arm, stem in (("wt", ctr_stem), (f"{gene} OE", kd_stem)):
                rel = f"{d}/{stem.format(lvl)}.mat"
                traces = load_file(root, rel)
                naive = [r for tr in traces for r in stimulus_responses(tr)]
                c = compare_detectors(traces, naive, label=rel)
                detectors.append({
                    "gene": gene, "arm": arm, "intensity": float(lvl), "file": rel,
                    "n_stimuli": c.n_stimuli,
                    "naive_rate": _r(c.naive_rate, 3),
                    "sustained_rate": _r(c.sustained_rate, 3),
                    "timelocked_rate": _r(c.timelocked_rate, 3),
                    "is_sham": lvl == 0,
                })

    # --- variance decomposition pooled over the whole archive -------------
    all_rs = []
    for gene, (d, ctr_stem, kd_stem) in OE_SERIES.items():
        for lvl in INTENSITIES:
            for stem in (ctr_stem, kd_stem):
                all_rs.extend(
                    r for tr in load_file(root, f"{d}/{stem.format(lvl)}.mat")
                    for r in stimulus_responses(tr)
                )
    pooled = variance_components(all_rs)

    _write(args.out, rows, dose_fits, thresholds, shams, pooled, detectors)
    _print(rows, dose_fits, thresholds, shams, pooled, detectors)
    return 0


def _row(gene, p):
    return {
        "gene": gene, "arm": p.construct, "intensity": p.intensity,
        "file": p.condition_file, "n_dishes": p.n_dishes,
        "mean_auc": _r(p.mean_auc), "sem_auc": _r(p.sem_auc), "dish_cv": _r(p.dish_cv),
        "median_trial_cv": _r(p.median_trial_cv), "median_rundown": _r(p.median_rundown, 4),
        "response_probability": _r(p.response_probability),
        "mean_latency_s": _r(p.mean_latency, 3), "mean_recovery_s": _r(p.mean_recovery, 3),
        "mean_snr": _r(p.mean_snr), "baseline_event_rate_per_min": _r(p.baseline_event_rate),
        "baseline_sd": _r(p.baseline_sd, 3),
        "icc": _r(p.variance.icc, 3) if p.variance else None,
        "notes": "; ".join(p.notes),
    }


def _fit_row(f):
    return {
        "label": f.label, "converged": f.converged, "bottom": _r(f.bottom),
        "emax": _r(f.emax), "i50": _r(f.i50), "hill_n": _r(f.hill_n), "r2": _r(f.r2, 3),
        "i50_ci_lo": _r(f.i50_ci[0]), "i50_ci_hi": _r(f.i50_ci[1]),
        "i50_identifiable": _r(f.i50_identifiable, 3),
        "spearman_rho": _r(f.spearman_rho, 3), "spearman_p": _r(f.spearman_p, 5),
        "means": [_r(m) for m in f.means], "n": list(f.n),
        "notes": "; ".join(f.notes),
    }


def _thr_row(t):
    return {
        "gene": t.label, "below": t.below, "at_or_above": t.at_or_above,
        "description": t.describe(), "alpha": t.alpha,
        "p_by_intensity": {str(k): _r(v, 5) for k, v in t.p_by_intensity.items()},
    }


def _r(x, nd=2):
    return None if x is None or not np.isfinite(x) else round(float(x), nd)


def _write(out, rows, fits, thresholds, shams, pooled, detectors):
    with open(os.path.join(out, "characterization.json"), "w") as fh:
        json.dump({"conditions": rows, "dose_response": fits, "thresholds": thresholds,
                   "sham_specificity": shams, "detector_comparison": detectors,
                   "pooled_variance": asdict(pooled)}, fh, indent=1)
    with open(os.path.join(out, "characterization.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _print(rows, fits, thresholds, shams, pooled, detectors):
    print("### Per-condition scorecard (Fig 7 overexpression series)\n")
    hdr = (f"{'gene':7s} {'arm':11s} {'I':>3s} {'n':>2s} {'AUC':>7s} {'±sem':>6s} "
           f"{'dishCV':>7s} {'trlCV':>6s} {'rundn':>7s} {'P(resp)':>7s} "
           f"{'lat_s':>6s} {'rec_s':>6s} {'SNR':>6s} {'spont/min':>9s}")
    print(hdr); print("-" * len(hdr))
    for r in rows:
        if r["intensity"] is None:
            continue
        print(f"{r['gene']:7s} {r['arm']:11s} {int(r['intensity']):3d} {r['n_dishes']:2d} "
              f"{_f(r['mean_auc'],7,1)} {_f(r['sem_auc'],6,1)} {_f(r['dish_cv'],7,2)} "
              f"{_f(r['median_trial_cv'],6,2)} {_f(r['median_rundown'],7,3)} "
              f"{_f(r['response_probability'],7,2)} {_f(r['mean_latency_s'],6,2)} "
              f"{_f(r['mean_recovery_s'],6,2)} {_f(r['mean_snr'],6,1)} "
              f"{_f(r['baseline_event_rate_per_min'],9,1)}")

    print("\n### Detection thresholds (lowest intensity separating construct from control)\n")
    for t in thresholds:
        ps = " ".join(f"{k}:{v}" for k, v in t["p_by_intensity"].items())
        print(f"  {t['gene']:7s} {t['description']}")
        print(f"          one-sided p by intensity -> {ps}")

    print("\n### Dose-response fits\n")
    for f in fits:
        ci = f"[{f['i50_ci_lo']}, {f['i50_ci_hi']}]"
        print(f"  {f['label']:16s} rho={f['spearman_rho']} (p={f['spearman_p']}) "
              f"Emax={f['emax']} I50={f['i50']} CI95={ci} r2={f['r2']}")
        if f["notes"]:
            print(f"      ! {f['notes']}")

    print("\n### Sham (0 W/cm2) specificity -- detector firing with no stimulus\n")
    for s in shams:
        print(f"  {s['gene']:7s} {s['arm']:11s} {s['n_flagged']}/{s['n_sham_stimuli']} sham "
              f"stimuli flagged (FPR {s['false_positive_rate']:.2f}), "
              f"mean sham AUC {s['mean_sham_auc']:.1f}")

    print("\n### Responder detection: naive threshold vs within-dish time-locked null\n")
    print("    At 0 W/cm2 no ultrasound is delivered, so both rates are false-positive rates.\n")
    print(f"  {'gene':7s} {'arm':11s} {'I':>3s} {'stim':>5s} {'naive':>7s} "
          f"{'sustain':>8s} {'locked':>7s}")
    print("  " + "-" * 54)
    for dd in detectors:
        mark = "  <- sham" if dd["is_sham"] else ""
        print(f"  {dd['gene']:7s} {dd['arm']:11s} {int(dd['intensity']):3d} {dd['n_stimuli']:5d} "
              f"{_f(dd['naive_rate'],7,2)} {_f(dd['sustained_rate'],8,2)} "
              f"{_f(dd['timelocked_rate'],7,2)}{mark}")
    shm = [d for d in detectors if d["is_sham"]]
    if shm:
        import statistics as _st
        print(f"\n  mean false-positive rate on sham (0 W/cm2): "
              f"naive {_st.mean(d['naive_rate'] for d in shm):.2f}  ->  "
              f"sustained {_st.mean(d['sustained_rate'] for d in shm):.2f}  ->  "
              f"time-locked {_st.mean(d['timelocked_rate'] for d in shm):.2f}")

    print("\n### Variance decomposition over stimulus repeats within dish (Fig 7, pooled)\n")
    print(f"  {pooled.n_dishes} dishes, {pooled.n_trials} stimulus repeats")
    print(f"  between-dish variance {pooled.between_dish_var:.1f}, "
          f"within-dish {pooled.within_dish_var:.1f}")
    print(f"  ICC = {pooled.icc:.3f}   effective n = {pooled.effective_n:.1f} "
          f"(vs {pooled.n_trials} if trials were independent, "
          f"{pooled.n_dishes} if only dishes counted)")


def _f(v, w, nd):
    return f"{'':>{w}}" if v is None else f"{v:>{w}.{nd}f}"


if __name__ == "__main__":
    raise SystemExit(main())
