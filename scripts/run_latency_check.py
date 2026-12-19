#!/usr/bin/env python3
"""Day 6: does a noise-independent onset estimator change the kinetic picture?

Day 4 found latency associated with baseline noise at rho = +0.33 and attributed
part of that to the estimator itself: ``onset_threshold`` crosses baseline + 3 SD,
a threshold that grows with the dish's noise. ``onset_frac`` crosses 20% of the
trial's own peak instead, which removes the scaling (tests/test_characterization.py
::test_fractional_onset_does_not_scale_with_noise).

This script asks three things of the real archive:

1. Does the latency/noise association survive the change of estimator?
2. Does the between-arm latency comparison -- the shape of the claim in Fig 7f,
   that TRPM4 overexpression speeds onset -- change its answer?
3. Does adjusting for baseline SD, rather than changing estimator, do the same?

Usage:
    python scripts/run_latency_check.py <archive_root> [--out reports/]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from sonochar.archive import Trace, load_file  # noqa: E402
from sonochar.characterize import dish_profile  # noqa: E402
from sonochar.metrics import stimulus_responses  # noqa: E402

INTENSITIES = [0, 3, 6, 9, 12, 15]
OE_SERIES = {
    "TRPC1": ("Fig7/C1", "ctr{}", "TRPC1_{}"),
    "TRPP2": ("Fig7/P2", "ctr{}", "k2_{}"),
    "TRPM4": ("Fig7/M4", "ctr{}", "m4_{}"),
}

ESTIMATORS = {
    "threshold_3sd": "mean_latency",
    "frac_of_peak": "mean_latency_frac",
}


def _profiles(root, rel):
    out = []
    for tr in load_file(root, rel):
        rs = stimulus_responses(tr)
        if not rs:
            continue
        p = dish_profile(tr, rs)
        if p is not None:
            out.append(p)
    return out


def _spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 8:
        return {"n": int(m.sum()), "rho": None, "p": None}
    rho, p = stats.spearmanr(a[m], b[m])
    return {"n": int(m.sum()), "rho": round(float(rho), 3), "p": float(p)}


def _residuals(y, x):
    """Residuals of y on x, finite pairs only; returns (resid, mask)."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    m = np.isfinite(y) & np.isfinite(x)
    if m.sum() < 5:
        return np.array([]), m
    b, a = np.polyfit(x[m], y[m], 1)
    return y[m] - (a + b * x[m]), m


def _partial_spearman(x, y, z):
    """Spearman of x and y with z linearly removed, on ranks."""
    x, y, z = (np.asarray(v, float) for v in (x, y, z))
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    if m.sum() < 10:
        return {"n": int(m.sum()), "rho": None, "p": None}
    rx, ry, rz = (stats.rankdata(v[m]) for v in (x, y, z))
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r, p = stats.pearsonr(ex, ey)
    return {"n": int(m.sum()), "rho": round(float(r), 3), "p": float(p)}


def _synthetic(noise: float, amplitude: float, seed: int,
               delay: float = 0.75, rise: float = 0.15) -> Trace:
    """A dish with a known onset, for measuring an estimator's bias directly."""
    fs, n = 100.0, 12000
    rng = np.random.default_rng(seed)
    t = np.arange(n) / fs
    f = rng.normal(0.0, noise, n)
    for onset in [19.375 + 20.0 * i for i in range(5)]:
        m = t >= onset + delay
        d = t[m] - onset - delay
        f[m] += amplitude * (1.0 - np.exp(-d / rise)) * np.exp(-d / 1.0)
    return Trace("Fig7/synthetic.mat", "fdata1", t, f)


def _welch(a, b):
    a = np.asarray([v for v in a if np.isfinite(v)], float)
    b = np.asarray([v for v in b if np.isfinite(v)], float)
    if a.size < 2 or b.size < 2:
        return {"n_treated": int(a.size), "n_control": int(b.size),
                "diff_s": None, "p": None}
    t, p = stats.ttest_ind(a, b, equal_var=False)
    return {
        "n_treated": int(a.size), "n_control": int(b.size),
        "mean_treated_s": round(float(a.mean()), 3),
        "mean_control_s": round(float(b.mean()), 3),
        "diff_s": round(float(a.mean() - b.mean()), 3),
        "p": round(float(p), 4),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="reports")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    root = args.archive_root

    arms: dict[tuple[str, str, int], list] = {}
    for gene, (d, cs, ks) in OE_SERIES.items():
        for lvl in INTENSITIES:
            arms[(gene, "control", lvl)] = _profiles(root, f"{d}/{cs.format(lvl)}.mat")
            arms[(gene, "treated", lvl)] = _profiles(root, f"{d}/{ks.format(lvl)}.mat")
    every = [p for v in arms.values() for p in v]
    print(f"{len(every)} Fig 7 dishes\n")

    out: dict = {"n_dishes": len(every), "confounders": {}, "adjusted": {},
                 "between_arm": {}, "recovery": {}}

    # 1 -- is the association an estimator artefact? ------------------------
    print("### Latency against recording nuisances, by estimator\n")
    print(f"  {'estimator':14s} {'covariate':22s} {'rho':>7s} {'p':>10s}")
    for name, attr in ESTIMATORS.items():
        out["confounders"][name] = {}
        for cov in ("baseline_sd", "baseline_event_rate", "baseline_drift"):
            r = _spearman([getattr(p, attr) for p in every],
                          [getattr(p, cov) for p in every])
            out["confounders"][name][cov] = r
            print(f"  {name:14s} {cov:22s} {r['rho']:+7.3f} {r['p']:10.2g}")

    # 2 -- or can it be adjusted away instead? ------------------------------
    resid, mask = _residuals([p.mean_latency for p in every],
                             [p.baseline_sd for p in every])
    ev = np.asarray([p.baseline_event_rate for p in every], float)[mask]
    out["adjusted"] = {
        "description": "threshold_3sd latency, linearly adjusted for baseline SD",
        "vs_baseline_event_rate": _spearman(resid, ev),
    }
    print("\n  threshold_3sd adjusted for baseline SD, residual vs event rate: "
          f"rho={out['adjusted']['vs_baseline_event_rate']['rho']:+.3f} "
          f"p={out['adjusted']['vs_baseline_event_rate']['p']:.2g}")

    # 3 -- the Fig 7f-shaped comparison, both estimators --------------------
    print("\n\n### Onset, construct vs matched control (dish means, Welch)\n")
    print(f"  {'gene':6s} {'I':>3s} {'estimator':14s} {'ctr s':>7s} {'OE s':>7s} "
          f"{'diff s':>8s} {'p':>8s}   baseline SD ctr/OE")
    for gene in OE_SERIES:
        for lvl in INTENSITIES:
            c = arms[(gene, "control", lvl)]
            t = arms[(gene, "treated", lvl)]
            sd_c = np.nanmean([p.baseline_sd for p in c]) if c else float("nan")
            sd_t = np.nanmean([p.baseline_sd for p in t]) if t else float("nan")
            for name, attr in ESTIMATORS.items():
                r = _welch([getattr(p, attr) for p in t],
                           [getattr(p, attr) for p in c])
                r["mean_baseline_sd_control"] = round(float(sd_c), 2)
                r["mean_baseline_sd_treated"] = round(float(sd_t), 2)
                out["between_arm"][f"{gene}@{lvl}:{name}"] = r
                if r["diff_s"] is None:
                    continue
                star = " *" if r["p"] is not None and r["p"] < 0.05 else ""
                print(f"  {gene:6s} {lvl:3d} {name:14s} {r['mean_control_s']:7.3f} "
                      f"{r['mean_treated_s']:7.3f} {r['diff_s']:+8.3f} {r['p']:8.4f}"
                      f"{star}   {sd_c:.2f}/{sd_t:.2f}")

    # 3b -- is the surviving association explained by SNR? -----------------
    print("\n\n### Is the surviving association an SNR effect?\n")
    lat_f = np.array([p.mean_latency_frac for p in every], float)
    lat_t = np.array([p.mean_latency for p in every], float)
    sd = np.array([p.baseline_sd for p in every], float)
    snr = np.array([p.mean_snr for p in every], float)
    out["snr"] = {
        "frac_vs_snr": _spearman(lat_f, snr),
        "threshold_vs_snr": _spearman(lat_t, snr),
        "frac_vs_sd_given_snr": _partial_spearman(lat_f, sd, snr),
        "threshold_vs_sd_given_snr": _partial_spearman(lat_t, sd, snr),
    }
    for k, v in out["snr"].items():
        print(f"  {k:28s} rho={v['rho']:+.3f} p={v['p']:.2g}")

    # 3c -- synthetic ground truth: which estimator actually drifts? --------
    print("\n\n### Synthetic sweep, true onset 0.75 s\n")
    print(f"  {'amplitude':>9s} {'noise':>6s} {'SNR':>6s} {'frac_of_peak':>13s} "
          f"{'threshold_3sd':>14s} {'trials':>7s}")
    sweep = []
    for amp in (10.0, 3.0):
        for noise in (0.1, 0.5, 1.0, 1.5):
            fv, tv = [], []
            for seed in range(6):
                rs = [r for r in stimulus_responses(_synthetic(noise, amp, seed))
                      if r.responded]
                fv += [r.onset_frac for r in rs]
                tv += [r.onset_threshold for r in rs]
            row = {
                "amplitude": amp, "noise_sd": noise, "nominal_snr": round(amp / noise, 1),
                "frac_of_peak_s": None if not fv else round(float(np.nanmean(fv)), 3),
                "threshold_3sd_s": None if not tv else round(float(np.nanmean(tv)), 3),
                "n_trials_detected": len(fv),
            }
            sweep.append(row)
            print(f"  {amp:9.1f} {noise:6.2f} {row['nominal_snr']:6.1f} "
                  f"{str(row['frac_of_peak_s']):>13s} {str(row['threshold_3sd_s']):>14s} "
                  f"{len(fv):7d}")
    out["synthetic_sweep"] = sweep

    # 4 -- recovery is left confounded; record that it is ------------------
    out["recovery"] = {
        "vs_baseline_event_rate": _spearman([p.mean_recovery for p in every],
                                            [p.baseline_event_rate for p in every]),
        "note": ("No equivalent fix: the decay criterion is met sooner in a dish "
                 "that bursts often because activity returns to a higher floor. "
                 "Recovery stays unreportable from this archive."),
    }
    print("\n  recovery vs spontaneous rate (unchanged, no fix available): "
          f"rho={out['recovery']['vs_baseline_event_rate']['rho']:+.3f}")

    path = os.path.join(args.out, "latency_check.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"\nwrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
