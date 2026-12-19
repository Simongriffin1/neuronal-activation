#!/usr/bin/env python3
"""Export a self-contained analysis bundle for the researcher-facing app.

Writes two files into ``--out``:

``analysis.json``
    Conditions, per-dish scorecards, per-stimulus metrics, detector comparison,
    dose-response fits, thresholds and the Day 4 test results. Small enough to
    inline or fetch.

``traces.json``
    Dish traces downsampled to 20 Hz and rounded to 2 dp, keyed by dish id.
    The archive records 100 Hz; 20 Hz preserves the shape of a calcium transient
    (hundreds of ms to seconds) while keeping the file to a couple of megabytes.
    The app says so wherever a trace is drawn.

Usage:
    python scripts/export_app_data.py <archive_root> [--out app/]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np  # noqa: E402

from sonochar.archive import load_file  # noqa: E402
from sonochar.audit import duplicate_groups, qc_trace  # noqa: E402
from sonochar.baseline import baseline_profile  # noqa: E402
from sonochar.characterize import dish_profile  # noqa: E402
from sonochar.detect import response_test  # noqa: E402
from sonochar.doseresp import detection_threshold, fit_dose_response  # noqa: E402
from sonochar.metrics import _time_base, stimulus_responses  # noqa: E402

EXPORT_HZ = 20.0

INTENSITIES = [0, 3, 6, 9, 12, 15]

#: Gain of function -- the actuator panels. (gene, dir, control stem, construct stem)
OE_SERIES = {
    "TRPC1": ("Fig7/C1", "ctr{}", "TRPC1_{}"),
    "TRPP2": ("Fig7/P2", "ctr{}", "k2_{}"),
    "TRPM4": ("Fig7/M4", "ctr{}", "m4_{}"),
}

#: Loss of function, and the TRPV1 negative control. label -> (control, treated)
PAIRS = {
    "TRPM7 KD": ("Fig5/c_crispr_m7/ctr.mat", "Fig5/c_crispr_m7/m7.mat"),
    "TRPP1 KD": ("Fig5/d_crispr_p1/ctr.mat", "Fig5/d_crispr_p1/p1.mat"),
    "TRPP2 KD": ("Fig5/e_crispr_p2/ctr.mat", "Fig5/e_crispr_p2/P2.mat"),
    "Piezo1 KD": ("Fig5/f_crispr_piezo/ctr.mat", "Fig5/f_crispr_piezo/pie1.mat"),
    "TRPC1 KD": ("Fig5/g_crispr_c1/ctr.mat", "Fig5/g_crispr_c1/c1.mat"),
    "TRPM4 KD": ("Fig6/b_crispr_m4/ctr.mat", "Fig6/b_crispr_m4/m4.mat"),
    "TRPV1 OE": ("FigS11/ctr.mat", "FigS11/v1.mat"),
}


def _r(x, nd=3):
    return None if x is None or not np.isfinite(x) else round(float(x), nd)


def _downsample(tr):
    """Downsample for display. Traces with a broken time base fall back to the
    archive's nominal 100 Hz, the same assumption ``effective_duration`` makes;
    never emit a non-finite dt, which would make the JSON unparseable."""
    t = _time_base(tr)
    fs = float(tr.fs) if np.isfinite(tr.fs) and tr.fs else 100.0
    step = max(int(round(fs / EXPORT_HZ)), 1)
    t0 = float(t[0]) if np.isfinite(t[0]) else 0.0
    return [round(float(v), 2) for v in tr.f[::step]], t0, step / fs


def _dish_record(tr, dup_lookup):
    rs = stimulus_responses(tr)
    prof = dish_profile(tr, rs)
    qc = qc_trace(tr)
    bp = baseline_profile(tr)
    rt = response_test(tr)
    y, t0, dt = _downsample(tr)

    return {
        "id": tr.key,
        "file": tr.source_file,
        "variable": tr.variable,
        "figure": tr.figure,
        "n_samples": tr.n_samples,
        "fs_hz": _r(tr.fs, 1),
        "duration_s": _r(tr.effective_duration(), 1),
        "stim_times": [round(s, 3) for s in tr.stim_times()],
        "trace": {"t0": t0, "dt": round(dt, 4), "y": y},
        "qc": {
            "flags": list(qc.flags),
            "time_base_valid": qc.time_base_valid,
            "baseline_sd": _r(qc.baseline_sd),
            "baseline_drift": _r(qc.baseline_drift, 4),
            "duplicate_of": dup_lookup.get(tr.key, []),
        },
        "baseline": None if bp is None else {
            "event_rate_per_min": _r(bp.event_rate_per_min, 1),
            "mad_sd": _r(bp.mad_sd),
            "ptp": _r(bp.ptp, 1),
            "max_excursion": _r(bp.max_excursion, 1),
        },
        "summary": None if prof is None else {
            "mean_auc": _r(prof.mean_auc, 2),
            "mean_peak": _r(prof.mean_peak, 2),
            "mean_latency": _r(prof.mean_latency),
            "mean_latency_frac": _r(prof.mean_latency_frac),
            "mean_recovery": _r(prof.mean_recovery),
            "mean_snr": _r(prof.mean_snr, 2),
            "trial_cv": _r(prof.trial_cv),
            "rundown_per_stim": _r(prof.rundown_per_stim),
            "naive_response_probability": _r(prof.response_probability),
        },
        "timelocked": None if rt is None else {
            "response_probability": _r(rt.response_probability),
            "z_vs_null": _r(rt.z_vs_null, 2),
            "null_auc_mean": _r(rt.null_auc_mean, 2),
            "null_auc_sd": _r(rt.null_auc_sd, 2),
            "n_null_windows": rt.n_null_windows,
            "stim_p": [_r(p, 4) for p in rt.stim_p],
        },
        "stimuli": [
            {
                "index": r.stim_index,
                "auc": _r(r.auc, 2),
                "peak": _r(r.peak, 2),
                "peak_time": _r(r.peak_time),
                "latency": _r(r.onset_threshold),
                "latency_frac": _r(r.onset_frac),
                "recovery_1e": _r(r.recovery_1e),
                "snr": _r(r.snr, 2),
                "responded": r.responded,
                "responded_naive": r.responded_naive,
            }
            for r in rs
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="app")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    root = args.archive_root

    # Which files the app covers.
    wanted: list[tuple[str, str, str, float | None]] = []   # file, panel, arm, intensity
    for gene, (d, cs, ks) in OE_SERIES.items():
        for lvl in INTENSITIES:
            wanted.append((f"{d}/{cs.format(lvl)}.mat", f"{gene} OE", "control", float(lvl)))
            wanted.append((f"{d}/{ks.format(lvl)}.mat", f"{gene} OE", "treated", float(lvl)))
    for label, (c, k) in PAIRS.items():
        wanted.append((c, label, "control", None))
        wanted.append((k, label, "treated", None))

    # Duplicate lookup across every file the app touches.
    all_traces = []
    for rel, *_ in wanted:
        all_traces.extend(load_file(root, rel))
    dup_lookup: dict[str, list[str]] = {}
    for g in duplicate_groups(all_traces):
        for m in g.members:
            dup_lookup[m] = [x for x in g.members if x != m]

    dishes: dict[str, dict] = {}
    conditions: list[dict] = []
    for rel, panel, arm, lvl in wanted:
        traces = load_file(root, rel)
        ids = []
        for tr in traces:
            rec = _dish_record(tr, dup_lookup)
            dishes[rec["id"]] = rec
            ids.append(rec["id"])
        aucs = [dishes[i]["summary"]["mean_auc"] for i in ids
                if dishes[i]["summary"] and dishes[i]["summary"]["mean_auc"] is not None]
        probs = [dishes[i]["timelocked"]["response_probability"] for i in ids
                 if dishes[i]["timelocked"]]
        naive = [dishes[i]["summary"]["naive_response_probability"] for i in ids
                 if dishes[i]["summary"] and
                 dishes[i]["summary"]["naive_response_probability"] is not None]
        conditions.append({
            "file": rel,
            "panel": panel,
            "arm": arm,
            "intensity": lvl,
            "dish_ids": ids,
            "n_dishes": len(ids),
            "n_unique": len({tuple(dishes[i]["trace"]["y"]) for i in ids}),
            "mean_auc": _r(np.mean(aucs), 2) if aucs else None,
            "sem_auc": _r(np.std(aucs, ddof=1) / np.sqrt(len(aucs)), 2) if len(aucs) > 1 else None,
            "timelocked_response_probability": _r(np.mean(probs)) if probs else None,
            "naive_response_probability": _r(np.mean(naive)) if naive else None,
            "is_sham": lvl == 0.0,
        })

    # Dose-response and thresholds per construct.
    dose, thresholds = [], []
    for gene, (d, cs, ks) in OE_SERIES.items():
        groups = {"control": [], "treated": []}
        for lvl in INTENSITIES:
            for arm, stem in (("control", cs), ("treated", ks)):
                rel = f"{d}/{stem.format(lvl)}.mat"
                c = next(x for x in conditions if x["file"] == rel)
                groups[arm].append([
                    dishes[i]["summary"]["mean_auc"] for i in c["dish_ids"]
                    if dishes[i]["summary"] and dishes[i]["summary"]["mean_auc"] is not None
                ])
        for arm in ("treated", "control"):
            f = fit_dose_response([float(i) for i in INTENSITIES], groups[arm],
                                  label=f"{gene}:{arm}")
            dose.append({
                "gene": gene, "arm": arm, "converged": f.converged,
                "intensities": list(f.intensities), "means": [_r(m, 2) for m in f.means],
                "sems": [_r(s, 2) for s in f.sems], "n": list(f.n),
                "emax": _r(f.emax, 1), "i50": _r(f.i50, 2), "hill_n": _r(f.hill_n, 2),
                "r2": _r(f.r2), "i50_ci": [_r(f.i50_ci[0], 2), _r(f.i50_ci[1], 2)],
                "i50_identifiable": _r(f.i50_identifiable),
                "spearman_rho": _r(f.spearman_rho), "spearman_p": _r(f.spearman_p, 6),
                "notes": f.notes,
            })
        t = detection_threshold([float(i) for i in INTENSITIES],
                                groups["treated"], groups["control"], label=gene)
        thresholds.append({
            "gene": gene, "below": t.below, "at_or_above": t.at_or_above,
            "description": t.describe(),
            "p_by_intensity": {str(k): _r(v, 5) for k, v in t.p_by_intensity.items()},
        })

    # Day 4 results, carried through verbatim so the app does not recompute them.
    day4 = {}
    hp = os.path.join("reports", "hypothesis_tests.json")
    if os.path.exists(hp):
        with open(hp) as fh:
            raw = json.load(fh)
        day4 = {"h2_pooled": raw.get("h2", {}).get("pooled", {}),
                "h2_per_condition": [
                    {"gene": r["gene"], "intensity": r["intensity"],
                     "amplitude": {k: r["amplitude"][k] for k in
                                   ("estimate", "ci_lo", "ci_hi", "p_boot")},
                     "reliability": {k: r["reliability"][k] for k in
                                     ("estimate", "ci_lo", "ci_hi", "p_boot")}}
                    for r in raw.get("h2", {}).get("per_condition", [])
                ],
                "trial_level": {k: v for k, v in raw.get("trial_level", {}).items()
                                if k != "per_condition"},
                "shared_controls": raw.get("shared_controls", {}),
                "confounders": raw.get("confounders", [])}

    analysis = {
        "meta": {
            "source": "Yoo et al. 2022, Nat Commun 13:493 (Shapiro lab), Supplementary Data",
            "source_url": "https://authors.library.caltech.edu/records/72vgc-kv512",
            "archive_sha256": "0eeb1b71ff9ac8ab025fefa5e3bf400c6f7eabcd65bfe74932e35770cb66685d",
            "trace_export_hz": EXPORT_HZ,
            "native_hz": 100.0,
            "n_dishes": len(dishes),
            "n_conditions": len(conditions),
        },
        "conditions": conditions,
        "dose_response": dose,
        "thresholds": thresholds,
        "day4": day4,
    }

    traces = {k: v.pop("trace") for k, v in dishes.items()}
    analysis["dishes"] = dishes

    a_path = os.path.join(args.out, "analysis.json")
    t_path = os.path.join(args.out, "traces.json")
    with open(a_path, "w") as fh:
        json.dump(analysis, fh, separators=(",", ":"), allow_nan=False)
    with open(t_path, "w") as fh:
        json.dump(traces, fh, separators=(",", ":"), allow_nan=False)

    print(f"wrote {a_path}  {os.path.getsize(a_path)/1e6:.2f} MB")
    print(f"wrote {t_path}  {os.path.getsize(t_path)/1e6:.2f} MB")
    print(f"{len(dishes)} dishes across {len(conditions)} conditions")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
