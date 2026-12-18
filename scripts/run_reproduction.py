#!/usr/bin/env python3
"""Day 2 deliverable: recompute every published statistic from source data.

Usage:
    python scripts/run_reproduction.py <archive_root> [--out reports/] [--rule mean|first]
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from sonochar.reproduce import (  # noqa: E402
    DOSE_RESPONSE_TARGETS,
    GAIN_OF_FUNCTION_TARGETS,
    LOSS_OF_FUNCTION_TARGETS,
    run_all,
)

SECTIONS = (
    ("Dose-response (Fig 1)", DOSE_RESPONSE_TARGETS),
    ("Loss of function: knock-down and pharmacology (Fig 4-6)", LOSS_OF_FUNCTION_TARGETS),
    ("Gain of function: candidate actuators (Fig 7)", GAIN_OF_FUNCTION_TARGETS),
)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="reports")
    ap.add_argument("--rule", default="mean", choices=["mean", "first"],
                    help="how a dish's value is derived from its 5-10 stimuli")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # The 4PL fit overflows harmlessly on steep rises; it is guarded downstream.
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    rows = []
    for title, targets in SECTIONS:
        print(f"\n### {title}   (dish rule: {args.rule})")
        print(f"{'target':34s} {'pub p':>8s} {'our p':>9s} {'uniq p':>9s} "
              f"{'n':>9s} {'verdict':>20s}")
        print("-" * 96)
        for res in run_all(args.archive_root, targets, rule=args.rule):
            t = res.target
            pub = f"{t.published_p:.4f}" if t.published_p is not None else "    -   "
            nstr = "v".join(str(x) for x in res.n)
            if res.n_unique != res.n:
                nstr += f" ({'v'.join(str(x) for x in res.n_unique)})"
            n_mismatch = (
                t.published_n is not None and tuple(res.n) != tuple(t.published_n)
            )
            print(f"{t.label:34s} {pub:>8s} {res.p:9.4f} {res.p_unique:9.4f} "
                  f"{nstr:>9s} {res.verdict():>20s}" + ("  [n!=legend]" if n_mismatch else ""))
            rows.append({
                "section": title,
                "target": t.label,
                "test": t.test,
                "metric": t.metric,
                "dish_rule": args.rule,
                "published_p": t.published_p,
                "published_n": list(t.published_n) if t.published_n else None,
                "n": list(res.n),
                "n_unique": list(res.n_unique),
                "n_matches_legend": not n_mismatch,
                "group_labels": list(t.group_labels),
                "means": [round(m, 4) for m in res.means],
                "sems": [round(s, 4) for s in res.sems],
                "p": res.p,
                "p_unique": res.p_unique,
                "statistic": res.statistic,
                "verdict": res.verdict(),
                "note": t.note,
            })

    json_path = os.path.join(args.out, f"reproduction_{args.rule}.json")
    with open(json_path, "w") as fh:
        json.dump(rows, fh, indent=1)
    csv_path = os.path.join(args.out, f"reproduction_{args.rule}.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(v) if isinstance(v, list) else v) for k, v in r.items()})

    tally: dict[str, int] = {}
    for r in rows:
        tally[r["verdict"]] = tally.get(r["verdict"], 0) + 1
    print(f"\nwrote {json_path} and {csv_path}")
    print("verdicts:", ", ".join(f"{k}={v}" for k, v in sorted(tally.items())))
    mismatched = [r["target"] for r in rows if not r["n_matches_legend"]]
    print(f"targets whose deposited n differs from the legend: {len(mismatched)}")
    for m in mismatched:
        print(f"  {m}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
