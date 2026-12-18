#!/usr/bin/env python3
"""Day 1 deliverable: inventory + replicate-structure audit of the Yoo 2022 archive.

Usage:
    python scripts/run_audit.py <archive_root> [--out reports/]

``archive_root`` is the directory holding ``Fig1/``, ``Fig2/``, ... after
unzipping 41467_2022_28040_MOESM6_ESM.zip (usually ``Raw D_NatC_averaged``).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from sonochar.archive import load_archive  # noqa: E402
from sonochar.audit import (  # noqa: E402
    duplicate_groups,
    effective_n,
    n_discrepancies,
    qc_archive,
    shared_control_overlap,
    within_file_duplicates,
)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_root")
    ap.add_argument("--out", default="reports")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    traces = load_archive(args.archive_root)
    print(f"loaded {len(traces)} dish traces from {len(set(t.source_file for t in traces))} files")

    # --- inventory ---------------------------------------------------------
    inv_path = os.path.join(args.out, "inventory.csv")
    with open(inv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            ["key", "figure", "panel", "condition", "file", "variable",
             "n_samples", "fs_hz", "duration_s", "n_stim", "signal_sha1"]
        )
        for tr in traces:
            w.writerow([
                tr.key, tr.figure, tr.panel, tr.condition, tr.source_file, tr.variable,
                tr.n_samples, round(tr.fs, 4), round(tr.duration, 4),
                len(tr.stim_times()), tr.signal_digest(),
            ])
    print(f"wrote {inv_path}")

    # --- QC ----------------------------------------------------------------
    qc = qc_archive(traces)
    qc_path = os.path.join(args.out, "qc.csv")
    with open(qc_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "n_samples", "fs_hz", "duration_s", "time_base_valid",
                    "n_nonfinite", "baseline_mean", "baseline_sd",
                    "baseline_drift_pct_per_s", "flags"])
        for r in qc:
            w.writerow([r.key, r.n_samples, round(r.fs, 4), round(r.duration, 4),
                        r.time_base_valid, r.n_nonfinite,
                        round(r.baseline_mean, 5), round(r.baseline_sd, 5),
                        round(r.baseline_drift, 6), ";".join(r.flags)])
    flagged = [r for r in qc if r.flags]
    print(f"wrote {qc_path} -- {len(flagged)}/{len(qc)} traces carry a QC flag")

    # --- replicate structure ------------------------------------------------
    dups = duplicate_groups(traces)
    within = within_file_duplicates(traces)
    overlap = shared_control_overlap(traces)
    disc = n_discrepancies(traces)

    summary = {
        "n_traces": len(traces),
        "n_condition_files": len({t.source_file for t in traces}),
        "n_unique_signals": len({t.signal_digest() for t in traces}),
        "duplicate_groups": [
            {"size": g.size, "spans_files": g.spans_files, "members": list(g.members)}
            for g in dups
        ],
        "within_file_duplicates": [
            {"members": list(g.members)} for g in within
        ],
        "file_pair_overlap": [
            {"file_a": a, "file_b": b, "shared_dishes": n} for (a, b), n in overlap.items()
        ],
        "effective_n": effective_n(traces),
        "n_discrepancies": [
            {"file": d.file, "published_n": d.published_n, "stored": d.stored,
             "unique": d.unique, "kind": d.kind}
            for d in disc
        ],
        "qc_flag_counts": _flag_counts(qc),
    }
    aud_path = os.path.join(args.out, "replicate_audit.json")
    with open(aud_path, "w") as fh:
        json.dump(summary, fh, indent=1)
    print(f"wrote {aud_path}")

    print()
    print(f"unique dish recordings: {summary['n_unique_signals']} of {len(traces)} stored traces")
    print(f"duplicate groups: {len(dups)}  (within-file: {len(within)})")
    print(f"files whose n disagrees with the published legend: {len(disc)}")
    for d in disc:
        print(f"  {d.file}: published n={d.published_n}, stored={d.stored}, "
              f"unique={d.unique}  [{d.kind}]")
    return 0


def _flag_counts(qc) -> dict[str, int]:
    out: dict[str, int] = {}
    for r in qc:
        for fl in r.flags:
            out[fl] = out.get(fl, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


if __name__ == "__main__":
    raise SystemExit(main())
