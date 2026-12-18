"""Provenance and replicate-structure audit of the source-data archive.

This module answers a question that has to be settled before any effect size is
computed: *what is the independent unit of observation, and how many of them
are there?*

Yoo et al.'s Methods state that "the number of biological replicates (n=) and
+/- SEM were based on the number of dishes", and that "for each test condition
we therefore included a matching control from the same neuronal preparation. In
some cases, we were able to run multiple conditions together on the same
experimental day, in which case they shared a control."

The archive carries no preparation or date identifiers, so that sharing is not
recorded as metadata. It is, however, recoverable: a shared control dish appears
as the *same bytes* in two or more condition files. :func:`duplicate_groups`
recovers it, which lets a re-analyst see which published comparisons rest on
overlapping data, and lets :func:`within_file_duplicates` flag traces that are
repeated inside a single condition file and so would be double-counted in n.

Nothing here infers intent. Byte-identical traces in two files are a fact about
the archive; whether they reflect deliberate control sharing (disclosed in the
Methods), figure-assembly convenience, or a bookkeeping slip is not something
the bytes can tell us. The audit reports the structure and leaves the
interpretation to the report.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .archive import Trace


@dataclass(frozen=True)
class DuplicateGroup:
    """A set of traces whose signal bytes are identical."""

    digest: str
    members: tuple[str, ...]

    @property
    def size(self) -> int:
        return len(self.members)

    @property
    def files(self) -> tuple[str, ...]:
        return tuple(sorted({m.split("::", 1)[0] for m in self.members}))

    @property
    def spans_files(self) -> bool:
        return len(self.files) > 1


def duplicate_groups(traces: list[Trace]) -> list[DuplicateGroup]:
    """Group traces by byte-identical signal. Only groups of 2+ are returned."""
    buckets: dict[str, list[str]] = defaultdict(list)
    for tr in traces:
        buckets[tr.signal_digest()].append(tr.key)
    groups = [
        DuplicateGroup(digest=d, members=tuple(sorted(keys)))
        for d, keys in buckets.items()
        if len(keys) > 1
    ]
    return sorted(groups, key=lambda g: (-g.size, g.members[0]))


def within_file_duplicates(traces: list[Trace]) -> list[DuplicateGroup]:
    """Duplicate groups confined to one file -- these inflate that condition's n."""
    out = []
    for g in duplicate_groups(traces):
        per_file: dict[str, list[str]] = defaultdict(list)
        for m in g.members:
            per_file[m.split("::", 1)[0]].append(m)
        for f, members in per_file.items():
            if len(members) > 1:
                out.append(DuplicateGroup(digest=g.digest, members=tuple(sorted(members))))
    return sorted(out, key=lambda g: g.members[0])


def effective_n(traces: list[Trace]) -> dict[str, dict[str, int]]:
    """Per condition file: ``stored`` trace count vs ``unique`` signal count.

    ``unique`` is the number of distinct dish recordings actually present. Where
    it is below ``stored``, the file's nominal n counts the same recording twice.
    """
    per_file: dict[str, list[Trace]] = defaultdict(list)
    for tr in traces:
        per_file[tr.source_file].append(tr)
    return {
        f: {
            "stored": len(trs),
            "unique": len({tr.signal_digest() for tr in trs}),
        }
        for f, trs in sorted(per_file.items())
    }


def shared_control_overlap(traces: list[Trace]) -> dict[tuple[str, str], int]:
    """How many dish recordings each pair of condition files has in common."""
    per_file: dict[str, set[str]] = defaultdict(set)
    for tr in traces:
        per_file[tr.source_file].add(tr.signal_digest())
    files = sorted(per_file)
    overlap: dict[tuple[str, str], int] = {}
    for i, a in enumerate(files):
        for b in files[i + 1 :]:
            n = len(per_file[a] & per_file[b])
            if n:
                overlap[(a, b)] = n
    return dict(sorted(overlap.items(), key=lambda kv: (-kv[1], kv[0])))


# ---------------------------------------------------------------------------
# Quality control on individual traces
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TraceQC:
    key: str
    n_samples: int
    fs: float
    duration: float
    time_base_valid: bool
    n_nonfinite: int
    baseline_mean: float
    baseline_sd: float
    baseline_drift: float
    flags: tuple[str, ...]


def qc_trace(tr: Trace, baseline_window: tuple[float, float] = (5.0, 19.0)) -> TraceQC:
    """Per-trace quality control.

    ``baseline_drift`` is the ordinary-least-squares slope of the pre-stimulus
    baseline in dF/F percent per second: a proxy for photobleaching or focus
    drift that would bias any amplitude measured against that baseline.
    """
    flags: list[str] = []
    f = tr.f
    n_nonfinite = int((~np.isfinite(f)).sum())
    if n_nonfinite:
        flags.append("nonfinite_samples")

    tb_ok = tr.time_base_is_valid()
    if not tb_ok:
        flags.append("broken_time_base")

    # Fall back to sample index when the stored time base is unusable, assuming
    # the modal rate of the archive (100 Hz for calcium imaging, per Methods).
    t = tr.t if tb_ok else tr.reconstructed_time(100.0)
    lo, hi = baseline_window
    m = (t >= lo) & (t < hi) & np.isfinite(f)
    if m.sum() < 10:
        flags.append("baseline_window_too_short")
        return TraceQC(
            tr.key, tr.n_samples, tr.fs, tr.duration, tb_ok, n_nonfinite,
            float("nan"), float("nan"), float("nan"), tuple(flags),
        )

    bt, bf = t[m], f[m]
    mean, sd = float(bf.mean()), float(bf.std(ddof=1))
    slope = float(np.polyfit(bt - bt.mean(), bf, 1)[0])

    if sd == 0:
        flags.append("flat_baseline")
    if abs(slope) * (hi - lo) > 3.0 * max(sd, 1e-9):
        flags.append("baseline_drift")

    return TraceQC(
        tr.key, tr.n_samples, tr.fs, tr.duration, tb_ok, n_nonfinite,
        mean, sd, slope, tuple(flags),
    )


def qc_archive(traces: list[Trace]) -> list[TraceQC]:
    return [qc_trace(tr) for tr in traces]


# ---------------------------------------------------------------------------
# Cross-check against the n values printed in the published figure legends
# ---------------------------------------------------------------------------

#: n as stated in the Nature Communications figure legends, transcribed by hand
#: from the published PDF, keyed by the archive file the legend describes.
#: ``None`` means the legend gives no n for that file.
PUBLISHED_N: dict[str, int | None] = {
    # Fig 1d, intensity series: "n = 4 independent experiments each"
    "Fig1/d-h_responses/intensity/int3.mat": 4,
    "Fig1/d-h_responses/intensity/int6.mat": 4,
    "Fig1/d-h_responses/intensity/int9.mat": 4,
    "Fig1/d-h_responses/intensity/int12.mat": 4,
    "Fig1/d-h_responses/intensity/int15.mat": 4,
    # Fig 1e, pulse-duration series: "n = 4 independent experiments each"
    "Fig1/d-h_responses/pulse duration/PD0.mat": 4,
    "Fig1/d-h_responses/pulse duration/PD100.mat": 4,
    "Fig1/d-h_responses/pulse duration/PD200.mat": 4,
    "Fig1/d-h_responses/pulse duration/PD300.mat": 4,
    "Fig1/d-h_responses/pulse duration/PD400.mat": 4,
    # Fig 2d, degassing: "n = 4 independent experiments each"
    "Fig2/d_degassing/ctr.mat": 4,
    "Fig2/d_degassing/deg.mat": 4,
    # Fig 2h-i, cytochalasin D: "n = 3 independent experiments"
    "Fig2/h-i_actin/ctr.mat": 3,
    "Fig2/h-i_actin/cyto.mat": 3,
    # Fig 2j, synaptic blockers: "n = 4 independent experiments"
    "Fig2/j_synaptic blocker/before.mat": 4,
    "Fig2/j_synaptic blocker/after.mat": 4,
    # Fig 3a-b, TTX: "n = 3 independent experiments"
    "Fig3/a-b_TTX/before.mat": 3,
    "Fig3/a-b_TTX/TTX.mat": 3,
    "Fig3/a-b_TTX/wash.mat": 3,
    # Fig 3d-e, voltage imaging: "n = 4" / "n = 2 independent experiments".
    # Methods say these dishes were averaged together before storage, so the
    # archive holds one pooled trace, not n traces.
    "Fig3/c-e_voltage/Ace.mat": 4,
    "Fig3/c-e_voltage/Ace_wo_Ca.mat": 2,
    # Fig 4c, Gd3+: "n = 3 independent experiments"
    "Fig4/b-c_Gd/ctr.mat": 3,
    "Fig4/b-c_Gd/gd.mat": 3,
    "Fig4/b-c_Gd/wash.mat": 3,
    # Fig 4d, ruthenium red: "n = 3 independent experiments"
    "Fig4/d_RR/ctr.mat": 3,
    "Fig4/d_RR/rr.mat": 3,
    # Fig 4e, suramin: "n = 5 ... for control, and seven ... for suramin"
    "Fig4/e_sura/ctr.mat": 5,
    "Fig4/e_sura/sura.mat": 7,
    # Fig 4f, GsMTx4: "n = 5 independent experiments"
    "Fig4/f_GsMtx/ctr.mat": 5,
    "Fig4/f_GsMtx/gs.mat": 5,
    # Fig 5c-g, CRISPR knock-downs
    "Fig5/c_crispr_m7/ctr.mat": 5,
    "Fig5/c_crispr_m7/m7.mat": 5,
    "Fig5/d_crispr_p1/ctr.mat": 7,
    "Fig5/d_crispr_p1/p1.mat": 5,
    "Fig5/e_crispr_p2/ctr.mat": 7,
    "Fig5/e_crispr_p2/P2.mat": 7,
    "Fig5/f_crispr_piezo/ctr.mat": 5,
    "Fig5/f_crispr_piezo/pie1.mat": 3,
    "Fig5/g_crispr_c1/ctr.mat": 5,
    "Fig5/g_crispr_c1/c1.mat": 6,
    # Fig 6b-c
    "Fig6/b_crispr_m4/ctr.mat": 7,
    "Fig6/b_crispr_m4/m4.mat": 12,
    "Fig6/c_t-type/ctr.mat": 5,
    "Fig6/c_t-type/tta.mat": 5,
}


@dataclass(frozen=True)
class NDiscrepancy:
    file: str
    published_n: int
    stored: int
    unique: int

    @property
    def kind(self) -> str:
        if self.unique < self.stored:
            return "duplicate_inflates_n"
        if self.stored < self.published_n:
            return "archive_has_fewer_than_published"
        return "archive_has_more_than_published"


def n_discrepancies(traces: list[Trace]) -> list[NDiscrepancy]:
    """Files where stored or unique trace count disagrees with the published n."""
    counts = effective_n(traces)
    out = []
    for f, n_pub in PUBLISHED_N.items():
        if n_pub is None or f not in counts:
            continue
        c = counts[f]
        if c["stored"] != n_pub or c["unique"] != n_pub:
            out.append(NDiscrepancy(f, n_pub, c["stored"], c["unique"]))
    return sorted(out, key=lambda d: d.file)
