"""Unit tests for the archive reader and audit, on synthetic .mat fixtures.

These construct files in the deposit's documented layout rather than shipping
real data, so the suite runs without the 192 MB download. Test fixtures are
clearly synthetic and never leave the test directory.
"""

import os
import sys

import numpy as np
import pytest
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from sonochar.archive import STIM_TIMES_5, STIM_TIMES_10, load_file, load_archive  # noqa: E402
from sonochar.audit import (  # noqa: E402
    duplicate_groups,
    effective_n,
    qc_trace,
    shared_control_overlap,
    within_file_duplicates,
)

FS = 100.0


def _trace(n_samples=12000, seed=0, broken_time=False):
    rng = np.random.default_rng(seed)
    t = np.zeros(n_samples) if broken_time else np.arange(n_samples) / FS
    f = rng.normal(0.0, 0.5, n_samples)
    return np.vstack([t, f])


def _write(path, **arrays):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    sio.savemat(path, arrays)


@pytest.fixture
def archive(tmp_path):
    root = tmp_path / "Raw D_NatC_averaged"
    shared = _trace(seed=1)
    _write(str(root / "Fig5" / "a" / "ctr.mat"),
           fdata1=shared, fdata2=_trace(seed=2), fdata3=_trace(seed=3))
    # Same shared control dish reappears in a second condition file.
    _write(str(root / "Fig6" / "b" / "ctr.mat"), fdata1=shared, fdata2=_trace(seed=4))
    # A file that double-counts one dish.
    dupe = _trace(seed=5)
    _write(str(root / "Fig6" / "b" / "kd.mat"), fdata1=dupe, fdata2=dupe, fdata3=_trace(seed=6))
    # A 220 s record -> 10-stimulus protocol.
    _write(str(root / "Fig7" / "long.mat"), fdata1=_trace(n_samples=22000, seed=7))
    return str(root)


def test_loads_every_dish_trace(archive):
    traces = load_archive(archive)
    assert len(traces) == 9
    assert len({t.source_file for t in traces}) == 4


def test_trace_geometry_and_metadata(archive):
    traces = load_file(archive, "Fig5/a/ctr.mat")
    assert [t.variable for t in traces] == ["fdata1", "fdata2", "fdata3"]
    tr = traces[0]
    assert tr.figure == "Fig5"
    assert tr.panel == "a"
    assert tr.condition == "ctr"
    assert tr.n_samples == 12000
    assert tr.fs == pytest.approx(FS)
    assert tr.duration == pytest.approx(119.99)
    assert tr.time_base_is_valid()


def test_fdata_ordering_is_numeric_not_lexicographic(tmp_path):
    root = tmp_path / "a"
    arrays = {f"fdata{i}": _trace(seed=i) for i in range(1, 13)}
    _write(str(root / "Fig6" / "m4.mat"), **arrays)
    names = [t.variable for t in load_file(str(root), "Fig6/m4.mat")]
    # fdata10 must not sort between fdata1 and fdata2.
    assert names == [f"fdata{i}" for i in range(1, 13)]


def test_stim_protocol_inferred_from_duration(archive):
    short = load_file(archive, "Fig5/a/ctr.mat")[0]
    long = load_file(archive, "Fig7/long.mat")[0]
    assert short.stim_times() == STIM_TIMES_5
    assert long.stim_times() == STIM_TIMES_10


def test_stim_times_use_regular_grid_by_default():
    # The archive note's third timestamp (59.349) breaks the 20 s grid.
    assert STIM_TIMES_5[2] == pytest.approx(59.3749)
    assert np.allclose(np.diff(STIM_TIMES_5), 20.0)


def test_non_two_row_variables_are_skipped(tmp_path):
    root = tmp_path / "a"
    _write(str(root / "Fig1" / "profile.mat"),
           fdata1=_trace(seed=1), calibration=np.zeros((150, 1)))
    assert len(load_file(str(root), "Fig1/profile.mat")) == 1


def test_duplicate_detection_finds_shared_and_within_file(archive):
    traces = load_archive(archive)
    groups = duplicate_groups(traces)
    assert len(groups) == 2

    cross = [g for g in groups if g.spans_files]
    assert len(cross) == 1
    assert cross[0].files == ("Fig5/a/ctr.mat", "Fig6/b/ctr.mat")

    within = within_file_duplicates(traces)
    assert len(within) == 1
    assert within[0].members == ("Fig6/b/kd.mat::fdata1", "Fig6/b/kd.mat::fdata2")


def test_effective_n_separates_stored_from_unique(archive):
    counts = effective_n(load_archive(archive))
    assert counts["Fig6/b/kd.mat"] == {"stored": 3, "unique": 2}
    assert counts["Fig5/a/ctr.mat"] == {"stored": 3, "unique": 3}


def test_shared_control_overlap_counts_dishes(archive):
    overlap = shared_control_overlap(load_archive(archive))
    assert overlap[("Fig5/a/ctr.mat", "Fig6/b/ctr.mat")] == 1


def test_qc_flags_broken_time_base_but_keeps_signal(tmp_path):
    root = tmp_path / "a"
    _write(str(root / "Fig2" / "ctr.mat"), fdata1=_trace(seed=1, broken_time=True))
    tr = load_file(str(root), "Fig2/ctr.mat")[0]
    assert not tr.time_base_is_valid()
    qc = qc_trace(tr)
    assert "broken_time_base" in qc.flags
    # The signal is intact, so baseline statistics are still computed.
    assert np.isfinite(qc.baseline_sd) and qc.baseline_sd > 0


def test_qc_flags_baseline_drift(tmp_path):
    root = tmp_path / "a"
    arr = _trace(seed=1)
    arr[1] += 0.5 * arr[0]  # strong linear ramp
    _write(str(root / "Fig2" / "drift.mat"), fdata1=arr)
    tr = load_file(str(root), "Fig2/drift.mat")[0]
    assert "baseline_drift" in qc_trace(tr).flags


def test_qc_clean_trace_has_no_flags(archive):
    assert qc_trace(load_file(archive, "Fig5/a/ctr.mat")[1]).flags == ()


def test_broken_time_base_still_resolves_stimulus_protocol(tmp_path):
    """Regression: a broken time row must not silently drop the trace from analysis."""
    root = tmp_path / "a"
    _write(str(root / "Fig5" / "kd.mat"), fdata1=_trace(seed=1, broken_time=True))
    tr = load_file(str(root), "Fig5/kd.mat")[0]
    assert tr.duration == 0.0                      # stored time base is unusable
    assert tr.effective_duration() == pytest.approx(119.99)
    assert tr.stim_times() == STIM_TIMES_5         # protocol still resolved


def test_effective_duration_matches_duration_when_time_base_is_good(archive):
    tr = load_file(archive, "Fig5/a/ctr.mat")[0]
    assert tr.effective_duration() == pytest.approx(tr.duration)
