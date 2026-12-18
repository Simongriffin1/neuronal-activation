"""Reading and inventorying the Yoo et al. (2022) source-data archive.

Provenance
----------
Yoo, S., Mittelstein, D.R., Hurt, R.C., Lacroix, J. & Shapiro, M.G. (2022)
"Focused ultrasound excites cortical neurons via mechanosensitive calcium
accumulation and ion channel amplification." Nat Commun 13, 493.
Source data: Supplementary Data (41467_2022_28040_MOESM6_ESM.zip), as deposited
at https://authors.library.caltech.edu/records/72vgc-kv512

What the archive contains (established by inspection, see docs/data-inventory.md)
--------------------------------------------------------------------------------
Each ``.mat`` file holds one experimental *condition*. Inside it are variables
named ``fdata1``, ``fdata2``, ... — one per **dish**. Each is a 2 x N array:

    row 0 : time, seconds, uniformly sampled
    row 1 : dish-averaged GCaMP6f calcium signal, dF/F in percent

The per-dish average is over 50-300 cell bodies segmented with NeuroCa
(Methods). **Single-cell traces are not in the archive.** Neither are culture
("prep") identifiers, experimental dates, cell counts, or ROI masks.

Stimulus timing is given in the archive's own ``Note for data structure.rtf``
and is hard-coded here as :data:`STIM_TIMES_5` / :data:`STIM_TIMES_10`.
"""

from __future__ import annotations

import hashlib
import os
import re
from dataclasses import dataclass, field
from typing import Iterator

import numpy as np
import scipy.io as sio

# Stimulus onset times (s), verbatim from "Note for data structure.rtf" in the
# archive. Note the third value is 59.349, not 59.3749 -- that is how the note
# reads; it is most likely a typo for 59.3749 (the others are on a 20 s grid),
# so `assume_regular_grid` below is the default.
STIM_TIMES_5_AS_WRITTEN = (19.3749, 39.3749, 59.349, 79.3749, 99.3749)
STIM_TIMES_5 = (19.3749, 39.3749, 59.3749, 79.3749, 99.3749)
STIM_TIMES_10 = tuple(19.3749 + 20.0 * i for i in range(10))

#: Columns of the source signal array.
TIME_ROW, SIGNAL_ROW = 0, 1

_FDATA_RE = re.compile(r"^fdata(\d*)$")


@dataclass(frozen=True)
class Trace:
    """One dish-averaged calcium recording."""

    #: Path of the ``.mat`` file relative to the archive root.
    source_file: str
    #: Variable name inside that file, e.g. ``"fdata3"``.
    variable: str
    #: Time base, seconds.
    t: np.ndarray = field(repr=False)
    #: Dish-averaged GCaMP6f signal, dF/F percent.
    f: np.ndarray = field(repr=False)

    @property
    def key(self) -> str:
        return f"{self.source_file}::{self.variable}"

    @property
    def figure(self) -> str:
        """Top-level figure directory, e.g. ``"Fig7"`` or ``"FigS10"``."""
        return self.source_file.split("/", 1)[0]

    @property
    def panel(self) -> str:
        """Panel directory under the figure, or ``""`` if the file sits directly in it."""
        parts = self.source_file.split("/")
        return parts[1] if len(parts) > 2 else ""

    @property
    def condition(self) -> str:
        """File stem, which names the condition, e.g. ``"m4"`` or ``"ctr12"``."""
        return os.path.splitext(os.path.basename(self.source_file))[0]

    @property
    def n_samples(self) -> int:
        return int(self.f.size)

    @property
    def dt(self) -> float:
        """Median sampling interval, seconds."""
        return float(np.median(np.diff(self.t))) if self.t.size > 1 else float("nan")

    @property
    def fs(self) -> float:
        """Sampling rate, Hz."""
        dt = self.dt
        return float("nan") if not dt else 1.0 / dt

    @property
    def duration(self) -> float:
        """Duration from the stored time base. Zero when that time base is broken."""
        return float(self.t[-1] - self.t[0]) if self.t.size else float("nan")

    def effective_duration(self, assumed_fs: float = 100.0) -> float:
        """Duration to analyse by.

        Falls back to sample count / ``assumed_fs`` when the stored time base is
        unusable, so that a trace with a broken time row is still analysed
        instead of silently yielding no stimuli. The QC flag is raised either
        way, so the substitution is always visible in ``reports/qc.csv``.
        """
        if self.time_base_is_valid():
            return self.duration
        return float(max(self.n_samples - 1, 0)) / assumed_fs

    def signal_digest(self) -> str:
        """SHA-1 of the signal bytes. Equal digests mean byte-identical traces."""
        return hashlib.sha1(np.ascontiguousarray(self.f, dtype=np.float64).tobytes()).hexdigest()

    def time_base_is_valid(self) -> bool:
        """False when the stored time row is unusable (e.g. all zeros)."""
        if self.t.size < 2:
            return False
        d = np.diff(self.t)
        return bool(np.all(d > 0) and np.ptp(d) < 1e-6 * max(1.0, abs(self.dt)))

    def reconstructed_time(self, fs: float) -> np.ndarray:
        """A clean time base at ``fs`` Hz, for traces whose stored one is broken."""
        return np.arange(self.n_samples, dtype=np.float64) / fs

    def stim_times(
        self, assume_regular_grid: bool = True, assumed_fs: float = 100.0
    ) -> tuple[float, ...]:
        """Stimulus onsets for this trace, inferred from its duration.

        The archive note gives two protocols: 5 stimuli (~120 s recordings) and
        10 stimuli (~220 s). Recordings that match neither get an empty tuple --
        those are spontaneous-activity or calibration recordings.

        Uses :meth:`effective_duration`, so a trace whose stored time row is
        broken still resolves to the right protocol.
        """
        five = STIM_TIMES_5 if assume_regular_grid else STIM_TIMES_5_AS_WRITTEN
        last_five, last_ten = five[-1], STIM_TIMES_10[-1]
        duration = self.effective_duration(assumed_fs)
        if last_ten + 15.0 <= duration:
            return STIM_TIMES_10
        if last_five + 15.0 <= duration:
            return five
        return ()


def iter_mat_files(archive_root: str) -> Iterator[str]:
    """Yield every ``.mat`` path under ``archive_root``, relative, sorted, skipping macOS cruft."""
    hits: list[str] = []
    for dirpath, dirnames, filenames in os.walk(archive_root):
        dirnames[:] = [d for d in dirnames if d != "__MACOSX"]
        for fn in filenames:
            if fn.endswith(".mat") and not fn.startswith("._"):
                hits.append(os.path.relpath(os.path.join(dirpath, fn), archive_root))
    yield from sorted(hits)


def _sort_fdata_keys(keys: list[str]) -> list[str]:
    def order(k: str) -> tuple[int, str]:
        m = _FDATA_RE.match(k)
        return (int(m.group(1)) if m and m.group(1) else 0, k)

    return sorted(keys, key=order)


def load_file(archive_root: str, rel_path: str) -> list[Trace]:
    """Load every dish trace in one ``.mat`` file, in ``fdata`` order.

    Variables that are not 2 x N float arrays are skipped: a few files in the
    archive hold transducer calibration data in other shapes.
    """
    mat = sio.loadmat(os.path.join(archive_root, rel_path))
    keys = [k for k in mat if not k.startswith("__")]
    traces: list[Trace] = []
    for k in _sort_fdata_keys(keys):
        v = mat[k]
        if not (isinstance(v, np.ndarray) and v.ndim == 2 and v.shape[0] == 2 and v.shape[1] > 1):
            continue
        if v.dtype.kind not in "fiu":
            continue
        arr = v.astype(np.float64)
        traces.append(
            Trace(
                source_file=rel_path.replace(os.sep, "/"),
                variable=k,
                t=arr[TIME_ROW].copy(),
                f=arr[SIGNAL_ROW].copy(),
            )
        )
    return traces


def load_archive(archive_root: str) -> list[Trace]:
    """Load every dish trace in the archive."""
    out: list[Trace] = []
    for rel in iter_mat_files(archive_root):
        out.extend(load_file(archive_root, rel))
    return out
