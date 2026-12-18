# neuronal-activation

Quantitative characterization of sonogenetic actuator performance, built on
publicly available experimental data.

**Current state: Day 1 complete — data inventory and analysis plan.**
No scientific results yet. Nothing in this repository contains synthetic or
simulated data.

## What this is

An independent re-analysis of the source data from
[Yoo et al. (2022), *Nat Commun* 13:493](https://doi.org/10.1038/s41467-022-28040-1)
(Shapiro lab), asking what distinguishes a genuinely effective ultrasound-
responsive actuator from one that merely produces a larger calcium signal.

Start here:

- [`docs/data-inventory.md`](docs/data-inventory.md) — what the archive
  contains, what metadata it lacks, and its replicate structure
- [`docs/analysis-plan.md`](docs/analysis-plan.md) — which questions the data
  can legitimately answer, and which of the project's hypotheses survive contact
  with it

## Day 1 findings

1. Every trace in the deposit is **dish-averaged** over 50–300 cells. The
   single-cell layer was discarded before deposition, so the proposed
   cell-heterogeneity hypothesis is not testable on this archive.
2. No culture, animal or date identifiers are deposited, so cell- and
   culture-level variance cannot be separated either. The archive supports a
   *stimulus-repeat-within-dish* hierarchy instead, which the paper does not
   analyse.
3. 494 stored traces resolve to **422 distinct dish recordings**. One set of 7
   control dishes serves the TRPP1, TRPP2 and TRPM4 comparisons identically, so
   those panels are not independent tests.
4. Six files disagree with the n printed in their figure legend; `Fig 6b`
   (TRPM4, p = 0.0024) contains 11 unique dishes behind a nominal n of 12.
5. In `FigS5/e_spon_cytoD/`, the control and both cytochalasin D doses are the
   identical trace — the deposited panel does not contain the comparison it is
   captioned as showing.

Each is reproducible from `scripts/run_audit.py`; the bounds on what they do and
do not imply are set out in `docs/data-inventory.md` §5.

## Layout

```
src/sonochar/   analysis library
scripts/        entry points
docs/           inventory, analysis plan
reports/        generated outputs (CSV/JSON), regenerable
data/raw/       checksums only; the 192 MB archive is not committed
tests/          unit tests
```

## Setup

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

curl -L -o MOESM6.zip \
  'https://authors.library.caltech.edu/records/72vgc-kv512/files/41467_2022_28040_MOESM6_ESM.zip?download=1'
sha256sum -c data/raw/CHECKSUMS.txt
unzip -q MOESM6.zip -d archive && rm -rf archive/__MACOSX

python scripts/run_audit.py "archive/Raw D_NatC_averaged" --out reports
python -m pytest tests -q
```

## Data provenance and licence

Source data are the Supplementary Data of Yoo et al. (2022), distributed under
CC BY 4.0 and retrieved from the
[CaltechAUTHORS record](https://authors.library.caltech.edu/records/72vgc-kv512)
on 2026-12-18. The archive itself is not redistributed here; `data/raw/CHECKSUMS.txt`
pins the exact bytes this analysis was run against. Analysis code in this
repository is original.
