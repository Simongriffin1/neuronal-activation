# neuronal-activation

Quantitative characterization of sonogenetic actuator performance, built on
publicly available experimental data.

**Current state: Day 3 complete — independent characterisation and QC methods.** Nothing in this repository contains synthetic or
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
- [`docs/reproduction.md`](docs/reproduction.md) — 32 published statistics
  recomputed from source data: what reproduced, what did not, and why
- [`docs/characterization.md`](docs/characterization.md) — the first results
  this project measures that the paper does not

## Findings so far

### Day 1 — what the archive can answer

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

### Day 2 — reproduction

6. **Fig 7 is a sonogenetic actuator experiment** — overexpression of TRPC1,
   TRPP2 and TRPM4 across six ultrasound intensities with matched controls. This
   corrects the Day 1 claim that the archive holds no engineered actuator, and
   it makes Fig 7 the dataset the rest of the project is built on.
7. **The substance reproduces.** 15 of 23 published statistics pass outright,
   3 more in direction. Every loss-of-function conclusion holds, and the TRPM4
   knock-down result survives removal of the duplicated trace (p 0.0047 → 0.0076).
8. **The paper's most consequential analytical choice is undocumented.** Whether
   a dish's value is its first stimulus or the mean over five flips the verdict
   on 13 of 23 targets. Averaging is the reading that reproduces the paper.
9. **The published onset-time criterion is unusable as written** — read
   literally it places response onset *before* the stimulus.
10. **Two discrepancies stand unresolved:** Fig 6c's paired t-test cannot be
    reproduced under any documented convention, and the Fig 7 TRPM4 series is
    non-monotonic in the deposit.

### Day 3 — independent characterisation

11. **The standard responder criterion is unusable here.** "Peak exceeds
    baseline + 3 SD" flags 57% of *0 W/cm² sham* stimuli as responses — part
    multiple-comparisons artefact, part spontaneous bursting. A time-locked test
    against a within-dish null brings that to 0.07, and only then does a
    dose-response in response probability become visible at all.
12. **91% of the variance is trial-to-trial, not dish-to-dish** (ICC = 0.088
    over 160 dishes and 800 stimulus repeats). The one-value-per-dish summary
    discards the layer where almost all the variability lives, and this is why
    averaging over stimuli was load-bearing in Day 2.
13. **Doubling the response does not make it more reliable.** The constructs
    raise amplitude 2.18× on average while changing per-trial reliability by
    +0.015; in 5 of 15 construct × intensity pairs amplitude rose as
    reliability fell. First support for Hypothesis 2; formal test is Day 4.
14. **I50 is not identifiable for any construct** — no series saturates by
    15 W/cm², so actuator "sensitivity" cannot be quantified as an EC50 from
    these experiments.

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
python scripts/run_reproduction.py "archive/Raw D_NatC_averaged" --out reports
python -m pytest tests -q
```

## Data provenance and licence

Source data are the Supplementary Data of Yoo et al. (2022), distributed under
CC BY 4.0 and retrieved from the
[CaltechAUTHORS record](https://authors.library.caltech.edu/records/72vgc-kv512)
on 2026-12-18. The archive itself is not redistributed here; `data/raw/CHECKSUMS.txt`
pins the exact bytes this analysis was run against. Analysis code in this
repository is original.
