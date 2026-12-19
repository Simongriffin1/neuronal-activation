# What distinguishes a sonogenetic actuator from a louder calcium signal

**An independent re-analysis of Yoo et al. (2022),** *Nat Commun* **13:493.**
Day 6 deliverable. Every number below is computed from the deposited source
data by the code in this repository; nothing is transcribed from the figures
except the published values used as reproduction targets, which are marked as
such.

---

## Summary

Three ultrasound-responsive channels — TRPC1, TRPP2 and TRPM4 — were
overexpressed in cultured cortical neurons and stimulated with focused
ultrasound at six intensities against matched wild-type controls. Re-analysing
the 422 deposited dish recordings:

1. **Overexpression raises response amplitude ~2× and does not raise per-trial
   reliability.** Amplitude 1.95× (log-ratio, p = 3.3 × 10⁻⁵); change in the
   fraction of stimuli producing a time-locked response +0.015, bounded to
   [−0.080, +0.110]. This is an informative null, not an underpowered one, and
   it is the central result of the re-analysis. In five of fifteen
   construct × intensity pairs amplitude rose while reliability fell; two of
   those are individually significant.
2. **The obvious responder criterion is unusable on this preparation.** "Peak
   in the 5 s window exceeds baseline + 3 SD" calls 57% of *sham* stimuli
   responses. Requiring the excursion to be sustained for 150 ms gives 44%. A
   time-locked test against windows drawn from the same dish's own recording
   gives 7%, against a nominal 5%. Every response-probability number in this
   report uses the third rule.
3. **The published ranking of channel contributions (Fig 5h) is not supported
   by its own data.** One set of seven control dishes serves the TRPP1, TRPP2
   and TRPM4 comparisons identically. Propagating that correlation, the three
   effects are −0.43, −0.45 and −0.47 with overlapping intervals, and the
   published order is reproduced 22% of the time against 17% from chance. Each
   channel individually *is* on the pathway — the paper's main claim stands.
4. **Kinetic claims from this archive cannot be defended.** Latency runs later
   in dishes with noisier baselines (ρ = +0.33). I expected that to be an
   artefact of my own 3-SD threshold estimator; building a noise-independent
   estimator, validating it against synthetic ground truth, and re-running shows
   the association survives nearly unchanged (ρ = +0.32). Meanwhile the
   overexpression arms are systematically noisier than their controls
   (mean baseline SD 1.72 vs 1.21, higher in 14 of 18 pairs, paired p = 0.0017),
   so the arms being compared differ in the variable that predicts latency.
5. **Dose–response does not saturate by 15 W/cm².** No construct has an
   identifiable I₅₀; detection thresholds all bracket 3–6 W/cm². Sensitivity
   cannot be reported as an EC₅₀ from these experiments.

**What this means for actuator engineering.** The property that matters for an
actuator — does a stimulus reliably produce a response — is not the property
these experiments were designed to report, and the two are dissociated in the
data. Selecting constructs on response magnitude, which is what nearly every
panel in this literature reports, would not distinguish a construct that
improves reliability from one that degrades it.

---

## 1. The question, and why the published analysis cannot answer it

A sonogenetic actuator is useful if delivering a stimulus reliably produces the
intended neural event. The standard readout — mean ΔF/F or area under the curve
across a dish — measures how large the calcium signal is when it occurs. Three
things can raise it without the actuator being better:

- the construct amplifies a response that would have occurred anyway;
- the construct raises baseline excitability, so spontaneous events inside the
  analysis window are counted as responses;
- the detection rule counts noise, and a louder preparation trips it more often.

Separating these requires per-trial response detection with a defensible null,
which the published analysis does not report. That is the gap this re-analysis
fills.

## 2. Data

Source: Supplementary Data of Yoo et al. (2022), 192 MB,
`41467_2022_28040_MOESM6_ESM.zip`, sha256 `0eeb1b71…66685d`, retrieved from the
[CaltechAUTHORS record](https://authors.library.caltech.edu/records/72vgc-kv512)
on 2026-12-18 under CC BY 4.0. Pinned in `data/raw/CHECKSUMS.txt`; not
redistributed here.

111 `.mat` files, one per condition; each `fdata<i>` is one dish, a 2 × N array
of time and dish-averaged GCaMP6f ΔF/F in percent at 100 Hz, with 5 or 10
ultrasound stimuli at 20 s intervals. 494 stored traces resolve to **422
distinct** dish recordings. Figure 7 — hSyn-driven overexpression of TRPC1,
TRPP2 and TRPM4 at six intensities with matched controls, 160 dishes — is the
gain-of-function half and the part relevant to actuator performance; Figures 1–6
are the loss-of-function half.

**What the deposit cannot answer, at any sample size** (`docs/data-inventory.md`):

| | |
|---|---|
| Cell-to-cell heterogeneity | Every trace is an average over 50–300 cell bodies; the single-cell layer was discarded before deposition. |
| Culture-to-culture variance | No preparation, animal or date identifiers, although the Methods state that amplitude varies by preparation and day. |
| Whether the intensity series is repeated measures | Baseline-correlation fingerprinting does not identify dishes across files (many-to-one matches). Analysed as independent groups. |

Two of the three hypotheses this project set out with were therefore not
testable as stated, and were replaced rather than approximated: the surviving
hierarchy is stimulus-repeat within dish, plus the propagation of shared
control structure (§5).

**Replicate structure recovered from the bytes**, because the metadata does not
state it: 41 duplicate groups covering 113 traces; `FigS10` is a byte-identical
replot of Fig 6, not a replication; one control set of 7 dishes serves four
knock-down panels; `Fig6/b_crispr_m4/m4.mat` has 11 unique dishes behind a
nominal n = 12; `FigS5e`'s control and both cytochalasin D doses are the same
trace. n differs from the legend in 12 of 32 reproduction targets.

## 3. Methods

Pipeline in `src/sonochar/`, entry points in `scripts/`, 55 tests in `tests/`.
Both the paper's own definitions and a robust alternative are implemented side
by side, so that a reproduction is a check rather than a curve-fit:

- **Amplitude** — AUC over 0–5 s after onset against a 500 ms pre-onset
  baseline (the paper's definition).
- **Response detection** — a 5 s window is compared against the distribution of
  equally long windows drawn from the same dish, at least one window-length
  clear of any stimulus. Reported as the fraction of stimuli with p < 0.05
  against that null (`sonochar.detect`).
- **Latency** — two estimators: first sustained crossing of baseline + 3 SD, and
  (new on Day 6) first crossing of 20% of the trial's own peak, which does not
  scale with the dish's noise.
- **Aggregation** — the Methods do not say whether a dish's value is the first
  stimulus or the mean of all five. Both are implemented. **The mean rule is
  what reproduces the paper**, and the choice flips the verdict on 13 of 23
  reproduction targets (`docs/reproduction.md`). This is the single most
  consequential undocumented decision in the archive.
- **Inference** — dish-level tests, with cluster bootstrap over dishes
  (10,000 replicates) for intervals.

Three pipeline bugs found by synthetic fixtures with known ground truth, all
fixed with regression tests: a dish with an all-zero time row was silently
dropped; the within-dish null pool was contaminated by the responses it was a
null for; latency could be set by a single noise sample.

## 4. Reproduction

32 published statistics were re-derived from the deposit, 23 of which carry a
p-value in the legend: **15 PASS, 3 reproduce in direction only, 5 FAIL**
(`docs/reproduction.md`). The substance of the paper holds. The failures
cluster where the analysis convention is undocumented, not where the biology is
claimed.

Two remain unresolved and are carried here rather than quietly dropped:

1. **Fig 6c** (TTA-P2, published p = 0.0331) reproduces under no documented
   convention; ours is 0.18. Its control file is byte-identical to the Fig 4f
   GsMTx4 control.
2. **The Fig 7 TRPM4 series is non-monotonic in the deposit** — significant at 6
   and 9 W/cm², absent at 12 (ours 0.481 vs published 0.0114), and it passes at
   12 only under the first-stimulus rule. That suggests Fig 7 was aggregated
   differently from Figs 5–6, which I cannot verify from the deposit. The
   authors were contacted and have not responded; the analysis proceeds without
   their input and says so wherever it matters.

The TRPM4 knock-down result survives the duplicated dish: p = 0.0047 → 0.0076 on
11 unique dishes.

## 5. Results

### 5.1 The detection rule is the result

| Rule | Sham stimuli called responses |
|---|---|
| peak > baseline + 3 SD | **0.57** |
| plus ≥ 150 ms sustained | 0.44 |
| time-locked vs within-dish null | **0.07** (nominal 0.05) |

Two compounding causes. Comparing the maximum of ~500 samples against a 3σ bound
is not a 3σ test — on pure Gaussian noise it fires about 48% of the time, which
a unit test demonstrates directly. And these cultures burst spontaneously
several times a minute, so a 5 s window placed anywhere often contains a real
transient unrelated to the stimulus. No amplitude threshold fixes the second
cause; only time-locking does.

All three rules rise with intensity, so all three see the real effect. What
separates them is the floor: a response probability quoted under the naive rule
sits on top of a 57% false-positive rate that varies with how much the culture
bursts, so it cannot be compared across preparations.

### 5.2 Amplitude and reliability are dissociated — the headline result

Pooled over 15 construct × intensity pairs above sham, cluster bootstrap over
dishes:

| | |
|---|---|
| amplitude change | **1.95×** (log-ratio, p = 3.3 × 10⁻⁵) |
| reliability change | **+0.015**, 95% CI [−0.080, +0.110] (p = 0.77) |
| pairs with amplitude up, reliability down | 5 / 15 |

The reliability interval is the point. It is tight enough to exclude anything
but a small change in either direction, against a certain doubling of amplitude.
Two conditions show reliability significantly *worse* (TRPP2 and TRPM4, both at
12 W/cm², −0.30 and −0.32) and one significantly better (TRPM4 at 6 W/cm²,
+0.36). I do not read the individual conditions as established — 15 tests
without multiplicity correction on 3–5 dishes each — but the dissociation runs
in both directions, which is hard to explain as a measurement artefact of one
sign.

**Interpretation.** These constructs amplify a response that is already
occurring. They make the calcium transient larger when the neuron responds; on
this evidence they do not make the neuron more likely to respond to a given
stimulus.

### 5.3 The channels cannot be ranked

Resampling the shared seven-dish control **once per replicate** and reusing it
across the panels that actually share it:

| Panel | log-ratio vs control [95% CI] | P(rank 1) |
|---|---|---|
| TRPM4 KD | −0.467 [−0.739, −0.214] | 0.42 |
| TRPP2 KD | −0.449 [−0.712, −0.222] | 0.33 |
| TRPP1 KD | −0.429 [−0.657, −0.206] | 0.25 |

Probability the published rank order is reproduced: **0.22**, against 0.167 from
chance. All three intervals exclude zero, so each channel is on the pathway;
they cannot be ordered. This is a structural consequence of the shared
denominator, not an error in any one panel.

### 5.4 Sensitivity cannot be expressed as an EC₅₀

No construct's dose–response saturates by 15 W/cm². Bootstrapping the Hill fit
puts I₅₀ outside the tested range in 29–90% of replicates depending on
construct. Detection thresholds — the lowest intensity at which the construct
arm separates from its control — bracket **3–6 W/cm² for all three**. Any
sensitivity comparison between these constructs is therefore a comparison of
two numbers that the experiment did not resolve.

### 5.5 Kinetics: a prediction of mine that did not hold

Day 4 found latency associated with baseline noise (ρ = +0.33, p = 1.7 × 10⁻⁵)
and attributed it partly to my own estimator: a 3-SD threshold scales with the
dish's noise, so a noisier dish takes longer to cross it. That is a testable
claim, and Day 6 tested it.

A noise-independent estimator was added (`onset_frac`: first crossing of 20% of
the trial's own peak, on a 100 ms moving average). On synthetic traces with a
known 0.75 s onset it is flat across a 15-fold noise range while the 3-SD
estimator drifts by a quarter of a second:

| nominal SNR | fractional onset | 3-SD onset |
|---|---|---|
| 100 | 0.774 s | 0.758 s |
| 20 | 0.779 s | 0.784 s |
| 10 | 0.785 s | 0.832 s |
| 6.7 | 0.791 s | 0.990 s |

So the estimator does what it was built to do. Re-run on the 160 Fig 7 dishes,
the association barely moves:

| Estimator | ρ(latency, baseline SD) | p |
|---|---|---|
| 3-SD threshold | +0.334 | 1.7 × 10⁻⁵ |
| 20% of peak | **+0.323** | 3.4 × 10⁻⁵ |

and it survives partialling out SNR (ρ = +0.28, p = 3.5 × 10⁻⁴). **My Day 4
attribution was wrong.** The association is a property of these recordings, not
of the estimator: dishes with noisier baselines genuinely respond later.

That makes the problem worse rather than better, because the arms being compared
are not matched on the variable that predicts latency. Across the 18 Fig 7
pairs, the overexpression arm has the noisier baseline in 14, mean robust SD
1.72 vs 1.21 (paired p = 0.0017), median ratio 1.39 — while peak-to-peak
baseline excursion is unchanged (20.3 vs 20.0) and spontaneous event rate shows
no clear difference. For completeness: under *either* estimator, no
construct-vs-control onset comparison in Fig 7 reaches p < 0.05, and the
smallest p-values run in the direction of the construct being *slower*.

**Conclusion: no kinetic claim should be made from this archive**, including
Fig 7f's sub-100 ms TRPM4 onset. Recovery is separately confounded by
spontaneous rate (ρ = −0.32) with no equivalent fix — a dish that bursts often
appears to recover faster because activity returns to a higher floor.

### 5.6 A baseline signature the summary statistics miss

The paper reports "no or minor effects" of overexpression on baseline
excitability, and the event-rate data are consistent with that. But the robust
baseline SD is higher in the construct arm in 14 of 18 pairs (paired
p = 0.0027) with peak-to-peak excursion unchanged. Something about these
constructs raises the baseline noise floor without changing the size of
spontaneous events. On a dish average this is as far as the question can be
taken — a population mean cannot distinguish "every cell is slightly noisier"
from "a few cells are much noisier" — which is precisely the blind spot that
motivates per-cell recording in the next experiment. Treat it as exploratory:
one test, three constructs, 3–5 dishes per arm.

## 6. Corrections made during the work

Logged because an overstated claim corrected on Day 4 is cheaper than one
carried into a job application.

| Claim | Day made | Status |
|---|---|---|
| Fig 7 is not the actuator experiment | 1 | **wrong**; corrected Day 2. Fig 7 is the gain-of-function core. |
| The trial layer carries ~3.7× untapped power (ICC 0.088) | 3 | **retracted** Day 4. Pooled ICC absorbed between-condition spread; within condition the median ICC is 0.000, the dish random intercept is singular, and trial-level clustering buys ~5% and nothing after a small-cluster correction. **The dish-level t-test is right and the paper's dish-level n is defensible.** |
| The latency/noise association is partly my estimator's fault | 4 | **not supported** Day 6 (§5.5). It survives a noise-independent estimator. |

Each was corrected in place in the document that made it, with the original
visible, rather than silently edited.

## 7. Limitations

- Dish averages only; no per-cell data, so responder fractions and functional
  subpopulations are unrecoverable.
- No preparation or date identifiers, so cell-level and culture-level variance
  cannot be separated and no batch effect can be estimated.
- 3–5 dishes per Fig 7 condition. The pooled analyses are adequately powered;
  no individual condition is.
- One aggregation convention had to be inferred from which choice reproduces the
  published values (§3). That is a reasonable inference, not a documented fact.
- The time-locked null assumes the inter-stimulus periods are representative of
  the pre-stimulus state. If ultrasound has effects lasting beyond 10 s, the
  null is slightly conservative — which would make the 7% sham rate an
  overestimate, not an underestimate.
- Reproduction targets were hand-transcribed from figure legends.

## 8. Reproducing this

```bash
pip install -r requirements.txt
# fetch and verify the archive, see README
python scripts/run_audit.py            "archive/Raw D_NatC_averaged" --out reports
python scripts/run_reproduction.py     "archive/Raw D_NatC_averaged" --out reports
python scripts/run_characterization.py "archive/Raw D_NatC_averaged" --out reports
python scripts/run_hypothesis_tests.py "archive/Raw D_NatC_averaged" --out reports
python scripts/run_latency_check.py    "archive/Raw D_NatC_averaged" --out reports
python scripts/export_app_data.py      "archive/Raw D_NatC_averaged" --out app
python scripts/run_power.py
python -m pytest tests -q
```

Interactive version of every figure here, including the per-dish recordings:
<https://claude.ai/artifact/KdxHaqgjJ2wBEW8ApoUtFB>.

The experiment these results imply is specified in
[`next-experiment.md`](next-experiment.md).
