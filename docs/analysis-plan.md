# Analysis plan

**Status:** Day 1 deliverable. Written *after* inventorying the archive
(`docs/data-inventory.md`), so the hypotheses below are scoped to measurements
that exist.

## 0. The question

> How do you tell a genuinely effective sonogenetic actuator from one that
> merely raises excitability or produces a larger calcium signal?

> **Corrected on Day 2.** This section originally claimed the archive contains
> no engineered actuator. That was wrong. **Fig 7 is a sonogenetic actuator
> experiment** — hSyn-driven overexpression of TRPC1, TRPP2 and TRPM4 at six
> ultrasound intensities against matched wild-type controls, with TRPV1
> overexpression as a negative control in Fig S11. The paper's own conclusion is
> that overexpression of these channels "can be used to sensitize neurons to
> this form of stimulation". See `docs/reproduction.md` section 2. The paragraph
> below is kept as written for the record; read it as applying to Fig 1-6, the
> loss-of-function half of the paper.

Yoo et al. (2022) is not a sonogenetics paper — it has no engineered actuator.
It is a **mechanism** paper: CRISPR knock-downs and pharmacology dissecting how
wild-type cortical neurons respond to focused ultrasound, plus one
overexpression control (TRPV1, Fig S11).

That makes it the right place to start anyway, and it is worth being explicit
why, because it reframes the project. A knock-down that *reduces* the ultrasound
response identifies a channel on the transduction path. An actuator is a channel
you *add* to put that path under genetic control. The two are the same
measurement read in opposite directions, against the same wild-type baseline.
So the archive's real value here is as the **reference distribution**: what the
response amplitude, latency, recovery, repeatability and dish-to-dish spread of
an *unengineered* cortical neuron population look like under this stimulus. You
cannot say an actuator is selective or well-behaved without that.

The deliverable is therefore a characterisation pipeline validated on
wild-type and loss-of-function data, plus a quantitative baseline against which
a gain-of-function construct would be judged — not a claim about any actuator
the archive does not contain.

## 1. What the archive can and cannot answer

| | |
|---|---|
| **Unit of observation** | the dish (50–300 cells, pre-averaged) |
| **Distinct dishes** | 422 |
| **Hierarchy available** | stimulus-repeat → dish. **Not** cell, **not** prep/day. |
| **Dose axis** | yes, two: intensity (Fig 1d, Fig 7) and pulse duration (Fig 1e) |
| **Paired designs** | yes: before/during/after (Fig 2j, 3a–b, 4b–c), and intensity-matched controls (Fig 7) |

### Metric feasibility

Of the ten metrics in the brief, scoped against what is actually in the files:

| Metric | Feasible? | Notes |
|---|---|---|
| Response amplitude | **yes** | peak ΔF/F and AUC over 0–5 s post-onset, baselined on the 500 ms pre-onset window (the paper's own definition, Methods) |
| Activation threshold | **yes, Fig 1d and Fig 7 only** | 5–6 intensity points per dish-group; fit per condition, not per dish, because dish identity across intensity files is unrecoverable (§3) |
| Response latency | **yes** | paper uses 4-parameter logistic fit, onset at 0.2% rise. At 100 Hz, resolution is 10 ms; we will report latency with a bootstrap CI and cross-check the sigmoid fit against a simpler threshold-crossing estimator |
| Recovery time | **yes** | decay to 1/e and to baseline+2SD, per stimulus |
| Response probability | **partly** | *not* per cell — the dish average cannot yield a responder fraction. Only "did this dish respond to this stimulus", a 5- or 10-trial Bernoulli per dish |
| Baseline activity | **yes** | pre-stimulus 19 s window on every record, plus the dedicated spontaneous-activity records (Fig S5e, S6b, S9c–d) — but see the Fig S5e duplication defect |
| Selectivity | **no** | requires engineered vs non-engineered cells in the same field. Not in this archive. Deferred to the prospective experiment. |
| Repeatability | **yes — and under-exploited** | 5 or 10 successive stimuli per dish. The paper collapses these into a single AUC; the trial-by-trial structure is intact in every trace |
| Cell-to-cell variability | **NO** | single-cell layer discarded before deposition |
| Batch-to-batch variability | **NO** | no prep, animal or date identifiers |

## 2. Verdict on the three proposed hypotheses

### Hypothesis 1 — "population averages conceal functional heterogeneity"

**Not testable on this archive. Do not attempt it.**

Every trace *is* a population average over 50–300 cells. There is no
within-dish distribution to recover, no responder fraction, no subset
structure. Any "heterogeneity" analysis run on these files would be measuring
variability *between dish averages*, which is a different and much smaller
quantity, and presenting it as cell-level heterogeneity would be exactly the
kind of overclaim this project is meant to avoid.

H1 is a good hypothesis and the wrong dataset. It survives as the primary
motivation for the prospective experiment (Day 6), where per-cell segmentation
is a design requirement rather than a hope.

### Hypothesis 2 — "greater sensitivity ≠ better functional performance"

**Testable, and the strongest fit.** Fig 7 gives amplitude at six intensities
with matched controls for three knock-downs; every trace additionally yields
latency, recovery and baseline activity. So we can ask directly whether
amplitude, threshold, latency, recovery and spontaneous activity move together
or trade off across 422 dishes — and whether a manipulation that shifts the
dose–response curve also degrades kinetics.

The paper itself reports one such trade-off in passing (Discussion: TRPM4
knock-down "greatly accelerated the response kinetics" while reducing
amplitude) without quantifying it. That is the thread to pull.

### Hypothesis 3 — "advantages shrink once biological variability is modelled"

**Not testable as stated — and this is the single most important finding of
Day 1.** The archive records no prep, animal or date identifier, and cells are
pre-averaged. Both levels of the intended hierarchy are gone. A
cell-within-culture mixed model cannot be fitted; a `dish` random intercept
would be a random effect with exactly one observation per level, which is not a
model, it is a reparameterisation.

But the *concern* behind H3 is not only live, it is sharper than expected, and
it can be addressed without the missing IDs. Yoo et al.'s Methods state:

> "Variations in overall response amplitude arise due to the use of different
> neuronal preps on different experimental days … For each test condition, we
> therefore included a matching control from the same neuronal preparation. In
> some cases, we were able to run multiple conditions together on the same
> experimental day, in which case they shared a control."

So the design is **prep-matched and partly control-shared**, while the reported
analyses are overwhelmingly **unpaired two-sample *t*-tests** treating dishes as
independent. Two consequences follow, and both are checkable:

1. **The comparisons are not independent of each other.** §5 of the inventory
   shows one set of 7 control dishes serving the TRPP1, TRPP2 and TRPM4
   comparisons identically, 5 of them also serving the non-targeting control.
   The five knock-down panels of Fig 5 and Fig 6b are therefore not five
   independent tests; they share a denominator. Fig 5h, which ranks "relative
   contribution of each channel" by normalised ΔΔF across these panels, inherits
   fully correlated control error. **Test:** recompute each knock-down effect
   and its CI, then recompute Fig 5h's ranking with the control covariance
   propagated by a cluster bootstrap that resamples *control sets*, not dishes.
   Prediction: the point estimates hold; the channel *ranking* becomes much less
   certain than the panel-by-panel p-values suggest.

2. **Effective n is below nominal n in specific panels.** Fig 6b (TRPM4,
   p = 0.0024) has 11 unique dishes, not 12. Fig 4d has 4 stored where 3 were
   published. **Test:** recompute every published comparison on unique dishes
   only, and report how far each p-value and effect size moves. This is a
   sensitivity analysis, not an accusation — the point is to show which
   conclusions are robust to the deposit's bookkeeping and which are not.

**The honest hierarchical model this archive supports is
stimulus-repeat-within-dish**, not cell-within-culture. Each dish contributes
5 or 10 successive responses. That gives a real two-level structure with real
replication at both levels, and it tests something the paper does not examine
at all: whether the response is stable across repeated stimulation, and how much
of the apparent dish-to-dish spread is actually trial-to-trial noise within a
dish. We will fit a variance-components model
(`response ~ condition + (1 | dish)`, trials nested in dish) and report the
intraclass correlation. If between-dish variance dominates, the paper's
dish-level n is the right unit and its inference is conservative; if
trial-level variance dominates, the single-AUC-per-dish summary is throwing
away most of the information.

**Recommendation to carry into Day 2:** replace H3 with the version above, and
state plainly in the final report that cell- and culture-level variance cannot
be separated from this deposit. Asking the authors for the per-cell NeuroCa
output and the prep/date table is a cheap, high-value request and should be the
project's one outbound ask.

## 3. A negative result worth recording

Before accepting that prep grouping is unrecoverable, we tested whether dish
identity could be fingerprinted from the data: if the Fig 7 intensity series
re-stimulated the *same* dishes at 0→15 W/cm², their pre-stimulus baselines
should match across intensity files.

Pre-stimulus baseline correlation (5–19 s window) gives no clean assignment.
Best-match correlations within `Fig7/C1`, `Fig7/M4` and `Fig7/P2` are moderate
and many-to-one — several dishes in file A map to the *same* dish in file B,
which a true permutation cannot do. A handful of pairs correlate at r > 0.94,
which suggests genuine near-duplicates worth a separate near-duplicate audit,
but the method does not identify dishes. Most likely the baseline is dominated
by shared spontaneous network activity rather than by dish-specific character.

**Conclusion: whether Fig 7 is a repeated-measures or an independent-groups
design is not determinable from the deposit.** We therefore analyse it as
independent groups (the conservative reading, matching the published unpaired
tests) and state the ambiguity. This also closes off per-dish threshold fitting:
thresholds are fitted per condition.

## 4. Pipeline design

```
src/sonochar/
  archive.py    # load the deposit; Trace objects; stimulus timing     [done]
  audit.py      # replicate structure, duplicates, QC, published-n     [done]
  metrics.py    # per-stimulus amplitude, latency, recovery, AUC       [Day 2]
  baseline.py   # spontaneous activity, drift, SNR                     [Day 2]
  doseresp.py   # intensity-response fits, threshold estimation        [Day 3]
  stats.py      # cluster bootstrap, variance components, sensitivity  [Day 3-4]
```

Design commitments:

- **Every metric is computed per stimulus, not per dish.** Dish-level summaries
  are built by aggregation, so the trial structure stays available.
- **The paper's own definitions are implemented first** (AUC over 0–5 s against
  a 500 ms pre-onset baseline; sigmoid-fit latency at 0.2% rise) so that
  reproduction is a real check, then alternatives are compared against them.
- **QC flags propagate.** A dish excluded by QC is reported, never silently
  dropped; every figure states n before and after exclusion.
- **Measured, assumed and simulated are kept separate** in both code and prose.
  Nothing in this repository will generate synthetic traces that could be
  mistaken for data.

## 5. Day 2 plan — reproduce before extending

Reproduction targets, in order, each with a pass criterion stated in advance:

1. **Fig 1d** intensity–response and **Fig 1e** pulse-duration–response. Pass if
   the one-way ANOVA reaches p < 0.0001 for both and the condition means fall
   within 10% of the published bar heights. Fig 1e is expected to miss n
   (PD200 has 3 dishes, not 4).
2. **Fig 1g, 1h** onset time and time to peak. Pass if ANOVA p is within an
   order of magnitude of the published 0.0117 and 0.0190 — this is the weakest
   published result and the one most sensitive to how latency is defined, which
   is exactly why it is a good test of the latency estimator.
3. **Fig 5c–g, 6b–c** knock-down effects. Pass if each t-test reproduces the
   published p-value to within rounding, on nominal n. Then repeat on unique n
   and report the shift.
4. **Fig 7** intensity × knock-down. Pass if the per-intensity significance
   pattern matches the legend.

Failing a reproduction target is an acceptable outcome and will be reported as
such, with the discrepancy traced to a specific definitional choice rather than
smoothed over.

## 6. Risks

| Risk | Mitigation |
|---|---|
| Reproduction fails because AUC/baseline conventions are ambiguous | implement the Methods definition literally first; report sensitivity to window choice rather than tuning to match the figure |
| Trial-level analysis finds nothing (responses are stable) | that is a publishable negative result and still validates the dish as the unit |
| Scope creep into Duque 2022 / Cadoni 2023 | hold until a defensible result exists on this archive, per the brief |
| Over-reading the duplicate findings | already bounded in `docs/data-inventory.md` §5; the claim is about the deposit, not the published analysis |
