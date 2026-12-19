# Prospective experiment: does a sonogenetic actuator improve reliability, or only amplitude?

Day 6 deliverable, following [`report.md`](report.md). Everything here is a
**proposal**: no data in this document are measured. Variance estimates used for
sizing come from the Yoo et al. archive and are labelled where they appear.

---

## 1. The hypothesis, stated so it can fail

> **H.** hSyn-driven overexpression of TRPC1, TRPP2 or TRPM4 increases the
> amplitude of the ultrasound-evoked calcium response without increasing the
> probability that a given stimulus evokes a response in a given cell.

**Prediction if true.** At matched intensity, construct cells show a ≥ 1.5×
larger evoked response with a change in per-trial response probability whose
95% interval is contained in [−0.10, +0.10].

**Prediction if false (the useful outcome).** Per-trial response probability
rises by ≥ 0.15 in construct cells, and the rise is not accounted for by baseline
excitability or by expression level.

**What would falsify the framing itself.** If, with per-cell resolution, the
population-average amplitude gain turns out to be carried by a small
high-expressing subpopulation whose *reliability* is also much higher, then
"amplitude and reliability are dissociated" is an artefact of averaging and the
whole re-analysis conclusion is wrong. This is the single most important
alternative, and it is the reason the design keeps single cells.

## 2. Why these specific design choices

Each follows from a failure mode identified in the archive (§ of `report.md`):

| Design feature | Because |
|---|---|
| Per-cell segmentation retained and deposited | §2 — dish averaging makes heterogeneity unrecoverable, and it is the main alternative explanation for the central result |
| Preparation, animal and date IDs recorded on every recording | §2 — batch variance cannot be estimated otherwise, and the Methods already say it is large |
| Intensities extended to 25 W/cm² | §5.4 — nothing saturates by 15, so no I₅₀ is identifiable |
| ≥ 20 stimuli per field, randomised intensity order | §5.2 — reliability is a per-trial quantity; 5 trials estimate it to ±0.22 by binomial noise alone |
| Baseline SD matched or covaried between arms | §5.5 — the construct arms in the archive are systematically noisier, and noise predicts latency |
| Sham (0 W/cm²) interleaved, not a separate session | §5.1 — the sham rate *is* the detector's false-positive rate and it must be measured in the same cultures |
| Independent control dishes per comparison | §5.3 — a shared control makes panels non-independent and rankings uninterpretable |
| Analysis plan and detection rule fixed before unblinding | §3 — one undocumented aggregation choice flips 13 of 23 published verdicts |

## 3. Model system

**Primary:** rat or mouse primary cortical neurons, DIV 14–18, on PDL-coated
glass-bottom dishes, same preparation as the published work so that the result
is comparable to it. GCaMP8m under hSyn (faster and more linear than GCaMP6f,
which matters because the claim is about per-trial detection, not amplitude).

**Why not start in vivo or in organoids.** The question is about the actuator's
transfer function at the cellular level. A preparation where single cells can be
followed across 20+ stimuli, and where expression can be measured in the same
cells, answers it with the fewest assumptions. In vivo follows only if the
in vitro reliability result is positive.

## 4. Groups

Construct delivered by AAV, matched titre, with expression quantified per cell
(§6):

| Arm | n fields | Purpose |
|---|---|---|
| TRPC1 OE | 24 | test arm |
| TRPP2 OE | 24 | test arm |
| TRPM4 OE | 24 | test arm |
| **GFP-only control** | 24 | expression-matched negative control; the published design's "wild type" does not control for AAV load |
| **TRPV1 OE** | 12 | published negative control, carried for comparability |
| **Untransduced** | 12 | detects an effect of transduction itself |

Fields are the randomisation unit; each field contributes 50–150 segmented
cells. Sizing in §8. Six intensities (0, 3, 6, 9, 15, 25 W/cm²) delivered to
every field in randomised order, 20 stimuli per intensity at 20 s intervals,
with the 0 W/cm² sham interleaved among them.

Minimum three independent culture preparations, with every arm represented in
every preparation (so that preparation is a crossed factor, not confounded with
arm). Dish-to-arm assignment randomised within preparation; the experimenter
acquiring and the analyst are blinded to arm via coded labels.

## 5. Controls

- **Sham, interleaved** — transducer energised at 0 W/cm², all other timing
  identical. Gives the per-session false-positive rate of the detection rule.
- **Transducer-off** — a subset of fields recorded with the transducer
  physically absent, to separate acoustic artefact from electrical artefact in
  the imaging path.
- **GFP-only** — controls for AAV load and for GCaMP expression differences.
- **TRPV1 OE** — a channel not expected to confer ultrasound sensitivity.
- **Positive control** — 30 mM KCl at the end of every recording. Any cell that
  does not respond to KCl is excluded as unhealthy before unblinding; this also
  normalises amplitude per cell (§6).
- **Acoustic calibration** — hydrophone measurement of the pressure field at the
  dish plane before and after each session, recorded with the data. Temperature
  logged continuously (a 1 °C rise changes both baseline and kinetics).

## 6. Readouts

**Primary.** Per-cell, per-stimulus response probability under the time-locked
rule: a 5 s window is compared against the distribution of equally long windows
from the same cell, at least one window-length clear of any stimulus
(`sonochar.detect`). The rule and its parameters are fixed in advance and
validated on the sham data before any arm is unblinded.

**Secondary.**
1. Response amplitude, AUC 0–5 s, normalised to that cell's KCl response.
2. Detection threshold: lowest intensity at which the arm separates from its
   GFP control.
3. I₅₀ from the Hill fit, reported **only if** the bootstrap places it inside the
   tested range in ≥ 80% of replicates — otherwise reported as a bound.
4. Onset latency by the fractional-of-peak estimator, with baseline SD as a
   covariate, reported only for cells whose SNR exceeds 10 (below that the
   estimator's bias is not negligible — `scripts/run_latency_check.py`).
5. Baseline: event rate, robust SD, peak-to-peak, measured in the inter-stimulus
   periods; the robust-SD difference seen in the archive (§5.6) is a
   pre-registered secondary question.

**Covariates measured per cell, not assumed.** Construct expression (mCherry or
HA tag intensity), GCaMP expression, soma area, baseline fluorescence, position
in the acoustic field. The first is essential: an amplitude gain that is just an
expression-level effect is a different claim from a channel effect.

**Not a readout.** Recovery time. It is confounded by spontaneous rate with no
estimator fix (§5.5), and nothing in this design resolves that.

## 7. Pre-specified success and failure criteria

Fixed before data collection; the analysis script is written and tested against
simulated data first.

| Outcome | Criterion |
|---|---|
| **H supported** | Amplitude ratio ≥ 1.5 with CI excluding 1, **and** reliability difference CI contained in [−0.10, +0.10], in ≥ 2 of 3 constructs |
| **H falsified** | Reliability difference ≥ +0.15 with CI excluding 0 in ≥ 1 construct, surviving adjustment for baseline rate and expression |
| **Inconclusive** | Reliability CI wider than ±0.15 — report as such, do not interpret the point estimate |
| **Design failure** | Sham false-positive rate > 0.10 under the pre-specified rule, or KCl exclusion > 20% of cells. Stop, fix the preparation or the rule, do not analyse arms |

## 8. Statistical analysis plan

**Unit of inference.** Field (dish), with cells nested inside and stimuli nested
inside cells. Primary model:

```
responded ~ arm * intensity + (1 | preparation) + (1 | field) + (1 | cell)
```

a mixed-effects logistic regression. Crucially, **the model is fitted and the
variance components reported even if some are estimated at zero** — the archive
taught that a zero dish-level component is itself a finding (`report.md` §6),
not a convergence failure to be worked around. If a component is singular it is
dropped and the reduced model is reported alongside.

Amplitude: the same structure on log AUC, with expression level as a covariate.
A pre-specified sensitivity analysis repeats both without the covariate.

**Multiplicity.** Three constructs × two primary endpoints = 6 pre-specified
tests, Holm-corrected. Intensity-by-intensity breakdowns are exploratory and
labelled as such.

**Power, from the archive's measured variance** (`scripts/run_power.py`,
`reports/power.json`). This is the part of the plan most likely to be got wrong
by analogy with the published n:

Between-dish SD of response probability, after subtracting the binomial noise
that 5 trials must produce, is **0.23** — large. Dish-level CV of mean AUC is
0.38. The two endpoints therefore need very different sample sizes:

| Endpoint | Effect | Dishes per arm for 80% power |
|---|---|---|
| Amplitude | 1.5× | **16** |
| Amplitude | 1.3× | 34 |
| Reliability | +0.20, 20 trials/dish | **28** |
| Reliability | +0.20, 5 trials/dish | 38 |
| Reliability | +0.15, 20 trials/dish | 46 |
| Reliability | +0.15, 5 trials/dish | 70 |

Two consequences. **An experiment sized for amplitude is badly underpowered for
reliability** — which is exactly the shape of the published design (n = 5), and
is why the archive can only bound the reliability effect by pooling 15
conditions. And **extra stimuli per dish help, but only to a point**: going from
5 to 20 trials cuts the required dishes by about a third, because the
between-dish component does not shrink with more trials. Per-cell resolution
does not rescue this either: cells within a field are not independent fields.

The design above (24 fields per construct arm, 20 stimuli per intensity) gives
~0.75 power for a +0.20 reliability difference and > 0.95 for a 1.5× amplitude
difference. **That asymmetry is deliberate and stated up front**: the experiment
is designed to put a tight bound on reliability, not to chase a small one. If
the pre-registered interval comes back wider than ±0.15, the honest report is
"inconclusive", and the next step is more preparations rather than more
stimuli.

## 9. Confounders and how each is handled

| Confounder | Handling |
|---|---|
| Spontaneous bursting inflating response counts | Time-locked null from the same cell; interleaved sham measures the residual rate |
| Baseline noise predicting latency (§5.5) | Baseline SD as a covariate; latency restricted to SNR > 10; arms compared within matched SD strata as a sensitivity analysis |
| Expression level differing between constructs | Measured per cell and modelled; constructs also compared within expression quartiles |
| Acoustic field inhomogeneity across the dish | Hydrophone map; cell position as a covariate; arms interleaved across dish positions |
| Photobleaching and repeated stimulation rundown | Randomised intensity order; stimulus index as a covariate; rundown reported |
| Preparation and day effects | Crossed design, random intercept, and the identifiers deposited |
| Temperature drift | Logged, and sessions with > 0.5 °C drift excluded by a pre-specified rule |
| Analyst degrees of freedom | Blinded coding, analysis script fixed and tested on simulated data before unblinding |

## 10. Decision tree

```
Sham false-positive rate under the fixed rule?
├─ > 0.10 ──> STOP. Detection rule or preparation is at fault. Fix, re-pilot.
└─ ≤ 0.10
   │
   └─ Amplitude ratio ≥ 1.5, CI excludes 1?
      ├─ No ──> The construct does not work in our hands. Check expression and
      │         acoustic calibration before concluding anything about the channel.
      └─ Yes
         │
         └─ Reliability difference
            ├─ CI inside [−0.10, +0.10] ──> H SUPPORTED. Amplification without
            │     reliability. Report; next question becomes *why* — is the
            │     limit upstream (mechanotransduction) or downstream (spike
            │     threshold)? Test with a direct depolarising comparison.
            ├─ CI excludes 0, positive, ≥ +0.15 ──> H FALSIFIED, and this is the
            │     result worth having. Check it is not expression or baseline
            │     rate; then take the best construct in vivo.
            ├─ CI excludes 0, negative ──> the construct makes the actuator
            │     *worse* per trial while looking better on the usual readout.
            │     Publish that; it is the strongest possible case for changing
            │     how this field reports actuator performance.
            └─ CI wider than ±0.15 ──> INCONCLUSIVE. Add preparations, not
                  stimuli (§8). Do not interpret the point estimate.
```

## 11. Feasibility

Three preparations × ~40 fields, 20 stimuli × 6 intensities per field, ≈ 25 min
per field including KCl. Roughly 10 recording days plus calibration, within one
rig's capacity over 6–8 weeks. The analysis pipeline already exists in this
repository and needs only the per-cell layer, which is a change to the
segmentation step rather than to the statistics.

**What is deposited.** Per-cell traces at native rate, segmentation masks,
expression images, hydrophone calibration, temperature logs, preparation and
date identifiers, and the analysis code — that is, every layer whose absence
limited this re-analysis.
