# Review round 7 — Reviewer #7, simulation design

**Angle.** Simulations answer whatever question their generator was built to answer. I want
to know whether these conclusions are properties of the procedures or properties of the
data-generating process, and whether the generator quietly favours the methods on trial.

---

## R7.1 (MAJOR) The generator draws exactly the distribution the procedures assume

**Finding.** `CohortSimulator._cohort_params` drew both the per-cohort coefficient
perturbation and the covariate mean shift from `rng.standard_normal`. A random-effects
prediction interval assumes $b_g \sim N(0,\tau^2)$; the naive $t$ prediction interval
assumes normal per-cohort estimates. **The simulation that validates these procedures draws
the very distribution they assume.** That is a partly self-fulfilling design, and the
simulation is one of the paper's two pillars (§3.3, §3.5, §3.8 all rest on it).

**Severity.** Major. A referee is entitled to discount every simulation result until this
is addressed.

**Fix applied — two misspecification arms, not a caveat.** `SimConfig.effect_dist` now
takes `normal` (default), `t3` (Student $t$ with 3 df, heavy-tailed) or `mixture` (a
contaminated two-point draw: small effect w.p. 0.8, large w.p. 0.2, random sign — bimodal
rather than heavy-tailed, representing two sub-populations of cohorts such as two assay
platforms). **All three are scaled to unit variance**, so a coverage change is attributable
to the distribution's *shape* and not its spread; a unit test pins this, because a drift in
variance would silently turn a shape experiment into a magnitude experiment. E4 gained two
arms at the "moderate" heterogeneity level: 24 000 further intervals, 83 994 in total.

**Result — the conclusions are not an artefact of normality:**

| coverage of true next-cohort performance | mixture | normal | $t_3$ |
|---|---|---|---|
| Naive CI for the mean | 0.754 | 0.765 | 0.769 |
| Naive $t$ prediction interval | 0.979 | 0.982 | 0.982 |
| Random-effects PI | 0.896 | 0.903 | 0.909 |
| Assembled procedure | 1.000 | 1.000 | 0.998 |

The largest gap between shapes, over every procedure, is **1.3 percentage points**; widths
differ by at most 0.014. Added to §3.3.

---

## R7.2 (MAJOR — raised by the authors against their own fix) The misspecification arm is weaker than it appears

**Finding.** Having run the arm, I checked *why* coverage was so insensitive, rather than
banking the reassuring answer. The heterogeneity is injected into 50 feature coefficients,
and AUROC is a smooth function of their sum, so a central-limit effect pulls the **induced**
between-cohort AUROC distribution back towards normality regardless of the feature-level
shape. Measured kurtosis of the true next-cohort AUROC: **3.12 (normal), 3.34 ($t_3$), 3.65
(mixture)** — all near 3.

So the arm demonstrates robustness to non-normal *feature-level* effects. It does **not**
demonstrate robustness to non-normality in AUROC space, which is what R7.1 actually asked
about. Testing that would need a generator injecting heterogeneity directly into the
per-cohort AUROC, which we have not built.

**Fix applied.** §3.3 states this explicitly, under the heading "Why that check is weaker
than it looks", and limitation (x) records it. The arm is reported "for what it shows and
not for what a reader might hope it shows". Claiming the misspecification check passed
outright would have been the easy and dishonest option.

---

## R7.3 (MODERATE) Adding settings silently changed the paper's headline numbers

**Finding.** The two new arms raised E4 from 5 settings to 7, and four pooled numbers in
§3.3 and §3.8 moved as a result (e.g. naive-CI coverage of truth at $K$=12 from 0.762 to
0.739) — because the robustness check was being averaged into the main result.

**How it was caught.** By the claim-evidence audit, which recomputes all 68 quantitative
claims from the result files and flagged exactly those four as mismatched. Not by reading.

**Fix applied.** The headline simulation numbers are restricted to the five normal-effect
settings (59 994 intervals), with the misspecification arms reported separately; the audit
helper `_e4_normal()` enforces the restriction and documents why. All four original values
reproduce exactly on that subset (0.8639, 0.7616, 0.4548, 0.9667, bias −0.0245/−0.0082/
−0.0045/−0.0015). The manuscript now states the interval counts for the main settings and
the arms separately.

---

## R7.4 Checks that found no defect

- **Cohort sizes are drawn from the real corpus** (`sizes_from_real`, 40–250), not invented.
- **Prevalence heterogeneity** is a separate arm rather than entangled with signal
  heterogeneity, so its contribution is identifiable.
- **The ground truth is computed on 20 000 fresh samples per replicate**, so "true
  next-cohort performance" is not itself a noisy small-sample estimate.
- **Both coverage targets** (`covers_true`, `covers_observed`) are recorded for every
  interval, so the paper never has to choose one silently.
- **Simulation and real data agree** on the direction and rough magnitude of every shared
  conclusion, which is the strongest available evidence that neither is an artefact of the
  other.

---

## Verdict for this round

The generator's normality assumption was a genuine threat and is now tested with 24 000
additional intervals, which the conclusions survive. More usefully, the test's own limits
are stated rather than glossed: it checks feature-level, not AUROC-level, misspecification,
and the paper says so. A pooling error introduced by the new arms was caught by the audit
and corrected.
