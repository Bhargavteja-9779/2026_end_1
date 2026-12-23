# Review round 1 — Reviewer #1, statistician

**Angle.** Estimands, the variance model, independence assumptions, small-$k$ behaviour,
and whether the uncertainty quantification in the paper meets the standard the paper
demands of others.

**Overall.** The paper tells other people that their intervals answer the wrong question.
It will be held to its own standard, and on first reading it fails that standard in one
important place.

---

## R1.1 (MAJOR) The paper's own confidence intervals assume independence that does not hold

**Finding.** Table 3 and Figure 6 report Wilson intervals computed over 552 coverage
evaluations per procedure. Those 552 are not 552 independent Bernoulli trials. They are
**24 held-out cohorts, each evaluated once per (model family, seed)** — 23 repeats per
cohort. Whether an interval contains a given cohort's AUROC is driven overwhelmingly by
that cohort, not by which family produced the score. The Wilson interval therefore
treats ~23 correlated repeats as independent information.

This is exactly the error the paper accuses the field of: using an interval whose
assumptions do not hold for the design that produced the numbers. A referee who notices
it will say so, and will be right.

**Severity.** Major. It does not change the direction of any conclusion, but it means
every precision statement in the abstract and §3.3 was overstated.

**Fix applied.** Coverage is now summarised with a **cluster bootstrap resampling
held-out cohorts** (`cluster_coverage` in `src/statistics/intervals.py`), implemented in
E3 itself and emitted as `results/e3_coverage_summary.csv`. The figure, the table and
every quoted interval in the manuscript now come from that file, and the number of
independent cohorts is reported next to the number of evaluations so the reader can see
how much information there is.

**Effect of the fix.** The intervals are 2.5–3.1× wider:

| Procedure | Coverage | Wilson (wrong) | Cluster bootstrap (correct) |
|---|---|---|---|
| Naive CI for the mean | 0.611 | ±0.041 | **±0.126** → [0.482, 0.734] |
| Cohort percentile bootstrap | 0.645 | ±0.040 | ±0.113 → [0.529, 0.755] |
| Random-effects PI | 0.888 | ±0.026 | ±0.082 → [0.797, 0.962] |
| Naive $t$ prediction interval | 0.969 | ±0.015 | ±0.040 → [0.920, 1.000] |
| Assembled procedure | 0.976 | ±0.013 | ±0.033 → [0.935, 1.000] |

**Consequences for the conclusions.** The headline survives comfortably: the naive CI's
corrected interval [0.482, 0.734] still excludes 0.95 by a very wide margin. The
secondary conclusion is *strengthened*: the assembled procedure and the naive $t$
prediction interval now have almost completely overlapping intervals, so the claim that
the elaborate procedure buys nothing is better supported than before, not worse.

A supplementary comparison of the two interval types is added so that a reader can see
the size of the correction rather than having to take it on trust.

---

## R1.2 (MAJOR) "$\hat\tau = 0$" is being allowed to sound like "homogeneous"

**Finding.** In 14 of 42 task–family combinations the Paule–Mandel $\tau^2$ is exactly
zero. At $K = 3$–5, Cochran's $Q$ has very little power, so a zero estimate is weak
evidence of homogeneity and strong evidence of nothing. Any phrasing that lets a reader
infer "these cohorts are homogeneous" from $\hat\tau = 0$ is an overclaim, and it is the
kind of overclaim this paper exists to object to.

**Fix applied.** §3.2 states explicitly that where $\hat\tau = 0$ the correct reading is
"not distinguishable from zero at this $K$", not "homogeneous", and the limitation is
repeated in §4 (limitation viii). The point is turned to the paper's purpose: that a
reader often cannot tell which regime they are in is the argument, not a caveat to it.

**Residual.** The paper does not supply a power curve for $Q$ itself. That would be a
reasonable thing for a referee to request; it is noted in the rejection-risk report as a
likely revision request rather than pre-empted here, because it is a different experiment
and would need its own design.

---

## R1.3 (MODERATE) Two different coverage targets must never be blurred

**Finding.** The real-data design measures coverage of an **observed** next-cohort AUROC;
the simulation can measure coverage of the **true** next-cohort performance. These are
different targets, and a procedure can be calibrated for one and not the other. Table 3
mixes rows with `Target = OBSERVED` and `Target = TRUE`.

**Assessment after checking the code.** The distinction is already carried through the
pipeline: `Interval` carries a `target` field, E4 reports `covers_true` and
`covers_observed` separately, and the simulation results in §3.3 report both
(naive CI: 0.762 against truth at $K$=12, 0.455 against the observed estimate). The
manuscript states the distinction in §2 and in the Limitations. **No change needed**,
but the Table 3 caption now carries the `Target` column explicitly so that the two kinds
of row cannot be read as one.

---

## R1.4 (MODERATE) The paired comparison must account for the shared test samples

**Checked, no defect found.** `build_paired_data` uses the DeLong **covariance**, so
$\operatorname{var}(\hat\theta_A-\hat\theta_B) = v_A + v_B - 2\operatorname{cov}$, with a
fallback to the independence bound only where that quantity is non-positive. This is
correct and is the right thing to do. It is verified by a unit test that
`delong_covariance(y, s, s)` equals `delong_variance(y, s)` exactly.

---

## R1.5 (MINOR) Reporting four tests invites accusations of selection

**Finding.** Four tests are reported for each comparison. A referee may ask which is
"the" test.

**Assessment.** The four are reported *side by side for every comparison*, never selected
between, and no conclusion in the paper rests on one of them. The Wilcoxon test is
reported as undefined for $K<5$ rather than given a meaningless value. This is the
honest design and is retained; §2 now says explicitly that they are reported side by side
rather than selected between.

---

## R1.6 (MINOR) The random-effects test's behaviour at small $K$ needed stating, not just plotting

**Finding.** The right panel of Figure 9 originally carried the title "Both tests hold
their nominal level". The panel shows the random-effects test at a type-I error of 0.001
at $K=3$, reaching 5% only at $K \ge 30$. The title contradicted its own panel.

**Fix applied.** The title now states what the panel shows — the paired $t$-test holds its
level, the random-effects test is far too conservative at small $K$ — with the measured
value quoted in the title. §3.6 reports the same in the text.

---

## Verdict for this round

One major correction to the paper's own inference (R1.1), one framing correction that
prevents an overclaim (R1.2), one figure title corrected against its own data (R1.6).
R1.3–R1.5 were checked and found sound. All conclusions survive; two are better supported
after the fix than before.
