# Review round 5 — Reviewer #5, clinical / translational

**Angle.** So what? A methods paper aimed at people who build clinical prediction models
has to end somewhere a practitioner can act. I am testing whether this one does, and
whether its argument survives contact with what clinical use actually requires.

---

## R5.1 (MAJOR) The entire paper is about discrimination; clinical decisions need calibration

**Finding.** Every result is about AUROC, which is a statement about *ranking*. No clinical
decision is made by ranking a population — it is made by acting on an estimated risk at a
threshold. A reader could accept the whole paper and still have no idea whether calibration
transfers across cohorts, which is the quantity that determines whether a model is safe to
deploy somewhere new. As submitted, the paper does not mention this.

**Severity.** Major as an omission. If calibration transferred *better* than discrimination,
the paper would be making a fuss about the less important quantity.

**Fix applied — a new result, computed from data already recorded.** Brier score is stored
for every fold. Comparing the cross-cohort coefficient of variation of Brier against that of
AUROC, paired within task–family (36 combinations):

| | median cross-cohort coefficient of variation |
|---|---|
| AUROC | 0.125 |
| Brier score | **0.234** |

Calibration transfers **worse**: the relative cross-cohort spread is about 1.9× that of
discrimination, and the Brier coefficient of variation exceeds the AUROC one in **27 of 36**
combinations (AUROC and Brier are strongly inversely related across folds, Spearman −0.778,
$p<10^{-100}$). Added as §3.10.

**Where this is deliberately left short.** We report the direction and stop. Extending the
*decomposition* to calibration would need a within-cohort sampling variance for the Brier
score comparable to DeLong's for AUROC, which does not exist in closed form; building one is
a separate paper. §3.10 says so rather than gesturing at a method we have not implemented.

**A reporting gap closed while doing this.** Brier is missing for 29 of 690 folds. All 29
are RBF-SVM, which under the pinned scikit-learn version exposes a decision function rather
than calibrated probabilities. §3.10 states this; AUROC, being rank-based, is unaffected.
An unexplained 4% of missing values in a table is the kind of thing a referee asks about on
page one.

---

## R5.2 (MAJOR) The recommendation was not actually written down

**Finding.** §4 recommended "report a prediction interval over the per-cohort estimates" and
pointed at released code. A practitioner reading the PDF — most of them — was given an
instruction without the thing to compute. Papers that recommend a practice and hide the
formula in a repository do not change practice.

**Fix applied.** §4 now states the recipe completely: for per-cohort estimates
$\hat\theta_1,\dots,\hat\theta_K$ with mean $\bar\theta$ and sample SD $s$, report
$\bar\theta \pm t_{K-1,1-\alpha/2}\,s\sqrt{1+1/K}$ in place of
$\bar\theta \pm t_{K-1,1-\alpha/2}\,s/\sqrt{K}$ — the two differ only by $\sqrt{K+1}$, so
nothing has to be re-run — together with $\hat\tau^2$, the mean within-cohort variance
$\bar s^2$ from DeLong on the stored fold scores, the noise share, and $K$ beside both. The
paragraph also repeats the rule about reporting $\hat\tau^2=0$ as "not distinguishable from
zero at $K$ = …". It is four lines, which is the point: the barrier to adoption should be
zero.

---

## R5.3 (MODERATE) "Next cohort" is not the same as "my hospital"

**Finding.** The paper's estimand $\theta_{K+1}$ is the performance in a cohort drawn from
the *same population of cohorts* as the $K$ observed. A clinician wants the performance in
**their** institution, which is not an exchangeable draw from a set of published research
cohorts — those are typically research-grade, consented, and differently case-mixed. A
prediction interval calibrated for the former can still be wrong about the latter.

**Assessment — honest scope statement, not a new claim.** The paper cannot support a claim
about non-exchangeable deployment sites and should not try; the mechanism in §3.9 points
the same way (coverage degrades with compositional distance from the training cohorts,
$r = -0.309$, so a site unlike the research cohorts is exactly where the interval fails).
What the paper *can* say is that its interval is a lower bound on the uncertainty a
practitioner faces, and that a confidence interval for the mean is not even that. Recorded
in §4's limitations as a scope boundary.

---

## R5.4 (MODERATE) Underpowering cuts both ways and the paper should say so

**Finding.** §3.6 shows differences below ~0.07 AUROC are undetectable at nine cohorts. A
reader could take that as licence to dismiss any reported improvement. The symmetric point —
that *absence* of a detected difference is not evidence that two methods are equivalent —
needs stating, or the paper hands out a rhetorical weapon.

**Assessment.** §3.6 reports the minimum detectable effect and the required cohort counts,
which is the information needed to draw either conclusion correctly, and §3.4 applies the
standard to the authors' own procedure rather than only to others'. The honest framing is
already present (the assembled procedure is reported as "not better", never as "equivalent").
No change beyond keeping that discipline in the final text.

---

## R5.5 (MINOR) Decision-curve / net-benefit analysis absent

**Assessment — out of scope, stated.** Net benefit depends on a threshold and a
cost–benefit ratio that differ by clinical context, and none of these six research tasks has
a deployment context attached. Adding an invented threshold would be fabrication of exactly
the kind the paper objects to elsewhere. Not done, and not promised.

---

## Verdict for this round

Two major gaps, both closed with real content: a new result showing calibration transfers
~1.9× worse than discrimination (§3.10), and the actual formula a practitioner needs, now
in the paper rather than only in the code (§4). One scope boundary made explicit (R5.3).
No result was softened.
