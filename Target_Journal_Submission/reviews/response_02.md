# Response to Review 2 — Novelty and prior work

The reviewer is right about the thing that mattered. **F2.1 is accepted in full and the
claim it refutes is withdrawn, not narrowed.** F2.2 is accepted and a second novelty claim
withdrawn. F2.3, F2.4, F2.5, F2.6, F2.7 and F2.8 are accepted; F2.7 is accepted with one
suggested reference declined, with reasons. Nothing here is disputed.

Acting on the review also changed a result **against us**: adding the protocol alias the
reviewer said was missing grew the practice census from 234 papers to 248 and from six
prediction-interval papers to nine, and **two of the nine do apply a prediction interval to
cross-study model performance** — which the submitted §1 denied. That correction is in the
paper, in the supplement's correction table and below.

Every number in this response is recomputed from a file in `results/` by
`code/scripts/audit_claims.py`. Gate output is at the end. **Body word count: 7892 before,
9248 after** — the length problem the checklist already flags is worse, and §9 below says
what we did about it and what we deliberately did not do.

## Three things changed before the point-by-point replies

**1. Absence claim (i) is withdrawn.** The submitted §1 said the prescription to report a
prediction interval "has been prescribed but, so far as we can establish, never validated:
no study we could find holds out settings and measures whether the interval covers". That
is false. van Leeuwen, Steyerberg, van Klaveren, Wessler, Kent and van Zwet, *Instability
of the AUROC of Clinical Prediction Models*, **Statistics in Medicine 44(5):e70011, 2025**
(arXiv:2406.08628), take 469 cardiovascular prediction models with 1603 published external
validations, build a 95% prediction interval for the **observed** AUC of the next
validation study from the first $n$ = 1…5, and measure how often it covers, for five
procedures. That is the validation the paper said did not exist. §1 now states their design
and result before stating ours, the Abstract and Key Points bullet 1 say so, and §4 carries
a paragraph headed "A reply to 'use empirical Bayes'". We did not narrow the claim until it
became true by construction; we deleted it and rebuilt the positioning around what
survives.

**2. The cohort-count power analysis is not new either (F2.2).** §3.6 instantiates a
published framework — [boulesteix2015framework] treats datasets as the sampling unit and
gives a method for choosing how many are needed, [boulesteix2017evidence] argues for
designing benchmark studies as trials are designed, [couronne2018benchmark] applies it over
243 datasets. All three are now cited and §3.6 claims only the measured input
($\tau_d = 0.0178$, the between-cohort SD of the *difference* under this protocol).

**3. The census moved against the paper.** Details in F2.3 and F2.5.

The surviving list in §1 is three items, led by the claim the reviewer was least able to
refute: that the confidence interval's coverage of the next cohort **degrades as cohorts
accumulate**, measured within one task with the target held fixed.

---

## F2.1 [fatal] — ACCEPTED

**What we did, in the order the house rules require: research, then code, then text.**

*Research.* The paper is read, verified at the publisher and summarised in
`research_record/04_novelty_defense.md` §4.5 as nearest prior work N7, with the two
differences that remain: their models are **not refitted** between splits (the AUCs are
other groups' published numbers, there is no IPD, only the meta-analysis moves), and they
never measure the coverage of a **confidence interval** for the mean. Both differences are
stated in the manuscript as differences, not as deficiencies.

*Code.* Their third procedure — a random-effects interval with $\tau$ **fixed** at the
corpus-wide 0.055 rather than estimated per split — is now a ninth comparator arm,
`re_pi_tau_fixed` in `code/src/statistics/intervals.py`:

```python
TAU_FIXED_EXTERNAL = 0.055   # external constant, never fitted or tuned on these corpora
```

The constant is theirs, not ours; it is never fitted here. It is registered **last** in
`ALL_PROCEDURES` so that the arm draws no RNG before any existing arm, which keeps every
previously published number bit-identical — verified, not assumed (E3: 4608 matched rows,
max |diff| 0.0 on lower, upper, width, covered; E4: 111 992 rows, all 0.0; E13: 1152 rows,
all 0.0; E15: 232 576 rows, all 0.0). A new test
(`test_tau_fixed_arm_is_the_published_formula_and_does_not_estimate_tau`) pins the formula
and checks that $\tau$ stays fixed when Paule–Mandel would return 0.

*Experiments re-run with the existing seeds:* **E3, E4, E9, E10, E11, E13, E15** plus all
figures and tables (3053 s, `results/run_summary_full.json`).

*What the arm shows.* On the real benchmarks it covers the realised next-cohort AUROC
**0.913** of the time [0.813–0.995] at nominal 95%, with mean width **0.333** — 28% narrower
than the $t$ prediction interval's 0.462, which covers 0.969 — and it is **never truncated**
(truncation rate 0.000, against 0.225 for the $t$ interval and 0.270 for the random-effects interval). In simulation its coverage of the
observed estimate stays between **0.918 and 0.992** across all seven settings and four
cohort counts. On the transcriptome corpus it covers **0.877** [0.761–0.978] at width 0.275.
Within one task at fixed target (E15, the de-confounded design) it is flat in $K'$, 0.937 at
$K'$=3 to 0.942 at $K'$=8 — and the comparison that makes the mechanism plain is that at
$K'$=3 it and the confidence interval have the **same** mean width, 0.337, and cover 0.937
against 0.823. The confidence interval is not mis-sized; it is pointed at the wrong
quantity, and only it narrows as cohorts accumulate (0.337 → 0.131 against 0.337 → 0.307).

*The dialogue the reviewer asked for is now explicit.* They conclude that frequentist
intervals under-cover below five studies and recommend empirical Bayes. In our setting the
two **$\tau$-free** frequentist intervals — the $t$ prediction interval (0.969) and their
own $\tau$-fixed interval (0.913) — are both better calibrated than the $\tau$-**estimating**
random-effects interval (0.888 against its own easier target), and that is not a
disagreement with their diagnosis but a sharpening of it: the failure they attribute to
frequentist inference at small $K$ is specifically the failure of **estimating $\tau$** at
small $K$. Fixing $\tau$ from outside the split is one way out and shrinking the problem to
a $t$ interval is another. We added no empirical-Bayes arm; that would need a prior we have
no basis for over 24 cohorts, and we say so rather than fake it.

*Text.* §1 (positioning rewritten; their design and result stated in full), Abstract
(Motivation and Results), Key Points bullet 1, §3.3 (Table 3 row and a paragraph), §3.13
(the transcriptome number), §4 (the reply paragraph), limitation (viii).

## F2.2 [major] — ACCEPTED

Absence claim (iv) is deleted as a novelty claim. [boulesteix2015framework],
[boulesteix2017evidence] and [couronne2018benchmark] are cited in §1 and §3.6;
`research_record/04_novelty_defense.md` §4.5 records the withdrawal as N8 and amends §4.3's
claimed-new list. §3.6 now opens by crediting the framework and claims the measurement.

## F2.3 [major] — ACCEPTED, and it cost us a claim

"Internal-external cross-validation" is now in the protocol alias list in §1, in §2, in the
census frame (`PROTOCOL` in `code/scripts/practice_survey.py`) and in Supplementary §S3.1,
cited to [takada2021iecv] and [dejong2021clustered], with [roberts2017cv] for the same
design outside biomedicine.

**Re-running the census with IECV in the frame changed the headline against us.**

| measure | submitted (24 Dec) | now (30 Dec, IECV included) |
|---|---|---|
| frame | 234 | **248** (233 with a PMCID) |
| "prediction interval" | 6 | **9** |
| "confidence interval" | 67 | **74** |
| "standard deviation"/"interquartile" | 120 | **129** |

Six days of index growth account for part of it (the unchanged query returned 240 on 30
December); IECV adds 8 papers and 2 of the prediction-interval papers. All nine were read.
**Two apply a prediction interval to cross-study model performance**: PMC13898538 pools four
other groups' microbial-classifier AUCs ($\tau^2$ 0.27, $I^2$ 73%, 95% PI 0.40–0.99), and
PMC10478354 is an IPD meta-analysis of ten rhinosinusitis trials that reports "a prediction
interval (PI) of 0.56–0.62" for its pooled **IECV** $c$-statistic plus PIs for calibration
intercept and slope. Neither is an omics benchmark and both entered the frame on a keyword,
so §1 now makes the narrower, checkable claim — *no paper in the frame applies a prediction
interval to the cross-cohort performance of a grouped run it performed itself* — and says in
the same breath that the clinical literature, under the name IECV, already points the
machinery at model performance. Two flags in the adjudication
(`on_cross_cohort_performance`, `omics_benchmark_paper`) make that claim a recomputed
number rather than an assertion. Supplementary §S3.3 lists all nine with a correction
notice; §S4 item 17 records the correction against us.

*On whether Partlett & Riley's mechanism is also ours (the reviewer's third sub-request).*
We tested it rather than asserting it. [partlett2017coverage] report that random-effects
prediction intervals under-cover when heterogeneity is **low**. Splitting E3 by the task
family's own $I^2$ (from E2, at 0.30) gives random-effects coverage **0.829** where
$I^2 > 0.30$ (n=350) and **0.990** where $I^2 \le 0.30$ (n=202) — the **opposite** direction,
and the high-$I^2$ coverage is where the shortfall lives. §4 now carries a paragraph
("Largely, but not entirely") that cites them, gives these two numbers, and concludes that
their precise mechanism is probably not the one driving our 0.888, while a second mechanism
beyond estimand mismatch *is* present: in simulation the random-effects interval misses its
**own** TRUE target too, 0.980 → 0.858 → 0.830 as heterogeneity rises.

## F2.4 [moderate] — ACCEPTED

Absence (iii) is reworded to claim the **distribution** of the mix across tasks and model
families and the **source** of the within-cohort variance (stored per-sample scores, which a
re-analysis of published summary AUCs cannot reconstruct), not the decomposition. §3.2 now
states plainly that the noise share is a monotone transform of the same ratio $I^2$
summarises, with the measurement: Spearman 0.965 between the noise share and $1 - I^2$,
median absolute difference 0.013.

## F2.5 [moderate] — ACCEPTED

The sentence was false as written and is gone. §1 now reads: four of the nine apply it to a
gene-level effect size or a hazard ratio, one is off-target, two could not be read in
context, and two apply it to cross-study model performance. This matches
`results/e14_practice_pi_papers.csv` row for row.

## F2.6 [moderate] — ACCEPTED

`code/scripts/systematic_search.py` now carries claims numbered to match §1's (i)–(iii)
plus two explicit prior-art checks (IECV; power over datasets), the queries carry the
clinical and benchmarking vocabularies, and
`research_record/10_systematic_search.md` is regenerated with a hand-written assessment of
what each search returned, including the near misses. Limitation (viii) no longer says the
absences rest on a reproducible search as though that settled it; it says the search
**demonstrably failed once**, names the two claims that were withdrawn at review, and leaves
the failure mode standing as a limitation.

## F2.7 [minor] — ACCEPTED, one suggestion declined

Supplementary §S3.6 **Table S1** is the positioning table: 12 rows (van Leeuwen 2025;
Partlett & Riley 2017; Nagashima 2019; Steyerberg 2019; Snell 2016/2018 with Riley 2016;
Takada 2021; de Jong 2021; Boulesteix 2015/2017; Couronné 2018; Bates 2024; Zhang 2026; and
this paper) with the five columns the reviewer specified: setting, whether the model is
refitted per held-out unit, target estimand, procedures compared, whether empirical coverage
is measured. §1 points to it. Roberts et al. 2017 is cited in §1 for the same design outside
biomedicine but is not a row, because it reports no interval coverage. References: **41 → 52**, against the profile's comparator median of 58 (IQR 47–70).
Every one of the eleven additions was verified before it was added —
`verify_citations.py --strict` reports **52 verified, 0 needing attention**, Crossref by DOI.
One correction found by that check and worth recording: the published title of
arXiv:2406.08628 differs from the preprint title, and the reference carries the published
one with a note.

**Declined:** Hornung et al., arXiv:2310.15108. It is a guidelines overview for *generalization-error
estimation* under non-iid structure — point-estimate bias, not interval coverage — and we
could not establish a published version through Crossref, so citing it would mean adding an
unverifiable preprint to a reference list whose point is that it is verified. The ground it
covers for this paper is already held by [bates2024cv] and [roberts2017cv]. We note it here
rather than silently ignoring it.

## F2.8 [minor] — ACCEPTED

We searched for a prior statement of the identity and did not find one. §3.5 now says
exactly that — that we looked, did not find it, and that this is not evidence there is none
— and records that our HKSJ arm is the modified ad hoc corrected variant, which floors the
standard error at the inverse-variance value [rover2015hksj]. The claim remains what it was:
a non-component, not a contribution.

## The traceability nit

`results/e14_practice_census.csv` now carries both numbers with labels — Europe PMC's hit
count for the frame (248) and the subset with a PMCID (233) — and Supplementary §S3.1
explains that this, not a discrepancy, is what 234 against 220 was.

## 9. Length

The body went 7892 → 9668 → **9248**, after five compression passes that moved the
positioning table to the supplement and cut the logit and limitation passages; no number and
no finding was removed to make room, and nothing was cut to hit a limit we cannot verify.
The honest statement is that acting on a prior-art review makes a paper longer: the prior
work has to be described before it can be distinguished. 9248 sits inside the comparator IQR
for this journal (6829–9391) and above its median (8774), and far outside the unconfirmed
5000-word Case Study figure. `SUBMISSION_CHECKLIST.md` and `REVIEW/rejection_risk_report.md`
are updated with the new count and with where the next 1300 words would come from if an
editor sets a limit.

## Gates

```
$ python3 code/scripts/audit_claims.py --strict
wrote manuscript/claim_evidence_audit.md: 228/228 claims verified      [exit 0]

$ python3 code/scripts/check_consistency.py --strict
wrote manuscript/consistency_audit.md: 0 problem(s)                    [exit 0]

$ python3 code/scripts/check_package_docs.py --strict
checked 41 stated numbers across 4 documents: 0 problem(s)             [exit 0]

$ python3 -m pytest code/tests/ -q
74 passed in 29.90s                                                    [exit 0]
```

Also re-run: `verify_citations.py --strict` (52 verified, 0 need attention) and
`check_rendered_docx.py --strict` (0 problems over 39 + 18 + 2 pages). Claims 198 → 228;
tests 73 → 74; references 41 → 52; procedures 8 → 9.
