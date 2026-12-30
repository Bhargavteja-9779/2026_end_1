# Review 1 — Methodology and significance

> AI-assisted internal review. Not a referee report from *Briefings in Bioinformatics*.
> Reviewer #1 had read-only access and saw no other review.

## Summary

The paper audits what leave-one-cohort-out (LOCO) cross-validation's summary statistics actually estimate, on 30 gut-microbiome cohorts, 6 blood-transcriptome cohorts and two simulators. It distinguishes three estimands — the cohort-population mean $\mu$, the next cohort's performance $\theta_{K+1}$, and the deployed model's next-cohort performance $\theta^{\text{full}}_{K+1}$ — claims that the field reports an interval for the first while discussing the second, and recommends a $t$ prediction interval over the per-cohort estimates plus a heterogeneity/noise decomposition. The question is worth asking, LOCO hold-out is the right instrument, and the honesty of the record (two pre-registered expectations reported as falsified; HKSJ shown to be algebraically inert; cluster bootstrap used instead of Wilson) is above the norm for this genre. But the audit does not close on its own framing: the estimand it says the field *does* target ($\mu$) is never validated anywhere in the study; the headline real-data trend offered as the "decisive observation" is perfectly confounded with task; two procedures with different nominal targets are ranked on one coverage scale and the discussion then mis-attributes the result; and the procedure the cited clinical-prediction literature actually prescribes (a logit-scale prediction interval) is never evaluated. Several reported numbers also do not reconcile across the paper's own tables and result files.

## Findings

### F1.1 [major] The real-data "degrades as cohorts accumulate" result is perfectly confounded with task

**Location:** §3.3, the second table ("cohorts used to build the interval | 3 | 4 | 5 | 8"); Abstract ("this **degrades as cohorts accumulate**, from 84.8% at three cohorts to 48.8% at eight"); Key Points bullet 2.

**Evidence:** In `code/experiments/e3_coverage_real.py` the design removes cohort $j$ and runs LOCO within the remaining $S=K-1$ cohorts, so `k_used` is fixed at $K-1$ for a task. Grepping `results/e3_coverage_real.csv` confirms a one-to-one mapping with no overlap:

```
crc_16s,...,naive_ci,OBSERVED,4      (5 cohorts)
ob_16s,...,naive_ci,OBSERVED,5       (6 cohorts)
ibd_16s,...,naive_ci,OBSERVED,3      (4 cohorts)
wirbel_crc_species,...,naive_ci,OBSERVED,8   (9 cohorts)
```

Every `k=3` evaluation is Crohn's 16S, every `k=8` is the shotgun CRC task. So the four columns are four *different tasks* — different disease, assay, feature space and heterogeneity — not four cohort counts within a comparable setting. The alternative explanation is visible in the paper's own §3.2 table: the $k=3$ task (Crohn's) has median $\hat\tau=0.000$, $I^2=0.000$, noise share 1.000, whereas the $k=8$ task (CRC shotgun) has $\hat\tau=0.058$, $I^2=0.583$. The task with the most heterogeneity also happens to have the most cohorts, which produces exactly the apparent trend. The word "confound" does not occur anywhere in `manuscript/` or `supplementary.md`.

The claim is probably true — `results/e4_coverage_sim_summary.csv` shows the decline within a fixed setting (homogeneous: `naive_ci` `coverage_observed` 0.792 at $K$=3, 0.644 at $K$=5, 0.546 at $K$=8) — but the evidence the manuscript puts forward as "the decisive observation" is not evidence for it.

**Fix:** (a) State explicitly under the §3.3 table that each cohort-count column is a single task and that the real-data trend is therefore confounded with task; (b) add the within-task analysis the existing data already supports — on the 9-cohort shotgun task, build intervals from random subsets of $K'\in\{3,4,5,8\}$ of the 8 inner cohorts and plot coverage against $K'$ with task, assay and $\tau$ held fixed; (c) until (b) exists, attribute the trend claim to E4 (simulation) in the Abstract and Key Points rather than to the real-data table.

### F1.2 [major] The estimand the paper says the field targets ($\mu$) is never validated

**Location:** §1 items 1–3; §2.7 RQ1; Discussion "The LOCO mean and its confidence interval describe a population of cohorts"; §4 recipe ("instead of (or beside) the confidence interval").

**Evidence:** `results/e4_coverage_sim.csv` records `covers_true` and `covers_observed` only; `results/e4_coverage_sim_summary.csv` has `coverage_true` and `coverage_observed` and no column for the population mean. No result file in `results/` contains coverage of $\mu$. The paper's central rhetorical move is "the CI answers a different question", but it never demonstrates that the CI answers *its own* question correctly at $K=3$–12. This matters on the paper's own terms: LOCO folds share training cohorts, so the fold estimates are positively dependent — the exact reason the paper cites Bates et al. [bates2024cv] for i.i.d. CV in §1 — which makes the naive $t$ SE anticonservative for $\mu$ too. If the CI also under-covers $\mu$, the conclusion is stronger and *different* ("it answers no question reliably"), and the §4 recipe's permission to report the CI "beside" the PI is unsupported.

**Fix:** Add a $\mu$-coverage arm to E4 and E11, where $\mu$ is known (the mean true AUROC over the cohort-effect distribution, computable from the existing 20 000-sample oracle). Report a three-column coverage table — of $\mu$, of $\theta_{K+1}$, of the observed $\hat\theta_{K+1}$ — for every procedure and every $K$. If the CI under-covers $\mu$ as well, say so and drop "or beside" from the recipe.

### F1.3 [major] Procedures with different nominal targets are ranked on one coverage scale, and the Discussion mis-attributes the result

**Location:** §3.3 Table 3; §3.13; §4 "The procedures that *do* depend on $\hat\tau^2$ are the random-effects ones, and they are the ones that under-covered".

**Evidence:** `results/e3_coverage_real.csv` carries a `target` column: `re_pi` and `re_pi_hksj` are `TRUE`, while `naive_ci`, `naive_pi`, `bootstrap_pi` and `ncpi` are `OBSERVED`. `code/src/statistics/intervals.py` shows why: the `s2_new` term is added only for `target == "OBSERVED"` (lines 164–167). The E3 docstring states the consequence plainly — "the OBSERVED-target procedures are the ones that can be calibrated here; the TRUE-target procedures are expected to under-cover and are reported for that contrast" (lines 14–16) — but Table 3 presents all six on one leaderboard with a single "Coverage" column and no target annotation, and §4 then explains the random-effects PI's 0.888 by its dependence on $\hat\tau^2$. The documented explanation is that it is answering a different question: it omits $s^2_{\text{new}}$ by design, and §3.5's own ablation confirms that component C ("new cohort's sampling variance") is "the one that matters" (0.867 → 0.984). In a paper whose thesis is estimand discipline, ranking a $\theta_{K+1}$ procedure against $\hat\theta_{K+1}$ procedures and then blaming $\hat\tau^2$ is self-defeating.

**Fix:** Add a "Target" column to Table 3 and Table 12 (`TRUE` vs `OBSERVED`, as the result file already stores), and either (a) evaluate the TRUE-target procedures only in the simulation, where the truth exists, or (b) report both coverages for every procedure in both designs. Rewrite the §4 sentence to attribute the random-effects PI's shortfall to the omitted $s^2_{\text{new}}$ term (estimand), not to $\hat\tau^2$ (estimator). Recast §3.5's component C as "which estimand the interval targets", which is the paper's own thesis, rather than as an empirical tuning win.

### F1.4 [major] The component search (Table 11, §3.4) includes a degenerate baseline that E3 excludes, so its headline coverages are inflated and not comparable to Table 3

**Location:** §3.4 ("all evaluated against the simple $t$ interval on the same nested cohort hold-out design … 10 368 evaluations over 24 held-out cohorts"), Table 11; `results/e12_summary.csv`; `code/experiments/e12_component_search.py`.

**Evidence:** `e3_coverage_real.py` line 115 filters `x = df[df.model != "prevalence"]` before summarising; `e12_component_search.py` has no such filter (summary built at lines 140–148 from the full `df`). Hence E3 reports 552 evaluations (24 cohorts × 23 model–seed combinations) and E12 reports 576 (24 × 24) — the extra 24 are the prevalence baseline, which produces zero-width intervals at 0.5 against a realised AUROC of exactly 0.5 and is therefore *guaranteed* to be counted as covered. `results/e3_coverage_real.csv` line 2 shows this directly: `crc_16s,prevalence,0,crc_baxter,naive_ci,OBSERVED,4,0.5,0.5,0.5,0,0.5,0,1,...` — width 0, `covered` 1. The arithmetic is exact: $(0.9705 \times 576 - 24)/552 = 0.9692$ (E3's `naive_pi`) and $(0.6267 \times 576 - 24)/552 = 0.6105$ (E3's `naive_ci`). So the whole discrepancy between §3.4's "0.971"/"0.627" and Table 3's "0.969"/"0.611" is 24 trivially covered zero-width rows, and the manuscript reports both pairs as if the design were identical while never reconciling them. Mean widths in Table 11 are likewise deflated by a factor 552/576.

The conclusion survives — the six closer-to-nominal variants stay closer after correction (0.9392 → 0.9366, gap 0.0134 vs the simple interval's 0.0192) and all widths rescale by the same constant, so `beats_naive_pi` remains 0 for all 16 — but a referee will not accept a contaminated denominator in a table whose purpose is calibration.

**Fix:** Add `df = df[df.model != "prevalence"]` before the E12 summary, re-run, and reissue Table 11 and the §3.4 numbers on 552 evaluations. State in §3.4 that the degenerate baseline is excluded from all coverage summaries.

### F1.5 [major] "The ordering of the six procedures is unchanged" is contradicted by the paper's own numbers two sentences later

**Location:** §3.13 ("Across 138 held-out-cohort evaluations the ordering of the six procedures is unchanged (Figure 14)"); Key Points bullet 5 ("the ordering of the six procedures is unchanged").

**Evidence:** `results/e13_tb_summary.csv` gives, by coverage: `ncpi` 0.9638 > `naive_pi` 0.9058 > `re_pi(_hksj)` 0.8696 > `naive_ci` 0.7826 > `bootstrap_pi` 0.6667. `results/e3_coverage_summary.csv` gives `ncpi` 0.9764 > `naive_pi` 0.9692 > `re_pi` 0.8877 > `bootstrap_pi` 0.6449 > `naive_ci` 0.6105. The bottom two swap: the cohort bootstrap is *worst* on the transcriptome corpus and second-worst on the microbiome corpus. The manuscript states both facts in the same paragraph — "the ordering … is unchanged … the naive confidence interval covers … 0.783 … the cohort bootstrap is worst at 0.667" — without noticing that the second sentence refutes the first.

**Fix:** Replace the claim with what actually replicates: "the ordering of the four next-cohort procedures is unchanged, the confidence interval again under-covers, and the two weakest procedures exchange places." Correct the Key Points bullet identically.

### F1.6 [major] The headline power numbers are computed under the test the same section calls uninformative, and the manuscript does not name the test

**Location:** §3.6 minimum-detectable-difference table ("0.175 at three cohorts and 0.060 at nine"); Abstract; Key Points bullet 4; `results/e6_design.csv`.

**Evidence:** Every MDE row in `results/e6_design.csv` carries `test = random_effects_hksj`:

```
3,0.0178,0.002323043067,0.8,0.175,random_effects_hksj
9,0.0178,0.002323043067,0.8,0.06,random_effects_hksj
,0.0178,0.002323043067,0.8,,random_effects_hksj,0.02,54
```

Three paragraphs later the same section reports that this test "is severely conservative exactly where it is most needed: its type-I error is **0.000 at $K=3$** … it does not reach the nominal 5% anywhere in the grid, with correspondingly negligible power", while the paired $t$-test "holds its nominal level throughout" — and the 27-of-312 significance count is from the paired $t$. So the paper's central practical number (54 cohorts for 0.02 AUROC; 0.175 at $K$=3) is the MDE of the test it tells readers not to use, and §3.6 never says which test it belongs to. `results/e6_power_grid.csv` shows the two tests are in fact close at $\tau_d = 0.0178$ (at $K$=3, $\mu_d$=0.15: paired $t$ 0.7265 vs RE-HKSJ 0.652), which both undercuts the "negligible power" wording and means reporting both costs nothing.

**Fix:** State the test in the §3.6 table caption; report the MDE for the paired $t$-test as the primary column (it is the test the paper endorses and the one used for the 27/312 count) with RE-HKSJ beside it; and soften "correspondingly negligible power" to the measured statement (conservative at small effects, comparable to the $t$-test at $\Delta \ge 0.10$).

### F1.7 [major] The prediction interval the cited clinical-prediction literature actually prescribes is never evaluated

**Location:** §1 ("its construction on the logit scale [riley2016external], and which scale keeps the between-study c-statistic approximately normal [snell2018scale]"); §3.3; §3.7; §4.

**Evidence:** `ALL_PROCEDURES` in `code/src/statistics/intervals.py` is `{naive_ci, naive_pi, re_pi, re_pi_hksj, bootstrap_pi, ncpi}` — no logit-scale interval. Grepping the whole of `code/` for `logit` returns hits only in `e7_robustness.py` (the $\hat\tau$/$I^2$ decomposition arm), `metrics.py` helpers and `audit_claims.py`; §3.7's "Computed on the variance-stabilised logit scale the conclusions are unchanged" refers to the decomposition, not to interval coverage. The paper's stated contribution is that "Prescription is not validation, and it is validation that is missing" — but the thing prescribed by [riley2016external; snell2018scale] is a *logit-scale* prediction interval, and it is the one procedure absent from the comparison. The paper then recommends an AUROC-scale interval that must be clipped at the bounds instead.

**Fix:** Add a logit-scale $t$ prediction interval (back-transformed by `expit`, with `delong_variance_logit`, both of which already exist in `metrics.py`) as a seventh arm in E3, E4, E12 and E13. If it is not better than the AUROC-scale interval, that is a publishable result and strengthens the recommendation; if it is better, the recommendation should change.

### F1.8 [moderate] The clipping rate of the recommended interval is never reported, and clipped intervals cover by construction

**Location:** §3.3 ("An honest next-cohort interval at three cohorts is close to uninformative"); Table 3; §4 recipe.

**Evidence:** `_clip(lo, hi, bounded)` in `intervals.py` truncates to [0,1] with `bounded=True`, and `results/e2_decomposition.csv` shows this is common, not rare: e.g. `cdi_16s,elasticnet,*` has `naive_pi_lo = 0, naive_pi_hi = 1, naive_pi_width = 1` for all five seeds, and many `hiv_16s` rows have `ncpi_lo = 0, ncpi_hi = 1`. Table 3's headline 0.969 for the recommended interval is therefore produced partly by intervals that are the whole scale and cannot fail. The manuscript reports mean width but no clipping rate, so a reader cannot tell at what $K$ the recommendation degenerates into "[0,1]".

**Fix:** Report, per $K$ and per procedure, the fraction of intervals truncated at a bound and the fraction with width > 0.5, on real data as well as in simulation. Put the real-data version next to Table 3 and state the $K$ below which the recipe is not worth computing.

### F1.9 [moderate] The deployment-shift component was calibrated with non-estimable cases coded as zero

**Location:** §3.4, §3.5 component D; `code/experiments/e12_component_search.py` lines 110–118; `results/e8_deployment_delta.csv`.

**Evidence:** E12 fixes one global shift as `pd.read_csv(p)["delta"].replace([np.inf,-np.inf], np.nan).dropna().median()`. `results/e8_deployment_delta.csv` has 12 rows, four of which are `delta = 0` with `note = "K<4: not estimable"` (the two $K$=3 tasks × two families). Zero is not NaN, so those four rows enter the median, giving 0.00298. §3.8's own reported estimate over the estimable rows is a median of **+0.0118** — four times larger. So component D was tested at roughly a quarter of the magnitude the paper itself measures, which prejudges the conclusion that it "contributes nothing". Separately, the `delta` switch did move E12 coverage (0.9774 → 0.9375) on a 0.003 shift, which given the [0,1] clipping makes the six "closer to nominal" variants look fragile.

**Fix:** Drop the non-estimable rows before taking the median (or mask them as NaN in E8), re-run E12 with $\delta = 0.0118$, and report the component-D result as a sensitivity across $\delta \in \{0, 0.003, 0.0118, 0.0245\}$ (the last being the simulated $K$=3 value from §3.8). State the $\delta$ used in §3.4.

### F1.10 [moderate] Main text and supplement give different values for the same robustness comparison

**Location:** §3.7 ("median $\hat\tau$ is 0.0306 (DeLong), 0.0314 (bootstrap), 0.0317 (Hanley–McNeil)") vs §S2.1 ("median $\hat\tau$ is 0.0572 under DeLong, 0.0581 under the bootstrap and 0.0583 under Hanley–McNeil").

**Evidence:** The two passages describe the same comparison with different numbers, and §S2.1 adds that "the comparison is paired and de-duplicated: E7 records the default configuration once per arm family, so a median taken over the raw table would weight the default four times" — i.e. the supplement explicitly disavows the way the main-text numbers appear to have been computed. A reader checking §3.7 against §S2.1 finds a factor-of-two disagreement with no bridge.

**Fix:** Quote one set of numbers in both places, name the subset ("the 60 configurations in which only the variance estimator changes"), and delete or relabel the other.

### F1.11 [moderate] "PI" means three different procedures within §3.2, and the width penalty is quoted for one the paper rejects

**Location:** §3.2 table column "median PI width"; §3.2 closing sentence ("1.12 to 3.47 times wider … median ratio **2.29**"); `code/src/visualization/tables.py` lines 76–82; `code/experiments/e2_decomposition.py` line 69.

**Evidence:** `e2_decomposition.py` defines `pi_over_ci_width = rp.width / ci.width`, i.e. the **random-effects** PI over the CI — the procedure §3.3/§4 concludes under-covers and does not recommend. The adjacent §3.2 table's "median PI width" is the **naive** $t$ PI (for *C. difficile* I reproduce 0.941 as the median of the seven per-family naive-PI medians under Paule–Mandel, matching the quoted 0.940). Meanwhile `tables.py` builds the generated Table 2 with `pi_width = ncpi_width` — the **assembled** procedure. Three different intervals are all called "PI" in one section, and the width penalty a reader is told to expect is the one belonging to the rejected procedure. I also could not reconcile "1.12 to 3.47" with the per-row column, which contains larger values (e.g. `hiv_16s,random_forest,4,paule_mandel` has `pi_over_ci_width = 5.923`), so the aggregation level is not recoverable from the text.

**Fix:** Name the procedure in every width statement ("naive $t$ PI / CI"), recompute the headline ratio for the *recommended* interval, state the aggregation explicitly ("median over the 42 task–family combinations of the per-combination median, Paule–Mandel only"), and make the generated Table 2 use the same column as the text.

### F1.12 [moderate] The Methods description of the real-data design omits the feature that makes it an estimand-3 test

**Location:** §2 "Judging the procedures" ("remove one cohort entirely, build each interval from the remaining $K-1$, record whether it contains the removed cohort's observed AUROC").

**Evidence:** `e3_coverage_real.py` does something more specific and more interesting than that sentence conveys: the interval is built from LOCO estimates *within* $S$, each from a model trained on $|S|-1 = K-2$ cohorts (lines 53–55), whereas the target is produced by fitting the **deployed** model on all of $S$ and scoring cohort $j$ (lines 62–67) — "Step 4 is exactly what deployment looks like". So the real-data design actually targets $\theta^{\text{full}}$ with an interval whose centre is one cohort short, and is therefore centred low by the one-step gain the paper measures as +0.0118 (§3.8). None of this reaches the manuscript, which instead describes a design that sounds like it reuses the original LOCO fold values. The consequence is testable and unreported: misses should be asymmetric (more above the upper bound than below the lower).

**Fix:** State the two-level structure in §2 in one sentence, note that the centre is biased low by the measured deployment gap, and add a miss-direction breakdown (misses above vs below, per procedure and per $K$) from the `lower`/`upper`/`realised_auroc` columns already in `e3_coverage_real.csv`. This also belongs in the §4 recipe: the recommended interval describes a $K-1$-cohort model, not the model the reader will deploy.

### F1.13 [moderate] RQ5 rests on two of the eight model families, which the manuscript does not say

**Location:** §3.8 ("available for 8 of 12 task–family combinations"); §3.7 ("identical in 7 of 12 combinations").

**Evidence:** `results/e8_deployment_delta.csv` has exactly 12 rows: 6 tasks × `{logreg_l2, random_forest}`. The eight estimable values are −0.0139, −0.0010, 0.0060, 0.0113, 0.0122, 0.0170, 0.0235, 0.0417 (median +0.0118, two negative — all as reported). But "12 task–family combinations" reads, against the paper's own 42, as a subset of tasks rather than a restriction to a quarter of the families, and C5 in `research_record/05_contribution_and_questions.md` is stated without that caveat.

**Fix:** Say "two representative families (L2 logistic regression and random forest) across six tasks" wherever the 12 appears, and add it to the Limitations list.

### F1.14 [minor] Three unexplained denominators for the same fold set

**Location:** §3.1 ("720 LOCO folds"), §3.10 ("29 of 690"), §3.11 ("4 of 69 fold evaluations").

**Evidence:** `results/e1_loco_folds.csv` has 720 data rows. The prevalence baseline contributes 30 folds (6 tasks × $K$ = 3+5+4+6+3+9), so 690 is the non-trivial subset and 69 is HIV's share of it (23 model–seed combinations × 3 folds). Correct, but the reader has to derive it.

**Fix:** On first use, write "690 folds from the seven non-trivial families (the prevalence baseline's 30 folds are excluded from all performance summaries)" and use that denominator consistently.

## On contribution size, and whether the recommendation is actionable

Taking the profile's comparators as the yardstick: PMC11070729 evaluates 6 methods over 78 datasets / 11 species / 44 antimicrobials / 31 195 genomes and ships both a benchmarking workflow and per-species-antibiotic software recommendations; PMC12794626 evaluates 7 models over 5 drug screens with 4 metrics and ships `improvelib`, precomputed splits and a Parsl workflow. Against that, 36 cohorts × 8 families × 12 experiments with two simulators is a comparable amount of work, and the genre fit is fine — the profile's own keyword scan (confidence intervals in 2/10, prediction intervals in 0/10) shows the gap exists inside this journal's accepted output. I do not think "audit rather than new method" is a barrier here, and the paper is right to concede the CI-vs-PI distinction to [snell2016multivariate; riley2016external; steyerberg2019heterogeneity] on page one rather than in a rebuttal.

Two things keep it below the comparators, and both are fixable. First, the comparators deliver a reusable artefact; this paper delivers a formula plus an experiment repository. The non-trivial half of the recommendation is not the $\sqrt{1+1/K}$ interval — any reader can do that in one line — but the decomposition, which requires retaining per-fold per-sample scores and applying DeLong. `src/statistics/{intervals,decomposition}.py` already contain exactly that; packaging them as a documented function that takes a list of (y, scores) per held-out cohort and returns $(\bar\theta, \text{PI}, \hat\tau^2, \bar s^2, \text{noise share}, K)$ would convert the recommendation from advice into a deliverable, at near-zero cost. Second, the recommendation is currently under-specified at the point where it is used: a reader cannot tell from §4 which estimand the interval describes (F1.12), how often it degenerates to [0,1] at their $K$ (F1.8), or whether the CI they are allowed to keep reporting "beside" it is valid even for $\mu$ (F1.2). With F1.2, F1.7, F1.8 and F1.12 addressed, the recipe becomes genuinely usable by a working bioinformatician; without them it is a formula plus a caveat the reader cannot evaluate.

Things I checked and found sound, and that should not be changed: LOCO nested cohort hold-out is the right instrument for this question, and the nested design (E3) correctly avoids leaking the held-out cohort into its own prediction; the three estimands are conceptually well distinguished in §1; the cluster bootstrap over held-out cohorts is the right uncertainty quantification and §S1 justifies it with the right comparison; the Paule–Mandel/HKSJ algebraic identity (§3.5) is a real and well-demonstrated result, enforced by a unit test and confirmed across all 8 variant pairs in `e12_summary.csv`; the E11 AUROC-level simulator is the right answer to the central-limit objection the authors raise against their own E4 misspecification arms, and `e11_shapes.csv` confirms the kurtosis span (2.536 / 3.012 / 5.320) that §3.3 claims; the power numbers in `e6_power_grid.csv` reconcile with §3.6's type-I error statements; and the §3.8 deployment-gap values and §3.12's two reported falsifications check out exactly against `e8_deployment_delta.csv` and `research_record/05`.

## Recommendation

**Major revision.** The question is worth asking, leave-one-cohort-out hold-out is the right instrument, and most of the machinery is carefully built and honestly reported — but as it stands the audit does not discharge its own framing. It never tests whether the confidence interval covers $\mu$ (F1.2), so the paper's organising claim that the CI "answers a different question" is asserted rather than shown; it ranks a $\theta_{K+1}$ procedure against $\hat\theta_{K+1}$ procedures on one scale and then explains the outcome by the wrong mechanism (F1.3); it offers as its "decisive observation" a real-data trend that is perfectly confounded with task (F1.1); and it omits from the comparison the very procedure the literature it credits actually prescribes (F1.7). Separately, several numbers do not reconcile across the paper's own files — a degenerate baseline inflating Table 11 (F1.4), a replication claim its own numbers refute (F1.5), power figures attributed to no test and in fact computed under the test the section condemns (F1.6), and a main-text/supplement disagreement by a factor of two (F1.10). None of this requires new data or new seeds: F1.1, F1.3, F1.4, F1.5, F1.6, F1.9, F1.10, F1.11, F1.12 and F1.13 are re-analyses or rewrites of existing result files, and F1.2, F1.7 and F1.8 are additional arms in simulators and procedure lists that already exist in the repository. If they are done, the paper makes a contribution of a size this journal publishes; if the authors decline F1.2 and F1.7 in particular, the paper reduces to a confirmation of a decade-old prescription with a confounded headline, and I would not support it.
