# Review 2 — Novelty and prior work

> AI-assisted internal review. Not a referee report from *Briefings in Bioinformatics*.
> Reviewer #2 had read-only access, saw no other review, and did not read `REVIEW/`.

## Summary

The manuscript's page-one concession — that the confidence-interval/prediction-interval distinction is decade-old prior art from clinical prediction modelling — is real, unusually explicit, and to its credit repeated in the Key Points, Methods and Discussion. But the concession is *partial by design*: it concedes the **prescription** and reserves the **validation** ("Prescription is not validation, and it is validation that is missing", §1). That reservation is the paper's entire remaining novelty claim, and it does not survive contact with the literature. Van Leeuwen, Steyerberg, van Klaveren, Wessler, Kent and van Zwet (*Statistics in Medicine* 2025, "Empirical Evidence That There Is No Such Thing As A Validated Prediction Model"; arXiv:2406.08628) hold out whole studies, build a 95% prediction interval for the **observed** AUC in the held-out study (including that study's own standard error), compare five competing procedures head to head, measure coverage of the held-out realised AUC as a function of the number of studies used, and state the confidence-interval-versus-prediction-interval width argument in the same terms as this manuscript's Introduction. That is absence (i) as written, in the same metric, with the same target, on 1,603 validations. Separately, the statistical power of method comparison as a function of the number of datasets — absence (iv) — is a worked, cited method in the benchmarking literature (Boulesteix, Hable, Lauer & Eugster, *The American Statistician* 2015; applied with a sample-size table in Couronné, Probst & Boulesteix, *BMC Bioinformatics* 2018), which this manuscript does not cite once in 41 references.

What survives is still real and, in my view, still publishable: the transfer to **retrained** multi-cohort omics LOCO (van Leeuwen reuses published validations of fixed models, so estimand 3 and the deployment gap are genuinely this paper's), the de-confounded within-task demonstration that the *confidence interval's* next-cohort coverage falls with K (E15, Table 14 — van Leeuwen never measures CI coverage), the heterogeneity/noise decomposition across 42 task–family combinations from stored per-sample scores, the negative result on the assembled procedure, and the finding that a τ-free t interval beats τ-estimating random-effects intervals at small K — a direct frequentist counterpoint to van Leeuwen's "use empirical Bayes" conclusion. Citing that paper strengthens this one; omitting it is what makes the current framing untenable. The required work is re-positioning and citation, plus one or two added comparator arms — not new experiments.

I checked every number I relied on against `results/`. The power figures trace exactly (`results/e6_design.csv`). The practice census traces exactly (`results/e14_practice_census.csv`: frame 234, PI 6, CI 67, SD/IQR 120). One §1 sentence about those six papers does **not** trace (F2.5).

## Findings

### F2.1 [fatal] Absence claim (i) is refuted: a published study already evaluates the empirical coverage of competing next-study AUC prediction intervals by holding out studies

**Location:** §1 (the "Prescription is not validation" passage and absence list); Abstract; Key Points bullet 1; §3.5; Discussion; `research_record/10_systematic_search.md` claims A1 and A4.

**Evidence:** The manuscript reserves validation to itself in three places. §1: *"What that paper does not do — the word 'coverage' does not occur in it — is ask how often such an interval actually contains the next study's realised performance. Prescription is not validation, and it is validation that is missing."* §1: *"We are not aware of prior work that (i) **evaluates the empirical coverage** of competing next-cohort procedures by holding out whole cohorts and checking whether the interval contained the held-out cohort's realised performance."* Abstract: *"what is missing is not the prescription but evidence about how these procedures behave at the cohort counts that actually occur."*

Van Leeuwen FD, Steyerberg EW, van Klaveren D, Wessler B, Kent DM, van Zwet EW, "Empirical Evidence That There Is No Such Thing As A Validated Prediction Model", *Statistics in Medicine* 44(5):e70011, 2025 (doi:10.1002/sim.70011; arXiv:2406.08628) does all of it:

- **Design.** For each clinical prediction model they fix *n* = 1…5 validations, use those *n* observed AUCs and their standard errors **plus the standard error of study *n*+1** to build a 95% prediction interval for the *observed* AUC in study *n*+1, and record the share of held-out observed AUCs inside the interval. Their Table 1 gives the formula: `AUC^{1:n} ± 1.96 sqrt(s_{1:n}^2 + tau^2 + s_{n+1}^2)`. This is the manuscript's own nested cohort hold-out design with "observed" as the target, including the manuscript's Component C.
- **Competing procedures, head to head.** Five: fixed-effect (τ=0), random effects with REML τ, random effects with τ fixed at 0.055, and two Bayesian variants. Coverage by number of validations is their Figure 4. "When we base the prediction intervals on 5 or more studies, the coverage of the random effects model becomes close to nominal." "The two Bayesian models and the model where we set tau=0.055 always had near nominal coverage."
- **The manuscript's Introduction argument, in substance.** They argue the prediction interval for a new setting is more relevant than the confidence interval for the pooled AUC.
- **Scale.** 469 models, 1,603 external validations, τ distribution mean 0.055.

So the sentence *"it is validation that is missing"* is false, and absence (i) as worded is refuted.

Neither of the authors' own search routes could have found this: `research_record/10_systematic_search.md` A1 requires `"cross-study validation"[tiab] OR "leave-one-dataset-out"[tiab] OR "leave-one-cohort-out"[tiab]`, and A4 requires an omics term. Van Leeuwen et al. is clinical, not omics, and calls the design leave-one-study-out. The absence was an artefact of the query, not of the literature.

**Severity:** fatal (for the novelty claim as stated; the empirical work itself is unaffected).

**Fix:** Three things, in order.
1. Delete *"Prescription is not validation, and it is validation that is missing"* and the Abstract clause *"what is missing is not the prescription but evidence about how these procedures behave at the cohort counts that actually occur"*. Replace with an accurate statement of what van Leeuwen et al. established and what is left: coverage of next-setting AUC intervals has been validated for **published external validations of fixed models in cardiovascular clinical prediction**; it has not been validated for **grouped cross-validation where the model is refitted for every held-out cohort**, which is the omics protocol, introduces estimand 3 and the deployment gap of §3.8, and is the only setting in which the decomposition from stored per-sample scores is available.
2. Rewrite absence (i) to the claim that survives. Absence (ii) — that the *confidence interval's* next-cohort coverage **degrades** with K, measured within one task (Table 14) — does survive, because van Leeuwen et al. never measure CI coverage; say so explicitly and claim it as the sharper of the two.
3. Add at least one arm from their comparison. The τ-fixed-at-0.055 and empirical-Bayes procedures are the obvious referee request. The comparison is in the manuscript's favour: §3.3's result that the τ-estimating random-effects PI under-covers while the τ-free *t* interval does not is a frequentist answer to their "use empirical Bayes" recommendation. Make that dialogue explicit in §4.

### F2.2 [major] Absence claim (iv) is refuted in substance: power as a function of the number of datasets is a worked, cited method in the benchmarking literature, which the paper does not cite at all

**Location:** §1 absence (iv); §3.6; Discussion; `research_record/10_systematic_search.md` claim A3; `manuscript/references.json`.

**Evidence:** §1 claims: *"We are not aware of prior work that ... (iv) quantifies the **statistical power** of cross-cohort method comparison — the cohort count needed to detect a given difference."*

Boulesteix AL, Hable R, Lauer S, Eugster MJA, "A Statistical Framework for Hypothesis Testing in Real Data Comparison Studies", *The American Statistician* 69(3):201–212, 2015, provides exactly this: the abstract states the authors "devote special attention to power issues" and "outline a simple method of determining the number of datasets to be included in a comparison study". Couronné R, Probst P, Boulesteix AL, "Random forest versus logistic regression: a large-scale benchmark experiment", *BMC Bioinformatics* 19:270, 2018 applies it with the same structure and output as §3.6: datasets are the sampling unit, a paired test over datasets compares two methods, and the paper tabulates, at α=0.05 and 80% power, 32 datasets for δ=0.05 and 197 for δ=0.02 at a between-dataset variance of 0.01. The manuscript's "53 cohorts for δ=0.02 at τ_d=0.0178" is the same calculation with its own measured variance. Boulesteix AL, Wilson R, Hapfelmeier A, *BMC Medical Research Methodology* 17:138, 2017 supplies the framing the manuscript adopts without attribution — datasets as patients, methods as interventions.

A3's PubMed query cannot retrieve any of these, because this literature says "benchmark experiment" and "datasets", not "multi-cohort".

What is genuinely new in §3.6 is the *measured input* (τ_d = 0.0178 from DeLong-paired cross-cohort differences in omics LOCO) and the *consequence*. The claim of methodological absence is not.

**Severity:** major.

**Fix:** Delete absence (iv) as a novelty claim. Cite Boulesteix et al. 2015 and Couronné et al. 2018 in §3.6 as the source of the paired-over-datasets power framework, cite Boulesteix et al. 2017 where the paper frames cohorts as a sample from a population, and restate §3.6's contribution as supplying the quantity that framework needs and nobody has measured. Three references would also move the count (41) toward this journal's median of 58.

### F2.3 [major] The concession is incomplete: the field's own name for this protocol — internal-external cross-validation — appears nowhere, which is why the searches missed the refuting work

**Location:** §1 alias list; `manuscript/references.json`; `research_record/10_systematic_search.md`; Supplementary §S3.1.

**Evidence:** §1 lists the protocol's aliases: *"leave-one-cohort-out (LOCO), leave-one-dataset-out (LODO), leave-one-study-out, cross-study validation, grouped cross-validation"*. A grep returns **zero** occurrences of "internal-external cross-validation" or "IECV" anywhere. That is the standard term in precisely the literature the paper concedes to:

- Takada T, Nijman S, Denaxas S, Snell KIE, Uijl A, Nguyen TL, Asselbergs FW, Debray TPA, *Journal of Clinical Epidemiology* 137:83–91, 2021 — IECV used to quantify generalizability across clusters.
- de Jong VMT, Moons KGM, Eijkemans MJC, Riley RD, Debray TPA, *Statistics in Medicine* 40(15):3533–3559, 2021 — IECV as a special case of CV holding out each cluster; R package `metamisc`.
- Partlett C, Riley RD, "Random effects meta-analysis: Coverage performance of 95% confidence and prediction intervals following REML estimation", *Statistics in Medicine* 36(2):301–317, 2017 — a simulation study of exactly the coverage question §3.3 asks, concluding the conventional prediction interval is valid only when I² > 30% and study sizes are similar.
- Nagashima K, Noma H, Furukawa TA (2019) — parametric bootstrap prediction interval, motivated by poor HTS coverage at low and moderate heterogeneity.

Partlett & Riley is the most awkward omission: §3.3 and §4 attribute the random-effects prediction interval's shortfall entirely to estimand mismatch, while a 2017 paper reports a coverage shortfall for the same interval in a setting with no estimand mismatch at all.

**Severity:** major.

**Fix:** (a) Add "internal-external cross-validation (IECV)" to the alias list and the §S3.1 frame terms, and re-run the practice census with it included. (b) Cite Takada 2021 and de Jong 2021 in §1. (c) Cite Partlett & Riley 2017 in §3.3/§4 and address whether their mechanism contributes to the 0.888 coverage in Table 3. (d) Re-run the novelty searches with "internal-external cross-validation", "leave-one-study-out" and "benchmark experiment" added.

### F2.4 [moderate] Absence claim (iii) describes I², which the paper itself cites and reports

**Location:** §1 absence (iii); §3.2 and Table 2; `research_record/10_systematic_search.md` claim A2.

**Evidence:** §1 claims nobody *"decomposes the observed cross-cohort spread into heterogeneity and within-cohort sampling noise"*. But the manuscript's own decomposition output is τ̂², Q, I² and a "noise share", where noise share is, to a normalising constant, 1 − I². The paper cites Higgins & Thompson 2002 for I². Steyerberg et al. 2019 — the paper the manuscript calls "closest of all" — reports τ² and I² for the c-statistic across studies under leave-one-study-out validation.

**Severity:** moderate.

**Fix:** Reword (iii) so the novelty is the *distribution* and the *source of the within-cohort variance*, not the decomposition. Add one sentence in §3.2 noting the noise share is a monotone transform of I².

### F2.5 [moderate] A load-bearing §1 sentence about the six prediction-interval papers is contradicted by the paper's own supplement and result file

**Location:** §1; Supplementary §S3.3; `results/e14_practice_pi_papers.csv`.

**Evidence:** §1 states: *"all six were: **every one** applies it to a gene-level effect size or a hazard ratio ... and none to the cross-cohort performance reported in the same paper."* `results/e14_practice_pi_papers.csv` records, for the same six: four as gene-level effect size or hazard ratio, **PMC13301972 as an off-target concrete compressive-strength study using conformal intervals**, and **PMC13604127 as "not locatable in retrieved text"**. So four of six, not six of six. Supplementary §S3.3 states this correctly; the main text does not. In a paper whose central methodological virtue is correcting its own overstatements in public, an uncorrected overstatement inside the novelty argument is conspicuous.

**Severity:** moderate.

**Fix:** Replace the §1 sentence with the supplement's own content. The conclusion is unchanged and the sentence becomes true.

### F2.6 [moderate] Limitation (viii) says all four absences rest on a reproducible search; the repository records searches for a different set of four claims, and none for the degradation claim

**Location:** §4 limitation (viii); §1; `research_record/10_systematic_search.md`.

**Evidence:** The repository's four claims (A1–A4) are not §1's four: A1 and A4 both bear on §1(i), A2 maps to (iii) and A3 to (iv). No query targets §1's absence **(ii)** — that the confidence interval's next-cohort coverage *degrades as cohorts accumulate*. Ironically (ii) is the claim I was least able to refute: van Leeuwen et al. state the width mechanism analytically but never measure CI coverage, so Table 14's de-confounded within-task result appears to be genuinely first.

**Severity:** moderate.

**Fix:** Renumber the repository's claims to match §1's (i)–(iv), add a query for (ii), and restate §4(viii) as a short paragraph naming the prior work found at review, not a claim that no record refutes anything.

### F2.7 [minor] No positioning table, in a genre where that is the accepted remedy, and a reference list too thin to carry a claim about the literature

**Location:** §1; `manuscript/references.json` (41 entries); `reviews/journal_profile.md` §3.

**Evidence:** The profile measures accepted comparators at a median of 58 references (IQR 47–70); this paper has 41. PMC12710473 states its gaps in hedged form and never asserts nobody has done a specific thing. PMC12794626 carries a **comparison table against prior evaluation studies (Supplementary Table S1)**. This manuscript takes the hardest available route — four enumerated, falsifiable absences — with the thinnest supporting apparatus.

**Severity:** minor.

**Fix:** Add a short table (one row per prior study: van Leeuwen 2025, Partlett & Riley 2017, Steyerberg 2019, Snell 2016/2018, Riley 2016, Takada 2021, de Jong 2021, Boulesteix 2015, Couronné 2018, Bates 2024) with columns for setting, whether the model is refitted per held-out unit, target estimand, procedures compared, and whether coverage is measured. Also consider Roberts et al. 2017 (*Ecography*, blocked/grouped CV) and Hornung et al. (arXiv:2310.15108, non-standard settings).

### F2.8 [minor] The HKSJ ≡ inverse-variance identity under Paule–Mandel is presented as newly derived without checking whether it is already stated

**Location:** §3.5.

**Evidence:** The paper derives SE²_HKSJ = SE²_IV under a Paule–Mandel τ̂², reports it as "algebraically identical", and says *"We report HKSJ as a non-component rather than as a contribution"* — appropriately modest. But the identity follows in one line from the defining equation of PM and the Hartung–Knapp multiplier Q/(k−1). I did not establish either way whether it is stated in the meta-analysis literature, so I assert no prior art — only that the authors should check.

**Severity:** minor.

**Fix:** Search for a prior statement and cite it if one exists; if none is found, add one sentence saying so.

### Things I checked and found fine

- The concession itself is unusually well distributed: Abstract, Key Points bullet 1, §1, §2, §3.3 and §4. My objection is to the *scope* of the concession, not its sincerity.
- The "no new estimator" claim is honoured. The recommended interval is the textbook *t* prediction interval and is presented as such; the logit-scale arm is explicitly credited to `riley2016external`/`snell2018scale`.
- The claim that the prediction-interval remedy has not transferred to omics benchmarking survives my searches. The 234-paper census traces exactly, the journal profile's independent keyword scan agrees, and I found no multi-cohort omics paper applying a prediction interval to cross-cohort model performance. Absence (ii) also survives.
- The power numbers trace to `results/e6_design.csv` row by row.
- Minor traceability nit, not a finding: `results/e14_practice_summary.csv` records `frame_size = 220` while `results/e14_practice_census.csv` records `frame = 234`. No manuscript claim is affected, but the two should be reconciled.

## Recommendation

**Major revision.** The paper's empirical work is sound, traceable and in places genuinely first — the within-task de-confounding of the cohort-count effect (Table 14), the heterogeneity/noise distribution across 42 task–family combinations, the negative result, and the demonstration that a τ-free interval outperforms τ-estimating ones at realistic K. But its stated novelty is the wrong novelty. Having conceded the prescription, the manuscript stakes everything on being the first to *validate* it, and van Leeuwen et al. (*Statistics in Medicine* 2025) validated it first, on the same metric, with a held-out-study coverage design, five competing procedures, and the same width argument; while the power analysis of §3.6 re-derives a method Boulesteix et al. published in 2015 and Couronné et al. tabulated in 2018, from a literature these 41 references do not touch. Two of the four enumerated absences cannot be published as written. I am not recommending rejection, because nothing in the results is wrong and the fixes are citation and positioning work — a rewritten §1, a positioning table, roughly eight added references, one or two added comparator arms, and a re-run of the novelty searches with the term "internal-external cross-validation" whose omission explains the miss. Done properly, the engagement makes the paper stronger: the finding that a τ-free *t* interval is better calibrated than τ-estimating random-effects intervals at small K is a direct frequentist reply to van Leeuwen's "use empirical Bayes", and a reply is a better contribution than a claimed absence. Done improperly — by narrowing the absence claims until they are true by construction — the paper will not clear a bar that admits under a quarter of submissions.

## Coordinator's verification note

The fatal finding F2.1 was independently verified before being acted on, because a fabricated
citation here would be catastrophic. Confirmed from arXiv directly:

- arXiv:2406.08628 exists. Title "Empirical Evidence That There Is No Such Thing As A
  Validated Prediction Model"; authors Florian D. van Leeuwen, Ewout W. Steyerberg, David
  van Klaveren, Ben Wessler, David M. Kent, Erik W. van Zwet; submitted 12 June 2024;
  journal reference *Statistics in Medicine* 44(5):e70011 (2025), doi:10.1002/sim.70011.
- The prediction interval for the observed AUC, including the held-out study's own standard
  error, is in their Table 1.
- Empirical coverage is measured by leave-one-study-out: "so that we can check how often the
  observed AUCs of the left-out studies fall within the prediction interval."
- Coverage is reported against the number of studies (n = 1…5), their Figure 4.
- Five procedures; 469 models; 1,603 validations; mean τ 0.055.
- They do **not** measure coverage of a confidence interval for the mean.
- The clinical prediction models are **not refitted** — the work uses published validation
  AUCs with no access to individual patient data; only the meta-analysis is refitted.

PMID 39921554 could not be checked (PubMed returned a browser interstitial), so the DOI above
comes from the arXiv record rather than from PubMed.

The last two verified points are the paper's remaining ground: CI coverage is unmeasured
there, and without individual patient data neither the per-sample DeLong decomposition nor
the refit-per-fold estimand is available to them.
