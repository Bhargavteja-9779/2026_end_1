# Final audit and submission decision

## The verdict

> ## **READY TO SUBMIT — conditional on one human check that takes five minutes.**
>
> The science, the code, the audits and the manuscript are complete and internally
> consistent. **One thing must be confirmed by a human before submission: that
> *Briefings in Bioinformatics* accepts original research of this type.** The journal's
> author guidelines returned HTTP 403 to every automated request, so it could not be
> settled here, and sources disagree.
>
> If the answer is no, the manuscript goes to ***Bioinformatics*** (OUP, IF 5.5, verified
> 23-day median to first decision) **unchanged**. No experiment, number or claim depends
> on which of the two it is.

---

## 1 Gates, all re-run against the final tree

| Gate | Command | Result |
|---|---|---|
| Every manuscript number recomputed from result files | `audit_claims.py --strict` | **81 / 81 verified** |
| Internal consistency | `check_consistency.py --strict` | **0 problems** |
| Test suite | `pytest tests/` | **47 passed, 0 skipped** |
| Citations | `verify_citations.py` | **35 verified, 0 need attention**, 2 not machine-checkable |
| Pipeline from clean state | `run_all.py --mode quick` | **exit 0, 82 s** |
| Published results unaffected by a quick run | MD5 over `results/*.csv` | **identical** |

The first two exit non-zero on any mismatch. They are gates, not reports.

## 2 Against the mandate's absolute rules

| Rule | Evidence |
|---|---|
| Nothing fabricated | Every number traces to a result file; the audit regenerates all 81 and fails on mismatch |
| No result without an executed experiment | E1-E10 all ran; `results/` holds the files |
| Failures reported, not hidden | HIV transfers below chance (0.345-0.446); reported with a cause, not dropped |
| Negative results not hidden | The paper's central recommendation **is** a negative result: our own method does not beat the simple one |
| No baseline weakened | Eight families, identical preprocessing, splits and tuning budget; tuning helps baselines (+0.048 AUROC) and is reported |
| No seed chosen after seeing results | Seeds fixed in config; seed noise reported as a finding (RF up to 0.089) |
| Every major component ablated | E5 ablates A-D; two of four do nothing, and that is reported |
| No SOTA claim | The words "novel", "first to" and "state-of-the-art" appear **nowhere** in the manuscript |
| Reviewer rounds genuinely differ | Ten rounds, ten distinct angles; each found something the previous nine did not |
| Serious flaws fixed in the research, not the wording | Round 1 replaced Wilson with a cluster bootstrap and widened every interval; round 6 rewrote the novelty claim; round 8 corrected a figure that argued against the paper |

## 3 The ten rounds, and what each cost

| # | Angle | The finding that mattered |
|---|---|---|
| 1 | Statistician | Wilson intervals assumed independence the design violates — ~3× too narrow. Replaced with a cluster bootstrap; **all intervals widened** |
| 2 | Microbiome | Core-vs-union feature space untested; adding it **inverted** the concern |
| 3 | ML methodology | A pooled-median artefact suggested tuning tripled τ̂; the paired comparison shows max \|Δτ\| 0.0107 |
| 4 | Reproducibility | `--mode quick` **silently overwrote published results**; fixing it broke 13 tests into silent skips |
| 5 | Clinical | Calibration transfers ~1.9× worse than discrimination — a new result, now in the paper |
| 6 | Novelty | **The novelty framing was wrong.** The CI-vs-PI distinction is decade-old prior art. Rewritten and conceded on page 1 |
| 7 | Simulation | Misspecification arms silently changed four headline numbers by averaging into the main result |
| 8 | Figures | The coverage figure **accented the procedure the paper argues against**; the power figure used the wrong τ, and the error had reached the prose |
| 9 | Associate editor | The venue may not accept original research — the top open risk |
| 10 | Final adversarial | Five uncited references; and my own consistency checker was wrong twice |

## 4 What this paper does not do

Stated in the manuscript, not only here:

1. **No systematic literature review.** The four novelty absences are "searched for and not found".
2. **Gut microbiome only** — one body site, though five diseases and two technologies.
3. **Steyerberg et al. 2019 read only in part** (~first third; publisher 403, PMC copy truncated). Claims about its contents are hedged accordingly.
4. **Two JMLR references not machine-verifiable** (no DOI, not in PubMed) — flagged, not silently passed.
5. **Misspecification arms test feature-level, not AUROC-level, non-normality** — the CLT flattens the difference.
6. **Coverage analysis needs K ≥ 4**, so the two three-cohort tasks, where the problem is worst, contribute to the decomposition but not to the coverage result.
7. **One machine, one library set, no container image.**
8. **Journal formatting requirements unverified** — word limits, abstract format, Key Points, reference style, figure limits.

## 5 The submission package

| | |
|---|---|
| `submission/Final_Manuscript.docx` | 22 pages, US Letter, double-spaced, continuous line numbers, 9 tables, 37 numbered references |
| `submission/Cover_Letter.docx` | 2 pages |
| `figures/` | 13 PDFs, citation-ordered, colour-vision-deficiency validated |
| `code/` | Complete, 47 tests, quick and full modes |
| `FILE_MANIFEST.md` | 312 files, 29.2 MB |

**Before a human submits:**

1. Open the live author guidelines and confirm the article type. *(This is RISK 1.)*
2. Confirm word limit, abstract format, Key Points and reference style against the house style.
3. Add authors, affiliations, ORCIDs, funding, conflicts and contributions — the manuscript marks each *(to be completed by the authors)*.
4. Confirm the two JMLR references by hand.

---

## 6 Why "ready" and not "not ready"

The work is finished: the experiments ran, every number is machine-verified, the figures and
tables regenerate from the results, ten review rounds each found and fixed something real,
and the claims are now narrower than when they started. The one unresolved item is a fact
about a website that an automated client is not permitted to read — not a gap in the
research, and not something more analysis would close.

The honest statement is therefore not "not ready". It is: **ready, and here is the single
thing a human must check first, and the fallback if it fails.**
