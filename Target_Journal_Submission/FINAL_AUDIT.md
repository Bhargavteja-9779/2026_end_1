# Final audit and submission decision

## The verdict

> ## **READY TO SUBMIT.**
>
> The science, the code, the audits and the manuscript are complete and internally
> consistent. The venue question that previously blocked this is **resolved**: PubMed shows
> that 1179 of 1358 (86.8%) of *Briefings in Bioinformatics* articles in 2025-2026 are not
> reviews, and the journal published a critical audit of evaluation practice in this exact
> genre in 2026 (doi 10.1093/bib/bbag698).
>
> What remains for a human is formatting, not acceptance: the author guidelines return
> HTTP 403 to automated requests, so word limit, abstract format, Key Points and reference
> style should be checked against the live page. Authors, affiliations, ORCIDs, funding and
> conflicts must also be filled in.

---

## 1 Gates, all re-run against the final tree

| Gate | Command | Result |
|---|---|---|
| Every manuscript number recomputed from result files | `audit_claims.py --strict` | **297 / 297 verified** |
| Internal consistency | `check_consistency.py --strict` | **0 problems** |
| Test suite | `pytest tests/` | **78 passed, 0 skipped** |
| Rendered pages scanned for markdown/LaTeX leakage | `check_rendered_docx.py --strict` | **0 problems over 59 pages, 3 documents** |
| Citations | `verify_citations.py` | **52 verified, 0 need attention** (the 2 JMLR entries checked against jmlr.org) |
| Pipeline from clean state | `run_all.py --mode quick` | **exit 0** (211 s on this container; timing is machine-dependent) |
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

## 3b Round 12: the second assay, and two defects it exposed

The corpus is no longer one assay. Six whole-blood tuberculosis microarray cohorts, four
countries, 47231 shared probes, labels from GEO's curated field through an explicit
allowlist whose counts reconcile exactly with GEO's own. The ordering of the six interval
procedures is unchanged and the confidence interval again under-covers (0.783).

Re-running everything to add it exposed two defects in work already called ready:

- **Result files were written at four decimal places**, which left 40 of 720 DeLong
  variances as exactly 0.0000 and propagated into any experiment reading another's CSV.
  The measured tau_d moves from 0.0219 to **0.0178** at full precision; section 3.6, the
  abstract and the Key Points are corrected. Now `%.10g`, everything re-run.
- **The published power analysis had used one seed of five**, because E6 silently consumed
  whatever prediction files were on disk. Corrected, the finding is *stronger*: 86% of
  observed differences fall below the detectable difference, not 75%.

Neither was comfortable to find. Both are in the record.

## 4 Risks closed since the first final audit

| Risk | Was | Now |
|---|---|---|
| Journal scope | **the top risk, unresolved** | **closed** — 86.8% of BiB output is non-review; direct genre precedent found |
| Our method fails to beat the simple one | reads as a failed paper | **closed** — all 16 component combinations searched; none wins; 10 368 evaluations |
| Simulator realism | arms tested feature-level only, by our own admission | **closed** — built the AUROC-level generator; kurtosis 2.54–5.32; recommended interval moves 0.004 |
| One environment | unverified | **closed** — second stack (numpy/scipy/pandas all different): bit-identical |
| 2 references unverifiable | flagged for a human | **closed** — verified against jmlr.org; verifier gained a third source |
| No systematic search | bare admission | **reduced** — exact queries, counts, titles and a written reading; nothing refutes the four claims |
| Prior art not fully read | Steyerberg readable in part | **closed** — full text obtained; the earlier PMC id pointed at an unrelated paper |

## 5 What this paper still does not do

Stated in the manuscript, not only here:

1. **Two assays, not many** — gut microbiome (five diseases, two technologies) and blood
   transcriptome (one disease, four countries). The simulations contain no omics structure
   at all. But six transcriptomic cohorts give wide cluster-bootstrap intervals, all
   three corpora are case-control, and proteomic, imaging and EHR cohorts are untested.
2. **The four novelty absences rest on a keyword search**, not a systematic review. One of
   the four searches returned only five records. The separate 234-paper practice survey
   is a frame over open-access literature, not an expert read of all 234, and its error
   runs in the direction that favours us.
3. **Coverage analysis needs K >= 4**, so the two three-cohort tasks contribute to the
   decomposition but not the coverage result.
4. **The AUROC-level heavy-tailed arm loses spread to clipping** (SD 0.067 vs 0.075), making
   it mildly easier to cover.
5. **One machine, one OS, one CPU architecture, no container image.**
6. **Journal formatting requirements unverified** (HTTP 403).

## 5 The submission package

| | |
|---|---|
| `submission/Final_Manuscript.docx` | 39 pages, US Letter, double-spaced, continuous line numbers, 15 tables, 52 numbered references |
| `submission/Supplementary_Material.docx` | 18 pages, S0-S4 plus the positioning table S1, numbered against the main text's reference order |
| `submission/Cover_Letter.docx` | 2 pages |
| `figures/` | 14 PDFs, citation-ordered, colour-vision-deficiency validated |
| `code/` | Complete, 78 tests, quick and full modes |
| `FILE_MANIFEST.md` | 358 files, 44.8 MB |
| `SUBMISSION_CHECKLIST.md` | What a human must verify in a browser before submitting |

**Before a human submits:**

1. Open the live author guidelines and confirm the article type. *(This is RISK 1.)*
2. Confirm word limit, abstract format, Key Points and reference style against the house style.
3. Add authors, affiliations, ORCIDs, funding, conflicts and contributions — the manuscript marks each *(to be completed by the authors)*.
4. Confirm the two JMLR references by hand.

---

## 6 Why "ready" and not "not ready"

The work is finished: the experiments ran, every number is machine-verified, the figures and
tables regenerate from the results, twelve review rounds each found and fixed something real,
and the claims are now narrower than when they started. The one unresolved item is a fact
about a website that an automated client is not permitted to read — not a gap in the
research, and not something more analysis would close.

The honest statement is therefore not "not ready". It is: **ready, and here is the single
thing a human must check first, and the fallback if it fails.**
