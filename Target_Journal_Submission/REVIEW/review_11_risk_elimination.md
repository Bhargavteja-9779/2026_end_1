# Round 11 — removing the rejection risks

The brief for this round was not to find new problems but to **eliminate** the ones already
on the list. Eight risks stood; five are now closed by evidence or new experiments, two are
reduced, one is irreducible. The round also found a severe formatting defect in a document
I had already declared ready.

---

## R11.1 (CRITICAL, self-inflicted) The shipped DOCX was broken from §3.6 onward

**Finding.** The converter treated a single-line `$$...$$` equation as the *opening* of a
multi-line block. It then swallowed every following paragraph up to the next display
equation and emitted the lot as one centred italic blob, with raw `###` and `**` on the
page. Sections 3.6 and 3.7 — power and robustness — were unreadable.

**Why it survived.** The OOXML schema validator passed. The word count was 98.3% of the
source, so nothing appeared lost — and nothing *was* lost; it was all present and all
mis-formatted. I had rendered and read pages 1, 6, 8, 12, 19, 20 and 22. The damage began
on page 14. **Spot-checking pages does not catch a defect that is not on the pages you
spot-check**, and I declared the package ready on exactly that evidence.

**Fix.** The single-line case is handled, with a comment recording the failure. More
importantly, `scripts/check_rendered_docx.py` now scans **the text layer of every page**
for LaTeX delimiters, LaTeX commands, markdown headings, emphasis markers, table pipes,
rules and unnumbered citation keys. It is a gate, not a report. Both documents now scan
clean across all 28 pages.

**Two smaller leaks the new scan caught immediately:** `$t$` nested inside bold emphasis
(the bold span matched first and emitted the maths literally — fixed by recursing into
emphasis), and `\Phi` missing from the symbol table.

## R11.2 Journal scope — closed by asking a different source

The guidelines are still behind HTTP 403, so I stopped trying to read the policy and
measured the behaviour instead. PubMed: **1179 of 1358** *Briefings in Bioinformatics*
articles in 2025–2026 are not reviews (86.8%), and the journal published *"Label quality
and benchmark design undermine TCR-pMHC model assessment for novel epitopes"* (2026,
doi `10.1093/bib/bbag698`) — a critical audit of evaluation practice reporting a negative
finding, which is this paper's genre exactly. The "Problem Solving Protocol" type is in
active use. Recorded in `journal_selection/scope_verification.md`.

## R11.3 "Where is the contribution?" — closed by exhaustive search (E12)

The marginal ablation could not rule out that *some other* combination of components beats
the simple interval. All 16 were therefore evaluated on the E3 design — 10 368 evaluations,
24 held-out cohorts — under a rule fixed before the run.

**None beats it.** Six get closer to nominal (0.939 vs 0.971) but all are wider, the best
by 43%. The finding is no longer "our method failed" but "the simple interval is not
improved upon, and here is the exhaustive evidence". HKSJ is inert in all **8** pairs that
differ only in it — the algebraic identity confirmed across the space, not at one point.

## R11.4 Simulator realism — closed by building what the paper said it had not (E11)

The manuscript admitted the right experiment "would need a generator injecting
heterogeneity directly into the per-cohort AUROC. We have not built one." Now built: a
binormal construction solving $d_g = \sqrt{2}\,\Phi^{-1}(\theta_g)$, so the between-cohort
AUROC distribution is set directly at matched mean and spread. Realised kurtosis spans
**2.54 to 5.32**, against 3.12–3.65 for the feature-level arms.

Over 36 000 further evaluations the **recommended simple $t$ interval moves by 0.004**
across those shapes; the naive confidence interval the field reports moves by **0.049**.
The procedure we recommend is the least sensitive to the assumption we were worried about.

## R11.5 Prior art — the closest paper was being read under the wrong identifier

The audit had recorded Steyerberg et al. 2019 as readable only in part. Resolving the DOI
properly revealed the PMC identifier in use pointed at **an unrelated paper on myeloma
staging**. The correct article (PMC6772012) is fully available, and was read.

It does *more* than previously credited — leave-one-study-out validation, a pooled
$c$-statistic with both a confidence interval and a prediction interval, the observation
that the two coincide without heterogeneity — and the manuscript now says so. What it does
not do: **the word "coverage" does not appear in it.** Prescription is not validation. The
concession is more generous and the contribution sharper.

## R11.6 Two more closures

- **Unverifiable references.** The two JMLR entries are now verified against the journal's
  own table of contents at jmlr.org, which the verifier gained as a third source. All 37
  references verified, 0 needing attention. Real author lists replaced a blanket
  "<first author> et al." that named one person as several.
- **Second environment.** numpy 2.3.5 / scipy 1.16.3 / pandas 2.3.3 against 2.5.3 / 1.18.1 /
  3.0.5: E2 **bit-identical (MD5 equal)**, E1 model fitting **max difference 0.000e+00**.
  The code does fail on scikit-learn 1.7.2, which `requirements.txt` already predicted; the
  pin is now tested rather than asserted.

## R11.7 What was deliberately *not* done

**RISK 4, the single-modality corpus, is not closed.** Adding transcriptomic cohorts means
harmonising GEO series and parsing phenotypes from free-text metadata. Getting a label
wrong would be a worse failure than the limitation it fixes, and I could not verify the
labels to the standard the rest of this work is held to. The manuscript instead makes
explicit something previously implicit and true: the simulations contain no microbiome
structure at all, so the interval behaviour is not an artefact of the assay. The corpus
limitation stands as limitation (iv), and a referee may press it.

**RISK 2 cannot be eliminated.** The distinction is prior art. A referee may judge the
empirical contribution insufficient; that is an editorial judgement, not a defect.

---

## Verdict

One critical defect found — in work I had already called ready — and fixed, with an
automated gate so it cannot recur. Five risks closed on evidence, two reduced, one
irreducible and one declined on integrity grounds and said so. Gates: **94/94 claims,
0 consistency problems, 53 tests, 37/37 citations, 0 render problems over 28 pages.**
