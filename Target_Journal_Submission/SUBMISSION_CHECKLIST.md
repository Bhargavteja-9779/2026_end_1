# Submission checklist

For whoever submits this. Items marked **MUST** could not be settled from here and will
cause a desk rejection or a wrong submission if skipped.

## MUST — verify in a browser before submitting

The journal's author guidelines are unreadable from an automated client: HTTP 403 from
`academic.oup.com/bib/pages/author-guidelines` and from `.../pages/General_Instructions`,
on two independent routes, and 404 on the legacy URL. Everything below therefore rests on
a search-engine snippet of the official page and on aggregator sites, which disagree with
each other. **Open the guidelines and confirm:**

- [ ] **Article type.** The listed types appear to be Reviews, Case Studies, Position
      articles (by invitation) and Letters — with no plain "research article". This work
      is an empirical audit of evaluation methodology; **Case Study** is the least bad
      fit but the fit is not clean. Confirm the right category, and change it if the
      editorial office would.
- [ ] **Word limit for that type. OPEN RISK, WORSE AGAIN AFTER REVISION 3.** Reported
      figures: Reviews 2000–7000, Letters 500–1000, Case Studies 5000 (aggregators only,
      unconfirmed). **The body is 10422 words** (title page, abstract, references, legends
      and supplement excluded), up from 5666 at first submission, 7892 after revision 1 and
      9248 after revision 2. Revision 1 added seven analysis arms; revision 2 added the
      comparator arm and the prior-art positioning; revision 3 added the third power arm,
      the per-$K$ degeneracy profile, the dependence corrections and the retractions they
      forced — about 1480 words, of which three compression passes recovered 310 and the
      supplement absorbed the algebra and the correction record. A snippet of the official
      page says manuscripts exceeding the limit by 1000 words or more are usually returned
      immediately, so under a 5000 or a 7000 limit this would now be returned on sight.
      **Resolve the limit before resubmitting.** Comparator medians for this journal are a
      8774-word body (IQR 6829–9391), so the body is now **outside** that IQR, where after
      revision 2 it was inside it. If the limit is 5000 or 7000, the
      editable margin is Section 3.3: moving the mu-coverage, truncation and
      miss-direction sub-analyses wholesale into the supplement recovers about 700 words
      without losing a finding, the new comparator paragraphs about 250, and the
      Limitations list about 400 more. That still would not reach 5000, so a 5000 limit
      means choosing which results leave the main text — an author decision, not a
      trimming one.
- [ ] **Whether the word count includes** the abstract, references, legends and tables.
      Ours excludes all four.
- [ ] **Limits on figures, tables and references.** We have 14 figures, 15 tables, 52
      references. No limit could be verified; the comparator median for this journal is 58
      references (IQR 47-70), so the count is ordinary for what it prints.
- [ ] **Structured-abstract headings and Key Points.** Ours follow the format seen in
      recent issues, not a guideline we could read.

## MUST — supply

- [ ] **ORCID** for each author (the journal requires it for the submitting author).
- [ ] **Author names, affiliations, contributions and a corresponding address.** The
      manuscript ships with these deliberately blank rather than invented.
- [ ] **Funding statement.** None is claimed; confirm this is correct for your institution.
- [ ] **Competing interests.**
- [ ] **Data availability statement** — already drafted in the manuscript; check it matches
      the journal's required wording.

## Files to upload

| file | what it is |
|---|---|
| `submission/Final_Manuscript.docx` | main document, line-numbered, 39 pages |
| `submission/Supplementary_Material.docx` | supplement S0–S4, 18 pages |
| `submission/Cover_Letter.docx` | cover letter, 2 pages |
| `figures/` | 14 figures as PDF. They are named `fig1_design.pdf` … on disk; rename each to the `submission_name` column of `figure_manifest.csv` when uploading |

The `.pdf` beside each `.docx` in `submission/` is a render used for checking, not a file
to upload.

## Already done — no action needed

- [x] Every quantitative claim recomputed from released result files (297/297).
- [x] Internal consistency checked across manuscript, figures and tables (0 problems).
- [x] All 52 references verified against Crossref/PubMed by DOI (0 need attention).
- [x] Every page of all three documents scanned for markdown or LaTeX that leaked through
      the converter (0 problems over 35 pages).
- [x] Test suite: 78 tests, none skipped.
- [x] Both DOCX files pass OOXML schema validation and open cleanly.

## Known risks the submitter should be aware of

`REVIEW/rejection_risk_report.md` holds all ten in full. The two that are open and cannot
be closed from here:

- **The core statistical distinction is not new** (RISK 2). The paper says so on its first
  page and cites the clinical-prediction-model literature that established it. The defence
  is that the contribution is the *audit*, and that a 234-paper survey shows the
  distinction is essentially absent from this literature in practice.
- **Article type and word limit unverified** (RISK 10). See the top of this file.
