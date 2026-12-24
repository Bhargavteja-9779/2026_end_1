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
- [ ] **Word limit for that type.** Reported figures: Reviews 2000–7000, Letters
      500–1000, Case Studies 5000 (aggregators only, unconfirmed). **The body is 5666
      words** (title page, abstract, references, legends and supplement excluded). A
      snippet of the official page says manuscripts exceeding the limit by 1000 words or
      more are usually returned immediately — so 5666 is safe against a 5000 limit by
      that rule, but not comfortably. Trim if the real limit is lower than 5000.
- [ ] **Whether the word count includes** the abstract, references, legends and tables.
      Ours excludes all four.
- [ ] **Limits on figures, tables and references.** We have 14 figures, 12 tables, 41
      references. No limit could be verified.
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
| `submission/Final_Manuscript.docx` | main document, line-numbered, 27 pages |
| `submission/Supplementary_Material.docx` | supplement S0–S4, 6 pages |
| `submission/Cover_Letter.docx` | cover letter, 2 pages |
| `figures/` | 14 figures as PDF. They are named `fig1_design.pdf` … on disk; rename each to the `submission_name` column of `figure_manifest.csv` when uploading |

The `.pdf` beside each `.docx` in `submission/` is a render used for checking, not a file
to upload.

## Already done — no action needed

- [x] Every quantitative claim recomputed from released result files (111/111).
- [x] Internal consistency checked across manuscript, figures and tables (0 problems).
- [x] All 41 references verified against Crossref/PubMed by DOI (0 need attention).
- [x] Every page of all three documents scanned for markdown or LaTeX that leaked through
      the converter (0 problems over 35 pages).
- [x] Test suite: 61 tests, none skipped.
- [x] Both DOCX files pass OOXML schema validation and open cleanly.

## Known risks the submitter should be aware of

`REVIEW/rejection_risk_report.md` holds all ten in full. The two that are open and cannot
be closed from here:

- **The core statistical distinction is not new** (RISK 2). The paper says so on its first
  page and cites the clinical-prediction-model literature that established it. The defence
  is that the contribution is the *audit*, and that a 234-paper survey shows the
  distinction is essentially absent from this literature in practice.
- **Article type and word limit unverified** (RISK 10). See the top of this file.
