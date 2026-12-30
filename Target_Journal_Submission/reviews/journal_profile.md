# Journal profile: *Briefings in Bioinformatics* (Oxford University Press)

Written for the internal review round. Everything here is measured or quoted from a
source named below. Where something could not be established, it says so rather than
guessing.

**Accessed:** 29–30 December 2026.

---

## 1. What could and could not be verified

The journal's author-guidelines page is partly machine-readable and partly not. Several
attempts, by two routes, gave these results:

| Source | Result |
|---|---|
| `academic.oup.com/bib/pages/author-guidelines` | HTTP 200, but the text is truncated at ~42,700 characters, inside the "Read and Publish" charges section. Re-reads at higher offsets return the same tail. |
| `academic.oup.com/bib/pages/General_Instructions` | HTTP 403 Forbidden |
| `academic.oup.com/bib/pages/About` | HTTP 403 Forbidden |
| `academic.oup.com/pages/.../ai-use-policy` | HTTP 403 Forbidden |
| direct `curl` to the guidelines page | HTTP 403 Forbidden |

**Established from the guidelines page (verbatim quotes in §2).** Peer-review model;
whether review reports are published; the AI/LLM policy; open-access status; the data
availability requirement; reviewer count; submission volume and overall selectivity.

**NOT established.** The list of article types and the word limit for each; the rule for
exceeding a limit; whether a word count includes abstract, references, legends or tables;
limits on figures, tables or references; the definition distinguishing a "Case Study"
from a "Review". These were in the part of the page that would not load. **No figure for
any of these is recorded in this profile, and none should be quoted as if it were.** The
observed distributions in §3 are what accepted papers actually do, which is evidence
about norms, not about rules.

---

## 2. Journal policy, quoted

**Peer review.** "The Journal operates single-anonymized peer review, meaning that the
identity of the authors is known to the editors and to the reviewers, but that the
reviewers' identities are known only to the editors and are hidden from the authors."

**Review reports are not published.** "If your manuscript is accepted for publication, no
information about the review process or editorial decision process is published, unless
one of the authors has a role on the journal." So there is no corpus of published referee
reports for this journal to learn from — the reviewer concerns in §5 are inferred from
what accepted papers contain, not read from real reports.

**AI and large language models.** The journal follows the ISCB acceptable-use policy. Its
stated unacceptable use: "It is not acceptable to use LLMs or related technologies to
draft papers (including but not limited to text, figures, tables, and references) from a
prompt text." Disclosure is required "both in cover letters to editors and in the Methods
or Acknowledgements section of manuscripts". LLMs cannot be listed as authors, and any
LLM use producing part of the text, figures or other content "should be explicitly
declared and documented with sufficient details in the supplementary materials".

> **This is a live compliance item for our submission, not a formality.** Reviewer #9
> checks it.

**Other.** Fully open access, CC BY or CC BY-NC. A data availability statement is
required. Manuscripts are typically sent to 3 reviewers. The journal states it receives
over 2000 submissions a year and publishes fewer than a quarter of them.

**Speed** (from `journal_selection/selected_journal.md`): median submission to first
decision 8 days; median submission to final decision 8 days. Submission-to-acceptance is
**not** verified.

---

## 3. What accepted papers look like, measured

Twenty papers published 2023–2026, chosen as the closest comparators to ours: benchmark,
comparison and evaluation studies rather than narrative reviews or new-method papers.
Found through the Europe PMC REST API, restricted to this journal, open access, and that
date range. Full text was retrievable for **10**; for the other 10 only the abstract was
available through the API, and they are listed separately and excluded from the counts.

One caveat on the set: PMC12346441 is indexed as "Correction to: ..." rather than the
article itself, so it contributes nothing but its title. It is left in the list for
honesty about how the set was built.

### Measured distribution (the 10 with full text)

| Quantity | Median | IQR | Range |
|---|---|---|---|
| Body words (excluding references) | **8774** | 6829–9391 | 5138–14347 |
| Figures | **6** | 5–6 | 4–10 |
| Tables | **2** | 2–3 | 1–4 |
| References | **58** | 47–70 | 37–110 |

Word counts are of the article body with the reference list removed, counted the same way
for every paper including ours, so the comparison is like-for-like even though it will not
match the journal's own counting rule.

### How our manuscript compares

| Quantity | Ours | Accepted median | Verdict |
|---|---|---|---|
| Body words | 6629 | 8774 | **shorter than typical** — below the IQR |
| Figures | 14 | 6 | **more than double**, above the observed maximum of 10 |
| Tables | 12 | 2 | **far more**, against a maximum of 4 |
| References | 41 | 58 | low, at the bottom of the IQR |

Three of these are worth acting on:

1. **14 figures and 12 tables is far outside what this journal publishes.** No paper in
   the sample has more than 10 figures or 4 tables. A desk editor would notice. Much of
   ours should move to supplementary.
2. **The paper is shorter than typical while carrying more display items.** That is the
   profile of a paper whose argument lives in its figures. Reviewer #7 should judge
   whether the prose carries the argument on its own.
3. **41 references is on the low side** for a paper whose contribution is partly a claim
   about what the literature does and does not do.

### The ten with full text

| PMCID | Year | Title | Words / Figs / Tabs / Refs |
|---|---|---|---|
| [PMC12286778](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12286778/) | 2025 | Benchmarking transcription factor binding site prediction models: a comp | 9750 | 5 | 2 | 110 |
| [PMC11033846](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11033846/) | 2024 | A comparative benchmarking and evaluation framework for heterogeneous ne | 6829 | 6 | 2 | 59 |
| [PMC12710473](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12710473/) | 2025 | Benchmarking single-sample gene set scoring methods for application in p | 8542 | 6 | 2 | 41 |
| [PMC12794626](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12794626/) | 2026 | Benchmarking community drug response prediction models: datasets, models | 9162 | 10 | 3 | 49 |
| [PMC10685331](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10685331/) | 2023 | An in-depth comparison of linear and non-linear joint embedding methods  | 14347 | 5 | 1 | 47 |
| [PMC10959158](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10959158/) | 2024 | Comparative analysis of models in predicting the effects of SNPs on TF-D | 9391 | 5 | 2 | 64 |
| [PMC9851325](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9851325/) | 2023 | Benchmarking cell-type clustering methods for spatially resolved transcr | 5138 | 7 | 3 | 37 |
| [PMC10939362](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10939362/) | 2024 | Cracking the black box of deep sequence-based protein-protein interactio | 8788 | 6 | 4 | 58 |
| [PMC9851299](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9851299/) | 2023 | Comprehensive evaluation of peptide de novo sequencing tools for monoclo | 6736 | 4 | 4 | 70 |
| [PMC11070729](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11070729/) | 2024 | Assessing computational predictions of antimicrobial resistance phenotyp | 8759 | 5 | 2 | 96 |

### The ten available as abstract only

Counted in neither the medians nor the ranges above.

| PMCID | Year | Title |
|---|---|---|
| [PMC10591307](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10591307/) | 2023 | The five pillars of computational reproducibility: bioinformatics and beyond. |
| [PMC11926982](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11926982/) | 2025 | Benchmarking ensemble machine learning algorithms for multi-class, multi-omics data  |
| [PMC12346441](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12346441/) | 2025 | Correction to: A comparative evaluation of computational models for RNA modification |
| [PMC11789683](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11789683/) | 2024 | Cell-type deconvolution for bulk RNA-seq data using single-cell reference: a compara |
| [PMC10805071](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10805071/) | 2024 | From G1 to M: a comparative study of methods for identifying cell cycle phases. |
| [PMC11312369](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11312369/) | 2024 | A comparison of scRNA-seq annotation methods based on experimentally labeled immune  |
| [PMC11891652](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11891652/) | 2025 | A comparison of random forest variable selection methods for regression modeling of  |
| [PMC11234228](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11234228/) | 2024 | Comparative analysis of integrative classification methods for multi-omics data. |
| [PMC10025448](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10025448/) | 2023 | PLSDA-batch: a multivariate framework to correct for batch effects in microbiome dat |
| [PMC11155197](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11155197/) | 2024 | Comparison of software packages for detecting unannotated translated small open read |

---

## 4. Statistical and methodological practice in the sample

Counted by scanning the full text of the 10 retrievable papers for each phrase.

| Practice | Papers |
|---|---|
| cross-validation | 6/10 |
| standard deviation | 6/10 |
| batch effect | 3/10 |
| Wilcoxon | 3/10 |
| statistical significance | 2/10 |
| confidence interval | 2/10 |
| ablation | 1/10 |
| bootstrap | 1/10 |
| effect size | 1/10 |
| Benjamini–Hochberg | 1/10 |
| code or data link (GitHub/Zenodo) | 8/10 |

This is a keyword scan, not a reading, so it establishes presence of the phrase and
nothing more. Two observations follow all the same, and both matter for our paper:

- **Confidence intervals appear in 2 of 10; prediction intervals in none.** That is
  consistent with the practice survey already in our supplement (§S3), which found 6 of
  234 papers using the phrase "prediction interval" and none applying one to cross-cohort
  model performance. The gap our paper addresses is visible inside this journal's own
  accepted output.
- **Reporting is mostly point estimates and standard deviations.** Our paper asks readers
  to adopt something more demanding. Reviewer #1 should ask whether it makes that case
  well enough to change practice.

---

## 5. Likely reviewer concerns

Inferred from the sample, **not** from real referee reports, which this journal does not
publish. Treat as a checklist, not as evidence.

1. **Contribution size.** The journal publishes under a quarter of submissions. A paper
   that concedes its central distinction is decade-old prior art must be very clear about
   what is new. (Reviewer #1, #2)
2. **Number of datasets.** Benchmark papers here typically span many datasets or tools.
   Ours has 36 cohorts across three corpora — defensible, but the breadth claim should be
   stated in the paper's own terms rather than assumed. (Reviewer #5)
3. **Display-item count.** See §3. (Reviewer #7)
4. **Reproducibility.** 8 of 10 link code or data. Ours does; the link must work and the
   package must actually run. (Reviewer #4)
5. **AI disclosure.** See §2. (Reviewer #9)
6. **Scope fit.** This is a bioinformatics methods journal, and our paper is an audit of
   evaluation practice rather than a new tool. `journal_selection/scope_verification.md`
   records that 86.8% of recent output is non-review, with a genre precedent at
   doi:10.1093/bib/bbag698. (Reviewer #10)

---

## 6. How the comparator set was built

Europe PMC REST API, five queries against `JOURNAL:"Briefings in bioinformatics"` with
`OPEN_ACCESS:y` and `FIRST_PDATE:[2023-01-01 TO 2026-12-31]`, on title keywords for
benchmark/benchmarking, evaluation/assessing/assessment, comparison/comparative, microbiome
machine learning, and pitfalls/leakage/generalizability/reproducibility. That gave 159
candidates. Titles matching `review|survey|perspective|era|advances and challenges` were
dropped to remove narrative reviews, and the remainder ranked by citation count. The 20
listed here are the closest to our genre.

An earlier citation-ranked query without that filter returned mostly reviews, which is
worth knowing: this journal publishes a great many of them, so a citation-sorted view of
it is not a view of its research papers.

Measurement script: `/tmp/claude-0/s/423735684077/scratchpad/profile.py` (scratchpad, not
durable). Counts come from the JATS full text: `<fig>`, `<table-wrap>` and `<ref>`
elements, and a word count of the body with `<ref-list>` and `<back>` removed.
