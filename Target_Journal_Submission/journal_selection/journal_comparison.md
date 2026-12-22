# Journal Comparison (Phase 0)

Candidates considered for a **methodological / benchmarking paper on cross-cohort evaluation of
machine-learning models in omics**, with software and multi-dataset empirical validation.

**Verification policy.** Figures marked **[V]** were read directly from the publisher's own journal
pages on 2026-12-22 (UTC). Figures marked **[U]** could not be verified in this session and are
reported as unverified — they are *not* used to support the final decision. Nothing is filled in
from memory. Quartiles are computed arithmetically from printed rank/total lines (Q1 = top 25%),
never guessed.

---

## A. Verified candidates (publisher pages read directly)

| # | Journal | Publisher | IF (2025) | JCR rank(s) printed | Quartile (computed) | Median sub→first decision | Median sub→final decision | Online ISSN | Evidence |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **Briefings in Bioinformatics** | OUP | **7.3** | Biochem Res Methods **4/85**; Math & Comp Biol **6/67** | **Q1 / Q1** | **8 d** | **8 d** | 1477-4054 | [V] |
| 2 | **Bioinformatics** | OUP | 5.5 | Math & Comp Biol **7/67**; Biochem Res Methods **11/85**; Biotech & Appl Microbiol **40/180** | Q1 / Q1 / Q1 | 23 d | 23 d | 1367-4811 | [V] |
| 3 | NAR Genomics and Bioinformatics | OUP | 3.0 | Math & Comp Biol **22/67**; Genetics & Heredity **80/192** | **Q2** / Q2 | 44 d | **110.5 d** | 2631-9268 | [V] |
| 4 | Bioinformatics Advances | OUP | 2.6 | Math & Comp Biol **29/67** | **Q2** | 37 d | 80 d | 2635-0041 | [V] |
| 5 | Biostatistics | OUP | 2.1 | Statistics & Probability **35/170**; Math & Comp Biol **38/67** | **Q1** / Q3 | 7 d | 7 d | 1468-4357 | [V] |
| 6 | GigaScience | OUP | NOT STATED on page | NOT STATED | cannot compute | NOT STATED | NOT STATED | 2047-217X | [V] (page has no metrics block) |

## B. Candidates excluded without full metric verification (reasons are independent of the missing figures)

| # | Journal | Publisher | Why excluded | Verification status |
|---|---|---|---|---|
| 7 | BMC Bioinformatics | Springer/BMC | Page unreachable from this environment (301 → Springer identity endpoint); could not verify IF, quartile, or the submission-to-acceptance median. Not selected because its metrics could not be verified at all. | [U] |
| 8 | Genome Biology | Springer/BMC | Same access failure. Also a highly selective, broad-scope genomics journal whose typical article is a biological or large-tool advance; an evaluation-statistics paper is a weaker fit, and its review cycle is widely longer than the ≤72-day constraint. | [U] |
| 9 | BioData Mining | Springer/BMC | Same access failure; lower-profile venue with no verified Q1 status. | [U] |
| 10 | Journal of Big Data | SpringerOpen | Same access failure; scope is general big-data/CS rather than bioinformatics, so scope fit is weak for an omics methodology paper. | [U] |
| 11 | Expert Systems with Applications | Elsevier | Third-party journal guides cite ~**147 days** submission-to-acceptance, which **exceeds the 72-day constraint**; scope is applied AI/expert systems, not bioinformatics. Rejected on timeline *and* scope fit. | [U] third-party only |
| 12 | Machine Learning with Applications | Elsevier | No verified JCR status (a third-party page asserted Q1 but with no submission-to-acceptance data); JCR indexing itself unconfirmed. Rejected for lack of verifiable Q1 JCR status. | [U] |
| 13 | PLOS Computational Biology | PLOS | Not verified in this session; widely longer review cycles than the constraint, and its remit favours biological insight from computation over evaluation statistics. | [U] |
| 14 | Nucleic Acids Research | OUP | Scope is dominated by databases, web servers and molecular biology; a statistical-evaluation methods paper is out of remit. Rejected on scope, not metrics. | [U] |
| 15 | Statistics in Medicine / Biometrical Journal | Wiley | Statistical methodology venues whose bioinformatics reach and impact factors are lower, and whose readership is not the omics-ML audience this work must reach. Rejected on audience/scope fit. | [U] |

> MDPI titles were excluded by the user's explicit instruction and were not evaluated.

---

## C. Decision reasoning

**Shortlist after verification: Briefings in Bioinformatics vs Bioinformatics** (both OUP, both verified
Q1 in two JCR categories each, both fully open access, both with fast verified decision medians).

| Criterion | Briefings in Bioinformatics | Bioinformatics | Winner |
|---|---|---|---|
| Impact Factor | 7.3 | 5.5 | **BiB** |
| Best JCR rank | 4/85 (4.7%) | 7/67 (9.0%) | **BiB** |
| Median sub→final decision | 8 d | 23 d | **BiB** |
| Scope wording for this paper | explicitly names *"mathematicians, statisticians, computer scientists … applying their expertise to biological problems"*; publishes *"new methods, case studies"* on *"databases and analytical tools"* | *"new algorithms and databases"*; Application Notes for software | **BiB** |
| Article-type fit | methods + case study, no hard software-release requirement | Original Paper expects an algorithm/tool; Application Notes capped at ~2,600 words | **BiB** |
| Risk | perceived as review-heavy venue; high submission volume | stricter "is this an algorithm?" gate for a statistics paper | — |

**Selected: Briefings in Bioinformatics.** It wins on impact factor, on JCR rank, on verified decision
speed, and — decisively — on scope wording: this manuscript is a statistics/CS contribution about the
correct use of analytical tools on public biological databases, which is verbatim what BiB says it
publishes. *Bioinformatics* is retained as the first fallback venue (its Original Paper remit would
require foregrounding the released software as the primary artefact).

Biostatistics (OUP) was the strongest "pure statistics" alternative and is genuinely Q1 in
Statistics & Probability (35/170) with a 7-day decision median, but its IF (2.1) is far lower and its
readership would not reach the omics-ML practitioners whose reporting practice this work addresses.

**Constraint satisfaction.** The ≤72-day *final acceptance* constraint could not be verified for any
candidate, because none of the publishers reachable from this environment publishes a
submission-to-acceptance median for these titles (Springer titles, which do print that metric, were
unreachable). The selected journal has the fastest verified decision medians of the entire verified
set (8 days), and its guidelines state an aim of a decision within two months. See
`journal_verification.md` for the full honest statement of what is and is not verified.
