# Journal Verification Record (Phase 0)

Purpose: state exactly **what was verified, how, and what could not be verified**, so that no claim
about the target journal rests on memory, inference, or a third-party aggregator.

Access date for all publisher pages: **2026-12-22 (UTC)**.

---

## 1. Sources actually read

| Source | URL | HTTP | Used for |
|---|---|---|---|
| OUP — BiB About | `https://academic.oup.com/bib/pages/About` | 200 | IF, JCR ranks, decision medians, ISSN, scope, OA status |
| OUP — BiB General Instructions | `https://academic.oup.com/bib/pages/General_Instructions` | 200 (truncated) | peer-review model, ORCID, data/code policy, licences, submission site, volume/selectivity |
| OUP — Bioinformatics About | `https://academic.oup.com/bioinformatics/pages/about` | 200 | comparator metrics |
| OUP — Bioinformatics Author Guidelines | `https://academic.oup.com/bioinformatics/pages/author-guidelines` | 200 (truncated) | comparator article types, acceptance rate |
| OUP — NARGAB / Bioinformatics Advances / Biostatistics / GigaScience About | `/nargab`, `/bioinformaticsadvances`, `/biostatistics`, `/gigascience` `pages/About` | 200 | comparator metrics |
| Web search (integrity check) | — | — | no evidence of Clarivate delisting/suppression/on-hold for BiB; third-party WoS entry lists status "Active" |

**Unreachable:** all Springer/BMC journal pages (`bmcbioinformatics.biomedcentral.com`,
`genomebiology.biomedcentral.com`, `biodatamining.biomedcentral.com`,
`journalofbigdata.springeropen.com`) returned 301 → `link.springer.com` → 303 to a Springer identity
endpoint, serving no journal content. This matters because Springer/BMC pages are the ones that
normally print a **submission-to-acceptance** median; that metric was therefore unobtainable for
every Springer candidate.

---

## 2. Verified facts for the selected journal (Briefings in Bioinformatics)

| Item | Verified value | Source wording |
|---|---|---|
| Publisher | Oxford University Press | journal site |
| Online ISSN | 1477-4054 | "Online ISSN 1477-4054" |
| Impact Factor | **7.3** | "2025 Impact Factor 7.3" |
| 5-Year IF | 8.1 | "2025 5 Year Impact Factor 8.1" |
| JCR category 1 | Biochemical Research Methods **4/85** | "(Rank by Impact Factor) 4/85" |
| JCR category 2 | Mathematical & Computational Biology **6/67** | "(Rank by Impact Factor) 6/67" |
| Quartile | **Q1 in both** (4/85 = 4.7th pct; 6/67 = 9.0th pct) | computed from printed ranks |
| Median submission → first decision | **8 days** | "2025 Median days from submission to first decision 8 days" |
| Median submission → final decision | **8 days** | "2025 Median days from submission to final decision 8 days" |
| Open access | fully OA since January 2024 | "fully open access as of January 2024" |
| Licences | CC BY, CC BY-NC, and government/Crown options | guidelines |
| Peer review | single-anonymized, typically 3 reviewers | guidelines |
| Selectivity | ">2000 submissions" per year, "publish less than a quarter of these" | guidelines |
| Data availability statement | **mandatory**; DOI-issuing repository required | guidelines |
| Submission system | ScholarOne, `mc.manuscriptcentral.com/bib` | guidelines |

## 3. Explicitly NOT verified (stated, not hidden)

1. **Submission-to-acceptance duration — NOT VERIFIED.** OUP does not publish this metric for BiB.
   The user's requirement was a ≤72-day final acceptance timeline. It cannot be confirmed for this
   journal, or for any other candidate reachable in this session. What *is* verified is the
   submission-to-**final-decision** median of 8 days, plus the journal's stated aim of a decision
   "within two months in all cases".
2. **Why the 8-day median must not be read as "acceptance in 8 days."** The median
   submission-to-final-decision equals the median submission-to-first-decision, which indicates a
   distribution dominated by manuscripts concluded at the first decision — i.e. mostly rejections,
   consistent with publishing <25% of >2000 annual submissions. For an *accepted* manuscript the
   realistic path is: first decision (8 days median, ~20 days average per the guidelines, up to the
   2-month stated aim) → author revision (author-controlled, not counted in journal metrics) →
   re-review → acceptance. Whether that totals ≤72 days is **plausible but unverified**.
3. **APC — NOT VERIFIED.** The charge is served by a SciPris calculator, not printed. The only static
   figure on the page is a **book review charge of 3625 USD**, which is not the research-article APC.
   No APC figure has been invented. Authors must read the current charge from the journal's own
   calculator before submitting.
4. **Article word/page limits — NOT VERIFIED.** The guidelines page truncated before the
   "Preparing your manuscript" limits. The manuscript was therefore written to a conservative length
   and must be checked against the current limit before submission.
5. **Acceptance rate — no percentage published.** Only "<25% of >2000 submissions" is stated. No
   acceptance-rate percentage has been fabricated.
6. **JCR database not read directly.** JCR is authenticated/paywalled. JCR status is evidenced by the
   Clarivate-sourced metrics printed by the publisher (Impact Factor, Eigenfactor, Article Influence
   Score, Immediacy Index, Cited Half-Life) plus third-party index listings. The quartiles above are
   computed from the publisher's printed rank/total lines, which is the strongest evidence obtainable
   without JCR credentials.
7. **Impact-factor year discrepancy.** One third-party page cited a 2024 IF of 7.7; the publisher
   currently prints 7.3 for 2025. The 2025 publisher figure is used.

## 4. Publication-integrity check

- No evidence found of Clarivate delisting, suppression, or "on hold" status for Briefings in
  Bioinformatics; a third-party Web of Science journal record lists "Status in WoS core: Active".
- Publisher is Oxford University Press — an established university press, not a questionable or
  hijacked outlet.
- The journal is listed in DOAJ per third-party records (not independently confirmed here).
- Caveat recorded: this is an absence-of-evidence check against public sources, not a read of
  Clarivate's own current Master Journal List, which requires an authenticated session.

## 5. Residual risk accepted

The single unmet requirement is **verified submission-to-acceptance ≤72 days**, which no reachable
publisher discloses for any suitable candidate. Rather than substitute a fabricated or third-party
figure, or drop to a weaker journal that advertises speed, the selection maximised the strongest
*verifiable* evidence of a fast cycle (8-day median to final decision, 2-month stated decision aim)
at the highest verified Q1 rank and impact factor among scope-appropriate venues.

---

## Follow-up attempt: full author guidelines (2026-12-22)

A second attempt was made to retrieve the complete author guidelines, to pin down article
types, word limits, abstract format, required sections, Key Points requirements,
reference style and the required statements.

| URL | HTTP status | Content retrieved |
|---|---|---|
| `https://academic.oup.com/bib/pages/General_Instructions` | **403 Forbidden** | none |
| `https://academic.oup.com/bib/pages/Instructions_To_Authors` | **403 Forbidden** | none |
| `https://academic.oup.com/bib/pages/Submission_Online` | **403 Forbidden** | none |

`academic.oup.com` refuses automated requests. The following therefore remain
**UNVERIFIED** and must be confirmed by a human author against the live guidelines before
submission:

- accepted article types and the word or page limit for each;
- abstract word limit, and whether a structured abstract is required;
- required manuscript sections and their order;
- whether a "Key Points" bulleted list is required, and its length;
- reference style (numbered vs author–year) and any cap on reference count;
- figure/table count limits, file formats and resolution;
- the exact wording required for data availability, code availability, funding,
  conflict-of-interest, author-contribution and ethics statements;
- supplementary material limits.

**Consequence for this submission package.** The manuscript is written to a conservative,
widely-accepted methods-paper structure (structured abstract, Key Points list,
Introduction / Methods / Results / Discussion, numbered references, all statements
present) rather than to an assumed journal-specific limit. Every item above is listed in
the final submission checklist as requiring human confirmation. No limit, section name or
statement wording in this package should be taken as verified against the journal.
