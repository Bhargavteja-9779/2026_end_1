# Does *Briefings in Bioinformatics* publish original research? — resolved

## The problem

The journal's own author guidelines could not be read: `academic.oup.com` returned **HTTP
403** to every automated request, across four attempts and four URLs. One secondary summary
described the journal as review-only; Wikipedia said it also publishes primary research.
This was recorded as the single highest rejection risk and as needing a human.

## How it was resolved without the guidelines

The guidelines describe policy. PubMed records **what the journal actually published**,
which is the better evidence and is machine-readable.

### 1. Most of its output is not reviews

| Query (PubMed, `"Brief Bioinform"[Jour] AND 2025:2026[dp]`) | Count |
|---|---|
| All articles | 1358 |
| Tagged `review[pt]` | 179 |
| **Not tagged as a review** | **1179 (86.8%)** |

### 2. It publishes this paper's exact genre

Sampling the most recent non-review articles returns, among others:

- **"Label quality and benchmark design undermine TCR-pMHC model assessment for novel
  epitopes."** Brief Bioinform 2026; doi `10.1093/bib/bbag698`. A critical methodological
  audit of an evaluation protocol, reporting that current practice is misleading. This is
  the same genre as the present manuscript, in the same journal, in the same year.
- **"Accuracy does not certify mechanism: a randomized-prior control for interpretable drug
  response..."** — a negative methodological control.
- **"A homology-aware benchmarking framework for antiretroviral peptide identification..."**
- **"SurvBoard: standardized benchmarking for multi-omics cancer survival models"**
  (retrieved independently by the systematic search in `research_record/`).

### 3. The article type exists

A search for `"Brief Bioinform"[Jour] AND "Problem Solving Protocol"` returns records, so
that article type — the one this manuscript targets — is in active use.

## Conclusion

**The journal publishes original methodological research, including critical audits of
evaluation practice that report negative findings. The venue selection stands and this is
no longer an open risk.**

## What is still unverified, and why it does not block submission

The 403 also blocks the *formatting* requirements: article-type word limit, abstract
structure, Key Points count, reference style, figure and table limits. These are
presentation, not acceptance. A human should confirm them against the live guidelines
before upload; none of them affects the science or would cause a desk rejection on scope.

## Method note

All counts above come from the NCBI E-utilities `esearch`/`esummary` endpoints and are
reproducible with the queries as written. They describe indexing in PubMed, which is a
proxy for the journal's policy rather than the policy itself — a strong proxy, since it is
the journal's realised output over two years, but a proxy nonetheless.
