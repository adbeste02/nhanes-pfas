# Project plan

## Assignment requirements

*Statistical Models for Data Science* final project, Option 3: design your own
statistical analysis of a real-world dataset.

**Electronic submission (50%)** — PDF due **December 10, 6:00 PM**:

- A few non-technical slides that summarize and defend the key results.
- A technical appendix showing the work in more detail.

**In-class presentation (50%)** — **December 10**:

- 4 minutes (240 seconds) on the non-technical slides. Practice to fit the
  time.
- 1–2 minutes of questions from the professor and class. The professor has
  said he may pick metrics at random and ask for an explanation in plain
  words — be ready to explain every number on every slide (R-hat, ESS,
  credible interval, Bayes factor, etc.).

## How the direction evolved

1. **Original proposal:** sensitivity of PFAS estimates to survey weighting
   and limit-of-detection handling. LOD handling was dropped once detection
   rates showed n-PFOS is 99.6% detected.
2. **Revised:** weighting + competing DAGs drawn from the PFAS literature.
3. **Professor's first reply:** don't try to adjudicate real literature DAGs;
   weighting isn't the best use of time for a stats project; consider
   Bayesian analysis with several priors.
4. **Professor's second reply (current):** perform Bayesian hypothesis
   testing; come up with a few competing DAGs and rule some out; vary the
   priors and show the effect.

The survey weighting work is complete and validated against CDC tables. It
stays in the repository as part of the portfolio version and gets one
appendix slide in the class submission.

## Research question

Which of several competing causal structures linking socioeconomic position
to serum PFOS are consistent with NHANES 2017–2018 data, and how much do
conclusions from Bayesian hypothesis tests depend on the choice of prior?

## Work plan

| Step | Output | Status |
|---|---|---|
| Data pipeline, merge, SQLite | `data/nhanes.db` | done |
| Weighted estimates, CDC validation | `output/validation_table.csv` | done |
| Specify 5 DAGs (4 + an age "control"); list implied independencies | `docs/dags.md`, dagitty screenshots | written; screenshots todo |
| Frequentist baseline per test | `output/frequentist_tests.csv` | done (T1–T3); rerun for T4 |
| PyMC models + convergence diagnostics | `output/figures/trace_T*.png`, `output/bayes_diagnostics.csv` | code written; run locally |
| Savage–Dickey Bayes factors | `output/bayes_factors.csv` | code written; run locally |
| Prior sensitivity (width sweep, skeptical, optimistic, 50% data) | `output/prior_sensitivity.csv`, `output/figures/bf_vs_prior_width.png`, `posterior_by_prior.png` | code written; run locally |
| Markov equivalence illustration | one slide | todo |
| Optional: LOO comparison | appendix table | optional |
| Non-technical slides (4–5) | PDF | todo |
| Technical appendix | PDF | todo |
| Update README for new focus | `README.md` | todo |
| Rehearse to 4 minutes | — | todo |

## Suggested slide outline (non-technical, ~4 minutes)

1. **Motivation** (30 s): firefighter PFAS comparisons against NHANES; why
   the causal structure behind PFAS disparities matters.
2. **Competing explanations** (45 s): the DAGs as simple diagrams; each makes
   a testable prediction.
3. **What the data rule out** (60 s): verdict per DAG with Bayes factors in
   plain language.
4. **How much the prior matters** (60 s): posterior stable, Bayes factor not;
   what that means for anyone using Bayes factors.
5. **What data can't tell us** (30 s): equivalent DAGs, unmeasured drinking
   water; takeaway.

## Appendix contents

Data and sample construction, variable definitions, DAG code and implied
independencies, frequentist results, model specification and priors,
convergence diagnostics, full Bayes factor and sensitivity tables, survey
weighting validation (one slide), limitations.
