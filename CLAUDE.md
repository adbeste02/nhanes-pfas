# CLAUDE.md

Context for Claude Code sessions on this repository. Read this first.

## Who I'm working with

Alexander Beste, MS in Applied Data Science student at the University of
Chicago (graduating December 2027). BS in chemistry from Wake Forest, then two
years as a lab technician in an exposure science lab at Duke, including the
North Carolina Firefighter Cancer Cohort Study, where the lab compared
firefighters' serum PFAS against NHANES averages. That experience is the
motivation for this project.

He is newer to programming: comfortable with pandas basics and SQL
fundamentals, still learning. This repo is both a graded class project and a
portfolio piece he will discuss in internship interviews, so:

- **Explain what you change and why**, in plain language, especially for
  statistics and anything non-obvious. He needs to be able to defend every
  line in Q&A and interviews.
- Prefer small, verifiable steps: change something, run it, show the output.
- Don't silently rewrite working, validated code (see "Validated" below).
- He works on **Windows, in VS Code, with PowerShell**. Project path:
  `C:\Users\adbes\GitHub_projects\nhanes-pfas`. Give PowerShell commands, not
  bash, when he needs to run something himself.

## The assignment

Final project for *Statistical Models for Data Science*, Option 3 (analyze a
real-world dataset). Full requirements are in `docs/project_plan.md`.

- **Due December 10, 6:00 PM:** a PDF with a few non-technical slides
  summarizing and defending the key results, plus a technical appendix.
- **December 10, in class:** a 4-minute (240-second) presentation of the
  non-technical slides, then 1–2 minutes of Q&A. The professor may pick any
  metric and ask him to explain it in his own words.

## Current direction (agreed with the professor)

> Perform Bayesian hypothesis testing on this dataset. Come up with a few
> competing DAGs and rule some of them out. Vary the priors and show what
> effect that has on the results.

Earlier professor feedback that still applies:

- Do **not** try to adjudicate real DAGs from the published literature. Use a
  small, self-made set of competing DAGs.
- Survey weighting is scientifically important but is **not** the focus of
  this stats project. It gets a brief appendix note only.

Method plan (details in `.claude/skills/bayesian-dag-testing/SKILL.md`):

1. Specify four competing DAGs over income, education, age, sex,
   race/ethnicity, and serum PFOS. Each implies testable conditional
   independencies.
2. Turn each implication into a test on one regression coefficient.
3. Frequentist baseline for each test.
4. Bayesian models in PyMC; Bayes factors via the Savage–Dickey density ratio.
5. Prior sensitivity: sweep prior width; show the posterior barely moves while
   the Bayes factor can change a lot (Lindley's paradox). This is the likely
   headline.
6. Point out the limit: DAGs in the same Markov equivalence class cannot be
   distinguished by any amount of data.
7. Optional robustness: LOO model comparison with ArviZ.

## Status

Done and validated:

- Download pipeline, merge on `SEQN`, SQLite database (`data/nhanes.db`).
- Survey-weighted geometric means with design-based variance (Taylor
  linearization), reproduced against CDC's published biomonitoring tables.

Not started:

- Everything in the method plan above. `src/dag_models.py` and part 2 of
  `src/run_analysis.py` predate the professor's feedback; they fit weighted
  frequentist regressions under placeholder adjustment sets (some referencing
  `egfr` and `bmi`, which are not merged). Reuse or replace them, but tell
  Alexander what you're doing.
- `README.md` still describes the old focus (survey design + DAG sensitivity)
  and needs updating once the Bayesian analysis exists.

## Validated — rerun checks if you touch these

`src/survey_stats.py`, `src/build_database.py`, `src/download_data.py`, and
`src/config.py` produce numbers that match CDC's published tables. If you
modify any of them, rerun `python src/validate.py` and confirm the
"Age 20 and older" n-PFOS row still shows a geometric mean of about 3.11 with
n = 1,616.

## Key facts (verified against the actual files)

- Cycle: NHANES 2017–2018 (suffix `J`).
- `DEMO_J.xpt`: 9,254 rows. `PFAS_J.xpt`: 2,133 rows (the PFAS subsample).
- Adults 20+ in the subsample: 1,765, of whom 1,616 have PFAS results.
- All variable names in `src/config.py` exist in the files (no warnings).
- Primary outcome: linear PFOS, `LBXNFOS`, analyzed on the log scale.
- Detection: n-PFOS is below the LOD in only 0.4% of samples, so
  limit-of-detection handling is not a material issue (that idea was dropped).
- Weighted, design-based geometric mean of n-PFOS, adults: 3.11 ng/mL
  (95% CI 2.86–3.38), design degrees of freedom 15, design effect about 2.06.

More data gotchas in `.claude/skills/nhanes-data/SKILL.md`.

## Running things

```powershell
pip install -r requirements.txt
python src/download_data.py     # fetch DEMO and PFAS from the CDC
python src/build_database.py    # merge, filter to adults, write data/nhanes.db
python src/validate.py          # reproduce CDC table rows
python src/frequentist_tests.py # OLS baseline for the DAG tests
python src/bayes_tests.py       # PyMC models + Savage-Dickey Bayes factors
python src/prior_sensitivity.py # refit under many priors; headline figures
python src/run_analysis.py      # legacy weighting + DAG comparison
```

PyMC on Windows: `pip install pymc arviz` works. PyTensor may warn that no C
compiler was found; that only slows sampling. Mention it if it appears rather
than spending time fixing it. If sampling is too slow, `pip install nutpie`
and pass `--sampler nutpie` to bayes_tests.py or prior_sensitivity.py.

## Conventions

- Never commit data. `data/`, `*.db`, and `*.xpt` are gitignored; the
  download script is the reproducible source.
- Keep analysis code in `src/` as importable modules with docstrings that
  explain the statistics, not just the code. Notebooks go in `notebooks/` and
  should call into `src/`.
- Write result tables to `output/` as CSV and figures as PNG, named so they
  can go straight into slides.
- State simplifications openly in code comments and the README. Known ones:
  the Bayesian models are unweighted; education is treated as a numeric scale
  or a college-degree indicator.
- Don't compare candidate causal models by R² or fit alone; fit is not
  evidence of causal structure.
- Don't interpret covariate coefficients causally from a model built to
  estimate a different effect (the Table 2 fallacy).
- Commit in small steps with descriptive messages.

## Things to avoid

- Don't present a Bayes factor estimated where the posterior density at zero
  is essentially zero as a precise number; report it as a bound (see the
  skill file).
- Don't let the project sprawl. A tight analysis defended well in four minutes
  beats a broad one.
