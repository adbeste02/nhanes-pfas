---
name: bayesian-dag-testing
description: Methodology for this project's core analysis — specifying competing DAGs, deriving their testable conditional independencies, and testing them with Bayesian models in PyMC using Savage–Dickey Bayes factors and prior sensitivity sweeps. Use this whenever working on DAGs, adjustment sets, conditional independence tests, PyMC models, priors, MCMC diagnostics, Bayes factors, LOO comparison, or the prior-sensitivity results, even if the request only mentions one piece (e.g. "fit the model", "add a prior", "make the posterior plot").
---

# Bayesian hypothesis testing of competing DAGs

## The logic, in one paragraph

Every DAG implies conditional independencies ("given age, sex and race,
income carries no further information about PFOS"). If the data clearly
contradict an implied independence, that DAG is ruled out. Each implication
reduces to a hypothesis about one regression coefficient being zero, which a
Bayes factor can test. The limit: DAGs in the same Markov equivalence class
imply identical independencies, so no amount of data separates them. The
final story should show both halves — some DAGs ruled out, some survivors
indistinguishable.

## Variables

Analysis population: adults 20+ in the 2017–2018 PFAS subsample, complete
cases on the variables in each model.

| Name | Source | Treatment |
|---|---|---|
| `log_pfos` | log of `LBXNFOS` | outcome |
| `income_poverty` | `INDFMPIR` (0–5, capped) | continuous, standardized |
| `education` | `DMDEDUC2` (1–5; 7, 9 = missing) | numeric 1–5, or `college = (education == 5)` |
| `age` | `RIDAGEYR` (80 = top-coded) | continuous, standardized |
| `sex` | `RIAGENDR` (1 male, 2 female) | indicator `female` |
| `race_eth` | `RIDRETH3` | categorical; reference = non-Hispanic White (3) |

**Standardize continuous predictors** (subtract mean, divide by SD) before
fitting. This makes coefficient priors interpretable and comparable, which the
prior-sensitivity analysis depends on. Report effects back on interpretable
scales in the slides (e.g. % change in PFOS per 1 SD of income:
`100 * (exp(beta) - 1)`).

## The four DAGs

Paste each into dagitty.net to draw it and list its implied conditional
independencies — screenshots of that list go in the appendix.

```
DAG1 "income doesn't matter"
  Age -> Income; Age -> PFOS; Sex -> PFOS; Race -> Income; Race -> PFOS
  (no Income -> PFOS)
  Implies: PFOS ⟂ Income | Age, Sex, Race

DAG2 "income affects PFOS"
  DAG1 plus Income -> PFOS
  Implies: the income coefficient is nonzero after adjusting for Age, Sex, Race

DAG3 "education works only through income"
  Education -> Income -> PFOS, plus Age, Sex, Race as confounders
  (no Education -> PFOS)
  Implies: PFOS ⟂ Education | Income, Age, Sex, Race

DAG4 "education is what matters"
  Education -> PFOS, Education -> Income, plus confounders
  (no Income -> PFOS)
  Implies: PFOS ⟂ Income | Education, Age, Sex, Race
```

Each implication maps to one coefficient:

| Test | Model | Coefficient | H0 (independence holds) |
|---|---|---|---|
| T1 | `log_pfos ~ income + age + female + race` | income | DAG1 survives |
| T2 | `log_pfos ~ income + education + age + female + race` | education | DAG3 survives |
| T3 | same model as T2 | income | DAG4 survives |

DAG2 is the complement of DAG1 under T1. Refine this set if dagitty shows an
implication not listed here, but keep it to roughly four DAGs.

## Frequentist baseline

For each test, fit OLS with `statsmodels` and report the coefficient, 95% CI
and p-value. This gives the "frequentist vs Bayesian" comparison the
professor's course emphasizes. Unweighted, to match the Bayesian models.

## Bayesian model (PyMC)

```python
import pymc as pm

with pm.Model() as model:
    intercept = pm.Normal("intercept", mu=0, sigma=5)
    beta = pm.Normal("beta", mu=0, sigma=prior_sd, shape=X.shape[1])
    sigma = pm.HalfNormal("sigma", sigma=2)
    mu = intercept + pm.math.dot(X, beta)
    pm.Normal("y", mu=mu, sigma=sigma, observed=y)
    idata = pm.sample(draws=2000, tune=1000, chains=4,
                      target_accept=0.9, random_seed=42)
```

- Give the coefficient being tested its own named variable (e.g.
  `beta_income`) so its prior can be varied independently of the others.
- Keep `random_seed` fixed so results are reproducible.
- `log_pfos` should be centered (or the intercept prior widened) so the
  intercept prior is sensible.

### Convergence — report all of these

- R-hat < 1.01 for every parameter (`az.summary`).
- Bulk and tail ESS > 400.
- Zero divergences (`idata.sample_stats.diverging.sum()`).
- Trace plots (`az.plot_trace`) in the appendix.

The professor may ask what each of these means. Plain-language versions:
R-hat compares chains — near 1 means they agree, so the sampler found the same
distribution from different starting points. ESS is how many independent
draws the correlated MCMC samples are worth. Divergences flag regions the
sampler couldn't explore reliably.

## Bayes factors via Savage–Dickey

For a point null H0: β = 0 nested in H1: β ~ prior,

```
BF01 = p(β = 0 | data, H1) / p(β = 0 | H1)
```

the posterior density at zero divided by the prior density at zero. BF10 =
1 / BF01. Estimate the posterior density at zero with a KDE on the samples
(`scipy.stats.gaussian_kde`) or a normal approximation using the posterior
mean and SD; report which, and check they roughly agree.

**Critical pitfall:** when the posterior sits far from zero, its density at
zero is effectively 0 and the KDE estimate is noise. Do not report a precise
BF in that case. Report a bound ("BF10 > 1,000") or use the normal
approximation and say so. This will likely happen for strong effects.

Interpretation scale (Jeffreys / Lee & Wagenmakers): BF10 1–3 anecdotal,
3–10 moderate, 10–30 strong, 30–100 very strong, >100 extreme. A DAG is
"ruled out" when its implied independence has BF10 strongly favoring
dependence; "supported" when BF01 is strongly in favor of independence; and
"undetermined" in between. Say "undetermined" honestly where it applies.

## Prior sensitivity — the likely headline

Vary the prior SD on the tested coefficient (standardized scale), e.g.
`[0.05, 0.1, 0.5, 1, 5, 10]`, plus:

- **Skeptical:** Normal(0, 0.05) — strong belief in no effect.
- **Optimistic:** Normal(μ0, 0.1) with μ0 a plausible nonzero effect; justify
  the value in a sentence.
- **Half the data:** default prior on a random 50% subsample (fixed seed).

For each, record: posterior mean, 95% credible interval, and BF10.

Expected pattern, which is the teaching point: with ~1,600 observations the
posterior mean and interval barely change across reasonable priors, but the
Bayes factor shifts substantially — wider priors push BF toward the null
(Lindley's paradox), because the alternative "spreads its bets" over
implausibly large effects. Tight priors and the half-data run are where prior
influence on the posterior itself becomes visible.

Figures worth making:

1. Posterior densities for the tested coefficient under each prior, overlaid.
2. BF10 (log scale) vs prior SD (log scale), with the 3/10/30 thresholds.
3. A summary table: one row per test × prior, with mean, CrI, BF10, verdict.

## Optional robustness: LOO

`az.compare({"with_income": idata1, "without_income": idata0})` after
computing log-likelihood (`pm.compute_log_likelihood(idata)`). LOO is far less
prior-sensitive than Bayes factors. If the two methods disagree, that
disagreement is itself worth a sentence.

## Markov equivalence slide

Show two DAGs with identical implied independencies and note they make the
same predictions, so the data cannot choose between them even though they
imply different causal stories. This directly answers the professor's
original concern.

Use the three-variable case for clarity: the chain Education → Income → PFOS
and the fork Education ← Income → PFOS both imply only
Education ⟂ PFOS | Income, so they are Markov equivalent. Be careful in the
fuller graph: if other variables point into Income (e.g. Age → Income), then
Age → Income ← Education is a collider ("v-structure"), and reversing
Education → Income would remove it and change the implied independencies. So
verify any claimed equivalence in dagitty rather than asserting it — and if
the full-graph version turns out *not* to be equivalent, that's a nice
illustration that some arrow directions can be identified from data.

## Limitations to state

- Models are unweighted; estimates describe the sample, not the US population.
- Cross-sectional data: serum PFOS reflects cumulative past exposure.
- Drinking water, a major PFAS route, is unmeasured in NHANES.
- Education coded as numeric (or binary) is a simplification.
- Conclusions about DAGs are conditional on the variables included; an
  unmeasured common cause could explain any surviving association.
