# Competing causal structures

Five self-made DAGs about how socioeconomic position relates to serum PFOS.
They are deliberately simple: the point is to show how Bayesian hypothesis
tests can rule some out, and how much that depends on the prior, not to settle
the PFAS literature (see `docs/project_plan.md` for why).

Paste any code block into [dagitty.net/dags.html](https://dagitty.net/dags.html)
to draw it. The "Testable implications" panel on the right lists every
conditional independence the DAG implies. Screenshot that panel for each DAG
for the appendix.

## Variables

| Node | Data column | Meaning |
|---|---|---|
| Age | `age` (`RIDAGEYR`) | years, 20–80 (80 = 80 and over) |
| Sex | `sex` (`RIAGENDR`) | entered in models as `female` |
| Race | `race_eth` (`RIDRETH3`) | six categories, reference = non-Hispanic White |
| Education | `education` (`DMDEDUC2`) | 1 (less than 9th grade) to 5 (college graduate) |
| Income | `income_poverty` (`INDFMPIR`) | family income ÷ poverty line, capped at 5 |
| PFOS | `log_pfos` (log of `LBXNFOS`) | serum linear PFOS, log scale |

## The shared part

DAGs 1–4 agree on these arrows and differ only in the arrows *into PFOS from
Education and Income*. DAG 5 is a deliberate "control": it drops one of
the shared arrows (Age → PFOS) that we have strong outside reason to believe
in.

- Age, Sex and Race each affect Education and Income (cohort differences in
  schooling, the pay gap, structural barriers).
- Education affects Income.
- Age, Sex and Race each affect PFOS directly. Age stands for years of
  accumulation, sex for loss routes such as menstruation and breastfeeding,
  and race for residential and dietary patterns not captured by income.

## The five DAGs

| DAG | Story | Education → PFOS | Income → PFOS | Age → PFOS |
|---|---|:-:|:-:|:-:|
| 1 | Socioeconomic position doesn't matter | no | no | yes |
| 2 | Both matter | yes | yes | yes |
| 3 | Education matters only through income | no | yes | yes |
| 4 | Education matters, income doesn't | yes | no | yes |
| 5 | Age doesn't matter directly | yes | yes | **no** |

### DAG 1: socioeconomic position doesn't matter

```
dag {
  Age -> Education
  Sex -> Education
  Race -> Education
  Age -> Income
  Sex -> Income
  Race -> Income
  Education -> Income
  Age -> PFOS
  Sex -> PFOS
  Race -> PFOS
}
```

### DAG 2: both matter

```
dag {
  Age -> Education
  Sex -> Education
  Race -> Education
  Age -> Income
  Sex -> Income
  Race -> Income
  Education -> Income
  Age -> PFOS
  Sex -> PFOS
  Race -> PFOS
  Education -> PFOS
  Income -> PFOS
}
```

### DAG 3: education works only through income

```
dag {
  Age -> Education
  Sex -> Education
  Race -> Education
  Age -> Income
  Sex -> Income
  Race -> Income
  Education -> Income
  Age -> PFOS
  Sex -> PFOS
  Race -> PFOS
  Income -> PFOS
}
```

### DAG 4: education is what matters

```
dag {
  Age -> Education
  Sex -> Education
  Race -> Education
  Age -> Income
  Sex -> Income
  Race -> Income
  Education -> Income
  Age -> PFOS
  Sex -> PFOS
  Race -> PFOS
  Education -> PFOS
}
```

### DAG 5: age doesn't matter directly

DAG 2 without the Age → PFOS arrow. The story: older people only have more
PFOS because of their education, income, sex or race, not because of the
years they have had to accumulate it. PFOS stays in the body for years and
US exposure was much higher before the early-2000s phase-out, so this should
fail badly. It is here on purpose, as a check that the method can rule a DAG
out when the data clearly contradict it, and to show how to report a Bayes
factor that is too large to estimate precisely.

```
dag {
  Age -> Education
  Sex -> Education
  Race -> Education
  Age -> Income
  Sex -> Income
  Race -> Income
  Education -> Income
  Sex -> PFOS
  Race -> PFOS
  Education -> PFOS
  Income -> PFOS
}
```

## What each DAG predicts, and how we test it

A missing arrow is a claim: two variables should carry no information about
each other once the right other variables are held fixed. Each claim is a
test that one regression coefficient equals zero.

| Test | Regression | Coefficient | If it is zero... | If it is not zero... |
|---|---|---|---|---|
| T1 | `log_pfos ~ income + age + female + race` | income | consistent with DAG 1 | DAG 1 ruled out |
| T2 | `log_pfos ~ income + education + age + female + race` | education | consistent with DAG 3 | DAG 3 ruled out |
| T3 | same as T2 | income | consistent with DAG 4 | DAG 4 ruled out |
| T4 | same as T2 | age | consistent with DAG 5 | DAG 5 ruled out |

Why these hold, in plain words:

- **T1 / DAG 1.** In DAG 1, income and PFOS are related only because they
  share causes (age, sex, race, and education through those). Holding age, sex
  and race fixed blocks every one of those routes. Education does not need to
  be in the model: its only route to PFOS runs back through age, sex and race,
  which are already held fixed. So DAG 1 says the income coefficient in T1 is
  zero. DAG 1 also implies education ⟂ PFOS | age, sex, race. That is a
  redundant check and is left out to keep the project small.
- **T2 / DAG 3.** In DAG 3, education reaches PFOS only through income. Hold
  income fixed and that route is cut, so the education coefficient is zero.
- **T3 / DAG 4.** In DAG 4, income is related to PFOS only because education
  (and the demographics) cause both. Hold education fixed and the income
  coefficient is zero.
- **T4 / DAG 5.** In DAG 5, age reaches PFOS only through education and
  income. Hold those fixed (along with sex and race) and the age coefficient
  is zero. A subtlety worth knowing for Q&A: education and income are
  *colliders* on paths like Age → Education ← Sex → PFOS, and holding a
  collider fixed can open a path instead of closing it. Here it doesn't
  matter, because sex and race are also held fixed, which closes those paths
  again. Check that dagitty lists this implication.
- **DAG 2** has every arrow into PFOS, so it predicts no zero coefficient and
  cannot be ruled out by these tests. It "survives by default" when the
  others fail, which is weaker evidence than surviving a test it could have
  failed. Say this in Q&A if asked.

How the verdicts combine: each test can rule out one DAG. A test whose
coefficient is clearly nonzero rules out its DAG. A test whose coefficient is
clearly zero supports its DAG. A test that is inconclusive leaves it
undetermined.

## Implications the tests don't use

dagitty will also list implications shared by all five DAGs, mainly that Age,
Sex and Race are mutually independent (nothing in the graphs connects them).
Shared implications can't help choose between the DAGs, so they aren't tested.
They are also probably false in this sample: for example, the Hispanic and
Asian adults in NHANES are on average younger than the non-Hispanic White
adults. That is a known simplification of the shared part, not of any one
DAG. It doesn't affect the tests, because every test model includes Age, Sex
and Race.

## Simplifications to state openly

- Education enters the regressions as a number from 1 to 5, which assumes
  each step up is worth the same.
- Models are unweighted, so they describe the NHANES sample, not the US
  population. The survey-weighted analysis is a separate, validated part of
  the repository.
- Drinking water, a major PFAS route, is not measured. Any association that
  survives could run through it, or through another unmeasured common cause.
- Markov equivalence: some DAGs make exactly the same predictions and cannot
  be separated by any data. That slide comes later in the plan.
