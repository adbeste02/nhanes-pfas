"""
Shared definitions for testing the competing DAGs in docs/dags.md.

Two things live here so that the frequentist and Bayesian analyses use exactly
the same inputs:

1. `load_sample()` builds the analysis sample from data/nhanes.db.
2. `TESTS` lists each conditional-independence test: which regression to fit,
   which coefficient to look at, and which DAG it can rule out.

Statistical choices made here, and why
--------------------------------------
- Outcome is log(PFOS). PFOS concentrations are right-skewed and roughly
  log-normal, so the log makes the residuals closer to normal. A coefficient b
  on the log scale means PFOS is multiplied by exp(b), i.e. changes by
  100 * (exp(b) - 1) percent.
- Continuous predictors (income, education, age) are standardized: subtract
  the mean and divide by the standard deviation. A coefficient is then "the
  change in log PFOS per 1 SD of the predictor". This puts all tested
  coefficients on a comparable scale, which is what lets the Bayesian step use
  the same prior widths for each test and compare them.
- One common sample for every test: adults with complete data on all six
  variables. If each test dropped missing values separately, the tests would
  be run on slightly different people and could disagree for that reason
  alone.
- Unweighted. These models describe the NHANES sample, not the US population.
  The survey-weighted analysis is separate (survey_stats.py).
- Education is treated as a number 1-5 (assumes equal steps between levels).
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "nhanes.db"
OUT_DIR = ROOT / "output"

PFOS_VAR = "LBXNFOS"  # linear PFOS, ng/mL

# Columns that get standardized, and the name of the standardized version.
STANDARDIZE = {
    "income_poverty": "income_z",
    "education": "education_z",
    "age": "age_z",
}

# Race/ethnicity enters as a categorical variable. Reference category 3 =
# non-Hispanic White, so each race coefficient is a contrast against that
# group. (Those coefficients are adjustment terms, not effects to interpret --
# see the Table 2 fallacy.)
RACE_TERM = "C(race_eth, Treatment(reference=3))"

RACE_LABELS = {
    1: "Mexican American",
    2: "Other Hispanic",
    3: "Non-Hispanic White",
    4: "Non-Hispanic Black",
    6: "Non-Hispanic Asian",
    7: "Other / multiracial",
}

# ---------------------------------------------------------------------------
# The tests. Each one is "this coefficient is zero", implied by one DAG.
# ---------------------------------------------------------------------------

# Predictor sets. `race_eth` expands to one indicator per non-reference group.
REDUCED = ["income_z", "age_z", "female", "race_eth"]
FULL = ["income_z", "education_z", "age_z", "female", "race_eth"]


def _formula(predictors: list[str]) -> str:
    terms = [RACE_TERM if p == "race_eth" else p for p in predictors]
    return "log_pfos ~ " + " + ".join(terms)


TESTS = [
    {
        "test": "T1",
        "dag": "DAG 1",
        "dag_story": "socioeconomic position doesn't matter",
        "claim": "PFOS independent of income given age, sex, race",
        "predictors": REDUCED,
        "coef": "income_z",
    },
    {
        "test": "T2",
        "dag": "DAG 3",
        "dag_story": "education works only through income",
        "claim": "PFOS independent of education given income, age, sex, race",
        "predictors": FULL,
        "coef": "education_z",
    },
    {
        "test": "T3",
        "dag": "DAG 4",
        "dag_story": "education is what matters",
        "claim": "PFOS independent of income given education, age, sex, race",
        "predictors": FULL,
        "coef": "income_z",
    },
    {
        # A deliberate "control" DAG we expect to fail: see docs/dags.md.
        "test": "T4",
        "dag": "DAG 5",
        "dag_story": "age doesn't matter directly",
        "claim": "PFOS independent of age given education, income, sex, race",
        "predictors": FULL,
        "coef": "age_z",
    },
]
for _t in TESTS:
    _t["formula"] = _formula(_t["predictors"])

# DAG 2 ("both matter") has every arrow into PFOS, so it implies no zero
# coefficient and none of these tests can rule it out.


def load_sample(db_path: Path = DB_PATH, verbose: bool = True) -> pd.DataFrame:
    """
    Read the `analysis` table and return the complete-case modeling sample.

    Prints each step of sample construction so the numbers can go straight
    into the appendix ("1,616 adults with PFOS -> ... with complete data").
    """
    if not db_path.exists():
        raise FileNotFoundError(
            f"{db_path} not found. Run `python src/build_database.py` first."
        )
    with sqlite3.connect(db_path) as conn:
        raw = pd.read_sql("SELECT * FROM analysis", conn)

    def say(msg: str) -> None:
        if verbose:
            print(msg)

    say(f"Adults 20+ in the PFAS subsample: {len(raw):,}")

    df = pd.DataFrame({
        "pfos": pd.to_numeric(raw[PFOS_VAR], errors="coerce"),
        "income_poverty": pd.to_numeric(raw["income_poverty"], errors="coerce"),
        # build_database.py already turned codes 7 and 9 into missing.
        "education": pd.to_numeric(raw["education"], errors="coerce"),
        "age": pd.to_numeric(raw["age"], errors="coerce"),
        "sex": pd.to_numeric(raw["sex"], errors="coerce"),
        "race_eth": pd.to_numeric(raw["race_eth"], errors="coerce"),
    })

    df = df[df["pfos"] > 0]
    say(f"  with a PFOS result:                 {len(df):,}")
    for col in ["income_poverty", "education"]:
        say(f"    missing {col}: {df[col].isna().sum():,}")

    df = df.dropna().copy()
    say(f"  complete on all model variables:    {len(df):,}")

    df["log_pfos"] = np.log(df["pfos"])
    df["female"] = (df["sex"] == 2).astype(int)
    df["race_eth"] = df["race_eth"].astype(int)

    for col, z in STANDARDIZE.items():
        df[z] = (df[col] - df[col].mean()) / df[col].std()

    return df.reset_index(drop=True)


def design_matrix(df: pd.DataFrame, predictors: list[str]) -> pd.DataFrame:
    """
    Numeric predictor matrix for PyMC (which doesn't read formulas).

    Same columns as the OLS formula: `race_eth` becomes one 0/1 indicator per
    group other than the reference (non-Hispanic White), named race_1,
    race_2, ... by NHANES code. No intercept column; the model adds its own.
    """
    cols = {}
    for p in predictors:
        if p == "race_eth":
            for code in sorted(RACE_LABELS):
                if code != 3:
                    cols[f"race_{code}"] = (df["race_eth"] == code).astype(float)
        else:
            cols[p] = df[p].astype(float)
    return pd.DataFrame(cols, index=df.index)


def sd_of(df: pd.DataFrame, z_col: str) -> float:
    """SD of the original (unstandardized) variable behind a *_z column."""
    original = {z: col for col, z in STANDARDIZE.items()}[z_col]
    return float(df[original].std())


def pct_change(beta):
    """Percent change in PFOS for a coefficient on the log scale."""
    return 100 * (np.exp(beta) - 1)
