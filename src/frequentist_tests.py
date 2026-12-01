"""
Frequentist baseline for the DAG tests (step 3 of the method plan).

Run from the project root, after build_database.py:
    python src/frequentist_tests.py

For each test in dag_tests.TESTS, fit ordinary least squares (OLS) and report
the tested coefficient with its 95% confidence interval and p-value. Writes
output/frequentist_tests.csv.

How to read the output
----------------------
- beta: change in log PFOS per 1 SD of the predictor, holding the other
  variables in the model fixed. pct_change turns it into "% higher PFOS per
  1 SD", which is the number to put on a slide.
- p_value: if the coefficient were truly zero (the DAG's claim), how often
  would we see an estimate at least this far from zero by chance? A small
  p-value is evidence against the DAG.
- The asymmetry that motivates the Bayesian step: a small p-value can rule a
  DAG out, but a large p-value does NOT show the DAG is right -- it only says
  the data failed to reject it, which also happens with a small or noisy
  sample. A Bayes factor can express evidence *for* "the coefficient is zero",
  so it can support a DAG, not just fail to reject it.

Unweighted, to match the Bayesian models. (So the results describe the
NHANES sample, not the US population.)
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dag_tests import OUT_DIR, TESTS, load_sample, pct_change, sd_of  # noqa: E402


def run_test(df: pd.DataFrame, test: dict) -> dict:
    """Fit the test's OLS model and summarize the tested coefficient."""
    result = smf.ols(test["formula"], data=df).fit()
    coef = test["coef"]
    beta = result.params[coef]
    ci_low, ci_high = result.conf_int(alpha=0.05).loc[coef]
    p = result.pvalues[coef]

    original = coef.removesuffix("_z")
    return {
        "test": test["test"],
        "dag": test["dag"],
        "claim": test["claim"],
        "coefficient": coef,
        "one_sd_equals": f"{sd_of(df, coef):.2f} {original} units",
        "n": int(result.nobs),
        "beta": beta,
        "se": result.bse[coef],
        "ci_low": ci_low,
        "ci_high": ci_high,
        "p_value": p,
        "pct_change": pct_change(beta),
        "pct_ci_low": pct_change(ci_low),
        "pct_ci_high": pct_change(ci_high),
        "reject_at_0.05": bool(p < 0.05),
    }


def main() -> None:
    print("Building the analysis sample:")
    df = load_sample()

    print("\nFitting OLS for each test:")
    rows = [run_test(df, t) for t in TESTS]
    table = pd.DataFrame(rows)

    for r in rows:
        verdict = (
            f"{r['dag']} ruled out at the 5% level"
            if r["reject_at_0.05"]
            else f"{r['dag']} not rejected (which is not the same as supported)"
        )
        print(
            f"  {r['test']} [{r['coefficient']}]: "
            f"beta = {r['beta']:+.3f} (95% CI {r['ci_low']:+.3f} to {r['ci_high']:+.3f}), "
            f"p = {r['p_value']:.3g}\n"
            f"      = {r['pct_change']:+.1f}% PFOS per 1 SD "
            f"({r['one_sd_equals']}) -> {verdict}"
        )

    OUT_DIR.mkdir(exist_ok=True)
    path = OUT_DIR / "frequentist_tests.csv"
    table.round(4).to_csv(path, index=False)
    print(f"\nWrote {path}")


if __name__ == "__main__":
    main()
