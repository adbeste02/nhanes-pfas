"""
Bayesian versions of the DAG tests (step 4 of the method plan).

Run from the project root, after build_database.py:
    python src/bayes_tests.py            # full run (4 chains x 2000 draws)
    python src/bayes_tests.py --quick    # fewer draws, for checking it works
    python src/bayes_tests.py --sampler nutpie   # faster; needs `pip install nutpie`

For each test in dag_tests.TESTS this script:
  1. fits a Bayesian linear regression in PyMC,
  2. checks that the sampler converged (R-hat, ESS, divergences),
  3. computes a Bayes factor for "the tested coefficient is zero"
     with the Savage-Dickey density ratio,
  4. writes output/bayes_factors.csv, output/bayes_diagnostics.csv and a
     trace plot per test in output/figures/.

The model
---------
    log PFOS (centered) = intercept + b_tested * x_tested + sum(b_j * x_j) + noise
    noise ~ Normal(0, sigma)

Priors (all on standardized predictors, log-PFOS outcome):
    b_tested  ~ Normal(0, 0.5)   <- the one we test; step 5 varies this
    other b_j ~ Normal(0, 1)     <- adjustment terms; held fixed throughout
    intercept ~ Normal(0, 1)     (outcome is centered, so this is near 0)
    sigma     ~ HalfNormal(1)

Why Normal(0, 0.5) as the default for the tested coefficient: it says that,
before seeing data, we think a 1-SD change in income (or education, or age)
probably changes PFOS by less than a factor of e = 2.7 in either direction
(95% of the prior lies within +/-1 on the log scale), with small effects more
likely than large ones. That is broad but not absurd for a blood chemical.
Whether the conclusions survive other choices is exactly what step 5 checks.

The Bayes factor (Savage-Dickey)
--------------------------------
We compare two hypotheses about the tested coefficient b:
    H0: b = 0                (the DAG's claim)
    H1: b ~ Normal(0, 0.5)   (b could be anything the prior allows)
Because H0 is H1 with b pinned at 0, the Bayes factor reduces to
    BF01 = posterior density of b at 0 / prior density of b at 0.
In words: did seeing the data make "b = 0" more plausible (BF01 > 1) or less
plausible (BF01 < 1) than it was beforehand? BF10 = 1 / BF01 is the evidence
for an effect, i.e. against the DAG.

The posterior density at 0 is estimated two ways, which should agree:
  - kernel density estimate (KDE) on the MCMC draws, and
  - a normal approximation using the posterior mean and SD.
When the posterior is far from 0, there are no draws near 0 and both
estimates are unreliable (the KDE is noise; the normal approximation is a
guess about the far tail). Then we report only a bound such as "BF10 > 1,000".

Simplifications: unweighted (describes the sample, not the US population);
education treated as a 1-5 number; linear age effect.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write files only, no pop-up windows
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pymc as pm  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dag_tests import OUT_DIR, TESTS, design_matrix, load_sample, pct_change  # noqa: E402

DEFAULT_PRIOR_SD = 0.5
OTHER_PRIOR_SD = 1.0
SEED = 42

# A posterior mean this many posterior SDs from 0 leaves essentially no draws
# near 0, so the density there can't be estimated from the samples.
MAX_Z_FOR_ESTIMATE = 3.5
BF_BOUND = 1000

# Lee & Wagenmakers labels for the strength of a Bayes factor.
STRENGTH = [(100, "extreme"), (30, "very strong"), (10, "strong"),
            (3, "moderate"), (1, "anecdotal")]


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

def fit_test(
    df: pd.DataFrame,
    test: dict,
    prior_sd: float = DEFAULT_PRIOR_SD,
    prior_mu: float = 0.0,
    draws: int = 2000,
    tune: int = 1000,
    chains: int = 4,
    seed: int = SEED,
    sampler: str = "pymc",
) -> az.InferenceData:
    """
    Fit the Bayesian regression for one test and return the posterior draws.

    The tested coefficient gets its own variable, `b_<name>` (e.g.
    `b_income_z`), so its prior can be changed without touching the others.

    `sampler` picks the NUTS implementation. "pymc" is the default. "nutpie"
    runs the same algorithm on the same model but compiles it without a C
    compiler, which is much faster on a Windows machine without g++. The
    results should agree up to Monte Carlo noise.
    """
    X = design_matrix(df, test["predictors"])
    tested = test["coef"]
    others = [c for c in X.columns if c != tested]
    # Center the outcome so a Normal(0, 1) intercept prior is sensible.
    y = (df["log_pfos"] - df["log_pfos"].mean()).to_numpy()

    with pm.Model(coords={"predictor": others}):
        intercept = pm.Normal("intercept", mu=0, sigma=1)
        b_tested = pm.Normal(f"b_{tested}", mu=prior_mu, sigma=prior_sd)
        b_other = pm.Normal("b_other", mu=0, sigma=OTHER_PRIOR_SD, dims="predictor")
        sigma = pm.HalfNormal("sigma", sigma=1)

        mu = (intercept
              + b_tested * X[tested].to_numpy()
              + pm.math.dot(X[others].to_numpy(), b_other))
        pm.Normal("y", mu=mu, sigma=sigma, observed=y)

        idata = pm.sample(
            draws=draws, tune=tune, chains=chains, target_accept=0.9,
            random_seed=seed, progressbar=False, nuts_sampler=sampler,
        )
    return idata


def ols_coef(df: pd.DataFrame, test: dict) -> float:
    """Least-squares estimate of the tested coefficient, as a sanity check."""
    X = design_matrix(df, test["predictors"])
    X.insert(0, "const", 1.0)
    coefs, *_ = np.linalg.lstsq(X.to_numpy(), df["log_pfos"].to_numpy(), rcond=None)
    return float(coefs[list(X.columns).index(test["coef"])])


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def diagnostics(idata: az.InferenceData) -> dict:
    """
    Convergence checks, worst value across all parameters.

    - R-hat compares the chains with each other. Near 1 (below 1.01) means
      the four chains, started in different places, settled on the same
      distribution.
    - ESS (effective sample size) is how many independent draws the
      correlated MCMC draws are worth. Bulk ESS covers the middle of the
      distribution, tail ESS the 2.5%/97.5% ends that the intervals use.
      Want > 400.
    - Divergences flag places the sampler couldn't explore reliably. Want 0.
    """
    # round_to="none": the default rounds R-hat to 2 decimals, which would
    # turn e.g. 1.006 into 1.01 and wrongly fail the < 1.01 check.
    summ = az.summary(idata, kind="diagnostics", round_to="none")
    out = {
        "max_r_hat": float(summ["r_hat"].max()),
        "min_ess_bulk": float(summ["ess_bulk"].min()),
        "min_ess_tail": float(summ["ess_tail"].min()),
        "divergences": int(idata.sample_stats["diverging"].sum()),
    }
    out["converged"] = bool(
        out["max_r_hat"] < 1.01
        and out["min_ess_bulk"] > 400
        and out["min_ess_tail"] > 400
        and out["divergences"] == 0
    )
    return out


# ---------------------------------------------------------------------------
# Bayes factor
# ---------------------------------------------------------------------------

def savage_dickey(draws: np.ndarray, prior_mu: float, prior_sd: float) -> dict:
    """
    BF01 = posterior density at 0 / prior density at 0, estimated two ways.

    Returns both estimates, whether they can be trusted, and a display
    string that falls back to a bound when they can't.
    """
    prior_at_0 = stats.norm.pdf(0, loc=prior_mu, scale=prior_sd)
    mean, sd = float(draws.mean()), float(draws.std(ddof=1))
    z = abs(mean) / sd

    post_at_0_kde = float(stats.gaussian_kde(draws)(0.0)[0])
    post_at_0_normal = float(stats.norm.pdf(0, loc=mean, scale=sd))

    bf01_kde = post_at_0_kde / prior_at_0
    bf01_normal = post_at_0_normal / prior_at_0
    reliable = z < MAX_Z_FOR_ESTIMATE

    if reliable:
        bf10 = 1 / bf01_kde
        display = f"{bf10:.3g}"
    else:
        # Too few draws near 0 to estimate. If the effect is clearly away
        # from 0, the evidence against b = 0 is at least overwhelming.
        bf10 = np.inf
        display = f"> {BF_BOUND:,}"

    return {
        "post_z": z,
        "bf01_kde": bf01_kde,
        "bf01_normal": bf01_normal,
        "bf10": bf10,
        "bf10_display": display,
        "bf_estimable": reliable,
    }


def verdict(bf10: float) -> str:
    """Plain-language verdict on the DAG from BF10 (evidence against it)."""
    if bf10 >= 10:
        return "ruled out"
    if bf10 <= 1 / 10:
        return "supported"
    if bf10 >= 3:
        return "undetermined, leaning against"
    if bf10 <= 1 / 3:
        return "undetermined, leaning toward"
    return "undetermined"


def strength(bf10: float) -> str:
    """Strength label, and which hypothesis the evidence favors."""
    if not np.isfinite(bf10):
        return "extreme, for an effect"
    bf = max(bf10, 1 / bf10)
    side = "for an effect" if bf10 > 1 else "for no effect"
    for cut, label in STRENGTH:
        if bf >= cut:
            return f"{label}, {side}"
    return "none"


# ---------------------------------------------------------------------------
# Summaries
# ---------------------------------------------------------------------------

def summarize(df: pd.DataFrame, test: dict, idata: az.InferenceData,
              prior_mu: float, prior_sd: float) -> dict:
    """One results row: posterior, Bayes factor, verdict, OLS comparison."""
    name = f"b_{test['coef']}"
    draws = idata.posterior[name].to_numpy().ravel()
    lo, hi = np.quantile(draws, [0.025, 0.975])
    bf = savage_dickey(draws, prior_mu, prior_sd)
    return {
        "test": test["test"],
        "dag": test["dag"],
        "claim": test["claim"],
        "coefficient": test["coef"],
        "prior": f"Normal({prior_mu:g}, {prior_sd:g})",
        "n": len(df),
        "post_mean": draws.mean(),
        "post_sd": draws.std(ddof=1),
        "cri_low": lo,
        "cri_high": hi,
        "pct_change": pct_change(draws.mean()),
        "pct_cri_low": pct_change(lo),
        "pct_cri_high": pct_change(hi),
        "prob_positive": float((draws > 0).mean()),
        "ols_beta": ols_coef(df, test),
        **bf,
        "strength": strength(bf["bf10"]),
        "verdict": verdict(bf["bf10"]),
    }


def trace_plot(idata: az.InferenceData, test: dict, path: Path) -> None:
    """Trace plot for the appendix: left = posterior per chain, right = draws."""
    name = f"b_{test['coef']}"
    axes = az.plot_trace(idata, var_names=[name, "intercept", "sigma"], compact=True)
    fig = axes.ravel()[0].figure
    fig.suptitle(f"{test['test']} ({test['dag']}): trace plots", y=1.02)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--quick", action="store_true",
                        help="500 draws per chain: checks the code, not for results")
    parser.add_argument("--sampler", default="pymc", choices=["pymc", "nutpie"],
                        help="NUTS implementation (nutpie is faster without g++)")
    args = parser.parse_args()
    draws, tune = (500, 500) if args.quick else (2000, 1000)

    print(f"PyMC {pm.__version__}, ArviZ {az.__version__}")
    print("Building the analysis sample:")
    df = load_sample()

    fig_dir = OUT_DIR / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    results, diags = [], []
    for test in TESTS:
        print(f"\nSampling {test['test']} ({test['dag']}: {test['dag_story']}) ...")
        idata = fit_test(df, test, draws=draws, tune=tune, sampler=args.sampler)

        d = diagnostics(idata)
        diags.append({"test": test["test"], **d})
        r = summarize(df, test, idata, prior_mu=0.0, prior_sd=DEFAULT_PRIOR_SD)
        results.append(r)
        trace_plot(idata, test, fig_dir / f"trace_{test['test']}.png")

        print(
            f"  convergence: R-hat max {d['max_r_hat']:.3f}, "
            f"ESS min {d['min_ess_bulk']:.0f} bulk / {d['min_ess_tail']:.0f} tail, "
            f"{d['divergences']} divergences -> "
            f"{'OK' if d['converged'] else 'CHECK THIS'}"
        )
        print(
            f"  {r['coefficient']}: posterior mean {r['post_mean']:+.3f} "
            f"(95% CrI {r['cri_low']:+.3f} to {r['cri_high']:+.3f}); "
            f"OLS {r['ols_beta']:+.3f}"
        )
        bf_note = "" if r["bf_estimable"] else " (bound: no draws near 0)"
        print(
            f"  BF10 = {r['bf10_display']}{bf_note} [{r['strength']}] "
            f"-> {r['dag']} {r['verdict']}"
        )
        if r["bf_estimable"]:
            print(
                f"  check: BF01 by KDE {r['bf01_kde']:.3g} "
                f"vs normal approximation {r['bf01_normal']:.3g}"
            )

    pd.DataFrame(results).round(4).to_csv(OUT_DIR / "bayes_factors.csv", index=False)
    pd.DataFrame(diags).round(4).to_csv(OUT_DIR / "bayes_diagnostics.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'bayes_factors.csv'}")
    print(f"Wrote {OUT_DIR / 'bayes_diagnostics.csv'}")
    print(f"Wrote trace plots to {fig_dir}")
    if args.quick:
        print("\n(--quick run: rerun without --quick for the real results.)")


if __name__ == "__main__":
    main()
