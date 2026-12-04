"""
Prior sensitivity for the DAG tests (step 5 of the method plan).

Run from the project root, after bayes_tests.py works:
    python src/prior_sensitivity.py                    # everything (32 fits)
    python src/prior_sensitivity.py --sampler nutpie   # much faster without g++
    python src/prior_sensitivity.py --tests T1 T3      # only some tests
    python src/prior_sensitivity.py --resume           # skip fits already saved
    python src/prior_sensitivity.py --plots-only       # redraw figures from the CSV

Each test is refitted under several priors on the tested coefficient,
keeping everything else (data, other priors, sampler settings) fixed:

    width sweep   Normal(0, s) for s = 0.05, 0.1, 0.5, 1, 5, 10
                  0.05 is the "skeptical" prior: a strong belief that the
                  effect is essentially zero (95% within +/-10% PFOS per SD).
                  0.5 is the default used in bayes_tests.py.
    optimistic    Normal(0.1, 0.1): a fairly confident belief in a modest
                  positive effect, about +10% PFOS per SD -- the size someone
                  who believed in the arrow might expect.
    half data     the default Normal(0, 0.5) on a random 50% of the sample
                  (fixed seed), to show the prior matters more with less data.

What to expect, and why (Lindley's paradox)
-------------------------------------------
With ~1,400 people, the data pin the coefficient down tightly, so the
posterior mean and credible interval barely change across reasonable priors.
The Bayes factor behaves differently. It compares "b = 0" against "b could be
anything the prior allows". A wider prior spreads the alternative's belief
over huge effects the data clearly don't support, so the alternative predicts
the data worse and "b = 0" wins more easily. Roughly, BF01 grows in proportion
to the prior SD. So the same data can "support" a DAG under a wide prior and
leave it "undetermined" under a narrow one, while the estimate stays put.

Outputs:
    output/prior_sensitivity.csv
    output/figures/bf_vs_prior_width.png     (the headline figure)
    output/figures/posterior_by_prior.png    (estimates barely move)
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.ticker  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bayes_tests import DEFAULT_PRIOR_SD, SEED, diagnostics, fit_test, summarize  # noqa: E402
from dag_tests import OUT_DIR, TESTS, load_sample  # noqa: E402

CSV_PATH = OUT_DIR / "prior_sensitivity.csv"
FIG_DIR = OUT_DIR / "figures"

WIDTHS = [0.05, 0.1, 0.5, 1, 5, 10]

SCENARIOS = (
    [
        {
            "scenario": f"Normal(0, {w:g})"
            + (" skeptical" if w == 0.05 else "")
            + (" default" if w == DEFAULT_PRIOR_SD else ""),
            "kind": "width",
            "prior_mu": 0.0,
            "prior_sd": float(w),
            "half_data": False,
        }
        for w in WIDTHS
    ]
    + [
        {"scenario": "Normal(0.1, 0.1) optimistic", "kind": "optimistic",
         "prior_mu": 0.1, "prior_sd": 0.1, "half_data": False},
        {"scenario": f"Normal(0, {DEFAULT_PRIOR_SD:g}), half the data", "kind": "half",
         "prior_mu": 0.0, "prior_sd": DEFAULT_PRIOR_SD, "half_data": True},
    ]
)

# Figure styling: first three slots of a colorblind-validated categorical
# palette (blue, orange, aqua), gray for guides, near-black for text.
SERIES = ["#257de0", "#f47230", "#00b894"]
TEXT = "#191919"
TEXT_2 = "#666666"
GUIDE = "#b3b3b3"
GUIDE_STRONG = "#8c8c8c"


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------

def run(df: pd.DataFrame, tests: list[dict], draws: int, tune: int,
        sampler: str, resume: bool) -> pd.DataFrame:
    """Fit every test x scenario, saving the CSV after each fit."""
    done = pd.read_csv(CSV_PATH) if (resume and CSV_PATH.exists()) else pd.DataFrame()
    rows = done.to_dict("records")
    have = {(r["test"], r["scenario"]) for r in rows}

    # Same random half for every test, so the half-data rows are comparable.
    # The predictors keep their full-sample standardization, so a coefficient
    # means the same thing (per 1 SD of the full sample) in both.
    half =df.sample(frac=0.5, random_state=SEED).reset_index(drop=True)

    total = len(tests) * len(SCENARIOS)
    i = 0
    for test in tests:
        for sc in SCENARIOS:
            i += 1
            if (test["test"], sc["scenario"]) in have:
                print(f"[{i}/{total}] {test['test']} {sc['scenario']}: already done")
                continue
            print(f"[{i}/{total}] {test['test']} {sc['scenario']} ...", flush=True)
            data = half if sc["half_data"] else df
            idata = fit_test(data, test, prior_sd=sc["prior_sd"], prior_mu=sc["prior_mu"],
                             draws=draws, tune=tune, sampler=sampler)
            r = summarize(data, test, idata, sc["prior_mu"], sc["prior_sd"])
            d = diagnostics(idata)
            r.update({"scenario": sc["scenario"], "kind": sc["kind"],
                      "prior_mu": sc["prior_mu"], "prior_sd": sc["prior_sd"], **d})
            rows.append(r)
            print(
                f"      mean {r['post_mean']:+.3f} "
                f"[{r['cri_low']:+.3f}, {r['cri_high']:+.3f}]  "
                f"BF10 {r['bf10_display']}  -> {r['verdict']}"
                + ("" if d["converged"] else "   ** CHECK CONVERGENCE **")
            )
            pd.DataFrame(rows).round(5).to_csv(CSV_PATH, index=False)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def _style(ax) -> None:
    """Recessive axes: no top/right frame, light horizontal grid."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GUIDE)
    ax.tick_params(colors=TEXT_2, labelsize=9)
    ax.set_axisbelow(True)


def plot_bf_vs_width(table: pd.DataFrame, path: Path) -> None:
    """BF10 against prior SD, both on log scales, one line per test."""
    sweep = table[table["kind"] == "width"]
    fig, ax = plt.subplots(figsize=(8, 5))
    _style(ax)

    # Evidence guides at the conventional cutoffs (Lee & Wagenmakers), each
    # labeled, so the zones read without knowing the numbers. No gridlines:
    # they would sit on top of these and be mistaken for them.
    guides = [
        (10, "strong evidence against the DAG", "--", GUIDE_STRONG),
        (3, "moderate against", "--", GUIDE),
        (1, "no evidence either way", "-", GUIDE),
        (1 / 3, "moderate for", "--", GUIDE),
        (1 / 10, "strong evidence for the DAG", "--", GUIDE_STRONG),
    ]
    for y, text, ls, color in guides:
        ax.axhline(y, color=color, lw=0.9, ls=ls, zorder=0)
        ax.text(1.0, y, text, transform=ax.get_yaxis_transform(),
                # "against" labels sit above their line, "for" labels below,
                # so each label is inside the zone it names.
                va="bottom" if y >= 1 else "top", ha="right", color=TEXT_2, fontsize=8)

    bounded = []
    color_i = 0
    for test in TESTS:
        t = sweep[sweep["test"] == test["test"]].sort_values("prior_sd")
        if t.empty:
            continue
        ok = t[t["bf_estimable"].astype(bool)]
        if ok.empty:
            bounded.append(test)
            continue
        c = SERIES[color_i % len(SERIES)]
        color_i += 1
        label = f"{test['test']}: {test['dag']} ({test['coef'].removesuffix('_z')})"
        ax.plot(ok["prior_sd"], ok["bf10"], color=c, lw=2, marker="o", ms=6,
                mec="white", mew=1.2, label=label, zorder=3)
        last = ok.iloc[-1]
        ax.annotate(label, (last["prior_sd"], last["bf10"]), xytext=(8, 0),
                    textcoords="offset points", va="center", color=TEXT, fontsize=9)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(WIDTHS)
    ax.set_xticklabels([f"{w:g}" for w in WIDTHS])
    ax.set_xlim(min(WIDTHS) / 1.5, max(WIDTHS) * 6)  # room for direct labels
    ax.set_xlabel("Prior SD on the tested coefficient (wider = vaguer prior)",
                  color=TEXT, fontsize=10)
    # Plain-language odds instead of 10^-2 notation. Underneath it is still
    # BF10 on a log scale: 0.01 = the data favor the DAG 100 to 1.
    ax.set_ylim(0.003, 20)
    ax.set_yticks([0.01, 0.1, 1, 10])
    ax.set_yticklabels(["100 : 1 for", "10 : 1 for", "even", "10 : 1 against"])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_ylabel("Bayes factor: odds the data give for / against the DAG",
                  color=TEXT, fontsize=10)
    ax.legend(frameon=False, fontsize=9, loc="lower left", labelcolor=TEXT)

    title = "Same data, different prior width: the Bayes factor moves"
    fig.suptitle(title, x=0.02, ha="left", color=TEXT, fontsize=13, fontweight="bold")
    note = ("Lower = more support for the DAG. Wider priors push the Bayes factor "
            "toward 'no effect'\n(Lindley's paradox), even though the estimates "
            "themselves don't change.")
    if bounded:
        names = ", ".join(f"{t['test']} ({t['dag']})" for t in bounded)
        note += (f"\nNot plotted: {names}, ruled out at more than 1,000 : 1 "
                 "under every prior.")
    ax.set_title(note, loc="left", color=TEXT_2, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_posteriors(table: pd.DataFrame, path: Path) -> None:
    """Posterior mean and 95% CrI per scenario: one small panel per test."""
    tests = [t for t in TESTS if (table["test"] == t["test"]).any()]
    order = [sc["scenario"] for sc in SCENARIOS]
    fig, axes = plt.subplots(1, len(tests), figsize=(3.4 * len(tests), 4.6), sharey=True)
    axes = np.atleast_1d(axes)

    for ax, test in zip(axes, tests):
        _style(ax)
        t = table[table["test"] == test["test"]].set_index("scenario").reindex(order)
        y = np.arange(len(order))[::-1]
        ax.axvline(0, color=GUIDE, lw=0.8, zorder=0)
        ax.hlines(y, t["cri_low"], t["cri_high"], color=SERIES[0], lw=2, zorder=2)
        ax.plot(t["post_mean"], y, "o", color=SERIES[0], ms=6, mec="white", mew=1.2, zorder=3)
        for yi, (_, r) in zip(y, t.iterrows()):
            if pd.notna(r["bf10_display"]):
                ax.annotate(f"BF10 {r['bf10_display']}", (1.0, yi),
                            xycoords=("axes fraction", "data"), xytext=(4, 0),
                            textcoords="offset points", va="center",
                            fontsize=7.5, color=TEXT_2)
        ax.set_title(f"{test['test']}: {test['coef'].removesuffix('_z')} ({test['dag']})",
                     loc="left", color=TEXT, fontsize=10)
        ax.set_xlabel("coefficient (log PFOS per 1 SD)", color=TEXT_2, fontsize=8.5)
        ax.tick_params(axis="y", length=0)

    axes[0].set_yticks(np.arange(len(order))[::-1])
    axes[0].set_yticklabels(order, fontsize=8.5, color=TEXT)
    fig.suptitle("The estimates barely move across priors (dot = posterior mean, "
                 "bar = 95% credible interval)",
                 x=0.01, ha="left", color=TEXT, fontsize=12, fontweight="bold")
    fig.tight_layout(w_pad=6)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_figures(table: pd.DataFrame) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plot_bf_vs_width(table, FIG_DIR / "bf_vs_prior_width.png")
    plot_posteriors(table, FIG_DIR / "posterior_by_prior.png")
    print(f"Wrote figures to {FIG_DIR}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--quick", action="store_true", help="500 draws: code check only")
    parser.add_argument("--sampler", default="pymc", choices=["pymc", "nutpie"])
    parser.add_argument("--tests", nargs="+", help="subset, e.g. --tests T1 T3")
    parser.add_argument("--resume", action="store_true",
                        help="keep rows already in the CSV and fit only the rest")
    parser.add_argument("--plots-only", action="store_true",
                        help="redraw the figures from output/prior_sensitivity.csv")
    args = parser.parse_args()

    if args.plots_only:
        make_figures(pd.read_csv(CSV_PATH))
        return

    draws, tune = (500, 500) if args.quick else (2000, 1000)
    tests = [t for t in TESTS if not args.tests or t["test"] in args.tests]

    print("Building the analysis sample:")
    df = load_sample()
    OUT_DIR.mkdir(exist_ok=True)
    table = run(df, tests, draws, tune, args.sampler, args.resume)
    print(f"\nWrote {CSV_PATH}")
    make_figures(table)
    if args.quick:
        print("\n(--quick run: rerun without --quick for the real results.)")


if __name__ == "__main__":
    main()
