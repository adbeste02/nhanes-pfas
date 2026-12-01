"""
Reproduce the rows of CDC's biomonitoring data tables, so the weighted
geometric means can be checked against published figures.

Run from the project root, after build_database.py:
    python src/validate.py

Why a separate script: the analysis table is restricted to adults (20+), but
CDC's PFAS tables cover everyone aged 12 and older and break results down by
age group, sex and race/ethnicity. This script works from the raw tables so it
can match any row of those published tables.

What to compare against: CDC's "Biomonitoring Data Tables for Environmental
Chemicals" (cdc.gov/exposurereport), serum PFAS, survey years 2017-2018.
Check that the table is for 2017-2018 and not the combined 2017-March 2020
pre-pandemic data, and that you compare geometric means, not medians.
"""

import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import ANALYTES, DESIGN, WEIGHT_PFAS  # noqa: E402
from survey_stats import geometric_mean  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "nhanes.db"
OUT_DIR = ROOT / "output"

# RIDRETH3 codes in 2017-2018. CDC tables typically show Mexican American,
# non-Hispanic Black, non-Hispanic White, and (in recent cycles) All Hispanic
# and Asian.
RACE_LABELS = {
    1: "Mexican American",
    2: "Other Hispanic",
    3: "Non-Hispanic White",
    4: "Non-Hispanic Black",
    6: "Non-Hispanic Asian",
    7: "Other race / multiracial",
}


def load_full_subsample() -> pd.DataFrame:
    """Merge the raw tables without the age filter used in the analysis."""
    with sqlite3.connect(DB_PATH) as conn:
        demo = pd.read_sql("SELECT * FROM raw_demo", conn)
        pfas = pd.read_sql("SELECT * FROM raw_pfas", conn)

    df = demo.merge(pfas, on="SEQN", how="inner")
    df = df.rename(
        columns={
            DESIGN["strata"]: "strata",
            DESIGN["psu"]: "psu",
            WEIGHT_PFAS: "weight_pfas",
        }
    )

    linear = ANALYTES["PFOS_linear"][0]
    branched = ANALYTES["PFOS_branched"][0]
    df["n_PFOS"] = df[linear]
    df["Sm_PFOS"] = df[branched]
    # Total PFOS is the sum of the isomers -- what many papers call "PFOS".
    df["total_PFOS"] = df[linear] + df[branched]

    df = df[df["RIDAGEYR"] >= 12]  # CDC's PFAS tables start at age 12
    return df


def table_rows(df: pd.DataFrame, value: str) -> pd.DataFrame:
    """One row per CDC-table subgroup for a single analyte."""
    groups = {
        "Total, age 12 and older": df,
        "Age 12-19": df[df["RIDAGEYR"].between(12, 19)],
        "Age 20 and older": df[df["RIDAGEYR"] >= 20],
        "Males": df[df["RIAGENDR"] == 1],
        "Females": df[df["RIAGENDR"] == 2],
        "All Hispanic": df[df["RIDRETH3"].isin([1, 2])],
    }
    for code, label in RACE_LABELS.items():
        groups[label] = df[df["RIDRETH3"] == code]

    rows = []
    for label, sub in groups.items():
        sub = sub[sub[value].notna() & (sub["weight_pfas"] > 0)]
        if len(sub) < 30:
            continue
        est = geometric_mean(sub, value, weight="weight_pfas", design_based=True)
        rows.append(
            {
                "analyte": value,
                "group": label,
                "n": est.n,
                "geo_mean": round(est.value, 2),
                "ci_low": round(est.ci_low, 2),
                "ci_high": round(est.ci_high, 2),
                "median_unweighted": round(sub[value].median(), 2),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    if not DB_PATH.exists():
        raise FileNotFoundError("Run `python src/build_database.py` first.")

    df = load_full_subsample()
    print(f"Full PFAS subsample, age 12+: {len(df):,} participants")
    print(f"Sum of PFAS weights: {df['weight_pfas'].sum():,.0f} "
          "(should approximate the US population aged 12+)\n")

    results = pd.concat(
        [table_rows(df, v) for v in ("n_PFOS", "Sm_PFOS", "total_PFOS")],
        ignore_index=True,
    )

    for analyte, block in results.groupby("analyte", sort=False):
        print(f"--- {analyte} (ng/mL = µg/L) ---")
        print(block.drop(columns="analyte").to_string(index=False))
        print()

    OUT_DIR.mkdir(exist_ok=True)
    results.to_csv(OUT_DIR / "validation_table.csv", index=False)
    print(f"Saved to {OUT_DIR / 'validation_table.csv'}")
    print(
        "\nNote: CDC computes intervals with a slightly different method, so "
        "expect geometric means to match closely and intervals to be close "
        "but not identical."
    )


if __name__ == "__main__":
    main()
