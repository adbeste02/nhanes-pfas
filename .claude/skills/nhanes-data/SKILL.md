---
name: nhanes-data
description: Facts and pitfalls for working with NHANES files in this repository — download URLs, variable names, PFAS isomers, comment codes, subsample weights, missing-value codes, survey design variables, and how to merge additional files. Use this whenever downloading or reading NHANES data, adding a variable or file (BMX, BIOPRO, RHQ, etc.), changing config.py or build_database.py, or debugging unexpected NHANES numbers, even if the request doesn't say "NHANES".
---

# NHANES data in this project

## Download URLs (changed November 2024)

Current format — the folder is the **first year** of the cycle:

```
https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.xpt
https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.htm   (codebook)
```

The old form `https://wwwn.cdc.gov/Nchs/Nhanes/2017-2018/DEMO_J.XPT` returns
a ~20 KB "Page Not Found" HTML page **with HTTP status 200**. Never trust the
status code. `download_data.py` validates files by their SAS transport header
(`HEADER RECORD*******LIBRARY HEADER RECORD!!!!!!!`) and re-downloads invalid
files automatically.

## Cycle suffixes

`_H` 2013–2014, `_I` 2015–2016, `_J` 2017–2018, `P_` prefix for the combined
2017–March 2020 pre-pandemic files, `_L` August 2021–August 2023. Variable
names can change between cycles — check each cycle's codebook.

## Merging

Every file shares the participant ID `SEQN` (read as float by pandas; cast to
int64). PFAS analyses inner-join on `SEQN` because only the PFAS subsample
(about one-third of participants aged 12+) has measurements.

## Variables used (verified present in 2017–2018 files)

| Purpose | Variable | Notes |
|---|---|---|
| Strata | `SDMVSTRA` | masked pseudo-strata; 15 in this cycle |
| PSU | `SDMVPSU` | 2 per stratum → design df = 30 − 15 = 15 |
| PFAS subsample weight | `WTSB2YR` | use this, NOT `WTMEC2YR`, for PFAS |
| Age | `RIDAGEYR` | 80 = 80 and over (top-coded) |
| Sex | `RIAGENDR` | 1 male, 2 female |
| Race/ethnicity | `RIDRETH3` | 1 Mexican American, 2 Other Hispanic, 3 NH White, 4 NH Black, 6 NH Asian, 7 Other/multiracial (no 5) |
| Income-to-poverty | `INDFMPIR` | 0–5, capped at 5; roughly 10% missing (check in your sample) |
| Education | `DMDEDUC2` | adults 20+ only; 1–5; 7 refused, 9 don't know → missing |

## PFAS specifics

Since 2013, PFOS and PFOA are reported as separate isomers:

| Analyte | Result | Comment code | % below LOD (adults, 2017–18) |
|---|---|---|---|
| n-PFOS (linear) | `LBXNFOS` | `LBDNFOSL` | 0.4 |
| Sm-PFOS (branched) | `LBXMFOS` | `LBDMFOSL` | 1.0 |
| n-PFOA (linear) | `LBXNFOA` | `LBDNFOAL` | 0.4 |
| Sb-PFOA (branched) | `LBXBFOA` | `LBDBFOAL` | 90.7 |
| PFHxS | `LBXPFHS` | `LBDPFHSL` | 0.8 |
| PFNA | `LBXPFNA` | `LBDPFNAL` | 7.4 |
| PFDA | `LBXPFDE` | `LBDPFDEL` | 10.6 |

- Comment code 1 = below LOD; those results are filled with LOD/√2.
- Many papers report "PFOS" as n-PFOS + Sm-PFOS. This project's outcome is
  n-PFOS alone. Be explicit about which when comparing numbers.
- Units: ng/mL = µg/L.
- Concentrations are right-skewed and roughly log-normal: model log values,
  summarize with geometric means.

## Validation targets

CDC's Biomonitoring Data Tables (cdc.gov/exposurereport) cover ages 12+, by
age group, sex, and race/ethnicity. `src/validate.py` reproduces those rows.
Confirm a CDC table is for 2017–2018 (not 2017–March 2020) and that you're
comparing geometric means, not medians. Adults 20+, n-PFOS: GM ≈ 3.11 ng/mL,
n = 1,616.

## Adding another file

1. Add its key and filename to `FILES` in `src/config.py`.
2. `python src/download_data.py --files demo pfas <key>`
3. Read its codebook; note missing-value codes (7/77/777 refused,
   9/99/999 don't know are typical).
4. Extend the merge in `src/build_database.py` (left-join onto the PFAS
   analysis table so the sample doesn't silently shrink), and print how many
   rows gain a non-missing value.

Common candidates: `BMX_J` (BMI: `BMXBMI`), `BIOPRO_J` (serum creatinine for
eGFR), `RHQ_J` (parity, breastfeeding).
