# Adding harm: analysis code

Code and data to reproduce the statistics in

> Randomized Cancer Trials in Which an Added Drug Worsened Outcomes: A Systematic Review.

The review identified 120 randomised trials in which adding a drug to an anticancer
backbone worsened outcomes. This repository recomputes every statistic reported in
the main text and the supplement from the supplementary tables (eTables).

## What is here

| Path | Content |
|---|---|
| `data/` | eTables 1–7 (Excel workbooks), as submitted |
| `analysis/reproduce.py` | Recomputes all reported statistics |
| `analysis/harmlib.py` | Table loading and small statistical helpers |
| `analysis/expected.json` | The values reported in the manuscript and supplement |
| `results/` | Output of the last run (`numbers.json`, `console_output.txt`, two CSV files) |
| `requirements.txt` | Package versions used |

## How to run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python analysis/reproduce.py --check
```

The script prints each statistic with a short key, writes `results/numbers.json`, and
with `--check` compares every value with `analysis/expected.json`. The last line should read
`Checked 169 values against the manuscript: 169 match`. It runs in a few seconds.

Versions used: Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, pandas 3.0.5, statsmodels 0.15.0, openpyxl 3.1.5.

## What the script computes

| Block | Where it is reported |
|---|---|
| 1. Included trials: tiers, narrow and broad, reasons for the broad label, patients, drug classes, backbones, patterns of harm, pretrial weaknesses | Results; Table 1; eMethods 3.4 and 3.6 |
| 2. Hazard ratios, later estimates and the timeline | Figure 2; Figure 3A–B; eMethods 3.3 |
| 3. Harmful trials per 1000 frame records, with Poisson regression for trend | Figure 3C; eMethods 3.2 |
| 4. Blinded comparison: any sign, Mantel–Haenszel odds ratio, area under the curve, all 28 tests of individual signs with Bonferroni adjustment, narrow trials | Figure 4A–B; eMethods 2 |
| 5. Backbone delivery, abstract reporting, how harm became apparent | eFigures 4–6 |
| 6. Chapman capture–recapture estimate | eMethods 3.5 |
| 7. Chance findings: share of phase 3 add-on trial reports that were harmful, number expected by chance, and the p-curve of the qualifying hazard ratios, including a post hoc split by whether the harm was explained | Results; eMethods 3.7 |
| 8. Reason for early stopping: trials stopped, closed or unblinded early, by the reason stated in the report | eAppendix 6; eMethods 1.8; eTable 3 |

Notes on methods:

- Odds ratios for individual signs are conditional maximum-likelihood estimates with exact
  95% CIs (`scipy.stats.contingency.odds_ratio`), the same estimates as `fisher.test` in R.
- The area under the curve has a DeLong CI; a bootstrap with 100 000 resamples (seed 20261111) is run as a check.
- z values for the p-curve are ln(HR) divided by the standard error recovered from the reported CI
  (`results/chance_z_values.csv` lists them).
- The reasons for the broad label are read from the free-text column of eTable 3 with the rules
  written out in `landscape()`.
- The workbooks contain live Excel formulas. The script does not read them; it recomputes
  everything from the data columns.

## What is not reproduced here

- **AI-assisted steps.** Searching, screening, extraction, blinded scoring and verification were
  done by language-model agents under written protocols. These steps cannot be rerun identically
  because the models change. Their protocols, instructions, logs and rulings are in the
  supplement (eMethods 1 and 2 and the search logs), and their outputs are the
  workbooks in `data/`.
- **Figures.** The published figures were drawn from the source-data sheets in eTables 6 and 7
  and finished by hand. Plotting code is not included.

## Data dictionary

Each workbook has a title row, a row of notes and then a header row. The main sheets are:

- `eTable_3_included_trials.xlsx`: one row per included trial (qualifying result, inclusion basis,
  evidence strength and the reason for a broad label, pattern of harm, pretrial evidence).
- `eTable_4_blinded_warning_signs.xlsx`, sheet `Trials`: one row per scored design card
  (group, period, backbone and the seven warning signs scored `yes`, `possible`, `no` or `na`).
- `eTable_6_source_data_figures.xlsx`: sheet `Trials` (master table), `Fig2 Forest` (hazard ratios
  and CIs), `Fig3C Rate` (frame records and harmful trials by period).
- `eTable_7_source_data_eFigures_4-6.xlsx`: backbone delivery, abstract coding and
  detection of harm.

## Licence

The code and data in this repository are licensed under the Creative Commons Attribution 4.0
International licence (CC BY 4.0; see `LICENSE`). You may share and adapt them for any purpose,
provided you give appropriate credit and indicate any changes.
