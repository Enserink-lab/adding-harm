# Adding harm: analysis code

Code and data to reproduce the statistics in

> Adding harm: cancer drug combination trials that performed worse than the backbone alone.

The review identified 120 randomised trials in which adding a drug to an anticancer
backbone worsened outcomes. This repository recomputes every statistic reported in
the main text and the supplementary appendix from the appendix tables.

## What is here

| Path | Content |
|---|---|
| `data/` | Appendix tables S1–S7 (Excel workbooks), as submitted |
| `analysis/reproduce.py` | Recomputes all reported statistics |
| `analysis/harmlib.py` | Table loading and small statistical helpers |
| `analysis/expected.json` | The values reported in the manuscript and appendix |
| `results/` | Output of the last run (`numbers.json`, `console_output.txt`, two CSV files) |
| `requirements.txt` | Package versions used |

The file names keep the original appendix numbering (tables S1–S7); in the manuscript these are
eTables 1–7. The labels inside `Table_S6_Source_data_figures.xlsx` follow the manuscript: the flow
diagram is eFigure 1 and the main figures are Figures 1–4. The table below and the comments in the
code still use the earlier numbering, in which these were figure 1 and figures 2–5.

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
| 1. Included trials: tiers, narrow and broad, reasons for the broad label, patients, drug classes, backbones, patterns of harm, pretrial weaknesses | Findings; table 1; appendix S3.4 and S3.6 |
| 2. Hazard ratios, later estimates and the timeline | Figure 3; figure 4A–B; appendix S3.3 |
| 3. Harmful trials per 1000 frame records, with Poisson regression for trend | Figure 4C; appendix S3.2 |
| 4. Blinded comparison: any sign, Mantel–Haenszel odds ratio, area under the curve, all 28 tests of individual signs with Bonferroni adjustment, narrow trials | Figure 5; appendix Methods S2 |
| 5. Backbone delivery, abstract reporting, how harm became apparent | Appendix figures S3–S5 |
| 6. Chapman capture–recapture estimate | Appendix S3.5 |
| 7. Chance findings: share of phase 3 add-on trial reports that were harmful, number expected by chance, and the p-curve of the qualifying hazard ratios, including a post hoc split by whether the harm was explained | Findings; appendix S3.7 |
| 8. Reason for early stopping: trials stopped, closed or unblinded early, by the reason stated in the report | Discussion; appendix S1.8; appendix table S3 |

Notes on methods:

- Odds ratios for individual signs are conditional maximum-likelihood estimates with exact
  95% CIs (`scipy.stats.contingency.odds_ratio`), the same estimates as `fisher.test` in R.
- The area under the curve has a DeLong CI; a bootstrap with 100 000 resamples (seed 20261111) is run as a check.
- z values for the p-curve are ln(HR) divided by the standard error recovered from the reported CI
  (`results/chance_z_values.csv` lists them).
- The reasons for the broad label are read from the free-text column of table S3 with the rules
  written out in `landscape()`.
- The workbooks contain live Excel formulas. The script does not read them; it recomputes
  everything from the data columns.

## What is not reproduced here

- **AI-assisted steps.** Searching, screening, extraction, blinded scoring and verification were
  done by language-model agents under written protocols. These steps cannot be rerun identically
  because the models change. Their protocols, instructions, logs and rulings are in the
  supplementary appendix (Methods S1 and S2 and the search logs), and their outputs are the
  workbooks in `data/`.
- **Figures.** The published figures were drawn from the source-data sheets in tables S6 and S7
  and finished by hand. Plotting code is not included.

## Data dictionary

Each workbook has a title row, a row of notes and then a header row. The main sheets are:

- `Table_S3_included_trials.xlsx`: one row per included trial (qualifying result, inclusion basis,
  evidence strength and the reason for a broad label, pattern of harm, pretrial evidence).
- `Table_S4_blinded_warning_signs.xlsx`, sheet `Trials`: one row per scored design card
  (group, period, backbone and the seven warning signs scored `yes`, `possible`, `no` or `na`).
- `Table_S6_Source_data_figures.xlsx`: sheet `Trials` (master table), `Fig2 Forest` (hazard ratios
  and CIs), `Fig3C Rate` (frame records and harmful trials by period).
- `Table_S7_source_data_appendix_figures_S3-S5.xlsx`: backbone delivery, abstract coding and
  detection of harm.

## Licence

The code and data in this repository are licensed under the Creative Commons Attribution 4.0
International licence (CC BY 4.0; see `LICENSE`). You may share and adapt them for any purpose,
provided you give appropriate credit and indicate any changes.
