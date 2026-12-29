# Calibration of monthly ensemble precipitation forecasts in Bogor, Indonesia

Code for the paper *Performance Evaluation and Statistical Calibration of Monthly Ensemble
Precipitation Forecasts in Bogor, Indonesia* (Faidah, Rahmat, Syahputra),
submitted to CAUCHY: Jurnal Matematika Murni dan Aplikasi.

The code fits Bayesian model averaging (BMA, Raftery et al. 2005) with a normal kernel to
one-month-lead forecasts from five NMME systems at the Citeko station, in sliding windows of
12, 24 and 36 months that end one month before the target month, and scores the forecasts with
the closed-form continuous ranked probability score.

## Contents

| File | Purpose |
|---|---|
| `BMA_Raftery_Citeko.ipynb` | Full analysis: bias correction, EM estimation, sliding windows, CRPS, PIT, coverage, Diebold–Mariano tests, June 2023 parameters |
| `scripts/figures_2_to_5.py` | Figures 2–5 of the paper |
| `scripts/figure_1.py` | Figure 1 (monthly climatology, five panels) |
| `scripts/seasonal_scores.py` | Seasonal CRPS, weights over the whole period and PIT tails (Table 3 and related text) |
| `requirements.txt` | Python packages |

## Data

Place the input workbook at `data/20230630-DataCurahHujan.xlsx` (sheet `Citeko`, columns
`NCEP-CSFv2`, `COLA-RSMAS-CCSM4`, `NASA-GEOSS2S`, `CanSIPS-IC3`, `GFDL-SPEAR`, `Y`, `Date`).

* NMME forecasts are public and can be downloaded from the IRI Data Library
  (https://iridl.ldeo.columbia.edu/SOURCES/.Models/.NMME/), grid point 7°S, 107°E, lead 1 month,
  ensemble mean of each system.
* The Citeko rainfall observations (`Y`) were obtained from BMKG and are not publicly available. They
  can be requested from the corresponding author (defi.yusti@unpad.ac.id), with the permission of BMKG.

In Google Colab the notebook asks you to upload the workbook.

## Running

```bash
pip install -r requirements.txt
jupyter nbconvert --to notebook --execute BMA_Raftery_Citeko.ipynb
python scripts/figure_1.py
python scripts/figures_2_to_5.py
python scripts/seasonal_scores.py
```

Run the scripts from the repository root. The computation is deterministic (no random seed).
Tested with Python 3.13, NumPy 2.5, SciPy 1.18, pandas 3.0 and Matplotlib 3.11.
