# Drug overdose mortality among non-Hispanic Black adults aged 55 and older, 1999–2023

Code and data for:

> Li Z\*, Jin Y\*, Smith MK, Schackman BR, Crable EL, Behrends CN, Wagner K, Walley AY, Marshall BDL, Zang X. **Higher drug overdose mortality among non-Hispanic Black adults aged 55 and older in the U.S.: Analysis of national death records from CDC's WONDER database (1999–2023).** *Drug and Alcohol Dependence Reports* 19 (2026) 100423. https://doi.org/10.1016/j.dadr.2026.100423
>
> \* Co-first authors.

Running the steps below reproduces the age-adjusted rates, Figures 1–3, the appendix figures and Appendix Table A2 (joinpoint results) in the published article. The quickest way is `sh run_all.sh` from the repository root.

## Data

All data are public and come from **CDC WONDER, Multiple Cause of Death** (https://wonder.cdc.gov/), 1999–2023.

- **Deaths:** unintentional drug poisoning deaths, underlying cause of death ICD-10 X40–X44.
- **Substances** (multiple cause of death): heroin (T40.1), fentanyl (T40.4), all opioids (T40.0–T40.4, T40.6), cocaine (T40.5), methamphetamine (T43.6). Co-involvement (cocaine & fentanyl, methamphetamine & fentanyl, heroin & fentanyl, cocaine & opioids) uses "AND" queries in CDC WONDER. Cocaine without opioids = cocaine − (cocaine AND any opioid).
- **Race/ethnicity:** defined first by Hispanic origin, then by race. 1999–2020 files use the 4 bridged race groups; 2018–2023 files use Single Race 6. Groups: non-Hispanic White, Black, AIAN and Hispanic, each split into younger (<55) and older (55+), plus Other.
- **Population:** the denominators that CDC WONDER provides.

```
data/raw/
    cdc_1999_2020/                   one csv per drug (1999–2020)
    cdc_2018_2023/                   one csv per drug (2018–2023, Single Race 6)
    cdc_all_drug_by_age_1999_2020/   all-drug deaths by 10-year age group, used for age adjustment
    cdc_all_drug_by_age_2018_2023/
data/processed/                      made by step 1
```

## Steps

Notebooks are run from the `code/` folder; the R script is run from the repository root.

| # | File | What it does | Main outputs |
|---|---|---|---|
| 1 | `code/01_process_cdc.ipynb` | Reads the raw CDC WONDER files, joins the two periods, builds the 9 demographic groups and computes crude and age-adjusted rates (2000 US standard population) by year × region × state × group × drug | `data/processed/cdc_1999_2023_population.csv`, `data/processed/cdc_age_adjusted_1999_2023.csv` (the main analysis table) |
| 2 | `code/02_plot_figures.ipynb` | Figures 1–3 (rates by group and drug; by region; contribution ratio) and appendix figures (2015–2023 versions, contribution ratio for all groups, trends by state) | `results/Fig1_*`, `results/Fig2_*`, `results/Fig3_*`, `results/Demo_Legend.*`, `results/Appendix/*` |
| 3 | `code/03_joinpoint_olderblack_national.R` | Joinpoint regression (R package `segmented`, one joinpoint, Davies test) of national age-adjusted rates among older Black adults, by drug | `results/National_Joinpoint_OlderBlack_with_CI.csv` (Appendix Table A2), `results/Fig_Joinpoint_AllDrug_National.png` |
| 4 | `code/04_paper_values.ipynb` | Prints numbers quoted in the text (e.g. older Black adults: 11.0 per 100,000 in 2015 → 61.1 in 2023) | — |

Commands (the same as `run_all.sh`):

```bash
cd code
jupyter nbconvert --to notebook --execute --inplace 01_process_cdc.ipynb
cd ..
Rscript code/03_joinpoint_olderblack_national.R
cd code
jupyter nbconvert --to notebook --execute --inplace 02_plot_figures.ipynb
jupyter nbconvert --to notebook --execute --inplace 04_paper_values.ipynb
```

Step 1 takes about 15 minutes. Steps 2–4 only need `data/processed/cdc_age_adjusted_1999_2023.csv`, which is already in the repository.

## Requirements

- Python 3 with the packages in `requirements.txt` (`pip install -r requirements.txt`)
- R with the packages `tidyverse`, `segmented` and `strucchange`

## Notes

- **Suppressed cells.** CDC WONDER hides counts of 1–9 deaths. Here those cells are counted as 0, so rates for small groups (especially AIAN and some state-level series) are lower bounds and should be read with caution.
- **Joinpoint for fentanyl.** Among older Black adults, fentanyl deaths for 2007–2013 are suppressed, so the series is 2006 and 2014–2023. When `segmented` cannot fit this series, the script searches the breakpoint over the observed years and fits a piecewise log-linear model at the best one. This gives the published breakpoint (2014) and APCs (5.04 before, 49.43 after); the confidence intervals are slightly narrower than in the article because the breakpoint is treated as fixed.
