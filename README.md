# Hospital antibiotic prescribing, case-mix and progress towards WHO AWaRe targets in Chile: three Global-PPS waves (2015, 2017 and 2025)

Analysis code for the manuscript and supplementary appendix. The study uses the Global Point Prevalence Survey of Antimicrobial Consumption and Resistance (Global-PPS) for Chilean hospitals in 2015, 2017 and 2025. It covers 14 851 inpatients and 8625 antibiotic prescriptions in 36 hospitals.


## What the code does

The pipeline produces every number, table and figure in the paper from the Global-PPS export. It covers:

- **Use:** prevalence of antibiotic use, intensity (prescriptions and WHO defined daily doses, DDDs, per 100 adult inpatients) and agent choice by infection syndrome.
- **AWaRe composition:** the WHO AWaRe 2023 composition of prescriptions, adult DDDs and treated patients, and the distance from the WHO 60% and 70% Access targets, nationally and by hospital.
- **Uncertainty:** 95% CIs from a hospital-cluster bootstrap with 2000 replicates (percentile intervals).
- **Multilevel models (lme4):** random intercepts for hospital and hospital-by-wave, giving case-mix-adjusted wave effects. Between-hospital heterogeneity is summarised as the ICC, the median odds ratio and the change in variance after adjustment.
- **Decompositions of change and variation:**
  - Kitagawa decomposition of the change in prevalence.
  - Oaxaca–Blinder (Fairlie-type) decomposition of the change in Access share and Reserve use, separating composition from within-stratum change.
  - Shapley and covariance partitions of between- and within-hospital variance.
- **Pooled factor models:** for an Access prescription, receipt of a Reserve agent and survey-day DDDs per treated adult.
- **Resistance:** antibiotic treatment directed at resistant organisms, harmonising the 2015/2017 per-prescription flags with the 2025 organism-level resistance records.
- **Acquisition cost:**
  - Prices are CENABAST quantity-weighted prices per gram × WHO DDD, adjusted to 2025 prices with the Chilean CPI and converted at the 2025 average exchange rate (CLP 951·33 per US$).
  - An exact four-factor Shapley decomposition (prevalence, intensity, agent mix, price) of the change in cost.
  - Scenarios that move Watch volume to Access until the 60% and 70% targets are met.
- **Sensitivity analyses:** six prespecified analyses.

## Repository structure

```
analysis/
├── code/          R scripts (01–09) and the Word builder (08_build_docx.py)
├── data/          derived analysis files (.rds), CENABAST purchase records, World Bank CPI and exchange rate
├── output/        model results, bootstrap indicators, crosswalks, logs (.csv, .rds, .txt)
├── tables/        formatted manuscript (Table*.csv) and appendix (AppTable_*.csv) tables
├── figures/       Figures 1–3 and appendix figures S1–S4 (TIFF and PNG, 500 dpi)
└── docs/          Markdown sources of the first drafts of the manuscript and appendix
```

## Scripts

Run the scripts in numerical order. Each one reads the files written by the earlier ones.

| Script | Purpose | Main outputs |
|---|---|---|
| `01_clean.R` | Imports the Global-PPS export (Patients, Departments and Institutions sheets), validates and harmonises it across waves. Builds the nine-category ward typology and the ATC/DDD/WHO AWaRe 2023 crosswalk, computes DDDs and flags implausible doses. | `data/rx.rds` (one row per prescription), `data/pt.rds` (treated patients), `data/ward.rds` and `data/cell.rds` (ward denominators, all inpatients), `data/hosp.rds` (hospital × wave), `output/crosswalk_atc_ddd_aware.csv`, `output/data_dictionary.csv` |
| `02_descriptive.R` | Wave-level indicators for Tables 1–3, with hospital-cluster bootstrap 95% CIs (2000 replicates). | `output/indicators_boot.(rds\|csv)`, `output/table1_parts.rds`, `output/hospital_level.rds` |
| `03_models.R` | Multilevel models of prevalence, Access, Reserve and DDDs; ICC and median odds ratio by wave; case-mix-standardised Access share by hospital. | `output/model_effects.csv`, `output/heterogeneity_by_wave.csv`, `output/risk_standardised_access.(rds\|csv)` |
| `03b_decomposition.R` | Prevalence models with a wave × ward-group interaction; likelihood-ratio tests of random slopes; naive vs cluster-robust standard errors; Oaxaca–Blinder and Kitagawa decompositions. | `output/prevalence_wave_by_wardgroup.csv`, `output/random_slope_tests.csv`, `output/clustering_se_comparison.csv`, `output/oaxaca_composition.csv`, `output/kitagawa_prevalence.csv` |
| `03c_shapley.R` | Shapley decomposition of the total latent-scale variance. | `output/shapley_decomposition.csv` |
| `03d_stopreview.R` | Model of stop or review date documentation. The patient random effect is omitted because of quasi-separation. | `output/stopreview_model.rds` |
| `03e_explained.R` | Detailed Oaxaca–Blinder decomposition by factor group (linear probability model with pooled coefficients, 500 bootstrap replicates). Shapley decomposition of the between-hospital variance explained by each factor group. | `output/oaxaca_detailed.csv`, `output/hospital_variance_shapley.csv` |
| `03f_levels.R` | Splits the explained variance into between- and within-hospital parts, with each factor group's share at each level (covariance partition). | Results used in appendix table 9 and appendix figure S4 |
| `03g_pooled_factors.R` | Pooled multilevel models across waves: Access prescription (logistic, prescription level), receipt of a Reserve agent (logistic, treated-patient level) and log survey-day DDDs per treated adult (linear mixed model). | `output/pooled_factors.csv`, `tables/AppTable_pooled_factors.csv`, `output/log_03g.txt` |
| `04_sensitivity.R` | Prespecified sensitivity analyses: balanced hospital cohorts, complete-ward hospital-waves, core ward types only, J01 only, flagged doses included, alternative Access denominator, and ward-type stratification. | `output/sensitivity_core.csv`, `output/stratified_wardtype.csv`, `output/stratified_indication.csv` |
| `05_economic.R` | CENABAST price crosswalk; daily acquisition cost per 100 adult inpatients by wave and AWaRe category; four-factor Shapley decomposition of the change in cost; Access substitution scenarios; bed-day tariff comparison; elapsed stay in 2025. | `output/crosswalk_cenabast_price.csv`, `output/econ_*.csv`, `output/econ_results.rds`, `output/log_05.txt` |
| `06_figures.R` | Figures 1 and 2 and appendix figures S1–S4 (Lancet palette, Times New Roman). | `figures/Figure1_*`, `figures/Figure2_*`, `figures/FigureS1–S4_*` |
| `07_tables.R` | Formats all manuscript and appendix tables. Every number is read from the analysis outputs; nothing is hard-coded. | `tables/*.csv` |
| `08_resistance.R` | Harmonises resistance across waves and estimates resistance indicators with bootstrap CIs; produces Figure 3. | `output/resistance_*.csv`, `output/stopreview_by_aware.csv`, `figures/Figure3_resistance.(tiff\|png)` |

Notes:

- `06_figures.R` clears the `figures/` folder except Figure 3, so run `09_resistance.R` after it, as the numbering already does.
- The headers of some scripts (for example `06_figures.R` and `03g_pooled_factors.R`) describe earlier versions of the figure numbering or model specification. The README and the code itself are the current reference.

## How to reproduce

1. Put the Global-PPS export (`Export-Multi_Inpatients 2015-2017-2025 Filtered.xlsx`) in the parent folder of `analysis/`.
2. Each script sets its working directory with an absolute path through `setwd()`. Edit that line to point to your copy of `analysis/`.
3. Run the scripts in order:

```bash
cd analysis
for f in code/01_clean.R code/02_descriptive.R code/03_models.R code/03b_decomposition.R code/03c_shapley.R code/03d_stopreview.R code/03e_explained.R code/03f_levels.R code/03g_pooled_factors.R code/04_sensitivity.R code/05_economic.R code/06_figures.R code/07_tables.R code/09_resistance.R; do Rscript "$f" || break; done
```

The bootstrap and decomposition scripts (02, 03e, 04, 09) take the longest to run.

### Software

- R 4.5.1 with `dplyr`, `tidyr`, `stringr`, `readxl`, `data.table`, `lme4`, `sandwich`, `ggplot2`, `patchwork`, `scales` and `ggtext`.

```r
install.packages(c("dplyr", "tidyr", "stringr", "readxl", "data.table", "lme4", "sandwich", "ggplot2", "patchwork", "scales", "ggtext"))
```

## Data sources and availability

| Source | Content | Availability |
|---|---|---|
| Global-PPS (University of Antwerp) | Patient- and ward-level survey data, Chile 2015, 2017 and 2025 | Not included in this repository. Patient-level data belong to the participating hospitals and the Global-PPS network and are available on reasonable request, subject to their approval. 
| CENABAST, *Histórico de Compras Cenabast* | Public procurement records (net price, quantity, presentation) used for antibiotic prices | Public. Downloaded 24 November 2026 from the CENABAST GitHub repository (`usuariocenabast/Resguardo_Excel`); copy in `data/cenabast/` |
| World Bank World Development Indicators | Chilean CPI (FP.CPI.TOTL) and official exchange rate (PA.NUS.FCRF) | Public. Retrieved 24 November 2026; `data/macro_chile_worldbank.csv` |
| WHO | ATC/DDD index and AWaRe classification 2023 | Public. Encoded in `01_clean.R` and `output/crosswalk_atc_ddd_aware.csv` |

Hospital identifiers are anonymised in the files intended for sharing (`output/hospital_level_anonymised.csv` and `output/hospital_participation_anonymised.csv`).

## Key definitions

- **Antibiotic scope:** the agents covered by WHO AWaRe 2023. These are ATC J01 plus A07AA09 (oral vancomycin), A07AA11 (rifaximin), A07AA12 (fidaxomicin), P01AB01 (metronidazole) and J04AB (rifamycins). Other antimicrobials recorded by Global-PPS, such as antifungals and antivirals, are excluded.
- **Prevalence:** the percentage of all surveyed inpatients receiving at least one antibiotic at 08:00 on the survey day.
- **DDDs per 100 adult inpatients:** survey-day DDDs on adult wards divided by adult inpatients, × 100.
- **Access share:** the percentage of antibiotic prescriptions, or of adult DDDs, that are Access agents. It is compared with the WHO targets of 60% (2023) and 70% (2030 political declaration).
- **Daily acquisition cost:** the cost of survey-day antibiotic DDDs per 100 adult inpatients, pooled across all participating hospitals, in 2025 US$. Annual cost for a given bed base = (daily cost ÷ 100) × annual occupied adult bed-days.

## Licence and contact

The code is released under the MIT License (see `LICENSE`). The Global-PPS survey data are not covered by this licence and remain subject to the data-access conditions above
