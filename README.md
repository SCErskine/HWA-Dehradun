# HWA-Dehradun

Code and data for **"Sustained high-coverage sterilisation and its relationship with free-roaming dog density in Dehradun, India"**

Authors: Sarah Erskine et al.

## Overview

This project analyses nearly a decade (October 2016 to October 2025) of repeated street surveys from Dehradun, India, where an Animal Birth Control (ABC) programme has sterilised over 53,000 dogs since 2016. It asks whether higher sterilisation coverage is associated with lower free-roaming dog density.

Dog counts are modelled with Bayesian hierarchical Poisson models (R, `brms`). The main models compare coverage from the same survey (Model 1A) with coverage from the same zone and season 12 months earlier (Model 1B), with sensitivity analyses for the zones included, assumed pre-programme coverage, and how time is controlled.

The analysis is observational. Coverage rose over the same period in which density fell, so the data cannot fully separate an association with coverage from other change over time shared by all zones. The time-control analyses are designed to show how much the results depend on this.

## Repository contents

| File | Description |
|---|---|
| `Dehradun data final.xlsx` | Survey data. The models use the sheet **"All Data removed averages"** (one row per zone and survey day). Other sheets hold the raw data, daily counts with averages removed and track lengths. |
| `Sterilisations per month.xlsx` | Monthly and cumulative number of sterilisations by programme month and by sex. |
| `Models 1A and 1B with toggle for time control.R` | Primary models 1A and 1B, the sensitivity scenarios (all 12 zones or the original six; imputed pre-programme coverage of 0%, 5% and 10% for 1B), the summary figure and Table 1. A `TIME_ADJ` setting switches the time control between `"linear"`, `"categorical"` and `"none"`. |
| `Supplementary Model 1A drop early surveys.R` | Model 1A (all 12 zones) refitted after excluding the earliest survey rounds, with a forest plot and table. |
| `Supplementary sterilised unsterilised populations modelled separately.R` | The same model fitted separately to sterilised and unsterilised dogs, to show how the composition of the population changed. |

## Data

Surveys were repeated street counts along fixed tracks in each zone, in two seasons (May/June and October), over 19 survey rounds. Each zone was counted on two consecutive days in a round (three in a few cases; one in May/June 2020).

Variables used in the models:

| Column | Meaning |
|---|---|
| `Date`, `Survey number`, `Season` | Survey date, round (1 to 19) and season (`October` or `May/June`) |
| `Zone` | Survey zone (12 zone labels; the original six are A to F) |
| `Total Count` | All dogs counted |
| `Surveyed Track Length` | Distance surveyed in km, used as a log offset so models estimate dogs per km |
| `Total Known` | Dogs of known sterilisation status |
| `Total Sterilized` | Sterilised dogs (identified by ear notch) |
| `% Total Sterilized` | Sterilisation coverage: sterilised dogs as a proportion of known dogs |

The sheet also includes counts by sex and pups, lactating females, body condition and skin conditions, which are used descriptively and not in these models.

## Methods in brief

Models are fitted with `brms` (Stan), using a Poisson likelihood with a log link:

```r
Total_Count ~ Ster_z * Season + Year_z +
              (1 + Ster_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
```

- `Ster_z` is standardised coverage (same survey for Model 1A, 12 months earlier for Model 1B).
- `Year_z` is survey date in years (standardised). The `categorical` option uses `Year_f`, calendar year as a factor, and `none` removes the term.
- `(1 + Ster_z | Zone)` gives each zone its own intercept and coverage slope.
- `(1 | Zone_Survey)` is an observation-level random effect that absorbs overdispersion and repeated counts within a survey. A negative binomial model failed to converge, so a Poisson model with this term is used.
- Priors: normal(0, 2) for the intercept, normal(0, 1) for coefficients, exponential(1) for standard deviations and LKJ(2) for correlations. Four chains of 8,000 iterations (4,000 warm-up).

Effects are reported as the percentage change in dogs per km for a 10 percentage point increase in coverage, with 95% credible intervals and the probability that the association is negative, for each season.

## Reproducing the analysis

Requirements: R with the packages `brms`, `dplyr`, `ggplot2`, `patchwork` and `readxl`, and a working Stan installation (`rstan` or `cmdstanr`).

1. Download the repository and set it as the R working directory.
2. Load the data and tidy the column names. The header `Total Known` in the spreadsheet has a trailing space, which the scripts do not expect:

   ```r
   library(readxl)
   Dehradun_data_final <- read_excel("Dehradun data final.xlsx", sheet = "All Data removed averages")
   names(Dehradun_data_final) <- trimws(names(Dehradun_data_final))
   ```

3. Open one of the scripts, set the options at the top (for example `TIME_ADJ`), and run it. Each script expects an object called `Dehradun_data_final`.
4. Fits are cached in a `fits/` folder and reused when the data and model are unchanged. Delete files there to force a refit. Full refits of all ten specifications take a long time. Fit files are large because all parameters are saved.
5. Outputs (figures as PDF and PNG, and Table 1 and convergence tables as CSV) are written to the working directory. File names include the time-control setting so runs do not overwrite each other.

Run the main script once for each time control (`"linear"`, `"categorical"` and `"none"`) to reproduce the primary and supplementary tables.

## Key findings (summary)

- City-wide dog density fell over the study (about 10.4 to 5.6 dogs per km) while sterilisation coverage rose from about 3% to 89%.
- Models estimated that a 10 percentage point increase in coverage was associated with a modest decline in dogs per km (about 1 to 3% with a linear year trend). Most credible intervals include zero.
- Because coverage and time are strongly correlated, estimates depend on how time is controlled: larger with no control for time, smaller with year as a categorical variable.
- The results do not change with wider priors or when the first survey rounds are excluded one at a time, though precision falls.

See the paper for full results and interpretation.

## Citation

Please cite the paper (reference to be added on publication).

## Contact

Sarah Erskine
PhD Researcher, University of Cambridge
