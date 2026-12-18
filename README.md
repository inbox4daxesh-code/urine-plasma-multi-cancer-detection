# Urine and plasma metabolite panel for multi-cancer detection

R code for the paper "A urine and plasma metabolite panel enables multi-cancer detection with supervised and unsupervised learning".

The panel comprises four metabolites measured by mass spectrometry: creatine riboside (CR), N-acetylneuraminic acid (NANA), cortisol sulfate (CS) and CPG. The script reproduces every number, table and figure in the paper from the participant-level data.

## Contents

| File | Description |
|---|---|
| `MultiCancer_Analysis.R` | Complete analysis: data cleaning, Z-scores, combined score, supervised (random forest) and unsupervised (Gaussian mixture) models, leave-one-study-out validation, survival analysis, tables and figures |
| `LICENSE` | MIT license |

## Requirements

R 4.5.3 with the packages pROC 1.19.1, mclust 6.1.4, ranger 0.18.0, survival and svglite (jsonlite optional).

```r
install.packages(c("pROC", "mclust", "ranger", "survival", "svglite", "jsonlite"))
```

## Input data

Load the data into R as a data frame named `dat`, one row per sample, with these columns:

| Column | Content |
|---|---|
| `ID`, `Cohort` | Participant ID and cohort |
| `CASECAT` | 1 = cancer case, 0 = control |
| `CANCER TYPE` | Cancer type of the study group |
| `Matrix` | Sample type (Urine or Plasma) |
| `CRUM`, `NANAUM`, `CSUM`, `CPGUM` | Metabolite concentrations |
| `STAGECAT` | Stage (1 to 4; cases only) |
| `AGE`, `SEXCAT`, `RACECAT`, `SMOKINGCAT2`, `BMI` | Demographic covariates |
| `TIME ALIVE (M)`, `SURVIVALCAT` | Follow-up in months and vital status (1 = died) |

## How to run

1. Load the data as `dat`.
2. Run `MultiCancer_Analysis.R` from top to bottom in one R session (about 2 minutes).
3. Tables (.csv) and figures (.svg and .pdf) are written to `output/tables` and `output/figures` in the working directory.

The random seed is fixed (`set.seed(2026)`). Bootstrap confidence intervals and the random forest depend on the random-number sequence, so run the script in one session to reproduce the reported values exactly. Key values are printed to the console for checking.

## Data availability

Participant-level data are not included in this repository. Access is described in the Data availability statement of the paper.

## License

MIT. See `LICENSE`.
