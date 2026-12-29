# CTMC mark-recapture paper

Everything needed to reproduce the results in the paper, using the R package
[ctmcmr](https://github.com/bchasco/ctmcmr) (version 0.4.0, installed by `setup.R`).

## Case study: wild spring Chinook from McNary Dam, 2015 and 2016

Open `ctmc-paper.Rproj` in RStudio, then:

```r
source("get_real_data.R")       # once, on the computer that has the data
source("wenatchee_models.R")    # data -> three models -> fits, estimates and model table
```

| File | What it does |
|---|---|
| `setup.R` | installs and loads the exact version of ctmcmr |
| `get_real_data.R` | copies the raw data (and the old fits) from the old ctmcmr folder |
| `wenatchee_data.R` | raw files to one animal table and one covariate table |
| `wenatchee_models.R` | the models in the paper, as `ctmc_model()` statements, and their fits |
| `check_wenatchee.R` | compares these fits with the old, hand-written code |
| `git_run.R` | git from the R prompt |

| Name in the paper | Here | Model |
|---|---|---|
| CTMCyr | `Y2` | constant rates, detection by year, one predation rate |
| CTMCpred | `Y12` | + flow on the rate of leaving, spill on detection, predation by year in the colony season |
| CTMCpred + season | `Y12h` | + slower departure from McNary before 1 May |

`real_data/`, `old_results/` and `results/` stay on your computer. Only `tables/` goes into git.

## Still to move here

CJSyr, the predictive checks and c-hat, the recovery check, the simulation experiments, and the figures and tables.
