# CTMC mark-recapture paper

Everything needed to reproduce the results in the paper, using the R package
[ctmcmr](https://github.com/bchasco/ctmcmr) (version 0.4.0, installed by `setup.R`).

## Case study: wild spring Chinook from McNary Dam, 2015 and 2016

Open `ctmc-paper.Rproj` in RStudio, then:

```r
source("get_real_data.R")       # once, on the computer that has the data
source("wenatchee_models.R")    # data -> three models -> fits, Table 7, Figure 7
source("wenatchee_figures.R")   # Figures 2 to 6 and S15
source("map.R")                 # Figure 1
source("wenatchee_recovery.R")  # Figure S14 (fits the model 25 times: slow)
```

| File | What it does |
|---|---|
| `setup.R` | installs and loads the exact version of ctmcmr |
| `get_real_data.R` | copies the raw data (and the old fits) from the old ctmcmr folder |
| `wenatchee_data.R` | raw files to one animal table and one covariate table |
| `wenatchee_models.R` | the models in the paper, as `ctmc_model()` statements, and their fits |
| `paper_names.R` | the table and figure numbers of the paper, used as file names |
| `cjs.R` | the Cormack-Jolly-Seber benchmark (CJS + yr) and its comparison with CTMC + yr |
| `simulate.R` | simulates fish from a fitted model; used for Figures 4 to 6, c-hat and S14 |
| `wenatchee_figures.R`, `map.R`, `wenatchee_recovery.R` | the other case-study figures |
| `check_wenatchee.R` | compares these fits with the old, hand-written code |
| `git_run.R` | git from the R prompt |

| Name in the paper | Here | Model |
|---|---|---|
| CJS + yr | `fit_cjs()` | ordinary CJS, detection by year, no dates |
| CTMC + yr | `Y2` | constant rates, detection by year, one predation rate in the colony season |
| CTMC + yr + flow + predation | `Y12` | + flow on the rate of leaving, spill on detection, predation by year |
| CTMC + yr + flow + predation + seasonal | `Y12h` | + slower departure from McNary before 1 May |

`real_data/`, `old_results/` and `results/` stay on your computer. Files are named as in the paper (`tables/Table_7.csv`, `figures/Figure_7.png`); files starting with `check_` are not in the paper. Only `tables/` and `figures/` go into git.

See `FIX_LIST.md` for problems to fix before submission and `PAPER_OUTPUTS.md` for every figure and table in the paper and its status.

## Simulation experiments

```r
source("get_old_simulations.R")          # once, on the computer that has the results
source("simulations/figures.R")          # Figures S1 to S13, Tables S1 and S2 (quick: nothing is fitted)
source("simulations/check_simulations.R")   # reruns a few data sets and compares them with the stored results
```

| File in `simulations/` | What it does |
|---|---|
| `common.R` | the operating model (Eq. 10), the estimation model as a `ctmc_model()` statement, and how an experiment is run |
| `exp1_recovery.R` | Experiment 1: does the model recover its parameters? |
| `exp1b_endpoint.R` | Experiment 1b: detections placed at the end of a time step |
| `exp2_computation.R` | Experiment 2: computing time |
| `exp3_forcing.R` | Experiment 3: a covariate that changes within a time step |
| `exp4_survey.R` | Experiment 4: arrays and a survey in one fit |
| `exp5_cjs.R` | Experiment 5: the CTMC and a CJS on the same data |
| `stored/` | the results used in the paper (estimates from simulated fish only) |

Each experiment can be run again from its own script; the top of the file says how, and how to take a quick look first.
A full run of any of them takes hours to days. The seeds are those of the original runs.
