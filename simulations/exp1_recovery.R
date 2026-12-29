# Experiment 1: does the model recover the parameters it was simulated from?
#   source("simulations/exp1_recovery.R")
# 32 cells: 1,000 or 10,000 fish; detection rho, mortality mu and passage g each low or high; daily or weekly steps.
# 100 data sets per cell (long). A quick look:  exp1_reps <- 2; exp1_cells <- c(1, 27)  first.
source("simulations/common.R")
exp1_design <- expand.grid(n = c(1000, 10000), rho = c(0.1, 0.5), mu = c(0.02, 0.05), g = c(0.05, 0.5), step = c(1, 7))
exp1_design$cell <- seq_len(nrow(exp1_design))                    # the cell number sets the seeds: do not reorder

exp1_data <- function(x, r) {                                      # data set r of cell x
  set.seed(10000 * x$cell + r)
  as_animals(simulate_chain(x$n, chain_study(x$step), chain_rates(x$g, x$mu, x$rho)))
}
exp1_fit <- function(animals, x, ...) fit_model(model_chain, animals, start_date = origin, step_length = x$step, start = chain_start(x$g, x$mu, x$rho), silent = TRUE, ...)
exp1_one <- function(x, r) estimate_rows(exp1_fit(exp1_data(x, r), x), targets(x$g, x$mu, x$rho))

if (!exists("exp_run")) exp_run <- TRUE                            # FALSE: only define the experiment
if (exp_run) {
  if (!exists("exp1_reps")) exp1_reps <- 100
  if (!exists("exp1_cells")) exp1_cells <- exp1_design$cell
  exp1 <- run_experiment("exp1", exp1_design[exp1_design$cell %in% exp1_cells, ], exp1_reps, exp1_one); save_run("exp1", exp1)
}
