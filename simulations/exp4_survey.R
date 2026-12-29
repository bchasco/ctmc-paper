# Experiment 4: arrays and a survey in one fit.
#   source("simulations/exp4_survey.R")
# Experiment 1's chain plus a survey of reach 2 at the end of every week, which finds a fish with probability p and
# leaves it there. The same data are fitted with daily and with weekly steps.
exp_run_4 <- if (exists("exp_run")) exp_run else TRUE
source("simulations/common.R")
exp4_design <- expand.grid(rho = c(0.1, 0.5), g = c(0.05, 0.5), p = c(0.1, 0.3), mu = 0.02); exp4_design$cell <- seq_len(nrow(exp4_design))
if (!exists("exp4_n")) exp4_n <- 10000

model_survey <- ctmc_model(
  states = chain_states,
  g   = block(passages, ~ 0 + state),
  mu  = block(reaches,  ~ 0 + state),
  rho = list(block(passages[1:2], ~ 0 + state), block(passages[3], 1)),
  p   = block("Reach2", ~ 1))                                      # the survey

exp4_one <- function(x, r) {
  set.seed(60000 + 1000 * x$cell + r)
  a <- as_animals(simulate_chain(exp4_n, chain_study(1, survey = TRUE), chain_rates(x$g, x$mu, x$rho, p = x$p)), survey = TRUE)
  t <- c(targets(x$g, x$mu, x$rho), logit_p = stats::qlogis(x$p)); start <- c(chain_start(x$g, x$mu, x$rho), logit_p = stats::qlogis(x$p) + 0.3)
  do.call(rbind, lapply(c(day = 1, week = 7), function(s) cbind(step = if (s == 1) "day" else "week",
    estimate_rows(fit_model(model_survey, a, start_date = origin, step_length = s, start = start, silent = TRUE), t))))
}
if (exp_run_4) {
  if (!exists("exp4_reps")) exp4_reps <- 100
  exp4 <- run_experiment("exp4", exp4_design, exp4_reps, exp4_one); save_run("exp4", exp4)
}
