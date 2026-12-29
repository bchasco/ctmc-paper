# Experiment 1b: what if a detection is placed at the end of its time step?
#   source("simulations/exp1b_endpoint.R")
# The data of four cells of Experiment 1 (n = 10,000, rho = 0.5, mu = 0.02), each fitted twice: as usual (the Van Loan
# integral over the step), and with endpoint = TRUE, where a detected fish neither moves nor dies until the next step.
exp_run_1b <- if (exists("exp_run")) exp_run else TRUE
exp_run <- FALSE; source("simulations/exp1_recovery.R"); rm(exp_run)
exp1b_design <- exp1_design[exp1_design$n == 10000 & exp1_design$rho == 0.5 & exp1_design$mu == 0.02, ]
exp1b_one <- function(x, r) {
  a <- exp1_data(x, r); t <- targets(x$g, x$mu, x$rho)
  rbind(cbind(method = "Van Loan", estimate_rows(exp1_fit(a, x), t)),
        cbind(method = "boundary", estimate_rows(exp1_fit(a, x, endpoint = TRUE), t)))
}
if (exp_run_1b) {
  if (!exists("exp1b_reps")) exp1b_reps <- 100
  exp1b <- run_experiment("exp1b", exp1b_design, exp1b_reps, exp1b_one); save_run("exp1b", exp1b)
}
