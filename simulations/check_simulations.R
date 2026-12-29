# simulations/check_simulations.R -- do the new scripts give the stored results?
#   source("simulations/check_simulations.R")
# Simulates data set 1 of a few cells again (same seed), fits it with the new scripts and compares the estimates with
# the stored ones. Experiment 2 is timings, so it is not checked. Hourly fits of Experiment 3 are slow, so only its
# weekly fit is checked. Writes tables/check_simulations.csv.
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("simulations/check_simulations.R")) invokeRestart("abort")
for (f in c("exp1_recovery", "exp1b_endpoint", "exp3_forcing", "exp4_survey", "exp5_cjs")) { exp_run <- FALSE; source(sprintf("simulations/%s.R", f)) }
if (exists("exp_run")) rm(exp_run)
exp3_weekly <- function(x, r) exp3_one(x, r, "week")
check_one <- function(name, design, cell, one) {
  cat(name, "cell", cell, "... "); t0 <- Sys.time(); old <- stored(name)$rows; old <- old[old$cell == cell & old$rep == 1, ]
  if (!nrow(old)) { cat("not in the stored results\n"); return(NULL) }
  new <- tryCatch(suppressMessages(suppressWarnings(one(design[design$cell == cell, ], 1))), error = function(e) e)
  if (inherits(new, "error")) { cat("FAILED:", conditionMessage(new), "\n"); return(NULL) }
  k <- intersect(c("par", "method", "model", "step"), names(new)); old$step <- as.character(old$step)
  m <- merge(new[c(k, "estimate", "std_error", "nll")], old[c(k, "estimate", "nll")], by = k, suffixes = c("_new", "_stored"))
  d <- max(abs(m$estimate_new - m$estimate_stored) / m$std_error); cat(sprintf("%.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  data.frame(experiment = name, cell = cell, compared = nrow(m), nll_new = m$nll_new[1], nll_stored = m$nll_stored[1], largest_difference_in_se = d, same = d < 0.01)
}
checks <- rbind(check_one("exp1", exp1_design, 3, exp1_one), check_one("exp1", exp1_design, 27, exp1_one), check_one("exp1b", exp1b_design, 28, exp1b_one),
                check_one("exp3", exp3_design, 21, exp3_weekly), check_one("exp4", exp4_design, 4, exp4_one), check_one("exp5", exp5_design, 6, exp5_one))
cat("\n"); print(checks, digits = 7, row.names = FALSE)
utils::write.csv(checks, "tables/check_simulations.csv", row.names = FALSE)
if (paper_git) git_push("tables", "Simulation experiments: new scripts against the stored results")
