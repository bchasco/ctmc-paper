# simulations/common.R -- what every simulation experiment shares. Each experiment script sources it.
#   1. the operating model (Eq. 10): simulates fish moving down a chain of three reaches
#   2. the estimation model, written with ctmc_model()
#   3. running an experiment and collecting the estimates
if (!file.exists("simulations/common.R")) stop("Open ctmc-paper.Rproj first: the scripts run from the project folder.")
source("setup.R")
options(ctmcmr.base = FALSE)                                     # no smoke test for every simulated data set
origin <- as.POSIXct("2026-01-01", tz = "UTC"); study_days <- 252

# ==== 1. Operating model ===========================================================================
# States: Reach1, Reach2, Reach3, Dead. A fish leaves a reach downstream at rate g or dies at rate mu (per day);
# an array at the end of each reach detects a passing fish with probability rho. Passing the third array ends the
# study for that fish, so it is a move to Dead that array 3 can see. The same g, mu and rho in every reach.
#   x, beta  Experiment 3: g and mu of reaches 1 and 2 are multiplied by exp(beta x), one x per step
#   p        Experiment 4: weekly survey of reach 2 that finds a fish with probability p
#   unit     days per time step of the clock (1, or 1/24 when one "day" of the clock stands for one hour)
chain_rates <- function(g, mu, rho, x = 0, beta = 0, p = NULL, unit = 1) function(parameters, study, group) {
  g <- g * unit; mu <- mu * unit; week_end <- cumsum(rep_len(study$dt, study$T_max)) %% 7 < 1e-9
  only <- function(i, j, value) { M <- matrix(0, 4, 4); M[i, j] <- value; M }
  lapply(seq_len(study$T_max), function(t) {
    f <- exp(beta * x[min(t, length(x))])
    G <- rbind(c(-(g + mu) * f, g * f,           0,         mu * f),
               c(0,             -(g + mu) * f,   g * f,     mu * f),
               c(0,             0,               -(g + mu), g + mu),
               c(0,             0,               0,         0))
    list(G = G, R_list = list(only(1, 2, rho * g * f), only(2, 3, rho * g * f), only(3, 4, rho * g)),
         P_list = if (!is.null(p)) list(only(2, 2, if (week_end[t]) p else 0)) else list())
  })
}
chain_study <- function(step = 1, days = study_days, survey = FALSE) {
  states <- data.frame(state_id = 1:4, label = c("Reach1", "Reach2", "Reach3", "Dead"), absorbing = c(FALSE, FALSE, FALSE, TRUE))
  detectors <- data.frame(event_name = c("dam1", "dam2", "dam3"), mechanism = "transition", index = 1:3, state = c("Reach2", "Reach3", "Dead"), reroute_to = NA_character_)
  if (survey) detectors <- rbind(detectors, data.frame(event_name = "survey", mechanism = "occupancy", index = 1, state = "Reach2", reroute_to = NA))
  steps <- days / step
  schedule <- expand.grid(event_name = detectors$event_name, date = origin + 86400 * step * seq_len(steps), stringsAsFactors = FALSE)
  schedule$active <- schedule$event_name != "survey" | as.numeric(difftime(schedule$date, origin, units = "days")) %% 7 < 1e-9
  ctmc_study(states, detectors, schedule, T_max = steps, origin = origin, step_length = step)
}
# n fish released in Reach1 at the start of a day drawn from days 1 to 150, and what the arrays (and survey) saw
simulate_chain <- function(n, study, rates, hours = 1) {
  fish <- data.frame(fish_id = sprintf("f%05d", seq_len(n)), entry_date = origin + 86400 * hours * sample(1:150, n, replace = TRUE), entry_state = "Reach1")
  list(fish = fish, seen = simulate_detections(study, rates, list(), fish))
}

# ==== 2. Estimation model ==========================================================================
# As the operating model, but every reach has its own rates, and detection at the last array is fixed at 1 (it cannot
# be separated from passage there). States "Past" (seen at array 3) and "Dead" are both final.
reaches <- c("Reach1", "Reach2", "Reach3")
passages <- c("Reach1 -> Reach2", "Reach2 -> Reach3", "Reach3 -> Past")
chain_states <- c(Reach1 = "observation", Reach2 = "observation", Reach3 = "observation", Past = "observation", Dead = "observation")
model_chain <- ctmc_model(
  states = chain_states,
  g   = block(passages, ~ 0 + state),                            # passage
  mu  = block(reaches,  ~ 0 + state),                            # mortality
  rho = list(block(passages[1:2], ~ 0 + state),                  # detection at arrays 1 and 2
             block(passages[3], 1)))

# The simulated fish as one animal table. The row with n = 0 says how long the arrays ran; with a survey, there is
# one such row for every week, found something or not.
as_animals <- function(sim, last_day = study_days, survey = FALSE) {
  s <- sim$seen; to <- c(dam1 = "Reach2", dam2 = "Reach3", dam3 = "Past", survey = "Reach2")
  rbind(data.frame(id = sim$fish$fish_id, time = sim$fish$entry_date, state = "Reach1", type = "release", seen_as = "none", n = 1),
        if (nrow(s)) data.frame(id = s$fish_id, time = s$date, state = unname(to[s$event_name]), type = "observation",
                                seen_as = ifelse(s$event_name == "survey", "occupancy", "transition"), n = 1),
        data.frame(id = "", time = origin + 86400 * last_day, state = "Reach2", type = "observation", seen_as = "transition", n = 0),
        if (survey) data.frame(id = "", time = origin + 86400 * seq(7, last_day, by = 7), state = "Reach2", type = "observation", seen_as = "occupancy", n = 0))
}

# What the fit should return on the working scale. With detection at array 3 fixed at 1, reach 3 absorbs the misses:
# its g is rho g and its mu is mu + (1 - rho) g.
targets <- function(g, mu, rho) c(log_g1 = log(g), log_g2 = log(g), log_g3 = log(rho * g), log_mu1 = log(mu), log_mu2 = log(mu), log_mu3 = log(mu + (1 - rho) * g),
                                  logit_rho1 = stats::qlogis(rho), logit_rho2 = stats::qlogis(rho))
# Starting values: the targets + 0.3
chain_start <- function(g, mu, rho) { s <- unname(targets(g, mu, rho)) + 0.3; list(log_g = s[1:3], log_mu = s[4:6], logit_rho = s[7:8]) }

# ==== 3. Running an experiment =======================================================================
# One row per parameter: estimate, standard error, target, and the diagnostics of the fit
estimate_rows <- function(fit, target) {
  k <- check_fit(fit); est <- unname(fit$opt$par); V <- fit$sdr$cov.fixed
  if (length(est) != length(target)) stop("Internal: the fit and its targets have different parameters.")
  data.frame(par = names(target), estimate = est, std_error = unname(sqrt(diag(V))), target = unname(target), convergence = fit$convergence, max_grad = fit$max_abs_gradient,
             pd_hess = isTRUE(fit$sdr$pdHess), condition = k$condition_number, nll = fit$nll)
}
# Runs `one(cell, replicate)` for every cell and replicate; it returns estimate_rows(). Each cell is saved when it is
# done, so a stopped run goes on where it stopped. A fit that fails is kept as a row with its error message.
run_experiment <- function(name, design, n_rep, one, folder = "results/simulations") {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE); out <- list(); t0 <- Sys.time()
  for (i in seq_len(nrow(design))) {
    x <- design[i, ]; file <- sprintf("%s/%s_cell%02d_%d.rds", folder, name, x$cell, n_rep)
    if (file.exists(file)) { cat(name, "cell", x$cell, ": already done\n"); out[[i]] <- readRDS(file); next }
    rows <- lapply(seq_len(n_rep), function(r) {
      z <- tryCatch(suppressMessages(suppressWarnings(one(x, r))), error = function(e) data.frame(par = NA, error = conditionMessage(e)))
      cat(sprintf("\r%s cell %d (%d of %d), data set %d of %d, %.0f min   ", name, x$cell, i, nrow(design), r, n_rep, as.numeric(difftime(Sys.time(), t0, units = "mins")))); utils::flush.console()
      if (is.null(z$error)) z$error <- NA
      cbind(x, rep = r, z, row.names = NULL) })
    cols <- unique(unlist(lapply(rows, names))); rows <- do.call(rbind, lapply(rows, function(z) { z[setdiff(cols, names(z))] <- NA; z[cols] }))
    saveRDS(rows, file); out[[i]] <- rows; cat("\n")
  }
  out <- do.call(rbind, out); rownames(out) <- NULL; out
}
# A fit counts as converged if the optimizer says so, the Hessian is positive definite and every SE is finite
converged <- function(rows) {
  ok <- rows$convergence %in% 0 & !(rows$pd_hess %in% FALSE) & is.finite(rows$std_error)
  id <- if (!is.null(rows$fit)) rows$fit else do.call(paste, rows[intersect(c("cell", "rep", "method", "step", "model"), names(rows))])
  as.logical(stats::ave(ok, id, FUN = all))
}
# Results: simulations/stored/ holds the runs used in the paper (simulated fish only, so they are in git)
stored <- function(name) { f <- file.path("simulations/stored", paste0(name, ".rds"))
  if (!file.exists(f)) stop("No ", f, ". Run source(\"get_old_simulations.R\") on the computer that has the results, or the experiment itself."); readRDS(f) }
save_run <- function(name, rows) { dir.create("results/simulations", recursive = TRUE, showWarnings = FALSE)
  f <- file.path("results/simulations", paste0(name, ".rds")); saveRDS(list(rows = rows), f)
  cat("Saved:", f, "\nTo use this run in the figures, copy it to simulations/stored/.\n") }
