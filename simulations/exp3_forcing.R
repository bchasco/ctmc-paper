# Experiment 3: a covariate that changes within a time step.
#   source("simulations/exp3_forcing.R")
# The rate of leaving reaches 1 and 2 follows a covariate x, a stand-in for river flow: eta(t) = eta exp(beta x(t));
# survival phi does not. Fish are simulated hour by hour and fitted with hourly steps, and with weekly steps that see
# only the weekly means of x. The fast part of x makes up 10% or 50% of its variance.
# 16 cells x 50 data sets; the hourly fits are slow, so this takes days on one computer. A quick look:
#   exp3_reps <- 1; exp3_cells <- 9  first.
exp_run_3 <- if (exists("exp_run")) exp_run else TRUE
source("simulations/common.R")
exp3_design <- expand.grid(rho = c(0.1, 0.5), beta = c(0.1, 0.5), g = c(0.05, 0.5), mu = 0.02, fast_share = c(NA, 0.1, 0.5))
exp3_design$cell <- seq_len(nrow(exp3_design))                      # do not reorder: the cell number sets the seeds
exp3_design <- exp3_design[!is.na(exp3_design$fast_share), ]        # cells 1 to 8 were a first design, not in the paper
if (!exists("exp3_n")) exp3_n <- 5000

# x: a slow and a fast mean-reverting random walk (they last about 40 and 1.5 days), hourly, mean 0 and SD 1
covariate_path <- function(seed, fast_share, days = study_days) {
  set.seed(seed); n <- days * 24
  walk <- function(tau, sd) { a <- exp(-1 / (24 * tau)); z <- numeric(n); z[1] <- stats::rnorm(1, 0, sd); e <- stats::rnorm(n, 0, sd * sqrt(1 - a^2))
    for (t in 2:n) z[t] <- a * z[t - 1] + e[t]; z }
  slow <- walk(40, 1); fast <- walk(1.5, 0.3); m <- function(z) z / stats::sd(z)
  s <- m((slow - mean(slow + fast)) / stats::sd(slow + fast)); f <- m(fast / stats::sd(slow + fast))
  x <- sqrt(1 - fast_share) * s + sqrt(fast_share) * f; centre <- mean(x); spread <- stats::sd(x)
  data.frame(day = seq_len(n) / 24, slow = (sqrt(1 - fast_share) * s - centre) / spread, fast = sqrt(fast_share) * f / spread, x = (x - centre) / spread)
}

# Clock: one "day" of the study stands for one hour, so that hourly and weekly steps are whole numbers (1 and 168).
# Rates are still per day: the offset log(1 / 24) turns them into rates per hour.
model_forcing <- ctmc_model(
  states = chain_states,
  eta = list(block(passages[1:2], ~ 0 + state + x + offset(per_hour)),   # rate of leaving reaches 1 and 2
             block(passages[3],   ~ 1 + offset(per_hour))),
  phi = block(reaches, ~ 0 + state),                                      # survival through a reach
  rho = list(block(passages[1:2], ~ 0 + state), block(passages[3], 1)))

exp3_one <- function(x, r, steps = c("hour", "week")) {
  path <- covariate_path(50000 + r, x$fast_share)$x; hours <- study_days * 24
  set.seed(40000 + 1000 * x$cell + r)
  sim <- simulate_chain(exp3_n, chain_study(1, hours), chain_rates(x$g, x$mu, x$rho, x = path, beta = x$beta, unit = 1 / 24), hours = 24)
  a <- as_animals(sim, last_day = hours); phi <- x$g / (x$g + x$mu); eta <- log(x$g + x$mu)
  t <- c(log_eta1 = eta, log_eta2 = eta, log_eta3 = eta, logit_phi1 = stats::qlogis(phi), logit_phi2 = stats::qlogis(phi), logit_phi3 = stats::qlogis(x$rho * phi),
         logit_rho1 = stats::qlogis(x$rho), logit_rho2 = stats::qlogis(x$rho), beta = x$beta)
  do.call(rbind, lapply(steps, function(s) {
    h <- if (s == "hour") 1 else 168; n <- hours / h
    cov <- data.frame(date = origin + 86400 * h * seq_len(n), x = colMeans(matrix(path, h)), per_hour = log(1 / 24))
    fit <- function(...) fit_model(model_forcing, a, cov, start_date = origin, step_length = h, silent = TRUE, ...)
    names <- { k <- fit(run = FALSE)$compiled$coefficients; ifelse(k$term == "x", "beta", ifelse(k$name == "log_eta2", "log_eta3", ifelse(k$name == "log_eta1", paste0("log_eta", ifelse(grepl("Reach1 ->", k$term), 1, 2)), NA))) }
    names[is.na(names)] <- setdiff(names(t), names)                        # phi 1 to 3, rho 1 and 2, in order
    begin <- ifelse(names == "beta", 0, t[names] + 0.3); id <- fit(run = FALSE)$compiled$coefficients$name
    f <- fit(start = lapply(split(seq_along(id), factor(id, unique(id))), function(i) unname(begin[i])))
    cbind(step = s, estimate_rows(f, t[names])) }))
}
if (exp_run_3) {
  if (!exists("exp3_reps")) exp3_reps <- 50
  if (!exists("exp3_cells")) exp3_cells <- exp3_design$cell
  exp3 <- run_experiment("exp3", exp3_design[exp3_design$cell %in% exp3_cells, ], exp3_reps, exp3_one); save_run("exp3", exp3)
}
