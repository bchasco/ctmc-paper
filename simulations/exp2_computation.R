# Experiment 2: how much faster is the segmented tree?
#   source("simulations/exp2_computation.R")
# One evaluation of the negative log-likelihood and its gradient, timed two ways on the same data: with the segmented
# tree (what the package does) and with one matrix product per time step. Nothing is fitted. The seconds depend on the
# computer. A quick look:  exp2_data <- 1  first.
#   Part A  four states; 1,000 or 10,000 fish; slow or fast passage; 252 or 756 days
#   Part B  a chain of 3 or 24 reaches (4 or 25 states); 1,000 fish, 252 days
exp_run_2 <- if (exists("exp_run")) exp_run else TRUE
source("simulations/common.R")
exp2_design <- expand.grid(n = c(1000, 10000), g = c(0.05, 0.5), T_max = c(252, 756), rho = 0.5, mu = 0.02); exp2_design$cell <- seq_len(nrow(exp2_design))

# The two ways of computing the same thing. `rates` and `par` are the matrices of the model and its parameters.
time_both <- function(study, sim, rates, par, n_eval) {
  h <- suppressMessages(build_history_data(study, sim$fish, sim$seen[c("fish_id", "date", "event_name")]))
  do.call(rbind, lapply(c("tree", "sequential"), function(m) {
    secs <- function(expr) system.time(expr)[["elapsed"]]
    build <- secs(o <- make_ctmc_objective(study, h, rates, par, tree = m == "tree")); o$fn(o$par); o$gr(o$par)      # one untimed evaluation
    many <- function(k) secs(for (i in seq_len(k)) { o$fn(o$par); o$gr(o$par) }) / k
    k <- max(1, ceiling(0.05 / max(many(1), 1e-4)))                                                                # fast ones are repeated, then averaged
    out <- data.frame(method = m, eval = seq_len(n_eval), secs = replicate(n_eval, many(k)), build = build, nll = o$fn(o$par), histories = length(unique(h$history_id)))
    rm(o); invisible(gc()); out }))                                                                                  # the big ones need several GB
}
chain_par <- function(g, mu, rho) { t <- unname(targets(g, mu, rho)); list(log_g = t[1:3], log_mu = t[4:6], logit_rho = t[7:8]) }
chain_fit_rates <- function(parameters, study, group) {                # the four-state estimation model as matrices
  g <- exp(parameters$log_g); mu <- exp(parameters$log_mu); rho <- 1 / (1 + exp(-parameters$logit_rho))
  E <- function(i, j) { M <- matrix(0, 4, 4); M[i, j] <- 1; M }; move <- function(i, j) E(i, j) - E(i, i)
  G <- g[1] * move(1, 2) + g[2] * move(2, 3) + g[3] * move(3, 4) + mu[1] * move(1, 4) + mu[2] * move(2, 4) + mu[3] * move(3, 4)
  rep(list(list(G = G, R_list = list(rho[1] * g[1] * E(1, 2), rho[2] * g[2] * E(2, 3), g[3] * E(3, 4)), P_list = list())), study$T_max)
}
long_study <- function(k) { s <- c(paste0("Reach", seq_len(k)), "Dead")
  schedule <- expand.grid(event_name = paste0("dam", seq_len(k)), date = origin + 86400 * seq_len(study_days), stringsAsFactors = FALSE); schedule$active <- TRUE
  ctmc_study(data.frame(state_id = seq_along(s), label = s, absorbing = s == "Dead"),
             data.frame(event_name = paste0("dam", seq_len(k)), mechanism = "transition", index = seq_len(k), state = s[-1], reroute_to = NA_character_), schedule, T_max = study_days, origin = origin) }
long_rates <- function(parameters, study, group) {                      # k reaches that share g, mu and rho
  n <- study$n_state; g <- exp(parameters$log_g); mu <- exp(parameters$log_mu); rho <- 1 / (1 + exp(-parameters$logit_rho))
  E <- function(i, j) { M <- matrix(0, n, n); M[i, j] <- 1; M }; k <- seq_len(n - 1)
  G <- g * Reduce(`+`, lapply(k, function(i) E(i, i + 1) - E(i, i))) + mu * Reduce(`+`, lapply(k, function(i) E(i, n) - E(i, i)))
  rep(list(list(G = G, R_list = lapply(k, function(i) rho * g * E(i, i + 1)), P_list = list())), study$T_max)
}
if (exp_run_2) {
  if (!exists("exp2_data")) exp2_data <- 10
  if (!exists("exp2_cells")) exp2_cells <- exp2_design$cell
  part_a <- run_experiment("exp2a", exp2_design[exp2_design$cell %in% exp2_cells, ], exp2_data, function(x, r) {
    set.seed(20000 + 1000 * x$cell + r); study <- chain_study(1, x$T_max)
    time_both(study, simulate_chain(x$n, study, chain_rates(x$g, x$mu, x$rho)), chain_fit_rates, chain_par(x$g, x$mu, x$rho), 20) })
  part_b <- run_experiment("exp2b", data.frame(cell = 1:2, states = c(4, 25)), min(exp2_data, 3), function(x, r) {
    set.seed(30000 + 100 * x$states + r); study <- long_study(x$states - 1); par <- list(log_g = log(0.5), log_mu = log(0.02), logit_rho = 0)
    fish <- data.frame(fish_id = sprintf("f%05d", 1:1000), entry_date = origin + 86400 * sample(1:150, 1000, replace = TRUE), entry_state = "Reach1")
    time_both(study, list(fish = fish, seen = simulate_detections(study, long_rates, par, fish)), long_rates, par, 5) })
  cat("Largest difference between the two in the negative log-likelihood:", signif(max(abs(part_a$nll[part_a$method == "tree"] - part_a$nll[part_a$method == "sequential"])), 2), "\n")
  saveRDS(list(part_a = part_a, part_b = part_b), "results/simulations/exp2.rds"); cat("Saved: results/simulations/exp2.rds\n")
}
