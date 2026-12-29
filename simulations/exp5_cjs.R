# Experiment 5: the CTMC and an ordinary CJS on the same data.
#   source("simulations/exp5_cjs.R")
# The data of four cells of Experiment 1 (n = 10,000, rho = 0.1, daily steps). The arrays are the CJS occasions:
# survival phi = g / (g + mu), detection p = rho; at the last array only phi3 p3 can be estimated.
exp_run_5 <- if (exists("exp_run")) exp_run else TRUE
exp_run <- FALSE; source("simulations/exp1_recovery.R"); rm(exp_run)
exp5_design <- exp1_design[exp1_design$n == 10000 & exp1_design$rho == 0.1 & exp1_design$step == 1, ]
exp5_targets <- function(g, mu, rho) stats::qlogis(c(phi1 = g / (g + mu), phi2 = g / (g + mu), phi3 = rho * g / (g + mu), p1 = rho, p2 = rho))

cjs_rows <- function(animals, target) {
  id <- animals$id[animals$type == "release"]; seen <- function(s) as.integer(id %in% animals$id[animals$state == s & animals$n > 0])
  h <- stats::aggregate(n ~ a1 + a2 + a3, data.frame(a1 = seen("Reach2"), a2 = seen("Reach3"), a3 = seen("Past"), n = 1), sum)
  prob <- function(x) 1 / (1 + exp(-x))
  nll <- function(par) {
    phi <- prob(par$phi); p <- prob(par$p); never3 <- 1 - h$a3; never2 <- never3 * (1 - h$a2); never1 <- never2 * (1 - h$a1)   # not seen from array k on
    at3 <- phi[3] * h$a3 + (1 - phi[3]) * (1 - h$a3)                                              # phi[3] is phi3 p3
    at2 <- phi[2] * (h$a2 * p[2] + (1 - h$a2) * (1 - p[2])) * at3 + never2 * (1 - phi[2])
    at1 <- phi[1] * (h$a1 * p[1] + (1 - h$a1) * (1 - p[1])) * at2 + never1 * (1 - phi[1])
    -sum(h$n * log(at1))
  }
  obj <- RTMB::MakeADFun(nll, list(phi = stats::qlogis(c(0.8, 0.8, 0.5)), p = stats::qlogis(c(0.2, 0.2))), silent = TRUE)
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = list(eval.max = 1000, iter.max = 1000)); H <- obj$he(opt$par)
  e <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  data.frame(par = names(target), estimate = unname(opt$par), std_error = suppressWarnings(sqrt(diag(solve(H)))), target = unname(target), convergence = opt$convergence,
             max_grad = max(abs(obj$gr(opt$par))), pd_hess = min(e) > 0, condition = max(abs(e)) / min(abs(e)), nll = opt$objective)
}
ctmc_as_cjs_rows <- function(fit, target) {                        # logit phi = log g - log mu; SE by the delta method
  A <- matrix(0, 5, 8); for (k in 1:3) A[k, c(k, 3 + k)] <- c(1, -1); A[4, 7] <- A[5, 8] <- 1
  r <- estimate_rows(fit, targets(1, 1, 0.5))[1:5, ]
  r$par <- names(target); r$estimate <- drop(A %*% fit$opt$par); r$std_error <- sqrt(diag(A %*% fit$sdr$cov.fixed %*% t(A))); r$target <- unname(target); r
}
exp5_one <- function(x, r) {
  a <- exp1_data(x, r); t <- exp5_targets(x$g, x$mu, x$rho)
  rbind(cbind(model = "CTMC", ctmc_as_cjs_rows(exp1_fit(a, x), t)), cbind(model = "CJS", cjs_rows(a, t)))
}
if (exp_run_5) {
  if (!exists("exp5_reps")) exp5_reps <- 25
  exp5 <- run_experiment("exp5", exp5_design, exp5_reps, exp5_one); save_run("exp5", exp5)
}
