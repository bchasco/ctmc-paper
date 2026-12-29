# wenatchee_recovery.R -- Figure S14: can the selected model recover its own parameters?
#   source("wenatchee_recovery.R")          after wenatchee_models.R
# Simulates 25 data sets at the estimates and fits the model to each. Every data set is saved when it is done, so the
# script can be stopped (Esc) and started again. A quick look:  n_recovery <- 2  first.
if (!exists("n_recovery")) n_recovery <- 25
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("wenatchee_recovery.R")) invokeRestart("abort")
local({ paper_fit <<- FALSE; on.exit(rm(paper_fit, envir = globalenv())); source("wenatchee_models.R") })   # data and models
source("simulate.R"); library(ggplot2)
best <- "Y12h"; f0 <- readRDS("results/wenatchee_Y12h.rds"); real <- real_fish(d); truth <- fit_parameters_of(f0)
folder <- "results/recovery"; dir.create(folder, showWarnings = FALSE)

# The 16 reported quantities, each with its standard error (delta method)
quantities <- function(f) {
  k <- coef(f); i <- function(par, to = NULL, term = NULL) which(k$parameter == par & (if (is.null(to)) TRUE else k$applies_to == to) & (if (is.null(term)) TRUE else k$term == term))
  prob <- function(j, shift = 0) { p <- stats::plogis(k$estimate[j] + shift); c(p, p * (1 - p) * k$std_error[j]) }
  days <- function(j) { t <- exp(-k$estimate[j]); c(t, t * k$std_error[j]) }
  as_is <- function(j) c(k$estimate[j], k$std_error[j])
  rho <- function(move, y) prob(i("logit_rho", term = paste0("state", move, ":year", y)))
  q <- list(
    "\u03c6 MCJ\u2192JDJ" = prob(i("logit_phi", "MCJ")), "\u03c6 JDJ\u2192BOJ" = prob(i("logit_phi", "JDJ")),
    "1/\u03b7 MCJ\u2192JDJ (days)" = days(i("log_eta", term = "stateMCJ -> JDJ:river")), "1/\u03b7 JDJ\u2192BOJ (days)" = days(i("log_eta", term = "stateJDJ -> BOJ:river")),
    "\u03c1 JDJ, 2015" = rho("MCJ -> JDJ", 2015), "\u03c1 JDJ, 2016" = rho("MCJ -> JDJ", 2016), "\u03c1 BOJ, 2015" = rho("JDJ -> BOJ", 2015), "\u03c1 BOJ, 2016" = rho("JDJ -> BOJ", 2016),
    "p_E (colony survey)" = prob(i("logit_p")), "\u03c9 (adult return)" = prob(i("logit_phi", "BOJ")),
    "share eaten (g_C), 2015" = prob(i("log_g", term = "year2015"), -log(0.3)), "share eaten (g_C), 2016" = prob(i("log_g", term = "year2016"), -log(0.3)),
    "\u03b2 season (per 10 days before 1 May)" = as_is(i("log_eta", term = "early")), "\u03b2 flow" = as_is(i("log_eta", term = "flow")),
    "\u03b2 spill, \u03c1 JDJ" = as_is(i("logit_rho", term = "stateMCJ -> JDJ:spill")), "\u03b2 spill, \u03c1 BOJ" = as_is(i("logit_rho", term = "stateJDJ -> BOJ:spill")))
  data.frame(quantity = names(q), group = rep(1:4, c(4, 6, 2, 4)), estimate = vapply(q, `[`, 0, 1), se = vapply(q, `[`, 0, 2), row.names = NULL)
}
T0 <- quantities(f0)

for (r in seq_len(n_recovery)) {
  file <- sprintf("%s/%s_%02d.rds", folder, best, r)
  if (file.exists(file) && isTRUE(all.equal(readRDS(file)$truth, f0$opt$par, tolerance = 1e-6))) { cat("Data set", r, "already done\n"); next }
  t0 <- Sys.time(); set.seed(1000 + r)
  a <- as_animals(simulate_fish(f0, truth, real))
  again <- function(start) suppressWarnings(fit_model(models[[best]], a, d$covariates, group = "year", step_length = d$step_length, outages = d$outages, start = start, base = FALSE, silent = TRUE))
  f <- tryCatch({ f <- again(truth); if (f$opt$convergence != 0 || f$max_abs_gradient > 0.1) f <- again(fit_parameters_of(f)); f }, error = function(e) e)
  if (inherits(f, "error")) { cat("Data set", r, "FAILED:", conditionMessage(f), "\n"); next }
  k <- check_fit(f)
  saveRDS(list(truth = f0$opt$par, result = cbind(data_set = r, quantities(f), converged = f$opt$convergence == 0 && isTRUE(f$sdr$pdHess))), file)
  cat(sprintf("Data set %d of %d: PD Hessian %s, condition number %s, convergence %d, max |gradient| %.2g, nll %.1f (%.1f min)\n", r, n_recovery, if (isTRUE(f$sdr$pdHess)) "YES" else "NO",
              format(signif(k$condition_number, 3)), f$opt$convergence, f$max_abs_gradient, f$nll, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

R <- do.call(rbind, lapply(seq_len(n_recovery), function(r) { x <- sprintf("%s/%s_%02d.rds", folder, best, r); if (file.exists(x)) readRDS(x)$result }))
cat(sprintf("\n%d data sets, %d converged with a PD Hessian\n", length(unique(R$data_set)), length(unique(R$data_set[R$converged])))); R <- R[R$converged, ]
R$truth <- T0$estimate[match(R$quantity, T0$quantity)]; R$z <- (R$estimate - R$truth) / R$se
S <- do.call(rbind, lapply(T0$quantity, function(q) { x <- R[R$quantity == q, ]
  data.frame(quantity = q, truth = x$truth[1], bias = mean(x$estimate) - x$truth[1], relative_bias = (mean(x$estimate) - x$truth[1]) / abs(x$truth[1]), sd_over_se = stats::sd(x$estimate) / mean(x$se), coverage = mean(abs(x$z) <= 1.96)) }))
print(S, digits = 3, row.names = FALSE)
if (n_recovery >= 25) utils::write.csv(S, file.path("tables", paste0(paper_names[["recovery"]], "_data.csv")), row.names = FALSE, fileEncoding = "UTF-8")
R$quantity <- factor(R$quantity, rev(T0$quantity))
g <- ggplot(R, aes(z, quantity)) + geom_vline(xintercept = c(-1.96, 1.96), linetype = 2, colour = "red") + geom_boxplot(outlier.shape = NA, colour = "black", fill = "grey85", orientation = "y") +
  geom_point(position = position_jitter(width = 0, height = 0.15, seed = 1), shape = 16, size = 0.7, colour = "grey55", alpha = 0.6) + geom_vline(xintercept = 0, colour = "red", linewidth = 0.9) +
  facet_grid(rows = vars(group), scales = "free_y", space = "free_y") + coord_cartesian(xlim = c(-1, 1) * min(5, max(2.5, abs(R$z)))) +
  labs(y = NULL, x = "(estimate \u2212 truth) / SE") + paper_theme()
if (any(abs(R$z) > 5)) { cat("Outside the figure (more than 5 SE from the truth, usually a probability estimated at 0 or 1):\n"); print(R[abs(R$z) > 5, c("data_set", "quantity", "estimate", "se")], row.names = FALSE) }
out <- if (n_recovery >= 25) paper_figure("recovery") else "results/quick_Figure_S14.png"
ggsave(out, g, width = 10, height = 8, dpi = 300); cat("Written:", out, "\n")
if (paper_git && n_recovery >= 25) git_push(c("tables", "figures"), "Wenatchee: recovery check, Figure S14")
