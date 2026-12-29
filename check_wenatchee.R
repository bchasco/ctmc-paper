# check_wenatchee.R -- do the scripts here give the same results as the old, hand-written code?
#   source("get_real_data.R")       once: copies the data and the old stored fits
#   source("check_wenatchee.R")
# For each model: the likelihood at the OLD estimates (same model and data if equal), then a new fit
# from its own starting values against the old one. Writes tables/check_wenatchee*.csv (no fish data)
# and pushes them, unless paper_git <- FALSE is set first.
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("check_wenatchee.R")) invokeRestart("abort")
if (exists("paper_models")) rm(paper_models)
paper_fit <- FALSE; source("wenatchee_models.R"); rm(paper_fit)
# The old CTMC + yr let the birds eat smolts on every daily step, not only in the colony season. The paper's
# version now has the season limit, so the old statement is rebuilt here for a like-for-like check.
d$covariates$juvenile <- as.numeric(d$covariates$date <= d$n_days)
models$Y2 <- ctmc_model(
  states = states,
  eta = list(block(river, ~ 0 + state), block("BOJ -> ADULT", 0.3)),
  phi = block(c("MCJ", "JDJ", "BOJ"), ~ 0 + state),
  g   = block("BOJ -> ESANDI", ~ 1 + offset(log(juvenile))),
  rho = block(river, ~ 0 + state:year),
  p   = list(block("ESANDI", ~ 1), block("ADULT", 1)),
  C   = "ESANDI -> ESANDI_C", pi = "known")

# the old estimates, in the order of the new coefficients
old_as_new <- function(old, compiled) {
  P <- lapply(old$parameters, as.numeric); k <- compiled$coefficients; yr <- 2015:2016
  one <- function(name, term) {
    reach <- if (grepl("MCJ -> JDJ", term, fixed = TRUE)) 1 else 2; y <- match(sub("^.*year([0-9]{4}).*$", "\\1", term), yr)
    switch(name,
      log_eta   = if (term == "flow") P$f_flow else if (term == "early") P$b_g_hs[1] else P$log_g[reach],
      log_g     = if (is.na(y)) P$log_qL else P$log_qL_y[y],
      logit_rho = if (grepl("spill", term)) P$b_spill[reach] else P$arho_y[(reach - 1) * length(yr) + y],
      logit_p   = P$logit_pE[1])
  }
  v <- lapply(stats::setNames(names(compiled$start), names(compiled$start)), function(nm)
    if (nm == "logit_phi") c(P$logit_phi[1:2], P$logit_pi[1]) else vapply(k$term[k$name == nm], function(t) one(nm, t), 0, USE.NAMES = FALSE))
  if (any(lengths(v) != lengths(compiled$start))) stop("The old and new models do not have the same coefficients.")
  v
}

dir.create("tables", showWarnings = FALSE); tab <- est <- list()
for (m in names(models)) {
  f_old <- file.path("old_results", paste0(m, ".rds"))
  if (!file.exists(f_old)) { cat("\n", m, ": no ", f_old, ", skipped. Run source(\"get_real_data.R\").\n", sep = ""); next }
  old <- readRDS(f_old); cat("\n==== ", m, " (old fit: ", old$name, ")\n", sep = "")
  piece  <- suppressWarnings(fit_paper(models[[m]], run = FALSE))
  at_old <- old_as_new(old, piece$compiled)
  o <- make_ctmc_objective(piece$study, piece$history_data, piece$compiled$build_rates, at_old)
  nll_at_old <- o$fn(o$par)
  f <- fit_paper(models[[m]], silent = FALSE)
  k <- coef(f); e <- data.frame(model = m, k[intersect(names(k), c("parameter", "applies_to", "states", "state", "term"))], old = o$par, new = f$opt$par, se = sqrt(diag(f$sdr$cov.fixed)))
  e$difference_in_se <- (e$new - e$old) / e$se
  tab[[m]] <- data.frame(model = m, fish = d$fish, K = f$n_par, nll_old = old$nll, nll_new_at_old_estimates = nll_at_old, nll_new = f$nll,
                         max_gradient = f$max_abs_gradient, code = f$opt$convergence, pd_hessian = isTRUE(f$sdr$pdHess), largest_difference_in_se = max(abs(e$difference_in_se)))
  est[[m]] <- e
  cat("\n"); print(e[-1], digits = 3, row.names = FALSE)
}
if (length(tab)) {
  tab <- do.call(rbind, tab); est <- do.call(rbind, est)
  tab$same_model <- abs(tab$nll_new_at_old_estimates - tab$nll_old) < 1e-3; tab$same_fit <- abs(tab$nll_new - tab$nll_old) < 0.01
  tab$AIC <- 2 * tab$nll_new + 2 * tab$K; tab$dAIC <- tab$AIC - min(tab$AIC)
  if (file.exists("old_results/table_models.csv")) {                  # the c-hat used in the paper's table (from the most general model)
    z <- utils::read.csv("old_results/table_models.csv")[1, ]; tab$chat <- 2 * z$nll / (z$QAIC_daily - 2 * z$K)
    tab$QAIC <- 2 * tab$nll_new / tab$chat + 2 * tab$K; tab$dQAIC <- tab$QAIC - min(tab$QAIC) }
  cat("\n==== Summary\n"); print(tab[c("model", "fish", "K", "nll_old", "nll_new_at_old_estimates", "nll_new", "pd_hessian")], digits = 10, row.names = FALSE)
  print(tab[intersect(c("model", "same_model", "same_fit", "largest_difference_in_se", "dAIC", "chat", "dQAIC"), names(tab))], digits = 4, row.names = FALSE)
  out <- c("tables/check_wenatchee.csv", "tables/check_wenatchee_estimates.csv")
  utils::write.csv(tab, out[1], row.names = FALSE); utils::write.csv(est, out[2], row.names = FALSE)
  if (paper_git) git_push(out, "Wenatchee: new scripts against the old fits")
}
