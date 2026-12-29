# wenatchee_models.R -- the case study in the paper, start to finish.
#   source("wenatchee_models.R")
# One model only:  paper_models <- "Y12h"  first (Y2, Y12, Y12h).
# To redo the tables and figures without fitting again (uses the fits saved in results/):  refit <- FALSE  first.
# At the end it pushes its tables and figure; to run without git:  paper_git <- FALSE  first.
if (!exists("paper_models")) paper_models <- c("Y2", "Y12", "Y12h")
if (!exists("paper_fit")) paper_fit <- TRUE                          # FALSE: data and models only
if (!exists("paper_git")) paper_git <- TRUE
if (!exists("refit")) refit <- TRUE
source("git_run.R")
if (paper_fit && paper_git && git_pull("wenatchee_models.R")) invokeRestart("abort")
source("setup.R")
source("paper_names.R")               # the outputs are named as in the paper: Table_7, Figure_7, ...

# ---- 1. Data ----------------------------------------------------------------------
source("wenatchee_data.R")
d <- wenatchee_data()
cat(d$fish, "wild fish first detected at McNary\n"); print(fish_by_year(d))

# ---- 2. States and moves ------------------------------------------------------------
states <- c(MCJ      = "observation",      # passed McNary, in the reach to John Day
            JDJ      = "observation",      # passed John Day, in the reach to Bonneville
            BOJ      = "observation",      # passed Bonneville
            ESANDI   = "observation",      # eaten: the tag is on the East Sand Island colony
            ESANDI_C = "recovery",         # tag found by a colony survey
            ADULT    = "observation",      # returned as an adult
            DEAD     = "observation")
river <- c("MCJ -> JDJ", "JDJ -> BOJ")

# ---- 3. Models ------------------------------------------------------------------------
# eta  rate of leaving a place (per day)        phi  chance of being alive when it leaves
# g    rate of being eaten below BOJ            rho  detection at a dam     p  detection by a survey
# phi of BOJ is the chance that a smolt leaving BOJ, not eaten, returns as an adult (omega in the paper).
models <- list()

# CTMC + yr: constant rates, detection by year. Predation only in the colony season (15 March to 1 August), as in every model.
models$Y2 <- ctmc_model(
  states = states,
  eta = list(block(river, ~ 0 + state),
             block("BOJ -> ADULT", 0.3)),                            # known: nothing is detected between BOJ and the outcome
  phi = block(c("MCJ", "JDJ", "BOJ"), ~ 0 + state),
  g   = block("BOJ -> ESANDI", ~ 1 + offset(log(colony_season))),    # predation, one rate
  rho = block(river, ~ 0 + state:year),
  p   = list(block("ESANDI", ~ 1),
             block("ADULT",  1)),
  C   = "ESANDI -> ESANDI_C",
  pi  = "known"
)
# CTMC + yr + flow + predation: + flow on the rate of leaving, spill on detection, predation by year.
# Flow is assumed to act on the known rate below BOJ too: 0.3 exp(b flow), with the same b.
models$Y12 <- ctmc_model(
  states = states,
  eta = block(c(river, "BOJ -> ADULT"), ~ 0 + state:river + flow + offset(log(rate))),
  phi = block(c("MCJ", "JDJ", "BOJ"), ~ 0 + state),
  g   = block("BOJ -> ESANDI", ~ 0 + year + offset(log(colony_season))),
  rho = block(river, ~ 0 + state:year + state:spill),
  p   = list(block("ESANDI", ~ 1),
             block("ADULT",  1)),
  C   = "ESANDI -> ESANDI_C",
  pi  = "known"
)
# CTMC + yr + flow + predation + seasonal: + slower departure from MCJ the earlier a fish is before 1 May
models$Y12h <- ctmc_model(
  states = states,
  eta = block(c(river, "BOJ -> ADULT"), ~ 0 + state:river + flow + early + offset(log(rate))),
  phi = block(c("MCJ", "JDJ", "BOJ"), ~ 0 + state),
  g   = block("BOJ -> ESANDI", ~ 0 + year + offset(log(colony_season))),
  rho = block(river, ~ 0 + state:year + state:spill),
  p   = list(block("ESANDI", ~ 1),
             block("ADULT",  1)),
  C   = "ESANDI -> ESANDI_C",
  pi  = "known"
)

# ---- 4. Fit ------------------------------------------------------------------------------
fit_paper <- function(model, ...) fit_model(model, d$animals, d$covariates, group = "year", step_length = d$step_length, outages = d$outages, ...)
chat <- 7.118256       # overdispersion, from data sets simulated from Y12h (old run_paper_case.R; to be redone here)
if (paper_fit) {
  for (f in c("results", "tables", "figures")) dir.create(f, showWarnings = FALSE)
  same_data <- function(f, model) { h <- suppressWarnings(fit_paper(model, run = FALSE))$history_data
    k <- c("group", "n_i", "t_ij", "y_ij"); isTRUE(all.equal(as.list(f$history_data[k]), as.list(h[k]))) }
  fits <- list(); optimizer <- list()
  for (m in paper_models) {
    cat("\n==== ", m, ": ", model_names[[m]], "\n", sep = "")
    file <- file.path("results", paste0("wenatchee_", m, ".rds"))
    saved <- if (!refit && file.exists(file)) readRDS(file)
    text <- function(x) utils::capture.output(print(x))
    if (!is.null(saved) && identical(text(saved$model), text(models[[m]])) && same_data(saved, models[[m]])) {
      cat("saved fit used; nll ", sprintf("%.2f", saved$nll), "\n", sep = ""); fits[[m]] <- saved; next }
    f <- fit_paper(models[[m]], silent = FALSE)                      # outer mgc: the largest gradient
    fits[[m]] <- f; saveRDS(f, file)
    o <- f$opt; k <- check_fit(f)
    cat(sprintf("==> %s: PD Hessian %s, condition number %s, convergence %d (%s), max |gradient| %.2g, nll %.2f, AIC %.1f\n", m,
                if (isTRUE(f$sdr$pdHess)) "YES" else "NO", format(signif(k$condition_number, 3)), o$convergence, o$message, f$max_abs_gradient, f$nll, f$aic))
    optimizer[[m]] <- data.frame(model = m, parameter = names(o$par), estimate = o$par, gradient = as.numeric(f$obj$gr(o$par)), code = o$convergence,
                                 message = o$message, iterations = o$iterations, objective = o$objective)
    print(coef(f), digits = 3)
  }
  # not in the paper, for checking
  if (length(optimizer)) utils::write.csv(do.call(rbind, optimizer), "tables/check_optimizer.csv", row.names = FALSE)
  utils::write.csv(do.call(rbind, lapply(names(fits), function(m) cbind(model = model_names[[m]], coef(fits[[m]])))), "tables/check_estimates.csv", row.names = FALSE)

  # ---- 5. CJS + yr, and the model table (Table 7) ---------------------------------------------
  source("cjs.R"); cat("\n==== CJS + yr\n")
  cjs <- fit_cjs(d)
  # Belsley number: square root of the largest over the smallest eigenvalue of the Hessian scaled to unit diagonal
  belsley <- function(f) { e <- eigen(stats::cov2cor(solve(f$sdr$cov.fixed)), symmetric = TRUE, only.values = TRUE)$values; sqrt(max(e) / min(e)) }
  tab <- data.frame(Model = unname(model_names[names(fits)]), K = vapply(fits, `[[`, 0, "n_par"), nll = vapply(fits, `[[`, 0, "nll"))
  tab$AIC  <- 2 * tab$nll + 2 * tab$K;        tab$dAIC  <- tab$AIC - min(tab$AIC)
  tab$chat <- chat
  tab$QAIC <- 2 * tab$nll / chat + 2 * tab$K; tab$dQAIC <- tab$QAIC - min(tab$QAIC)
  tab$Belsley <- vapply(fits, belsley, 0)
  cjs_row <- tab[1, ]; cjs_row[] <- NA                               # its likelihood has no dates: no AIC or QAIC against the CTMCs
  cjs_row$Model <- model_names[["CJS"]]; cjs_row$K <- length(cjs$opt$par); cjs_row$nll <- cjs$opt$objective
  tab <- rbind(cjs_row, tab)
  cat("\n==== ", paper_names[["models"]], "\n", sep = ""); print(tab, digits = 6, row.names = FALSE)
  if (length(fits) == length(models)) utils::write.csv(tab, paper_table("models"), row.names = FALSE)

  # ---- 6. CJS + yr against CTMC + yr: same fish, same estimates? (Figure 7) ----------------------
  if (!is.null(fits$Y2)) {
    both <- compare_cjs(cjs, fits$Y2)
    cat("\n==== ", paper_names[["cjs"]], "\n", sep = ""); print(both, digits = 4, row.names = FALSE)
    cat(sprintf("Largest difference: %.4f\n", max(abs(both$difference))))
    utils::write.csv(both, file.path("tables", paste0(paper_names[["cjs"]], "_data.csv")), row.names = FALSE)
    if (requireNamespace("ggplot2", quietly = TRUE)) ggplot2::ggsave(paper_figure("cjs"), plot_cjs(both, chat), width = 5, height = 5.3, dpi = 300)
  }
  if (paper_git) git_push(c("tables", "figures"), "Wenatchee: tables and figures")
}
