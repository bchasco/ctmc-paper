# wenatchee_models.R -- the case study in the paper, start to finish.
#   source("wenatchee_models.R")
# One model only:  paper_models <- "Y12h"  first (Y2, Y12, Y12h).
if (!exists("paper_models")) paper_models <- c("Y2", "Y12", "Y12h")
source("setup.R")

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

# CTMCyr: constant rates, detection by year
models$Y2 <- ctmc_model(
  states = states,
  eta = list(block(river, ~ 0 + state),
             block("BOJ -> ADULT", 0.3)),                            # known: nothing is detected between BOJ and the outcome
  phi = block(c("MCJ", "JDJ", "BOJ"), ~ 0 + state),
  g   = block("BOJ -> ESANDI", ~ 1 + offset(log(juvenile))),         # predation, one rate
  rho = block(river, ~ 0 + state:year),
  p   = list(block("ESANDI", ~ 1),
             block("ADULT",  1)),
  C   = "ESANDI -> ESANDI_C",
  pi  = "known"
)
# CTMCpred: + flow on the rate of leaving, spill on detection, predation by year and only in the colony season.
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
# CTMCpred + season: + slower departure from MCJ the earlier a fish is before 1 May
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
if (!exists("paper_fit")) paper_fit <- TRUE                          # FALSE: data and models only
if (paper_fit) {
  dir.create("results", showWarnings = FALSE); dir.create("tables", showWarnings = FALSE)
  fits <- list(); optimizer <- list()
  for (m in paper_models) {
    cat("\n==== ", m, "\n", sep = "")
    fits[[m]] <- fit_paper(models[[m]], silent = FALSE)              # outer mgc: the largest gradient
    saveRDS(fits[[m]], file.path("results", paste0("wenatchee_", m, ".rds")))
    f <- fits[[m]]; o <- f$opt; k <- check_fit(f)
    cat(sprintf("==> %s: PD Hessian %s, condition number %s, convergence %d (%s), max |gradient| %.2g, nll %.2f, AIC %.1f\n", m,
                if (isTRUE(f$sdr$pdHess)) "YES" else "NO", format(signif(k$condition_number, 3)), o$convergence, o$message, f$max_abs_gradient, f$nll, f$aic))
    optimizer[[m]] <- data.frame(model = m, parameter = names(o$par), estimate = o$par, gradient = as.numeric(f$obj$gr(o$par)), code = o$convergence,
                                 message = o$message, iterations = o$iterations, objective = o$objective)
    print(coef(f), digits = 3)
  }
  utils::write.csv(do.call(rbind, optimizer), "tables/wenatchee_optimizer.csv", row.names = FALSE)
  utils::write.csv(do.call(rbind, lapply(names(fits), function(m) cbind(model = m, coef(fits[[m]])))), "tables/wenatchee_estimates.csv", row.names = FALSE)
  if (length(fits) > 1) { cat("\n"); tab <- compare_models(fits); print(tab, digits = 7)
    utils::write.csv(tab, "tables/wenatchee_models.csv", row.names = FALSE) }
}
