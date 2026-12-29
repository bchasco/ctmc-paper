# cjs.R -- the ordinary Cormack-Jolly-Seber model for the McNary fish, as a benchmark for the CTMC.
# Occasions: McNary (release), John Day (JDJ), Bonneville (BOJ), and "later" (found on the colony or
# seen as an adult). Dates are not used. CJS + yr: detection at each dam by year; survival and the last
# occasion (survival x detection, which a CJS cannot separate) shared by the years.

fit_cjs <- function(d) {
  a <- d$animals[d$animals$n > 0, ]
  fish <- a[a$type == "release", c("id", "year")]
  seen <- function(states) as.integer(fish$id %in% a$id[a$state %in% states])
  h <- data.frame(year = fish$year, JDJ = seen("JDJ"), BOJ = seen("BOJ"), later = seen(c("ESANDI", "ADULT")), n = 1)
  h <- stats::aggregate(n ~ year + JDJ + BOJ + later, h, sum)          # number of fish with each history
  years <- sort(unique(h$year)); y <- match(h$year, years)

  prob <- function(x) 1 / (1 + exp(-x))
  nll <- function(par) {
    phi <- prob(par$logit_phi); p_JDJ <- prob(par$logit_p_JDJ)[y]; p_BOJ <- prob(par$logit_p_BOJ)[y]
    last <- prob(par$logit_last)
    after_BOJ <- h$later * last + (1 - h$later) * (1 - last)           # alive at BOJ: seen later, or not
    # alive at JDJ: reach BOJ (seen or not) and go on, or, if never seen again, die on the way
    after_JDJ <- phi[2] * (h$BOJ * p_BOJ + (1 - h$BOJ) * (1 - p_BOJ)) * after_BOJ + (h$BOJ + h$later == 0) * (1 - phi[2])
    pr <- phi[1] * (h$JDJ * p_JDJ + (1 - h$JDJ) * (1 - p_JDJ)) * after_JDJ + (h$JDJ + h$BOJ + h$later == 0) * (1 - phi[1])
    -sum(h$n * log(pr))
  }
  obj <- RTMB::MakeADFun(nll, list(logit_phi = c(1.5, 1.5), logit_p_JDJ = rep(-2, length(years)), logit_p_BOJ = rep(-2, length(years)),
                                   logit_last = -3), silent = TRUE)
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = list(eval.max = 1000, iter.max = 1000))
  sdr <- RTMB::sdreport(obj); se <- sqrt(diag(sdr$cov.fixed)); est <- stats::plogis(opt$par)
  cat(sprintf("==> CJS + yr: PD Hessian %s, convergence %d (%s), iterations %d, max |gradient| %.2g, nll %.2f (not comparable with the CTMC: no dates)\n",
              if (isTRUE(sdr$pdHess)) "YES" else "NO", opt$convergence, opt$message, opt$iterations, max(abs(obj$gr(opt$par))), opt$objective))
  list(histories = h, opt = opt, sdr = sdr,
       estimates = data.frame(quantity = c("survival MCJ -> JDJ", "survival JDJ -> BOJ", paste("detection JDJ", years), paste("detection BOJ", years), "later"),
                              estimate = unname(est), se = unname(est * (1 - est) * se)))
}

# The same quantities from a CTMC + yr fit
ctmc_as_cjs <- function(fit, years = 2015:2016) {
  k <- coef(fit)
  pick <- c(which(k$parameter == "logit_phi" & k$applies_to == "MCJ"), which(k$parameter == "logit_phi" & k$applies_to == "JDJ"),
            match(paste0("stateMCJ -> JDJ:year", years), k$term), match(paste0("stateJDJ -> BOJ:year", years), k$term))
  est <- stats::plogis(k$estimate[pick])
  data.frame(quantity = c("survival MCJ -> JDJ", "survival JDJ -> BOJ", paste("detection JDJ", years), paste("detection BOJ", years)),
             estimate = est, se = est * (1 - est) * k$std_error[pick])
}
compare_cjs <- function(cjs, fit) {
  m <- merge(cjs$estimates, ctmc_as_cjs(fit), by = "quantity", suffixes = c("_CJS", "_CTMC"), sort = FALSE)
  m$difference <- m$estimate_CTMC - m$estimate_CJS; m
}
# 95% intervals: SE x sqrt(c-hat) on the logit scale, then back to a probability (as in Figure 3)
plot_cjs <- function(m, chat = 1) {
  m$type <- ifelse(grepl("^survival", m$quantity), "Survival per reach (\u03c6)", "Detection at JDJ and BOJ (\u03c1)")
  limit <- function(p, se, side) stats::plogis(stats::qlogis(p) + side * 1.96 * sqrt(chat) * se / (p * (1 - p)))
  for (k in c("CJS", "CTMC")) { p <- m[[paste0("estimate_", k)]]; se <- m[[paste0("se_", k)]]
    m[[paste0("lower_", k)]] <- limit(p, se, -1); m[[paste0("upper_", k)]] <- limit(p, se, 1) }
  about <- sprintf("(95%% CI, SE \u00d7 \u221a%.2f)", chat)
  ggplot2::ggplot(m, ggplot2::aes(estimate_CJS, estimate_CTMC, shape = type)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = lower_CJS, xend = upper_CJS, yend = estimate_CTMC), colour = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(y = lower_CTMC, yend = upper_CTMC, xend = estimate_CJS), colour = "grey40") +
    ggplot2::geom_point(size = 2.4, colour = "#1f78b4") + ggplot2::scale_shape_manual(values = c(16, 17), name = NULL) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + ggplot2::labs(x = paste("CJS + yr estimate", about), y = paste("CTMC + yr estimate", about)) +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom")
}
