# wenatchee_figures.R -- the case-study figures of the paper: Figures 2 to 6 and S15.
#   source("wenatchee_models.R")      first: fits the models, Table 7 and Figure 7
#   source("wenatchee_figures.R")
# Figures 4 to 6 compare the real fish with 200 data sets simulated from each fitted model (simulate.R). The
# simulations are kept in results/, so making the figures again is quick. A quick look:  n_sims <- 10  first.
# Figure 1 is map.R; Figure S14 is wenatchee_recovery.R.
if (!exists("n_sims")) n_sims <- 200
if (!exists("scale_draws")) scale_draws <- TRUE       # SEs of the parameter draws x sqrt(c-hat), as in the methods; FALSE: not
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("wenatchee_figures.R")) invokeRestart("abort")
local({ paper_fit <<- FALSE; on.exit(rm(paper_fit, envir = globalenv())); source("wenatchee_models.R") })   # data and models
source("cjs.R"); source("simulate.R"); library(ggplot2)
if (n_sims != 200) paper_figure <- function(x) file.path("results", paste0("quick_", paper_names[[x]], ".png"))   # not the paper's figures

fits <- lapply(stats::setNames(names(models), names(models)), function(m) { f <- file.path("results", paste0("wenatchee_", m, ".rds"))
  if (!file.exists(f)) stop("No saved fit of ", m, ". Run source(\"wenatchee_models.R\") first."); readRDS(f) })
best <- "Y12h"; years <- 2015:2016
date_of <- function(day) as.Date("2015-02-28") + day                       # both years on one calendar
save_figure <- function(name, g, width, height) { ggsave(paper_figure(name), g, width = width, height = height, dpi = 300); cat("Written:", paper_figure(name), "\n") }

# ==== Overdispersion (c-hat): data sets simulated at the estimates of the most general model ==================================
real <- real_fish(d); real_sum <- summarise_fish(real)
cat("\n==== c-hat:", n_sims, "data sets at the estimates of", model_names[[best]], "\n")
at_best <- simulate_many(fits[[best]], real, n_sims, draw = FALSE, file = sprintf("results/sims_%s_estimates_%d.rds", best, n_sims))
over <- check_streams(real_sum, at_best); chat_new <- max(over$chat[1:2])   # the larger of the two dams
print(over, digits = 3, row.names = FALSE)
cat(sprintf("c-hat from these simulations %.3f; used in Table 7 and the figures %.3f\n", chat_new, chat))
if (n_sims == 200 && abs(chat_new / chat - 1) > 0.05) warning("c-hat has changed by more than 5%: set chat <- ", signif(chat_new, 7), " in wenatchee_models.R and run both scripts again.", immediate. = TRUE)

# ==== Figure 3: estimates ======================================================================================================
# Every quantity is one coefficient on the logit scale. Intervals: +/- 1.96 SE x sqrt(c-hat), then back to a probability.
cjs <- fit_cjs(d)
estimates_of <- function(f, m) {
  k <- coef(f); at <- function(par, to, term = NULL) { i <- k$parameter == par & k$applies_to == to; if (!is.null(term)) i <- k$parameter == par & k$term %in% term; k[i, c("estimate", "std_error")] }
  row <- function(panel, x, z, shift = 0) data.frame(panel = panel, model = model_names[[m]], x = x, z = z$estimate + shift, se = z$std_error)
  g <- k[k$parameter == "log_g", c("estimate", "std_error")]; if (nrow(g) == 1) g <- g[c(1, 1), ]     # one predation rate: the same in both years
  rbind(row("Survival, MCJ to JDJ", "", at("logit_phi", "MCJ")), row("Survival, JDJ to BOJ", "", at("logit_phi", "JDJ")),
        row("Detection at JDJ", years, at("logit_rho", "", paste0("stateMCJ -> JDJ:year", years))), row("Detection at BOJ", years, at("logit_rho", "", paste0("stateJDJ -> BOJ:year", years))),
        row("Share eaten below BOJ", years, g, -log(0.3)),                  # g / (g + 0.3), so logit = log g - log 0.3
        row("Colony survey detection", "", at("logit_p", "ESANDI")), row("Adult return", "", at("logit_phi", "BOJ")))
}
e <- cjs$estimates[1:6, ]
FE <- rbind(data.frame(panel = c("Survival, MCJ to JDJ", "Survival, JDJ to BOJ", rep(c("Detection at JDJ", "Detection at BOJ"), each = 2)), model = model_names[["CJS"]],
                       x = c("", "", years, years), z = stats::qlogis(e$estimate), se = e$se / (e$estimate * (1 - e$estimate))),
            do.call(rbind, lapply(names(fits), function(m) estimates_of(fits[[m]], m))))
FE$estimate <- stats::plogis(FE$z); FE$lower <- stats::plogis(FE$z - 1.96 * sqrt(chat) * FE$se); FE$upper <- stats::plogis(FE$z + 1.96 * sqrt(chat) * FE$se)
FE$panel <- factor(FE$panel, unique(FE$panel)); FE$model <- factor(FE$model, model_names)
utils::write.csv(FE[c("panel", "x", "model", "estimate", "lower", "upper")], file.path("tables", paste0(paper_names[["estimates"]], "_data.csv")), row.names = FALSE)
lab <- data.frame(panel = factor(levels(FE$panel), levels(FE$panel))); lab$label <- sprintf("(%s) %s", letters[seq_len(nrow(lab))], lab$panel)
side <- position_dodge(width = 0.6)
save_figure("estimates", ggplot(FE, aes(x, estimate, colour = model)) + geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.25, linewidth = 0.8, position = side) +
  geom_point(size = 2.6, position = side) + panel_label(lab) + facet_wrap(~ panel, scales = "free", ncol = 2) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  scale_colour_manual(values = model_colours, name = NULL) + guides(colour = guide_legend(ncol = 1)) + labs(x = NULL, y = sprintf("Estimate (95%% CI, SE \u00d7 \u221a%.2f)", chat)) +
  paper_theme() + legend_inside(0.77, 0.12), 10, 12.8)

# ==== Figure 2: responses to flow, date and spill ==================================================================================
# A response is a weighted sum of coefficients; its SE comes from their covariance matrix.
curve_of <- function(f, weights) {                                          # weights: one row per point, one column per coefficient
  list(z = drop(weights %*% f$opt$par), se = sqrt(chat * rowSums((weights %*% f$sdr$cov.fixed) * weights)))
}
z <- seq(-2, 2, by = 0.1); S <- attr(d$covariates, "scale")
responses <- do.call(rbind, lapply(c("Y12", "Y12h"), function(m) {
  f <- fits[[m]]; k <- coef(f); W <- function(n) matrix(0, n, nrow(k)); col <- function(term, par) which(k$term == term & k$parameter == par)
  put <- function(panel, x, w, back) { r <- curve_of(f, w); data.frame(panel = panel, model = model_names[[m]], x = x, estimate = back(r$z), lower = back(r$z - 1.96 * r$se), upper = back(r$z + 1.96 * r$se)) }
  days <- function(v) exp(-v)                                               # mean time in the reach = 1 / eta
  time <- function(move, dam, panel) { w <- W(length(z)); w[, col(paste0("state", move, ":river"), "log_eta")] <- 1; w[, col("flow", "log_eta")] <- z
    s <- S[[paste0("flow_", dam)]]; put(panel, exp(s[["mean"]] + s[["sd"]] * z), w, days) }
  seen <- function(move, dam, panel) { w <- W(length(z)); w[, match(paste0("state", move, ":year", years), k$term)] <- 0.5; w[, col(paste0("state", move, ":spill"), "logit_rho")] <- z
    s <- S[[paste0("spill_", dam)]]; put(panel, s[["mean"]] + s[["sd"]] * z, w, stats::plogis) }
  out <- rbind(time("MCJ -> JDJ", "JDA", "a"), time("JDJ -> BOJ", "BON", "b"), seen("MCJ -> JDJ", "JDA", "d"), seen("JDJ -> BOJ", "BON", "e"))
  if (length(col("early", "log_eta"))) {
    q <- stats::quantile(real$released, c(0.005, 0.995)); day <- seq(ceiling(q[1]), floor(q[2])); day <- day[date_of(day) < as.Date("2015-07-01")]
    w <- W(length(day)); w[, col("stateMCJ -> JDJ:river", "log_eta")] <- 1
    w[, col("early", "log_eta")] <- pmin(day - 62, 0) / 10                    # step 62 is 1 May
    out <- rbind(out, put("c", as.numeric(date_of(day)), w, days)) }
  out }))
titles <- c(a = "MCJ to JDJ: days vs John Day flow (kcfs)", b = "JDJ to BOJ: days vs Bonneville flow (kcfs)", c = "MCJ to JDJ: days vs date at McNary (mean flow)",
            d = "JDJ detection vs John Day spill (%)", e = "BOJ detection vs Bonneville spill (%)")
responses$model <- factor(responses$model, model_names)
lab <- data.frame(panel = names(titles), label = sprintf("(%s) %s", names(titles), titles)); first <- as.numeric(as.Date(c("2015-04-01", "2015-04-15", "2015-05-01", "2015-05-15", "2015-06-01", "2015-06-15")))
save_figure("responses", ggplot(responses, aes(x, estimate, colour = model, fill = model)) + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.8) +
  panel_label(lab, size = 4.3) + facet_wrap(~ panel, scales = "free", nrow = 3, dir = "v") + scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) +
  scale_x_continuous(breaks = function(l) if (l[1] > 10000) first[first >= l[1] & first <= l[2]] else scales::extended_breaks()(l),
                     labels = function(b) if (all(b > 10000, na.rm = TRUE)) format(as.Date(b, origin = "1970-01-01"), "%b %d") else format(b)) +
  scale_colour_manual(values = model_colours, name = NULL) + scale_fill_manual(values = model_colours, name = NULL) + guides(colour = guide_legend(ncol = 1)) +
  labs(x = NULL, y = sprintf("Predicted value (95%% CI, SE \u00d7 \u221a%.2f)", chat)) + paper_theme() + legend_inside(0.75, 0.17), 11, 10.5)

# ==== Simulated data sets for the predictive checks: a new parameter draw for each (SEs x sqrt(c-hat)) ===============================================
sims <- lapply(stats::setNames(names(fits), names(fits)), function(m) { cat("\n==== Simulating", n_sims, "data sets from", model_names[[m]], "\n")
  simulate_many(fits[[m]], real, n_sims, draw = TRUE, chat = if (scale_draws) chat else 1, file = sprintf("results/sims_%s_%d.rds", m, n_sims)) })
pvalues <- do.call(rbind, lapply(names(sims), function(m) cbind(model = model_names[[m]], check_streams(real_sum, sims[[m]])[c("data", "p")])))
cat("\nPredictive p-values (share of simulated data sets that fit as badly as the real one, or worse):\n"); print(stats::reshape(pvalues, idvar = "data", timevar = "model", direction = "wide"), digits = 3, row.names = FALSE)
if (n_sims == 200) { utils::write.csv(over, "tables/check_overdispersion.csv", row.names = FALSE); utils::write.csv(pvalues, "tables/check_predictive_p.csv", row.names = FALSE) }
band <- function(S) data.frame(mean = rowMeans(S), lower = apply(S, 1, stats::quantile, 0.025), upper = apply(S, 1, stats::quantile, 0.975))
X <- sims[[best]]$sims; blue <- model_colours[model_names[[best]]]; from_model <- model_names[[best]]

# ==== Figure 4: daily mean travel time ==============================================================================================
reaches <- names(longest); O <- real_sum$travel
Q <- do.call(rbind, lapply(X, `[[`, "travel"))
Q <- do.call(rbind, lapply(split(Q, paste(Q$reach, Q$year, Q$day)), function(q) data.frame(q[1, c("reach", "year", "day")], sim = sum(q$days) / sum(q$n),
                                                                                  lower = stats::quantile(q$mean, 0.025), upper = stats::quantile(q$mean, 0.975))))
inside <- merge(O, Q); inside <- inside$mean >= inside$lower & inside$mean <= inside$upper
cat(sprintf("\nDaily mean travel times inside the 95%% range of %s: %d of %d\n", from_model, sum(inside), length(inside)))
flow <- d$covariates[d$covariates$state %in% c("MCJ -> JDJ", "JDJ -> BOJ") & d$covariates$date <= d$n_days, ]
flow <- data.frame(reach = sub("->", "to", flow$state), year = flow$year, day = flow$date, flow = flow$flow)
flow <- flow[flow$day >= min(O$day, Q$day) & flow$day <= max(O$day, Q$day), ]
flow <- do.call(rbind, lapply(split(flow, paste(flow$year, flow$reach)), function(q) { r <- range(O$mean[O$year == q$year[1]], Q$lower[Q$year == q$year[1]], Q$upper[Q$year == q$year[1]])
  q$y <- r[1] + (q$flow - min(q$flow)) / diff(range(q$flow)) * diff(r); q$text <- sprintf("flow %.1f to %.1f SD", min(q$flow), max(q$flow)); q }))
fr <- function(x) factor(x, reaches); O$reach <- fr(O$reach); Q$reach <- fr(Q$reach); flow$reach <- fr(flow$reach)
lab <- expand.grid(reach = fr(reaches), year = years); lab$label <- sprintf("(%s) %s, %d", letters[1:4], lab$reach, lab$year)
start <- date_of(min(O$day, Q$day)); ftext <- unique(flow[c("reach", "year", "text")])
save_figure("travel", ggplot() + geom_line(data = flow, aes(date_of(day), y), colour = "grey55", linetype = "dashed", linewidth = 0.4) +
  geom_ribbon(data = Q, aes(date_of(day), ymin = lower, ymax = upper, fill = from_model), alpha = 0.3) + geom_line(data = Q, aes(date_of(day), sim, colour = from_model), linewidth = 0.7) +
  geom_point(data = O, aes(date_of(day), mean, size = n), colour = "red", alpha = 0.5, shape = 16, stroke = 0) + panel_label(lab, start, 14 / .pt) +
  geom_text(data = ftext, aes(label = text), x = date_of(max(O$day, Q$day)), y = Inf, hjust = 1, vjust = 2.9, size = 14 / .pt, colour = "grey35") +
  facet_grid(year ~ reach, scales = "free_y") + scale_size(range = c(1.5, 6), name = "Fish") + scale_y_continuous(expand = expansion(mult = c(0.04, 0.2))) +
  scale_x_date(date_labels = "%b %d", date_breaks = "1 month") + scale_colour_manual(values = model_colours, name = NULL) + scale_fill_manual(values = model_colours, name = NULL) +
  labs(x = "Date of entry into the reach: detection at McNary Dam (MCJ to JDJ) or John Day Dam (JDJ to BOJ)", y = "Mean travel time (days)") + paper_theme(), 10.2, 10.2)

# ==== Figure 5: daily detections =====================================================================================================
D5 <- cbind(real_sum$daily, band(sapply(X, function(s) s$daily$n))); D5$dam <- factor(D5$dam, c("JDJ", "BOJ"))
seen <- range(D5$day[D5$n > 0]); D5 <- D5[D5$day >= seen[1] - 7 & D5$day <= seen[2] + 7, ]
lab <- expand.grid(dam = factor(c("JDJ", "BOJ"), c("JDJ", "BOJ")), year = years); lab$label <- sprintf("(%s) %s, %d", letters[1:4], c("John Day (JDJ)", "Bonneville (BOJ)"), lab$year)
save_figure("daily", ggplot(D5, aes(date_of(day))) + geom_ribbon(aes(ymin = lower, ymax = upper, fill = from_model), alpha = 0.3) + geom_line(aes(y = mean, colour = from_model), linewidth = 0.6) +
  geom_point(aes(y = n), size = 0.9, colour = "grey10") + panel_label(lab, date_of(seen[1] - 7), 14 / .pt) + facet_grid(year ~ dam, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.15))) + scale_x_date(date_labels = "%b %d", date_breaks = "1 month") +
  scale_colour_manual(values = model_colours, name = NULL) + scale_fill_manual(values = model_colours, name = NULL) + labs(x = NULL, y = "Detections per day") + paper_theme(), 11, 9)

# ==== Figure 6: colony tags (surveys 0 to 2) and adults ================================================================================
C6 <- cbind(real_sum$colony, band(sapply(X, function(s) s$colony$n))); C6 <- C6[C6$survey <= 2, ]; C6$what <- paste("Colony tags found, survey", C6$survey); C6$survey <- NULL
C6 <- rbind(C6, cbind(real_sum$adults, band(sapply(X, function(s) s$adults$n)), what = "Adults")); C6$what <- factor(C6$what, unique(C6$what))
lab <- data.frame(what = factor(levels(C6$what), levels(C6$what))); lab$label <- sprintf("(%s) %s", letters[seq_len(nrow(lab))], lab$what)
save_figure("colony", ggplot(C6, aes(factor(year))) + geom_errorbar(aes(ymin = lower, ymax = upper, colour = from_model), width = 0.25) + geom_point(aes(y = mean, colour = from_model), size = 1.6) +
  geom_point(aes(y = n), shape = 4, stroke = 1.3, size = 2.6) + panel_label(lab, size = 14 / .pt) + facet_wrap(~ what, scales = "free_y", ncol = 2) + expand_limits(y = 0) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) + scale_colour_manual(values = model_colours, name = NULL) + labs(x = "Migration year", y = "Fish") + paper_theme(), 9, 8)

# ==== Figure S15: travel time by period of entry ==========================================================================================
# Expected numbers come from the model itself (no simulation): each day's fish are followed step by step.
expected_travel <- function(f, year, n_days = 184) {
  rates <- year_rates(f, fit_parameters_of(f), year); n <- nrow(rates[[1]]$G); a <- seq_len(n); released <- tabulate(real$released[real$year == year], n_days)
  V <- U <- matrix(0, n_days, n); out <- list()                              # V: fish by release day; U: fish by day detected at JDJ
  for (t in seq_len(n_days)) {
    if (t > 1) V[t - 1, 1] <- V[t - 1, 1] + released[t - 1]
    M <- matrix(0, 3 * n, 3 * n); M[a, a] <- rates[[t]]$G; M[a, n + a] <- rates[[t]]$R[[1]]; M[a, 2 * n + a] <- rates[[t]]$R[[2]]; E <- expm(M)
    J <- V %*% E[a, n + a]; B <- U %*% E[a, 2 * n + a]
    out[[t]] <- data.frame(reach = rep(reaches, each = n_days), day = rep(seq_len(n_days), 2), days = t - rep(seq_len(n_days), 2), n = c(rowSums(J), rowSums(B)))
    V <- V %*% E[a, a]; U <- U %*% E[a, a]; U[t, ] <- colSums(J)
  }
  x <- do.call(rbind, out); x[x$days >= 1 & x$days <= longest[x$reach], ]
}
period <- function(day) cut(day, c(0, 61, 75, 200), c("before May 1", "May 1 to May 15", "from May 15"))
sum_by <- function(x) { x$period <- period(x$day); stats::aggregate(n ~ reach + period + days, x, sum) }
obs <- travel_times(real); obs$n <- 1
P <- merge(sum_by(do.call(rbind, lapply(years, function(y) expected_travel(fits[[best]], y)))), sum_by(obs), by = c("reach", "period", "days"), suffixes = c("_exp", "_obs"), all.x = TRUE)
P$n_obs[is.na(P$n_obs)] <- 0; key <- paste(P$reach, P$period)
N <- stats::ave(P$n_obs, key, FUN = sum); P$expected <- P$n_exp / stats::ave(P$n_exp, key, FUN = sum); P$observed <- P$n_obs / N
P$lower <- stats::qpois(0.025, N * P$expected) / N; P$upper <- stats::qpois(0.975, N * P$expected) / N; P$reach <- fr(P$reach)
lab <- do.call(rbind, lapply(split(P, list(P$reach, P$period)), function(q) data.frame(reach = q$reach[1], period = q$period[1], fish = sum(q$n_obs), obs = sum(q$days * q$observed), exp = sum(q$days * q$expected))))
lab$label <- sprintf(" (%s) %s, %s (%s fish)", letters[seq_len(nrow(lab))], lab$reach, lab$period, format(lab$fish, big.mark = ",", trim = TRUE)); lab$mean <- sprintf("  mean: observed %.1f d, model %.1f d", lab$obs, lab$exp)
P <- P[P$days <= c("MCJ to JDJ" = 15, "JDJ to BOJ" = 8)[as.character(P$reach)], ]
save_figure("periods", ggplot(P, aes(days)) + geom_point(data = P[P$n_obs > 0, ], aes(y = observed, size = n_obs), colour = "grey25", alpha = 0.7) + geom_ribbon(aes(ymin = lower, ymax = upper, fill = from_model), alpha = 0.2) +
  geom_line(aes(y = expected, colour = from_model), linewidth = 0.7) + geom_text(data = lab, aes(-Inf, Inf, label = label), hjust = 0, vjust = 1.4, size = 14 / .pt) +
  geom_text(data = lab, aes(-Inf, Inf, label = mean), hjust = 0, vjust = 3.4, size = 12 / .pt, colour = blue) + facet_wrap(vars(period, reach), ncol = 2, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.34))) + scale_x_continuous(breaks = function(l) seq(0, ceiling(l[2]), by = if (l[2] > 10) 2 else 1)) +
  scale_colour_manual(values = model_colours, name = NULL) + scale_fill_manual(values = model_colours, name = NULL) + scale_size_area(max_size = 5, name = "Fish") +
  labs(x = "Travel time (days)", y = "Share of fish") + paper_theme(), 12, 12.4)

if (paper_git) git_push(c("tables", "figures"), "Wenatchee: figures 2 to 6 and S15")
