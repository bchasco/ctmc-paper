# simulations/figures.R -- the supplement's simulation figures and tables, from simulations/stored/ (nothing is fitted).
#   source("simulations/figures.R")
# Figures S1 to S13, Tables S1 and S2. Needs the packages ggplot2 and ggh4x.
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("simulations/figures.R")) invokeRestart("abort")
for (k in c("ggplot2", "ggh4x")) if (!requireNamespace(k, quietly = TRUE)) utils::install.packages(k)
library(ggplot2); exp_run <- FALSE; source("simulations/exp3_forcing.R"); rm(exp_run)          # the covariate, for Figure S8
dir.create("figures", showWarnings = FALSE); dir.create("tables", showWarnings = FALSE)
save_sim <- function(number, g, width = 6, height = 8) { f <- sprintf("figures/Figure_S%d.png", number); ggsave(f, g, width = width, height = height, dpi = 300); cat("Written:", f, "\n") }

# ==== Shared by several figures ================================================================================
greek <- c(log_g1 = "g1", log_g2 = "g2", log_g3 = "g3*", log_mu1 = "\u03bc1", log_mu2 = "\u03bc2", log_mu3 = "\u03bc3*", log_eta1 = "\u03b71", log_eta2 = "\u03b72", log_eta3 = "\u03b73*",
           logit_phi1 = "\u03c61", logit_phi2 = "\u03c62", logit_phi3 = "\u03c63*", logit_rho1 = "\u03c11", logit_rho2 = "\u03c12", logit_p = "p", beta = "\u03b2")
natural <- function(x, par) ifelse(grepl("^logit", par), stats::plogis(x), ifelse(grepl("^log", par), exp(x), x))
in_order <- function(x, by) factor(x, unique(x[order(by)]))
sim_theme <- function(size = 12) theme_bw(base_size = size) + theme(legend.position = "top", strip.background = element_rect(fill = "grey95"), panel.grid = element_blank())
# Converged fits of one experiment, with the relative error of every estimate
errors_of <- function(rows, pars) {
  d <- rows[converged(rows) & rows$par %in% pars, ]
  d$error <- natural(d$estimate, d$par) / natural(d$target, d$par) - 1; d$label <- factor(greek[d$par], greek[pars]); d
}
# Boxes of the relative error by parameter, two shades (`shade`), panels `row` x `col`. Each panel's scale is set by its
# boxes; points outside are drawn at the edge and counted with a triangle.
error_boxes <- function(d, shade_name, text = 2.2) {
  d$panel <- paste(d$row, d$col)
  fence <- do.call(rbind, lapply(split(d$error, paste(d$panel, d$label, d$shade, sep = "|")), function(e) { q <- stats::quantile(e, c(0.25, 0.75), names = FALSE); c(q[1] - 1.5 * diff(q), q[2] + 1.5 * diff(q)) }))
  at <- sub("[|].*$", "", rownames(fence)); low <- tapply(fence[, 1], at, min); high <- tapply(fence[, 2], at, max); pad <- pmax(0.08 * (high - low), 0.02)
  d$low <- as.numeric((low - pad)[d$panel]); d$high <- as.numeric((high + pad)[d$panel]); d$y <- pmin(pmax(d$error, d$low), d$high)
  out <- stats::aggregate(cbind(above = error > high, below = error < low) ~ row + col + label + shade + low + high, d, sum); side <- position_dodge(0.8)
  ggplot(d, aes(label, y, fill = shade)) + geom_hline(yintercept = 0, colour = "red") + geom_boxplot(position = side, width = 0.7, outlier.size = 0.3, linewidth = 0.3) +
    geom_text(data = out[out$above > 0, ], aes(label, high, label = paste0(above, "\u25b2"), group = shade), position = side, vjust = -0.2, size = text, inherit.aes = FALSE) +
    geom_text(data = out[out$below > 0, ], aes(label, low, label = paste0(below, "\u25bc"), group = shade), position = side, vjust = 1.2, size = text, inherit.aes = FALSE) +
    ggh4x::facet_grid2(row ~ col, scales = "free_y", independent = "y") + scale_y_continuous(expand = expansion(mult = c(0.12, 0.18))) +
    scale_fill_manual(values = stats::setNames(c("grey85", "grey45"), levels(d$shade)), name = shade_name) + labs(x = NULL, y = "estimate / true value \u2212 1") + sim_theme() +
    theme(strip.text.y = element_text(size = 9), axis.text.x = element_text(size = 8))
}
# Coverage of the 95% intervals: one point per cell. Red line 0.95; grey band, what chance allows if the intervals are right.
coverage_points <- function(rows, pars, x, x_title, shapes, shape_name, breaks = c(0.6, 0.8, 0.95), size = 12) {
  d <- rows[converged(rows) & rows$par %in% pars, ]; d$x <- x[match(rownames(d), rownames(rows))]
  d$inside <- abs(d$estimate - d$target) <= stats::qnorm(0.975) * d$std_error; d$fits <- 1
  k <- stats::aggregate(cbind(inside, fits) ~ par + rho + g + x + step, d, sum); k$coverage <- k$inside / k$fits
  k$label <- factor(greek[k$par], greek[pars]); k$shape <- factor(shapes[as.character(k$step)], shapes)
  k$col <- in_order(sprintf("\u03c1 = %g\ng = %g", k$rho, k$g), k$rho * 100 + k$g)
  band <- data.frame(low = stats::median(stats::qbinom(0.025, k$fits, 0.95) / k$fits), high = stats::median(stats::qbinom(0.975, k$fits, 0.95) / k$fits))
  ggplot(k, aes(x, coverage, shape = shape)) + geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = low, ymax = high), inherit.aes = FALSE, fill = "grey88") +
    geom_hline(yintercept = 0.95, colour = "red") + geom_point(position = position_dodge(0.5), size = 1.6) + facet_grid(label ~ col) +
    scale_shape_manual(values = stats::setNames(c(16, 17), shapes), name = shape_name) + scale_y_continuous(limits = c(min(0.6, k$coverage), 1), breaks = breaks) +
    labs(x = x_title, y = "coverage of 95% intervals") + sim_theme(size) + theme(strip.text.y = element_text(angle = 0), axis.text.y = element_text(size = 8))
}
chain_pars <- c("log_g1", "log_g2", "log_g3", "log_mu1", "log_mu2", "log_mu3", "logit_rho1", "logit_rho2")
by_step <- c("1" = "1 day", "7" = "1 week")

# ==== Experiment 1: Figures S1 to S4, Table S1 ===================================================================
r1 <- stored("exp1")$rows
for (i in 1:2) { n <- c(1000, 10000)[i]
  d <- errors_of(r1[r1$n == n, ], chain_pars); d$step <- factor(by_step[as.character(d$step)], by_step)
  d$col <- in_order(sprintf("\u03c1 = %g\ng = %g", d$rho, d$g), d$rho * 100 + d$g); side <- position_dodge(0.8)
  save_sim(i, ggplot(d, aes(factor(mu), error, fill = step)) + geom_boxplot(position = side, width = 0.7, outlier.size = 0.4, linewidth = 0.3) +
    geom_point(data = unique(d[c("label", "col", "mu", "step")]), aes(factor(mu), 0, group = step), position = side, colour = "red", size = 1.3) +
    ggh4x::facet_grid2(label ~ col, scales = "free_y", independent = "y") + scale_fill_manual(values = c("1 day" = "grey85", "1 week" = "grey55"), name = "\u0394\u03c4") +
    labs(x = "\u03bc", y = "estimate / true value \u2212 1") + sim_theme() + theme(strip.text.y = element_text(angle = 0), panel.spacing = grid::unit(0.25, "lines")))
  z <- r1[r1$n == n, ]; save_sim(i + 2, coverage_points(z, chain_pars, factor(z$mu), "\u03bc", by_step, "\u0394\u03c4")) }
r1$ok <- converged(r1); one <- r1[!duplicated(r1[c("cell", "rep")]), ]
S1 <- do.call(rbind, lapply(split(one, one$cell), function(u) data.frame(u[1, c("cell", "n", "rho", "mu", "g", "step")], data_sets = nrow(u), failed = sum(!u$ok),
  median_max_gradient = stats::median(u$max_grad[u$ok]), median_condition_number = stats::median(u$condition[u$ok]))))
utils::write.csv(S1, "tables/Table_S1.csv", row.names = FALSE); cat("Written: tables/Table_S1.csv\n")

# ==== Experiment 1b: Figure S5 ====================================================================================
d <- errors_of(stored("exp1b")$rows, chain_pars); d$shade <- factor(d$method, c("Van Loan", "boundary"))
d$col <- in_order(sprintf("g = %g", d$g), d$g); d$row <- factor(paste("\u0394\u03c4 =", by_step[as.character(d$step)]), paste("\u0394\u03c4 =", by_step))
lab <- unique(d[c("row", "col", "g", "step")]); lab$text <- sprintf("g\u00b7\u0394\u03c4 = %g", lab$g * lab$step)
save_sim(5, error_boxes(d, NULL, 2.6) + geom_text(data = lab, aes(-Inf, Inf, label = text), hjust = -0.08, vjust = 1.4, size = 3.5, inherit.aes = FALSE))

# ==== Experiment 2: Figures S6 and S7 ===============================================================================
e2 <- stored("exp2"); way <- c(tree = "segmented tree", sequential = "sequential"); shades <- c("segmented tree" = "black", sequential = "grey45")
d <- e2$part_a; d$method <- factor(way[d$method], way); d$col <- in_order(paste("n =", format(d$n, big.mark = ",", trim = TRUE)), d$n); d$row <- in_order(sprintf("g = %g", d$g), d$g); d$x <- factor(d$T_max)
mid <- stats::aggregate(secs ~ col + row + x + method, d, stats::median); ratio <- merge(mid[mid$method == way[1], ], mid[mid$method == way[2], ], by = c("col", "row", "x")); side <- position_dodge(0.6)
save_sim(6, ggplot(d, aes(x, secs)) + geom_line(data = mid, aes(colour = method, group = method), position = side, linewidth = 0.5) +
  geom_boxplot(aes(fill = method, group = interaction(x, method)), position = side, width = 0.45, outlier.size = 0.5, linewidth = 0.3) + geom_point(data = mid, aes(colour = method, group = method), position = side, size = 1.6) +
  geom_text(data = ratio, aes(x, Inf, label = sprintf("\u00d7%.0f", secs.y / secs.x)), vjust = 1.5, size = 3.5) + facet_grid(row ~ col) + scale_y_log10(expand = expansion(mult = c(0.05, 0.15))) +
  scale_fill_manual(values = c("segmented tree" = "grey85", sequential = "grey45"), name = NULL) + scale_colour_manual(values = shades, name = NULL) +
  labs(x = "study length (daily steps)", y = "seconds per evaluation of the NLL and its gradient") + sim_theme())
b <- e2$part_b; two <- c("one evaluation of the NLL and its gradient", "building the objective")
d <- rbind(data.frame(b[c("states", "method")], what = two[1], secs = b$secs), data.frame(b[c("states", "method")], what = two[2], secs = b$build)); d$method <- factor(way[d$method], way); d$what <- factor(d$what, two)
save_sim(7, ggplot(d, aes(states, secs, colour = method, shape = method)) + geom_point(size = 1.8, alpha = 0.7) + geom_line(data = stats::aggregate(secs ~ states + method + what, d, stats::median)) +
  facet_wrap(~ what, ncol = 1, scales = "free_y") + scale_x_log10(breaks = sort(unique(d$states))) + scale_y_log10() + scale_colour_manual(values = c("segmented tree" = "black", sequential = "grey65"), name = NULL) +
  scale_shape_manual(values = c("segmented tree" = 16, sequential = 17), name = NULL) + labs(x = "number of states", y = "seconds") + sim_theme())

# ==== Experiment 3: Figures S8 to S10 ================================================================================
hourly <- "x, hourly (slow + fast)"; path <- function(r, share) covariate_path(50000 + r, share); every <- function(z, days) stats::ave(z$x, ceiling(z$day / days - 1e-9))
line <- function(panel, z, y, series) data.frame(panel = panel, day = z$day, value = y, series = series)
a <- path(1, 0.1); b <- path(1, 0.5); near <- b$day > 100 & b$day <= 121; five <- paste("replicate", 1:5); last <- "e. Replicates 1-5, as b (release window shaded)"
panels <- c("a. Replicate 1, fast part 10% of the variance", "b. Replicate 1, fast part 50% of the variance", "c. What a weekly fit sees (b)", "d. Days 100-121 (b)", last)
d <- rbind(line(panels[1], a, a$x, hourly), line(panels[1], a, a$slow, "slow part"), line(panels[2], b, b$x, hourly), line(panels[2], b, b$slow, "slow part"),
           line(panels[3], b, b$x, hourly), line(panels[3], b, every(b, 7), "weekly mean"), line(panels[4], b[near, ], b$x[near], hourly), line(panels[4], b[near, ], every(b, 1)[near], "daily mean"),
           line(panels[4], b[near, ], every(b, 7)[near], "weekly mean"), do.call(rbind, lapply(1:5, function(r) { z <- path(r, 0.5); line(last, z, z$x, five[r]) })))
d$panel <- factor(d$panel, panels); thin <- d$series %in% c(hourly, five)
save_sim(8, ggplot(d, aes(day, value, colour = series)) + geom_rect(data = data.frame(panel = factor(last, panels)), aes(xmin = 1, xmax = 150, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_line(data = d[thin, ], linewidth = 0.35, alpha = 0.6) + geom_line(data = d[!thin, ], linewidth = 0.6) + facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_colour_manual(values = stats::setNames(c("#56B4E9", "#D55E00", "#009E73", "black", "#E69F00", "#0072B2", "#CC79A7", "#009E73", "#D55E00"), c(hourly, "slow part", "daily mean", "weekly mean", five)),
                      breaks = c(hourly, "slow part", "daily mean", "weekly mean"), name = NULL) + guides(colour = guide_legend(override.aes = list(alpha = 1, linewidth = 0.8))) +
  labs(x = "day of study", y = "covariate x (SD units)") + sim_theme(), 6, 9)
r3 <- stored("exp3")$rows; fit_step <- c(hour = "hourly", week = "weekly")
d <- errors_of(r3[r3$fast_share == 0.5, ], c("log_eta1", "log_eta2", "log_eta3", "logit_phi1", "logit_phi2", "logit_phi3", "logit_rho1", "logit_rho2", "beta"))
d$shade <- factor(fit_step[d$step], fit_step); d$row <- in_order(sprintf("g = %g, \u03b2 = %g", d$g, d$beta), d$g * 100 + d$beta); d$col <- in_order(sprintf("\u03c1 = %g", d$rho), d$rho)
save_sim(9, error_boxes(d, "fit step"))
x3 <- in_order(sprintf("%g%%\n\u03b2 %g", 100 * r3$fast_share, r3$beta), r3$beta * 100 + r3$fast_share)
save_sim(10, coverage_points(r3, c("beta", "log_eta1", "log_eta2", "logit_phi1", "logit_phi2"), x3, "fast part of the covariate's variance, and true \u03b2", fit_step, "fit step", seq(0.6, 1, 0.1), 11) +
  geom_vline(xintercept = 2.5, colour = "grey60", linewidth = 0.3) + theme(axis.text.x = element_text(size = 7.5)))

# ==== Experiment 4: Figures S11 and S12 ===============================================================================
r4 <- stored("exp4")$rows; fit_step <- c(day = "daily", week = "weekly")
d <- errors_of(r4, c(chain_pars, "logit_p")); d$shade <- factor(fit_step[d$step], fit_step); d$row <- in_order(sprintf("g = %g, p = %g", d$g, d$p), d$g * 100 + d$p); d$col <- in_order(sprintf("\u03c1 = %g", d$rho), d$rho)
save_sim(11, error_boxes(d, "fit step"))
save_sim(12, coverage_points(r4, c(chain_pars, "logit_p"), factor(r4$p), "survey detection probability p", c(day = "1 day", week = "1 week"), "\u0394\u03c4"))

# ==== Experiment 5: Figure S13, Table S2 ================================================================================
r5 <- stored("exp5")$rows; r5$ok <- converged(r5); name5 <- c(phi1 = "\u03c61", phi2 = "\u03c62", phi3 = "\u03c63\u00b7p3", p1 = "p1", p2 = "p2")
key <- c("cell", "g", "mu", "rep", "par", "target"); d <- merge(r5[r5$model == "CJS", c(key, "estimate", "ok")], r5[r5$model == "CTMC", c(key, "estimate", "ok")], by = key, suffixes = c(".x", ".y")); d <- d[d$ok.x & d$ok.y, ]
d$x <- stats::plogis(d$estimate.x); d$y <- stats::plogis(d$estimate.y); d$t <- stats::plogis(d$target); d$row <- factor(name5[d$par], name5); d$col <- in_order(sprintf("g = %g\n\u03bc = %g", d$g, d$mu), d$g * 100 + d$mu)
square <- do.call(rbind, lapply(split(d, paste(d$row, d$col)), function(u) { r <- range(u$x, u$y, u$t); data.frame(row = u$row[1], col = u$col[1], x = r + c(-0.05, 0.05) * diff(r)) }))
save_sim(13, ggplot(d, aes(x, y)) + geom_blank(data = square, aes(x, x)) + geom_abline(slope = 1, intercept = 0, colour = "grey60") + geom_point(size = 0.9, alpha = 0.8) +
  geom_point(data = unique(d[c("row", "col", "t")]), aes(t, t), colour = "red", shape = 3, size = 2.5, stroke = 0.8) + ggh4x::facet_grid2(row ~ col, scales = "free", independent = "all") +
  scale_x_continuous(n.breaks = 3) + scale_y_continuous(n.breaks = 3) + labs(x = "CJS estimate", y = "CTMC estimate") + sim_theme() + theme(strip.text.y = element_text(angle = 0), axis.text = element_text(size = 7), aspect.ratio = 1))
S2 <- do.call(rbind, lapply(split(r5, list(r5$model, r5$par, r5$mu, r5$g), drop = TRUE), function(u) { k <- u[u$ok, ]; e <- k$estimate - k$target
  data.frame(model = u$model[1], g = u$g[1], mu = u$mu[1], parameter = paste0("logit_", u$par[1]), failed = sum(!u$ok), bias = mean(e), rmse = sqrt(mean(e^2)), coverage = mean(abs(e) <= stats::qnorm(0.975) * k$std_error), condition_number = stats::median(k$condition)) }))
utils::write.csv(S2, "tables/Table_S2.csv", row.names = FALSE); cat("Written: tables/Table_S2.csv\n")
if (paper_git) git_push(c("figures", "tables"), "Simulation figures S1 to S13, Tables S1 and S2")
