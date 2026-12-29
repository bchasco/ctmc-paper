# simulate.R -- simulates the fish from a fitted model, and summarises real and simulated fish the same way.
#   par   <- fit_parameters_of(fit)            one list of parameters: the estimates
#   par   <- draw_parameters(fit)           ... or one draw from N(estimates, covariance)
#   fish  <- simulate_fish(fit, par, real)  one data set: the real releases, new histories
# A data set is one row per fish: year, released, JDJ, BOJ (step of detection), survey (colony survey that
# found the tag, from 0), adult (TRUE or FALSE).

real_fish <- function(d) {
  a <- d$animals[d$animals$n > 0, ]; r <- a[a$type == "release", ]
  at <- function(s) { x <- a[a$state == s, ]; x$time[match(r$id, x$id)] }
  data.frame(year = r$year, released = r$time, JDJ = at("JDJ"), BOJ = at("BOJ"), survey = at("ESANDI") - d$n_days - 1L, adult = !is.na(at("ADULT")))
}

split_parameters <- function(fit, x) split(unname(x), factor(names(fit$opt$par), unique(names(fit$opt$par))))
fit_parameters_of <- function(fit) split_parameters(fit, fit$opt$par)
draw_parameters <- function(fit, chat = 1) {
  V <- chat * fit$sdr$cov.fixed; e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  split_parameters(fit, fit$opt$par + drop(e$vectors %*% (sqrt(pmax(e$values, 0)) * stats::rnorm(length(e$values)))))
}

# The model's rates on every step for one year: G, the two detected moves (JDJ, BOJ), and the survey detection
year_rates <- function(fit, par, year) {
  r <- fit$compiled$build_rates(par, fit$study, as.character(year)); dt <- fit$study$dt
  lapply(seq_along(r), function(t) list(G = as.matrix(r[[t]]$G) * dt[t], R = lapply(r[[t]]$R_list, function(x) as.matrix(x) * dt[t]),
                                        found = diag(as.matrix(Reduce(`+`, r[[t]]$P_list)))))
}
expm <- function(M) as.matrix(Matrix::expm(Matrix::Matrix(M)))

# For a fish in each state at the start of a step: the chance of each state at the end of it, and of being
# undetected, detected at JDJ, at BOJ, or at both on the way (four blocks of columns; each row sums to 1)
step_chances <- function(z) {
  n <- nrow(z$G); a <- seq_len(n); O <- matrix(0, n, n); JDJ <- z$R[[1]]; BOJ <- z$R[[2]]
  M <- rbind(cbind(z$G - JDJ - BOJ, JDJ,       BOJ, O),
             cbind(O,               z$G - BOJ, O,   BOJ),
             cbind(O,               O,         z$G, O),
             cbind(O,               O,         O,   z$G))
  E <- expm(M)[a, , drop = FALSE]; E[E < 0] <- 0; E
}

simulate_fish <- function(fit, par, real, n_days = 184) do.call(rbind, lapply(sort(unique(real$year)), function(y) {
  s <- fit$study$states$label; ESANDI <- match("ESANDI", s); C <- match("ESANDI_C", s); ADULT <- match("ADULT", s); finished <- c(C, ADULT, match("DEAD", s))
  rates <- year_rates(fit, par, y); fish <- real[real$year == y, ]; n <- length(s)
  state <- JDJ <- BOJ <- survey <- rep(NA_integer_, nrow(fish))
  for (t in seq_along(rates)) {
    state[fish$released + 1L == t] <- 1L                              # in MCJ from the step after its release
    moving <- which(!is.na(state) & !state %in% c(finished, ESANDI))
    if (length(moving)) { p <- step_chances(rates[[t]]); now <- state[moving]
      for (k in unique(now)) { w <- moving[now == k]
        o <- sample.int(4L * n, length(w), replace = TRUE, prob = p[k, ])
        state[w] <- (o - 1L) %% n + 1L; seen <- (o - 1L) %/% n
        a <- w[seen %in% c(1L, 3L)]; JDJ[a[is.na(JDJ[a])]] <- t
        b <- w[seen >= 2L];     BOJ[b[is.na(BOJ[b])]] <- t } }
    if (t > n_days && rates[[t]]$found[ESANDI] > 0) {                 # fall survey: tags on the colony
      w <- which(state == ESANDI); f <- w[stats::runif(length(w)) < rates[[t]]$found[ESANDI]]
      state[f] <- C; survey[f] <- t - n_days - 1L }
  }
  JDJ[which(JDJ > n_days)] <- NA; BOJ[which(BOJ > n_days)] <- NA
  data.frame(year = y, released = fish$released, JDJ = JDJ, BOJ = BOJ, survey = survey, adult = !is.na(state) & state == ADULT)
}))

# ---- Summaries: the same for the real and the simulated fish ----------------------------------------------------------
longest <- c("MCJ to JDJ" = 30, "JDJ to BOJ" = 15)                    # longest travel time counted (days)
travel_times <- function(f) {
  x <- rbind(data.frame(reach = rep("MCJ to JDJ", nrow(f)), year = f$year, day = f$released, days = f$JDJ - f$released),
             data.frame(reach = rep("JDJ to BOJ", nrow(f)), year = f$year, day = f$JDJ, days = f$BOJ - f$JDJ))
  x[!is.na(x$days) & x$days >= 1 & x$days <= longest[x$reach], ]
}
summarise_fish <- function(f, n_days = 184, n_surveys = 6) {
  y <- sort(unique(f$year)); tab <- function(v, yr, lev) as.vector(table(factor(yr, y), factor(v, lev)))
  t <- travel_times(f); t$n <- 1
  t <- stats::aggregate(cbind(n, days) ~ reach + year + day, t, sum); t$mean <- t$days / t$n
  daily <- rbind(cbind(expand.grid(year = y, day = seq_len(n_days)), dam = "JDJ", n = tab(f$JDJ, f$year, seq_len(n_days))),
                 cbind(expand.grid(year = y, day = seq_len(n_days)), dam = "BOJ", n = tab(f$BOJ, f$year, seq_len(n_days))))
  list(daily = daily, travel = t,
       colony = cbind(expand.grid(year = y, survey = seq_len(n_surveys) - 1L), n = tab(f$survey, f$year, seq_len(n_surveys) - 1L)),
       adults = data.frame(year = y, n = as.vector(table(factor(f$year[f$adult], y)))))
}

# Many data sets. draw = TRUE: each from its own parameter draw. Kept in results/, and used again if the fit is the same.
# chat: the covariance of the draws is multiplied by it, so their standard errors by its square root.
simulate_many <- function(fit, real, n = 200, draw = TRUE, chat = 1, seed = 20261221, file = NULL) {
  if (!is.null(file) && file.exists(file)) { x <- readRDS(file)
    if (is.null(x$chat)) x$chat <- 1
    if (isTRUE(all.equal(x$par, fit$opt$par, tolerance = 1e-6)) && isTRUE(all.equal(x$chat, chat)) && identical(x[c("n", "draw", "seed")], list(n = n, draw = draw, seed = seed))) { cat("  saved simulations used:", file, "\n"); return(x) } }
  set.seed(seed); sims <- vector("list", n); t0 <- Sys.time()
  for (b in seq_len(n)) {
    sims[[b]] <- summarise_fish(simulate_fish(fit, if (draw) draw_parameters(fit, chat) else fit_parameters_of(fit), real))
    if (b %% 20 == 0) cat(sprintf("  %d of %d (%.1f min)\n", b, n, as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
  x <- list(sims = sims, par = fit$opt$par, n = n, draw = draw, chat = chat, seed = seed); if (!is.null(file)) saveRDS(x, file)
  x
}

# Pearson's discrepancy over the cells with an expected count of at least 5: observed against the simulated ones
pearson <- function(observed, S) {
  E <- rowMeans(S); k <- E >= 5; if (!any(k)) return(c(chat = NA, p = NA))
  X <- function(y) sum((y[k] - E[k])^2 / E[k]); s <- apply(S, 2, X)
  c(chat = X(observed) / mean(s), p = mean(s >= X(observed)))
}
check_streams <- function(real_sum, x) {
  one <- function(what, keep = TRUE) { o <- real_sum[[what]]; k <- if (is.function(keep)) keep(o) else rep(TRUE, nrow(o))
    pearson(o$n[k], sapply(x$sims, function(s) s[[what]]$n[k])) }
  r <- rbind("JDJ, daily" = one("daily", function(o) o$dam == "JDJ"), "BOJ, daily" = one("daily", function(o) o$dam == "BOJ"), "colony tags" = one("colony"), "adults" = one("adults"))
  data.frame(data = rownames(r), r, row.names = NULL)
}

# A simulated data set as an animal table, to fit a model to it
as_animals <- function(f, years = 2015:2016, n_days = 184, n_surveys = 6) {
  id <- sprintf("sim%05d", seq_len(nrow(f)))
  rows <- function(time, state, type, seen_as) { k <- !is.na(time); if (!any(k)) return(NULL)
    data.frame(id = id[k], year = f$year[k], time = as.integer(time[k]), state = state, type = type, seen_as = seen_as, n = 1) }
  a <- rbind(rows(f$released, "MCJ", "release", "transition"), rows(f$JDJ, "JDJ", "observation", "transition"), rows(f$BOJ, "BOJ", "observation", "transition"),
             rows(n_days + 1L + f$survey, "ESANDI", "removal", "occupancy"), rows(ifelse(f$adult, n_days + n_surveys, NA), "ADULT", "observation", "occupancy"))
  z <- expand.grid(year = years, time = n_days + seq_len(n_surveys)); e <- a[a$state == "ESANDI", ]
  z <- z[!paste(z$year, z$time) %in% paste(e$year, e$time), ]                 # surveys that found nothing
  if (nrow(z)) a <- rbind(a, data.frame(id = "", year = z$year, time = z$time, state = "ESANDI", type = "observation", seen_as = "occupancy", n = 0))
  a[order(a$id, a$time), ]
}
