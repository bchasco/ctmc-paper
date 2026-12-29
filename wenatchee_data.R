# wenatchee_data.R -- the raw files -> the tables fit_model() needs.
#   d <- wenatchee_data()
#   d$animals      one row per observation of one fish: id, year, time, state, type, seen_as, n
#   d$covariates   one row per year, step and move
#   d$outages      when the dam arrays were not running
#   d$step_length  days in each step
#
# Fish: wild spring Chinook first detected at McNary (MCJ) from 1 March to 31 August, 2015 and 2016.
# Time: step 1 is 1 March of the fish's own year. Daily steps to 31 August, then one 30-day step
#       for each fall survey of the East Sand Island colony. Adults are recorded on the last step.
# States: MCJ, JDJ and BOJ mean "last passed that dam"; ESANDI is a tag lying on the colony.

wenatchee_data <- function(years = 2015:2016, folder = "real_data", n_surveys = 6) {
  raw <- function(f) file.path(folder, f)
  need <- raw(c("McNary all.csv", "McNary all release info.csv", "Entiat Wild Spr.csv", "dart/dart_daily.csv"))
  if (any(!file.exists(need))) stop("Not found: ", paste(need[!file.exists(need)], collapse = ", "), ". Run source(\"get_real_data.R\") first.")
  first_day <- function(y) as.Date(paste0(y, "-03-01"))
  n_days    <- as.integer(as.Date("2015-08-31") - first_day(2015)) + 1L          # 184 daily steps
  last_step <- n_days + n_surveys

  # ---- Detections ----------------------------------------------------------------
  tags_entiat <- read_ptagis(raw("Entiat Wild Spr.csv"))$Tag.Code                 # not part of this group
  x <- read_ptagis(raw("McNary all.csv"))
  x <- data.frame(id = x$Tag.Code, site = trimws(sub(" - .*$", "", x$Event.Site.Name)), event = x$Event.Type.Name,
                  date = as.Date(sub(" .*$", "", x$Event.Date.MMDDYYYY), "%m/%d/%Y"))
  x <- x[!is.na(x$date) & !x$event %in% c("Mark", "Mark Duplicate") & !x$id %in% tags_entiat, ]
  if (max(x$date) < as.Date(paste0(max(years) + n_surveys - 1, "-10-01"))) stop("The data end ", max(x$date), ": before the last colony survey.")
  sites <- c(MCJ = "MCJ", JDJ = "JDJ", BCC = "BOJ", B2J = "BOJ", B1J = "BOJ", TWX = "ESTUARY", ESANIS = "ESANDI",
             BO1 = "ADULT", BO2 = "ADULT", BO3 = "ADULT", BO4 = "ADULT", TD1 = "ADULT", TD2 = "ADULT",
             JO1 = "ADULT", JO2 = "ADULT", MC1 = "ADULT", MC2 = "ADULT")
  x$state <- unname(sites[x$site]); x$state[grepl("^PD", x$site)] <- "ESTUARY"
  x <- x[!is.na(x$state), c("id", "date", "state")]

  # ---- Releases: first detection at McNary -----------------------------------------
  release <- x[x$state == "MCJ", ]; release <- release[order(release$id, release$date), ]
  release <- release[!duplicated(release$id), ]; release$year <- as.integer(format(release$date, "%Y"))
  release$time <- as.integer(release$date - first_day(release$year)) + 1L
  release <- release[release$year %in% years & release$time >= 1 & release$time <= n_days, ]

  # ---- What happened to each fish afterwards ----------------------------------------
  e <- x[x$id %in% release$id & x$state != "MCJ", ]
  i <- match(e$id, release$id); e$year <- release$year[i]; e$released <- release$date[i]
  e$time   <- as.integer(e$date - first_day(e$year)) + 1L                         # step on the fish's own calendar
  later    <- as.integer(format(e$date, "%Y")) - e$year                           # years after migration
  month    <- as.integer(format(e$date, "%m"))
  # not migrating juveniles: an adult ladder in the migration year, or the estuary arrays after June
  minijack <- unique(e$id[later == 0 & (e$state == "ADULT" | (e$state == "ESTUARY" & month >= 7))])
  # colony survey 1 is the fall of the migration year; tags found in January to June belong to the previous fall
  survey   <- pmax(0L, later - (month < 7)) + 1L
  keep <- (e$state %in% c("JDJ", "BOJ") & e$date > e$released & e$time <= n_days) |
          (e$state == "ESANDI" & e$date > e$released & survey <= n_surveys) |
          (e$state == "ADULT" & later %in% 1:3)
  e$time[e$state == "ESANDI"] <- n_days + survey[e$state == "ESANDI"]
  e$time[e$state == "ADULT"]  <- last_step
  e <- e[keep & !e$id %in% minijack, ]; e <- e[order(e$id, e$date), ]
  e <- e[!duplicated(e[c("id", "state")]), ]                                       # first detection at each place
  both <- intersect(e$id[e$state == "ESANDI"], e$id[e$state == "ADULT"])           # on the colony and an adult: impossible

  # ---- Which fish: wild, and not in the lists above ----------------------------------
  info <- read_ptagis(raw("McNary all release info.csv")); info <- info[!duplicated(info$Tag.Code), ]
  rear <- trimws(info[[grep("Rear", names(info))[1]]][match(release$id, info$Tag.Code)])
  release <- release[grepl("^wild", rear, ignore.case = TRUE) & !release$id %in% c(minijack, both), ]
  e <- e[e$id %in% release$id, ]
  running <- lapply(c(JDJ = "JDJ", BOJ = "BOJ"), function(s) unique(format(e$date[e$state == s], "%m")))   # months with detections
  excluded <- if (file.exists(raw("excluded_fish.txt"))) readLines(raw("excluded_fish.txt")) else character(0)
  excluded <- intersect(excluded, release$id)
  release <- release[!release$id %in% excluded, ]; e <- e[!e$id %in% excluded, ]

  # ---- The animal table ---------------------------------------------------------------
  animals <- rbind(
    data.frame(id = release$id, year = release$year, time = release$time, state = "MCJ", type = "release", seen_as = "transition"),
    data.frame(id = e$id, year = e$year, time = e$time, state = e$state,
               type    = ifelse(e$state == "ESANDI", "removal", "observation"),     # a tag found on the colony is not found again
               seen_as = ifelse(e$state %in% c("JDJ", "BOJ"), "transition", "occupancy")))
  animals <- animals[order(animals$id, animals$time), ]; animals$n <- 1
  # colony surveys that found none of these fish
  none <- expand.grid(year = years, time = n_days + seq_len(n_surveys))
  found <- animals[animals$state == "ESANDI", ]
  none <- none[!paste(none$year, none$time) %in% paste(found$year, found$time), ]
  if (nrow(none)) animals <- rbind(animals, data.frame(id = "", year = none$year, time = none$time, state = "ESANDI",
                                                       type = "observation", seen_as = "occupancy", n = 0))
  rownames(animals) <- NULL

  # ---- Arrays not running: months with no detection at the dam, and the fall surveys ----
  mon <- c(format(first_day(2015) + seq_len(n_days) - 1, "%m"), rep("none", n_surveys))
  outages <- do.call(rbind, lapply(names(running), function(s) {
    r <- rle(!mon %in% running[[s]]); end <- cumsum(r$lengths)
    data.frame(state = s, start = (end - r$lengths + 1L)[r$values], end = end[r$values]) }))

  cov <- wenatchee_covariates(years, raw("dart/dart_daily.csv"), n_days, n_surveys)
  list(animals = animals, covariates = cov, outages = outages,
       step_length = c(rep(1, n_days), rep(30, n_surveys)), fish = nrow(release), n_days = n_days,
       removed = c(minijack = length(minijack), colony_and_adult = length(both), excluded = length(excluded)))
}

# One row per year, step and move. Each move has the flow and spill of the dam it leads to.
#   flow, spill    daily outflow (log) and percent spill, in SDs from the April-June mean of 2014-2023
#   early          days before 1 May / 10, negative, on MCJ -> JDJ only; zero from 1 May
#   colony_season  1 from 15 March to 1 August, when the terns are eating smolts
#   river, rate    see model Y12: the two river reaches have an estimated rate (river 1, rate 1);
#                  below BOJ the rate is known, 0.3 per day at average flow (river 0, rate 0.3)
wenatchee_covariates <- function(years, dart_file, n_days, n_surveys) {
  dart <- utils::read.csv(dart_file); dart$date <- as.Date(dart$date)
  standard <- function(dam, column, f = identity) {                               # a function: dates -> standardized values
    z <- dart[dart$dam == dam, ]; v <- f(z[[column]])
    s <- v[format(z$date, "%m") %in% c("04", "05", "06") & is.finite(v)]
    lim <- (stats::quantile(s, c(0.01, 0.99)) - mean(s)) / stats::sd(s)           # held inside the 1-99% range
    function(d) { r <- (v[match(d, z$date)] - mean(s)) / stats::sd(s); r[!is.finite(r)] <- 0; pmin(pmax(r, lim[1]), lim[2]) }
  }
  lg <- function(v) log(pmax(v, 1))
  flow  <- list(JDA = standard("JDA", "outflow", lg), BON = standard("BON", "outflow", lg))
  spill <- list(JDA = standard("JDA", "spill_pct"),   BON = standard("BON", "spill_pct"))
  scale_of <- function(dam, column, f = identity) { z <- dart[dart$dam == dam, ]; v <- f(z[[column]])
    s <- v[format(z$date, "%m") %in% c("04", "05", "06") & is.finite(v)]; c(mean = mean(s), sd = stats::sd(s)) }
  day <- c(seq_len(n_days), rep(n_days, n_surveys))                               # survey steps keep 31 August's values
  daily <- rep(c(1, 0), c(n_days, n_surveys))
  md <- format(as.Date("2015-03-01") + day - 1, "%m-%d")
  may1 <- as.integer(as.Date("2015-05-01") - as.Date("2015-03-01")) + 1L
  moves <- data.frame(state = c("MCJ -> JDJ", "JDJ -> BOJ", "BOJ -> ESANDI", "BOJ -> ADULT"),
                      dam = c("JDA", "BON", "BON", "BON"), river = c(1, 1, 0, 0), rate = c(1, 1, 1, 0.3))
  out <- do.call(rbind, lapply(years, function(y) do.call(rbind, lapply(seq_len(nrow(moves)), function(m) {
    d <- as.Date(paste0(y, "-03-01")) + day - 1; k <- moves[m, ]
    data.frame(year = y, date = seq_along(day), state = k$state, flow = flow[[k$dam]](d), spill = spill[[k$dam]](d),
               early = if (m == 1) pmin(day - may1, 0) / 10 * daily else 0,
               colony_season = daily * (md >= "03-15" & md <= "08-01"), river = k$river, rate = k$rate)
  }))))
  # to turn standardized values back into kcfs and percent (Figure 2)
  attr(out, "scale") <- list(flow_JDA = scale_of("JDA", "outflow", lg), flow_BON = scale_of("BON", "outflow", lg),
                             spill_JDA = scale_of("JDA", "spill_pct"), spill_BON = scale_of("BON", "spill_pct"))
  out
}

# A PTAGIS export: finds the header line (there can be text above it) and drops rows without a tag code
read_ptagis <- function(file) {
  top <- grep("Tag Code", readLines(file, n = 200, warn = FALSE), fixed = TRUE)[1]
  if (is.na(top)) stop("No 'Tag Code' header in ", file)
  x <- if (requireNamespace("data.table", quietly = TRUE))                        # faster on the large files
    as.data.frame(suppressWarnings(data.table::fread(file, colClasses = "character", check.names = TRUE, skip = top - 1, fill = TRUE)))
  else utils::read.csv(file, colClasses = "character", skip = top - 1, fill = TRUE)
  x[grepl("^[0-9A-F]{3}[.]", x$Tag.Code), , drop = FALSE]
}

# Fish and detections by year, to look at before fitting (no tag codes)
fish_by_year <- function(d) {
  a <- d$animals[d$animals$n > 0, ]
  as.data.frame.matrix(table(a$year, factor(a$state, c("MCJ", "JDJ", "BOJ", "ESANDI", "ADULT"))))
}
