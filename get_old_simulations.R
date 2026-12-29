# get_old_simulations.R -- run once, on the computer that has the results of the simulation experiments.
#   source("get_old_simulations.R")
# Copies the results behind the paper's supplement from the old ctmcmr folder to simulations/stored/, keeping only
# what the figures and tables use. These are estimates from simulated fish, so they go into git.
if (!exists("old_project")) old_project <- "../ctmcmr"
if (!exists("paper_git")) paper_git <- TRUE
old_file <- function(x) file.path(old_project, "results/sim_paper", x)
if (!dir.exists(old_file(""))) stop("No results/sim_paper in ", old_project, ". Set old_project to your ctmcmr folder.")
dir.create("simulations/stored", showWarnings = FALSE)
keep_old <- function(name, x) { f <- file.path("simulations/stored", paste0(name, ".rds")); saveRDS(x, f, compress = "xz")
  cat(sprintf("%-6s saved (%.0f KB)\n", name, file.size(f) / 1024)) }
columns <- c("cell", "n", "rho", "mu", "g", "p", "beta", "fast_share", "step", "rep", "method", "model", "fit", "par", "estimate", "std_error", "target",
             "convergence", "max_grad", "pd_hess", "condition", "nll", "error")
describe <- function(r) cat(sprintf("         %d cells, %d data sets, %d fits\n", length(unique(r$cell)), nrow(unique(r[c("cell", "rep")])), length(unique(r$fit))))
for (m in list(c("exp1", "exp1"), c("exp1b", "exp1b"), c("exp3", "exp3p"), c("exp4", "exp4"), c("exp5", "exp5"))) {
  f <- old_file(paste0(m[2], ".rds")); if (!file.exists(f)) { cat("MISSING", f, "\n"); next }
  r <- readRDS(f)$rows
  if (m[1] == "exp3") r <- r[r$fast_share %in% c(0.1, 0.5), ]        # the two designs in the paper
  r <- r[intersect(columns, names(r))]; keep_old(m[1], list(rows = r)); describe(r)
}
f <- old_file(c("exp2.rds", "exp2_states.rds"))
if (all(file.exists(f))) {
  a <- readRDS(f[1]); if (is.null(a$times)) stop("exp2.rds has no single timings.")
  b <- readRDS(f[2]); two <- c("tree", "sequential")
  keep_old("exp2", list(part_a = a$times[a$times$method %in% two, ], part_b = data.frame(b[b$method %in% two, c("states", "data", "method", "build")], secs = b$eval[b$method %in% two]),
                        nll_difference = max(a$rows$nll_diff)))
} else cat("MISSING", f[!file.exists(f)], "\n")
if (paper_git) { source("git_run.R"); git_pull(); git_push("simulations/stored", "Stored results of the simulation experiments") }
