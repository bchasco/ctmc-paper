# get_real_data.R -- run once, on the computer that has the data. Copies what the Wenatchee
# scripts need out of the old ctmcmr folder into this project. Only the river lines (gis/, public data) go into git.
#   source("get_real_data.R")
# If ctmcmr is not next to this folder:  old_project <- "C:/PROJECTS/ctmcmr"  first.
if (!exists("old_project")) old_project <- "../ctmcmr"
if (!dir.exists(file.path(old_project, "case_studies/wenatchee/real_data")))
  stop("No case_studies/wenatchee/real_data in ", old_project, ". Set old_project to your ctmcmr folder.")

copy_one <- function(from, to, needed = TRUE) {
  if (!length(from) || !file.exists(from)) { cat(if (needed) "MISSING  " else "none     ", to, "\n"); return(invisible(FALSE)) }
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(from, to, overwrite = TRUE, copy.date = TRUE)
  cat(if (ok) "copied   " else "FAILED   ", to, "\n"); invisible(ok)
}
# 1. raw data
for (f in c("McNary all.csv", "McNary all release info.csv", "Entiat Wild Spr.csv", "dart/dart_daily.csv"))
  copy_one(file.path(old_project, "case_studies/wenatchee/real_data", f), file.path("real_data", f))
# 2. tags left out of the paper fits because the model could not produce their history (if any)
copy_one(file.path(old_project, "results/wenatchee/dropped_fish_2015-2016_mcj_noEST_wild.txt"), "real_data/excluded_fish.txt", needed = FALSE)
# 3. the old stored fits and model table, for check_wenatchee.R
old <- list.files(file.path(old_project, "results/wenatchee/store"), full.names = TRUE)
for (m in c("Y2", "Y12", "Y12h")) {
  f <- old[grepl(paste0("^demo4_2015-2016_mcj_noEST_wild_s7_", m, "(_drop[0-9]+)?(_r)?[.]rds$"), basename(old))]
  copy_one(f[order(file.mtime(f), decreasing = TRUE)][seq_len(min(1, length(f)))], paste0("old_results/", m, ".rds"))
}
copy_one(file.path(old_project, "results/wenatchee/table_models.csv"), "old_results/table_models.csv", needed = FALSE)
# 4. river lines for the map (USGS, public)
for (f in c("entiat_to_ocean_dm.gpkg", "columbia_vantage_um.gpkg", "snake_clarkston_dm.gpkg", "entiat_upper_um.gpkg", "entiat_dm45.gpkg"))
  copy_one(file.path(old_project, "case_studies/wenatchee/real_data/gis", f), file.path("gis", f), needed = !grepl("^entiat_(upper|dm45)", f))
