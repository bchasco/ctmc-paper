# setup.R -- loads the ctmcmr package at the version this paper uses. Every script sources it.
# The first time (or after ctmcmr_version changes) it installs that version from GitHub with the
# git program you already use, so no GitHub token is needed.
# To move to a newer package: change both lines here, then source("check_wenatchee.R").
ctmcmr_version <- "0.4.0"
ctmcmr_commit  <- "87aed803edb08a06fb43a4c35d09f39a59f62020"   # the exact code of that version on GitHub

# a copy already loaded in this session (another version, or one from devtools::load_all()) is unloaded first
if ("ctmcmr" %in% loadedNamespaces() &&
    (utils::packageVersion("ctmcmr") != ctmcmr_version || exists(".__DEVTOOLS__", asNamespace("ctmcmr"), inherits = FALSE))) {
  message("Unloading the copy of ctmcmr already in this session (", utils::packageVersion("ctmcmr"), ").")
  unloadNamespace("ctmcmr")
}
if (!requireNamespace("ctmcmr", quietly = TRUE) || utils::packageVersion("ctmcmr") != ctmcmr_version) {
  if ("ctmcmr" %in% loadedNamespaces()) unloadNamespace("ctmcmr")
  if (!requireNamespace("remotes", quietly = TRUE)) utils::install.packages("remotes")
  source("git_run.R")                                  # git_exe(): finds git on Windows
  local({
    path <- Sys.getenv("PATH"); on.exit(Sys.setenv(PATH = path))
    Sys.setenv(PATH = paste(dirname(git_exe()), path, sep = .Platform$path.sep))
    message("Installing ctmcmr ", ctmcmr_version, " ...")
    remotes::install_git(getOption("ctmcmr_repo", "https://github.com/bchasco/ctmcmr.git"), ref = ctmcmr_commit,
                         git = "external", upgrade = "never", quiet = TRUE)
  })
}
library(ctmcmr)
for (p in c("Matrix", "RTMB")) loadNamespace(p)                  # used by the check scripts
