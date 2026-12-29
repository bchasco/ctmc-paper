# Pull, run scripts, knit reports, then commit and push what they produced: all from the R
# prompt, no switching to the terminal. Run from the project root, e.g.
#   source("git_run.R")
#   git_run(scripts = "wenatchee_models.R",
#           knit    = character(),
#           add     = "tables",
#           message = "Wenatchee: results")
# Stops at the first failure (a pull conflict, a script error, a failed push). Commits only
# the paths in `add`, and only if they changed. Needs git on the PATH (Git for Windows).

# The git program: options(git_exe = "...") if set, else git on the PATH, else the usual Git
# for Windows locations. If none is found, find it in the RStudio terminal with
#   where git        (or: which git, then C:/Program Files/Git/mingw64/bin/git.exe for /mingw64/bin/git)
# and set options(git_exe = "C:/Program Files/Git/cmd/git.exe") before git_run().
git_exe <- function() {
  cand <- c(getOption("git_exe"), Sys.which("git"),
            "C:/Program Files/Git/cmd/git.exe", "C:/Program Files/Git/bin/git.exe",
            "C:/Program Files/Git/mingw64/bin/git.exe", "C:/Program Files (x86)/Git/cmd/git.exe",
            file.path(Sys.getenv("LOCALAPPDATA"), "Programs/Git/cmd/git.exe"))
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (!length(cand)) stop("git not found. In the RStudio terminal run 'where git' and set ",
                          "options(git_exe = \"<that path>\").")
  cand[1]
}

git <- function(...) {
  args <- c(...)
  cat(">", "git", args, "\n")
  status <- system2(git_exe(), args)
  if (!identical(as.integer(status), 0L)) stop("git ", paste(args, collapse = " "), " failed (status ", status, ").")
  invisible(TRUE)
}

git_run <- function(scripts = character(), knit = character(), add = character(),
                    message = "Results", pull = TRUE, push = TRUE) {
  if (pull) git("pull", "--no-edit")
  for (s in scripts) { cat("\n==== source", s, "\n"); source(s, echo = FALSE) }
  for (k in knit)    { cat("\n==== knit", k, "\n"); rmarkdown::render(k, quiet = TRUE) }
  if (length(add)) {
    git("add", add)
    staged <- system2(git_exe(), c("diff", "--cached", "--quiet"))   # 1 = something staged
    if (identical(as.integer(staged), 0L)) {
      cat("Nothing new to commit.\n")
    } else {
      git("commit", "-m", shQuote(message))
      if (push) git("push")
    }
  }
  invisible(TRUE)
}

# For a script that syncs itself: git_pull() at the top, git_push(paths, message) at the end.
# git_push() commits only the paths given, and only if they changed.
# git_pull(self): pull; if the pull brought new commits and `self` is the calling script,
# source the new version of it and return TRUE (the caller then stops its old copy with
# invokeRestart("abort")). R reads a whole script before running it, so without this a
# script that pulls itself would run the old code once.
git_pull <- function(self = NULL) {
  head <- function() system2(git_exe(), c("rev-parse", "HEAD"), stdout = TRUE)
  before <- head(); git("pull", "--no-edit"); after <- head()
  if (is.null(self) || identical(before, after)) return(invisible(FALSE))
  cat("\n==== code updated (", substr(before, 1, 7), "->", substr(after, 1, 7), "): rerunning", self, "\n")
  source(self, echo = FALSE)
  invisible(TRUE)
}
git_push <- function(add, message) {
  add <- add[file.exists(add)]
  if (!length(add)) return(invisible(FALSE))
  git("add", add)
  staged <- system2(git_exe(), c("diff", "--cached", "--quiet"))
  if (identical(as.integer(staged), 0L)) { cat("Nothing new to commit.\n"); return(invisible(FALSE)) }
  git("commit", "-m", shQuote(message))
  git("pull", "--no-edit")      # merge anything pushed while the script ran (e.g. a code change), then push
  git("push")
}
