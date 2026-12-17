# Check the distributed product surfaces separately so a stale export can't hide behind a working launcher.
read_text <- function(path) paste(readLines(path, warn = FALSE), collapse = "\n")
checks <- c(
  title = grepl('title = "SingleCell Interactive"', read_text("app.R"), fixed = TRUE),
  wizard = grepl("Set up SingleCell Interactive", read_text("R/setup_ui.R"), fixed = TRUE),
  launcher = grepl("Starting SingleCell Interactive", read_text("run.R"), fixed = TRUE),
  project = file.exists("SingleCell-Interactive.Rproj") && !file.exists("Pencil-Lab.Rproj"),
  classroom = grepl("SINGLECELL INTERACTIVE", read_text("R/mod_learn.R"), fixed = TRUE),
  exports = all(vapply(c("R/mod_learn.R", "R/mod_explore.R"), function(f)
    grepl("singlecell-interactive-", read_text(f), fixed = TRUE), logical(1))),
  manifest = grepl("SingleCell Interactive / Explore", read_text("R/phase_run.R"), fixed = TRUE),
  guide = grepl("SingleCell-Interactive.Rproj", read_text("README.md"), fixed = TRUE)
)
for (key in names(checks)) cat(if (checks[[key]]) "PASS" else "FAIL", key, "\n")
stopifnot(all(checks))

# Model a clean Mac home, then an existing installation, without touching either real location.
source("R/setup_plan.R")
if (identical(Sys.info()[["sysname"]], "Darwin")) {
  base <- tempfile("clean home ")
  dir.create(base)
  original <- path.expand
  path.expand <- function(path) original(sub("^~", base, path))
  Sys.unsetenv(c("PENCIL_RUNTIME", "PENCIL_SETUP_HOME"))
  current <- pl_setup_root()
  stopifnot(grepl("/SingleCellInteractive/runtime-r", current), !dir.exists(current))
  previous <- sub("/SingleCellInteractive/", "/PencilLab/", current)
  dir.create(previous,recursive=TRUE)
  stopifnot(identical(pl_setup_root(),previous))
  dir.create(current,recursive=TRUE)
  stopifnot(identical(pl_setup_root(),current))
  cat("PASS clean storage, legacy fallback and explicit preference for new storage\n")
}
