# Run without the application's packages. A new Mac has only base and recommended R.
source("R/setup_plan.R")
source("R/setup_versions.R")
source("R/setup_macos.R")
source("R/setup_backends.R")
root <- tempfile("empty Mac home ")
Sys.setenv(PENCIL_SETUP_HOME = root)
# Keep the test offline even on an existing installation.
failures <- 0L
check <- function(label, code) {
  tryCatch({force(code); cat("PASS", label, "\n")}, error = function(e) {
    failures <<- failures + 1L
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
empty <- setNames(character(), character())
core <- pl_setup_core()
full <- unique(c(core, unlist(pl_setup_package_set("all"), use.names = FALSE)))
check("Basic resolves on stock R without jsonlite or a compiler", {
  basic <- pl_mac_plan(core, installed = empty)
  stopifnot(length(basic$drift) == 94L, all(basic$records$source == "cran"),
            all(c("Matrix", "jsonlite", "RcppEigen", "data.table") %in% basic$drift),
            !dir.exists(root))
})
check("Full adds the seven optional analysis packages without changing Basic or SingleR", {
  analysis <- unlist(pl_setup_package_set("analysis"), use.names = FALSE)
  stopifnot("DESeq2" %in% analysis)
  add <- c(DESeq2 = "1.54.2", locfit = "1.5-9.12", MAST = "1.40.0", progress = "1.2.3",
           hms = "1.1.4", harmony = "2.0.5", RhpcBLASctl = "0.23-42")
  all <- pl_mac_plan(full, installed = empty)$expected
  prior <- all[setdiff(names(all), names(add))]
  stopifnot(length(prior) == 243L, identical(all[names(add)], add),
            setequal(pl_mac_plan(analysis, installed = prior)$drift, names(add)),
            !length(pl_mac_plan(core, installed = prior)$drift),
            !length(pl_mac_plan(unlist(pl_setup_package_set("singler")), installed = prior)$drift),
            "locfit" %in% names(pl_mac_plan("DESeq2", installed = empty)$expected),
            all(c("hms","progress") %in% names(pl_mac_plan("MAST",installed=empty)$expected)),
            "RhpcBLASctl" %in% names(pl_mac_plan("harmony",installed=empty)$expected))
})
check("Full uses one release and a complete, pinned dependency graph", {
  all <- pl_mac_plan(full, installed = empty)
  stopifnot(length(all$expected) == 250L, identical(all$bioc, "3.24"),
            setequal(all$records$package[all$records$source == "univ"], c("alabaster.base", "UCSC.utils")),
            identical(all$records$package[all$records$source == "data"], "celldex"),
            length(pl_mac_plan(core, installed = all$expected)$drift) == 0L)
  # Changing a single transitive package must cause a repair only where required.
  altered <- all$expected
  altered["DelayedArray"] <- "0.0.0"
  stopifnot(!length(pl_mac_plan(core, installed = altered)$drift),
            identical(pl_mac_plan(full, installed = altered)$drift, "DelayedArray"),
            inherits(try(pl_mac_plan("unknown", installed = empty), silent = TRUE), "try-error"))
})
check("A damaged package cannot reach the private library", {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  target <- pl_mac_plan("Matrix", installed = empty)$records
  broken <- function(url, destfile, ...) {
    for (path in destfile) writeLines("corrupt", path)
    0L
  }
  result <- try(pl_mac_fetch(target, root, download = broken), silent = TRUE)
  stopifnot(inherits(result, "try-error"), grepl("SHA-256", result, fixed = TRUE),
            !dir.exists(pl_mac_library()))
})
check("Verify only never installs, writes a marker or silently accepts version drift", {
  dir.create(pl_mac_library(), recursive = TRUE)
  before <- list.files(root, recursive = TRUE, all.files = TRUE)
  result <- try(pl_match_versions(core, check_only = TRUE), silent = TRUE)
  stopifnot(inherits(result, "try-error"), grepl("Version differences", result),
            identical(before, list.files(root, recursive = TRUE, all.files = TRUE)), pl_setup_first())
})
check("Loaded packages must match the private library on disk", {
  local({
    # Simulate RStudio loading a different Matrix version before the launcher runs.
    source("R/setup_versions.R", local = TRUE)
    pl_version_plan <- function(...) list(expected = c(Matrix = "1.7-8"), drift = character())
    loadedNamespaces <- function() "Matrix"
    getNamespaceVersion <- function(p) "1.7-6"
    mismatch <- try(pl_match_versions("Matrix", check_only = TRUE), silent = TRUE)
    stopifnot(inherits(mismatch, "try-error"), grepl("Restart R", mismatch, fixed = TRUE))
  })
})
check("A dead bootstrap lock can be recovered before ps is installed", {
  lock <- file.path(root, "setup.lock")
  dir.create(lock)
  writeLines("2147483647", file.path(lock, "pid"))
  # Signal zero checks for a process without stopping it.
  release <- pl_setup_acquire(root)
  stopifnot(inherits(try(pl_setup_acquire(root), silent = TRUE), "try-error"))
  release()
  stopifnot(!dir.exists(lock))
})
check("An interrupted package swap restores every previous copy", {
  folders <- file.path(root, c("staged", "live", "saved"))
  for (dir in folders) dir.create(dir)
  for (pkg in c("first", "second")) {
    dir.create(file.path(folders[2], pkg))
    writeLines("old", file.path(folders[2], pkg, "version"))
  }
  # Deliberately omit the second package so the second rename fails.
  dir.create(file.path(folders[1], "first"))
  result <- suppressWarnings(try(pl_mac_publish(c("first","second"), folders[1], folders[2], folders[3]),
                                 silent = TRUE))
  stopifnot(inherits(result, "try-error"))
  for (pkg in c("first", "second"))
    stopifnot(identical(readLines(file.path(folders[2], pkg, "version")), "old"))
})
unlink(root, recursive = TRUE)
if (failures) stop(failures," clean-Mac checks failed")
