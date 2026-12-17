# Run from the checkout with the tested R libraries active. No package is installed or updated.
source("R/setup_plan.R")
source("R/setup_macos.R")
source("R/setup_backends.R")
pl_setup_environment(create = FALSE)
# Record every installed package, even shadowed copies, so a check cannot silently change versions.
inventory <- function() utils::installed.packages(noCache = TRUE)[, c("Package", "Version", "LibPath", "Priority")]
paths <- .libPaths()
before <- inventory()
# Keep the first copy of each package, matching the order used by the worker and launcher.
db <- utils::installed.packages(noCache = TRUE)
db <- db[!duplicated(db[, "Package"]), , drop = FALSE]
versions <- setNames(db[, "Version"], db[, "Package"])
core <- pl_setup_core()
full <- unique(c(core, unlist(pl_setup_package_set("all"), use.names = FALSE)))
# Derive the dependency sets independently from local DESCRIPTION metadata, without contacting repositories.
closure <- function(roots) {
  deps <- tools::package_dependencies(roots, db = db, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  ids <- unique(c(roots, unlist(deps, use.names = FALSE)))
  stopifnot(all(ids %in% names(versions)))
  ids[!db[ids, "Priority"] %in% "base"]
}

# Report each failure so that a missing R planner does not conceal an invalid Python constraint file.
failures <- character()
check <- function(label, expr) {
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
if (file.exists("R/setup_versions.R")) source("R/setup_versions.R")
check_real <- function(roots, count) {
  ids <- closure(roots)
  plan <- pl_version_plan(roots, project = ".")
  # Compare by package name so row order cannot hide a mismatch or an omitted dependency.
  stopifnot(length(ids) == count, "Matrix" %in% ids, is.character(plan$expected),
            !anyDuplicated(names(plan$expected)), setequal(names(plan$expected), ids),
            identical(plan$expected[ids], versions[ids]), is.character(plan$drift), !length(plan$drift))
}
# Derive the actual closure above, then compare against the exact size of the active release.
if (pl_mac_active()) {
  check("Mac Basic matches all 94 pinned dependencies", check_real(core, 94L))
  check("Mac Full matches all 243 pinned dependencies", check_real(full, 243L))
} else {
  check("Core matches all 87 non-base R dependencies, including Matrix", check_real(core, 87L))
  check("Full matches all 277 non-base R dependencies with optional methods", check_real(full, 277L))
}
check("Older and missing transitive dependencies affect only the groups that use them", {
  # Change a copy of the observed versions, never the active package libraries.
  stopifnot("htmltools" %in% setdiff(closure(core), core), "DelayedArray" %in% setdiff(closure(full), closure(core)))
  changed <- rev(versions)
  changed["htmltools"] <- "0.0.1"
  changed <- changed[!names(changed) %in% c("Matrix", "DelayedArray")]
  basic <- pl_version_plan(core, installed = changed)
  all_methods <- pl_version_plan(full, installed = changed)
  absent <- pl_version_plan(core, installed = versions[names(versions) != "htmltools"])
  stopifnot(setequal(absent$drift, "htmltools"), setequal(basic$drift, c("htmltools", "Matrix")),
            setequal(all_methods$drift, c("htmltools", "Matrix", "DelayedArray")),
            identical(basic$expected["Matrix"], versions["Matrix"]),
            identical(all_methods$expected["DelayedArray"], versions["DelayedArray"]))
})
check("Unknown package requests fail and library versions and paths stay unchanged", {
  # Reject the entire mixed request even when one listed package is valid.
  stopifnot(exists("pl_version_plan", mode = "function"))
  invalid <- try(pl_version_plan(c("Matrix", "UnknownPackageOutsideLock")), silent = TRUE)
  stopifnot(inherits(invalid, "try-error"), identical(paths, .libPaths()), identical(before, inventory()))
})
check("Apple Silicon Python 3.9 constraints contain 52 unique exact pins and no external paths", {
  pins <- readLines("tools/requirements-macos-arm64-py39.txt", warn = FALSE)
  # Restrict this release to literal name==version lines. Exclude URLs, shell flags, ranges and file paths.
  stopifnot(length(pins) == 52L, all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*==[0-9]+([.][0-9]+)*$", pins)),
            "celltypist==1.7.1" %in% pins)
  # Python treats case and runs of dots, dashes and underscores as equivalent in package names.
  names_normalized <- gsub("[-_.]+", "-", tolower(sub("==.*", "", pins)))
  stopifnot(!anyDuplicated(names_normalized))
})
if (length(failures)) stop(length(failures), " version checks failed.")
