# Executed by test-dmg.sh inside the copied app with a new HOME and its bundled R.
stopifnot(identical(R.home(), normalizePath("../runtime")))
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
root <- pl_setup_environment()
stopifnot(pl_mac_active(), startsWith(root, path.expand("~")),
          all(startsWith(.libPaths(), root) | startsWith(.libPaths(), R.home())))
# A native startup should install the packages, leaving the first choice to the user.
stopifnot(pl_setup_first(), !length(pl_mac_plan(pl_setup_core())$drift))
full <- identical(commandArgs(TRUE), "--full")
plan <- if (full) pl_setup_plan("full", demos = names(pl_demo_catalog())) else pl_setup_plan("basic")
# Exercise the same worker boundary as the wizard. Any failed or skipped step fails the test.
worker <- function(verify) {
  result <- callr::r(pl_setup_worker, list(getwd(), plan, verify, tempfile()), libpath = .libPaths())
  if (!result$ok) stop(paste(names(result$errors), result$errors, collapse = "\n"))
  stopifnot(setequal(names(result$results), plan$steps))
  if (full) {
    details <- paste(result$results, collapse = "\n")
    stopifnot(sum(gregexpr("PBMC, 80 cells", details, fixed = TRUE)[[1]] > 0) == 6L,
              sum(gregexpr("SHA-256 verified", details, fixed = TRUE)[[1]] > 0) == 3L)
  }
}
worker(FALSE)
# Verify even transitive dependencies in the new home, independent of loaded namespaces.
packages <- pl_setup_core()
if (full) packages <- unique(c(packages, unlist(pl_setup_package_set("all"), use.names = FALSE)))
installed <- pl_mac_plan(packages)
stopifnot(!length(installed$drift), length(installed$expected) == if (full) 250L else 94L)
if (full) stopifnot(all(c("edgeR", "DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl") %in% names(installed$expected)))
cat("PASS", length(installed$expected), "pinned packages in the private library\n")
stopifnot(!pl_setup_first(), !dir.exists(file.path(root, "setup.lock")))
# A separate R process must resolve the same bundled runtime.
stopifnot(identical(callr::r(function() R.home()), R.home()))
blocked <- "http://127.0.0.1:1"
Sys.setenv(http_proxy = blocked, https_proxy = blocked,
           NO_PROXY = "127.0.0.1,localhost", no_proxy = "127.0.0.1,localhost")
Sys.unsetenv("SCI_RELEASE_DIR")
worker(TRUE)
cat("PASS", plan$mode, "worker, completion marker and local verification\n")
