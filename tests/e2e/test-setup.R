# Run from SingleCell Interactive with Rscript --vanilla tests/e2e/test-setup.R.
# Only the Basic action runs. Full and Custom are previews using a fresh local demo folder.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
run <- function() {
  # Isolate the Shiny worker, optional references and examples from the user's real cache.
  root <- tempfile("pencil setup ")
  appdir <- file.path(root, "app")
  demos <- file.path(root, "examples")
  cache <- file.path(root, "cache")
  home <- file.path(root, "setup")
  packages <- file.path(root, "library")
  stopifnot(dir.create(appdir, recursive = TRUE), dir.create(demos), dir.create(cache), dir.create(packages))
  stopifnot(all(file.copy(c("app.R", "run.R", "renv.lock", "R", "www", "data", "tools"), appdir, recursive = TRUE)))
  # Set up the same core library as run.R before launching the isolated Shiny worker.
  source("tests/helpers/setup-home.R", local = TRUE)
  fixture <- setup_test_library(home)
  Sys.unsetenv(c("PENCIL_CELLTYPIST_PYTHON", "PENCIL_CELLTYPIST_MODELS", "PENCIL_RUNTIME",
                 "GYPSUM_CACHE_DIR", "CELLTYPIST_FOLDER"))
  # Allow reading installed dependencies. Redirect new installations and caches into the disposable root.
  Sys.setenv(PENCIL_DEMO_DIR = demos, PENCIL_CACHE = cache, PENCIL_SETUP_HOME = home,
             R_LIBS_USER = packages, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  # Basic must work offline. Refuse external proxy-aware HTTP requests while preserving local Shiny.
  blocked <- "http://127.0.0.1:1"
  Sys.setenv(http_proxy = blocked, https_proxy = blocked, HTTP_PROXY = blocked, HTTPS_PROXY = blocked,
             NO_PROXY = "127.0.0.1,localhost")
  # Keep the browser and worker alive only for this test case, including on failure.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(appdir, name = "setup", width = 1366, height = 920,
                                   load_timeout = 90000, timeout = 120000)
  on.exit(app$stop(), add = TRUE, after = FALSE)
  check <- function(label, ok) {
    if (!isTRUE(ok)) stop("FAIL ", label)
    cat("PASS", label, "\n")
  }
  check("A new user can open Setup from the main navigation",
        app$get_js("!!document.querySelector('#top a[data-value=setup]')"))
  # Check actual displayed values, including asynchronously completed work.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id))
  wait <- function(id, expected) {
    limit <- Sys.time() + 90
    while (!grepl(expected, text(id), fixed = TRUE)) {
      if (Sys.time() > limit) stop("Expected ", expected, " in ", id, ". Found ", text(id))
      Sys.sleep(0.2)
    }
  }
  change <- function(...) {
    app$set_inputs(..., wait_ = FALSE)
    app$wait_for_idle()
  }
  click <- function(id) {
    app$click(id, wait_ = FALSE)
    app$wait_for_idle()
  }
  # Check all optional storage roots, including dotfiles, after preview and execution.
  marker <- file.path(home, "setup-v1.txt")
  empty <- function() {
    files <- list.files(c(demos, cache, packages, home), recursive = TRUE, all.files = TRUE, full.names = TRUE)
    # Only the completion marker may be added. No baseline file may disappear.
    setequal(setdiff(files, marker), fixture$files)
  }
  optional <- function() grepl("SingleR|CellTypist", text("setup-plan"))
  change(top = "explore")
  click("explore-pbmc")
  wait("explore-context", "80 retained")
  # Choose another barcode so a silent return to the first PBMC cannot pass this test.
  barcode <- colnames(read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE))[2]
  change("explore-bc" = barcode)
  wait("explore-context", barcode)
  before <- text("explore-context")
  change(top = "setup")
  wait("setup-status", "Choose")
  click("setup-storage_scan")
  wait("setup-storage_report", "Storage is protected")
  check("Storage review preserves external libraries and custom data locations", empty())
  report <- text("setup-inventory")
  check("Core packages are present while references and models are missing",
        grepl("Core R packages · Installed", report, fixed = TRUE) &&
          grepl("SingleR · Missing", report, fixed = TRUE) && grepl("CellTypist · Missing", report, fixed = TRUE))
  check("Basic starts with no optional branches or examples selected",
        identical(app$get_value(input = "setup-mode"), "basic") && !optional() &&
          !length(app$get_value(input = "setup-demos")))
  change("setup-mode" = "full")
  check("The Full preview lists both typing methods",
        grepl("SingleR", text("setup-plan")) && grepl("CellTypist", text("setup-plan")) &&
          grepl("Analysis methods", text("setup-plan")) && !length(app$get_value(input = "setup-demos")))
  change("setup-mode" = "custom")
  change("setup-groups" = "singler", "setup-demos" = "protein")
  plan <- text("setup-plan")
  check("Custom includes only the requested typing branch and discloses download size",
        grepl("SingleR", plan) && !grepl("CellTypist", plan) && grepl("[0-9] *[MG]B", plan))
  change("setup-groups" = "celltypist", "setup-demos" = c("protein", "baron", "pdc101"))
  check("Preview changes follow the new selection",
        !grepl("SingleR", text("setup-plan")) && grepl("CellTypist", text("setup-plan")) &&
          grepl("53.2 MB", text("setup-plan"), fixed = TRUE))
  check("Previews install nothing and cannot mark setup complete", !file.exists(marker) && empty())
  # Explicitly clear optional data before executing the only real setup in this test.
  app$run_js("document.querySelectorAll('#setup-demos input:checked').forEach(e => e.click())")
  app$wait_for_idle()
  change("setup-mode" = "basic")
  check("Basic ignores previous Custom selections", !optional() && !length(app$get_value(input = "setup-demos")))
  click("setup-start")
  wait("setup-status", "Setup complete")
  check("Basic writes the local completion marker without installing extras",
        file.exists(marker) && identical(readLines(marker), c("Setup v1", "core")) && empty())
  # The completed Basic result cannot describe a newly previewed Full installation.
  change("setup-mode" = "full")
  check("Changing tools cannot label an unrun Full plan complete",
        !grepl("Setup complete", text("setup-status"), fixed = TRUE))
  change("setup-mode" = "basic", "setup-demos" = "protein")
  click("setup-verify")
  wait("setup-status", "attention")
  check("Verify reports a missing example without downloading it",
        grepl("Not installed", text("setup-details"), fixed = TRUE) && empty())
  app$run_js("document.querySelector('#setup-demos input:checked').click()")
  app$wait_for_idle()
  check("A new plan hides the previous verification error",
        !grepl("attention", text("setup-status")) && !grepl("Not installed", text("setup-details"), fixed = TRUE))
  click("setup-verify")
  wait("setup-status", "Verification complete")
  check("Verification leaves all optional libraries, examples and caches empty", empty())
  click("setup-continue")
  wait("explore-context", barcode)
  check("Setup and verification preserve the current PBMC and selected barcode",
        identical(before, text("explore-context")) && identical(barcode, app$get_value(input = "explore-bc")))
  check("No optional example appears installed",
        app$get_js("(() => { const e = document.getElementById('explore-demo_id');
           const choices = Object.keys(e?.selectize?.options || {});
           return !choices.some(x => ['baron', 'pdc101', 'pdc101_0', 'pdc101_1', 'protein'].includes(x)); })()"))
  fixture$verify()  # A file at an unchanged path could still have different contents.
}
run()
