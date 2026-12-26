# From the app root with shinytest2, chromote and Chrome installed
# Rscript --vanilla tests/e2e/test-parent-restore.R
# This checks browser state on public counts with simulated artifact results.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")

# Use a disposable app so the worker override can never reach a normal app session.
test_app <- function() {
  copy <- tempfile("restore-app-")
  stopifnot(dir.create(copy))
  files <- c("app.R", "tools/phase_worker.R", "data/examples/pbmc_small.tsv.gz",
             list.files("R", pattern = "[.]R$", full.names = TRUE),
             list.files("www", pattern = "[.](js|css)$", full.names = TRUE),
             list.files("data/classroom", pattern = "[.](csv|gz)$", full.names = TRUE, recursive = TRUE))
  for (folder in unique(dirname(files)))
    dir.create(file.path(copy, folder), recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(files, file.path(copy, files))))
  # app.R sources R files alphabetically. Install the mock last in this copy only.
  stopifnot(file.copy("tests/helpers/mock-artifacts.R", file.path(copy, "R", "zz_test_backend.R")))
  copy
}

run <- function() {
  copy <- test_app()
  Sys.setenv(PENCIL_CACHE = file.path(copy, "cache"))
  # Chromote discovers the browser and creates a fresh temporary profile.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "restore-branches", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 30000)
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # Inspect rendered controls and text, including values sent back by the browser.
  js <- function(expr) app$get_js(expr, timeout = 7000)
  text <- function(id) js(sprintf("document.getElementById('explore-%s')?.textContent?.replace(/\\s+/g,' ').trim() || ''", id))
  getv <- function(id) js(sprintf("document.getElementById('explore-%s')?.value || ''", id))
  idle <- function() app$wait_for_idle(timeout = 30000)
  # Wait for dynamic UI elements and background jobs with a bounded deadline.
  wait_until <- function(expr, seconds = 12) {
    until <- Sys.time() + seconds
    repeat {
      if (isTRUE(js(expr))) return(invisible(TRUE))
      if (Sys.time() > until) stop("Timed out waiting for ", expr, " in ", text("context"))
      Sys.sleep(.12)
    }
  }
  present <- function(id) wait_until(sprintf("!!document.getElementById('explore-%s')?.getClientRects().length", id))
  click <- function(id) {
    present(id)
    app$click(paste0("explore-", id))
    idle()
  }
  tab <- function(x) { app$set_inputs("explore-pill" = x); idle() }
  # Cell typing redraws its tabs on return. Open the visible tab and require a usable Undo button.
  open_history <- function() {
    link <- "document.querySelector(\"#explore-ct_body:not(.recalculating) #explore-ct_view a[data-value='Review & history']\")"
    wait_until(paste0("!!", link, "?.getClientRects().length"), 30)
    app$run_js(paste0(link, ".click()"))
    wait_until("!!document.querySelector('#explore-ct_review_ui:not(.recalculating) #explore-rv_undo')?.getClientRects().length", 30)
  }
  # Use Selectize for searchable inputs. Plain controls need a bubbling change event.
  val <- function(id, x) {
    app$run_js(sprintf("(function(){
      const e = document.getElementById('explore-%s'), value = %s;
      if (e.selectize) e.selectize.setValue(value);
      else { e.value = value; e.dispatchEvent(new Event('change', {bubbles:true})); }
    })()", id, jsonlite::toJSON(x, auto_unbox = TRUE)))
    Sys.sleep(.32)
    idle()
  }
  fit <- function() {
    click("fit")
    # Only completed fits say "Ready ·". An unfitted run says "Ready to run".
    wait_until("document.getElementById('explore-fit_status')?.textContent.includes('Ready ·')", 40)
  }
  # Report independent discrepancies together and fail the process at the end.
  failures <- character()
  check <- function(label, condition) {
    ok <- isTRUE(condition)
    cat(if (ok) "PASS" else "FAIL", label, "\n")
    if (!ok) failures <<- c(failures, label)
  }

  # The manual keep conflicts with the simulated doublet call below.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait_until("document.getElementById('explore-context').textContent.includes('80 retained')")
  val("gene", "GP9")
  val("bc", "ATCATCTGACACCA")
  check("selected GP9 and reference barcode", grepl("GP9", text("context")) && grepl("ATCATCTGACACCA", text("context")))
  tab("Quality control")
  app$run_js("document.getElementById('explore-include').closest('details').open = true")
  val("why", "Browser reviewed keep")
  click("include")
  click("lock")
  # Record the parent run, locked reference and original per-cell arithmetic.
  parent <- text("context")
  baseline <- text("ref_info")
  tab("Trace a gene")
  trace0 <- text("g_back")
  check("GP9 observed 3 of 168", grepl("3 of 168", trace0))
  fit()
  # A separate cell typing decision must survive both return paths and remain undoable.
  tab("Cell typing")
  app$set_inputs("explore-ct_view" = "Selected cell")
  idle()
  present("rv_reason_cell")
  val("rv_status_cell", "edited")
  val("rv_reason_cell", "Original reviewer")
  click("rv_apply_cell")
  open_history()
  check("parent review saved", grepl("Original reviewer", text("ct_review_ui")))

  for (kind in c("exclusion", "correction")) {
    cat("Testing", kind, "\n")
    # The correction preview needs a current graph and partition after the first return.
    if (kind == "correction") {
      fit()
      tab("Neighbors")
      val("gr_npcs", "10")
      val("gr_k", "5")
      click("gr_build")
      wait_until("document.getElementById('explore-gr_status')?.textContent.includes('Ready')")
      tab("Clusters")
      click("cl_run")
      wait_until("document.getElementById('explore-cl_status')?.textContent.includes('Carried forward')")
    }
    # Run the production preview, name the child and adopt it through the UI.
    tab("Artifacts")
    if (kind == "exclusion") {
      app$set_inputs("explore-ar_view" = "Doublets")
      idle()
      click("db_run")
      present("db_name")
      val("db_name", "Browser exclusion")
      click("db_adopt")
    } else {
      app$set_inputs("explore-ar_view" = "Ambient RNA")
      idle()
      click("am_decontx")
      present("am_name")
      val("am_name", "Browser correction")
      click("am_adopt")
    }
    present("ar_restore")
    check("child status and visible return link", grepl(paste("Browser", kind), text("ar_child")))
    check("QC controls hidden", js("!document.getElementById('explore-raw_ok').getClientRects().length"))
    tab("Trace a gene")
    # Exclusion changes membership. Correction changes the count and its denominator.
    if (kind == "exclusion") {
      check("80 to 79 and flagged cell excluded", grepl("79 retained", text("context")) &&
              grepl("no normalized value", text("g_back")))
    } else {
      check("80 retained, estimated GP9 2 of 167", grepl("80 retained", text("context")) &&
              grepl("2 of 167", text("g_back")) && grepl("DecontX", text("g_back")))
    }
    # Challenge restoration with different settings, selected IDs and a fitted child.
    app$run_js("document.getElementById('explore-npc').closest('details').open = true")
    val("target_fixed", "5000")
    val("npc", "8")
    val("bc", "ATGCCAGAACGACT")
    val("gene", "IL7R")
    check("child target, PCs and selection changed", grepl("IL7R", text("context")) &&
            getv("bc") == "ATGCCAGAACGACT" && getv("npc") == "8" && getv("target_fixed") == "5000")
    fit()
    tab("Compare & export")
    click("export_ids")
    check("private option enabled on child", js("document.getElementById('explore-export_ids').checked"))

    # Restore while viewing a different tab and wait for the browser's control updates.
    click("ar_restore")
    Sys.sleep(.8)
    idle()
    check("same 80, run ID, GP9 and reference barcode", identical(parent, text("context")))
    check("parent lock, target and PCs", identical(text("ref_info"), baseline) &&
            getv("target_fixed") == "10000" && getv("npc") == "30")
    check("discard child fit and private export flag", !grepl("Ready ·", text("fit_status")) &&
            js("!document.getElementById('explore-export_ids').checked"))
    check("return link gone, QC re-enabled", js("!document.getElementById('explore-ar_restore') &&
            !!document.getElementById('explore-raw_ok').getClientRects().length"))
    tab("Trace a gene")
    check("original GP9 arithmetic restored", identical(text("g_back"), trace0))
    tab("Cell typing")
    open_history()
    check("original reviewer restored", grepl("Original reviewer", text("ct_review_ui")))
  }
  click("rv_undo")
  wait_until("document.getElementById('explore-ct_review_ui')?.innerText.includes('No edits yet')")
  check("undo after both returns", grepl("No edits yet", text("ct_review_ui")))
  check("no visible Shiny output errors", js("!Array.from(document.querySelectorAll('.shiny-output-error'))
    .some(e => e.getClientRects().length && !e.classList.contains('shiny-output-error-validation'))"))
  logs <- app$get_logs()
  check("no Shiny errors", !any(logs$level %in% "error") && !any(grepl("Error in", logs$message)))
  if (length(failures)) stop("Failed checks include ", paste(failures, collapse = ", "))
}
run()
