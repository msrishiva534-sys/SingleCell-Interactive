# From the application root, run Rscript --vanilla tests/e2e/test-normalization.R.
# These are browser regression expectations for the bundled panel, not accuracy scores.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")

# Keep browser artifacts and worker files out of the application checkout.
run <- function() {
  copy <- tempfile("normalization-browser-")
  stopifnot(dir.create(copy))
  # Copy the production app and its fixtures without replacing any worker or method.
  stopifnot(all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  # Start a private headless Chrome profile and always close it, even on timeout.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking")))
  on.exit(browser$close())
  # Drive the temporary copy in this browser at a laptop-sized viewport.
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "normalization", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 30000)
  # Stop the app before Chrome so a failing assertion cannot leave a server running.
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # Read what the browser rendered, reducing runs of whitespace around formatted numbers.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id))
  # A background PCA can outlast a button click. Wait for its actual completion message.
  wait_text <- function(id, expected, seconds = 30) {
    deadline <- Sys.time() + seconds
    repeat {
      value <- text(id)
      if (grepl(expected, value, fixed = TRUE)) return(invisible(TRUE))
      if (Sys.time() >= deadline) stop("Expected ", expected, " in ", id, ", observed ", value)
      Sys.sleep(0.15)
    }
  }
  # Report independent problems together, then return a nonzero exit status for any failure.
  failures <- character()
  check <- function(label, ok, detail = "") {
    if (!isTRUE(ok)) failures <<- c(failures, label)
    cat(if (isTRUE(ok)) "PASS" else "FAIL", label, detail, "\n")
  }
  # Switching tabs resumes suspended Shiny outputs, so wait before reading their contents.
  tab <- function(name) {
    app$set_inputs("explore-pill" = name)
    app$wait_for_idle()
  }
  # Assert that the comparison output itself is mounted on the visible tab.
  models <- function() {
    tab("Counts & models")
    stopifnot(isTRUE(app$get_js("!!document.getElementById('explore-rp_run')?.getClientRects().length")))
  }
  # Exercise the real comparison button and inspect its rendered result after the app settles.
  preview <- function(change) {
    # Re-selecting the current option need not emit a new output. Wait for idle in either case.
    app$set_inputs("explore-rp_change" = change, wait_ = FALSE)
    app$wait_for_idle()
    app$click("explore-rp_run", wait_ = FALSE)
    app$wait_for_idle()
    text("rp_body")
  }
  # Detect the results table separately from any instruction or stale-preview warning.
  has_result <- function(value) grepl("Neighbor links kept", value, fixed = TRUE)

  # Fit 30 components on all 80 public cells with the initial fixed target of 10,000.
  app$set_inputs(top = "explore")
  app$click("explore-pbmc")
  wait_text("context", "80 retained")
  app$click("explore-fit", wait_ = FALSE)
  wait_text("fit_status", "Ready ·", seconds = 120)
  stopifnot(grepl("30 PCs", text("fit_status"), fixed = TRUE))
  # Without a committed graph, the UI must explain how to get a meaningful reference.
  models()
  first <- preview("target_median")
  status <- text("rp_status")
  check("Missing baseline prompts a graph build", !has_result(first) &&
          grepl("Build", status, fixed = TRUE) && grepl("graph", status, fixed = TRUE))

  # Independent base-R prcomp and dist calculations give these directed intersections.
  # Each cell contributes five outgoing links. Reciprocal links count in both directions.
  expected <- c(euclidean = 312L, cosine = 327L)
  for (metric in names(expected)) {
    tab("Neighbors")
    # Keep graph size fixed. Switch only the distance rule on the second pass.
    app$set_inputs("explore-gr_npcs" = 10, "explore-gr_k" = 5, "explore-gr_metric" = metric)
    if (metric == "cosine") {
      # A pending choice must leave the previous graph and its visible result intact.
      wait_text("gr_status", "Settings edited")
      models()
      check("Unapplied metric edit keeps the prior comparison", identical(text("rp_body"), before))
      tab("Neighbors")
    }
    # Commit the settings and confirm that the browser reports the intended reference.
    app$click("explore-gr_build")
    wait_text("gr_status", paste(metric, "· 400 directed links"))
    stopifnot(grepl("10 PCs · k = 5", text("gr_status"), fixed = TRUE))
    models()
    if (metric == "cosine") {
      # A newly built graph retires its predecessor's comparison even with identical cells.
      check("Built metric change hides the prior result", !has_result(text("rp_body")))
    }
    # The displayed numerator must come from the correct metric and 10-PC graph.
    before <- preview("target_median")
    agreement <- sprintf("%d / 400", expected[[metric]])
    check(paste(metric, "median-target agreement", agreement), has_result(before) &&
            grepl(agreement, before, fixed = TRUE) && grepl(metric, before, fixed = TRUE),
          if (!grepl(agreement, before, fixed = TRUE)) substr(before, 1, 180) else "")
  }

  # The initial cell loses a neighbor in the cosine trial. Save its button before the redraw.
  barcode <- function() app$get_js("document.getElementById('explore-bc').value")
  source_cell <- barcode()
  stopifnot(identical(source_cell, "ATGCCAGAACGACT"))
  # Capture the exact source and trial carried by this button, then click the real element.
  app$run_js(r"--(
    (() => {
      const button = document.querySelector('#explore-rp_body [data-pl-pick]');
      if (!button) throw new Error('Missing neighbor button on the cosine trial');
      const parent = button.closest('[data-pl-trial]');
      window.previousPick = {id: button.dataset.id, trial: parent?.dataset.plTrial,
                             cell: parent?.dataset.plCell};
      button.click();
    })();
  )--")
  app$wait_for_idle()
  # A click from the visible trial should update the global barcode selector.
  destination <- app$get_js("window.previousPick.id")
  check("Current neighbor button selects its cell", !identical(destination, source_cell) &&
          identical(barcode(), destination))
  # Return to the same source cell so its identity alone cannot reject a retired trial.
  app$set_inputs("explore-bc" = source_cell)
  app$wait_for_idle()
  stopifnot(identical(barcode(), source_cell))

  # Check the actual chooser so an unavailable comparison cannot pass via a synthetic input.
  offered <- app$get_js("!!document.getElementById('explore-rp_change').selectize?.options?.target_fixed")
  if (isTRUE(offered)) {
    # Refit at the original target. Every directed link must survive on this fixed panel.
    same <- preview("target_fixed")
    check("Same target keeps 400 / 400 links", has_result(same) &&
            grepl("400 / 400", same, fixed = TRUE) && grepl("cosine", same, fixed = TRUE))
    # Re-deliver the old event with a fresh nonce after the repeat control has replaced it.
    app$run_js(r"--(
      Shiny.setInputValue('explore-rp_pick', {...window.previousPick, nonce: Math.random()},
                          {priority: 'event'});
    )--")
    app$wait_for_idle()
    # Require real provenance as well as an unchanged selection to avoid a vacuous pass.
    check("Retired neighbor button cannot change the selected cell",
          isTRUE(app$get_js("!!previousPick.trial && !!previousPick.cell")) &&
            identical(barcode(), source_cell))
  } else check("Same-target control is available", FALSE)
  # Confirm the target edit reached the server before inspecting the outdated preview.
  app$set_inputs("explore-target_fixed" = 5000)
  wait_text("fit_status", "Outdated")
  check("Changing the active target hides the comparison", !has_result(text("rp_body")))

  # FAM138A and GYPC are measured features of the public 10x PBMC 1k example.
  # Exercise the actual rendered charts while switching to an absent gene and back.
  app$click("explore-pbmc1k")
  wait_text("context", "1,064 retained", seconds = 90)
  app$click("explore-fit", wait_ = FALSE)
  wait_text("fit_status", "Ready ·", seconds = 120)
  tab("Counts & models")
  select_gene <- function(id, symbol) {
    # Search the server-side selector, including genes outside its first 1,000 choices.
    selector <- "document.getElementById('explore-gene').selectize"
    app$run_js(sprintf("%s.onSearchChange('%s')", selector, symbol))
    app$wait_for_js(sprintf("!!%s.options['%s']", selector, id))
    app$set_inputs("explore-gene" = id, "explore-md_fit_theta" = TRUE)
    wait_text("md_body", symbol)
    app$wait_for_idle()
  }
  drawn <- function(id) isTRUE(app$get_js(sprintf(
    "document.querySelector('#explore-%s img')?.naturalWidth > 0", id)))
  select_gene("ENSG00000136732", "GYPC")
  check("GYPC residual graph renders", drawn("md_resid"))
  select_gene("ENSG00000237613", "FAM138A")
  zero <- text("md_body")
  check("FAM138A has no residuals and retains a count plot",
        drawn("md_freq") && !drawn("md_resid") && grepl("undefined", zero) &&
          !grepl("Error|ylim|no extra spread", zero), substr(zero, 1, 240))
  select_gene("ENSG00000136732", "GYPC")
  check("switching back to GYPC restores both graphs", drawn("md_resid") && drawn("md_freq"))

  # Surface every failed browser check in the test process exit code.
  if (length(failures)) stop(sprintf("%d normalization browser checks failed", length(failures)))
}

# Run in a fresh app session every time this script is invoked.
run()
