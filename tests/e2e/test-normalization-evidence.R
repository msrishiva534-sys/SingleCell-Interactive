# From the application root, run Rscript --vanilla tests/e2e/test-normalization-evidence.R.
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
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  # Drive the temporary copy in this browser at a laptop-sized viewport.
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "normalization-evidence", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 120000)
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
  # Require a visible control, not a matching ID hidden in a different tab.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "!!document.getElementById('explore-%s')?.getClientRects().length", id)))
  # Read a single output after completing an action, including a possible server redraw.
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  # Build directed pairs independently from each downloaded edge list. Reversing a link changes its identity.
  edges <- function(reference = NULL) {
    file <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
    paths <- utils::unzip(file, exdir = tempfile("evidence-"))
    data <- read.csv(paths[basename(paths) == "graph_edges.csv"])
    pair <- paste(data$barcode, data$neighbor, sep = "->")
    stopifnot(length(pair) == 400L, !anyDuplicated(pair), all(table(data$barcode) == 5L),
              all(grepl("^bag[0-9]+$", c(data$barcode, data$neighbor))))
    if (!is.null(reference)) {
      # These expected sets depend only on the two complete exports, independent of app comparison helpers.
      expected <- list(retained = intersect(reference, pair), lost = setdiff(reference, pair),
                       gained = setdiff(pair, reference))
      changes <- read.csv(paths[basename(paths) == "normalization_evidence.csv"])
      key <- paste(changes$barcode, changes$neighbor, sep = "->")
      # A set comparison alone would miss an accidental duplicate directed edge.
      check("The aliased evidence contains each directed link once, with the right status",
            !anyDuplicated(key) && setequal(changes$status, names(expected)) &&
              all(vapply(names(expected), function(kind) {
                setequal(key[changes$status == kind], expected[[kind]])
              }, logical(1))))
    }
    pair
  }
  # Start with no previous normalization to compare against.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait_text("context", "80 retained")
  click("fit")
  wait_text("fit_status", "Ready ·", seconds = 120)
  original <- text("fit_status")
  # Match the published small-panel settings and save a real Leiden partition for the seed check.
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs" = 10, "explore-gr_k" = 5, "explore-gr_metric" = "cosine")
  click("gr_build")
  wait_text("gr_status", "cosine · 400 directed links")
  tab("Clusters")
  click("cl_run")
  wait_text("cl_status", "Carried forward")
  partition <- text("cl_status")
  tab("Compare & export")
  check("Before adoption the comparison explains how to start from Normalize",
        visible("ne_body") && grepl("Normalize", text("ne_body"), fixed = TRUE))
  check("No seed control without an adopted pair", !visible("ne_repeat"))
  before <- edges()
  # Preserve the exact fitted panel, graph and resolution while changing the numerical input.
  tab("Normalize")
  label <- "Rare group test 80"
  cell <- "ATGCCAGAACGACT"
  app$set_inputs("explore-rp_change" = "pearson", "explore-rp_name" = label,
                 "explore-bc" = cell, "explore-gene" = "IL7R", wait_ = FALSE)
  app$wait_for_idle()
  click("rp_run")
  wait_text("rp_body", "Neighbor links kept", 120)
  click("rp_apply")
  wait_text("rp_active", label, 90)
  wait_text("fit_status", "Ready ·", 90)
  trial <- text("fit_status")
  tab("Clusters")
  wait_text("cl_status", label, 90)
  tab("Compare & export")
  after <- edges(before)
  shared <- length(intersect(before, after))
  check("The public example exports distinct graphs with matched 80-cell cohorts",
        shared > 0L && shared < length(before) &&
          setequal(sub("->.*", "", before), sub("->.*", "", after)), sprintf("%d / %d", shared, length(before)))
  check("Compare & export has a dedicated normalization evidence panel", visible("ne_body"))
  if (!visible("ne_body")) stop("The comparison panel is absent. Selection, seed, decision and return checks did not run.")
  # Read only the comparison output. The older page also has a generic QC evidence heading.
  wait_text("ne_body", label)
  body <- function() text("ne_body")
  check("The story identifies the question and named trial", grepl("Did this work for my analysis?", body(), fixed = TRUE) &&
          grepl("Pearson", body(), fixed = TRUE))
  # Compare the on-screen numerator and denominator against two independent ZIP downloads.
  ratio <- sprintf("\\b%d\\s*/\\s*%d\\b", shared, length(before))
  check("Directed agreement matches the exported edges", grepl(ratio, body()))
  check("The paired view follows the chosen barcode and gene", grepl(cell, body(), fixed = TRUE) &&
          grepl("IL7R", body(), fixed = TRUE))
  check("The paired view distinguishes lost and gained links", grepl("lost", body(), ignore.case = TRUE) &&
          grepl("gained", body(), ignore.case = TRUE))
  # Follow another measured gene in a different cell and verify the same aggregate pair.
  panel <- read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE)
  other <- setdiff(colnames(panel), cell)[1L]
  app$set_inputs("explore-bc" = other, "explore-gene" = "CD79A", wait_ = FALSE)
  app$wait_for_idle()
  wait_text("ne_body", other)
  check("A gene and barcode change retains the same fitted comparison", grepl("CD79A", body(), fixed = TRUE) &&
          grepl(ratio, body()) && identical(trial, text("fit_status")))
  # A seed rerun is a diagnostic. Trigger it once and ensure the saved analysis stays intact.
  check("A fitted pair offers a repeat-seed check", visible("ne_repeat"))
  click("ne_repeat")
  wait_text("ne_seed", "Same-graph agreement with a second seed", 90)
  check("Seed agreement leaves the fitted comparison intact", identical(trial, text("fit_status")) &&
          grepl(ratio, body()) && identical(after, edges()))
  # Require the story to fit inside its own panel even with the repeat result present.
  check("The evidence panel fits in the viewport without horizontal spill", isTRUE(app$get_js(r"--(
    (() => {
      const el = document.getElementById('explore-ne_body');
      const r = el.getBoundingClientRect();
      return r.width > 0 && r.height > 0 && r.left >= 0 && r.right <= innerWidth + 1 &&
        el.scrollWidth <= el.clientWidth + 1;
    })()
  )--")))
  # The decision is reversible and independent of which normalization is currently being inspected.
  click("ne_accept")
  check("Keep named trial records the decision against this comparison",
        grepl("Trial kept", text("ne_decision"), fixed = TRUE))
  click("ne_defer")
  check("The paired decision can be deferred", grepl("Decision deferred", text("ne_decision"), fixed = TRUE))
  # The QC run can be identical on both sides. The decision must point to the adopted fit itself.
  trial_id <- regmatches(trial, regexpr("fit-[a-f0-9]+", trial))
  check("Deferring records the adopted fit and leaves it active", identical(trial, text("fit_status")) &&
          grepl(label, body(), fixed = TRUE) && grepl("Decision deferred", text("choice"), fixed = TRUE) &&
          length(trial_id) == 1L && grepl(trial_id, text("choice"), fixed = TRUE))
  # Exercise the local return action before checking that graph edits retire comparisons.
  click("ne_previous")
  check("The paired return action restores the parent",
        identical(original, text("fit_status")) && identical(before, edges()) && !visible("ne_previous"))
  if (!identical(original, text("fit_status"))) stop("The local return action did not restore the parent.")
  # Reapply the same transformation under another name to test isolation of decisions and seed results.
  tab("Normalize")
  label <- "Second comparison"
  app$set_inputs("explore-rp_change" = "pearson", "explore-rp_name" = label, wait_ = FALSE)
  app$wait_for_idle()
  click("rp_run")
  wait_text("rp_body", "Neighbor links kept", 120)
  click("rp_apply")
  wait_text("rp_active", label, 90)
  tab("Compare & export")
  wait_text("ne_body", label)
  check("A new comparison starts without earlier decisions or seed results",
        !grepl("Decision deferred", text("ne_decision"), fixed = TRUE) &&
          !grepl("Same-graph agreement with a second seed", text("ne_seed"), fixed = TRUE))
  click("ne_repeat")
  wait_text("ne_seed", "Same-graph agreement with a second seed", 90)
  # A draft k cannot change evidence until it has been applied.
  tab("Neighbors")
  app$set_inputs("explore-gr_k" = 4)
  tab("Compare & export")
  check("Editing a draft graph leaves the applied comparison unchanged", grepl(ratio, body()) &&
          grepl("Same-graph agreement with a second seed", text("ne_seed"), fixed = TRUE))
  tab("Neighbors")
  click("gr_build")
  wait_text("gr_status", "320 directed links", 60)
  tab("Compare & export")
  # The hidden comparison refreshes on entry. Check the reason and the old numbers together.
  wait_text("ne_body", "The paired result needs the original applied graph settings")
  check("A graph change retires stale directed agreement and seed evidence",
        !grepl(ratio, body()) && !visible("ne_repeat") &&
          (!visible("ne_seed") || !grepl("Adjusted Rand", text("ne_seed"), fixed = TRUE)))
  # Return must restore the prior graph and partition, including the prior decision.
  tab("Normalize")
  click("rp_return")
  wait_text("fit_status", original, 90)
  tab("Clusters")
  wait_text("cl_status", partition, 90)
  tab("Compare & export")
  wait_text("ne_body", "Normalize")
  check("Return restores the parent edges and partition", identical(before, edges()) &&
          identical(partition, text("cl_status")) && identical(original, text("fit_status")))
  check("Return retires the child comparison and deferred decision", !grepl(label, body(), fixed = TRUE) &&
          !grepl(ratio, body()) && !visible("ne_repeat") && !grepl("Decision deferred", text("choice"), fixed = TRUE))
  # Fail on any visible Shiny error even if unrelated outputs still contain the expected text.
  check("The comparison renders without Shiny output errors",
        isTRUE(app$get_js("[...document.querySelectorAll('.shiny-output-error')].every(el => !el.getClientRects().length || !el.innerText.trim())")))
  if (length(failures)) stop(sprintf("%d normalization evidence checks failed", length(failures)))
}
run()
