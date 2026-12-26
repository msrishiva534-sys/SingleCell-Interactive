# From the application root, run Rscript --vanilla tests/e2e/test-normalization-switch.R.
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
  app <- shinytest2::AppDriver$new(copy, name = "normalization-switch", width = 1366, height = 920,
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
  # Require a visible control, not a matching ID hidden in a different tab.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "!!document.getElementById('explore-%s')?.getClientRects().length", id)))
  # Read a single output after completing an action, including a possible server redraw.
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  # Begin on the public 80-cell example and keep a reference to its original fit.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait_text("context", "80 retained")
  click("fit")
  wait_text("fit_status", "Ready ·", seconds = 120)
  original <- text("fit_status")
  # Apply a nondefault graph to detect hidden resets to the 30-PC / 15-neighbor defaults.
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs" = 10, "explore-gr_k" = 5, "explore-gr_metric" = "cosine")
  click("gr_build")
  wait_text("gr_status", "cosine · 400 directed links")

  # Preview must be reachable from Normalize, then the same trial must appear in Counts & models.
  tab("Normalize")
  check("Normalize offers a preview", visible("rp_run"))
  if (!visible("rp_run")) {
    # Report downstream controls absent from the old UI without claiming those actions ran.
    check("Normalize offers a name and adoption action", visible("rp_name") && visible("rp_apply"))
    check("Normalize identifies the active method", nzchar(text("rp_active")))
    stop("Cannot preview from Normalize. Adoption, maps, export and return were not run.")
  }
  # Follow the actual square-root option from a log fit into PCA and back before testing Pearson.
  app$set_inputs("explore-rp_change" = "freeman_tukey", "explore-rp_name" = "Root trial")
  click("rp_run")
  wait_text("rp_body", "Neighbor links kept")
  check("Square-root preview retains the log fit and uses the chosen metric",
        identical(original, text("fit_status")) && grepl("Freeman", text("rp_body")) &&
          grepl("cosine", text("rp_body")))
  click("rp_apply")
  wait_text("rp_active", "Root trial", seconds = 90)
  tab("PCA")
  wait_text("p1_body", "Freeman")
  check("Full PCA uses the named square-root trial", !identical(original, text("fit_status")))
  tab("Normalize")
  click("rp_return")
  wait_text("fit_status", original, seconds = 90)
  check("Returning restores log normalization", grepl("Fixed-target log", text("rp_active")))
  # Use the signed residual trial while preserving the input counts and graph settings.
  app$set_inputs("explore-rp_change" = "pearson", wait_ = FALSE)
  app$wait_for_idle()
  click("rp_run")
  check("Preview preserves the current fit", identical(original, text("fit_status")))
  tab("Counts & models")
  wait_text("rp_body", "Neighbor links kept")
  check("Shared preview reports Pearson and the applied metric",
        grepl("Pearson", text("rp_body")) && grepl("cosine", text("rp_body")))
  # Name the exact trial from the primary chooser and make it the active analysis.
  tab("Normalize")
  label <- "Notebook trial 80"                             # Keep the name distinct from the method displayed beside it.
  app$set_inputs("explore-rp_name" = label, wait_ = FALSE)
  app$wait_for_idle()
  click("rp_apply")
  wait_text("rp_active", label, seconds = 90)
  wait_text("fit_status", "Ready ·", seconds = 90)
  check("Named trial changes the fit and reports its method",
        !identical(text("fit_status"), original) && grepl("Pearson", text("rp_active")))
  # The full PCA display should trace the signed layer, not the previous log fit.
  tab("PCA")
  wait_text("p1_body", "Pearson")
  check("PCA reports Pearson residuals", grepl("Pearson", text("p1_body")))
  # The adopted graph should already be available, without requiring a second graph build.
  tab("Neighbors")
  wait_text("gr_status", "cosine · 400 directed links")
  check("Adopted graph keeps the 10-PC and 5-neighbor settings",
        grepl("10 PCs · k = 5", text("gr_status"), fixed = TRUE))
  # Adoption itself should fit both maps. A second click here could conceal a missing layout.
  tab("UMAP")
  wait_text("um_status", "Ready ·", seconds = 120)
  check("Map identifies the named analysis and method",
        grepl(label, text("um_status"), fixed = TRUE) && grepl("Pearson", text("um_status")))
  # Leiden must already have been run from the graph, independently of the displayed map.
  tab("Clusters")
  wait_text("cl_status", "Carried forward", seconds = 90)
  check("Clusters identify the adopted analysis", grepl(label, text("cl_status"), fixed = TRUE))

  # Marker ranking needs a nonnegative expression layer. Detection always goes back to counts.
  wait_text("cl_marker_head", "Observed detection")
  check("Marker summaries state the log expression layer and observed count source",
        grepl("log1p", text("cl_marker_head")) && grepl("imported counts", text("cl_marker_head")))
  # Confirm the simulator still reports sums, with no log-based projection onto a residual basis.
  tab("Artifacts")
  app$set_inputs("explore-ar_view" = "Doublets")
  wait_text("db_sim", "Projection unavailable")
  check("Doublet count addition remains available without a mismatched projection",
        grepl("Simulated profile", text("db_sim")) && !grepl("Nearest real cells", text("db_sim")))

  # Use the actual Shiny download link and inspect the generated archive in temporary storage.
  tab("Compare & export")
  archive <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
  out <- tempfile("trial-export-")
  files <- utils::unzip(archive, exdir = out)
  read_output <- function(name) utils::read.csv(files[basename(files) == name])
  # The two layouts must cover the same aliased cohort with independently fitted coordinates.
  u2 <- read_output("umap_2d.csv")
  u3 <- read_output("umap_3d.csv")
  cl <- read_output("clusters.csv")
  edges <- read_output("graph_edges.csv")
  check("Both layouts and the partition use all 80 aliased cells",
        nrow(u2) == 80L && all(grepl("^bag[0-9]+$", u2$barcode)) &&
          identical(u2$barcode, u3$barcode) && identical(u2$barcode, cl$barcode))
  check("2D is not the first two dimensions of 3D",
        ncol(u3) == ncol(u2) + 1L && !isTRUE(all.equal(u2[, 2:3], u3[, 2:3], check.attributes = FALSE)))
  check("Export contains 400 directed links and one or more Leiden columns",
        nrow(edges) == 400L && ncol(cl) >= 2L)
  # Reconstruct cosine neighbors directly from the downloaded PCA scores.
  scores <- read_output("scores.csv")
  pcs <- as.matrix(scores[, paste0("PC", 1:10)])
  unit <- pcs / sqrt(rowSums(pcs^2))                       # Cosine distance is one minus the dot product of unit vectors.
  distance <- 1 - tcrossprod(unit)
  diag(distance) <- Inf                                    # Remove the cell itself before ordering.
  near <- apply(distance, 1, function(x) order(x)[1:5])
  check("Downloaded neighbor IDs match the adopted PCA scores",
        identical(edges$barcode, rep(scores$barcode, each = 5L)) &&
          identical(edges$neighbor, scores$barcode[as.vector(near)]))
  # Return to the same fitted parent and verify that the active name is no longer the trial.
  tab("Normalize")
  click("rp_return")
  wait_text("fit_status", original, seconds = 90)
  check("Return restores the exact original fit", identical(text("fit_status"), original) &&
          !grepl(label, text("rp_active"), fixed = TRUE))
  # The initial parent had a graph but no maps or partition. Do not retain those from Pearson.
  tab("Neighbors")
  wait_text("gr_status", "cosine · 400 directed links")
  tab("UMAP")
  wait_text("um_status", "No map yet")
  tab("Clusters")
  wait_text("cl_status", "No partition")
  check("Parent graph is restored without trial maps or groups", !visible("um_map") && !visible("cl_map"))
  # Report independent discrepancies together and fail the process if any check failed.
  if (length(failures)) stop(sprintf("%d normalization switch checks failed", length(failures)))
}

# A fresh browser and app session are created on each invocation.
run()
