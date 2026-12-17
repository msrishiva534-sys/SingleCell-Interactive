# Run from the project root with Rscript --vanilla tests/normalization-session.R.
# This is a state regression using the bundled 80-cell panel, not an accuracy benchmark.
suppressPackageStartupMessages(library(shiny))
# Load the same module functions as the app, including the production PCA and graph builders.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
# Run graph and comparison jobs synchronously so assertions see their finished values.
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)

# Collect independent mismatches so one run reveals all the invalidation paths.
failures <- character()
check <- function(ok, label, detail = "") {
  # Only a single TRUE passes. Empty values and missing data must never pass silently.
  if (!isTRUE(ok)) failures <<- c(failures, label)
  # Print what was observed immediately, even if a later fixture precondition fails.
  cat(if (isTRUE(ok)) "PASS" else "FAIL", label, detail, "\n")
}

# Read an empty or deliberately hidden Shiny output as empty, but surface actual errors.
html <- function(value) {
  tryCatch(paste(value$html, collapse = ""), shiny.silent.error = function(e) "")
}

# Hold one completed inline job until the test explicitly permits its poll to succeed.
# Only delivery timing is synthetic. The fit, preview calculation and registry are real.
gate <- new.env(parent = emptyenv())
gate$armed <- FALSE
gate$release <- FALSE
# Delegate every other job to the unmodified production launcher.
launch <- pl_job_start
pl_job_start <- function(fun, args, key, label, mode, ...) {
  job <- launch(fun, args, key, label, mode, ...)
  if (!gate$armed || fun != "pl_representation") return(job)
  # Require a successful comparison before simulating a delayed response.
  stopifnot(job$poll() == "done", !is.null(job$value$base_idx))
  gate$armed <- FALSE
  gate$key <- key
  # A distinctive label prevents a previous successful preview from counting as this one.
  job$value$layer <- "Delayed comparison sentinel"
  # Defer delivery, including the registry's initial check just after submission.
  job$poll <- function() if (gate$release) "done" else "running"
  job
}

# Exercise the real Explore server and the same user actions as the browser.
testServer(exploreServer, args = list(classroom_mex_dir = normalizePath("data/classroom/mex")), {
  # Match the fixed-target, standardized PCA settings from the Phase 1 diagnostic.
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5,
    nm_genes = 5, nm_topk = 5, nm_mt = 3, mt_pct = 8, target_rule = "fixed",
    target_fixed = 10000, raw_ok = TRUE, units = "umi", correction = "no", nfeat = 2000,
    npc = 30, standard = TRUE, pill = "Neighbors", nm_filter = "all", members = "All")
  # Load the small, bundled PBMC panel so this script needs no network or user matrix.
  session$setInputs(pbmc = 1)
  ids <- run()$retained
  # Keep the selected cell fixed while comparing the two metrics.
  session$setInputs(bc = ids[1], gene = "PPBP", fit = 1)
  # PCA has its own worker. Advance the mock clock until its result arrives or time out.
  for (attempt in seq_len(150)) {
    if (!is.null(phase$active())) break
    Sys.sleep(0.1)
    session$elapse(400)
  }
  # A fixture or worker failure must not be mistaken for a stale-preview failure.
  fit <- phase$active()
  stopifnot(length(ids) == 80L, identical(dim(fit$fit$scores), c(80L, 30L)))
  # Count only a visible comparison table, excluding messages about running or stale jobs.
  visible <- function() grepl("Neighbor links kept", html(output$rp_body), fixed = TRUE)
  # Use increasing click counts so every call sends a new action to Shiny.
  preview <- function() {
    session$setInputs(rp_change = "target_median", rp_run = pl_or(input$rp_run, 0) + 1)
    session$flushReact()
  }
  # Without a graph, do not silently invent a 30-PC, 15-neighbor reference.
  stopifnot(is.null(phase$graph$graph()))
  preview()
  message_text <- paste(html(output$rp_status), html(output$rp_body))
  check(grepl("build.{0,50}graph|graph.{0,50}build|detached", message_text, ignore.case = TRUE),
        "Missing graph prompts the researcher to build one or identifies a detached preview")

  # Identify the old, undocumented default independently for meaningful regression output.
  old_default <- pl_knn(fit$fit$scores, 15, "euclidean")$idx
  # Check the actual committed graph in each metric, including a metric-only replacement.
  for (metric in c("euclidean", "cosine")) {
    # Set the same graph size in both cases, changing only the distance rule.
    session$setInputs(gr_npcs = 10, gr_k = 5, gr_metric = metric,
                      gr_build = pl_or(input$gr_build, 0) + 1)
    g <- phase$graph$graph()
    graph_key <- phase$graph$graph_key()
    # These preconditions ensure the reference really differs from the 30-PC default.
    stopifnot(identical(g$ids, ids), g$settings$npcs == 10, g$metric == metric,
              identical(dim(g$idx), c(80L, 5L)))
    if (metric == "cosine") {
      # The same PC count and k do not make two different metrics interchangeable.
      check(!visible(), "Building a new metric invalidates the previous comparison")
    }
    # Ask the comparison module to compute a trial against the committed graph.
    preview()
    check(visible(), paste(metric, "preview is visible"))
    # Identify the comparison by its result fields so the test does not assume a hash scheme.
    trials <- Filter(function(x) !is.null(x$base_idx) && !is.null(x$new_idx),
                     phase$registry$store())
    # Use the newest result, including an erroneously reused cached trial on the old app.
    trial <- if (length(trials)) trials[[length(trials)]]
    # Link counts alone cannot detect the wrong metric. Compare ordered IDs and indices too.
    check(identical(trial$ids, g$ids) && identical(trial$base_idx, g$idx),
          paste(metric, "uses every ordered reference neighbor from the applied graph"),
          if (identical(trial$base_idx, old_default)) "observed 30-PC Euclidean default" else "")
    # The denominator counts all directed links, even if both cells select each other.
    check(isTRUE(trial$k == 5) && isTRUE(trial$links == 400) &&
            identical(dim(trial$new_idx), dim(g$idx)),
          paste(metric, "trial uses k = 5 and 400 links"),
          paste("observed", trial$k, "neighbors and", trial$links, "links"))
    # Editing graph settings alone must not change the applied graph or hide its results.
    before <- html(output$rp_body)
    session$setInputs(gr_k = 6, gr_npcs = 9,
                      gr_metric = if (metric == "euclidean") "cosine" else "euclidean")
    check(identical(graph_key, phase$graph$graph_key()) && visible() &&
            identical(before, html(output$rp_body)), paste(metric, "graph edits remain drafts"))
  }

  # Apply the pending changes with the metric held fixed, isolating k and PC count.
  for (control in c("gr_k", "gr_npcs")) {
    # Start each check from the preceding committed graph and edit only one value.
    old_key <- phase$graph$graph_key()
    session$setInputs(gr_metric = "cosine", gr_k = 6, gr_npcs = if (control == "gr_k") 10 else 9)
    check(visible() && identical(old_key, phase$graph$graph_key()), paste(control, "draft keeps preview"))
    # A rebuild changes agreement even with identical cells and fitted PCA scores.
    session$setInputs(gr_build = input$gr_build + 1)
    stopifnot(!identical(old_key, phase$graph$graph_key()))
    check(!visible(), paste(control, "rebuild invalidates prior preview"))
    # Explicitly request the next preview so the following case starts with visible results.
    preview()
    check(visible(), paste(control, "fresh preview available"))
  }

  # Repeat the original 10,000 to 5,000 diagnostic and vary one fitting or QC input at a time.
  edits <- list(target_fixed = 5000, nfeat = 100, standard = FALSE, npc = 20, nm_total = 4)
  for (control in names(edits)) {
    # Save the prior input for exact restoration after this test.
    original <- input[[control]]
    stopifnot(visible(), identical(phase$active()$key, fit$key))
    # Apply just this one edit and verify the current fit no longer matches.
    do.call(session$setInputs, edits[control])
    stopifnot(is.null(phase$active()))
    check(!visible(), paste(control, "change hides outdated comparison"))
    # Restore the original snapshot and request a new comparison for the next edit.
    do.call(session$setInputs, stats::setNames(list(original), control))
    preview()
  }

  # An unsupported preview must leave the active fit and the last good result in place.
  good <- html(output$rp_body)
  original <- options(pencil.phase.max_mib = 0.0001)        # Force a real pre-allocation failure on a tiny matrix.
  tryCatch(session$setInputs(rp_change = "pearson", rp_run = input$rp_run + 1),
           finally = options(original))                     # Do not constrain any following analysis.
  check(identical(good, html(output$rp_body)) && identical(fit$key, phase$active()$key) &&
          grepl("Stopped", html(output$rp_status)), "Failed preview preserves the last successful result and fit")

  # Delay a fresh, distinct trial so no previously cached median trial can satisfy it.
  gate$armed <- TRUE
  session$setInputs(rp_change = "center_only", rp_run = input$rp_run + 1)
  stopifnot(!gate$armed, phase$registry$running(gate$key))
  # Visit B and come back to A. Its content hash is unchanged but the request was retired.
  session$setInputs(target_fixed = 5000)
  stopifnot(is.null(phase$active()))
  session$setInputs(target_fixed = 10000)
  stopifnot(identical(phase$active()$key, fit$key))
  # Let the registry poll the old attempt. Cancellation or explicit rejection are both valid.
  gate$release <- TRUE
  session$elapse(800)
  stopifnot(!phase$registry$running(gate$key))
  check(!grepl("Delayed comparison sentinel", html(output$rp_body), fixed = TRUE),
        "Late comparison cannot reappear after target A to B to A")
  # A rejected attempt must not silently satisfy a later explicit request from cache.
  session$setInputs(rp_run = input$rp_run + 1)
  check(visible() && !grepl("Delayed comparison sentinel", html(output$rp_body), fixed = TRUE),
        "A fresh request does not reuse the retired worker result")

  # Exercise the real artifact transition with an explicitly synthetic corrected matrix.
  parent <- run()
  corrected <- parent$branch
  # Reduce one nonzero count, preserving every barcode, feature and column order.
  entry <- which(corrected@x >= 2)[1]
  corrected@x[entry] <- corrected@x[entry] - 1
  phase$artifacts$child(pl_child_run(parent$id, "fixture", "test correction", counts = corrected))
  session$flushReact()
  # The difference in counts alone must invalidate the comparison, even with identical IDs.
  stopifnot(identical(run()$retained, ids), !identical(run()$branch, parent$branch))
  check(!visible() && is.null(phase$active()), "Corrected layer retires the old comparison and fit")

  # Build a valid child comparison so replacing the source cannot pass on an already empty view.
  session$setInputs(fit = 2)
  for (attempt in seq_len(150)) {
    if (!is.null(phase$active())) break
    Sys.sleep(0.1)
    session$elapse(400)
  }
  stopifnot(!is.null(phase$active()$fit), !identical(phase$active()$key, fit$key))
  session$setInputs(gr_build = input$gr_build + 1)
  preview()
  stopifnot(visible())
  # Switch to the classroom matrix via the regular example selector.
  old_source <- loaded()$identity
  session$setInputs(demo = 1)
  stopifnot(!identical(loaded()$identity, old_source))
  check(!visible() && is.null(phase$active()), "A new source cannot display the child's result")
})
# Restore the process-local launcher for callers that source this script in a shared R session.
pl_job_start <- launch
# Exit nonzero after printing every failed comparison and stale-state assertion.
if (length(failures)) stop(sprintf("%d normalization session checks failed", length(failures)))
