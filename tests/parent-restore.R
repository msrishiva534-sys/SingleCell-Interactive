# Run from the app root with Rscript --vanilla tests/parent-restore.R
# Public PBMC counts, simulated backend outputs. Tests state, not detector accuracy.
# Load Shiny so testServer can exercise the module without a browser.
suppressPackageStartupMessages(library(shiny))
# Source each application file so tests use the current module and its helpers.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
# Use the app directory as the data root and request synchronous work where supported.
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)
# The module requires the classroom path even though start() chooses the PBMC example.
fixture <- normalizePath("data/classroom/mex")
# Use the same known changes in the server and browser regressions.
source("tests/helpers/mock-artifacts.R", local = TRUE)
# Collect failed expectations so one failure does not hide subsequent checks.
failures <- character()
# Associate each logical check with a human-readable description.
check <- function(description, condition) {
  # Only a single TRUE passes. Missing values and empty results fail.
  ok <- isTRUE(condition)
  # Print each outcome so the test log identifies the failing behavior.
  cat(if (ok) "PASS" else "FAIL", description, "\n")
  # Update the enclosing failure list for the final exit status.
  if (!ok) failures <<- c(failures, description)
}
# Give each independent session a parent with decisions worth restoring.
start <- function(session) {
  # Declare upstream cell calling, mitochondrial prefix and total-count QC settings.
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5,
    # Set the remaining QC thresholds and choose a fixed normalization target.
    nm_genes = 5, nm_topk = 5, nm_mt = 3, mt_pct = 8, target_rule = "fixed",
    # Use original UMIs, a target of 10,000 and up to 2,000 features.
    target_fixed = 10000, raw_ok = TRUE, units = "umi", correction = "no", nfeat = 2000,
    # Request standardized PCA and initialize the artifact and display controls.
    npc = 30, standard = TRUE, pill = "Artifacts", nm_filter = "all", members = "All")
  # Load the small public PBMC example.
  session$setInputs(pbmc = 1)
  # Record a reasoned manual keep that will conflict with a simulated exclusion.
  session$setInputs(bc = cell, gene = "GP9", why = "keep after inspection", include = 1)
  # Fit the parent so the test can detect accidental reuse of its PCA.
  session$setInputs(fit = 1)
  # Build a five-neighbor graph using Euclidean distances on ten PCs.
  session$setInputs(gr_npcs = 10, gr_k = 5, gr_metric = "euclidean", gr_build = 1)
  # Create a partition so a later change can invalidate its correction preview.
  session$setInputs(cl_res = 1, cl_seed = 42, cl_run = 1)
  # Save a reference and a comparison, then edit the selected cell's label.
  session$setInputs(lock = 1, pin = 1, rv_status_cell = "edited", rv_label_cell = "reviewed",
      # Apply the edit with a reason to create an undo history.
                    rv_reason_cell = "marker panel", rv_apply_cell = 1)
}
# Use separate sessions for changing cell membership and changing count values.
for (kind in c("exclusion", "correction")) {
  # Run the real module with simulated Shiny inputs for this scenario.
  testServer(exploreServer, args = list(classroom_mex_dir = fixture), {
    # Prepare the parent using the same sequence for both paths.
    start(session)
    # Retain the full parent result for an exact comparison after return.
    parent <- run()
    # Save source identity, manual QC overrides and human annotations.
    old <- list(source = loaded()$identity, overrides = overrides(), review = annot$review(),
      # Record undo history and the identities of the locked reference and current fit.
                history = annot$history(), lock = phase$locked()$key, key = phase$snapshot()$key)
    # Abort if the example or its starting state differs from the test assumptions.
    stopifnot(length(parent$retained) == 80, parent$branch["GP9", cell] == 3,
              nrow(old$overrides) == 1, length(old$history) == 1, !is.null(graph$part()))
    # Identify the scenario in the console log.
    cat("\nTesting", kind, "\n")
    # The exclusion path should remove one cell without changing other counts.
    if (kind == "exclusion") {
      # Request the simulated doublet preview.
      session$setInputs(db_run = 1)
      # Give the child a distinct name so it can be tracked.
      session$setInputs(db_name = "private exclusion", db_adopt = 1)
      # Check both the identity of the removed cell and the new population size.
      stopifnot(!cell %in% run()$retained, length(run()$retained) == 79)
    } else {
      # Request a simulated correction for the current partition.
      session$setInputs(am_decontx = 1)
      # Adopt the preview under a name that a public export must omit.
      session$setInputs(am_name = "private correction", am_adopt = 1)
      # Confirm the adopted layer contains the edited count.
      stopifnot(run()$branch["GP9", cell] == 2)
      # Retrieve the per-cell explanation for GP9.
      tr <- run_trace(run(), "GP9")
      # Find the tracked cell by barcode even if display order changes.
      row <- tr[tr$barcode == cell, ]
      # Keep the original observation and the model estimate separately traceable.
      check("trace distinguishes 3 observed from 2 estimated", row$observed == 3 && row$input == 2)
      # Divide two estimated counts by the corrected depth of 167 before scaling.
      check("arithmetic uses corrected denominator", isTRUE(all.equal(
        # Compare the normalized natural logarithm with an independent hand calculation.
        pl_measure(run(), "GP9", cell)$log, log1p(2 * 10000 / (168 - 1)))))
    }
    # Both kinds of child should point to the exact run they came from.
    check("child records exact parent ID", identical(run()$parent, parent$id))
    # Inspect the generated HTML for the return button. Browser visibility is a separate check.
    check("return control stays visible", grepl("ar_restore", output$ar_child$html))
    # A graph or PCA fitted to the parent cannot describe the new analysis.
    check("parent graph and fit inactive", is.null(graph$graph()) && is.null(phase$active()))
    # Request a new fit on the adopted child.
    session$setInputs(fit = 2)
    # Require a fitted object before evaluating its export.
    stopifnot(!is.null(phase$active()$fit))
    # Give each export a distinct temporary directory.
    d <- tempfile(); dir.create(d)
    # Write the phase metadata with private identifiers disabled.
    phase$export(d, FALSE)
    # Request identifiable downstream tables so barcode order can be checked.
    pl_export_next(d, run(), phase, TRUE)
    # Read the public analysis metadata created by the phase exporter.
    meta <- readLines(file.path(d, "analysis.json"))
    # Look for explicit correction provenance and guard against disclosure of the private name.
    if (kind == "correction") check("export credits correction and withholds child name",
      any(grepl("DecontX", meta)) && !any(grepl("No artifact correction|private correction", meta)))
    # Locate the optional table comparing cell-type labels.
    labels_file <- file.path(d, "after_pca", "cell_types_side_by_side.csv")
    # If supplied, each row must correspond to a retained child cell in order.
    check("child export has only current cells", !file.exists(labels_file) ||
            identical(read.csv(labels_file)$barcode, run()$retained))
    # Trigger the same action that the return button sends to the server.
    session$setInputs(ar_restore = 1)
    # Log the restored population size and the unmodified GP9 observation.
    cat("After restore:", length(run()$retained), "cells, GP9 =", run()$raw["GP9", cell], "\n")
    # Compare ordered membership and both matrices, including row and column identities.
    check("ordered membership and all count values restored", identical(run()$retained, parent$retained) &&
            identical(run()$branch, parent$branch) && identical(run()$raw, parent$raw))
    # Require all manual decisions, settings and source metadata to survive the round trip.
    check("manual keep, reasons, QC and run metadata restored", identical(old$overrides, overrides()) &&
            identical(run(), parent) && identical(old$source, loaded()$identity))
    # Check that the original review edits, undo history and reference are available again.
    check("review history and locked baseline restored", identical(annot$review(), old$review) &&
            identical(annot$history(), old$history) && identical(phase$locked()$key, old$lock))
    # Reject a lingering child fit. This check also allows a matching parent fit.
    check("child fit retired", is.null(phase$active()) || identical(phase$active()$key, old$key))
    # Simulate a duplicate click after the child is already gone.
    session$setInputs(ar_restore = 2)
    # A second request should leave the restored parent intact.
    check("repeated restore safe", identical(run(), parent) && is.null(artifacts$child()))
  })
}
# Different library sizes, upstream calls, changed PCA controls, late preview,
# invalid correction, and a second upload sharing the same barcodes.
# Create the file metadata Shiny normally supplies after an upload.
upload <- function(path) data.frame(name = basename(path), datapath = path,
      # Include file size and content type so the fixture resembles a browser upload.
                                   size = file.size(path), type = "text/plain")
# Use a fresh session for invalid proposals, delayed messages and source replacement.
testServer(exploreServer, args = list(classroom_mex_dir = fixture), {
  # Seed an existing fit, partition and review so accidental resets are observable.
  start(session)
  # Separate failure scenarios in the test log.
  cat("\nTesting failed adoption and stale previews\n")
  # Capture the parent before requesting any artifact result.
  initial <- run()
  # Create a correction preview tied to the current partition.
  session$setInputs(am_decontx = 1)
  # Recluster at another resolution so that preview becomes stale.
  session$setInputs(cl_res = .5, cl_run = 2)
  # Try to use the result produced under the old partition.
  session$setInputs(am_name = "stale", am_adopt = 1)
  # An outdated preview must leave the original run untouched.
  check("changed partition rejects correction", identical(initial, run()) && is.null(artifacts$child()))
  # Prepare an exclusion preview based on the current decisions.
  session$setInputs(db_run = 1)
  # Add another manual keep to change the recorded decisions.
  session$setInputs(bc = initial$retained[1], why = "keep a second cell", include = 2)
  # Attempt to apply the earlier exclusion to this revised state.
  session$setInputs(db_name = "stale", db_adopt = 1)
  # Preserve both decisions and reject the stale exclusion.
  check("changed decisions reject old doublet preview", is.null(artifacts$child()) && nrow(overrides()) == 2)
  # Return to the tracked barcode and fit the revised parent.
  session$setInputs(bc = cell, fit = 2)
  # Use this revised parent as the baseline for all following rejection checks.
  prior <- run()
  # Exercise the adoption function directly with a deliberately malformed matrix.
  bad <- function(m) {
    # Associate the proposed correction with the right parent to isolate matrix validation.
    value <- pl_child_run(prior$id, "invalid", "test", counts = m)
    # Catch the expected rejection so the rest of the cases can run.
    inherits(try(artifacts$child(value), silent = TRUE), "try-error") &&
      # Rejection must preserve the parent and its active fit, leaving no child.
      is.null(artifacts$child()) && identical(prior, run()) && !is.null(phase$active())
  }
  # Copy the retained count layer as a starting point for each malformed input.
  m <- prior$branch
  # Reverse genes and cells separately to detect accidental alignment by position.
  check("reordered rows and columns rejected", bad(m[nrow(m):1, ]) && bad(m[, ncol(m):1]))
  # Simulate removal of every count from a manually kept cell.
  z <- m; z[,cell] <- 0
  # A zero total would make division by library depth undefined.
  check("zero depth rejected before manual keep can override it", bad(z))
  # Insert half a count into the proposed matrix.
  z <- m; z["GP9",cell] <- 0.5
  # The integer count workflow must reject the fraction without silently rounding it.
  check("fractional counts cannot enter the integer layer", bad(z))
  # Prepare a fresh preview using the two current manual decisions.
  session$setInputs(db_run = 2)
  # Attempt to adopt without the required name.
  session$setInputs(db_name = "", db_adopt = 2)
  # Invalid naming must leave the previous run and fit in place.
  check("unnamed adoption leaves the fit unchanged", identical(run(), prior) && !is.null(phase$active()))
  # Supply a name and adopt the same preview.
  session$setInputs(db_name = "temporary", db_adopt = 3)
  # The flagged barcode conflicts with one keep. The other keep must survive.
  check("unaffected keep survives conflicting exclusion",
        sum(overrides()$keep) == 1 && !cell %in% run()$retained)
  # Keep the accepted child for comparison after another attempted adoption.
  child_run <- run()
  # Try to branch a second time while the first parent is still saved.
  check("nested correction blocked", inherits(try(artifacts$child(
      # Use the current child ID and matrix to isolate the one-level restriction.
      pl_child_run(child_run$id, "nested", "test", counts = child_run$branch)), silent = TRUE), "try-error") &&
      # Check that the failed nested adoption left the first child intact.
      identical(run(), child_run))
  # Choose another cell and gene, halve the target and request fewer PCs.
  session$setInputs(bc = prior$retained[1], gene = "IL7R", target_fixed = 5000, npc = 8,
      # Turn off gene standardization and grant private export consent for this child.
                    standard = FALSE, export_ids = TRUE)
  # Fit using these child-specific controls.
  session$setInputs(fit = 3)
  # Make a child-only annotation to check isolation from the parent's history.
  session$setInputs(rv_label_cell = "child only", rv_reason_cell = "child reason", rv_apply_cell = 2)
  # Create a child graph that should disappear on return.
  session$setInputs(gr_build = 2)
  # Confirm the child review, graph and export permission exist before testing cleanup.
  stopifnot(length(annot$history()) == 1, !is.null(graph$graph()), private())
  # Keep the graph's lookup key to check the cache after restoration.
  key <- graph$graph_key()
  # Simulate a cancel request while a child job is running. Even if the worker
  # subsequently reports done, the poller must have dropped the handle.
  # Use an environment so callbacks and the test share the same mutable flags.
  job <- new.env()
  # Track whether the registry requested cancellation.
  job$cancelled <- FALSE
  # Keep the simulated worker running until after the parent is restored.
  job$ready <- FALSE
  # Place the mock job in the same registry that holds real pending work.
  registry$jobs(list(waiting = list(key = "waiting", label = "mock",
    # Expose a polling function that reports completion only when instructed.
    poll = function() if (job$ready) "done" else "running",
    # Record cancellation and provide a recognizable result if a stale poll occurs.
    cancel = function() job$cancelled <- TRUE, value = 1)))
  # Let the registry observer see the running job and schedule its next poll.
  session$flushReact()
  # Request the parent before any new controls have reached the simulated client.
  session$setInputs(ar_restore = 1)
  # The saved parent must be readable while fitting and private export remain disabled.
  check("pending browser echo cannot mix targets or refit",
        identical(run(), prior) && is.null(phase$snapshot()$key) && !private())
  # Simulate the abandoned worker finishing after cancellation.
  job$ready <- TRUE
  # Advance the mock clock past the registry's 400 ms polling interval.
  session$elapse(800)
  # Check cancellation and ensure the late result has no cache entry.
  check("late child result and graph discarded", job$cancelled && is.null(registry$get("waiting")) &&
        # Neither the stored graph nor its active view may survive.
        is.null(registry$get(key)) && is.null(graph$graph()))
  # MockShinySession does not echo input updates. Simulate the browser response.
  # Return the original selection and PCA values in the first message.
  session$setInputs(bc = cell, gene = "GP9", target_fixed = 10000, npc = 30, standard = TRUE,
      # Deliberately leave the mitochondrial cutoff at 12 percent instead of eight.
                    mt_pct = 12, export_ids = FALSE)
  # The mismatched QC input should keep the restore in progress and suppress fitting.
  check("delayed QC input holds the saved parent and blocks refit",
        identical(run(), prior) && !is.null(returning()) && is.null(phase$snapshot()$key))
  # Send the last matching control in a separate Shiny message.
  session$setInputs(mt_pct = 8)
  # Confirm the restored run now has a valid configuration for a fresh fit.
  check("control echo restores original settings", identical(run(), prior) &&
        # The restore should be complete and the prior child fit should remain inactive.
        !is.null(phase$snapshot()$key) && is.null(phase$active()) && is.null(returning()))
  # Check the in-memory review for leaked labels. This assertion does not read an export.
  check("child review not exported on parent", !any(annot$review()$label == "child only", na.rm = TRUE))
  # Ask the restored parent to undo its last annotation.
  session$setInputs(rv_undo = 1)
  # Only the original parent's edit should have remained in its undo history.
  check("original reviewer can undo after return", !length(annot$history()) &&
        # Verify that undo returns every review status to its starting value.
        all(annot$review()$status == "unreviewed"))
  # Prepare a temporary file representing upstream cell calls.
  calls <- tempfile(fileext = ".txt")
  # Omit one barcode so membership differs from the complete source matrix.
  writeLines(prior$retained[-1], calls)
  # Switch to raw mode and supply the file through Shiny's upload interface.
  session$setInputs(filtered = "raw", called = upload(calls))
  # Save the parent after applying the called-cell list.
  called_parent <- run()
  # Establish the expected number of candidates before correction.
  stopifnot(length(called_parent$candidates) == 79)
  # Base the proposed estimates on this called cohort alone.
  corrected <- called_parent$branch
  # Change GP9 in one retained cell while preserving both matrix axes.
  corrected["GP9",cell] <- 2
  # Identify the correction with this parent and the simulated method name.
  value <- pl_child_run(called_parent$id, "test", "DecontX", counts = corrected)
  # Exercise the internal adoption path directly.
  artifacts$child(value)
  # Allow dependent observers to react to the new branch.
  session$flushReact()
  # The original matrix should still include barcodes outside the called cohort.
  check("correction preserves raw matrix and called cohort", identical(run()$raw, initial$raw) &&
        # The corrected layer must retain exactly the parent's ordered cells.
        identical(run()$retained, called_parent$retained) && identical(run()$branch, corrected))
  # A second adoption must fail while a parent is already saved.
  check("second correction cannot replace parent", inherits(try(artifacts$child(value), silent = TRUE), "try-error"))
  # Prepare a second upload with the same number of calls.
  calls2 <- tempfile(fileext = ".txt")
  # Omit a different cell so matching by population size would be insufficient.
  writeLines(prior$retained[-2], calls2)
  # Simulate an upload finishing after the child has become active.
  session$setInputs(called = upload(calls2))
  # Return before the replacement list can be used on the parent.
  session$setInputs(ar_restore = 2)
  # Compare the entire parent to verify that the original calls still apply.
  check("late new calls cannot overwrite the saved cohort", identical(run(), called_parent))
  # Reopen the same correction to exercise replacement of an active source.
  artifacts$child(value)
  # Settle the child state before introducing the new matrix.
  session$flushReact()
  # Create another upload with the same gene and barcode names.
  other <- tempfile(fileext = ".tsv")
  # Copy the source observations so all but one entry will match.
  altered <- as.matrix(prior$raw)
  # Change one value to give the upload a distinct data identity.
  altered["GP9", cell] <- 4
  # Write a tab-delimited matrix with gene identifiers in the first column.
  write.table(altered, other, sep = "\t", quote = FALSE, col.names = NA)
  # Replace the source while the earlier child is active.
  session$setInputs(files = upload(other))
  # Declare the new data as filtered and simulate a delayed restore click.
  session$setInputs(filtered = "filtered", raw_ok = TRUE, ar_restore = 3)
  # Require the previous branch, reference, review history and manual overrides to be gone.
  check("different upload with reused barcodes forgets branch", is.null(branch()) &&
        is.null(ref()) && !length(annot$history()) && !nrow(overrides()) &&
        # Verify both the changed observation and the distinct source identity.
        run()$raw["GP9",cell] == 4 && !identical(loaded()$identity$capture, prior$settings$capture))
})
# Give automation a nonzero exit status if any recorded expectation failed.
if (length(failures)) stop(length(failures), " failed parent restoration checks", call. = FALSE)
