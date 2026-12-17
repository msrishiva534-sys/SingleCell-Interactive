# Run from the project root with Rscript --vanilla tests/normalization-history.R.
# This is a state regression using the bundled 80-cell panel, not an accuracy benchmark.
suppressPackageStartupMessages(library(shiny))
# Load the same module functions as the app, including the production PCA and graph builders.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
# Run graph and comparison jobs synchronously so assertions see their finished values.
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)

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
  # Use synthetic artifact decisions on the public counts to exercise both history boundaries.
  session$setInputs(gr_npcs = 10, gr_k = 5, gr_metric = "cosine", gr_build = 1)
  session$setInputs(lock = 1, pin = 1, rv_status_cell = "edited", rv_label_cell = "reviewed",
                    rv_reason_cell = "known marker", rv_apply_cell = 1)
  # Record both human decisions and computed results. Privacy consent should never be restored.
  snapshot_for_test <- function() list(a = phase$active(), g = graph$graph(), maps = list(graph$map2(),graph$map3()),
    groups = graph$part(), decision = phase$checkpoint(), labels = annot$checkpoint(), cohort = run())
  log_parent <- snapshot_for_test()
  stopifnot(length(log_parent$labels$history) == 1L, length(log_parent$decision$pins) == 1L)
  # An accepted preview should not inherit prior consent to export real cell identifiers.
  adopt <- function(name) {
    session$setInputs(rp_change = "pearson", rp_run = pl_or(input$rp_run, 0) + 1)
    session$setInputs(export_ids = TRUE, rp_name = name, rp_apply = pl_or(input$rp_apply, 0) + 1)
    stopifnot(!private(), identical(phase$active()$normalization$name, name))
  }
  adopt("Parent residuals")
  session$setInputs(rv_reason_cell = "additional check", rv_label_cell = "amended", rv_apply_cell = 2, pin = 2)
  parent <- snapshot_for_test()
  stopifnot(length(parent$labels$history) == 2L)
  # A corrected count layer retains all 80 IDs. An exclusion branch loses one barcode.
  for (kind in c("correction", "exclusion")) {
    if (kind == "correction") {
      corrected <- parent$cohort$branch
      i <- which(corrected@x > 1L)[1L]                   # Change a single positive count without zeroing any cell.
      corrected@x[i] <- corrected@x[i] - 1L
      child <- pl_child_run(parent$cohort$id, "Corrected", "test correction", counts = corrected)
    } else {
      child <- pl_child_run(parent$cohort$id, "Excluded", "test removal", remove = tail(ids, 1L))
    }
    phase$artifacts$child(child)                         # Exercise the regular validation and branch transition.
    session$flushReact()
    stopifnot(!ctx$normalization$available(), is.null(phase$active()))
    session$setInputs(fit = input$fit + 1)
    session$setInputs(gr_build = input$gr_build + 1)
    child_log <- snapshot_for_test()
    stopifnot(!is.null(child_log$g), !identical(child_log$cohort$branch, parent$cohort$branch))
    adopt(paste("Child residuals", kind))
    stopifnot(identical(phase$active()$expr$counts, child_log$cohort$branch))
    session$setInputs(rp_return = pl_or(input$rp_return, 0) + 1)
    stopifnot(!ctx$normalization$available(), identical(snapshot_for_test(), child_log))
    cat("PASS", kind, "normalization return stays within the child's count source\n")
    # Return from a named child to ensure the independent parent history survives either path.
    adopt("Second child trial")
    session$setInputs(ar_restore = pl_or(input$ar_restore, 0) + 1)
    stopifnot(is.null(returning()), ctx$normalization$available(), identical(snapshot_for_test(), parent))
    cat("PASS", kind, "artifact return restores named parent, annotation edits, maps and history\n")
  }
  session$setInputs(rp_return = input$rp_return + 1)
  stopifnot(identical(snapshot_for_test(), log_parent), !ctx$normalization$available())
  cat("PASS original fit, manual decisions, pins, annotation undo log and graph restored\n")
  # Replacing the data source ends all previous analysis history and ignores old return events.
  adopt("Before source replacement")
  session$setInputs(demo = 1)
  session$setInputs(rp_return = input$rp_return + 1)
  stopifnot(is.null(phase$active()), !ctx$normalization$available(), !identical(run()$retained, ids))
  cat("PASS replacing the source prevents cross-capture return\n")
})
