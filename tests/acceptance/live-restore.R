# Run from the app root with all three artifact packages installed.
# Rscript --vanilla tests/acceptance/live-restore.R
# This is a software integration check. The PBMC example has no doublet truth.
suppressPackageStartupMessages(library(shiny))
# Load the production functions only. Do not source the test worker substitute.
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file)
# Wait for each real package in a worker so its result can be checked immediately.
options(pencil.project = normalizePath("."), pencil.jobs.inline = TRUE)
# Treat an unavailable backend as a blocking error for this specific live test.
for (pkg in c("scDblFinder", "decontX", "SoupX"))
  if (!nzchar(system.file(package = pkg))) stop("Required live package missing: ", pkg)

testServer(exploreServer, args = list(classroom_mex_dir = normalizePath("data/classroom/mex")), {
  # Use the shipped 10x capture and its matched background, with explicit controls.
  session$setInputs(filtered = "filtered", mt_prefix = "MT-", top_k = 20, nm_total = 5, nm_genes = 5,
    nm_topk = 5, nm_mt = 3, mt_pct = 8, target_rule = "fixed", target_fixed = 10000,
    raw_ok = TRUE, units = "umi", correction = "no", nfeat = 2000, npc = 30, standard = TRUE,
    pill = "Artifacts", nm_filter = "all", members = "All", am_decontx_bg = TRUE)
  session$setInputs(pbmc1k = 1)
  # Save the full parent and an independent digest to detect mutation of shared objects.
  original <- run()
  checksum <- pl_hash(original)
  stopifnot(length(original$retained) == 1064L)
  # The example uses feature IDs internally. Resolve CD3E through its display symbol.
  feature <- with(original$features, feature_id[match("CD3E", name)])
  session$setInputs(bc = original$retained[1], gene = feature)
  # Inspect a real download rather than just the values in memory.
  manifest <- function() {
    folder <- tempfile()
    dir.create(folder)
    zip::unzip(output$export, files = "analysis.json", exdir = folder)
    jsonlite::read_json(file.path(folder, "analysis.json"))
  }
  # Each iteration must start with the exact same ordered parent and no old result.
  for (method in c("scDblFinder", "DecontX", "SoupX")) {
    cat("Running", method, "\n")
    if (method == "scDblFinder") {
      # The detector scores the retained cells within this capture.
      session$setInputs(db_run = 1)
    } else {
      # Both ambient methods require a partition computed on the current parent.
      step <- match(method, c("DecontX", "SoupX"))
      session$setInputs(fit = step)
      # Allow the PCA worker time to publish its result and stop on timeout.
      for (i in seq_len(300L)) {
        if (!is.null(phase$active()$fit)) break
        Sys.sleep(.2)
        session$elapse(400)
      }
      stopifnot(!is.null(phase$active()$fit))
      # Keep graph and community settings identical across the two corrections.
      session$setInputs(gr_npcs = 30, gr_k = 15, gr_metric = "euclidean", gr_build = step)
      session$setInputs(cl_res = 1, cl_seed = 42, cl_run = step)
      stopifnot(identical(names(graph$part()$membership), original$retained))
      if (method == "DecontX") session$setInputs(am_decontx = 1) else session$setInputs(am_soupx = 1)
    }
    # Fail explicitly on package errors instead of silently switching methods.
    if (length(registry$failures())) stop(registry$failures()[[1]]$reason)
    # Save the actual worker output before adoption clears the registry.
    previews <- Filter(function(x) identical(x$method, method), registry$store())
    stopifnot(length(previews) == 1L)
    result <- previews[[1]]
    if (method == "scDblFinder") {
      # Compare retained IDs to the package calls in the parent order.
      flagged <- names(result$class)[result$class == "doublet"]
      stopifnot(length(flagged) > 0L)
      expected <- original$branch[, !original$retained %in% flagged, drop = FALSE]
      session$setInputs(db_name = "live exclusion", db_adopt = 1)
    } else {
      # Compare against the returned sparse matrix after eliminating explicit zeros.
      expected <- Matrix::drop0(result$corrected)
      stopifnot(!identical(expected, original$branch))
      session$setInputs(am_name = "live correction", am_adopt = step)
    }
    # A child can have fewer cells or a different count layer, never an edited source.
    stopifnot(identical(run()$parent, original$id), identical(run()$raw, original$raw),
              identical(run()$branch, expected), identical(run()$retained, colnames(expected)),
              is.null(phase$active()), is.null(graph$part()))
    # Ensure exported data identify the real method even prior to a child refit.
    metadata <- manifest()
    stopifnot(startsWith(metadata$artifact$method, method))
    # The export must preserve the seed used by each real worker.
    parameters <- metadata$artifact$parameters
    stopifnot(isTRUE(parameters$settings$seed == 42L))
    if (method == "scDblFinder") {
      # Record the exact decision boundary and dependency context for the accepted exclusions.
      stopifnot(isTRUE(all.equal(as.numeric(parameters$threshold), as.numeric(result$threshold), tolerance = 1e-12)),
                identical(parameters$versions$scDblFinder, unname(result$versions[[1L]])),
                identical(parameters$dependencies$Matrix, as.character(getNamespaceVersion("Matrix"))))
      # Use the ordinary download with private exports disabled, including the excluded cells.
      folder <- tempfile()
      dir.create(folder)
      zip::unzip(output$export, files = "doublet_calls.csv", exdir = folder)
      calls <- read.csv(file.path(folder, "doublet_calls.csv"))
      # The same aliases used by QC let us compare each row without publishing real barcodes.
      ids <- paste0("bag", match(original$retained, union(original$candidates, colnames(original$raw))))
      stopifnot(identical(calls$barcode, ids), identical(calls$call, unname(result$class)),
                isTRUE(all.equal(calls$score, unname(result$score), tolerance = 1e-12)))
    }
    cat("Child cells", ncol(expected), "UMI difference", sum(expected) - sum(original$branch), "\n")
    # Use the normal restore action, then re-read the actual parent download.
    session$setInputs(ar_restore = match(method, c("scDblFinder", "DecontX", "SoupX")))
    stopifnot(is.null(returning()), identical(run(), original), identical(pl_hash(run()), checksum),
              is.null(manifest()$artifact), is.null(phase$active()), !length(registry$store()))
    # Returning to the parent must also discard the child's per-cell exclusions.
    stopifnot(!"doublet_calls.csv" %in% zip::zip_list(output$export)$filename)
    cat("PASS", method, "exact parent and clean export restored\n")
  }
})
