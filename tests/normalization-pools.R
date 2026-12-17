# From the app root run Rscript --vanilla tests/normalization-pools.R with the permanent runtime.
# Exercise true package output on one public capture and explicit synthetic error cases.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
failures <- character()
check <- function(label, expr) {
  # Run independent checks even if one numerical helper or UI element is missing.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}

# Use the public PBMC 1k cohort and the same QC rules as the Phase 2A comparison.
pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
pbmc$labels <- blank_labels(pbmc$barcodes)
pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")
e <- pl_expression(run_pipeline(pbmc, list(top_k = 20, target_fixed = 10000)))
ids <- colnames(e$counts)
depth <- Matrix::colSums(e$counts)                         # Retain the full RNA denominator.
pool <- pl_scran_factors(e$counts, seed = 42L)             # Fit exactly once before selecting cells.
stopifnot(length(ids) == 1064L, identical(names(pool$factors), ids))
cat("Loaded", length(ids), "cells with scran", pool$versions[["scran"]], "and scuttle", pool$versions[["scuttle"]], "\n")
barcode <- ids[which.max(abs(log(pool$factors / (depth / mean(depth)))))]
gene <- rownames(e$counts)[which.max(e$counts[, barcode])] # A positive observation guarantees a visible log difference.
original <- pl_hash(pool, e$counts)                       # Detect writes to counts, clusters or factors.

check("paired factors align by cell ID and use matching arithmetic means", {
  shuffled <- pool
  shuffled$factors <- rev(shuffled$factors)              # Deliberately break positional alignment.
  points <- pl_pool_points(e, shuffled)
  stopifnot(identical(points$barcode, ids), max(abs(points$library - depth / mean(depth))) < 1e-12,
            max(abs(points$scran - pool$factors)) < 1e-12, abs(mean(points$scran) - 1) < 1e-12)
  x <- pl_pool_trace(e, pool, gene, barcode)
  y <- as.numeric(e$counts[gene, barcode])
  stopifnot(x$count == y, abs(x$library_log - log1p(y * mean(depth) / depth[barcode])) < 1e-12,
            abs(x$scran_log - log1p(y / pool$factors[barcode])) < 1e-12,
            abs(x$library_log - x$scran_log) > 1e-4)
})

check("real overlapping windows match scuttle's sparse equation rows and right-hand sides", {
  # Compare each installed release with its own sparse equations, never a substituted version string.
  stopifnot(identical(pool$versions[["scuttle"]], as.character(packageVersion("scuttle"))))
  stopifnot(median(depth) < 50000)                       # The capture-wide depth rule sets a 0.1 cutoff.
  groups <- split(ids, pool$clusters[ids])                # Keep original column order within every precluster.
  errors <- numeric()                                     # Track every right-hand side, including wraparound.
  inspected <- character()
  for (cluster in groups) {
    y <- e$counts[, cluster, drop = FALSE]                # Only this precluster informs the reference.
    lib <- Matrix::colSums(y)
    scaled <- Matrix::t(Matrix::t(y) / lib)              # Independently divide each column by its depth.
    average <- Matrix::rowMeans(scaled) * mean(lib)
    keep <- average >= 0.1
    # The application never calls these private helpers. They supply the reference for this test.
    circle <- getFromNamespace(".generateSphere", "scuttle")(lib)
    sizes <- pool$sizes[pool$sizes <= length(cluster)]
    system <- getFromNamespace(".create_linear_system", "scuttle")(
      scaled[keep, , drop = FALSE], average[keep], circle, sizes)
    # Exercise a wrap across the circular boundary and the largest factor discrepancy in this group.
    extreme <- which.max(abs(log(pool$factors[cluster] / (lib / mean(depth)))))
    for (cell in unique(cluster[c(circle[1], extreme)])) {
      feature <- rownames(y)[which.max(y[, cell])]       # Trace an observed count for each selected barcode.
      x <- pl_pool_trace(e, pool, feature, cell)
      stopifnot(length(x$windows) == 2L, x$eligible == sum(keep),
                length(intersect(x$windows[[1]]$ids, x$windows[[2]]$ids)) == 20L)
      for (w in x$windows) {
        actual <- cluster[as.numeric(system$design[w$row, ]) == 1]
        err <- abs(w$rhs - system$output[w$row])
        stopifnot(setequal(w$ids, actual), cell %in% actual, length(actual) == 21L,
                  err < 1e-12, abs(w$gene_sum - sum(y[feature, actual] / lib[actual])) < 1e-12)
        errors <- c(errors, err)
      }
      inspected <- c(inspected, cell)
    }
  }
  stopifnot(barcode %in% inspected)                       # Preserve coverage of the original regression cell.
  cat(sprintf("  %d windows across %d preclusters, max equation discrepancy %.3g\n",
              length(errors), length(groups), max(errors)))
})

check("unverified or missing scuttle metadata preserves fitted logs without inventing windows", {
  points <- pl_pool_points(e, pool)
  fitted <- pl_pool_trace(e, pool, gene, barcode)
  # These synthetic metadata changes exercise absent, ambiguous and unverified records.
  for (record in list(NULL, c(scran = "1.40.0"), c(scuttle = NA_character_),
                      c(scuttle = "1.24.1"), c(scuttle = "1.22.0", scuttle = "1.24.0"))) {
    unknown <- pool
    unknown$versions <- record
    x <- pl_pool_trace(e, unknown, gene, barcode)
    stopifnot(!length(x$windows), grepl("scuttle", x$reason, fixed = TRUE),
              identical(x$library_log, fitted$library_log), identical(x$scran_log, fitted$scran_log))
    z <- list(info = list(scran = unknown), barcode = barcode, gene = gene)
    html <- as.character(pl_pool_calculation(z, points, x)) # Rendering the explanation must also remain safe.
    stopifnot(grepl("Pooled log", html, fixed = TRUE), grepl(x$reason, html, fixed = TRUE),
              !grepl("Reconstructed", html, fixed = TRUE))
  }
})

check("invalid factors stop the trace and unavailable pool evidence stays unavailable", {
  bad <- pool
  bad$factors[1] <- 0                                     # Division by a fitted zero has no valid interpretation.
  err <- tryCatch(pl_pool_points(e, bad), error = conditionMessage)
  stopifnot(is.character(err), grepl("positive", err))
  bad <- pool
  bad$clusters <- bad$clusters[-1]                        # Do not silently drop unmatched groups.
  err <- tryCatch(pl_pool_points(e, bad), error = conditionMessage)
  stopifnot(is.character(err), grepl("ID|barcode|align", err))
  tiny <- pool
  tiny$clusters[] <- ids                                  # Synthetic singleton groups yield no overlapping windows.
  stopifnot(length(pl_pool_trace(e, tiny, gene, barcode)$windows) == 0L)
  # A single very large precluster undergoes an internal split that the saved labels cannot show.
  big <- pool
  large_ids <- paste0("cell", seq_len(3001L))
  ones <- setNames(rep(1, length(large_ids)), large_ids)
  big$factors <- ones
  big$clusters <- ones
  layer <- list(counts = matrix(ones, nrow = 1L, dimnames = list("gene", large_ids)), totals = ones)
  split <- pl_pool_trace(layer, big, "gene", large_ids[1])
  stopifnot(!length(split$windows), grepl("split", split$reason))
  unknown <- pool
  unknown$versions["scuttle"] <- "unverified"
  stopifnot(length(pl_pool_trace(e, unknown, gene, barcode)$windows) == 0L)
  local({
    old <- options(pencil.phase.max_mib = 0.001)          # Force a refusal before allocating a scaled subgroup.
    on.exit(options(old))
    limited <- pl_pool_trace(e, pool, gene, barcode)
    stopifnot(!length(limited$windows), is.finite(limited$scran_log), grepl("memory", limited$reason))
  })
})

check("linked log axes, keyboard cell choice, stale event rejection and hiding without a fit", {
  # Use the actual active log fit while inspecting a completed scran preview.
  selected <- rownames(e$counts)[order(Matrix::rowSums(e$counts), decreasing = TRUE)[1:60]]
  initial <- pl_fit(e, selected, npc = 5L)
  # Cause any unintended normalization call during selection to fail loudly.
  original_fit <- pl_scran_factors
  pl_scran_factors <- function(...) stop("Selecting a cell must never estimate factors again.")
  stopifnot(grepl("pool_plot", as.character(pl_pool_ui(identity))))
  testServer(function(input, output, session) {
    choice <- reactiveVal(barcode)                        # Simulate the common barcode control in Explore.
    method <- reactiveVal("scran")
    token <- reactiveVal("preview-1")                       # The trial can change without changing the capture.
    info <- reactiveVal(list(scran = pool))
    fit <- reactiveVal(initial)
    ctx <- list(pick = function(barcode) choice(barcode))
    lesson <- reactive(list(method = method(), info = info(), gene = gene, barcode = choice(),
      a = list(id = "pbmc", key = "capture", expr = e, fit = fit()), token = token()))
    pl_pool_server(input, output, session, ctx, lesson)
  }, {
    session$flushReact()
    panel <- output$pool_plot$coordmap$panels[[1]]
    axes <- panel$log
    stopifnot(isTRUE(output$pool_ready), axes$x == 10, axes$y == 10,
              grepl("Reconstructed", output$pool_math$html), grepl(barcode, output$pool_math$html, fixed = TRUE))
    choice(NULL)                                           # The selector can briefly be empty during a lookup.
    session$flushReact()
    stopifnot(nzchar(output$pool_plot$src), nzchar(output$pool_hint$html))
    # Convert a known cell to image pixels using Shiny's own log coordinate mapping.
    panel$x <- unname(depth[3] / mean(depth))
    panel$y <- unname(pool$factors[3])
    panel$coords_img <- getFromNamespace("scaleCoords", "shiny")(panel$x, panel$y, panel)
    panel$img_css_ratio <- list(x = 1, y = 1)
    # Shiny forwards a plot's panel variables with each click and hover, even if a newer fit has arrived.
    panel$pool_scope <- panel$panel_vars$pool_scope
    session$setInputs(pool_click = panel)
    stopifnot(identical(choice(), ids[3]), grepl("plLayerTable", output$pool_rows, fixed = TRUE))
    event <- list(id = ids[2], run = "pbmc", scope = pl_hash("preview-1", pool$factors, pool$clusters))
    session$setInputs(pool_rows_pick = event)              # Same event as choosing a table row by pressing Enter.
    stopifnot(identical(choice(), ids[2]))
    session$setInputs(pool_rows_pick = list(id = ids[3], run = "stale", scope = event$scope))
    stopifnot(identical(choice(), ids[2]))
    token("preview-2")
    session$flushReact()
    session$setInputs(pool_rows_pick = list(id = ids[4], run = "pbmc", scope = event$scope))
    stopifnot(identical(choice(), ids[2]))                  # A previous trial on the same capture is stale.
    # Deliver a delayed pointer event from preview-1 while preview-2 owns the same capture.
    session$setInputs(pool_click = panel, pool_hover = panel)
    if (!identical(choice(), ids[2])) stop("A late plot click from preview-1 changed the barcode for preview-2.")
    stopifnot(!grepl(ids[3], output$pool_hint$html, fixed = TRUE))
    # Fresh events at those coordinates should still work when tagged by the newly rendered plot.
    panel$pool_scope <- output$pool_plot$coordmap$panels[[1]]$panel_vars$pool_scope
    stopifnot(identical(panel$pool_scope, pl_hash("preview-2", pool$factors, pool$clusters)))
    session$setInputs(pool_hover = panel)
    stopifnot(grepl(ids[3], output$pool_hint$html, fixed = TRUE))
    session$setInputs(pool_click = panel)
    stopifnot(identical(choice(), ids[3]))
    fit(NULL)                                             # A pending fit cannot expose a previous comparison.
    session$flushReact()
    stopifnot(!output$pool_ready)
    fit(initial)
    method("pearson")
    session$flushReact()
    stopifnot(!output$pool_ready)
    method("scran")
    info(NULL)
    session$flushReact()
    stopifnot(!output$pool_ready)
  })
  pl_scran_factors <- original_fit                         # Restore the package wrapper for any later checks.
})
stopifnot(identical(pl_hash(pool, e$counts), original))     # Every UI inspection must leave the fit untouched.
if (length(failures)) stop(length(failures), " scran explanation checks failed.", call. = FALSE)
