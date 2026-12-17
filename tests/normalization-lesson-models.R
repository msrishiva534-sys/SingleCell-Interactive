# From the project root run Rscript --vanilla tests/normalization-lesson-models.R.
# This checks the numerical lessons against live package output on one public capture.
suppressPackageStartupMessages(library(shiny))             # Load the same rendering helpers as the app.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
# Collect independent failures while preserving a failing exit code.
failures <- character()
check <- function(label, expr) {
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
# Missing quantities must fail the check, even if the other values match exactly.
near <- function(x, y) {
  stopifnot(length(x) == length(y), length(y) > 0L, all(is.finite(x)), max(abs(x - y)) < 1e-9)
}
# An unavailable model should explain the problem without substituting log values.
unavailable <- function(x) {
  stopifnot(identical(x$available, FALSE), is.character(x$reason), nzchar(x$reason),
            is.null(x$value) || is.na(x$value))
}

# Fit exactly one baseline with full RNA denominators and a small PCA panel.
data <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
data$labels <- blank_labels(data$barcodes)
data$features$is_mt <- startsWith(data$features$name, "MT-")
run <- run_pipeline(data, list(top_k = 20L, target_fixed = 10000))
snapshot <- pl_snapshot(run, pl_identity(data), list(n = 100L, npc = 10L, scale = TRUE, seed = 42L), pl_versions())
base <- c(snapshot, pl_compute(pl_payload(snapshot)))
counts <- run$branch                                    # Every gene contributes to the cell total.
depth <- Matrix::colSums(counts)
graph <- pl_graph(base$fit$scores, 5L, 5L, "cosine", fit_key = base$key)
stopifnot(ncol(counts) == 1064L, nrow(counts) == 33538L)
# Request an actual preview and the exact layer that can become active.
preview <- function(method) {
  pl_representation(counts, base$fit$scores, method, n_genes = 100L, baseline_graph = graph,
                    baseline_genes = base$fit$genes, keep_fit = TRUE)
}

check("scran preview and adoption use the barcode's actual mean-one factor", {
  trial <- preview("scran")
  pool <- trial$info$scran
  # Choose a barcode where relative depth differs appreciably from the fitted factor.
  cell <- names(which.max(abs(depth / mean(depth) - pool$factors)))
  gene <- rownames(counts)[which.max(counts[, cell])]    # Use a measured positive count.
  y <- as.numeric(counts[gene, cell])
  factor <- pool$factors[[cell]]
  stopifnot(y > 0, abs(mean(pool$factors) - 1) < 1e-12, abs(depth[[cell]] / mean(depth) - factor) > 1e-5)
  active <- pl_adopt_preview(base, graph, trial, "Pooled counts")
  # Both routes must use the same fitted layer, even when the selected gene is outside PCA.
  for (x in list(pl_method_trace(base, "scran", gene, cell, trial$info, trial$values),
                 pl_method_trace(active, "scran", gene, cell))) {
    stopifnot(isTRUE(x$available))
    near(x$observed, as.numeric(run$raw[gene, cell]))
    near(x$y, y)
    near(x$n, depth[[cell]])
    near(x$factor, factor)
    near(x$value, log1p(y / factor))
    near(x$value, trial$values[gene, cell])
  }
  # Corrupt only the selected estimate while leaving the earlier preview values untouched.
  for (bad in c(0, -1, Inf, NA_real_)) {
    info <- trial$info
    info$scran$factors[cell] <- bad
    unavailable(pl_method_trace(base, "scran", gene, cell, info, trial$values))
  }
  # A missing factor cannot be recovered from its former array position.
  info$scran$factors <- pool$factors[names(pool$factors) != cell]
  unavailable(pl_method_trace(base, "scran", gene, cell, info, trial$values))
})

check("SCT v2 trace reconstructs the fitted mean, variance floor, signed residual and clipping", {
  trial <- preview("sct")
  info <- trial$info
  active <- pl_adopt_preview(base, graph, trial, "SCT recipe")
  genes <- rownames(trial$values)                         # Use fitted feature IDs, never gene symbols.
  pars <- info$model_pars_fit[genes, , drop = FALSE]
  # Reconstruct every fitted mean from the v2 design matrix, using all measured RNA for depth.
  design <- rbind(1, log10(depth))
  mu <- exp(pars[, c("(Intercept)", "log_umi"), drop = FALSE] %*% design)
  model_var <- mu + mu^2 / pars[, "theta"]                 # Infinite dispersion gives the Poisson limit.
  variance <- pmax(model_var, info$set_min_var)            # Apply the fitted floor before standardizing.
  y <- as.matrix(counts[genes, , drop = FALSE])
  residual <- (y - mu) / sqrt(variance)
  bounds <- info$clip                                     # Use package bounds, not Seurat wrapper defaults.
  clipped <- pmin(pmax(residual, bounds[1]), bounds[2])
  near(clipped, trial$values)                              # Check all entries before testing the selected examples.
  # Probe a zero below expectation, the largest positive deviation and a floor-limited gene.
  rows <- unique(c(which(y == 0)[1L], which.max(residual), which(model_var < info$set_min_var)[1L]))
  stopifnot(!anyNA(rows), length(bounds) == 2L, identical(info$solver, info$arguments$method))
  for (i in rows) {
    position <- arrayInd(i, dim(y))
    gene <- genes[position[1]]
    cell <- colnames(counts)[position[2]]
    for (x in list(pl_method_trace(base, "sct", gene, cell, info, trial$values),
                   pl_method_trace(active, "sct", gene, cell))) {
      stopifnot(isTRUE(x$available), identical(x$solver, info$arguments$method))
      near(x$observed, as.numeric(run$raw[gene, cell]))
      near(x$y, y[i])
      near(x$n, depth[[cell]])
      near(x$mu, mu[i])
      near(x$variance, variance[i])
      near(x$residual, residual[i])
      near(x$bounds, bounds)
      near(x$value, clipped[i])
    }
  }
  # Distinguish genes below the detection filter from eligible genes outside the selected layer.
  for (gene in c(setdiff(rownames(counts), info$eligible_genes)[1], setdiff(info$eligible_genes, genes)[1])) {
    stopifnot(!is.na(gene))
    unavailable(pl_method_trace(active, "sct", gene, colnames(counts)[1]))
  }
  cat(sprintf("SCT %s · solver %s · %d values · %d floored · %d clipped · max absolute error %.3g\n",
              as.character(packageVersion("sctransform")), info$solver, length(y),
              sum(model_var < info$set_min_var), sum(clipped != residual), max(abs(clipped - trial$values))))
})
# A matching value at one cell cannot prove the saved model has complete parameters.
check("incomplete SCT fits cannot claim to reconstruct a residual", {
  # Select a gene/cell where missing clipping or floor could otherwise go unnoticed.
  i <- which(y == 0 & model_var > info$set_min_var & abs(residual) < bounds[2])[1]
  stopifnot(!is.na(i))
  position <- arrayInd(i, dim(y))
  gene <- genes[position[1]]
  cell <- colnames(counts)[position[2]]
  for (field in c("solver", "clip", "set_min_var", "model_pars_fit")) {
    damaged <- info
    # Drop the slope or one piece of essential metadata while preserving stored values.
    if (field == "model_pars_fit") {
      damaged$model_pars_fit <- damaged$model_pars_fit[, c("(Intercept)", "theta")]
    } else {
      damaged[[field]] <- NULL
    }
    unavailable(pl_method_trace(base, "sct", gene, cell, damaged, trial$values))
  }
})

check("invalid analytic dispersion or clipping cannot produce a finite-looking answer", {
  # Use a positive row to keep this test independent of all-zero gene handling.
  gene <- base$fit$genes[1]
  cell <- colnames(counts)[1]
  for (bad in list(list(theta = -100), list(theta = NA_real_), list(clip = -1))) {
    unavailable(pl_method_trace(base, "pearson", gene, cell, bad))
  }
})
# Exercise the UI formatter even for unusable metadata. An error must not hide the explanation.
check("SCT lesson renders absent settings and malformed limits as unavailable", {
  # Use the real package fit above at a measured, selected entry.
  x <- list(a = active, method = "sct", gene = genes[1], barcode = colnames(counts)[1],
            info = trial$info, values = trial$values, genes = trial$genes, origin = "Active analysis")
  for (field in c("valid", "clip", "arguments")) {
    item <- x                                              # Keep corruption local to one check.
    if (field == "clip") item$info$clip <- "bad"           # Must not pass to a numeric formatter.
    if (field == "arguments") item$info$arguments <- NULL   # The recorded fit settings are incomplete.
    z <- pl_method_trace(active, "sct", item$gene, item$barcode, item$info, item$values)
    html <- as.character(htmltools::renderTags(pl_lesson_body(item, shiny::NS("lesson")))$html)
    if (field == "valid") {
      stopifnot(z$available, grepl(z$solver, html, fixed = TRUE))
    } else {
      unavailable(z)
      stopifnot(grepl(z$reason, html, fixed = TRUE))
    }
  }
})
# The process must fail if either method's lesson skipped or misrepresented the fitted values.
if (length(failures)) stop(length(failures), " normalization model lesson checks failed.", call. = FALSE)
