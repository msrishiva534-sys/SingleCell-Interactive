# Run from the checkout with Rscript --vanilla tests/native-sct.R.
# Exercise the real SCTransform fallback in a fresh process. Never move or uninstall packages.
original <- normalizePath(find.package("sctransform"))  # Keep the same SCTransform build throughout.
view <- tempfile("native-sct-")                          # Only the temporary view contains links.
stopifnot(dir.create(view, mode = "0700"))
for (lib in setdiff(.libPaths(), .Library)) {
  # Mirror package search order, omitting only the optional accelerator.
  candidates <- setdiff(list.files(lib), c("glmGamPoi", list.files(view)))
  chosen <- candidates[file.exists(file.path(lib, candidates, "DESCRIPTION"))]
  if (length(chosen)) stopifnot(all(file.symlink(file.path(lib, chosen), file.path(view, chosen))))
}
.libPaths(view, include.site = FALSE)                    # R always appends its own system library.
if (length(find.package("glmGamPoi", quiet = TRUE)) || requireNamespace("glmGamPoi", quietly = TRUE))
  stop("This fallback check requires a clean R runtime without glmGamPoi in its system library.")
stopifnot(identical(normalizePath(find.package("sctransform")), original))
# Capture the environment and package version before doing any calculations.
cat("Library", .libPaths(), "\n")
cat("glmGamPoi unavailable, sctransform", as.character(packageVersion("sctransform")), "\n")
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
# Use the bundled 80-cell panel and fit the same fixed-target PCA as Explore.
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
run <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000))
snapshot <- pl_snapshot(run, pl_identity(panel), list(n = 50L, npc = 10L, scale = TRUE, seed = 42L), pl_versions())
base <- c(snapshot, pl_compute(pl_payload(snapshot)))
graph <- pl_graph(base$fit$scores, 5L, 5L, "cosine", fit_key = base$key)
stopifnot(ncol(run$branch)==80L, nrow(run$branch)==230L)
# Request all fitted parameters so the solver choice and residuals can be verified independently.
trial <- pl_representation(run$branch, base$fit$scores, "sct", n_genes = 50L,
                           baseline_graph = graph, baseline_genes = base$fit$genes, keep_fit = TRUE)
i <- trial$info
cat("Solver",i$solver,"arguments",i$arguments$method,"warnings",length(i$warnings),"messages",length(i$messages),"\n")
stopifnot(identical(i$solver,"nb_offset"), identical(i$solver,i$arguments$method),
          any(grepl("glmGamPoi",i$messages, fixed = TRUE)),all(is.finite(trial$values)))
# Reconstruct every selected value from the fitted parameters, preserving gene/cell order.
pars <- i$model_pars_fit[trial$genes,,drop = FALSE]
# Exponentiate the predicted log mean at each cell's observed log10 library size.
mu <- exp(pars[, c("(Intercept)", "log_umi"), drop=FALSE] %*% rbind(1,log10(Matrix::colSums(run$branch))))
# Apply the negative-binomial variance floor before standardizing the residuals.
var <- pmax(mu + mu^2 / pars[, "theta"], i$set_min_var)
raw <- (as.matrix(run$branch[trial$genes,]) - mu) / sqrt(var)
# Compare clipped values for all 50 genes and 80 cells, including zeros.
err <- max(abs(pmin(pmax(raw,i$clip[1]),i$clip[2]) - trial$values))
stopifnot(identical(dim(trial$values), c(50L, 80L)), is.finite(err), err < 1e-9)
cat("PASS native fallback,", length(trial$values), "values,",length(i$eligible_genes),"eligible, max error",err,"\n")
# Require the linked lesson to identify the same solver and reproduce the selected entry.
a <- pl_adopt_preview(base, graph, trial, "Native fallback test")
q <- pl_method_trace(a, "sct", trial$genes[1L], run$retained[1L])
stopifnot(isTRUE(q$available), identical(q$solver, "nb_offset"), abs(q$value - trial$values[1, 1]) < 1e-9)
cat("PASS native fallback lesson, solver", q$solver, "\n")
