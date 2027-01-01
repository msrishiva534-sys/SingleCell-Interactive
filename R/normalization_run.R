# Turn a completed preview into an immutable fit. This function does not read browser
# inputs or call a solver. It can fail without changing the previous analysis.
pl_adopt_preview <- function(parent, graph, trial, title) {
  # Refuse an unlabelled result. Use plain text when displaying the user-supplied name.
  title <- trimws(title)
  if (length(title) != 1L || is.na(title) || !nzchar(title)) stop("Give the analysis a name.")
  method <- trial$change
  preset <- identical(method, "wagner")
  if (!isTRUE(method %in% pl_preview_methods)) stop("Choose a normalization method to use for analysis.")
  ids <- parent$run$retained                             # Cell identities and order never change during normalization.
  fit <- trial$fit                                       # Keep the precise basis, signs, means and divisors.
  g <- trial$trial_graph                                 # Keep both directed weights and their fuzzy union.
  if (is.null(fit) || is.null(trial$values) || is.null(g) || isTRUE(trial$detached))
    stop("Preview this method against the current graph before using it.")
  # Check both axes and the graph that the researcher actually saw, including its distance rule.
  # Only the named preset is allowed to change scaling when adopting a normalization.
  if (!preset && !identical(trial$scale, parent$settings$scale))
    stop("The preview used different PCA scaling. Preview again with the current settings.")
  expected <- graph$settings
  if (preset) {
    expected$metric <- "euclidean"
    if (isTRUE(trial$scale) || !isTRUE(trial$target == stats::median(parent$expr$totals)) ||
        !identical(trial$genes, setdiff(rownames(parent$expr$counts), fit$dropped)))
      stop("The all-gene preset no longer matches this analysis.")
  }
  if (!identical(graph$fit_key, parent$key) || !identical(graph$idx, trial$base_idx) ||
      !identical(g$settings, expected) || !identical(g$ids, ids) || !identical(g$idx, trial$new_idx) ||
      !identical(rownames(fit$scores), ids) || !identical(colnames(trial$values), ids) ||
      !identical(fit$genes, trial$genes) || !all(fit$genes %in% rownames(trial$values)))
    stop("The preview and active fit no longer agree. Preview again.")
  # A log switch or the median square-root preset also updates the teaching log layer.
  r <- parent$run
  expr <- parent$expr
  log_method <- method %in% pl_log_methods
  fixed <- trial$info$fixed_target
  if (!is.null(fixed) && (!isTRUE(trial$target == fixed) ||
      !(method == "target_fixed" && fixed %in% c(1000,10000) ||
        method == "freeman_tukey" && fixed == 10000 && isTRUE(trial$info$target == fixed))))
    stop("The fixed target does not match the preview. Preview again.")
  if (method == "target_fixed" && is.null(fixed) && !isTRUE(trial$target == r$settings$target_fixed))
    stop("The sidebar target has changed. Preview again.")
  if (method == "freeman_tukey" && is.null(fixed) && !isTRUE(trial$target == expr$target))
    stop("The reference depth has changed. Preview Freeman–Tukey again.")
  if (log_method || preset || !is.null(fixed)) {
    if (!is.null(fixed)) r$settings$target_fixed <- fixed
    r$settings$target_rule <- if (method == "target_median" || preset) "median" else "fixed"
    r$target <- trial$target                             # This target was calculated on the retained layer.
    r$id <- run_hash(r$settings)                         # Match the existing QC run's identity rule.
    expr$log <- if (log_method) trial$values else pl_expression(r)$log                             # The full log matrix includes non-PCA marker genes.
    expr$target <- r$target
  }
  expr$method <- if (preset) "freeman_tukey" else method                                  # Distinguish the PCA input from the teaching log layer.
  expr$values <- trial$values                            # Never log residuals or overwrite the imported matrix.
  prior <- parent$normalization                          # Capture the original controls for a chain of switches.
  info <- trial$info
  if (!method %in% c("sct", "wagner"))
    info$feature_rule <- pl_or(prior$info$feature_rule, "deviance")          # A frozen SCT mask remains an SCT-derived mask.
  step <- list(method = method, name = title, target = if (method %in% pl_depth_methods || preset) r$target,
               graph_settings = graph$settings)
  # Replay needs the starting graph. Save the actual preset graph separately for reporting.
  if (!is.null(fixed)) step$fixed_target <- fixed
  if (preset) step$adopted_graph_settings <- g$settings
  # Preserve the chronological recipe without retaining previous matrices inside each fit.
  meta <- c(step, list(layer = trial$layer, info = info, versions = trial$versions,
    parent_key = parent$key, parent_settings = pl_or(prior$parent_settings, parent$settings),
    parent_target = pl_or(prior$parent_target, list(target_rule = parent$run$settings$target_rule,
      target_fixed = parent$run$settings$target_fixed, target = parent$run$target)),
    path = c(prior$path, list(step)), withheld = character()))
  # Compute a separate control identity for the existing log sidebar and QC machinery.
  source <- list(hash = parent$source, capture = parent$capture)
  controls <- parent$settings
  if (preset) controls$scale <- FALSE
  a <- pl_snapshot(r, source, controls, parent$versions)
  a$control_key <- a$key                                  # Edits to counts, QC, scaling or model controls hide this fit.
  a$expression <- pl_hash(a$mask, method, expr$target, trial$versions, trial$values)
  a$feature <- pl_hash(a$mask, info$feature_rule, fit$genes)
  # A named analysis has its own namespace for maps, partitions and exported provenance.
  a$key <- pl_hash("normalization-v1", a$control_key, a$expression, a$feature, parent$key, step, fit$scores)
  a$id <- paste0("fit-", substr(a$key, 1L, 10L))
  a$normalization <- meta
  a$expr <- expr
  a$fit <- fit
  a$features <- parent$features                           # Count deviance remains a separate, diagnostic statistic.
  if (is.null(a$features$deviance_selected)) a$features$deviance_selected <- a$features$selected
  a$features$selected <- a$features$gene %in% fit$genes    # Summaries must describe the actual fitted feature set.
  if (length(controls$include_genes)) {
    # Frozen transforms inherit the previous reasons. Presets and SCT rerank the features.
    if (preset) a$features$marker_added <- FALSE
    if (method == "sct")
      a$features$marker_added <- a$features$selected & a$features$gene %in% info$marker_added
  }
  if (log_method || preset || !is.null(fixed)) a$features$zero_variance <- unname(pl_moments(Matrix::t(expr$log))$sd == 0)
  a
}

# A normalization checkpoint belongs to exactly one source and one artifact branch.
# Shiny objects are referenced until a user edits them. Do not serialize the imported
# matrix or worker handles into a session history.
pl_normalization_session <- function(input, session, ctx, phase, annot, set_rule, revoke) {
  graph <- ctx$graph
  history <- reactiveVal(list())                        # Newest checkpoint comes first.
  waiting <- reactiveVal(NULL)                          # Saved graph waiting for client-side QC controls to match.

  clear <- function() {
    history(list())                                     # A new upload must never recover a previous capture.
    waiting(NULL)
  }
  observeEvent(ctx$source_token(), clear(), ignoreInit = TRUE, priority = 75)
  checkpoint <- function() {
    a <- ctx$active()
    if (is.null(a$fit)) return(NULL)
    review <- annot$checkpoint()                        # Preserve reviewed labels, undo history and marker panels.
    predictions <- annot$runs()                         # Keep completed predictions only. Never resurrect a pending job.
    results <- lapply(names(predictions), ctx$registry$get)
    names(results) <- names(predictions)
    results <- Filter(Negate(is.null), results)
    list(fit = a, state = phase$checkpoint(), graph = graph$checkpoint(), review = review,
         predictions = predictions[names(results)], results = results,
         gene = ctx$gene(), barcode = ctx$barcode(), focus = ctx$focus(), token = ctx$source_token())
  }
  # Per-cell predictions can be reused on identical counts. Majority votes depend on a specific partition.
  review_for <- function(saved, switching = FALSE) {
    annot$reset_review(saved$review)                     # Clear pending edits and stale cluster selections.
    runs <- saved$predictions
    if (switching) runs <- Filter(function(x) !isTRUE(x$settings$majority_voting), runs)
    for (key in names(runs)) ctx$registry$put(key, saved$results[[key]])
    annot$runs(runs)                                    # Update annotations only after their cell rows are available.
  }
  # Restoring a parent can take several browser messages. Keep its graph unavailable until the fit matches.
  observe({
    saved <- waiting()
    if (is.null(saved) || !identical(saved$fit$key, ctx$active()$key)) return()
    waiting(NULL)
    graph$restore(saved$graph)                          # Reuse the saved maps and partitions, including old seeds.
    review_for(saved)
    if (length(saved$focus$genes))
      ctx$set_focus(saved$focus$ids, saved$focus$label, saved$focus$from, saved$focus$genes)
    else ctx$set_focus(saved$focus$ids, saved$focus$label, saved$focus$from)
    phase$pick(gene = saved$gene, barcode = saved$barcode)
  }, priority = -5)

  resume <- function(saved) {
    set_rule(saved$fit$run$settings$target_rule, saved$fit$run$settings$target_fixed)        # Keep sidebar target, run and log trace synchronized.
    phase$resume_fit(saved$fit, saved$state)            # Includes manual QC, pins, locked fit and prior decision.
    waiting(saved)                                      # Graph restoration follows the controller's identity check.
  }
  previous <- function() {
    stack <- history()
    if (!length(stack)) return()                         # Repeated clicks cannot cross an artifact boundary.
    saved <- stack[[1L]]
    if (!identical(saved$token, ctx$source_token()) || !phase$compatible(saved$fit$run))
      stop("Reopen the original capture and called-cell list before returning.")
    revoke()                                            # Real barcode export always requires fresh consent.
    resume(saved)
    history(stack[-1L])                                 # Pop only after validating the source.
  }
  use <- function(trial, name) {
    if (!is.null(waiting()) || !is.null(phase$busy())) stop("Wait for the current operation to finish.")
    saved <- checkpoint()
    if (is.null(saved)) stop("Fit the current data first.")
    a <- pl_adopt_preview(saved$fit, saved$graph$graph, trial, name)
    # Estimate retained buffers conservatively. Do not charge the same imported counts for each checkpoint.
    bytes <- function(item) as.numeric(object.size(list(
      item$fit$expr$values, item$fit$fit, item$fit$features, item$fit$normalization,
      item$graph, item$results, item$review)))             # Include sparse edges, maps, partitions and predictions.
    retained <- sum(vapply(history(), bytes, numeric(1))) + bytes(saved) + as.numeric(object.size(trial))
    if (retained / 2^20 > pl_memory_limit())
      stop("Retaining this run and its history exceeds the memory limit. Return to an earlier run or reduce the fit.")
    # Finish validation before publishing. Roll back a synchronous dispatch failure as one operation.
    tryCatch({
      set_rule(a$run$settings$target_rule, a$run$settings$target_fixed)
      phase$use_fit(a)
      graph$use_preview(trial$trial_graph, a$key, saved$graph)
      review_for(saved, switching = TRUE)
    }, error = function(e) {
      resume(saved)
      stop(conditionMessage(e), call. = FALSE)
    })
    history(c(list(saved), history()))                  # Retain exact parent objects, never an approximate refit.
    ctx$set_focus(NULL)                                 # A selection from an old cluster has no meaning on this graph.
    revoke()
  }
  # Suspend the entire normalization history on artifact adoption. Phase 1 still owns the artifact parent.
  suspend <- function(include_plain=FALSE) {
    # An ordinary map may be the source of a selection. Preserve its exact saved coordinates.
    if (!length(history()) && is.null(ctx$active()$normalization) &&
        (!include_plain || is.null(ctx$active()$fit))) return(NULL)
    current <- checkpoint()
    if (is.null(current)) stop("Recover the current normalization before adopting an artifact result.")
    list(current = current, stack = history())
  }
  reinstate <- function(saved) {
    history(saved$stack)                                # Restore the independent stack for this parent only.
    resume(saved$current)
  }
  # Only the immediate parent of this active, named normalization belongs to the comparison.
  parent <- reactive({
    stack <- history()
    if (!length(stack) || !is.null(waiting())) return(NULL)  # Avoid exposing a checkpoint during restoration.
    saved <- stack[[1L]]
    if (identical(saved$token, ctx$source_token()) &&
        identical(saved$fit$key, ctx$active()$normalization$parent_key)) saved
  })
  list(use = use, previous = previous, parent = parent, available = reactive(length(history()) > 0L),
       suspend = suspend, reinstate = reinstate, clear = clear)
}
