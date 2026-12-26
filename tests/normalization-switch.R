# Run from the project root with Rscript --vanilla tests/normalization-switch.R.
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

# Delay delivery of a real preview. Keep the calculation and the job registry unchanged.
hold <- new.env(parent = emptyenv())
hold$delay <- FALSE
launch <- pl_job_start
pl_job_start <- function(fun, args, key, label, mode, ...) {
  job <- launch(fun, args, key, label, mode, ...)
  if (!hold$delay || fun != "pl_representation") return(job)
  stopifnot(job$poll() == "done")                         # An unrelated worker failure cannot satisfy this test.
  hold$key <- key
  hold$release <- FALSE
  hold$delay <- FALSE
  job$poll <- function() if (hold$release) "done" else "running"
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
  # Create a small, deterministic graph and both layouts before changing methods.
  session$setInputs(gr_npcs = 10, gr_k = 5, gr_metric = "cosine", um_epochs = 30,
                    um_seed = 17, cl_seed = 93, cl_res = 0.7, gr_all = 1)
  # Collect the actual objects so empty or relabelled maps cannot satisfy equality checks.
  state <- function() list(a = phase$active(), g = graph$graph(), two = graph$map2(),
                           three = graph$map3(), groups = graph$part(), run = run())
  baseline <- state()
  original_keys <- names(phase$registry$store())           # A round trip must release all trial-only graph objects.
  stopifnot(!is.null(baseline$groups), !is.null(baseline$two), !is.null(baseline$three))
  # Test the new controls separately from behavior, including workflows where a graph exists.
  layout <- as.character(exploreUI("explore"))
  for (button in c("rp_name", "rp_apply", "rp_return")) {
    check(grepl(paste0("explore-", button), layout, fixed = TRUE), paste("Control exists", button))
  }
  # One real trial from a frozen starting fit. A preview is not an adoption.
  preview <- function(method) {
    session$setInputs(rp_change = method, rp_run = pl_or(input$rp_run, 0) + 1)
    values <- Filter(function(x) !is.null(x$trial_graph), phase$registry$store())
    stopifnot(length(values) == 1L)
    values[[1L]]
  }
  apply_trial <- function(name) session$setInputs(rp_name = name, rp_apply = pl_or(input$rp_apply, 0) + 1)
  previous <- function() session$setInputs(rp_return = pl_or(input$rp_return, 0) + 1)
  pearson <- preview("pearson")
  check(identical(state(), baseline), "Preview does not mutate fitted state or decisions")
  apply_trial("  ")
  check(identical(state(), baseline), "Empty run name is refused")
  apply_trial("Residuals A")
  adopted <- state()
  check(identical(adopted$a$normalization$method, "pearson") &&
        identical(adopted$a$normalization$name, "Residuals A"), "Adopt the named Pearson trial")
  check(!is.null(pearson$values) && identical(adopted$a$expr$values, pearson$values) &&
        identical(adopted$a$fit, pearson$fit), "Use the exact preview values, basis and scores")
  check(identical(adopted$g$idx, pearson$new_idx) && identical(adopted$g$W, pearson$trial_graph$W) &&
        identical(adopted$g$G, pearson$trial_graph$G), "Use the exact preview neighbors and weights")
  check(!identical(adopted$a$key, fit$key) && identical(adopted$g$fit_key, adopted$a$key),
        "The new graph belongs to its active fit")
  check(!is.null(adopted$two) && !is.null(adopted$three) && !is.null(adopted$groups) &&
        !identical(adopted$two, baseline$two) && !identical(adopted$three, baseline$three) &&
        !identical(graph$part_key(), NULL), "Both UMAP fits and a partition exist on the new graph")
  check(identical(adopted$run$branch, baseline$run$branch) && identical(adopted$run$review, baseline$run$review) &&
        identical(adopted$run$raw, baseline$run$raw), "Imported counts, accepted layer and QC are unchanged")
  # Exercise two ways to retire an in-flight method change before its result becomes visible.
  for (action in c("cancel", "edit")) {
    hold$delay <- TRUE
    session$setInputs(rp_change = if (action=="cancel") "wagner" else "target_median", rp_run = input$rp_run + 1)
    stopifnot(phase$registry$running(hold$key), !output$rp_ready)
    if (action == "cancel") session$setInputs(rp_cancel = 1) else session$setInputs(rp_change = "sct")
    hold$release <- TRUE                                  # A late completion must not repopulate the registry.
    session$elapse(800)
    apply_trial("Late result")
    check(is.null(phase$registry$get(hold$key)) && !phase$registry$running(hold$key) &&
            identical(state(), adopted), paste("Late result after", action, "leaves the active run intact"))
  }
  # History is metadata only. A successful adoption may not hide abandoned comparisons.
  log <- read.csv(output$rp_history_csv)
  check(identical(log$Status,c("Adopted","Cancelled","Cancelled")) &&
    identical(log$Method,c("pearson","wagner","target_median")) &&
    all(log$Seed == fit$fit$seed) && !any(c("Capture","Name","Gene_IDs") %in% names(log)),
    "Preview history retains cancelled methods and seeds without private fields")
  # A second switch must not lose the intermediate run. Preserve control changes as real client echoes.
  median_trial <- preview("target_median")
  apply_trial("Panel median")
  session$setInputs(target_rule = "median")
  mid <- state()
  check(identical(mid$a$normalization$method, "target_median") && isTRUE(mid$a$expr$target == 180) &&
        identical(mid$g$idx, median_trial$new_idx), "Switch from signed residuals to the median log target")
  previous()
  session$setInputs(target_rule = "fixed")
  check(identical(state(), adopted) && !is.null(adopted$a$normalization),
        "First return restores Pearson plus its graph, both maps, groups and run")
  previous()
  check(identical(state(), baseline), "Second return restores the complete starting analysis")
  check(setequal(original_keys, names(phase$registry$store())),
        "Returning retires trial graphs, map buffers and partitions")
  # A new transform on the median baseline must keep its depth, original log layer and reversible graph.
  preview("target_median")
  apply_trial("Reference at the panel median")
  session$setInputs(target_rule = "median")
  reference_fit <- state()
  ft <- preview("freeman_tukey")
  check(identical(state(), reference_fit) && ft$target == 180, "Preview preserves the median baseline")
  apply_trial("Square root at the panel median")
  switched <- state()
  check(identical(switched$a$expr$method, "freeman_tukey") && identical(switched$a$expr$values, ft$values) &&
        identical(switched$a$expr$log, reference_fit$a$expr$log) && identical(switched$g$idx, ft$new_idx) &&
        !is.null(switched$groups) && !is.null(switched$two) && !is.null(switched$three),
        "Adopt the square-root fit with both maps, graph and partition")
  previous()
  check(identical(state(), reference_fit), "Return restores the entire median log run")
  previous()
  session$setInputs(target_rule = "fixed")
  check(identical(state(), baseline), "Return again restores the starting log run")
  # Replacing a preview choice or the applied graph must prevent adoption of stale data.
  preview("pearson")
  session$setInputs(rp_change = "sct")
  apply_trial("Wrong method")
  check(identical(state(), baseline), "An edited method cannot adopt the previous preview")
  session$setInputs(rp_change = "pearson", gr_k = 6, gr_build = 2)
  rebuilt <- state()
  apply_trial("Wrong graph")
  check(identical(state(), rebuilt), "A graph replacement retires the old preview")
  # A failed retry on an unchanged reference must not strand the last usable preview.
  saved <- preview("pearson")
  budget <- options(pencil.phase.max_mib = 0.0001)        # Reject only this retry, before materializing a dense layer.
  tryCatch(session$setInputs(rp_run = input$rp_run + 1), finally = options(budget))
  stopifnot(grepl("Stopped", as.character(output$rp_status$html), fixed = TRUE))
  check(isTRUE(output$rp_ready) && identical(state(), rebuilt), "The previous matching preview is usable after a failed retry")
  apply_trial("After retry")
  check(identical(phase$active()$fit, saved$fit), "Adoption after a retry uses the previous successful fit")
})
pl_job_start <- launch                                     # Release the test-only timing hook.
if (length(failures)) stop(sprintf("%d switching checks failed", length(failures)))
