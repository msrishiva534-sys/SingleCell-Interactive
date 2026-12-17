# Run from the project root with Rscript --vanilla tests/withhold-session.R.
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
  if (!hold$delay || fun != "pl_withhold_study") return(job)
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
  session$setInputs(bc = "ATCATCTGACACCA", gene = "GP9", fit = 1)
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
  session$setInputs(gr_npcs = 30, gr_k = 15, gr_metric = "euclidean", um_epochs = 30,
                    um_seed = 17, cl_seed = 42, cl_res = 1, gr_all = 1)
  # Collect the actual objects so empty or relabelled maps cannot satisfy equality checks.
  state <- function() list(a = phase$active(), g = graph$graph(), two = graph$map2(),
                           three = graph$map3(), groups = graph$part(), run = run())
  baseline <- state()
  session$setInputs(pill = "Clusters")
  check(is.function(phase$withhold), "Clusters exposes a read-only withholding result")
  if (!is.function(phase$withhold)) stop("No withholding result. Later session checks did not run.")
  # A completed example is separate from the active fit and its stored graphs.
  session$setInputs(wh_example = 1)
  saved <- phase$withhold()
  check(isTRUE(saved$example) && identical(saved$omitted,c("PPBP","PF4","GP9")) &&
          identical(state(),baseline), "example retains parent QC, scores, maps and partition")
  session$setInputs(gene = "GNG11", bc = ids[2])
  check(identical(saved, phase$withhold()), "changing focus does not rewrite or relabel a saved trial")
  # A failed trial cannot replace the last successful one.
  previous_budget <- getOption("pencil.phase.max_mib")
  options(pencil.phase.max_mib=0.00001)
  session$setInputs(wh_run = 1)
  options(pencil.phase.max_mib=previous_budget)
  check(identical(saved, phase$withhold()) && identical(state(),baseline), "low-memory rejection leaves the parent and prior result intact")
  # Hold a finished result and explicitly discard it before its simulated delivery.
  hold$delay <- TRUE
  session$setInputs(wh_run = 2)
  stopifnot(!hold$delay, phase$registry$running(hold$key))
  session$setInputs(wh_cancel = 1)
  hold$release <- TRUE
  session$elapse(850)
  check(is.null(phase$registry$get(hold$key)) && identical(phase$withhold(),saved), "late delivery after cancellation cannot replace a study")
  # Choose a group independently of the selected cell, as a researcher can in the cluster size table.
  label <- names(graph$part()$sizes)[2L]
  session$setInputs(cl_size_pick = list(id=label,run=graph$part_key()), gene="GP9", wh_run=3)
  trial <- phase$withhold()
  check(setequal(trial$members, names(baseline$groups$membership)[baseline$groups$membership==label]) &&
          identical(trial$omitted,"GP9") && identical(state(),baseline), "regular trial follows the selected marker group and stable gene ID")
  # Only applied partition changes invalidate results. A release after the new fit must be invisible.
  session$setInputs(cl_seed=43)
  check(identical(trial,phase$withhold()),"a draft seed cannot retire the study")
  hold$delay <- TRUE
  session$setInputs(wh_run=4)
  stopifnot(phase$registry$running(hold$key))
  session$setInputs(cl_run=1)
  hold$release <- TRUE
  session$elapse(850)
  check(is.null(phase$withhold()) && is.null(phase$registry$get(hold$key)), "partition replacement retires both pending and finished results")
  session$setInputs(wh_run=5)
  stopifnot(!is.null(phase$withhold()))
  session$setInputs(target_fixed=5000)
  session$setInputs(target_fixed=10000)
  check(is.null(phase$withhold()), "returning edited settings to the same values cannot expose stale results")
})
if (length(failures)) stop(length(failures), " session checks failed.")
