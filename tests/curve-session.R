# Run from the project root with Rscript --vanilla tests/curve-session.R.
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
  session$setInputs(wh_example = 1)
  saved <- phase$withhold()
  stopifnot(isTRUE(saved$example), identical(saved$gene,"GP9"))
  # The short guided path exercises the same child worker as the complete panel.
  session$setInputs(wh_draws=1, wh_control_seed=42, wh_tolerance=10, wh_prefix=3,
                    wh_curve=TRUE, wh_alternative="reverse", wh_panel_example=1)
  study <- phase$withhold()
  check(ncol(study$curve$cells)==32L && identical(state(),baseline),
        "the optional curve records four steps in both orders at four settings")
  if (is.null(study$curve)) stop("Missing curve. Later session checks did not run.")
  session$setInputs(wh_step=1, wh_metric="recovery", wh_path="reverse", wh_prefix=2, wh_alternative="shuffle")
  check(identical(study,phase$withhold()) && identical(state(),baseline),"view and draft edits leave results fixed")
  hold$delay <- TRUE
  session$setInputs(wh_panel_example=2)
  stopifnot(phase$registry$running(hold$key))
  session$setInputs(wh_cancel=1)
  hold$release <- TRUE
  session$elapse(850)
  check(is.null(phase$registry$get(hold$key)) && identical(phase$withhold(),study),
        "cancellation discards late curve results and keeps the prior success")
  session$setInputs(wh_alternative="invalid", wh_panel_example=3)
  check(identical(phase$withhold(),study),"invalid proposals preserve the completed study")
  session$setInputs(wh_curve=FALSE, wh_panel_example=4)
  check(is.null(phase$withhold()$curve) && length(phase$withhold()$gene)==2L,
        "an ordinary panel replaces the scan without inheriting its scores")
  session$setInputs(wh_curve=TRUE, wh_alternative="shuffle", wh_panel_ids=c("PPBP","PF4"), wh_panel_run=1)
  check(identical(phase$withhold()$recipe$curve$alternative,"shuffle") && identical(state(),baseline),
        "custom panels can run against the applied analysis")
  session$setInputs(cl_seed=43, cl_run=1)
  check(is.null(phase$withhold()),"a new partition retires all steps of the old experiment")
})
if(length(failures)) stop(length(failures)," curve session checks failed.")
