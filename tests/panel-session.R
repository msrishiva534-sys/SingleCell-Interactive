# Run from the project root with Rscript --vanilla tests/panel-session.R.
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
  session$setInputs(wh_draws=1, wh_control_seed=42, wh_tolerance=10, wh_prefix=42, wh_panel_example=1)
  study <- phase$withhold()
  check(length(study$panel$ids)==42L && sum(study$after[study$members])==237 && identical(state(),baseline),
        "panel result is attached to the existing read-only study")
  if (is.null(study$panel)) stop("No panel result. Later transitions did not run.")
  session$setInputs(wh_panel_ids=c("PPBP","PF4"), wh_control_seed=8, wh_prefix=41)
  check(identical(phase$withhold(),study), "new draft and random seed preserve the completed experiment")
  hold$delay <- TRUE
  session$setInputs(wh_panel_run=1)
  stopifnot(phase$registry$running(hold$key))
  session$setInputs(wh_cancel=1)
  hold$release <- TRUE
  session$elapse(850)
  check(is.null(phase$registry$get(hold$key)) && identical(phase$withhold(),study),
        "a late panel cannot overwrite a study after cancellation")
  session$setInputs(wh_panel_ids=c("GP9","unknown"), wh_panel_run=2)
  check(identical(phase$withhold(),study), "unavailable feature preserves the last success")
  session$setInputs(wh_panel_ids=c("PPBP","PF4"), wh_panel_run=3)
  pair <- phase$withhold()
  check(identical(pair$panel$ids,c("PPBP","PF4")) && pair$recipe$panel$seed==8 &&
          identical(state(),baseline), "the next panel uses the applied parent")
  # Exercise independent population assignments in reversed row order.
  path <- tempfile()
  df <- data.frame(capture=fit$capture, barcode=rev(ids), group=rep(c("secretA","secretB"),40))
  write.table(df,path,sep="\t",row.names=FALSE,quote=FALSE)
  session$setInputs(wh_labels=data.frame(name="groups.tsv",datapath=path,size=file.size(path)))
  session$setInputs(wh_panel_run=4)
  check(isTRUE(phase$withhold()$recipe$panel$stratified),"supplied population labels are used by barcode")
  session$setInputs(wh_clear_labels=1)
  check(is.null(phase$withhold()), "clearing external labels retires the label-dependent study")
  session$setInputs(wh_panel_run=5)
  stopifnot(!is.null(phase$withhold()$panel))
  session$setInputs(cl_seed=43, cl_run=1)
  check(is.null(phase$withhold()), "a new applied Leiden partition retires a panel")
})
if (length(failures)) stop(length(failures), " panel session checks failed.")
