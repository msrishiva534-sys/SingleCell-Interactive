# Run from the project root with Rscript --vanilla tests/normalization-rollback.R.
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

# Simulate just one synchronous failure. Other calculations use the original launcher.
probe <- new.env(parent = emptyenv())
probe$fail <- FALSE
probe$injected <- FALSE
start_job <- pl_job_start
pl_job_start <- function(fun, args, key, label, mode, ...) {
  if (probe$fail && identical(fun, "pl_leiden")) {
    # Return the same failed handle that a package error produces in inline mode.
    probe$injected <- TRUE
    return(list(key = key, label = label, error = "Simulated partition failure",
                poll = function() "failed", cancel = function() invisible()))
  }
  start_job(fun, args, key, label, mode, ...)
}
# Capture the explanation for a refused action as well as checking actual state.
showNotification <- function(ui, ...) {
  probe$messages <- c(probe$messages, as.character(ui))
  shiny::showNotification(ui, ...)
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
  stopifnot(!is.null(baseline$groups), !is.null(baseline$two), !is.null(baseline$three))
  # Lock a genuine reference and generate a valid recipe from the same capture.
  session$setInputs(lock = 1)
  path <- tempfile(fileext = ".json")
  recipe <- pl_recipe(run(), phase$snapshot(), phase$active(), input$gene, input$bc)
  jsonlite::write_json(recipe, path, auto_unbox = TRUE, digits = NA, null = "null", na = "null")
  # A malformed recipe would falsely appear to have been refused for being a competing restore.
  stopifnot(is.list(pl_read_recipe(path, run(), phase$snapshot())))
  session$setInputs(recipe = data.frame(name = "recipe.json", size = file.size(path),
                                         type = "application/json", datapath = path))
  # Use the actual preview and apply controls so eligibility and rollback run together.
  adopt <- function(label) {
    session$setInputs(rp_change = "pearson", rp_run = pl_or(input$rp_run, 0) + 1)
    stopifnot(output$rp_ready)
    session$setInputs(rp_name = label, rp_apply = pl_or(input$rp_apply, 0) + 1)
  }
  # Fail after the graph and independent maps are constructed, before a partition can be saved.
  probe$fail <- TRUE
  adopt("Fail during Leiden")
  probe$fail <- FALSE
  stopifnot(probe$injected)
  check(identical(state(), baseline), "Failed dispatch restores the original fit, graph, both maps and partition")
  check(!ctx$normalization$available(), "Failed dispatch leaves no new normalization history")
  # Recover on an older implementation so each of the next checks still exercises a valid named fit.
  if (ctx$normalization$available()) session$setInputs(rp_return = 1)
  stopifnot(identical(state(), baseline))
  # Exercise both legacy restore routes independently, starting from the same locked reference.
  for (action in c("restore", "replay")) {
    adopt(paste("Review", action))
    named <- state()
    stopifnot(!is.null(named$a$normalization), !is.null(named$groups))
    probe$messages <- character()
    # Simulate a direct event so a hidden browser button cannot bypass the server-side guard.
    do.call(session$setInputs, stats::setNames(list(1), action))
    check(identical(state(), named) && ctx$normalization$available(),
          paste(action, "cannot replace the named analysis or discard its partition"))
    check(any(grepl("return|previous", probe$messages, ignore.case = TRUE)),
          paste(action, "explains how to return before restoring a different reference"))
    # The explicit return control is the only action that should unwind the named run.
    session$setInputs(rp_return = pl_or(input$rp_return, 0) + 1)
    stopifnot(identical(state(), baseline), !ctx$normalization$available())
  }
})
# Undo the test-local hooks for callers that source multiple checks in one R process.
pl_job_start <- start_job
showNotification <- shiny::showNotification
if (length(failures)) stop(sprintf("%d normalization rollback checks failed", length(failures)))
