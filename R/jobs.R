# Background jobs for fits after PCA and for optional backends.
# A result is stored under the key of the inputs that produced it. Views show
# only the key that matches the current inputs, so a late job can never
# replace a newer result. Optional backends always run in a separate R process,
# so a crash in a compiled dependency cannot take down the app.

pl_job_files <- c("phase_math.R", "phase_run.R", "graph_math.R", "norm_math.R", "annotate_math.R",
                  "annotate_backends.R", "artifact_math.R",
                  "scterrain.R", "normalization_guide.R", "normalization_landscape.R", "normalization_overlap.R", "withhold_refit.R", "withhold_study.R",
                  "panel_controls.R", "panel_study.R", "curve_study.R",
                  "pipeline.R", "qc.R", "review.R", "normalize.R", "import.R",
                  "normalization_populations.R", "research_sensitivity.R",
                  "research_de_math.R", "research_mast.R", "research_compare_math.R", "harmony_math.R",
                  "normalization_advisor.R")

# Function evaluated in the child. It sources the numerical files only.
pl_job_child <- function(project, files, libs, fun, args, limit) {
  .libPaths(libs)
  options(pencil.phase.max_mib = limit)
  loadNamespace("Matrix")
  for (f in files) {
    p <- file.path(project, "R", f)
    if (file.exists(p)) source(p, local = globalenv())
  }
  do.call(get(fun, envir = globalenv()), args)
}

pl_job_can_isolate <- function() nzchar(system.file(package = "callr"))

# Start one job. Returns a handle with a `poll()` and `cancel()`.
# mode = "inline" runs here and now; "process" blocks in a child; "background" detaches.
pl_job_start <- function(fun, args, key, label, mode = c("background", "process", "inline"),
                         project = getOption("pencil.project", normalizePath("."))) {
  mode <- match.arg(mode)
  started <- Sys.time()
  done <- function(value) list(key = key, label = label, started = started, state = "done",
                               value = value, poll = function() "done", cancel = function() invisible())
  failed <- function(msg) list(key = key, label = label, started = started, state = "failed",
                               error = msg, poll = function() "failed", cancel = function() invisible())
  wrap <- function(expr) tryCatch(done(expr), error = function(e) failed(conditionMessage(e)))
  if (mode == "inline") return(wrap(do.call(fun, args)))
  if (!pl_job_can_isolate())
    return(failed("This step runs in a separate R process and needs the callr package. Install callr locally."))
  child_args <- list(project = project, files = pl_job_files, libs = .libPaths(), fun = fun, args = args,
                     limit = getOption("pencil.phase.max_mib", 512))
  if (mode == "process") {
    return(tryCatch(done(callr::r(pl_job_child, child_args, libpath = .libPaths(), show = FALSE)),
      error = function(e) failed(pl_job_reason(e))))
  }
  # A launch error (e.g. no writable worker directory) must not terminate the Shiny session.
  proc <- tryCatch(callr::r_bg(pl_job_child, child_args, libpath = .libPaths(), supervise = TRUE),
                   error = function(e) e)
  if (inherits(proc, "error")) return(failed(pl_job_reason(proc)))
  env <- new.env()
  env$state <- "running"
  list(key = key, label = label, started = started, process = proc, env = env,
       poll = function() {
         if (env$state != "running") return(env$state)
         if (proc$is_alive()) return("running")
         res <- tryCatch(list(ok = TRUE, value = proc$get_result()), error = function(e) list(ok = FALSE, error = pl_job_reason(e)))
         if (res$ok) { env$value <- res$value; env$state <- "done" } else { env$error <- res$error; env$state <- "failed" }
         env$state
       },
       cancel = function() { if (proc$is_alive()) proc$kill(); env$state <- "cancelled"; invisible() })
}

pl_job_value <- function(job) if (!is.null(job$env)) job$env$value else job$value
pl_job_error <- function(job) if (!is.null(job$env)) job$env$error else job$error

pl_job_reason <- function(e) {
  msg <- conditionMessage(e)
  parent <- e$parent
  if (!is.null(parent)) msg <- conditionMessage(parent)
  if (grepl("crash|exit status|killed|signal", msg, ignore.case = TRUE))
    msg <- paste("The separate R process stopped unexpectedly. Your session is unaffected.", msg)
  sub("^! ", "", msg)
}

# Session-local registry. `store` holds finished results by key; `failures`
# holds the reason for the last failure per key; `jobs` holds running handles.
pl_job_registry <- function(session) {
  store <- shiny::reactiveVal(list())
  failures <- shiny::reactiveVal(list())
  jobs <- shiny::reactiveVal(list())
  put <- function(key, value) { s <- store(); s[[key]] <- value; store(s) }
  forget <- function() {
    for (j in shiny::isolate(jobs())) try(j$cancel(), silent = TRUE)
    jobs(list()); store(list()); failures(list())
  }
  finish <- function(job) {
    state <- job$poll()
    if (state == "done") {
      put(job$key, pl_job_value(job))
      f <- failures(); f[[job$key]] <- NULL; failures(f)
    } else if (state == "failed") {
      f <- failures(); f[[job$key]] <- list(reason = pl_job_error(job), label = job$label, at = Sys.time()); failures(f)
    }
    state
  }
  run <- function(fun, args, key, label, mode) {
    if (!is.null(shiny::isolate(store())[[key]])) return(invisible("cached"))
    if (!is.null(shiny::isolate(jobs())[[key]])) return(invisible("running"))
    job <- pl_job_start(fun, args, key, label, mode)
    state <- job$poll()
    if (state == "running") { j <- shiny::isolate(jobs()); j[[key]] <- job; jobs(j) } else finish(job)
    invisible(state)
  }
  cancel <- function(prefix = "") {
    j <- shiny::isolate(jobs())
    hit <- names(j)[startsWith(names(j), prefix)]
    for (k in hit) {
      j[[k]]$cancel()
      f <- shiny::isolate(failures()); f[[k]] <- list(reason = "Cancelled. No partial result was kept.", label = j[[k]]$label, at = Sys.time()); failures(f)
    }
    jobs(j[setdiff(names(j), hit)])
  }
  # Retire exactly one superseded preview without touching the graph or other backends.
  discard <- function(key) shiny::isolate({
    if (is.null(key)) return(invisible(NULL))             # There may be no pending or displayed trial.
    j <- jobs()                                           # Read handles without subscribing the caller.
    if (!is.null(j[[key]])) {
      try(j[[key]]$cancel(), silent = TRUE)               # A child can exit while cancellation is requested.
      j[[key]] <- NULL                                    # Never poll a retired handle, even after a failed kill.
      jobs(j)
    }
    s <- store()                                          # Free the old trial graph as soon as it is replaced.
    if (!is.null(s[[key]])) { s[[key]] <- NULL; store(s) }
    f <- failures()                                       # A failure message belongs to that attempt alone.
    if (!is.null(f[[key]])) { f[[key]] <- NULL; failures(f) }
  })
  shiny::observe({
    j <- jobs()
    if (!length(j)) return()
    shiny::invalidateLater(400, session)
    shiny::isolate({
      left <- list()
      for (k in names(j)) if (finish(j[[k]]) == "running") left[[k]] <- j[[k]]
      if (length(left) != length(j)) jobs(left)
    })
  })
  session$onSessionEnded(function() for (j in shiny::isolate(jobs())) try(j$cancel(), silent = TRUE))
  list(store = store, failures = failures, jobs = jobs, run = run, cancel = cancel, forget = forget, discard = discard,
       get = function(key) if (is.null(key)) NULL else store()[[key]],
       failure = function(key) if (is.null(key)) NULL else failures()[[key]],
       running = function(key) !is.null(key) && !is.null(jobs()[[key]]),
       put = put)
}

# Choose where a numerical fit runs. Small fits stay inline for responsiveness.
pl_job_mode <- function(cells) {
  if (isTRUE(getOption("pencil.jobs.inline", FALSE))) return("inline")
  if (cells > getOption("pencil.jobs.background_cells", 600) && pl_job_can_isolate()) "background" else "inline"
}
# Backends always leave the app process. Tests can request a blocking child.
pl_backend_mode <- function() if (isTRUE(getOption("pencil.jobs.inline", FALSE))) "process" else "background"
