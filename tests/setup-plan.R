# Run from the checkout in a fresh process with a private, initially empty home.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R", full.names = TRUE, pattern = "[.]R$")) source(f)
root <- tempfile("Setup with spaces ")
Sys.setenv(PENCIL_SETUP_HOME = root, PENCIL_DEMO_DIR = file.path(root, "data"))
failed <- character()
check <- function(label, f) {
  tryCatch({force(f);cat("PASS", label, "\n")}, error = function(e) {
    failed <<- c(failed, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
reject <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))
check("Basic and Full never opt the user into external datasets", {
  a <- pl_setup_plan("basic", "singler")
  b <- pl_setup_plan("full")
  stopifnot(identical(a$steps, "core"), identical(b$steps, c("core","analysis","singler","celltypist")),
            a$bytes == 0, b$bytes == 0, !dir.exists(root))
})
check("Custom quotes only missing archives, removes duplicates and rejects arbitrary input", {
  p <- pl_setup_plan("custom", "singler", c("protein","protein","baron","pdc101"))
  stopifnot(identical(p$groups,"singler"), length(p$steps) == 5L, p$bytes == 53220352)
  reject(pl_setup_plan("bad"))
  reject(pl_setup_plan("custom","system"))
  reject(pl_setup_plan("custom",NULL,"../example"))
})
check("Offline checks never write completion markers or run the downloader", {
  p <- pl_setup_plan("basic", demos = "protein")
  r <- pl_setup_execute(p, verify = TRUE)
  stopifnot(!r$ok, !dir.exists(root), any(grepl("protein", names(r$errors))))
})
check("A failed optional step cannot mark setup complete or hide a later result", {
  p <- pl_setup_plan("full")
  visited <- character()
  result <- pl_setup_execute(p, handler = function(step, verify, root) {
    visited <<- c(visited,step)
    if (step == "singler") stop("test download failed")
    "Test only"
  })
  stopifnot(!result$ok, identical(visited, p$steps), !file.exists(pl_setup_marker()), grepl("test download failed",result$errors[["singler"]]))
})
check("A lock prevents a second session from installing into the same library", {
  first <- pl_setup_acquire(root)
  reject(pl_setup_acquire(root))
  first()
})
check("Successful Basic launch is remembered and verification leaves the record alone", {
  # Seed only after the empty-home, failed-step and lock checks have run.
  source("tests/helpers/setup-home.R", local = TRUE)
  fixture <- setup_test_library(root)
  p <- pl_setup_plan("basic")
  stopifnot(pl_setup_execute(p)$ok, file.exists(pl_setup_marker()), !pl_setup_first())
  saved <- readLines(pl_setup_marker())
  stopifnot(pl_setup_execute(p, verify = TRUE)$ok, identical(readLines(pl_setup_marker()), saved))
  fixture$verify()  # Neither Basic nor Verify should rewrite existing packages.
})
check("Baron backtrace gives original CSV field and line, including zeros", {
  x <- classroom_data("data/classroom")
  x$format <- "baron"
  x$features$mtx_row <- seq_len(nrow(x$features)) + 3L
  x$baron_rows <- setNames(101:110, colnames(x$counts))
  r <- run_pipeline(x)
  z <- as.character(backtrace_html(r, rownames(x$counts)[1], colnames(x$counts)[1]))
  stopifnot(grepl("CSV line 101, field 4",z), !grepl("matrix.mtx",z,fixed=TRUE))
  # Mia has a measured zero in the fourth classroom column, hence line 104 in this fixture.
  zero <- as.character(backtrace_html(r, "G01", "Mia"))
  stopifnot(x$counts["G01","Mia"] == 0, grepl("CSV line 104, field 4 contains 0", zero, fixed = TRUE))
})
if (length(failed)) stop(length(failed), " installer checks failed.")
