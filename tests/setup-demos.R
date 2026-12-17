# Run from the app root. Add the installed runtime as the only argument for three real archives.
# The fake network below writes exclusively to a disposable directory and never contacts a server.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
Sys.unsetenv("PENCIL_DEMO_DIR")
root <- tempfile("demo-root-")
failed <- character()
check <- function(name, expr) {
  tryCatch({ force(expr); cat("PASS", name, "\n") }, error = function(e) {
    failed <<- c(failed, name)
    cat("FAIL", name, conditionMessage(e), "\n")
  })
}
reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
ids <- c("protein", "baron", "pdc101")
check("pinned public HTTPS sources and exact sizes", {
  catalog <- pl_demo_catalog()
  stopifnot(identical(names(catalog), ids))
  for (id in ids) {
    e <- catalog[[id]]
    stopifnot(identical(e$id, id), grepl("^https://", e$url), grepl("^https://", e$source),
              grepl("^[0-9a-f]{64}$", e$sha256), identical(e$file, basename(e$url)),
              e$bytes == c(protein = 5537246, baron = 29122560, pdc101 = 18560546)[id])
  }
})
check("discovery is offline, tolerates missing data and respects the explicit directory", {
  stopifnot(!pl_demo_status("protein", root)$ok, !length(pl_demo_choices(root)), !dir.exists(root))
  reject(pl_demo_status("../protein", root))
  reject(pl_demo_data("protein", root))
  stopifnot(!dir.exists(root))
  Sys.setenv(PENCIL_DEMO_DIR = tempfile("alternate-"))
  stopifnot(identical(pl_demo_dir(root), Sys.getenv("PENCIL_DEMO_DIR")))
  Sys.unsetenv("PENCIL_DEMO_DIR")
})
check("failed, truncated and same-size corrupt transfers leave no installed file or partials", {
  item <- pl_demo_catalog()$protein
  for (bad in list(function(url, destfile) { writeBin(as.raw(1L), destfile); stop("interrupted") },
                   function(url, destfile) writeBin(as.raw(0L), destfile),
                   function(url, destfile) writeBin(raw(item$bytes), destfile))) {
    attempted <- FALSE
    reject(pl_demo_install("protein", root, download = function(url, destfile) {
      attempted <<- TRUE
      bad(url, destfile)
    }))
    stopifnot(attempted)
    stopifnot(!pl_demo_status("protein", root)$ok, !length(list.files(pl_demo_dir(root), all.files = TRUE, no.. = TRUE)))
  }
})
check("a damaged existing file is preserved and never loaded or silently replaced", {
  dir.create(pl_demo_dir(root), recursive = TRUE, showWarnings = FALSE)
  path <- pl_demo_status("baron", root)$path
  writeLines("keep me", path)
  attempts <- 0L
  reject(pl_demo_install("baron", root, function(...) {attempts <<- attempts + 1L}))
  reject(pl_demo_data("baron", root))
  stopifnot(attempts == 0L, !length(pl_demo_choices(root)), identical(readLines(path), "keep me"))
})
if (length(args)) check("verified local fixtures install once, with RNA-only linked observations and no sort labels", {
  library_root <- tempfile("verified-")
  for (id in ids) {
    src <- pl_demo_status(id, args[1])
    stopifnot(src$ok)
    fake <- function(url, destfile) {
      stopifnot(identical(url, pl_demo_catalog()[[id]]$url), file.copy(src$path, destfile))
      0L
    }
    installed <- pl_demo_install(id, library_root, fake)
    stopifnot(installed$ok, pl_demo_install(id, library_root, function(...) stop("duplicate download"))$ok)
  }
  stopifnot(identical(unname(pl_demo_choices(library_root)), c(ids[1:2], "pdc101_0", "pdc101_1")))
  reject(pl_demo_data("pdc101", library_root))
  for (id in ids[1:2]) {
    d <- pl_demo_data(id, library_root)
    stopifnot(identical(rownames(d$counts), d$features$feature_id), identical(colnames(d$counts), d$barcodes),
              all(d$features$type == "Gene Expression"), identical(pl_identity(d), d$identity),
              is.null(d$labels), !anyDuplicated(d$barcodes), !anyDuplicated(d$features$feature_id))
    if (id == "protein") {
      stopifnot(identical(dim(d$counts), c(33538L, 713L)), sum(d$counts) == 5167044,
                d$dropped_types[["Antibody Capture"]] == 17, sum(d$features$is_mt) == 13)
    } else {
      stopifnot(identical(dim(d$counts), c(20125L, 600L)), sum(d$counts) == 2839276,
                sum(d$counts["SST", ]) == 62440, all(is.na(d$features$is_mt)),
                identical(names(d$baron_rows), d$barcodes), identical(unname(d$baron_rows), 561:1160),
                identical(d$features$mtx_row, 4:20128),
                identical(d$barcodes[1], "human2_lib2:GAATGGAAAT-TCGTCATG"))
    }
    stopifnot(identical(d$example_id, id), !d$demo, !d$pbmc, !d$pbmc1k)
    d$labels <- blank_labels(d$barcodes)
    run <- run_pipeline(d, list(top_k = 20L, target_fixed = 10000))
    stopifnot(length(run$retained) == if (id == "protein") 565L else 594L)
    # Exercise the production worker payload on the exact RNA barcodes allowed by QC.
    settings <- list(n = 2000L, npc = 30L, scale = TRUE, seed = 42L)
    snapshot <- pl_snapshot(run, d$identity, settings, pl_versions())
    fit <- pl_compute(pl_payload(snapshot))$fit
    stopifnot(!is.null(fit), identical(rownames(fit$scores), run$retained), ncol(fit$scores) == 30L)
  }
})
if (length(failed)) stop(length(failed), " demo checks failed")
if (!length(args)) cat("Offline tests only. Pass a runtime path to require the three archive checks.\n")
