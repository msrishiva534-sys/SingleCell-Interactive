# Run from SingleCell Interactive with Rscript --vanilla tests/e2e/test-qc-upload.R.
# Exercise raw-mode file handling with public PBMC counts and synthetic calls.
# The supplied small panel originally contains called cells. This is not a cell-calling benchmark.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
run <- function() {
  # Use a temporary copy and a fresh Chrome session. Close both on any failed assertion.
  copy <- tempfile("raw-browser-")
  stopifnot(dir.create(copy), all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "raw-qc", width = 1366, height = 920, load_timeout = 90000)
  on.exit(app$stop(), add = TRUE, after = FALSE)
  failures <- character()
  check <- function(label, condition) {
    if (!isTRUE(condition)) failures <<- c(failures, label)
    cat(if (isTRUE(condition)) "PASS" else "FAIL", label, "\n")
  }
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id))
  ready <- function() isTRUE(app$get_value(output = "explore-loaded"))
  # Upload actual files to the browser control rather than injecting metadata into Shiny.
  upload <- function(source) {
    app$upload_file("explore-files" = source)
    app$wait_for_idle()
    app$set_inputs("explore-filtered" = "raw", "explore-units" = "umi", "explore-raw_ok" = TRUE, wait_ = FALSE)
    app$wait_for_idle()
  }
  calls <- function(ids) {
    file <- tempfile(fileext = ".txt")
    writeLines(ids, file)
    app$upload_file("explore-called" = file)
    app$wait_for_idle()
    unname(tools::md5sum(file))
  }
  # Simulate a deliberately reordered call list. Matrix order still determines the candidate aliases.
  source <- normalizePath("data/examples/pbmc_small.tsv.gz")
  counts <- as.matrix(read.delim(source, row.names = 1, check.names = FALSE))
  ids <- colnames(counts)
  candidates <- ids[-2L]
  app$set_inputs(top = "explore")
  upload(source)
  check("Raw mode awaits a call list", !ready())
  calls(c(ids[1], ids[1]))
  check("A duplicate call blocks analysis", !ready() && nzchar(text("status")))
  calls(c(ids[1], "NO_SUCH_CELL"))
  check("A foreign barcode blocks analysis", !ready() && nzchar(text("status")))
  checksum <- calls(rev(candidates))
  check("A valid list recovers 79 candidate cells", ready() && grepl("of 79\\b", text("context")))
  stopifnot(ready())
  # Unequal MAD multipliers expose summaries that accidentally reuse the total-count setting.
  app$set_inputs("explore-pill" = "Quality control", "explore-nm_total" = 4.5,
                 "explore-nm_genes" = 2.5, "explore-nm_topk" = 1.5, wait_ = FALSE)
  # Wait for both revised settings in the rendered limits before exporting this run.
  app$wait_for_js("['2.5','1.5'].every(x=>document.getElementById('explore-q_limits')?.innerText.includes(x))",
                  timeout = 30000)
  check("The rendered QC limits show both independent multipliers", grepl("2.5", text("q_limits"), fixed = TRUE) &&
          grepl("1.5", text("q_limits"), fixed = TRUE))
  app$set_inputs("explore-pill" = "Compare & export")
  archive <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
  files <- utils::unzip(archive, exdir = tempfile("raw-export-"))
  # Cross-check the actual download against the uploaded matrix and original call file.
  path <- function(file) files[basename(files) == file]
  metrics <- read.csv(path("qc_metrics.csv"))
  limits <- read.csv(path("qc_limits.csv"), colClasses = c(ref_ids = "character"))
  params <- jsonlite::read_json(path("parameters.json"))
  alias <- paste0("bag", seq_along(candidates))
  check("The called-file checksum and all aliased depth values match the inputs",
        identical(checksum, params$settings$called_md5) && identical(metrics$barcode, alias) &&
          all(metrics$total == colSums(counts[, candidates, drop = FALSE])))
  payload <- paste(unlist(lapply(files[grepl("[.](csv|txt|json)$", files)], readLines)), collapse = " ")
  check("Default download omits original barcodes", !any(vapply(ids, grepl, logical(1), x = payload, fixed = TRUE)))
  refs <- strsplit(limits$ref_ids, ",", fixed = TRUE)
  check("The aliased reference lists agree with the denominators and unavailable MT",
        all(lengths(refs) == limits$n_ref) && all(is.na(metrics$mt_pct)) &&
          limits$n_ref[limits$metric == "mt"] == 0 && identical(refs[[which(limits$metric == "total")]], alias))
  lines <- readLines(path("methods.txt"))
  values <- as.numeric(unlist(regmatches(lines, gregexpr("[0-9]+([.][0-9]+)?", lines))))
  check("Downloaded methods document separate total, gene and concentration multipliers", all(c(4.5, 2.5, 1.5) %in% values))
  # A second matrix with shared barcodes must require a new call list for this upload.
  second <- tempfile(fileext = ".tsv")
  write.table(data.frame(gene = rownames(counts), counts[, -3], check.names = FALSE),
              second, sep = "\t", row.names = FALSE, quote = FALSE)
  upload(second)
  check("A different capture cannot silently reuse the first calls", !ready())
  calls(ids[1:2])
  check("A new list supplies exactly two candidates for the second matrix",
        ready() && grepl("of 2\\b", text("context")))
  if (length(failures)) stop(length(failures), " raw upload checks failed.")
}
run()
