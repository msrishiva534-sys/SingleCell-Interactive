# BIO-7. The first 96 real columns of bundled 10x PBMCs with all 33,538 RNA features.
# The tiny sample sheet below deliberately invents donor/batch IDs to test the controls.
# It does not establish replication or a biological effect. No internet access is needed.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
upload_fixture <- function(work) {
  source <- "data/examples/pbmc1k_v3/filtered_feature_bc_matrix"
  input <- gzfile(file.path(source, "matrix.mtx.gz"), "rt")
  on.exit(close(input))
  x <- Matrix::readMM(input)[, 1:96, drop = FALSE]
  stopifnot(nrow(x) == 33538L, all(Matrix::colSums(x) > 0))
  Matrix::writeMM(x, file.path(work, "matrix.mtx"))
  barcode_file <- gzfile(file.path(source, "barcodes.tsv.gz"), "rt")
  on.exit(close(barcode_file), add = TRUE)
  barcodes <- readLines(barcode_file, n = ncol(x))
  writeLines(barcodes, file.path(work, "barcodes.tsv"))
  stopifnot(file.copy(file.path(source, "features.tsv.gz"), work))
  # Upload a genuine 10x archive through the file input rather than selecting the bundled demo.
  path <- file.path(work, "filtered.zip")
  zip::zip(path, c("matrix.mtx", "barcodes.tsv", "features.tsv.gz"), root = work)
  path
}

run <- function() {
  work <- tempfile("bio7-upload-")
  stopifnot(dir.create(work))
  on.exit(unlink(work, recursive = TRUE))
  path <- upload_fixture(work)
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close(), add = TRUE, after = FALSE)
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(".", name = "research-upload", width = 1440, height = 980,
                                    load_timeout = 90000, timeout = 30000)
  on.exit(app$stop(), add = TRUE, after = FALSE)
  id <- function(x) paste0("explore-", x)
  text <- function(x) app$get_js(sprintf(
    "document.getElementById('%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id(x)))
  expect <- function(x, needle, seconds = 45) {
    end <- Sys.time() + seconds
    while (!grepl(needle, text(x), fixed = TRUE)) {
      if (Sys.time() > end) stop("Expected ", needle, " in ", x, ". Saw ", substr(text(x), 1, 400))
      Sys.sleep(.2)
    }
  }
  click <- function(x, wait = TRUE) {
    app$wait_for_js(sprintf("!!document.getElementById('%s')?.getClientRects().length", id(x)))
    app$click(id(x), wait_ = FALSE)
    if (wait) app$wait_for_idle()
  }
  step <- function(x) {
    # A validation message is part of a recovery path. Any visible unhandled Shiny error fails the journey.
    errors <- app$get_js("Array.from(document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)')).filter(e=>e.getClientRects().length).map(e=>e.textContent).join(' ')")
    if (nzchar(trimws(errors))) stop(errors)
    app$set_inputs("explore-pill" = x)
    app$wait_for_idle()
  }
  expand <- function(x) {
    app$run_js(sprintf("(()=>{const d=document.getElementById('%s').closest('details'); if(!d.open) d.querySelector('summary').click()})()", id(x)))
    app$wait_for_idle()
  }
  gene <- function(key, symbol) {
    search <- "document.getElementById('explore-gene').selectize"
    app$run_js(sprintf("%s.onSearchChange('%s')", search, symbol))
    app$wait_for_js(sprintf("!!%s.options['%s']", search, key))
    app$set_inputs("explore-gene" = key)
    expect("md_body", symbol)
  }

  app$set_inputs(top = "explore")
  app$upload_file("explore-files" = path)
  app$wait_for_idle()
  app$set_inputs("explore-filtered" = "filtered", "explore-units" = "umi", "explore-correction" = "no",
                 "explore-raw_ok" = TRUE, "explore-nfeat" = 150, "explore-npc" = 10)
  expect("context", "retained of 96", 90)
  n <- as.integer(sub(".*?([0-9]+) retained of 96.*", "\\1", text("context"), perl = TRUE))
  stopifnot(n > 20, n <= 96)
  step("Normalize")
  expect("gd_head", "33,538")
  click("fit")
  # A pending fit says “Ready to run”. Only a completed fit has an ID to restore.
  expect("fit_status", "Ready · fit-", 120)
  original <- text("fit_status")
  step("Counts & models")
  gene("ENSG00000237613", "FAM138A")
  expect("md_body", "Pearson residual is undefined")
  # The upload has many unobserved genes. A requested zero cannot define a PCA direction.
  step("Select features")
  expect("fs_head", "ENSG00000237613")
  click("fs_marker_toggle")
  expect("fit_status","Outdated")
  click("fit")
  expect("fs_head","values do not vary",120)
  click("fs_marker_toggle")
  expect("fit_status","Outdated")
  click("fit")
  expect("fit_status",original,90)
  cat("PASS Uploaded all-zero marker is explained and the original fit can be recovered\n")
  step("Counts & models")
  gene("ENSG00000090382", "LYZ")
  expect("md_body", "Dots on one curve")
  app$wait_for_js("document.querySelector('#explore-md_resid img')?.naturalWidth > 0")
  cat("PASS Uploaded 10x archive, all-zero gene and restored LYZ residual plot\n")

  step("PCA")
  expect("p1_coords", "same distance as the blue")
  app$set_inputs("explore-p1_k" = 6)
  expect("p1_triangle", "first 6 PCs")
  stopifnot(!grepl("same distance as the blue", text("p1_coords"), fixed = TRUE))
  step("Artifacts")
  app$set_inputs("explore-am_group" = "all", "explore-am_markers" = "LYZ")
  expect("am_est", "cannot establish 100% contamination")
  expect("am_plot_guide", "PPBP (platelets)")
  step("Neighbors")
  app$set_inputs("explore-gr_npcs" = 8, "explore-gr_k" = 7)
  click("gr_all")
  expect("gr_status", paste(7*n, "directed links"), 90)
  step("UMAP")
  expect("um_overlap", "7 closest dots on the 2D map", 120)
  before <- text("um_overlap")
  step("Clusters")
  expect("cl_status", "modularity")
  groups <- text("cl_status")
  cat("PASS Visible vs retained PCs, self-comparison warning and seven-neighbor UMAP\n")

  step("Normalize")
  # The research question stays the same on an upload. The chart identifies the gene.
  expect("np_question", "Did we detect more of this gene because we captured more RNA?")
  expect("np_chart", "LYZ")
  stopifnot(app$get_js("!document.getElementById('explore-np_try')"))
  app$set_inputs("explore-rp_change" = "freeman_tukey", "explore-rp_name" = "Upload trial")
  click("rp_run")
  expect("rp_body", "Freeman", 90)
  stopifnot(identical(text("fit_status"), original))
  click("rp_apply")
  expect("rp_active", "Upload trial")
  stopifnot(!identical(text("fit_status"), original))
  click("rp_return")
  expect("fit_status", original)
  step("Clusters")
  expect("cl_status", groups)
  step("UMAP")
  expect("um_overlap", before)
  cat("PASS Freeman–Tukey preview, adoption and return to saved groups and map\n")
  source("tests/helpers/selection-journey.R",local=TRUE)

  step("Differential expression")
  app$set_inputs("explore-de_mode" = "conditions")
  expect("de_summary", "Upload the sample sheet")
  app$set_inputs("explore-de_mode" = "markers")
  expect("de_summary", "Both include zero counts")
  click("de_fit")
  expect("de_status", "Complete", 120)
  expect("de_trace", "detected")
  # The upload is public. Open template access just for these barcodes, then turn it off.
  step("Compare & export")
  app$set_inputs("explore-export_ids" = TRUE)
  step("Differential expression")
  expand("de_file")
  sheet <- read.delim(app$get_download(id("de_template"), filename = file.path(work, "template.tsv")))
  stopifnot(nrow(sheet) == 96)
  sheet$donor <- rep(c("testA","testB"), 48)
  sheet$batch <- rep(c("mockOne","mockTwo"), each = 48)
  sheet[c("sample","condition","cell_type","covariate")] <- ""
  tsv <- file.path(work, "simulated-labels.tsv")
  write.table(sheet, tsv, sep = "\t", row.names = FALSE, quote = FALSE)
  app$upload_file("explore-de_file" = tsv)
  expect("de_meta_status", "96 candidate cells matched")
  step("Integrate batches")
  expect("hb_status","Ready")
  click("hb_run")
  expect("hb_status","Compared",140)
  expect("hb_changes","neighbors unchanged")
  app$set_inputs("explore-hb_colour"="total")
  expect("hb_depth","selected cell")
  app$wait_for_js("document.getElementById('explore-hb_after').data?.some(t=>t.name==='Total counts')")
  save_figure("hb_after")
  shot("#explore-hb_changes","selection-harmony")
  hmenu <- "document.getElementById('explore-hb_groups').selectize"
  app$wait_for_js(sprintf("Object.keys(%s.options).length>0",hmenu))
  app$set_inputs("explore-hb_groups"=app$get_js(sprintf("Object.keys(%s.options)[0]",hmenu)))
  click("hb_highlight")
  expect("pop_summary","Harmony",8)
  step("UMAP")
  expect("um_overlap",before)
  app$set_inputs("explore-um_colour"="extra:harmony")
  app$wait_for_js("document.getElementById('explore-um_map').data?.some(t=>/^H[0-9]/.test(t.name))")
  save_figure("um_map","harmony-labels")
  click("pop_clear")
  step("Integrate batches")
  click("hb_clear")
  expect("hb_status","Ready")
  stopifnot(identical(text("fit_status"),original))
  cat("PASS On synthetic batch labels the linked Harmony map, mixed view, PNG and reset retain the parent analysis.\n")

  step("Normalize")
  expand("gd_data")
  app$set_inputs("explore-gd_group"="batch", "explore-gd_view"="top5")
  expect("gd_subset_controls","See the distribution")
  expand("gd_subset")
  expect("gd_subset_note", "mock")
  app$set_inputs("explore-gd_subset"="mockTwo")
  expect("gd_subset_note", "mockTwo")
  cat("PASS Missing study sheet explanation, descriptive markers and synthetic labels for a real count matrix\n")

  step("Compare & export")
  app$set_inputs("explore-export_ids" = FALSE)
  click("study_freeze")
  expect("study_reference", "Baseline")
  app$set_inputs("explore-study_methods" = c("scran","target_median"), wait_ = FALSE)
  app$wait_for_idle()
  # Wait for the study itself. An idle browser between jobs does not mean they finished.
  click("study_start", wait = FALSE)
  expect("study_progress", "Finished", 120)
  # Checkbox order can vary. The app keeps a success selected and failures in an expandable list.
  expect("study_table", "Failed")
  expect("study_table", "Complete")
  # A researcher should see the reason without having to hunt for a disclosure.
  stopifnot(isTRUE(app$get_js("document.querySelector('#explore-study_failures details').open")))
  why <- text("study_failures")
  if (!grepl("at least 200 cells|scran pooling needs", why)) stop("Unexpected failure reason: ", why)
  expect("study_readout", "What does this comparison suggest")
  expand("study_depth")
  expect("study_rho", paste(n, "cells"))
  expand("study_between")
  expect("study_between_guide", "ENSG00000090382")
  expect("study_between", "donor")
  expect("study_between", "batch")
  cat("PASS Small cohort refuses scran and recovers with median log, donor and batch summaries\n")

  expand("rs_panel")
  app$set_inputs("explore-rs_mode" = "qc", "explore-rs_levels" = ".75", wait_ = FALSE)
  app$wait_for_idle()
  click("rs_run")
  expect("rs_result", "Quality control repeated", 120)
  draws <- read.csv(app$get_download(id("rs_download"), filename = file.path(work, "history.csv")))
  stopifnot(nrow(draws) == 3, all(draws$status == "ok"), identical(draws$seed, c(0L, 17L, 18L)),
            all(draws$retention == c(1, .75, .75)), draws$links[1] == n*7,
            !any(c("settings","capture","marker","fit") %in% names(draws)))
  expand("rs_inspect")
  expect("rs_markers", "markers_kept")
  expand("rs_independent")
  app$set_inputs("explore-rs_kind" = "donor")
  expect("rs_evidence", "before QC")
  stopifnot(identical(text("fit_status"), original))
  step("PCA")
  cat("PASS Paired repeat-QC draws, marker recovery, donor coverage and public history\n")
}
run()
