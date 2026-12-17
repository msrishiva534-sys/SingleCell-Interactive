# From the application root, run Rscript --vanilla tests/e2e/test-panel.R.
# These are browser regression expectations for the bundled panel, not accuracy scores.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")

# Keep browser artifacts and worker files out of the application checkout.
run <- function() {
  copy <- tempfile("panel-browser-")
  stopifnot(dir.create(copy))
  # Copy the production app and its fixtures without replacing any worker or method.
  stopifnot(all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  # Start a private headless Chrome profile and always close it, even on timeout.
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  # Drive the temporary copy in this browser at a laptop-sized viewport.
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "panel", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 120000)
  # Stop the app before Chrome so a failing assertion cannot leave a server running.
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # Read what the browser rendered, reducing runs of whitespace around formatted numbers.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/\\s+/g,' ').trim() || ''", id))
  # A background PCA can outlast a button click. Wait for its actual completion message.
  wait_text <- function(id, expected, seconds = 30) {
    deadline <- Sys.time() + seconds
    repeat {
      value <- text(id)
      if (grepl(expected, value, fixed = TRUE)) return(invisible(TRUE))
      if (Sys.time() >= deadline) stop("Expected ", expected, " in ", id, ", observed ", value)
      Sys.sleep(0.15)
    }
  }
  # Report independent problems together, then return a nonzero exit status for any failure.
  failures <- character()
  check <- function(label, ok, detail = "") {
    if (!isTRUE(ok)) failures <<- c(failures, label)
    cat(if (isTRUE(ok)) "PASS" else "FAIL", label, detail, "\n")
  }
  # Switching tabs resumes suspended Shiny outputs, so wait before reading their contents.
  tab <- function(name) {
    app$set_inputs("explore-pill" = name, wait_ = FALSE)
    app$wait_for_idle()
  }
  # Require a visible control, not a matching ID hidden in a different tab.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "!!document.getElementById('explore-%s')?.getClientRects().length", id)))
  # Read a single output after completing an action, including a possible server redraw.
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  # Independent fixture from the handoff's ranked list. Keep the 42 IDs fixed before testing the app.
  counts <- as.matrix(read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE))
  anchor <- "ATCATCTGACACCA"
  pair <- c("PPBP", "PF4")
  chosen <- c("GP9", "GNG11", "CLU", "SDPR", "CD9", "SPARC", "HIST1H2AC",
               "CA2", "ITGA2B", "TUBB1", "NGFRAP1", "TMEM40", "NRGN", "PGRMC1",
               "TREML1", "PTCRA", "MYL9", "RUFY1", "NCOA4", "TPM4", "ACRBP",
               "ODC1", "TSC22D1", "PARVB", "FERMT3", "IFITM2", "TYROBP", "LGALS1",
               "GPX1", "S100A11", "CCL5", "HLA-DPA1", "NFKBIA", "ANXA2", "HLA-DRB1",
               "CTSS", "YWHAB", "SSR2", "EIF4A2", "EIF3G", "LTB", "HLA-DPB1")
  # Derive the reference and the trial from imported observations, without using the app's feature selection.
  masked <- counts[!rownames(counts) %in% pair, , drop = FALSE]
  reduced <- masked[!rownames(masked) %in% chosen, , drop = FALSE]
  ward_group <- function(m) {
    # Recompute denominators before log normalization and Euclidean Ward clustering on 30 scaled PCs.
    fit <- stats::prcomp(t(log1p(sweep(m, 2, 10000 / colSums(m), "*"))),
                         center = TRUE, scale. = TRUE, rank. = 30)
    groups <- stats::cutree(stats::hclust(stats::dist(fit$x), method = "ward.D2"), k = 5L)
    names(groups)[groups == groups[[anchor]]]
  }
  members <- ward_group(masked)
  ward <- ward_group(reduced)
  stopifnot(identical(dim(reduced), c(186L, 80L)), length(members) == 9L, all(members %in% ward),
            length(ward) == 17L, sum(masked[, members]) == 1438L, sum(reduced[, members]) == 237L)
  # The bundled fixture retains every original barcode, so public IDs follow imported column order.
  aliases <- setNames(paste0("bag", seq_len(ncol(counts))), colnames(counts))
  snapshot <- function() {
    tab("Compare & export")
    archive <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
    paths <- utils::unzip(archive, exdir = tempfile("panel-evidence-"))
    read <- function(name) read.csv(paths[basename(paths) == name], check.names = FALSE)
    parent <- list(scores = read("scores.csv"), graph = read("graph_edges.csv"), clusters = read("clusters.csv"))
    tab("Clusters")
    # Keep the files to inspect both the underlying rows and the scope of exported evidence.
    list(parent = parent, files = paths[startsWith(basename(paths), "withhold")], read = read)
  }
  # Wait for new totals because a pending worker deliberately leaves the previous result visible.
  result <- function() gsub(",", "", text("wh_result"), fixed = TRUE)
  number <- function(n, value = result()) grepl(sprintf("\\b%d\\b", n), value)
  wait_total <- function(n, previous = NULL) {
    deadline <- Sys.time() + 120
    while (identical(previous, result()) || !number(n)) {
      if (Sys.time() >= deadline) stop("Missing ", n, " in ", result(), " · ", text("wh_panel_status"))
      Sys.sleep(0.2)
    }
  }
  # Start on the 80-cell public fixture with the same fitted dimensions as the worked example.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait_text("context", "80 retained")
  click("fit")
  wait_text("fit_status", "Ready ·", 120)
  original <- text("fit_status")
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs" = 30, "explore-gr_k" = 15, "explore-gr_metric" = "euclidean",
                 "explore-bc" = anchor, "explore-gene" = "GP9", wait_ = FALSE)
  app$wait_for_idle()
  click("gr_build")
  wait_text("gr_status", "euclidean · 1,200 directed links")
  tab("Clusters")
  # Reapplying defaults need not trigger a server update. Wait for idle rather than a new value.
  app$set_inputs("explore-cl_res" = 1, "explore-cl_seed" = 42, wait_ = FALSE)
  app$wait_for_idle()
  click("cl_run")
  wait_text("cl_status", "Carried forward")
  wait_text("cl_marker_head", "9 cells")
  parent <- snapshot()$parent
  stopifnot(nrow(parent$graph) == 1200L, nrow(parent$scores) == 80L, nrow(parent$clusters) == 80L)
  # Make fixture failure distinguishable from missing controls or a failed comparison.
  source <- parent$clusters[[2L]]
  selected <- parent$clusters$barcode[source == source[match(aliases[[anchor]], parent$clusters$barcode)]]
  check("The active Leiden group contains the nine independent Ward barcodes", setequal(selected, aliases[members]))
  check("The ranked 42-gene action is available in Clusters", visible("wh_panel_example"))
  check("The custom panel action is available in Clusters", visible("wh_panel_run"))
  if (length(failures)) stop("The required panel controls or fixture are missing. Later checks did not run.")
  # Keep this browser exercise quick. The numerical suite examines more seeds and control attempts.
  app$set_inputs("explore-wh_draws" = 1, wait_ = FALSE)
  app$wait_for_idle()
  click("wh_panel_example")
  wait_total(237L)
  check("The lesson shows both frozen group depths", grepl("Panel", result(), fixed = TRUE) && number(1438L))
  check("Both Ward and Leiden overlap denominators are visible",
        grepl("\\b9\\s*/\\s*17\\b", result()) && grepl("\\b9\\s*/\\s*19\\b", result()))
  wait_text("wh_trace", anchor)
  check("The anchor depth is recomputed after all 42 rows leave",
        number(sum(masked[, anchor]), text("wh_trace")) && number(sum(reduced[, anchor]), text("wh_trace")))
  check("A poor control match is disclosed", grepl("unmatched", text("wh_controls_summary"), ignore.case = TRUE))
  lesson <- snapshot()
  check("The panel trial preserves the original scores, graph and partition", identical(lesson$parent, parent))
  check("The actual download includes panel and control tables",
        all(c("withhold_controls.csv", "withhold_panel.csv", "withhold_cells.csv") %in% basename(lesson$files)))
  # Rebuild the counts and detection balances from the original selected rows, matched by stable feature ID.
  features <- lesson$read("withhold_panel.csv")
  inside <- masked[features$gene, members, drop = FALSE]
  outside <- masked[features$gene, setdiff(colnames(counts), members), drop = FALSE]
  check("All 42 exported genes reproduce the original counts and detections",
        nrow(features) == length(chosen) && setequal(features$gene, chosen) &&
          all(c("input_in", "input_out", "detected_in", "detected_out") %in% names(features)) &&
          all(features$input_in == rowSums(inside)) && all(features$input_out == rowSums(outside)) &&
          all(features$detected_in == rowSums(inside > 0)) && all(features$detected_out == rowSums(outside > 0)))
  # One requested draw yields a size-only comparison and a separately evaluated disjoint match.
  attempts <- lesson$read("withhold_controls.csv")
  random <- attempts[attempts$strategy == "random", , drop = FALSE]
  matched <- attempts[attempts$strategy == "matched", , drop = FALSE]
  check("One control of each kind is recorded with its outcome",
        nrow(attempts) == 2L && length(unique(attempts$id)) == 2L && nrow(random) == 1L &&
          nrow(matched) == 1L && random$status == "ok" && is.finite(random$jaccard) && is.finite(random$ward))
  # A disjoint set can remove at most the remaining 237 counts. No matched outcome is supported here.
  check("Impossible matching never turns into a fabricated Jaccard value",
        matched$status == "unmatched" && isFALSE(matched$matched) && matched$target_in == sum(inside) &&
          (is.na(matched$removed_in) || matched$removed_in <= sum(reduced[, members])) &&
          is.na(matched$jaccard) && is.na(matched$ward))
  # Compare every cell against row removal in the source matrix. Aliases are the join key.
  cells <- lesson$read("withhold_cells.csv")
  index <- match(aliases, cells$barcode)
  check("All 80 depth pairs match the independently reduced input", nrow(cells) == 80L && !anyNA(index) &&
        all(cells$before[index] == colSums(masked)) && all(cells$after[index] == colSums(reduced)))
  group <- unique(cells$trial_cluster[cells$member])
  check("The trial adds ten outsiders and loses none of the original nine",
        setequal(cells$barcode[cells$member], aliases[members]) && length(group) == 1L &&
          sum(cells$trial_cluster == group) == 19L)
  # Scan all study outputs, including control metadata and both ends of every edge.
  payload <- paste(unlist(lapply(lesson$files, readLines)), collapse = " ")
  check("Default exports contain no source barcodes",
        !any(vapply(colnames(counts), grepl, logical(1), x = payload, fixed = TRUE)))
  # Select the original pair without recomputing the old study, then launch a fresh comparison.
  old <- result()
  app$set_inputs("explore-wh_panel_ids" = pair, wait_ = FALSE)
  app$wait_for_idle()
  check("Draft panel edits leave the completed experiment intact", identical(old, result()))
  click("wh_panel_run")
  wait_total(2026L, old)
  check("The two-gene experiment starts from the full active panel", number(1438L) &&
        grepl("Panel", result(), fixed = TRUE) && grepl("\\b9\\s*/\\s*9\\b", result()))
  # Check the submitted IDs from the downloaded result, independent of the multi-select's displayed text.
  custom <- snapshot()
  pair_ids <- custom$read("withhold_panel.csv")$gene
  pair_cells <- custom$read("withhold_cells.csv")
  index <- match(aliases, pair_cells$barcode)
  check("The custom trial removes only PPBP and PF4 across every barcode",
        length(pair_ids) == 2L && setequal(pair_ids, pair) && nrow(pair_cells) == 80L && !anyNA(index) &&
          all(pair_cells$before[index] == colSums(counts)) && all(pair_cells$after[index] == colSums(masked)))
  # Switching back to a single gene must retire panel-specific controls and downloads.
  app$set_inputs("explore-gene" = "GP9", "explore-bc" = anchor, wait_ = FALSE)
  app$wait_for_idle()
  click("wh_run")
  wait_text("wh_result", "Single gene", 90)
  check("GP9 alone uses only the active reference", number(2026L) && number(1989L))
  final <- snapshot()
  check("Panel files retire when the single-gene study takes over",
        !any(c("withhold_panel.csv", "withhold_controls.csv") %in% basename(final$files)))
  check("No comparison changed the active analysis", identical(original, text("fit_status")) &&
        identical(final$parent, parent))
  check("No visible Shiny output errors", isTRUE(app$get_js(
    "[...document.querySelectorAll('.shiny-output-error')].every(el => !el.getClientRects().length || !el.innerText.trim())")))
  if (length(failures)) stop(sprintf("%d panel browser checks failed", length(failures)))
}
run()
