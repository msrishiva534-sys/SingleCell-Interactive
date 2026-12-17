# From the application root, run Rscript --vanilla tests/e2e/test-withhold.R.
# These are browser regression expectations for the bundled panel, not accuracy scores.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")

# Keep browser artifacts and worker files out of the application checkout.
run <- function() {
  copy <- tempfile("withhold-browser-")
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
  app <- shinytest2::AppDriver$new(copy, name = "withhold", width = 1366, height = 920,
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
  # Build a reference without calling the app's grouping or feature-selection helpers.
  panel <- as.matrix(read.delim("data/examples/pbmc_small.tsv.gz", row.names = 1, check.names = FALSE))
  anchor <- "ATCATCTGACACCA"
  omit <- c("PPBP", "PF4")
  masked <- panel[!rownames(panel) %in% omit, , drop = FALSE]
  # Scale each measured column AFTER removing both rows, then calculate exact SVD scores.
  fit <- stats::prcomp(t(log1p(sweep(masked, 2, 10000 / colSums(masked), "*"))),
                       center = TRUE, scale. = TRUE, rank. = 30)
  groups <- stats::cutree(stats::hclust(stats::dist(fit$x), method = "ward.D2"), k = 5L)
  members <- names(groups)[groups == groups[[anchor]]]
  previous <- sum(masked[, members])
  removed <- sum(masked["GP9", members])
  stopifnot(identical(dim(panel), c(230L, 80L)), length(members) == 9L, previous == 1438L,
            removed == 37L, all(masked["GP9", members] > 0), sum(masked["GP9", ]) == removed)
  # Require the original scores, graph and partition to survive a hypothetical removal unchanged.
  snapshot <- function() {
    tab("Compare & export")
    archive <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
    paths <- utils::unzip(archive, exdir = tempfile("withhold-evidence-"))
    read <- function(name) read.csv(paths[basename(paths) == name], check.names = FALSE)
    z <- list(scores = read("scores.csv"), graph = read("graph_edges.csv"), clusters = read("clusters.csv"))
    tab("Clusters")
    # The optional study CSV lets us recompute a denominator from the actual exported trial assignments.
    list(parent = z, cells = if ("withhold_cells.csv" %in% basename(paths)) read("withhold_cells.csv"))
  }
  # Read displayed counts with or without a thousands separator, preserving distinct values.
  result <- function() gsub(",", "", text("wh_result"), fixed = TRUE)
  number <- function(n) grepl(sprintf("\\b%d\\b", n), result())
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
  check("Leiden and the independent Ward reference contain the same nine barcodes", {
    # This unfiltered fixture assigns shared aliases in imported column order.
    selected <- parent$clusters$barcode[parent$clusters[[2L]] == parent$clusters[[2L]][match(
      paste0("bag", match(anchor, colnames(panel))), parent$clusters$barcode)]]
    setequal(selected, paste0("bag", match(members, colnames(panel))))
  })
  check("The nine-cell exercise is available in Clusters", visible("wh_example"))
  check("The selected-gene action is available in Clusters", visible("wh_run"))
  if (!visible("wh_example") || !visible("wh_run"))
    stop("Withholding controls are absent. No refit, interaction or restoration assertion ran.")
  # Start elsewhere so the lesson must really select the worked barcode and GP9 in both shared controls.
  app$set_inputs("explore-bc" = setdiff(colnames(panel), members)[1], "explore-gene" = "CD79A", wait_ = FALSE)
  app$wait_for_idle()
  click("wh_example")
  wait_text("wh_result", "GP9", 90)
  check("The worked exercise starts with PPBP and PF4 omitted",
        all(vapply(omit, function(id) grepl(id, result(), fixed = TRUE), logical(1))))
  check("The result shows the independently calculated totals before and after GP9",
        number(previous) && number(previous - removed))
  check("The rerun recovered the original nine without extra members", grepl("\\b9\\s*/\\s*9\\b", result()))
  wait_text("wh_trace", anchor)
  check("The exercise selects its barcode and gene in the shared controls",
        identical(app$get_value(input = "explore-bc"), anchor) &&
          identical(app$get_value(input = "explore-gene"), "GP9"))
  # The selected cell's displayed denominator must use the masked layer and its post-GP9 depth.
  selected_depth <- sum(masked[, anchor])
  check("The selected barcode shows both strict depth denominators",
        all(vapply(c(selected_depth, selected_depth - masked["GP9", anchor]), function(n)
          grepl(sprintf("\\b%d\\b", n), text("wh_trace")), logical(1))))
  lesson <- snapshot()
  check("The exercise preserves the original fit and its edge and cluster files",
        identical(original, text("fit_status")) && identical(parent, lesson$parent))
  # Reconstruct the Jaccard denominator directly from the trial CSV, independent of group labels.
  cells <- lesson$cells
  ids <- paste0("bag", match(members, colnames(panel)))
  stopifnot(nrow(cells) == 80L, setequal(cells$barcode[cells$member], ids))
  best <- unique(cells$trial_cluster[cells$member])
  other <- setdiff(unique(cells$trial_cluster), best)[1L]
  stopifnot(length(best) == 1L, !is.na(other))
  outside <- cells$barcode[cells$trial_cluster == other]
  total <- length(union(ids, outside))
  # Compare against a disjoint group, then switch back without recomputing either model.
  app$set_inputs("explore-wh_compare" = as.character(other))
  wait_text("wh_match", "0 kept")
  check("A disjoint trial group has zero overlap and both groups in its denominator",
        grepl(sprintf("9 lost · %d gained · Jaccard 0 / %d", length(outside), total),
              text("wh_match"), fixed = TRUE) && number(previous - removed))
  app$set_inputs("explore-wh_compare" = as.character(best))
  wait_text("wh_match", "9 kept")
  check("Returning to the best match restores its full overlap without changing the study",
        grepl("0 lost · 0 gained · Jaccard 9 / 9", text("wh_match"), fixed = TRUE) && number(previous - removed))
  # Change a draft gene without relabeling the last successful experiment.
  app$set_inputs("explore-gene" = "CD79A", wait_ = FALSE)
  app$wait_for_idle()
  check("A draft selection leaves the completed GP9 exercise intact",
        number(previous - removed) && grepl("GP9", result(), fixed = TRUE))
  # Follow an actual keyboard selection in the count table to its source barcode.
  app$run_js("document.getElementById('explore-wh_rows').open = true")
  app$wait_for_idle()
  target <- app$get_js(r"--(
    (() => {
      const rows = [...document.querySelectorAll('#explore-wh_counts tbody tr[tabindex]')];
      const row = rows.find(el => el.cells[0].textContent !== 'ATCATCTGACACCA');
      if (!row) return null;
      row.focus();
      return row.cells[0].textContent;
    })()
  )--")
  stopifnot(length(target) == 1L, target %in% colnames(panel))
  session <- app$get_chromote_session()
  for (type in c("keyDown", "keyUp")) session$Input$dispatchKeyEvent(
    type = type, key = "Enter", code = "Enter", windowsVirtualKeyCode = 13)
  app$wait_for_idle()
  wait_text("wh_trace", target)
  check("Enter on a count row changes only the shared observation",
        identical(app$get_value(input = "explore-bc"), target) && number(previous - removed))
  # A fresh single-row experiment starts from all 230 measured genes, independent of the lesson.
  app$set_inputs("explore-bc" = anchor, "explore-gene" = "GP9", wait_ = FALSE)
  app$wait_for_idle()
  click("wh_run")
  wait_text("wh_result", "Single gene", 90)
  all_counts <- sum(panel[, members])
  check("The separate single-GP9 run uses the full active panel", grepl("GP9", result(), fixed = TRUE) &&
          number(all_counts) && number(all_counts - removed))
  check("A single-gene rerun preserves the original PCA, graph and partition",
        identical(original, text("fit_status")) && identical(parent, snapshot()$parent))
  # Unapplied graph edits must not retire a correct result. Applying the edit must retire it.
  tab("Neighbors")
  app$set_inputs("explore-gr_k" = 10)
  tab("Clusters")
  check("A draft neighbor count leaves the experiment intact", number(all_counts - removed))
  tab("Neighbors")
  click("gr_build")
  wait_text("gr_status", "euclidean · 800 directed links")
  tab("Clusters")
  check("Applying a different graph retires the earlier result", !visible("wh_result") || !nzchar(result()))
  # Re-establish a result before changing the capture, so clearing on upload is a real transition.
  click("cl_run")
  wait_text("cl_status", "Carried forward")
  click("wh_run")
  wait_text("wh_result", "Single gene", 90)
  click("demo")
  app$wait_for_idle()
  tab("Clusters")
  check("A different capture never inherits a GP9 result", !visible("wh_result") || !nzchar(result()))
  check("No visible Shiny output errors", isTRUE(app$get_js(
    "[...document.querySelectorAll('.shiny-output-error')].every(el => !el.getClientRects().length || !el.innerText.trim())")))
  if (length(failures)) stop(sprintf("%d withholding browser checks failed", length(failures)))
}
run()
