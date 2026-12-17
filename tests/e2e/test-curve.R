# Run Rscript --vanilla tests/e2e/test-curve.R from the application root.
# Check the bundled public observations in Chrome, independent of any biological labels.
Sys.setenv(NOT_CRAN = "true", no_proxy = "127.0.0.1,localhost")
run <- function() {
  # Give the worker and browser a fresh application and close both on every exit.
  copy <- tempfile("curve-browser-")
  stopifnot(dir.create(copy), all(file.copy(c("app.R", "R", "www", "data", "tools"), copy, recursive = TRUE)))
  browser <- chromote::Chromote$new(browser = chromote::Chrome$new(args = c(
    chromote::default_chrome_args(), "--no-first-run", "--disable-background-networking",
    "--use-angle=swiftshader", "--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy, name = "curve", width = 1366, height = 920,
                                    load_timeout = 90000, timeout = 120000)
  on.exit(app$stop(), add = TRUE, after = FALSE)

  # A missing control should fail explicitly before dependent actions are attempted.
  check <- function(label, ok) {
    if (!isTRUE(ok)) stop("FAIL ", label)
    cat("PASS", label, "\n")
  }
  # Selectize hides its native select. Check the visible replacement when present.
  visible <- function(id) isTRUE(app$get_js(sprintf(
    "(() => {const e = document.getElementById('explore-%s');
            return !!(e?.selectize?.$control?.[0] || e)?.getClientRects().length;})()", id)))
  click <- function(id) {
    stopifnot(visible(id))
    app$click(paste0("explore-", id), wait_ = FALSE)
    app$wait_for_idle()
  }
  tab <- function(name) {
    app$set_inputs("explore-pill" = name, wait_ = FALSE)
    app$wait_for_idle()
  }
  # Normalize whitespace and thousands separators while keeping numerators and denominators intact.
  text <- function(id) app$get_js(sprintf(
    "document.getElementById('explore-%s')?.innerText?.replace(/,/g,'').replace(/\\s+/g,' ').trim() || ''", id))
  # A background refit can outlast the click. Poll for the requested output instead of sleeping a fixed time.
  wait <- function(id, expected) {
    limit <- Sys.time() + 120
    repeat {
      value <- text(id)
      if (grepl(expected, value)) return(value)
      if (Sys.time() >= limit) stop("Missing ", expected, " in ", id, " · ", value, " · ", text("wh_status"))
      Sys.sleep(0.2)
    }
  }
  # Reproduce the original small PBMC reference with the documented graph and resolution.
  app$set_inputs(top = "explore")
  click("pbmc")
  wait("context", "80 retained")
  click("fit")
  wait("fit_status", "Ready ·")
  tab("Neighbors")
  app$set_inputs("explore-gr_npcs" = 30, "explore-gr_k" = 15, "explore-gr_metric" = "euclidean",
                 "explore-bc" = "ATCATCTGACACCA", "explore-gene" = "GP9", wait_ = FALSE)
  app$wait_for_idle()
  click("gr_build")
  wait("gr_status", "euclidean · 1200 directed links")
  tab("Clusters")
  app$set_inputs("explore-cl_res" = 1, "explore-cl_seed" = 42, wait_ = FALSE)
  app$wait_for_idle()
  click("cl_run")
  wait("cl_status", "Carried forward")
  wait("cl_marker_head", "9 cells")
  # Compare real downloaded CSVs across display changes, ignoring ZIP timestamps.
  evidence <- function() {
    tab("Compare & export")
    zip <- app$get_download("explore-export", filename = tempfile(fileext = ".zip"))
    files <- utils::unzip(zip, exdir = tempfile("curve-evidence-"))
    wanted <- c("withhold_curve.csv", "withhold_curve_cells.csv", "withhold_panel.csv",
                "scores.csv", "clusters.csv", "graph_edges.csv")
    stopifnot(all(wanted %in% basename(files)))
    tables <- lapply(files[match(wanted, basename(files))], readLines)
    tab("Clusters")
    setNames(tables, wanted)
  }
  check("The curve is an opt-in panel experiment", visible("wh_curve") &&
          isFALSE(app$get_value(input = "explore-wh_curve")) && visible("wh_panel_example"))
  # Keep control proposals to one per type. Only the removal order changes between the two curves.
  app$set_inputs("explore-wh_draws" = 1, "explore-wh_curve" = TRUE, wait_ = FALSE)
  app$wait_for_idle()
  check("The alternative order defaults to reverse", visible("wh_alternative") &&
          identical(app$get_value(input = "explore-wh_alternative"), "reverse"))
  click("wh_panel_example")
  summary <- wait("wh_curve_summary", "Leiden")
  check("The guided result identifies both algorithms and the first changes",
        all(vapply(c("Ward", "\\b17\\b", "\\b42\\b"), grepl, logical(1), x = summary)))
  # The end point should reproduce the existing 42-gene panel, including both distinct unions.
  detail <- wait("wh_curve_detail", "Step 42\\b")
  check("Step 42 reproduces both final overlap fractions", grepl("HLA-DPB1", detail) &&
          grepl("\\b9 */ *17\\b", detail) && grepl("\\b9 */ *19\\b", detail))
  check("The panel and its controls remain inspectable", grepl("\\b237\\b", text("wh_result")) &&
          grepl("unmatched", wait("wh_controls_summary", "unmatched"), ignore.case = TRUE))
  # Read the loaded graphic so a missing or blank image cannot count as a rendered curve.
  image <- function() app$get_js(
    "(() => {const i = document.querySelector('#explore-wh_curve_plot img');
             return i?.complete && i.naturalWidth && i.getClientRects().length ? i.src : '';})()")
  app$wait_for_idle()
  first <- image()
  check("Chrome displays the computed curve", nzchar(first) && visible("wh_step") && visible("wh_metric"))
  before <- evidence()
  # This is the first departure in the ranked Leiden path. Ward still has exactly nine cells.
  app$set_inputs("explore-wh_step" = 17)
  detail <- wait("wh_curve_detail", "Step 17\\b")
  check("Step 17 shows MYL9, the frozen group depth and distinct memberships",
        grepl("MYL9", detail) && grepl("\\b714\\b", detail) &&
          grepl("\\b9 */ *19\\b", detail) && grepl("\\b9 */ *9\\b", detail))
  # Change the quantity plotted without changing the inspected step or rerunning the panel.
  app$wait_for_idle()
  jaccard <- image()
  app$set_inputs("explore-wh_metric" = "recovery")
  app$wait_for_idle()
  recovery <- image()
  check("Recovery changes the plot while retaining step 17",
        nzchar(jaccard) && nzchar(recovery) && !identical(jaccard, recovery) &&
          grepl("Step 17\\b", text("wh_curve_detail")))
  app$set_inputs("explore-wh_metric" = "purity")
  app$wait_for_idle()
  check("Purity changes the curve and keeps the group depth", nzchar(image()) &&
          !identical(recovery, image()) && grepl("\\b714\\b", text("wh_curve_detail")))
  check("Plot choices preserve the curve, panel, scores, memberships and edges", identical(before, evidence()))
  check("No visible Shiny errors", isTRUE(app$get_js(
    "[...document.querySelectorAll('.shiny-output-error')].every(el => !el.getClientRects().length || !el.innerText.trim())")))
}
run()
