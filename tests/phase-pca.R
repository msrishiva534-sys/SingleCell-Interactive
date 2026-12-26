# Rscript --vanilla tests/phase-pca.R
# This exercises the Shiny server and widget payloads, not a browser/WebGL driver.
library(shiny)
for (r in c("ui_helpers.R", "phase_math.R", "phase_run.R", "population_plots.R", "phase_pca.R")) source(file.path("R", r))
set.seed(23)
counts <- matrix(rpois(32L, 2), 4, 8, dimnames = list(paste0("G", 1:4), paste0("S", 1:8)))
run <- list(branch = counts, target = 10000, retained = colnames(counts),
            candidates = rev(colnames(counts)))
expr <- pl_expression(run)
snapshot <- list(id = "run-123", capture = "test-capture", run = run, expr = expr,
  fit = pl_fit(expr, rownames(counts)), settings = list(scale = TRUE, n = 10L, npc = 5L, seed = 42L))
has_plotly <- requireNamespace("plotly", quietly = TRUE)
software_payload <- function(html) {
  json <- sub('.*data-scene="([^"]+)".*', '\\1', html)
  jsonlite::fromJSON(gsub("&quot;", '"', json, fixed = TRUE))
}
server <- function(input, output, session) {
  active <- reactiveVal(snapshot)
  gene <- reactiveVal("G2")
  barcode <- reactiveVal("S3")
  set_gene <- gene
  set_barcode <- barcode
  pick <- function(gene = NULL, barcode = NULL) {
    if (!is.null(gene)) set_gene(gene)
    if (!is.null(barcode)) set_barcode(barcode)
  }
  pl_pca_server(input, output, session, active, gene, barcode, pick)
}
testServer(server, {
  session$setInputs(p1_pc = "PC2", p1_k = 2, p1_mode = "2D")
  check <- function() {
    for (name in c("body", "coords", "components", "triangle", "geometry", "term", "gene_rows",
                   "score", "cell_rows", "loading", "math")) {
      stopifnot(length(output[[paste0("p1_", name)]]) > 0L)
    }
  }
  check()
  if (has_plotly) {
    widget <- function() jsonlite::fromJSON(output$p1_scene, simplifyVector = FALSE)$x
    # A single string makes Plotly stop before it draws the plot or the select tool.
    stopifnot(is.list(widget()$config$modeBarButtonsToRemove),
              "sendDataToCloud" %in% unlist(widget()$config$modeBarButtonsToRemove))
    scene <- function() widget()$data[[1L]]
    stopifnot(scene()$type == "scatter", identical(unlist(scene()$customdata), colnames(counts)))
  }
  session$setInputs(p1_mode = "3D", p1_k = 3, p1_pick = list(fit = snapshot$id, field = "barcode", id = "S5"))
  stopifnot(barcode() == "S5", identical(active()$fit, snapshot$fit))
  check()
  anon <- jsonlite::read_json(output$p1_download, simplifyVector = TRUE)
  stopifnot(anon$selected == "bag4", identical(anon$coordinates$barcode, paste0("bag", 8:1)))
  if (has_plotly) {
    stopifnot(scene()$type == "scatter3d",
      max(abs(unlist(scene()$z) - snapshot$fit$scores[, "PC3"])) < 1e-12)
    session$setInputs(p1_webgl = FALSE)
    software <- software_payload(output$p1_orbit$html)
    stopifnot(identical(software$ids, colnames(counts)), software$i == 4L,
              max(abs(software$s - snapshot$fit$scores[, 1:3])) < 1e-12)
    session$setInputs(p1_camera = list(view = software$view, width = 521, height = 330,
                                       camera = list(yaw = .3, pitch = .1)))
    exported <- jsonlite::read_json(output$p1_download, simplifyVector = TRUE)
    stopifnot(exported$display$camera$yaw == .3, exported$display$width == 521,
              identical(active()$fit, snapshot$fit))
    session$setInputs(p1_mode = "2D")
    stopifnot(scene()$type == "scatter")
    stopifnot(is.null(jsonlite::read_json(output$p1_download)$display))
  } else {
    message("Plotly unavailable. Skipped interactive widget checks.")
  }
  session$setInputs(export_ids = TRUE, p1_pick = list(fit = "wrong", field = "gene", id = "G4"))
  identified <- jsonlite::read_json(output$p1_download, simplifyVector = TRUE)
  stopifnot(gene() == "G2", identical(identified$coordinates$barcode, colnames(counts)))
  session$setInputs(p1_pick = list(fit = snapshot$id, field = "gene", id = "G4"))
  stopifnot(gene() == "G4", identical(active()$run$branch, counts))
  reduced <- snapshot
  reduced$fit <- pl_fit(expr, "G4")
  active(reduced)
  session$flushReact()
  check()
  stopifnot(!grepl("Score view", output$p1_body$html, fixed = TRUE))
  active(NULL)
  session$flushReact()
  stopifnot(grepl("Run the current settings", output$p1_body$html, fixed = TRUE))
})
cat("Full-fit PCA server checks passed.\n")

# Simulate an installation without plotly in this function's private environment.
fallback <- pl_pca_server
environment(fallback) <- list2env(list(system.file = function(package) ""), parent = environment(fallback))
testServer(function(input, output, session) {
  fallback(input, output, session, reactive(snapshot), reactive("G1"), reactive("S3"), function(...) NULL)
}, {
  session$flushReact()
  stopifnot(grepl("optional R package plotly", output$p1_body$html, fixed = TRUE),
            length(output$p1_flat$src) == 1L)
  session$setInputs(p1_mode = "3D", p1_axis1 = "PC3", p1_axis2 = "PC1", p1_axis3 = "PC2")
  software <- software_payload(output$p1_orbit$html)
  stopifnot(identical(software$ids, colnames(counts)), software$i == 2L,
            max(abs(software$s - snapshot$fit$scores[, c(3,1,2)])) < 1e-12)
})
cat("PCA base graphics and software 3D fallback passed.\n")
