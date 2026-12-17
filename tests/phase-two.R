# Rscript --vanilla tests/phase-two.R
suppressPackageStartupMessages(library(shiny))
for (file in sort(list.files("R", pattern = "[.]R$", full.names = TRUE))) source(file)
run <- run_pipeline(classroom_data("data/classroom"))
expr <- pl_expression(run)
original <- serialize(expr$counts, NULL)
ids <- c("G02", "G01")
for (scaled in c(TRUE, FALSE)) {
  for (anchor in list(NULL, "Amy", "Joe")) {
    pair <- pl_two_fit(expr, ids, scaled, anchor)
    expected <- if (is.null(anchor)) run$retained else c(head(setdiff(run$retained, anchor), 2), anchor)
    stopifnot(identical(pair$ids, expected), identical(pair$genes, ids))
    x <- t(as.matrix(expr$counts[ids, expected]))
    z <- scale(log1p(x * (expr$target / expr$totals[expected])), scale = scaled)
    ref <- stats::prcomp(z, center = FALSE, scale. = FALSE)
    p <- pl_two_payload(pair, list(id = "demo", capture = "test"), "1")
    browser <- sweep(sweep(sapply(p$log, as.numeric), 2, as.numeric(p$center)), 2,
                     as.numeric(p$divisor), "/")
    stopifnot(max(abs(z - browser)) < 1e-12)
    scores <- browser %*% as.numeric(p$pc)
    stopifnot(max(abs(abs(scores) - abs(ref$x[, 1]))) < 1e-9)
    for (theta in c(-1, 0, pi/4, pi/2)) {
      w <- c(cos(theta), sin(theta))
      scores <- drop(browser %*% w)
      residual <- browser - tcrossprod(scores, w)
      stopifnot(max(abs(rowSums(z^2) - scores^2 - rowSums(residual^2))) < 1e-9,
                sum(scores^2) <= (nrow(z) - 1) * as.numeric(p$variance) + 1e-9)
    }
  }
}
stopifnot(identical(original, serialize(expr$counts, NULL)))
message("PASS  Exact IDs, 17-digit transport, prcomp, rotations, both scaling rules and immutable counts")

snapshot <- list(id = "fit1", capture = "test", run = run, expr = expr,
                 features = pl_features(expr), settings = list(scale = TRUE, seed = 42L))
testServer(function(input, output, session) {
  active <- reactiveVal(NULL)
  g <- reactiveVal("G02")
  b <- reactiveVal("Amy")
  pl_two_server(input, output, session, active, g, b, function(gene = NULL, barcode = NULL) {
    if (!is.null(gene)) g(gene)
    if (!is.null(barcode)) b(barcode)
  })
}, {
  session$flushReact()
  stopifnot(grepl("Run the current", output$tw_status$html))
  active(snapshot)
  session$setInputs(tw_x = "G02", tw_y = "G01", tw_fit = 1L)
  stopifnot(grepl("7 cells", output$tw_status$html))
  session$setInputs(tw_pick = list(token = "1", barcode = "Joe"))
  stopifnot(identical(b(), "Joe"))
  session$setInputs(tw_y = "G02", tw_fit = 2L)
  stopifnot(grepl("Fit failed", output$tw_status$html), grepl("7 cells", output$tw_status$html))
  active(NULL)
  session$setInputs(tw_pick = list(token = "1", barcode = "Bob"))
  stopifnot(identical(b(), "Joe"), !grepl("7 cells", output$tw_status$html))
  active(snapshot)
  session$flushReact()
  stopifnot(grepl("7 cells", output$tw_status$html))
  session$setInputs(tw_y = "G01", tw_three = TRUE, tw_fit = 3L)
  stopifnot(grepl("3 cells", output$tw_status$html))
  session$setInputs(tw_pick = list(token = "1", barcode = "Amy"))
  stopifnot(identical(b(), "Joe"))
})
message("PASS  Unfitted state, stable selection, failed refit, stale events and explicit three-cell refit")
