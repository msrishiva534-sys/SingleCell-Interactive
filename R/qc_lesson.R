# Plot original counts for every scorable candidate, including those later excluded.
# OSCA PBMC workflow, section 3.3, motivates comparing depth with mitochondrial share.
# https://bioconductor.org/books/3.22/OSCA.workflows/unfiltered-human-pbmcs-10x-genomics.html
qc_depth_data <- function(run, axis) {
  m <- run$metrics
  # Keep measurement, automated flag and final decision on the same candidate row.
  stopifnot(identical(m$barcode, run$review$barcode), identical(m$barcode, run$flags$barcode))
  mt <- any(!is.na(m$mt_pct)) && !identical(axis, "genes")
  # Never plot an undefined ratio as zero, even while the axis selector is updating.
  y <- if (mt) m$mt_pct else m$genes
  show <- m$scorable & is.finite(y)
  points <- data.frame(barcode = m$barcode, total = m$total, y = y, keep = run$review$keep,
                       override = m$barcode %in% run$settings$overrides$barcode)
  list(points = points[show, ], mt = mt)
}

qc_depth_plot <- function(view, selected, cutoff) {
  d <- view$points
  shiny::validate(shiny::need(nrow(d) > 0, "No positive-depth candidates to plot."))
  graphics::par(mar = c(4, 4, 1, 1), mgp = c(2.4, .7, 0), las = 1)
  # Label original totals on a log axis so shallow libraries remain visible.
  graphics::plot(d$total, d$y, log = "x", type = "n", bty = "l",
                 xlab = "Library depth (original RNA counts, log scale)",
                 ylab = if (view$mt) "Mitochondrial share (%)" else "Detected genes")
  # This line is only the absolute condition. The log odds test is also required.
  if (view$mt) graphics::abline(h = cutoff, lty = 2, col = "#8a5d41")
  graphics::points(d$total, d$y, pch = ifelse(d$keep, 16, 17),
                   col = ifelse(d$keep, "#14629999", "#bf4804cc"))
  # Show overrides and the selected barcode without moving the original points.
  mark <- function(i, symbol, size) graphics::points(d$total[i], d$y[i], pch = symbol,
                                                    cex = size, lwd = 2, col = "#152c40")
  mark(d$override, 0, 1.5)
  mark(d$barcode %in% selected, 1, 2)
}

qc_depth_note <- function(run, view) {
  m <- run$metrics
  d <- view$points
  s <- run$settings
  # Restrict the count to actual upper-tail calls, excluding zero-MAD review cases.
  high <- run$flags$flag_genes & m$log1p_genes > run$limits$upper[run$limits$metric == "genes"]
  shiny::tagList(
    shiny::p(sprintf("Showing %d of %d candidates. %d zero-depth barcodes are unscorable. ",
                     nrow(d), nrow(m), sum(!m$scorable)),
             sprintf("Blue dots retained (%d), orange triangles excluded (%d), squares mark overrides (%d). ",
                     sum(d$keep), sum(!d$keep), sum(d$override)),
             "Click a point to select it. The ring follows your selection."),
    if (all(is.na(m$mt_pct))) shiny::p("MT share unavailable. No measurable mitochondrial fraction. Showing detected genes instead of assigning 0% MT.")
    else if (view$mt) shiny::p(sprintf("MT flags require both a share above %g%% (dashed line when in range) and log odds above the median by more than %g MADs. A measured 0%% means no counts in the mapped MT genes.",
                                       s$mt_pct_min, s$nmads[["mt"]])),
    shiny::tags$details(shiny::tags$summary(sprintf("How the cutoffs work · %d high-gene flags", sum(high, na.rm = TRUE))),
      shiny::p("The unscaled MAD is the median absolute distance from the median. R’s default mad() multiplies it by 1.4826, so the same multiplier gives wider limits. A zero MAD sends departures to review."),
      shiny::p(sprintf("Both tails count. Flag distances strictly above %g MADs for ln(1 + total), %g for ln(1 + detected genes) and %g for the top-%d share.",
                       s$nmads[["total"]], s$nmads[["genes"]], s$nmads[["topk"]], s$top_k)),
      shiny::p("A high gene count can reflect a doublet or a single RNA-rich cell. Low depth can occur naturally. Check cell markers and the capture before excluding a group.")))
}
