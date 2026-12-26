# HTML and plot helpers shared by the Learn and Explore tabs.
# Every number shown carries a provenance label: observed, chosen, calculated,
# estimated or assumed (p.2).

fmt <- function(x, d = 4) {
  vapply(x, function(v) {
    if (is.na(v)) return("NA")
    if (is.infinite(v)) return(if (v > 0) "Inf" else "-Inf")
    if (abs(v - round(v)) < 1e-9) return(format(round(v), big.mark = ",", scientific = FALSE))
    formatC(v, digits = d, format = "f")
  }, character(1))
}

prov <- function(kind) shiny::tags$span(class = paste("prov", kind), kind)

card_num <- function(key, value, how, kind = "calculated") {
  shiny::div(class = "card-num",
             shiny::div(class = "k", key, prov(kind)),
             shiny::div(class = "v", value),
             shiny::div(class = "how", how))
}

lesson_box <- function(title, ..., caution = FALSE) {
  shiny::div(class = paste("lesson", if (caution) "caution"), shiny::h4(title), ...)
}

formula_box <- function(...) shiny::div(class = "formula", ...)

# Simple HTML table. `df` should already be formatted as character.
calc_table <- function(df, highlight = NULL, mark = NULL, caption = NULL, text = FALSE) {
  head <- shiny::tags$tr(lapply(names(df), shiny::tags$th))
  rows <- lapply(seq_len(nrow(df)), function(r) {
    cls <- c(if (!is.null(highlight) && r %in% highlight) "hl", if (!is.null(mark) && r %in% mark) "rank5")
    shiny::tags$tr(class = paste(cls, collapse = " "),
                   lapply(df[r, , drop = TRUE], function(v) shiny::tags$td(as.character(v))))
  })
  shiny::tags$table(class = paste("calc", if (text) "text"), if (!is.null(caption)) shiny::tags$caption(caption),
                    shiny::tags$thead(head), shiny::tags$tbody(rows))
}

# ---- Pencils -----------------------------------------------------------------

pencil_label <- function(fid) {
  ifelse(grepl("^MT", fid), sub("^MT0?", "M", fid), sub("^G0?", "", fid))
}

ink_for <- function(hex) {
  rgb <- grDevices::col2rgb(hex)
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  ifelse(lum > 0.6, "#1f2d3a", "#ffffff")
}

# counts: named numeric vector for one bag (names = feature ids).
# removed: optional named vector of how many pencils of each gene are struck out.
pencils_html <- function(counts, features, selected = NULL, removed = NULL) {
  f <- features[match(names(counts), features$feature_id), ]
  items <- list()
  for (k in seq_along(counts)) {
    n <- counts[[k]]
    if (n <= 0) next
    fid <- names(counts)[k]
    nr <- if (!is.null(removed) && fid %in% names(removed)) removed[[fid]] else 0
    hex <- f$hex[k]
    for (p in seq_len(n)) {
      cls <- c("pencil", if (isTRUE(f$is_mt[k])) "flat", if (identical(fid, selected)) "selected",
               if (p > n - nr) "removed")
      items[[length(items) + 1]] <- shiny::span(
        class = paste(cls, collapse = " "),
        title = sprintf("%s %s%s", fid, f$name[k], if (isTRUE(f$is_mt[k])) " (mitochondrial)" else ""),
        shiny::div(class = "body", style = sprintf("background:%s;color:%s", hex, ink_for(hex)),
                   pencil_label(fid)),
        shiny::div(class = "tip"))
    }
  }
  if (!length(items)) items <- list(shiny::span(class = "small-muted", "no pencils"))
  shiny::div(class = "pencils", items)
}

pencil_row <- function(who, counts, features, selected = NULL, sum_text = NULL, removed = NULL) {
  shiny::div(class = "pencil-row", shiny::div(class = "who", who),
             pencils_html(counts, features, selected, removed),
             shiny::div(class = "sum", sum_text))
}

# ---- Plots -------------------------------------------------------------------

# Draw bars from hist_bins() output so the chart and its table are the same numbers.
plot_bins <- function(bins, title = NULL, xlab = NULL, highlight = NULL, vlines = NULL,
                      fill = "#2f6f9f", ylab = "number of bags") {
  # In Explore the named observations preserve barcode punctuation, including commas.
  measured <- attr(bins,"measurements")
  bins$hl <- if (length(highlight) && length(measured)) {
    bar <- findInterval(measured[names(measured) %in% highlight],
                        c(bins$lower,tail(bins$upper,1)),rightmost.closed=TRUE)
    seq_len(nrow(bins)) %in% bar
  } else if (length(highlight)) {
    vapply(strsplit(bins$members, ",", fixed = TRUE), function(m) any(highlight %in% m), logical(1))
  } else FALSE
  bins$hl <- factor(bins$hl, levels = c(FALSE, TRUE))
  p <- ggplot2::ggplot(bins) +
    ggplot2::geom_rect(ggplot2::aes(xmin = lower, xmax = upper, ymin = 0, ymax = count, fill = hl),
                       colour = "white") +
    ggplot2::scale_fill_manual(values = c(`FALSE` = fill, `TRUE` = "#f0a500"), guide = "none", drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = function(l) unique(floor(pretty(l))), expand = ggplot2::expansion(c(0, .08))) +
    ggplot2::labs(title = title, x = xlab, y = ylab) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold"))
  # Without a QC reference there may be no finite lines or legend to draw.
  if (!is.null(vlines)) vlines <- vlines[is.finite(vlines$x), , drop = FALSE]
  if (!is.null(vlines) && nrow(vlines)) {
    styles <- c(median = "solid", limit = "dashed", cutoff = "dotted")
    cols <- c(median = "#172b40", limit = "#b23a2a", cutoff = "#7a5300")
    p <- p + ggplot2::geom_vline(data = vlines, ggplot2::aes(xintercept = x, linetype = type, colour = type),
                                 linewidth = 0.9) +
      ggplot2::scale_linetype_manual(values = styles, name = NULL) +
      ggplot2::scale_colour_manual(values = cols, name = NULL) +
      ggplot2::theme(legend.position = "bottom")
  }
  p
}

bin_at <- function(bins, x) {
  # Ignore a previous click if the current QC metric has become unavailable.
  if (!NROW(bins) || length(x) != 1L || !is.finite(x)) return(NULL)
  k <- which(x >= bins$lower & x < bins$upper)
  if (!length(k) && x >= max(bins$upper) - 1e-9 && x <= max(bins$upper) + 1e-9) k <- nrow(bins)
  if (!length(k)) return(NULL)
  bins[k[1], ]
}

bins_table <- function(bins, unit = "") {
  df <- data.frame(Interval = sprintf("[%s, %s%s", fmt(bins$lower), fmt(bins$upper),
                                      ifelse(seq_len(nrow(bins)) == nrow(bins), "]", ")")),
                   Bags = bins$count, Members = bins$members, stringsAsFactors = FALSE)
  shiny::tags$details(shiny::tags$summary(sprintf("Table for this chart (%d bags%s)", sum(bins$count), unit)),
                      calc_table(df))
}

auto_breaks <- function(values, n = 30, include = numeric(0)) {
  v <- c(values[is.finite(values)], include[is.finite(include)])
  if (!length(v)) return(c(0, 1))
  if (diff(range(v)) == 0) return(c(v[1] - 0.5, v[1] + 0.5))
  b <- pretty(range(v), n = n)
  if (max(b) < max(v)) b <- c(b, max(b) + diff(b[1:2]))
  b
}

limit_lines <- function(lim, transform = identity) {
  rows <- list(data.frame(x = transform(lim$median), type = "median"))
  if (!is.na(lim$lower)) rows <- c(rows, list(data.frame(x = transform(lim$lower), type = "limit")))
  if (!is.na(lim$upper)) rows <- c(rows, list(data.frame(x = transform(lim$upper), type = "limit")))
  do.call(rbind, rows)
}

# ---- Explanations --------------------------------------------------------------

# Every QC check for one barcode, with the numbers behind it (p.27 view 02).
qc_explain <- function(run, bc) {
  if (!bc %in% run$candidates) {
    return(shiny::p(shiny::strong(bc), " was set aside before QC (known empty or not a called cell), so it is not part of the reference group."))
  }
  m <- run$metrics[run$metrics$barcode == bc, ]
  fl <- run$flags[run$flags$barcode == bc, ]
  rv <- run$review[run$review$barcode == bc, ]
  rows <- lapply(seq_len(nrow(QC_METRICS)), function(k) {
    q <- QC_METRICS[k, ]
    l <- run$limits[run$limits$metric == q$metric, ]
    x <- m[[q$column]]
    dist <- if (is.na(x) || is.na(l$median)) NA else abs(x - l$median)
    in_mads <- if (is.na(dist) || is.na(l$mad) || l$mad == 0) NA else dist / l$mad
    flag <- switch(q$metric, total = fl$flag_total, genes = fl$flag_genes, topk = fl$flag_topk,
                   mt = fl$flag_mt_relative)
    data.frame(Metric = q$label, Value = fmt(x), Median = fmt(l$median), MAD = fmt(l$mad),
               `Distance (MADs)` = fmt(in_mads, 2),
               Limits = if (q$side == "upper") sprintf("<= %s", fmt(l$upper)) else sprintf("[%s, %s]", fmt(l$lower), fmt(l$upper)),
               Verdict = if (is.na(x)) "unavailable" else if (isTRUE(l$zero_mad)) "zero MAD: review" else if (flag) "outside" else "inside",
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  mt_line <- if (is.na(m$mt_pct)) "Mitochondrial share unavailable (no MT mapping) - never treated as 0%." else
    sprintf("Raw MT share %s%% %s the %s%% cutoff. MT rule needs BOTH the relative limit and the cutoff: %s.",
            fmt(m$mt_pct, 2), if (fl$flag_mt_pct) "is above" else "is not above", run$settings$mt_pct_min,
            if (fl$flag_mt) "flagged" else "not flagged")
  shiny::tagList(
    shiny::p(shiny::strong(bc), sprintf(": %s counts across %s detected genes; top %d genes hold %s%% of counts.",
                                        fmt(m$total), fmt(m$genes), run$settings$top_k, fmt(m$topk_pct, 2))),
    calc_table(tab, highlight = which(tab$Verdict == "outside")),
    shiny::p(mt_line),
    shiny::p(shiny::strong("Decision: "),
             shiny::span(class = if (rv$keep) "verdict-pass" else "verdict-flag",
                         if (rv$keep) "retained" else "removed"),
             if (nzchar(rv$reasons)) paste0(" - ", rv$reasons) else " - passed every check.")
  )
}

# Walk one plotted value backward to the raw matrix entry (p.23, p.26).
backtrace_html <- function(run, gene, bc, gene_label = gene, unit = "bag") {
  f <- run$features[run$features$feature_id == gene, ]
  raw_val <- run$raw[gene, bc]
  coord <- sprintf("row %d (%s), column %d (%s)", f$mtx_row, gene, match(bc, colnames(run$raw)), bc)
  raw_line <- if (raw_val > 0) sprintf("matrix.mtx entry: \"%d %d %s\"", f$mtx_row, match(bc, colnames(run$raw)), fmt(raw_val))
    else "No entry in matrix.mtx: zero counts are not stored in a sparse file."
  if (identical(run$format, "tsv")) raw_line <- sprintf("TSV line %d, field %d contains %s.", f$mtx_row + 1L, match(bc, colnames(run$raw)) + 1L, fmt(raw_val))
  if (identical(run$format, "pdc101")) {
    # Count the header as line 1 and both gene metadata fields before the original cell columns.
    field <- unname(run$pdc_columns[[bc]])
    coord <- sprintf("TSV line %d, field %d (%s)", f$mtx_row + 1L, field, gene)
    raw_line <- sprintf("PDC101 · TSV line %d, field %d contains %s.", f$mtx_row + 1L, field, fmt(raw_val))
  }
  if (identical(run$format, "baron")) {
    # The source file has one cell per row. Field 4 holds the first gene after the metadata.
    line <- unname(run$baron_rows[[bc]])
    coord <- sprintf("CSV line %d, field %d (%s)", line, f$mtx_row, gene)
    raw_line <- sprintf("GSM2230758 · CSV line %d, field %d contains %s.", line, f$mtx_row, fmt(raw_val))
  }
  if (!bc %in% run$retained) {
    why <- if (bc %in% run$candidates) run$review$reasons[run$review$barcode == bc] else "set aside before QC"
    return(shiny::tagList(
      shiny::div(class = "cards", card_num("Raw entry", fmt(raw_val), coord, "observed")),
      lesson_box("This barcode has no normalized value", caution = TRUE,
                 shiny::p(sprintf("%s was removed: %s.", bc, why)),
                 shiny::p("A removed barcode is not the same as a retained zero. It is absent from every plot after review."),
                 shiny::p(raw_line))))
  }
  tr <- trace_gene(run$branch, gene, run$target)
  r <- tr[tr$barcode == bc, ]
  # A correction can leave a count unchanged. Its provenance still comes from the model.
  adj <- identical(run$settings$artifact$layer, "corrected") || r$input != raw_val || r$total != sum(run$raw[, bc])
  target_how <- if (run$settings$target_rule == "median") "median retained total (recomputed for this run)" else "fixed by you"
  shiny::tagList(
    shiny::div(class = "cards",
      card_num("Logged", fmt(r$logged, 4), sprintf("ln(1 + %s)", fmt(r$scaled, 4))),
      card_num("Scaled", fmt(r$scaled, 4), sprintf("%s x %s / %s", fmt(r$input), fmt(run$target), fmt(r$total))),
      card_num(if (adj) "Adjusted input" else "Input", fmt(r$input), sprintf("%s of %s counts in this %s", fmt(r$input), fmt(r$total), unit),
               if (adj) "estimated" else "observed"),
      card_num("Raw entry", fmt(raw_val), coord, "observed")),
    shiny::tags$ol(
      shiny::tags$li(sprintf("Plotted value: %s = ln(1 + scaled).", fmt(r$logged, 6))),
      shiny::tags$li(sprintf("Undo the log: exp(%s) - 1 = %s scaled units.", fmt(r$logged, 6), fmt(r$scaled, 6))),
      shiny::tags$li(sprintf("Undo the scaling: %s x %s / %s = %s. The target %s is ", fmt(r$scaled, 6), fmt(r$total),
                             fmt(run$target), fmt(r$scaled * r$total / run$target, 6), fmt(run$target)),
                     prov("chosen"), sprintf(" (%s); the %s total %s is ", target_how, unit, fmt(r$total)),
                     prov(if (adj) "estimated" else "observed"), "."),
      shiny::tags$li(raw_line, " ", prov("observed")),
      if (identical(run$settings$artifact$layer, "corrected")) shiny::tags$li(run$settings$artifact$method, " estimated the adjusted input. The original entry remains available above.")
      else if (adj) shiny::tags$li(sprintf("The input differs from the raw entry because the background illustration changed this %s (raw %s of %s).", unit,
                                      fmt(raw_val), fmt(sum(run$raw[, bc]))))),
    shiny::p(class = "small-muted",
             if (unit == "barcode") "Different counts can give the same scaled value. To recover the layer input, you need its barcode total and normalization target." else
             "Without the saved bag total and target, the scaled value cannot be turned back into a count: two different observations (for example 2 of 6 and 4 of 12) give the same plotted point.")
  )
}
