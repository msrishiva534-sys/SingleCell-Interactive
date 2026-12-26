# Shared interface pieces for the tabs after PCA. Every derived number is a
# button: hover or focus for meaning and units, click or Enter for the math.

PL_SERIES <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948")
PL_MUTED <- "#b4bcc3"
PL_RAMP <- c("#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#104281", "#0d366b")

pl_sig <- function(x, d = 6) {
  vapply(x, function(v) {
    if (is.na(v)) return("NA")
    if (is.infinite(v)) return(if (v > 0) "∞" else "−∞")
    if (v == round(v) && abs(v) < 1e15) return(format(v, big.mark = ",", scientific = FALSE, trim = TRUE))
    format(signif(v, d), big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  }, character(1))
}
pl_full <- function(x) sprintf("%.17g", x)
pl_pct <- function(num, den, d = 2) if (is.finite(den) && den > 0) sprintf(paste0("%.", d, "f%%"), 100 * num / den) else "undefined"

# A number that explains itself. `to` is the id of the <details> holding its math.
pl_value <- function(x, meaning, to = NULL, kind = "calculated", digits = 6, text = NULL) {
  shiny::tags$button(type = "button", class = paste("pl-num", kind), title = paste0(meaning, " · ", pl_full(x)),
                     `aria-label` = paste(meaning, pl_full(x)), `data-pl-jump` = to,
                     if (is.null(text)) pl_sig(x, digits) else text)
}

# Open, focusable calculation panel. `id` is the anchor used by pl_value().
pl_math <- function(id, title, ..., open = FALSE) {
  shiny::tags$details(id = id, class = "pl-math pl-calc", open = if (open) NA,
                      shiny::tags$summary(title), ...)
}

pl_kind_legend <- function() {
  shiny::p(class = "pl-kinds", "Labels: ", prov("observed"), " measured in this capture · ", prov("chosen"),
           " your setting · ", prov("calculated"), " exact arithmetic · ", prov("estimated"),
           " a fitted model value · ", shiny::span(class = "prov literature", "literature"),
           " a published value, not evidence about this sample")
}

# Four-part check from the plan (p. 125). Keep it short on screen.
pl_check_box <- function(benchmark, baseline, affected, uncertainty, next_check) {
  shiny::div(class = "pl-evidence pl-check", shiny::h3("Did this work for my analysis?"),
    shiny::tags$dl(
      shiny::tags$dt("Benchmark match"), shiny::tags$dd(benchmark),
      shiny::tags$dt("Baseline versus result"), shiny::tags$dd(baseline),
      shiny::tags$dt("Exact affected IDs"), shiny::tags$dd(affected),
      shiny::tags$dt("Uncertainty"), shiny::tags$dd(uncertainty),
      shiny::tags$dt("Next check"), shiny::tags$dd(next_check)))
}

pl_id_list <- function(ids, input, limit = 40) {
  if (!length(ids)) return(shiny::span(class = "small-muted", "none"))
  shown <- utils::head(ids, limit)
  shiny::span(class = "pl-ids", lapply(shown, function(id)
    shiny::tags$button(type = "button", class = "pl-idlink", `data-pl-pick` = input, `data-id` = id, id)),
    if (length(ids) > limit) shiny::span(class = "small-muted", sprintf(" … %s more in the table", format(length(ids) - limit, big.mark = ","))))
}

# Data table whose first column is a stable ID. Clicks send that ID, the run and a kind.
pl_dt <- function(df, input, run, kind = "barcode", page = 8L, digits = NULL, order = list(), buttons = FALSE) {
  config <- jsonlite::toJSON(list(input = input, run = as.character(run), kind = kind), auto_unbox = TRUE)
  t <- DT::datatable(df, rownames = FALSE, selection = "none", escape = TRUE, class = "compact stripe",
    extensions = if (buttons) "Buttons" else character(),
    callback = DT::JS(sprintf("window.plIdTable(table, %s);", config)),
    options = list(pageLength = page, lengthChange = FALSE, scrollX = TRUE, order = order, autoWidth = FALSE,
                   dom = if (buttons) "Bfrtip" else "frtip", buttons = if (buttons) c("copy", "csv") else NULL,
                   language = list(search = "Search rows", emptyTable = "No rows match this view.")))
  if (!is.null(digits) && length(digits)) t <- DT::formatSignif(t, digits, digits = 6)
  t
}

# Categorical colours by size, top eight in fixed order, the rest as Other.
pl_category_colours <- function(values, special = c("Unknown", "Unassigned", "Not run", "Missing", "Other")) {
  tab <- sort(table(values[!values %in% special]), decreasing = TRUE)
  lv <- names(tab)
  col <- stats::setNames(rep(PL_MUTED, length(lv)), lv)
  col[seq_len(min(8L, length(lv)))] <- PL_SERIES[seq_len(min(8L, length(lv)))]
  sp <- intersect(special, unique(values))
  c(col, stats::setNames(rep("#d6dbdf", length(sp)), sp))
}

pl_seq_colour <- function(v) {
  # Keep missing observations separate from the lowest measured value, including zero.
  known <- is.finite(v)
  cols <- rep(PL_MUTED, length(v))
  if (!any(known)) return(cols)
  r <- range(v[known])
  t <- if (diff(r) > 0) (v[known] - r[1]) / diff(r) else rep(0, sum(known))
  cols[known] <- grDevices::rgb(grDevices::colorRamp(PL_RAMP)(pmin(1, pmax(0, t))), maxColorValue = 255)
  cols
}

# One interactive map. Clicks and box or lasso selections return stable IDs.
# The run key validates cell picks. The view key controls camera persistence.
pl_map_figure <- function(coords, colour, input, run, highlight = NULL, rings = NULL, set = NULL,
                          sync = NULL, title = NULL, size = 6, opacity = 0.8,
                          view_key = run, webgl_input = NULL) {
  # Each row already represents a fitted cell. Rendering never recomputes its position.
  ids <- rownames(coords)
  # Use the actual display dimensions, including any two-axis WebGL fallback.
  d <- ncol(coords)
  type <- if (d == 3) "scatter3d" else "scatter"
  # A rank-one fit has no second score. Place every dot and overlay on the same horizontal line.
  y <- if (d == 1L) rep(0, nrow(coords)) else coords[, 2]
  # Take x, y and optional z from the same ordered rows for every plotted trace.
  xyz <- function(rows) {
    out <- list(x = unname(coords[rows, 1]), y = unname(y[rows]))
    if (d == 3) out$z <- unname(coords[rows, 3])
    out
  }
  # Fade cells outside a highlighted set without removing them from the analysis.
  dim <- if (!is.null(set) && length(set)) !ids %in% set else rep(FALSE, length(ids))
  p <- suppressWarnings(suppressMessages(plotly::plot_ly(source = input)))
  # Display each stable barcode safely even when it contains HTML characters.
  hover <- function(rows, extra) paste0(htmltools::htmlEscape(ids[rows]), "<br>", extra)
  if (identical(colour$type, "category")) {
    # Align the labels to coordinate rows by ID before assigning colors.
    v <- colour$values[ids]
    v[is.na(v)] <- "Missing"
    pal <- pl_category_colours(v)
    # Less common labels share a color and legend entry. Hover retains each label.
    shown <- names(pal)[pal != PL_MUTED]
    other <- setdiff(unique(v), shown)
    # Missing values were labelled above, so NA safely identifies the pooled trace even for a real “Other”.
    groups <- c(shown, if (length(other)) NA_character_)
    # Draw one category at a time so the legend can identify it.
    for (h in groups) {
      rows <- if (is.na(h)) which(v %in% other) else which(v == h)
      if (!length(rows)) next
      label <- if (is.na(h)) sprintf("Other (%d groups)", length(other)) else h
      # Split bright and faded points because each 3D trace has a single opacity.
      for (faded in c(FALSE, TRUE)) {
        r <- rows[dim[rows] == faded]
        if (!length(r)) next
        # Store barcodes in trace order for clicks after grouping or highlighting.
        p <- do.call(plotly::add_trace, c(list(p = p, type = type, mode = "markers", name = label,
          legendgroup = label, showlegend = !faded, customdata = ids[r],
          text = hover(r, htmltools::htmlEscape(v[r])), hoverinfo = "text",
          marker = list(color = if (is.na(h)) PL_MUTED else pal[[h]], size = size,
                        opacity = if (faded) 0.12 else opacity,
                        line = list(color = "#ffffff", width = if (d == 3) 0 else 0.5))), xyz(r)))
      }
    }
  } else {
    # Apply one continuous color scale across all cells before separating the highlighted set.
    v <- as.numeric(colour$values[ids])
    cols <- pl_seq_colour(v)
    # Reuse the same values and coordinates in the two opacity groups.
    for (faded in c(FALSE, TRUE)) {
      r <- which(dim == faded)
      if (!length(r)) next
      p <- do.call(plotly::add_trace, c(list(p = p, type = type, mode = "markers", name = colour$label,
        showlegend = FALSE, customdata = ids[r], text = hover(r, paste(htmltools::htmlEscape(colour$label), signif(v[r], 5))),
        hoverinfo = "text", marker = list(color = cols[r], size = size, opacity = if (faded) 0.12 else opacity,
        line = list(color = "#ffffff", width = if (d == 3) 0 else 0.5))), xyz(r)))
    }
  }
  # Rings mark neighbors from the saved graph, independent of screen proximity.
  if (length(rings)) {
    # Match IDs to rows because the graph and the displayed traces can differ in order.
    r <- match(intersect(rings, ids), ids)
    p <- do.call(plotly::add_trace, c(list(p = p, type = type, mode = "markers", name = "Graph neighbors",
      hoverinfo = "skip", marker = list(symbol = "circle-open", size = size + 7, color = "#172b40",
      line = list(width = 2, color = "#172b40"))), xyz(r)))
  }
  # Draw the selected cell last only if it belongs to this view.
  if (length(highlight) && highlight %in% ids) {
    r <- match(highlight, ids)
    p <- do.call(plotly::add_trace, c(list(p = p, type = type, mode = "markers", name = "Selected cell",
      hoverinfo = "skip", marker = list(size = size + 8, color = "#eb6834",
      line = list(width = 2, color = "#ffffff"))), xyz(r)))
  }
  # Limit tick density so rotated axes remain readable in two side-by-side panels.
  axis <- function(i) list(title = colnames(coords)[i], zeroline = FALSE, gridcolor = "#e8edf0",
                           showbackground = FALSE, linecolor = "#c6d0d6", nticks = 5)
  if (d == 3) {
    # Start the camera slightly farther back for label clearance. Orbit changes the view only.
    p <- plotly::layout(p, scene = list(xaxis = axis(1), yaxis = axis(2), zaxis = axis(3),
                                        # Supply the complete camera. With only eye, Plotly resets the
                                        # up vector on each overlay change and the image tilts back.
                                        camera = list(eye = list(x = 1.55, y = 1.55, z = 1.55),
                                                      center = list(x = 0, y = 0, z = 0),
                                                      up = list(x = 0, y = 0, z = 1)),
                                        aspectmode = "data", dragmode = "orbit"))
  } else if (d == 1L) {
    # Keep the PC1 scale and hide the display-only ordinate, including its ticks and grid.
    p <- plotly::layout(p, xaxis = axis(1), yaxis = list(title = "", visible = FALSE, fixedrange = TRUE),
                        dragmode = "pan")
  } else {
    # Lock equal coordinate units to equal screen lengths on the two planar axes.
    p <- plotly::layout(p, xaxis = axis(1), yaxis = c(axis(2), list(scaleanchor = "x", scaleratio = 1)),
                        dragmode = "pan")
  }
  p <- plotly::layout(p, title = if (!is.null(title)) list(text = title, font = list(size = 13), x = 0.02),
    legend = list(orientation = "h", x = 0, y = 1.02, xanchor = "left", yanchor = "bottom", font = list(size = 11)),
    # plotly's R widget takes its react path when transition is present.
    # Keep each camera on selection/colour changes, reset on a new coordinate fit.
    transition = list(duration = 0), uirevision = paste(view_key, d, sep = "/"),
    # The exported numeric map needs its scale. No barcodes or annotations enter this key.
    meta = if (identical(colour$type,"numeric") && any(is.finite(v))) list(plColour=list(
      label=colour$label,low=pl_sig(min(v[is.finite(v)])),high=pl_sig(max(v[is.finite(v)])),ramp=PL_RAMP)),
    # Reserve vertical space for the toolbar and the wrapped legend on narrow panels.
    margin = list(l = 40, r = 20, b = 48, t = if (d == 3) 124 else 92), hovermode = "closest")
  # Keep the toolbar visible during pointer travel between plots.
  p <- plotly::config(p, displaylogo = FALSE, responsive = TRUE, displayModeBar = TRUE,
                      modeBarButtonsToRemove = c("sendDataToCloud", "toImage"))
  p <- suppressWarnings(suppressMessages(plotly::plotly_build(p)))
  # Reattach selection handlers after each render. Only participating maps request a WebGL check.
  htmlwidgets::onRender(p, "function(el, x, data) { window.plMap(el, data); }",
                        data = list(input = input, run = run, sync = sync, webgl = webgl_input))
}

# Base-graphics map for print, PDF reports and browsers without htmlwidgets.
pl_map_base <- function(coords, colour, highlight = NULL) {
  ids <- rownames(coords)
  if (identical(colour$type, "category")) {
    v <- colour$values[ids]; v[is.na(v)] <- "Missing"
    pal <- pl_category_colours(v)
    cols <- unname(pal[v])
  } else cols <- pl_seq_colour(as.numeric(colour$values[ids]))
  graphics::par(mar = c(3.5, 3.5, 1, 1), mgp = c(2, .6, 0))
  # The fallback uses the same horizontal strip and barcode order as the interactive view.
  strip <- ncol(coords) == 1L
  y <- if (strip) rep(0, nrow(coords)) else coords[, 2]
  graphics::plot(coords[, 1], y, pch = 16, cex = .6, col = cols, asp = if (strip) NA else 1,
                 xlab = colnames(coords)[1], ylab = if (strip) "" else colnames(coords)[2],
                 yaxt = if (strip) "n" else "s")
  if (length(highlight) && highlight %in% ids)
    graphics::points(coords[highlight, 1], y[match(highlight, ids)], pch = 21, bg = "#eb6834", col = "white", cex = 2)
}
