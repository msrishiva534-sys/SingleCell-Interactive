# Explore: inspections of one frozen fit. Display choices never call the solver.
pl_pca_ui <- function(ns) {
  tagList(tags$head(tags$link(rel = "stylesheet", href = "phase-pca.css"),
                    tags$script(src = "phase-pca.js", defer = NA)),
          uiOutput(ns("p1_body")))
}

pl_pca_body <- function(ns, a, interactive_plot) {
  f <- a$fit
  # A preview may have been fitted at the effective rank of a smaller reference.
  requested <- a$normalization$info$pca$requested
  if (is.null(requested)) requested <- a$settings$npc    # Initial log fit uses the requested setting.
  pcs <- colnames(f$scores)
  d <- length(pcs)
  canvas <- if (d < 3) "false" else sprintf(
    "input['%s'] === '3D' && (%s)", ns("p1_mode"),
    if (interactive_plot) sprintf("input['%s'] === false", ns("p1_webgl")) else "true")
  axes <- c("Horizontal", "Vertical", "Depth")
  details <- function(label, explanation, ...) {
    tags$details(class = "pl-math", tags$summary(`data-tip` = explanation, label),
                 p(class = "small-muted", explanation), ...)
  }
  div(class = "pl-pca", 'data-input' = ns("p1_pick"), 'data-fit' = a$id,
    div(class = "pl-card",
      h3(class = "pl-question", "Where does this cell sit among the retained cells?"),
      p(strong("Full fit · ", pl_input_label(a$expr)), " · ",
        if (!is.null(a$normalization)) paste0(a$normalization$name, " · "),
        nrow(f$scores), " cells · ", length(f$genes),
        " variable genes · ", d, if (d == 1) " fitted component · " else " fitted components · ",
        if (a$settings$scale) "Centered and divided by each gene’s sample SD. This can amplify weak signals."
        else "Centered only. Genes with greater spread can have more influence."),
      if (any(f$tied)) p(class = "pl-note", "Nearly equal variance for ",
         paste(pcs[f$tied], collapse = ", "), ". Those axes may rotate within their shared space. Compare them together."),
      div(class = "p1-layout",
        div(class = "p1-view",
          div(class = "p1-controls",
            if (d >= 3)
              radioButtons(ns("p1_mode"), "Score view", c("2D", "3D"), inline = TRUE, width = "128px")
            else if (d < 3) p(strong(paste0(d, "D only")), " · ", d, " usable ",
                                     if (d == 1) "component." else "components."),
            selectInput(ns("p1_colour"), "Colour points by", c("Selected gene · input" = "gene",
                        "Cell total · counts" = "total"), selectize = FALSE, width = "180px")),
          p(class = "small-muted", "Each dot is a cell. Each axis scores one pattern of gene expression. Nearby dots have similar scores on these axes. Darker dots have a higher value for the chosen colour scale."),
          p(class="small-muted",if (interactive_plot) "In 2D use Box Select or Lasso Select in the toolbar to highlight a group. In 3D drag to rotate."
            else "Drag around several dots to highlight them. Click one to inspect it."),
          conditionalPanel(paste0("!(", canvas, ")"),
            if (interactive_plot) plotly::plotlyOutput(ns("p1_scene"), height = "365px", fill = FALSE)
            else tagList(plotOutput(ns("p1_flat"), height = "345px", click = ns("p1_hit"),brush=pl_brush(ns,"p1_flat")),
                         p("Using base graphics. The optional R package plotly adds an interactive 2D toolbar."))),
          conditionalPanel(canvas, uiOutput(ns("p1_orbit"))),
          uiOutput(ns("p1_coords")),
          details("Axes and camera", "Choose different PCs for each visible axis. The coordinates stay fixed as you move the camera.",
            div(class = "p1-controls",
                lapply(seq_len(min(d, 3L)), function(i)
                  selectInput(ns(paste0("p1_axis", i)), axes[i], pcs, pcs[i], selectize = FALSE, width = "112px"))),
            if (interactive_plot || d >= 3) tagList(
              p("Drag to rotate in 3D. Pan and reset with the toolbar. These settings apply to interactive views."),
              div(class = "p1-controls",
                sliderInput(ns("p1_size"), "Point size (px)", 2, 14, 6, width = "155px"),
                sliderInput(ns("p1_alpha"), "Opacity", .1, 1, .75, step = .05, width = "155px"))),
            p("The Include real barcodes setting on Compare & export applies here too."),
            downloadButton(ns("p1_download"), "Save view and coordinates (.json)"))),
        div(class = "p1-kept",
          h4("How much detail survives?"),
          if (d > 1) sliderInput(ns("p1_k"), "Keep the first… (PCs)", 1L, d, min(2L, d), step = 1L, width = "100%")
          else p("Keeping the only fitted component."),
          p(class = "small-muted", "Move the slider to see how much of this cell’s profile you can rebuild. The plotted axes stay fixed."),
          uiOutput(ns("p1_triangle")),
          details("Show the math · distance and variance",
            "Squares add because the fitted directions are perpendicular. The whole fit supplies the denominator.",
            uiOutput(ns("p1_geometry"))))),
      details("Which cells are poorly represented by these PCs?",
        "The score plot can hide differences in other genes. Each bar counts cells. Moving right means the first PCs keep a larger share of a cell’s squared distance from the average cell.",
        actionButton(ns("p1_check_cells"),"Measure all cells"),
        uiOutput(ns("p1_distribution"))),
      details("Inspect each component", "One row per fitted PC in decreasing variance order. Choose a PC to inspect its gene weights below. Blue bars mark the PCs kept for reconstruction.",
              uiOutput(ns("p1_components")))),
    div(class = "pl-card", id = ns("p1_weights"),
      h3(class = "pl-question", "Which genes moved this cell?"),
      div(class = "p1-controls",
          selectInput(ns("p1_pc"), "Inspect a component", pcs, pcs[1L], selectize = FALSE, width = "175px"),
          uiOutput(ns("p1_score"))),
      p("A weight is shared across all cells. Multiply it by this cell’s adjusted gene value to get one signed contribution. Add those contributions for the score."),
      uiOutput(ns("p1_term")),
      div(class = "p1-table", id = ns("p1_features"),
          h4("Gene contributions"),
          p(class = "small-muted", "All fitted genes, largest absolute contribution first. Select an ID to trace it. Fit order is the original order after exclusions. Projection and residual use the first PCs kept above."),
          DT::DTOutput(ns("p1_gene_rows"))),
      details("Show the math · from count to score",
        "Check the selected gene, then compare the sum of all gene products with the fitted score.",
        uiOutput(ns("p1_math"))),
      details("Check a loading across cells",
        "The fitted weight can be checked independently by projecting this gene onto the fitted scores.",
        uiOutput(ns("p1_loading"))),
      details("Inspect cell coordinates and source rows",
        "All retained barcodes in fit order, one row per cell. Select a barcode to highlight it above. Search and sorting affect just this table. The last columns check the chosen component across cells.",
        div(id = ns("p1_cells"), class = "p1-table", DT::DTOutput(ns("p1_cell_rows")))),
      details("Reproduce the fitted model",
        "Each ruler has unit length and maximizes remaining squared scores perpendicular to earlier rulers.",
        p("The fit uses cells as rows and genes as columns. The direction of any axis can reverse, flipping scores and weights together without changing distances."),
        p("Run ", code(a$id), " · ", a$capture, ". Solver: ", f$solver,
          ". Requested ", requested, " PCs. Nonsingular PCs returned: ", d,
          ". Singular value cutoff: ", sprintf("%.17g", f$tolerance), "."),
        p(if (identical(f$solver, "irlba::irlba"))
            paste0("Truncated estimate, tolerance 1e-8, seed ", f$seed, ". One extra singular value checks the boundary for ties. ")
          else "Exact SVD uses no randomness. ",
          "Adjacent singular values within a relative gap of 1e-8 are flagged. ",
          sprintf("Estimated workspace %.1f MiB of %.1f MiB allowed.", f$plan$peak_mib, f$plan$limit_mib)),
        # Replaying the fitted IDs avoids substituting a log transform or reselecting genes.
        tags$pre(paste0("# From the committed snapshot a, with the project R files sourced\n",
          "values <- pl_input_values(a$expr)  # The actual numeric layer\n",
          "fit <- pl_fit_layer(values, a$fit$genes, npc = ", requested,
          "L,\n                    scale = ", a$settings$scale, ", seed = ", f$seed,
          "L)\nfit$genes  # exact input order\nfit$center\nfit$scale\nfit$loadings\nfit$scores\nfit$variance")),
        p("Selected constants excluded: ", length(f$dropped), ". Check the feature selection tab for the original mask."),
        p("Next check: colour by total counts. A gradient may reflect depth. Compare known markers within donors before assigning a biological explanation."))))
}

# Build row actions only from escaped IDs, never mutable display positions.
pl_pca_buttons <- function(id, field, chosen) {
  paste0('<button type="button" class="p1-link" data-field="', field, '" data-id="',
         htmltools::htmlEscape(id, attribute = TRUE), '" aria-pressed="',
         ifelse(id %in% chosen, "true", "false"), '">', htmltools::htmlEscape(id), '</button>')
}

pl_pca_rows <- function(df, sort_column = 1L, order = "asc") {
  # Sort the original numbers, not rounded strings. Supply the unrounded value on focus.
  render <- DT::JS("function(v, type) {
    if (type !== 'display' || typeof v !== 'number') return v;
    return '<button type=\"button\" class=\"p1-value\" title=\"' + v + '\">' + Number(v.toPrecision(6)) + '</button>';
  }")
  DT::datatable(df, rownames = FALSE, escape = -1L, selection = "none", class = "compact stripe",
    options = list(pageLength = 8L, lengthChange = FALSE, autoWidth = FALSE,
      order = if (is.null(sort_column)) list() else list(list(sort_column - 1L, order)),
      columnDefs = list(list(targets = seq.int(1L, ncol(df) - 1L), render = render)),
      language = list(search = "Filter rows")))
}

pl_pca_num <- function(x) sprintf("%.17g", x)

# Reconstruct one value with the saved method and IDs, never the draft controls.
pl_input_trace <- function(a, gene, barcode) {
  e <- a$expr                                           # Counts and depth come from the committed QC branch.
  values <- pl_input_values(e)                          # Some dense methods retain only fitted rows.
  if (!gene %in% rownames(values))
    return(p("This gene has no saved value in the PCA layer. Its counts remain available below."))
  info <- a$normalization$info                          # Use the actual fitted factors or model parameters.
  num <- pl_pca_num                                     # Round only when rendering the calculation.
  y <- as.numeric(e$counts[gene, barcode])              # Preserve a zero observation separately from its residual.
  n <- unname(e$totals[barcode])                        # Include every measured RNA gene in cell depth.
  value <- as.numeric(values[gene, barcode])            # This is the value before PCA centering and scaling.
  # An artifact-corrected count is an estimated input, even when stored as a whole number.
  corrected <- identical(a$run$settings$artifact$layer, "corrected")
  title <- p(strong(gene), " in ", strong(barcode), " · ", pl_input_label(e), " = ", num(value), ". ",
             if (corrected) "Input counts are estimates from the corrected layer.")
  if (is.null(e$method) || e$method %in% c("target_fixed", "target_median")) {
    # A fixed and a median target use the same library-depth formula.
    return(tagList(title, p("Natural log = ln(1 + ", num(y), " × ", num(e$target),
                            " / ", num(n), ") = ", num(value), ".")))
  }
  if (identical(e$method, "freeman_tukey")) {
    # The score uses the transformed value. Keep the log reference out of this calculation.
    x <- y * (e$target / n)
    return(tagList(title,
      p("Scaled count x = ", num(y), " × ", num(e$target), " / ", num(n), " = ", num(x), "."),
      p("√x + √(x + 1) − 1 = ", num(sqrt(x)), " + ", num(sqrt(x + 1)), " − 1 = ", num(value), ".")))
  }
  if (is.null(info)) return(tagList(title, p("Model parameters are unavailable for this saved fit.")))
  if (identical(e$method, "scran")) {
    factor <- info$scran$factors[[barcode]]             # Pooling supplies a mean-one divisor for this cell.
    return(tagList(title, p("Count / pooled size factor = ", num(y), " / ", num(factor),
      ". Natural log = ln(1 + ", num(y / factor), ") = ", num(value), ".")))
  }
  if (identical(e$method, "pearson")) {
    total <- sum(e$counts[gene, ])                      # Estimate one gene share across all retained cells.
    grand <- sum(e$totals)                              # Keep the same denominator used by the preview.
    mu <- n * (total / grand)                           # Expected count under a common share.
    theta <- info$theta                                 # Use the saved dispersion, independent of the gene widget.
    bounds <- c(-info$clip, info$clip)                  # Analytic clipping is symmetric.
    variance <- mu + mu^2 / theta                       # Extra-Poisson variance grows with squared depth.
    model <- p("Expected count μ = ", num(n), " × (", num(total), " / ", num(grand), ") = ", num(mu),
               ". Variance V = μ + μ² / ", num(theta), " = ", num(variance), ".")
  } else {
    pars <- info$model_pars_fit[gene, ]                 # Read this gene's fitted intercept, slope and dispersion.
    theta <- pars[["theta"]]                            # Infinite theta gives the Poisson limit.
    bounds <- info$clip                                 # Use the direct vst bounds recorded with the fit.
    mu <- exp(pars[["(Intercept)"]] + pars[["log_umi"]] * log10(n))
    variance <- max(mu + mu^2 / theta, info$set_min_var) # The fitted v2 floor limits very small variances.
    model <- p("Solver ", info$solver, ". Expected count μ = exp(", num(pars[["(Intercept)"]]),
      " + ", num(pars[["log_umi"]]), " × log10(", num(n), ")) = ", num(mu),
      ". Variance V = max(μ + μ² / ", num(theta), ", ", num(info$set_min_var), ") = ", num(variance), ".")
  }
  # Both residual methods divide the count difference by the fitted standard deviation.
  raw <- (y - mu) / sqrt(variance)
  tagList(title, model, p("Residual = (", num(y), " − ", num(mu), ") / √", num(variance),
    " = ", num(raw), ". Clipping to [", num(bounds[1]), ", ", num(bounds[2]), "] gives ", num(value),
    ". A negative value means the count was below the model expectation."))
}
pl_pca_pct <- function(x, denom) if (denom > 0) sprintf("%.2f%%", 100 * x / denom) else "at mean"

pl_pca_triangle <- function(tr, f, k) {
  retained <- sum(f$variance[seq_len(k)])
  # Draw using actual lengths in the full fitted feature space.
  radius <- sqrt(tr$total)
  ratio <- if (radius > 0) 130 / radius else 0
  x <- 38 + sqrt(tr$kept) * ratio
  y <- 155 - sqrt(tr$residual) * ratio
  len <- function(x) sprintf("%.5g", sqrt(x))
  div(div(class = "p1-triangle",
    tags$svg(viewBox = "0 0 205 185", role = "img", 'aria-label' = "Distance from mean to projection, then to cell",
      tags$line(x1 = 38, y1 = 155, x2 = x, y2 = y, stroke = "#506274", 'stroke-width' = 2),
      tags$line(x1 = 38, y1 = 155, x2 = x, y2 = 155, stroke = "#286da0", 'stroke-width' = 4),
      tags$line(x1 = x, y1 = 155, x2 = x, y2 = y, stroke = "#bf502c", 'stroke-width' = 3, 'stroke-dasharray' = 5),
      tags$circle(cx = 38, cy = 155, r = 4, fill = "#172b40"),
      tags$circle(cx = x, cy = 155, r = 4, fill = "#286da0"),
      tags$circle(cx = x, cy = y, r = 5, fill = "#bf502c"),
      tags$text(x = 38, y = 175, 'text-anchor' = "middle", "Mean"),
      if (radius > 0) tags$text(x = x, y = y - 10, 'text-anchor' = "middle", "Cell")),
    div(strong(if (k == 1) "Keeping PC1" else paste("Keeping the first", k, "PCs")), p("Mean to cell ", strong(len(tr$total))),
        p(class = "p1-blue", "Kept ", strong(len(tr$kept))),
        p(class = "p1-rust", "Residual ", strong(len(tr$residual))))),
    p(class = "small-muted", "The diagonal uses all genes in this fit. Blue shows how much distance the kept PCs capture. The dashed line shows what they miss."),
    lapply(list(list("This cell · squared distance", tr$kept, tr$total),
                list("All cells · variance", retained, f$total_variance)), function(z) {
      pct <- if (z[[3]] > 0) max(0, min(100, 100 * z[[2]] / z[[3]])) else 0
      div(class = "p1-meter", strong(pl_pca_pct(z[[2]], z[[3]])), z[[1]],
          div(span(style = sprintf("width:%.6f%%", pct))))
    }),
    p(class = "small-muted", strong(pl_pca_pct(max(0, f$total_variance - retained), f$total_variance)),
      " of variance is left out across all cells. The first bar compares squared distances for this cell alone. The second uses the sums across all cells."))
}

# The selected cell's projection here is restricted to the visible axes.
# It never supplies a distance or residual for the full-space triangle.
pl_pca_plot <- function(v, ns) {
  d <- ncol(v$s)
  type <- if (d == 3L) "scatter3d" else "scatter"
  xyz <- function(m) {
    list(x = unname(m[, 1]), y = if (d > 1) unname(m[, 2]) else rep(0, nrow(m)),
         z = if (d == 3) unname(m[, 3]))
  }
  cols <- list(list(0, "#accad4"), list(.5, "#358d95"), list(1, "#103f5a"))
  text <- htmltools::htmlEscape(rownames(v$s))
  for (j in seq_len(d)) text <- paste0(text, "<br>", colnames(v$s)[j], " ", signif(v$s[, j], 6))
  text <- paste0(text, "<br>", htmltools::htmlEscape(v$label), " ", signif(v$color, 6))
  alpha <- v$alpha
  if (d<3L && length(v$highlight)) alpha <- ifelse(rownames(v$s) %in% v$highlight,v$alpha,.10*v$alpha)
  p <- do.call(plotly::plot_ly, c(xyz(v$s), list(type = type, mode = "markers",
    source = ns("p1_scene"), text = text, hoverinfo = "text", customdata = rownames(v$s),
    marker = list(color = unname(v$color), colorscale = cols, cmin = min(v$color),
                  cmax = if (diff(range(v$color)) > 0) max(v$color) else min(v$color) + 1,
                  size = v$size, opacity = alpha, showscale = FALSE))))
  if (!is.na(v$i)) {
    point <- unname(v$s[v$i, ])
    foot <- point
    if (d > 1) foot[d] <- 0
    m <- rbind(rep(0, d), foot, point, rep(0, d))
    p <- do.call(plotly::add_trace, c(list(p = p, inherit = FALSE, type = type,
      mode = "lines+markers", hoverinfo = "skip", line = list(color = "#c5552a", width = 2),
      marker = list(size = c(6, 6, v$size + 4, 6), color = c("#162d42", "#286da0", "#da5928", "#162d42"))), xyz(m)))
  }
  axis <- function(i) list(title = v$names[i], zeroline = TRUE, zerolinecolor = "#8397a4",
                           gridcolor = "#e2eaef", showbackground = FALSE)
  if (d == 3) {
    p <- plotly::layout(p, scene = list(xaxis = axis(1), yaxis = axis(2), zaxis = axis(3),
                                        aspectmode = "data", dragmode = "orbit"))
  } else {
    y <- if (d == 2) c(axis(2), list(scaleanchor = "x", scaleratio = 1)) else list(visible = FALSE)
    p <- plotly::layout(p, xaxis = axis(1), yaxis = y)
  }
  p <- plotly::layout(p, showlegend = FALSE, uirevision = v$view, transition = list(duration = 0),
                      meta = list(plColour=list(label=v$label,low=signif(min(v$color),5),high=signif(max(v$color),5),
                                                 ramp=c("#accad4","#358d95","#103f5a"))),
                      margin = list(l = if (d == 2) 54 else 12, r = 14, b = if (d < 3) 48 else 10, t = 16))
  p <- plotly::config(p, displaylogo = FALSE, responsive = TRUE, displayModeBar = TRUE,
                      # Plotly expects an array. The visible Save PNG action includes the scale.
                      modeBarButtonsToRemove = c("sendDataToCloud","toImage"))
  htmlwidgets::onRender(p, "function(el, x, data) {window.plPcaScene(el, data);}",
                         data = list(id = v$id, view = v$view, input = ns("p1_pick"),
                                     webgl = ns("p1_webgl"), camera = ns("p1_camera")))
}

pl_pca_server <- function(input, output, session, active, gene, barcode, pick, selections=NULL) {
  ns <- session$ns
  interactive_plot <- nzchar(system.file(package = "plotly")) && requireNamespace("plotly", quietly = TRUE)
  output$p1_body <- renderUI({
    a <- active()
    if (is.null(a)) return(p(class = "pl-note", "Run the current settings to inspect the full PCA."))
    if (is.null(a$fit)) return(div(class = "pl-note", strong("Full PCA unavailable. "), a$fit_error,
                                   " Check the retained cells and variable genes."))
    pl_pca_body(ns, a, interactive_plot)
  })
  fit <- reactive({ req(active()$fit) })
  pcs <- reactive(colnames(fit()$scores))
  pc <- reactive({ if (isTRUE(input$p1_pc %in% pcs())) input$p1_pc else pcs()[1] })
  # Accept an ID only for the same run that supplied the interactive element.
  observeEvent(input$p1_pick, {
    event <- input$p1_pick
    a <- active()
    req(!is.null(a$fit), identical(event$fit, a$id))
    if (identical(event$field,"population")) {
      req(identical(event$view,view()$view),is.function(selections$set_focus))
      ids <- unique(as.character(unlist(event$ids,use.names=FALSE)))
      req(length(ids),all(ids %in% rownames(a$fit$scores)))
      return(selections$set_focus(ids,paste("PCA",paste(colnames(view()$s),collapse=" and ")),"pca"))
    }
    req(is.character(event$id), length(event$id) == 1L)
    switch(event$field,
      gene = if (event$id %in% a$fit$genes) pick(gene = event$id),
      barcode = if (event$id %in% rownames(a$fit$scores)) pick(barcode = event$id),
      pc = if (event$id %in% pcs()) updateSelectInput(session, "p1_pc", selected = event$id))
  })
  k <- reactive({
    n <- length(pcs())
    if (is.null(input$p1_k) || n == 1) min(n, 2L) else max(1L, min(n, as.integer(input$p1_k)))
  })
  cell <- reactive({
    validate(need(isTRUE(barcode() %in% rownames(fit()$scores)),
                  "Choose a retained barcode to see this cell’s calculation."))
    barcode()
  })
  tr <- reactive(pl_triangle(active()$expr, fit(), cell(), k()))
  # This optional calculation uses the fitted matrix once. Moving the slider reuses the denominators.
  coverage <- reactiveVal(NULL)
  observeEvent(input$p1_check_cells,{
    a <- req(active())
    req(a$fit)
    if (!identical(coverage()$key,a$key))
      withProgress(message="Measuring each cell’s distance",value=.5,
        coverage(list(key=a$key,total=pl_pca_totals(a$expr,a$fit))))
  })
  fractions <- reactive({
    z <- req(coverage())
    req(identical(active()$key,z$key))
    pl_pca_percent(fit(),z$total,k())
  })
  output$p1_distribution <- renderUI({
    x <- fractions()
    tagList(p("First ",k()," PCs · ",sum(!is.finite(x))," cells at the mean have no percentage. Move the slider to change the reconstruction. The fitted PCA stays fixed."),
      p("Drag across the low end to follow cells with more detail outside these PCs. A low percentage can reflect noise or a pattern shared by few cells. Check other genes and RNA totals before deciding."),
      plotOutput(ns("p1_fraction"),height=210,brush=pl_brush(ns,"p1_fraction","x")))
  })
  fraction_plot <- renderPlot({
    x <- fractions()
    validate(need(any(is.finite(x)),"No cell differs from the average."))
    graphics::par(mar=c(4,4,1,1))
    graphics::hist(x[is.finite(x)],breaks=seq(0,100,by=2),main="",col="#216e88",border="white",
      xlab="Squared distance kept for each cell (%)",ylab="Cells",xlim=c(0,100))
    point <- x[barcode()]
    if (length(point) && is.finite(point)) graphics::abline(v=point,col="#c5552a",lwd=2)
  })
  output$p1_fraction <- pl_region_output(input,"p1_fraction",selections,fraction_plot,function() {
    x <- fractions()
    pl_region_points(names(x),x,label=paste("Squared distance kept by the first",k(),"PCs (%)"))
  })
  series <- reactive({
    e <- active()$expr
    ids <- rownames(fit()$scores)
    values <- pl_input_values(e)                        # Use the same scale for colour, cell rows and loadings.
    if (isTRUE(gene() %in% rownames(values))) as.numeric(values[gene(), ids])
  })
  view <- reactive({
    f <- fit()
    d <- min(length(pcs()), if (identical(input$p1_mode, "3D")) 3L else 2L)
    axes <- vapply(seq_len(d), function(i) {
      key <- input[[paste0("p1_axis", i)]]
      if (isTRUE(key %in% pcs())) key else pcs()[i]
    }, character(1))
    validate(need(!anyDuplicated(axes), "Choose a different PC for each visible axis under Axes and camera."))
    s <- f$scores[, axes, drop = FALSE]
    depth <- identical(input$p1_colour, "total") || is.null(series())
    color <- if (depth) active()$expr$totals[rownames(s)] else series()
    list(id = active()$id, view = paste(c(active()$id, axes), collapse = "/"), s = s,
         names = sprintf("%s (%.2f%%)", axes, 100 * f$variance[axes] / f$total_variance),
         color = as.numeric(color), label = if (depth) "Total counts" else paste(gene(), pl_input_label(active()$expr)),
         i = match(barcode(), rownames(s))[1], size = if (is.null(input$p1_size)) 6 else input$p1_size,
         alpha = if (is.null(input$p1_alpha)) .75 else input$p1_alpha)
  })

  # Use the same score columns, units, colouring and cell IDs in software 3D.
  software <- reactive(ncol(view()$s) == 3 && (!interactive_plot || identical(input$p1_webgl, FALSE)))
  output$p1_orbit <- renderUI({
    req(software())
    v <- view()
    scene <- list(view = v$view, id = v$id, ids = rownames(v$s), names = v$names,
                  s = unname(v$s), i = v$i - 1L, values = v$color, label = v$label,
                  size = v$size, alpha = v$alpha, input = ns("p1_pick"), camera = ns("p1_camera"))
    div(class = "p1-software",
      tags$canvas(tabindex = "0", role = "img", "aria-label" = "3D scores. Rotate with arrow keys. Select by barcode in the cell table.",
                  "data-scene" = as.character(jsonlite::toJSON(scene, digits = NA, auto_unbox = TRUE, na = "null"))),
      div(class = "p1-controls",
          tags$button(type = "button", class = "btn btn-default btn-sm p1-reset", "Reset view"),
          tags$button(type = "button", class = "btn btn-default btn-sm p1-out", "Zoom out"),
          tags$button(type = "button", class = "btn btn-default btn-sm p1-in", "Zoom in")),
      p(class = "small-muted", "Software 3D · Drag or use arrow keys to rotate. Shift-drag to pan."),
      div(class = "p1-hover"),
      tags$script(HTML("window.plPcaOrbit();")))
  })
  if (interactive_plot) {
    output$p1_scene <- plotly::renderPlotly({
      v <- view()
      req(!software())
      if (is.function(selections$focus)) v$highlight <- selections$focus()$ids
      pl_pca_plot(v, ns)
    })
  } else {
    flat <- reactive({
      req(!software())
      v <- view()
      data.frame(id = rownames(v$s), x = v$s[, 1], y = if (ncol(v$s) > 1) v$s[, 2] else 0)
    })
    flat_plot <- renderPlot({
      v <- view()
      xy <- flat()
      palette <- grDevices::colorRampPalette(c("#accad4", "#103f5a"))(100)
      colour <- 1 + floor(99 * (v$color - min(v$color)) / max(diff(range(v$color)), .Machine$double.eps))
      graphics::par(mar = c(4, 4, 1, 1))
      graphics::plot(xy$x, xy$y, asp = 1, pch = 16, col = palette[colour], xlab = v$names[1],
                     ylab = if (ncol(v$s) > 1) v$names[2] else "", yaxt = if (ncol(v$s) > 1) "s" else "n")
      graphics::points(0, 0, pch = 3)
      if (!is.na(v$i)) {
        x <- xy$x[v$i]
        y <- xy$y[v$i]
        graphics::lines(c(0, x, x, 0), c(0, 0, y, 0), col = "#c5552a")
        graphics::points(x, y, pch = 16, col = "#da5928", cex = 1.5)
      }
    })
    output$p1_flat <- pl_region_output(input,"p1_flat",selections,flat_plot,function() {
      d <- flat()
      pl_region_points(d$id,d$x,d$y,"PCA scores")
    })
    observeEvent(input$p1_hit, {
      hit <- nearPoints(flat(), input$p1_hit, xvar = "x", yvar = "y", maxpoints = 1)
      if (nrow(hit)) pick(barcode = hit$id[1])
    })
  }
  output$p1_download <- downloadHandler(filename = function() "pca-view.json", content = function(path) {
    v <- view()
    camera <- input$p1_camera
    include_ids <- isTRUE(input$export_ids)
    id <- function(ids) if (include_ids) ids else paste0("bag", match(ids, active()$run$candidates))
    jsonlite::write_json(list(fit = v$id, capture = active()$capture, selected = id(barcode()),
      pca_input = pl_input_label(active()$expr),          # Identify the fit even when colouring by depth.
      identifiers = if (include_ids) "real barcodes" else "candidate-order aliases",
      axes = colnames(v$s), coordinates = data.frame(barcode = id(rownames(v$s)), v$s, row.names = NULL),
      colour_by = v$label, colour_values = v$color, size = v$size, opacity = v$alpha,
      display = if (identical(camera$view, v$view)) camera else NULL),
      path, digits = NA, auto_unbox = TRUE, null = "null")
  })
  output$p1_coords <- renderUI({
    v <- view()
    s <- v$s
    i <- v$i
    overlap <- if (!is.na(i)) which(rowSums(sweep(s, 2L, s[i, ], "-")^2) == 0) else integer()
    tagList(
      if (is.null(series()) && !identical(input$p1_colour, "total"))
        p("This gene is outside the saved input matrix. Colours show cell totals."),
      p(class = "small-muted", "Pick a dot or use the cell table. ", span(class = "p1-gradient"), " ",
        v$label, " · ", paste(signif(range(v$color), 4), collapse = " to ")),
      if (is.na(i)) p("This barcode is outside the fitted cells.")
      else tagList(p(strong(class = "p1-rust", rownames(s)[i]), " · ",
                    paste(colnames(s), signif(s[i, ], 5), collapse = " · ")),
                   p(class = "small-muted", strong("Visible axes only. "),
                     if (ncol(s) == 1) "One axis shows the score from the mean."
                     else tagList(
                       paste0("The orange triangle traces the distance from the average cell to this cell using ",
                              paste(colnames(s), collapse = " and "), "."),
                       # Reversing the axes preserves distance, but simply counting them is insufficient.
                       if (setequal(colnames(s), pcs()[seq_len(k())]))
                         " Its diagonal represents the same distance as the blue side on the right because both use exactly these axes."
                       else " The blue side on the right uses a different set of axes. The lengths can differ.")),
                   if (length(overlap) > 1) tags$details(tags$summary(length(overlap), " cells share these coordinates"),
                     p(paste(rownames(s)[overlap], collapse = ", ")), p("Choose by barcode in the cell table."))))
  })

  num <- pl_pca_num
  highlight <- function(x) tags$button(type = "button", class = "p1-value p1-amount", title = num(x), sprintf("%.6g", x))
  output$p1_triangle <- renderUI(pl_pca_triangle(tr(), fit(), k()))
  output$p1_geometry <- renderUI({
    t <- tr()
    f <- fit()
    ss <- sum(f$scores[, pc()]^2)
    n <- nrow(f$scores)
    total <- f$total_variance
    kept <- sum(f$variance[seq_len(k())])
    tagList(
      p(strong(cell()), " · lengths are square roots of the following squared distances in ",
        if (active()$settings$scale) "standardized gene space." else "centered gene space.",
        " Input · ", pl_input_label(active()$expr), "."),
      p("Total = Σ adjusted value² = ", num(t$total), ". Kept = Σ score² over the first ", k(),
        " PC(s) = ", num(t$kept), ". Squared residual length = Σ (adjusted value − projection)² = ", num(t$residual), "."),
      p("For this cell, residual length = √", num(t$residual), " = ", num(sqrt(t$residual)), "."),
      p("Total − kept − squared residual length = ", num(t$total - t$kept - t$residual),
        ". Passed within ", num(1e-8 * max(1, t$total)), "."),
      p("Cell share = 100 × ", num(t$kept), " / ", num(t$total), " = ",
        if (t$total > 0) paste0(num(100 * t$kept / t$total), "%.") else "undefined at the mean."),
      p(strong(pc()), " sample variance = Σ score² / (cells − 1) = ", num(ss), " / (", n, " − 1) = ",
        num(f$variance[pc()]), ". Each score uses the same fitted mean, so one degree of freedom is lost."),
      p("Total input variance = Σ (gene SD / divisor)² = ", num(total), ". Group share = 100 × ",
        num(kept), " / ", num(total), " = ", num(100 * kept / total), "%."),
      p("Across all cells, variance left out = total variance − kept variance = ",
        num(total), " − ", num(kept), " ≈ ", num(max(0, total - kept)), "."),
      p("Equivalently, add the squared residual lengths and divide by cells − 1. ",
        "The sum follows from (total variance − kept variance) × (cells − 1) ≈ ",
        num(max(0, total - kept) * (n - 1)), ". Dividing by ", n, " − 1 gives ",
        num(max(0, total - kept)), ", or ", pl_pca_pct(max(0, total - kept), total), " of total variance."),
      p("Review the ", tags$a(href = paste0("#", ns("p1_features")), "gene terms"), " or ",
        tags$a(href = paste0("#", ns("p1_cells")), "cell terms"), " below."))
  })
  output$p1_components <- renderUI({
    f <- fit()
    val <- f$variance
    scores <- f$scores[cell(), ]
    df <- data.frame(PC = pcs(), Score = signif(scores, 6), 'Score²' = signif(scores^2, 6),
                     Variance = signif(val, 6), 'Input share' = sprintf("%.3f%%", 100 * val / f$total_variance),
                     check.names = FALSE)
    div(class = "p1-table", tags$table(class = "calc",
      tags$thead(tags$tr(lapply(names(df), tags$th), tags$th("Relative to PC1"))),
      tags$tbody(lapply(seq_len(nrow(df)), function(i) {
        tags$tr(class = if (pc() == pcs()[i]) "hl",
          tags$td(HTML(pl_pca_buttons(pcs()[i], "pc", pc()))),
          lapply(df[i, -1, drop = TRUE], function(x) tags$td(as.character(x))),
          tags$td(div(class = "p1-bar", span(style = sprintf("width:%.6f%%;background:%s",
            100 * val[i] / val[1], if (i <= k()) "#286da0" else "#afbeca")))))
      }))))
  })
  products <- reactive({
    terms <- tr()$terms
    terms$weight <- fit()$loadings[terms$gene, pc()]
    terms$product <- terms$z * terms$weight
    terms
  })
  chosen <- reactive({
    validate(need(isTRUE(gene() %in% fit()$genes),
                  "This gene has no weight in the fit. Select a fitted gene below to see its terms."))
    products()[match(gene(), products()$gene), ]
  })
  output$p1_score <- renderUI({
    p(strong(cell()), " · ", pc(), " score ", highlight(fit()$scores[cell(), pc()]))
  })
  output$p1_term <- renderUI({
    g <- chosen()
    div(class = "pl-note", strong(g$gene), " · adjusted value ", highlight(g$z),
        " × weight ", highlight(g$weight), " = ", highlight(g$product),
        " · Other genes together ", highlight(sum(products()$product[products()$gene != g$gene])))
  })
  output$p1_gene_rows <- DT::renderDT({
    g <- products()
    f <- fit()
    pl_pca_rows(data.frame(
      Gene = pl_pca_buttons(g$gene, "gene", gene()), 'Fit order' = seq_len(nrow(g)),
      Weight = g$weight, Contribution = g$product, 'Absolute contribution' = abs(g$product),
      Counts = as.numeric(active()$expr$counts[g$gene, cell()]), 'PCA input' = g$value,
      Mean = g$center, SD = unname(f$sd[g$gene]), Divisor = g$scale,
      Centered = g$value - g$center, Adjusted = g$z, Projected = g$projected, Residual = g$residual,
      check.names = FALSE, row.names = NULL), 5, "desc")
  })
  scores <- reactive({
    f <- fit()
    ids <- rownames(f$scores)
    df <- data.frame(Barcode = ids, Total = active()$expr$totals[ids],
                     f$scores[, colnames(view()$s), drop = FALSE], check.names = FALSE)
    df[["Score"]] <- f$scores[, pc()]
    df[["Score²"]] <- df$Score^2
    if (!is.null(series())) {
      df$Counts <- as.numeric(active()$expr$counts[gene(), ids])
      df[["PCA input"]] <- series()                     # This may be a signed residual or a log value.
      if (gene() %in% f$genes) {
        df$Adjusted <- (df[["PCA input"]] - f$center[gene()]) / f$scale[gene()]
        df[["Adjusted × score"]] <- df$Adjusted * df$Score
      }
    }
    df
  })
  output$p1_cell_rows <- DT::renderDT({
    df <- scores()
    df$Barcode <- pl_pca_buttons(df$Barcode, "barcode", barcode())
    names(df)[2] <- "Cell total"
    names(df)[names(df) == "Score"] <- paste(pc(), "score")
    pl_pca_rows(df, NULL)
  })
  output$p1_math <- renderUI({
    g <- chosen()
    f <- fit()
    j <- cell()
    w <- f$loadings[g$gene, seq_len(k())]
    s <- f$scores[j, seq_len(k())]
    tagList(
      pl_input_trace(active(), g$gene, j),               # Derive the actual PCA input from the retained count.
      p("Mean over all retained cells = ", num(sum(series())), " / ", length(series()), " = ", num(g$center),
        ". Sample SD = √(", num(sum((series() - g$center)^2)), " / ", length(series()) - 1, ") = ", num(f$sd[g$gene]), "."),
      p("Adjusted input = (", num(g$value), " − ", num(g$center), ") / ", num(g$scale), " = ", num(g$z), "."),
      p(pc(), " term = ", num(g$z), " × ", num(g$weight), " = ", num(g$product),
        ". Sum over ", nrow(products()), " genes = ", num(sum(products()$product)),
        ". Fitted score = ", num(f$scores[j, pc()]), "."),
      p("Gene projection = Σ (weight × score) for the first ", k(), " PC(s) = ", num(g$projected),
        ". Residual = ", num(g$z), " − ", num(g$projected), " = ", num(g$residual), "."),
      div(class = "p1-table", calc_table(data.frame(PC = pcs()[seq_len(k())], Weight = num(w),
        Score = num(s), Product = num(w * s), check.names = FALSE))),
      p("Floating-point values are shown to 17 significant digits. Source rows appear in the gene and cell tables."))
  })
  output$p1_loading <- renderUI({
    g <- chosen()
    s <- scores()
    numerator <- sum(s[["Adjusted × score"]])
    denominator <- sum(s[["Score²"]])
    p(strong(g$gene), " · ", pc(), " weight check over ", nrow(s),
      " cells = Σ (adjusted input × score) / Σ score² = ", num(numerator), " / ", num(denominator),
      " = ", num(numerator / denominator), ". Fitted weight = ", num(g$weight),
      ". Absolute difference = ", num(abs(numerator / denominator - g$weight)),
      ". Approximate fits and floating-point arithmetic can leave small differences. ",
      tags$a(href = paste0("#", ns("p1_cells")), "See cell terms."))
  })
}
