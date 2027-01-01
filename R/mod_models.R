# Build one set of controls for both views. Using a single set of input IDs keeps
# the selected method, preview, status and name identical when navigating tabs.
pl_analysis_tabs <- function(ns, ...) {
  tabs <- shiny::tabsetPanel(id = ns("pill"), type = "pills", ...)
  # Insert a sibling of the content panes, so changing tabs never duplicates or resets these inputs.
  # The archived example occupies Normalize by itself. Hiding these panels
  # preserves the live controls and keeps their results out of the archive.
  live <- sprintf("input['%s'] === 'Normalize' && input['%s'] !== 'example'", ns("pill"),ns("adv_mode"))
  panel <- shiny::conditionalPanel(sprintf("(%s) || input['%s'] === 'Counts & models'",live,ns("pill")),
                                   pl_research_guide_ui(ns), pl_normalization_ui(ns))
  trace <- shiny::conditionalPanel(live, pl_norm_ui(ns))
  htmltools::tagQuery(tabs)$children(".tab-content")$after(panel, trace)$allTags()
}

pl_normalization_ui <- function(ns) {
    shiny::div(class = "pl-card", id = ns("rp_panel"), tabindex = "-1",
      shiny::h3(class = "pl-question", "Which cells stay together when normalization changes?"),
      shiny::uiOutput(ns("rp_active"), role = "status"),
      shiny::p("Preview shows which cells stay neighbors after your change. You can inspect a normalization before using it. A feature-only comparison keeps the current normalization."),
      shiny::div(class = "pl-line pl-settings",
        shiny::selectInput(ns("rp_change"), "Trying out · method or comparison", list(
          "Normalization · same genes and scaling" = c(
          "Median target (same log method)" = "target_median",
          "Fixed log target from the sidebar" = "target_fixed",
          "Freeman–Tukey square root" = "freeman_tukey",
          "scran pooled size factors" = "scran",
          "Analytic Pearson residuals (θ = 100)" = "pearson"),
          "Fixed targets · same genes and scaling" = c(
          "Log 10,000 · fixed" = "log10k", "Log 1,000 · fixed" = "log1k",
          "Freeman–Tukey 10,000 · fixed" = "FT10k"),
          "Feature selection · same log values" = c(
          "Genes chosen by Pearson residual variance" = "pearson_genes",
          "HVGs by scran::modelGeneVar" = "modelgenevar",
          "Half as many deviance genes, plus ties" = "n_genes"),
          "PCA or graph" = c(
          "15 PCs instead of the active count" = "npcs",
          "Centre only, no SD scaling" = "center_only"),
          "Combined recipe · values and genes" = c(
          "Wagner-inspired · all varying genes" = "wagner",
          "SCTransform v2 and residual variance genes" = "sct")), width = "340px"),
        shiny::actionButton(ns("rp_run"), "Preview", class = "btn-primary"),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_running")),
          shiny::actionButton(ns("rp_cancel"), "Cancel preview"))),
      shiny::uiOutput(ns("rp_status"), class = "pl-preview-status", container = shiny::tags$div, role = "status"),
      # Only method previews may become an active run. The server rechecks eligibility on every click.
      shiny::div(class = "pl-line pl-settings",
        shiny::conditionalPanel(sprintf("output['%s']", ns("nl_preview_ready")),
          shiny::actionButton(ns("nl_preview"), "Inspect preview stencil",
            title = "Compare the completed preview with raw counts in scTerrain. This leaves the active run unchanged.")),
        shiny::textInput(ns("rp_name"), "Analysis name", placeholder = "e.g. Pearson, 10 PCs", width = "245px"),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_ready")),
          shiny::actionButton(ns("rp_apply"), "Use for analysis", class = "btn-primary")),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_previous")),
          shiny::actionButton(ns("rp_return"), "Return to previous run"))),
      pl_lesson_ui(ns),                               # Read the selected method without changing the fitted analysis.
      shiny::uiOutput(ns("rp_body")),
      shiny::tags$details(class="pl-math", shiny::tags$summary("Which previews did I try on this dataset?"),
        shiny::p("Each row is a preview request. Complete means you inspected a result. Adopted means you used it for analysis at least once. The Currently using line above tells you which run is active now."),
        shiny::p("Export before opening another dataset. The default CSV leaves out identifiers, names and messages. Use Include real barcodes in Compare & export for private details."),
        DT::DTOutput(ns("rp_history")),shiny::downloadButton(ns("rp_history_csv"),"Download preview history"),
        shiny::downloadButton(ns("rp_manifest"),"Download preview settings")))
}

# Counts & models: start from one real gene, then compare representations on the
# same retained cells. Only an explicit, named adoption can replace the active fit.

pl_models_ui <- function(ns) {
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Did we count more of this gene than we would expect?"),
      shiny::p("We usually detect more of a gene when we collect more RNA. Pick a Gene and Barcode above. Compare that cell with all retained cells, including itself."),
      shiny::tags$details(
        shiny::tags$summary("Try changing the amount of scatter the model allows"),
        shiny::p("Even cells with the same RNA proportions can give different counts by chance. Lower θ to allow more scatter. The expected count stays fixed. Select the checkbox to estimate θ from this gene instead."),
        shiny::div(class = "pl-line pl-settings",
          shiny::numericInput(ns("md_theta"), "Scatter setting (θ)", 100, min = 0.01, step = 10, width = "170px"),
          shiny::checkboxInput(ns("md_fit_theta"), "Estimate θ from this gene", FALSE),
          shiny::numericInput(ns("md_clip"), "Clip residuals at ±", NA, min = 0.1, step = 1, width = "155px")),
        shiny::p("The residual measures how far a count sits above or below its expectation. Clipping limits the reported value to reduce the influence of extreme counts. Try 2 to see the limit. Leave blank for the square root of the number of cells. The dots stay in place. These controls only affect this explanation."))),
    shiny::uiOutput(ns("md_body")),
    shiny::conditionalPanel(sprintf("output['%s']",ns("md_available")),
      tags$details(class="pl-math",tags$summary("Read the graph values by count or by cell"),
        p("The first table counts cells in each bar. A model gives the average number of cells expected in that bar. The last row includes the larger counts too."),
        DT::DTOutput(ns("md_bars")),
        p("Each row below is one dot. Find your barcode to see the gene count, total and expected value. An empty residual means the model has no spread."),
        DT::DTOutput(ns("md_points")))))
}

pl_models_server <- function(input, output, session, ctx) {
  ns <- session$ns
  reg <- ctx$registry
  gene <- reactive({
    a <- req(ctx$active()); g <- ctx$gene()
    validate(need(isTRUE(g %in% rownames(a$expr$counts)), "Select a gene."))
    g
  })
  name_of <- function(id) { f <- ctx$active()$run$features; n <- f$name[match(id, f$feature_id)]; if (is.na(n)) id else n }
  # A new gene or count layer needs a fresh fit. Clipping and a manual θ leave the data alone.
  observations <- reactive({
    a <- ctx$active(); g <- gene()
    y <- as.numeric(a$expr$counts[g, ]); n <- as.numeric(a$expr$totals)
    # An unavailable fit (no counts) differs from a fitted Poisson limit (infinite θ).
    list(y = y, n = n, ids = colnames(a$expr$counts), fit = pl_fit_theta(y, n))
  })
  dispersion <- reactive({
    fit <- observations()$fit
    th <- if (isTRUE(input$md_fit_theta)) fit$theta else pl_or(input$md_theta, 100)
    # Typed values can bypass the minimum in the browser. Check once for both plots.
    if (!is.na(fit$theta) && !isTRUE(input$md_fit_theta))
      validate(need(is.numeric(th) && length(th) == 1L && is.finite(th) && th > 0,
                    "Enter a positive dispersion (θ) or use the fitted value."))
    th
  })
  model <- reactive({
    x <- observations()
    clip <- pl_or(input$md_clip, NA_real_)
    if (is.na(clip)) clip <- sqrt(length(x$y))
    validate(need(is.finite(clip) && clip > 0, "Enter a positive clipping limit or leave it blank."))
    x$m <- pl_gene_model(x$y, x$n, dispersion(), clip)
    x
  })
  output$md_body <- renderUI({
    if (is.null(ctx$active())) return(p(class = "pl-note", "Click Run through PCA above to see this gene across the retained cells."))
    x <- model(); m <- x$m; b <- ctx$barcode(); i <- match(b, x$ids)
    # Both the gene count and cell total inherit the same layer provenance.
    origin <- if (identical(ctx$run()$settings$artifact$layer, "corrected")) "estimated" else "observed"
    r <- ctx$run()
    context <- tagList(p(strong("What was measured? "),fmt(nrow(r$raw))," measured genes in ",
      fmt(length(x$ids)), " retained cells. Depth is the sum of counts across these genes in one cell. ",
      if (origin=="estimated") "These are estimates after RNA correction."
      else if (identical(tolower(r$settings$units),"umi"))
        "A UMI is a molecular tag. We use these tags to count captured RNA molecules once, even when they were copied many times."
      else "Check the input units in Import report before interpreting this as a molecule count."),
      pl_excluded_cell(r,b))
    # With zero variance only the counts have a plot. Keep the selected barcode and layer visible.
    if (!m$defined) return(div(class = "pl-card", context,
      p(strong(name_of(gene())), " · 0 of ", fmt(length(x$y)), " retained cells have a positive count ",
        if (origin == "estimated") "after correction." else "in the observed data."),
      p("Each bar counts cells. Move right for more gene counts and up for more cells. Here all the cells fall at zero. Drag across the first bar to highlight them."),
      div(class = "pl-split", plotOutput(ns("md_freq"), height = 260,brush=pl_brush(ns,"md_freq","x")),
        div(class = "pl-note", role = "status",
          strong("Why is there no residual plot?"),
          p("Every count is zero. The model predicts zero with no variation, so the Pearson residual is undefined."),
          p(if (origin == "estimated") "Check the original counts before interpreting these corrected zeros."
            else "Zero detected counts do not rule out expression."),
          p("Select a gene with at least one count to see its residuals."))),
      if (!is.na(i)) p(strong(b), " · count ", pl_value(x$y[i], "Input count", ns("md_math"), origin),
        " of ", pl_value(x$n[i], "All RNA counts in this cell", ns("md_math"), origin),
        " · expected 0 · P(0) under the model = 1"),
      pl_math(ns("md_math"), "Show why the residual is undefined", uiOutput(ns("md_calc")))))
    tagList(
      div(class = "pl-card",
        context,
        # Follow cell A into the pooled comparison, using exactly the values that feed both plots.
        p(strong(name_of(gene())), " · ", fmt(sum(x$y > 0)), " of ", fmt(length(x$y)), " cells have a positive count. ",
          "Across all retained cells, including zeros, ", fmt(sum(x$y)), " of ", fmt(sum(x$n)), " counts belong to this gene",
          if (origin == "estimated") " after correction", " (", strong(pl_sig(100 * m$share, 4), "%"), ")."),
        if (!is.na(i)) tagList(
          p(strong("Cell ", match(b, colnames(ctx$run()$raw)), " · ", b), " · ", pl_value(x$y[i], "Selected gene count", ns("md_math"), origin,
              text = paste(fmt(x$y[i]), if (origin == "estimated") "estimated" else "observed")),
            " · ", pl_value(m$mu[i], "Expected count at the pooled share", ns("md_math"),
              text = paste(if (m$mu[i] < .01) pl_sig(m$mu[i], 3) else fmt(m$mu[i], 2), "expected")),
            " if that share applied to this cell’s ", fmt(x$n[i]), " counts."),
          p("The expected value is an average over repeated measurements. It can fall between whole counts.")),
        div(class = "pl-split",
          div(p(strong("How many cells have each count? "), "Read gene counts across and numbers of cells up. The last bar groups high counts. The blue line allows random counting alone (Poisson). The orange line allows extra scatter (negative binomial, NB). Compare the bar at zero with both predictions. Drag across the centers of the bars to select the actual cells, including everyone in the last bar."),
              plotOutput(ns("md_freq"), height = 260,brush=pl_brush(ns,"md_freq","x"))),
          div(p(strong("Which cells stand out? "), "Each dot is one cell. Moving right means more total counts. Equal steps multiply the total by the same factor. Height shows how far the count is above or below the expected value, relative to typical scatter. Dots on one curve have the same gene count. Drag a box around high or low dots to inspect those cells on the map."),
              plotOutput(ns("md_resid"), height = 260,brush=pl_brush(ns,"md_resid","xy")))),
        # The plotted residual is uncapped. Clipping affects the separate summary value only.
        if (!is.na(i)) p("Selected cell · ",
          pl_value(m$resid_nb[i], "Orange dot, residual before clipping", ns("md_math"),
            text = paste("Orange dot", if (abs(m$resid_nb[i]) < .01) pl_sig(m$resid_nb[i], 3) else fmt(m$resid_nb[i], 2))), " · ",
          pl_value(m$resid[i], "Residual limited to the chosen range", ns("md_math"),
            text = paste("After clipping", pl_sig(m$resid[i], 5))),
          " · Limit ±", pl_sig(m$clip, 4), ". Dotted lines mark the limits when in view. Clipping caps the number without moving the dot."),
        pl_math(ns("md_math"), "Show the math · expected count, zeros, dispersion and the residual",
          p("Common share p = ", pl_value(m$share, "Total gene counts divided by all counts", ns("md_math")), ". ",
            "Fitted θ for this gene = ", if (is.finite(x$fit$theta)) pl_value(x$fit$theta, "Estimated scatter setting", ns("md_math"), "estimated", 4)
            else strong("no extra spread"), "."),
          if (!is.na(i)) p("Chance of zero · Poisson ", pl_value(m$p0_pois[i], "Poisson probability of zero", ns("md_math")),
            " · NB ", pl_value(m$p0_nb[i], "Negative binomial probability of zero", ns("md_math"))),
          uiOutput(ns("md_calc"))),
        div(class = "pl-note", "A group of high counts could reflect a cell type, or extra variation in what was captured. Check whether other genes associated with that cell type rise in the same cells. One high dot alone cannot identify a cell type.")),
      tags$details(tags$summary("How well do the two models predict zeros?"),
        pl_check_box("Lause et al. (2021) use θ = 100 as a starting value. An estimate from this gene may differ.",
        # Sum per-cell zero probabilities to get the expected number of zeros across these depths.
        sprintf("Poisson predicts %s cells with zero counts. NB at θ = %s predicts %s. This dataset has %s.", pl_sig(sum(m$p0_pois), 5),
                pl_sig(m$theta, 4), pl_sig(sum(m$p0_nb), 5), fmt(sum(x$y == 0))),
        sprintf("%s cells have |residual| at the clip of %s.", fmt(m$clipped), pl_sig(m$clip, 4)),
        "An estimate of θ from these cells alone is uncertain for rare genes.",
        "A similar number of zeros can fit more than one explanation. Check the other bars too.")))
  })
  output$md_available <- reactive(!is.null(ctx$active()$fit))
  outputOptions(output,"md_available",suspendWhenHidden=FALSE)
  # The graph and keyboard-accessible tables use one calculation and identical bin boundaries.
  # Poisson uses only the measured counts and depths. θ changes the second curve alone.
  poisson <- reactive({
    x <- observations()
    pl_count_frequencies(x$y, x$n, Inf)
  })
  frequencies <- reactive({
    x <- observations()
    fp <- poisson()
    th <- dispersion()
    fn <- if (!is.na(x$fit$theta)) pl_count_frequencies(x$y, x$n, th, max_x = max(fp$x))
    list(fp = fp, fn = fn, theta = th)
  })
  points_table <- function(z) DT::datatable(z,rownames=FALSE,selection="none",
                                              options=list(scrollX=TRUE,pageLength=5,order=list()))
  output$md_bars <- DT::renderDT({
    f <- frequencies()
    z <- data.frame(Count=f$fp$label, Cells=f$fp$observed)
    if (!is.null(f$fn)) {
      z$Poisson <- f$fp$expected
      z$Negative_binomial <- f$fn$expected
    }
    points_table(z)
  })
  output$md_points <- DT::renderDT({
    x <- model()
    points_table(data.frame(Barcode=x$ids, Total=x$n, Gene_count=x$y, Expected=x$m$mu,
                            Residual=x$m$resid_nb, After_clipping=x$m$resid))
  })
  count_plot <- renderPlot({
    f <- frequencies()
    fp <- f$fp
    fn <- f$fn
    graphics::par(mar = c(4, 4, 2, 1), mgp = c(2.2, .6, 0), las = 1, cex = .85)
    h <- graphics::barplot(fp$observed, names.arg = fp$label, col = "#cde2fb", border = "white", ylim = c(0, max(fp$observed, fp$expected, fn$expected) * 1.1),
                           main = "Cells at each count", xlab = paste(name_of(gene()), "count"), ylab = "Cells")
    if (is.null(fn)) return(invisible(NULL))
    graphics::lines(h, fp$expected, type = "b", pch = 16, col = PL_SERIES[1], lwd = 2)
    graphics::lines(h, fn$expected, type = "b", pch = 17, col = PL_SERIES[2], lwd = 2)
    # Use the same description in the plot legend and the numerical explanation.
    label <- if (identical(ctx$run()$settings$artifact$layer, "corrected")) "Corrected estimates" else "Observed"
    graphics::legend("topright", c(label, "Poisson at each depth", sprintf("NB θ = %s", pl_sig(f$theta, 3))),
                     fill = c("#cde2fb", NA, NA), border = c("white", NA, NA), col = c(NA, PL_SERIES[1:2]), lwd = c(NA, 2, 2), pch = c(NA, 16, 17), bty = "n")
  }, res = 96)
  output$md_freq <- pl_region_output(input,"md_freq",ctx,count_plot,function() {
    x <- observations()
    pl_count_locations(x$ids,x$y,frequencies()$fp,paste(name_of(gene()),"count bars"),gene())
  })
  residual_plot <- renderPlot({
    x <- model(); m <- x$m
    # A pending render can run before Shiny removes the previous gene's plot.
    req(m$defined)
    graphics::par(mar = c(4, 4, 2, 1), mgp = c(2.2, .6, 0), las = 1, cex = .85)
    graphics::plot(x$n, m$resid_nb, log = "x", pch = 16, cex = .6, col = "#2a78d680", xlab = "Cell RNA total (log axis)",
                   ylab = "Pearson residual", main = "Above or below expected")
    graphics::abline(h = c(-m$clip, 0, m$clip), lty = c(3, 1, 3), col = c(PL_SERIES[8], "#8a99a6", PL_SERIES[8]))
    i <- match(ctx$barcode(), x$ids)
    if (!is.na(i)) graphics::points(x$n[i], m$resid_nb[i], pch = 21, bg = PL_SERIES[2], col = "white", cex = 1.8)
  }, res = 96)
  output$md_resid <- pl_region_output(input,"md_resid",ctx,residual_plot,function() {
    x <- model()
    if (isTRUE(x$m$defined)) pl_region_points(x$ids,x$n,x$m$resid_nb,paste(name_of(gene()),"residual by depth"),gene())
  })
  output$md_calc <- renderUI({
    x <- model(); m <- x$m; b <- ctx$barcode(); i <- match(b, x$ids)
    if (!m$defined) return(tagList(
      p("Common share p = 0 / ", fmt(sum(x$n)), " = 0. At any cell depth n, the expected count μ = n × 0 = 0."),
      p("At μ = 0 both models give P(0) = 1 for every cell. Dispersion θ cannot be estimated from these counts."),
      p("Variance = 0. The Pearson residual is (0 − 0) / √0 = 0 / 0, which is undefined.")))
    tagList(
      p(prov(if (identical(ctx$run()$settings$artifact$layer, "corrected")) "estimated" else "observed"), " counts and totals · ", prov("chosen"), " θ and clip · ", prov("estimated"), " fitted θ · ", prov("calculated"), " the rest."),
      p("Common share p = Σ counts / Σ totals = ", pl_full(sum(x$y)), " / ", pl_full(sum(x$n)), " = ", pl_full(m$share), "."),
      if (!is.na(i)) tagList(
        p("Expected μ = n × p = ", pl_full(x$n[i]), " × ", pl_full(m$share), " = ", pl_full(m$mu[i]), " UMIs."),
        p("Poisson chance of zero = exp(−", pl_sig(m$mu[i]), ") = ", pl_full(m$p0_pois[i]), ". NB = (θ / (θ + μ))^θ = ", pl_full(m$p0_nb[i]), "."),
        p("NB variance = μ + μ²/θ = ", pl_sig(m$mu[i]), " + ", pl_sig(m$mu[i]), "² / ", pl_sig(m$theta), " = ", pl_full(m$var[i]), "."),
        p("Residual = (y − μ) / √variance = (", pl_full(x$y[i]), " − ", pl_sig(m$mu[i]), ") / √", pl_sig(m$var[i]), " = ", pl_full(m$resid_nb[i]),
          ". Clipped to ±", pl_sig(m$clip), " → ", pl_full(m$resid[i]), ".")),
      p("Expected cells at count x = Σ over cells of P(Yᵢ = x | μᵢ). The last bar collects the whole upper tail, so expected bars add up to ", fmt(length(x$y)), " cells."),
      p("θ fit: ", x$fit$note, if (is.finite(x$fit$theta)) sprintf(" θ̂ = %s. Log-likelihood %s versus Poisson %s.", pl_full(x$fit$theta), pl_sig(x$fit$loglik, 8), pl_sig(x$fit$poisson, 8))),
      p(class = "pl-note", "This signed residual measures how far one count sits from its depth-based expectation. ",
        "The PCA reconstruction distance on the PCA tab is a different number: the length of what the kept components missed across all fitted genes for one cell."),
      p(class = "small-muted", "Never log a residual or treat it as a count. Lause, Berens & Kobak 2021, doi:10.1186/s13059-021-02451-7."))
  })

  # ---- Representation comparison ----
  # Keys describe the applied analysis. The drop-down and graph controls are only drafts.
  reference <- reactive({
    a <- ctx$active()                                    # The controller checks source, counts, QC and model settings.
    g <- ctx$graph$graph()                               # Read the graph that actually finished, never the input boxes.
    if (is.null(a$fit) || is.null(g) || !identical(g$fit_key, a$key)) return(NULL)
    # Preserve the analysis epoch, fitted order and exact directed reference in the comparison identity.
    pl_hash(ctx$analysis_token(), a$key, a$fit$genes, ctx$graph$graph_key(), g$idx, g$search)
  })
  pending <- reactiveVal(NULL)                           # Track the latest request independently of the displayed result.
  shown <- reactiveVal(NULL)                             # Keep a valid preview available during a retry or failed trial.
  pl_lesson_server(input, output, session, ctx, shown, reference) # Reuse the current preview and its validity check.
  book <- pl_preview_history(output,session,ctx)
  serial <- 0L                                           # Scope attempt numbers to this Shiny session.

  # Retire results as soon as their reference changes, even across A → B → A edits.
  observe({
    ref <- reference()
    for (slot in list(pending, shown)) {                  # Each slot owns at most one entry in the session registry.
      record <- isolate(slot())
      if (!is.null(record) && !identical(record$ref, ref)) {
        book$finish(record$key,"Cancelled",note="Baseline changed.")
        slot(NULL)                                       # Revoke display before attempting process cancellation.
        reg$discard(record$key)                           # Evict this attempt alone, including any late worker handle.
      }
    }
  }, priority = 20)

  # Eligibility is checked in both the browser and the server. A preview alone cannot change a run.
  archived <- reactive(identical(input$pill, "Normalize") && identical(input$adv_mode, "example"))
  eligible <- reactive({
    if (archived()) return(FALSE)
    record <- shown()
    # A failed retry has finished. Allow its predecessor only if the method and reference still match.
    finished <- is.null(pending()) || !is.null(reg$failure(pending()$key))
    !is.null(record) && finished && identical(record$ref, reference()) &&
      identical(record$draft, input$rp_change) && record$method %in% pl_preview_methods &&
      !is.null(reg$get(record$key)$fit)
  })
  output$rp_ready <- function(...) eligible()
  output$rp_previous <- function(...) ctx$normalization$available()
  output$rp_running <- function(...) reg$running(pending()$key)
  for (id in c("rp_ready", "rp_previous", "rp_running"))
    outputOptions(output, id, suspendWhenHidden = FALSE)  # Conditional controls need status even when hidden.

  output$rp_active <- renderUI({
    a <- ctx$active()
    if (is.null(a$fit)) return(span(class = "pl-tag", "No current PCA fit."))
    notes <- unique(c(a$normalization$info$warnings, a$normalization$info$messages))
    tagList(strong("Currently using · ", pl_input_label(a$expr)),
      if (identical(a$normalization$method,"wagner")) " · Wagner-inspired preset",
      if (a$expr$method %in% pl_depth_methods) paste("· target", pl_sig(a$expr$target)),
      " · ", pl_or(a$normalization$name, a$id),
      if (length(notes)) tags$details(tags$summary("Review fitting warnings and package messages"), p(paste(notes, collapse = " · "))),
      if (!is.null(a$normalization)) p(class = "small-muted",
        "PCA and neighbors now use this fit. Check Clusters and UMAP for recalculated results. Return to previous run restores the previous fit and its saved graph."))
  })
  # Retire a pending trial when the user chooses another method. Completed comparisons remain labelled.
  cancel <- function() {
    request <- pending()
    book$finish(request$key,"Cancelled",note="Cancelled or another method selected.")
    pending(NULL)                                       # A late worker can no longer publish this request.
    reg$discard(request$key)
  }
  observeEvent(input$rp_cancel, cancel())
  observeEvent(input$rp_change, {
    if (!identical(pending()$draft, input$rp_change)) cancel()
  }, priority = 10)
  observeEvent(input$rp_apply, {
    if (!eligible()) return(showNotification("Preview this method on the current graph first.", type = "warning"))
    key <- shown()$key
    trial <- reg$get(key)                               # Use the exact displayed result, never a new calculation.
    tryCatch({
      ctx$normalization$use(trial, pl_or(input$rp_name, ""))
      book$finish(key,"Adopted",name=trimws(pl_or(input$rp_name,"")))
      updateTextInput(session, "rp_name", value = "")   # A new run needs a deliberate name.
    }, error = function(e) showNotification(conditionMessage(e), type = "error"))
  })
  # Normalize and Compare use the same cancellation and restoration sequence.
  previous_run <- function() {
    cancel()                                            # Do not let a preview follow the user back into the prior run.
    tryCatch(ctx$normalization$previous(),
             error = function(e) showNotification(conditionMessage(e), type = "error"))
  }
  observeEvent(input$rp_return, previous_run())

  # Both entry points use one immutable reference, worker, history and adoption gate.
  preview <- function(draft) {
    ref <- reference()
    a <- ctx$active()
    g <- ctx$graph$graph()
    spec <- pl_preview_spec(req(draft))
    ch <- spec$method
    serial <<- serial + 1L
    key <- pl_hash("comparison-v3", ref, draft, serial)
    val <- switch(ch, n_genes = max(1L, floor(length(a$fit$genes) / 2)), npcs = 15L,
                  target_fixed = pl_or(spec$fixed, a$run$settings$target_fixed),
                  freeman_tukey = spec$fixed, NULL)
    book$start(key,ch,a,g,val,draft,ref)
    if (is.null(ref)) return(book$finish(key,"Blocked",note="Build a neighbor graph from the current analysis."))
    if (!ch %in% pl_preview_methods && ch != "npcs" && !a$expr$method %in% pl_log_methods) {
      note <- "This comparison uses log expression. Switch to a log method first."
      book$finish(key,"Blocked",note=note)
      return(showNotification(note,type="warning"))
    }
    f <- a$run$features
    panel <- c("MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "CD3E", "IL7R", "CD8A", "NKG7", "GNLY", "PPBP", "FCER1A")
    unique_symbols <- !duplicated(f$name) & !duplicated(f$name, fromLast = TRUE)
    markers <- f$feature_id[unique_symbols & f$name %in% panel] # Never pick an arbitrary ID for an ambiguous symbol.
    # Pass actual scores, genes and the committed graph. Every cell total still uses the full count layer.
    args <- list(counts = a$expr$counts, baseline_scores = a$fit$scores, change = ch, value = val,
                 baseline_graph = g, baseline_genes = a$fit$genes, n_genes = a$settings$n,
                 target = a$expr$target, fixed_target = spec$fixed, scale = a$settings$scale, seed = a$fit$seed,
                 markers = markers, features = f, keep_fit = ch %in% pl_preview_methods,
                 include_genes = a$settings$include_genes)
    cancel()                                            # Record an earlier pending request before replacing it.
    pending(list(key = key, ref = ref, method = ch, draft = draft, coverage = length(markers), panel_size = length(panel)))
    # Isolate optional compiled packages and large numerical jobs from the main Shiny process.
    mode <- if (ncol(a$expr$counts) > 300L || ch %in% c("scran", "sct", "modelgenevar")) pl_backend_mode() else "inline"
    reg$run("pl_representation", args, key, ch, mode)
    invisible(key)
  }
  observeEvent(input$rp_run, {
    req(!archived())
    preview(input$rp_change)
  })

  # Only the latest successful attempt with a live reference may replace the visible result.
  observe({
    request <- pending()
    if (is.null(request) || !identical(request$ref, reference())) return()
    result <- reg$get(request$key)
    if (is.null(result)) {
      failure <- reg$failure(request$key)
      if (!is.null(failure)) book$finish(request$key,"Failed",note=failure$reason)
      return()
    }
    book$finish(request$key,"Complete",result)
    previous <- isolate(shown())
    shown(request)                                        # Publish the result and its identity together.
    pending(NULL)
    reg$discard(previous$key)                             # Bound session storage to the latest preview.
  })

  output$rp_status <- renderUI({
    if (is.null(ctx$active()$fit)) return(span(class = "pl-block", "Click Run through PCA above. Then open Neighbors and click Build neighbor graph."))
    if (is.null(reference())) return(span(class = "pl-block", "Open Neighbors and click Build neighbor graph before comparing."))
    job <- pending()
    if (is.null(job) || !identical(job$ref, reference())) {
      if (!is.null(shown()) && !identical(shown()$draft, input$rp_change))
        return(span(class = "pl-tag", "Selection changed. Preview again before using it."))
      if (!is.null(shown()) && !eligible()) return(span(class = "pl-tag", "Diagnostic comparison only. Choose a normalization method to adopt a run."))
      if (eligible()) return(span(class = "pl-tag", "Preview ready. Your current run stays active until you name a preview and click Use for analysis."))
      return(NULL)
    }
    prior <- if (!is.null(shown())) " The last successful preview is still shown below."
    if (reg$running(job$key)) return(span(class = "pl-tag", "Running in a separate R process…", prior))
    failure <- reg$failure(job$key)                        # Display only the failure from this exact attempt.
    if (!is.null(failure)) span(class = "pl-block", "Stopped · ", failure$reason, prior,
      if (eligible()) " Use for analysis will apply that earlier successful preview.")
  })
  output$rp_genes <- downloadHandler("preset-genes.csv", function(file) {
    rec <- req(shown())
    req(identical(rec$ref, reference()), identical(rec$method, "wagner"))
    r <- req(reg$get(rec$key))
    ids <- rownames(r$values)
    write.csv(data.frame(gene = ids, original = ids %in% r$baseline_genes,
      preset = ids %in% r$genes, constant = ids %in% r$fit$dropped), file, row.names = FALSE)
  })
  output$rp_body <- renderUI({
    record <- shown()
    # Guard the render as well as the observer so a reactive flush cannot expose an obsolete result.
    if (is.null(record) || !identical(record$ref, reference())) return(NULL)
    r <- req(reg$get(record$key))
    b <- ctx$barcode()
    i <- match(b, r$ids)                                 # A selected barcode may be outside the retained set.
    lost <- if (!is.na(i)) r$ids[setdiff(r$base_idx[i, ], r$new_idx[i, ])]
    gained <- if (!is.na(i)) r$ids[setdiff(r$new_idx[i, ], r$base_idx[i, ])]
    nm <- function(ids) vapply(ids, name_of, "")
    # Explain what the completed trial changed even when the user edits the draft drop-down.
    label <- switch(r$mode, normalization = "Normalization", features = "Feature selection",
                    components = "Graph PC count", scaling = "PCA scaling", recipe = "Combined recipe")
    pool <- r$info$scran                                  # Optional pooling details belong to the frozen trial.
    ties <- length(ctx$graph$graph()$boundary_ties)   # Equal distances at rank k can change membership with row order.
    tagList(
      if (identical(r$change, "wagner")) div(class = "pl-note",
        p("Wagner-inspired preprocessing. We change several choices together. We do not smooth counts, run t-SNE or run DBSCAN."),
        p("Active → trial · target ", pl_sig(ctx$active()$expr$target), " → ", pl_sig(r$target),
          " · genes ", length(r$baseline_genes), " → ", length(r$genes), " of ", nrow(r$values),
          " · divide by SD ", ctx$active()$settings$scale, " → FALSE · ", ctx$graph$graph()$metric, " → Euclidean"),
        p("Both use ", r$npcs, " PCs for neighbors, k = ", r$k, " and PCA seed ", r$seed,
          ". Constant rows excluded · ", length(r$fit$dropped), "."),
        downloadButton(ns("rp_genes"), "Inspect included and excluded gene IDs")),
      p(strong(label, " · "), r$layer, if (!is.null(r$info$detail)) paste0(" · ", r$info$detail)),
      p("Reference ", pl_or(ctx$active()$normalization$name, ctx$active()$id), " · ", pl_input_label(ctx$active()$expr),
        if (ctx$active()$expr$method %in% pl_depth_methods) paste("· target", pl_sig(ctx$active()$expr$target)),
        " · ", r$fitted_pcs, " fitted PCs · ", r$base_npcs, " used for neighbors."),
      p("Trial · ", length(r$genes), " genes · ", if (r$scale) "centered and scaled" else "centered only",
        " · ", r$npcs, " PCs, k = ", r$k, " · ", r$metric, " distance."),
      if (r$k == length(r$ids) - 1L)
        p(class = "pl-block", "Every other cell is a neighbor. All methods must keep 100% of these links."),
      if (ties || length(r$trial_graph$boundary_ties))
        p(class = "pl-note", "Ties at the last neighbor · ", ties, " reference cells and ",
          length(r$trial_graph$boundary_ties), " trial cells. Input order breaks ties."),
      tags$details(tags$summary("Reproduce this comparison"),
        # Read the saved method and graph parameters rather than any subsequent edits.
        p("Reference graph · ", r$trial_graph$search, " · requested k = ", r$trial_graph$requested,
          " · effective k = ", r$k, ". PCA seed ", r$seed, "."),
        p("PCA · ", if (is.null(r$info$pca)) "reused the fitted scores" else
          paste(r$info$pca$solver, "·", r$info$pca$fitted, "trial PCs fitted")),
        p(paste(names(r$versions), r$versions, collapse = " · "))),
      # Surface convergence concerns before a researcher decides whether to adopt the fit.
      if (length(r$info$warnings)) tags$details(tags$summary("Review package warnings before adoption"),
        p(paste(r$info$warnings, collapse = " · "))),
      if (length(r$info$messages)) tags$details(tags$summary("Package messages"),
        p(paste(r$info$messages, collapse = " · "))),
      div(class = "pl-split",
        div(tags$dl(class = "pl-meta",
          tags$dt("Neighbor links kept"), tags$dd(strong(sprintf("%s / %s = %s", fmt(sum(r$shared)), fmt(r$links), pl_pct(sum(r$shared), r$links)))),
          tags$dt("Cells keeping none"), tags$dd(fmt(sum(r$shared == 0))),
          tags$dt("Genes in both lists"), tags$dd(fmt(length(r$both)), " · only new ", fmt(length(r$only_new)), " · only active ", fmt(length(r$only_base))),
          tags$dt("Illustrative human PBMC markers"), tags$dd(sprintf("%d of %d symbols matched uniquely · %d selected here, %d in the active fit",
            record$coverage, record$panel_size, length(r$markers_in), length(r$markers_base))),
          tags$dt("MT and ribosomal symbols"), tags$dd(sprintf("MT %d (active %d) · ribosomal %d (active %d)", r$mt[["new"]], r$mt[["base"]], r$ribo[["new"]], r$ribo[["base"]])))),
        # Bind each neighbor button to the trial AND the cell that generated this list.
        div(`data-pl-trial` = record$key, `data-pl-cell` = b, if (!is.na(i)) tagList(p(strong(b), " keeps ", r$shared[[b]], " of ", r$k, " neighbors."),
          div(strong("Lost"), br(), pl_id_list(lost, ns("rp_pick"))), div(strong("Gained"), br(), pl_id_list(gained, ns("rp_pick")))))),
      tags$details(tags$summary("Genes only in one list"),
        p(strong("Only in the new list: "), paste(utils::head(nm(r$only_new), 60), collapse = ", "), if (length(r$only_new) > 60) " …"),
        p(strong("Only in the active list: "), paste(utils::head(nm(r$only_base), 60), collapse = ", "), if (length(r$only_base) > 60) " …")),
      if (!is.null(pool)) tagList(
        # Separate the fixed-target comparison from the matched arithmetic-mean control.
        p("The comparison above can change both the log target and the size factors. ",
          strong("Matched factor comparison"), " · library target ", pl_sig(pool$matched$target),
          " (mean depth) versus scran · ", fmt(pool$matched$total), " / ", fmt(pool$matched$links),
          " links kept. Both sets of factors have mean one."),
        tags$details(tags$summary("scran pooling details"),
          p(sprintf("quickCluster min.size %d · %d preclusters · size factors from %s to %s (median %s).",
            pool$min_size, length(unique(pool$clusters)), pl_sig(min(pool$factors), 4), pl_sig(max(pool$factors), 4),
            pl_sig(stats::median(pool$factors), 4))),
          p("Median of per-cell library / scran factor ratios by precluster · ",
            paste(sprintf("%s %s", names(pool$median_ratio), pl_sig(pool$median_ratio, 3)), collapse = " · ")))),
      tags$details(tags$summary("What does this comparison suggest about my data?"),
        p(strong("Observation. "), sum(r$shared == r$k), " of ", length(r$ids),
          " cells kept every neighbor. ", sum(r$shared == 0), " kept none."),
        p(strong("Possible explanation. "),
          switch(r$change,
            scran = "If one gene fills much of a cell’s total, pooling information from other cells may change how much weight the other genes receive.",
            pearson = "The same extra count can be more surprising when the expected count is small. That can bring different cells together.",
            sct = "Allowing the expected scatter to vary by gene can change which cells look alike.",
            wagner = "Including more genes and changing their weights can both move cells.",
            freeman_tukey = "Square roots and logs shrink large values differently. Look at cells with a dominant gene.",
            if (r$mode == "normalization") "Changing the scale before adding one and taking logs affects small counts especially."
            else "This changes which expression patterns count when measuring similarity.")),
        p(strong("Another explanation. "), "A tiny distance difference near the last neighbor can swap two cells. A different gene list can also move cells."),
        p(strong("Supporting evidence. "), if (!is.na(i)) paste0(b, " kept ", r$shared[[b]], " of ", r$k, " neighbors. "),
          length(r$both), " genes entered both fits."),
        p(strong("What challenges this? "), if (all(r$shared == r$k)) "No cell changed neighbors at this setting."
          else paste(sum(r$shared == r$k), "cells kept all their neighbors. Check whether the losses concentrate in one group or are scattered.")),
        p(strong("Try next. "), "Pick a lost neighbor above and inspect its marker counts. In Compare & export, freeze the original analysis and change just one setting."),
        p(strong("Still uncertain. "), "A similar neighborhood cannot establish that two cells have the same identity.")),
      pl_check_box("Published comparisons used other datasets. These results describe the current capture.",
        sprintf("This trial kept %s of directed neighbor links.", pl_pct(sum(r$shared), r$links)),
        "Choose a retained cell to inspect its lost and gained neighbors.",
        "Overlap measures stability. A high average can hide a rare group losing every neighbor.",
        "Check relevant markers in the affected cells and compare within samples before interpreting a change."))
  })
  # Only let a currently displayed neighbor link select a retained cell.
  observeEvent(input$rp_pick, {
    record <- req(shown())
    ev <- input$rp_pick                                   # Events can arrive after a cell or trial change.
    req(identical(record$ref, reference()), identical(ev$trial, record$key), identical(ev$cell, ctx$barcode()))
    r <- req(reg$get(record$key))
    i <- match(ev$cell, r$ids)                            # Validate the changed neighbors for that specific row.
    req(!is.na(i))
    before <- r$base_idx[i, ]
    after <- r$new_idx[i, ]
    changed <- c(setdiff(before, after), setdiff(after, before))
    req(length(ev$id) == 1L, ev$id %in% r$ids[changed])
    ctx$pick(barcode = ev$id)
  })
  list(previous = previous_run, reference = reference, preview = preview, pending = pending,
       shown = shown, history = book, eligible = eligible, cancel = cancel, clear = function() {
         cancel()
         old <- shown()
         shown(NULL)
         reg$discard(old$key)
       })
}
