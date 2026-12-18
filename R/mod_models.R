# Build one set of controls for both views. Using a single set of input IDs keeps
# the selected method, preview, status and name identical when navigating tabs.
pl_analysis_tabs <- function(ns, ...) {
  tabs <- shiny::tabsetPanel(id = ns("pill"), type = "pills", ...)
  # Insert a sibling of the content panes, so changing tabs never duplicates or resets these inputs.
  panel <- shiny::conditionalPanel(sprintf("['Normalize','Counts & models'].includes(input['%s'])", ns("pill")),
                                   pl_normalization_ui(ns))
  htmltools::tagQuery(tabs)$children(".tab-content")$before(panel)$allTags()
}

pl_normalization_ui <- function(ns) {
    shiny::div(class = "pl-card",
      shiny::h3(class = "pl-question", "Which cells stay together when normalization changes?"),
      shiny::uiOutput(ns("rp_active"), role = "status"),
      shiny::p("Compare with the graph you built in Neighbors. Normalization changes the values, feature selection changes the genes, and scaling changes each gene’s weight in PCA. A preview leaves the current analysis intact."),
      shiny::div(class = "pl-line pl-settings",
        shiny::selectInput(ns("rp_change"), "Method or comparison", list(
          "Normalization · same genes and scaling" = c(
          "Median target (same log method)" = "target_median",
          "Fixed log target from the sidebar" = "target_fixed",
          "scran pooled size factors" = "scran",
          "Analytic Pearson residuals (θ = 100)" = "pearson"),
          "Feature selection · same log values" = c(
          "Genes chosen by Pearson residual variance" = "pearson_genes",
          "HVGs by scran::modelGeneVar" = "modelgenevar",
          "Half as many deviance genes, plus ties" = "n_genes"),
          "PCA or graph" = c(
          "15 PCs instead of the active count" = "npcs",
          "Centre only, no SD scaling" = "center_only"),
          "Combined recipe · values and genes" = c(
          "SCTransform v2 and residual variance genes" = "sct")), width = "340px"),
        shiny::actionButton(ns("rp_run"), "Preview", class = "btn-primary"),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_running")),
          shiny::actionButton(ns("rp_cancel"), "Cancel preview"))),
      shiny::uiOutput(ns("rp_status"), container = shiny::tags$div, role = "status"),
      # Only method previews may become an active run. The server rechecks eligibility on every click.
      shiny::div(class = "pl-line pl-settings",
        shiny::textInput(ns("rp_name"), "Analysis name", placeholder = "e.g. Pearson, 10 PCs", width = "245px"),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_ready")),
          shiny::actionButton(ns("rp_apply"), "Use for analysis", class = "btn-primary")),
        shiny::conditionalPanel(sprintf("output['%s']", ns("rp_previous")),
          shiny::actionButton(ns("rp_return"), "Return to previous run"))),
      pl_lesson_ui(ns),                               # Read the selected method without changing the fitted analysis.
      shiny::uiOutput(ns("rp_body")))
}

# Counts & models: start from one real gene, then compare representations on the
# same retained cells. Only an explicit, named adoption can replace the active fit.

pl_models_ui <- function(ns) {
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Why does this gene have so many zeros, and does it vary more than depth explains?"),
      shiny::p("These dispersion and clipping controls diagnose one gene only. Layer counts are compared with what one common share would give each cell at its own depth."),
      shiny::div(class = "pl-line pl-settings",
        shiny::numericInput(ns("md_theta"), "NB dispersion θ (your choice)", 100, min = 0.01, step = 10, width = "170px"),
        shiny::checkboxInput(ns("md_fit_theta"), "Use this gene's fitted θ instead", FALSE),
        shiny::numericInput(ns("md_clip"), "Clip residuals at ±", NA, min = 0.1, step = 1, width = "140px"),
        shiny::span(class = "small-muted", "Empty clip = √(cells), the Lause et al. default."))),
    shiny::uiOutput(ns("md_body")))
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
  model <- reactive({
    a <- ctx$active(); g <- gene()
    y <- as.numeric(a$expr$counts[g, ]); n <- as.numeric(a$expr$totals)
    # An unavailable fit (no counts) differs from a fitted Poisson limit (infinite θ).
    fit <- pl_fit_theta(y, n)
    th <- if (isTRUE(input$md_fit_theta)) fit$theta else pl_or(input$md_theta, 100)
    # Typed values can bypass the minimum in the browser. Check once for both plots.
    if (!is.na(fit$theta) && !isTRUE(input$md_fit_theta))
      validate(need(is.numeric(th) && length(th) == 1L && is.finite(th) && th > 0,
                    "Enter a positive dispersion (θ) or use the fitted value."))
    clip <- pl_or(input$md_clip, NA_real_)
    if (is.na(clip)) clip <- sqrt(length(y))
    validate(need(is.finite(clip) && clip > 0, "Enter a positive clipping limit or leave it blank."))
    list(y = y, n = n, ids = colnames(a$expr$counts), m = pl_gene_model(y, n, th, clip), fit = fit)
  })
  output$md_body <- renderUI({
    req(ctx$active())
    x <- model(); m <- x$m; b <- ctx$barcode(); i <- match(b, x$ids)
    # Both the gene count and cell total inherit the same layer provenance.
    origin <- if (identical(ctx$run()$settings$artifact$layer, "corrected")) "estimated" else "observed"
    # With zero variance only the counts have a plot. Keep the selected barcode and layer visible.
    if (!m$defined) return(div(class = "pl-card",
      p(strong(name_of(gene())), " · 0 of ", fmt(length(x$y)), " retained cells have a positive count ",
        if (origin == "estimated") "after correction." else "in the observed data."),
      div(class = "pl-split", plotOutput(ns("md_freq"), height = 260),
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
        p(strong(name_of(gene())), " · ", fmt(sum(x$y > 0)), " of ", fmt(length(x$y)), " cells have a count. Common share p = ",
          pl_value(m$share, "Gene counts / all RNA counts in retained cells (unitless)", ns("md_math"), digits = 6), ". ",
          "Fitted θ for this gene = ", if (is.finite(x$fit$theta)) pl_value(x$fit$theta, "Maximum-likelihood NB dispersion with means fixed at n × p", ns("md_math"), "estimated", 4)
          else strong("no extra spread"), "."),
        div(class = "pl-split", plotOutput(ns("md_freq"), height = 260), plotOutput(ns("md_resid"), height = 260)),
        if (!is.na(i)) p(strong(b), " · count ", pl_value(x$y[i], "Input count", ns("md_math"), origin), " of ",
          pl_value(x$n[i], "All RNA counts in this cell", ns("md_math"), origin), " · expected ",
          pl_value(m$mu[i], "n × p, the count if this cell had the common share (UMIs)", ns("md_math")), " · P(0) Poisson ",
          pl_value(m$p0_pois[i], "exp(−μ), chance of a zero from sampling alone", ns("md_math")), " · NB ",
          pl_value(m$p0_nb[i], "(θ / (θ + μ))^θ", ns("md_math")), " · residual ",
          pl_value(m$resid[i], "Signed Pearson residual (y − μ) / √(μ + μ²/θ), clipped. Not a count.", ns("md_math"), "calculated", 5)),
        pl_math(ns("md_math"), "Show the math · expected count, zeros, dispersion and the residual", uiOutput(ns("md_calc"))),
        div(class = "pl-note", strong("Extra spread is not the same as two populations. "),
            "A negative binomial with small θ spreads counts widely around one mean. Two cell types give two means. Both inflate variance. ",
            "Colour the UMAP by this gene and check whether high counts sit in one group.")),
      pl_check_box("No matched benchmark. θ = 100 is the published default for analytic residuals (Lause et al. 2021), a literature value, not fitted here.",
        # Sum per-cell zero probabilities to get the expected number of zeros across these depths.
        sprintf("Common-share Poisson predicts %s zeros. NB at θ = %s predicts %s. Zeros in this layer = %s.", pl_sig(sum(m$p0_pois), 5),
                pl_sig(m$theta, 4), pl_sig(sum(m$p0_nb), 5), fmt(sum(x$y == 0))),
        sprintf("%s cells have |residual| at the clip of %s.", fmt(m$clipped), pl_sig(m$clip, 4)),
        "θ is fitted per gene from these cells alone and is uncertain for rare genes.",
        "A similar number of zeros is compatible with the Poisson model. Other mechanisms can give the same result."))
  })
  output$md_freq <- renderPlot({
    x <- model()
    fp <- pl_count_frequencies(x$y, x$n, Inf)
    # Draw only the count histogram when fitting dispersion would convey no information.
    fn <- if (x$m$defined) pl_count_frequencies(x$y, x$n, x$m$theta, max_x = max(fp$x))
    graphics::par(mar = c(4, 4, 2, 1), mgp = c(2.2, .6, 0), las = 1, cex = .85)
    h <- graphics::barplot(fp$observed, names.arg = fp$label, col = "#cde2fb", border = "white", ylim = c(0, max(fp$observed, fp$expected, fn$expected) * 1.1),
                           main = "Cells at each count", xlab = paste(name_of(gene()), "UMI count"), ylab = "Cells")
    if (!x$m$defined) return(invisible(NULL))
    graphics::lines(h, fp$expected, type = "b", pch = 16, col = PL_SERIES[1], lwd = 2)
    graphics::lines(h, fn$expected, type = "b", pch = 17, col = PL_SERIES[2], lwd = 2)
    # Use the same description in the plot legend and the numerical explanation.
    label <- if (identical(ctx$run()$settings$artifact$layer, "corrected")) "Corrected estimates" else "Observed"
    graphics::legend("topright", c(label, "Poisson at each depth", sprintf("NB θ = %s", pl_sig(x$m$theta, 3))),
                     fill = c("#cde2fb", NA, NA), border = c("white", NA, NA), col = c(NA, PL_SERIES[1:2]), lwd = c(NA, 2, 2), pch = c(NA, 16, 17), bty = "n")
  }, res = 96)
  output$md_resid <- renderPlot({
    x <- model(); m <- x$m
    # A pending render can run before Shiny removes the previous gene's plot.
    req(m$defined)
    graphics::par(mar = c(4, 4, 2, 1), mgp = c(2.2, .6, 0), las = 1, cex = .85)
    graphics::plot(x$n, m$resid_nb, log = "x", pch = 16, cex = .6, col = "#2a78d680", xlab = "Cell RNA total (log axis)",
                   ylab = "Pearson residual", main = "Signed residual by depth")
    graphics::abline(h = c(-m$clip, 0, m$clip), lty = c(3, 1, 3), col = c(PL_SERIES[8], "#8a99a6", PL_SERIES[8]))
    i <- match(ctx$barcode(), x$ids)
    if (!is.na(i)) graphics::points(x$n[i], m$resid_nb[i], pch = 21, bg = PL_SERIES[2], col = "white", cex = 1.8)
  }, res = 96)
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
  serial <- 0L                                           # Scope attempt numbers to this Shiny session.

  # Retire results as soon as their reference changes, even across A → B → A edits.
  observe({
    ref <- reference()
    for (slot in list(pending, shown)) {                  # Each slot owns at most one entry in the session registry.
      record <- isolate(slot())
      if (!is.null(record) && !identical(record$ref, ref)) {
        slot(NULL)                                       # Revoke display before attempting process cancellation.
        reg$discard(record$key)                           # Evict this attempt alone, including any late worker handle.
      }
    }
  }, priority = 20)

  # Eligibility is checked in both the browser and the server. A preview alone cannot change a run.
  eligible <- reactive({
    record <- shown()
    # A failed retry has finished. Allow its predecessor only if the method and reference still match.
    finished <- is.null(pending()) || !is.null(reg$failure(pending()$key))
    !is.null(record) && finished && identical(record$ref, reference()) &&
      identical(record$method, input$rp_change) && record$method %in% pl_normalization_methods &&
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
    tagList(strong("Active · ", pl_or(a$normalization$name, a$id)), " · ", pl_input_label(a$expr),
      if (a$expr$method %in% c("target_fixed", "target_median")) paste("· target", pl_sig(a$expr$target)),
      if (length(notes)) tags$details(tags$summary("Review fitting warnings and package messages"), p(paste(notes, collapse = " · "))),
      if (!is.null(a$normalization)) p(class = "small-muted",
        "Use a new preview to switch again. Return restores the previous run and its saved graph."))
  })
  # Retire a pending trial when the user chooses another method. Completed comparisons remain labelled.
  cancel <- function() {
    request <- pending()
    pending(NULL)                                       # A late worker can no longer publish this request.
    reg$discard(request$key)
  }
  observeEvent(input$rp_cancel, cancel())
  observeEvent(input$rp_change, {
    if (!identical(pending()$method, input$rp_change)) cancel()
  }, priority = 10)
  observeEvent(input$rp_apply, {
    if (!eligible()) return(showNotification("Preview this method on the current graph first.", type = "warning"))
    trial <- reg$get(shown()$key)                       # Use the exact displayed result, never a new calculation.
    tryCatch({
      ctx$normalization$use(trial, pl_or(input$rp_name, ""))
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

  observeEvent(input$rp_run, {
    ref <- reference()
    if (is.null(ref)) return()                            # The status panel explains which prerequisite is missing.
    a <- ctx$active()
    g <- ctx$graph$graph()
    ch <- req(input$rp_change)                            # Commit only the requested trial on this click.
    # The exploratory feature and scaling controls currently implement log-based comparisons.
    if (!ch %in% pl_normalization_methods && ch != "npcs" &&
        !a$expr$method %in% c("target_fixed", "target_median"))
      return(showNotification("This comparison uses log expression. Switch to a log method first.", type = "warning"))
    val <- switch(ch, n_genes = max(1L, floor(length(a$fit$genes) / 2)), npcs = 15L,
                  target_fixed = a$run$settings$target_fixed, NULL)
    f <- a$run$features
    panel <- c("MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "CD3E", "IL7R", "CD8A", "NKG7", "GNLY", "PPBP", "FCER1A")
    unique_symbols <- !duplicated(f$name) & !duplicated(f$name, fromLast = TRUE)
    markers <- f$feature_id[unique_symbols & f$name %in% panel] # Never pick an arbitrary ID for an ambiguous symbol.
    # Pass actual scores, genes and the committed graph. Every cell total still uses the full count layer.
    args <- list(counts = a$expr$counts, baseline_scores = a$fit$scores, change = ch, value = val,
                 baseline_graph = g, baseline_genes = a$fit$genes, n_genes = a$settings$n,
                 target = a$expr$target, scale = a$settings$scale, seed = a$fit$seed,
                 markers = markers, features = f, keep_fit = ch %in% pl_normalization_methods)
    reg$discard(pending()$key)                            # A newer attempt supersedes any unfinished trial.
    serial <<- serial + 1L                                # Never reuse a retired job's key on a repeat click.
    key <- pl_hash("comparison-v2", ref, ch, val, serial)
    pending(list(key = key, ref = ref, method = ch, coverage = length(markers), panel_size = length(panel)))
    # Isolate optional compiled packages and large numerical jobs from the main Shiny process.
    mode <- if (ncol(a$expr$counts) > 300L || ch %in% c("scran", "sct", "modelgenevar")) pl_backend_mode() else "inline"
    reg$run("pl_representation", args, key, ch, mode)
  })

  # Only the latest successful attempt with a live reference may replace the visible result.
  observe({
    request <- pending()
    if (is.null(request) || !identical(request$ref, reference())) return()
    if (is.null(reg$get(request$key))) return()           # Pending or failed jobs leave the previous result alone.
    previous <- isolate(shown())
    shown(request)                                        # Publish the result and its identity together.
    pending(NULL)
    reg$discard(previous$key)                             # Bound session storage to the latest preview.
  })

  output$rp_status <- renderUI({
    if (is.null(ctx$active()$fit)) return(span(class = "pl-block", "Run through PCA first, then build a neighbor graph."))
    if (is.null(reference())) return(span(class = "pl-block", "Build a graph in Neighbors before comparing."))
    job <- pending()
    if (is.null(job) || !identical(job$ref, reference())) {
      if (!is.null(shown()) && !identical(shown()$method, input$rp_change))
        return(span(class = "pl-tag", "Selection changed. Preview again before using it."))
      if (!is.null(shown()) && !eligible()) return(span(class = "pl-tag", "Diagnostic comparison only. Choose a normalization method to adopt a run."))
      if (eligible()) return(span(class = "pl-tag", "Preview ready. Name it to use these values and recompute maps and Leiden."))
      return(NULL)
    }
    prior <- if (!is.null(shown())) " The last successful preview is still shown below."
    if (reg$running(job$key)) return(span(class = "pl-tag", "Running in a separate R process…", prior))
    failure <- reg$failure(job$key)                        # Display only the failure from this exact attempt.
    if (!is.null(failure)) span(class = "pl-block", "Stopped · ", failure$reason, prior,
      if (eligible()) " Use for analysis will apply that earlier successful preview.")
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
      p(strong(label, " · "), r$layer, if (!is.null(r$info$detail)) paste0(" · ", r$info$detail)),
      p("Reference ", pl_or(ctx$active()$normalization$name, ctx$active()$id), " · ", pl_input_label(ctx$active()$expr),
        if (ctx$active()$expr$method %in% c("target_fixed", "target_median")) paste("· target", pl_sig(ctx$active()$expr$target)),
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
  list(previous = previous_run)
}
