# Artifacts: optional ambient RNA and doublet review on the QC-retained cells.
# Every package result and simulation is a preview. Adopting one creates a named
# child run; Explore then recomputes everything downstream from that child.

# Build the two optional reviews. Explore owns the shared return link above the tabs.
pl_artifacts_ui <- function(ns) {
  # Group the explanation and the tab controls into one Shiny component.
  shiny::tagList(
    # Keep the adoption instructions visible above either review.
    shiny::div(class = "pl-card pl-step-card",
      # Frame each preview as a question about robustness to an artifact.
      shiny::h3(class = "pl-question", "Could background RNA or two-cell droplets change my conclusion?"),
      # Viewing a result alone leaves the current analysis unchanged.
      shiny::p("These checks are optional and sit before final normalization. Nothing changes until you adopt a preview as a named child run. ",
      # Explore saves a checkpoint before switching to a child.
               "The parent run stays available."),
      # Explain the one-child limit where the user decides whether to run another method.
      shiny::p("Return to the parent before starting another artifact review.")),
    # Give the nested tab set a module-specific ID.
    shiny::tabsetPanel(id = ns("ar_view"), type = "tabs",
      # The server fills this panel with ambient RNA controls and results.
      shiny::tabPanel("Ambient RNA", shiny::uiOutput(ns("ar_ambient"))),
      # The second panel keeps doublet predictions separate from ambient correction.
      shiny::tabPanel("Doublets", shiny::uiOutput(ns("ar_doublets")))))
}

# Connect preview jobs and adoption buttons to the same Explore session.
pl_artifacts_server <- function(input, output, session, ctx) {
  # Use the module namespace so these inputs belong to the correct Explore instance.
  ns <- session$ns
  # Retrieve this session's running jobs and results by their input keys.
  reg <- ctx$registry
  # Read the active child from Explore so the banner and the analysis agree.
  child <- ctx$child
  # Route both adoption buttons through a single error-handling path.
  adopt <- function(value) {
    # R evaluates the proposed child inside this call. Show validation errors as warnings.
    tryCatch(ctx$adopt(value), error = function(e) showNotification(conditionMessage(e), type = "warning"))
  }
  # Expose the current parent as the input to every artifact review.
  base <- reactive({
    # A selection alone changes membership. It does not apply a correction.
    validate(need(is.null(child()) || (identical(child()$kind,"Selected cells") &&
      is.null(ctx$run()$settings$artifact)), "Return to the parent to run another artifact review."))
    # Wait for Explore to supply a run with usable input.
    r <- req(ctx$run())
    # This panel's ten-cell minimum is a software guard, not a statistical guarantee.
    validate(need(length(r$retained) >= 10, "Fewer than ten retained cells. Review QC first."))
    # Make the checked parent available to callers of base().
    r
  })
  sym <- reactive({ f <- base()$features; stats::setNames(f$feature_id, f$name) })
  bg <- reactive({
    d <- ctx$loaded()$background_dir
    if (is.null(d) || !dir.exists(d)) return(NULL)
    x <- read_counts_mex(d)
    if (!identical(rownames(x$counts), rownames(base()$raw))) return(structure(list(), mismatch = TRUE))
    x$counts
  })
  # Explain the active layer wherever the user navigates in Explore.
  output$ar_child <- renderUI({
    # Read the same child metadata that governs access to the artifact tools.
    c <- child()
    # Hide the return control while the parent itself is active.
    if (is.null(c)) return(NULL)
    if (identical(c$kind,"Selected cells")) {
      group <- ctx$run()$settings$population
      return(div(class="pl-note",strong("Subset · ",group$size," of ",group$available," retained cells. "),
        c$name,". ",if (identical(c$layer,"corrected")) "Analysis uses corrected estimates. " else "Analysis uses the original counts. ",
        "The original quality decisions stay fixed. Returning discards changes made here. ",
        actionLink(ns("ar_restore"),"Return to previous analysis")))
    }
    # Identify the run by the user's name, method and creation time.
    div(class = "pl-note", strong("Child run · "), c$name, " · ", c$kind, " · ", c$created, ". ",
      # Choose the explanation from the saved layer type, even if counts barely changed.
        if (identical(c$layer, "corrected"))
      # A correction changes the analysis input while QC keeps its original reference.
          "Analysis uses corrected estimates. Import and QC show the original counts. "
      # An exclusion omits columns and preserves the values in the remaining cells.
        else "Analysis uses the original counts with the selected cells excluded. ",
      # Tell the user which decisions stay fixed and what will be discarded.
        "Calling and QC are fixed for this child. Returning discards child edits. ",
      # Send the return request to this module's restore observer.
        actionLink(ns("ar_restore"), "Return to the parent counts"))
  })
  # Ask Explore to recover the checkpoint, including decisions and counts.
  observeEvent(input$ar_restore, ctx$return_parent())

  # ---- Ambient ----
  output$ar_ambient <- renderUI({
    r <- base(); b <- bg()
    has_bg <- !is.null(b) && length(dim(b))
    tagList(
      div(class = "pl-card",
        h4(class = "pl-sub", "Interactive tester · how much of a marker could be background?"),
        p(if (has_bg) tagList(strong("Matched background: "), sprintf("%s empty droplets with 1–99 RNA counts from the same capture.", fmt(ncol(b))))
          else if (isTRUE(attr(b, "mismatch"))) span(class = "pl-block", "The background file does not match this capture's genes. It is ignored.")
          else span(class = "pl-block", "No empty droplets for this capture. Only a called-cell proxy is available, and it is labeled as such.")),
        div(class = "pl-line pl-settings",
          selectInput(ns("am_source"), "Background profile", c(if (has_bg) c("Matched empty droplets" = "empty"), "Called cells only (proxy)" = "proxy"), width = "230px"),
          textInput(ns("am_markers"), "Markers this group should NOT express", "HBB, HBA1, HBA2", width = "260px"),
          selectInput(ns("am_group"), "Group", c("Highlighted cells" = "focus", "All retained cells" = "all"), selected = "all", width = "190px"),
          sliderInput(ns("am_rho"), "Contamination fraction to preview", 0, 0.3, 0.05, 0.005, width = "260px")),
        uiOutput(ns("am_est")),
        uiOutput(ns("am_plot_guide")),
        plotOutput(ns("am_plot"), height = 240),
        pl_math(ns("am_math"), "Show the math · where the estimate comes from and why it can stay ambiguous", uiOutput(ns("am_calc")))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Package runs on the same cells"),
        p("SoupX and DecontX each need clusters. They use the Leiden partition carried forward from the Clusters tab."),
        div(class = "pl-line",
          actionButton(ns("am_soupx"), "Run SoupX (matched background)", class = "btn-primary"),
          actionButton(ns("am_decontx"), "Run DecontX", class = "btn-default"),
          checkboxInput(ns("am_decontx_bg"), "Give DecontX the empty droplets", TRUE)),
        uiOutput(ns("am_pkg_status")),
        uiOutput(ns("am_pkg"))))
  })
  group_cells <- reactive({
    r <- base()
    if (!identical(input$am_group, "focus")) return(r$retained)
    # A QC edit may remove the entire highlighted group. Never estimate a fraction from 0 / 0.
    ids <- intersect(ctx$focus()$ids, r$retained)
    validate(need(length(ids) > 0, "No highlighted cells remain. Highlight cells again or choose All retained cells."))
    ids
  })
  soup <- reactive({
    r <- base()
    if (identical(input$am_source, "empty")) pl_soup_profile(bg()) else pl_soup_proxy(r$branch)
  })
  markers <- reactive({ g <- pl_parse_genes(input$am_markers); s <- sym(); unname(s[intersect(g, names(s))]) })
  est <- reactive({
    validate(need(length(markers()) > 0, "Type at least one measured marker."))
    # Validate the selection before sparse matrix indexing can wrap the Shiny message.
    cells <- group_cells()
    pl_rho_from_markers(base()$branch, cells, markers(), soup())
  })
  output$am_est <- renderUI({
    e <- est(); s <- soup()
    # A positive marker count divided by itself tells us nothing about contamination.
    same_cells <- s$droplets == 0 && setequal(group_cells(), colnames(base()$branch))
    circular <- same_cells && e$observed > 0 && e$total > 0 && e$soup_share > 0
    tagList(
      p(strong(fmt(length(group_cells()))), " cells · ", fmt(e$observed), " counts of ", paste(names(sym())[match(e$markers, sym())], collapse = ", "),
        " among ", fmt(e$total), " · background share of those markers ",
        pl_value(e$soup_share, "Fraction of background counts from these markers", ns("am_math"), digits = 4), " · implied contamination ",
        if (is.na(e$rho)) strong("undefined") else pl_value(e$rho, "Observed marker counts / (background share × group total), assuming the group expresses none", ns("am_math"), "estimated", 4),
        "."),
      if (!circular && nzchar(pl_or(e$note, ""))) p(class = "pl-block", e$note),
      if (circular) p(class = "pl-block",
        "The same cells supply the background and the comparison. ",
        sprintf("Their marker share (%s / %s) times %s gives back %s.", fmt(e$observed), fmt(e$total), fmt(e$total), fmt(e$observed)),
        sprintf(" So %s / %s = 1 because we reused the same counts. This cannot establish 100%% contamination.", fmt(e$observed), fmt(e$observed)))
      else if (s$droplets == 0) p(class = "pl-block small-muted", "The proxy uses RNA from all retained cells as a substitute for leaked RNA. It can include real cell signals. The estimate assumes your group makes none of the markers.")
      else p(class = "small-muted", "Empty droplets from this capture give a sample of RNA outside cells. The estimate assumes this group makes none of the markers."))
  })
  preview_counts <- reactive(pl_ambient_preview(base()$branch, soup(), as.numeric(input$am_rho)))
  # Keep the legend tied to the same measured genes and eight-row limit as the chart.
  examples <- c(LYZ = "myeloid cells", CD3E = "T cells", MS4A1 = "B cells", NKG7 = "cytotoxic T and NK cells", PPBP = "platelets")
  plot_genes <- reactive(utils::head(intersect(c(pl_parse_genes(input$am_markers), names(examples)), names(sym())), 8))
  output$am_plot_guide <- renderUI({
    extra <- setdiff(plot_genes(), pl_parse_genes(input$am_markers))
    tagList(
      p(class = "small-muted", "Each bar shows one gene’s total counts in this group. Compare light blue (observed) with dark blue (preview). The slider changes only the assumed fraction of background RNA."),
      if (length(extra)) p(class = "small-muted", "Only the markers you enter are used for the estimate. Check whether the preview also removes blood-cell signals such as ",
        paste(sprintf("%s (%s)", extra, examples[extra]), collapse = ", "), "."))
  })
  output$am_plot <- renderPlot({
    r <- base(); cells <- group_cells(); s <- sym()
    show <- plot_genes()
    # A missing marker has no row to plot. A measured, all-zero row is still valid.
    validate(need(length(show) > 0, "No matching markers. Enter a gene name as it appears in this dataset."))
    after <- preview_counts()
    bef <- vapply(show, function(g) sum(r$branch[s[[g]], cells]), numeric(1))
    aft <- vapply(show, function(g) sum(after[s[[g]], cells]), numeric(1))
    graphics::par(mar = c(4, 7, 2, 1), las = 1, cex = .85)
    m <- rbind(Before = bef, `After preview` = aft)
    graphics::barplot(m, beside = TRUE, horiz = TRUE, col = c("#cde2fb", PL_SERIES[1]), border = "white",
                      main = sprintf("Group counts before and after removing ρ = %s", input$am_rho), xlab = "UMIs in the group")
    graphics::legend("bottomright", c("Before", "After preview"), fill = c("#cde2fb", PL_SERIES[1]), bty = "n")
  }, res = 96)
  output$am_calc <- renderUI({
    e <- est(); s <- soup(); r <- base(); cells <- group_cells()
    after <- preview_counts()
    on <- setdiff(unname(sym()[intersect(c("LYZ", "CD3E", "MS4A1", "NKG7"), names(sym()))]), e$markers)
    to <- pl_tradeoff(sum(r$branch[on, cells]), sum(after[on, cells]), sum(r$branch[e$markers, cells]), sum(after[e$markers, cells]))
    tagList(
      p(prov("observed"), " counts · ", prov("assumed"), " the group expresses none of the markers · ", prov("estimated"), " ρ."),
      p("Background profile: ", s$source, if (s$droplets) sprintf(" (%s droplets, %s counts, totals in (%s, %s))", fmt(s$droplets), fmt(s$total), s$range[1], s$range[2]), "."),
      p("ρ = observed marker counts / (background marker share × group total) = ", fmt(e$observed), " / (", pl_full(e$soup_share), " × ", fmt(e$total), ") = ",
        if (is.na(e$rho)) "undefined" else pl_full(e$rho), "."),
      p("Where the information comes from: if a group truly expresses none of the markers, every marker count must have come from the background. ",
        "The group's own profile is then its observed profile minus ρ × total × background share for every gene."),
      p("Why it can stay ambiguous: the same counts fit a group that expresses the marker a little and has less contamination. ",
        "If the marker is abundant in this group's own cells, the estimate is too high. If it is absent from the background, it carries no information."),
      p("Preview at ρ = ", input$am_rho, ": off-target drop = 1 − after / before = ", if (is.na(to$off_drop)) "undefined (zero baseline)" else pl_pct(to$off_drop, 1),
        " · on-target retention (", paste(names(sym())[match(on, sym())], collapse = ", "), ") = ", if (is.na(to$on_retained)) "undefined" else pl_pct(to$on_retained, 1),
        ". A marker drop alone cannot prove success. Compare both."),
      p(class = "small-muted", "Simulation of the SoupX idea for teaching, not a SoupX result. Use the package runs below for SoupX's own estimate."))
  })
  clusters <- reactive({
    p <- ctx$graph$part()
    validate(need(!is.null(p), "Run Leiden on the Clusters tab first. SoupX and DecontX need clusters."))
    r <- base()
    validate(need(setequal(names(p$membership), r$retained), "The carried-forward partition covers different cells from the current QC run."))
    p$membership
  })
  # Only a preview made for this source, layer, partition and background can
  # be displayed or adopted. Changing the selection alone is harmless.
  # Describe the inputs that determine whether a stored result can still be used.
  preview_key <- function(method) {
    # Start from the validated parent, never the currently highlighted subset.
    r <- base()
    # Distinguish reloads, source contents, run settings, ordered cells and method.
    shared <- list(ctx$source_token(), ctx$loaded()$identity$hash, r$id, r$retained, method)
    # The doublet detector uses the count matrix and capture, independently of Leiden.
    if (method == "scDblFinder") return(pl_hash(shared, pl_pkg_version("scDblFinder")))
    # Ambient estimation needs a valid carried-forward partition.
    if (is.null(ctx$graph$part())) return(NULL)
    # SoupX requires background. DecontX uses it only when requested and available.
    with_bg <- method == "SoupX" || (isTRUE(input$am_decontx_bg) && length(dim(bg())) > 0)
    # Include the partition identity and only the background actually used.
    pl_hash(shared, ctx$graph$part_key(), if (with_bg) bg_hash(),
      # Look up the installed package version using its case-sensitive package name.
            pl_pkg_version(if (method == "DecontX") "decontX" else "SoupX"))
  }
  # Cache the background fingerprint until the background input changes.
  bg_hash <- reactive(pl_hash(bg()))
  # Remember the selected ambient method and its requested key.
  ambient <- reactiveVal(NULL)
  # Track the doublet request separately so one preview never substitutes for the other.
  doublet <- reactiveVal(NULL)
  # Forget both requests on a source change, adoption or return to the parent.
  observeEvent(ctx$analysis_token(), { ambient(NULL); doublet(NULL) }, ignoreInit = TRUE)
  # Supply an ambient lookup key only while the original inputs still match.
  amb_key <- reactive({
    # Read the most recent ambient request for this session.
    prev <- ambient()
    # Recompute its identity. A mismatch yields NULL and hides the obsolete result.
    if (!is.null(prev) && identical(prev$key, preview_key(prev$method))) prev$key
  })
  # Apply the same check before displaying or adopting a doublet prediction.
  db_key <- reactive({
    # Read the stored key for the last requested detector run.
    k <- doublet()
    # Return it only if the current source, settings, cell order and version agree.
    if (!is.null(k) && identical(k, preview_key("scDblFinder"))) k
  })
  # Start a SoupX preview in response to the explicit button press.
  observeEvent(input$am_soupx, {
    # Retrieve the separate background droplets associated with this source.
    b <- bg()
    # Stop if there is no background matrix. A pooled cell profile cannot replace it.
    if (is.null(b) || !length(dim(b))) return(showNotification("SoupX needs matched empty droplets from this capture. None were supplied.", type = "error"))
    # Check that the current Leiden groups cover the retained cells.
    cl <- tryCatch(clusters(), error = function(e) NULL)
    # Tell the user which analysis step is missing before any job starts.
    if (is.null(cl)) return(showNotification("Run Leiden on the Clusters tab first.", type = "warning"))
    # Bind the validated parent to a key for this particular SoupX request.
    r <- base(); key <- preview_key("SoupX")
    # Store both the method and the key for later validation.
    ambient(list(method = "SoupX", key = key))
    # Send counts, background and named groups to the session's package runner.
    reg$run("pl_run_soupx", list(counts = r$branch, background = b, clusters = cl), key, "SoupX", pl_backend_mode())
  })
  # Request DecontX with the background option selected by the user.
  observeEvent(input$am_decontx, {
    # Validate the carried-forward partition against the present cohort.
    cl <- tryCatch(clusters(), error = function(e) NULL)
    # Stop on a missing or incompatible partition.
    if (is.null(cl)) return(showNotification("Run Leiden on the Clusters tab first.", type = "warning"))
    # Use background only when checked and a matrix is available.
    r <- base(); usebg <- isTRUE(input$am_decontx_bg) && !is.null(bg()) && length(dim(bg()))
    # Compute the key using the same background rule as the actual call.
    key <- preview_key("DecontX")
    # Make this request the ambient result to display once it finishes.
    ambient(list(method = "DecontX", key = key))
    # Pass NULL for the cell-only model, keeping its assumptions distinct.
    reg$run("pl_run_decontx", list(counts = r$branch, background = if (usebg) bg(), clusters = cl), key, "DecontX", pl_backend_mode())
  })
  output$am_pkg_status <- renderUI({
    k <- amb_key(); if (is.null(k)) return(NULL)
    if (reg$running(k)) return(span(class = "pl-tag", "Running in a separate R process…"))
    f <- reg$failure(k); if (!is.null(f)) return(span(class = "pl-block", "Stopped · ", f$reason, " No other method was substituted."))
    NULL
  })
  output$am_pkg <- renderUI({
    res <- reg$get(amb_key()); req(res)
    r <- base(); s <- sym(); cells <- group_cells()
    g <- intersect(c(pl_parse_genes(input$am_markers), "LYZ", "S100A8", "CD3E", "MS4A1", "NKG7", "PPBP"), names(s))
    tab <- data.frame(Gene = g, Before = vapply(g, function(x) sum(r$branch[s[[x]], cells]), numeric(1)),
                      After = vapply(g, function(x) sum(res$corrected[s[[x]], cells]), numeric(1)))
    tab$Retained <- ifelse(tab$Before > 0, sprintf("%.1f%%", 100 * tab$After / tab$Before), "undefined")
    tagList(
      p(strong(res$method), " ", res$versions[[1]], " · ",
        if (res$method == "SoupX") sprintf("global contamination ρ = %s (autoEstCont)", pl_sig(res$rho, 4))
        else sprintf("per-cell contamination median %s, range %s to %s", pl_sig(stats::median(res$contamination), 3),
                     pl_sig(min(res$contamination), 3), pl_sig(max(res$contamination), 3)),
        " · package result, not a simulation."),
      p("Counts before → after in the ", fmt(length(cells)), " cells of the group:"), calc_table(tab),
      p("Total counts removed: ", fmt(sum(r$branch) - sum(res$corrected)), " of ", fmt(sum(r$branch)), " (", pl_pct(sum(r$branch) - sum(res$corrected), sum(r$branch)), ")."),
      # Keep vector settings such as the two soup limits together so the seed is correctly labelled.
      tags$details(tags$summary("Settings and call"), tags$pre(paste(names(res$settings),
        vapply(res$settings, paste, collapse = ", ", FUN.VALUE = character(1)), sep = " = ", collapse = "\n"))),
      div(class = "pl-line", textInput(ns("am_name"), NULL, placeholder = "Name this child run", width = "260px"),
          actionButton(ns("am_adopt"), "Adopt as a child run", class = "btn-sm")),
      pl_check_box("Janssen et al. 2023 compared SoupX and DecontX in kidney samples. That is a literature result for another tissue, not evidence about this sample.",
        sprintf("Parent versus %s: off-target and on-target changes are in the table above.", res$method),
        "Every cell is corrected. The table sums the highlighted group.",
        "The estimate depends on the clusters and the background profile.",
        "Compare SoupX and DecontX on the same markers. Adopt only if on-target genes stay and the biology question needs it."))
  })
  # Adopt the finished ambient preview only on an explicit click.
  observeEvent(input$am_adopt, {
    # Fetch by the revalidated key and stop quietly if there is no matching result.
    res <- reg$get(amb_key()); req(res)
    # Propose a named child using the corrected estimates for all retained cells.
    adopt(pl_child_run(base()$id, input$am_name, res$method, counts = res$corrected,
      # Carry package settings and versions into the child for later inspection.
      detail = list(settings = res$settings, versions = as.list(res$versions),
      # Record which partition and preview produced these estimates.
                    partition = ctx$graph$part_key(), preview = amb_key())))
  })

  # ---- Doublets ----
  output$ar_doublets <- renderUI({
    r <- base()
    # The browser creates these controls only when Doublets is opened. Give both a valid initial value.
    cells <- r$retained
    first <- isolate(pl_or(intersect(ctx$barcode(), cells), cells[1]))
    second <- setdiff(cells, first)[1]                      # Never add the same source cell to itself.
    # Send searchable choices after the dynamic controls mount, without embedding thousands of IDs.
    session$onFlushed(function() {
      pl_select(session, "db_a", cells, first)
      pl_select(session, "db_b", cells, second)
    }, once = TRUE)
    tagList(
      div(class = "pl-card",
        h4(class = "pl-sub", "Simulator · add two observed barcodes"),
        p("A doublet captures two cells' RNA in one droplet. Adding two count columns gives a simulated profile. A projection is available when its normalization matches the fitted PCA."),
        div(class = "pl-line pl-settings",
          selectizeInput(ns("db_a"), "First barcode", first, selected = first, width = "220px"),
          selectizeInput(ns("db_b"), "Second barcode", second, selected = second, width = "220px"),
          actionButton(ns("db_unlike"), "Pick two unlike cells", class = "btn-sm"),
          actionButton(ns("db_like"), "Pick two similar cells", class = "btn-sm")),
        uiOutput(ns("db_sim"))),
      div(class = "pl-card",
        h4(class = "pl-sub", "scDblFinder by capture"),
        div(class = "pl-line pl-settings",
          selectInput(ns("db_chem"), "Chemistry (for an expected rate only)", c("Unknown", "10x 3' v3", "10x 3' v3.1", "Other"),
                      selected = if (isTRUE(ctx$loaded()$pbmc1k)) "10x 3' v3" else "Unknown", width = "230px"),
          actionButton(ns("db_run"), "Run scDblFinder", class = "btn-primary")),
        uiOutput(ns("db_status")), uiOutput(ns("db_pkg"))))
  })
  pick_pair <- function(unlike) {
    a <- ctx$active(); p <- ctx$graph$part(); req(a$fit)
    if (is.null(p)) return(showNotification("Run Leiden first to choose cells from different groups.", type = "warning"))
    ids <- names(p$membership); first <- pl_or(intersect(input$db_a, ids), ids[1])
    pool <- if (unlike) ids[p$membership != p$membership[[first]]] else setdiff(ids[p$membership == p$membership[[first]]], first)
    if (!length(pool)) return(showNotification("No suitable partner found.", type = "warning"))
    pl_select(session, "db_b", base()$retained, pool[1])
  }
  observeEvent(input$db_unlike, pick_pair(TRUE))
  observeEvent(input$db_like, pick_pair(FALSE))
  output$db_sim <- renderUI({
    a <- ctx$active(); r <- base()
    validate(need(isTRUE(input$db_a %in% r$retained) && isTRUE(input$db_b %in% r$retained) && input$db_a != input$db_b, "Choose two different retained barcodes."))
    d <- pl_simulate_doublet(r$branch, input$db_a, input$db_b)
    # Only the library-size log transform has a validated rule for a new cell.
    method <- pl_or(a$normalization$method, pl_or(a$expr$method, "target_fixed"))
    can_project <- !is.null(a$fit) && method %in% c("target_fixed", "target_median")
    # Keep count addition available for every method without feeding logs into a residual PCA.
    proj <- if (can_project) pl_project_profile(d$counts, a$fit, a$expr$target)
    near <- NULL
    if (!is.null(proj)) {
      sc <- a$fit$scores; k <- min(10, ncol(sc))
      dd <- sqrt(rowSums((sc[, 1:k, drop = FALSE] - rep(proj[1:k], each = nrow(sc)))^2))
      near <- head(names(sort(dd)), 5L)                    # Report only cells present in this fit.
    }
    tagList(
      p(prov("calculated"), " Simulated profile = ", input$db_a, " + ", input$db_b, ". Total ", fmt(d$parent_totals[1]), " + ", fmt(d$parent_totals[2]), " = ",
        strong(fmt(d$total)), ". Detected genes ", fmt(d$parent_detected[1]), " and ", fmt(d$parent_detected[2]), " → ", strong(fmt(d$detected)),
        " (shared genes count once)."),
      # Explain why total counts and detection remain valid even without the projection.
      if (!is.null(a$fit) && !can_project) p(class = "pl-block", "Projection unavailable for ",
        pl_or(a$normalization$layer, method), ". This simulator can only normalize a new profile by its library size and log target. ",
        "Its scores would use the wrong PCA input. The sums and detected genes above still use counts."),
      if (!is.null(near)) p("Nearest real cells to the simulated profile in the first PCs: ", pl_id_list(near, ns("db_pick")),
        ". If they include one parent's neighbors, this pair would be hard to detect."),
      p(class = "small-muted", "Simulation only. Synthetic profiles never enter QC, PCA, clustering or cell typing."))
  })
  observeEvent(input$db_pick, ctx$pick(barcode = input$db_pick$id))
  # Request doublet scoring on the current cohort, independently of the two-cell simulator.
  observeEvent(input$db_run, {
    # Bind the parent to the detector and its installed version.
    r <- base(); key <- preview_key("scDblFinder")
    # Remember the request so later views can recheck its identity.
    doublet(key)
    # Pass the retained counts and source capture to the backend together.
    reg$run("pl_run_scdblfinder", list(counts = r$branch, capture = ctx$loaded()$identity$capture), key, "scDblFinder", pl_backend_mode())
  })
  output$db_status <- renderUI({
    k <- db_key(); if (is.null(k)) return(NULL)
    if (reg$running(k)) return(span(class = "pl-tag", "Running in a separate R process…"))
    f <- reg$failure(k); if (!is.null(f)) return(span(class = "pl-block", "Stopped · ", f$reason))
    NULL
  })
  output$db_pkg <- renderUI({
    res <- reg$get(db_key()); req(res)
    flagged <- names(res$class)[res$class == "doublet"]
    ex <- pl_expected_multiplets(length(res$class), pl_or(input$db_chem, "Unknown"))
    p_ <- ctx$graph$part()
    by <- if (!is.null(p_)) table(p_$membership[flagged])
    tagList(
      p(strong("scDblFinder "), res$versions[[1]], " · ", fmt(length(flagged)), " of ", fmt(length(res$class)), " cells called doublet (",
        pl_pct(length(flagged), length(res$class)), ") at score threshold ", pl_sig(res$threshold, 4),
        " with seed ", res$settings$seed, "."),
      # A stable total can conceal different excluded cells between software versions.
      p("Package updates can change which cells are flagged. Review the barcodes before excluding them. ",
        "The child export records each call and score in doublet_calls.csv."),
      p(if (is.na(ex$rate)) tagList(span(class = "pl-block", "Expected rate: "), ex$note)
        else tagList(span(class = "prov literature", "literature"), sprintf(" 10x expects about %s for %s recovered cells (%s multiplets). ",
             pl_pct(ex$rate, 1, 1), fmt(length(res$class)), pl_sig(ex$expected, 3)), ex$note,
             " Matching this rate cannot show that the right barcodes were flagged.")),
      if (!is.null(by)) p("Flagged cells by cluster: ", paste(sprintf("%s %d", names(by), as.integer(by)), collapse = " · ")),
      p("Flagged barcodes: "), pl_id_list(flagged, ns("db_pick"), 30),
      div(class = "pl-line", actionButton(ns("db_focus"), "Highlight flagged cells", class = "btn-sm"),
          textInput(ns("db_name"), NULL, placeholder = "Name this child run", width = "240px"),
          actionButton(ns("db_adopt"), "Adopt: remove flagged cells in a child run", class = "btn-sm")),
      pl_check_box("No matched benchmark. Xi & Li 2021 benchmarked detectors on other data.",
        sprintf("Parent %s cells versus child %s cells.", fmt(length(res$class)), fmt(length(res$class) - length(flagged))),
        "Flagged barcodes are listed above.", "Heterotypic doublets are easier to detect than doublets of two similar cells.",
        "Inspect flagged cells in the dot plot. Two lineage markers in one cell support the call."))
  })
  observeEvent(input$db_focus, { res <- reg$get(db_key()); req(res); ctx$set_focus(names(res$class)[res$class == "doublet"], "scDblFinder doublets", "doublets") })
  # Only this button turns the detector's calls into proposed exclusions.
  observeEvent(input$db_adopt, {
    # A missing or obsolete detector result cannot produce an exclusion.
    res <- reg$get(db_key()); req(res)
    # Adopt only the checked preview and retain its decision evidence for export.
    adopt(pl_doublet_child(base(), input$db_name, res, db_key()))
  })
  # Keep the documented in-memory diagnostic on the same validated path.
  # Expose a small interface for server diagnostics without duplicating state.
  list(child = function(value) {
    # Calling child() with no argument reads the active child metadata.
    if (missing(value)) return(child())
    # An explicit NULL asks for restoration. A proposed child uses Explore's adoption checks.
    if (is.null(value)) ctx$return_parent() else ctx$adopt(value)
  })
}
