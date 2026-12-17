# Cell typing tab. The map and the frozen cell list stay fixed between runs.
# Each run is kept with its raw output. Reviewed labels live in their own table.

pl_annotate_ui <- function(ns) {
  method_choices <- stats::setNames(names(pl_methods()), vapply(pl_methods(), `[[`, "", "label"))
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Which cells could these be, and where do the methods disagree?"),
      shiny::p("Pick a method, then a compatible reference, then Run. Every run uses the same frozen cells and keeps its raw output. Your reviewed labels are stored separately and are never overwritten by a new run."),
      shiny::div(class = "pl-line pl-settings",
        shiny::selectInput(ns("ct_method"), "1 · Method", method_choices, selected = "singler", width = "230px"),
        shiny::uiOutput(ns("ct_ref_ui"), inline = TRUE),
        shiny::selectInput(ns("ct_species"), "Your species", c("Homo sapiens", "Mus musculus", "Other"), width = "160px"),
        shiny::actionButton(ns("ct_run"), "3 · Run on the frozen cells", class = "btn-primary")),
      shiny::uiOutput(ns("ct_status"), container = shiny::tags$div, role = "status"),
      shiny::uiOutput(ns("ct_card"))),
    shiny::uiOutput(ns("ct_body")))
}

pl_annotate_server <- function(input, output, session, ctx) {
  ns <- session$ns
  reg <- ctx$registry
  has_plotly <- requireNamespace("plotly", quietly = TRUE)
  runs <- reactiveVal(list())          # run key -> metadata (label, ref, frozen)
  review <- reactiveVal(NULL)          # reviewed labels for the frozen cells
  history <- reactiveVal(list())       # applied edits, newest last
  preview <- reactiveVal(NULL)
  coarse <- reactiveVal(list())        # run key -> named map raw label -> coarse
  frozen <- reactiveVal(NULL)          # list(capture, ids, fit, key)
  panel <- reactiveVal(pl_default_panels())
  # A human review belongs to one ordered cohort. Keep only its decisions when
  # temporarily leaving the parent. Computed labels require a fresh model run.
  checkpoint <- function() list(review = review(), history = history(), frozen = frozen(),
                                panel = panel(), coarse = coarse())
  # Without a saved checkpoint, start an independent review on the new cohort.
  reset_review <- function(saved = NULL) {
    # Clear model outputs, unconfirmed edits and cluster selections before switching cohorts.
    runs(list()); preview(NULL); dot_pick(NULL); chosen_cluster(NULL)
    # Restore the row keys and edit log together so undo still targets the right cells.
    review(saved$review); frozen(saved$frozen); history(pl_or(saved$history, list()))
    # Carry forward only the marker panels and label mappings that belonged to that review.
    panel(pl_or(saved$panel, pl_default_panels())); coarse(pl_or(saved$coarse, list()))
  }
  # An actual source switch discards the previous review even if barcode strings recur.
  observeEvent(ctx$source_token(), reset_review(), ignoreInit = TRUE, priority = 70)

  # Freeze the retained cells the first time cell typing is used for a fit.
  cells_now <- reactive({
    a <- ctx$active()
    req(a, a$fit)
    data.frame(capture = a$capture, barcode = colnames(a$expr$counts), stringsAsFactors = FALSE)
  })
  observe({
    a <- ctx$active(); req(a, a$fit)
    f <- isolate(frozen())
    if (is.null(f)) {
      cl <- cells_now()
      frozen(list(cells = cl, fit = a$id, key = pl_hash(cl), capture = a$capture))
      review(pl_empty_review(cl))
    }
  })
  frozen_ok <- reactive({
    f <- frozen(); a <- ctx$active()
    !is.null(f) && !is.null(a) && identical(f$cells$barcode, colnames(a$expr$counts))
  })
  symbols <- reactive({
    a <- req(ctx$active())
    pl_symbol_layer(a$run$branch, a$run$features)
  })
  sym_index <- reactive(stats::setNames(symbols()$ids, symbols()$symbols))

  output$ct_ref_ui <- renderUI({
    m <- pl_or(input$ct_method, "singler")
    refs <- Filter(function(r) identical(r$method, m), pl_references())
    if (!length(refs)) return(div(class = "form-group", tags$label("2 · Reference"), p(class = "small-muted", "Your own marker panel below.")))
    selectInput(ns("ct_ref"), "2 · Reference", stats::setNames(names(refs), vapply(refs, `[[`, "", "label")), width = "290px")
  })
  ref_id <- reactive({
    m <- pl_or(input$ct_method, "singler")
    if (m == "markers") return(NULL)
    r <- input$ct_ref
    if (length(r) == 1L && r %in% names(pl_references()) && identical(pl_references()[[r]]$method, m)) r
    else names(Filter(function(x) identical(x$method, m), pl_references()))[1]
  })
  status <- reactive({ r <- ref_id(); if (is.null(r)) list(ok = TRUE, reason = "Manual review needs no backend.") else pl_backend_status(r) })
  ref_genes <- reactive({
    r <- ref_id(); s <- status()
    if (is.null(r) || !isTRUE(s$ok)) return(NULL)
    tryCatch({
      if (identical(pl_references()[[r]]$method, "celltypist")) NULL
      else if (!is.null(s$path)) {
        cache <- paste0(s$path, ".genes.txt")
        if (file.exists(cache)) readLines(cache, warn = FALSE) else NULL
      }
    }, error = function(e) NULL)
  })
  output$ct_card <- renderUI({
    m <- pl_methods()[[pl_or(input$ct_method, "singler")]]
    r <- if (!is.null(ref_id())) pl_references()[[ref_id()]]
    s <- status()
    comp <- if (!is.null(r)) pl_compatibility(ref_id(), pl_or(input$ct_species, "Homo sapiens"), symbols()$symbols, ref_genes())
    div(class = "pl-split",
      div(tags$dl(class = "pl-meta",
        tags$dt("Use case"), tags$dd(m$use), tags$dt("Input layer"), tags$dd(m$input), tags$dt("Main failure mode"), tags$dd(m$failure))),
      if (!is.null(r)) div(tags$dl(class = "pl-meta",
        tags$dt("Species · tissue"), tags$dd(r$species, " · ", r$tissue), tags$dt("Granularity"), tags$dd(r$granularity, " · ", r$platform),
        tags$dt("Release"), tags$dd(r$release, if (!is.null(r$sha256)) span(class = "small-muted", " · SHA-256 ", substr(r$sha256, 1, 12), "…")),
        tags$dt("Cannot predict"), tags$dd(paste(r$missing, collapse = "; ")),
        tags$dt("Source"), tags$dd(r$citation),
        tags$dt("Available here"), tags$dd(span(class = if (isTRUE(s$ok)) "pl-chip ok" else "pl-chip warn", if (isTRUE(s$ok)) "Ready" else "Unavailable"),
          " ", s$reason, if (!isTRUE(s$ok)) tagList(br(), strong("Next action: "), s$action)),
        if (!is.null(comp$overlap)) tagList(tags$dt("Matched genes"), tags$dd(sprintf("%s of %s reference genes (%s) · %s of %s measured (%s)",
          fmt(comp$overlap$matched), fmt(comp$overlap$model), pl_pct(comp$overlap$matched, comp$overlap$model),
          fmt(comp$overlap$matched), fmt(comp$overlap$measured), pl_pct(comp$overlap$matched, comp$overlap$measured)))),
        if (length(comp$problems)) tagList(tags$dt("Blocked"), tags$dd(class = "pl-block", paste(comp$problems, collapse = " "))),
        if (length(comp$notes)) tagList(tags$dt("Check"), tags$dd(paste(comp$notes, collapse = " "))),
        if (length(symbols()$duplicated)) tagList(tags$dt("Duplicate symbols"), tags$dd(sprintf("%d symbols map to more than one stable ID. The first ID is used: %s",
          length(symbols()$duplicated), paste(utils::head(symbols()$duplicated, 6), collapse = ", ")))))),
      if (identical(pl_or(input$ct_method, ""), "celltypist")) div(class = "pl-line",
        checkboxInput(ns("ct_majority"), "Majority voting over the carried-forward Leiden partition", FALSE),
        span(class = "small-muted", "Off by default. Turn on to run a separate, second CellTypist run and compare changed cells.")),
      if (identical(pl_or(input$ct_method, ""), "singler") && identical(ref_id(), "local_ref")) div(
        fileInput(ns("ct_local_expr"), "Reference expression (.tsv: gene symbol, then one column per labeled sample, log values)", accept = c(".tsv", ".txt")),
        fileInput(ns("ct_local_labels"), "Sample labels (.tsv: sample, label)", accept = c(".tsv", ".txt")),
        p(class = "small-muted", "Plain text only. Serialized R or Python objects are never loaded from an upload.")))
  })

  # ---- Run ----
  run_key <- function(r, extra) pl_hash(frozen()$key, r, extra, "annot-v1")
  observeEvent(input$ct_run, {
    if (!frozen_ok()) return(showNotification("The retained cells changed after this map was frozen. Start cell typing again from the current fit.", type = "warning"))
    m <- pl_or(input$ct_method, "singler")
    if (m == "markers") { updateTabsetPanel(session, "ct_view", selected = "Marker review"); return() }
    r <- ref_id(); s <- status()
    if (!isTRUE(s$ok)) return(showNotification(paste(s$reason, s$action), type = "error", duration = 10))
    comp <- pl_compatibility(r, pl_or(input$ct_species, "Homo sapiens"), symbols()$symbols, ref_genes())
    if (!comp$ok) return(showNotification(paste(comp$problems, collapse = " "), type = "error", duration = 10))
    sl <- symbols(); cells <- frozen()$cells$barcode
    counts <- sl$counts[, cells, drop = FALSE]
    ref <- pl_references()[[r]]
    if (m == "singler") {
      local <- if (identical(r, "local_ref")) {
        if (is.null(input$ct_local_expr) || is.null(input$ct_local_labels))
          return(showNotification("Choose both local reference files first.", type = "warning"))
        list(expression = input$ct_local_expr$datapath, labels = input$ct_local_labels$datapath)
      }
      extra <- list(local = if (!is.null(local)) unname(tools::md5sum(unlist(local))))
      key <- run_key(r, extra)
      reg$run("pl_run_singler", list(counts = counts, cells = cells, ref_id = r, ref_path = s$path, local = local), key, ref$label, pl_backend_mode())
      add_run(key, ref$label, r, m, list())
    } else {
      mv <- isTRUE(input$ct_majority)
      part <- ctx$graph$part()
      if (mv && is.null(part)) return(showNotification("Run Leiden on the Clusters tab first. Majority voting needs that over-clustering.", type = "warning"))
      over <- if (mv) part$membership[cells]
      extra <- list(mv = mv, over = if (mv) ctx$graph$part_key())
      key <- run_key(r, extra)
      reg$run("pl_run_celltypist", list(counts = counts, cells = cells, ref_id = r, python = s$python, model_path = s$path,
              project = getOption("pencil.project", normalizePath(".")), majority_voting = mv, over_clustering = over),
              key, paste(ref$label, if (mv) "· majority voting"), pl_backend_mode())
      add_run(key, paste(ref$label, if (mv) "· majority voting"), r, m, list(majority_voting = mv))
    }
  })
  add_run <- function(key, label, ref, method, settings) {
    x <- runs()
    if (is.null(x[[key]])) x[[key]] <- list(key = key, label = label, ref = ref, method = method, settings = settings,
                                            frozen = frozen()$key, started = Sys.time())
    runs(x)
  }
  done_runs <- reactive({
    x <- runs()
    if (!length(x)) return(list())
    x[vapply(names(x), function(k) !is.null(reg$get(k)), logical(1))]
  })
  output$ct_status <- renderUI({
    x <- runs()
    run <- names(x)[as.logical(vapply(names(x), reg$running, logical(1), USE.NAMES = FALSE))]
    fail <- Filter(Negate(is.null), lapply(names(x), reg$failure))
    tagList(
      if (!frozen_ok() && !is.null(frozen())) span(class = "pl-block", "The current fit has different cells from the frozen map. Existing runs stay visible but new runs are blocked. "),
      if (length(run)) span(class = "pl-tag", "Running · ", paste(vapply(run, function(k) x[[k]]$label, ""), collapse = ", "), " in a separate process. ",
                            actionLink(ns("ct_cancel"), "Cancel")),
      if (length(fail)) span(class = "pl-block", "Stopped · ", fail[[length(fail)]]$label, ": ", fail[[length(fail)]]$reason),
      if (!length(run) && !length(fail)) span(class = "pl-tag", sprintf("%d finished run%s on %s frozen cells.", length(done_runs()),
        if (length(done_runs()) == 1) "" else "s", fmt(nrow(pl_or(frozen()$cells, data.frame())))))
    )
  })
  observeEvent(input$ct_cancel, for (k in names(runs())) if (reg$running(k)) reg$cancel(k))

  # ---- Joined labels for each finished run ----
  joined <- reactive({
    f <- frozen(); req(f)
    lapply(done_runs(), function(meta) {
      res <- reg$get(meta$key)
      raw <- res$raw
      lab <- if (identical(res$method, "singler")) raw$pruned else if (!is.null(raw$majority)) raw$majority else raw$label
      j <- pl_join_labels(f$cells, data.frame(capture = f$capture, barcode = raw$barcode, label = lab, stringsAsFactors = FALSE))
      j$raw <- raw$label[match(j$barcode, raw$barcode)]
      j
    })
  })
  coarse_map <- function(key) {
    cm <- coarse()[[key]]
    if (!is.null(cm)) return(cm)
    res <- reg$get(key)
    pl_suggest_coarse(sort(unique(c(res$labels, res$raw$label))))
  }
  map_labels <- reactive({
    j <- joined()
    out <- lapply(names(j), function(k) {
      x <- j[[k]]
      v <- ifelse(x$state == "called", x$label, ifelse(x$state == "unknown", "Unknown", "Missing"))
      stats::setNames(v, x$barcode)
    })
    names(out) <- vapply(names(j), function(k) runs()[[k]]$label, "", USE.NAMES = FALSE)
    r <- review()
    if (!is.null(r) && any(r$status != "unreviewed")) {
      v <- ifelse(is.na(r$label), ifelse(r$status == "unreviewed", "Unreviewed", tools::toTitleCase(r$status)), r$label)
      out[["Reviewed"]] <- stats::setNames(v, r$barcode)
    }
    out
  })

  # ---- Body ----
  run_choices <- reactive({
    d <- done_runs()
    if (!length(d)) return(character())
    stats::setNames(names(d), vapply(d, `[[`, "", "label"))
  })
  output$ct_body <- renderUI({
    f <- frozen()
    if (is.null(f)) return(div(class = "pl-note", "Run through PCA first. Cell typing freezes the retained cells of the active fit."))
    has_map <- !is.null(ctx$graph$map2())
    keys <- unname(run_choices())
    pick_a <- isolate(pl_or(intersect(input$ct_a, keys), keys[1]))
    # B starts on a different run than A once two runs exist.
    pick_b <- isolate(pl_or(setdiff(intersect(input$ct_b, keys), pick_a), pl_or(utils::tail(setdiff(keys, pick_a), 1), pick_a)))
    tagList(
      div(class = "pl-card",
        div(class = "pl-line",
          textInput(ns("ct_search"), NULL, placeholder = "Search a cell type, gene or panel…", width = "330px"),
          uiOutput(ns("ct_search_hits"), inline = TRUE)),
        tabsetPanel(id = ns("ct_view"), type = "tabs",
          tabPanel("Compare runs",
            if (!length(run_choices())) p(class = "pl-note", "No finished runs yet. Run SingleR and CellTypist above on the same cells.")
            else tagList(
              div(class = "pl-line",
                selectInput(ns("ct_a"), "Map A", run_choices(), selected = pick_a, width = "290px"),
                selectInput(ns("ct_b"), "Map B", run_choices(), selected = pick_b, width = "290px"),
                selectInput(ns("ct_filter"), "Show", c("All cells" = "all", "Disagree" = "Disagree", "Unknown in either" = "unknown",
                  "Only A called" = "Only A called", "Only B called" = "Only B called", "Agree" = "Agree", "No mapping" = "No mapping"), width = "170px"),
                checkboxInput(ns("ct_coarse"), "Compare through the coarse mapping", TRUE)),
              uiOutput(ns("ct_agree")),
              if (has_map) div(class = "pl-split",
                div(h5(class = "pl-sub", textOutput(ns("ct_a_title"), inline = TRUE)), pl_map_output(ns, "ct_map_a", "340px")),
                div(h5(class = "pl-sub", textOutput(ns("ct_b_title"), inline = TRUE)), pl_map_output(ns, "ct_map_b", "340px")))
              else p(class = "pl-note", "Fit the UMAP to see maps A and B. The comparison below works without it."),
              h5(class = "pl-sub", "Cross-tabulation · click a count to select those cells"),
              uiOutput(ns("ct_cross")),
              pl_math(ns("ct_map_math"), "Coarse label mapping · edit to change how labels are compared", uiOutput(ns("ct_coarse_ui"))))),
          tabPanel("Selected cell",
            uiOutput(ns("ct_cell"))),
          tabPanel("Clusters",
            uiOutput(ns("ct_clusters"))),
          tabPanel("Marker review",
            uiOutput(ns("ct_markers_ui"))),
          tabPanel("Review & history",
            uiOutput(ns("ct_review_ui")))
        )),
      div(class = "pl-card",
        h4(class = "pl-sub", "Cells in view"),
        p(class = "small-muted", "Click a row to select its cell in every map, plot and table. Raw labels are shown exactly as each method returned them."),
        DT::DTOutput(ns("ct_table"))),
      uiOutput(ns("ct_check")))
  })

  pair_ab <- reactive({
    j <- joined(); a <- input$ct_a; b <- input$ct_b
    req(a %in% names(j), b %in% names(j))
    use <- isTRUE(input$ct_coarse)
    cmp <- pl_compare_labels(j[[a]], j[[b]], if (use) coarse_map(a), if (use) coarse_map(b))
    list(a = j[[a]], b = j[[b]], cmp = cmp, ka = a, kb = b, coarse = use)
  })
  in_view <- reactive({
    p <- pair_ab(); s <- p$cmp$status
    keep <- switch(pl_or(input$ct_filter, "all"), all = rep(TRUE, length(s)),
      unknown = p$a$state != "called" | p$b$state != "called", s == input$ct_filter)
    p$a$barcode[keep]
  })
  output$ct_a_title <- renderText(paste("A ·", runs()[[req(input$ct_a)]]$label))
  output$ct_b_title <- renderText(paste("B ·", runs()[[req(input$ct_b)]]$label))
  # Same CellTypist model with and without majority voting: list the changed cells.
  majority_line <- function(p) {
    ra <- runs()[[p$ka]]; rb <- runs()[[p$kb]]
    if (!identical(ra$ref, rb$ref) || identical(isTRUE(ra$settings$majority_voting), isTRUE(rb$settings$majority_voting))) return(NULL)
    ch <- pl_changed_calls(p$a, p$b)
    p(class = "pl-note", strong(sprintf("Majority voting changed %s of %s cells.", fmt(length(ch)), fmt(length(p$a$barcode)))),
      " Each changed cell took the most common label of its Leiden group. Unvoted labels stay in the raw output. ",
      pl_id_list(p$a$barcode[ch], ns("ct_pick_cell"), limit = 12))
  }
  output$ct_agree <- renderUI({
    p <- pair_ab(); c <- p$cmp
    tagList(
      p(sprintf("Both called %s of %s cells. Among those, ", fmt(c$both), fmt(c$n)),
        strong(fmt(c$agree)), " agree and ", strong(fmt(c$disagree)), " disagree",
        if (c$unmapped) sprintf(" (%s have a label with no coarse mapping and are not scored)", fmt(c$unmapped)),
        sprintf(". A alone called %s, B alone %s. ", fmt(c$only_a), fmt(c$only_b)),
        if (p$coarse) "Compared through the coarse mapping below." else "Compared on raw labels."),
      majority_line(p),
      p(class = "small-muted", "Agreement is not accuracy. Two references can share the same blind spot. Scores from different methods use different scales and are never combined."))
  })
  colour_for <- function(j, key) {
    v <- ifelse(j$state == "called", if (isTRUE(input$ct_coarse)) unname(coarse_map(key)[j$label]) else j$label,
                ifelse(j$state == "unknown", "Unknown", "Missing"))
    v[is.na(v)] <- "Other"
    list(type = "category", values = stats::setNames(v, j$barcode), label = "Label")
  }
  if (has_plotly) {
    for (side in c("a", "b")) local({
      s <- side
      output[[paste0("ct_map_", s)]] <- plotly::renderPlotly({
        u <- req(ctx$graph$map2()); p <- pair_ab()
        j <- if (s == "a") p$a else p$b
        k <- if (s == "a") p$ka else p$kb
        view <- in_view()
        pl_map_figure(u$coords, colour_for(j, k), ns("ctmap"), ctx$graph$graph_key(), highlight = ctx$barcode(),
                      set = if (length(view) < length(j$barcode)) view else ctx$focus()$ids)
      })
    })
  } else {
    for (side in c("a", "b")) local({
      s <- side
      output[[paste0("ct_map_", s)]] <- renderPlot({
        u <- req(ctx$graph$map2()); p <- pair_ab()
        pl_map_base(u$coords, colour_for(if (s == "a") p$a else p$b, if (s == "a") p$ka else p$kb), ctx$barcode())
      })
    })
  }
  observeEvent(input$ctmap_pick, {
    ev <- input$ctmap_pick
    req(identical(ev$run, ctx$graph$graph_key()))
    if (length(ev$ids)) ctx$set_focus(intersect(unlist(ev$ids), frozen()$cells$barcode), "Map selection", "map")
    else if (isTRUE(ev$id %in% frozen()$cells$barcode)) ctx$pick(barcode = ev$id)
  })
  output$ct_cross <- renderUI({
    p <- pair_ab()
    la <- ifelse(p$a$state == "called", if (p$coarse) unname(coarse_map(p$ka)[p$a$label]) else p$a$label, "Unknown / missing")
    lb <- ifelse(p$b$state == "called", if (p$coarse) unname(coarse_map(p$kb)[p$b$label]) else p$b$label, "Unknown / missing")
    la[is.na(la)] <- "Unmapped"; lb[is.na(lb)] <- "Unmapped"
    tab <- table(A = la, B = lb)
    if (nrow(tab) > 30 || ncol(tab) > 30) return(p("More than 30 labels on one side. Turn on the coarse mapping to compare."))
    tot <- sum(tab)
    cellb <- function(r, c) {
      n <- tab[r, c]
      if (!n) return(tags$td(class = "pl-zero", "·"))
      same <- rownames(tab)[r] == colnames(tab)[c]
      tags$td(tags$button(type = "button", class = "pl-cellbtn", `data-pl-pick` = ns("ct_cross_pick"),
        `data-id` = paste(rownames(tab)[r], colnames(tab)[c], sep = "\t"),
        style = sprintf("background:%s", if (same) sprintf("rgba(27,175,122,%.3f)", .15 + .6 * n / max(tab)) else sprintf("rgba(235,104,52,%.3f)", .12 + .6 * n / max(tab))),
        title = sprintf("A %s and B %s: %d cells", rownames(tab)[r], colnames(tab)[c], n), n))
    }
    tagList(div(class = "pl-overflow", tags$table(class = "calc pl-cross",
      tags$thead(tags$tr(tags$th("A ↓  B →"), lapply(colnames(tab), tags$th), tags$th("Total"))),
      tags$tbody(lapply(seq_len(nrow(tab)), function(r) tags$tr(tags$th(rownames(tab)[r]),
        lapply(seq_len(ncol(tab)), function(c) cellb(r, c)), tags$td(sum(tab[r, ])))),
        tags$tr(tags$th("Total"), lapply(seq_len(ncol(tab)), function(c) tags$td(sum(tab[, c]))), tags$td(tot))))),
      p(class = "small-muted", "Green: same label. Orange: different. Counts are cells. Totals use all frozen cells."))
  })
  observeEvent(input$ct_cross_pick, {
    x <- strsplit(input$ct_cross_pick$id, "\t", fixed = TRUE)[[1]]
    p <- pair_ab()
    la <- ifelse(p$a$state == "called", if (p$coarse) unname(coarse_map(p$ka)[p$a$label]) else p$a$label, "Unknown / missing")
    lb <- ifelse(p$b$state == "called", if (p$coarse) unname(coarse_map(p$kb)[p$b$label]) else p$b$label, "Unknown / missing")
    la[is.na(la)] <- "Unmapped"; lb[is.na(lb)] <- "Unmapped"
    ids <- p$a$barcode[la == x[1] & lb == x[2]]
    ctx$set_focus(ids, sprintf("A %s × B %s", x[1], x[2]), "crosstab")
    if (length(ids)) ctx$pick(barcode = ids[1])
  })
  output$ct_coarse_ui <- renderUI({
    p <- pair_ab()
    rows <- function(key, side) {
      res <- reg$get(key)
      labs <- sort(unique(stats::na.omit(res$raw$label)))
      cm <- coarse_map(key)
      tagList(h5(class = "pl-sub", side, " · ", runs()[[key]]$label),
        div(class = "pl-overflow", tags$table(class = "calc", tags$thead(tags$tr(tags$th("Raw label"), tags$th("Cells"), tags$th("Coarse label"))),
          tags$tbody(lapply(seq_along(labs), function(i) tags$tr(tags$td(labs[i]), tags$td(sum(res$raw$label == labs[i])),
            tags$td(selectInput(ns(paste0("cm_", substr(key, 1, 8), "_", i)), NULL, c("(unmapped)" = "", PL_COARSE),
                                selected = pl_or(unname(cm[labs[i]]), ""), width = "200px", selectize = FALSE))))))))
    }
    tagList(p("Suggested from label names. Every row is your decision. An unmapped label is never scored as agreement or disagreement."),
      rows(p$ka, "A"), if (p$kb != p$ka) rows(p$kb, "B"),
      actionButton(ns("ct_coarse_save"), "Use this mapping", class = "btn-sm"))
  })
  observeEvent(input$ct_coarse_save, {
    p <- pair_ab(); x <- coarse()
    for (key in unique(c(p$ka, p$kb))) {
      labs <- sort(unique(stats::na.omit(reg$get(key)$raw$label)))
      v <- vapply(seq_along(labs), function(i) pl_or(input[[paste0("cm_", substr(key, 1, 8), "_", i)]], ""), "")
      v[!nzchar(v)] <- NA
      x[[key]] <- stats::setNames(v, labs)
    }
    coarse(x)
    showNotification("Coarse mapping saved. Comparisons use it now.", type = "message")
  })

  # ---- Selected cell: competing labels per run ----
  output$ct_cell <- renderUI({
    b <- ctx$barcode(); f <- frozen()
    validate(need(isTRUE(b %in% f$cells$barcode), "Select a retained cell on a map or in the table."))
    j <- joined(); r <- review()
    rows <- lapply(names(j), function(k) {
      res <- reg$get(k); raw <- res$raw[match(b, res$raw$barcode), ]
      score_name <- if (res$method == "singler") "Spearman-based score (per label, not a probability)" else "Decision score (logistic, per label)"
      div(class = "pl-card",
        strong(runs()[[k]]$label), " · ", span(class = "pl-chip", j[[k]]$state[match(b, j[[k]]$barcode)]),
        tags$dl(class = "pl-meta",
          tags$dt("Final call"), tags$dd(pl_or(raw$label, "—"), if (res$method == "singler") tagList(" · pruned: ", if (is.na(raw$pruned)) strong("pruned to Unknown") else raw$pruned)),
          if (res$method == "singler") tagList(tags$dt("Before fine-tuning"), tags$dd(raw$first, " · Δ to next after fine-tuning ", pl_sig(raw$delta_next, 4))),
          if (!is.null(raw$majority)) tagList(tags$dt("Majority vote"), tags$dd(raw$majority, " · over-cluster ", raw$over_cluster)),
          tags$dt("Top three"), tags$dd(sprintf("%s %s · %s %s · %s %s", pl_or(if (res$method == "singler") raw$first else raw$label, ""), pl_sig(raw$best, 4),
                                         raw$second_label, pl_sig(raw$second, 4), raw$third_label, pl_sig(raw$third, 4))),
          if (res$method == "celltypist") tagList(tags$dt("Sigmoid of top score"), tags$dd(pl_sig(raw$probability, 4), " · labels are scored independently, so these need not sum to 1.")),
          tags$dt("Scale"), tags$dd(score_name)))
    })
    i <- match(b, r$barcode)
    tagList(p(strong(b), " · capture ", f$capture, " · reviewed: ", strong(pl_or(r$label[i], tools::toTitleCase(r$status[i]))),
              if (!is.na(r$state[i])) paste(" · state:", r$state[i]), if (!is.na(r$reason[i])) paste(" · reason:", r$reason[i])),
      if (length(rows)) rows else p("No finished runs."),
      edit_controls("cell"))
  })

  # ---- Cluster composition ----
  output$ct_clusters <- renderUI({
    part <- ctx$graph$part()
    if (is.null(part)) return(p(class = "pl-note", "Run Leiden on the Clusters tab to see composition by cluster."))
    j <- joined()
    if (!length(j)) return(p(class = "pl-note", "Run a method first."))
    tagList(
      p("Partition ", strong(ctx$graph$part_label(ctx$graph$part_key())), ". Share of each cluster's cells by label. Click a cluster to preview a cluster-wide edit."),
      selectInput(ns("ct_comp_run"), "Labels from", run_choices(), selected = isolate(pl_or(input$ct_comp_run, names(run_choices())[1])), width = "290px"),
      uiOutput(ns("ct_comp")))
  })
  output$ct_comp <- renderUI({
    part <- ctx$graph$part(); k <- req(input$ct_comp_run); x <- joined()[[k]]
    req(x)
    lab <- ifelse(x$state == "called", x$label, "Unknown")
    cl <- part$membership[x$barcode]
    tab <- table(cl, lab)
    tags$table(class = "calc", tags$thead(tags$tr(tags$th("Cluster"), tags$th("Cells"), tags$th("Top label"), tags$th("Share"), tags$th("Second"), tags$th("Unknown"))),
      tags$tbody(lapply(names(part$sizes), function(h) {
        v <- sort(tab[h, ], decreasing = TRUE); n <- sum(v)
        tags$tr(tags$td(tags$button(type = "button", class = "pl-idlink", `data-pl-pick` = ns("ct_cluster_pick"), `data-id` = h, h)),
          tags$td(n), tags$td(names(v)[1]), tags$td(pl_pct(v[1], n, 1)),
          tags$td(if (length(v) > 1 && v[2] > 0) sprintf("%s (%s)", names(v)[2], pl_pct(v[2], n, 1)) else "—"),
          tags$td(pl_pct(sum(tab[h, colnames(tab) == "Unknown"]), n, 1)))
      })))
  })
  chosen_cluster <- reactiveVal(NULL)
  observeEvent(input$ct_cluster_pick, {
    h <- input$ct_cluster_pick$id; part <- ctx$graph$part()
    req(h %in% names(part$sizes))
    chosen_cluster(h)
    ctx$set_focus(names(part$membership)[part$membership == h], paste("Cluster", h), "cluster")
    updateTabsetPanel(session, "ct_view", selected = "Review & history")
  })

  # ---- Marker review and dot plot ----
  output$ct_markers_ui <- renderUI({
    pn <- panel()
    tagList(
      p("Positive markers should be detected. Exclusion markers argue against the label. Edit any row. Genes are matched by symbol to the stable IDs of this capture."),
      div(class = "pl-overflow", tags$table(class = "calc", tags$thead(tags$tr(tags$th("Cell type"), tags$th("Positive"), tags$th("Exclusion"))),
        tags$tbody(lapply(seq_len(nrow(pn)), function(i) tags$tr(
          tags$td(textInput(ns(paste0("pn_t", i)), NULL, pn$type[i], width = "170px")),
          tags$td(textInput(ns(paste0("pn_p", i)), NULL, pn$positive[i], width = "220px")),
          tags$td(textInput(ns(paste0("pn_e", i)), NULL, pn$exclude[i], width = "170px"))))))),
      div(class = "pl-line", actionButton(ns("pn_save"), "Update panel", class = "btn-sm"), actionButton(ns("pn_add"), "Add a row", class = "btn-sm"),
          selectInput(ns("dot_group"), "Group cells by", c("Leiden cluster" = "cluster", stats::setNames(paste0("run:", names(run_choices())), paste("Labels ·", names(run_choices()))),
                      "Reviewed label" = "review"), width = "240px")),
      uiOutput(ns("dot_note")),
      plotOutput(ns("dot_plot"), height = "420px", click = ns("dot_click")),
      uiOutput(ns("dot_detail")))
  })
  observeEvent(input$pn_add, { pn <- panel(); panel(rbind(pn, data.frame(type = "New type", positive = "", exclude = ""))) })
  observeEvent(input$pn_save, {
    pn <- panel()
    for (i in seq_len(nrow(pn))) {
      pn$type[i] <- pl_or(input[[paste0("pn_t", i)]], pn$type[i]); pn$positive[i] <- pl_or(input[[paste0("pn_p", i)]], "")
      pn$exclude[i] <- pl_or(input[[paste0("pn_e", i)]], "")
    }
    panel(pn[nzchar(trimws(pn$type)), , drop = FALSE])
  })
  dot_groups <- reactive({
    g <- pl_or(input$dot_group, "cluster"); f <- frozen(); ids <- f$cells$barcode
    if (g == "cluster") { p <- ctx$graph$part(); validate(need(!is.null(p), "Run Leiden first, or group by labels.")); return(p$membership[ids]) }
    if (g == "review") { r <- review(); v <- ifelse(is.na(r$label), "Unreviewed", r$label); return(stats::setNames(v, r$barcode)) }
    k <- sub("^run:", "", g); x <- joined()[[k]]; validate(need(!is.null(x), "Choose a finished run."))
    stats::setNames(ifelse(x$state == "called", x$label, "Unknown"), x$barcode)
  })
  dot_data <- reactive({
    a <- ctx$active(); f <- frozen(); ids <- f$cells$barcode
    pn <- panel()
    genes <- unique(unlist(lapply(pn$positive, pl_parse_genes)))
    idx <- sym_index()
    found <- genes[genes %in% names(idx)]
    grp <- dot_groups()[ids]
    validate(need(length(found) > 0, "None of the panel genes are measured in this capture."))
    counts <- a$run$branch[unname(idx[found]), ids, drop = FALSE]
    # Log layer at 10,000 per cell over all RNA genes, the same layer CellTypist uses.
    tot <- Matrix::colSums(a$run$branch[, ids, drop = FALSE])
    lg <- counts %*% Matrix::Diagonal(x = 1e4 / tot); lg@x <- log1p(lg@x); dimnames(lg) <- dimnames(counts)
    st <- pl_dot_stats(counts, lg, grp, rownames(counts))
    st$symbol <- names(idx)[match(st$gene, idx)]
    list(stats = st, missing = setdiff(genes, found), groups = grp, totals = tot)
  })
  output$dot_note <- renderUI({
    d <- dot_data()
    p(class = "small-muted", "Dot area = cells with count above zero / all cells in the group. Colour = mean of log1p(count / total × 10,000) over all cells in the group, including zeros. ",
      if (length(d$missing)) span(class = "pl-block", "Not measured: ", paste(d$missing, collapse = ", "), ". "),
      "Click a dot for its numerator, denominator and cells.")
  })
  output$dot_plot <- renderPlot({
    d <- dot_data(); st <- d$stats
    genes <- unique(st$symbol); groups <- sort(unique(st$group))
    x <- match(st$symbol, genes); y <- match(st$group, groups)
    graphics::par(mar = c(7, 11, 1, 6), las = 2, cex = .85)
    graphics::plot(NA, xlim = c(.5, length(genes) + .5), ylim = c(.5, length(groups) + .5), axes = FALSE, xlab = "", ylab = "")
    graphics::abline(h = seq_along(groups), v = seq_along(genes), col = "#eef2f4")
    col <- pl_seq_colour(c(st$mean_log, 0))[seq_len(nrow(st))]
    graphics::symbols(x, y, circles = sqrt(st$fraction) * 0.45 + 1e-9, inches = FALSE, add = TRUE, bg = col, fg = "#ffffff")
    graphics::axis(1, seq_along(genes), genes, tick = FALSE)
    graphics::axis(2, seq_along(groups), sprintf("%s (n=%d)", groups, as.integer(table(d$groups)[groups])), tick = FALSE)
    r <- range(st$mean_log)
    graphics::mtext(sprintf("Colour: mean log %.2f to %.2f", r[1], r[2]), side = 4, line = 1, las = 0, cex = .8)
  }, res = 96)
  dot_pick <- reactiveVal(NULL)
  observeEvent(input$dot_click, {
    d <- dot_data(); st <- d$stats
    genes <- unique(st$symbol); groups <- sort(unique(st$group))
    gx <- round(input$dot_click$x); gy <- round(input$dot_click$y)
    req(gx >= 1, gx <= length(genes), gy >= 1, gy <= length(groups))
    dot_pick(list(symbol = genes[gx], group = groups[gy]))
    ctx$pick(gene = sym_index()[[genes[gx]]])
  })
  output$dot_detail <- renderUI({
    x <- dot_pick(); req(x); d <- dot_data()
    s <- d$stats[d$stats$symbol == x$symbol & d$stats$group == x$group, ]
    req(nrow(s) == 1)
    ids <- names(d$groups)[d$groups == x$group]
    a <- ctx$active()
    cnt <- as.numeric(a$run$branch[sym_index()[[x$symbol]], ids])
    pl_math(ns("dot_math"), sprintf("%s in %s", x$symbol, x$group), open = TRUE,
      # The dot plot uses the active layer, which can be an estimate.
      p(prov(if (identical(ctx$run()$settings$artifact$layer, "corrected")) "estimated" else "observed"), " counts · ", prov("calculated"), " fraction and mean · layer log1p(count / RNA total × 10,000), all RNA genes."),
      p("Detected = ", s$detected, " / ", s$cells, " = ", pl_full(s$fraction), "."),
      p("Mean log = ", pl_full(s$log_sum), " / ", s$cells, " = ", pl_full(s$mean_log), ". Zeros contribute 0 and stay in the denominator."),
      p("Cells with a count: "), pl_id_list(ids[cnt > 0], ns("ct_pick_cell")),
      p("Cells with zero: ", fmt(sum(cnt == 0)), "."))
  })
  observeEvent(input$ct_pick_cell, if (isTRUE(input$ct_pick_cell$id %in% frozen()$cells$barcode)) ctx$pick(barcode = input$ct_pick_cell$id))

  # ---- Search ----
  output$ct_search_hits <- renderUI({
    q <- trimws(pl_or(input$ct_search, ""))
    if (nchar(q) < 2) return(NULL)
    j <- joined()
    labs <- unique(unlist(lapply(j, function(x) x$label)))
    lh <- utils::head(labs[grepl(q, labs, ignore.case = TRUE, fixed = FALSE)], 6)
    gh <- utils::head(names(sym_index())[startsWith(toupper(names(sym_index())), toupper(q))], 6)
    ph <- panel()$type[grepl(q, panel()$type, ignore.case = TRUE)]
    span(class = "pl-pills-row",
      lapply(lh, function(l) tags$button(type = "button", class = "pl-idlink", `data-pl-pick` = ns("ct_search_label"), `data-id` = l, paste("Type:", l))),
      lapply(gh, function(g) tags$button(type = "button", class = "pl-idlink", `data-pl-pick` = ns("ct_search_gene"), `data-id` = g, paste("Gene:", g))),
      lapply(ph, function(t) tags$button(type = "button", class = "pl-idlink", `data-pl-pick` = ns("ct_search_panel"), `data-id` = t, paste("Panel:", t))),
      if (!length(lh) && !length(gh) && !length(ph)) span(class = "small-muted", "No match."))
  })
  observeEvent(input$ct_search_label, {
    l <- input$ct_search_label$id; j <- joined()
    ids <- unique(unlist(lapply(j, function(x) x$barcode[x$state == "called" & x$label == l])))
    ctx$set_focus(ids, paste("Cell type", l), "search")
  })
  observeEvent(input$ct_search_gene, { g <- sym_index()[[input$ct_search_gene$id]]; if (!is.null(g)) ctx$pick(gene = g) })
  observeEvent(input$ct_search_panel, updateTabsetPanel(session, "ct_view", selected = "Marker review"))

  # ---- Table of cells in view ----
  table_df <- reactive({
    f <- frozen(); ids <- f$cells$barcode; r <- review()
    df <- data.frame(Barcode = ids, Capture = f$capture, stringsAsFactors = FALSE, check.names = FALSE)
    part <- ctx$graph$part()
    if (!is.null(part)) df$Cluster <- part$membership[ids]
    for (k in names(joined())) {
      res <- reg$get(k); raw <- res$raw[match(ids, res$raw$barcode), ]
      nm <- runs()[[k]]$label
      df[[nm]] <- ifelse(joined()[[k]]$state == "called", joined()[[k]]$label, ifelse(joined()[[k]]$state == "unknown", "Unknown", "Missing"))
      df[[paste(nm, "score")]] <- raw$best
    }
    df$Reviewed <- ifelse(is.na(r$label), r$status, r$label)
    df$State <- r$state
    if (length(joined()) >= 2 && !is.null(input$ct_a) && !is.null(input$ct_b)) df$`A vs B` <- pair_ab()$cmp$status
    view <- if (length(joined()) >= 2) tryCatch(in_view(), error = function(e) ids) else ids
    fo <- ctx$focus()$ids
    keep <- ids %in% view & (if (length(fo)) ids %in% fo else TRUE)
    df[keep, , drop = FALSE]
  })
  output$ct_table <- DT::renderDT({
    df <- table_df()
    sc <- grep(" score$", names(df))
    # Offer copy and download only with consent on the current run.
    pl_dt(df, ns("ct_row_pick"), frozen()$key, "barcode", page = 10, digits = sc, buttons = ctx$private())
  })
  observeEvent(input$ct_row_pick, {
    ev <- input$ct_row_pick
    req(identical(ev$run, frozen()$key), ev$id %in% frozen()$cells$barcode)
    ctx$pick(barcode = ev$id)
  })

  # ---- Review: preview, apply, undo ----
  edit_controls <- function(scope) {
    labs <- sort(unique(c(stats::na.omit(unlist(lapply(joined(), `[[`, "label"))), PL_COARSE, panel()$type)))
    div(class = "pl-card",
      h5(class = "pl-sub", if (scope == "cell") "Review this cell" else "Review a set of cells"),
      div(class = "pl-line",
        selectInput(ns(paste0("rv_status_", scope)), "Decision", c("Accept a label" = "accepted", "Broaden to" = "broadened", "Edit to" = "edited",
          "Reject the call" = "rejected", "Mark unresolved" = "unresolved", "Clear review" = "unreviewed"), width = "170px"),
        selectizeInput(ns(paste0("rv_label_", scope)), "Label", labs, options = list(create = TRUE), width = "230px"),
        selectInput(ns(paste0("rv_state_", scope)), "Cell state (kept separate)", c("(none)" = "", "Cycling", "Activated", "Stressed", "Doublet suspected", "Low quality"), width = "190px"),
        textInput(ns(paste0("rv_reason_", scope)), "Reason (required)", width = "260px")),
      if (scope == "set") textInput(ns("rv_except"), "Exceptions · barcodes to leave unchanged (comma separated)", width = "100%"),
      div(class = "pl-line",
        if (scope == "set") actionButton(ns("rv_preview"), "Preview", class = "btn-sm"),
        actionButton(ns(paste0("rv_apply_", scope)), if (scope == "set") "Apply previewed edit" else "Apply to this cell", class = "btn-sm btn-primary")))
  }
  edit_set <- reactive({
    h <- chosen_cluster(); part <- ctx$graph$part(); fo <- ctx$focus()
    if (length(fo$ids)) return(list(ids = fo$ids, label = pl_or(fo$label, "Highlighted cells")))
    if (!is.null(h) && !is.null(part)) return(list(ids = names(part$membership)[part$membership == h], label = paste("Cluster", h)))
    list(ids = character(), label = "No set selected")
  })
  output$ct_review_ui <- renderUI({
    s <- edit_set(); r <- review(); h <- history()
    counts <- table(factor(r$status, c("unreviewed", "accepted", "broadened", "edited", "rejected", "unresolved")))
    conflicts <- unlist(lapply(names(joined()), function(k) {
      x <- pl_review_conflicts(r, joined()[[k]], coarse_map(k))
      if (length(x)) sprintf("%s: %d reviewed cells disagree with this run", runs()[[k]]$label, length(x))
    }))
    tagList(
      p(paste(sprintf("%s %s", names(counts), as.integer(counts)), collapse = " · ")),
      if (length(conflicts)) div(class = "pl-note", strong("Flagged for review. "), paste(conflicts, collapse = "; "), ". Your decisions were kept."),
      p("Set: ", strong(s$label), " · ", fmt(length(s$ids)), " cells. Highlight cells on a map, the cross-tab or the Clusters view to change the set."),
      edit_controls("set"),
      uiOutput(ns("rv_preview_out")),
      h5(class = "pl-sub", "History"),
      if (!length(h)) p(class = "small-muted", "No edits yet.") else tagList(
        tags$ol(class = "pl-history", lapply(rev(seq_along(h)), function(i) tags$li(h[[i]]$summary))),
        actionButton(ns("rv_undo"), "Undo the last edit", class = "btn-sm")))
  })
  make_edit <- function(scope, ids) {
    st <- input[[paste0("rv_status_", scope)]]
    lab <- input[[paste0("rv_label_", scope)]]
    stt <- pl_or(input[[paste0("rv_state_", scope)]], "")
    exc <- if (scope == "set") pl_parse_genes(input$rv_except) else character()
    pl_review_edit(review(), ids, st, label = if (nzchar(pl_or(lab, ""))) lab else NA_character_,
      reason = pl_or(input[[paste0("rv_reason_", scope)]], ""), source = if (scope == "cell") "single cell" else edit_set()$label,
      exceptions = exc, state = if (nzchar(stt)) stt else NULL, capture = frozen()$capture)
  }
  observeEvent(input$rv_preview, {
    s <- edit_set()
    if (!length(s$ids)) return(showNotification("Highlight a set of cells first.", type = "warning"))
    e <- tryCatch(make_edit("set", s$ids), error = function(e) { showNotification(conditionMessage(e), type = "warning"); NULL })
    preview(if (!is.null(e)) c(e, list(set = s$label)))
  })
  output$rv_preview_out <- renderUI({
    e <- preview(); if (is.null(e)) return(NULL)
    div(class = "pl-note", strong("Preview · "), fmt(length(e$rows)), " cells in scope, ", fmt(e$changed), " would change, ",
        fmt(length(e$skipped)), " exceptions untouched", if (length(e$skipped)) paste0(" (", paste(e$skipped, collapse = ", "), ")"), ". ",
        "Apply to commit, or change the settings and preview again.")
  })
  commit <- function(e, scope) {
    review(e$review)
    sm <- sprintf("%s · %s %s on %d cells%s · reason: %s", format(Sys.time(), "%H:%M:%S"), e$after$status[1],
                  pl_or(e$after$label[1], ""), e$changed, if (length(e$skipped)) sprintf(", %d exceptions", length(e$skipped)) else "",
                  e$after$reason[1])
    history(c(history(), list(c(e[c("rows", "before", "after", "changed", "skipped")], list(summary = sm)))))
    preview(NULL)
  }
  observeEvent(input$rv_apply_set, {
    e <- preview()
    if (is.null(e)) return(showNotification("Preview the edit first so you can see how many cells change.", type = "warning"))
    commit(e, "set")
  })
  observeEvent(input$rv_apply_cell, {
    b <- ctx$barcode()
    e <- tryCatch(make_edit("cell", b), error = function(e) { showNotification(conditionMessage(e), type = "warning"); NULL })
    if (!is.null(e)) commit(e, "cell")
  })
  observeEvent(input$rv_undo, {
    h <- history(); req(length(h))
    review(pl_review_undo(review(), utils::tail(h, 1)[[1]]))
    history(utils::head(h, -1))
  })
  # The preview belongs to one set and one table. Drop it if either changes.
  observeEvent(list(edit_set(), history()), preview(NULL), ignoreInit = TRUE)

  output$ct_check <- renderUI({
    j <- joined()
    if (length(j) < 1) return(NULL)
    p2 <- if (length(j) >= 2) tryCatch(pair_ab(), error = function(e) NULL)
    pl_check_box(
      "No matched benchmark for your sample. Published comparisons (Abdelaal et al. 2019) used other data. The PBMC 1k example has no independent labels, so agreement is the only evidence here. On FACS-sorted PBMCs (docs/EVALUATION-ZHENG.md) the same backends are checked against sort labels, a different sample.",
      if (is.null(p2)) "Run a second method on the same cells to compare."
      else sprintf("A %s versus B %s: %s of %s cells called by both agree; %s disagree; %s are unknown or missing in at least one.",
        runs()[[p2$ka]]$label, runs()[[p2$kb]]$label, fmt(p2$cmp$agree), fmt(p2$cmp$both), fmt(p2$cmp$disagree), fmt(p2$cmp$n - p2$cmp$both)),
      "Filter to Disagree above. The table lists every affected barcode.",
      "Each method can force a cell into the nearest label it knows. Check the 'Cannot predict' list for each reference.",
      "Open a disagreeing cluster, compare a positive and an exclusion marker in the dot plot, then record a reviewed label with your reason.")
  })

  list(checkpoint = checkpoint, reset_review = reset_review,
       map_labels = map_labels, review = review, history = history, runs = runs, joined = joined, frozen = frozen,
       results = function() lapply(done_runs(), function(m) reg$get(m$key)), coarse_map = coarse_map, panel = panel)
}
