# Explore tabs after PCA: Neighbors, UMAP and Clusters.
# Build, fit and run are buttons. Selecting, colouring, filtering and moving the
# camera never call a solver. Each result is stored under the key of its inputs.

pl_map_output <- function(ns, id, height = "380px") {
  if (requireNamespace("plotly", quietly = TRUE)) plotly::plotlyOutput(ns(id), height = height)
  else shiny::plotOutput(ns(id), height = height, click = ns(paste0(id, "_click")))
}

pl_neighbors_ui <- function(ns) {
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Which cells sit closest to this cell in PC space?"),
      shiny::p("Distances use the first PCs of the active fit. The graph links each cell to its nearest other cells, then gives each link a weight."),
      shiny::div(class = "pl-line pl-settings",
        shiny::numericInput(ns("gr_npcs"), "PCs used for neighbors", 30, min = 1, step = 1, width = "150px"),
        shiny::numericInput(ns("gr_k"), "Neighbors per cell (k)", 15, min = 1, step = 1, width = "150px"),
        shiny::selectInput(ns("gr_metric"), "Distance", c("Euclidean" = "euclidean", "Cosine" = "cosine"), width = "130px"),
        shiny::actionButton(ns("gr_build"), "Build neighbor graph", class = "btn-primary"),
        shiny::actionButton(ns("gr_all"), "Build graph, maps and clusters", class = "btn-default")),
      shiny::uiOutput(ns("gr_status"), container = shiny::tags$div, role = "status"),
      shiny::p(class = "small-muted", "These PCs are separate from the PCA tab's reconstruction slider and plot axes. Changing them builds a new graph. The old graph stays available below for comparison.")),
    shiny::uiOutput(ns("gr_body")))
}

pl_umap_ui <- function(ns) {
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Does the map keep each cell's graph neighbors nearby?"),
      shiny::p("UMAP draws the saved neighbor graph. Strong links pull cells together. Random pairs push apart. Island area and gaps are not cell counts or distances."),
      shiny::div(class = "pl-line pl-settings",
        shiny::numericInput(ns("um_seed"), "Seed", 42, min = 0, step = 1, width = "100px"),
        shiny::numericInput(ns("um_min_dist"), "min_dist", 0.1, min = 0, step = 0.05, width = "110px"),
        shiny::numericInput(ns("um_spread"), "spread", 1, min = 0.1, step = 0.1, width = "100px"),
        shiny::numericInput(ns("um_epochs"), "Epochs", 500, min = 10, step = 50, width = "100px"),
        shiny::selectInput(ns("um_init"), "Start", c("Spectral" = "spectral", "Random" = "random"), width = "125px"),
        shiny::actionButton(ns("um_fit"), "Fit 2D and 3D maps", class = "btn-primary"),
        shiny::actionButton(ns("um_seed2"), "Fit again with the next seed", class = "btn-default")),
      shiny::uiOutput(ns("um_status"), container = shiny::tags$div, role = "status")),
    shiny::uiOutput(ns("um_body")))
}

pl_clusters_ui <- function(ns) {
  shiny::tagList(
    shiny::div(class = "pl-card pl-step-card",
      shiny::h3(class = "pl-question", "Which groups does the graph support, and do they survive a change?"),
      shiny::p("Leiden groups cells with stronger links inside than expected under the modularity objective. A cluster is a group to investigate, not a cell type."),
      shiny::div(class = "pl-line pl-settings",
        shiny::numericInput(ns("cl_res"), "Resolution", 1, min = 0.01, step = 0.25, width = "110px"),
        shiny::numericInput(ns("cl_seed"), "Seed", 42, min = 0, step = 1, width = "90px"),
        shiny::actionButton(ns("cl_run"), "Run Leiden", class = "btn-primary"),
        shiny::actionButton(ns("cl_grid"), "Run 0.25, 0.5 and 1.0", class = "btn-default")),
      shiny::uiOutput(ns("cl_status"), container = shiny::tags$div, role = "status")),
    shiny::uiOutput(ns("cl_body")),
    pl_withhold_ui(ns))
}

pl_graph_server <- function(input, output, session, ctx) {
  ns <- session$ns
  reg <- ctx$registry
  has_plotly <- requireNamespace("plotly", quietly = TRUE)
  fit <- reactive(ctx$active()$fit)
  fit_key <- reactive(ctx$active()$key)
  # Read the applied method, never the draft method currently highlighted in Normalize.
  run_label <- reactive({
    a <- req(ctx$active())
    if (is.null(a$normalization)) return(paste(a$id, "· log1p at target", pl_sig(a$expr$target)))
    paste(a$normalization$name, "·", a$normalization$layer)
  })
  labels_of <- function(ids) {
    f <- ctx$active()$run$features
    n <- f$name[match(ids, f$feature_id)]
    ifelse(is.na(n) | n == ids, ids, n)
  }

  # ---- Graph ----
  # Track only graph jobs. Returning must leave unrelated artifact and annotation workers alone.
  owned <- reactiveVal(character())
  track <- function(key) owned(union(isolate(owned()), key))
  graph_used <- reactiveVal(NULL)
  baseline <- reactiveVal(NULL)
  pair <- reactiveVal(NULL)
  observeEvent(ctx$source_token(), {
    owned(character())                                      # The registry is cleared on a new source.
    graph_used(NULL); baseline(NULL); pair(NULL); map_used(NULL); seeds(list())
    # Clear dependent jobs and cluster selections when the analysis layer changes.
    parts(list()); active_part(NULL); pending_maps(NULL); chain(FALSE); chosen_cluster(NULL)
  }, ignoreInit = TRUE)
  read_graph_settings <- function() {
    f <- fit()
    validate(need(!is.null(f), "Run through PCA first. The graph uses the PCA scores of the active fit."))
    npcs <- pl_integer(pl_or(input$gr_npcs, 30), "PCs used for neighbors")
    list(npcs = min(npcs, ncol(f$scores)), k = pl_integer(pl_or(input$gr_k, 15), "Neighbors per cell"),
         metric = pl_or(input$gr_metric, "euclidean"))
  }
  graph_key <- reactive({
    s <- graph_used(); k <- fit_key()
    if (is.null(s) || is.null(k)) NULL else pl_graph_key(k, s)
  })
  graph <- reactive(reg$get(graph_key()))
  build_graph <- function() {
    s <- tryCatch(read_graph_settings(), error = function(e) {
      showNotification(conditionMessage(e), type = "warning"); NULL })
    if (is.null(s)) return(NULL)
    if (s$npcs < pl_or(input$gr_npcs, 30))
      showNotification(sprintf("This fit has %d PCs. The graph uses %d.", s$npcs, s$npcs), type = "message")
    graph_used(s)
    key <- pl_graph_key(fit_key(), s)
    track(key)                                              # Retire even a rebuilt graph on return.
    reg$run("pl_graph", list(scores = fit()$scores, npcs = s$npcs, k = s$k, metric = s$metric, fit_key = fit_key()),
            key, "Neighbor graph", pl_job_mode(nrow(fit()$scores)))
    key
  }
  observeEvent(input$gr_build, build_graph())
  output$gr_status <- renderUI({
    a <- ctx$active()
    if (is.null(a$fit)) return(span(class = "pl-block", "Waiting for PCA · run through PCA above."))
    key <- graph_key()
    s <- graph_used()
    if (is.null(s)) return(span(class = "pl-tag", "No graph yet for ", a$id, ". Build one to continue."))
    if (reg$running(key)) return(span(class = "pl-tag", "Running · building the graph in a separate R process."))
    fail <- reg$failure(key)
    if (!is.null(fail)) return(span(class = "pl-block", "Stopped · ", fail$reason, " Adjust a setting and build again."))
    g <- graph()
    if (is.null(g)) return(span(class = "pl-tag", "Settings saved · build to apply."))
    pending <- tryCatch(!identical(read_graph_settings(), s), error = function(e) FALSE)
    span(class = "pl-tag", sprintf("Ready · %s cells · %s PCs · k = %s%s · %s · %s directed links",
      fmt(length(g$ids)), s$npcs, g$k, if (g$k < g$requested) sprintf(" (requested %s, capped at n − 1)", g$requested) else "",
      g$metric, fmt(length(g$idx))), " · ", run_label(), if (pending) span(class = "pl-block", " · Settings edited. Build again to apply."))
  })

  # Selected cell, partner and pair arithmetic.
  cell <- reactive({
    g <- req(graph())
    b <- ctx$barcode()
    validate(need(isTRUE(b %in% g$ids), "Choose a retained barcode to inspect its neighbors."))
    b
  })
  partner <- reactive({
    g <- graph(); b <- cell()
    p <- pair()
    i <- match(b, g$ids)
    if (isTRUE(p %in% g$ids) && p != b) p else g$ids[g$idx[i, 1]]
  })
  pair_math <- reactive(pl_pair_lesson(graph(), fit()$scores, cell(), partner()))
  output$gr_body <- renderUI({
    g <- graph()
    if (is.null(g)) return(NULL)
    tagList(
      div(class = "pl-card",
        h4(class = "pl-sub", "Graph neighbors of the selected cell"),
        uiOutput(ns("gr_cell")),
        DT::DTOutput(ns("gr_edges")),
        pl_math(ns("gr_pair_math"), "Show the math · from scores to a symmetric edge", uiOutput(ns("gr_pair")))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Across all cells"),
        uiOutput(ns("gr_summary")),
        pl_math(ns("gr_scree_math"), "How much variation enters this graph?",
          uiOutput(ns("gr_variance")), plotOutput(ns("gr_scree"), height = "245px")),
        p("Drag across a range of link values. On the left, both cells on a matching connection are highlighted. On the right, you get the cells that list a neighbor at that distance. Each cell is counted once in your selection."),
        div(class = "pl-grid", plotOutput(ns("gr_hist_w"), height = 200,brush=pl_brush(ns,"gr_hist_w","x")),
            plotOutput(ns("gr_hist_d"), height = 200,brush=pl_brush(ns,"gr_hist_d","x"))),
        pl_math(ns("gr_all_math"), "Show the math · local scale and weight sums", uiOutput(ns("gr_scale")))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Compare with a baseline graph"),
        p("Lock this graph, change one setting, build again and compare the same cell IDs."),
        div(class = "pl-line", actionButton(ns("gr_lock"), "Lock this graph as baseline", class = "btn-sm")),
        uiOutput(ns("gr_compare"))),
      uiOutput(ns("gr_check")))
  })
  output$gr_cell <- renderUI({
    g <- graph(); b <- cell(); i <- match(b, g$ids)
    sums <- g$weight_sums[[b]]
    p(strong(b), " · ", g$k, " nearest other cells out of ", fmt(length(g$ids) - 1), ". Directed weights sum to ",
      pl_value(sums, "Sum of this cell's directed weights. Target log2(k + 1).", ns("gr_all_math")),
      ". Click a row to follow that pair below. Use the ID button to make it the selected cell.")
  })
  output$gr_edges <- DT::renderDT({
    g <- graph(); i <- match(cell(), g$ids)
    e <- pl_graph_edges(g, i)
    df <- data.frame(Neighbor = e$neighbor, Rank = e$rank, Distance = e$distance, Directed = e$directed,
                     Reverse = e$reverse, Union = e$union, check.names = FALSE)
    pl_dt(df, ns("gr_edge_pick"), graph_key(), "pair", page = 8, digits = 3:6)
  })
  observeEvent(input$gr_edge_pick, {
    ev <- input$gr_edge_pick
    req(identical(ev$run, graph_key()), ev$id %in% graph()$ids)
    pair(ev$id)
  })
  output$gr_pair <- renderUI({
    m <- pair_math()
    t <- m$terms
    shown <- utils::head(t, 3)
    tagList(
      p(class = "pl-rule", prov("estimated"), " PC scores come from the active PCA. ", prov("calculated"),
        " gaps and distance. ", prov("estimated"), " ρ and σ are fitted by uwot for each cell."),
      p(strong(m$a), " and ", strong(m$b), " · ", nrow(t), " PCs."),
      calc_table(data.frame(PC = shown$component, Selected = pl_full(shown$selected), Other = pl_full(shown$other),
        `Squared gap` = sprintf("(%s − %s)² = %s", pl_sig(shown$selected), pl_sig(shown$other), pl_full(shown$squared)), check.names = FALSE)),
      tags$details(tags$summary(sprintf("All %d squared gaps", nrow(t))),
        calc_table(data.frame(PC = t$component, Selected = pl_sig(t$selected, 8), Other = pl_sig(t$other, 8),
                              `Gap²` = pl_sig(t$squared, 8), check.names = FALSE))),
      if (m$metric == "euclidean")
        p("Distance = √(", pl_full(sum(t$squared)), ") = ", strong(pl_full(m$distance)), ".")
      else p("Cosine distance = ½ × squared gap between unit-length score vectors = ½ × ", pl_full(sum(t$squared)), " = ", strong(pl_full(m$distance)), "."),
      p("Rank among all ", fmt(m$others), " other cells = ", strong(m$rank),
        if (m$in_list) " · inside this cell's neighbor list." else " · outside the list, so no directed link."),
      pl_directed_lesson(m, graph()),
      p("Symmetric edge = a + b − ab = ", pl_sig(m$directed), " + ", pl_sig(m$reverse), " − ", pl_sig(m$directed), " × ", pl_sig(m$reverse),
        " = ", strong(pl_full(m$union)), ". Graph entry = ", pl_full(m$graph), "."),
      div(class = "pl-line", tags$button(type = "button", class = "btn btn-sm btn-default", `data-pl-pick` = ns("gr_pick_cell"),
        `data-id` = m$b, paste("Make", m$b, "the selected cell"))),
      p(class = "small-muted", "Library call: uwot::similarity_graph(nn_method = list(idx, dist), set_op_mix_ratio = 1, local_connectivity = 1). ",
        "The app rebuilds every weight from uwot's own ρ and σ and stops if they differ by more than 10⁻⁶. Largest difference here: ",
        pl_full(graph()$uwot_difference), "."))
  })
  observeEvent(input$gr_pick_cell, {
    id <- input$gr_pick_cell$id
    if (isTRUE(id %in% graph()$ids)) { ctx$pick(barcode = id); pair(NULL) }
  })
  # The graph uses its applied PC count. The denominator is the variance before truncation.
  output$gr_variance <- renderUI({
    n <- req(graph())$settings$npcs
    f <- req(fit())
    kept <- sum(f$variance[seq_len(n)])
    p("Each bar is one PC’s variance divided by the total variance of the PCA input. The first ", n,
      " PCs in green contribute ", pl_sig(kept), " / ", pl_sig(f$total_variance), " = ",
      pl_pct(kept, f$total_variance), ". The denominator includes directions beyond the fitted PCs. ",
      "A small component can carry rare biological differences. Check which neighbors change before picking a cutoff.")
  })
  output$gr_scree <- renderPlot(pl_graph_scree(req(fit()), req(graph())$settings$npcs), res = 100)
  output$gr_summary <- renderUI({
    g <- graph()
    edges <- length(Matrix::triu(g$G)@x)
    tagList(
      p(fmt(length(g$ids)), " cells × ", g$k, " = ", strong(fmt(length(g$idx))), " directed links. ",
        pl_reverse_note(g), " The symmetric graph has ", strong(fmt(edges)), " undirected edges."),
      p(class = "small-muted", "Search: ", g$search, ". Cells with a tie at the k-th distance: ", length(g$boundary_ties),
        if (length(g$boundary_ties)) paste0(" (", paste(utils::head(g$boundary_ties, 5), collapse = ", "), if (length(g$boundary_ties) > 5) ", …" else "", ")")))
  })
  weight_hist <- renderPlot({
    g <- graph()
    graphics::par(mar = c(3.6, 3.6, 2, 1), mgp = c(2.1, .6, 0), las = 1, cex = .85)
    graphics::hist(g$G@x, breaks = 30, col = PL_SERIES[1], border = "white", main = "Symmetric edge weights",
                   xlab = "Weight (0 to 1, unitless)", ylab = "Edges, counted twice")
  })
  distance_hist <- renderPlot({
    g <- graph()
    graphics::par(mar = c(3.6, 3.6, 2, 1), mgp = c(2.1, .6, 0), las = 1, cex = .85)
    graphics::hist(g$dist, breaks = 30, col = PL_SERIES[3], border = "white", main = "Neighbor distances",
                   xlab = pl_distance_axis(g$metric), ylab = "Directed links")
    b <- ctx$barcode()
    if (isTRUE(b %in% g$ids)) graphics::abline(v = g$dist[match(b, g$ids), ], col = PL_SERIES[2], lwd = 1.5)
  })
  output$gr_hist_w <- pl_region_output(input,"gr_hist_w",ctx,weight_hist,
    function() structure(list(key=graph_key()),label="Cells joined by the selected weights"),
    function(p,event) pl_link_ids(graph(),event,FALSE))
  output$gr_hist_d <- pl_region_output(input,"gr_hist_d",ctx,distance_hist,
    function() structure(list(key=graph_key()),label="Cells with a neighbor at the selected distances"),
    function(p,event) pl_link_ids(graph(),event,TRUE))
  output$gr_scale <- renderUI({
    g <- graph(); b <- cell(); i <- match(b, g$ids)
    e <- pl_graph_edges(g, i)
    dev <- max(abs(g$weight_sums - g$target_sum))
    tagList(
      p("For ", strong(b), ": ρ = ", pl_full(g$rho[[b]]), ", σ = ", pl_full(g$sigma[[b]]), "."),
      calc_table(data.frame(Rank = e$rank, Neighbor = e$neighbor, Distance = pl_sig(e$distance, 8),
        `exp[−max(0, d − ρ)/σ]` = pl_sig(e$directed, 8), check.names = FALSE)),
      p("Sum = ", pl_full(sum(e$directed)), ". Target log2(", g$k, " + 1) = ", pl_full(g$target_sum),
        ". Largest deviation across all cells = ", pl_full(dev), ". The search is numerical. Ties and duplicate points can force more weight than the target."),
      p(class = "small-muted", "Self is placed first in uwot's input and never counted as a neighbor. A distinct cell at distance zero stays a neighbor."))
  })
  observeEvent(input$gr_lock, {
    g <- req(graph())
    baseline(list(graph = g, key = graph_key(), settings = graph_used()))
    showNotification("Graph locked as the baseline. Change one setting, then build again.", type = "message")
  })
  output$gr_compare <- renderUI({
    b <- baseline(); g <- graph()
    if (is.null(b)) return(p(class = "small-muted", "No baseline locked."))
    if (identical(b$key, graph_key())) return(p("The baseline is the current graph. Change a setting and build again."))
    s0 <- b$settings; s1 <- graph_used()
    changed <- names(s1)[!vapply(names(s1), function(k) identical(s0[[k]], s1[[k]]), logical(1))]
    if (!identical(b$graph$ids, g$ids)) {
      common <- intersect(b$graph$ids, g$ids)
      return(div(class = "pl-note", "Different cell sets. ", fmt(length(common)), " shared, ",
                 fmt(length(setdiff(b$graph$ids, g$ids))), " only in the baseline, ", fmt(length(setdiff(g$ids, b$graph$ids))),
                 " only in the current graph. Compare runs with the same QC first."))
    }
    o <- pl_link_overlap(b$graph, g)
    ch <- pl_neighbor_change(b$graph, g, cell())
    tagList(
      p("Changed: ", if (length(changed)) paste(sprintf("%s %s → %s", changed, unlist(s0[changed]), unlist(s1[changed])), collapse = ", ")
        else if (!identical(b$graph$fit_key, g$fit_key)) "the PCA fit" else "nothing"),
      p("Baseline links kept = ", strong(fmt(o$total)), " / ", fmt(o$links), " = ", strong(pl_pct(o$total, o$links)),
        ". ", fmt(o$none), " cells keep none of their baseline neighbors."),
      p(strong(cell()), " keeps ", length(ch$shared), " of ", b$graph$k, ". Jaccard = ", length(ch$shared), " / ", length(ch$union),
        " = ", pl_sig(length(ch$shared) / length(ch$union), 4), "."),
      div(class = "pl-grid",
        div(strong("Lost"), br(), pl_id_list(ch$lost, ns("gr_pick_cell"))),
        div(strong("Gained"), br(), pl_id_list(ch$gained, ns("gr_pick_cell")))),
      p(class = "small-muted", "High overlap only means the result stayed close to the baseline. It cannot show that either graph is biologically correct."))
  })
  output$gr_check <- renderUI({
    g <- graph(); b <- baseline()
    o <- if (!is.null(b) && identical(b$graph$ids, g$ids) && !identical(b$key, graph_key())) pl_link_overlap(b$graph, g)
    pl_check_box(
      "No matched benchmark. The recorded PBMC runner graph is a software regression check, not evidence about your sample.",
      if (is.null(o)) "Lock a baseline and change one setting to compare."
      else sprintf("Baseline versus current: %s of %s directed links kept (%s).", fmt(o$total), fmt(o$links), pl_pct(o$total, o$links)),
      tagList("Selected cell ", strong(ctx$barcode()), ". Its neighbor IDs are in the table above."),
      "Neighbors depend on the PC count, gene selection, scaling and k. Ties at the k-th distance are listed above.",
      "Colour the UMAP by depth and by a known marker. If neighbors track depth more than markers, revisit normalization.")
  })

  # ---- UMAP ----
  map_used <- reactiveVal(NULL)
  seeds <- reactiveVal(list())
  read_map_settings <- function(seed = NULL) {
    list(seed = pl_integer(pl_or(seed, pl_or(input$um_seed, 42)), "Seed", 0L),
         min_dist = as.numeric(pl_or(input$um_min_dist, 0.1)), spread = as.numeric(pl_or(input$um_spread, 1)),
         n_epochs = pl_integer(pl_or(input$um_epochs, 500), "Epochs"), init = pl_or(input$um_init, "spectral"))
  }
  map_key <- function(gk, s, d) if (is.null(gk)) NULL else pl_umap_key(gk, c(s, list(dims = d)))
  fit_maps <- function(s, gk = graph_key(), g = graph()) {
    if (is.null(gk)) return(showNotification("Build the neighbor graph first.", type = "warning"))
    if (is.null(g) && !reg$running(gk)) return(showNotification("Build the neighbor graph first.", type = "warning"))
    for (d in 2:3) {
      key <- map_key(gk, s, d)
      if (!is.null(g)) track(key)                          # Each dimension and alternate seed owns a different result.
      if (!is.null(g)) reg$run("pl_umap_fit", c(list(g = g, scores = fit()$scores, dims = d), s), key,
                               paste0(d, "D UMAP"), pl_job_mode(length(g$ids)))
    }
  }
  pending_maps <- reactiveVal(NULL)
  observeEvent(input$um_fit, {
    s <- tryCatch(read_map_settings(), error = function(e) { showNotification(conditionMessage(e), type = "warning"); NULL })
    req(s)
    map_used(s)
    seeds(list(s))
    fit_maps(s)
  })
  observeEvent(input$um_seed2, {
    s <- req(map_used())
    s2 <- s; s2$seed <- s$seed + length(seeds())
    seeds(c(seeds(), list(s2)))
    fit_maps(s2)
  })
  # The combined button runs each step as soon as its input exists.
  chain <- reactiveVal(FALSE)
  observeEvent(input$gr_all, {
    key <- build_graph(); req(key)
    map_used(read_map_settings()); seeds(list(map_used()))
    chain(TRUE)
  })
  observe({
    req(chain())
    g <- graph(); req(g)
    chain(FALSE)
    isolate({ fit_maps(map_used()); run_leiden(pl_or(input$cl_res, 1), pl_or(input$cl_seed, 42)) })
  })
  map2 <- reactive({ s <- map_used(); if (is.null(s)) NULL else reg$get(map_key(graph_key(), s, 2L)) })
  map3 <- reactive({ s <- map_used(); if (is.null(s)) NULL else reg$get(map_key(graph_key(), s, 3L)) })
  output$um_status <- renderUI({
    if (is.null(graph())) return(span(class = "pl-block", "Waiting for the neighbor graph · build it on the Neighbors tab."))
    s <- map_used()
    if (is.null(s)) return(span(class = "pl-tag", "No map yet for this graph."))
    keys <- c(map_key(graph_key(), s, 2L), map_key(graph_key(), s, 3L))
    if (any(vapply(keys, reg$running, logical(1)))) return(span(class = "pl-tag", "Running · optimizing coordinates in a separate R process."))
    fails <- Filter(Negate(is.null), lapply(keys, reg$failure))
    if (length(fails)) return(span(class = "pl-block", "Stopped · ", fails[[1]]$reason,
      " The graph remains available. If spectral initialization failed, choose Random under Start and refit both maps."))
    # Both dimensions are separate fits. Never claim readiness with a missing layout.
    if (is.null(map2()) || is.null(map3())) return(span(class = "pl-tag", "Fit the maps for the current graph."))
    # Each dimension has its own optimization. A failed 3D start need not affect 2D.
    retried <- vapply(list(map2(), map3()), function(u) !is.null(u$settings$initialization_warning), logical(1))
    tagList(
      span(class = "pl-tag", sprintf("Ready · seed %s · min_dist %s · spread %s · %s epochs · requested start %s · one thread",
                                     s$seed, s$min_dist, s$spread, s$n_epochs, s$init), " · ", run_label()),
      # Surface a worker's recovery in the main status even if the other dimension is selected.
      if (any(retried)) span(class = "pl-block", paste(c("2D", "3D")[retried], collapse = " and "),
        " initialization did not converge. The app discarded that attempt and reran with full SVD at the same seed. The graph and clusters stayed fixed."))
  })
  colour_choices <- reactive({
    # Separate QC measures from quantities that reflect the fitted count layer.
    ch <- c("Leiden cluster" = "cluster", "Selected gene · log" = "gene", "Total counts" = "total", "Detected genes (QC)" = "genes")
    if (!is.null(ctx$labels)) {
      l <- ctx$labels()
      if (length(l)) ch <- c(stats::setNames(paste0("label:", names(l)), paste("Cell type ·", names(l))), ch)
    }
    m <- ctx$active()$run$metrics
    if (!all(is.na(m$mt_pct))) ch <- c(ch, "Mitochondrial share (QC)" = "mt")
    if (!is.null(ctx$extra_colours)) ch <- c(ch, ctx$extra_colours())
    ch
  })
  colour_by <- function(choice, ids) {
    a <- ctx$active()
    m <- a$run$metrics
    choice <- pl_or(choice, "cluster")
    if (startsWith(choice, "label:")) {
      l <- ctx$labels()[[sub("^label:", "", choice)]]
      return(list(type = "category", values = stats::setNames(l[ids], ids), label = "Cell type"))
    }
    if (startsWith(choice, "extra:")) return(ctx$extra_value(choice, ids))
    switch(choice,
      cluster = {
        p <- part()
        if (is.null(p)) list(type = "category", values = stats::setNames(rep("Not run", length(ids)), ids), label = "Cluster")
        else list(type = "category", values = p$membership[ids], label = "Cluster")
      },
      gene = {
        g <- ctx$gene()
        if (!isTRUE(g %in% rownames(a$expr$log))) list(type = "numeric", values = stats::setNames(a$expr$totals[ids], ids), label = "Total counts")
        else list(type = "numeric", values = stats::setNames(as.numeric(a$expr$log[g, ids]), ids), label = paste(labels_of(g), "log"))
      },
      total = list(type = "numeric", values = stats::setNames(a$expr$totals[ids], ids), label = "Total counts"),
      genes = list(type = "numeric", values = stats::setNames(m$genes[match(ids, m$barcode)], ids), label = "Detected genes"),
      mt = list(type = "numeric", values = stats::setNames(m$mt_pct[match(ids, m$barcode)], ids), label = "MT share %"))
  }
  # A completed job changes the registry. Replacing this DOM on each update
  # would recreate both plots and silently reset the 2D/3D and ring controls.
  maps_ready <- reactiveVal(FALSE)
  # Publish only readiness transitions. A second seed should leave the controls in place.
  observe(maps_ready(!is.null(map2())))
  # Refresh the menu without rebuilding the canvases or resetting camera state.
  observeEvent(colour_choices(), {
    # There is no selector to update before the first map exists.
    if (!isTRUE(maps_ready())) return()
    # Re-read the labels available for the current fit.
    ch <- colour_choices()
    # Keep the existing choice when valid and otherwise fall back to cluster colors.
    sel <- if (isTRUE(input$um_colour %in% ch)) input$um_colour else "cluster"
    # Update just this input so the 2D or 3D setting is preserved.
    updateSelectInput(session, "um_colour", choices = ch, selected = sel)
  }, ignoreInit = TRUE)
  output$um_depth <- renderUI({
    if (identical(input$um_colour,"total")) pl_depth_key(ctx$active(),ctx$barcode())
  })
  output$um_body <- renderUI({
    if (!maps_ready()) return(NULL)
    tagList(
      div(class = "pl-card",
        div(class = "pl-line",
          radioButtons(ns("um_dims"), NULL, c("2D" = "2", "3D" = "3"), inline = TRUE),
          # Read the initial choices without making layout rendering depend on future color changes.
          selectInput(ns("um_colour"), "Colour by", isolate(colour_choices()), selected = isolate(pl_or(input$um_colour, "cluster")), width = "220px"),
          checkboxInput(ns("um_rings"), "Ring the graph neighbors", TRUE)),
        uiOutput(ns("um_depth")),
        uiOutput(ns("um_clusters")),
        p(class = "small-muted", "Each dot is the same cell in both views. PCA axes show scores for gene patterns. UMAP axes give positions on a map. ",
          "Look for the circled matches near the selected cell. Changing colour or hiding circles leaves the matches fixed."),
        div(class = "pl-grid",
          # Leave room for the toolbar, a wrapped cluster legend and all three axes.
          div(h5(class = "pl-sub", "A · PCA scores"), pl_map_output(ns, "um_pca", "490px")),
          div(h5(class = "pl-sub", "B · UMAP coordinates"), pl_map_output(ns, "um_map", "490px"))),
        uiOutput(ns("um_webgl_note")),
        p(class = "small-muted", "Click a dot to inspect one cell. In 2D, choose Box Select or Lasso Select in the plot toolbar and drag around the cells. ",
          "Other cells fade in both plots. The buttons above the tabs let you save, compare or analyze the selection. In 3D, drag to rotate or use the cluster list to select cells."),
        uiOutput(ns("um_focus"))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Graph neighbors versus nearby map points"),
        uiOutput(ns("um_overlap")),
        DT::DTOutput(ns("um_rows")),
        pl_math(ns("um_math"), "Show the math · map distance and overlap",
          # Send one initial ID so the browser reports binding before the server sends its search URL.
          # Use any first alternative if the global selection is temporarily outside the retained set.
          selectizeInput(ns("um_partner"), "Compare with another retained cell",
            choices = isolate(if (isTRUE(ctx$barcode() %in% graph()$ids)) partner() else graph()$ids[1L])),
          uiOutput(ns("um_calc")), actionButton(ns("um_pair_open"), "Inspect this pair in Neighbors")),
        p(class = "small-muted", "Read left to right from no matches kept (0) to all kept (1). Each blue bar counts cells with that fraction of matching IDs. The orange line marks your cell. Drag over low fractions to highlight cells whose neighbors look different on this map. Check their original neighbors before interpreting separation."),
        div(class = "pl-grid", plotOutput(ns("um_hist"), height = 210, brush=pl_brush(ns,"um_hist","x")), uiOutput(ns("um_seeds")))),
      pl_math(ns("um_opt"), "Optimizer settings and what each control changes", uiOutput(ns("um_settings"))),
      uiOutput(ns("um_check")))
  })
  dims <- reactive(if (identical(input$um_dims, "3")) 3L else 2L)
  current_map <- reactive(if (dims() == 3L) req(map3()) else req(map2()))
  webgl <- reactive(!identical(input$um_webgl, FALSE))
  pca_coords <- reactive({
    f <- fit(); d <- min(dims(), ncol(f$scores))
    f$scores[graph()$ids, seq_len(d), drop = FALSE]
  })
  rings <- reactive({
    g <- graph(); b <- ctx$barcode()
    if (!isTRUE(input$um_rings) || !isTRUE(b %in% g$ids)) return(NULL)
    g$ids[g$idx[match(b, g$ids), ]]
  })
  map_frame <- function(coords, title) {
    ids <- rownames(coords)
    if (ncol(coords) == 3 && !webgl()) coords <- coords[, 1:2, drop = FALSE]
    list(coords = coords, colour = colour_by(input$um_colour, ids), title = title)
  }
  render_map <- function(id, frame_fn) {
    if (has_plotly) {
      output[[id]] <- plotly::renderPlotly({
        f <- frame_fn()
        pl_map_figure(f$coords, f$colour, ns("map"), graph_key(), highlight = ctx$barcode(), rings = rings(),
                      set = ctx$focus()$ids, webgl_input = ns("um_webgl"),
                      # Only a new coordinate fit should reset the camera for this plot.
                      view_key = if (id == "um_map") map_key(graph_key(), map_used(), dims()) else fit_key())
      })
    } else {
      output[[id]] <- renderPlot({ f <- frame_fn(); pl_map_base(f$coords, f$colour, ctx$barcode()) })
      observeEvent(input[[paste0(id, "_click")]], {
        f <- frame_fn()
        # A one-PC view uses a constant display ordinate, never an invented PC2.
        xy <- data.frame(id = rownames(f$coords), x = f$coords[, 1], y = if (ncol(f$coords) > 1) f$coords[, 2] else 0)
        hit <- nearPoints(xy, input[[paste0(id, "_click")]], xvar = "x", yvar = "y", maxpoints = 1)
        if (nrow(hit)) ctx$pick(barcode = hit$id[1])
      })
    }
  }
  render_map("um_pca", function() map_frame(pca_coords(), NULL))
  render_map("um_map", function() map_frame(current_map()$coords, NULL))
  output$um_webgl_note <- renderUI({
    if (dims() == 3L && !webgl())
      div(class = "pl-note", "3D needs WebGL, which this browser does not offer. Showing the first two of the three fitted coordinates. Overlaps below still use all three.")
  })
  observeEvent(input$map_pick, {
    ev <- input$map_pick
    req(identical(ev$run, graph_key()))
    if (length(ev$ids)) {
      ids <- intersect(unlist(ev$ids), graph()$ids)
      if (length(ids)) ctx$set_focus(ids, sprintf("%s cells selected on the map", fmt(length(ids))), "map")
    } else if (isTRUE(ev$id %in% graph()$ids)) ctx$pick(barcode = ev$id)
  })
  output$um_focus <- renderUI({
    f <- ctx$focus()
    if (!length(f$ids)) return(NULL)
    div(class = "pl-note", strong(f$label), " · ", fmt(length(f$ids)), " cells highlighted in every map. ",
        actionLink(ns("um_clear"), "Clear highlight"))
  })
  observeEvent(input$um_clear, ctx$set_focus(NULL))
  local_rows <- reactive(pl_map_neighbors(graph(), current_map(), cell()))
  output$um_overlap <- renderUI({
    u <- current_map(); x <- local_rows(); g <- graph()
    tot <- sum(u$shared); links <- length(g$idx)
    tagList(
      # Use the current graph and map lists, including any reduction in k for a small dataset.
      p(strong(cell()), " · ", sprintf("Of this cell’s %d closest matches before drawing the map, %d are also among its %d closest dots on the %dD map.",
                                      g$k, x$shared, g$k, u$dims),
        " Local overlap = ", x$shared, " / ", g$k, " = ",
        pl_value(x$shared / g$k, "Share of graph neighbors kept nearby in the map", ns("um_math"), digits = 4), "."),
      p("The table lists graph neighbors found using ", g$settings$npcs, " PCs. A nearby dot alone cannot confirm cell type."),
      p("Across all cells: ", fmt(tot), " / ", fmt(links), " links = ", strong(pl_pct(tot, links)), ". ",
        "Cells with no neighbors in common = ", fmt(sum(u$shared == 0)), ". This is one fit. Compare seeds below before generalizing."))
  })
  output$um_rows <- DT::renderDT({
    x <- local_rows()$graph
    df <- data.frame(Neighbor = x$neighbor, `PC rank` = x$rank, `PC distance` = x$distance, Weight = x$weight,
                     `Map distance` = x$map_distance, `Map rank` = x$map_rank, `In map top k` = ifelse(x$in_map, "Yes", "No"),
                     check.names = FALSE)
    pl_dt(df, ns("um_row_pick"), graph_key(), "barcode", page = 8, digits = c(3, 4, 5))
  })
  observeEvent(input$um_row_pick, {
    ev <- input$um_row_pick
    req(identical(ev$run, graph_key()), ev$id %in% graph()$ids)
    pair(ev$id)
    updateTabsetPanel(session, "pill", selected = "Neighbors")
  })
  # Let a user inspect even a map-only neighbor. Search by barcode without rebuilding the plot widgets.
  # Ignore later search selections. Only binding, a new graph or a new source cell needs a list.
  partner_ready <- reactiveVal(FALSE)
  observe({
    # Selectize clears its value briefly while replacing options. Only removing the map unbinds it.
    if (!maps_ready()) partner_ready(FALSE)
    else if (isTruthy(input$um_partner)) partner_ready(TRUE)
  })
  observeEvent(list(partner_ready(), graph_key(), cell()), {
    req(partner_ready(), maps_ready())
    ids <- setdiff(graph()$ids, cell())
    previous <- input$um_partner
    selected <- if (isTRUE(previous %in% ids)) previous else partner()
    updateSelectizeInput(session, "um_partner", choices = ids, selected = selected, server = TRUE)
  })
  compared <- reactive({
    id <- input$um_partner
    if (isTRUE(id %in% graph()$ids) && id != cell()) id else partner()
  })
  output$um_calc <- renderUI({
    g <- graph()
    u <- current_map()
    m <- pl_pair_lesson(g, fit()$scores, cell(), compared(), u)
    pl_map_lesson(g, u, m, local_rows())
  })
  observeEvent(input$um_pair_open, {
    req(maps_ready())
    pair(compared())                                           # Reuse both exact IDs for the high-dimensional gaps.
    updateTabsetPanel(session, "pill", selected = "Neighbors")
  })
  overlap_hist <- renderPlot({
    u <- current_map(); g <- graph()
    graphics::par(mar = c(3.6, 3.6, 2, 1), mgp = c(2.1, .6, 0), las = 1, cex = .85)
    graphics::hist(u$shared / g$k, breaks = seq(-0.5, g$k + 0.5) / g$k, col = PL_SERIES[1], border = "white",
                   main = sprintf("Local overlap across %s cells", fmt(length(u$ids))), xlab = "Shared IDs / k", ylab = "Cells")
    b <- ctx$barcode()
    if (isTRUE(b %in% g$ids)) graphics::abline(v = u$shared[[b]] / g$k, col = PL_SERIES[2], lwd = 2)
  })
  output$um_hist <- pl_region_output(input,"um_hist",ctx,overlap_hist,function() {
    u <- current_map()
    pl_region_points(u$ids,u$shared[u$ids]/graph()$k,label=paste0(dims(),"D UMAP neighbor overlap"))
  })
  output$um_seeds <- renderUI({
    g <- graph(); s <- seeds()
    rows <- list()
    for (si in s) for (d in 2:3) {
      u <- reg$get(map_key(graph_key(), si, d))
      if (is.null(u)) next
      rows[[length(rows) + 1]] <- data.frame(Map = paste0(d, "D"), Seed = si$seed, min_dist = si$min_dist,
        `Links kept` = sprintf("%s / %s", fmt(sum(u$shared)), fmt(length(g$idx))), Percent = pl_pct(sum(u$shared), length(g$idx)),
        `Cells with none` = sum(u$shared == 0), check.names = FALSE)
    }
    if (!length(rows)) return(NULL)
    tagList(h5(class = "pl-sub", "Same graph, different layouts"), calc_table(do.call(rbind, rows)),
            p(class = "small-muted", "Each row is a separate optimization of the same saved graph. Neighbor IDs and clusters stay fixed. Differences come from the layout alone."))
  })
  output$um_settings <- renderUI({
    u <- current_map(); s <- u$settings
    tagList(
      tags$ul(
        tags$li(strong("Graph settings"), " (Neighbors tab): PCs ", graph()$settings$npcs, ", k ", graph()$k, ", ", graph()$metric, ". Changing them builds a new graph."),
        tags$li(strong("Layout settings"), ": seed ", s$seed, ", min_dist ", s$min_dist, ", spread ", s$spread, ", epochs ", s$n_epochs,
                ", requested start ", s$init, ". These redraw the same graph."),
        # Explain the recorded retry without implying that the main PCA fit was replaced.
        if (!is.null(s$initialization_warning)) tags$li(strong("Initialization retry. "),
          "The first solver could not reliably approximate the starting coordinates. Full singular value decomposition (SVD) used all selected PC columns to initialize this map."),
        # uwot returns coordinates but does not certify which initialization actually completed.
        if (identical(s$init, "spectral")) tags$li("With a disconnected graph, uwot can use scaled PCA instead of spectral initialization. If the eigensolver fails, it can use a random start."),
        tags$li(strong("Curve"), ": uwot turns min_dist and spread into 1 / (1 + a d^(2b)) with a = ", pl_full(u$ab[1]), ", b = ", pl_full(u$ab[2]), "."),
        tags$li(strong("Pruning for layout only"), ": edges below max weight / epochs = ", pl_full(u$prune_cut), " are skipped during optimization. ",
                fmt(u$pruned), " of ", fmt(u$edges), " undirected edges. The saved graph and clusters keep them."),
        tags$li(strong("Camera"), ": rotation, zoom and pan change the view only. They never refit.")),
      tags$pre(sprintf("uwot::umap(pcs[, 1:%d], nn_method = list(idx = cbind(self, neighbors), dist = cbind(0, distances)),\n  n_neighbors = %d, n_components = %d, init = \"%s\", pca_method = \"%s\", n_epochs = %d, min_dist = %s, spread = %s,\n  seed = %d, n_threads = 1, n_sgd_threads = 1)  # uwot %s",
        graph()$settings$npcs, graph()$k + 1L, u$dims, s$init, s$pca_method, s$n_epochs, s$min_dist, s$spread, s$seed, u$versions[["uwot"]])))
  })
  output$um_check <- renderUI({
    u <- current_map(); g <- graph()
    pl_check_box(
      "No matched benchmark. Published UMAP studies use other data. They describe distortion in general, not in this sample.",
      sprintf("Graph (baseline) versus %dD map: %s of %s links kept nearby (%s). The rest are distorted in the drawing.",
              u$dims, fmt(sum(u$shared)), fmt(length(g$idx)), pl_pct(sum(u$shared), length(g$idx))),
      tagList("Selected cell ", strong(ctx$barcode()), " · its rows are in the table above."),
      "A single seed is one draw. Fit the next seed to see how much the layout alone moves.",
      "Before reading an island as a population, check its cell count, a marker dot plot and its graph neighbors.")
  })

  # ---- Clusters ----
  parts <- reactiveVal(list())
  active_part <- reactiveVal(NULL)
  run_leiden <- function(res, seed) {
    g <- graph(); gk <- graph_key()
    if (is.null(g)) return(showNotification("Build the neighbor graph first.", type = "warning"))
    s <- list(resolution = as.numeric(res), seed = pl_integer(seed, "Seed", 0L), n_iterations = 2L)
    key <- pl_partition_key(gk, s)
    track(key)                                              # Include the full resolution grid in cleanup.
    reg$run("pl_leiden", list(g = g, resolution = s$resolution, seed = s$seed), key, "Leiden", "inline")
    p <- parts()
    if (!key %in% names(p)) { p[[key]] <- c(s, list(graph = gk)); parts(p) }
    active_part(key)
  }
  observeEvent(input$cl_run, run_leiden(pl_or(input$cl_res, 1), pl_or(input$cl_seed, 42)))
  observeEvent(input$cl_grid, for (r in c(0.25, 0.5, 1)) run_leiden(r, pl_or(input$cl_seed, 42)))
  # Only partitions of the current graph are shown or carried forward.
  current_parts <- reactive({
    p <- parts(); gk <- graph_key()
    if (!length(p)) return(list())
    p[vapply(p, function(x) identical(x$graph, gk), logical(1))]
  })
  part <- reactive({
    k <- active_part()
    if (is.null(k) || !k %in% names(current_parts())) return(NULL)
    reg$get(k)
  })
  part_label <- function(key) {
    s <- parts()[[key]]
    p <- reg$get(key)
    sprintf("Resolution %s · seed %s · %s groups", s$resolution, s$seed, if (is.null(p)) "?" else length(p$sizes))
  }
  # Select the recorded membership, including any cells overlapping on the screen.
  # Each menu value includes the partition key so a late click cannot select a new C1.
  cluster_menu <- reactive({
    p <- part()
    if (is.null(p)) return(NULL)
    n <- table(as.character(p$membership))
    ids <- names(n)
    ids <- ids[order(suppressWarnings(as.integer(sub("^C","",ids))),ids)]
    data.frame(cluster=ids,value=paste0(active_part(),"/",ids),
               label=paste(ids,"·",as.integer(n[ids]),"cells"))
  })
  output$um_clusters <- renderUI({
    tab <- cluster_menu()
    if (is.null(tab)) return(NULL)
    div(class="pl-line",
        selectizeInput(ns("um_groups"),"Select whole Leiden clusters",setNames(tab$value,tab$label),
                       multiple=TRUE,options=list(placeholder="Choose one or more clusters")),
        actionButton(ns("um_highlight"),"Highlight clusters"))
  })
  observeEvent(input$um_highlight,{
    tab <- cluster_menu()
    selected <- input$um_groups
    if (!length(selected) || !all(selected %in% tab$value))
      return(showNotification("Choose clusters from the current list.",type="message"))
    chosen <- tab$cluster[tab$value %in% selected]
    labels <- part()$membership
    ctx$set_focus(names(labels)[labels %in% chosen],
      paste("Leiden",paste(chosen,collapse=", "),"·",part_label(active_part())),"cluster")
  })
  output$cl_status <- renderUI({
    if (is.null(graph())) return(span(class = "pl-block", "Waiting for the neighbor graph · build it on the Neighbors tab."))
    # Report a failed fit rather than treating it as a partition that was never requested.
    if (isTRUE(active_part() %in% names(current_parts()))) {
      failure <- reg$failure(active_part())
      if (!is.null(failure)) return(span(class = "pl-block", "Leiden stopped · ", failure$reason))
    }
    p <- part()
    if (is.null(p)) return(span(class = "pl-tag", "No partition of the current graph yet."))
    span(class = "pl-tag", sprintf("Carried forward · %s · modularity %s · %s", part_label(active_part()), pl_sig(p$quality, 5), p$backend), " · ", run_label())
  })
  output$cl_body <- renderUI({
    if (is.null(part())) return(NULL)
    cp <- current_parts()
    ch <- stats::setNames(names(cp), vapply(names(cp), part_label, character(1)))
    tagList(
      div(class = "pl-card",
        div(class = "pl-line",
          selectInput(ns("cl_active"), "Partition carried forward to cell typing", ch, selected = active_part(), width = "330px")),
        div(class = "pl-grid",
          div(h5(class = "pl-sub", "Group sizes"), p(class = "small-muted", "Click a row to highlight its cells everywhere."), DT::DTOutput(ns("cl_sizes"))),
          div(h5(class = "pl-sub", "On the current map"), pl_map_output(ns, "cl_map", "330px")))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Compare two partitions by shared cell IDs"),
        div(class = "pl-line",
          selectInput(ns("cl_a"), "A", ch, selected = isolate(pl_or(input$cl_a, names(cp)[1])), width = "290px"),
          selectInput(ns("cl_b"), "B", ch, selected = isolate(pl_or(input$cl_b, active_part())), width = "290px")),
        uiOutput(ns("cl_compare"))),
      div(class = "pl-card",
        h4(class = "pl-sub", "Exploratory marker ranking"),
        uiOutput(ns("cl_marker_head")),
        DT::DTOutput(ns("cl_markers")),
        pl_math(ns("cl_marker_math"), "Show the math · one gene's ranking", uiOutput(ns("cl_marker_calc")))),
      uiOutput(ns("cl_check")))
  })
  observeEvent(input$cl_active, if (isTRUE(input$cl_active %in% names(current_parts()))) active_part(input$cl_active))
  sizes <- reactive({
    p <- part(); a <- ctx$active(); ids <- names(p$membership)
    tot <- a$expr$totals[ids]
    m <- a$run$metrics
    det <- m$genes[match(ids, m$barcode)]
    lv <- names(p$sizes)
    data.frame(Cluster = lv, Cells = as.integer(p$sizes), Share = sprintf("%.1f%%", 100 * as.integer(p$sizes) / length(ids)),
      `Median total` = vapply(lv, function(h) stats::median(tot[p$membership == h]), numeric(1)),
      `Median genes (QC)` = vapply(lv, function(h) stats::median(det[p$membership == h]), numeric(1)), check.names = FALSE)
  })
  output$cl_sizes <- DT::renderDT(pl_dt(sizes(), ns("cl_size_pick"), active_part(), "cluster", page = 12))
  chosen_cluster <- reactiveVal(NULL)
  observeEvent(input$cl_size_pick, {
    ev <- input$cl_size_pick; p <- part()
    req(identical(ev$run, active_part()), ev$id %in% names(p$sizes))
    chosen_cluster(ev$id)
    ctx$set_focus(names(p$membership)[p$membership == ev$id], sprintf("Cluster %s (%s)", ev$id, part_label(active_part())), "cluster")
  })
  if (has_plotly) {
    output$cl_map <- plotly::renderPlotly({
      u <- req(map2()); p <- part()
      pl_map_figure(u$coords, list(type = "category", values = p$membership, label = "Cluster"), ns("map"), graph_key(),
                    highlight = ctx$barcode(), set = ctx$focus()$ids)
    })
  } else {
    output$cl_map <- renderPlot({ u <- req(map2()); pl_map_base(u$coords, list(type = "category", values = part()$membership), ctx$barcode()) })
  }
  # Select boxes can briefly report a previous graph's keys after switching analyses.
  comparable <- reactive({
    keys <- names(current_parts())
    isTRUE(input$cl_a %in% keys) && isTRUE(input$cl_b %in% keys)
  })
  output$cl_compare <- renderUI({
    req(comparable())                                       # Never label an old table with the new graph's name.
    a <- reg$get(input$cl_a); b <- reg$get(input$cl_b)
    req(a, b)
    if (identical(input$cl_a, input$cl_b)) return(p(class = "small-muted", "Choose two different partitions."))
    cmp <- pl_partition_compare(a$membership, b$membership)
    tab <- cmp$table
    j <- cmp$jaccard
    cell_btn <- function(r, c) {
      n <- tab[r, c]
      if (!n) return(tags$td(class = "pl-zero", "·"))
      tags$td(tags$button(type = "button", class = "pl-cellbtn", `data-pl-pick` = ns("cl_cross_pick"),
        `data-id` = paste(rownames(tab)[r], colnames(tab)[c], sep = "\t"),
        style = sprintf("background:rgba(42,120,214,%.3f)", 0.08 + 0.7 * j[r, c]),
        title = sprintf("%s ∩ %s: %d shared cells. Overlap %d / %d = %.3f", rownames(tab)[r], colnames(tab)[c], n, n,
                        sum(tab[r, ]) + sum(tab[, c]) - n, j[r, c]), n))
    }
    b_cell <- ctx$barcode()
    ga <- a$membership[[b_cell]]; gb <- b$membership[[b_cell]]
    ov <- if (!is.null(ga) && !is.null(gb)) pl_group_overlap(names(a$membership)[a$membership == ga], names(b$membership)[b$membership == gb])
    tagList(
      p(strong(if (cmp$renaming_only) "Same groups, different names." else
               sprintf("%d groups in A, %d in B.", nrow(tab), ncol(tab))),
        if (length(cmp$splits)) paste0(" A groups split in B: ", paste(cmp$splits, collapse = ", "), "."),
        if (length(cmp$merges)) paste0(" B groups that merge several A groups: ", paste(cmp$merges, collapse = ", "), "."),
        if (length(cmp$only_a) + length(cmp$only_b)) sprintf(" %d cells only in A, %d only in B.", length(cmp$only_a), length(cmp$only_b))),
      div(class = "pl-overflow", tags$table(class = "calc pl-cross",
        tags$thead(tags$tr(tags$th("A \\ B"), lapply(colnames(tab), tags$th))),
        tags$tbody(lapply(seq_len(nrow(tab)), function(r) tags$tr(tags$th(rownames(tab)[r]), lapply(seq_len(ncol(tab)), function(c) cell_btn(r, c))))))),
      p(class = "small-muted", "Each number is a count of shared cell IDs. Shade = overlap = shared / cells in either group. Click a count to highlight those cells."),
      if (!is.null(ov)) p("Selected cell ", strong(b_cell), " is in A ", ga, " and B ", gb, ". Overlap = ", ov$shared, " / ", ov$union, " = ",
                          strong(pl_sig(ov$overlap, 4)), "."))
  })
  observeEvent(input$cl_cross_pick, {
    req(comparable())                                       # Ignore clicks while the new partitions load.
    x <- strsplit(input$cl_cross_pick$id, "\t", fixed = TRUE)[[1]]
    a <- reg$get(input$cl_a); b <- reg$get(input$cl_b)
    req(a, b, length(x) == 2)
    ids <- intersect(names(a$membership)[a$membership == x[1]], names(b$membership)[b$membership == x[2]])
    ctx$set_focus(ids, sprintf("A %s ∩ B %s", x[1], x[2]), "crosstab")
  })
  marker_group <- reactive({
    p <- part()
    cl <- chosen_cluster()
    if (!isTRUE(cl %in% names(p$sizes))) cl <- p$membership[[pl_or(intersect(ctx$barcode(), names(p$membership)), names(p$membership)[1])]]
    cl
  })
  markers <- reactive({
    p <- req(part())
    cl <- marker_group()
    a <- req(ctx$active())                                  # Read counts and log expression from one consistent snapshot.
    ids <- names(p$membership)[p$membership == cl]
    validate(need(length(ids) < length(p$membership), "Only one group. Increase the resolution to compare groups."))
    # Rank a nonnegative expression layer even if signed residuals generated the graph.
    m <- pl_markers(a$expr$log[, names(p$membership), drop = FALSE], ids)
    rest <- setdiff(names(p$membership), ids)               # Restrict both groups to the same retained cohort.
    detection <- function(counts, cells) {
      # Align by immutable feature IDs and barcodes before counting positive observations.
      unname(Matrix::rowMeans(counts[m$gene, cells, drop = FALSE] > 0))
    }
    m$observed_group <- detection(a$run$raw, ids)           # Imported counts define observed detection.
    m$observed_rest <- detection(a$run$raw, rest)
    if (identical(a$run$settings$artifact$layer, "corrected")) {
      # An ambient correction produces estimates. Never relabel these as imported counts.
      m$estimated_group <- detection(a$expr$counts, ids)
      m$estimated_rest <- detection(a$expr$counts, rest)
    }
    m$name <- labels_of(m$gene)
    m
  })
  output$cl_marker_head <- renderUI({
    m <- markers(); g <- attr(m, "groups")
    p("Group ", strong(marker_group()), " (", fmt(g[["group"]]), " cells) versus all other retained cells (", fmt(g[["rest"]]),
      "). Wilcoxon rank-sum on library-size log1p expression at target ", pl_sig(ctx$active()$expr$target),
      ", including zeros. The PCA input is shown in the run label above. ",
      "Observed detection uses positive imported counts. ",
      if (!is.null(m$estimated_group)) "Log expression uses corrected counts. Estimated detection is shown separately. ",
      span(class = "pl-block", "Exploratory: "), "these cells helped define the groups, so p-values are too small. Rank only. ",
      "Click a gene to select it everywhere. Click a cluster in the size table to change the group.")
  })
  output$cl_markers <- DT::renderDT({
    m <- utils::head(markers(), 200)
    df <- data.frame(ID = m$gene, Gene = m$name, `Observed in group` = m$observed_group, `Observed elsewhere` = m$observed_rest,
                     `Mean log in group` = m$mean_group, `Mean log elsewhere` = m$mean_rest, AUC = m$auc, `BH-adjusted p` = m$p_bh,
                     check.names = FALSE)
    if (!is.null(m$estimated_group)) {                      # Add separate columns only when a correction was applied.
      df[["Estimated in group"]] <- m$estimated_group
      df[["Estimated elsewhere"]] <- m$estimated_rest
    }
    pl_dt(df, ns("cl_marker_pick"), active_part(), "gene", page = 8, digits = 3:ncol(df))
  })
  observeEvent(input$cl_marker_pick, {
    ev <- input$cl_marker_pick
    req(identical(ev$run, active_part()), ev$id %in% rownames(ctx$active()$expr$log))
    ctx$pick(gene = ev$id)
  })
  output$cl_marker_calc <- renderUI({
    m <- markers(); g <- ctx$gene()
    # An untested gene has no rank. Never replace it with the first marker.
    req(isTRUE(g %in% rownames(ctx$active()$expr$log)))
    if (!g %in% m$gene)
      return(p(strong(labels_of(g)), " (", g, ") was not tested. It has no positive counts in either group on this layer. Select a gene from the marker table."))
    row <- m[match(g, m$gene), ]
    n <- attr(m, "groups")
    tagList(
      p(strong(row$name), " (", row$gene, ") · group ", marker_group(), "."),
      p("Observed detection in group = cells with imported count above zero / cells in group = ",
        round(row$observed_group * n[["group"]]), " / ", n[["group"]], " = ", pl_full(row$observed_group), "."),
      if (!is.null(row$estimated_group)) p("Estimated detection after correction = cells with positive corrected count / cells in group = ",
        round(row$estimated_group * n[["group"]]), " / ", n[["group"]], " = ", pl_full(row$estimated_group), "."),
      p("Mean log in group over all ", n[["group"]], " cells including zeros = ", pl_full(row$mean_group), ". Elsewhere = ", pl_full(row$mean_rest), "."),
      p("Rank all ", n[["group"]] + n[["rest"]], " values together, zeros sharing one tied rank. U = sum of group ranks − n₁(n₁ + 1)/2 = ",
        pl_full(row$U), ". AUC = U / (n₁ n₂) = ", pl_full(row$U), " / (", n[["group"]], " × ", n[["rest"]], ") = ", pl_full(row$auc), "."),
      p("z with tie and continuity corrections = ", pl_full(row$z), ". Two-sided p = ", pl_full(row$p), ". Benjamini–Hochberg across ",
        fmt(nrow(m)), " tested genes = ", pl_full(row$p_bh), ". ", fmt(n[["untested"]]), " genes with no counts in either group were not tested."),
      p(class = "small-muted",
        if (row$z == 0 && length(unique(as.numeric(ctx$active()$expr$log[g, ]))) == 1L)
          "All values are identical. The rank variance is zero, so z = 0 and p = 1 are a neutral convention."
        else "The calculation uses the tie and continuity corrections in stats::wilcox.test(exact = FALSE, correct = TRUE).",
        " The same cells defined the clusters, so treat this as a ranking."))
  })
  output$cl_check <- renderUI({
    p <- part(); cp <- current_parts()
    other <- setdiff(names(cp), active_part())
    msg <- if (length(other)) {
      cmp <- pl_partition_compare(reg$get(other[1])$membership, p$membership)
      sprintf("Versus %s: %s. %d splits, %d merges.", part_label(other[1]),
              if (cmp$renaming_only) "same groups under new names" else "different groups", length(cmp$splits), length(cmp$merges))
    } else "Run another resolution or seed to compare."
    pl_check_box(
      "No matched benchmark. Cluster count has no correct value without independent labels.",
      msg,
      tagList("Cells moving between groups are listed by clicking a count in the comparison table."),
      "Leiden results depend on resolution and seed. Two runs with the same settings and graph agree exactly.",
      "Check that each group has a coherent marker set and is not driven by depth or mitochondrial share. Then open Cell typing.")
  })

  # Remember applied results by graph key, including alternate map seeds and Leiden resolutions.
  # Artifact adoption clears the session registry, so keep completed objects in the checkpoint.
  checkpoint <- function() {
    g <- graph()                                             # Retain the exact ordered neighbors and edge weights.
    key <- graph_key()                                       # Tie every dependent result to this reference only.
    partitions <- current_parts()                            # Leave other graphs' Leiden keys out of this snapshot.
    selected <- active_part()                                # The displayed partition determines the next seed and resolution.
    if (!isTRUE(selected %in% names(partitions))) selected <- NULL
    keys <- names(partitions)
    for (s in seeds()) {                                     # Preserve the independent 2D and 3D fits for each applied seed.
      keys <- c(keys, map_key(key, s, 2L), map_key(key, s, 3L))
    }
    cached <- stats::setNames(lapply(keys, reg$get), keys)  # Save results only, never worker handles or pending requests.
    list(graph = g, key = key, settings = graph_used(), baseline = baseline(), pair = pair(),
         map = map_used(), seeds = seeds(), parts = partitions, active = selected,
         cluster = chosen_cluster(), owned = owned(), results = Filter(Negate(is.null), cached))
  }

  # Reflect the applied settings in the sidebar without firing a build or fitting a new model.
  show_settings <- function(g, map, partition) {
    if (!is.null(g)) {
      updateNumericInput(session, "gr_npcs", value = g$npcs) # Number of PCs actually used to search for neighbors.
      updateNumericInput(session, "gr_k", value = g$k)       # Keep requested k even if the small cohort capped it.
      updateSelectInput(session, "gr_metric", selected = g$metric)
    }
    if (!is.null(map)) {
      updateNumericInput(session, "um_seed", value = map$seed)
      updateNumericInput(session, "um_min_dist", value = map$min_dist)
      updateNumericInput(session, "um_spread", value = map$spread)
      updateSelectInput(session, "um_init", selected = map$init)
      updateNumericInput(session, "um_epochs", value = map$n_epochs)
    }
    if (!is.null(partition)) {
      updateNumericInput(session, "cl_res", value = partition$resolution)
      updateNumericInput(session, "cl_seed", value = partition$seed)
    }
  }

  # Return to a saved run without rebuilding its graph or refitting the maps and groups.
  restore <- function(saved) {
    if (!is.null(saved$graph)) {
      # Never attach an old set of neighbors to a different fit with the same barcodes.
      stopifnot(identical(saved$graph$fit_key, fit_key()),
                identical(saved$key, pl_graph_key(fit_key(), saved$settings)))
      reg$put(saved$key, saved$graph)                        # Restore the exact sparse weights, including asymmetric edges.
      for (key in names(saved$results)) reg$put(key, saved$results[[key]])
    }
    # A popped trial may still be optimizing maps. Cancel those workers and evict its results and failures.
    for (key in setdiff(owned(), saved$owned)) reg$discard(key)
    owned(saved$owned)                                      # A second return must still know which ancestors to retain.
    chain(FALSE)                                             # Cancel any request to run subsequent steps on another graph.
    graph_used(saved$settings)
    baseline(saved$baseline)                                # Restore the comparison the researcher previously locked.
    pair(saved$pair)                                        # Restore the previously inspected edge.
    map_used(saved$map)
    seeds(saved$seeds)
    parts(saved$parts)
    active_part(saved$active)                               # Only stored partition keys may become active.
    chosen_cluster(saved$cluster)
    prior <- if (!is.null(saved$active)) saved$parts[[saved$active]]
    show_settings(saved$settings, saved$map, prior)
  }

  # Install the exact preview graph after the controller has switched the active PCA.
  use_preview <- function(g, key, saved) {
    stopifnot(identical(key, fit_key()), identical(g$ids, rownames(fit()$scores)),
              g$settings$npcs <= ncol(fit()$scores))       # Check that each graph row maps to this fitted cell.
    g$fit_key <- key                                        # Rebind provenance only. Do not recompute indices or weights.
    gk <- pl_graph_key(key, g$settings)
    track(gk)                                               # Include the preview's graph even though it needs no worker.
    reg$put(gk, g)
    chain(FALSE)                                            # Suppress an old combined-button request during the switch.
    graph_used(g$settings)
    pair(NULL)                                              # Inspect neighbors on the newly adopted graph.
    baseline(list(graph = saved$graph, key = saved$key, settings = saved$settings))
    parts(list())                                           # Old cluster names cannot describe a new partition.
    active_part(NULL)
    chosen_cluster(NULL)
    # Inherit the applied settings. Ignore unsubmitted values in the browser controls.
    # A new 3D spectral map can fall back to PCA initialization. Fewer than
    # three graph PCs cannot supply it. Never replace an applied map setting.
    initial <- if (g$settings$npcs < 3L) "random" else "spectral"
    s <- pl_or(saved$map, list(seed = 42L, min_dist = 0.1, spread = 1, n_epochs = 500L, init = initial))
    if (is.null(saved$map) && initial == "random")
      showNotification("With fewer than three graph PCs, new UMAP views use the seeded Random start. The graph stays fixed.",type="message")
    previous <- if (!is.null(saved$active)) saved$parts[[saved$active]]
    partition <- pl_or(previous, list(resolution = 1, seed = 42L))
    map_used(s)
    seeds(list(s))                                          # Alternate-seed comparisons belong to the previous graph.
    show_settings(g$settings, s, partition)
    fit_maps(s, gk, g)                                      # Independently fit 2D and 3D using this graph's weighted edges.
    run_leiden(partition$resolution, partition$seed)         # Leiden takes the graph directly, independent of either map.
    # The registry records immediate worker errors instead of throwing. Roll back all three jobs together.
    for (job in c(map_key(gk, s, 2L), map_key(gk, s, 3L), active_part())) {
      failed <- reg$failure(job)
      if (!is.null(failed)) stop(failed$label, " stopped. ", failed$reason, " Previous analysis restored.")
    }
  }

  list(checkpoint = checkpoint, restore = restore, use_preview = use_preview,
       graph = graph, graph_key = graph_key, map2 = map2, map3 = map3, part = part, part_key = active_part,
       part_label = part_label, current_parts = current_parts, marker_group = marker_group)
}
