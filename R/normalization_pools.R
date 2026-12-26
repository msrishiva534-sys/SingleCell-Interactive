# The saved fit supplies the factors. Inspecting a cell must never run a new model.
pl_pool_points <- function(expr, pool) {
  ids <- colnames(expr$counts)                                  # Matrix order determines which point is which barcode.
  pl_check_ids(ids, "barcodes")
  # Verify exact membership before using names to realign independently stored vectors.
  for (v in list(expr$totals, pool$factors, pool$clusters)) {
    if (anyDuplicated(names(v)) || !setequal(names(v), ids))
      stop("Depths, factors and preclusters must align with the retained barcode IDs.")
  }
  depth <- expr$totals[ids]                                     # Use all eligible RNA features for each cell.
  sf <- pool$factors[ids]                                       # These estimates already have arithmetic mean one.
  cluster <- as.character(pool$clusters[ids])                    # Use the actual preclusters from quickCluster.
  if (anyNA(cluster) || any(!nzchar(cluster))) stop("Every retained cell needs a precluster.")
  if (any(!is.finite(sf) | sf <= 0) || any(!is.finite(depth) | depth <= 0))
    stop("Depth and scran estimates must be finite and positive for both log axes.")
  if (abs(mean(sf) - 1) > 1e-10) stop("The saved pooled factors must have mean one.")
  library <- depth / mean(depth)                                # Match the scaling convention before comparing factors.
  data.frame(barcode = ids, cluster = cluster, depth = depth, library = library,
             scran = sf, ratio = library / sf, row.names = NULL)
}

# Match exact versions tested against scuttle's .generateSphere and .create_linear_system.
PL_POOL_SCUTTLE_VERSIONS <- c("1.22.0", "1.24.0")

# A saved fit can outlive its runtime. Never fill in a missing version from today's installation.
pl_pool_version <- function(pool, package) {
  value <- pool$versions[which(names(pool$versions) == package)] # Keep duplicates visible for the ambiguity check.
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value))
    return("unknown")                                           # Show the fitted factors even if provenance is incomplete.
  unname(value)
}

# Reconstruct two examples using the recorded scuttle version's depth ordering and filtering rules.
# Neither scran nor scuttle returns this design matrix with the fitted factors.
pl_pool_trace <- function(expr, pool, gene, barcode, points = pl_pool_points(expr, pool)) {
  i <- match(barcode, points$barcode)                           # Resolve selection by identity, independent of table order.
  if (length(i) != 1L || is.na(i) || length(gene) != 1L || !gene %in% rownames(expr$counts))
    stop("Choose a retained gene and barcode.")
  y <- as.numeric(expr$counts[gene, barcode])                    # Current count source, including an accepted correction.
  x <- list(count = y, library_log = log1p(y / points$library[i]), scran_log = log1p(y / points$scran[i]),
            windows = list(), reason = NULL)                     # The matched log calculation needs only the stored factors.
  if (!pl_pool_version(pool, "scuttle") %in% PL_POOL_SCUTTLE_VERSIONS) {
    x$reason <- paste0("Window reconstruction requires a recorded scuttle version of ",
                       paste(PL_POOL_SCUTTLE_VERSIONS, collapse = " or "), ". The saved factors remain available.")
    return(x)                                                   # Never impute another version's internal behavior.
  }
  peers <- which(points$cluster == points$cluster[i])            # Pool only within the selected precluster.
  if (length(peers) > 3000L) {                                   # The stored labels precede internal splitting.
    x$reason <- "scuttle splits preclusters above 3,000 cells. The fitted subgroup assignments were not returned, so no windows are shown."
    return(x)
  }
  n <- length(peers)
  sizes <- pool$sizes[pool$sizes <= n]                          # Keep sizes that fit the selected subgroup.
  if (!length(sizes) || min(sizes) == n) {
    x$reason <- "This group is too small for two distinct overlapping pools at the requested sizes."
    return(x)
  }
  size <- min(sizes)                                            # Show the smallest usable pair for a readable cell table.
  counts <- expr$counts                                        # Work on a sparse subset only after checking its cost.
  nnz <- if (inherits(counts, "dgCMatrix")) sum(diff(counts@p)[peers]) else as.double(nrow(counts)) * n
  mib <- (64 * nnz + 256 * (as.double(nrow(counts)) + n)) / 2^20
  if (mib > pl_memory_limit()) {
    x$reason <- "Pool reconstruction exceeds the memory limit. The saved factors remain available."
    return(x)
  }
  lib <- points$depth[peers]                                    # Pre-scaling uses each cell's own library depth.
  scaled <- counts[, peers, drop = FALSE]                       # Copy only the relevant subgroup, leaving counts untouched.
  if (inherits(scaled, "dgCMatrix")) {
    scaled@x <- scaled@x / rep.int(lib, diff(scaled@p))          # Divide stored observations without expanding zeros.
  } else {
    scaled <- sweep(scaled, 2L, lib, "/")                       # Support small dense fixtures with the same arithmetic.
  }
  shares <- Matrix::rowMeans(scaled)                             # Include implicit zeros in each average share.
  ref <- shares * mean(lib)                                     # Average gene shares at the subgroup's mean depth.
  cutoff <- if (median(points$depth) >= 1e5) 1 else 0.1         # .guessMinMean uses the whole capture's median.
  keep <- ref >= cutoff                                         # Zero reference genes cannot enter a ratio.
  if (!any(keep)) {
    x$reason <- "No gene passed the group's mean-count cutoff. No window equations are shown."
    return(x)
  }
  ranked <- order(lib)                                          # Break tied depths by the original cell order.
  ring <- c(ranked[seq(1L, n, 2L)], rev(ranked[seq(2L, n, 2L)])) # Odd ranks up, then even ranks down.
  pos <- match(match(i, peers), ring)                           # Locate the selected cell on this circular order.
  starts <- c(pos, (pos - 2L) %% n + 1L)                        # Adjacent windows share all but one barcode.
  x$windows <- lapply(starts, function(start) {
    subset <- ring[(start - 1L + seq_len(size) - 1L) %% n + 1L] # Wrap from the end of the ring to its beginning.
    ids <- points$barcode[peers[subset]]                         # Preserve ordered identities for both equations.
    sums <- Matrix::rowSums(scaled[, subset, drop = FALSE])     # Sum each gene's depth-scaled observations.
    rhs <- stats::median(sums[keep] / ref[keep])                # Include eligible zero observations in the median.
    list(ids = ids, row = start, rhs = rhs, gene_sum = unname(sums[gene]))
  })
  x$group_size <- n                                              # The package contributes n equations for each size.
  x$sizes <- sizes
  x$cutoff <- cutoff
  x$eligible <- sum(keep)
  x$mean_share <- unname(shares[gene])                          # Retain the actual pre-scaling average for the trace.
  x$mean_depth <- mean(lib)                                     # Keep the local reference separate from global centering.
  x$gene_ref <- unname(ref[gene])                                # Show why the chosen gene did or did not enter the median.
  x
}

# Keep the graph mounted as the selected barcode changes, so its keyboard controls stay in place.
pl_pool_ui <- function(ns) {
  shiny::conditionalPanel(sprintf("output['%s']", ns("pool_ready")),
    shiny::div(class = "pl-layer",
      shiny::h4("How do the two size factors compare?"),
      shiny::p("Each point is one retained cell. The diagonal marks equal factors. Above it, the larger scran divisor reduces a positive count more. Both axes use a log scale. Drag around points far from the diagonal to see whether the same cells stand out elsewhere."),
      # Use the shared details handler to open the trace on a plot tap or click.
      shiny::div(`data-pl-jump` = ns("pool_detail"),
        shiny::plotOutput(ns("pool_plot"), height = "320px", click = ns("pool_click"), brush=pl_brush(ns,"pool_plot"),
                          hover = shiny::hoverOpts(ns("pool_hover"), delay = 120))),
      shiny::uiOutput(ns("pool_hint"), class = "pl-state"),
      pl_layer_detail(ns("pool_detail"), "Trace this cell through two overlapping pools",
        "Inspect both factors, their log values for the same count and a reconstruction of the pooled equations.",
        shiny::uiOutput(ns("pool_math")), math = TRUE),
      pl_layer_detail(ns("pool_cells"), "Choose a barcode from the factor table",
        "Search or sort the rows. Click, tap or press Enter on a barcode to inspect its calculation.",
        pl_layer_rows(ns, "pool_rows", "barcode"))))
}

# Show the measured values and the fitted estimates before explaining any inferred intermediates.
pl_pool_calculation <- function(z, p, x) {
  pool <- z$info$scran
  id <- z$barcode
  g <- z$gene
  i <- match(id, p$barcode)
  num <- pl_layer_exact                                          # Print 17 significant digits only at the display boundary.
  matched <- shiny::tagList(
    shiny::p(shiny::strong(g, " in ", id), " · precluster ", p$cluster[i], " · input count ", num(x$count), "."),
    shiny::p("Library factor = ", num(p$depth[i]), " / ", num(mean(p$depth)), " = ", num(p$library[i]),
      ". Estimated scran factor = ", num(p$scran[i]), ". Both means equal one. Library / scran = ", num(p$ratio[i]), "."),
    shiny::p("Matched library log = ln(1 + ", num(x$count), " / ", num(p$library[i]), ") = ", num(x$library_log),
      ". Pooled log = ln(1 + ", num(x$count), " / ", num(p$scran[i]), ") = ", num(x$scran_log),
      ". Pooled minus library = ", num(x$scran_log - x$library_log), "."),
    shiny::p("This comparison fixes the centering of the factors. A separate library target of 10,000 also changes the scale before logging."),
    shiny::p("scran ", pl_pool_version(pool, "scran"), " · scuttle ", pl_pool_version(pool, "scuttle"),
      " · seed ", pool$seed, " · ", length(unique(p$cluster)), " fitted preclusters."),
    shiny::tags$pre(sprintf(paste0("set.seed(%dL)\ncl <- scran::quickCluster(sce, min.size = %dL)\n",
      "sce <- scran::computeSumFactors(sce, clusters = cl,\n  sizes = c(%s), positive = FALSE)\n",
      "s <- BiocGenerics::sizeFactors(sce)\ns <- s / mean(s)"),
      pool$seed, pool$min_size, paste(pool$sizes, collapse = ", "))))
  if (!length(x$windows)) return(shiny::tagList(matched, shiny::p(x$reason)))
  a <- x$windows[[1L]]                                          # Both windows contain the highlighted barcode.
  b <- x$windows[[2L]]
  members <- union(a$ids, b$ids)                                # Present one row per cell even in the intersection.
  depth <- p$depth[match(members, p$barcode)]
  counts <- as.numeric(z$a$expr$counts[g, members])
  rows <- data.frame(Barcode = members, A = members %in% a$ids, B = members %in% b$ids,
                     Count = counts, Depth = depth, Share = num(counts / depth))
  quotient <- function(w) {                                      # A failed gene cutoff must not become a zero ratio.
    if (x$gene_ref < x$cutoff) return("excluded by the mean-count cutoff")
    paste0(num(w$gene_sum), " / ", num(x$gene_ref), " = ", num(w$gene_sum / x$gene_ref))
  }
  shiny::tagList(matched,
    shiny::p(shiny::strong("Reconstructed pool equations. "),
      "The package returns cell factors and the app saves preclusters. Intermediate windows are rebuilt from the counts using the recorded scuttle version."),
    shiny::p("Order the ", x$group_size, " cells in this group by depth. Follow odd ranks upward and even ranks downward in a circle. ",
      "The two adjacent windows contain ", length(a$ids), " cells each and share ", length(intersect(a$ids, b$ids)), "."),
    shiny::p("Divide each count by that cell’s depth. For each gene, multiply its group mean share by the group mean depth to form the reference. ",
      x$eligible, " genes reach the reference cutoff of ", x$cutoff, " counts."),
    shiny::p("For ", g, ", reference = ", num(x$mean_share), " × ", num(x$mean_depth), " = ", num(x$gene_ref),
      ". Window sum of shares / reference is ", quotient(a), " in A and ", quotient(b), " in B."),
    shiny::p("These pool estimates use depth-scaled shares. Raw UMI totals alone cannot reproduce them. ",
      "Take the median gene ratio after the mean-count filter. Pool A (equation ", a$row, ") gives ", num(a$rhs),
      ". Pool B (equation ", b$row, ") gives ", num(b$rhs), "."),
    shiny::p("For each window, the sum of the unknown cell contributions should approximate its median ratio. ",
      "The shared cells enter both sums. A single fitted contribution must work across all windows containing that cell. ",
      "scuttle fits ", x$group_size * length(x$sizes), " pool equations plus weak individual constraints by QR least squares, ",
      "multiplies by cell depths, rescales groups and centers the factors. Two windows alone cannot recover the fitted factors."),
    shiny::p("Sparse groups, broad shifts in gene composition or mixed preclusters can destabilize these estimates. Pooling alone does not remove batch effects."),
    shiny::tags$details(shiny::tags$summary("Inspect the counts and shares in both windows"),
                        shiny::div(class = "pl-overflow", calc_table(rows))))
}

# Use only the immutable results supplied by the lesson. No estimator runs in these reactions.
pl_pool_server <- function(input, output, session, ctx, lesson) {
  ns <- session$ns
  ready <- shiny::reactive({
    z <- lesson()
    identical(z$method, "scran") && !is.null(z$a$fit) && length(z$info$scran$factors) > 0L && !is.null(z$a$expr$counts)
  })
  output$pool_ready <- function(...) ready()                    # Shiny may supply session and output identifiers.
  shiny::outputOptions(output, "pool_ready", suspendWhenHidden = FALSE)
  saved <- shiny::reactive({ shiny::req(ready()); lesson() })
  points <- shiny::reactive(pl_pool_points(saved()$a$expr, saved()$info$scran))
  scope <- shiny::reactive({                                     # Bind plot and table events to one successful fit.
    z <- saved()
    token <- if (is.null(z$token)) z$a$key else z$token        # Reject a prior preview even on the same capture.
    pl_hash(token, z$info$scran$factors, z$info$scran$clusters)
  })
  draw <- shiny::renderPlot({
    p <- points()
    limits <- range(p$library, p$scran)                          # Give both axes the same data bounds.
    if (diff(limits) == 0) limits <- limits * c(0.9, 1.1)         # Handle a common size factor of one.
    graphics::par(mar = c(4.2, 4.3, 1.0, 1.0), mgp = c(2.5, 0.8, 0))
    graphics::plot(p$library, p$scran, log = "xy", xlim = limits, ylim = limits,
      xlab = "Library factor (depth / mean depth)", ylab = "scran factor",
      pch = 16, col = "#17698680", cex = 0.8)
    graphics::abline(a = 0, b = 1, lty = 2, col = "#172e45", lwd = 1.5) # Equality in log coordinates.
    i <- match(saved()$barcode, p$barcode)
    if (length(i) == 1L && !is.na(i)) graphics::points(p$library[i], p$scran[i], pch = 21, bg = "#d14e25", cex = 1.7)
  }, res = 96)
  # Shiny sends each panel's variables back with its pointer events. Tag the rendered image itself.
  tagged <- function(...) {
    image <- draw(...)                                          # Keep the original plot dimensions and log coordinate map.
    image$coordmap$panels[[1L]]$panel_vars$pool_scope <- scope() # Use this fit's key even when delivery is delayed.
    image
  }
  output$pool_plot <- pl_region_output(input,"pool_plot",ctx,tagged,function() {
    p <- points()
    pl_region_points(p$barcode,p$library,p$scran,"Total scaling versus scran")
  })
  hit <- function(event) {
    if (!identical(event$pool_scope, scope())) return(NULL)      # Ignore a click or hover from any earlier fit.
    shiny::nearPoints(points(), event, xvar = "library", yvar = "scran", maxpoints = 1)
  }
  shiny::observeEvent(input$pool_click, {
    shiny::req(ready())
    row <- hit(input$pool_click)                                 # Click selects an immutable ID, not a row position.
    if (NROW(row)) ctx$pick(barcode = row$barcode[1])
  })
  output$pool_hint <- shiny::renderUI({
    z <- saved()
    hovered <- if (!is.null(input$pool_hover)) hit(input$pool_hover)
    id <- if (NROW(hovered)) hovered$barcode[1L] else z$barcode
    i <- match(id, points()$barcode)
    shiny::div(`data-pl-barcode` = z$barcode,
      if (length(i) == 1L && !is.na(i)) shiny::p(shiny::strong(id), " · library ", pl_layer_short(points()$library[i]),
        " · scran ", pl_layer_short(points()$scran[i]), " · unitless factors."),
      pl_layer_jump(ns("pool_detail"), "Inspect the selected cell", "Open the calculation for the highlighted point."))
  })
  output$pool_math <- shiny::renderUI({
    z <- saved()
    shiny::validate(shiny::need(length(z$barcode) == 1L && z$barcode %in% points()$barcode,
                                "Choose a retained cell in the plot or table."))
    shiny::validate(shiny::need(length(z$gene) == 1L && z$gene %in% rownames(z$a$expr$counts),
                                "Choose a measured gene."))
    x <- pl_pool_trace(z$a$expr, z$info$scran, z$gene, z$barcode, points())
    pl_pool_calculation(z, points(), x)
  })
  output$pool_rows <- DT::renderDT({
    p <- points()
    names(p) <- c("Barcode", "Precluster", "Depth", "Library", "scran", "Library / scran")
    pl_layer_table(p, ns, "pool_rows", "barcode", "pool_detail", saved()$a$id, scope(), 4:6)
  })
  shiny::observeEvent(input$pool_rows_pick, {
    event <- input$pool_rows_pick
    shiny::req(ready(), identical(event$run, saved()$a$id), identical(event$scope, scope()),
               length(event$id) == 1L, event$id %in% points()$barcode)
    ctx$pick(barcode = event$id)                                 # Link keyboard and pointer selection across Explore.
  })
}
