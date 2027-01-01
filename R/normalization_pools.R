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
  if (!isTRUE(all.equal(unname(as.numeric(depth)), as.numeric(Matrix::colSums(expr$counts)), tolerance = 1e-12)))
    stop("The saved cell totals do not match the retained count matrix. Review the active input before tracing a pool.")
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
  if (!identical(colnames(expr$counts), names(pool$clusters)) || !identical(points$barcode, colnames(expr$counts))) {
    x$reason <- "The original column order is unavailable. Tied totals could change pool membership. The saved factors remain available."
    return(x)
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
  mib <- (64 * nnz + 576 * (as.double(nrow(counts)) + n)) / 2^20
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
  starts <- c((pos - 2L) %% n + 1L, pos)                        # The second window drops one cell and adds one.
  x$position <- pos
  x$rank <- match(match(i, peers), ranked)
  x$ring <- data.frame(Position=seq_len(n), Rank=match(ring, ranked), Column=peers[ring],
    Barcode=points$barcode[peers[ring]], Count=as.numeric(counts[gene, peers[ring]]),
    Total=as.numeric(lib[ring]), row.names=NULL)
  x$ring$Share <- x$ring$Count / x$ring$Total
  x$reference <- ref
  x$mean_shares <- shares
  x$depth_median <- stats::median(points$depth)
  x$share_sum <- sum(x$ring$Share)
  x$windows <- lapply(starts, function(start) {
    subset <- ring[(start - 1L + seq_len(size) - 1L) %% n + 1L] # Wrap from the end of the ring to its beginning.
    ids <- points$barcode[peers[subset]]                         # Preserve ordered identities for both equations.
    sums <- Matrix::rowSums(scaled[, subset, drop = FALSE])     # Sum each gene's depth-scaled observations.
    ratios <- sums[keep] / ref[keep]                           # Measured zeros count in the median too.
    ord <- order(ratios, seq_along(ratios))
    mid <- unique(c((length(ord) + 1L) %/% 2L, (length(ord) + 2L) %/% 2L))
    rhs <- stats::median(ratios)
    list(ids = ids, row = start, rhs = rhs, gene_sum = unname(sums[gene]), sums = sums,
         middle = data.frame(Rank = mid, Gene = names(ratios)[ord[mid]],
                             Ratio = unname(ratios[ord[mid]]), row.names=NULL))
  })
  x$ring$Pools <- paste0(ifelse(x$ring$Barcode %in% x$windows[[1L]]$ids,"A",""),
                         ifelse(x$ring$Barcode %in% x$windows[[2L]]$ids,"B",""))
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

# These are views of a single trace. Only the requested page goes to the
# browser. No fit, graph, gene choice or global barcode is changed by a sort.
pl_pool_members <- function(z, x) {
  d <- x$ring
  raw <- z$a$run$raw
  d$Column <- as.integer(d$Column)
  names(d)[names(d)=="Column"] <- "Input column"
  if (!is.null(raw) && z$gene %in% rownames(raw) && all(d$Barcode %in% colnames(raw))) {
    d[["Imported column"]] <- match(d$Barcode, colnames(raw))
    d[["Imported count"]] <- as.numeric(raw[z$gene, d$Barcode])
  }
  take <- (seq_len(nrow(d)) + x$position - 2L) %% nrow(d) + 1L
  d[take,c("Position","Rank","Barcode","Pools","Count","Total","Share",
           intersect("Imported column",names(d)),"Input column",
           intersect("Imported count",names(d))),drop=FALSE]
}

pl_pool_genes <- function(x, z=NULL) {
  eligible <- x$reference >= x$cutoff
  d <- data.frame(Gene=names(x$reference), Reference=as.numeric(x$reference),
                  Used=ifelse(eligible, "Yes", "No"), row.names=NULL)
  for (i in 1:2) {
    letter <- c("A","B")[i]
    total <- x$windows[[i]]$sums
    ratio <- rep(NA_real_, length(total))
    ratio[eligible] <- total[eligible] / x$reference[eligible]
    d[[paste(letter,"sum")]] <- unname(total)
    d[[paste(letter,"ratio")]] <- ratio
    d[[paste(letter,"rank")]] <- as.integer(rank(ratio,ties.method="first",na.last="keep"))
  }
  marked <- unique(c(z$gene,x$windows[[1L]]$middle$Gene,x$windows[[2L]]$middle$Gene))
  anchor <- match(marked,d$Gene,nomatch=0L)
  ord <- unique(c(anchor[anchor>0L],order(d[["A rank"]],na.last=TRUE)))
  d$Gene <- pl_source_gene(z$a$run,d$Gene)
  d[ord,c("Gene","Used","A rank","A ratio","B rank","B ratio","Reference","A sum","B sum"),drop=FALSE]
}

pl_pool_table_server <- function(output, inspection, prefix="pool") {
  table_view <- function(df) {
    decimal <- intersect(c("Share","Reference","A ratio","B ratio","A sum","B sum"),names(df))
    table <- DT::datatable(df, rownames=FALSE, selection="none", escape=TRUE,
      class="compact stripe", options=list(pageLength=6L, lengthMenu=c(6L,12L,24L), scrollX=TRUE,
        autoWidth=TRUE, order=list(), search=list(regex=FALSE)))
    # Round only at display time. Character representations sort by text.
    DT::formatSignif(table, decimal, digits=7L)
  }
  output[[paste0(prefix,"_members")]] <- DT::renderDT({
    v <- inspection()
    shiny::req(length(v$x$windows)==2L)
    table_view(pl_pool_members(v$z,v$x))
  }, server=TRUE)
  output[[paste0(prefix,"_genes")]] <- DT::renderDT({
    v <- inspection()
    shiny::req(length(v$x$windows)==2L)
    table_view(pl_pool_genes(v$x, v$z))
  }, server=TRUE)
}

# On a ring, a cell at position p belongs to the size-k windows beginning
# at p-k+1 through p. Their start can wrap across the end of the group.
pl_pool_starts <- function(x) {
  first <- (x$position-x$sizes) %% x$group_size + 1L
  ranges <- ifelse(first<=x$position,paste0(first,"–",x$position),
    paste0(first,"–",x$group_size,", 1–",x$position))
  data.frame("Cells per pool"=x$sizes, "Start positions including this cell"=ranges,
             "Pools including this cell"=x$sizes, "Pools in group"=x$group_size,
             check.names=FALSE)
}

# The middle gene IDs are exact. Full precision is in the calculation below.
pl_pool_middle <- function(w, label, run) {
  middle <- w$middle
  value <- paste(pl_layer_short(middle$Ratio), collapse=" + ")
  shiny::p(shiny::strong(paste0("Pool ",label," · ")),
    paste0(paste(paste0("rank ",middle$Rank," (",pl_source_gene(run,middle$Gene),")"), collapse=" and "),
      if (nrow(middle)==2L) paste0(" give (",value,") ÷ 2 ≈ ") else " gives about ",
      pl_layer_short(w$rhs), "."))
}

# Keep observed matrix coordinates, reconstructed intermediates and package
# estimates distinct. Two windows explain the inputs to the joint solver.
pl_pool_calculation <- function(z, p, x, ns=NULL, prefix="pool") {
  pool <- z$info$scran
  id <- z$barcode
  g <- z$gene
  i <- match(id, p$barcode)
  num <- pl_layer_short
  run <- z$a$run
  source <- shiny::tagList(
    if (!is.null(run$raw) && prefix!="nl_pool") pl_matrix_source(run, g, id),
    shiny::p(shiny::strong("Input used for the fit · "),paste0(num(x$count),if (x$count==1) " count" else " counts",
      " ÷ ",num(p$depth[i])," counts across all measured genes ≈ ",num(x$count / p$depth[i])," of this cell’s total.")),
    shiny::p(shiny::strong("Saved preliminary group · "),paste0(p$cluster[i]," (",length(unique(p$cluster)),
      " groups total). quickCluster grouped cells by gene expression before the pools were made. This group is separate from the stencil block and your analysis clusters.")))
  fitted <- shiny::tagList(
    shiny::p(shiny::strong("Saved size factor · "),paste0(num(p$scran[i]),". Pooled log = ln(1 + ",
      num(x$count)," ÷ ",num(p$scran[i]),") ≈ ",num(x$scran_log),".")),
    shiny::tags$details(shiny::tags$summary("Compare with dividing by the cell total"),
      shiny::p("Library factor = ",num(p$depth[i])," ÷ ",num(mean(p$depth))," = ",num(p$library[i]),
        ". Each method’s factors average one. Library ÷ scran = ",num(p$ratio[i]),"."),
      shiny::p("Matched library log = ln(1 + ",num(x$count)," ÷ ",num(p$library[i]),") = ",num(x$library_log),
        ". Pooled minus library = ",num(x$scran_log - x$library_log),"."),
      shiny::p("Using a fixed target of 10,000 would also change the scale before logging.")),
    shiny::tags$details(shiny::tags$summary("Which settings produced the saved fit?"),
      shiny::p("scran ",pl_pool_version(pool,"scran")," · scuttle ",pl_pool_version(pool,"scuttle"),
        " · seed ",pool$seed," · minimum group size ",pool$min_size,". The preliminary group labels and final factors were saved. The temporary graph was not saved."),
      shiny::p("Start with counts in retained input column order. quickCluster uses a temporary log-scaled copy to find genes with extra variation, reduce those measurements to principal components and connect similar cells. It groups the graph with Walktrap and merges small groups. The pool calculation starts again from the input counts."),
      shiny::tags$pre(sprintf(paste0("sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))\n",
        "set.seed(%dL)\ncl <- scran::quickCluster(sce, min.size = %dL)\n",
        "sce <- scran::computeSumFactors(sce, clusters = cl,\n  sizes = c(%s), positive = FALSE)\n",
        "s <- BiocGenerics::sizeFactors(sce)\ns <- s / mean(s)\n",
        "log1p(counts[gene, barcode] / s[match(barcode, colnames(counts))])"),
        pool$seed, pool$min_size, paste(pool$sizes,collapse=", ")))))
  if (!length(x$windows)) return(shiny::tagList(source, shiny::p(x$reason), fitted))
  a <- x$windows[[1L]]
  b <- x$windows[[2L]]
  members <- union(a$ids,b$ids)
  q <- x$ring[match(members,x$ring$Barcode),,drop=FALSE]
  q$Share <- pl_layer_exact(q$Share)
  q$Column <- NULL
  overlap <- length(intersect(a$ids,b$ids))
  k <- length(a$ids)
  quotient <- function(w) {
    if (x$gene_ref < x$cutoff) return(paste0(num(w$gene_sum)," summed share. This gene is below the reference cutoff."))
    paste0(num(w$gene_sum)," ÷ ",num(x$gene_ref)," ≈ ",num(w$gene_sum / x$gene_ref),".")
  }
  shiny::tagList(source,
    shiny::p(shiny::strong("Reconstructed from the input matrix. "),
      "The package returns size factors. We rebuild two pools using the recorded scuttle rules. Figures below are rounded."),
    shiny::p(shiny::strong("1 · Order the cells. "),"Of ",x$group_size," cells in this group, this cell ranks ",
      x$rank," by increasing total. Ties follow the input columns. Follow odd ranks up, then even ranks down, and wrap around. This cell is at position ",x$position," on that circle."),
    shiny::p(shiny::strong("2 · Slide the pool one place. "),"Take ",k," cells starting at position ",a$row,
      " for pool A, then at position ",b$row," for pool B. They share ",overlap," cells including ",id,
      ". ",setdiff(a$ids,b$ids)," leaves and ",setdiff(b$ids,a$ids)," joins."),
    shiny::tags$details(shiny::tags$summary("Inspect the counts and shares in both windows"),
      shiny::p("Each row is one cell. AB means the cell is in both pools. Add its share once to each. The highlighted row is the selected cell."),
      shiny::div(class="pl-overflow",calc_table(q,highlight=which(q$Barcode==id)))),
    if (!is.null(ns)) shiny::tags$details(shiny::tags$summary("Check all ",x$group_size," cells in this group"),
      shiny::p("The selected cell comes first. Follow the circle or sort by rank to check the totals. Each share is the input count for ",g," divided by the cell’s total. Imported columns are numbered before filtering. The fit uses the input columns after filtering."),
      DT::DTOutput(ns(paste0(prefix,"_members")))),
    shiny::p(shiny::strong(paste0("3 · Find the reference for ",pl_source_gene(run,g),". ")),"Add its shares across the whole group, including zeros. ",
      num(x$share_sum)," ÷ ",x$group_size," ≈ ",num(x$mean_share),". Multiply by the group’s average cell total. ",
      num(x$mean_share)," × ",num(x$mean_depth)," ≈ ",num(x$gene_ref)," reference counts."),
    shiny::p(shiny::strong("4 · Compare each pool with that reference. "),
      "Add the gene’s shares in each pool before dividing. A gives ",quotient(a)," B gives ",quotient(b)),
    shiny::p(shiny::strong("5 · Take the middle ratio across genes. "),
      "The median cell total across the full input is ",num(x$depth_median),
      ". The reference cutoff is 0.1 count below 100,000 and 1 count at or above it. Here ",x$eligible,
      " genes reach ",x$cutoff,". Eligible zero ratios stay in the list."),
    pl_pool_middle(a,"A",run),pl_pool_middle(b,"B",run),
    if (!is.null(ns)) shiny::tags$details(shiny::tags$summary("Check the gene ratios behind both medians"),
      shiny::p("The selected gene comes first, followed by the genes at the middle ranks. Search by name or ID. Ties follow gene order. Blank ratios mark genes that missed the cutoff."),
      DT::DTOutput(ns(paste0(prefix,"_genes")))),
    shiny::p(shiny::strong("6 · Solve for all cells together. "),
      "These are two examples out of ",x$group_size," starting positions × ",length(x$sizes),
      " sizes = ",x$group_size*length(x$sizes)," pools in this group. This cell appears in ",sum(x$sizes),
      " of them. The two examples alone cannot give its size factor."),
    shiny::tags$details(shiny::tags$summary("Which other pools contain this cell?"),
      shiny::p("A pool includes its start. To include position ",x$position," in a pool of ",k,
        ", start there or up to ",k-1L," places earlier. Wrap from the last cell to the first. Match these positions to barcodes in the full group table above."),
      shiny::div(class="pl-overflow",calc_table(pl_pool_starts(x)))),
    shiny::tags$details(shiny::tags$summary("How do the pool estimates become one size factor?"),
      shiny::p("Each pool gives one equation. Add the unknown contributions of its cells and try to match the middle ratio. scuttle uses QR least squares across all those equations plus one weak constraint per cell. This minimizes the sum of squared differences between the predicted and measured sums."),
      shiny::p("Multiply each fitted contribution by its cell total. The group with the most detected genes is the reference. A middle ratio of gene profiles aligns each group with it. If that ratio is unusable, scuttle falls back to a ratio of totals. The final factors are divided by their overall mean."),
      shiny::p("The solver’s intermediate coefficients were not saved. The number below comes from the completed fit. Inspecting a cell never refits a model.")),
    fitted,
    shiny::tags$details(shiny::tags$summary("Show the unrounded values"),
      shiny::p("The explanation above rounds numbers for reading. This table prints up to 17 significant digits."),
      shiny::div(class="pl-overflow",calc_table(data.frame(
        Quantity=c("Input count","Cell total","Cell share","Sum of shares in group","Mean share in group",
                   "Mean cell total in group","Gene reference","Sum of shares in A","Sum of shares in B",
                   if (x$gene_ref>=x$cutoff) c("Selected gene ratio in A","Selected gene ratio in B"),
                   "Median ratio in A","Median ratio in B","Saved size factor","Pooled log"),
        Value=pl_layer_exact(c(x$count,p$depth[i],x$count / p$depth[i],x$share_sum,x$mean_share,
                    x$mean_depth,x$gene_ref,a$gene_sum,b$gene_sum,
                    if (x$gene_ref>=x$cutoff) c(a$gene_sum,b$gene_sum)/x$gene_ref,
                    a$rhs,b$rhs,p$scran[i],x$scran_log)))))),
    shiny::p("If most genes rise together during activation, dividing by a larger factor can hide a real increase in RNA. Pooling alone does not remove batch effects."))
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
  inspection <- shiny::reactive({
    z <- saved()
    shiny::validate(shiny::need(length(z$barcode) == 1L && z$barcode %in% points()$barcode,
                                "Choose a retained cell in the plot or table."))
    shiny::validate(shiny::need(length(z$gene) == 1L && z$gene %in% rownames(z$a$expr$counts),
                                "Choose a measured gene."))
    x <- pl_pool_trace(z$a$expr, z$info$scran, z$gene, z$barcode, points())
    list(z=z, p=points(), x=x)
  })
  pl_pool_table_server(output, inspection)
  output$pool_math <- shiny::renderUI({
    v <- inspection()
    pl_pool_calculation(v$z, v$p, v$x, ns)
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
