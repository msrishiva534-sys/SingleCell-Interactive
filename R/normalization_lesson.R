# The two targets are settings of one method. Other diagnostic trials have no normalization lesson.
pl_method_guide <- function(method) {
  if (!isTRUE(method %in% pl_normalization_methods)) return(NULL)
  switch(method,
    target_fixed = , target_median = list(
      question = "What share of this cell’s captured RNA belongs to the gene?",
      use = "Use a fixed target such as 10,000 to compare runs on one scale. Choose the median to put a typical cell in this sample near its original total before taking the log.",
      assumption = "Library size is a useful depth proxy. Dividing by it can hide genuine differences in total RNA per cell.",
      check = "Check whether QC moved the median. Compare markers at the same fixed target and seek external calibration for absolute RNA changes.",
      unit = "Natural log of one plus the count scaled to the chosen depth",
      paper = "Seurat log normalization", url = "https://satijalab.org/seurat/reference/normalizedata"),
    freeman_tukey = list(
      question = "Do the same cells stay close when we use a square root instead of a log?",
      use = "Try this when you suspect the log is hiding differences between large counts. Keep the target and genes fixed to test the curve alone.",
      assumption = "The cell total is a useful measure of depth. Neither curve can tell whether a high total came from biology or better capture.",
      check = "Start with a log fit and preview this method. Compare the neighbors of a cell you know. A change tells you the curve matters, not which result is right.",
      unit = "Freeman–Tukey square root of the scaled count, shifted to keep zero at zero",
      paper = "Tjärnberg et al. · zero-preserving transform, §4.4", url = "https://doi.org/10.1371/journal.pcbi.1008569"),
    scran = list(
      question = "Could a few abundant genes make this cell’s total misleading?",
      use = "Try pooling when cells are sparse and a few genes dominate the total. Overlapping groups provide more observations for estimating relative size.",
      assumption = "Enough genes are stable or changes balance within comparable cells. Broad shifts, very sparse groups or poor preclusters can bias the factors.",
      check = "Compare each factor with relative depth. Inspect groups far from equality and verify whether known markers persist. Pooling does not remove batch effects.",
      unit = "Natural log of one plus the count divided by a mean-one size factor",
      paper = "Lun et al. · pooling", url = "https://doi.org/10.1186/s13059-016-0947-7"),
    pearson = list(
      question = "Is this count unusually high or low for a cell with this many captured molecules?",
      use = "Use analytic Pearson residuals to explore departures from a common gene share in UMI counts. A negative value means fewer counts than expected.",
      assumption = "The reference gives every retained cell the same gene share and uses one chosen dispersion. A real population difference can produce a large deviation.",
      check = "Inspect raw counts, depth and clipping in rare cells. Use Counts & models to question dispersion for one gene. Matching the number of zeros cannot establish their cause.",
      unit = "Signed deviation in model standard deviations, after clipping",
      paper = "Lause et al. · analytic residuals", url = "https://doi.org/10.1186/s13059-021-02451-7"),
    sct = list(
      question = "How much variation remains after modeling this gene’s relationship with depth?",
      use = "Try this on UMI data when some genes fluctuate more than others at the same depth. It estimates the expected count and the spread for each gene.",
      assumption = "The v2 model constrains the depth slope and borrows information across genes. Rare genes may lack enough observations for a reliable estimate.",
      check = "Review convergence and clipped entries. This combined recipe also selects genes by residual variance, so changed neighbors cannot be attributed to normalization alone.",
      unit = "Signed deviation in fitted standard deviations, after the variance floor and clipping",
      paper = "Choudhary & Satija · v2 error model", url = "https://doi.org/10.1186/s13059-021-02584-9"))
}

# Expand one substituted calculation. Retain machine precision until the final text formatting.
pl_method_equation <- function(z) {
  f <- pl_full                                              # Print up to 17 significant digits for reproducibility.
  if (!z$available) return(p(class = "pl-block", z$reason))
  if (z$method %in% c("target_fixed", "target_median")) {
    # Put both targets beside the same count and denominator, including a non-default fixed target.
    show_target <- function(label, target) {
      p(strong(label), " · ln(1 + ", f(z$y), " × ", f(target), " / ", f(z$n), ") = ",
        f(log1p(z$y * (target / z$n))), ".")
    }
    return(tagList(
      p("Share y / n = ", f(z$y), " / ", f(z$n), " = ", f(z$share), ". Scaling to T = ", f(z$target),
        " gives ", f(z$scaled), ". Adding one makes zero map to ln(1) = 0."),
      p("Sort the retained totals. Middle ", if (length(z$middle) == 1L) "cell" else "cells", " · ",
        paste(names(z$middle), collapse = " and "), ". Median = (", paste(f(z$middle), collapse = " + "),
        ") / ", length(z$middle), " = ", f(z$median), "."),
      show_target("Fixed", z$fixed), show_target("Median", z$median),
      p("With unchanged counts and genes, removing other cells preserves the fixed result. A new median can rescale every surviving cell."),
      p("Before logging, two fixed, unscaled gene-share vectors u and v have distance ‖Tu − Tv‖ = T‖u − v‖. ",
        "A positive T multiplies every Euclidean distance equally, preserving the neighbor order and ties. ",
        "After logging, the slope T / (1 + T × share) is steeper at small shares. Relative distances can change, ",
        "and refitting scaling and PCA can change them further.")))
  }
  if (z$method == "freeman_tukey") {
    # Compare the two curves at one common depth, including when this gene has zero counts.
    return(tagList(
      p("Start with ", f(z$y), " counts out of ", f(z$n), ". At a target of ", f(z$target),
        ", the scaled count x = ", f(z$y), " ÷ ", f(z$n), " × ", f(z$target), " = ", f(z$scaled), "."),
      p(strong("Log at this depth"), " · ln(1 + x) = ", f(z$log_value), "."),
      p(strong("Freeman–Tukey"), " · √x + √(x + 1) − 1 = ", f(sqrt(z$scaled)), " + ",
        f(sqrt(z$scaled + 1)), " − 1 = ", f(z$value), "."),
      p("At zero counts the two roots add up to 1. Subtracting 1 keeps zero at zero. ",
        "It shifts every cell equally, so the gaps between cells stay the same as in the original square-root formula."),
      p("These numbers use different scales. A larger number here does not mean the cell made more RNA.")))
  }
  if (z$method == "scran") {
    # Compare two mean-one divisors, so the log pseudocount has the same interpretation.
    return(tagList(
      p(prov("estimated"), " Pooled factor s = ", f(z$factor), ". Adjusted count y / s = ", f(z$y), " / ",
        f(z$factor), " = ", f(z$y / z$factor), ". ln(1 + y / s) = ", f(z$value), "."),
      p("Relative depth = ", f(z$n), " / (", f(z$total), " / ", z$cells, ") = ", f(z$library),
        ". Matched library log = ln(1 + ", f(z$y), " / ", f(z$library), ") = ", f(z$reference), "."),
      p("Both divisors average one. Their log difference for this entry is ", f(z$value - z$reference),
        ". A larger divisor lowers the result for a positive count. A zero stays zero.")))
  }
  # The residual methods share a final standardization but estimate the expectation differently.
  analytic <- z$method == "pearson"
  tagList(
    if (analytic) tagList(
      p("Pooled share p = ", f(z$gene_sum), " / ", f(z$total), " = ", f(z$share), "."),
      p(prov("estimated"), " Expected μ = n × p = ", f(z$n), " × ", f(z$share), " = ", f(z$mu), "."),
      p(prov("chosen"), " θ = ", f(z$theta), " and clip ±", if (z$bounds[2] == sqrt(z$cells)) paste0("√", z$cells) else f(z$bounds[2]),
        ". These are the matrix settings. The diagnostic sliders for one gene do not change them."))
    else tagList(
      p(prov("estimated"), " Expected μ = exp(intercept + slope × log10(n)) = exp(", f(z$intercept),
        " + ", f(z$slope), " × log10(", f(z$n), ")) = ", f(z$mu), "."),
      p("The fitted model uses a base-10 depth covariate and a natural-log link. θ = ", f(z$theta),
        if (is.infinite(z$theta)) " gives the Poisson limit." else ".",
        " Applied variance floor = ", f(z$floor), ".")),
    p("Negative-binomial variance μ + μ² / θ = ", f(z$mu), " + ", f(z$mu), "² / ", f(z$theta), " = ",
      f(z$mu + z$mu^2 / z$theta), ". ", if (!analytic) "After applying the floor, ", "V = ", f(z$variance), "."),
    p("Residual r = (y − μ) / √V = (", f(z$y), " − ", f(z$mu), ") / √", f(z$variance), " = ", f(z$residual), "."),
    p(strong("After clipping to [", f(z$bounds[1]), ", ", f(z$bounds[2]), "] · ", f(z$value)),
      if (z$clipped) " The raw deviation exceeded the bound. Capping its influence hides how far it exceeded that bound."
      else " This observation was within the bounds. Clipping can hide larger deviations in other cells."),
    p("At fixed μ, a smaller θ allows more variance, so the same difference is less surprising. ",
      "Variance above the mean and multiple peaks in a distribution are separate questions."),
    if (z$y == 0 && z$mu > 0)
      p("Zero is below a positive expectation. Which number is the recorded count, and which measures a model deviation?"))
}

# One lesson uses the same chooser, preview and selected IDs on both analysis tabs.
pl_lesson_ui <- function(ns) {
  shiny::div(class = "pl-layer pl-lesson",
    shiny::uiOutput(ns("nl_body"), class = "pl-state"),   # Render one method, never duplicate the selector.
    pl_pool_ui(ns))                                        # The fitted factor plot is present only for scran.
}

# Identify the calculation that actually produced the displayed result.
pl_lesson_source <- function(x, z) {
  info <- x$info                                           # Saved worker version and model settings take priority.
  version <- function(package) {
    if (package %in% names(info$versions)) info$versions[[package]] else pl_pkg_version(package)
  }
  label <- switch(x$method,
    scran = paste("scran", version("scran"), "· scuttle", version("scuttle")),
    sct = paste("sctransform", version("sctransform"), "· glmGamPoi", version("glmGamPoi")),
    paste("Matrix", version("Matrix")))
  # Show the real production calls, leaving unfitted calls explicitly labeled as instructions.
  call <- switch(x$method,
    target_fixed = , target_median = "R/phase_math.R · pl_expression(run)\nlog1p(y * (target / n))",
    freeman_tukey = paste("R/phase_math.R · pl_depth_layer(run, pl_freeman_tukey)",
      "x <- y * (target / n)", "sqrt(x) + x / (sqrt(x + 1) + 1)  # Stable form of sqrt(x) + sqrt(x + 1) - 1", sep = "\n"),
    pearson = "R/norm_math.R · pl_pearson_residuals(counts, genes, theta = 100, clip = sqrt(ncol(counts)))",
    scran = paste("R/norm_math.R · pl_scran_factors(counts)",
      "cl <- scran::quickCluster(sce, min.size = 100L)",
      "sce <- scran::computeSumFactors(sce, clusters = cl, sizes = seq.int(21L, 101L, 5L), positive = FALSE)",
      "sf <- BiocGenerics::sizeFactors(sce)\nsf <- sf / mean(sf)\nlog1p(y / sf[[barcode]])", sep = "\n"),
    sct = paste("R/norm_math.R · pl_trial_layer",
      "sctransform::vst(counts, vst.flavor = 'v2', min_cells = 5L,",
      "                 verbosity = 0, n_genes = min(2000L, nrow(counts)))", sep = "\n"))
  tagList(
    if (!is.null(info$seed)) p("Worker seed · ", info$seed, "."),
    if (x$method == "sct" && z$available) {
      # Distinguish the package training sample from all genes eligible for the residual ranking.
      arg <- info$arguments
      p("Direct vst v2 · ", info$solver, ". Minimum detections · ", arg$min_cells,
        ". Model sampling settings · n_genes = ", arg$n_genes, ", n_cells = ", pl_or(arg$n_cells, "all"),
        ". Eligible genes · ", length(info$eligible_genes), ". Saved residual rows · ", nrow(x$values),
        ". Floor rule · ", info$min_variance, ". Bounds · ", paste(pl_full(z$bounds), collapse = " to "),
        ". SingleCell Interactive ranks residual variance after fitting. Seurat’s SCTransform wrapper has separate defaults.")
    },
    p(if (is.null(info)) "Local code and versions" else "Recorded calculation", " · ", label, " · ", R.version.string),
    tags$pre(call),
    p(class = "small-muted", "Selected entry · R/normalization_trace.R · pl_method_trace. ",
      "Source · ", x$a$capture, " · ", x$a$id, "."))
}

# Present two measured examples only when each symbol maps unambiguously to a feature.
pl_lesson_pair <- function(a, barcode) {
  features <- a$run$features
  if (!isTRUE(barcode %in% a$run$retained)) return(NULL)
  ids <- lapply(c("IL7R", "CD79A"), function(symbol) features$feature_id[which(features$name == symbol)])
  if (!all(lengths(ids) == 1L)) return(NULL)                 # Never choose a duplicate symbol by position.
  one <- function(id, label) {
    # Use current depths and count source. These are explicit comparison rules independent of the chooser.
    t <- pl_method_trace(a, "pearson", id, barcode, info = list(theta = 100))
    fixed <- a$run$settings$target_fixed
    median <- stats::median(a$expr$totals)
    if (is.null(t$n)) return(NULL)
    tags$tr(tags$th(label, if (id != label) paste0(" · ", id)),
      tags$td(t$observed), tags$td(t$y), tags$td(t$gene_sum),
      tags$td(pl_sig(log1p(t$y * (fixed / t$n)), 8)), tags$td(pl_sig(log1p(t$y * (median / t$n)), 8)),
      tags$td(if (t$available) pl_sig(t$residual, 8) else "undefined"),
      tags$td(if (t$available) pl_sig(t$value, 8) else "excluded"))
  }
  tags$details(class = "pl-detail",
    tags$summary("How does normalization affect two genes in the same cell?"),
    p("This cell has ", a$expr$totals[[barcode]], " counts across all genes. The retained cells together have ",
      sum(a$expr$totals), ". Compare IL7R and CD79A below. Select either gene at the top to follow its calculation. ",
      "The Pearson residuals in this example use θ = 100."),
    div(class = "pl-overflow", tags$table(class = "table table-condensed",
      tags$thead(tags$tr(lapply(c("Gene", "Observed", "Input", "Gene total", "Fixed log", "Median log", "Raw r", "Clipped r"), tags$th))),
      tags$tbody(one(ids[[1]], "IL7R"), one(ids[[2]], "CD79A")))),
    p("Which number is the recorded count? Which measures a departure from the model?"))
}

# Keep the first view compact. The same controls work with a mouse, touch or a keyboard.
pl_lesson_body <- function(x, ns) {
  guide <- pl_method_guide(x$method)
  if (is.null(guide))
    return(p(class = "pl-note", "This is a diagnostic comparison. Select a normalization method to trace its values."))
  tagList(
    h4(class = "pl-sub", "What problem does this solve?"),
    p(strong(guide$question), " ", guide$use),
    p(strong("Assumption · "), guide$assumption, " ", strong("Check · "), guide$check),
    if (is.null(x$a$expr)) p(class = "pl-note", "Run through PCA to inspect a retained gene and barcode.")
    else pl_lesson_observation(x, ns, guide),
    p(class = "small-muted", prov("literature"), " ",
      tags$a(href = guide$url, target = "_blank", rel = "noopener noreferrer", guide$paper),
      if (x$method == "pearson") " · θ = 100 is a published choice. It was not estimated from these cells.",
      if (x$method %in% c("target_fixed", "target_median")) tagList(" · ",
        tags$a(href = "https://doi.org/10.1038/s41592-023-01814-1", target = "_blank", rel = "noopener noreferrer",
               "Transformation benchmark"),
        " · Shifted logs performed well on several tasks. Check the target on your data.")))
}

pl_lesson_observation <- function(x, ns, guide) {
  z <- pl_method_trace(x$a, x$method, x$gene, x$barcode, x$info, x$values)
  if (is.null(z$y)) return(p(class = "pl-note", z$reason))  # An excluded cell has no normalization denominator.
  work <- ns("nl_work")
  # A numerical tile opens exactly the calculation it describes. Keyboard focus reveals the units.
  tile <- function(label, number, tip) {
    tags$button(type = "button", class = "pl-step", title = tip, `data-tip` = tip, `data-pl-jump` = work,
                label, tags$b(pl_sig(number, 8)))
  }
  warnings <- unique(x$info$warnings)                        # Keep model warnings even when arithmetic matches perfectly.
  tags$div(`data-pl-gene` = x$gene, `data-pl-barcode` = x$barcode,
    p(strong(x$origin, " · ", pl_input_label(list(method = x$method))), " · ", x$gene, " in ", x$barcode),
    if (!identical(tolower(x$a$run$settings$units), "umi") && x$method %in% c("pearson", "sct"))
      p(class = "pl-note", "These models assume UMI counts. Confirm the measurement units before interpreting a deviation."),
    if (length(warnings)) p(class = "pl-block", "Fitting warning · ", warnings[1],
      if (any(grepl("converg|iteration limit|NaNs", warnings, ignore.case = TRUE)))
        " The solver reported numerical difficulty. A matching calculation does not establish convergence."
      else " Review the messages below before interpreting this fit."),
    if (x$method == "scran" && z$cells < 200L)
      p(class = "pl-note", "SingleCell Interactive requires 200 cells for min.size = 100, an app safeguard. ",
        "The PBMC 1k example supports this preview. A smaller dataset may need a different approach."),
    if (x$method == "sct" && !is.null(x$info$solver))
      p("Solver · ", x$info$solver, if (identical(x$info$solver, "nb_offset")) " · native fallback",
        ". Combined recipe · genes and values can both change."),
    div(class = "pl-flow",
      tile("Observed", z$observed, "Imported gene count in this barcode"),
      if (z$corrected) tile("Corrected input", z$y, "Estimated gene count after artifact correction"),
      tile("Depth", z$n, "Input counts across all measured RNA features in this cell"),
      if (!is.null(z$factor)) tile("Pooled factor", z$factor, "Estimated relative size, arithmetic mean one"),
      if (!is.null(z$mu)) tile("Expected", z$mu, "Model expectation in counts at this depth"),
      if (!is.null(z$target)) tile("Target", z$target, "Chosen scaling depth in counts"),
      # The matched log value is a reference, even when a different method is active.
      if (z$available && z$method == "freeman_tukey")
        tile("Log at same depth", z$log_value, "Natural log of one plus the same scaled count"),
      if (z$available) tile(if (z$method == "freeman_tukey") "Freeman–Tukey" else
        if (is.null(z$residual)) "Log value" else "Clipped residual", z$value, guide$unit)),
    if (!z$available) p(class = "pl-block", z$reason),
    if (x$method == "sct" && !z$available && length(x$genes)) {
      # Give an identifiable fitted feature when the selected row was outside the model.
      p("Try choosing ", strong(x$genes[1]), " in the gene selector to inspect a saved SCT value.")
    },
    pl_layer_detail(work, "Show the calculation, source rows and code", guide$unit,
      p(prov("observed"), " ", z$gene, " in ", z$barcode, " · ", z$observed, " of ", z$observed_n,
        " imported counts over ", z$features, " measured RNA features. Totals describe the measured panel."),
      if (z$corrected) p(prov("estimated"), " Corrected input · ", z$y, " of ", z$n,
        ". The correction changes the input to the model. Imported observations stay intact."),
      p(prov("chosen"), " ", pl_input_label(list(method = z$method)), " · ", z$cells, " retained cells."),
      if (z$available) pl_method_equation(z),
      if (z$available) p(prov("calculated"), " ", if (z$stored) "Verified against the saved layer · "
        else "Illustrative entry from the current counts · ", pl_full(z$value), ". ",
        if (!is.null(x$genes) && !z$gene %in% x$genes) "This gene did not enter that PCA."),
      if (length(warnings)) tags$ul(lapply(warnings, tags$li)),
      if (length(x$info$messages)) tags$pre(paste(unique(x$info$messages), collapse = "\n")),
      p("These rows use the current count source. Select a row to change the shared gene or barcode."),
      pl_layer_detail(ns("nl_column"), "Counts contributing to this barcode", "Inspect nonzero input rows and running totals.",
        pl_layer_rows(ns, "nl_genes", "gene")),
      pl_layer_detail(ns("nl_row"), "This gene across retained cells", "Inspect all input counts, including measured zeros.",
        pl_layer_rows(ns, "nl_cells", "barcode")),
      pl_lesson_source(x, z), math = TRUE),
    if (x$method %in% c("target_fixed", "target_median", "pearson")) pl_lesson_pair(x$a, x$barcode))
}

# Read the last successful result through the same identity check as the comparison panel.
pl_lesson_server <- function(input, output, session, ctx, shown, reference) {
  ns <- session$ns
  lesson <- reactive({
    a <- ctx$active()                                       # Hide obsolete results on any incompatible control edit.
    method <- pl_or(input$rp_change, "target_median")       # This is a draft choice until adoption.
    record <- shown()
    trial <- NULL
    if (!is.null(record) && identical(record$method, method) && identical(record$ref, reference()))
      trial <- ctx$registry$get(record$key)                  # Read cached values only. Never start a solver here.
    current <- identical(method, a$expr$method)
    origin <- if (!is.null(trial$fit)) "Completed preview" else if (current) "Active analysis" else "Method example"
    list(a = a, method = method, gene = ctx$gene(), barcode = ctx$barcode(), origin = origin,
         info = if (!is.null(trial$fit)) trial$info else if (current) a$normalization$info,
         values = if (!is.null(trial$fit)) trial$values else if (current) a$expr$values,
         genes = if (!is.null(trial$fit)) trial$fit$genes else if (current) a$fit$genes,
         token = if (!is.null(trial$fit)) record$key else a$key)
  })
  output$nl_body <- renderUI({
    if (identical(input$rp_change, "wagner"))
      return(tagList(p("Could gene selection be hiding a group? This preset uses the median retained total, then Freeman–Tukey on every varying RNA gene, centered without division by standard deviation. Euclidean distances can give more weight to genes with large differences. For a change of transform alone choose Freeman–Tukey square root."),
        p(class="small-muted","Use this as a sensitivity check. A change could come from several settings. ",
          tags$a(href="https://github.com/yanailab/knn-smoothing/blob/master/knn_smooth.py",
            target="_blank",rel="noopener","Wagner and Yan’s implementation"),
          " also smooths the counts. This app stops before that step.")))
    pl_lesson_body(lesson(), ns)
  })
  pl_pool_server(input, output, session, ctx, lesson)        # A pooled fit also provides a linked factor plot.

  # A click in an old table must not select an ID from a previous preview or capture.
  scope <- function(x) pl_hash(x$token, x$method, x$gene, x$barcode)
  valid <- function(x) {
    req(x$a$expr, isTRUE(x$gene %in% rownames(x$a$expr$counts)),
        isTRUE(x$barcode %in% colnames(x$a$expr$counts)))
  }
  output$nl_genes <- DT::renderDT({
    x <- lesson()
    valid(x)
    m <- x$a$expr$counts
    y <- as.numeric(m[, x$barcode])                        # Materialize just the selected column.
    keep <- which(y != 0)
    rows <- data.frame(Gene = rownames(m)[keep], Count = y[keep], Running = cumsum(y[keep]))
    pl_layer_table(rows, ns, "nl_genes", "gene", "nl_work", x$a$id, scope(x))
  })
  output$nl_cells <- DT::renderDT({
    x <- lesson()
    valid(x)
    m <- x$a$expr$counts
    y <- as.numeric(m[x$gene, ])                           # Keep true zeros in the selected gene's row.
    rows <- data.frame(Barcode = colnames(m), Count = y, Depth = unname(x$a$expr$totals))
    pl_layer_table(rows, ns, "nl_cells", "barcode", "nl_work", x$a$id, scope(x))
  })
  select <- function(event, kind) {
    x <- lesson()
    valid(x)
    req(identical(event$run, x$a$id), identical(event$scope, scope(x)), is.character(event$id), length(event$id) == 1L)
    if (kind == "gene" && event$id %in% rownames(x$a$expr$counts)) ctx$pick(gene = event$id)
    if (kind == "barcode" && event$id %in% colnames(x$a$expr$counts)) ctx$pick(barcode = event$id)
  }
  observeEvent(input$nl_genes_pick, select(input$nl_genes_pick, "gene"))
  observeEvent(input$nl_cells_pick, select(input$nl_cells_pick, "barcode"))
}
