# Shared Explore panels. ID-bearing DT callbacks are in www/phase-layers.js.
# Only one matrix row or column is made dense at a time in these views.
pl_layer_detail <- function(id, title, tip, ..., math = FALSE) {
  tags$details(id = id, class = if (math) "pl-math" else "pl-detail",
               tags$summary(`data-tip` = tip, title = tip, title), ...)
}

pl_layer_rows <- function(ns, key, kind) {
  div(class = "pl-rows", `data-pl-kind` = kind, DT::DTOutput(ns(key)))
}

pl_layer_gate <- function(ns, ...) {
  tagList(
    conditionalPanel(sprintf("!output['%s']", ns("nm_ready")),
      p(class = "pl-note", "Click Run through PCA above to inspect the current QC and expression settings.")),
    conditionalPanel(sprintf("output['%s']", ns("nm_ready")), ...))
}

pl_layer_actions <- function(ns, key) {
  div(class = "pl-ops",
    tags$button(type = "button", class = "btn btn-sm btn-default",
                `data-pl-copy` = ns(key), "Copy calculation"),
    tags$button(type = "button", class = "pl-link", `data-pl-close` = "", "Back to results"),
    span(role = "status", class = "pl-rule"))
}

pl_norm_ui <- function(ns) {
  tagList(
    tags$head(tags$link(rel = "stylesheet", href = "phase-layers.css"),
              tags$script(src = "phase-layers.js", defer = NA)),
    pl_layer_gate(ns, div(class = "pl-card pl-layer",
      h4(class = "pl-question", "What is this gene’s share of the cell total?"),
      uiOutput(ns("nm_head"), class = "pl-state"),
      pl_layer_detail(ns("nm_math"), "Show the math · follow the selected count",
        "Compare the PCA input with a library-depth log reference using the same counts.",
        uiOutput(ns("nm_calc")), pl_layer_actions(ns, "nm_calc"),
        pl_layer_detail(ns("nm_sum"), "Show denominator · contributing genes",
          "Nonzero counts in this barcode. Running sums use input feature order.",
          uiOutput(ns("nm_den_rule")), pl_layer_rows(ns, "nm_den", "gene")),
        math = TRUE),
      h5(class = "pl-sub", "What changes when I switch targets?"),
      uiOutput(ns("nm_compare")),
      pl_layer_detail(ns("nm_gap"), "Why can one count matter more after logging?",
        "Compare the same hypothetical counts at this barcode’s depth.",
        uiOutput(ns("nm_gaps"))),
      pl_layer_detail(ns("nm_guide"), "Choose a target for the biological question",
        "Use the measurement and study design to decide.",
        tags$ul(class = "pl-steps",
          tags$li(strong("Did QC remove a group? "), "Use the same fixed target, for example 10,000, and all eligible RNA genes in both runs. Removing other cells can change the median."),
          tags$li(strong("Exploring one sample? "), "At the median depth, one count stays one before logging. Check the same markers under both targets. Match the full preprocessing recipe for a trained reference."),
          tags$li(strong("Is this a rare cell type? "), "Refit both targets with the same barcodes, genes, scaling, PC count and seed. Seek several compatible markers, ideally held out of PCA, in independent donors. Check depth, ambient RNA and mixed cells. A cleaner UMAP alone cannot validate identity."),
          tags$li(strong("Did treatment change expression? "), "Use compatible counts and model biological replicates. Relative shares can hide a global change in RNA. Check external calibration."))),
      h5(class = "pl-sub", "Inspect the same gene across barcodes"),
      div(class = "pl-ops",
        selectInput(ns("nm_filter"), "Visible rows only", selectize = FALSE,
          c("All retained" = "all", "Count above zero" = "positive",
            "Exactly one count" = "one", "Zero counts" = "zero",
            "Different log values" = "changed"))),
      uiOutput(ns("nm_rows_rule")),
      pl_layer_rows(ns, "nm_rows", "barcode")
    )))
}

pl_features_ui <- function(ns) {
  pl_layer_gate(ns, div(class = "pl-card pl-layer",
    h4(class = "pl-question", "Why does this gene enter or miss PCA?"),
    uiOutput(ns("fs_head"), class = "pl-state"),
    uiOutput(ns("fs_marker_action")),
    pl_layer_detail(ns("fs_math"), "Show the math · observed versus expected",
      "Rebuild the pooled share, one barcode’s contribution and the gene’s rank.",
      uiOutput(ns("fs_calc")), pl_layer_actions(ns, "fs_calc"),
      pl_layer_detail(ns("fs_parts"), "Show all barcode contributions",
        "Open a row to make it the selected barcode throughout Explore.",
        uiOutput(ns("fs_cells_rule")), pl_layer_rows(ns, "fs_cells", "barcode")),
      math = TRUE),
    h5(class = "pl-sub", "How much do counts depart from a common share?"),
    uiOutput(ns("fs_mask")),
    div(class = "pl-plot", plotOutput(ns("fs_curve"), height = "200px",
      click = ns("fs_curve_click"))),
    p(class = "pl-rule", "Each position is one gene, highest score first. Teal marks the selection and the amber ring follows your gene. Click a position or select its row below. Ties are ordered by feature ID for display."),
    div(class = "pl-ops",
      selectInput(ns("fs_filter"), "Visible genes only", selectize = FALSE,
        c("All RNA genes" = "all", "Selected mask" = "chosen", "Outside mask" = "out",
          "At cutoff" = "cut", "Above this gene" = "higher", "Tied with this gene" = "tied",
          "Zero variance" = "flat"))),
    uiOutput(ns("fs_rank_rule")), pl_layer_rows(ns, "fs_rank", "gene"),
    div(class = "pl-note", strong("Before interpreting a separation, "),
        "check whether high scores track damage, mitochondrial genes or sample preparation. ",
        "Change only the requested gene count and refit. Check which independent markers remain. ",
        "A high score alone cannot establish a cell type.")
  ))
}

pl_layer_exact <- function(x) sprintf("%.17g", x)
pl_layer_short <- function(x) format(signif(x, 6), trim = TRUE, big.mark = ",")
pl_layer_jump <- function(to, text, tip, value = NULL) {
  tags$button(type = "button", class = if (is.null(value)) "pl-link" else "pl-step",
              `data-pl-jump` = to, title = tip, text, if (!is.null(value)) tags$b(value))
}

pl_layer_table <- function(df, ns, key, kind, math, run, scope = "", decimals = integer()) {
  config <- jsonlite::toJSON(list(input = ns(paste0(key, "_pick")), kind = kind,
    math = ns(math), run = as.character(run), scope = as.character(scope)), auto_unbox = TRUE)
  table <- DT::datatable(df, escape = TRUE, rownames = FALSE, selection = "none",
    class = "compact stripe", options = list(pageLength = 6L, lengthChange = FALSE,
      order = list(), autoWidth = FALSE, search = list(regex = FALSE),
      language = list(emptyTable = "No rows match this view. Choose another filter.")),
    callback = DT::JS(sprintf("window.plLayerTable(table, %s);", config)))
  if (length(decimals)) DT::formatSignif(table, decimals, digits = 7) else table
}

# Align the two independent paths by ID before comparing the logged rows.
pl_layer_trace <- function(a, g) {
  e <- a$expr
  tab <- trace_gene(a$run$branch, g, e$target)          # Trace the saved reference even after a method switch.
  ids <- colnames(e$counts)
  stopifnot(setequal(ids, tab$barcode), !anyDuplicated(tab$barcode))
  tab <- tab[match(ids, tab$barcode), , drop = FALSE]
  tab$active <- as.numeric(e$log[g, ids])
  tab$share <- tab$input / tab$total
  middle <- stats::median(e$totals)
  tab$fixed <- log1p(tab$input * (10000 / tab$total))
  tab$median <- log1p(tab$input * (middle / tab$total))
  tab$delta <- tab$fixed - tab$median
  tab
}

pl_layer_gap <- function(depth, target, label) {
  L <- log1p(c(0, 1, 3) * (target / depth))
  gap <- diff(L)
  f <- pl_layer_short
  tagList(strong(paste0(label, " · ", f(target))),
    div(class = "pl-track", div(style = sprintf("width:%.8f%%", 100 * gap[1] / L[3]))),
    div(class = "pl-gap-label",
      span(paste0("0 → 1   ·   ", f(gap[1]))), span(paste0("1 → 3   ·   ", f(gap[2])))),
    tags$details(class = "pl-detail", tags$summary("Exact log distances"),
      p(sprintf("At target %s and total %s, L(x) = ln(1 + x × target / total).",
                pl_layer_exact(target), pl_layer_exact(depth))),
      p(sprintf("L(1) − L(0) = %s − 0 = %s. L(3) − L(1) = %s − %s = %s.",
                pl_layer_exact(L[2]), pl_layer_exact(gap[1]), pl_layer_exact(L[3]),
                pl_layer_exact(L[2]), pl_layer_exact(gap[2])))))
}

pl_layer_mask <- function(a) {
  m <- a$features
  m <- m[order(-m$deviance, m$gene, method = "radix"), , drop = FALSE]
  m$position <- seq_len(nrow(m))
  eligible <- which(m$deviance > 1e-9)
  cutoff <- if (length(eligible)) m$deviance[min(a$settings$n, length(eligible))] else NA_real_
  # A recipe can select different features while the deviance curve stays unchanged.
  if (is.null(m$deviance_selected)) m$deviance_selected <- m$selected
  m$at_cutoff <- !is.na(cutoff) & m$deviance_selected & m$deviance <= cutoff + 1e-10
  list(rows = m, cutoff = cutoff, eligible = length(eligible))
}

pl_layers_server <- function(input, output, session, active, gene, barcode, pick) {
  ns <- session$ns
  f <- pl_layer_short
  exact <- pl_layer_exact
  output$nm_ready <- function(...) !is.null(active())
  outputOptions(output, "nm_ready", suspendWhenHidden = FALSE)
  checked <- reactive({
    a <- active()
    validate(need(!is.null(a), "Run the current QC and expression settings to inspect these results."))
    a
  })
  g <- reactive({
    id <- gene()
    validate(need(length(id) == 1L && id %in% rownames(checked()$expr$counts),
                  "Select a gene in the current capture."))
    id
  })
  b <- reactive({
    id <- barcode()
    validate(need(length(id) == 1L && id %in% colnames(checked()$expr$counts),
                  "This barcode has no retained value. Check its QC decision or select a retained barcode."))
    id
  })
  # A stale browser event may land after a refit. Reject its run and context.
  listen <- function(key, kind, context = function() "") {
    force(key)
    observeEvent(input[[key]], {
      msg <- input[[key]]
      a <- active()
      req(!is.null(a), is.list(msg), identical(msg$run, as.character(a$id)),
          identical(msg$scope, as.character(context())), is.character(msg$id), length(msg$id) == 1L)
      if (kind == "gene" && msg$id %in% rownames(a$expr$counts)) pick(gene = msg$id)
      if (kind == "barcode" && msg$id %in% colnames(a$expr$counts)) pick(barcode = msg$id)
    })
  }
  listen("nm_rows_pick", "barcode", g)
  listen("nm_den_pick", "gene", b)
  listen("fs_rank_pick", "gene")
  listen("fs_cells_pick", "barcode", g)

  # Resolve selections before S4 matrix dispatch. Indexing by an unevaluated
  # reactive expression can convert an expected validation into a hard error.
  trace <- reactive({
    a <- checked()
    id <- g()
    pl_layer_trace(a, id)
  })
  focal <- reactive({
    z <- trace()
    z[match(b(), z$barcode), , drop = FALSE]
  })
  median_target <- reactive(stats::median(checked()$expr$totals))
  # Preserve the log lesson and label it separately whenever PCA used a different input.
  separate <- reactive(!pl_or(checked()$expr$method, "target_fixed") %in% pl_log_methods)
  output$nm_head <- renderUI({
    x <- focal()
    a <- checked()
    step <- function(text, value, tip) pl_layer_jump(ns("nm_math"), text, tip, f(value))
    div(`data-pl-gene` = g(), `data-pl-barcode` = b(),
      strong(g()), " in ", strong(b()), " · Full PCA uses ", strong(pl_input_label(a$expr)), ".",
      if (separate()) p("The calculation below uses a separate library-depth log reference. Open the math to compare both values."),
      p("Library-depth log target · ", strong(f(a$expr$target))),
      div(class = "pl-flow",
        step("Count", x$input, "Input matrix entry for this gene and barcode"),
        step("RNA total", x$total, "All RNA genes in the barcode, before selection"),
        step("Share", x$share, "Gene count divided by the RNA total"),
        step("Scaled", x$scaled, "Share times the target"),
        step("Natural log", x$active, "ln(1 + scaled value) in the library-depth reference")),
      p("Scaling compares relative abundance at a common depth. A zero stays zero. ",
        "A larger absolute amount of RNA per cell can disappear in this comparison."))
  })

  output$nm_calc <- renderUI({
    a <- checked()
    x <- focal()
    z <- trace()
    t <- a$expr$target
    err <- max(abs(z$active - z$logged))
    id <- g()
    bc <- b()
    raw <- as.numeric(a$run$raw[id, bc])
    ord <- order(z$total, z$barcode, method = "radix")
    mid <- unique(c((nrow(z) + 1L) %/% 2L, (nrow(z) + 2L) %/% 2L))
    m <- ord[mid]
    med <- median_target()
    tagList(
      p(class = "pl-rule", a$id, " · ", g(), " in ", b(), " · numbers below use up to 17 significant digits."),
      # Keep the method-specific fitted value next to the log illustration of the same count.
      if (separate()) tagList(pl_input_trace(a, id, bc), tags$code("pl_input_values(a$expr)"),
                              p(strong("Library-depth log reference"))),
      tags$ol(class = "pl-steps",
        tags$li("Uploaded count = ", exact(raw), ". Retained input = ", exact(x$input),
                ". Total across ", f(nrow(a$expr$counts)), " eligible RNA genes = ", exact(x$total), "."),
        tags$li("Share = ", exact(x$input), " ÷ ", exact(x$total), " = ", exact(x$share), "."),
        tags$li("Multiplier = ", exact(t), " ÷ ", exact(x$total), " = ", exact(x$multiplier),
                ". Scaled = ", exact(x$input), " × ", exact(x$multiplier), " = ", exact(x$scaled), "."),
        tags$li("Natural log = ln(1 + ", exact(x$scaled), ") = ", exact(x$active), ". ",
                "Reverse check with expm1(", exact(x$active), ") × ", exact(x$total), " ÷ ", exact(t),
                " = ", exact(expm1(x$active) * x$total / t), " input counts.")),
      p(strong(if (err <= 1e-10) "Trace agrees. " else "Trace mismatch. "),
        "Trace a gene gives ", exact(x$logged), ". Maximum absolute log difference over ",
        f(nrow(z)), " retained barcodes = ", exact(err), " (tolerance 10⁻¹⁰)."),
      p("The fixed comparison uses Seurat’s standard target of 10,000. ",
        "Sort all ", f(nrow(z)), " retained positive totals from low to high, then by barcode. ",
        paste(sprintf("Position %d · %s = %s", mid, z$barcode[m], exact(z$total[m])), collapse = ". "),
        ". Median = (", paste(exact(z$total[m]), collapse = " + "), ") ÷ ", length(m), " = ", exact(med), "."),
      p("Fixed log = ln(1 + ", exact(x$input), " × 10000 ÷ ", exact(x$total), ") = ", exact(x$fixed),
        ". Median log = ln(1 + ", exact(x$input), " × ", exact(med), " ÷ ", exact(x$total), ") = ",
        exact(x$median), ". Fixed minus median = ", exact(x$delta), "."),
      tags$code("expr <- pl_expression(run)"))
  })

  den <- reactive({
    e <- checked()$expr
    bc <- b()
    v <- as.numeric(e$counts[, bc])
    i <- which(v != 0)
    data.frame(Gene = rownames(e$counts)[i], Count = v[i], Running = cumsum(v[i]))
  })
  output$nm_den_rule <- renderUI({
    d <- den()
    p(class = "pl-rule", b(), " · ", f(nrow(d)), " nonzero rows of ", f(nrow(checked()$expr$counts)),
      ". Running totals follow matrix order before display sorting or search. Last sum = ",
      exact(tail(d$Running, 1L)), ". Select a row to follow that gene.")
  })
  output$nm_den <- DT::renderDT({
    pl_layer_table(den(), ns, "nm_den", "gene", "nm_math", checked()$id, b())
  })

  output$nm_compare <- renderUI({
    z <- trace()
    x <- focal()
    med <- median_target()
    t <- checked()$expr$target
    row <- function(label, target, value) {
      tags$tr(class = if (target == t) "hl",
        tags$td(label), tags$td(f(target)), tags$td(f(x$input * (target / x$total))), tags$td(f(value)))
    }
    tagList(
      div(class = "pl-overflow", tags$table(class = "calc",
        tags$thead(tags$tr(tags$th("Setting"), tags$th("Target"), tags$th("Scaled"), tags$th("Natural log"))),
        tags$tbody(row("Fixed", 10000, x$fixed), row("Median", med, x$median),
                   if (!t %in% c(10000, med)) row("Custom fixed", t, x$active)))),
      p("Highlighted rows match the library-depth log target. For ", strong(b()), ", the fixed log minus the median log is ",
        pl_layer_jump(ns("nm_math"), f(x$delta), "See the substitution for both targets"), ". ",
        "Only the target varies here. Neither preview refits PCA."),
      div(class = "pl-note", strong(paste0(f(sum(z$input > 0)), " / ", f(nrow(z)), " retained barcodes")),
          " have a positive input count for ", strong(g()), " at either target. ",
          f(sum(z$input == 1)), " have exactly one count. ",
          f(sum(z$delta != 0)), " log values change. ",
          "Check the one-count rows below against their depth before treating detection as evidence of identity."))
  })
  output$nm_gaps <- renderUI({
    x <- focal()
    depth <- if (x$total >= 3) x$total else 1000
    tagList(p(strong("Hypothetical example. "), "Compare 0, 1 and 3 counts at ",
        if (x$total >= 3) "the selected total of " else "an illustrative total of ", f(depth),
        ". Each bar spans the full log distance from 0 to 3. Teal shows the first step."),
      pl_layer_gap(depth, 10000, "Fixed"),
      pl_layer_gap(depth, median_target(), "Median"),
      p("Before logging, the 0 to 1 gap is half the 1 to 3 gap. A higher target makes the first gap relatively larger after logging. The median can be the higher target. Other genes, standardization and PCA can change which cells are closest."))
  })
  visible_rows <- reactive({
    z <- trace()
    keep <- switch(as.character(req(input$nm_filter)),
      positive = z$input > 0, one = z$input == 1, zero = z$input == 0,
      changed = z$delta != 0, rep(TRUE, nrow(z)))
    z[keep, , drop = FALSE]
  })
  output$nm_rows_rule <- renderUI({
    p(class = "pl-rule", g(), " · ", f(nrow(visible_rows())), " / ", f(nrow(trace())),
      " retained barcodes before search. Rows start in capture order. Share uses all RNA genes. ",
      "Δ = fixed log − median log. Click a row or press Enter to select its barcode and open the math above. ",
      "Sorting and searching affect only this view.")
  })
  output$nm_rows <- DT::renderDT({
    z <- visible_rows()
    d <- data.frame(Barcode = z$barcode, Count = z$input, Total = z$total, Share = z$share,
      "Log 10,000" = z$fixed, "Log median" = z$median, "Δ" = z$delta, check.names = FALSE)
    pl_layer_table(d, ns, "nm_rows", "barcode", "nm_math", checked()$id, g(), 4:7)
  })

  mask <- reactive(pl_layer_mask(checked()))
  # A subsequent change of normalization may keep the SCT-selected feature IDs.
  all_varying <- reactive(identical(checked()$normalization$info$feature_rule, "all_variable"))
  sct_mask <- reactive({
    rule <- checked()$normalization$info$feature_rule
    identical(checked()$expr$method, "sct") || any(grepl("sct", rule, ignore.case = TRUE))
  })
  feature <- reactive({
    m <- mask()$rows
    m[match(g(), m$gene), , drop = FALSE]
  })
  parts <- reactive({
    e <- checked()$expr
    id <- g()
    pl_deviance_terms(e, id)
  })
  output$fs_marker_action <- renderUI({
    a <- checked()
    if (!is.null(a$normalization))
      return(p(class="pl-rule","To change the marker list, return to the original run in Normalize first."))
    requested <- g() %in% a$settings$include_genes
    tagList(actionButton(ns("fs_marker_toggle"),
      if (requested) paste("Let rank decide for",g()) else paste("Always include",g(),"in PCA")),
      p(class="pl-rule","To choose several genes use Feature and PCA settings. Then click Run through PCA. ",
        "The count ranking and other selected genes stay fixed. Groups built with this marker need separate evidence to confirm their identity."))
  })
  output$fs_head <- renderUI({
    a <- checked()
    x <- feature()
    step <- function(text, value, tip) pl_layer_jump(ns("fs_math"), text, tip, value)
    div(`data-pl-gene` = g(), `data-pl-barcode` = if (length(barcode())) barcode() else "",
      strong(g()), " · ",
      if (isTRUE(x$marker_requested) && !g() %in% a[["fit"]]$genes && isTRUE(x$zero_variance))
        "Requested, but the values do not vary across these cells. This gene cannot separate them."
      else if (isTRUE(x$marker_added) && g() %in% a[["fit"]]$genes)
        "Used in PCA because you requested it. Its automatic rank is unchanged."
      else if (isTRUE(x$marker_requested) && g() %in% a[["fit"]]$genes)
        "Already included by the automatic rule. Your request does not give it extra weight."
      else if (!x$selected) "Outside the selected mask. Still available for marker checks."
      else if (g() %in% a[["fit"]]$genes) "Used in the full PCA."
      else if (x$zero_variance) "Excluded because its input values do not vary."
      else "Selected. No fitted PCA is available.",
      if (all_varying()) p("PCA uses all varying genes. Count deviance below is a separate diagnostic.")
      else if (sct_mask()) p("The fitted genes come from SCTransform residual variance. Count deviance below is a separate diagnostic."),
      div(class = "pl-flow",
        step("Pooled share", f(x$share), "Gene counts divided by all retained RNA counts"),
        step("Deviance", f(x$deviance), "Sum of departures from the common-share model"),
        step("Rank", if (is.na(x$rank)) "—" else f(x$rank), "Number of higher scores plus one"),
        step("Selected", if (x$selected) "Yes" else "No", "Feature mask for the current analysis")),
      p("This score compares counts with a constant gene fraction across retained barcodes. ",
        "Changing only the log target cannot alter this count ranking. Changing the retained cells can."))
  })

  output$fs_calc <- renderUI({
    a <- checked()
    x <- feature()
    d <- parts()
    m <- mask()
    i <- match(barcode(), d$barcode)
    n <- sum(d$total)
    gene_sum <- sum(d$count)
    total <- sum(d$contribution)
    higher <- sum(m$rows$deviance > x$deviance + 1e-10)
    term <- function(observed, expected) {
      if (observed == 0) return("0 (zero term)")
      sprintf("%s ln(%s/%s)", exact(observed), exact(observed), exact(expected))
    }
    tagList(
      p(class = "pl-rule", a$id, " · ", g(), " · one pooled count model for this capture."),
      p("Positive input counts in ", f(sum(d$count > 0)), " / ", f(nrow(d)),
        " retained barcodes. Gene counts ÷ all RNA counts = ",
        exact(gene_sum), " ÷ ", exact(n), " = ", exact(x$share), "."),
      if (!length(i) || is.na(i)) p("Pick a retained barcode below to inspect one contribution.")
      else {
        r <- d[i, ]
        tagList(
          # The input can be an estimate on a corrected layer.
          p(strong(r$barcode), " · input x = ", exact(r$count), ", total n = ", exact(r$total),
            ". Expected e = n × pooled share = ", exact(r$total), " × ", exact(x$share),
            " = ", exact(r$expected), " counts."),
          p("Compare this gene with the remaining genes. Binomial deviance = 2 × [x ln(x/e) + (n − x) ln((n − x)/(n − e))]. A zero observed term contributes zero by continuity. All-zero and all-count genes score zero."),
          p("2 × [", term(r$count, r$expected), " + ",
            term(r$total - r$count, r$total - r$expected), "] = ", exact(r$contribution), " (unitless)."))
      },
      p("Sum of ", f(nrow(d)), " barcode contributions = ", exact(total),
        ". Ranked score = ", exact(x$deviance), ". Absolute numerical difference = ",
        exact(abs(total - x$deviance)), ". ",
        if (!is.na(x$rank)) paste0("Rank = 1 + ", higher, " higher scores = ", x$rank, ". ")
        else "This score has no positive rank. ",
        "Use the “Above this gene” filter below to inspect higher scores."),
      p("For count deviance, scores above 10⁻⁹ are eligible. Scores within 10⁻¹⁰ are treated as tied. ",
        if (!is.na(m$cutoff)) paste0("The score at position ", min(m$eligible, a$settings$n),
          " is ", exact(m$cutoff), ". Include eligible scores at least ", exact(m$cutoff - 1e-10), ".")
        else "There is no positive cutoff."),
      p("A gene is treated as constant when its input range is at most 16 times machine precision times its largest absolute input. This avoids dividing by numerical noise."),
      tags$code(sprintf("features <- pl_features(expr, n = %dL%s)", a$settings$n,
        if (length(a$settings$include_genes)) paste0(", include_genes = ",
          paste(deparse(a$settings$include_genes), collapse=" ")) else "")),
      tags$br(), tags$code(sprintf("pl_deviance_terms(expr, %s)", encodeString(g(), quote = '"'))))
  })

  output$fs_cells_rule <- renderUI({
    p(class = "pl-rule", g(), " · ", f(nrow(parts())), " retained barcodes including zeros. ",
      "Largest contributions first. Expected counts use the pooled fraction above. ",
      "Select any row for its arithmetic. Search and sorting leave the pooled fraction unchanged.")
  })
  output$fs_cells <- DT::renderDT({
    d <- parts()
    d <- d[order(-d$contribution, d$barcode, method = "radix"), , drop = FALSE]
    d <- d[, c("barcode", "count", "total", "expected", "contribution")]
    names(d) <- c("Barcode", "Count", "Total", "Expected", "Contribution")
    pl_layer_table(d, ns, "fs_cells", "barcode", "fs_math", checked()$id, g(), 4:5)
  })
  output$fs_mask <- renderUI({
    a <- checked()
    x <- mask()
    m <- x$rows
    div(class = "pl-note",
      strong(paste0(f(sum(m$selected)), " / ", f(nrow(m)), " genes selected. ")),
      if (length(a$settings$include_genes))
        p(f(sum(m$marker_added)), " genes added by request beyond the automatic list. ",
          f(sum(m$marker_requested & !m$gene %in% a[["fit"]]$genes)), " requested genes are outside the fit. ",
          "The ranking and dashed line still show the automatic count rule."),
      if (all_varying()) p("This fit uses all varying genes. The dashed cutoff shows which genes a separate count-deviance selection would keep. It did not limit this fit.")
      else if (sct_mask()) p("Teal marks the genes selected by SCTransform residual variance plus eligible markers you requested. The dashed line marks the separate count-deviance cutoff."),
      if (all_varying() || sct_mask()) "For comparison only, the count-deviance rule requested " else "Requested ",
      f(a$settings$n), ". ", f(x$eligible), " have eligible scores. ",
      if (x$eligible > 0) paste0(f(sum(m$at_cutoff)), " at the cutoff of ", f(x$cutoff),
        ", including all ties. ") else "No eligible scores. ",
      if (is.null(a$normalization))
        paste0(f(sum(m$selected & m$zero_variance)), " selected genes excluded for zero log variance. "),
      if (!is.null(a[["fit"]])) paste0(f(length(a[["fit"]]$genes)), " used in PCA.")
      else paste("PCA unavailable.", a$fit_error))
  })

  output$fs_curve <- renderPlot({
    m <- mask()$rows
    i <- match(g(), m$gene)
    v <- log1p(m$deviance)
    graphics::par(mar = c(3.4, 3.8, .7, .85), mgp = c(2, .6, 0), las = 1,
                  fg = "#627488", col.axis = "#405362", col.lab = "#213a4e", cex = .87)
    graphics::plot(m$position, v, type = "n", bty = "l", xlab = "Gene position",
      ylab = "ln(1 + deviance)", ylim = c(0, max(1e-6, v) * 1.04))
    graphics::lines(m$position, v, col = "#92a5b0", lwd = 1.7)
    graphics::points(m$position, v, col = ifelse(m$selected, "#0f6e64", "#7b8fa0"),
                     pch = 16, cex = if (nrow(m) < 150) 1 else .45)
    # The vertical axis is count deviance, so its cutoff must use the deviance mask.
    if (any(m$deviance_selected)) graphics::abline(v = sum(m$deviance_selected) + .5, lty = 3, col = "#0f6e64")
    graphics::points(i, v[i], col = "#ad5600", pch = 1, lwd = 2.5, cex = 1.9)
  }, res = 96)
  observeEvent(input$fs_curve_click, {
    req(!is.null(active()))
    i <- round(input$fs_curve_click$x)
    m <- mask()$rows
    req(length(i) == 1L, is.finite(i), i >= 1, i <= nrow(m))
    pick(gene = m$gene[i])
  })

  rank_rows <- reactive({
    m <- mask()$rows
    keep <- switch(as.character(req(input$fs_filter)),
      chosen = m$selected, out = !m$selected, cut = m$at_cutoff,
      higher = m$deviance > feature()$deviance + 1e-10,
      tied = abs(m$deviance - feature()$deviance) <= 1e-10,
      flat = m$zero_variance, rep(TRUE, nrow(m)))
    m[keep, , drop = FALSE]
  })
  output$fs_rank_rule <- renderUI({
    p(class = "pl-rule", f(nrow(rank_rows())), " / ", f(nrow(mask()$rows)),
      " RNA genes before search. Highest score first. Search ID or name. ",
      "Share pools counts across retained barcodes. Flat means zero log variance. ",
      "Select a row or press Enter for its calculation above. This does not refit PCA.")
  })
  output$fs_rank <- DT::renderDT({
    a <- checked()
    m <- rank_rows()
    meta <- a$run$features
    key <- match(m$gene, meta$feature_id)
    yes <- function(x) ifelse(x, "Yes", "No")
    rows <- data.frame(ID = m$gene, Name = meta$name[key], Rank = m$rank, Share = m$share,
      Deviance = m$deviance, Selected = yes(m$selected), Flat = yes(m$zero_variance),
      MT = ifelse(is.na(meta$is_mt[key]), "?", yes(meta$is_mt[key])))
    if (length(a$settings$include_genes)) {
      rows$Requested <- yes(m$marker_requested)
      rows$Added <- yes(m$marker_added)
      rows$Fitted <- yes(m$gene %in% a[["fit"]]$genes)
    }
    pl_layer_table(rows, ns, "fs_rank", "gene", "fs_math", a$id, decimals = 4:5)
  })
}
