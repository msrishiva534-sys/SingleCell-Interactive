# Both pages use the retained set from this run, including any manual review decisions.
pl_excluded_cell <- function(r, barcode) {
  if (!length(barcode) || barcode %in% r$retained) return(NULL)
  reason <- r$review$reasons[match(barcode,r$review$barcode)]
  p("Cell A (", barcode, ") was excluded before normalization. ",
    if (isTRUE(nzchar(reason,keepNA=TRUE))) paste0("Reason given in Quality control — ", reason, ". ")
    else "Check the supplied cell list and quality decisions. ",
    "Choose a retained Barcode above or review Quality control.")
}

# A and the gene follow Explore. Only B and the choice of units belong to this view.
pl_norm_cells_ui <- function(ns) {
  tags$details(class = "pl-card pl-layer pl-cells", open = NA,
    tags$summary(textOutput(ns("np_question"), inline = TRUE),
                 span(class = "np-hide", "Hide comparison"), span(class = "np-show", "Compare two cells")),
    uiOutput(ns("np_intro")),
    div(class = "pl-line",
      selectizeInput(ns("np_other"), "Cell B · search by number or barcode", choices = NULL),
      radioButtons(ns("np_mode"), "Compare", c("Gene counts" = "count", "Share of total (%)" = "share"),
                   inline = TRUE)),
    p(class = "small-muted np-hint", "Change Gene or Barcode (cell A) above. Cell B is only used here. Switching views keeps both cells and the analysis fixed."),
    uiOutput(ns("np_chart"), role = "status"))
}

# Compare the two selected records only. The source column numbers survive filtering and reordering.
pl_norm_cells_server <- function(input, output, session, ctx, gene_label) {
  ns <- session$ns
  gene <- reactive({
    g <- req(ctx$gene())
    req(g %in% rownames(ctx$run()$raw))
    gene_label(ctx$loaded(), g)
  })
  output$np_question <- renderText({
    # Keep the question useful for any gene. The chart below identifies the selected gene.
    if (isTRUE(ctx$loaded()$demo)) "What share of each bag is one color?"
    else "Did we detect more of this gene because we captured more RNA?"
  })

  # Populate the searchable menu only when this view is in use.
  choices <- reactive({
    req(identical(input$pill, "Normalize"))
    r <- ctx$run()
    index <- match(r$retained, colnames(r$raw))
    setNames(r$retained, paste("Cell", index, "·", r$retained))
  })
  observeEvent(choices(), {
    menu <- choices()
    ids <- unname(menu)
    b <- input$np_other
    if (!isTRUE(b %in% ids)) {
      # The main barcode picker starts with the first retained cell. Its reply may still
      # be in transit when this menu opens. Reserve that cell before choosing the second.
      a <- ctx$barcode()
      if (!isTRUE(a %in% ids)) a <- ids[1L]
      b <- head(setdiff(ids, a), 1L)
    }
    pl_select(session, "np_other", menu, b)
  })

  # These shortcuts select real columns in the small blood panel only. They supply no counts.
  example <- function(column) {
    if (!isTRUE(ctx$loaded()[["pbmc"]])) return(NULL)
    r <- ctx$run()
    ids <- colnames(r$raw)[c(24L, column)]
    if ("LYZ" %in% rownames(r$branch) && all(ids %in% r$retained)) ids
  }
  output$np_intro <- renderUI({
    if (isTRUE(ctx$loaded()$demo))
      return(p("Two bags can have different numbers of one pencil color just because one bag holds more pencils."))
    tagList(
      p("Cells can contain different amounts of RNA. We may also recover a different fraction from each cell. Compare the count for ",
        strong(gene()), " with its share of all counts in each cell."),
      if (length(example(25)) || length(example(67))) div(class = "pl-line np-examples",
        if (length(example(25))) actionButton(ns("np_try"), "Try LYZ · cells 24 and 25", class = "btn-primary btn-sm"),
        if (length(example(67))) actionButton(ns("np_contrast"), "Try LYZ · cells 24 and 67", class = "btn-sm"),
        span(class = "small-muted", "Sets the gene and both cells.")))
  })
  choose_example <- function(column) {
    ids <- req(example(column))
    ctx$pick(gene = "LYZ", barcode = ids[1])
    pl_select(session, "np_other", choices(), ids[2])
  }
  observeEvent(input$np_try, choose_example(25))
  observeEvent(input$np_contrast, choose_example(67))

  output$np_chart <- renderUI({
    r <- ctx$run()
    a <- ctx$barcode()
    if (length(r$retained) < 2L)
      return(tagList(pl_excluded_cell(r,a),p("This comparison needs two retained cells. Check which cells were kept in Quality control.")))
    req(a)
    if (!a %in% r$retained) return(pl_excluded_cell(r,a))
    b <- input$np_other
    if (!isTRUE(b %in% r$retained) || identical(a, b)) return(p("Choose a different retained cell for Cell B."))
    pl_norm_cells_chart(ns, r, ctx$gene(), gene(), c(a, b), input$np_mode, isTRUE(ctx$loaded()$demo))
  })
}

pl_norm_cells_chart <- function(ns, r, g, label, ids, mode, demo) {
  # Use the existing evidence trace so the selected counts and totals use the same active layer.
  pair <- lapply(ids, function(id) pl_measure(r, g, id))
  counts <- vapply(pair, "[[", numeric(1), "input")
  totals <- vapply(pair, "[[", numeric(1), "denominator")
  if (any(!is.finite(totals) | totals <= 0))
    return(p("A share needs a positive total for each cell. Check the totals in Quality control."))
  pct <- 100 * counts / totals
  # Keep tiny detections distinct from a true zero without exaggerating the bar length.
  percentages <- ifelse(pct > 0 & pct < 0.01, sprintf("%.3g%%", pct), sprintf("%.2f%%", pct))
  share <- identical(mode, "share")
  values <- if (share) pct else counts
  # Mark the top of the scale explicitly. A full-width percentage bar could imply 100%.
  limit <- max(pretty(c(0, values), n = 4))
  if (share) limit <- min(100, limit)
  widths <- if (limit > 0) 100 * values / limit else c(0, 0)
  index <- match(ids, colnames(r$raw))
  corrected <- identical(r$settings$artifact$layer, "corrected") || isTRUE(r$settings$amy_applied)
  # A zero can be consistent with missed molecules. A near tie is only a tie at the stated precision.
  finding <- if (all(counts == 0)) {
    if (demo) "This color has zero pencils in both bags."
    else "The count is zero in both cells. We cannot conclude the gene was silent."
  } else if (!share) {
    lead <- if (counts[2] == 2 * counts[1] && round(totals[2] / totals[1], 1) == 2)
      paste0("B has twice as many ", label, " counts and about twice as many counts overall.")
    else if (counts[2] == counts[1]) "Both have the same count."
    else paste(if (counts[2] > counts[1]) "B" else "A", "has more", label, "counts.")
    paste(lead, "Switch to Share of total (%) to see whether the bars still differ.")
  } else if (pct[1] == pct[2]) "The two shares are equal."
  else if (round(pct[1], 1) > 0 && round(pct[1], 1) == round(pct[2], 1)) {
    sprintf("Both shares round to %.1f%%. That’s about the same fraction of the recorded counts in each %s.", pct[1], if (demo) "bag" else "cell")
  } else if (sign(diff(counts)) != sign(diff(pct)) && diff(counts) != 0) {
    paste(if (counts[2] > counts[1]) "B" else "A", "has more", label, "counts but a smaller share because its total is larger.")
  } else paste(if (pct[2] > pct[1]) "B" else "A", "has the larger share of the total.")
  tagList(
    p(class = "np-axis",
      if (corrected) strong("Corrected estimates. ") else if (demo) "Classroom example. " else "Imported counts. ",
      "Each bar shows ", if (share) "the share of counts for " else "the count for ", strong(label),
      if (demo) " in one bag. " else " in one cell. ",
      if (demo) "Totals include every color. " else paste0("Totals include all ", fmt(nrow(r$branch)), " genes in this matrix. "),
      if (any(values > 0)) strong("Scale for this pair · 0 to ", if (share) paste0(format(limit, trim = TRUE), "%") else paste(fmt(limit), if (limit == 1) "count" else "counts"))),
    lapply(1:2, function(i) div(class = "np-row",
      div(strong(LETTERS[i], " · Cell ", index[i]), span(class = "small-muted", ids[i])),
      div(class = "pl-track", 'aria-hidden' = "true", div(style = sprintf("width:%.6f%%", widths[i]))),
      div(class = "np-value", if (share) strong(percentages[i], " "), span(fmt(counts[i]), " of ", fmt(totals[i]))))),
    p(class = "np-finding", strong(finding)),
    if (share && !demo) p("A share cannot tell us how many molecules were inside each living cell. Use Trace a gene to see whether the pattern repeats across more cells."),
    pl_layer_detail(ns("np_math"), "How did we get these shares?", "Follow each count back to the selected gene and cell.",
      p(if (demo) "Each count represents a pencil. " else if (corrected) "These are estimates after correcting for background RNA. "
        else if (identical(r$settings$units, "umi")) "A UMI count represents an RNA molecule identified using a molecular tag. "
        else "The measurement type is unknown. These shares use the supplied counts. ",
        "Find ", label, " in row ", match(g, rownames(r$raw)), " of the matrix. Divide by the column total, then multiply by 100 to get the percentage."),
      lapply(1:2, function(i) p(strong(LETTERS[i], " · ", ids[i]), " · column ", index[i],
        if (corrected) paste0(" · originally ", fmt(pair[[i]]$raw), " of ", fmt(sum(r$raw[, ids[i]])), " · corrected"),
        " · ", fmt(counts[i]), " ÷ ", fmt(totals[i]), " × 100 ≈ ", percentages[i])),
      p("Total-count normalization uses the same fraction. Instead of multiplying by 100 for a percentage, multiply by a common target. For example, at the sidebar target of ",
        fmt(r$target), ", A would have ", fmt(counts[1] / totals[1] * r$target, 2),
        " and B would have ", fmt(counts[2] / totals[2] * r$target, 2), " before taking the logarithm."),
      tags$details(tags$summary("Formula and R code"),
        p("Share (%) = 100 × gene count ÷ cell total. Run ", r$id, " · R ", as.character(getRversion()),
          " · Matrix ", as.character(utils::packageVersion("Matrix"))),
        tags$pre("counts <- r$branch[g, ids]\ntotals <- Matrix::colSums(r$branch[, ids, drop = FALSE])\n100 * counts / totals")),
      math = TRUE))
}
