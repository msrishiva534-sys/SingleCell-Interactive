# A curve is opt-in because even a small panel can require many strict refits.
pl_curve_inputs <- function(ns) {
  tagList(
    checkboxInput(ns("wh_curve"), "Trace every removal step in two orders", FALSE, width = "100%"),
    conditionalPanel(sprintf("input['%s']", ns("wh_curve")),
      selectInput(ns("wh_alternative"), "Compare the panel order with", selectize = FALSE,
        choices = c("Reverse order" = "reverse", "One shuffle using the control seed" = "shuffle")),
      p("Choose 2–42 genes, then run either panel. Each order starts with the same group. ",
        "The custom panel follows the selected ID order. Two paths can add up to 82 refits. ",
        "Controls apply to the full panel only. Use Cancel comparison to stop.")))
}

# View controls address already saved rows. They do not submit a new job.
pl_curve_view <- function(ns) {
  conditionalPanel(sprintf("output['%s']", ns("wh_has_curve")),
    h4("When does the group change?"),
    uiOutput(ns("wh_curve_summary")),
    div(class = "pl-line pl-settings",
      selectInput(ns("wh_path"), "Removal order", c("Panel order" = "given"), selectize = FALSE, width = "190px"),
      selectInput(ns("wh_metric"), "Measure", selectize = FALSE, width = "245px",
        choices = c("Jaccard overlap" = "jaccard", "Original members recovered" = "recovery",
                    "Original share of match" = "purity"))),
    plotOutput(ns("wh_curve_plot"), height = "335px", click = ns("wh_curve_click")),
    p("Diamonds mark a change in the best group’s members since the preceding step, even when the score stays flat."),
    sliderInput(ns("wh_step"), "Select a step on the plot or move the slider", 0, 42, 42,
                step = 1, width = "100%", ticks = FALSE),
    uiOutput(ns("wh_curve_detail"), role = "status"),
    pl_layer_detail(ns("wh_curve_inspect"), "Which cells changed, and how do the groups compare?",
      "Inspect assignments, accepted counts and every competing overlap for this step.",
      selectInput(ns("wh_series"), "Inspect a partition", choices = character(), selectize = FALSE),
      uiOutput(ns("wh_transition")),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_curve_ids"))),
      h5("All candidate groups at this step"),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_curve_candidates"))),
      p("Rows marked best maximize Jaccard. A tie keeps every best group. ",
        "Adjacent changes need a unique best match at both steps. Split and merge use the frozen Leiden partition. ",
        "The download joins every assignment to its score by fit key.")),
    p("The tables and controls below describe the completed panel, regardless of the step above."))
}

# Escape all displayed values, including user-selected gene IDs. Ratios are rounded only at display.
pl_curve_table <- function(rows) {
  row <- function(i) tags$tr(lapply(rows, function(column) tags$td(as.character(column[i]))))
  div(style = "overflow-x:auto",
    tags$table(class = "table table-condensed",
      tags$thead(tags$tr(lapply(names(rows), function(label) tags$th(scope = "col", style = "white-space:nowrap", label)))),
      tags$tbody(lapply(seq_len(nrow(rows)), row))))
}

pl_curve_summary <- function(x) {
  plan <- x$curve$plan
  rows <- x$curve$scores
  best <- rows[rows$best, ]
  models <- unique(best$model)
  # A mismatch at zero predates withholding. Never assign it to the first omitted gene.
  first <- function(path) vapply(models, function(label) {
    m <- best[best$model == label & best$path == path, ]
    changed <- m$step[m$shared < m$union]
    if (!length(changed)) "Exact throughout" else if (!min(changed)) "Different at start" else paste("Step", min(changed))
  }, character(1))
  table <- data.frame(Method = models, Given = first("given"), Other = first(plan$alternative), row.names = NULL)
  names(table)[2:3] <- c(if (x$example) "Ranked order" else "Panel order",
    if (plan$alternative == "reverse") "Reverse order" else paste("Shuffle · seed", plan$shuffle_seed))
  tagList(
    p("First departure from the frozen ", length(x$members), " cells. A group can recover later."),
    pl_curve_table(table),
    if (plan$identical_orders) p(class = "pl-block", "This shuffle repeated the same order. Try another control seed."),
    p("Leiden uses the weighted neighbor graph. The numbers beside Leiden are the two seeds tested on each graph. ",
      if (x$example) paste0("Ward uses Euclidean distances on 30 PC scores. Its cuts stay at five groups and the ",
        "starting Leiden group count (", tail(plan$ward_cuts, 1), "). Equal counts can still give different memberships. "),
      "Changing the order tests timing within this panel. It gives no independent biological validation or causal threshold."),
    if (length(x$curve$warnings)) pl_layer_detail_warn(x$curve$warnings))
}

# Keep warnings beside the step that produced them. Local condition messages can include private IDs.
pl_layer_detail_warn <- function(messages) {
  tags$details(tags$summary("Review curve warnings"),
    lapply(names(messages), function(key) p(strong(key), " · ", paste(messages[[key]], collapse = " "))))
}

# Give each method its own row so identical scores remain visible. All rows span zero to one.
pl_curve_plot <- function(b, metric, step) {
  models <- unique(b$model)
  last <- max(b$step)
  old <- par(mar = c(3.7, if (max(nchar(models)) > 11) 9 else 7, 1.2, 1.4), mgp = c(2.2, 0.6, 0), tcl = -0.25)
  on.exit(par(old))
  plot.new()
  plot.window(xlim = c(0, last), ylim = c(0, length(models)), yaxs = "i")
  ticks <- pretty(c(0, last), n = 10)
  axis(1, at = unique(c(0, ticks[ticks > 0 & ticks < last - 1 & ticks == floor(ticks)], last)))
  title(xlab = "Number of genes withheld from the reference")
  abline(v = step, col = "#a8451a", lwd = 1.6, lty = 2)          # Highlight the inspected step on all rows.
  for (j in seq_along(models)) {
    m <- b[b$model == models[j], ]
    color <- if (startsWith(models[j], "Ward")) "#5b47a1" else "#0c7167"
    base <- length(models) - j + 0.14
    axis(2, at = base + c(0, 0.72), labels = c("0", "1"), las = 1, cex.axis = 0.8, tick = FALSE)
    mtext(models[j], side = 2, at = base + 0.36, line = 1, las = 1, cex = 0.82, col = color)
    abline(h = base + c(0, 0.72), col = "#dae3e8")
    y <- base + 0.72 * m[[metric]]
    # A tied maximum may correspond to several recoveries. Plot all points and break the line at ties.
    lines(m$step, ifelse(m$tied, NA_real_, y), col = color, lwd = 1.6)
    points(m$step, y, pch = 16, cex = 0.7, col = color)
    # Mark barcode turnover even if the displayed fraction has stayed constant.
    changed <- !is.na(m$entered) & m$entered + m$exited > 0
    points(m$step[changed], y[changed], pch = 23, bg = "#ffdca3", col = color, lwd = 1.6, cex = 1.2)
    here <- m$step == step
    points(m$step[here], y[here], pch = 1, col = "#a8451a", lwd = 1.8, cex = 1.65)
  }
}

# Explain the numerator before the ratio. A constant overlap can conceal wholesale outsider replacement.
pl_curve_detail <- function(x, m) {
  s <- m[1L, ]
  start <- sum(x$before[x$members])                           # Count depth is always measured on the frozen cohort.
  ratio <- function(d) paste0(m$shared, " / ", d, " (", fmt(100 * m$shared / d, 1), "%)")
  table <- data.frame(Model = paste0(m$model, ifelse(m$tied, " · tie", "")), Groups = m$groups,
    Recovered = ratio(m$n_before), "Original share" = ratio(m$n_after), Jaccard = ratio(m$union),
    Lost = m$n_before - m$shared, Gained = m$n_after - m$shared, check.names = FALSE)
  turnover <- !is.na(m$entered) & (m$entered + m$exited > 0)
  tagList(
    p(strong(paste("Step", s$step)), if (s$step) paste0("· last withheld ", s$gene, ".") else "· reference.",
      " Counts in the frozen group ", fmt(start), " − ", fmt(start - s$inside), " = ", strong(fmt(s$inside)),
      ". Outside ", fmt(s$outside), " left. Directed links kept ", fmt(s$links), " / ", fmt(x$links$links),
      " overall and ", fmt(s$links_in), " / ", fmt(sum(x$links$rows$before[x$counts$member])), " from the group.",
      if (is.finite(s$target)) paste0("Log target ", fmt(s$target), ".")),
    pl_curve_table(table),
    if (any(turnover)) p(strong("Since the previous step "), paste(sprintf("%s · %d entered, %d left",
      m$model[turnover], m$entered[turnover], m$exited[turnover]), collapse = " | ")),
    p("Each fraction starts with the shared cells. Divide by the original group for recovery, ",
      "by the new group for original share, or by all distinct members of either for Jaccard. ",
      "Lost and gained compare with the frozen group. These measures describe membership, not cell identity."),
    if (any(m$tied)) p("All groups tied for highest Jaccard are shown. Lines break at ties."))
}

# Bind outputs once. A new result replaces the ranges, while moving a slider only selects existing rows.
pl_curve_outputs <- function(input, output, session, result, ctx) {
  output$wh_has_curve <- reactive(!is.null(result()$curve))
  outputOptions(output, "wh_has_curve", suspendWhenHidden = FALSE)
  study <- reactive({
    x <- req(result())
    req(!is.null(x$curve))
    x
  })
  output$wh_curve_summary <- renderUI(pl_curve_summary(study()))
  path <- reactive({
    s <- study()$curve$scores
    chosen <- if (isTRUE(input$wh_path %in% s$path)) input$wh_path else "given"
    s[s$path == chosen, ]
  })
  step <- reactive({
    k <- input$wh_step
    if (isTRUE(k %in% path()$step)) k else max(path()$step)    # Handle delayed slider updates on smaller panels.
  })
  observeEvent(input$wh_curve_click, {
    n <- max(path()$step)
    k <- round(input$wh_curve_click$x)                         # A click selects the nearest calculated integer step.
    updateSliderInput(session, "wh_step", value = max(0, min(n, k)))
  })
  output$wh_curve_plot <- renderPlot({
    metric <- req(input$wh_metric)
    req(metric %in% c("recovery", "purity", "jaccard"))
    s <- path()
    pl_curve_plot(s[s$best, ], metric, step())
  }, res = 100)
  output$wh_curve_detail <- renderUI({
    s <- path()
    pl_curve_detail(study(), s[s$step == step() & s$best, ])
  })
  candidates <- reactive({
    s <- path()
    model <- if (isTRUE(input$wh_series %in% s$model)) input$wh_series else s$model[1]
    s[s$model == model & s$step == step(), ]
  })
  output$wh_transition <- renderUI({
    m <- candidates()
    p("Step ", step(), " · ", m$model[1], " · best matches ", paste(m$after[m$best], collapse = ", "),
      ". Previous refers to the preceding step in this order. A dash means there is no unique comparison.")
  })
  output$wh_curve_ids <- DT::renderDT({
    x <- study()
    m <- candidates()
    s <- path()
    prev <- s[s$model == m$model[1] & s$step == step() - 1L & s$best, ]
    # Pair barcodes directly instead of comparing the cluster numbers produced by two fits.
    labels <- x$curve$cells[, m$key[1]]
    member <- x$ids %in% x$members
    change <- rep("—", length(labels))
    status <- change
    if (sum(m$best) == 1L) {
      included <- labels == m$after[m$best]
      status <- ifelse(member, ifelse(included, "Kept", "Lost"), ifelse(included, "Gained", "Outside"))
      if (nrow(prev) == 1L) {
        was <- x$curve$cells[, prev$key] == prev$after
        change <- ifelse(was == included, "Same", ifelse(included, "Entered", "Left"))
      }
    }
    # Retrieve observations only for the displayed step. Avoid saving a dense count copy for each step.
    genes <- head(x$curve$plan$orders[[m$path[1]]], step())
    removed <- if (length(genes)) Matrix::colSums(ctx$active()$expr$counts[genes, x$ids, drop = FALSE]) else 0
    d <- data.frame(barcode = x$ids, group = labels, frozen = member, status = status, previous = change,
                    before = x$before, remaining = x$before - removed, row.names = NULL)
    show <- order(!change %in% c("Entered", "Left"), !member, x$ids)
    DT::datatable(d[show, ], rownames = FALSE, escape = TRUE, options = list(order = list(), pageLength = 8))
  })
  output$wh_curve_candidates <- DT::renderDT({
    m <- candidates()
    DT::datatable(m[c("after","shared","n_before","n_after","union","jaccard","best","tied","split","merge")],
      rownames = FALSE, options = list(order = list(), pageLength = 6)) |> DT::formatSignif("jaccard", digits = 6)
  })
}
