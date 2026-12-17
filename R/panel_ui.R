# Stable input IDs keep the currently displayed study separate from the next panel draft.
pl_panel_inputs <- function(ns) {
  tagList(
    h4("Withhold several genes together"),
    pl_curve_inputs(ns),
    conditionalPanel(sprintf("output['%s']", ns("wh_demo")),
      p("Try the historical panel after PPBP and PF4 removal. The ranking was chosen on these same 80 cells. ",
        "Compare the first 16, 17, 41 or 42 genes to see whether Ward and Leiden agree."),
      div(class = "pl-line pl-settings",
        numericInput(ns("wh_prefix"), "First genes in ranking", 42, min = 2, max = 42, step = 1, width = "175px"),
        actionButton(ns("wh_panel_example"), "Run ranked panel", class = "btn-primary"))),
    div(class = "pl-line pl-settings",
      selectizeInput(ns("wh_panel_ids"), "Custom panel from the active fit", choices = character(),
        multiple = TRUE, width = "100%", options = list(placeholder = "Search by gene or ID · choose at least two")),
      actionButton(ns("wh_panel_run"), "Run custom panel")),
    uiOutput(ns("wh_panel_status"), role = "status"),
    div(class = "pl-line pl-settings",
      numericInput(ns("wh_draws"), "Draws per strategy", 5, min = 1, max = 100, width = "155px"),
      numericInput(ns("wh_control_seed"), "Control seed", 42, min = 0, step = 1, width = "130px"),
      numericInput(ns("wh_tolerance"), "Tolerance (%)", 10, min = 0, max = 100, width = "130px")),
    p(class = "small-muted", "Each panel run also tests equal-size random sets and attempts disjoint matches. ",
      "Tolerance is a user choice. More draws can be slow, especially with scran or SCTransform."),
    pl_layer_detail(ns("wh_label_details"), "Match within supplied cell types",
      "Add a complete barcode-to-group table for this capture.",
      p("Use a tab-separated file with capture, barcode and group columns. Use the displayed capture ID. ",
        "Include all retained cells. The app cannot verify that the annotations are independent."),
      fileInput(ns("wh_labels"), "Cell-type labels", accept = c(".tsv", ".txt")),
      actionButton(ns("wh_clear_labels"), "Clear labels")))
}

pl_panel_view <- function(ns) {
  conditionalPanel(sprintf("output['%s']", ns("wh_is_panel")),
    h4("How comparable were the controls?"),
    uiOutput(ns("wh_controls_summary")),
    plotOutput(ns("wh_control_plot"), height = "325px"),
    p(class = "small-muted", "One point per completed refit. Repeated sets may overlap. Only qualifying disjoint matches are shown as matched. ",
      "Uniform random sets can share genes with the target."),
    pl_layer_detail(ns("wh_panel_rows"), "Genes and their contributions in the selected cell",
      "Each measured feature contributes one row to the panel total.",
      p("Input is the accepted layer. Detected counts positive gene–cell observations in that layer. ",
        "Observed refers to the imported matrix. Inside and outside refer to the frozen group."),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_features")))),
    pl_layer_detail(ns("wh_control_rows"), "Every proposal and balance check",
      "Review overlaps, repeated sets, failed refits and missed tolerances before interpreting the plot.",
      uiOutput(ns("wh_explain_controls")),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_attempts"))),
      h5("Counts and detections by comparison group"),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_balance"))),
      h5("Control feature IDs"),
      div(style = "overflow-x:auto", DT::DTOutput(ns("wh_proposals")))))
}

# Report all best matches and name the denominators. Numeric labels are local to each fit.
pl_panel_summary <- function(x) {
  d <- x$counts
  r <- x$recipe
  k <- length(x$panel$ids)
  best <- function(m) {
    b <- m[m$best, ]
    paste(sprintf("%s · %d / %d (%d gained, %d lost)", b$after, b$shared, b$union,
                  b$n_after - b$shared, b$n_before - b$shared), collapse = " | ")
  }
  n <- sum(d$member)
  before <- sum(d$before[d$member])
  removed <- sum(d$input[d$member])
  hits <- sum(x$panel$profile$detected_in)
  tagList(
    h4("Panel · ", k, " genes · ", if (x$example) "ranked PBMC example" else "active reference"),
    if (x$example) p("PPBP and PF4 were removed first. The panel starts at 228 genes. ",
      "We ranked single omissions by the distance left between the group and outside PCA centroids. ",
      "This exploratory ranking favors genes selected on these same cells."),
    p("Frozen group ", strong(x$group), " · ", n, " of ", fmt(nrow(d)), " cells · ", x$capture, ". ",
      "Input counts in the original group ", strong(fmt(before)), " − ", fmt(removed), " = ",
      strong(fmt(before - removed)), " (", fmt(100 * removed / before, 2), "% removed)."),
    p(strong("Leiden "), best(x$matches), if (x$example) tagList(br(), strong("Ward "), best(x$panel$ward))),
    p("Directed links kept ", fmt(x$links$kept), " / ", fmt(x$links$links), " overall and ",
      fmt(sum(x$links$rows$kept[d$member])), " / ", fmt(sum(x$links$rows$before[d$member])), " from the group. ",
      "Positive gene–cell pairs inside ", fmt(hits), " / ", fmt(k * n), ", outside ",
      fmt(sum(x$panel$profile$detected_out)), " / ", fmt(k * (nrow(d) - n)), "."),
    p(if (r$corrected) "Corrected input estimates. " else "Imported counts. ",
      pl_input_label(list(method = r$method)),
      if (length(r$target_before)) paste0(" · target ", fmt(r$target_before), " → ", fmt(r$target_after)),
      " · PCA genes ", fmt(length(r$genes_before)), " → ", fmt(length(r$genes_after)), " · ",
      r$graph$npcs, " graph PCs · ", r$graph$metric, " · k = ", r$effective_k, "."),
    if (r$pairs > 0) p("Pooled marker AUC = ", fmt(r$wins), " / ", fmt(r$pairs), " = ", fmt(r$wins / r$pairs),
                       ". Each cell contributes the log-normalized sum of panel counts."),
    if (length(x$warnings)) p(class = "pl-block", paste(x$warnings, collapse = " ")))
}

# Separate balance, which is knowable before refitting, from the outcomes of successful fits.
pl_panel_diagnostics <- function(x) {
  settings <- x$recipe$panel
  s <- x$panel$controls$summary
  tried <- s$strategy == "matched"
  uniform <- !tried & s$status == "ok"
  good <- tried & s$status == "ok"
  required <- s$target_in[1] * (1 - settings$tolerance)
  ceiling_in <- s$max_in[1]
  tagList(
    p("Seed ", settings$seed, " · ", settings$draws, " attempts per strategy · ",
      fmt(100 * settings$tolerance), "% tolerance · ",
      if (settings$stratified) "supplied label groups checked." else "no external cell-type labels."),
    p(strong("Disjoint controls "), sum(good), " completed, ", sum(s$status == "unmatched"),
      " unmatched, ", sum(tried & s$status == "failed"), " failed refits. ",
      if (any(good)) paste("Median Leiden overlap", fmt(median(s$jaccard[good])))),
    if (is.na(ceiling_in)) p("Too few remaining genes for a disjoint panel.") else
      if (ceiling_in < required) p(class = "pl-block", "A match is impossible here. The panel removes ",
        fmt(s$target_in[1]), " counts inside the group. A disjoint panel of this size can contain at most ",
        fmt(ceiling_in), " counts here, before checking for empty cells. A match needs at least ", fmt(ceiling(required)), ".") else
      if (!any(s$matched)) p("No proposal met every limit. Another disjoint set may exist."),
    p(strong("Uniform size controls "), sum(uniform), " completed, ", sum(!tried & s$status == "failed"),
      " failed refits. ", if (any(uniform)) paste0("Median input counts left in the group ",
        fmt(median(sum(x$before[x$members]) - s$removed_in[uniform])), ". Median Leiden overlap ",
        fmt(median(s$jaccard[uniform])), ".")),
    p("Repeated proposals within strategy · ", sum(s$repeated), ". These comparisons cannot establish causation or significance."))
}

# Use the same denominators on both axes for the trial and every successful control.
pl_panel_plot <- function(x) {
  s <- x$panel$controls$summary
  before <- sum(x$before[x$members])
  removed <- sum(x$counts$input[x$counts$member])
  old <- par(mar = c(4.2, 4.6, 4.4, 1))
  on.exit(par(old))
  plot(NA, xlim = c(0, before), ylim = c(0, 1), xlab = "Input counts removed from the frozen group",
       ylab = "Best Leiden overlap", yaxt = "n", main = "")
  # Label both endpoints, including perfect membership recovery.
  axis(2, at = seq(0, 1, 0.25), las = 1)
  grid(ny = 4, col = "#e1e8ec")
  title(main = "Membership after panel removal", line = 2.5)
  cols <- c(random = "#5a80aa", matched = "#127467")
  ok <- s$status == "ok"
  points(s$removed_in[ok], s$jaccard[ok], col = cols[s$strategy[ok]], pch = ifelse(s$matched[ok], 17, 16))
  points(removed, max(x$matches$jaccard), pch = 23, bg = "#c85321", col = "#7e3112", cex = 1.5)
  # Keep the key above the plotting area and omit series with no scored refits.
  use <- c(TRUE, any(ok & !s$matched), any(ok & s$matched))
  legend("top", c("Target", "Uniform", "Matched")[use], pch = c(23, 16, 17)[use],
         col = c("#7e3112", cols)[use], pt.bg = "#c85321", horiz = TRUE, bty = "n",
         inset = c(0, -2.1 * par("csi") / par("pin")[2]), xpd = NA, cex = 0.88)
}

pl_panel_outputs <- function(output, ctx, result) {
  output$wh_is_panel <- reactive(!is.null(result()$panel))
  outputOptions(output, "wh_is_panel", suspendWhenHidden = FALSE)
  study <- reactive({
    x <- req(result())
    req(!is.null(x$panel))
    x
  })
  output$wh_controls_summary <- renderUI(pl_panel_diagnostics(study()))
  output$wh_control_plot <- renderPlot(pl_panel_plot(study()), res = 100)
  output$wh_explain_controls <- renderUI({
    c <- study()$panel$controls
    tagList(
      p("Each disjoint proposal pairs target genes to unused genes with similar log(1 + count) and log(1 + detections) ",
        "across the full set, inside and outside, and within supplied groups. The order varies with the seed. ",
        "Uniform draws ignore those constraints. Matched draws must pass every aggregate limit."),
      p("Relative error = absolute difference / target. A zero target requires zero and shows absolute error. ",
        "Balance uses input counts. A failed refit has no score. Medians include successful repeats."),
      if (length(c$labels)) p("Local label key · ", paste(names(c$labels), c$labels, sep = " = ", collapse = ", ")),
      if (length(c$errors)) p(class = "pl-block", paste(names(c$errors), unlist(c$errors), collapse = " · ")))
  })
  # Keep wide diagnostics searchable without reordering the underlying feature IDs.
  table <- function(data) DT::datatable(data, rownames = FALSE, escape = TRUE,
    options = list(order = list(), pageLength = 6, lengthChange = FALSE, scrollX = TRUE))
  output$wh_features <- DT::renderDT({
    x <- study()
    t <- x$panel$profile
    id <- ctx$barcode()
    if (isTRUE(id %in% x$ids)) {
      a <- ctx$active()                                        # Owner guards guarantee the same matrix.
      t <- data.frame(gene = t$gene, selected_observed = as.numeric(a$run$raw[t$gene, id]),
        selected_input = as.numeric(a$expr$counts[t$gene, id]), t[-1])
    }
    table(t)
  })
  output$wh_attempts <- DT::renderDT({
    s <- study()$panel$controls$summary
    first <- c("id", "status", "jaccard", "ward", "removed_in", "removed_out", "overlap", "repeated")
    table(s[c(first, setdiff(names(s), first))])
  })
  output$wh_balance <- DT::renderDT(table(study()$panel$controls$balance))
  output$wh_proposals <- DT::renderDT({
    sets <- study()$panel$controls$panels
    table(data.frame(id = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE)))
  })
}
