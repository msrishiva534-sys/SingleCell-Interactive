# Shared Normalize and Counts & models lesson. Only the data section reads cell measurements.
pl_research_guide_ui <- function(ns) {
  div(class = "pl-card pl-layer",
    h3(class = "pl-question", "How do the normalization methods work?"),
    p("Normalization puts cells on a comparable scale. First, check what could make their counts differ."),
    uiOutput(ns("gd_head")),
    tags$details(id = ns("gd_data"), class = "pl-math",
      tags$summary("Do a few genes dominate some cells? How often are genes undetected?"),
      p("Depth is the total across the genes in this matrix. Change the view to inspect another property. Split the summary to compare groups. Neither control changes the counts or cells in your analysis."),
      div(class = "pl-line",
        selectInput(ns("gd_view"), "What should we compare?", c(
          "Total counts per cell" = "total", "Detected genes per cell" = "genes",
          "Share from the top gene" = "top1", "Share from the top 5" = "top5",
          "Share from the top 10" = "top10", "Share from the top 20" = "top20",
          "Average gene count and variation" = "mean"), width = "275px"),
        selectInput(ns("gd_group"), "Split the summary by", c("All retained cells" = "all",
          "Sample" = "sample", "Batch" = "batch", "Donor" = "donor"), width = "205px")),
      uiOutput(ns("gd_axis")), plotOutput(ns("gd_plot"), height = "275px",brush=pl_brush(ns,"gd_plot","x")),
      uiOutput(ns("gd_observation")),
      tags$details(tags$summary("What does this comparison suggest about my data?"),
                   uiOutput(ns("gd_story"))),
      uiOutput(ns("gd_group_note")),
      DT::DTOutput(ns("gd_summary")),
      uiOutput(ns("gd_subset_controls")),
      tags$details(tags$summary("Follow a cell or gene back to its counts"),
        p("Click a cell row to select that barcode and its highest-count gene. Click a gene row to change just the gene. You can also use the Gene and Barcode menus above."),
        DT::DTOutput(ns("gd_cells")), uiOutput(ns("gd_leaders")), DT::DTOutput(ns("gd_genes"))),
      tags$details(tags$summary("How do we calculate these numbers?"),
        uiOutput(ns("gd_worked")),
        p("Each total sums a column of the retained matrix. Detection means a positive count. The zero fraction divides all zero entries by genes × cells. A zero could reflect missed RNA, or a cell that produced none."),
        p("For each cell, sort gene counts from largest to smallest. Divide the sum of the first 1, 5, 10 or 20 by the cell total. Tied genes follow matrix order. With fewer genes, include every available count. Zero totals have no share."),
        p("For each gene, average across all retained cells including zeros. Variance measures spread. Subtract the average from each count, square the differences, sum and divide by the number of cells minus one. One cell has no sample variance."),
        p("Percentiles mark positions in sorted values. We interpolate between adjacent observations using R’s default quantile rule. The 90th-to-10th ratio uses only positive totals. Group summaries use the same rules within each label."))),
    tags$details(id = ns("gd_cards"), class = "pl-math",
      tags$summary("What does each method assume about my cells?"),
      p("Open a question. Click Try this method to change the menu below. Nothing runs until you ask for a preview."),
      lapply(names(pl_guide_methods()), function(key) {
        guide <- pl_method_guide(key)
        tags$details(tags$summary(pl_guide_methods()[[key]]$name),
          p(strong("When to try it. "), guide$use),
          p(pl_guide_methods()[[key]]$explain),
          pl_biology_examples(key),
          p(strong("What does this assume? "), guide$assumption),
          p(strong("How to check. "), guide$check),
          if (key == "scran") p("Preview scran. On the factor plot, both sets of divisors average one. Relative depth is the cell total divided by the average total. A dot above the diagonal means scran will divide this cell’s counts by a larger number."),
          div(class = "pl-line", actionButton(ns(paste0("gd_choose_", key)), "Try this method", class = "btn-sm"),
            tags$a(href = guide$url, target = "_blank", rel = "noopener", guide$paper)))
      }), uiOutput(ns("gd_selected"), role = "status")),
    tags$details(id = ns("gd_lab"), class = "pl-math",
      tags$summary("Try four small experiments before deciding"),
      p(strong("Synthetic examples. "), "These numbers are invented for practice. No control here changes your sample or your analysis."),
      selectInput(ns("gd_demo"), "Choose an experiment", c(
        "A · Does one count tell us much?" = "A", "B · One dominant gene" = "B",
        "C · Why pool cells?" = "C", "D · Can we tell what changed?" = "D"), width = "340px"),
      conditionalPanel(sprintf("input['%s'] === 'A'", ns("gd_demo")),
        p("Increase Total counts while leaving both share controls fixed. Look for the blue distribution to narrow. Then lower θ to give the orange model more scatter."),
        div(class = "pl-line",
          sliderInput(ns("gd_n"), "Total counts", 10, 5000, 100, step = 10, width = "205px"),
          sliderInput(ns("gd_p"), "Expected share (%)", .1, 15, 2, step = .1, width = "205px"),
          sliderInput(ns("gd_fold"), "Observed / expected share", 0, 4, 2, step = .1, width = "205px"),
          sliderInput(ns("gd_theta"), "Extra scatter setting (θ)", 1, 200, 100, step = 1, width = "205px")),
        p("Height gives the chance of each whole count. Blue shows random sampling with a fixed total. Orange allows more variation. Read shares on the left and steps above or below the expected count on the right. Each step is the typical scatter in the orange model."),
        p("Gray marks the expected value. Dashed green marks the chosen share. The triangle marks the nearest whole count."),
        checkboxInput(ns("gd_full"),"Show the full 0–100% scale on the left", FALSE),
        p(class="small-muted","The closer view follows your chosen shares. Changing the total keeps that scale fixed so you can compare widths. Switch to the full view to check the tails."),
        div(class = "pl-split", plotOutput(ns("gd_prop"), height = "275px"),
            plotOutput(ns("gd_score"), height = "275px")),
        uiOutput(ns("gd_math")),
        tags$details(tags$summary("Read the probabilities for each possible count"),
          p("Rows cover the plotted range and all but at most one millionth of the upper probability tail. A fraction above 100% is possible only under the orange approximation."),
          DT::DTOutput(ns("gd_mass")))),
      conditionalPanel(sprintf("input['%s'] === 'B'", ns("gd_demo")),
        p("The two cells have identical A and B counts. Increase C in the second cell and watch what happens to A’s share."),
        sliderInput(ns("gd_dominant"), "Cell 2 · gene C counts", 0, 500, 90), uiOutput(ns("gd_bias"))),
      conditionalPanel(sprintf("input['%s'] === 'C'", ns("gd_demo")),
        p("A pool temporarily combines cells, gene by gene. Pool 1 contains cells I and II. Pool 2 contains II and III. Cell II is the overlap. Change gene C in cell III and follow what changes in the sums and their shared reference."),
        sliderInput(ns("gd_pool"), "Cell III · gene C counts", 1, 20, 4), uiOutput(ns("gd_pools"))),
      conditionalPanel(sprintf("input['%s'] === 'D'", ns("gd_demo")),
        p("Start at 1 to see the original amounts. Try 2 to halve C in one experiment and double A and B in the other. Compare the last two columns."),
        selectInput(ns("gd_amplify"), "Factor of change", choices = c(1,2,3,4,5,6), selected = 2),
        uiOutput(ns("gd_same")))))
}

# Keep these prompts tied to the real chooser. The existing method lesson supplies its trace and sources.
pl_guide_methods <- function() list(
  target_median = list(name = "Median log · Is a typical cell a useful scale?",
    explain = "Divide the gene count by its cell total to get the share, multiply by the middle cell total, add one and take the natural log. Adding one keeps zeros at zero after logging. The log shrinks large differences. Seeing 1 of 10 and 100 of 1,000 gives equal shares, but the first share is less precise. Try experiment A."),
  target_fixed = list(name = "Fixed log · What if I used the same target in every run?",
    explain = "Use the same target in different runs. Before logging, changing the target scales all straight-line distances by the same factor. Nearest cells stay nearest. After adding one and taking the log, gaps change unevenly, especially at low counts. PCA and neighbors can change."),
  freeman_tukey = list(name = "Freeman–Tukey · Would a square root change my result?",
    explain = "Scale the counts first. Take the square root of the scaled count and of that count plus one. Add them and subtract one to preserve zeros. Compare with a log at the same target to isolate the effect of the curve."),
  scran = list(name = "scran · Could a few genes be misleading us?",
    explain = "When many genes have zero counts, scran temporarily groups similar cells into pools. A cell can belong to several pools. For example, a pool containing cells 1 and 2 shares cell 2 with a pool containing cells 2 and 3. scran uses these shared cells to estimate a separate divisor for each cell. Try experiments B and C."),
  pearson = list(name = "Analytic Pearson · Is this count surprising for this depth?",
    explain = "Assume the same share for each cell. Multiply the pooled share by this cell’s total. Subtract that expectation from the count and divide by the typical scatter. The negative binomial model uses one shared scatter setting. Clipping caps extremes. The same share at greater depth can give a larger score. A score is neither a p-value nor proof of differential expression. Try A."),
  sct = list(name = "SCTransform v2 · Do different genes have different noise levels?",
    explain = "A negative binomial model lets counts vary around a depth-dependent expectation. Version 2 fixes the depth slope and steadies gene-specific scatter estimates with information across genes. A minimum variance limits extreme scores for weak signals. Here genes detected in fewer than five cells are excluded. The aim is more comparable scatter. Some real variation can shrink too. This workflow ranks genes by residual variance, so both the values and the genes can change."))

# Horizontal axis changes units but uses the same discrete outcomes in both views.
# The share scale cannot change with the number of captured molecules.
pl_guide_span <- function(x, full=FALSE) {
  if (isTRUE(full)) return(100)
  min(100,max(10,5*ceiling(max(x$p,x$target)*40)))
}

pl_guide_plot_mass <- function(x, standard, full=FALSE) {
  convert <- function(k) if (standard) (k - x$mu)/x$sd else 100*k/x$n
  grid <- convert(x$k)
  goal <- convert(x$n*x$target)
  range_x <- if (standard) range(-4, 4, 1.1*goal, 1.1*convert(x$observed)) else c(0, pl_guide_span(x,full))
  graphics::par(mar = c(4,4,2,1), mgp = c(2.3,.6,0), las = 1, cex = .85)
  graphics::plot(grid, x$bin, type = "n", ylim = c(0,max(x$bin,x$nb)*1.15), xlim = range_x,
    main = if (standard) "Distance from expected" else "Share of captured counts", xaxs = "i",
    xlab = if (standard) "Typical steps (NB standard deviations)" else "Share (%)", ylab = "Probability")
  graphics::segments(grid, 0, grid, x$bin, col = "#2463a5", lwd = 2)
  graphics::segments(grid, 0, grid, x$nb, col = "#dc6317", lwd = 1)
  graphics::abline(v = convert(x$mu), col = "#354656", lwd = 2)
  graphics::abline(v = goal, lty = 2, col = "#00735c", lwd = 2)
  graphics::points(convert(x$observed), max(x$bin, x$nb)*1.07, pch = 17, col = "#00735c", xpd = NA)
}

pl_guide_work <- function(x) {
  mu <- x$mu
  n <- x$n
  p <- x$p
  k <- x$observed
  probability <- function(x) if (x == 0) "below machine precision" else format(x, digits = 4)
  # Distinguish a fractional target from an observed, integer molecule count.
  tagList(
    p("Expected ", strong(pl_sig(mu)), " counts. At the chosen ", pl_pct(x$target,1),
      " share, ", pl_sig(n*x$target), " rounds to ", strong(k), " counts (", pl_pct(k,n), "). ",
      "That is ", strong(pl_sig(x$score,4)), " typical steps from expected under the orange model."),
    p("More counts can make the same gap in shares harder to explain by chance. Extra variation can weaken that effect. This score cannot identify the cause."),
    tags$details(tags$summary("Check the probabilities and the arithmetic"),
      p("The binomial model gives each of ", fmt(n), " captured molecules a chance ", pl_sig(p), " of belonging to this gene. Its variance is ",
        fmt(n), " × ", pl_sig(p), " × (1 − ", pl_sig(p), ") = ", pl_sig(n*p*(1-p)), "."),
      p("Both models expect ", fmt(n), " × ", pl_sig(p), " = ", pl_sig(mu), ". Variance describes squared spread. For the negative binomial (NB) it is ",
        pl_sig(mu), " + ", pl_sig(mu), "² ÷ ", pl_sig(x$theta), " = ", pl_sig(x$variance),
        ". One typical step, the standard deviation, is √", pl_sig(x$variance), " = ", pl_sig(x$sd), "."),
      p("Chosen share = ", pl_pct(p,1), " × ", pl_sig(x$target/p), " = ", pl_pct(x$target,1),
        ". Its unrounded count is ", fmt(n), " × ", pl_sig(x$target), " = ", pl_sig(n*x$target), ". Halfway counts round to the nearest even integer."),
      p("The signed score is (", k, " − ", pl_sig(mu), ") ÷ ", pl_sig(x$sd), " = ", pl_sig(x$score), ". A negative result means fewer counts than expected."),
      p("Chance of exactly ", k, " counts · binomial ", probability(x$bin[k+1L]), " · NB ", probability(x$nb[k+1L]), ". ",
        "The NB model is an approximation here. It can put probability above the cell total. That part lies outside the share plot. The second plot zooms in on the center and the chosen share."),
      tags$pre(sprintf("dbinom(%d, size = %d, prob = %g)\ndnbinom(%d, size = %g, mu = %g)", k, n, p, k, x$theta, mu))))
}

pl_guide_bias_lesson <- function(v) {
  a <- pl_guide_bias(30)
  b <- pl_guide_bias(v)
  tab <- function(x, cell) data.frame(Cell = cell, Gene = x$gene, Count = x$raw, Total = sum(x$raw),
    Share = sprintf("%.2f%%",100*x$share), Per100 = round(x$per100,3), Log = round(x$log,3))
  tagList(div(class = "pl-overflow", calc_table(rbind(tab(a,1), tab(b,2)))),
    p("A ÷ B stays 10 ÷ 20 = 0.5. Cell 2’s A share is now 10 ÷ ", sum(b$raw), " = ", pl_pct(10,sum(b$raw)),
      ". Per100 multiplies that share by 100. Log takes the natural log of one plus Per100."),
    p("As C rises, A’s share falls while its count stays at 10. An active gene can change a whole cell’s total. We would need more evidence to tell whether A itself changed in a living cell."),
    p("Two cells cannot support this app’s scran workflow. It requires at least 200 cells. Preview scran on a larger sample to compare its estimated factors with total counts."))
}

pl_guide_pool_lesson <- function(v) {
  x <- pl_guide_pools(v)
  display <- function(m) div(class = "pl-overflow", calc_table(
    data.frame(Label = rownames(m), round(m, 4), row.names = NULL, check.names = FALSE)))
  tagList(
    p(strong("Simplified arithmetic. "), "Each row is a cell. We divide each count by the row total first so that large cells cannot dominate a sum."),
    display(cbind(x$raw, Total = x$total, setNames(data.frame(x$pre), c("A/total","B/total","C/total")))),
    p("For each gene, average the fractions across cells. These reference shares for A, B and C are ", paste(pl_sig(x$ref,4), collapse = ", "), "."),
    p("For each gene, add the two cells’ fractions. Divide each sum by that gene’s reference share. The middle of the three ratios estimates the pair’s combined contribution. This example uses shares throughout. Using reference counts scales every equation by the same constant, which cancels when the factors are centered."),
    display(cbind(x$merged, setNames(data.frame(x$ratio), c("Ratio A","Ratio B","Ratio C")), Median = x$median)),
    p("The same cell II appears in the first two rows. Add those rows and subtract the third. Cells I and III cancel and cell II remains twice. Divide by two."),
    tags$pre(paste(rownames(x$pool), "=", pl_sig(x$median), collapse = "\n")),
    p("Cell II · (", pl_sig(x$median[1]), " + ", pl_sig(x$median[2]), " − ", pl_sig(x$median[3]), ") ÷ 2 ≈ ", pl_sig(x$solution[2]), ". We use unrounded values."),
    p("Multiply each solution by its original total to undo prescaling. Divide by their mean ", pl_sig(mean(x$restored)), " so the final factors average one. Divide each cell’s original counts by its own factor."),
    display(cbind(Solution = x$solution, Restored = x$restored, Factor = x$factor, x$scaled)),
    p("In practice, scran filters weak genes and uses many pools. Their equations may disagree. Least squares chooses values that minimize the sum of the squared errors. If many genes move together, the estimated factors can absorb part of that biological change."))
}

pl_guide_same_lesson <- function(fold) {
  x <- pl_guide_same(fold)
  # At one, both recipes are the original cells. Do not label the unchanged values as changes.
  if (fold == 1) return(tagList(
    p("Nothing changes at a factor of 1. Both examples start and end with 10, 20 and 60 units of RNA."),
    p("Choose 2 to see two different changes that give the same shares.")))
  tab <- data.frame(Gene = rownames(x), Start = x[,1], "C falls" = x[,2], "A and B rise" = x[,3],
                    "Share if C falls" = sprintf("%.2f%%",100*x[,2]/sum(x[,2])),
                    "Share if A and B rise" = sprintf("%.2f%%",100*x[,3]/sum(x[,3])), check.names = FALSE)
  tagList(div(class = "pl-overflow", calc_table(tab)),
    p("Entries are absolute RNA amounts before sampling. The second scenario has ", fold, " times the final amount of every gene in the first."),
    p(sprintf("For A, %g / %g and %g / %g both give %.2f%%.", x[1,2], sum(x[,2]), x[1,3], sum(x[,3]), 100*x[1,2]/sum(x[,2])),
      " The final proportions match. Multiplying each share by the same target gives the same normalized values, even after taking the log."),
    p("We would need an independent measurement of total RNA or suitable external controls to tell which genes changed in absolute amounts."))
}

# Diagnostic summaries and histograms describe the same retained count layer as the two-cell view.
pl_research_guide_server <- function(input, output, session, ctx) {
  ns <- session$ns
  output$gd_head <- renderUI({
    r <- ctx$run()
    n <- length(r$retained)
    if (!n) return(p("No cells remain. Review the exclusions in Quality control."))
    depth <- as.numeric(r$totals)
    q <- quantile(depth[depth > 0], c(.1,.9), names = FALSE)
    tagList(
      p(strong("How much does the amount of captured RNA vary? "),
        if (identical(r$settings$artifact$layer, "corrected")) "Corrected estimates. " else if (isTRUE(ctx$loaded()$demo)) "Synthetic classroom counts. " else "Imported counts. ",
        "Across ", fmt(n), " retained cells and ", fmt(nrow(r$branch)), " measured genes, the middle cell total is ",
        strong(pl_sig(median(depth))), ". ",
        if (all(is.finite(q))) paste0("The middle 80% of positive totals span about ", pl_sig(q[1]), " to ", pl_sig(q[2]), " counts, a ", pl_sig(q[2]/q[1],3), "-fold range.")),
      p("More counts can reflect more RNA in a cell or better recovery. Scaling every cell to one total can hide the first difference."))
  })

  # Shiny suspends the detailed tables and calculations while their disclosure is closed.
  stats <- reactive({
    r <- ctx$run()
    validate(need(length(r$retained) > 0L, "No cells remain. Review Quality control."))
    withProgress(message = "Checking retained genes and cells", value = .4, pl_guide_stats(r$branch, r$totals))
  })
  view <- reactive(req(input$gd_view))
  meta <- reactive(if (is.function(ctx$study_meta)) ctx$study_meta() else NULL)
  field <- reactive(req(input$gd_group))
  available <- reactive({
    if (field() == "all") return(TRUE)
    m <- meta()
    if (!field() %in% names(m)) return(FALSE)
    labels <- m[[field()]][match(ctx$run()$retained, m$barcode)]
    any(!is.na(labels) & nzchar(trimws(labels)))
  })
  selected <- reactive(match(ctx$barcode(), stats()$cells$barcode))
  output$gd_axis <- renderUI({
    what <- view()
    if (what == "mean")
      return(p("Each dot is one gene. Move right for a higher average count, up for larger variation across cells. Both axes add one before taking the log to keep zeros. The orange dot is the selected gene. Compare genes at similar averages."))
    p("Each bar counts cells. Move right for ", switch(what, total = "a larger cell total", genes = "more detected genes",
      paste0("a larger percentage from the top ", sub("top","",what), " gene(s)")),
      ". Compare the orange line for the selected retained cell with the spread of the bars. A long tail means a few cells have much higher values. Drag across the x-axis to highlight cells within that exact range.")
  })
  distribution <- renderPlot({
    z <- stats()
    what <- view()
    graphics::par(mar = c(4,4,1,1), mgp = c(2.4,.6,0), las = 1, cex = .9)
    if (what == "mean") {
      validate(need(nrow(z$cells) > 1L, "Sample variance needs at least two cells. Review Quality control."))
      x <- log1p(z$genes$mean)
      y <- log1p(z$genes$variance)
      i <- match(ctx$gene(), z$genes$gene)
      graphics::plot(x,y,pch = 16,col = "#15659960",cex = .7,
                     xlab = "log(1 + mean count)", ylab = "log(1 + count variance)")
      if (length(i) && !is.na(i)) graphics::points(x[i], y[i], pch = 21, bg = "#da5318", cex = 1.6)
    } else {
      x <- z$cells[[what]]
      validate(need(any(is.finite(x)), "No positive totals. Review Quality control."))
      if (startsWith(what, "top")) x <- 100*x
      graphics::hist(x[is.finite(x)], main = "", col = "#2a729e", border = "white", ylab = "Cells",
        xlab = switch(what, total = "Total counts per cell", genes = "Genes with a positive count",
                      paste0("Share from top ", sub("top","",what), " (%)")))
      i <- selected()
      if (length(i) && is.finite(x[i])) graphics::abline(v = x[i], col = "#d65011", lwd = 3)
    }
  })

  output$gd_plot <- pl_region_output(input,"gd_plot",ctx,distribution,function() {
    what <- view()
    # Each dot in the mean/variance view represents a gene. Only cell distributions define groups.
    if (what=="mean") return(NULL)
    rows <- stats()$cells
    values <- rows[[what]]
    if (startsWith(what,"top")) values <- 100*values
    pl_region_points(rows$barcode,values,label=measure())
  })
  output$gd_observation <- renderUI({
    z <- stats()
    i <- selected()
    g <- match(ctx$gene(), z$genes$gene)
    tagList(
      p(strong(pl_pct(z$zeros,1)), " of gene-by-cell entries are zero. ",
        if (length(g) && !is.na(g)) paste0(z$genes$gene[g], " has positive counts in ", fmt(z$genes$detected[g]), " of ", fmt(nrow(z$cells)), " cells. Its mean is ", pl_sig(z$genes$mean[g],4),
          if (is.finite(z$genes$variance[g])) paste0(" and its variance is ", pl_sig(z$genes$variance[g],4)), ".")),
      if (length(i) && !is.na(i)) {
        cell <- z$cells[i,]
        p(strong(cell$barcode), " has ", fmt(cell$total), " counts across ", fmt(cell$genes), " detected genes. ",
          if (is.finite(cell$top1)) paste0(cell$leader, " alone contributes ", pl_pct(cell$top1,1), ". The top 5, 10 and 20 account for ",
            paste(sprintf("%.1f%%", 100*c(cell$top5,cell$top10,cell$top20)), collapse = ", "), "."))
      } else p("This barcode is outside the retained set. Select another Barcode to see its position."),
      p(switch(view(),
        mean = "Abundant genes can have more count variation even from sampling. Compare genes with similar means or try the sampling experiment before attributing spread to cell type.",
        total = "Large differences in depth can make equal shares look different in raw counts. Compare the two-cell example and look for the same pattern within a single sample.",
        genes = "A cell with few detected genes might contain little RNA or have poor recovery. Many zeros make single-gene ratios unreliable. Inspect pooling and compare cells of similar depth.",
        "One highly expressed gene can reduce all the other shares, even if their counts stay fixed. Check the leading genes, then try the dominant gene experiment.")))
  })

  # Show the same quantity in the interpretation, group table and optional group histogram.
  measure <- reactive(switch(view(), total = "cell total", genes = "number of detected genes",
    mean = paste(ctx$gene(), "counts per cell"), paste0("share from the top ", sub("top","",view()), " (%)")))
  gene_counts <- reactive({
    r <- ctx$run()
    g <- req(ctx$gene())
    req(g %in% rownames(r$branch))
    setNames(as.numeric(r$branch[g, ]), colnames(r$branch))
  })
  output$gd_story <- renderUI({
    z <- stats()$cells
    i <- selected()
    if (nrow(z) < 2L) return(p("At least two retained cells are needed for this comparison."))
    if (view() == "mean") {
      y <- gene_counts()
      return(tagList(
        p(sprintf("%s averages %.4g counts per cell. Its variance is %.4g. Variance measures how spread out the counts are.", ctx$gene(), mean(y), var(y))),
        p("Compare dots at a similar average. A higher dot could reflect a cell type making more of this gene. More variable recovery can also spread counts out."),
        p("Check Counts & models. If the differences shrink when you account for cell totals, depth could explain some of the spread. A high dot alone cannot identify a cell type.")))
    }
    if (!length(i) || is.na(i) || !is.finite(z[[view()]][i]))
      return(p("Choose a retained Barcode with a defined value for this comparison."))
    # Compare this cell with all other retained cells, excluding missing shares.
    others <- z[-i,]
    typical <- median(others[[view()]], na.rm = TRUE)
    if (!is.finite(typical)) return(p("There are no other positive totals to compare with this cell."))
    value <- if (startsWith(view(), "top")) function(x) pl_pct(x, 1) else function(x) pl_sig(x, 5)
    observation <- p(strong(z$barcode[i]), " · ", measure(), " · ", value(z[[view()]][i]),
      ". The median among other cells is ", value(typical), ".")
    if (view() == "total") return(tagList(observation,
      p("More counts could mean more RNA or better recovery. Try Share of total (%) in Normalize. If a twofold count difference becomes nearly equal shares, the different totals explain most of that count difference."),
      p("If the shares still differ, check other markers in the same cells. Scaling by the total can hide true changes in the whole cell’s RNA.")))
    if (view() == "genes") return(tagList(observation,
      p("A low number may reflect a specialized cell or poor recovery. Compare cells with similar totals in the cell table."),
      p("If the gap disappears at similar depth, sampling is a plausible explanation. Many zeros make single-gene ratios unreliable. Pooling can help estimate a scale but cannot recover missing measurements.")))
    label <- z$leader[i]
    same <- sum(others$leader == label, na.rm = TRUE)
    tagList(observation,
      p(label, " leads in this cell and ", fmt(same), " others. A few genes can dominate in one cell type. Other markers rising together would support that interpretation."),
      p("If large shares occur only where few genes were detected, missing RNA could inflate the shares. Here ", fmt(z$genes[i]),
        " genes were detected, compared with a median of ", pl_sig(median(others$genes)), " in the other cells."),
      p("Try experiment B. A rise in one gene can lower other shares without changing their counts. ",
        if (nrow(z) >= 200L) "Compare scran with total scaling before drawing a biological conclusion."
        else "The scran comparison needs at least 200 retained cells in this app."))
  })
  # Each group contains the selected measurement for every retained barcode bearing that label.
  groups <- reactive({
    req(available())
    pl_guide_parts(stats()$cells, meta(), field(), view(), if (view() == "mean") gene_counts())
  })
  output$gd_group_note <- renderUI({
    if (!available())
      return(p(class = "pl-note", "This label is unavailable. Supply it in the sample sheet or choose All retained cells."))
    p(strong("Group comparison · ", measure()), ". The chart above keeps all retained cells. Each row summarizes one group. ",
      "Compare cells (group size) with used (cells included in the mean and percentiles). The median is the middle value. ",
      switch(view(),
        total = "Only positive totals enter positive_ratio, the 90th percentile divided by the 10th.",
        genes = "A gene is detected if its count is positive. We include cells with no detections.",
        mean = "Zeros enter both the mean and variance. The detected column counts cells with at least one count. Variance needs two cells.",
        "Shares are percentages here. Cells with a zero total have no share and are left out."),
      " Differences can reflect cell types or recovery. Several cells from one donor still represent one donor.")
  })
  table_view <- function(d, select = "none") DT::datatable(d, rownames = FALSE, selection = select,
    options = list(scrollX = TRUE, pageLength = 6, lengthChange = FALSE))
  output$gd_summary <- DT::renderDT(table_view(pl_guide_summary(groups(), view())))
  output$gd_subset_controls <- renderUI({
    if (field() == "all" || !available()) return(NULL)
    # Keep the disclosure open across metric changes. Group membership depends only on the sheet.
    labels <- names(pl_guide_parts(stats()$cells, meta(), field(), "total", NULL))
    tags$details(tags$summary("See the distribution within a group"),
      selectInput(ns("gd_subset"), "Show one group", labels, width = "260px"),
      uiOutput(ns("gd_subset_note")), plotOutput(ns("gd_subset_plot"), height = "220px",brush=pl_brush(ns,"gd_subset_plot","x")))
  })
  subset_values <- reactive({
    values <- groups()
    req(field() != "all", input$gd_subset %in% names(values))
    values[[input$gd_subset]]
  })
  output$gd_subset_note <- renderUI({
    v <- subset_values()
    p(sprintf("%s · %d of %d cells have a value. Each bar counts cells in a range of %s.", input$gd_subset, sum(is.finite(v)), length(v), measure()),
      " Compare where the bars sit as you switch groups. The horizontal scale stays fixed. Taller bars can simply mean more cells in this group. Drag across the x-axis to select cells from this group alone.")
  })
  subgroup <- renderPlot({
    v <- subset_values()
    validate(need(any(is.finite(v)), "No defined values in this group. Check the cell totals."))
    # Use pooled breaks so switching groups never changes the meaning of a bar.
    pooled <- unlist(groups(), use.names = FALSE)
    breaks <- graphics::hist(pooled[is.finite(pooled)], plot = FALSE)$breaks
    graphics::par(mar = c(4,4,1,1), mgp = c(2.4,.6,0), las = 1, cex = .9)
    graphics::hist(v[is.finite(v)], breaks = breaks, main = "", col = "#2a729e",
      border = "white", ylab = "Cells", xlab = measure())
  })
  output$gd_subset_plot <- pl_region_output(input,"gd_subset_plot",ctx,subgroup,function() {
    v <- subset_values()
    pl_region_points(names(v),v,label=paste(input$gd_subset,measure()),genes=if (view()=="mean") ctx$gene())
  })
  # One selected column and row suffice to show arithmetic without making the matrix dense.
  output$gd_worked <- renderUI({
    r <- ctx$run()
    b <- ctx$barcode()
    g <- ctx$gene()
    y <- gene_counts()
    n <- length(y)
    i <- selected()
    gene_row <- match(g, rownames(r$branch))
    entries <- as.double(nrow(r$branch)) * n
    nonzero <- sum(stats()$genes$detected)
    tagList(
      p(sprintf("%s · row %d. Detected in %s / %s cells = %s. Mean = %s / %s = %.5g counts per cell.",
        g, gene_row, fmt(sum(y > 0)), fmt(n), pl_pct(sum(y > 0), n), fmt(sum(y)), fmt(n), mean(y))),
      if (n > 1L) p(sprintf("Subtract %.5g from each count and square the gaps so they cannot cancel. Variance = %.6g / %s = %.5g squared counts.",
        mean(y), sum((y - mean(y))^2), fmt(n - 1), var(y)))
      else p("One cell cannot tell us how much counts vary between cells."),
      p(sprintf("Across the retained matrix, %s × %s = %s entries. Zero entries = %s / %s = %s.",
        fmt(nrow(r$branch)), fmt(n), fmt(entries), fmt(entries - nonzero), fmt(entries), pl_pct(entries - nonzero, entries))),
      if (length(i) && !is.na(i)) {
        column <- as.numeric(r$branch[, b])
        k <- if (startsWith(view(), "top")) as.integer(sub("top","",view())) else 1L
        top <- head(sort(column, decreasing = TRUE, method = "radix"), k)
        p(sprintf("%s · %s counts across %s detected genes. Counts from the top %d = %s.",
          b, fmt(sum(column)), fmt(sum(column > 0)), length(top), fmt(sum(top))),
          if (sum(column) > 0) sprintf(" Their share = %s / %s = %s.", fmt(sum(top)), fmt(sum(column)), pl_pct(sum(top), sum(column)))
          else " A zero total leaves the share undefined.")
      },
      if (any(r$totals > 0)) {
        # Type 7 uses a fractional position among the sorted positive totals.
        positives <- sort(as.numeric(r$totals[r$totals > 0]))
        pos <- 1 + (length(positives) - 1) * .1
        lower <- positives[floor(pos)]
        upper <- positives[ceiling(pos)]
        q <- quantile(positives, c(.1, .9), names = FALSE)
        p(sprintf("Sort the %s positive cell totals. The 10th percentile lies at position 1 + (%s − 1) × 0.1 = %.5g. ",
            fmt(length(positives)), fmt(length(positives)), pos),
          sprintf("Interpolate between those counts. %g + %.3g × (%g − %g) = %.6g. The 90th-to-10th ratio is %.6g / %.6g = %.4g.",
            lower, pos - floor(pos), upper, lower, q[1], q[2], q[1], q[2]/q[1]))
      },
      tags$details(tags$summary("Check the R calculation"),
        p("R ", as.character(getRversion()), " · Matrix ", as.character(utils::packageVersion("Matrix")),
          ". In R/research_guide_math.R, pl_guide_stats uses the active count matrix. For this single row, you can check the result directly."),
        tags$pre(paste0("y <- as.numeric(r$branch[", gene_row, ", ])\n",
          "c(mean = mean(y), variance = var(y), detection = mean(y > 0))\n",
          "quantile(r$totals[r$totals > 0], c(.1, .9), type = 7)"))))
  })
  output$gd_cells <- DT::renderDT(table_view(stats()$cells, "single"))
  output$gd_genes <- DT::renderDT({
    tab <- stats()$genes
    f <- ctx$run()$features
    if (!is.null(f$name)) tab$symbol <- f$name[match(tab$gene, f$feature_id)]
    table_view(tab, "single")
  })
  output$gd_leaders <- renderUI({
    r <- ctx$run()
    b <- req(ctx$barcode())
    req(b %in% r$retained)
    y <- as.numeric(r$branch[, b])
    ix <- head(order(y, decreasing = TRUE, method = "radix"), 20)
    ix <- ix[y[ix] > 0]
    tagList(p("Largest positive counts in ", strong(b), ". The cumulative share adds each row to all rows above it."),
      div(class = "pl-overflow", calc_table(data.frame(Gene = rownames(r$branch)[ix], Count = y[ix],
        Share = sprintf("%.3f%%",100*y[ix]/sum(y)), Cumulative = sprintf("%.3f%%",100*cumsum(y[ix])/sum(y))))))
  })
  observeEvent(input$gd_cells_rows_selected, {
    i <- input$gd_cells_rows_selected
    z <- stats()$cells
    req(length(i) == 1L, i %in% seq_len(nrow(z)))
    ctx$pick(gene = z$leader[i], barcode = z$barcode[i])
  })
  observeEvent(input$gd_genes_rows_selected, {
    i <- input$gd_genes_rows_selected
    z <- stats()$genes
    req(length(i) == 1L, i %in% seq_len(nrow(z)))
    ctx$pick(gene = z$gene[i])
  })
  # Reuse the existing selector so choosing a card never creates a second method state or refits.
  lapply(names(pl_guide_methods()), function(key) {
    force(key)
    observeEvent(input[[paste0("gd_choose_",key)]], updateSelectInput(session, "rp_change", selected = key))
  })
  output$gd_selected <- renderUI({
    key <- req(input$rp_change)
    if (key %in% names(pl_advisor_methods())) return(p(strong("Selected to explore · "),
      unname(pl_advisor_methods()[key]), ". The analysis stays fixed until adoption."))
    if (key %in% names(pl_guide_methods()))
      p(strong("Selected to explore · "), pl_input_label(list(method = key)), ". The analysis stays fixed until adoption.")
  })
  sampling <- reactive({
    req(input$gd_n, input$gd_p, input$gd_fold, input$gd_theta)
    pl_guide_sampling(input$gd_n, input$gd_p/100, input$gd_fold, input$gd_theta)
  })
  output$gd_prop <- renderPlot(pl_guide_plot_mass(sampling(), FALSE, input$gd_full))
  output$gd_mass <- DT::renderDT({
    x <- sampling()
    DT::datatable(data.frame(Count=x$k, Share_percent=100*x$k/x$n,
      Steps=(x$k-x$mu)/x$sd, Binomial=x$bin, Negative_binomial=x$nb),
      rownames=FALSE,selection="none",options=list(pageLength=6,scrollX=TRUE))
  })
  output$gd_score <- renderPlot(pl_guide_plot_mass(sampling(), TRUE))
  output$gd_math <- renderUI(pl_guide_work(sampling()))
  output$gd_bias <- renderUI(pl_guide_bias_lesson(req(input$gd_dominant)))
  output$gd_pools <- renderUI(pl_guide_pool_lesson(req(input$gd_pool)))
  output$gd_same <- renderUI(pl_guide_same_lesson(as.numeric(req(input$gd_amplify))))
}
