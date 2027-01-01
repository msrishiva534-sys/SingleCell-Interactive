# The only input to the initial view is the observed matrix after cell selection.
# Stencils and ordering are local display controls. They never adopt a fit.
pl_landscape_ui <- function(ns) {
  div(class = "pl-card pl-layer pl-landscape",
    h3("scTerrain · How much does normalization change the counts?"),
    pl_step_motivation(ns, "terrain"),
    p("Viewing a surface leaves your analysis unchanged."),
    div(class = "pl-line",
      actionButton(ns("nl_start"), "Inspect raw counts", class = "btn-primary"),
      uiOutput(ns("nl_fitted"), inline = TRUE),
      div(class="nl-advanced", checkboxInput(ns("nl_advanced"),"Advanced research tools",FALSE))),
    conditionalPanel("input.nl_advanced", ns=ns,
      div(class="nl-research",
        p(strong("Research only. "), "These separate checks measure sensitivity to loss or agreement with another measurement. They cannot choose or apply a normalization for you."),
        pl_terrain_guide_controls(ns),
        div(class="pl-line",
          actionButton(ns("nl_terrain"), "Fit scTerrain · experimental", class = "btn-default"),
          span("Fit a research model of RNA shares. Better count prediction can still obscure biological differences.")))),
    uiOutput(ns("nl_progress")),
    uiOutput(ns("nl_view")))
}

# This control is local to the raw viewer. No analysis setting depends on it.
pl_landscape_height <- function() {
  div(class="nl-height-choice", "data-nl"="heightChoice",
      div(class="nl-switch",role="group","aria-label"="Z-axis height",
        tags$button(type="button","data-nl"="relativeHeight","aria-pressed"="true","Relative height"),
        tags$button(type="button","data-nl"="actualHeight","aria-pressed"="false","Actual average")),
      span("data-nl"="heightHelp",role="status"))
}

# One interactive table per viewer. The cells carry raw sums, never a fitted score.
pl_landscape_blocks <- function(ns, z) {
  n <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
  tags$details(id=ns("nl_blocks"), class="pl-math nl-blocks",
    tags$summary("How the matrix is split · ", z$b, " × ", z$b, " blocks"),
    p(strong("Start with raw counts. "), n(z$retained), " retained cells × ", n(z$measured), " measured genes. ",
      "The map shows ",n(z$n)," cells and ",n(z$genes)," genes detected in at least ",
      z$threshold, if (z$threshold==1L) " cell." else " cells.",
      if (z$n < z$retained) " Only the displayed cells contribute to these blocks."),
    p("data-nl"="blockOrder"),
    p("Each axis is split into ", z$b, " groups of nearly equal size. Each square contains the ",
      strong("sum of raw counts")," for those cells and genes. Select a square to move the gold point."),
    tags$table("data-nl"="blockGrid",class="nl-block-grid","aria-label"="Raw counts in each cell group and gene group"),
    div(class="nl-block-inspect",role="status","aria-atomic"="true",
      span("data-nl"="blockCells"),span("data-nl"="blockGenes"),strong("data-nl"="blockSum"),
      span("data-nl"="blockEntry")),
    p(class="small-muted","The example uses a cell with the lowest total in its group. It shows the first 1 in this block for that cell, or its first highest count if there is no 1."),
    p(class="small-muted","The ranges are positions in the current order. Equal totals keep their file order. ",
      "Changing the order rebuilds the blocks. Switching normalization keeps them fixed."))
}

# Keep the same calculation, copy and return controls as the other Normalize lessons.
pl_landscape_math <- function(ns) {
  pl_math(ns("nl_math"), "Show the math · from RNA counts to height",
    div(id = ns("nl_calc"), class = "nl-count-math", "data-nl" = "countMath"),
    tags$details(id=ns("nl_trace"), class="pl-nl-trace", "data-nl"="entryTrace",
      "data-input"=ns("nl_entry"), hidden=NA,
      tags$summary("Trace this entry to the count matrix"),
      p(role="status","data-nl"="entryWait","Checking the selected block…"),
      uiOutput(ns("nl_entry_view"),"data-nl"="entryBody")),
    pl_layer_actions(ns, "nl_calc"))
}

pl_landscape_view <- function(z, advisor_method = NULL, ns = base::identity, instance = NULL) {
  n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  methods <- c("Share of each cell" = "Equal", "Log 1,000" = "Log1k", "Log 10,000" = "Log10k",
    "Log 100,000" = "Log100k", "Freeman–Tukey 10,000" = "FT",
    "Pearson θ = 10 · illustration only" = "Pearson10", "Pearson θ = 100" = "Pearson100")
  custom <- !is.null(z$terrain)
  guided <- !is.null(z$guide)
  trace_guide <- guided && !is.null(z$guide$all$pick)
  if (guided) methods <- c(methods,stats::setNames("Median",paste("Median log",n(z$guide$median))))
  if (custom) methods <- c("scTerrain · fitted counts" = "Terrain", "Gene-only · fitted counts" = "GeneFit",
                           "scTerrain · log 10,000" = "TerrainLog", methods)
  if (!is.null(z$active)) {
    fit <- switch(z$active, target_fixed = "Fixed log", target_median = "Median log",
      freeman_tukey = "Freeman–Tukey", pearson = "Pearson", sct = "SCTransform v2", scran = "scran")
    if (z$active %in% pl_depth_methods) fit <- paste(fit, n(z$target))
    if (isTRUE(z$preset)) fit <- paste("Wagner-inspired preset",fit,sep=" · ")
    if (identical(z$active, "pearson") && length(z$theta)) fit <- paste(fit, "θ =", z$theta)
    origin <- if (isTRUE(z$preview)) "Preview" else "Fitted"
    z$fitTitle <- paste(origin, fit, sep = " · ")
    methods <- c(methods, stats::setNames("Active", z$fitTitle))
  }
  dropdown <- function(part, title, choices, value)
    tags$label(title, tags$select("data-nl" = part, lapply(seq_along(choices), function(i)
      tags$option(value = unname(choices[i]), selected = if (choices[i] == value) NA, names(choices)[i]))))
  check <- function(part, label, value = FALSE)
    tags$label(class = paste("nl-check", paste0("nl-",part)),
               tags$input("data-nl" = part, type = "checkbox", checked = if (value) NA), label)
  positions <- stats::setNames(seq_len(z$b), seq_len(z$b))
  if (!is.null(advisor_method)) {
    # Scope the explanation and its clickable bars to this actual shortlist.
    # The regular teaching view retains the other illustration settings.
    methods <- methods[methods %in% advisor_method]
    if (z$technical) z$risk <- z$risk[names(z$risk) %in% advisor_method]
  }
  if (z$technical) z$risk <- as.list(z$risk)
  payload <- jsonlite::toJSON(z, auto_unbox = TRUE, digits = 14, null = "null", na = "null")
  div(class = "nl-work", "data-landscape" = as.character(payload), "data-map-instance"=instance,
    if (isTRUE(z$preview)) div(class = "pl-note nl-preview-note", tabindex = "-1", role = "status",
      strong(paste("Read-only preview stencil", fit, sep = " · ")),
      p("Your active analysis is unchanged. Switching the displayed formula only changes this plot. ",
        strong("Use for analysis"), " would apply ", strong(fit), ". ",
        tags$a(href = paste0("#",ns("rp_panel")), "Back to preview controls"))),
    p(class = "nl-size", strong(n(z$n), " cells × ", n(z$genes), " genes"), " · ",
      n(z$total), " counts across all measured genes in these cells. ",
      if (z$n < z$eligible) paste0("Showing ",n(z$n)," sampled from ",n(z$eligible)," eligible cells. Rare groups can drop out. Slopes and islands may move with a different sample. ")),
    if (!z$technical) p(class = "nl-caution", z$reason),
    if (isTRUE(z$unconfirmed)) p(class="nl-caution",
      "Here “raw” means the values as imported. Their units or prior correction history are unconfirmed. Use this view to inspect the supplied counts."),
    if (!is.null(advisor_method)) pl_advisor_stencils(z, ns)
    else if (!is.null(z$orders$both$sums)) pl_landscape_height(),
    pl_terrain_guide_view(z),
    if (custom) tagList(
      p(class = "nl-caution", strong("Experimental preview. "),
        "scTerrain 0.2 estimates each gene’s share of the recorded RNA. Your analysis stays unchanged."),
      p("data-nl" = "fitIntro",
        strong("Gene-only "), "uses each gene’s variation and the cell’s total to decide how much to pull a count toward its expected value. ",
        strong("scTerrain "), "also checks whether the same adjustment helps in separate groups of cells and adjoining parts of the map. Both keep each cell’s total fixed. A smoother surface can still hide real differences."),
      tags$details(tags$summary("What does scTerrain learn from these cells?"),
        p("First compare how much each gene’s share varies across cells with the variation expected from counting a limited number of molecules. A larger excess gives the observed share more weight. With little excess, the estimate moves toward the average of other cells."),
        p("Next sort cells by total molecules and genes by abundance in the reference cells. In each of 8 × 8 regions, estimate whether a larger or smaller weight would reduce the expected error in RNA shares. Keep only changes supported by two separate groups of cells and a region sharing an edge. This is the part of the fit that uses shape."),
        p("The gene-only estimate uses the variation of each gene without the extra adjustment from connected regions. The gene-only estimate and the estimate with the full map each conserve the cell total. Each distributes the removed share among genes in proportion to their reference share times the weight given to the reference. A separate set of cells chooses how far to move between the two estimates."),
        p("All reference cells come from your retained sample. Each cell gets a prediction from one of six fits learned without that cell’s gene allocation. The six map strengths run from 0% (gene-only) to 100% (full map). In this sample they were ",
          paste(formatC(100 * z$terrain$alpha, digits=1L, format="f"), collapse="% · "), "%. Seed ", z$seed, "."),
        p("On average, ", formatC(100*z$terrain$zeroMass, digits=2L, format="f"),
          "% of a cell’s estimated RNA share went to genes with no recorded molecules in that cell, including genes outside the display. The fit cannot tell whether a particular zero was missed."),
        p("A gene missing from the reference keeps its own measured share. The fit used all ", n(z$measured), " measured genes. The display groups only genes detected in at least five cells. It uses the whole sample to order them, so its squares summarize predictions from several training maps. Changing the display order does not refit them."),
        p("A technical effect that repeats can also receive high weight. On two plates of known RNA mixtures, the map slightly reduced the error on unused molecules but retained less of the recipe differences on average than gene-only fitting. Check an independent biological measurement before drawing conclusions."))),
    if (guided && isTRUE(z$guide$sct)) p(class = "nl-caution", "SCTransform v2 was fitted to this sample only. It is outside the loss comparison."),
    if (!guided && !is.null(z$active)) tagList(
      p(class = "nl-caution",
        "Raw and fitted surfaces use the same ", n(z$genes), " eligible genes present in the saved layer. Each was detected in at least ",
        n(z$threshold), if (z$threshold == 1L) " displayed cell. " else " displayed cells. ",
        "Sorting uses raw totals. A different fit can cover a different set of genes.",
        if (identical(z$active, "sct")) " SCTransform v2 also selects genes by residual variance, so differences in neighbors can reflect both changes.",
        if (isTRUE(z$preset)) " The Wagner-inspired preset also changes gene selection and PCA settings."),
      tags$details(class = "pl-math nl-fit-examples",
        tags$summary(paste("When could this method help or mislead?",fit,sep=" · ")),
        pl_biology_examples(if (isTRUE(z$preset)) "wagner" else z$active, z$target)),
      pl_method_intuition(z$active, ns("nl_intuition"))),
    div(class = "nl-tools",
      dropdown("order", "Order", c("File order" = "file", "Gene total only" = "genes",
        "Cell depth only" = "cells", "Gene total and cell depth" = "both"),
        if (is.null(z$active) && !custom && !guided && is.null(advisor_method)) "file" else "both"),
      tags$button(type = "button", class = "btn btn-default btn-sm", "data-nl" = "compareBoth",
                  "Sort both and compare"),
      check("raw", "Raw scaffold", TRUE), check("stencil", "Normalized stencil", if (guided) trace_guide else !is.null(z$active) || custom || !is.null(advisor_method))),
    div(class = "nl-tools",
      dropdown("method", "Compare with", methods, if (!is.null(advisor_method)) advisor_method[1] else if (trace_guide) z$guide$all$pick else if (guided) "Log10k" else if (custom) "Terrain" else if (is.null(z$active)) "Log10k" else "Active"),
      if (custom) dropdown("movement", "Plot", c("Fitted stencil" = "fitted",
        "Movement from raw" = "movement", "Movement from gene-only" = "mapMovement"), "fitted"),
      dropdown("view", "Look at", c("3D surface" = "relief", "Contour map" = "map",
                                   "Variation vs shuffle" = "variation"), "relief")),
    p(class = "small-muted", "Sorting rebuilds the groups. Switching layers keeps them fixed. Select a block on the plot or use the group numbers below."),
    div(class = "nl-main",
      div(class = "nl-figure",
        div("data-nl" = "axes", class = "nl-order-key",
            strong("data-nl" = "geneOrder"), strong("data-nl" = "cellOrder"),
            span("data-nl" = "readOrder"), span("data-nl" = "heightKey")),
        div(class = "nl-separate", "data-nl" = "arrange", hidden = NA,
          div(class = "nl-switch", role = "group", "aria-label" = "Surface alignment",
            tags$button(type = "button", "data-nl" = "overlay", "aria-pressed" = "false", "Overlay"),
            tags$input("data-nl" = "lift", type = "range", min = 0, max = 100, value = 100,
                       step = 1, "aria-label" = "Space between surfaces"),
            tags$button(type = "button", "data-nl" = "stack", "aria-pressed" = "true", "Stacked")),
          span("data-nl" = "spacing")),
        tags$canvas("data-nl" = "canvas", role = "img", "aria-label" = "Count surface"),
        p("data-nl" = "legend", class = "small-muted"),
        tags$details("data-nl" = "slice", class = "nl-slice",
          tags$summary("data-nl" = "sliceTitle", "Follow one gene group across cells"),
          p("data-nl" = "sliceGuide"),
          tags$canvas("data-nl" = "profile", role = "img", "aria-label" = "Heights along one gene group"),
          p("data-nl" = "interval"),
          tags$code("data-nl" = "equation"),
          p("Halfway along this interval, t = 0.5. The curve gives ",
            strong("data-nl" = "midpoint"), ". This is an estimate between two groups."),
          p(class = "small-muted", "Each curved segment meets both dots. Its slope flattens at a peak or valley so it stays between the two heights. The equation follows the shaded interval. In the overlay, hide the stencil to inspect only the raw slice.")),
        div(class = "nl-tools nl-level",
          check("lines", "Contours", TRUE),
          tags$label("data-nl" = "cutLabel", "Tallest ", tags$output("data-nl" = "percent", "25%"),
            tags$input("data-nl" = "cut", type = "range", min = 1, max = 100, step = 1, value = 25)),
          check("vectors", "Slope arrows")),
        p("data-nl" = "islands"),
        tags$details(tags$summary("Angle and height scale"),
          div(class = "nl-tools",
            tags$label("data-nl" = "camera", "Angle",
              tags$input("data-nl" = "angle", type = "range", min = -55, max = 55, value = 31)),
            check("linear", "Linear height")),
          p("Sorting changes which groups touch. Nearby positions can reflect the file order or totals alone. Arrows point toward higher values on the displayed scale. We omit tiny slopes and directions hidden by the viewing angle."))),
      div(class = "nl-interpret",
        h4("data-nl" = "methodTitle"), p("data-nl" = "formula"),
        if (custom) div("data-nl" = "fitPanel", class = "nl-estimates", hidden = NA,
          h4("data-nl" = "fitTitle", "Counts per stack"),
          p("data-nl" = "fitGuide"),
          lapply(c("rawBar","baseBar","fitBar"), function(key)
            div(class = "nl-fit-row",
              span(switch(key, rawBar = "Observed", baseBar = "Gene-only", fitBar = "scTerrain")),
              span("data-nl" = paste0(key,"Label")),
              div(class = "nl-length", span("data-nl" = key)))),
          div(class = "nl-gap", "data-nl" = "gap", hidden = NA,
            strong("data-nl" = "gapTitle"),
            p("data-nl" = "gapGuide"),
            tags$canvas("data-nl" = "gapPlot", role = "img", "aria-label" = "Change in mean count by cell group"),
            p("data-nl" = "gapReadout")),
          p("data-nl" = "fitEffect"),
          tags$details("data-nl" = "balance",
            tags$summary("data-nl" = "splitTitle", "Why can the surfaces overlap?"),
            p("data-nl" = "splitBasis"),
            div(class = "nl-diverge",
              div(span("data-nl" = "lowerLabel"), span("data-nl" = "higherLabel")),
              div(class = "nl-shifts", "aria-hidden" = "true",
                  div(span("data-nl" = "lowerShift")), div(span("data-nl" = "higherShift"))),
              div(class = "nl-pivot", "0")),
            p("data-nl" = "splitNote")),
          tags$details("data-nl" = "zeroPanel",
            tags$summary("How much fitted RNA went to zeros?"),
            p("data-nl" = "zeroBasis"),
            lapply(c("zeroBase","zeroFit"), function(key)
              div(class = "nl-fit-row",
                span(if (key == "zeroBase") "Gene-only" else "scTerrain"),
                span("data-nl" = paste0(key,"Label")),
                div(class = "nl-length", "aria-hidden" = "true", span("data-nl" = key)))),
            p("data-nl" = "zeroDetail", class = "small-muted"),
            p("The estimate cannot tell whether a zero was a missed molecule or a gene that was silent in that cell.")),
          tags$button(type = "button", "data-nl" = "mapFocus", class = "btn btn-default btn-sm",
                      "Where did the map matter most?"),
          p(class = "small-muted", "Movement averages the size of the change at each cell and gene. Upward and downward shifts count equally.")),
        if (z$technical) div("data-nl" = "fixedPanel",
          h4("What if half the molecules were lost?"),
          if (!guided && !is.null(z$active)) p(class = "small-muted",
            "These estimates use the fixed formulas below. They do not score the saved fit."),
          p("Imagine losing half the counts in a randomly chosen half of these cells. Each bar estimates the percentage of variation linked to that random assignment. Each displayed gene gets equal weight."),
          if (is.null(advisor_method)) p(class = "small-muted", "Read down by formula. Fixed log targets increase from 1,000 to 100,000, followed by Freeman–Tukey and Pearson with θ of 10 and 100.", if (guided) " Median log appears last."),
          div("data-nl" = "bars", class = "nl-bars"),
          p(class = "small-muted", "Shorter bars mean less sensitivity to this one change. Select a bar to trace its biggest contribution."),
          if (z$n < 100L) p(class = "nl-caution", "Small sample. Treat these percentages as an illustration.")),
        p("data-nl" = "finding", class = "nl-reading", "aria-live" = "polite"))),
    div(class = "nl-block",
      div(class = "nl-tools",
        strong("Yellow marks the selected block"),
        dropdown("row", "Cell group", positions, 1L),
        dropdown("col", "Gene group", positions, 1L),
        tags$button(type = "button", class = "btn btn-default btn-sm", "data-nl" = "find", "Find largest change")),
      p("data-nl" = "detail", role = "status"), p("data-nl" = "why"),
      if (is.null(advisor_method) && !is.null(z$orders$both$sums)) tagList(pl_landscape_blocks(ns,z),pl_landscape_math(ns))),
    if (z$technical) tags$details("data-nl" = "spread", hidden = NA,
      tags$summary("What happens to variation if every cell loses half its molecules?"),
      p("Keep the same cells and genes. This time, take half the molecules from every cell. Compare each gene’s variation across cells, then average over the displayed genes."),
      div(class = "nl-variance",
        strong("data-nl" = "spreadName"),
        p(class = "small-muted", "Original variance above, after loss below. Read the lower bar from expected variation on the left to added sampling noise on the right."),
        div(class = "nl-spread-row", span("Original"), div(span("data-nl" = "original")), span("data-nl" = "originalLabel")),
        div(class = "nl-spread-row", span("After loss"),
          div(span("data-nl" = "centers"), span("data-nl" = "added")), span("data-nl" = "afterLabel")),
        p("data-nl" = "spreadText", role = "status")),
      p("Teal shows how much the expected heights still differ across cells. That part includes biology and existing technical differences. Orange shows extra noise from losing molecules. Both can change even when the total barely moves.")),
    tags$details("data-nl" = "cross", hidden = NA,
      tags$summary("Can changing the log target reverse a slope?"),
      p("Compare consecutive cell groups within each gene group. The same individual shares keep their order, but the average log heights can switch places."),
      p("data-nl" = "crossCount"),
      tags$button(type = "button", class = "btn btn-default btn-sm", "data-nl" = "trace", "Trace a pair"),
      p("data-nl" = "crossDetail", role = "status"),
      p(class = "small-muted", "The 5% display cutoff helps you spot visible changes. It has no effect on the bars. A reversal alone cannot tell us which target keeps more biology.")),
    tags$details(tags$summary("What went into these numbers?"),
      p(n(z$retained), " retained cells. ", n(z$eligible), " had at least two counts. ",
        if (z$n < z$eligible) paste0("Sampling seed ", z$seed, ". "),
        "Each cell total includes all ", n(z$measured), " measured genes. The map shows genes detected in at least ",
        z$threshold, if (z$threshold == 1L) " cell. " else " cells. ",
        "The average RNA count per gene per cell includes all zeros in the block. File order breaks ties."),
      p("The curved surface connects block centers with shape-preserving cubic curves (PCHIP). First interpolate across genes and then across cells. Repeat in reverse order and average the two heights before changing the scale. The intermediate heights serve only to draw the plot."),
      p("A contour follows one height on the displayed surface. An island counts connected blocks at or above the cutoff. Only shared edges count. The curve can join areas that stay separate by this rule. Ties can put more blocks above the line than requested."),
      p("Variation compares each gene’s spread after subtracting its expected count with the spread from redistributing molecules while keeping cell and gene totals fixed. A ratio of 1 matches that reference. Excess spread can come from biology, batch, background or a mixture."),
      if (z$technical) tagList(
        p("For a cell with d counts we retain exactly floor(d/2) without replacement. We average each formula over the possible new counts, dropping only negligible tails for long ranges. Pearson keeps each gene’s pooled share fixed and limits residuals to ±√", n(z$n), "."),
        p("For each gene, square the difference in mean height before and after sampling. Divide by this square plus twice the sum of the two population variances. Average over all displayed genes, assigning zero if the combined variance is negligible. A block’s signed contribution uses its own part of the mean difference. Opposing shifts can cancel."),
        p("We compared each of six settings in 12 other study panels with the average of 12 random losses per panel. Across those 72 comparisons, forecasts differed from measured changes by 0.0044 percentage points on average in absolute value. Treat smaller gaps with caution."),
        p("The bars describe sensitivity to this simulated loss. A fitted model can be inspected as a stencil. To test a saved method after loss, rerun its normalization, including any fitting it requires."))),
    tags$details(tags$summary("Can this tell me which method keeps biology?"),
      p("The calculation tests sensitivity to molecule loss. Total RNA can also rise with real cell size or activation. A flatter surface alone cannot separate these causes."),
      p("In nine studies we compared six settings against independently measured differences. The model using paired map features matched the strongest association in seven studies. Always choosing log 100,000 also matched seven. After accounting for cell depth, the model matched four and the fixed choice matched five."),
      p("A separate test repeated random molecule loss 12 times in each of seven captures. Log 1,000 showed less association with the random loss than log 100,000 in all 84 draws. Yet after loss it tracked the independent measurement less closely in six of the seven captures. Repeated draws reuse the same cells."),
      p("For example, a larger cell can carry more RNA. In one mouse brain study, log 100,000 preserved more association with measured cell diameter overall. Log 1,000 preserved more after accounting for the number of molecules captured. These answer different questions."),
      p("Choose a biological difference you can check independently, such as a known mixture or a protein measurement. Compare that evidence across settings. A method can resist molecule loss and still hide the difference you care about.")))
}

pl_landscape_server <- function(input, output, session, ctx, models = NULL) {
  # Use the session registry for cancellation. Only bounded, de-identified inputs are
  # serialized to a local child. The active fit is optional and never started here.
  registry <- ctx$registry
  pending <- reactiveVal(NULL)
  display <- reactiveVal(NULL)
  map_serial <- 0L
  spec <- reactive({
    goal <- input$nl_goal
    if (is.null(goal)) goal <- "loss"
    list(goal=goal, sct=isTRUE(input$nl_sct),
         path=if (goal=="assay") input$nl_panel$datapath,
         omit=if (goal=="assay") input$nl_omit,
         adjust=goal=="assay" && isTRUE(input$nl_adjust))
  })
  output$nl_template <- downloadHandler(filename=function() "scTerrain-measurements.tsv",
    content=function(path) utils::write.table(pl_terrain_guide_template(ctx$run()),path,
            sep="\t",row.names=FALSE,quote=FALSE))
  # The existing preview gate owns the baseline, draft, graph and worker checks.
  # A feature-only or graph-only trial has no new expression layer to display.
  preview_key <- reactive({
    if (is.null(models) || !isTRUE(models$eligible())) return(NULL)
    if (identical(input$adv_mode, "example") && !identical(input$pill, "Counts & models")) return(NULL)
    record <- models$shown()
    if (!isTRUE(record$method %in% pl_preview_methods)) return(NULL)
    tryCatch({
      pl_landscape_check(ctx$run(), isTRUE(ctx$loaded()$demo))
      record$key
    }, error = function(e) NULL)
  })
  output$nl_preview_ready <- function(...) !is.null(preview_key()) && is.null(pending())
  outputOptions(output, "nl_preview_ready", suspendWhenHidden = FALSE)
  identity <- function(fitted, terrain = FALSE, guided = FALSE, preview = FALSE) {
    run <- ctx$run()
    list(token = ctx$analysis_token(), id = run$id, guided=guided, guide_key=if (guided) pl_hash(spec()),
         fit = if (fitted) req(ctx$active())$id, fitted = fitted, terrain = terrain,
         preview = if (preview) req(preview_key()))
  }
  clear <- function() {
    old <- isolate(pending())
    if (!is.null(old)) registry$discard(old$key)
    pending(NULL)
    display(NULL)
  }
  # A validation error from the settings reactive must invalidate the pending
  # preview too. Reading the ID directly would silently suspend this observer.
  current_id <- reactive(tryCatch(ctx$run()$id, error = function(e) NULL))
  observeEvent(list(ctx$analysis_token(), current_id()), clear(), priority = 40, ignoreInit = TRUE)
  observeEvent(ctx$active()$id, {
    state <- if (!is.null(pending())) pending() else display()
    if (isTRUE(state$source$fitted) && !identical(state$source$fit, ctx$active()$id)) clear()
  }, ignoreNULL = FALSE, ignoreInit = TRUE, priority = 40)
  observeEvent(preview_key(), {
    state <- pl_or(pending(), display())
    if (!is.null(state$source$preview) && !identical(state$source$preview, preview_key())) clear()
  }, ignoreNULL = FALSE, ignoreInit = TRUE, priority = 40)
  output$nl_fitted <- renderUI({
    req(identical(input$pill, "Normalize"), ctx$active())
    actionButton(session$ns("nl_fit"), "Inspect fitted stencil", class = "btn-sm")
  })
  observeEvent(spec(), {
    state <- if (!is.null(pending())) pending() else display()
    if (isTRUE(state$source$guided)) clear()
  }, ignoreInit=TRUE, priority=40)
  start <- function(fitted, terrain = FALSE, guided = FALSE, advisor_method = NULL, preview = FALSE) {
    clear()
    r <- ctx$run()
    source <- identity(fitted, terrain, guided, preview)
    tryCatch({
      layer <- if (fitted) ctx$active()
      if (preview) {
        # Borrow only the saved matrix and display parameters. Neither refit nor
        # adopt the preview. The worker receives the usual bounded anonymous panel.
        trial <- registry$get(source$preview)
        if (is.null(trial$values) || is.null(trial$fit) || isTRUE(trial$detached) ||
            !identical(trial$change, models$shown()$method) || !identical(trial$ids, r$retained))
          stop("Preview this method again on the current cells.")
        preset <- identical(trial$change, "wagner")
        layer <- list(expr = list(counts = layer$expr$counts, values = trial$values,
          method = if (preset) "freeman_tukey" else trial$change, target = trial$target),
          normalization = list(method = trial$change, info = trial$info))
      }
      panel <- pl_landscape_prepare(r, layer, isTRUE(ctx$loaded()$demo), terrain = terrain,
                                    guide = if (guided) spec(), keep_index = TRUE)
      index <- panel$index
      panel$index <- NULL
      map_serial <<- map_serial + 1L
      if (!identical(r$settings$correction,"no") || !identical(r$settings$units,"umi")) panel$info$unconfirmed <- TRUE
      if (preview) panel$info$preview <- TRUE
      if (identical(layer$normalization$method, "wagner")) panel$info$preset <- TRUE
      key <- paste0("landscape-", pl_hash(source))
      pending(list(key = key, source = source, index = index, serial = map_serial, advisor_method = advisor_method,
                   advisor_goal = if (!is.null(advisor_method)) input$adv_goal))
      mode <- pl_job_mode(length(panel$d))
      if (isTRUE(panel$guide$sct) && !pl_job_can_isolate()) stop("SCTransform needs the isolated worker. Run without that option.")
      if ((terrain || guided) && pl_job_can_isolate() && !isTRUE(getOption("pencil.jobs.inline", FALSE))) mode <- "background"
      registry$run("pl_landscape_compute", list(panel = panel), key,
                   if (terrain) "scTerrain preview" else "Count surface", mode)
    }, error = function(e) {
      clear()
      display(list(source = source, error = conditionMessage(e)))
    })
  }
  # The opt-in controls access to the research jobs on the server as well.
  # Turning it off leaves ordinary raw, Advisor and saved-fit views in place.
  observeEvent(input$nl_advanced,{
    if (isTRUE(input$nl_advanced)) return()
    state <- pl_or(pending(), display())
    if (isTRUE(state$source$terrain) || isTRUE(state$source$guided)) clear()
  }, priority=55)
  observeEvent(input$nl_suggest, { req(isTRUE(input$nl_advanced)); start(FALSE, guided=TRUE) })
  observeEvent(input$nl_start, start(FALSE))
  observeEvent(input$nl_terrain, { req(isTRUE(input$nl_advanced)); start(FALSE, TRUE) })
  observeEvent(input$nl_fit, start(TRUE))
  observeEvent(input$nl_preview, {
    req(preview_key())
    if (!is.null(pending())) return(showNotification("Wait for the current map or cancel it first.", type = "warning"))
    if (identical(input$adv_mode, "example")) updateRadioButtons(session, "adv_mode", selected = "live")
    if (!identical(input$pill, "Normalize")) updateTabsetPanel(session, "pill", selected = "Normalize")
    start(TRUE, preview = TRUE)
  })
  observeEvent(input$nl_cancel, clear())
  observe({
    job <- req(pending())
    if (registry$running(job$key)) return()
    answer <- registry$get(job$key)
    failure <- registry$failure(job$key)
    pending(NULL)
    registry$discard(job$key)
    if (!is.null(answer) || !is.null(failure))
      display(list(source = job$source, answer = answer, index = job$index, serial = job$serial, error = failure$reason,
                   advisor_method = job$advisor_method, advisor_goal = job$advisor_goal))
  })
  output$nl_progress <- renderUI({
    job <- req(pending())
    tagList(span(role = "status", if (job$source$terrain) "Fitting scTerrain to the observed counts… " else if (job$source$guided) "Checking the same cells across methods… " else "Calculating the surfaces… "),
            actionButton(session$ns("nl_cancel"), "Cancel map", class = "btn-sm"))
  })
  # Resolve the example on explicit request. A block number is meaningful only
  # for the exact completed map, its chosen ordering and the matching preview.
  instance <- function(state) paste(state$serial, pl_or(state$open_count,1L), sep="-")
  entry <- reactive({
    request <- req(input$nl_entry)
    state <- req(display())
    req(!is.null(state$index), is.null(pending()), is.list(request),
        identical(request$map,instance(state)), is.character(request$key),
        length(request$key)==1L, grepl("^[0-9]+-[0-9]+/[0-9]+$",request$key),
        startsWith(request$key,paste0(request$map,"/")))
    preview <- !is.null(state$source$preview)
    req(identical(state$source,identity(state$source$fitted,FALSE,FALSE,preview)))
    if (!is.null(state$advisor_method)) req(identical(state$advisor_goal,input$adv_goal))
    tryCatch({
      r <- ctx$run()
      d <- pl_map_entry(r,state$answer,state$index,request$order,request$block,request$method)
      v <- list(d=d,run=r,key=request$key,preview=preview)
      if (identical(d$method,"Active")) {
        v$fit <- state$answer$active
        active <- req(ctx$active())
        if (preview) {
          trial <- registry$get(state$source$preview)
          req(!is.null(trial$fit),!isTRUE(trial$detached),identical(trial$ids,r$retained),
              identical(trial$change,models$shown()$method))
          info <- trial$info
          values <- trial$values
        } else {
          info <- active$normalization$info
          values <- pl_input_values(active$expr)
        }
        if (!identical(active$expr$counts,r$branch) || !d$gene %in% rownames(values) ||
            !d$barcode %in% colnames(values) || !identical(as.numeric(d$value),as.numeric(values[d$gene,d$barcode])))
          stop("The saved layer changed. Open its stencil again to trace this entry.")
        if (identical(v$fit,"scran")) {
          pl_map_scran_match(d,info$scran)
          v$z <- list(a=active,info=info,gene=d$gene,barcode=d$barcode)
          v$p <- pl_pool_points(active$expr, info$scran)
          v$x <- pl_pool_trace(active$expr,info$scran,d$gene,d$barcode,v$p)
          if (!isTRUE(all.equal(v$x$scran_log,d$value,tolerance=1e-12,check.attributes=FALSE)))
            stop("The matrix entry and its saved factor do not reproduce this value.")
        }
      }
      v
    }, error=function(e) {
      if (inherits(e,"shiny.silent.error")) stop(e)
      list(error=conditionMessage(e),key=request$key)
    })
  })
  output$nl_entry_view <- renderUI({
    v <- entry()
    div(`data-entry-key`=v$key,
      if (!is.null(v$error)) p(class="pl-note",role="alert",v$error)
      else pl_map_entry_view(v,session$ns))
  })
  for (which_table in c("cells","genes","total")) local({
    section <- which_table
    output[[paste0("nl_entry_",section)]] <- DT::renderDT({
      v <- entry()
      req(!is.null(v$d))
      DT::datatable(pl_map_rows(v,section),selection="none",rownames=FALSE,escape=TRUE,
        class="compact stripe",options=list(pageLength=6L,lengthMenu=c(6L,12L,24L),
           scrollX=TRUE,autoWidth=TRUE,order=list(),search=list(regex=FALSE)))
    },server=TRUE)
  })
  pl_pool_table_server(output,entry,"nl_pool")
  output$nl_view <- renderUI({
    state <- req(display())
    preview <- !is.null(state$source$preview)
    req(identical(state$source, identity(state$source$fitted, state$source$terrain, state$source$guided, preview)))
    # A new goal may need a different shortlist. Keep the raw summary cached,
    # but do not keep showing a previous goal's methods under the new answers.
    if (!is.null(state$advisor_method)) req(identical(state$advisor_goal,input$adv_goal))
    if (length(state$error)) return(p(role = "alert", class = "nl-caution", state$error))
    tagList(if (!is.null(state$advisor_method)) p(class="pl-note","data-open"=pl_or(state$open_count,1L),
      "Read-only comparison · the raw and transformed surfaces use the same cells and genes. A smoother surface does not establish biological accuracy."),
      pl_landscape_view(state$answer,state$advisor_method,session$ns,if (!is.null(state$index)) instance(state)))
  })
  # Open only the existing raw-count explanation. No fitted terrain or label job.
  function(method) {
    if (!length(method) || !all(method %in% c("Log1k","Log10k","Pearson100","FT"))) stop("Select an available surface.")
    if (!is.null(pending())) stop("Wait for the current map or cancel it first.")
    state <- display()
    if (!is.null(state$answer) && identical(state$source,identity(FALSE))) {
      # The viewer has its own browser-side settings. A repeat click must
      # restore the requested overlay even when Shiny has cached identical HTML.
      state$advisor_method <- method
      state$advisor_goal <- input$adv_goal
      state$open_count <- pl_or(state$open_count,1L) + 1L
      display(state)
    } else start(FALSE, advisor_method=method)
  }
}
