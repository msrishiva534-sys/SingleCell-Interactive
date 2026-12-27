# The only input to the initial view is the observed matrix after cell selection.
# Stencils and ordering are local display controls. They never adopt a fit.
pl_landscape_ui <- function(ns) {
  div(class = "pl-card pl-layer pl-landscape",
    h3("How much does normalization change the counts?"),
    p("Start with raw counts from the cells you kept after quality control. Compare normalization formulas, fit a scTerrain surface or test what happens when cells lose molecules."),
    div(class = "pl-line",
      actionButton(ns("nl_start"), "Inspect raw counts", class = "btn-primary"),
      actionButton(ns("nl_terrain"), "Fit scTerrain · experimental", class = "btn-default"),
      uiOutput(ns("nl_fitted"), inline = TRUE),
      uiOutput(ns("nl_progress"), inline = TRUE)),
    uiOutput(ns("nl_view")))
}

pl_landscape_view <- function(z) {
  n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  methods <- c("Share of each cell" = "Equal", "Log 1,000" = "Log1k", "Log 10,000" = "Log10k",
    "Log 100,000" = "Log100k", "Freeman–Tukey 10,000" = "FT",
    "Pearson θ = 10" = "Pearson10", "Pearson θ = 100" = "Pearson100")
  custom <- !is.null(z$terrain)
  if (custom) methods <- c("scTerrain · fitted counts" = "Terrain", "Gene-only · fitted counts" = "GeneFit",
                           "scTerrain · log 10,000" = "TerrainLog", methods)
  if (!is.null(z$active)) {
    fit <- switch(z$active, target_fixed = "Fixed log", target_median = "Median log",
      freeman_tukey = "Freeman–Tukey", pearson = "Pearson", sct = "SCTransform v2", scran = "scran")
    if (z$active %in% pl_depth_methods) fit <- paste(fit, n(z$target))
    if (identical(z$active, "pearson") && length(z$theta)) fit <- paste(fit, "θ =", z$theta)
    methods <- c(methods, stats::setNames("Active", paste("Fitted", fit, sep = " · ")))
  }
  dropdown <- function(part, title, choices, value)
    tags$label(title, tags$select("data-nl" = part, lapply(seq_along(choices), function(i)
      tags$option(value = unname(choices[i]), selected = if (choices[i] == value) NA, names(choices)[i]))))
  check <- function(part, label, value = FALSE)
    tags$label(class = paste("nl-check", paste0("nl-",part)),
               tags$input("data-nl" = part, type = "checkbox", checked = if (value) NA), label)
  positions <- stats::setNames(seq_len(z$b), seq_len(z$b))
  if (z$technical) z$risk <- as.list(z$risk)
  payload <- jsonlite::toJSON(z, auto_unbox = TRUE, digits = 14, null = "null", na = "null")
  div(class = "nl-work", "data-landscape" = as.character(payload),
    p(class = "nl-size", strong(n(z$n), " cells × ", n(z$genes), " genes"), " · ",
      n(z$total), " counts across all measured genes in these cells. ",
      if (z$n < z$eligible) paste0("Showing ",n(z$n)," sampled from ",n(z$eligible)," eligible cells. Rare groups can drop out. Slopes and islands may move with a different sample. ")),
    if (!z$technical) p(class = "nl-caution", z$reason),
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
    if (!is.null(z$active)) p(class = "nl-caution",
      "All views here show eligible genes present in the saved layer. Sorting uses raw totals in the displayed cells. Fitted values come from the original fit."),
    div(class = "nl-tools",
      dropdown("order", "Order", c("File order" = "file", "Gene total only" = "genes",
        "Cell depth only" = "cells", "Gene total and cell depth" = "both"),
        if (is.null(z$active) && !custom) "file" else "both"),
      tags$button(type = "button", class = "btn btn-default btn-sm", "data-nl" = "compareBoth",
                  "Sort both and compare"),
      check("raw", "Raw scaffold", TRUE), check("stencil", "Normalized stencil", !is.null(z$active) || custom)),
    div(class = "nl-tools",
      dropdown("method", "Compare with", methods, if (custom) "Terrain" else if (is.null(z$active)) "Log10k" else "Active"),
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
          p("Imagine losing half the counts in a randomly chosen half of these cells. Each bar estimates the percentage of variation linked to that random assignment. Each displayed gene gets equal weight."),
          p(class = "small-muted", "Read down by formula, with log targets increasing from 1,000 to 100,000, then Freeman–Tukey, then Pearson with θ of 10 and 100. The order stays fixed as scores change."),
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
      p("data-nl" = "detail", role = "status"), p("data-nl" = "why")),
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
        "Each block averages the individual heights, including zeros. File order breaks ties."),
      p("The curved surface connects block centers with shape-preserving cubic curves (PCHIP). First interpolate across genes and then across cells. Repeat in reverse order and average the two heights before changing the scale. The intermediate heights serve only to draw the plot."),
      p("A contour follows one height on the displayed surface. An island counts connected blocks at or above the cutoff. Only shared edges count. The curve can join areas that stay separate by this rule. Ties can put more blocks above the line than requested."),
      p("Variation compares each gene’s spread after subtracting its expected count with the spread from redistributing molecules while keeping cell and gene totals fixed. A ratio of 1 matches that reference. Excess spread can come from biology, batch, background or a mixture."),
      if (z$technical) tagList(
        p("For a cell with d counts we retain exactly floor(d/2) without replacement. We average each formula over the possible new counts, dropping only negligible tails for long ranges. Pearson keeps each gene’s pooled share fixed and limits residuals to ±√", n(z$n), "."),
        p("For each gene, square the difference in mean height before and after sampling. Divide by this square plus twice the sum of the two population variances. Average over all displayed genes, assigning zero if the combined variance is negligible. A block’s signed contribution uses its own part of the mean difference. Opposing shifts can cancel."),
        p("We compared each of six settings in 12 other study panels with the average of 12 random losses per panel. Across those 72 comparisons, forecasts differed from measured changes by 0.0044 percentage points on average in absolute value. Treat smaller gaps with caution."),
        p("This calculation covers the six fixed settings in the bars. A fitted model can be inspected as a stencil. To test a saved method after loss, rerun its normalization, including any fitting it requires."))),
    tags$details(tags$summary("Can this tell me which method keeps biology?"),
      p("The calculation tests sensitivity to molecule loss. Total RNA can also rise with real cell size or activation. A flatter surface alone cannot separate these causes."),
      p("In nine studies we compared six settings against independently measured differences. The model using paired map features matched the strongest association in seven studies. Always choosing log 100,000 also matched seven. After accounting for cell depth, the model matched four and the fixed choice matched five."),
      p("A separate test repeated random molecule loss 12 times in each of seven captures. Log 1,000 showed less association with the random loss than log 100,000 in all 84 draws. Yet after loss it tracked the independent measurement less closely in six of the seven captures. Repeated draws reuse the same cells."),
      p("For example, a larger cell can carry more RNA. In one mouse brain study, log 100,000 preserved more association with measured cell diameter overall. Log 1,000 preserved more after accounting for the number of molecules captured. These answer different questions."),
      p("Choose a biological difference you can check independently, such as a known mixture or a protein measurement. Compare that evidence across settings. A method can resist molecule loss and still hide the difference you care about.")))
}

pl_landscape_server <- function(input, output, session, ctx) {
  # Use the session registry for cancellation. Only bounded, de-identified inputs are
  # serialized to a local child. The active fit is optional and never started here.
  registry <- ctx$registry
  pending <- reactiveVal(NULL)
  display <- reactiveVal(NULL)
  identity <- function(fitted, terrain = FALSE) {
    run <- ctx$run()
    list(token = ctx$analysis_token(), id = run$id,
         fit = if (fitted) req(ctx$active())$id, fitted = fitted, terrain = terrain)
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
  output$nl_fitted <- renderUI({
    req(identical(input$pill, "Normalize"), ctx$active())
    actionButton(session$ns("nl_fit"), "Inspect fitted stencil", class = "btn-sm")
  })
  start <- function(fitted, terrain = FALSE) {
    clear()
    r <- ctx$run()
    source <- identity(fitted, terrain)
    tryCatch({
      panel <- pl_landscape_prepare(r, if (fitted) ctx$active(), isTRUE(ctx$loaded()$demo), terrain = terrain)
      key <- paste0("landscape-", pl_hash(source))
      pending(list(key = key, source = source))
      mode <- pl_job_mode(length(panel$d))
      if (terrain && pl_job_can_isolate() && !isTRUE(getOption("pencil.jobs.inline", FALSE))) mode <- "background"
      registry$run("pl_landscape_compute", list(panel = panel), key,
                   if (terrain) "scTerrain preview" else "Count surface", mode)
    }, error = function(e) {
      clear()
      display(list(source = source, error = conditionMessage(e)))
    })
  }
  observeEvent(input$nl_start, start(FALSE))
  observeEvent(input$nl_terrain, start(FALSE, TRUE))
  observeEvent(input$nl_fit, start(TRUE))
  observeEvent(input$nl_cancel, clear())
  observe({
    job <- req(pending())
    if (registry$running(job$key)) return()
    answer <- registry$get(job$key)
    failure <- registry$failure(job$key)
    pending(NULL)
    registry$discard(job$key)
    if (!is.null(answer) || !is.null(failure))
      display(list(source = job$source, answer = answer, error = failure$reason))
  })
  output$nl_progress <- renderUI({
    job <- req(pending())
    tagList(span(role = "status", if (job$source$terrain) "Fitting scTerrain to the observed counts… " else "Calculating the surfaces… "),
            actionButton(session$ns("nl_cancel"), "Cancel map", class = "btn-sm"))
  })
  output$nl_view <- renderUI({
    state <- req(display())
    req(identical(state$source, identity(state$source$fitted, state$source$terrain)))
    if (length(state$error)) return(p(role = "alert", class = "nl-caution", state$error))
    pl_landscape_view(state$answer)
  })
}
