# The two-gene lesson always uses the all-gene library-depth log reference.
# Cell membership and both axes are frozen at the explicit Fit action.
pl_two_fit <- function(expr, genes, scale = TRUE, anchor = NULL, seed = 42L) {
  if (length(genes) != 2L || anyDuplicated(genes) ||
      !all(genes %in% rownames(expr$log)))
    stop("Choose two different feature IDs from this run.")
  ids <- colnames(expr$log)
  if (!is.null(anchor)) {
    if (length(anchor) != 1L || !anchor %in% ids || length(ids) < 3L)
      stop("For the exercise, select a retained barcode and retain at least three cells.")
    ids <- c(head(ids[ids != anchor], 2L), anchor)
  }
  if (length(ids) < 2L) stop("Retain at least two cells to measure spread.")
  # Allow for two dense columns, SVD workspace, 17-digit representations,
  # serialized copies and browser buffers. Never subsample the all-cell fit.
  bytes <- length(ids) * (2 * 8 * 16 + 1024) + 6 * sum(nchar(ids, type = "bytes"))
  if (bytes > 128 * 1024^2)
    stop(sprintf("Ruler preview estimate %.1f MiB exceeds 128 MiB. Try the three-cell exercise or a smaller input.", bytes / 1024^2))
  pair <- list(log = expr$log[genes, ids, drop = FALSE]) # Preserve the log arithmetic used by the teaching canvas.
  fit <- pl_fit(pair, genes, npc = 2L, scale = scale, seed = seed)
  if (length(fit$genes) != 2L)
    stop("No usable spread for ", paste(setdiff(genes, fit$genes), collapse = ", "),
         ". Change that gene or fit more cells.")
  stopifnot(identical(unname(fit$genes), unname(genes)), identical(rownames(fit$scores), ids))
  list(genes = genes, ids = ids, anchor = anchor, fit = fit, bytes = bytes,
       log = pair$log, counts = expr$counts[genes, ids, drop = FALSE],
       target = expr$target, totals = expr$totals[ids], scaled = scale, seed = seed)
}

# String representations survive both Shiny's serializer and JSON transport.
pl_two_payload <- function(pair, act, token) {
  f <- pair$fit
  d <- function(x) sprintf("%.17g", as.numeric(x))
  gene_call <- paste(encodeString(pair$genes, quote = '"'), collapse = ", ")
  call <- sprintf("pl_two_fit(expr, c(%s), scale = %s, anchor = %s, seed = %dL)",
                  gene_call, pair$scaled,
                  if (is.null(pair$anchor)) "NULL" else encodeString(pair$anchor, quote = '"'), pair$seed)
  list(token = token, run = act$id, capture = act$capture, scaled = pair$scaled,
       ids = unname(pair$ids), genes = unname(pair$genes), three = !is.null(pair$anchor),
       totals = d(pair$totals), target = d(pair$target), bytes = pair$bytes,
       raw = lapply(1:2, function(j) d(pair$counts[j, ])),
       log = lapply(1:2, function(j) d(pair$log[j, ])),
       center = d(f$center), divisor = d(f$scale), sd = d(f$sd),
       pc = d(f$loadings[, 1L]), rank = ncol(f$scores), tied = any(f$tied),
       variance = d(f$variance[1L]), solver = f$solver,
       call = paste("expr <- pl_expression(run)", call, sep = "\n"))
}

pl_two_ui <- function(ns) {
  btn <- function(key, label) tags$button(type = "button", class = "btn btn-default btn-sm",
                                          "data-tw" = key, label)
  div(class = "pl-card tw",
      tags$head(tags$link(rel = "stylesheet", href = "phase-two.css"),
                tags$script(src = "phase-two.js", defer = NA)),
      div(class = "pl-question", "How much of this cell’s difference can one ruler keep?"),
      p("Fit a line through the average of two log-normalized genes. Turn it to see which differences disappear. This separate fit leaves the full PCA unchanged."),
      div(class = "tw-choose",
          selectizeInput(ns("tw_x"), "Horizontal gene", choices = NULL, width = "100%"),
          selectizeInput(ns("tw_y"), "Vertical gene", choices = NULL, width = "100%"),
          actionButton(ns("tw_fit"), "Fit two genes", class = "btn-primary")),
      div(class = "tw-options",
          actionButton(ns("tw_use"), "Use selected gene on X", class = "btn-sm"),
          checkboxInput(ns("tw_three"), "Exercise only · selected cell and first two other retained cells", FALSE, width = "auto")),
      uiOutput(ns("tw_status"), role = "status"),
      div(id = ns("tw_view"), "data-pick" = ns("tw_pick"), hidden = NA,
          div(class = "tw-links", btn("x", "X"), btn("y", "Y"), span("Select an axis to trace its gene.")),
          div(class = "tw-layout",
              div(class = "tw-graph",
                  tags$canvas(role = "img", "aria-label" = "Ruler and cell positions. Use the source rows below to select a barcode."),
                  div(class = "tw-key", span("A · cell"), span("B · projection"), span("C · mean")),
                  div(class = "tw-hint", "Click to inspect one cell. Repeated clicks cycle through overlapping dots. Drag a box to highlight all cells inside, including ties.")),
              div(class = "tw-reader",
                  tags$label("for" = ns("tw_angle"), "Turn the ruler ", span("data-tw" = "angle")),
                  tags$input(type = "range", id = ns("tw_angle"), min = -180, max = 180, step = "any", value = 0),
                  div(class = "tw-links", btn("reset", "Fitted PC1"), btn("flat", "Horizontal"), btn("across", "Perpendicular")),
                  div("data-tw" = "result", "aria-live" = "polite"),
                  div("data-tw" = "bars"),
                  p("PCA maximizes the spread along the ruler across cells. One cell can keep more or less than the group."))),
          tags$details(class = "pl-math tw-math",
                       tags$summary(title = "Trace the counts, projection and spread for this fit.",
                                    "Show the math · from counts to the triangle"),
                       div(class = "tw-links", btn("copy", "Copy calculation"), span(role = "status", "data-tw" = "copied")),
                       div("data-tw" = "math")),
          tags$details(class = "pl-math tw-source",
                       tags$summary("Inspect contributing rows and select a cell"),
                       p("One row per fitted barcode in fit order, including zero entries. Search and paging only change this table. Choose a row to pin its calculation."),
                       div(class = "tw-links", tags$input(type = "search", placeholder = "Find barcode", "aria-label" = "Find barcode in fit"),
                           btn("previous", "Previous"), btn("next", "Next"), span("data-tw" = "page")),
                       div(class = "tw-table", "data-tw" = "rows")),
          div(class = "pl-note", "Next, keep this barcode selected and inspect the full PCA. Adding genes changes the fitted direction and what counts as total variation.")))
}

pl_two_server <- function(input, output, session, active, gene, barcode, pick, source_token = NULL, selections=NULL) {
  last <- reactiveVal(NULL)
  failure <- reactiveVal(NULL)
  if (!is.null(source_token)) observeEvent(source_token(), {
    last(NULL)
    failure(NULL)
  }, ignoreInit = TRUE, priority = 80)
  valid <- reactive({
    a <- active()
    m <- last()
    if (!is.null(a) && !is.null(m) && identical(m$id, a$id) &&
        identical(m$key, a$key) && identical(m$capture, a$capture)) m
  })
  send <- function(...) session$sendCustomMessage("plTwo", list(view = session$ns("tw_view"), ...))
  choices <- reactive({
    a <- req(active())
    ids <- rownames(a$expr$log)
    info <- a$run$features
    names0 <- info$name[match(ids, info$feature_id)]
    labels <- if (length(names0)) ifelse(is.na(names0) | names0 == ids, ids, paste0(names0, " · ", ids)) else ids
    stats::setNames(ids, labels)
  })
  observeEvent(active(), {
    a <- active()
    failure(NULL)
    req(a, a$features$rank)
    f <- a$features
    if (!is.null(f$zero_variance)) f <- f[!f$zero_variance, , drop = FALSE]
    ranked <- f$gene[order(f$rank)]
    best <- unique(c(ranked, unname(choices())))
    for (j in 1:2) {
      key <- c("tw_x", "tw_y")[j]
      old <- input[[key]]
      selected <- if (length(old) && old %in% choices()) old else best[j]
      pl_select(session, key, choices(), selected[!is.na(selected)])
    }
  }, ignoreNULL = FALSE)
  observeEvent(input$tw_use, {
    req(active(), gene() %in% choices())
    if (identical(input$tw_y, gene()) && length(input$tw_x))
      pl_select(session, "tw_y", choices(), input$tw_x)
    pl_select(session, "tw_x", choices(), gene())
  })
  observeEvent(input$tw_fit, {
    a <- active()
    if (is.null(a)) return()
    tryCatch(withProgress(message = "Fitting the two-gene ruler", {
      ids <- c(input$tw_x, input$tw_y)
      anchor <- if (isTRUE(input$tw_three)) as.character(barcode())
      pair <- pl_two_fit(a$expr, ids, a$settings$scale, anchor, a$settings$seed)
      incProgress(0.7)
      model <- pl_two_payload(pair, a, as.character(input$tw_fit))
      last(list(id = a$id, key = a$key, capture = a$capture, model = model))
      failure(NULL)
    }), error = function(e) failure(conditionMessage(e)))
  })
  observe({
    m <- valid()
    if (is.null(m)) send(clear = TRUE) else
      send(model = m$model, barcode = isolate(barcode()), gene = isolate(gene()))
  })
  observe({
    m <- valid()
    if (!is.null(m)) {
      chosen <- if (is.function(selections$focus)) selections$focus()$ids
      send(token=m$model$token,barcode=barcode(),gene=gene(),
           marked=as.list(which(m$model$ids %in% chosen)-1L))
    }
  })
  observeEvent(input$tw_pick, {
    event <- input$tw_pick
    m <- valid()
    if (is.null(m) || !identical(event$token, m$model$token)) return()
    if (isTRUE(event$box) && is.function(selections$set_focus)) {
      ids <- unique(as.character(unlist(event$ids,use.names=FALSE)))
      req(all(ids %in% m$model$ids))
      selections$set_focus(ids,paste("Two-gene PCA",paste(m$model$genes,collapse=" and ")),"two-gene",m$model$genes)
      if (!length(ids)) showNotification("No cell centers in that box.",type="message")
      return()
    }
    if (length(event$barcode) == 1L && event$barcode %in% m$model$ids) pick(barcode = event$barcode)
    if (length(event$gene) == 1L && event$gene %in% m$model$genes) pick(gene = event$gene)
  })
  output$tw_status <- renderUI({
    a <- active()
    if (is.null(a)) return(p("Run the current analysis first to make retained cells available."))
    m <- valid()$model
    tagList(
      # Keep teaching coordinates distinguishable from a signed or pooled full fit.
      p(strong("Two-gene lesson · "), "Library-depth log expression at target ", a$expr$target,
        ". Full PCA uses ", pl_input_label(a$expr), "."),
      if (!is.null(failure())) p(class = "text-danger", "Fit failed. ", failure(),
                                if (!is.null(m)) " The last successful fit remains below."),
      if (is.null(m)) p("Choose two genes with changing expression. The initial suggestions follow the deviance ranking among varying genes. You can also search outside the feature mask.")
      else div(class = "tw-status",
               strong(if (m$three) "Three-cell exercise" else "All retained cells"),
               sprintf(" · %s cells · %s", length(m$ids), if (m$scaled) "Standardized (SD units). Equal variance can amplify noise." else "Centered (log units). More variable genes can dominate."),
               if (!identical(c(input$tw_x, input$tw_y), m$genes) || !identical(isTRUE(input$tw_three), m$three))
                 strong(" Pending choices. Fit two genes again to apply them."),
               if (m$rank == 1L) p("Only one direction has measurable spread. The fitted line already captures it all."),
               if (m$tied) p("The leading variances are equal or nearly equal. Other directions can fit equally well within numerical tolerance.")))
  })
}
