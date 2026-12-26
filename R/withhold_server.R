# Keep a study separate from the active analysis and the normalization restore stack.
pl_withhold_server <- function(input, output, session, ctx) {
  ns <- session$ns
  reg <- ctx$registry
  pending <- reactiveVal(NULL)                                # At most one new job per session.
  shown <- reactiveVal(NULL)                                  # Keep the last success while a replacement runs.
  issue <- reactiveVal(NULL)
  serial <- 0L                                                # Distinguish retries even with identical parameters.
  owner <- reactive({
    a <- ctx$active()
    graph <- ctx$graph$graph()
    p <- ctx$graph$part()
    if (is.null(a$fit) || is.null(graph) || is.null(p)) return(NULL)
    # Applied choices define ownership. A change in camera, highlighted gene or draft k does not.
    pl_hash(ctx$analysis_token(), a$key, ctx$graph$graph_key(), ctx$graph$part_key(), p$membership)
  })
  clear_pending <- function() {
    reg$discard(pending()$key)                                # Cancel just this job, including any late result.
    pending(NULL)
  }
  current <- reactiveVal(NULL)                                 # The shared registry also wakes up on unrelated job updates.
  observeEvent(owner(), {
    if (identical(current(), owner())) return()               # Ignore those updates when the applied analysis is identical.
    current(owner())
    clear_pending()
    reg$discard(shown()$key)                                  # A stale graph must never reappear after a restore.
    shown(NULL)
    issue(NULL)
  }, ignoreNULL = FALSE, priority = 20)
  result <- reactive({
    s <- shown()
    if (is.null(s) || !identical(s$owner, owner())) return(NULL)
    reg$get(s$key)                                            # Check the reference again at display and export time.
  })
  labels <- reactiveVal(NULL)
  # Changing population definitions revokes only the comparisons that use this panel context.
  replace_labels <- function(value) {
    if (isTRUE(pending()$panel)) clear_pending()
    if (isTRUE(shown()$panel)) {
      reg$discard(shown()$key)
      shown(NULL)
    }
    labels(value)
    issue(NULL)
  }
  observeEvent(ctx$source_token(), replace_labels(NULL), ignoreInit = TRUE, priority = 60)
  observeEvent(input$wh_clear_labels, replace_labels(NULL), priority = 15)
  observeEvent(input$wh_labels, {
    src <- req(ctx$loaded())
    data <- tryCatch({
      tab <- pl_read_evidence(input$wh_labels$datapath, src$identity$capture, colnames(src$counts))
      if (is.null(tab$groups)) stop("Include a group column with cell-type labels.")
      list(groups = tab$groups, capture = src$identity$capture)
    }, error = function(e) list(problem = conditionMessage(e)))
    replace_labels(data)                                      # Never fall back silently from a rejected label file.
  }, priority = 15)
  observeEvent(ctx$source_token(), {
    src <- req(ctx$loaded())
    f <- src$features
    # Use stable IDs as the values. Retrieve matches on demand for large assays.
    names <- ifelse(f$name == f$feature_id, f$name, paste0(f$name, " (", f$feature_id, ")"))
    updateSelectizeInput(session, "wh_panel_ids", choices = setNames(f$feature_id, names),
                         selected = character(), server = TRUE)
  })
  output$wh_panel_status <- renderUI({
    lab <- labels()
    if (length(lab$problem)) return(p(class = "pl-block", lab$problem, " Replace the file or clear the labels."))
    p(class = "small-muted", length(input$wh_panel_ids), " selected · ",
      if (is.null(lab)) "Matching by group membership only. No cell-type labels supplied." else
        "Supplied group labels will also be checked within each side.",
      if (!is.null(ctx$active())) paste(" Capture", ctx$active()$capture))
  })
  launch <- function(example, panel = FALSE) tryCatch({
    if (is.null(owner())) stop("Run through PCA, build a neighbor graph and run Leiden first.")
    if (example && !isTRUE(ctx$loaded()$pbmc)) stop("Load the bundled small PBMC example for this lesson.")
    a <- ctx$active()
    if (panel) {
      lab <- labels()
      if (length(lab$problem)) stop(lab$problem)
      if (!is.null(lab) && !identical(lab$capture, a$capture)) stop("Replace labels from a different capture.")
      genes <- input$wh_panel_ids
      if (example) {
        k <- pl_integer(input$wh_prefix, "Number of ranked genes", 2L)
        if (k > length(pl_platelet_panel())) stop("Choose up to 42 ranked genes.")
        genes <- head(pl_platelet_panel(), k)
      }
      args <- pl_panel_args(a, ctx$graph$graph(), ctx$graph$part(), genes, ctx$graph$marker_group(),
        example, input$wh_draws, input$wh_control_seed, input$wh_tolerance / 100, lab$groups,
        curve = if (isTRUE(input$wh_curve)) pl_or(input$wh_alternative, "reverse"))
    } else {
      args <- pl_withhold_args(a, ctx$graph$graph(), ctx$graph$part(), ctx$gene(), ctx$graph$marker_group(), example)
    }
    # Keep optional native packages isolated. Ordinary small examples can finish inline.
    backend <- a$expr$method %in% c("scran", "sct") || identical(a$normalization$info$feature_rule, "sct_residual_variance")
    mode <- if (backend || panel) pl_backend_mode() else pl_job_mode(length(a$run$retained))
    clear_pending()
    serial <<- serial + 1L
    key <- paste0("withhold-", serial, "-", owner())
    issue(NULL)
    pending(list(owner = owner(), key = key, panel = panel,
                 gene = if (!is.null(args$design$curve)) paste(length(genes), "genes · tracing two orders") else
                   if (panel) paste(length(genes), "genes · checking controls") else args$gene))
    reg$run("pl_withhold_study", args, key, "Gene withholding", mode)
  }, error = function(e) {
    clear_pending()
    issue(conditionMessage(e))                                # Leave the previous success untouched.
  })
  observeEvent(input$wh_panel_example, launch(TRUE, TRUE))
  observeEvent(input$wh_panel_run, launch(FALSE, TRUE))
  observeEvent(input$wh_example, launch(TRUE))
  observeEvent(input$wh_run, launch(FALSE))
  observeEvent(input$wh_cancel, {
    clear_pending()
    issue("Cancelled. The active analysis is unchanged.")
  }, priority = 10)
  observe({
    job <- pending()
    if (is.null(job) || !identical(job$owner, owner()) || reg$running(job$key)) return()
    x <- reg$get(job$key)
    failure <- reg$failure(job$key)
    isolate({
      if (is.null(x)) {
        issue(pl_or(failure$reason, "The comparison was retired. Run it again."))
        clear_pending()
      } else {
        reg$discard(shown()$key)                              # Release the previous study only after success.
        shown(job)
        pending(NULL)
        if (x$example) ctx$pick(gene = x$gene[1], barcode = "ATCATCTGACACCA")
        if (!is.null(x$curve)) {
          # Reset exploration only on a successful replacement. Draft and camera edits preserve the inspected step.
          n <- length(x$gene)
          other <- x$curve$plan$alternative
          orders <- setNames(c("given", other), c(if (x$example) "Ranked order" else "Panel order",
            if (other == "reverse") "Reverse order" else "Shuffled order"))
          updateSelectInput(session, "wh_path", choices = orders, selected = "given")
          updateSliderInput(session, "wh_step", max = n, value = n)
          updateSelectInput(session, "wh_series", choices = unique(x$curve$scores$model),
                            selected = x$curve$scores$model[1])
        }
        choices <- x$matches$after                            # Offer all groups, including disjoint ones.
        updateSelectInput(session, "wh_compare", choices = choices, selected = choices[1])
      }
    })
  })
  output$wh_status <- renderUI({
    if (is.null(owner())) return(p("Run through PCA, build a neighbor graph and run Leiden to begin."))
    tagList(
      p("Next single gene ", strong(ctx$gene()), " · active group ", strong(ctx$graph$marker_group()),
        ". Choose a marker row or use the gene selector. A new selection leaves the last result in place."),
      if (length(issue())) p(class = "pl-block", issue()),
      if (!is.null(pending())) p("Recomputing without ", strong(pending()$gene), "…"))
  })
  output$wh_ready <- reactive(!is.null(result()))
  output$wh_busy <- reactive(!is.null(pending()))
  output$wh_demo <- reactive(isTRUE(ctx$loaded()$pbmc))
  for (id in c("wh_ready", "wh_busy", "wh_demo")) outputOptions(output, id, suspendWhenHidden = FALSE)
  pl_panel_outputs(output, ctx, result)
  pl_curve_outputs(input, output, session, result, ctx)
  output$wh_result <- renderUI(if (!is.null(result())) pl_withhold_summary(result()))
  output$wh_math <- renderUI(pl_withhold_math(req(result()), ctx$barcode()))
  output$wh_trace <- renderUI(if (!is.null(result())) pl_withhold_trace(result(), ctx$barcode()))
  # A comparison label changes the view only. Always derive inclusion from matching barcodes.
  candidate <- reactive({
    x <- req(result())
    if (isTRUE(input$wh_compare %in% x$matches$after)) input$wh_compare else x$matches$after[1]
  })
  membership <- reactive({
    x <- req(result())
    in_new <- x$trial[x$ids] == candidate()
    ifelse(x$counts$member, ifelse(in_new, "Kept", "Lost"), ifelse(in_new, "Gained", "Outside"))
  })
  observeEvent(input$wh_mark,{
    x <- req(result())
    side <- req(input$wh_side)
    req(side %in% c("Lost","Gained","Kept"))
    ids <- x$ids[membership()==side]
    if (!length(ids)) {
      ctx$set_focus(NULL)
      return(showNotification("No cells in that category. Try another group.",type="message"))
    }
    ctx$set_focus(ids,paste(side,"after withholding · matched group",candidate()),"withholding")
  })
  output$wh_match <- renderUI({
    x <- req(result())
    m <- x$matches[x$matches$after == candidate(), ]
    p("Group ", strong(candidate()), " · ", m$shared, " kept · ", m$n_before - m$shared,
      " lost · ", m$n_after - m$shared, " gained · Jaccard ", m$shared, " / ", m$union, " = ", fmt(m$jaccard),
      if (m$tied) " · tied best match", if (m$split) " · reference split", if (m$merge) " · trial merger")
  })
  output$wh_matches <- DT::renderDT({
    m <- req(result())$matches
    # Keep the numerator and denominator even if rounded scores look alike.
    DT::datatable(m, rownames = FALSE, options = list(pageLength = 6, order = list(), lengthChange = FALSE)) |>
      DT::formatSignif("jaccard", digits = 6)
  })
  output$wh_counts <- DT::renderDT({
    x <- req(result())
    tab <- x$counts
    tab$status <- unname(membership())
    tab$links_kept <- x$links$rows$kept
    tab <- tab[order(!tab$member, tab$status, tab$barcode), c("barcode", "member", "status", "observed",
      "input", "before", "after", "expected", "deviance", "links_kept")]
    pl_layer_table(tab, ns, "wh_counts", "barcode", "wh_calculation", x$fit_key, shown()$key,
                   decimals = c("expected", "deviance"))
  })
  observeEvent(input$wh_counts_pick, {
    x <- req(result())
    e <- input$wh_counts_pick
    # Reject a queued click from a different run even if it contains a valid barcode.
    if (identical(e$run, x$fit_key) && identical(e$scope, shown()$key) && isTRUE(e$id %in% x$ids))
      ctx$pick(barcode = e$id)
  })
  output$wh_plot <- renderPlot(pl_withhold_plot(req(result()), membership(), ctx$barcode()), res = 100)
  result                                                       # A read-only handle shared with the ZIP writer.
}
