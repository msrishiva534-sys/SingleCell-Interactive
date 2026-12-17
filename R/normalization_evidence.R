# Auxiliary labels describe a capture. Reading them never changes a count, fit or annotation.
pl_read_evidence <- function(file, capture, barcodes) {
  # Bound text parsing before allocating the table. Treat "001" and "NA" as literal identifiers.
  if (file.info(file)$size > min(16, pl_memory_limit() / 16) * 2^20)
    stop("This metadata table exceeds the size limit. Provide just the requested columns.")
  tab <- utils::read.delim(file, colClasses = "character", na.strings = NULL, check.names = FALSE,
                           quote = "", row.names = NULL, fill = FALSE, nrows = length(barcodes) + 1L)
  if (!nrow(tab) || !all(c("capture", "barcode") %in% names(tab)) || anyDuplicated(names(tab)) ||
      !any(c("group", "sample") %in% names(tab)) ||
      length(setdiff(names(tab), c("capture", "barcode", "group", "sample"))))
    stop("Use capture and barcode columns plus group, sample or both, separated by tabs.")
  pl_check_ids(tab$barcode, "barcode IDs in the evidence table")
  if (any(tab$capture != capture) || !all(tab$barcode %in% barcodes))
    stop("The capture or barcodes do not match the imported matrix. Check the capture ID and barcode suffixes.")
  index <- match(barcodes, tab$barcode)                       # Maintain the matrix order for a partial or shuffled table.
  field <- function(value) {
    if (is.null(value)) return(NULL)                         # Distinguish no sample column from missing samples.
    value[!nzchar(trimws(value))] <- NA_character_
    if (all(is.na(value))) return(NULL)
    stats::setNames(value[index], barcodes)
  }
  out <- list(groups = field(tab$group), samples = field(tab$sample))
  if (is.null(out$groups) && is.null(out$samples)) stop("Provide at least one group or sample assignment.")
  out
}

# Match the checkpoint to the adopted fit and its currently applied graph, ignoring draft controls.
pl_evidence_pair <- function(saved, after, graph, partition) {
  before <- saved$fit
  g <- saved$graph$graph
  if (is.null(before$fit) || is.null(after$fit) || is.null(g) || is.null(graph)) return(NULL)
  if (!identical(before$key, after$normalization$parent_key) || !identical(before$source, after$source) ||
      !identical(before$capture, after$capture) || !identical(before$mask, after$mask) ||
      !identical(before$qc, after$qc) || !identical(before$run$retained, after$run$retained) ||
      !identical(before$expr$counts, after$expr$counts)) return(NULL)
  # An edited graph can have the same cohort and a different denominator. Never reuse its old statistics.
  if (!identical(g$fit_key, before$key) || !identical(graph$fit_key, after$key) ||
      !identical(g$ids, before$run$retained) || !identical(graph$ids, after$run$retained) ||
      !identical(g$settings, graph$settings) || !identical(g$settings, after$normalization$graph_settings) ||
      !identical(g$k, graph$k) || !identical(g$search, graph$search) ||
      !identical(saved$graph$key, pl_graph_key(before$key, g$settings))) return(NULL)
  selected <- saved$graph$active
  prior <- if (length(selected) && identical(saved$graph$parts[[selected]]$graph, saved$graph$key))
    saved$graph$results[[selected]]                           # A pending parent partition may have no saved result.
  if (!identical(prior$ids, g$ids)) prior <- NULL
  if (!identical(partition$ids, graph$ids)) partition <- NULL
  # Hash partition membership and settings as well as edges. An old repeat cannot follow a new seed.
  key <- pl_hash(before$key, after$key, g$settings, g$idx, graph$idx, prior, partition)
  list(key = key, before = before, after = after, old = g, new = graph, p0 = prior, p1 = partition,
       links = pl_link_changes(g, graph), reconstructed = FALSE)
}

# Repeat only the Leiden optimization. No UMAP, normalization or PCA is rerun here.
pl_repeat_evidence <- function(x) {
  p <- x$p1
  if (is.null(p)) stop("Finish Leiden in Clusters before checking another seed.")
  prior <- x$p0
  if (is.null(prior)) {
    # If the user had only a parent graph, this is a new diagnostic, never a saved partition.
    prior <- pl_leiden(x$old, p$resolution, p$seed, p$n_iterations, p$beta)
  }
  list(key = x$key, prior = prior, before = pl_seed_check(x$old, prior), after = pl_seed_check(x$new, p))
}

# One place for comparison state. The report and ZIP read exactly the same evidence.
pl_normalization_evidence_server <- function(input, output, session, ctx) {
  ns <- session$ns
  repeat_result <- reactiveVal(NULL)
  reference <- reactiveVal(NULL)
  specimen <- reactiveVal("Unknown")
  attempt <- reactive({
    saved <- ctx$normalization$parent()
    if (is.null(saved)) return(NULL)
    tryCatch(pl_evidence_pair(saved, ctx$active(), ctx$graph$graph(), ctx$graph$part()),
             error = function(e) list(problem = conditionMessage(e)))
  })
  pair <- reactive({
    x <- attempt()
    if (is.null(x$problem)) x                             # Decline unsupported comparisons without blocking exports.
  })
  observeEvent(ctx$source_token(), {
    reference(NULL)                                           # Discard even an earlier upload with the same barcodes.
    specimen("Unknown")
    updateSelectInput(session, "ne_specimen", selected = "Unknown")
    repeat_result(NULL)
  }, ignoreInit = TRUE, priority = 65)
  observeEvent(input$ne_specimen, {
    if (input$ne_specimen %in% c("Cells", "Nuclei", "Unknown")) specimen(input$ne_specimen)
  })
  observeEvent(input$ne_labels, {
    reference(NULL)                                          # Revoke the old table even while a fit is hidden.
    src <- req(ctx$loaded())                                  # Capture identity belongs to the import, independent of PCA.
    data <- tryCatch(pl_read_evidence(input$ne_labels$datapath, src$identity$capture, colnames(src$counts)),
                     error = function(e) list(problem = conditionMessage(e)))
    reference(c(data, list(source = ctx$source_token())))
  })
  observeEvent(input$ne_clear, reference(NULL))
  # Retire the result even if a later visit recreates the exact same keys.
  observeEvent(pair()$key, repeat_result(NULL), ignoreNULL = FALSE, priority = 10)
  observeEvent(input$ne_previous, {
    req(pair())                                              # A hidden button cannot pop an unrelated checkpoint.
    ctx$previous()
  })
  record <- function(status) {
    a <- req(pair())$after
    ctx$decision(list(status = status, name = a$normalization$name, id = a$id))
  }
  observeEvent(input$ne_accept, record("Trial kept"))
  observeEvent(input$ne_defer, record("Decision deferred"))
  output$ne_decision <- renderUI({
    x <- pair()
    choice <- ctx$decision()
    if (!is.null(x) && identical(choice$id, x$after$id)) p(choice$status, " · ", x$after$normalization$name, " · ", choice$id)
  })
  observeEvent(input$ne_repeat, {
    x <- req(pair())
    tryCatch(repeat_result(pl_repeat_evidence(x)),
             error = function(e) showNotification(conditionMessage(e), type = "error"))
  })
  # Cache the graph work separately from the gene and barcode so browsing never invokes Leiden.
  comparison <- reactive({
    x <- pair()
    if (is.null(x)) return(NULL)
    check <- repeat_result()
    if (identical(check$key, x$key)) {
      x$repeat_check <- check
      x$reconstructed <- is.null(x$p0)
      x$p0 <- check$prior
    }
    if (!is.null(x$p0) && !is.null(x$p1)) {
      x$groups <- pl_group_changes(x$p0$membership, x$p1$membership)
      settings <- c("resolution", "seed", "objective", "n_iterations", "beta", "backend")
      x$same_settings <- identical(x$p0[settings], x$p1[settings])
    }
    x
  })
  populations <- reactive({
    x <- comparison()
    if (is.null(x)) return(NULL)
    aux <- reference()
    if (!identical(aux$source, ctx$source_token())) aux <- NULL
    x$problem <- aux$problem
    ids <- x$old$ids
    x$gene <- ctx$gene()
    if (!isTRUE(x$gene %in% rownames(x$before$run$raw))) return(NULL)
    x$external <- !is.null(aux$groups)
    # Use one frozen assignment on both sides. Never treat inferred clusters as independent truth.
    x$labels <- if (x$external) aux$groups[ids] else x$p0$membership
    x$samples <- if (!is.null(aux$samples)) aux$samples[ids]
    x$pop <- tryCatch(pl_population_evidence(x$before, x$after, x$gene, x$old, x$new, x$labels, x$samples),
                      error = function(e) list(problem = conditionMessage(e)))
    x
  })
  evidence <- reactive({
    x <- populations()
    if (is.null(x)) return(NULL)
    x$barcode <- ctx$barcode()                                # A QC-excluded selection has no coordinates.
    source <- ctx$loaded()
    x$source <- if (!is.null(source$example_id)) source$label else if (isTRUE(source$pbmc)) "Public PBMC panel" else if (isTRUE(source$pbmc1k))
      "Public 10x PBMC 1k" else if (isTRUE(source$demo)) "Synthetic classroom example" else "Uploaded RNA matrix"
    x$specimen <- if (!is.null(source$example_id) || isTRUE(source$pbmc) || isTRUE(source$pbmc1k)) "Cells" else specimen()
    x
  })
  output$ne_available <- function(...) !is.null(pair())
  output$ne_ready <- function(...) !is.null(pair()$p1)
  for (key in c("ne_available", "ne_ready"))                   # Conditional panels need these even when hidden.
    outputOptions(output, key, suspendWhenHidden = FALSE)
  output$ne_body <- renderUI({
    if (!is.null(attempt()$problem)) return(p(class = "pl-block", attempt()$problem))
    pl_evidence_story(evidence(), ns, ctx$active())
  })
  output$ne_seed <- renderUI(pl_seed_story(comparison()))
  output$ne_population <- renderUI(pl_population_story(evidence()))
  pl_evidence_tables(input, output, session, ctx, evidence)
  evidence
}
