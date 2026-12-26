# Separate the fitted result from any later choice of independent validation labels.
pl_research_sensitivity_ui <- function(ns) {
  tags$details(id = ns("rs_panel"), class = "pl-card pl-layer",
    tags$summary("Would these cells still group together if we had captured less RNA?"),
    p("Track the Gene selected above. Each recorded molecule has the same chance of staying. A cell with twice as many counts will still tend to have twice as many. Your original analysis stays open."),
    uiOutput(ns("rs_ready")),
    div(class = "pl-line",
      radioButtons(ns("rs_mode"), "Which cells?", c("Keep the original cells" = "fixed", "Repeat quality control" = "qc")),
      checkboxGroupInput(ns("rs_levels"), "Chance of keeping each count", c("75%" = ".75", "50%" = ".5", "25%" = ".25"), selected = ".5", inline = TRUE),
      numericInput(ns("rs_seed"), "First random seed", 17, min = 1, step = 1, width = "145px"),
      numericInput(ns("rs_repeats"), "Draws per level", 2, min = 2, max = 5, step = 1, width = "145px")),
    p("Use fixed cells to isolate count loss. Repeat quality control to find cells that pass or fail after sampling. Candidate barcodes, prior decisions and quality rules stay fixed. Reuse a seed to reproduce the draw."),
    checkboxGroupInput(ns("rs_methods"), "Compare each workflow with its own 100% result",
      c("Current workflow" = "active", "Fixed log" = "target_fixed", "Median log" = "target_median",
        "Freeman–Tukey" = "freeman_tukey", "Pearson" = "pearson", "scran" = "scran", "SCTransform v2" = "sct"),
      selected = "active", inline = TRUE),
    p("All selected workflows get exactly the same random counts. More draws or workflows take longer. A 100% control runs once for each method."),
    div(class = "pl-line",
      actionButton(ns("rs_run"), "Test lower capture", class = "btn-primary"),
      actionButton(ns("rs_cancel"), "Cancel sampling"),
      downloadButton(ns("rs_download"), "Download attempt history")),
    uiOutput(ns("rs_result"), role = "status"),
    tags$details(id=ns("rs_inspect"), tags$summary("Follow individual cells, small groups and the selected gene"),
      selectInput(ns("rs_trial"), "Inspect a completed trial", NULL),
      uiOutput(ns("rs_detail")),
      tags$details(id=ns("rs_classifier"),
        tags$summary("Would SingleR still give these cells the same names?"),
        p("SingleR compares each cell with labeled gene profiles. Run it on the original and reduced counts of the same retained cells. Both use the same human reference and all measured genes matched by symbol. Your saved cell types and groups stay in place."),
        selectInput(ns("rs_ref"), "Reference for both measurements",
          c("Human immune cells · Monaco broad labels"="monaco_main",
            "Human immune cells · Monaco fine labels"="monaco_fine",
            "Human tissues · Human Primary Cell Atlas"="hpca_main")),
        checkboxInput(ns("rs_human"), "I confirmed human cells and a reference that covers my tissue.", FALSE),
        p("A reference can miss a real cell type. A stable name can still be wrong. A different name means the assignment depends on which molecules survived. At 100% both sides reuse the same calls."),
        div(class="pl-line", actionButton(ns("rs_classify"), "Compare SingleR calls"),
            actionButton(ns("rs_cancel_calls"), "Cancel cell typing")),
        uiOutput(ns("rs_calls"), role="status"), DT::DTOutput(ns("rs_call_table"))),
      uiOutput(ns("rs_trace")),
      p("Each row starts with one original or newly retained cell. Search by barcode to see which group it joined. Cluster numbers are local names. Check the shared cells before deciding that a group changed."),
      DT::DTOutput(ns("rs_cells")),
      h4("Which original groups lost members?"),
      p("Start with the smallest groups. A population can split across clusters even when all its cells passed quality control."),
      DT::DTOutput(ns("rs_groups")),
      h4("Did the same marker genes stand out?"),
      p("Each row follows one original group. Pool its raw counts and compare each gene’s share of RNA with its share in all other groups. Rank the ten largest positive differences, breaking ties by gene ID. Read each list from highest to lowest."),
      p("Use the same group labels after sampling, excluding new cells. A blank recovery means the comparison was unavailable. Large libraries contribute more. This descriptive check cannot establish a cell type."),
      DT::DTOutput(ns("rs_markers"))),
    tags$details(id=ns("rs_independent"), tags$summary("Check independent evidence after fitting"),
      p("Use evidence that did not help select genes, assign cells or tune these settings. Repeated tuning against the same labels makes an apparent success less convincing."),
      selectInput(ns("rs_kind"), "Which evidence should we compare?",
        c("None" = "none", "Sorted populations" = "sorted", "Surface protein level" = "protein",
          "Independent reference labels" = "reference", "Cell hashing" = "hash", "Genotype" = "genotype",
          "Sample sheet · cell type" = "cell_type", "Sample sheet · donor" = "donor",
          "Sample sheet · sample" = "sample", "Sample sheet · batch" = "batch")),
      uiOutput(ns("rs_format")),
      fileInput(ns("rs_labels"), "Optional evidence table (.tsv)", accept = c(".tsv", ".txt")),
      uiOutput(ns("rs_evidence")),
      downloadButton(ns("rs_checks"), "Download checks for this trial"),
      p("Public files contain summaries only. With real barcodes enabled, the attempt history also saves group membership and a record of each distinct evidence check. Download this trial separately for the marker lists and individual SingleR calls.")),
    tags$details(tags$summary("What changed and how were the numbers calculated?"),
      p("For each count y we draw a random integer between 0 and y using a binomial distribution. At 50%, a count of 4 averages 2 over repeated draws, but an individual draw can give 0 through 4. All methods share the exact same draw for a seed and level. Reuse a seed with the same input order to compare fixed cells with repeated QC. Different levels reuse seeds, so treat them as related experiments."),
      p("Quality control starts from the same candidate barcodes. Fixed mode fails the trial if a retained cell loses every count. Repeat mode recalculates quality thresholds. It does not call new cells from empty droplets."),
      p("We refit gene selection, normalization, principal components, neighbors and Leiden clusters. The current recipe keeps its feature rule. Other recipes reselect by deviance, except SCTransform which uses residual variance. Median targets follow the new totals. PCA and clustering seeds stay fixed."),
      p("The adjusted Rand index compares which pairs stay together among shared cells. One means the same grouping, zero is the reference for random assignment at these group sizes, and negative values are possible. An undefined comparison is left blank."),
      p("A stable group can still have the wrong biological label. Removing counts cannot reproduce cell damage, new background RNA or differences among donors."),
      p("Method context · ", tags$a(href = "https://www.nature.com/articles/s41592-023-01814-1",
        "Ahlmann-Eltze & Huber, 2023", target = "_blank", rel = "noopener noreferrer"),
        ". These draws are local sensitivity tests on your matrix. Code in R/research_sensitivity.R.")))
}

# Report splits and losses using the original group sizes, including groups lost entirely.
pl_thin_groups <- function(reference, trial) {
  sizes <- table(reference$partition$membership)
  pairs <- trial$groups
  # Rejoin missing baseline groups after the overlap calculation restricted to common cells.
  missing <- setdiff(names(sizes), pairs$before)
  rows <- data.frame(original = pairs$before, matched = pairs$after,
    size = as.integer(sizes[pairs$before]), survived = pairs$n_before,
    shared = pairs$shared, split = pairs$split, merge = pairs$merge)
  if (length(missing)) rows <- rbind(rows, data.frame(original = missing, matched = NA_character_,
    size = as.integer(sizes[missing]), survived = 0, shared = 0, split = NA, merge = NA))
  rows[order(rows$size, rows$original, -rows$shared), ]
}


# Distinguish cell loss from losing a marker in cells that still passed QC.
pl_thin_interpret <- function(z) {
  x <- z$fit
  original <- z$positive
  retained <- intersect(original, x$graph$ids)
  lost <- setdiff(retained, x$positive)
  switched <- x$links$barcode[x$links$kept < x$links$before]
  a <- length(intersect(switched, lost))
  b <- length(intersect(switched, intersect(retained, x$positive)))
  tags$details(
    tags$summary("What does this comparison suggest about my data?"),
    p(strong("Observation. "), length(original), " cells had a count for ", z$gene, ". ",
      length(original) - length(retained), " left the cohort and ", length(lost), " stayed but lost detection."),
    p(strong("Possible explanation. "), "Losing a few molecules can hide a difference between cell types."),
    p(strong("Alternative. "), "Other genes, the genes selected again for PCA or a change in cohort can alter the same neighborhoods."),
    p(strong("Supporting check. "), a, " of the ", length(lost), " cells that lost detection also lost a neighbor among shared cells."),
    p(strong("Countercheck. "), b, " of ", length(retained) - length(lost),
      " cells still positive also lost a neighbor. A zero denominator means that check has no evidence."),
    p(strong("Next. "), "Compare those barcodes across the other draws, then with an independent label."),
    p(strong("Unresolved. "), "These changes cannot establish that this gene caused the difference or validate a cell type."))
}

# A spreadsheet may interpret a user-provided name as a formula even inside a quoted CSV cell.
# Escape text only. Correlations, other signed numbers and JSON records keep their original values.
pl_thin_csv <- function(tab,file) {
  for (field in names(tab)) {
    x <- tab[[field]]
    if (!is.character(x)) next
    risky <- !is.na(x) & grepl("^[[:space:]]*[=+@-]",x)
    tab[[field]][risky] <- paste0("'",x[risky])
  }
  utils::write.csv(tab,file,row.names=FALSE)
}

pl_research_sensitivity_server <- function(input, output, session, ctx) {
  ns <- session$ns
  reg <- ctx$registry
  job <- reactiveVal(NULL)
  history <- reactiveVal(list())
  reviews <- reactiveVal(list())
  result <- reactiveVal(NULL)
  issue <- reactiveVal(NULL)
  # Cache this identity until the graph, partition or fit changes. No label enters the key.
  version <- reactive({
    g <- ctx$graph$graph()
    p <- ctx$graph$part()
    if (is.null(g) || is.null(p)) return(NULL)
    pl_hash(ctx$analysis_token(), ctx$active()$key, g$settings, g$idx, p)
  })
  output$rs_ready <- renderUI({
    if (is.null(version())) return(p(class = "pl-note", "First click Run through PCA. In Neighbors click Build graph, maps and clusters."))
    a <- ctx$active()
    if (identical(a$run$settings$correction, "yes") || !is.null(a$run$settings$artifact))
      return(p("Return to original UMI counts before testing lower capture."))
    p(if (!identical(a$run$settings$correction, "no"))
        strong("Provisional. Prior RNA correction is unknown, so one count may not represent one molecule. "),
      strong(pl_input_label(a$expr)), " · ", length(a$run$retained), " retained cells · ",
      "Track detection of ", strong(ctx$gene()), ". Change the gene above before running.")
  })
  append_record <- function(j, s, reason = "") {
    rows <- history()
    # Keep failed and cancelled attempts in the same history as successes.
    if (is.character(s)) s <- transform(j$plan, status = s, notes = reason)
    # Keep the ordered ID dictionary once per request, including cancelled and failed jobs.
    s$candidate_ids <- NA_character_
    s$candidate_ids[1] <- as.character(jsonlite::toJSON(unname(j$candidates)))
    rows[[length(rows) + 1L]] <- data.frame(attempt = j$number, capture = j$capture, fit = j$fit,
      marker = j$gene, mode = j$mode, settings = j$settings, versions = j$versions,
      s[, c("method","retention","seed","status")],
      s[setdiff(names(s), c("method","retention","seed","status","mode"))])
    history(rows)
  }
  stop_job <- function() {
    j <- job()
    if (!is.null(j)) {
      reg$discard(j$key)
      append_record(j, "cancelled")
      job(NULL)
      issue("Sampling cancelled. The original analysis is unchanged.")
    }
  }
  observeEvent(input$rs_cancel, stop_job())
  # Finishing any worker invalidates the shared registry. Reset only on a changed baseline identity.
  reference_key <- reactiveVal(NULL)
  observe({ reference_key(version()) }, priority = 30)
  observeEvent(reference_key(), {
    stop_job()
    result(NULL)
    issue(NULL)
  }, ignoreNULL = FALSE, priority = 20)
  # Evidence cannot follow another source, even if that source reuses barcode sequences.
  evidence_file <- reactiveVal(NULL)
  observeEvent(ctx$source_token(), {
    history(list())
    reviews(list())
    evidence_file(NULL)
  }, priority = 10)
  observeEvent(input$rs_labels, evidence_file(input$rs_labels$datapath))

  observeEvent(input$rs_run, {
    if (!is.null(job())) return(issue("Let sampling finish or cancel it first."))
    tryCatch({
      if (is.null(version())) stop("Build the graph and Leiden clusters first.")
      seeds <- pl_integer(input$rs_repeats, "Draws per level", 2)
      first <- pl_integer(input$rs_seed, "First random seed", 1)
      if (seeds > 5 || first > .Machine$integer.max - seeds) stop("Use 2–5 draws and a smaller positive seed.")
      seeds <- as.double(first) + seq_len(seeds) - 1
      levels <- as.numeric(input$rs_levels)
      if (!length(levels) || !all(levels %in% c(.75,.5,.25))) stop("Choose at least one lower capture probability.")
      a <- ctx$active()
      labels <- if (input$rs_mode == "qc" && is.function(ctx$study_input)) ctx$study_input()$labels
      spec <- pl_thin_spec(a, ctx$graph$graph(), ctx$graph$part(), labels, ctx$gene(), input$rs_mode, input$rs_methods)
      key <- pl_hash("thinning", version(), levels, seeds, spec$gene, spec$mode, spec$methods, length(history()))
      plan <- rbind(expand.grid(method = spec$methods, retention = 1, seed = 0L, stringsAsFactors = FALSE),
        expand.grid(method = spec$methods, retention = levels, seed = seeds, stringsAsFactors = FALSE))
      # Store candidate positions for review overrides so a default export contains no barcodes.
      overrides <- a$run$settings$overrides
      overrides <- data.frame(candidate = match(overrides$barcode, a$run$candidates), keep = overrides$keep)
      packages <- c(a$versions, spec$graph$versions,
        vapply(c("scran", "scuttle", "sctransform", "glmGamPoi"), pl_pkg_version, character(1)))
      packages <- packages[!duplicated(names(packages))]
      # Save settings up front so a crashed or cancelled worker still leaves a reproducible record.
      j <- list(key = key, version = version(), number = length(history()) + 1L, mode = spec$mode,
        fit = a$key, gene = spec$gene, capture = a$capture, plan = plan, candidates = a$run$candidates,
        settings = jsonlite::toJSON(list(source = a$source, called_md5 = a$run$settings$called_md5,
          input_mode = a$run$settings$input_mode, target_fixed = a$run$settings$target_fixed,
          normalization = list(feature_rule = pl_or(spec$a$normalization$info$feature_rule,"deviance"),
            solver = spec$a$normalization$info$solver, theta = spec$a$normalization$info$theta,
            clip = spec$a$normalization$info$clip), marker = spec$gene, rng = RNGkind(),
          correction = a$run$settings$correction, graph = spec$graph$settings, k = spec$graph$k, model = a$settings,
          partition = spec$partition[c("resolution","seed","n_iterations","beta")],
          rule = a$run$settings$target_rule, target = a$expr$target, input = a$expr$method,
          overrides = overrides, QC = a$run$settings[c("top_k","nmads","mt_pct_min","mt_prefix","min_candidate_total")]),
          auto_unbox = TRUE, digits = NA),
        versions = paste(names(packages), packages, collapse = " · "))
      j$settings <- as.character(j$settings)
      job(j)
      issue(NULL)
      result(NULL)
      reg$run("pl_thin_study", list(spec = spec, levels = levels, seeds = seeds), key, "Sampling",
        if (isTRUE(getOption("pencil.jobs.inline", FALSE))) "inline" else "background")
    }, error = function(e) {
      # Record a rejected request even before a legal list of methods and seeds exists.
      if (is.null(job())) {
        rows <- history()
        rows[[length(rows) + 1L]] <- data.frame(attempt = length(rows) + 1L, status = "rejected",
          settings = as.character(jsonlite::toJSON(list(mode=input$rs_mode,methods=input$rs_methods,
            levels=input$rs_levels,repeats=input$rs_repeats,seed=input$rs_seed),auto_unbox=TRUE)),
          notes = conditionMessage(e))
        history(rows)
      } else {
        append_record(job(), "failed", conditionMessage(e))
        job(NULL)
      }
      issue(conditionMessage(e))
    })
  })
  observe({
    j <- job()
    if (is.null(j)) return()
    x <- reg$get(j$key)
    failure <- reg$failure(j$key)
    if (is.null(x) && is.null(failure)) return()
    isolate({
      if (!is.null(x)) {
        append_record(j, pl_thin_private_trials(x,j$candidates))
        x$attempt <- j$number
        result(x)
        completed <- which(x$summary$status == "ok")
        rows <- x$summary[completed, ]
        updateSelectInput(session, "rs_trial", choices = if (length(completed))
          setNames(completed, paste(rows$trial, rows$method, 100 * rows$retention, "% · seed", rows$seed)) else character(),
          selected = if (length(completed)) tail(completed, 1L))
      } else {
        append_record(j, "failed", failure$reason)
        issue(failure$reason)
      }
      job(NULL)
      reg$discard(j$key)
    })
  })
  output$rs_result <- renderUI({
    if (!is.null(job())) return(p(class = "pl-note", "Reprocessing ", nrow(job()$plan), " trials in the background. You can cancel without changing your analysis."))
    if (!is.null(issue())) return(p(class = "pl-note", issue()))
    x <- result()
    if (is.null(x)) return(NULL)
    s <- x$summary
    # Preserve machine-readable names in the saved recipe. Show their meaning in the lesson.
    display_method <- function(key) {
      method <- sub("^current ", "", key)
      paste0(if (startsWith(key,"current ")) "Current · " else "", pl_input_label(list(method=method)))
    }
    tab <- data.frame(Method = vapply(s$method,display_method,"",USE.NAMES=FALSE), Keep = paste0(100 * s$retention, "%"), Seed = s$seed,
      Cells = s$retained, Lost = s$lost, Added = s$gained, Empty = s$zeros,
      Neighbors = ifelse(s$status == "ok", paste(s$links, "/", s$eligible), "Failed"),
      Groups = round(s$ari, 3), Detected = ifelse(is.na(s$marker_kept) | s$marker_before == 0, "—", paste(s$marker_kept, "/", s$marker_before)))
    tagList(h4("How much of the original pattern survived?"),
      p(strong(if (s$mode[1] == "fixed") "Fixed cells" else "Quality control repeated"), " · Gene ", strong(x$gene),
        ". These results use the settings at the last click. Seed 0 marks the 100% control."),
      if (isTRUE(s$provisional[1])) p(strong("Provisional result. Prior correction of the input is unknown.")),
      p("Read across one draw. Lost and Added count cells leaving or joining after quality control. Empty counts cells left with no recorded RNA. Neighbors shows how many original links are still present among shared cells."),
      p("Groups compares which pairs still belong together, allowing for chance. A score of 1 means the same grouping. Detected counts cells that started with this gene and still have it after sampling and filtering."),
      if (!any(s$marker_before > 0)) p("No original cell had a count for this gene. Marker recovery is undefined."),
      p("Current compares against the active fit. Each extra workflow uses its own unthinned result as reference, so its 100% row agrees by construction."),
      div(class = "pl-overflow", calc_table(tab, text = TRUE)),
      lapply(which(nzchar(s$notes)), function(i) p("Trial ", i, " · ", s$notes[i])),
      p("Losing a marker may reflect chance when counts are small. Check whether the same cells lose neighbors across draws. A high overall score can hide a small population that disappeared."),
      p("Without independent measurements, stability cannot tell us which cell identities are correct."))
  })
  selected <- reactive({
    x <- req(result())
    i <- as.integer(req(input$rs_trial))
    req(isTRUE(i %in% which(x$summary$status == "ok")))
    method <- x$summary$method[i]
    ref <- x$reference[[method]]
    if (is.null(ref)) ref <- x$reference$active
    list(fit = x$trials[[i]], ref = ref, i = i, gene = x$gene, positive = x$positive)
  })
  # Link each optional rerun to a single completed draw. A late result cannot follow a new choice.
  call_job <- reactiveVal(NULL)
  call_result <- reactiveVal(NULL)
  call_note <- reactiveVal(NULL)
  call_source <- reactive({
    x <- result()
    if (is.null(x)) return(NULL)
    pl_hash(x$attempt, input$rs_trial, input$rs_ref, isTRUE(input$rs_human))
  })
  log_call <- function(j, status, note="", calls=NULL) {
    rows <- history()
    rows[[length(rows)+1L]] <- data.frame(attempt=length(rows)+1L, parent_attempt=j$attempt,
      trial=j$trial, method=paste("SingleR",j$ref), retention=j$retention, seed=j$seed,
      matrix_id=j$matrix_id, capture=j$capture, fit=j$fit, status=status, notes=note,
      reference_hash=pl_or(calls$hash,NA_character_), versions=paste(names(calls$versions), calls$versions, collapse=" · "),
      singler_paired=pl_or(calls$paired,NA_integer_), singler_changed=pl_or(calls$changed,NA_integer_),
      singler_uncertain=pl_or(calls$uncertain,NA_integer_))
    history(rows)
  }
  cancel_call <- function() {
    j <- call_job()
    if (!is.null(j)) {
      reg$discard(j$key)
      # A source switch deliberately clears the old capture's history.
      if (identical(j$source,ctx$source_token())) log_call(j, "cancelled")
      call_job(NULL)
      call_note("Cell typing cancelled. The sampling result is unchanged.")
    }
  }
  observeEvent(input$rs_cancel_calls, cancel_call())
  observeEvent(call_source(), {
    cancel_call()
    call_result(NULL)
    call_note(NULL)
  }, ignoreNULL=FALSE, priority=15)
  observeEvent(input$rs_classify, {
    if (!is.null(call_job())) return()
    x <- result()
    if (is.null(x)) return(call_note("Run the sampling experiment and select a completed draw first."))
    z <- selected()
    ref <- input$rs_ref
    req(ref %in% c("monaco_main","monaco_fine","hpca_main"))
    s <- x$summary[z$i,]
    a <- ctx$active()
    j <- list(key=pl_hash("sample-calls",version(),call_source(),length(history())),
              choice=call_source(), source=ctx$source_token(), trial=z$i, attempt=x$attempt,
              capture=a$capture, fit=a$key, ref=ref, retention=s$retention, seed=s$seed, matrix_id=s$matrix_id)
    call_result(NULL)
    call_note(NULL)
    tryCatch({
      if (!isTRUE(input$rs_human)) stop("Confirm the species and tissue match before using a human reference.")
      status <- pl_backend_status(ref)
      if (!status$ok) stop(status$reason, " Choose SingleR in Setup, install the reference and restart the app.")
      shared <- intersect(z$ref$graph$ids, z$fit$graph$ids)
      call_job(j)
      reg$run("pl_thin_classify", list(counts=a$run$raw[,a$run$candidates,drop=FALSE], features=a$run$features,
        ids=shared, retention=s$retention, seed=s$seed, matrix_id=s$matrix_id, ref_id=ref, ref_path=status$path),
        j$key, "Comparing cell types", if (isTRUE(getOption("pencil.jobs.inline", FALSE))) "inline" else "background")
    }, error=function(e) {
      log_call(j,"rejected",conditionMessage(e))
      call_job(NULL)
      call_note(conditionMessage(e))
    })
  })
  observe({
    j <- call_job()
    if (is.null(j) || !identical(j$choice,call_source())) return()
    out <- reg$get(j$key)
    failed <- reg$failure(j$key)
    if (is.null(out) && is.null(failed)) return()
    isolate({
      if (!is.null(out)) {
        out$ref <- j$ref
        log_call(j,"ok",calls=out)
        call_result(out)
      } else {
        log_call(j,"failed",failed$reason)
        call_note(failed$reason)
      }
      call_job(NULL)
      reg$discard(j$key)
    })
  })
  output$rs_calls <- renderUI({
    if (!is.null(call_job())) return(p("Comparing the original and reduced counts in the background…"))
    if (!is.null(call_note())) return(p(class="pl-note",call_note()))
    u <- call_result()
    if (is.null(u)) return(NULL)
    tagList(p(strong(u$changed," changes among ",u$paired," paired calls. "),u$uncertain,
      " more cells have no reliable assignment on one or both sides. Blank entries never count as agreement."),
      p(u$matched," gene symbols matched the reference. ",u$dropped," repeated symbols were dropped, keeping the first ID. ",
        "Only cells present in both analyses enter this test. Select another trial to check whether the same cells change again."))
  })
  output$rs_call_table <- DT::renderDT({
    u <- req(call_result())
    DT::datatable(u$rows, rownames=FALSE, options=list(pageLength=6, scrollX=TRUE))
  })
  annotations <- reactive({
    z <- selected()
    labs <- ctx$labels()
    if (!length(labs)) return(NULL)
    # A held-out file cannot supply these labels. Only previously fitted in-app calls may vote.
    source <- labs[[1L]]
    old <- pl_thin_vote(z$ref$graph, source)
    new <- pl_thin_vote(z$fit$graph, source)
    ids <- intersect(names(old), names(new))
    a <- old[ids]
    b <- new[ids]
    usable <- !is.na(a) & !is.na(b)
    list(name = names(labs)[1L], label_id = pl_hash(source), old = old, new = new, changed = sum(a[usable] != b[usable]),
         compared = sum(usable), unassigned = sum(!usable))
  })
  output$rs_detail <- renderUI({
    votes <- annotations()
    if (is.null(votes)) return(p("No cell type calls available. Run a method in Cell typing to compare neighbor votes."))
    p("Neighbor votes based on ", strong(votes$name), " labels changed for ", votes$changed,
      " of ", votes$compared, " comparable cells. ", votes$unassigned, " ties or incomplete votes. This assigns the most frequent label among neighbors in each graph. The original classifier was not retrained or rerun.")
  })
  output$rs_trace <- renderUI({
    z <- selected()
    id <- req(ctx$barcode())
    neighbors <- function(g) {
      i <- match(id, g$ids)
      if (is.na(i)) return("Not retained")
      paste(g$ids[g$idx[i, ]], collapse = ", ")
    }
    tagList(pl_thin_interpret(z),
      tags$details(tags$summary("Trace the selected Barcode through the two graphs"),
        p("Change Barcode above to inspect another cell without repeating the experiment."),
        p(strong(id), " · original neighbors in order · ", neighbors(z$ref$graph)),
        p(strong(id), " · trial neighbors in order · ", neighbors(z$fit$graph)),
        p("Gene detected before sampling · ", if (id %in% z$ref$graph$ids) id %in% z$positive else "Not retained", ". After sampling · ",
          if (id %in% z$fit$graph$ids) id %in% z$fit$positive else "Not retained", ".")))
  })
  output$rs_cells <- DT::renderDT({
    z <- selected()
    ids <- union(z$ref$graph$ids, z$fit$graph$ids)
    rows <- data.frame(barcode = ids, before = z$ref$partition$membership[ids], after = z$fit$partition$membership[ids],
      kept = z$fit$links$kept[match(ids, z$fit$links$barcode)], marker_before = ids %in% z$positive,
      marker_detected = ids %in% z$fit$positive, empty = ids %in% z$fit$empty,
      row.names = NULL)
    rows$marker_before[!ids %in% z$ref$graph$ids] <- NA
    rows$marker_detected[!ids %in% z$fit$graph$ids] <- NA
    votes <- annotations()
    if (!is.null(votes)) {
      rows$vote_before <- votes$old[ids]
      rows$vote_after <- votes$new[ids]
    }
    DT::datatable(rows, rownames = FALSE, options = list(pageLength = 6, scrollX = TRUE))
  })
  output$rs_groups <- DT::renderDT({
    z <- selected()
    DT::datatable(pl_thin_groups(z$ref, z$fit), rownames = FALSE, options = list(pageLength = 6, scrollX = TRUE))
  })
  output$rs_markers <- DT::renderDT({
    DT::datatable(selected()$fit$markers, rownames = FALSE, options = list(pageLength = 6, scrollX = TRUE))
  })
  output$rs_format <- renderUI({
    if (isTRUE(input$rs_kind %in% c("sorted","protein","hash","genotype","reference")))
      p("Use tab-separated columns capture, barcode and group. For protein, group holds a numeric level. Set capture to ", strong(ctx$run()$settings$capture), ". Keep barcode suffixes.")
    else p("Donor, batch, sample and cell type use the sample sheet. A technical partition of PDC101 is not a second independent donor.")
  })
  evidence <- reactive({
    z <- selected()
    kind <- req(input$rs_kind)
    if (!kind %in% c("sorted","protein","hash","genotype","reference","sample","donor","batch","cell_type"))
      return(list(kind = "none", status = "none", note = "No independent evidence selected. A consistent cluster can still have the wrong biological label."))
    r <- ctx$run()
    fingerprint <- NA_character_
    tryCatch({
      values <- if (kind %in% c("sample","donor","batch","cell_type")) {
        m <- if (is.function(ctx$study_meta)) ctx$study_meta()
        if (length(m[[kind]])) setNames(m[[kind]], m$barcode)
      } else if (!is.null(evidence_file()))
        pl_read_evidence(evidence_file(), r$settings$capture, colnames(r$raw))$groups
      if (is.null(values)) stop("Provide measurements for this capture before interpreting agreement.")
      values[!nzchar(trimws(values))] <- NA_character_
      # A replacement file using the same evidence type must remain distinguishable. Hash
      # the aligned values instead of copying clinical labels, assay values or file paths.
      fingerprint <- pl_hash(r$settings$capture, values[r$candidates])
      stats <- lapply(list(z$ref$graph, z$fit$graph), pl_thin_evidence, labels = values, protein = kind == "protein")
      list(kind = kind, evidence_id=fingerprint, status = if (all(vapply(stats, function(x) x$links > 0, logical(1)))) "ok" else "incomplete",
           stats = stats, measured = sum(!is.na(values[r$candidates])), candidates = length(r$candidates))
    }, error = function(e) list(kind = kind, evidence_id=fingerprint, status = "failed", note = conditionMessage(e)))
  })
  output$rs_evidence <- renderUI({
    ev <- evidence()
    if (length(ev$note)) return(p(ev$note))
    stats <- ev$stats
    protein <- ev$kind == "protein"
    describe <- function(row) if (!row$links) "unavailable" else pl_sig(row$agreement, 4)
    tagList(p(ev$measured, " of ", ev$candidates, " candidates have evidence before QC. ",
      stats[[1]]$known, " retained cells have evidence before sampling and ", stats[[2]]$known, " afterward."),
      p(if (protein) "Mean absolute protein difference between neighbors in assay units" else "Fraction of labeled neighbor links sharing a label",
        " · baseline ", describe(stats[[1]]), " across ", stats[[1]]$links,
        " links · trial ", describe(stats[[2]]), " across ", stats[[2]]$links, " links."),
      if (ev$status == "incomplete") p("A score needs two measured neighbors on a link. Add evidence for more barcodes to check the missing side."),
      p("Changes in coverage can change this score. Only links with two measured endpoints count. Samples and donors describe origin. They cannot confirm cell type. Surface proteins and reference labels are imperfect checks."))
  })
  # Checks remain separate from the fitted results because users can change evidence without fitting again.
  check_row <- reactive({
    z <- selected()
    x <- result()
    ev <- evidence()
    votes <- annotations()
    calls <- call_result()
    tab <- data.frame(attempt = x$attempt, x$summary[z$i, c("trial","method","mode","seed","retention","provisional")],
      measured_before = pl_or(ev$stats[[1]]$known, NA_integer_), measured_after = pl_or(ev$stats[[2]]$known, NA_integer_),
      singler_reference = pl_or(calls$ref, NA_character_), singler_changed = pl_or(calls$changed, NA_integer_),
      singler_paired = pl_or(calls$paired,NA_integer_), singler_uncertain = pl_or(calls$uncertain,NA_integer_),
      vote_changed = pl_or(votes$changed, NA_integer_), vote_compared = pl_or(votes$compared, NA_integer_),
      vote_unassigned = pl_or(votes$unassigned, NA_integer_), evidence = ev$kind, status = ev$status,
      measured = pl_or(ev$measured, NA_integer_), candidates = pl_or(ev$candidates, NA_integer_),
      links_before = pl_or(ev$stats[[1]]$links, NA_integer_), links_after = pl_or(ev$stats[[2]]$links, NA_integer_),
      evidence_before = pl_or(ev$stats[[1]]$agreement, NA_real_),
      evidence_after = pl_or(ev$stats[[2]]$agreement, NA_real_))
    tab
  })
  # Copy only one compact summary for each distinct evidence or vote configuration.
  # Re-rendering the same panel must not add spurious attempts to the sampling history.
  observeEvent(check_row(), {
    row <- check_row()
    row$evidence_id <- pl_or(evidence()$evidence_id,NA_character_)
    row$label_source <- pl_or(annotations()$name,NA_character_)
    row$label_id <- pl_or(annotations()$label_id,NA_character_)
    key <- paste(row$attempt,row$trial,sep="/")
    hash <- pl_hash(row)
    saved <- reviews()
    if (!is.null(saved[[key]][[hash]])) return()
    row$reviewed_utc <- format(Sys.time(),tz="UTC",usetz=TRUE)
    saved[[key]][[hash]] <- row
    reviews(saved)
  })
  output$rs_checks <- downloadHandler("sampling-checks.csv", function(file) {
    tab <- check_row()
    if (isTRUE(ctx$private())) {
      z <- selected()
      x <- result()
      ev <- evidence()
      votes <- annotations()
      calls <- call_result()
      tab$capture <- ctx$run()$settings$capture
      tab$marker <- x$gene
      if (!is.null(calls)) tab$classifier_rows <- as.character(jsonlite::toJSON(calls$rows, na="null"))
      tab$label_source <- pl_or(votes$name, NA_character_)
      tab$markers <- as.character(jsonlite::toJSON(z$fit$markers, na = "null"))
      tab$note <- pl_or(ev$note, "")
    }
    pl_thin_csv(tab,file)
  })
  output$rs_download <- downloadHandler("sampling-attempts.csv", function(file) {
    rows <- req(history())
    fields <- unique(unlist(lapply(rows, names)))
    complete <- lapply(rows, function(row) {
      row[setdiff(fields, names(row))] <- NA
      row
    })
    tab <- do.call(rbind, complete)
    if (!isTRUE(ctx$private())) {
      # Public history is an allowlist. A future private field cannot leak by default.
      public <- c("attempt","trial","mode","method","retention","seed","status","target","feature_rule",
                  "parent_attempt","singler_paired","singler_changed","singler_uncertain","reference_hash",
                  "genes","retained","lost","gained","zeros","links","eligible","ari","marker_kept",
                  "marker_before","markers_before","markers_kept","groups_unassessed","provisional","seconds")
      tab <- tab[intersect(public, names(tab))]
    } else if ("trial" %in% names(tab)) {
      saved <- reviews()
      # Keep one CSV row per attempted draw. Nested review summaries belong to that trial only.
      tab$reviewed_checks <- vapply(paste(tab$attempt,tab$trial,sep="/"),function(key) {
        entries <- saved[[key]]
        if (!length(entries)) return("[]")
        as.character(jsonlite::toJSON(do.call(rbind,unname(entries)),na="null",digits=NA))
      },"",USE.NAMES=FALSE)
    }
    pl_thin_csv(tab,file)
  })
}
