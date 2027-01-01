# EXPLORE tab: open a local 10x MTX folder, run the same QC and normalization
# as the classroom, and trace any plotted point back to its matrix entry.
# Data stay on this computer: uploads go to a temporary folder that is deleted
# when the session closes (p.28 "Local by design").

exploreUI <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "pl-explore", shiny::sidebarLayout(
    shiny::sidebarPanel(width = 3, class = "well",
      shiny::h4("1  Open my data"),
      shiny::p(class="small-muted","Start with the original RNA counts. How cells were called and what each entry measures determine which comparisons are appropriate."),
      shiny::fileInput(ns("files"), "Count matrix (.tsv or .tsv.gz), three 10x files or one 10x ZIP",
                       multiple = TRUE, accept = c(".gz", ".mtx", ".tsv", ".zip", ".txt")),
      shiny::div(class = "pl-example-picker",
        shiny::strong("Or try a built-in example"),
        shiny::actionButton(ns("pbmc"), "Load PBMC example", class = "btn-primary btn-sm btn-block"),
        shiny::p(class = "small-muted", "Human blood cells · 80 cells · 230 genes"),
        shiny::actionButton(ns("pbmc1k"), "Load PBMC 1k (all genes)", class = "btn-primary btn-sm btn-block"),
        shiny::p(class = "small-muted", "10x Genomics · 1,222 called cells · 33,538 genes · for cell typing"),
        shiny::actionButton(ns("demo"), "Load classroom MTX", class = "btn-sm btn-block"),
        shiny::uiOutput(ns("downloaded"))),
      shiny::hr(),
      # Hide source declarations, upstream calls and QC controls while a child uses a fixed cohort.
      shiny::conditionalPanel(sprintf("!output['%s']", ns("child_active")),
      shiny::radioButtons(ns("filtered"), "Is this matrix filtered (cells already called upstream)?",
                          c("Unknown · inspect all provisionally" = "unknown", "Yes, use supplied cells" = "filtered", "No, supply called barcodes" = "raw")),
      shiny::conditionalPanel(sprintf("input['%s'] == 'raw'", ns("filtered")),
        shiny::fileInput(ns("called"), "Upstream called-cell barcodes (one per line, required for raw)", accept = c(".tsv", ".txt", ".gz", ".csv"))),
      shiny::selectInput(ns("units"), "What do the entries measure?",
          c("Not sure" = "unknown", "Raw UMI counts" = "umi", "Raw non-UMI reads" = "reads", "Already normalized or transformed" = "other")),
      shiny::selectInput(ns("correction"), "Prior ambient RNA correction",
          c("Unknown" = "unknown", "No" = "no", "Yes" = "yes")),
      shiny::checkboxInput(ns("raw_ok"), "Use as original UMI counts for this analysis", FALSE),
      shiny::p(class = "small-muted", "Unknown history stays provisional. Check the source records."),
      shiny::hr(),
      shiny::h4("2  Mitochondrial genes"),
      shiny::textInput(ns("mt_prefix"), "Gene name or ID prefix", value = "MT-"),
      shiny::uiOutput(ns("mt_preview")),
      shiny::hr(),
      shiny::tags$details(shiny::tags$summary("3  QC limits"),
      shiny::sliderInput(ns("nm_total"), "MADs for ln(1 + total)", 1, 8, 5, 0.5),
      shiny::sliderInput(ns("nm_genes"), "MADs for ln(1 + genes)", 1, 8, 5, 0.5),
      shiny::sliderInput(ns("nm_topk"), "MADs for top-k share", 1, 8, 5, 0.5),
      shiny::numericInput(ns("top_k"), "k for top-k share (handbook: 20)", 20, min = 1, step = 1),
      shiny::sliderInput(ns("nm_mt"), "MADs for MT log odds (upper)", 1, 8, 3, 0.5),
      # The mitochondrial percentage cutoff is the last control inside the parent-only panel.
      shiny::numericInput(ns("mt_pct"), "MT share cutoff (%)", 8, min = 0, max = 100))),
      # Both runs can change the normalization target and PCA settings independently.
      shiny::hr(), shiny::h4("4  Expression & PCA"),
      shiny::radioButtons(ns("target_rule"), "Log target for baseline and teaching views", c("Fixed" = "fixed", "Median retained total" = "median"),
                          selected = "fixed", inline = TRUE),
      shiny::numericInput(ns("target_fixed"), "Fixed target (Seurat default 10,000)", 10000, min = 1),
      shiny::hr(),
      pl_options_ui(ns),
      shiny::actionButton(ns("lock"), "Lock current run as reference", class = "btn-primary btn-sm"),
      shiny::uiOutput(ns("ref_info"))
    ),
    shiny::mainPanel(width = 9,
      shiny::uiOutput(ns("context")),
      # Put the return button above the tab set so it stays accessible across views.
      shiny::uiOutput(ns("ar_child")),
      shiny::uiOutput(ns("status")),
      shiny::uiOutput(ns("preview")),
      shiny::conditionalPanel(sprintf("output['%s']", ns("loaded")),
        shiny::p(class="pl-run-purpose","Run through PCA turns the retained counts into coordinates. Later steps use these coordinates to find similar cells. You can inspect the counts and compare stencils before running it."),
        pl_run_ui(ns),
        pl_population_ui(ns),
        # Both normalization tabs share one set of method controls after their opening experiments.
        pl_analysis_tabs(ns,
          shiny::tabPanel("Import report", pl_step_motivation(ns, "import"), shiny::uiOutput(ns("import_report"))),
          shiny::tabPanel("Quality control", pl_step_motivation(ns, "qc"),
            shiny::p("Review each capture separately. Flagged barcodes start excluded. You can review each decision below. Inspect the flags before interpreting the retained group."),
            shiny::actionLink(ns("q_open_screen"),"Choose cells by cell type, mitochondrial, ribosomal, hemoglobin, nuclear, stress or cell-cycle RNA"),
            shiny::h4("Library depth and cell quality"),
            shiny::p("Drag a box around unusual cells, such as those with few counts and a high mitochondrial share. You can inspect a single dot with a click. Only retained cells enter the highlight."),
            shiny::radioButtons(ns("q_depth_y"), "Compare depth with",
              c("Mitochondrial share (%)" = "mt_pct", "Detected genes" = "genes"), inline = TRUE),
            shiny::plotOutput(ns("q_depth"), height = 295, click = ns("q_depth_click"),brush=pl_brush(ns,"q_depth","xy")),
            shiny::uiOutput(ns("q_depth_note")),
            shiny::p("Each bar counts candidates in a range of the original measurements. Click a bar or drag across the x-axis. The purple inset counts highlighted cells that passed quality control. The orange bar contains your current barcode."),
            shiny::fluidRow(
              shiny::column(6, pl_population_plot(ns, "q_total", 260)),
              shiny::column(6, pl_population_plot(ns, "q_genes", 260))),
            shiny::fluidRow(
              shiny::column(6, pl_population_plot(ns, "q_topk", 260)),
              shiny::column(6, pl_population_plot(ns, "q_mt", 260))),
            shiny::uiOutput(ns("q_bin")),
            shiny::uiOutput(ns("q_limits")),
            shiny::h4("Every check for the selected barcode"),
            shiny::uiOutput(ns("q_cell")),
            # Keep inspection available in a child while reserving manual QC edits for the parent.
            shiny::conditionalPanel(sprintf("!output['%s']", ns("child_active")), pl_review_ui(ns)),
            shiny::h4("Decisions"),
            shiny::uiOutput(ns("q_summary")),
            DT::DTOutput(ns("q_table"))),
          shiny::tabPanel("Trace a gene", pl_step_motivation(ns, "trace"),
            shiny::uiOutput(ns("gene_counts")),
            shiny::p("These are the same cells on four scales. Click a bar to highlight everyone in it or drag across the x-axis to select an exact range. The purple insets follow those cells across plots. Orange marks the current barcode."),
            shiny::fluidRow(
              shiny::column(6, pl_population_plot(ns, "g_raw", 240)),
              shiny::column(6, pl_population_plot(ns, "g_frac", 240))),
            shiny::fluidRow(
              shiny::column(6, pl_population_plot(ns, "g_scaled", 240)),
              shiny::column(6, pl_population_plot(ns, "g_logged", 240))),
            shiny::uiOutput(ns("g_bin")),
            shiny::h4("Backtrack the selected point"),
            shiny::uiOutput(ns("g_back")),
            shiny::h4("Same value, different observations"),
            shiny::uiOutput(ns("g_ties")),
            shiny::h4("Per-barcode trace"),
            p("Select a row to follow its barcode. The ZIP includes every retained row with aliases by default. Enable real barcodes under Compare & export to copy or save the current page with IDs."),
            DT::DTOutput(ns("g_table"))),
          shiny::tabPanel("Artifacts", pl_step_motivation(ns, "artifacts"), pl_artifacts_ui(ns)),
          shiny::tabPanel("Normalize", pl_step_motivation(ns, "normalize"), pl_advisor_ui(ns),
            shiny::conditionalPanel("input.adv_mode !== 'example'", ns=ns,
              pl_landscape_ui(ns), pl_norm_cells_ui(ns))),
          shiny::tabPanel("Counts & models", pl_step_motivation(ns, "models"), pl_models_ui(ns)),
          shiny::tabPanel("Select features", pl_step_motivation(ns, "features"), pl_screen_ui(ns), pl_features_ui(ns)),
          shiny::tabPanel("Two-gene PCA", pl_step_motivation(ns, "two"), pl_two_ui(ns)),
          shiny::tabPanel("PCA", pl_step_motivation(ns, "pca"), pl_pca_ui(ns)),
          shiny::tabPanel("Neighbors", pl_step_motivation(ns, "neighbors"), pl_neighbors_ui(ns)),
          shiny::tabPanel("UMAP", pl_step_motivation(ns, "umap"), pl_umap_ui(ns)),
          shiny::tabPanel("Integrate batches", pl_step_motivation(ns, "batches"), pl_harmony_ui(ns)),
          shiny::tabPanel("Clusters", pl_step_motivation(ns, "clusters"), pl_clusters_ui(ns)),
          shiny::tabPanel("Cell typing", pl_step_motivation(ns, "typing"), pl_annotate_ui(ns)),
          shiny::tabPanel("Differential expression", pl_step_motivation(ns, "de"), pl_research_de_ui(ns)),
          shiny::tabPanel("Compare & export", pl_step_motivation(ns, "export"),
            pl_study_ui(ns),
            pl_research_sensitivity_ui(ns),
            pl_normalization_evidence_ui(ns),             # Separate the previous normalization from a locked QC reference.
            shiny::uiOutput(ns("cmp")), pl_compare_ui(ns),
            # Releasing identifiers and private notes requires explicit consent for this run.
            shiny::checkboxInput(ns("export_ids"), "Include real barcodes, supplied group and sample names, review notes and a replay recipe when available", FALSE),
            shiny::downloadButton(ns("export"), "Download this run (.zip)"))
        ),
        shiny::conditionalPanel(sprintf("['Neighbors','UMAP','Clusters','Cell typing','Counts & models','Artifacts'].indexOf(input['%s']) < 0", ns("pill")),
          pl_evidence_ui(ns))
      )
    )
  ))
}

# Copy uploaded files to a clean temp folder under their original names.
stage_upload <- function(files) {
  dir <- tempfile("upload_")
  dir.create(dir)
  success <- FALSE
  on.exit(if (!success) unlink(dir, recursive = TRUE))
  finish <- function(folder, tsv = NULL) {
    success <<- TRUE
    list(root = dir, dir = folder, tsv = tsv, label = paste(files$name, collapse = ", "))
  }
  zips <- files$name[grepl("\\.zip$", files$name, ignore.case = TRUE)]
  if (length(zips)) {
    if (nrow(files) != 1L) import_error("zip", "Upload one ZIP by itself.")
    members <- utils::unzip(files$datapath[1], list = TRUE)$Name
    members <- members[!grepl("(^|/)__MACOSX/", members) &
                         grepl("(^|/)(matrix\\.mtx|features\\.tsv|genes\\.tsv|barcodes\\.tsv)(\\.gz)?$", members)]
    if (any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\)", members)))
      import_error("zip", "Unexpected path in the archive.")
    if (!length(members)) import_error("zip", "No 10x files found in this archive.")
    utils::unzip(files$datapath[1], files = members, exdir = dir)
    hit <- list.files(dir, pattern = "^matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
    if (!length(hit)) import_error("zip", "no matrix.mtx(.gz) inside the zip file.", zips[1])
    if (length(hit) > 1L) import_error("zip", "Multiple matrices found. Upload one matrix at a time.")
    return(finish(dirname(hit[1])))
  }
  dest <- file.path(dir, basename(files$name))
  if (!all(file.copy(files$datapath, dest))) import_error("upload", "Could not copy the uploaded files.")
  if (nrow(files) == 1L && grepl("\\.tsv(\\.gz)?$", dest, ignore.case = TRUE) &&
      !grepl("^(barcodes|genes|features)\\.tsv(\\.gz)?$", basename(dest))) return(finish(dir, dest))
  finish(dir)
}

read_called <- function(path, name) {
  con <- if (grepl("\\.gz$", name)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  x <- trimws(readLines(con, warn = FALSE))
  x <- sub(",.*$", "", sub("\t.*$", "", x))
  x[nzchar(x) & x != "barcode"]
}

exploreServer <- function(id, classroom_mex_dir, setup_changed = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    src <- shiny::reactiveVal(NULL)      # list(dir, label)
    err <- shiny::reactiveVal(NULL)
    ref <- shiny::reactiveVal(NULL)
    overrides <- reactiveVal(default_settings()$overrides)
    # Advance this counter for each upload or example, even if it reuses barcode names.
    source_token <- reactiveVal(0L)
    # One reversible branch per source. A branch transition invalidates results,
    # but never changes the source token that owns uploaded files and calls.
    # An active branch holds the saved parent, the child description and its analysis.
    branch <- reactiveVal(NULL)
    # Keep the saved parent here while the browser applies its restored controls.
    returning <- reactiveVal(NULL)
    # Start each session with identifying exports disabled.
    private <- reactiveVal(FALSE)
    # Process explicit checkbox changes before most other observers in this update.
    observeEvent(input$export_ids, private(isTRUE(input$export_ids)), priority = 90)
    # Count transitions between runs that share the same source files.
    epoch <- reactiveVal(0L)
    # Together these numbers distinguish a new analysis from a new upload.
    analysis_token <- reactive(list(source_token(), epoch()))
    # Expose a Boolean for the conditional panels that hide parent editing controls.
    output$child_active <- function(...) !is.null(branch())
    # The browser reads this value even when no visible widget displays it.
    outputOptions(output, "child_active", suspendWhenHidden = FALSE)
    first_barcode <- NULL
    staged <- character(0)
    session$onSessionEnded(function() unlink(staged, recursive = TRUE))

    shiny::observeEvent(input$files, {
      # Discard the previous branch, any pending restore and consent before staging a new upload.
      branch(NULL); returning(NULL); private(FALSE)
      first_barcode <<- NULL
      err(NULL)
      source_token(source_token()+1L)
      overrides(default_settings()$overrides)
      if (!is.null(src())) {
        updateCheckboxInput(session,"raw_ok",value=FALSE)
        updateRadioButtons(session,"filtered",selected="unknown")
        updateSelectInput(session,"units",selected="unknown")
        updateSelectInput(session,"correction",selected="unknown")
      }
      if (identical(src()$dir, classroom_mex_dir) || isTRUE(src()[["pbmc"]]) || isTRUE(src()[["pbmc1k"]])) {
        shiny::updateTextInput(session, "mt_prefix", value = "MT-")
        shiny::updateNumericInput(session, "top_k", value = 20)
        shiny::updateNumericInput(session, "target_fixed", value = 10000)
      }
      src(NULL)
      ref(NULL)
      res <- tryCatch(stage_upload(input$files), error = function(e) { err(conditionMessage(e)); NULL })
      if (!is.null(res)) { staged <<- c(staged, res$root); src(res) }
    })
    # This only discovers verified local examples. The installer alone can contact a publisher.
    output$downloaded <- renderUI({
      if (is.null(setup_changed)) return(NULL)
      setup_changed()
      choices <- pl_demo_choices(pl_setup_root())
      if (!length(choices)) return(p(class = "small-muted", "Add public datasets in Setup."))
      # Refresh the menu after setup without replacing an existing, still-valid choice.
      prior <- isolate(input$demo_id)
      selected <- if (isTRUE(prior %in% choices)) prior else unname(choices[1L])
      tagList(selectInput(ns("demo_id"), "Installed examples", choices = choices, selected = selected),
              conditionalPanel("input.demo_id === 'pdc101_0' || input.demo_id === 'pdc101_1'", ns = ns,
                p(class = "small-muted", "A batch is a group of cells marked together during processing. Both groups come from one donor. Choose one to calculate QC separately. Loading another example replaces this run.")),
              actionButton(ns("demo_load"), "Load selected example", class = "btn-sm btn-block"))
    })
    load_example <- function(pbmc = FALSE, kind = if (pbmc) "pbmc" else "classroom", downloaded = NULL) {
      # A built-in example also replaces the source and starts with private exports disabled.
      branch(NULL); returning(NULL); private(FALSE)
      err(NULL)
      ref(NULL)
      source_token(source_token()+1L)
      overrides(default_settings()$overrides)
      updateCheckboxInput(session,"raw_ok",value=TRUE)
      updateRadioButtons(session,"filtered",selected="filtered")
      updateSelectInput(session,"units",selected="umi")
      if (kind == "pbmc1k" || !is.null(downloaded)) {
        # Cell Ranger 3.0.0 filtered output. Its own empty droplets are bundled for SoupX.
        updateSelectInput(session,"correction",selected=if (is.null(downloaded)) "no" else "unknown")
        updateRadioButtons(session,"target_rule",selected="fixed")
        updateTextInput(session, "mt_prefix", value = "MT-")
        updateNumericInput(session, "top_k", value = 20)
        updateNumericInput(session, "target_fixed", value = 10000)
        # Reset each two-sided QC slider to five unscaled median absolute deviations.
        for (id in c("nm_total","nm_genes","nm_topk")) updateSliderInput(session,id,value=5)
        updateSliderInput(session,"nm_mt",value=3)
        updateNumericInput(session,"mt_pct",value=8)
        updateNumericInput(session,"nfeat",value=2000)
        updateNumericInput(session,"npc",value=30)
        updateCheckboxInput(session,"standard",value=TRUE)
        updateTabsetPanel(session, "pill", selected = "Import report")
        first_barcode <<- NULL
        if (!is.null(downloaded)) {
          # Retain the verified in-memory capture, independent of temporary archive extraction paths.
          src(list(prepared = downloaded, token = source_token(), label = downloaded$label))
          return(invisible())
        }
        dir <- file.path(dirname(dirname(classroom_mex_dir)), "examples", "pbmc1k_v3", "filtered_feature_bc_matrix")
        src(list(dir=dir, pbmc1k=TRUE, token=source_token(),
                 background=file.path(dirname(dir), "background_droplets_1_99"),
                 label="10x Genomics pbmc_1k_v3 filtered_feature_bc_matrix (Cell Ranger 3.0.0)"))
        return(invisible())
      }
      updateSelectInput(session,"correction",selected=if (pbmc) "unknown" else "no")
      updateRadioButtons(session,"target_rule",selected="fixed")
      updateTextInput(session, "mt_prefix", value = if (pbmc) "MT-" else "MT")
      updateNumericInput(session, "top_k", value = if (pbmc) 20 else 5)
      updateNumericInput(session, "target_fixed", value = if (pbmc) 10000 else 60)
      updateTabsetPanel(session, "pill", selected = "Import report")
      first_barcode <<- if (pbmc) "ATGCCAGAACGACT" else NULL
      if (pbmc) {
        for (id in c("nm_total","nm_genes","nm_topk")) updateSliderInput(session,id,value=5)
        updateSliderInput(session,"nm_mt",value=3)
        updateNumericInput(session,"mt_pct",value=8)
        updateNumericInput(session,"nfeat",value=2000)
        updateNumericInput(session,"npc",value=30)
        updateCheckboxInput(session,"standard",value=TRUE)
        path <- file.path(dirname(dirname(classroom_mex_dir)), "examples", "pbmc_small.tsv.gz")
        src(list(dir=dirname(path), tsv=path, pbmc=TRUE, token=source_token(),
                 label="SeuratObject pbmc_small (RNA counts, 230-gene subset)"))
      } else {
        src(list(dir=classroom_mex_dir, token=source_token(), label="classroom MTX example (data/classroom/mex)"))
      }
    }
    observeEvent(input$demo_load, {
      # Read and validate before replacing any active upload or reversible child.
      id <- req(input$demo_id)
      downloaded <- tryCatch(withProgress(message = if (id %in% c("pdc101_0", "pdc101_1")) "Reading one PDC101 batch and checking cell IDs" else "Checking the public archive", value = 0.4,
        pl_demo_data(id, pl_setup_root())), error = function(e) {
          showNotification(conditionMessage(e), type = "error", duration = 10)
          NULL
        })
      if (!is.null(downloaded)) load_example(kind = "public", downloaded = downloaded)
    })
    observeEvent(input$demo, load_example())
    observeEvent(input$pbmc, load_example(TRUE))
    observeEvent(input$pbmc1k, load_example(kind = "pbmc1k"))

    # Read the original capture once per source. Derived counts stay in their branch.
    loaded <- shiny::reactive({
      s <- src(); shiny::req(s)
      if (!is.null(s$prepared)) return(s$prepared)
      tryCatch({
        # Choose the reader from the uploaded format, independently of artifact review.
        if (!is.null(s$tsv)) {
          x <- shiny::withProgress(message = "Reading gene-by-barcode counts", value = 0.35,
                                  read_counts_tsv(s$tsv))
        } else {
          x <- read_counts_mex(s$dir, gene_expression_only = FALSE)
          x$format <- "mex"  # Keep original matrix.mtx row numbers when filtering other feature types.
          keep <- x$features$type == "Gene Expression"
          if (!any(keep)) import_error("features", "No Gene Expression rows found.")
          x$dropped_types <- table(x$features$type[!keep])
          if (!all(keep)) {
            x$counts <- x$counts[keep, , drop = FALSE]
            x$features <- x$features[keep, , drop = FALSE]
          }
        }
        x$label <- s$label
        # For a 10x directory use its files together. A TSV is a single source file.
        paths <- if (is.null(s$tsv)) list.files(s$dir, full.names = TRUE) else s$tsv
        # Skip subdirectories because the checksum function expects individual files.
        paths <- paths[!dir.exists(paths)]
        # Record file checksums for provenance across both parent and child runs.
        x$source_md5 <- unname(tools::md5sum(paths))
        x$demo <- identical(s$dir, classroom_mex_dir)
        x$pbmc <- isTRUE(s[["pbmc"]])
        x$pbmc1k <- isTRUE(s$pbmc1k)
        x$background_dir <- s$background
        x$identity <- pl_identity(x)
        err(NULL)
        x
      }, error = function(e) { err(conditionMessage(e)); NULL })
    })
    ok <- reactive(isTRUE(input$raw_ok) && !isTRUE(input$units %in% c("other","reads")) &&
                     !identical(input$correction,"yes"))
    # Store the parsed calls alongside the file checksum and the owning source number.
    called_current <- reactiveVal(NULL)
    # Capture calls once. A new file in flight must not replace the called
    # cohort underneath an artifact result, even if the barcodes are reused.
    # Read each new call file at upload time while its temporary path is available.
    observeEvent(input$called, {
      # An upload can finish after the browser has hidden the file control.
      if (!is.null(branch()) || !is.null(returning())) {
        # Explain why the original called-cell cohort remains active.
        showNotification("Return to the parent before replacing the called list.", type = "warning")
        # Exit before an out-of-date upload can replace the saved IDs.
        return()
      }
      # Read the file metadata for this event only.
      f <- input$called
      # Associate the file checksum with the current matrix and the IDs read below.
      called_current(tryCatch(list(token = source_token(), md5 = unname(tools::md5sum(f$datapath)),
        # Parse barcodes using the original file name to identify compressed uploads.
        ids = read_called(f$datapath, f$name)), error = function(e) {
          # Expose parsing errors and clear the unusable call list.
          err(conditionMessage(e)); NULL
        }))
    })
    # Only a matrix declared raw requires an upstream cell list.
    calls_ok <- reactive(!identical(input$filtered,"raw") ||
      # Require calls recorded for this upload, even when barcode strings happen to match.
                         identical(called_current()$token,source_token()))
    output$loaded <- function(...) !is.null(src()) && !is.null(loaded()) && ok() && calls_ok() && !is.null(tryCatch(labels(),error=function(e) NULL))
    shiny::outputOptions(output, "loaded", suspendWhenHidden = FALSE)

    mt_ids <- shiny::reactive({
      x <- loaded(); shiny::req(x)
      p <- input$mt_prefix
      if (!length(p) || !nzchar(p)) return(NULL)
      f <- x$features
      f$feature_id[startsWith(toupper(f$name), toupper(p)) | startsWith(toupper(f$feature_id), toupper(p))]
    })
    output$mt_preview <- shiny::renderUI({
      x <- loaded(); if (is.null(x)) return(NULL)
      ids <- mt_ids()
      if (!length(ids)) return(shiny::p(class = "small-muted", "No gene names match. MT metrics will be shown as unavailable, never as 0%."))
      nm <- x$features$name[match(ids, x$features$feature_id)]
      shiny::p(class = "small-muted", sprintf("%d genes match: %s%s. Check the species: human uses 'MT-', mouse 'mt-'.",
                                              length(ids), paste(utils::head(nm, 13), collapse = ", "), if (length(ids) > 13) ", ..." else ""))
    })

    labels <- shiny::reactive({
      x <- loaded(); shiny::req(x)
      if (input$filtered == "raw") {
        # Wait until a matching call list is available before assigning candidate cells.
        shiny::req(calls_ok())
        tryCatch({
          # Use the captured IDs so every later calculation refers to the same file contents.
          called <- called_current()$ids
          if (!length(called)) import_error("called barcodes", "No barcodes found.")
          if (anyDuplicated(called)) import_error("called barcodes", "The called list has duplicate IDs.")
          result <- called_labels(x$barcodes, called)
          err(NULL)
          result
        }, error = function(e) { err(conditionMessage(e)); shiny::req(FALSE) })
      } else {
        err(NULL)
        blank_labels(x$barcodes)
      }
    })

    data <- shiny::reactive({
      x <- loaded(); shiny::req(x)
      x$features$is_mt <- if (length(mt_ids())) x$features$feature_id %in% mt_ids() else NA
      x$labels <- labels()
      x
    })
    # Bridge both browser echoes only on explicit adoption or return.
    pending_rule <- reactiveVal(NULL)
    pending_fixed <- reactiveVal(NULL)
    set_rule <- function(rule, fixed) {
      pending_rule(if (!identical(input$target_rule, rule)) rule else NULL)
      pending_fixed(if (!isTRUE(input$target_fixed == fixed)) fixed else NULL)
      updateRadioButtons(session, "target_rule", selected = rule)
      if (!is.null(pending_fixed())) updateNumericInput(session, "target_fixed", value = fixed)
    }
    observeEvent(input$target_rule, pending_rule(NULL), priority = 95, ignoreInit = TRUE)
    observeEvent(input$target_fixed, pending_fixed(NULL), priority = 95, ignoreInit = TRUE)
    observeEvent(source_token(), { pending_rule(NULL); pending_fixed(NULL) }, priority = 95, ignoreInit = TRUE)
    settings <- shiny::reactive({
      req(ok(), calls_ok())
      validate(need(is.finite(input$top_k) && input$top_k >= 1 && input$top_k == floor(input$top_k), "Choose a whole number of top genes."),
               need(is.finite(input$mt_pct) && input$mt_pct>=0 && input$mt_pct<=100,"Enter an MT cutoff between 0 and 100%."),
               need(is.finite(input$target_fixed) && input$target_fixed >= 1,"Choose a positive fixed target."))
      list(units=pl_or(input$units,"unknown"), correction=pl_or(input$correction,"unknown"),
           capture=loaded()$identity$capture, overrides=overrides(), source_md5 = loaded()$source_md5, mt_prefix = input$mt_prefix, input_mode = input$filtered,
           # Include the corresponding checksum in raw-mode settings and hence the run identity.
           called_md5 = if (input$filtered == "raw") called_current()$md5 else NA_character_,
           top_k = max(1, floor(input$top_k), na.rm = TRUE),
           nmads = c(total = input$nm_total, genes = input$nm_genes, topk = input$nm_topk, mt = input$nm_mt),
           mt_pct_min = if (is.na(input$mt_pct)) 8 else input$mt_pct,
           target_rule = pl_or(pending_rule(), input$target_rule), target_fixed = pl_or(pending_fixed(), max(input$target_fixed, 1e-9, na.rm = TRUE)))
    })
    # Target-only edits reuse the identical QC reference and membership.
    qc_config <- reactiveVal(NULL)
    observe({
      new <- tryCatch(settings(),error=function(e) NULL)
      new$target_fixed <- new$target_rule <- NULL
      qc_config(new)
    }, priority=50)
    qc_base <- reactive({
      s <- req(qc_config())
      d <- data()
      withProgress(message="Checking candidate barcodes",value=0.5,run_pipeline(d,s))
    })
    run <- reactive({
      # During Shiny's client round-trip never combine parent data with child controls.
      # Serve the saved run unchanged until the browser confirms the complete parent state.
      if (!is.null(returning())) return(returning()$run)
      # Read validated controls once the transition has finished.
      s <- settings()
      # Use ordinary QC for the parent and the validated retained matrix for the child.
      r <- if (is.null(branch())) qc_base() else branch()$run
      # Stop if the selected run belongs to a different capture.
      req(identical(r$settings$capture,s$capture))
      # The normalization rule can change without repeating the cell selection.
      r$settings$target_rule <- s$target_rule
      # Carry the fixed target into the settings used to identify this run.
      r$settings$target_fixed <- s$target_fixed
      # A median target depends on the active cells and their current column totals.
      r$target <- scale_target(r$branch,s$target_rule,s$target_fixed)
      # Recalculate the run identifier so downstream results track the revised choices.
      r$id <- run_hash(r$settings)
      r
    })
    
    output$status <- shiny::renderUI({
      # Reading an invalid matrix can set err(). Finish that read before subscribing to the message.
      source <- src()                                     # A staging error may leave no matrix to parse.
      capture <- if (!is.null(source)) loaded()           # Read the cached result once for this status update.
      e <- err()                                          # Display the new error without invalidating this render.
      if (!is.null(e)) return(lesson_box("The files could not be imported", caution = TRUE, shiny::p(e),
        shiny::p("Fix the field named in brackets and upload again. Nothing was changed on disk.")))
      if (is.null(source)) return(lesson_box("Open my data",
        shiny::p("Start with one capture. Choose a TSV or TSV.gz with genes down rows and barcodes across columns, or load the PBMC or classroom example."),
        shiny::p("Choose the three files from a 10x Cell Ranger output folder (", shiny::code("filtered_feature_bc_matrix/"),
                 "): matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz. You can also upload the folder as one .zip."),
        shiny::p("Files are read locally and deleted when you close the app. No data leave this computer."),
        shiny::p("New to this? Start with the Learn tab: it explains every number below using a tiny classroom.")))
      if (is.null(capture)) return(NULL)
      if (isTRUE(input$units %in% c("other","reads")) || identical(input$correction,"yes"))
        return(lesson_box("Inspection only",p("These tools need the original UMI counts. Use a compatible source to fit a model."),caution=TRUE))
      if (!ok()) return(lesson_box("One more step", p(
        "Inspect the file below. If you have reason to treat it as original counts, select ‘Use as original UMI counts’. Whole numbers alone cannot establish this.")))
      if (!calls_ok()) return(lesson_box("Called cells needed", caution = TRUE, shiny::p(
        "Choose the matching called list again for each new upload. Droplets are shown below.")))
      if (any(!is.finite(c(input$top_k,input$target_fixed,input$mt_pct))) || !isTRUE(input$target_fixed>=1 && input$top_k>=1 && floor(input$top_k)==input$top_k && input$mt_pct>=0 && input$mt_pct<=100))
        return(lesson_box("Check settings",p("Use a whole, positive k, a fixed target of at least 1 and an MT cutoff from 0 to 100%."),caution=TRUE))
      NULL
    })

    output$context <- shiny::renderUI({
      x <- loaded(); if (is.null(x)) return(NULL)
      r <- tryCatch(run(), error = function(e) NULL)
      shiny::div(class = "context-bar",
        shiny::div(class = "crumb", if (x$demo) "CLASSROOM MTX" else if (x$pbmc) "PBMC EXAMPLE" else if (x$pbmc1k) "PBMC 1K EXAMPLE" else if (identical(x$format, "pdc101")) paste("PDC101 batch", x$batch) else x$identity$capture, shiny::span("/"), if (is.null(input$bc)) "-" else input$bc, shiny::span("/"),
                   if (!is.null(input$gene) && nzchar(input$gene)) gene_label(x, input$gene) else "-"),
        shiny::div(class = "runinfo", if (is.null(r)) sprintf("%s genes x %s barcodes", fmt(nrow(x$counts)), fmt(ncol(x$counts)))
                   else sprintf("%s retained of %s | scale to %s | %s", fmt(length(r$retained)), fmt(length(r$candidates)), fmt(r$target), r$id)))
    })
    gene_label <- function(x, id) { n <- x$features$name[match(id, x$features$feature_id)]; if (identical(n, id)) id else sprintf("%s (%s)", n, id) }

    output$import_report <- shiny::renderUI({
      x <- loaded(); shiny::req(x)
      m <- x$counts
      tot <- Matrix::colSums(m)
      dupn <- sum(duplicated(x$features$name))
      shiny::tagList(
        shiny::h3("What the files establish"),
        if (identical(x$format, "pdc101")) pl_pdc_context(x, run()),
        pl_import_cards(x,tot),
        tags$details(class="pl-math",tags$summary("All source columns and their depths"),
          p("One row per source barcode before any filtering. Running totals follow the original column order even when the display is sorted. Select a candidate to follow it."),
          DT::DTOutput(ns("import_rows"))),
        shiny::tags$ul(
          shiny::tags$li(sprintf("Source: %s.", x$label)),
          shiny::tags$li(if (identical(x$format, "baron")) "Checked the original pancreatic library, gene fields, cell IDs and whole counts. No author labels entered the fit."
            else if (identical(x$format, "pdc101")) "Checked the source TSV, versioned gene IDs, batch suffixes and original column positions."
            else if (identical(x$format, "tsv")) "TSV checks passed for row widths, unique genes and barcodes, and finite non-negative whole counts." else "10x checks passed for dimensions, coordinates, IDs and non-negative whole counts."),
          if (length(x$dropped_types)) shiny::tags$li(sprintf("Set aside non-RNA rows before computing totals: %s.",
                                                              paste(sprintf("%s %s", x$dropped_types, names(x$dropped_types)), collapse = ", "))),
          if (dupn) shiny::tags$li(sprintf("%d gene names repeat; stable IDs are used as keys and names kept as display labels.", dupn)),
          if (any(tot == 0)) shiny::tags$li(sprintf("%s barcodes have no RNA counts: labeled unscorable and set aside before ratios.", fmt(sum(tot == 0)))),
          shiny::tags$li(sprintf("Candidates: %s.", if (input$filtered == "raw") "upstream called barcodes" else if (input$filtered=="unknown") "all columns provisionally, including any empty droplets" else "all supplied cells"))),
        if (x$pbmc) lesson_box("Explore human blood cells",
          p("This example contains 80 peripheral blood mononuclear cells (PBMCs). Each total includes only the 230 genes in this subset. A low total here does not establish that a droplet was empty."),
          p("There are no MT- genes in this subset, so mitochondrial QC is unavailable. Prior ambient RNA correction is unknown."),
          p("Select ", strong("Run through PCA"), " above. Open Normalize to follow IL7R from its count, then open PCA to see where the same cell lands."))
        else if (x$pbmc1k) lesson_box("Explore 1,222 human blood cells",
          p("Public 10x Genomics data: one healthy donor, Chromium v3, Cell Ranger 3.0.0 called cells. All 33,538 genes are present, including 13 MT- genes, so mitochondrial QC and reference annotation have the genes they need."),
          p("The raw droplets with 1 to 99 RNA counts from the same capture are bundled for the ambient RNA tools. No prior ambient correction was applied."),
          p("Select ", strong("Run through PCA"), ", then Neighbors → Build graph, maps and clusters, then Cell typing."))
        else if (!identical(x$format, "pdc101")) lesson_box("Low-count droplets",
          shiny::p(sprintf("%s of %s barcodes have 1–99 UMIs, the default range SoupX uses to estimate the background profile.", fmt(sum(tot > 0 & tot < 100)), fmt(length(tot)))),
          # A low-count barcode alone cannot establish that a matched ambient sample is available.
          shiny::p("Prior filtering and corrections cannot be recovered from counts alone. Artifact review is optional. SoupX requires matched background droplets, currently bundled only with PBMC 1k.")))
    })

    # ---- QC ----
    # Refresh choices only when MT availability changes. Review edits preserve the chosen axis.
    depth_mt <- shiny::reactiveVal(NULL)
    shiny::observe(depth_mt(any(!is.na(run()$metrics$mt_pct))))
    shiny::observeEvent(depth_mt(), {
      choices <- c(if (depth_mt()) c("Mitochondrial share (%)" = "mt_pct"), "Detected genes" = "genes")
      shiny::updateRadioButtons(session, "q_depth_y", choices = choices, selected = unname(choices[1]))
    })
    # Use one set of points for the image, its status and click matching.
    depth <- shiny::reactive(qc_depth_data(run(), input$q_depth_y))
    output$q_depth <- pl_region_output(input,"q_depth",ctx,
      shiny::renderPlot(qc_depth_plot(depth(), input$bc, run()$settings$mt_pct_min)),function() {
        d <- depth()$points
        pl_region_points(d$barcode,d$total,d$y,paste("QC by RNA total and",if (input$q_depth_y=="genes") "detected genes" else "mitochondrial share"))
      })
    output$q_depth_note <- shiny::renderUI(qc_depth_note(run(), depth()))
    shiny::observeEvent(input$q_depth_click, {
      # nearPoints measures screen distance on the transformed x axis. An empty click changes nothing.
      hit <- shiny::nearPoints(depth()$points, input$q_depth_click, xvar = "total", yvar = "y",
                               threshold = 8, maxpoints = 1)
      if (nrow(hit)) pl_select(session, "bc", run()$candidates, hit$barcode)
    })
    qc_plot <- function(metric, xlab, fill) {
      r <- run(); m <- r$metrics; q <- QC_METRICS[QC_METRICS$metric == metric, ]
      lim <- r$limits[r$limits$metric == metric, ]
      v <- stats::setNames(m[[q$column]], m$barcode); v <- v[!is.na(v)]
      if (!length(v)) return(list(bins = NULL, plot = ggplot2::ggplot() + ggplot2::labs(title = paste(q$label, "unavailable")) + ggplot2::theme_void()))
      bins <- pl_cell_bins(v, auto_breaks(v, 40, c(lim$lower, lim$upper)))
      vl <- limit_lines(lim)
      list(bins = bins, plot = plot_bins(bins, q$label, xlab, highlight = input$bc, vlines = vl, fill = fill,
                                         ylab = "Number of barcodes") +
             ggplot2::labs(subtitle = sprintf("n = %s candidates; dashed = %s-MAD limits", fmt(sum(bins$count)), fmt(lim$nmads))))
    }
    qplots <- list(q_total = c("total", "ln(1 + total counts)", "#2f6f9f"), q_genes = c("genes", "ln(1 + detected genes)", "#2f6f9f"),
                   q_topk = c("topk", "share of counts in top k genes (%)", "#0f6e64"), q_mt = c("mt", "ln[(M + 1) / (N + 1)]", "#0f6e64"))
    qclick <- shiny::reactiveVal(NULL)
    qres <- list()
    for (nm in names(qplots)) local({
      key <- nm; a <- qplots[[nm]]
      qres[[key]] <<- shiny::reactive(qc_plot(a[1], a[2], a[3]))
      output[[key]] <- shiny::renderPlot({
        plot <- qres[[key]]()
        pl_hist_highlight(plot$plot,plot$bins,focus()$ids)
      })
      pl_hist_events(input,key,function() qres[[key]]()$bins,qclick,ctx,function() a[2])
    })
    output$q_bin <- shiny::renderUI({
      c0 <- qclick(); if (is.null(c0)) return(NULL)
      bins <- qres[[c0$key]]()$bins; b <- bin_at(bins, c0$x); if (is.null(b)) return(NULL)
      ids <- pl_bin_ids(bins,c0$x)
      lesson_box(sprintf("Bar [%s, %s%s: %s barcodes%s", fmt(b$lower), fmt(b$upper), if (b$upper == max(bins$upper)) "]" else ")", fmt(b$count),
                         if (length(ids) > 50) " (first 50 shown)" else ""),
                 shiny::p(member_links(ns("pick_bc"), utils::head(ids, 50))))
    })
    shiny::observeEvent(input$pick_bc, pl_select(session, "bc", run()$candidates, input$pick_bc))
    output$q_limits <- shiny::renderUI({
      l <- run()$limits
      calc_table(data.frame(Metric = QC_METRICS$label[match(l$metric, QC_METRICS$metric)], Median = fmt(l$median), `MAD (unscaled)` = fmt(l$mad),
                            MADs = fmt(l$nmads), Lower = ifelse(is.na(l$lower), "unused", fmt(l$lower)), Upper = fmt(l$upper),
                            `Reference n` = fmt(l$n_ref), check.names = FALSE))
    })
    output$q_cell <- shiny::renderUI({ shiny::req(input$bc); qc_explain(run(), input$bc) })
    output$q_summary <- shiny::renderUI({
      r <- run(); f <- r$flags
      n <- function(x) fmt(sum(x))
      calc_table(data.frame(Reason = c("ln(1 + total) outside limits", "ln(1 + genes) outside limits", "top-k share outside limits",
                                       "MT: above relative limit AND above cutoff", "MT: one condition only (not flagged)", if (all(f$flagged == !r$review$keep)) "Any flag (removed)" else "Any QC flag",
                                       "Excluded after review", "Retained"),
                            Barcodes = c(n(f$flag_total), n(f$flag_genes), n(f$flag_topk), n(f$flag_mt),
                                         n(xor(f$flag_mt_relative, f$flag_mt_pct)), n(f$flagged), n(!r$review$keep), fmt(length(r$retained))), check.names = FALSE))
    })
    output$q_table <- DT::renderDT({
      r <- run()
      stopifnot(identical(r$metrics$barcode,r$flags$barcode),identical(r$metrics$barcode,r$review$barcode))
      df <- cbind(r$metrics[, c("barcode", "total", "genes", "mt_pct", "topk_pct")],
                  r$flags[, c("flag_total", "flag_genes", "flag_topk", "flag_mt")], keep = r$review$keep, reasons = r$review$reasons)
      DT::formatRound(DT::datatable(df, rownames = FALSE, selection = "none", callback=pl_table_pick(ns,r), filter = "top",
                                    options = list(pageLength = 10, scrollX = TRUE)), c("mt_pct", "topk_pct"), 2)
    })
    # ---- Trace ----
    shiny::observeEvent(loaded(), {
      x <- loaded(); shiny::req(x)
      tot <- Matrix::rowSums(x$counts)
      ord <- order(-tot)
      ch <- stats::setNames(x$features$feature_id[ord], ifelse(x$features$name[ord] == x$features$feature_id[ord], x$features$feature_id[ord],
                                                               sprintf("%s (%s)", x$features$name[ord], x$features$feature_id[ord])))
      start <- if (x$pbmc) "IL7R" else if (x$pbmc1k) x$features$feature_id[match("CD3E", x$features$name)] else unname(ch[1])
      pl_select(session, "gene", ch, start)
      # A newly loaded matrix must never inherit a marker request from another capture.
      pl_select(session, "include_genes", ch, character())
    })
    # When the run changes, refresh the barcode selector using this run's candidates.
    shiny::observeEvent(run(), {
      r <- run()
      sel <- if (!is.null(input$bc) && input$bc %in% r$candidates) input$bc else c(r$retained, r$candidates)[1]
      # A restored selection takes priority over a child value still present in the browser.
      if (length(first_barcode) && first_barcode %in% r$candidates) sel <- first_barcode
      # Consume that preference once so future user selections can take effect.
      first_barcode <<- NULL
      pl_select(session, "bc", r$candidates, sel)
    }, ignoreNULL = TRUE)

    gtrace <- shiny::reactive({
      r <- run(); shiny::req(input$gene, input$gene %in% rownames(r$branch))
      shiny::validate(shiny::need(length(r$retained) > 0, "No barcodes were retained. Review the QC thresholds."))
      t <- trace_gene(r$branch, input$gene, r$target)
      t$frac <- t$input / t$total
      t
    })
    output$gene_counts <- shiny::renderUI({
      r <- run()
      gene <- input$gene
      shiny::req(gene, gene %in% rownames(r$raw))
      # Count observed molecules for this gene across every candidate cell.
      original <- sum(r$raw[gene, r$candidates, drop = FALSE])
      # Use the same observed layer for retained cells to isolate the effect of exclusion.
      kept <- sum(r$raw[gene, r$retained, drop = FALSE])
      lesson_box("How QC changed the counts",
        shiny::p(sprintf("%s had %s UMIs in candidate barcodes. The retained barcodes contain %s. Excluded barcodes account for %s%s.",
          # Subtract retained observations from all candidate observations to quantify QC loss.
          gene, fmt(original), fmt(kept), fmt(original - kept),
          # Report a percentage only when the gene had a positive candidate total.
          if (original > 0) sprintf(" (%.2f%%)", 100 * (original - kept) / original) else "")),
        # A correction changes the expression estimates after the QC selection.
        if (identical(r$settings$artifact$layer, "corrected"))
          # Identify the method so readers can distinguish an estimate from an observation.
          p("After QC, ", r$settings$artifact$method, " estimates ",
            # Sum corrected inputs over the same retained cells for a separate comparison.
            fmt(sum(r$branch[gene, , drop = FALSE])), " counts for the same retained cells.")
        # With exclusion alone, each retained cell keeps its original counts.
        else p("QC changes which barcodes enter the plots. Individual counts stay unchanged."))
    })
    gplots <- shiny::reactive({
      t <- gtrace(); r <- run(); g <- gene_label(loaded(), input$gene)
      # Name each plotted value by barcode to preserve the path back to its input.
      v <- function(col) stats::setNames(t[[col]], t$barcode)
      # Use a common binning helper for counts, fractions, scaled values and logarithms.
      mk <- function(col, int = FALSE) {
        # Retrieve one named vector for the chosen transformation.
        x <- v(col)
        # Give small integer counts their own bins and use adaptive breaks for wider ranges.
        br <- if (int && max(x) <= 40) seq(0, max(1, ceiling(max(x)) + 1), by = 1) else auto_breaks(x, 30, 0)
        # Store both the number of cells and the barcodes that contributed to each bin.
        pl_cell_bins(x, br)
      }
      # Label the active input as observed or estimated according to its source layer.
      list(g_raw = list(bins = mk("input", TRUE), t = if (identical(r$settings$artifact$layer, "corrected")) "A  Corrected estimates" else "A  Observed counts", x = sprintf("%s UMI counts per barcode", g), f = "#2f6f9f"),
           g_frac = list(bins = mk("frac"), t = "B  Share of the barcode's counts", x = sprintf("%s count / barcode total", g), f = "#2f6f9f"),
           g_scaled = list(bins = mk("scaled"), t = sprintf("C  Scaled to %s", fmt(r$target)), x = sprintf("%s per %s counts", g, fmt(r$target)), f = "#0f6e64"),
           g_logged = list(bins = mk("logged"), t = "D  Log transformed", x = sprintf("ln(1 + scaled %s)", g), f = "#0f6e64"))
    })
    gclick <- shiny::reactiveVal(NULL)
    # Give each histogram its own plot and click handlers with a separate local key.
    for (nm in c("g_raw", "g_frac", "g_scaled", "g_logged")) local({
      key <- nm
      output[[key]] <- shiny::renderPlot({
        p <- gplots()[[key]]
        zeros <- sum(gtrace()$input == 0)
        chart <- plot_bins(p$bins, p$t, p$x, highlight = input$bc, fill = p$f,
                  ylab = "Number of barcodes") +
          ggplot2::labs(subtitle = sprintf("n = %s retained barcodes, %s with zero (included)", fmt(sum(p$bins$count)), fmt(zeros)))
        pl_hist_highlight(chart,p$bins,focus()$ids)
      })
      pl_hist_events(input,key,function() gplots()[[key]]$bins,gclick,ctx,
                     function() gplots()[[key]]$x,trace=TRUE)
    })
    # Do not let a previous bar lookup acquire the label of a new gene or measurement.
    observeEvent(run()$id,{ qclick(NULL); gclick(NULL) },priority=45)
    observeEvent(input$gene,gclick(NULL),priority=45)
    output$g_bin <- shiny::renderUI({
      c0 <- gclick(); if (is.null(c0)) return(NULL)
      bins <- gplots()[[c0$key]]$bins; b <- bin_at(bins, c0$x); if (is.null(b)) return(NULL)
      ids <- pl_bin_ids(bins,c0$x)
      t <- gtrace(); tt <- t[t$barcode %in% utils::head(ids, 12), ]
      lesson_box(sprintf("Bar [%s, %s%s: %s barcodes", fmt(b$lower), fmt(b$upper), if (b$upper == max(bins$upper)) "]" else ")", fmt(b$count)),
        shiny::p(member_links(ns("pick_bc"), utils::head(ids, 50)), if (length(ids) > 50) "..." else ""),
        # Show the gene input and matching cell total used in the selected bin.
        if (nrow(tt)) calc_table(data.frame(Barcode = tt$barcode, Input = sprintf("%s of %s", fmt(tt$input), fmt(tt$total)),
                                            Scaled = fmt(tt$scaled), Logged = fmt(tt$logged), check.names = FALSE)),
        shiny::p(class = "small-muted", "Barcodes in one bar can come from very different observations: a count and a total together decide the position."))
    })
    output$g_back <- shiny::renderUI({
      r <- run(); shiny::req(input$gene, input$bc)
      shiny::validate(shiny::need(input$bc %in% colnames(r$raw), "Pick a barcode."),
                      shiny::need(input$gene %in% rownames(r$raw), "Pick a gene."))
      backtrace_html(r, input$gene, input$bc, gene_label(loaded(), input$gene), unit = "barcode")
    })
    output$g_ties <- shiny::renderUI({
      t <- gtrace()
      if (!isTRUE(input$bc %in% t$barcode)) return(shiny::p(class = "small-muted", "The selected barcode was removed, so it has no scaled value to compare."))
      me <- t[t$barcode == input$bc, ]
      if (me$input == 0) return(shiny::p(class = "small-muted", sprintf("%s has zero counts of this gene; zero stays zero after scaling and log1p, whatever the total.", input$bc)))
      near <- t[abs(t$scaled - me$scaled) <= 0.01 * me$scaled & t$barcode != input$bc, ]
      near <- near[order(abs(near$scaled - me$scaled)), ]
      if (!nrow(near)) return(shiny::p(class = "small-muted", "No other retained barcode lands within 1% of this scaled value."))
      near <- utils::head(near[near$input != me$input | near$total != me$total, , drop = FALSE], 8)
      if (!nrow(near)) return(shiny::p(class = "small-muted", "Nearby barcodes have identical counts and totals."))
      shiny::tagList(
        shiny::p(sprintf("These barcodes have different counts but fall within 1%% of the scaled value for %s (%s).", input$bc, fmt(me$scaled, 3))),
        # Compare each active numerator and total even when two scaled values are nearly equal.
        calc_table(data.frame(Barcode = c(input$bc, near$barcode), Input = sprintf("%s of %s", fmt(c(me$input, near$input)), fmt(c(me$total, near$total))),
                              Scaled = fmt(c(me$scaled, near$scaled), 3), check.names = FALSE), highlight = 1))
    })
    output$g_table <- DT::renderDT({
      t <- gtrace()
      # Enable copy and CSV controls only with current permission to release barcodes.
      allow <- private()
      DT::formatRound(DT::datatable(t[, c("barcode", "input", "total", "multiplier", "scaled", "logged")], rownames = FALSE,
          selection="none",callback=pl_table_pick(ns,run()),extensions=if(allow)"Buttons" else character(),
          options=list(pageLength=10,scrollX=TRUE,dom=if(allow)"Bfrtip" else "frtip",buttons=if(allow)c("copy","csv") else character())),
          c("multiplier","scaled","logged"),6)
    })

    # ---- Compare & export ----
    # Pass the source identity and QC state to the controller that manages PCA and references.
    phase <- pl_controller(input,output,session,loaded,run,ref,overrides,source_token,ok,calls_ok,
      # Provide the analysis identity, captured calls and restoration state for consistency checks.
                           analysis_token,called_current,returning,
      # Resolve the shared selection only when a live plot needs it.
      selections=list(run=run,focus=function() focus(),set_focus=function(...) ctx$set_focus(...)))

    # ---- Tabs after PCA share one context. A new source clears every result. ----
    registry <- pl_job_registry(session)
    focus <- reactiveVal(list(ids = NULL, label = NULL, from = NULL))
    slots <- reactiveVal(list())
    observeEvent(source_token(), { registry$forget(); slots(list()); focus(list(ids = NULL, label = NULL, from = NULL)) },
                 ignoreInit = TRUE, priority = 70)
    # Share the current export permission with downstream tables and their download handlers.
    ctx <- list(private = private, registry = registry, active = phase$active, source_token = source_token, run = run, loaded = loaded,
      gene = reactive(input$gene), barcode = reactive(input$bc), pick = phase$pick, focus = focus,
      groups = slots,
      set_focus = function(ids, label = NULL, from = NULL, genes = character()) {
        # Treat an invalidated group as empty. Never widen it to the whole capture.
        if (!length(ids) || anyNA(ids) || anyDuplicated(ids) || !all(ids %in% run()$retained))
          focus(list(ids = NULL, label = NULL, from = NULL))
        else focus(pl_cell_group(run(),as.character(ids),label,from,genes))
      })
    ctx$labels <- reactive(NULL)
    # Copy the module context so the graph can use a more specific reset trigger.
    graph_ctx <- ctx
    # Invalidate graph state on adoption and return, even when the same files remain loaded.
    graph_ctx$source_token <- analysis_token
    # These read-only annotations follow the selected cells by barcode, even after subsetting.
    graph_ctx$labels <- function() ctx$labels()
    graph_ctx$extra_colours <- reactive({
      fields <- intersect(c("batch","donor","sample","condition","cell_type"),names(ctx$study_meta()))
      ch <- setNames(paste0("extra:",fields,recycle0=TRUE),paste("Study ·",fields,recycle0=TRUE))
      if (!is.null(ctx$harmony())) ch <- c(ch,"Groups after Harmony"="extra:harmony")
      ch
    })
    graph_ctx$extra_value <- function(choice,ids) {
      field <- sub("^extra:","",choice)
      if (field=="harmony") return(list(type="category",values=req(ctx$harmony())$part$membership[ids],label="Harmony group"))
      m <- ctx$study_meta()
      validate(need(field %in% c("batch","donor","sample","condition","cell_type") && field %in% names(m),
                    "This label is no longer available. Choose a different colour."))
      list(type="category",values=setNames(m[[field]][match(ids,m$barcode)],ids),label=field)
    }
    # Install the graph observers with this analysis-specific trigger.
    graph <- pl_graph_server(input, output, session, graph_ctx)
    ctx$graph <- graph
    annot <- pl_annotate_server(input, output, session, ctx)
    ctx$labels <- annot$map_labels
    # Comparisons and artifacts must distinguish successive visits to the same count layer.
    ctx$analysis_token <- analysis_token
    revoke <- function() {
      private(FALSE)                                     # Run names or edited labels must never opt a new fit into private export.
      updateCheckboxInput(session, "export_ids", value = FALSE)
    }
    ctx$normalization <- pl_normalization_session(input, session, ctx, phase, annot, set_rule, revoke)
    pl_norm_cells_server(input, output, session, ctx, gene_label)
    # Only a user-supplied, ID-checked sheet can provide new metadata for a capture.
    ctx$study_input <- data
    ctx$study_meta <- pl_research_de_server(input, output, session, ctx)
    ctx$harmony <- pl_harmony_server(input,output,session,ctx)
    pl_research_guide_server(input, output, session, ctx)
    studies <- pl_study_server(input, output, session, ctx)
    pl_research_sensitivity_server(input, output, session, ctx)
    models <- pl_models_server(input, output, session, ctx)
    landscape <- pl_landscape_server(input, output, session, ctx, models)
    advisor <- pl_advisor_server(input,output,session,ctx,studies,models,phase,landscape)
    # Use the same cleanup when leaving either the parent or its child.
    leave_run <- function() {
      # Request cancellation and discard pending handles, cached results and failures.
      registry$forget()
      revoke()                                           # Revoke consent before the browser redraws.
      ctx$normalization$clear()                         # A child cannot pop its parent's normalization stack.
      # Invalidate analysis-dependent results without replacing the original capture.
      epoch(epoch() + 1L)
      # Old click positions can refer to different bars after counts or membership change.
      qclick(NULL); gclick(NULL)
      slots(list())
      # Clear the highlighted group because its members may be absent in the next run.
      focus(list(ids = NULL, label = NULL, from = NULL))
    }
    # Expose only the active child's display metadata to the artifact controls.
    ctx$child <- reactive(branch()$child)
    # Prepare a named child and a way to return to its exact parent.
    ctx$adopt <- function(child) {
      # Allow one subset and one artifact step in either order, each with its own return path.
      subset <- identical(child$kind,"Selected cells")
      if (!subset && !is.null(run()$settings$artifact)) stop("Return to the parent before adopting another result.")
      # Require the previous return to finish before starting a new child.
      if (!is.null(returning())) stop("Wait for the parent settings to return.")
      # Read the current run once so the proposed child and checkpoint share one parent.
      r <- run()
      # Validate the proposed matrix or exclusions and compute the new totals before switching.
      next_run <- if (subset) pl_subset_run(r,child$group) else pl_artifact_run(r, child, labels())
      # Save the parent counts, upload identity, model controls and locked reference.
      saved <- list(run = r, token = source_token(), phase = phase$checkpoint(),
      # Keep human annotation history and both selected IDs with their original run.
                    annotation = annot$checkpoint(), gene = input$gene, barcode = input$bc,
      # Remember the highlighted set for restoration.
                    focus = focus(), groups = slots(), branch = branch(),
                    normalization = ctx$normalization$suspend(include_plain=subset || !is.null(r$settings$population)))
      # No mutations until the new layer and checkpoint have both validated.
      # Retire the previous jobs and revoke private export consent.
      leave_run()
      # Clear fitted results and comparisons so the child requires its own analysis.
      phase$reset_analysis()
      # Start a separate annotation review for the child.
      annot$reset_review()
      # Publish its manual and artifact decisions together.
      overrides(next_run$settings$overrides)
      # Record whether the child excludes cells or uses corrected estimates.
      child$layer <- next_run$settings$artifact$layer
      if (subset && !isTRUE(input$bc %in% next_run$retained)) first_barcode <<- next_run$retained[1]
      # Expose the saved parent and new run together without duplicating the worker result.
      branch(list(parent = saved, child = child[c("name","kind","created","layer")], run = next_run))
      # Tell the researcher to fit PCA again on this new input.
      showNotification(if (subset) "Subset ready. Run through PCA to fit only these cells."
        else "Child adopted. Run through PCA to fit the child.", type = "message")
    }
    # Handle the user request to return to the saved parent.
    ctx$return_parent <- function() {
      # Read the saved parent before making any changes to the branch.
      saved <- branch()$parent
      # Ignore duplicate clicks and requests from a source that has already been replaced.
      if (is.null(saved) || !identical(source_token(), saved$token)) return(invisible())
      # Verify capture identity and, where applicable, the exact called-cell file checksum.
      if (!phase$compatible(saved$run))
        # Leave the current child intact if the original cohort cannot be established.
        return(showNotification("The source or calls changed. Parent restoration stopped.", type = "error"))
      # Discard child computations and clear its privacy and selection controls.
      leave_run()
      # Keep the saved selection until the browser confirms both selectize inputs.
      # Otherwise a later settings echo can overwrite it with the child's barcode.
      # Use the parent's full candidate list so an excluded but inspected cell remains selectable.
      ids <- saved$run$candidates
      # Resolve gene selection against the feature IDs of the original capture.
      f <- saved$run$features
      # If necessary, prefer a retained cell and then fall back to any candidate.
      if (!isTRUE(saved$barcode %in% ids)) saved$barcode <- c(saved$run$retained, ids)[1]
      # Use the first available feature only when the saved gene is absent.
      if (!isTRUE(saved$gene %in% f$feature_id)) saved$gene <- f$feature_id[1]
      # Make the complete parent available to run() while browser controls catch up.
      returning(saved)
      # A subset can have a parent with an earlier correction, exclusion or subset.
      branch(saved$branch)
      # Keep the Phase 1 refit requirement for ordinary parents. A named fit has an exact saved snapshot.
      if (is.null(saved$normalization)) phase$return_to(saved$run, saved$phase)
      else ctx$normalization$reinstate(saved$normalization)
      # Recover human edits and their undo history independently of model predictions.
      annot$reset_review(saved$annotation)
      # Restore the group highlighted before adoption.
      focus(saved$focus)
      slots(saved$groups)
      # Pass the intended parent barcode to the run observer that updates the selector.
      first_barcode <<- saved$barcode
      # Use stable feature IDs as values and readable gene names as display labels.
      pl_select(session, "gene", setNames(f$feature_id, ifelse(f$name == f$feature_id, f$name,
      # Disambiguate names where necessary and select the saved feature by ID.
                sprintf("%s (%s)", f$name, f$feature_id))), saved$gene)
    }
    # Check for completion whenever a pending restore or relevant browser input changes.
    observe({
      # Retrieve the expected parent state, including the two selected IDs.
      saved <- returning()
      # Avoid reading further inputs when no restoration is in progress.
      if (is.null(saved)) return()
      # Rebuild the settings represented by the current browser inputs.
      s <- settings()
      # Retrieve the reference values captured before adoption.
      old <- saved$run$settings
      # Slider, capture declaration and PCA updates can arrive in separate messages.
      # Compare the browser inputs, excluding fields calculated by run_pipeline().
      # Wait for both selectors to report the parent IDs, even if every slider already matches.
      if (identical(input$bc, saved$barcode) && identical(input$gene, saved$gene) &&
          # Compare each control with the corresponding parent setting in the same order.
          identical(s, old[names(s)]) &&
          # Require matching PCA controls. Temporarily invalid inputs leave the restore pending.
          identical(tryCatch(phase$model(), error = function(e) NULL), saved$phase$controls)) {
        # Release the saved run only after every comparison succeeds.
        returning(NULL)
        # Confirm restoration and make the need for a new model fit explicit.
        if (is.null(saved$normalization))
          showNotification("Parent restored. Run through PCA to refit before using maps or predictions.", type = "message")
        else showNotification("Parent restored with its saved normalization and analysis.", type = "message")
      }
    # Evaluate after the priority-50 QC settings observer has processed the same updates.
    }, priority = 40)
    pl_population_server(input,output,session,ctx)
    pl_screen_server(input,output,session,ctx)
    # Install the artifact controls once both transition handlers are available.
    artifacts <- pl_artifacts_server(input, output, session, ctx)
    # Compare completed runs only. The same reactive supplies the privacy-aware download.
    ctx$previous <- models$previous                       # Retire pending previews before a return from either screen.
    ctx$decision <- phase$decision                       # Share the original decision history and export.
    phase$evidence <- pl_normalization_evidence_server(input, output, session, ctx)
    # Inspect the active partition without adopting a new fit or touching the user's history.
    phase$withhold <- pl_withhold_server(input, output, session, ctx)
    phase$graph <- graph
    phase$annot <- annot
    phase$artifacts <- artifacts
    phase$registry <- registry
    output$ref_info <- shiny::renderUI({
      r <- ref(); if (is.null(r)) return(shiny::p(class = "small-muted", "No reference locked."))
      shiny::p(class = "small-muted", sprintf("Reference: %s (%s retained)", r$id, fmt(length(r$retained))))
    })
    output$cmp <- shiny::renderUI({ shiny::req(input$gene); compare_panel(ref(), run(), input$gene, gene_label(loaded(), input$gene)) })
    output$export <- shiny::downloadHandler(
      filename = function() sprintf("singlecell-interactive-mydata-%s.zip", run()$id),
      content = function(file) {
        # Block mixed exports while browser inputs still describe different runs.
        req(is.null(returning()))
        dir <- tempfile("export")
        on.exit(unlink(dir, recursive = TRUE))
        # Write the active run and selected gene using the current identifier permission.
        export_run(run(), dir, gene = input$gene, include_ids = private(), source_path = NA_character_)
        # Apply the same privacy choice to the PCA evidence and metadata.
        phase$export(dir, private())
        # Pass the same run and permission to downstream graph and annotation exports.
        pl_export_next(dir, run(), phase, private())
        zip::zip(file, files = list.files(dir, recursive = TRUE), root = dir)
      })
    phase
  })
}
