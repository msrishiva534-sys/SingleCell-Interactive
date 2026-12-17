# Setup is a separate module. It never reads the active matrix, selections or an uploaded filename.
pl_setup_ui <- function(id) {
  ns <- NS(id)
  catalog <- pl_demo_catalog()
  # Show the source and interpretation limits before a download is requested.
  demo_labels <- lapply(catalog, function(d) tagList(
    strong(d$label), sprintf(" · %.1f MB", d$bytes / 1e6),
    tags$span(class = "setup-hint", d$description, " ",
              tags$a(href = d$source, target = "_blank", rel = "noopener noreferrer", "Source"))))
  div(class = "pl-setup",
    h2("Set up SingleCell Interactive"),
    p("Start with the built-in examples, or choose additional methods and public datasets. You can return here at any time."),
    div(class = "setup-grid",
      div(
        div(class = "pl-card",
          h3("1 · Choose your tools"),
          radioButtons(ns("mode"), NULL, choiceNames = list(
            tagList(strong("Basic"), " · QC, normalization, PCA, neighbors, UMAP and clustering"),
            tagList(strong("Full"), " · Basic plus analysis methods, SingleR and CellTypist"),
            tagList(strong("Custom"), " · Basic plus the methods you select")),
            choiceValues = c("basic", "full", "custom"), selected = "basic"),
          conditionalPanel("input.mode === 'custom'", ns = ns,
            checkboxGroupInput(ns("groups"), NULL,
              choices = c("Analysis methods · scran, SCTransform, SoupX, DecontX and scDblFinder" = "analysis",
                "SingleR · Monaco immune cells and Human Primary Cell Atlas" = "singler",
                "CellTypist · broad and fine immune models" = "celltypist"))),
          # Explain why Basic may already be ready when the first Setup screen opens.
          p(class = "setup-hint", if (pl_mac_active()) {
            counts <- getOption("singlecell.startup")
            if (is.null(counts)) "The launcher checked the Basic R packages before opening Setup." else
              sprintf("Before Setup opened, the launcher reused %d local R packages and retrieved %d more for Basic.",
                      counts[["reused"]], counts[["retrieved"]])
          } else "Setup checks dependencies against tested versions and repairs conflicts in private storage on R 4.6.")),
        div(class = "pl-card",
          h3("2 · Add public datasets"),
          p("Optional for every plan. The classroom and two PBMC examples already work offline."),
          checkboxGroupInput(ns("demos"), NULL, choiceNames = unname(demo_labels), choiceValues = names(catalog)),
          p(class = "setup-hint", "Downloads come directly from the publisher over HTTPS. Each archive must match its expected size and SHA-256 checksum."))),
      div(
        div(class = "pl-card setup-review",
          h3("3 · Review and install"),
          uiOutput(ns("plan")),
          div(class = "setup-actions",
            actionButton(ns("start"), "Install selected", class = "btn-primary"),
            actionButton(ns("verify"), "Verify only")),
          p(class = "setup-hint", "Install selected finishes setup or adds tools. Verify only checks your selection without downloading or installing anything."),
          div(role = "status", `aria-live` = "polite", textOutput(ns("status"))),
          uiOutput(ns("details")),
          actionButton(ns("continue"), "Continue to Explore", class = "btn-default")),
        div(class = "pl-card",
          h3("On this computer"),
          uiOutput(ns("inventory")),
          h4("Storage management"),
          p("Review installed items before removing anything. Older, changed and untracked files stay protected."),
          actionButton(ns("storage_scan"), "Review storage"),
          div(role = "status", uiOutput(ns("storage_report"))),
          p(class = "setup-hint", "Export results first. Use the Mac launcher menu → Manage Storage to remove verified items, then Uninstall to move only the app to Trash."),
          tags$details(tags$summary("Storage locations"), uiOutput(ns("paths")))))))
}

# Inspect files locally. A file being present is weaker evidence than a successful computation.
pl_setup_inventory <- function(root) {
  present <- function(pkgs) all(vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1)))
  available <- c("Core R packages" = present(pl_setup_core()),
    "Analysis methods" = present(c("scran", "scuttle", "glmGamPoi", "sctransform", "SoupX", "decontX", "scDblFinder")),
    "SingleR" = present(c("SingleR", "celldex", "scuttle", "SingleCellExperiment")) &&
      all(file.exists(file.path(pl_cache_dir(), c("MonacoImmuneData.rds", "HumanPrimaryCellAtlasData.rds")))),
    "CellTypist" = nzchar(pl_celltypist_python()) &&
      all(file.exists(file.path(pl_celltypist_model_dir(), c("Immune_All_High.pkl", "Immune_All_Low.pkl")))))
  tags$div(
    lapply(names(available), function(key)
      div(class = "setup-item", key, if (available[[key]]) " · Installed" else " · Missing")),
    p(class = "setup-hint", "Package and file presence only. Use Verify only to test the selected tools."),
    lapply(pl_demo_catalog(), function(d) {
      state <- pl_demo_status(d$id, root)
      div(class = "setup-item", d$label, " · ", if (state$ok) "Verified" else state$reason)
    }))
}

pl_setup_server <- function(id, refreshed, explore) {
  moduleServer(id, function(input, output, session) {
    root <- pl_setup_root()
    # A plan is a preview. The worker receives an immutable copy only on explicit confirmation.
    plan <- reactive({
      refreshed()
      pl_setup_plan(req(input$mode), input$groups, input$demos)
    })
    job <- reactiveVal(NULL)
    status <- reactiveVal("Choose your tools and review the plan.")
    result <- reactiveVal(NULL)
    # A status belongs to the actual tools and datasets tested, even if controls changed during work.
    changed <- reactive(!is.null(result()) && !identical(result()$steps, plan()$steps))
    output$status <- renderText({
      if (changed()) "Selection changed. Review and run the new plan." else status()
    })
    output$inventory <- renderUI({ refreshed(); pl_setup_inventory(root) })
    # A local browser can review counts. Only the desktop launcher or terminal
    # can stop the session and authorize removal. Never accept paths from Shiny.
    storage <- eventReactive(input$storage_scan, {
      request <- session$request
      local <- isTRUE(request$REMOTE_ADDR %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1")) &&
        is.null(request$HTTP_X_FORWARDED_FOR) && is.null(request$HTTP_FORWARDED)
      if (!local || !pl_storage_root_allowed(root))
        return(p("Storage is protected. Review is available only for a default local Apple silicon R 4.6 installation."))
      if (!is.null(job())) return(p("Wait for Setup to finish, then review storage again."))
      rows <- withProgress(message = "Checking local installation records",
                           pl_storage_summary(pl_storage_inventory(root)))
      tagList(
        if (!length(rows)) p("No recognized items in the private Mac installation."),
        lapply(rows, function(row) div(class = "setup-item",
          strong(row$label), sprintf(" · %.1f MB · %d removable · %d protected",
                                     row$bytes / 1e6, row$removable, row$protected))),
        p(class = "setup-hint", "Sizes include protected items. Shared APFS blocks can reduce the space freed. External R libraries and personal files are excluded. Review again after installing tools."))
    })
    output$storage_report <- renderUI(storage())
    output$paths <- renderUI(tags$dl(
      tags$dt("R packages"), tags$dd(if (pl_mac_active()) pl_mac_library() else file.path(root, "rlib")),
      tags$dt("SingleR references"), tags$dd(pl_cache_dir()),
      tags$dt("CellTypist models"), tags$dd(pl_celltypist_model_dir()),
      tags$dt("Public datasets"), tags$dd(pl_demo_dir(root))))
    output$plan <- renderUI({
      p1 <- if (is.null(job())) plan() else job()$plan
      steps <- c("Core R packages", pl_setup_groups()[p1$groups])
      # ps is installed by callr. An unavailable disk estimate must not look like zero free space.
      free <- tryCatch(ps::ps_disk_usage(if (dir.exists(root)) root else path.expand("~"))$available[1],
                       error = function(e) NA_real_)
      tagList(
        p(strong(paste(steps, collapse = " + "))),
        if ("analysis" %in% p1$groups) p("scran, SCTransform, SoupX, DecontX and scDblFinder"),
        if ("singler" %in% p1$groups) p("Monaco and Human Primary Cell Atlas · about 69 MB of saved references.", if (!pl_mac_active()) " A source build on Apple silicon may need an extra 3.9 MB for OpenSSL."),
        if ("celltypist" %in% p1$groups) p("Two immune models · 3.9 MB plus the Python environment.", if (pl_setup_python_arm64() && !nzchar(pl_celltypist_python())) " Setup downloads about 159 MB for private Python and its packages."),
        p(strong(sprintf("%.1f MB", p1$bytes / 1e6)), " of new dataset downloads. Verified archives are reused."),
        if (length(p1$demos)) p("Selected · ", paste(vapply(pl_demo_catalog()[p1$demos], function(x) x$label, character(1)), collapse = ", ")),
        if ("celltypist" %in% p1$groups && !pl_setup_python_arm64() && !nzchar(pl_celltypist_python()) && !any(nzchar(Sys.which(c("python3","python")))))
          p(class = "caution lesson", "Python was not found. Install Python 3 with venv before adding CellTypist."),
        if (length(p1$groups)) p("Allow several GB for new packages and working space. Allow about 2 GB for installed tools. Package downloads vary by machine."),
        if (length(free) && is.finite(free)) p(sprintf("Available on the setup volume · %.1f GB", free / 1e9)))
    })
    output$details <- renderUI({
      r <- result()
      if (is.null(r) || changed()) return(NULL)
      tagList(
        if (length(r$errors)) div(class = "caution lesson", strong("Review these steps"),
          lapply(names(r$errors), function(key) p(key, " · ", r$errors[[key]]))),
        if (length(r$results)) tags$details(tags$summary("Completed checks"),
          lapply(names(r$results), function(key) p(key, " · ", r$results[[key]]))))
    })
    launch <- function(verify) {
      if (!is.null(job())) return(invisible())
      # This local installer must never act on a remote Shiny visitor's request.
      peer <- session$request$REMOTE_ADDR
      if (!isTRUE(peer %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1")) ||
          nzchar(pl_or(session$request$HTTP_X_FORWARDED_FOR, ""))) {
        status("Run SingleCell Interactive locally through run.R to manage this installation.")
        return(invisible())
      }
      p1 <- plan()
      result(NULL)
      progress <- tempfile("setup-progress-")
      log <- tempfile("setup-log-")
      # Run outside Shiny to keep the interface responsive during downloads and package compilation.
      process <- tryCatch(callr::r_bg(pl_setup_worker,
          args = list(getOption("pencil.project"), p1, verify, progress), libpath = .libPaths(),
          stdout = log, stderr = "2>&1", supervise = TRUE),
        error = identity)
      if (inherits(process, "error")) return(status(conditionMessage(process)))
      status("Working · starting local checks")
      job(list(process = process, file = progress, log = log, plan = p1, verify = verify))
    }
    observeEvent(input$start, launch(FALSE))
    observeEvent(input$verify, launch(TRUE))
    observeEvent(input$continue, explore())
    observe({
      current <- job()
      if (is.null(current)) return()
      if (current$process$is_alive()) {
        invalidateLater(450, session)
        if (file.exists(current$file)) {
          line <- readLines(current$file, n = 1L, warn = FALSE)
          if (length(line)) status(line)
        }
        return()
      }
      # Report failures separately so a later successful step cannot conceal an earlier error.
      r <- tryCatch(current$process$get_result(), error = function(e)
        list(ok = FALSE, errors = c(worker = conditionMessage(e)), results = character()))
      job(NULL)
      r$steps <- current$plan$steps
      result(r)
      pl_setup_environment()
      refreshed(isolate(refreshed()) + 1L)
      status(if (!isTRUE(r$ok)) "Setup needs attention. Review the errors and retry."
             else if (current$verify) "Verification complete."
             else if (length(current$plan$groups)) "Setup complete. Restart SingleCell Interactive before using newly installed methods."
             else "Setup complete. Continue to Explore.")
      unlink(c(current$file, current$log))
    })
  })
}
